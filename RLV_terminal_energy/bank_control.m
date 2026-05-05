function sigma = bank_control(t, x, p, ref)
% 末端能量管理：S转弯/捕获/ HAC 圆柱段
% 状态 x = [r; lambda; phi; V; gamma; psi]（球坐标，考虑地球自转动力学）将 (r,λ,φ) 转为当地切平面 (X 北, Z东, H)
    if nargin < 4, ref = struct(); end
    r = x(1); lambda = x(2); phi = x(3); V = x(4); gamma = x(5); psi = x(6);
    lambda_ref = 0; phi_ref = 0;
    if isfield(ref, 'lambda_ref'), lambda_ref = ref.lambda_ref; end
    if isfield(ref, 'phi_ref'),    phi_ref = ref.phi_ref; end
    [X, Z, H] = sphere_to_local(r, lambda, phi, p.R_earth, lambda_ref, phi_ref);
    g = p.g0;

    % HAC 圆心（优先用 ref，否则用 params）
    if isfield(ref, 'X_HAC') && isfield(ref, 'Z_HAC')
        Xc = ref.X_HAC; Zc = ref.Z_HAC;
    else
        Xc = p.X_HAC; Zc = p.Z_HAC;
    end
    if isfield(ref, 'X_runway') && isfield(ref, 'Z_runway')
        X_runway = ref.X_runway; Z_runway = ref.Z_runway;
    elseif isfield(ref, 'X_f') && isfield(ref, 'Z_f')
        X_runway = ref.X_f; Z_runway = ref.Z_f;
    else
        X_runway = p.X_runway; Z_runway = p.Z_runway;
    end
    R_HAC = p.R_HAC;%%这一段当时和ode一起放的，加了个ref和p选取的逻辑

    % 到 HAC 圆心的水平距离
    dXc = Xc - X; dZc = Zc - Z;
    dist_to_center = sqrt(dXc^2 + dZc^2);

    %标称轨迹制导
    if isfield(ref, 'use_nominal') && ref.use_nominal && isfield(ref, 'nominal')
        [psi_des, mode_nom, cross_track] = nominal_track_command(X, Z, ref.nominal, p);
        err = wrap_pi(psi_des - psi);
        sigma_cmd = p.k_psi_track * err + p.k_cross_track * atan(cross_track / max(p.nominal_lookahead, 1));

        switch mode_nom
            case 1 % 标称 S-turn 段：按固定滚转角执行
                sgn = sign(sigma_cmd);
                if sgn == 0, sgn = sign(p.HAC_turn_dir); end
                sigma = clamp(sgn * p.mu_S_fixed, p.mu_min, p.mu_max);
            case 2 % 捕获段
                sigma = clamp(sigma_cmd, -p.mu_capture_max, p.mu_capture_max);
            case 3 % HAC 段
                sigma = clamp(sigma_cmd, p.mu_min, p.mu_max);
            otherwise % 预备着陆段
                sigma = clamp(sigma_cmd, -p.mu_capture_max, p.mu_capture_max);
        end
        return
    end

    % 估计 NEP（HAC到跑道切出点）与剩余航程
    [X_nep, Z_nep, theta_nep] = runway_tangent_on_hac(X_runway, Z_runway, Xc, Zc, R_HAC, p.HAC_turn_dir);
    dist_to_runway = hypot(X_runway - X, Z_runway - Z);
    dist_to_nep = hypot(X_nep - X, Z_nep - Z);
    theta_now = atan2(Z - Zc, X - Xc);
    arc_nep_to_runway = hypot(X_runway - X_nep, Z_runway - Z_nep);
    if dist_to_center <= R_HAC * (1 + p.HAC_entry_tol)
        arc_now_to_nep = arc_len(theta_now, theta_nep, p.HAC_turn_dir, R_HAC);
        s_go = arc_now_to_nep + arc_nep_to_runway;
    else
        % 圆外时用。到圆柱 + 预估圆弧 + 预备着陆直线
        s_go = max(dist_to_center - R_HAC, 1e3) + 0.6*pi*R_HAC + arc_nep_to_runway;
    end

    % 比能 E = 0.5*V^2 + g*H，剩余航程 s_go
    E = 0.5*V^2 + g*H;

    % 标称航程比能量：s_nom = E / (g*L_D)，故 E/s_go 与 g*L_D 比较
    % ratio = (E/s_go) / (g*L_D_nom) > 1 表示当前能量相对剩余航程偏多
    gLD = g * p.L_D_nom;
    range_energy_ratio = (E / s_go) / gLD;

    % ---- 四段式状态机：S 转弯 / 捕获 / HAC / 预备着陆 ----
    % mode: 1=S-turn, 2=Acquisition, 3=HAC, 4=Prefinal
    persistent mode sTurnSign tLastSwitch;
    if isempty(mode) || t <= 1e-8
        mode = 2; % 默认捕获段
        if range_energy_ratio >= p.range_energy_ratio_high
            mode = 1;
        end
        sTurnSign = sign(p.HAC_turn_dir);
        if sTurnSign == 0
            sTurnSign = 1;
        end
        tLastSwitch = t;
    end

    % 判据：进入 HAC 圆柱、切出到 NEP、进入预备着陆
    on_cylinder = dist_to_center <= R_HAC * (1 + p.HAC_entry_tol);
    prefinal_gate = (dist_to_nep <= p.NEP_capture_radius) || ...
        ((H <= p.prefinal_alt) && (dist_to_runway <= p.prefinal_dist));

    if prefinal_gate
        mode = 4;
    elseif on_cylinder
        mode = 3;
    elseif mode ~= 4
        if mode == 1
            if range_energy_ratio <= p.range_energy_ratio_low
                mode = 2;
            end
        else
            if range_energy_ratio >= p.range_energy_ratio_high
                mode = 1;
            else
                mode = 2;
            end
        end
    end

    switch mode
        case 1 % S-turn（固定滚转角开环，周期反向，增大航程耗能）
            if (t - tLastSwitch) >= p.S_turn_switch_dt
                sTurnSign = -sTurnSign;
                tLastSwitch = t;
            end
            sigma = clamp(sTurnSign * p.mu_S_fixed, p.mu_min, p.mu_max);

        case 2 % Acquisition（捕获段：导引到 HAC 切入几何）
            [X_tan, Z_tan] = tangent_point_from_vehicle(X, Z, Xc, Zc, R_HAC, p.HAC_turn_dir);
            psi_des = atan2(Z_tan - Z, X_tan - X);
            err = wrap_pi(psi_des - psi);
            sigma = clamp(p.k_psi_track * err, -p.mu_capture_max, p.mu_capture_max);

        case 3 % HAC（沿航向校正圆柱圆弧飞行）
            rad_x = (X - Xc) / max(dist_to_center, 1);
            rad_z = (Z - Zc) / max(dist_to_center, 1);
            if p.HAC_turn_dir == 1
                tan_x = -rad_z; tan_z = rad_x;
            else
                tan_x = rad_z;  tan_z = -rad_x;
            end
            psi_des = atan2(tan_z, tan_x);
            % 加半径保持修正，避免偏离圆柱
            radius_err = (dist_to_center - R_HAC) / max(R_HAC, 1);
            psi_des = psi_des - p.HAC_turn_dir * p.k_radius_track * radius_err;
            err = wrap_pi(psi_des - psi);
            sigma = clamp(p.k_psi_track * err, p.mu_min, p.mu_max);

        otherwise % 4: Prefinal（预备着陆段：直指跑道入口）
            psi_des = atan2(Z_runway - Z, X_runway - X);
            err = wrap_pi(psi_des - psi);
            sigma = clamp(p.k_psi_track * err, p.mu_min, p.mu_max);
    end
end

function a = wrap_pi(a)
    a = atan2(sin(a), cos(a));
end

function y = clamp(x, lo, hi)
    y = min(max(x, lo), hi);
end

function s = arc_len(theta0, theta1, turn_dir, R)
    if turn_dir >= 0
        dth = mod(theta1 - theta0, 2*pi);
    else
        dth = mod(theta0 - theta1, 2*pi);
    end
    s = R * dth;
end

function [Xt, Zt] = tangent_point_from_vehicle(X, Z, Xc, Zc, R, turn_dir)
    dx = X - Xc;
    dz = Z - Zc;
    d = hypot(dx, dz);
    if d <= (R + 1)
        % 已在圆附近，直接给出当前圆上的点
        th = atan2(dz, dx);
        Xt = Xc + R*cos(th);
        Zt = Zc + R*sin(th);
        return
    end
    base = atan2(dz, dx);
    beta = acos(min(max(R / d, -1), 1));
    th1 = base + beta;
    th2 = base - beta;
    p1 = [Xc + R*cos(th1), Zc + R*sin(th1)];
    p2 = [Xc + R*cos(th2), Zc + R*sin(th2)];
    t1 = tangent_dir(th1, turn_dir);
    t2 = tangent_dir(th2, turn_dir);
    v1 = [p1(1)-X, p1(2)-Z]; v1 = v1 / max(hypot(v1(1), v1(2)), 1);
    v2 = [p2(1)-X, p2(2)-Z]; v2 = v2 / max(hypot(v2(1), v2(2)), 1);
    if dot(v1, t1) >= dot(v2, t2)
        Xt = p1(1); Zt = p1(2);
    else
        Xt = p2(1); Zt = p2(2);
    end
end

function [Xnep, Znep, th_nep] = runway_tangent_on_hac(Xr, Zr, Xc, Zc, R, turn_dir)
    dx = Xr - Xc;
    dz = Zr - Zc;
    d = hypot(dx, dz);
    if d <= (R + 1)
        th_nep = atan2(dz, dx);
        Xnep = Xc + R*cos(th_nep);
        Znep = Zc + R*sin(th_nep);
        return
    end
    base = atan2(dz, dx);
    beta = acos(min(max(R / d, -1), 1));
    th1 = base + beta;
    th2 = base - beta;
    p1 = [Xc + R*cos(th1), Zc + R*sin(th1)];
    p2 = [Xc + R*cos(th2), Zc + R*sin(th2)];
    t1 = tangent_dir(th1, turn_dir);
    t2 = tangent_dir(th2, turn_dir);
    to_run1 = [Xr-p1(1), Zr-p1(2)]; to_run1 = to_run1 / max(hypot(to_run1(1), to_run1(2)), 1);
    to_run2 = [Xr-p2(1), Zr-p2(2)]; to_run2 = to_run2 / max(hypot(to_run2(1), to_run2(2)), 1);
    if dot(t1, to_run1) >= dot(t2, to_run2)
        th_nep = th1; Xnep = p1(1); Znep = p1(2);
    else
        th_nep = th2; Xnep = p2(1); Znep = p2(2);
    end
end

function tdir = tangent_dir(theta, turn_dir)
    if turn_dir >= 0
        tdir = [-sin(theta), cos(theta)];
    else
        tdir = [sin(theta), -cos(theta)];
    end
    tdir = tdir / max(hypot(tdir(1), tdir(2)), 1);
end

function [psi_des, mode_nom, cross_track] = nominal_track_command(X, Z, nom, p)
    persistent idxNom;
    Xn = nom.X(:); Zn = nom.Z(:);
    N = numel(Xn);
    if N < 2
        psi_des = atan2(Zn(end)-Z, Xn(end)-X);
        mode_nom = 2;
        cross_track = 0;
        return
    end
    if isempty(idxNom)
        idxNom = 1;
    end
    i0 = max(1, idxNom - 8);
    i1 = min(N, idxNom + 220);
    d2 = (Xn(i0:i1)-X).^2 + (Zn(i0:i1)-Z).^2;
    [~, kmin] = min(d2);
    idxNom = i0 + kmin - 1;

    % 前视点选择：沿标称曲线累计距离达到 lookahead
    lookahead = p.nominal_lookahead;
    j = idxNom;
    sacc = 0;
    while j < N && sacc < lookahead
        ds = hypot(Xn(j+1)-Xn(j), Zn(j+1)-Zn(j));
        sacc = sacc + ds;
        j = j + 1;
    end
    psi_des = atan2(Zn(j)-Z, Xn(j)-X);

    % 横向偏差（对当前轨迹切线的法向距离）
    j2 = min(idxNom+1, N);
    tx = Xn(j2) - Xn(idxNom);
    tz = Zn(j2) - Zn(idxNom);
    seg_norm = max(hypot(tx, tz), 1);
    rx = X - Xn(idxNom);
    rz = Z - Zn(idxNom);
    cross_track = (tx*rz - tz*rx) / seg_norm;

    if isfield(nom, 'mode') && numel(nom.mode) >= idxNom
        mode_nom = nom.mode(idxNom);
    else
        mode_nom = 2;
    end
end
