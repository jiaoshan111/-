function phaseout = RLV_Continuous(input)
% 通用连续方程：支持单阶段再入与两阶段 TAEM
% 状态（无量纲）: [x, h, z, V, gamma, psi]
% 控制（弧度）  : [mu]
% 路径约束      : [n_y, q/qbar, d_hac^2/Rbar^2]

aux = input.auxdata;
nPhase = numel(input.phase);

for k = 1:nPhase
    Xn = input.phase(k).state(:, 1);      % x/Rbar
    Hn = input.phase(k).state(:, 2);      % h/Rbar
    Zn = input.phase(k).state(:, 3);      % z/Rbar
    Vn = input.phase(k).state(:, 4);      % V/Vbar
    gamma = input.phase(k).state(:, 5);   % rad
    psi = input.phase(k).state(:, 6);     % rad
    mu = input.phase(k).control(:, 1);    % rad

    % 还原物理量
    H = Hn * aux.Rbar;
    V = max(Vn * aux.Vbar, 1.0);

    % 大气与马赫数
    [a, rho] = local_atmo(H);
    Ma = V ./ max(a, 1.0);

    alpha = aux.alpha_deg * ones(size(V));
    [CL, CD] = local_aero(alpha, Ma, aux);

    q = 0.5 .* rho .* V.^2;
    L = q .* aux.Sref .* CL;
    D = q .* aux.Sref .* CD;
    g = aux.gbar;
    m = aux.m;

    % 平面三自由度近似动力学（物理量）
    xdot = V .* cos(gamma) .* cos(psi);
    hdot = V .* sin(gamma);
    zdot = V .* cos(gamma) .* sin(psi);
    Vdot = -D ./ m - g .* sin(gamma);

    V_safe = max(V, 1.0);
    cg = cos(gamma);
    cg_safe = sign(cg) .* max(abs(cg), 1e-3);
    gammadot = (L .* cos(mu)) ./ (m .* V_safe) - (g .* cg) ./ V_safe;
    psidot = (L .* sin(mu)) ./ (m .* V_safe .* cg_safe);

    % 转换为无量纲导数（对 tau=t/tbar）
    xdot_n = xdot ./ aux.Vbar;
    hdot_n = hdot ./ aux.Vbar;
    zdot_n = zdot ./ aux.Vbar;
    Vdot_n = Vdot ./ aux.gbar;
    gammadot_n = gammadot .* aux.tbar;
    psidot_n = psidot .* aux.tbar;

    phaseout(k).dynamics = [xdot_n, hdot_n, zdot_n, Vdot_n, gammadot_n, psidot_n];

    % 路径约束（与载荷因子定义一致：升力在垂直于速度平面内的分量 / mg）
    ny = (L .* cos(mu)) ./ (m .* g);
    qn = q ./ aux.qbar;
    dhac2_n = (Xn - aux.X_HAC / aux.Rbar).^2 + (Zn - aux.Z_HAC / aux.Rbar).^2;
    phaseout(k).path = [ny, qn, dhac2_n];
end
end

function [a, rho] = local_atmo(H)
if exist('extended_atmosisa', 'file') == 2
    [~, a, ~, rho] = extended_atmosisa(H);
else
    % 兜底模型：指数密度 + 常数声速
    rho = 1.225 .* exp(-max(H, 0) ./ 7200.0);
    a = 340.0 + 0 .* H;
end
end

function [CL, CD] = local_aero(alpha_deg, Ma, aux)
if isfield(aux, 'F_CL') && ~isempty(aux.F_CL)
    CL = aux.F_CL(alpha_deg, Ma);
    CD = aux.F_CD(alpha_deg, Ma);
else
    CL = aux.CL + 0 .* Ma;
    CD = aux.CD + 0 .* Ma;
end
end
