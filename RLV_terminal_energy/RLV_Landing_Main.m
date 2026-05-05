clc;
close all;

% 着陆段（TAEM 后）轨迹生成与时间优化
% 使用 TAEM 末端状态作为初值，目标是最短时间到达跑道入口并平滑下滑到地面。

D2R = pi/180;
Rbar = 6378140;
gbar = 9.81;
p = params_RLV();

if exist('taem_result.mat', 'file')
    S = load('taem_result.mat', 'taem');
    taem = S.taem;
    X0 = taem.X(end);
    Z0 = taem.Z(end);
    H0 = max(taem.H(end), 1);
    V0 = max(taem.V(end), 70);
    psi0 = deg2rad(taem.psi(end));
    fprintf('[Landing] 使用 taem_result.mat 末端状态作为初值。\n');
else
    X0 = p.X_HAC + p.R_HAC;
    Z0 = p.Z_HAC;
    H0 = 2500;
    V0 = 170;
    psi0 = 0;
    fprintf('[Landing] 未找到 taem_result.mat，使用默认着陆段初值。\n');
end

Xf = p.X_runway;
Zf = p.Z_runway;
Hf = 0;
Vf = max(p.V_f_des, 90);

Dxy = hypot(Xf - X0, Zf - Z0);
if Dxy < 500
    Dxy = 500;
    Xf = X0 + Dxy*cos(psi0);
    Zf = Z0 + Dxy*sin(psi0);
end

% --------- 时间优化（1D）---------
% 代价：最短时间 + 对过大减速度/下滑角的惩罚
tfLo = max(25, Dxy/max(V0, 120));
tfHi = max(220, 2.2*Dxy/max(Vf, 80));
obj = @(tf) landing_cost(tf, V0, Vf, H0, Dxy, gbar);
tfOpt = fminbnd(obj, tfLo, tfHi);

N = 220;
t = linspace(0, tfOpt, N)';
r = t / tfOpt;

% 水平速度线性变化
V = V0 + (Vf - V0) * r;
V = max(V, 60);

% 用弧长参数构造平面轨迹（终点严格到跑道）
sCum = cumtrapz(t, V);
sTot = max(sCum(end), 1);
eta = sCum / sTot;
X = X0 + (Xf - X0) * eta;
Z = Z0 + (Zf - Z0) * eta;

% 高度采用平滑三次曲线，满足 h(0)=H0, h(1)=0, dh/dr|0=dh/dr|1=0
H = H0 * (2*r.^3 - 3*r.^2 + 1);
H = max(H, 0);

% 推导近似航迹角（由 dh/ds）
dHdr = H0 * (6*r.^2 - 6*r) / tfOpt;
dhds = dHdr ./ max(V, 1);
gamma = atan(dhds); % rad

% 航向角
psi = unwrap(atan2([diff(Z); Z(end)-Z(end-1)], [diff(X); X(end)-X(end-1)]));
psi = fillmissing(psi, 'nearest');

% 滚转角（由平面曲率近似）
curv = [0; diff(psi)] ./ max([1; diff(sCum)], 1);
mu = atan((V.^2 .* curv) / gbar);
mu = max(min(mu, p.mu_max), p.mu_min);

% 气动/约束量
[~, a, ~, rho] = extended_atmosisa(H);
Ma = V ./ max(a, 1);
alpha = repmat(20, size(V));
if ~isempty(p.F_CL)
    CL = p.F_CL(alpha, Ma);
    CD = p.F_CD(alpha, Ma);
else
    CL = p.CL + 0*Ma;
    CD = p.CD + 0*Ma;
end
q = 0.5 * rho .* V.^2;
L = q .* p.Sref .* CL;
D = q .* p.Sref .* CD;
ny = (L .* cos(mu)) ./ (p.m * gbar);
E = 0.5 * V.^2 + gbar * H;

landing = struct();
landing.time = t;
landing.X = X; landing.Z = Z; landing.H = H;
landing.V = V; landing.gamma = gamma; landing.psi = psi; landing.mu = mu;
landing.q = q; landing.ny = ny; landing.E = E;
landing.initial_state = [X0, H0, Z0, V0, gamma(1), psi(1)];
landing.final_state = [X(end), H(end), Z(end), V(end), gamma(end), psi(end)];
landing.X_runway = Xf;
landing.Z_runway = Zf;
landing.tf = tfOpt;

save('landing_result.mat', 'landing');
fprintf('[Landing] 已保存结果: landing_result.mat\n');
fprintf('[Landing] t_f=%.1f s, H_f=%.2f m, V_f=%.1f m/s, X_f=%.2f km, Z_f=%.2f km\n', ...
    t(end), H(end), V(end), X(end)/1e3, Z(end)/1e3);

fig1 = figure('Name', '着陆段轨迹概览');
subplot(2,2,1); plot(t, V, 'LineWidth', 1.4); grid on; xlabel('Time [s]'); ylabel('V [m/s]');
subplot(2,2,2); plot(t, H/1e3, 'LineWidth', 1.4); grid on; xlabel('Time [s]'); ylabel('H [km]');
subplot(2,2,3); plot(X/1e3, Z/1e3, 'LineWidth', 1.6); hold on;
plot(Xf/1e3, Zf/1e3, 'ro', 'MarkerFaceColor', 'r'); grid on; axis equal;
xlabel('X [km]'); ylabel('Z [km]'); legend('着陆段', '跑道点', 'Location', 'best');
subplot(2,2,4); plot(t, mu/D2R, 'LineWidth', 1.4); grid on; xlabel('Time [s]'); ylabel('\mu [deg]');
saveas(fig1, 'landing_overview.png');

fig2 = figure('Name', '着陆段三维轨迹');
ax = axes('Parent', fig2); hold(ax, 'on');
plot3(ax, X/1e3, Z/1e3, 0*H, '--', 'Color', [0.2 0.45 0.9], 'LineWidth', 1.2);
plot3(ax, X/1e3, Z/1e3, H/1e3, 'Color', [0.1 0.7 0.2], 'LineWidth', 2.2);
plot3(ax, X(1)/1e3, Z(1)/1e3, H(1)/1e3, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
plot3(ax, X(end)/1e3, Z(end)/1e3, H(end)/1e3, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
xlabel(ax, 'X (km)'); ylabel(ax, 'Z (km)'); zlabel(ax, 'H (km)');
title(ax, '着陆段三维轨迹');
grid(ax, 'on'); axis(ax, 'vis3d'); view(ax, 48, 22);
zlim(ax, [0, max(H)/1e3 + 1]);
legend(ax, '地面投影', '着陆段', '起点', '跑道点', 'Location', 'best');
rotate3d(fig2, 'on');
saveas(fig2, 'landing_trajectory_3d.png');

function J = landing_cost(tf, V0, Vf, H0, Dxy, g)
a = (Vf - V0) / max(tf, 1);
Vmid = 0.5 * (V0 + Vf);
dhds = -H0 / max(Dxy, 1);
gammaNom = atan(dhds);
penA = max(0, abs(a) - 4.0)^2;
penG = max(0, abs(gammaNom) - 12*pi/180)^2;
penV = max(0, 70 - Vmid)^2 / 1e3;
J = tf + 180*penA + 900*penG + 10*penV + 0.0005*g*H0;
end
