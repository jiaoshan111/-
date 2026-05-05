clc; 
clear; 
close all;


%只有再入段 GPOPS 优化
D2R = pi/180;
R2D = 180/pi;
Rbar = 6378140;
gbar = 9.81;
Vbar = sqrt(gbar*Rbar);
tbar = sqrt(Rbar/gbar);
rou0 = 1.225;
qbar = rou0*Vbar^2;

p = params_RLV();

auxdata.Rbar = Rbar;
auxdata.gbar = gbar;
auxdata.Vbar = Vbar;
auxdata.tbar = tbar;
auxdata.qbar = qbar;
auxdata.Sref = 25;
auxdata.m = 5000;
auxdata.alpha_deg = 20;
auxdata.CL = 0.5;
auxdata.CD = 0.05;
auxdata.F_CL = [];
auxdata.F_CD = [];
auxdata.X_HAC = p.X_HAC;
auxdata.Z_HAC = p.Z_HAC;
auxdata.R_HAC = p.R_HAC;

aero_csv = 'C:\Users\12090\Desktop\文献\X37B_static_aero_Ma0-25.csv';
if exist(aero_csv, 'file')
    T = readtable(aero_csv);
    Vn = T.Properties.VariableNames;
    Ma = T.(Vn{1});
    alpha_deg = T.(Vn{2});
    CL = T.(Vn{3});
    CD = T.(Vn{4});
    alpha_vec = (0:5:50)';
    Ma_vec = (0:25)';
    CL_mat = reshape(CL, numel(alpha_vec), numel(Ma_vec));
    CD_mat = reshape(CD, numel(alpha_vec), numel(Ma_vec));
    auxdata.F_CL = griddedInterpolant({alpha_vec, Ma_vec}, CL_mat, 'linear', 'linear');
    auxdata.F_CD = griddedInterpolant({alpha_vec, Ma_vec}, CD_mat, 'linear', 'linear');
end

% 边界
t0 = 0;
tfMax = 8000/tbar;
dt_floor = max(1e-3, 1/tbar);

% 使用经纬度转换后的 X-Z 平面坐标（在统一 X-Z-H 坐标系内）
xMin = -6000e3/Rbar; xMax = 6000e3/Rbar; x0 = p.X_reentry/Rbar;
zMin = -6000e3/Rbar; zMax = 6000e3/Rbar; z0 = p.Z_reentry/Rbar;
hMin = 8e3/Rbar; hMax = 140e3/Rbar; h0 = 125e3/Rbar;
VMin = 50/Vbar; VMax = 10000/Vbar; V0 = (25*340)/Vbar;
gammaMin = -89*D2R; gammaMax = 30*D2R; gamma0 = -10*D2R;
psiMin = -180*D2R; psiMax = 180*D2R; psi0 = 0;
muMin = -80*D2R; muMax = 80*D2R;

% 再入段终点（TAEM 交接点）目标区间
H_taem = p.H_TAEM_start;
hfLo = max(20e3, H_taem - 2e3)/Rbar;
hfHi = (H_taem + 2e3)/Rbar;
VfLo = 150/Vbar;
VfHi = 1200/Vbar;

nyMin = 0; nyMax = p.n_max;
qMin = 0; qMax = p.q_max/qbar;

bounds.phase(1).initialtime.lower = t0;
bounds.phase(1).initialtime.upper = t0;
bounds.phase(1).initialstate.lower = [x0, h0, z0, V0, gamma0, psi0];
bounds.phase(1).initialstate.upper = [x0, h0, z0, V0, gamma0, psi0];
bounds.phase(1).control.lower = muMin;
bounds.phase(1).control.upper = muMax;
bounds.phase(1).state.lower = [xMin, hMin, zMin, VMin, gammaMin, psiMin];
bounds.phase(1).state.upper = [xMax, hMax, zMax, VMax, gammaMax, psiMax];
bounds.phase(1).finaltime.lower = 50/tbar;
bounds.phase(1).finaltime.upper = tfMax;
bounds.phase(1).finalstate.lower = [xMin, hfLo, zMin, VfLo, gammaMin, psiMin];
bounds.phase(1).finalstate.upper = [xMax, hfHi, zMax, VfHi, gammaMax, psiMax];
bounds.phase(1).path.lower = [nyMin, qMin, 0];
bounds.phase(1).path.upper = [nyMax, qMax, (2500e3/Rbar)^2];

% ---------- 初值 ----------
tfGuess = 1000/tbar;
tfGuess = max(tfGuess, t0 + dt_floor);
guess.phase(1).time = gpops_enforce_strict_time([t0; t0 + 0.5*(tfGuess-t0); tfGuess]);
u = (guess.phase(1).time - t0) / max(tfGuess - t0, eps);

X_if = 55e3;
Z_if = 20e3;
H_if = H_taem;
V_if = 320;
gamma_if = -6*D2R;
psi_if = 20*D2R;

Xg = (1-u)*(x0*Rbar) + u*X_if;
Zg = (1-u)*(z0*Rbar) + u*Z_if;
Hg = (1-u)*(h0*Rbar) + u*H_if;
Vg = (1-u)*V0 + u*(V_if/Vbar);
gammag = (1-u)*gamma0 + u*gamma_if;
psig = (1-u)*psi0 + u*psi_if;
guess.phase(1).state = [Xg/Rbar, Hg/Rbar, Zg/Rbar, Vg, gammag, psig];
guess.phase(1).control = [-18; -14; -8]*D2R;


tic
setup.name = 'RLV-Reentry-Only';
setup.functions.continuous = @RLV_Continuous;
setup.functions.endpoint = @RLV_Endpoint_Reentry;
setup.bounds = bounds;
setup.guess = guess;
setup.auxdata = auxdata;
setup.nlp.solver = 'snopt';
setup.derivatives.supplier = 'sparseCD';
setup.derivatives.derivativelevel = 'second';
setup.scales.method = 'automatic-bounds';
setup.method = 'RPMintegration';
setup.mesh.method = 'hp1';
setup.mesh.tolerance = 1e-4;
setup.mesh.maxiteration = 6;
nMeshInt = 10;
setup.mesh.phase(1).fraction = (1/nMeshInt)*ones(1,nMeshInt);
setup.mesh.phase(1).colpoints = 4*ones(1,nMeshInt);

output = gpops2(setup);
solution = output.result.solution;
toc


X = solution.phase(1).state(:,1)*Rbar;
H = solution.phase(1).state(:,2)*Rbar;
Z = solution.phase(1).state(:,3)*Rbar;
V = solution.phase(1).state(:,4)*Vbar;
gamma = solution.phase(1).state(:,5)*R2D;
psi = solution.phase(1).state(:,6)*R2D;
mu = solution.phase(1).control(:,1)*R2D;
time = solution.phase(1).time*tbar;

[~,a,~,rho] = extended_atmosisa(H);
Ma = V./max(a,1);
alpha = repmat(auxdata.alpha_deg, size(Ma));
if ~isempty(auxdata.F_CL)
    CL = auxdata.F_CL(alpha, Ma);
    CD = auxdata.F_CD(alpha, Ma);
else
    CL = auxdata.CL + 0*Ma;
    CD = auxdata.CD + 0*Ma;
end
q = 0.5*rho.*V.^2;
L = q.*auxdata.Sref.*CL;
D = q.*auxdata.Sref.*CD;
mu_rad = solution.phase(1).control(:,1);
ny = (L.*cos(mu_rad))./(auxdata.m*gbar);
E = 0.5*V.^2 + gbar*H;

reentry = struct();
reentry.time = time;
reentry.X = X; reentry.Z = Z; reentry.H = H;
reentry.V = V; reentry.gamma = gamma; reentry.psi = psi; reentry.mu = mu;
reentry.q = q; reentry.ny = ny; reentry.E = E;
reentry.initial_state = [x0*Rbar, h0*Rbar, z0*Rbar, V0*Vbar, gamma0, psi0];
reentry.final_state = [X(end), H(end), Z(end), V(end), solution.phase(1).state(end,5), solution.phase(1).state(end,6)];
reentry.auxdata = auxdata;

save('reentry_result.mat', 'reentry', 'solution', 'output');

fprintf('\n[Reentry] 已保存结果: reentry_result.mat\n');
fprintf('[Reentry] t_f=%.1f s, H_f=%.2f km, V_f=%.1f m/s, X_f=%.1f km, Z_f=%.1f km\n', ...
    time(end), H(end)/1e3, V(end), X(end)/1e3, Z(end)/1e3);
fprintf('[Reentry] 初始点(局部): X0=%.1f km, Z0=%.1f km；落点: lat=%.3f deg, lon=%.3f deg\n', ...
    x0*Rbar/1e3, z0*Rbar/1e3, p.lat_runway_deg, p.lon_runway_deg);
d_hac = hypot(X(end)-p.X_HAC, Z(end)-p.Z_HAC);
d_run = hypot(X(end)-p.X_runway, Z(end)-p.Z_runway);
fprintf('[Reentry] 末端到HAC圆心距离=%.1f km（HAC半径=%.1f km），到跑道入口=%.1f km\n', ...
    d_hac/1e3, p.R_HAC/1e3, d_run/1e3);

fig1 = figure('Name','再入段优化结果');
subplot(2,2,1); plot(time,V,'LineWidth',1.4); grid on; xlabel('Time [s]'); ylabel('V [m/s]');
subplot(2,2,2); plot(time,H/1e3,'LineWidth',1.4); grid on; xlabel('Time [s]'); ylabel('H [km]');
subplot(2,2,3); plot(X/1e3,Z/1e3,'LineWidth',1.6); grid on; axis equal; xlabel('X [km]'); ylabel('Z [km]');
subplot(2,2,4); plot(time,mu,'LineWidth',1.4); grid on; xlabel('Time [s]'); ylabel('\mu [deg]');
saveas(fig1, 'reentry_overview.png');

fig2 = figure('Name','再入段约束与能量');
subplot(1,3,1); plot(time,ny,'LineWidth',1.4); hold on; yline(nyMax,'r--'); grid on; xlabel('Time [s]'); ylabel('n_y');
subplot(1,3,2); plot(time,q/1e3,'LineWidth',1.4); hold on; yline(p.q_max/1e3,'r--'); grid on; xlabel('Time [s]'); ylabel('q [kPa]');
subplot(1,3,3); plot(H/1e3,E/1e6,'LineWidth',1.4); grid on; xlabel('H [km]'); ylabel('E [MJ/kg]');
saveas(fig2, 'reentry_constraints_energy.png');

%再入段三维轨迹
fig3 = figure('Name', '再入段三维轨迹');
ax3 = axes('Parent', fig3);
hold(ax3, 'on');

% 蓝色地面投影（虚线）
plot3(ax3, X/1e3, Z/1e3, 0*H, '--', 'Color', [0.20 0.45 0.90], 'LineWidth', 1.4);
% 红色再入主轨迹
plot3(ax3, X/1e3, Z/1e3, H/1e3, 'Color', [0.85 0.2 0.2], 'LineWidth', 2.2);
% 黑色虚线“拼接轨迹”占位（单段时与主轨迹重合，保持图例样式一致）
plot3(ax3, X/1e3, Z/1e3, H/1e3, 'k--', 'LineWidth', 0.9);

% 黄色半透明包络
Xc = [X'; X'];
Zc = [Z'; Z'];
Hc = [H'; zeros(1, numel(H))];
surf(ax3, Xc/1e3, Zc/1e3, Hc/1e3, ...
    'FaceColor', [0.95 0.95 0.20], 'FaceAlpha', 0.23, 'EdgeColor', 'none');

% 起点与终点
plot3(ax3, X(1)/1e3, Z(1)/1e3, H(1)/1e3, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
plot3(ax3, X(end)/1e3, Z(end)/1e3, H(end)/1e3, 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 6);

xlabel(ax3, 'X (km)');
ylabel(ax3, 'Z (km)');
zlabel(ax3, 'H (km)');
title(ax3, '再入段三维轨迹');
grid(ax3, 'on');
axis(ax3, 'vis3d');
view(ax3, 48, 24);
zlim(ax3, [0, max(H)/1e3 + 8]);

xAll_km = [X(:); (p.X_HAC + p.R_HAC); (p.X_HAC - p.R_HAC)]/1e3;
zAll_km = [Z(:); (p.Z_HAC + p.R_HAC); (p.Z_HAC - p.R_HAC)]/1e3;
xPad = max(8, 0.08*max(range(xAll_km), 1));
zPad = max(8, 0.08*max(range(zAll_km), 1));
xlim(ax3, [min(xAll_km)-xPad, max(xAll_km)+xPad]);
ylim(ax3, [min(zAll_km)-zPad, max(zAll_km)+zPad]);
daspect(ax3, [1 1 0.35]);

legend(ax3, '地面投影', '再入段', '拼接轨迹', '轨迹包络', ...
    '再入起点', '终端点', 'Location', 'best');

rotate3d(fig3, 'on');
saveas(fig3, 'reentry_trajectory_3d.png');

function t = gpops_enforce_strict_time(t)
t = t(:);
sep = max(1e-9, max(abs(t)) * 1e-9);
for k = 2:numel(t)
    if t(k) <= t(k-1)
        t(k) = t(k-1) + sep;
    end
end
end
