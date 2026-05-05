clc;
clear; 
close all;


% 两阶段 TAEM 段 GPOPS 优化（捕获段 + HAC段）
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

% 初始状态优先使用再入段结果 
if exist('reentry_result.mat', 'file')
    S = load('reentry_result.mat', 'reentry');
    x0_m = S.reentry.final_state(1);
    h0_m = S.reentry.final_state(2);
    z0_m = S.reentry.final_state(3);
    V0_m = S.reentry.final_state(4);
    gamma0 = S.reentry.final_state(5);
    psi0 = S.reentry.final_state(6);
    fprintf('[TAEM] 使用 reentry_result.mat 末端状态作为初值。\n');
else
    x0_m = 55e3;
    h0_m = p.H_TAEM_start;
    z0_m = 20e3;
    V0_m = 320;
    gamma0 = -6*D2R;
    psi0 = 20*D2R;
    fprintf('[TAEM] 未找到 reentry_result.mat，使用默认 TAEM 初值。\n');
end

% ---------- 边界 ----------
t0 = 0;
tfMin = 100/tbar;
tfMax = 8000/tbar;
dt_floor = max(60/tbar, 1/tbar); 

xMin = -2000e3/Rbar; xMax = 2000e3/Rbar;
zMin = -2000e3/Rbar; zMax = 2000e3/Rbar;
hMin = 2e3/Rbar; hMax = 80e3/Rbar;
VMin = 50/Vbar; VMax = 8000/Vbar;
gammaMin = -89*D2R; gammaMax = 30*D2R;
psiMin = -180*D2R; psiMax = 180*D2R;
psiMinPhase2 = -10*pi; psiMaxPhase2 = 10*pi;
gammaMinPhase2 = -18*D2R;   % HAC 段限制过陡下滑，减小抖动
gammaMaxPhase2 = -1.0*D2R;  % HAC 段保持持续下滑，避免平飞
gammaFinalNominal = -4.5*D2R;
gammaFinalTol = 2.0*D2R;
muMin = -80*D2R; muMax = 80*D2R;

theta_end = pi/2;
Xf_target = auxdata.X_HAC + auxdata.R_HAC*cos(theta_end);
Zf_target = auxdata.Z_HAC + auxdata.R_HAC*sin(theta_end);
psiFinalNominal = theta_end + pi/2;
psiFinalTol = 15*D2R;

nyMin = 0; nyMax = p.n_max;
qMin = 0; qMax = p.q_max/qbar;
hacR2 = (auxdata.R_HAC/Rbar)^2;
hacTol = (0.6e3/Rbar)^2;

% 捕获段结束点初值放在 HAC圆柱上
theta_if = atan2(z0_m - auxdata.Z_HAC, x0_m - auxdata.X_HAC);
X_if = auxdata.X_HAC + auxdata.R_HAC*cos(theta_if);
Z_if = auxdata.Z_HAC + auxdata.R_HAC*sin(theta_if);
H_if = min(max(h0_m - 5e3, 8e3), 25e3);
V_if_m = min(max(V0_m - 60, 140), 320);
gamma_if = -6*D2R;
psi_if = theta_if + pi/2;

% -------- phase1: Capture 段（从再入末端捕获到 HAC 圆柱）--------
bounds.phase(1).initialtime.lower = t0;
bounds.phase(1).initialtime.upper = t0;
bounds.phase(1).initialstate.lower = [x0_m/Rbar, h0_m/Rbar, z0_m/Rbar, V0_m/Vbar, gamma0, psi0];
bounds.phase(1).initialstate.upper = [x0_m/Rbar, h0_m/Rbar, z0_m/Rbar, V0_m/Vbar, gamma0, psi0];
bounds.phase(1).control.lower = muMin;
bounds.phase(1).control.upper = muMax;
bounds.phase(1).state.lower = [xMin, hMin, zMin, VMin, gammaMin, psiMin];
bounds.phase(1).state.upper = [xMax, hMax, zMax, VMax, gammaMax, psiMax];
bounds.phase(1).finaltime.lower = 60/tbar;
bounds.phase(1).finaltime.upper = tfMax;
bounds.phase(1).finalstate.lower = [xMin, 6e3/Rbar, zMin, 120/Vbar, gammaMinPhase2, psiMin];
bounds.phase(1).finalstate.upper = [xMax, 28e3/Rbar, zMax, 450/Vbar, gammaMaxPhase2, psiMax];
bounds.phase(1).path.lower = [nyMin, qMin, 0];
bounds.phase(1).path.upper = [nyMax, qMax, (2500e3/Rbar)^2];

%phase2: HAC 段硬约束贴近 HAC 圆柱
bounds.phase(2).initialtime.lower = 60/tbar;
bounds.phase(2).initialtime.upper = tfMax;
bounds.phase(2).initialstate.lower = [xMin, hMin, zMin, VMin, gammaMin, psiMin];
bounds.phase(2).initialstate.upper = [xMax, hMax, zMax, VMax, gammaMax, psiMax];
bounds.phase(2).control.lower = muMin;
bounds.phase(2).control.upper = muMax;
bounds.phase(2).state.lower = [xMin, hMin, zMin, VMin, gammaMinPhase2, psiMinPhase2];
bounds.phase(2).state.upper = [xMax, hMax, zMax, VMax, gammaMaxPhase2, psiMaxPhase2];
bounds.phase(2).finaltime.lower = tfMin;
bounds.phase(2).finaltime.upper = tfMax;
bounds.phase(2).finalstate.lower = [Xf_target/Rbar, 0/Rbar, Zf_target/Rbar, 80/Vbar, gammaFinalNominal-gammaFinalTol, psiFinalNominal-psiFinalTol];
bounds.phase(2).finalstate.upper = [Xf_target/Rbar, 16e3/Rbar, Zf_target/Rbar, 190/Vbar, gammaFinalNominal+gammaFinalTol, psiFinalNominal+psiFinalTol];
bounds.phase(2).path.lower = [nyMin, qMin, max(hacR2-hacTol,0)];
bounds.phase(2).path.upper = [nyMax, qMax, hacR2+hacTol];

% 两阶段连接 + 第二阶段最小时长
bounds.eventgroup(1).lower = zeros(1,7);
bounds.eventgroup(1).upper = zeros(1,7);
bounds.eventgroup(2).lower = dt_floor;
bounds.eventgroup(2).upper = tfMax;

% 初值猜测
tf1Guess = 320/tbar;
tf2Guess = 900/tbar;
tf1Guess = max(tf1Guess, t0 + dt_floor);
tf2Guess = max(tf2Guess, tf1Guess + dt_floor);

guess.phase(1).time = gpops_enforce_strict_time([t0; t0 + 0.5*(tf1Guess-t0); tf1Guess]);
u1 = (guess.phase(1).time - t0) / max(tf1Guess - t0, eps);
Xg1 = (1-u1)*x0_m + u1*X_if;
Zg1 = (1-u1)*z0_m + u1*Z_if;
Hg1 = (1-u1)*h0_m + u1*H_if;
Vg1 = (1-u1)*(V0_m/Vbar) + u1*(V_if_m/Vbar);
gammag1 = (1-u1)*gamma0 + u1*gamma_if;
psig1 = (1-u1)*psi0 + u1*psi_if;
guess.phase(1).state = [Xg1/Rbar, Hg1/Rbar, Zg1/Rbar, Vg1, gammag1, psig1];
guess.phase(1).control = [8; 15; 22]*D2R;

th2 = [theta_if; theta_if + pi/4; theta_end];
X2 = auxdata.X_HAC + auxdata.R_HAC*cos(th2);
Z2 = auxdata.Z_HAC + auxdata.R_HAC*sin(th2);
H2 = [H_if; max(6e3, 0.65*H_if); 2e3];
V2_m = [V_if_m; max(130, 0.75*V_if_m); 105];
gamma2 = [gamma_if; -7*D2R; -7.5*D2R];
psi2 = [psi_if; th2(2)+pi/2; psiFinalNominal];
guess.phase(2).time = gpops_enforce_strict_time([tf1Guess; tf1Guess + 0.5*(tf2Guess-tf1Guess); tf2Guess]);
guess.phase(2).state = [X2/Rbar, H2/Rbar, Z2/Rbar, V2_m/Vbar, gamma2, psi2];
guess.phase(2).control = [12; 20; 26]*D2R;

% ---------- 求解 ----------
tic
setup.name = 'RLV-TAEM-TwoPhase-HAC';
setup.functions.continuous = @RLV_Continuous;
setup.functions.endpoint = @RLV_Endpoint_TAEM;
setup.bounds = bounds;
setup.guess = guess;
setup.auxdata = auxdata;
setup.nlp.solver = 'snopt';
setup.derivatives.supplier = 'sparseCD';
setup.derivatives.derivativelevel = 'second';
setup.scales.method = 'automatic-bounds';
setup.method = 'RPMintegration';
setup.mesh.method = 'hp1';
setup.mesh.tolerance = 5e-5;
setup.mesh.maxiteration = 14;
nMeshInt = 10;
setup.mesh.phase(1).fraction = (1/nMeshInt)*ones(1,nMeshInt);
setup.mesh.phase(1).colpoints = 4*ones(1,nMeshInt);
setup.mesh.phase(2).fraction = (1/nMeshInt)*ones(1,nMeshInt);
setup.mesh.phase(2).colpoints = 4*ones(1,nMeshInt);

output = gpops2(setup);
solution = output.result.solution;
toc

X1 = solution.phase(1).state(:,1)*Rbar;
H1 = solution.phase(1).state(:,2)*Rbar;
Z1 = solution.phase(1).state(:,3)*Rbar;
V1 = solution.phase(1).state(:,4)*Vbar;
gamma1 = solution.phase(1).state(:,5)*R2D;
psi1 = solution.phase(1).state(:,6)*R2D;
mu1 = solution.phase(1).control(:,1)*R2D;
time1 = solution.phase(1).time*tbar;

X2 = solution.phase(2).state(:,1)*Rbar;
H2 = solution.phase(2).state(:,2)*Rbar;
Z2 = solution.phase(2).state(:,3)*Rbar;
V2 = solution.phase(2).state(:,4)*Vbar;
gamma2 = solution.phase(2).state(:,5)*R2D;
psi2 = solution.phase(2).state(:,6)*R2D;
mu2 = solution.phase(2).control(:,1)*R2D;
time2 = solution.phase(2).time*tbar;

X = [X1; X2];
H = [H1; H2];
Z = [Z1; Z2];
V = [V1; V2];
gamma = [gamma1; gamma2];
psi = [psi1; psi2];
mu = [mu1; mu2];
time = [time1; time2];
E = 0.5*V.^2 + gbar*H;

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
ny = (L.*cosd(mu))/(auxdata.m*gbar);

dist_hac = hypot(X - auxdata.X_HAC, Z - auxdata.Z_HAC);
hac_err = dist_hac - auxdata.R_HAC;
dist_hac_p2 = hypot(X2 - auxdata.X_HAC, Z2 - auxdata.Z_HAC);
hac_err_p2 = dist_hac_p2 - auxdata.R_HAC;

taem = struct();
taem.time = time;
taem.X = X; taem.Z = Z; taem.H = H;
taem.V = V; taem.gamma = gamma; taem.psi = psi; taem.mu = mu;
taem.q = q; taem.ny = ny; taem.E = E;
taem.phaseBreakIndex = numel(time1);
taem.auxdata = auxdata;
save('taem_result.mat', 'taem', 'solution', 'output');

fprintf('\n[TAEM] 已保存结果: taem_result.mat\n');
fprintf('[TAEM] t_f=%.1f s, H_f=%.2f km, V_f=%.1f m/s, X_f=%.1f km, Z_f=%.1f km\n', ...
    time(end), H(end)/1e3, V(end), X(end)/1e3, Z(end)/1e3);
fprintf('[TAEM] phase1=%.1f s, phase2=%.1f s\n', time1(end)-time1(1), time2(end)-time2(1));
fprintf('[TAEM] HAC半径误差(全程): [%.2f, %.2f] km, 末端 %.2f km\n', ...
    min(hac_err)/1e3, max(hac_err)/1e3, hac_err(end)/1e3);
fprintf('[TAEM] HAC半径误差(phase2): [%.3f, %.3f] km\n', ...
    min(hac_err_p2)/1e3, max(hac_err_p2)/1e3);
conn_time = time2(1) - time1(end);
conn_state = [X2(1)-X1(end), H2(1)-H1(end), Z2(1)-Z1(end), ...
    V2(1)-V1(end), gamma2(1)-gamma1(end), psi2(1)-psi1(end)];
ps1r = solution.phase(1).state(end,6);
ps2r = solution.phase(2).state(1,6);
dps_wr = atan2(sin(ps2r - ps1r), cos(ps2r - ps1r)) * R2D;
fprintf('[TAEM] 相位连接残差: dt=%.6f s, dX=%.3f m, dH=%.3f m, dZ=%.3f m, dV=%.4f m/s, dGamma=%.5f deg, dPsi(原始)=%.4f deg, dPsi(主值)=%.5f deg\n', ...
    conn_time, conn_state(1), conn_state(2), conn_state(3), conn_state(4), conn_state(5), conn_state(6), dps_wr);
if max(abs([conn_state(1:3); conn_state(4)])) > 1e-1 || abs(dps_wr) > 0.1
    fprintf('[TAEM] 警告: 界面残差或 SNOPT 约束违反仍大，多相在几何上会「断开」；可检查 output.result 可行性与加严 mesh。\n');
end

% ---------- TAEM 能量走廊 ----------
corridor = compute_taem_energy_corridor(H, auxdata, p);
save('taem_energy_corridor.mat', 'corridor');

fig1 = figure('Name','TAEM 优化结果');
subplot(2,2,1); plot(time,V,'LineWidth',1.4); grid on; xlabel('Time [s]'); ylabel('V [m/s]');
subplot(2,2,2); plot(time,H/1e3,'LineWidth',1.4); grid on; xlabel('Time [s]'); ylabel('H [km]');
subplot(2,2,3); plot(X1/1e3,Z1/1e3,'LineWidth',1.6); hold on; plot(X2/1e3,Z2/1e3,'LineWidth',1.6); grid on; axis equal; xlabel('X [km]'); ylabel('Z [km]');
subplot(2,2,4); plot(time,mu,'LineWidth',1.4); grid on; xlabel('Time [s]'); ylabel('\mu [deg]');
saveas(fig1, 'taem_overview.png');

fig2 = figure('Name','TAEM 能量走廊 (E-H)');
plot(H/1e3, E/1e6, 'r-', 'LineWidth', 1.8); hold on;
plot(corridor.H/1e3, corridor.E_low/1e6, 'b--', 'LineWidth', 1.2);
plot(corridor.H/1e3, corridor.E_high/1e6, 'k--', 'LineWidth', 1.2);
set(gca, 'XDir', 'reverse');
grid on;
xlabel('H [km]');
ylabel('E [MJ/kg]');
legend('优化轨迹', '能量下边界', '能量上边界', 'Location', 'best');
title('TAEM 能量走廊');
saveas(fig2, 'taem_energy_corridor.png');

fig3 = figure('Name','TAEM 约束');
subplot(1,2,1); plot(time,ny,'LineWidth',1.4); hold on; yline(nyMax,'r--'); grid on; xlabel('Time [s]'); ylabel('n_y');
subplot(1,2,2); plot(time,q/1e3,'LineWidth',1.4); hold on; yline(p.q_max/1e3,'r--'); grid on; xlabel('Time [s]'); ylabel('q [kPa]');
saveas(fig3, 'taem_constraints.png');

% ---------- TAEM 段单独三维轨迹 ----------
fig4 = figure('Name', 'TAEM 三维轨迹（单段）');
ax4 = axes('Parent', fig4);
hold(ax4, 'on');

% 地面投影
hProj = plot3(ax4, X/1e3, Z/1e3, 0*H, '--', 'Color', [0.20 0.45 0.90], 'LineWidth', 1.4);

hStitch1 = plot3(ax4, X1/1e3, Z1/1e3, H1/1e3, '--', 'Color', [0.15 0.15 0.15], 'LineWidth', 0.8);
hStitch2 = plot3(ax4, X2/1e3, Z2/1e3, H2/1e3, '--', 'Color', [0.15 0.15 0.15], 'LineWidth', 0.8);
hP1 = plot3(ax4, X1/1e3, Z1/1e3, H1/1e3, 'Color', [0.85 0.2 0.2], 'LineWidth', 2.2);
hP2 = plot3(ax4, X2/1e3, Z2/1e3, H2/1e3, 'Color', [0.2 0.35 0.9], 'LineWidth', 2.2);

% 轨迹包络
Xc = [X'; X'];
Zc = [Z'; Z'];
Hc = [H'; zeros(1, numel(H))];
surf(ax4, Xc/1e3, Zc/1e3, Hc/1e3, ...
    'FaceColor', [0.95 0.95 0.20], 'FaceAlpha', 0.23, 'EdgeColor', 'none');
hEnv = patch(nan, nan, [0.95 0.95 0.20], 'FaceAlpha', 0.23, 'EdgeColor', 'none', 'Parent', ax4);

% 关键点
idx_break = numel(X1);
hStart = plot3(ax4, X(1)/1e3, Z(1)/1e3, H(1)/1e3, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
hBreak = plot3(ax4, X(idx_break)/1e3, Z(idx_break)/1e3, H(idx_break)/1e3, 'mo', 'MarkerFaceColor', 'm', 'MarkerSize', 6);
hEnd = plot3(ax4, X(end)/1e3, Z(end)/1e3, H(end)/1e3, 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 6);

% HAC 圆柱
th = linspace(0, 2*pi, 220);
Htop = max(H);
hCyl = plot3(ax4, (auxdata.X_HAC + auxdata.R_HAC*cos(th))/1e3, (auxdata.Z_HAC + auxdata.R_HAC*sin(th))/1e3, 0*th, 'k--', 'LineWidth', 0.8);
plot3(ax4, (auxdata.X_HAC + auxdata.R_HAC*cos(th))/1e3, (auxdata.Z_HAC + auxdata.R_HAC*sin(th))/1e3, (Htop/1e3)*ones(size(th)), 'k--', 'LineWidth', 0.8);
for ang = [0, pi/2, pi, 3*pi/2]
    xv = auxdata.X_HAC + auxdata.R_HAC*cos(ang);
    zv = auxdata.Z_HAC + auxdata.R_HAC*sin(ang);
    plot3(ax4, [xv xv]/1e3, [zv zv]/1e3, [0 Htop]/1e3, 'k--', 'LineWidth', 0.7);
end

xlabel(ax4, 'X (km)');
ylabel(ax4, 'Z (km)');
zlabel(ax4, 'H (km)');
title(ax4, 'TAEM 三维轨迹（单段）');
grid(ax4, 'on');
axis(ax4, 'vis3d');
view(ax4, 48, 24);
zlim(ax4, [0, max(H)/1e3 + 8]);

xAll_km = [X(:); (auxdata.X_HAC + auxdata.R_HAC); (auxdata.X_HAC - auxdata.R_HAC)]/1e3;
zAll_km = [Z(:); (auxdata.Z_HAC + auxdata.R_HAC); (auxdata.Z_HAC - auxdata.R_HAC)]/1e3;
xPad = max(8, 0.08*max(range(xAll_km), 1));
zPad = max(8, 0.08*max(range(zAll_km), 1));
xlim(ax4, [min(xAll_km)-xPad, max(xAll_km)+xPad]);
ylim(ax4, [min(zAll_km)-zPad, max(zAll_km)+zPad]);
daspect(ax4, [1 1 0.35]);
legend(ax4, [hProj, hP1, hP2, hStitch1, hEnv, hStart, hBreak, hEnd, hCyl], ...
    {'地面投影', 'TAEM phase1', 'TAEM phase2', '拼接轨迹', '轨迹包络', ...
    'TAEM起点', '段间拼接点', '终端点', 'HAC圆柱'}, 'Location', 'best');
rotate3d(fig4, 'on');
saveas(fig4, 'taem_trajectory_3d.png');

% 拼接三维轨迹
if exist('reentry_result.mat', 'file')
    plot_stitched_trajectory('reentry_result.mat', 'taem_result.mat');
else
    fprintf('[Stitched] 未检测到 reentry_result.mat，跳过拼接轨迹绘制。\n');
end

% 自动生成着陆段轨迹
try
    run('RLV_Landing_Main.m');
catch ME
    fprintf('[Landing] 着陆段生成失败: %s\n', ME.message);
end

function t = gpops_enforce_strict_time(t)
t = t(:);
sep = max(1e-9, max(abs(t)) * 1e-9);
for k = 2:numel(t)
    if t(k) <= t(k-1)
        t(k) = t(k-1) + sep;
    end
end
end
