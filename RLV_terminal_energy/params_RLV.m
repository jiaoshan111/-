function p = params_RLV()
p = struct();

p.g0 = 9.80665;
p.g = p.g0;

% 地球自转球坐标动力学用
p.R_earth = 6378140;           % m 地球平均半径
p.Omega_earth = 7.2921159e-5; % rad/s 地球自转角速度
p.mu_earth = p.g0 * p.R_earth^2; % m^3/s^2 地心引力常数 μ

p.m = 5000;% kg
p.S = 25;% m^2
p.Sref = p.S;

p.alpha_deg = 20;
p.CL = 0.5;
p.CD = 0.05;
p.F_CL = [];
p.F_CD = [];

p.V_f_des = 100;% m/s

p.q_max = 50e3;% Pa
p.n_max = 2.5;% g

% 热流经验模型: Qdot = k_Q * sqrt(rho) * V^3.15
p.k_Q = 1.83e-4;
p.Qdot_max = 1.0e7;% W/m^2

p.mu_max = deg2rad(80);
p.mu_min = -p.mu_max;

% 末端能量管理HAC与航程比能量（几何参数在下方“地理坐标设定”中定义）

% 航程比能量判据：E/s_go 与标称值比较，决定是否 S 转弯耗能
% 比能 E = 0.5*V^2 + g*H，剩余航程 s_go = 到 HAC 圆心或目标点的距离；；若 E/s_go > 标称比例 → 多余能量，用 S 转弯耗能；否则直飞
p.L_D_nom = 10;   % 标称 L/D，用于标称航程估计 s_nom ≈ E/(g*L_D_nom)
% 进入 HAC 段判据：当到 HAC 圆心距离 <= R_HAC 时进入圆柱段
p.HAC_entry_tol = 0.02; %距离在 R_HAC*(1±tol)内认为在圆柱上

% 航程比能量
% ratio_high > 1 表示能量偏多，需要 S 转弯；ratio_low < 1 表示能量偏少，直飞
p.range_energy_ratio_high = 1.15;  %高于此认为多余能量，启用 S 转弯
p.range_energy_ratio_low  = 0.90;  %低于此认为能量不足，直飞省能

% HAC 圆柱绕飞方向：+1 逆时针（左转），-1 顺时针（右转）
p.HAC_turn_dir = 1;
p.mu_capture_max = deg2rad(50); % 捕获段最大滚转角（避免过激横向机动）

%S转弯段参数
p.mu_S_fixed = deg2rad(35);
% 若上层参数将滚转角上限调得更小，确保不超过物理约束
p.mu_S_fixed = min(max(p.mu_S_fixed, p.mu_min), p.mu_max);

% TAEM参数（S转弯/捕获/HAC/预备着陆
p.H_TAEM_start = 30e3;% TEP：高度降到该值认为进入 TAEM（m）

% 地理坐标设定（单位：deg）
% 再入点：北纬西jing
p.lat_reentry_deg = 30.0;
p.lon_reentry_deg = -120.6;
% 落点：北纬、西经
p.lat_runway_deg = 34.7;
p.lon_runway_deg = -120.6;

% HAC 圆柱参数：半径 4.5 km；圆心相对跑道在 X-Z 平面偏移
p.R_HAC = 4.5e3;   % HAC 圆柱半径（m）
p.hac_center_offset_north = 6e3;  % 圆心相对跑道 X 方向偏移（m）
p.hac_center_offset_east = 0;     % 圆心相对跑道 Z 方向偏移（m）

% 经纬度先转换到球面直角坐标，再映射到 X-Z 平面
% 这里采用地心球坐标到直角坐标的形式：
% X = r*cos(lat)*cos(lon), Y = r*sin(lat), Z = r*cos(lat)*sin(lon)
% 后续轨迹仅在 X-Z-H 坐标系内使用 X、Z（水平方向）与 H（高度）
lat_re = deg2rad(p.lat_reentry_deg);
lon_re = deg2rad(p.lon_reentry_deg);
lat_rw = deg2rad(p.lat_runway_deg);
lon_rw = deg2rad(p.lon_runway_deg);

p.X_reentry = p.R_earth * cos(lat_re) * cos(lon_re); % 再入点 X（m）
p.Z_reentry = p.R_earth * cos(lat_re) * sin(lon_re); % 再入点 Z（m）
p.X_runway  = p.R_earth * cos(lat_rw) * cos(lon_rw); % 跑道点 X（m）
p.Z_runway  = p.R_earth * cos(lat_rw) * sin(lon_rw); % 跑道点 Z（m）
p.X_HAC = p.X_runway + p.hac_center_offset_north; % HAC 圆心 X
p.Z_HAC = p.Z_runway + p.hac_center_offset_east;  % HAC 圆心 Z

p.NEP_capture_radius = 3e3; % 认为到达 NEP 的距离阈值（m）
p.prefinal_alt = 8e3;% 预备着陆段触发高度阈值（m）
p.prefinal_dist = 25e3;% 预备着陆段触发距离阈值（m）
p.S_turn_switch_dt = 22;% S 转弯左右切换时间（s）
p.k_psi_track = 1.8;% 航向误差到滚转角比例
p.k_radius_track = 0.6;% HAC 半径保持修正系数
p.k_cross_track = 0.003;% 标称轨迹横向偏差反馈系数
p.nominal_lookahead = 4000; % 标称轨迹前视距离（m）
end
