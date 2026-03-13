%% AP1000 燃料元件轴向温度分布计算 (全流程)
clear; clc;

% 1. 物性插值句柄 (P = 15.51 MPa) 
X = [240, 250, 260, 270, 280, 290, 300, 310, 320, 330, 340, 350, 360, 370];
Y = [4.7571, 4.845, 4.9497, 5.0882, 5.2303, 5.4857, 5.737, 6.072, 6.5745, 7.2445, 8.1658, 9.5058, 13.986, 40.326]; % Cp (kJ/kg·K)
rho = [813.6, 799, 784, 767.9, 750.7, 732.3, 712.5, 691.1, 667.1, 640.2, 610.1, 574.4, 528.0, 450.5];
Kz = [62.797, 61.751, 60.472, 58.9603, 57.448, 55.820, 53.959, 52.331, 50.587, 48.377, 45.702, 43.028, 39.539, 33.724] * 1e-5; % kW/(m·K)
Pr = [0.87, 0.86, 0.87, 0.88, 0.90, 0.93, 0.97, 1.03, 1.11, 1.22, 1.39, 1.60, 2.35, 6.79];
mu = [114.81, 109.91, 105.98, 102.06, 98.135, 94.210, 91.265, 88.321, 85.377, 81.452, 77.526, 72.620, 66.732, 56.918] * 1e-6;

get_Cp = @(t) interp1(X, Y, t, 'linear', 'extrap');
get_rho = @(t) interp1(X, rho, t, 'linear', 'extrap');
get_Kz = @(t) interp1(X, Kz, t, 'linear', 'extrap');
get_Pr = @(t) interp1(X, Pr, t, 'linear', 'extrap');
get_mu = @(t) interp1(X, mu, t, 'linear', 'extrap');

% 2. 设计参数
Tin_core = 279.4; W = 0.28212; q_avg_surf = 627.361; 
FQN = 2.524; FRN = 1.085; FQE = 1.03;
dcs = 0.0095; dci = 0.00836; du = 0.00819; dz = 0.42672;
v = 4.771; De = 0.011778; 
kc = 0.0151; % 已确认单位: kW/(m·K)
ku = 0.0035; % 已确认单位: kW/(m·K)
hg = 5.678;  % kW/(m^2·K)
A = [0.52, 0.94, 1.12, 1.14, 1.18, 1.18, 1.12, 1.09, 1.09, 0.62];
maxA = max(A);

% 3. 循环计算
h_prev = 1228.60; Tout_last = Tin_core;
results = zeros(length(A), 7); % 存储结果用于绘图

fprintf('序号 | 出口水温 | 出口比焓 | 包壳外(℃) | 包壳内(℃) | 芯块表(℃) | 芯块中心(℃)\n');
fprintf('----------------------------------------------------------------------------\n');

for i = 1:length(A)
    Tin = Tout_last; Tout0 = Tin + 2; 
    while 1
        T_avg = (Tin + Tout0) / 2;
        Cp = get_Cp(T_avg);
        Tout = Tin + (q_avg_surf * FRN * A(i) * pi * dcs * dz) / (W * Cp);
        if abs(Tout - Tout0) < 0.0001, break; end
        Tout0 = Tout;
    end
    Tf_avg = (Tin + Tout) / 2;
    delta_h = get_Cp(Tf_avg) * (Tout - Tin);
    h_exit = h_prev + delta_h;
    
    % 局部传热计算 (使用局部最大热流密度校核安全性)
    qi_max = q_avg_surf * FQN * (A(i) / maxA) * FQE; 
    ql_max = qi_max * pi * dcs;                    
    
    Re = get_rho(Tf_avg) * v * De / get_mu(Tf_avg);
    Nu = 0.023 * (Re^0.8) * (get_Pr(Tf_avg)^0.4);
    h_local = Nu * get_Kz(Tf_avg) / De; 
    
    % 径向温度分布 (以出口水温为基准展示更符合直觉)
    Tcs = Tout + qi_max / h_local; 
    Tci = Tcs + ql_max * log(dcs/dci) / (2 * pi * kc); 
    Tu  = Tci + ql_max / (pi * ((du+dci)/2) * hg);
    T0  = Tu + ql_max / (4 * pi * ku);
    
    fprintf(' %2d  |  %6.2f  | %8.2f |  %6.2f  |  %6.2f  |  %6.2f  |  %8.2f\n', ...
            i, Tout, h_exit, Tcs, Tci, Tu, T0);
    
    results(i,:) = [i*0.1, Tout, h_exit, Tcs, Tci, Tu, T0];
    Tout_last = Tout; h_prev = h_exit;
end