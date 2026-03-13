% 1. 物性数据
X = [240, 250, 260, 270, 280, 290, 300, 310, 320, 330, 340, 350, 360, 370];
Y = [4.7571, 4.845, 4.9497, 5.0882, 5.2303, 5.4857, 5.737, 6.072, 6.5745, 7.2445, 8.1658, 9.5058, 13.986, 40.326];
get_Cp_interp = @(t_avg) interp1(X, Y, t_avg, 'linear', 'extrap');

% 2. 输入参数 (完全对标你的平均管代码)
Tin_core = 279.4;
Fa = 0.974;
Nt = 3400000; % 总功率 (kW)
W = 14314;    % 总质量流量 (kg/s)
Zeta = 0.059; % 旁路流量份额
W_eff = W * (1 - Zeta); % 有效流量

% 轴向功率分布 (10段)
A = [0.52, 0.94, 1.12, 1.14, 1.18, 1.18, 1.12, 1.09, 1.09, 0.62];

% 3. 逐段计算
Tout_prev = Tin_core;
h_in_core = 1228.60; % 279.4度下的初始比焓 (kJ/kg)
h_prev = h_in_core;

for i = 1:10
    Tin_seg = Tout_prev;
    Tout0 = Tin_seg + 2; 
    
    % 该段吸收的热量 Q_seg
    Q_seg = (Fa * Nt * (A(i)/10)); 
    
    % 迭代求解该段出口温度
    error = 1;
    while error > 0.0001
        T_avg = (Tin_seg + Tout0) / 2;
        Cp_avg = get_Cp_interp(T_avg);
        Tout = Tin_seg + Q_seg / (W_eff * Cp_avg);
        error = abs(Tout - Tout0);
        Tout0 = Tout;
    end
    
    % 计算焓 (Enthalpy)
    % 该段焓升 = Cp_avg * (Tout - Tin_seg)
    delta_h = Cp_avg * (Tout - Tin_seg);
    h_exit = h_prev + delta_h;
    
    % 存储与显示
    fprintf('第%2d段: 入口温%6.2f, 出口温%6.2f, 该段焓升%6.2f, 出口比焓%8.2f\n', ...
            i, Tin_seg, Tout, delta_h, h_exit);
    
    Tout_prev = Tout;
    h_prev = h_exit;
end