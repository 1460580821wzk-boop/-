
clear; clc;

% 1. 设计参数
p = 15.51e6;             % 压力 (Pa)
q_avg_surf = 627.361e3;  % 平均热流密度 (W/m^2)
FQN = 2.524; FRN = 1.085; FQE = 1.03;
dcs = 0.0095; De = 11.78e-3;
pitch = 0.0126;
Ac = pitch^2 - pi*dcs^2/4;
Pw = pi*dcs;
Dh = 4 * Ac / Pw;

% 2. 数组化输入数据 (严格匹配你的表格和热工参数)
% 序号: 1 到 10
relative_height = 0.1:0.1:1.0;

% 每一个控制体出口的比焓 h(z) [单位: J/kg] (由你提供的表格数据得出)
h_array = [1244.58, 1273.46, 1307.88, 1342.91, 1379.17, 1415.42, 1449.84, 1483.33, 1516.83, 1535.88] * 1e3;

% 每一个控制体对应的饱和比焓 hfs [单位: J/kg]
% 注意：即使压力恒定，表格计算中常因物性库微差或局部修正导致数值有变
hfs_array = [1618.5, 1618.5, 1618.5, 1618.5, 1618.5, 1618.5, 1618.5, 1618.5, 1618.5, 1618.5] * 1e3;

% 每一个控制体对应的汽化潜热 hfg [单位: J/kg]
hfg_array = [938.2, 938.2, 938.2, 938.2, 938.2, 938.2, 938.2, 938.2, 938.2, 938.2] * 1e3;

% 轴向功率分布 phi(z) = A(i)/max(A)
A = [0.52, 0.94, 1.12, 1.14, 1.18, 1.18, 1.12, 1.09, 1.09, 0.62];
maxA = max(A);

% 进口参数 (用于 term5 的亚冷度计算)
hf_in = 1228.60e3; 

% 3. 循环计算 DNBR
G_local = 3210.286; 

fprintf('序号 | 相对高度 | 局部比焓(kJ/kg) | 平衡含汽率xe |   DNBR\n');
fprintf('------------------------------------------------------------\n');

for i = 1:10
    % 从数组中提取当前控制体的物性参数
    h_current = h_array(i);
    hfs_current = hfs_array(i);
    hfg_current = hfg_array(i);
    
    % 计算当前段的平衡含汽率 xe
    xe = (h_current - hfs_current) / hfg_current;
    
    % 局部热流密度 (分母)
    qi_local = q_avg_surf * FQN * (A(i) / maxA) * FQE;
    
    % --- W-3 公式 (保持你辛苦改好的结构) ---
    term1 = (2.022 - 6.238e-8 * p) + (0.1722 - 1.43e-8 * p) * exp((18.177 - 5.987e-7 * p) * xe);
    term2 = (0.1484 - 1.596 * xe + 0.1729 * xe * abs(xe)) * 737.64 * G_local / 1e6 + 1.037;
    term3 = (1.157 - 0.869 * xe);
    term4 = (0.2664 + 0.8357 * exp(-124 * De));
    term5 = (0.8258 + 0.341e-6 * (hfs_current - hf_in)); 
    
    q_DNB_eu = 3.154e6 * (term1 * term2 * term3 * term4 * term5);
    
    % 修正因子
    Fg = 1 + 0.6144 * 3.6 * G_local / 100000;
    Fc = 1 - (1 - De/Dh) * (13.76 - 1.372*exp(1.78*xe) - 5.15*(3.6*G_local/1e3)^0.0535 - 0.01796*(p/1e6)^0.14 - 12.6*Dh^0.107);
    
    q_DNB = q_DNB_eu * Fg * Fc;
    DNBR = q_DNB / qi_local;
    
    fprintf(' %2d  |   %3.1f    |    %8.2f     |   %7.4f   |  %6.3f\n', ...
            i, relative_height(i), h_current/1e3, xe, DNBR);
end