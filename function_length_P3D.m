function [W, Lf1, x_arr, q_arr, W_arr,H_arr, P_drop,nSeg,A] = function_length_P3D(Q, t_sec,Ep,v, c, Sp, U_f, d1, d2, Wi,B,target_L)
% 目标:
%   1) 利用 Carter+PKN 迭代，得到收敛的根部宽度 (W) 和裂缝半长 (Lf)。
%   2) 迭代结束后，根据公式(16)和(17)计算裂缝沿程的流量分布 q(x) 和宽度分布 W(x)。
%   3) 采用简化的达西公式计算裂缝内的压降 P_drop。
%
% 输入:
%   Q     : 注入流量 (m^3/s) —— 请确保主函数中 Q 已转换为 SI 单位
%   t     : 施工时间 (min) —— 本函数内部将转换为秒
%   v     : 泊松比
%   c     : 滤失系数 (m/√s) —— 已转换为 SI 单位
%   Sp    : 初滤失量 (m^3/m^2)
%   U_f   : 压裂液黏度 (Pa·s)
%   d1,d2 : 裂缝穿透高度 (m)
%   Wi    : 初始猜测宽度 (m)
%
% 输出:
%   W       : 收敛后的根部宽度 (m)
%   Lf      : 收敛后的裂缝半长 (m)
%   x_arr   : 分段中心点坐标 (m)
%   q_arr   : 分段流量分布 (m^3/s)
%   W_arr   : 分段宽度分布 (m) —— 最后一个点强制为 0
%   P_drop  : 根据达西公式计算的裂缝内总压降 (Pa)
max_iter = 100;    % 最大二分迭代次数    
tol  = 0.001;  % 迭代收敛阈值
h1 = 5; h2 = 5;  % 固定的上、下覆地层厚度
Hf = h1 + h2 + d1 + d2;
vol_tol = 0.05;    % 体积误差阈值 (1%) 
% 三层厚度和杨氏模量（E单位为 Pa）
% h_layers = [22, 5, 23];
% E = [50e9, 52e9, 55e9];  % Pa
% Ep = sum(h_layers .* E) / sum(h_layers);
% --- Carter+PKN 迭代部分 ---
for i = 1:5000
    xi = 2*c*sqrt(pi*t_sec)/Wi;
    y  = 1/(1+0.3275911*xi);
    % Carter 近似 exp(x^2)*erfc(x)
    poly_y = @(yy) 0.254829592*yy - 0.284496736*yy^2 + 1.42143741*yy^3 ...
                   - 1.453152027*yy^4 + 1.061405429*yy^5;
    poly_value = poly_y(y);
    % A(t) 公式
    A = Q*(Wi+2*Sp)/(4*pi*c^2)*(poly_value + 2*xi/sqrt(pi) - 1);
    Lf_current = A/(2*Hf);
  
    % (15)式 PKN 宽度；注意保证表达式中括号正确
    % 请注意这里保证 (1-v^2) 与 U_f, Q, Lf_current 都相乘
    value = 2 * (1 - v^2) * U_f * Q * Lf_current;
    W_new =2.52 * ( value / Ep )^(0.25);
    
    if abs(W_new - Wi) < tol
        Wi = W_new;
        break;
    end
    Wi = W_new;
end

% 最终收敛结果
W  = Wi*0.01;          % 根部宽度
% volume_error = inf;
% 二分法迭代
if target_L==0
    Lf1 = Lf_current ;  % 裂缝半长
else
    Lf1 = target_L ;  % 裂缝半长
end
for iter = 1:max_iter
    % PKN宽度计算
%     W = 2.52 * ((1-v^2)*U_f*Q*Lf1/Ep)^(0.25);
 

        nSeg=ceil(Lf1-1);
         [x_arr, W_arr, H_arr] = calculate_discrete_profile(Lf1, W, Hf);
            V_model = trapz(x_arr, W_arr .* H_arr);

    % 计算离散体积
%     [x_arr, W_arr, H_arr] = calculate_discrete_profile(Lf_current, W, Hf);
%     V_model = trapz(x_arr, W_arr .* H_arr);
    
    % 计算PKN理论体积
    V_PKN = (pi/5) * W * Hf * Lf1;
    
    % 计算体积误差
    volume_error = abs(V_model - V_PKN)/V_PKN;
    
    % 收敛检查
    if volume_error < vol_tol
        break;
    end
    
%     % 调整二分区间
%     if V_model < V_PKN
%         Lf_low = Lf_inc;
%     else
%         Lf_high = Lf_inc;
%     end
%     Lf_inc = (Lf_low + Lf_high)/2;
 end

% 计算流量分布和压降
[q_arr, P_drop] = calculate_flow_profile(x_arr, W_arr, H_arr, Q, U_f, B, Hf);

% 子函数：计算离散剖面
function [x_arr, W_arr, H_arr] = calculate_discrete_profile(Lf, W_max, Hf)
%     nSeg = 149;
    x_arr = linspace(0, Lf, nSeg+1);
    W_arr = zeros(size(x_arr));
    H_arr = zeros(size(x_arr));
    
    for k = 1:length(x_arr)
        ratio = x_arr(k)/Lf;
        factor = ratio*asin(ratio) + sqrt(max(0,1-ratio^2)) - (pi/2)*ratio;
        W_arr(k) = W_max * factor^0.25;
        H_arr(k) = Hf * sqrt(1 - ratio^2);
    end
    W_arr(end) = 0;
    H_arr(end) = 0;
end

% 子函数：计算流量和压降
function [q_arr, P_drop] = calculate_flow_profile(x_arr, W_arr, H_arr, Q, U_f, B, H)
%     nSeg = length(x_arr)-1;
    q_arr = zeros(size(x_arr));
    Kf = 2.57e-5;
    dx = x_arr(2) - x_arr(1);
    
    % 流量分布
    for k = 1:nSeg
        x_mid = (x_arr(k)+x_arr(k+1))/2;
        q_arr(k) = Q * (1 - (2/pi)*asin(x_mid/x_arr(end)));
    end
    q_arr(end) = 0;
    
    % 压降计算
    dp_sum = 0;
    for k = 1:nSeg
        if W_arr(k) < 1e-6, continue; end
        dp_k = (2 * U_f * B) / (Kf * H) * q_arr(k) * (dx * 2/ (W_arr(k)+W_arr(k+1)));
        dp_sum = dp_sum + dp_k;
    end
    P_drop = dp_sum/1e6; % 转换为Pa
end
end
