function [d1, d2,KA,KB] = function_height_P3D( P, K1C, K3C, sigma13, sigma23, sigma33 )
% 说明：P3D 高度计算中的中文注释已修复。
h1 = 5; % 上部储层厚度
h2 = 5; % 下部储层厚度
d1 = 0;  % 上覆地层穿透高度
d2 = 0;  % 下覆地层穿透高度
tolerance = 0.05;  % 迭代容忍误差
max_iter =500;  % 最大迭代次数
iter = 0;  % 迭代计数器
function [F] = stress_diff(P, K1C, K3C, sigma13, sigma23, sigma33, d1, d2)
    % 计算应力强度因子
    h = (d1+d2+h1+h2)/2;
    % 计算应力强度因子 KA
    term1 = (2 * (P - sigma33) / (pi - 1)) * sqrt(h / pi) * (pi/2 - asin(1 - d2/h) - sqrt(2*d2/h - (d2/h)^2));  
    term2 = (2 * (P - sigma23) / (pi - 1)) * sqrt(h / pi) * (asin(1 - d2/h) + sqrt(2*d2/h - (d2/h)^2) - 1);
    term3 = (2 * (P - sigma23) / (pi - 1)) * sqrt(h / pi) * (asin(1 - d1/h) - sqrt(2*d1/h - (d1/h)^2) + 1);
    term4 = (2 * (P - sigma13) / (pi - 1)) * sqrt(h / pi) * (pi/2 - asin(1 - d1/h) - sqrt(2*d1/h - (d1/h)^2) + 1);

    KA = term1 + term2 + term3 + term4;

    % 计算应力强度因子 KB
    term5 = (2 * (P - sigma33) / (pi - 1)) * sqrt(h / pi) * (pi/2 - asin(1 - d2/h) + sqrt(2*d2/h - (d2/h)^2));
    term6 = (2 * (P - sigma23) / (pi - 1)) * sqrt(h / pi) * (asin(1 - d2/h) - sqrt(2*d2/h - (d2/h)^2) + 1);
    term7 = (2 * (P - sigma23) / (pi - 1)) * sqrt(h / pi) * (asin(1 - d1/h) + sqrt(2*d1/h - (d1/h)^2) - 1);
    term8 = (2 * (P - sigma13) / (pi - 1)) * sqrt(h / pi) * (pi/2 - asin(1 - d1/h) - sqrt(2*d1/h - (d1/h)^2));

    KB = term5 + term6 + term7 + term8;
     
    F = [K1C - KA; K3C - KB];  % 上下界面应力强度因子残差
    
end
    % 说明：P3D 高度计算中的中文注释已修复。

    %% 
    function J = stress_jacobian(P, K1C, K3C, sigma13, sigma23, sigma33, d1, d2)
    % 说明：P3D 高度计算中的中文注释已修复。
    eps = 1e-5;
    
    % 说明：P3D 高度计算中的中文注释已修复。
    d1_plus_eps = d1 + eps;
    d2_plus_eps = d2 + eps;
    
    F1_plus_eps = stress_diff(P, K1C, K3C, sigma13, sigma23, sigma33, d1_plus_eps, d2);
    F2_plus_eps = stress_diff(P, K1C, K3C, sigma13, sigma23, sigma33, d1, d2_plus_eps);
    
    % 使用数值微分计算偏导数
    df1_d1 = (F1_plus_eps(1) - F(1)) / eps;
    df1_d2 = (F1_plus_eps(2) - F(2)) / eps;
    
    df2_d1 = (F2_plus_eps(1) - F(1)) / eps;
    df2_d2 = (F2_plus_eps(2) - F(2)) / eps;
    
    % 说明：P3D 高度计算中的中文注释已修复。
    J = [df1_d1, df1_d2; df2_d1, df2_d2];
    %disp('Jacobian Matrix:');
    %disp(J);
    end

while iter < max_iter
    F = stress_diff(P, K1C, K3C, sigma13, sigma23, sigma33, d1, d2);
   % 说明：P3D 高度计算中的中文注释已修复。
      
        J = stress_jacobian(P, K1C, K3C, sigma13, sigma23, sigma33, d1, d2);

        % 说明：P3D 高度计算中的中文注释已修复。
%            disp(size(J));
%           disp(size(F));
        delta = -J \ F;
        
        % 说明：P3D 高度计算中的中文注释已修复。
         alpha = 0.1;  % 步长系数
        d1 = d1 + alpha * delta(1);

        d2 = d2+ alpha *delta(2);
         if d1 < 0
            d1 = 0;
         end

        % 说明：P3D 高度计算中的中文注释已修复。
        if abs(K1C - KA) / abs(KA) <= 0.05 && abs(K3C - KB) / abs(KB) <= tolerance
         break;
        end
        iter = iter + 1;      
end
end
