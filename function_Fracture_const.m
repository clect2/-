function [fracture_cons_L,X_arr,H_arr,W_arr] = function_Fracture_const(frac_monitor_data,ftacturing_displacement,fracturing_cluster,E,Posi,H,t_max,Clv,i,cluster_index,CONTROL6, PP, KIC, sigma1)
%FUNCTION_FRACTURE_CONST 根据监测缝长或 P3D 模型生成每簇两翼的缝长、缝高和缝宽剖面。
% 本函数作为时间步内压力、滤失和支撑剂模块的 P3D 高宽边界来源。
% 读取监测缝长；若没有监测缝长，则按 CONTROL6 选择 KGD 或 P3D 半解析计算。
fracture_cons_L(1,1)=frac_monitor_data(cluster_index,2);
fracture_cons_L(1,2)=frac_monitor_data(cluster_index,3);
% 判断是否有监测缝长
%     if sigma1(1,1)>=42 || sigma1(1,1)<33
%         sigma1_i=41;
%         sigma2_i=42;
%     else
%         sigma1_i=sigma1(i);
%         sigma2_i=sigma1_i;
%     end
has_monitor_data = (fracture_cons_L(1,1) ~= 0 || fracture_cons_L(1,2) ~= 0);
if ~has_monitor_data
    dFL=zeros(t_max,2);
    dFK=zeros(t_max,2);
    Lv_t=zeros(t_max,2);
    X_arr = cell(1,2);
    H_arr = cell(1,2);
    W_arr = cell(1,2);
    % 1代表上（东）半缝长 2代表下（西）半缝长
    Clv1=Clv(cluster_index,1);
    Clv2=Clv(cluster_index,2);
    E1=E(cluster_index,1);
    E2=E(cluster_index,2);
    Posi1=Posi(cluster_index,1);
    Posi2=Posi(cluster_index,2);
    H=H(cluster_index);
    E1=E1.*10^3;
    E2=E2.*10^3;
    E1=E1./(1-Posi1.^2);
    E2=E2./(1-Posi2.^2);

    fracture_cons_L=zeros(1,2);
    fracture_cons_K=zeros(1,2);

    % 粘度,mPa*s
    Mu=5;

    if CONTROL6 == 0
        H = H(1);
        %%% 上（东）
        %% KGD模型计算
        Q = mean(ftacturing_displacement(1:t_max))/fracturing_cluster/60;
        t = t_max*60;
        L_KGD(1,:) = 0.616.*(E1.*Q.^3.*t.^4./(12.*Mu.*H.^3)).^(1/6);
        K_KGD(1,:) = 0.616.*(12.*Mu.*Q.^3.*t.^2./(E1.*H.^3)).^(1/6);
        %% 改进的KGD模型计算（考虑滤失）
        for i_t = 1:t_max  % 修改：避免与外部循环变量i冲突
            if i_t == 1
                Q = ftacturing_displacement(1,1)/fracturing_cluster/60;              % 单位为m^3/s
                t_val = i_t*60;                                                      % 单位为s
                dFL(i_t,:) = 0.616.*(E1.*Q.^3.*t_val.^4./(12.*Mu.*H.^3)).^(1/6);
                dFK(i_t,:) = 0.616.*(12.*Mu.*Q.^3.*t_val.^2./(E1.*H.^3)).^(1/6);
                Lv_t(i_t,1:2) = i_t*60;
            else
                Q0 = ftacturing_displacement(i_t,1)/fracturing_cluster/60;           % 单位为m^3/s
                % 求滤失量
                Qlv = [0,0];
                for j = 1:i_t-1
                    Qlv = Qlv + dFL(j,:).*2.*H.*Clv1./(sqrt(i_t*60-Lv_t(j,:)));
                end
                Q = Q0 - Qlv;
                % 算长度
                t1 = i_t*60;
                t2 = (i_t-1)*60;
                FL1 = 0.616.*(E1.*Q.^3.*t1.^4./(12.*Mu.*H.^3)).^(1/6);
                FL2 = 0.616.*(E1.*Q.^3.*t2.^4./(12.*Mu.*H.^3)).^(1/6);
                dFL(i_t,:) = FL1 - FL2;
                % 算开度
                FK1 = 0.616.*(12.*Mu.*Q.^3.*t1.^2./(E1.*H.^3)).^(1/6);
                FK2 = 0.616.*(12.*Mu.*Q.^3.*t2.^2./(E1.*H.^3)).^(1/6);
                dFK(i_t,:) = FK1 - FK2;
                Lv_t(i_t,:) = t1;
            end
            L1 = sum(dFL);
            K1 = sum(dFK);
        end

        %%% 下（西）
        %% KGD模型计算
        Q = mean(ftacturing_displacement(1:t_max))/fracturing_cluster/60;
        t = t_max*60;
        L_KGD(1,:) = 0.616.*(E2.*Q.^3.*t.^4./(12.*Mu.*H.^3)).^(1/6);
        K_KGD(1,:) = 0.616.*(12.*Mu.*Q.^3.*t.^2./(E2.*H.^3)).^(1/6);
        %% 改进的KGD模型计算（考虑滤失）
        for i_t = 1:t_max  % 修改：避免与外部循环变量i冲突
            if i_t == 1
                Q = ftacturing_displacement(1,1)/fracturing_cluster/60;              % 单位为m^3/s
                t_val = i_t*60;                                                      % 单位为s
                dFL(i_t,:) = 0.616.*(E2.*Q.^3.*t_val.^4./(12.*Mu.*H.^3)).^(1/6);
                dFK(i_t,:) = 0.616.*(12.*Mu.*Q.^3.*t_val.^2./(E2.*H.^3)).^(1/6);
                Lv_t(i_t,1:2) = i_t*60;
            else
                Q0 = ftacturing_displacement(i_t,1)/fracturing_cluster/60;           % 单位为m^3/s
                % 求滤失量
                Qlv = [0,0];
                for j = 1:i_t-1
                    Qlv = Qlv + dFL(j,:).*2.*H.*Clv2./(sqrt(i_t*60-Lv_t(j,:)));
                end
                Q = Q0 - Qlv;
                % 算长度
                t1 = i_t*60;
                t2 = (i_t-1)*60;
                FL1 = 0.616.*(E2.*Q.^3.*t1.^4./(12.*Mu.*H.^3)).^(1/6);
                FL2 = 0.616.*(E2.*Q.^3.*t2.^4./(12.*Mu.*H.^3)).^(1/6);
                dFL(i_t,:) = FL1 - FL2;
                % 算开度
                FK1 = 0.616.*(12.*Mu.*Q.^3.*t1.^2./(E2.*H.^3)).^(1/6);
                FK2 = 0.616.*(12.*Mu.*Q.^3.*t2.^2./(E2.*H.^3)).^(1/6);
                dFK(i_t,:) = FK1 - FK2;
                Lv_t(i_t,:) = t1;
            end
            L2 = sum(dFL);
            K2 = sum(dFK);
        end

        %% 上下半缝长
        fracture_cons_L(1,1) = L1(1,1);
        fracture_cons_L(1,2) = L2(1,1);
        fracture_cons_K(1,1) = K1(1,1);
        fracture_cons_K(1,2) = K2(1,1);

        % 当Length_constrain==0时，返回空的X_arr和H_arr
        X_arr = cell(1,2);
        H_arr = cell(1,2);

    elseif CONTROL6 == 1
        %%%P3D计算(上)
        Q = mean(ftacturing_displacement(1:t_max))/fracturing_cluster/60;
        P_val = 31*10e5;  % 修改：避免与输出参数P冲突
        K1C = KIC*10e5;   %上断裂韧性
        K3C = KIC*10e5;   %下断裂韧性
        Wi = 0.004;       %猜测的初始缝宽
%         Clv11= (Clv1*0.1)/2;
        Clv11=0.0005;
        %     Clv11 = 0.000015;
        Sp = 0.00005;     % 初滤失 (m^3/m^2)
        sigma1_i=34;      %上层最小水平主应力
        sigma23 = 28*10e5;%储层最小水平主应力
        sigma2_i=36;      %下层最小水平主应力
        E1=24*10e2;
        E2=24*10e2;
        sigma1_val = sigma1_i*10e5;  % 修改单位
        sigma2_val = sigma2_i*10e5;  % 修改单位
        

        for i_t = 1:t_max  % 修改：避免与外部循环变量i冲突
            t_sec = i_t*60;
            [d1, d2, ~, ~] = function_height_P3D(P_val, K1C, K3C, sigma1_val, sigma23, sigma2_val);
            [W, L1, x_arr_1, ~, W_arr_1, H_arr_1, P_drop_1, ~, ~] = ...
                function_length_P3D(Q, t_sec,E1, Posi1, Clv11, Sp, Mu, d1, d2, Wi, 1,0);
            P_val = P_val - P_drop_1; % 压降仅来自流体流动
            Wi = W;
        end

        %%%P3D计算(下)
        Clv22=0.0005;
        %      Clv22 = 0.00047;
        for i_t = 1:t_max  % 修改：避免与外部循环变量i冲突
            t_sec = i_t*60;
            [d1, d2, ~, ~] = function_height_P3D(P_val, K1C, K3C, sigma1_val, sigma23, sigma2_val);
            [W, L2, x_arr_2, ~, W_arr_2, H_arr_2, P_drop_2, ~, ~] = ...
                function_length_P3D(Q, t_sec,E2, Posi2, Clv22, Sp, Mu, d1, d2, Wi, 1,0);
            P_val = P_val - P_drop_2; % 压降仅来自流体流动
            Wi = W;
        end

        fracture_cons_L(1,1) = L1(1,1);
        fracture_cons_L(1,2) = L2(1,1);

        % 修改：将当前段的数据存储到X_arr和H_arr中

        X_arr{1,1} = x_arr_1;
        X_arr{1,2} = x_arr_2;
        H_arr{1,1} = H_arr_1;
        H_arr{1,2} = H_arr_2;
        W_arr{1,1} = W_arr_1;
        W_arr{1,2} = W_arr_2;
    end
else
    % 初始化输出变量
    X_arr = cell(1,2);
    H_arr = cell(1,2);
    W_arr = cell(1,2);

    % 获取材料参数
    Clv1 = Clv(cluster_index,1);
    Clv2 = Clv(cluster_index,2);
    E1 = E(cluster_index,1);
    E2 = E(cluster_index,2);
    Posi1 = Posi(cluster_index,1);
    Posi2 = Posi(cluster_index,2);
    H_val = H(cluster_index);  % 重命名避免与输出变量冲突

    % 单位转换
    E1 = E1.*10^3./(1-Posi1.^2);
    E2 = E2.*10^3./(1-Posi2.^2);

    % 获取应力参数

    Mu = 1;  % 粘度,mPa*s
    P_val = 31*10e5;
    K1C = KIC*10e5;
    K3C = KIC*10e5;
    Wi = 0.004;

    % 应力参数 
    sigma1_i=34;      %上层最小水平主应力
    sigma23 = 28*10e5;%储层最小水平主应力
    sigma2_i=36;      %下层最小水平主应力

    sigma1_val = sigma1_i*10e5;  %单位
    sigma2_val = sigma2_i*10e5;  %单位
    
    % 滤失系数
    Clv11 = (Clv1*0.1)/2;
    Clv22 = Clv2*4.7;
    Sp = 0.00005;  % 初滤失 (m^3/m^2)
    Q = mean(ftacturing_displacement(1:t_max))/fracturing_cluster/60;
    % 使用监测缝长作为目标长度
    target_L1 = fracture_cons_L(1,1);  % 上（东）半缝长
    target_L2 = fracture_cons_L(1,2);  % 下（西）半缝长
    % 初始化变量
    calc_L1 = 0;
    calc_L2 = 0;

    % 计算上半缝（东）的高度和宽度分布
    % 使用P3D模型但以监测缝长为目标
    % 这里采用迭代方式，调整时间或参数使计算长度接近目标长度
    if target_L1 > 0
        % 简单方法：使用P3D模型计算完整过程，但只取高度和宽度分布
        % 长度将被替换为监测缝长
        t_sec = t_max*60;
        [d1, d2, ~, ~] = function_height_P3D(P_val, K1C, K3C, sigma1_val, sigma23, sigma2_val);
        [W, calc_L1, x_arr_1, ~, W_arr_1, H_arr_1, P_drop_1, ~, ~] = ...
            function_length_P3D(Q, t_sec, E1, Posi1, Clv11, Sp, Mu, d1, d2, Wi, 1,target_L1);

        % 将坐标按比例缩放到目标长度
        if calc_L1 > 0
            scale_factor = target_L1 / calc_L1;
            x_arr_1 = x_arr_1 * scale_factor;
            % 注意：高度和宽度数组保持不变，因为它们是与位置相关的
        end

        % 存储上半缝数据
        X_arr{1,1} = x_arr_1;
        H_arr{1,1} = H_arr_1*0.62;
        W_arr{1,1} = W_arr_1*0.005;

        % 更新压力用于下半缝计算
        P_val = P_val - P_drop_1;
        Wi = W;
    end

    % 计算下半缝（西）的高度和宽度分布
    if target_L2 > 0
        t_sec = t_max*60;
        [d1, d2, ~, ~] = function_height_P3D(P_val, K1C, K3C, sigma1_val, sigma23, sigma2_val);
        [W, calc_L2, x_arr_2, ~, W_arr_2, H_arr_2, P_drop_2, ~, ~] = ...
            function_length_P3D(Q, t_sec, E2, Posi2, Clv22, Sp, Mu, d1, d2, Wi, 1,target_L2);
        % 存储下半缝数据
        X_arr{1,2} = x_arr_2;
        H_arr{1,2} = H_arr_2*0.62;
        W_arr{1,2} = W_arr_2*0.01;
    end
    % 长度保持为监测缝长（已经设置）
    % fracture_cons_L已经在开始时从监测数据读取
end
end
