function [opt_prog,network,G,FracCell_idx,FracCell_sub,SRV,cellsize] = function_optimization(iterative_graph,opt_counter,max_iterations,a,c,A,alpha,gamma,dim1,dim2,theta1,theta2,frac_data_opt,Perforation_Data_opt,frac_data_init,Perforation_Data_init,frac_monitor_data,monitor_ctrl,reservoir_data,ExDistance,area,perf,stage_displacement,obj_temp,opt_inf_temp,CONTROL3,CONTROL4,CONTROL5,type,nf_control,evaluate_graph,CONTROL)
Hydraulic.value=CONTROL;
for k = opt_counter+1:max_iterations
    ak = a / (k + 1 + A)^alpha;
    ck = c / (k + 1)^gamma;
    delta1 = 2 * round(rand(dim1, 1)) - 1;
    delta2 = 2 * round(rand(dim2, 1)) - 1;
    perf_plus = ceil(theta1 + ck * delta1);
    perf_minus = ceil(theta1 - ck * delta1);
    displacement_plus = ceil(theta2 + 1*ck * delta2);
    displacement_minus = ceil(theta2 - 1*ck * delta2);
    dx = reservoir_data.dx;
    dy = reservoir_data.dy;
    Ymax =  reservoir_data.Ymax;
    isIterative = (iterative_graph == 0); % 根据控制参数决定是否迭代保存
    % plus
    % stage_displacement 的形状为 [4x1] 或 [1x4]，比如 [15; 13; 11; 10]
    fieldsOfFracData = fieldnames(frac_data_opt);  % 获取所有段的字段名，例如{'section_one','section_two','section_three','section_four'}
    % 更新排量
    for i = 1:length(fieldsOfFracData)
        fieldName = fieldsOfFracData{i};           % 例如 'section_one'
        % 将该段第三列全部赋值为 stage_displacement(i)
        frac_data.(fieldName)(:,3) = displacement_plus(i);
    end
    % 记录当前取到第几个 vals
    valIndex1 = 1;
    % 更新射孔位置
    for i = 1:size(Perforation_Data_opt,1)
        % 读取本行的簇数
        clusterNum = Perforation_Data_opt(i, 2);
        % 先把第3列起全部置为 NaN（也可置为 0）
        Perforation_Data_opt(i, 3:end) = NaN;
        % 针对本行，循环写入 clusterNum 个值
        for k_k = 1:clusterNum
            % 第3,5,7,...列放值；第4,6,8,...列放0
            colIndex = 3 + 2*(k_k-1);   % 3->5->7->...

            % 将 vals(valIndex) 放到该行的 colIndex 列
            Perforation_Data_opt(i, colIndex) = perf_plus(valIndex1);
            % 将下一个列置为0
            Perforation_Data_opt(i, colIndex + 1) = 0;

            % vals 下标前进
            valIndex1 = valIndex1 + 1;
        end
    end

    if Hydraulic.value==1 %已压裂
        [~,~,~,~,~,~, network, ~,~] = function_simulation(frac_data_init, monitor_ctrl, Perforation_Data_init,frac_monitor_data, reservoir_data,frac_data_opt,Perforation_Data_opt,iterative_graph,k,'OUT_optimize',CONTROL4);
    elseif Hydraulic.value==0 %未压裂
        [network,~,~,~, ~,~,~,~]=function_NO_fracturing(frac_data_init,Perforation_Data_init,frac_data_opt,Perforation_Data_opt,frac_monitor_data,monitor_ctrl,reservoir_data,iterative_graph,k,CONTROL4,'OUT_optimize');
    end

    [k,opt_inf,G,FracCell_idx,FracCell_sub,SRV,N,M,cellsize,Ymax,FracData] = function_calculatetarget(k,displacement_plus,ExDistance,network,area,dx,dy,Ymax,'OUT_optimize', isIterative, k,nf_control);
    bridging_coefficient_plus =opt_inf(1,2);

    % minus
    % stage_displacement 的形状为 [4x1] 或 [1x4]，比如 [15; 13; 11; 10]
    fieldsOfFracData = fieldnames(frac_data_opt);  % 获取所有段的字段名，例如{'section_one','section_two','section_three','section_four'}
    % 更新排量
    for i = 1:length(fieldsOfFracData)
        fieldName = fieldsOfFracData{i};           % 例如 'section_one'
        % 将该段第三列全部赋值为 stage_displacement(i)
        frac_data.(fieldName)(:,3) = displacement_minus(i);
    end
    % 记录当前取到第几个 vals
    valIndex2 = 1;
    % 更新射孔位置
    for i = 1:size(Perforation_Data_opt,1)
        % 读取本行的簇数
        clusterNum = Perforation_Data_opt(i, 2);
        % 先把第3列起全部置为 NaN（也可置为 0）
        Perforation_Data_opt(i, 3:end) = NaN;
        % 针对本行，循环写入 clusterNum 个值
        for k_k = 1:clusterNum
            % 第3,5,7,...列放值；第4,6,8,...列放0
            colIndex = 3 + 2*(k_k-1);   % 3->5->7->...

            % 将 vals(valIndex) 放到该行的 colIndex 列
            Perforation_Data_opt(i, colIndex) = perf_minus(valIndex2);
            % 将下一个列置为0
            Perforation_Data_opt(i, colIndex + 1) = 0;

            % vals 下标前进
            valIndex2 = valIndex2 + 1;
        end
    end
    if Hydraulic.value==1 %已压裂
        [~,~,~,~,~,~, network, ~,~] = function_simulation(frac_data_init, monitor_ctrl, Perforation_Data_init,frac_monitor_data, reservoir_data,frac_data_opt,Perforation_Data_opt,iterative_graph,k,'OUT_optimize',CONTROL4);
    elseif Hydraulic.value==0 %未压裂
        [network,~,~,~, ~,~,~,~]=function_NO_fracturing(frac_data_init,Perforation_Data_init,frac_data_opt,Perforation_Data_opt,frac_monitor_data,monitor_ctrl,reservoir_data,iterative_graph,k,CONTROL4,'OUT_optimize');
    end
    [k,opt_inf,G,FracCell_idx,FracCell_sub,SRV,N,M,cellsize,Ymax,FracData] = function_calculatetarget(k,displacement_minus,ExDistance,network,area,dx,dy,Ymax,'OUT_optimize', isIterative, k,nf_control);
    bridging_coefficient_minus =opt_inf(1,2);

    % calucate gradient
    gradient_estimate1 = (bridging_coefficient_plus - bridging_coefficient_minus) ./ (2 * ck * delta1');
    gradient_estimate2 = (bridging_coefficient_plus - bridging_coefficient_minus) ./ (2 * ck * delta2');
    perf_value_new = ceil(perf + ak * gradient_estimate1');
    displacement_value_new = ceil(stage_displacement +1 * ak * gradient_estimate2');

    % iterate
    % stage_displacement 的形状为 [4x1] 或 [1x4]，比如 [15; 13; 11; 10]
    fieldsOfFracData = fieldnames(frac_data_opt);  % 获取所有段的字段名，例如{'section_one','section_two','section_three','section_four'}
    % 更新排量
    for i = 1:length(fieldsOfFracData)
        fieldName = fieldsOfFracData{i};           % 例如 'section_one'
        % 将该段第三列全部赋值为 stage_displacement(i)
        frac_data.(fieldName)(:,3) = displacement_value_new(i);
    end
    % 记录当前取到第几个 vals
    valIndex3 = 1;
    % 更新射孔位置
    for i = 1:size(Perforation_Data_opt,1)
        % 读取本行的簇数
        clusterNum = Perforation_Data_opt(i, 2);
        % 先把第3列起全部置为 NaN（也可置为 0）
        Perforation_Data_opt(i, 3:end) = NaN;
        % 针对本行，循环写入 clusterNum 个值
        for k_k = 1:clusterNum
            % 第3,5,7,...列放值；第4,6,8,...列放0
            colIndex = 3 + 2*(k_k-1);   % 3->5->7->...

            % 将 vals(valIndex) 放到该行的 colIndex 列
            Perforation_Data_opt(i, colIndex) = perf_value_new(valIndex3);
            % 将下一个列置为0
            Perforation_Data_opt(i, colIndex + 1) = 0;

            % vals 下标前进
            valIndex3 = valIndex3 + 1;
        end
    end

    if Hydraulic.value==1 %已压裂
        [~,~,~,~,~,~, network, Perforation_Data,All_NF_fracture] = function_simulation(frac_data_init, monitor_ctrl, Perforation_Data_init,frac_monitor_data, reservoir_data,frac_data_opt,Perforation_Data_opt,iterative_graph,k,'OUT_optimize',CONTROL4);
    elseif Hydraulic.value==0 %未压裂
        [network,~,~,All_NF_fracture, Perforation_Data,~,~,~]=function_NO_fracturing(frac_data_init,Perforation_Data_init,frac_data_opt,Perforation_Data_opt,frac_monitor_data,monitor_ctrl,reservoir_data,iterative_graph,k,CONTROL4,'OUT_optimize');
    end
    [k,opt_inf,G,FracCell_idx,FracCell_sub,SRV,N,M,cellsize,Ymax,FracData] = function_calculatetarget(k,displacement_value_new,ExDistance,network,area,dx,dy,Ymax,'OUT_optimize', isIterative, k,nf_control);
        
     if  CONTROL3==1
        [~] = function_fracturePlot( network, Perforation_Data,All_NF_fracture,'OUT_optimize',k,iterative_graph,CONTROL5,reservoir_data); %单井
     end
    %每一个迭代步都出图
    if iterative_graph==0   
        if type == 0
             % 动态生成文件名，包含迭代次数
             fileName = sprintf('有效改造体积范围%d.jpg', k);
             SRV2g111(network,reservoir_data.numStage,FracCell_sub,Ymax,cellsize,reservoir_data.NF_type,reservoir_data.NF_length,reservoir_data.NF_space,'OUT_optimize',fileName,evaluate_graph,CONTROL5);
        else
             % 动态生成文件名，包含迭代次数
             fileName = sprintf('有效改造体积范围%d.jpg', k);
             plotFracResults(network,G, FracCell_idx, FracCell_sub, SRV, cellsize, Ymax, FracData, max_iterations,reservoir_data.NF_type,reservoir_data.NF_length,reservoir_data.NF_space,'OUT_optimize', fileName,evaluate_graph,CONTROL5)
        end
    end

    % compare
    if opt_inf(1,2) > obj_temp
        obj(k,1) = opt_inf(1,2);
        obj_temp = opt_inf(1,2);
        opt_inf_temp = opt_inf;
        perf = perf_value_new;
        stage_displacement = displacement_value_new;
        opt_prog(k, :) = [opt_inf, perf', stage_displacement'];
    else
        obj(k,1) = obj_temp;
        opt_inf = opt_inf_temp;
        opt_inf(1,1) = k;
        opt_prog(k, :) = [opt_inf, perf', stage_displacement'];
    end
 end
end