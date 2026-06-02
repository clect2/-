function FractureMainController()
% FRACTUREMAINCONTROLLER - 主控制器函数，封装缝网反演与优化系统
% 此版本已针对MATLAB编译器优化，支持独立部署

% ==================== 初始化设置 ====================
try
    % 静默运行：默认不弹出 MATLAB Figure 图窗，只把必要结果保存到输出文件夹。
    set(0, 'DefaultFigureVisible', 'off');

    % 检测是否为编译版本
    if isdeployed
        appRoot = ctfroot;
        cd(appRoot);
    else
        appRoot = fileparts(mfilename('fullpath'));
    end
    
    % 创建必要的输出目录
    outDirs = {'OUT_propagate', 'OUT_optimize', 'OUT_evaluate', 'Opt_Result'};
    for k = 1:numel(outDirs)
        if 
            ~exist(fullfile(appRoot, outDirs{k}), mkdir(fullfile(appRoot, outDirs{k}))); 
        end
    end
    
    % ==================== 参数读取模块 ====================
    % 检查输入文件是否存在
    inputFiles = {
        fullfile('INPUT', 'Basic_Parameters.txt')
        fullfile('INPUT', 'Fracturing_section_parameters.txt')
        fullfile('INPUT', 'Fracturing_construction_parameters.txt')
        fullfile('INPUT', 'Simulation_control.txt')
    };
    
    for i = 1:numel(inputFiles)
        if ~exist(inputFiles{i}, 'file')
            error('输入文件缺失: %s', inputFiles{i});
        end
    end
    
    % 读取输入参数
    reservoir_data = readReservoirData(inputFiles{1});
    [frac_monitor_data, monitor_ctrl, Perforation_Data_init] = readFracMonitorData(inputFiles{2});
    [frac_data_init, Hydraulic] = readFracturingData(inputFiles{3});
    [mode_control, monitor_controls, nf_control, optmode, algorithm, alpha, gamma, c, a, iteration, iterative_graph, ...
        A, ExDistance, evaluate_graph, type] = readSimulation_control(inputFiles{4});
    
    % ==================== 缝网扩展模拟模块 ====================
    % 清理输出目录
    cleanOutputDir(fullfile(appRoot, 'OUT_propagate'));
    
    % 提取控制参数
    controlFields = fieldnames(monitor_controls);
    CONTROL1 = monitor_controls.(controlFields{1});
    CONTROL2 = monitor_controls.(controlFields{2});
    CONTROL3 = monitor_controls.(controlFields{3});
    CONTROL4 = monitor_controls.(controlFields{4});
    CONTROL5 = monitor_controls.(controlFields{5});
    
    % 执行缝网模拟
    if Hydraulic.value == 1
        [stage_displacement, perf, area, fracturing_section, all_act_fracture, All_NF, Act_fracture, ...
            Perforation_Data, All_NF_fracture] = function_simulation(frac_data_init, monitor_ctrl, ...
            Perforation_Data_init, frac_monitor_data, reservoir_data, frac_data_init, Perforation_Data_init, ...
            iterative_graph, 1, 'OUT_propagate', CONTROL4);
    else
        [Act_fracture, all_act_fracture, All_NF, All_NF_fracture, Perforation_Data, stage_displacement, ...
            perf, area] = function_NO_fracturing(frac_data_init, Perforation_Data_init, frac_data_init, ...
            Perforation_Data_init, frac_monitor_data, monitor_ctrl, reservoir_data, iterative_graph, 1, ...
            CONTROL4, 'OUT_propagate');
        CONTROL1 = 0;
    end
    
    % 结果可视化当前默认关闭：压力拟合和裂缝形态矩阵只保存 Excel，不自动弹图。
    if CONTROL1 == 1
        fprintf('已跳过施工压力拟合作图，仅保留压力拟合数据.xlsx。\n');
    end
    
    if CONTROL2 == 1
        fprintf('已跳过单段裂缝反演形态作图，仅保留裂缝形态数据.xlsx。\n');
    end
    
    if CONTROL3 == 1
        fprintf('已跳过单井裂缝反演形态作图，仅保留裂缝形态数据.xlsx。\n');
    end
    
    % ==================== 压裂效果评价模块 ====================
    if mode_control == 2 || mode_control == 3
        cleanOutputDir(fullfile(appRoot, 'OUT_evaluate'));
        
        [opt_counter, opt_inf, G, FracCell_idx, FracCell_sub, SRV, N, M, cellsize, Ymax, FracData] = ...
            function_calculatetarget(1, stage_displacement, ExDistance, Act_fracture, area, ...
            reservoir_data.dx, reservoir_data.dy, reservoir_data.Ymax, 'OUT_evaluate', false, 0, nf_control);
        
        if evaluate_graph == 1
            if type == 0
                SRV2g111(Act_fracture, reservoir_data.numStage, FracCell_sub, Ymax, cellsize, ...
                    reservoir_data.NF_type, reservoir_data.NF_length, reservoir_data.NF_space, ...
                    'OUT_evaluate', '初始有效改造体积范围.jpg', evaluate_graph, CONTROL5);
            else
                plotFracResults(Act_fracture, G, FracCell_idx, FracCell_sub, SRV, cellsize, Ymax, ...
                    FracData, iteration, reservoir_data.NF_type, reservoir_data.NF_length, ...
                    reservoir_data.NF_space, 'OUT_evaluate', '初始有效改造体积范围.jpg', evaluate_graph, CONTROL5);
            end
        end
    end
    
    % ==================== 缝网优化模块 ====================
    if mode_control == 3
        cleanOutputDir(fullfile(appRoot, 'OUT_optimize'));
        
        [opt_counter, opt_inf, G, FracCell_idx, FracCell_sub, SRV, N, M, cellsize, Ymax, FracData] = ...
            function_calculatetarget(1, stage_displacement, ExDistance, Act_fracture, area, ...
            reservoir_data.dx, reservoir_data.dy, reservoir_data.Ymax, 'OUT_evaluate', false, 0, nf_control);
        
        obj(opt_counter,1) = opt_inf(1,2);
        obj_temp = obj(opt_counter,1);
        opt_inf_temp = opt_inf;
        opt_prog(opt_counter, :) = [opt_inf, perf', stage_displacement'];
        
        theta1 = perf;
        theta2 = stage_displacement;
        dim1 = length(theta1);
        dim2 = length(theta2);
        
        CONTROL = Hydraulic.value;
        [opt_prog, network, G, FracCell_idx, FracCell_sub, SRV, cellsize] = function_optimization(...
            iterative_graph, opt_counter, iteration, a, c, A, alpha, gamma, dim1, dim2, theta1, theta2, ...
            frac_data_init, Perforation_Data_init, frac_data_init, Perforation_Data_init, ...
            frac_monitor_data, monitor_ctrl, reservoir_data, ExDistance, area, perf, stage_displacement, ...
            obj_temp, opt_inf_temp, CONTROL3, CONTROL4, CONTROL5, type, nf_control, evaluate_graph, CONTROL);
        
        if iterative_graph == 1
            if type == 0
                SRV2g111(network, reservoir_data.numStage, FracCell_sub, Ymax, cellsize, ...
                    reservoir_data.NF_type, reservoir_data.NF_length, reservoir_data.NF_space, ...
                    'OUT_optimize', '优化后有效改造体积范围.jpg', evaluate_graph, CONTROL5);
            else
                plotFracResults(network, G, FracCell_idx, FracCell_sub, SRV, cellsize, Ymax, ...
                    FracData, iteration, reservoir_data.NF_type, reservoir_data.NF_length, ...
                    reservoir_data.NF_space, 'OUT_optimize', '优化后有效改造体积范围.jpg', evaluate_graph, CONTROL5);
            end
        end
        
        % 保存优化结果
        outDir = fullfile(appRoot, 'Opt_Result');
        if ~exist(outDir, 'dir'), mkdir(outDir); end
        writematrix(opt_prog, fullfile(outDir, 'Result.xlsx'), 'Sheet', 'Sheet1');
        function_showTableInMATLAB(opt_prog, '优化过程结果', 300);
    end
    
    disp('程序执行完成');
    
catch ME
    % 错误处理
    errorLog = fullfile(appRoot, 'error_log.txt');
    fid = fopen(errorLog, 'a');
    fprintf(fid, '[%s] 错误: %s\n', datestr(now), ME.message);
    for k = 1:length(ME.stack)
        fprintf(fid, '文件: %s\n行号: %d\n函数: %s\n\n', ...
            ME.stack(k).file, ME.stack(k).line, ME.stack(k).name);
    end
    fclose(fid);
    rethrow(ME);
end

% ==================== 本地函数 ====================
function cleanOutputDir(dirPath)
% 清理输出目录中的jpg和xlsx文件
if exist(dirPath, 'dir')
    % 删除JPG文件
    jpgFiles = dir(fullfile(dirPath, '*.jpg'));
    for k = 1:length(jpgFiles)
        delete(fullfile(dirPath, jpgFiles(k).name));
    end
    
    % 删除XLSX文件
    xlsxFiles = dir(fullfile(dirPath, '*.xlsx'));
    for k = 1:length(xlsxFiles)
        delete(fullfile(dirPath, xlsxFiles(k).name));
    end
end
end
end