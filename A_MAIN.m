% 主程序：读取输入参数，执行裂缝反演、效果评价和优化。
% 本版本新增压力-P3D-支撑剂-导流有效裂缝耦合结果，核心计算在 function_simulation.m 中完成。
clc; clear; clf; close all;
set(0, 'DefaultFigureVisible', 'off');  % 静默运行：默认隐藏图窗，只保存需要的结果文件。
%% 参数读取模块
% 读取 frac_data, frac_properties, perforation_positions,frac_monitor_data, monitor_controls,reservoir_data
% 调用读取储层数据函数
reservoir_data = readReservoirData("INPUT\Basic_Parameters.txt");
[frac_monitor_data, monitor_ctrl,Perforation_Data_init] = readFracMonitorData("INPUT\Fracturing_section_parameters.txt");
% 调用读取压裂施工数据函数
[frac_data_init,Hydraulic] = readFracturingData('INPUT\Fracturing_construction_parameters.txt');
% 读取运行模式、作图开关、优化算法参数和天然裂缝控制参数。
 [mode_control, monitor_controls, nf_control,optmode, algorithm, alpha, gamma, c, a, iteration, iterative_graph, ...
          A, ExDistance, evaluate_graph, type]  = ...
    readSimulation_control("INPUT\Simulation_control.txt");
% 定义 frac_data_opt和perforation_positions_opt，用于储存优化后的排量和射孔位置
frac_data_opt=frac_data_init;
Perforation_Data_opt=Perforation_Data_init;
%% 缝网扩展模拟模块
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%初始化与清空数据%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
currentFile   = mfilename('fullpath');                  % 获取当前脚本所在的完整路径
currentFolder = fileparts(currentFile);                 % 获取不含文件名的路径 
% 定义输出文件夹的相对路径
savePath = fullfile(currentFolder, 'OUT_propagate');    % 输出文件夹的完整路径
jpgPattern = fullfile(savePath, '*.jpg');
existingJPG = dir(jpgPattern);                         % 获取 .jpg 文件列表
for k = 1:numel(existingJPG)
    delete( fullfile(savePath, existingJPG(k).name) ); % 删除每个 .jpg
end
xlsxPattern = fullfile(savePath, '*.xlsx');
existingXLSX = dir(xlsxPattern);                       % 获取 .xlsx 文件列表
for k = 1:numel(existingXLSX)
    delete( fullfile(savePath, existingXLSX(k).name) );% 删除每个 .xlsx
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%作图控制%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 CONTROLS = fieldnames(monitor_controls);
 FieldName1 = CONTROLS{1};
 FieldName2 = CONTROLS{2};
 FieldName3 = CONTROLS{3};
 FieldName4 = CONTROLS{4};
 FieldName5 = CONTROLS{5};
 FieldName6 = CONTROLS{6};
 FieldName7 = CONTROLS{7};
 CONTROL1=monitor_controls.(FieldName1);
 CONTROL2=monitor_controls.(FieldName2);
 CONTROL3=monitor_controls.(FieldName3);
 CONTROL4=monitor_controls.(FieldName4);
 CONTROL5=monitor_controls.(FieldName5);
 CONTROL6=monitor_controls.(FieldName6);
 CONTROL7=monitor_controls.(FieldName7);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%裂缝扩展模拟%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

 if Hydraulic.value==1

% 主模拟入口：裂缝扩展、P3D 高宽、压力拟合、支撑剂铺置和导流输出都在该函数内完成。
[stage_displacement,perf,area,fracturing_section,all_act_fracture,All_NF, Act_fracture, Perforation_Data,All_NF_fracture,X_arr_all, H_arr_all,W_arr_all,ProppantResult, ConductiveMap, ProppedMap, ConductiveSummary, PressureDiagnostics] ...
    = function_simulation(frac_data_init, monitor_ctrl, Perforation_Data_init,...
    frac_monitor_data, reservoir_data,frac_data_opt,Perforation_Data_opt,iterative_graph,1,'OUT_propagate',CONTROL4,CONTROL6);
 
% 三种缝高模型对比：固定缝高、线性衰减缝高、P3D 缝高剖面。
heightModes = [1, 2, 3];
heightNames = {'FixedHeight', 'LinearDecayHeight', 'P3DHeight'};
heightLabels = {'固定缝高', '线性衰减缝高', 'P3D缝高剖面'};
HeightCompare = struct([]);
H_default = 5;  % 默认缝高，当前输入文件 ALLDATA 中储层厚度为 5 m。
outDirH = fullfile(currentFolder, 'OUT_propagate', 'HeightCompare');
if ~exist(outDirH, 'dir')
    mkdir(outDirH);
end

for hm_i = 1:numel(heightModes)
    hm = heightModes(hm_i);
    [HeightMap, WidthMap, HeightStats] = function_buildHeightWidthMap( ...
        Act_fracture, Perforation_Data, reservoir_data, ...
        X_arr_all, H_arr_all, W_arr_all, hm, H_default);

    HeightCompare(hm_i).heightMode = hm;
    HeightCompare(hm_i).heightName = heightNames{hm_i};
    HeightCompare(hm_i).heightLabel = heightLabels{hm_i};
    HeightCompare(hm_i).HeightMap  = HeightMap;
    HeightCompare(hm_i).WidthMap   = WidthMap;
    HeightCompare(hm_i).Stats      = HeightStats;

    % 保存每种缝高模型的缝高场和开度场，便于单独检查 P3D 映射是否合理。
    writematrix(HeightMap, fullfile(outDirH, [heightNames{hm_i}, '_HeightMap.xlsx']));
    writematrix(WidthMap,  fullfile(outDirH, [heightNames{hm_i}, '_WidthMap.xlsx']));
    function_showTableInMATLAB(HeightMap, [HeightCompare(hm_i).heightLabel, '缝高场'], 80);
    function_showTableInMATLAB(WidthMap, [HeightCompare(hm_i).heightLabel, '开度场'], 80);
end

HeightSummary = cell(numel(heightModes), 7);
for hm_i = 1:numel(heightModes)
    HeightSummary{hm_i,1} = HeightCompare(hm_i).heightLabel;
    HeightSummary{hm_i,2} = HeightCompare(hm_i).Stats.meanH;
    HeightSummary{hm_i,3} = HeightCompare(hm_i).Stats.maxH;
    HeightSummary{hm_i,4} = HeightCompare(hm_i).Stats.minH;
    HeightSummary{hm_i,5} = HeightCompare(hm_i).Stats.meanW;
    HeightSummary{hm_i,6} = HeightCompare(hm_i).Stats.maxW;
    HeightSummary{hm_i,7} = HeightCompare(hm_i).Stats.minW;
end
T_height_summary = cell2table(HeightSummary, ...
    'VariableNames', {'HeightModel','MeanHeight_m','MaxHeight_m','MinHeight_m', ...
                      'MeanWidth_m','MaxWidth_m','MinWidth_m'});
writetable(T_height_summary, fullfile(outDirH, '缝高模型统计对比.xlsx'));
function_showTableInMATLAB(T_height_summary, '缝高模型统计对比');

 
 elseif Hydraulic.value==0
    [Act_fracture,all_act_fracture,All_NF,All_NF_fracture, Perforation_Data,stage_displacement,perf,area]=function_NO_fracturing(frac_data_init,Perforation_Data_init,frac_data_opt,Perforation_Data_opt,frac_monitor_data,monitor_ctrl,reservoir_data,iterative_graph,1,CONTROL4,'OUT_propagate');
    X_arr_all = {}; H_arr_all = {}; W_arr_all = {};
    ProppantResult = {}; ConductiveMap = []; ProppedMap = []; ConductiveSummary = struct(); PressureDiagnostics = {};
    HeightCompare = [];
    CONTROL1=0;
 end
 
% 施工压力拟合作图当前关闭：只保留 OUT_propagate\压力拟合数据.xlsx，避免生成额外图窗和图片。
 if CONTROL1==1
    fprintf('已跳过施工压力拟合作图，仅保留压力拟合数据.xlsx。\n');
 end
 if CONTROL2==1
     % 当前阶段关闭单段裂缝形态自动作图，只保留 function_simulation 写出的裂缝形态数据.xlsx。
     % 这样可以避免每段裂缝矩阵都弹出图窗；需要检查矩阵时，直接打开 OUT_propagate 文件夹中的 Excel。
     fprintf('已跳过单段裂缝反演形态作图，仅保留裂缝形态数据.xlsx。\n');
 end

 if CONTROL3==1
     % 当前阶段关闭单井裂缝形态自动作图，只保留最终裂缝矩阵和后续评价 Excel。
     % 若后续需要重新出图，只要恢复下面的 function_fracturePlot 调用即可。
     fprintf('已跳过单井裂缝反演形态作图，仅保留裂缝形态数据.xlsx。\n');
 end

 disp('缝网反演程序结束');



 %% 压裂效果评价模块
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%初始化与清空数据%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
currentFile   = mfilename('fullpath');                  % 获取当前脚本所在的完整路径
currentFolder = fileparts(currentFile);                 % 获取不含文件名的路径
% 定义输出文件夹的相对路径
savePath1 = fullfile(currentFolder, 'OUT_evaluate');    % 输出文件夹的完整路径
% 只在效果评价或优化模式下清理 OUT_evaluate，避免纯裂缝反演时误删评价结果。
if mode_control == 2 || mode_control == 3
jpgPattern = fullfile(savePath1, '*.jpg');
existingJPG = dir(jpgPattern);                         % 获取 .jpg 文件列表
for k = 1:numel(existingJPG)
    delete( fullfile(savePath1, existingJPG(k).name) ); % 删除每个 .jpg
end
xlsxPattern = fullfile(savePath1, '*.xlsx');
existingXLSX = dir(xlsxPattern);                       % 获取 .xlsx 文件列表
for k = 1:numel(existingXLSX)
    delete( fullfile(savePath1, existingXLSX(k).name) );% 删除每个 .xlsx
end
end
if mode_control ==2 || mode_control==3
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%压裂效果参数计算%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 [opt_counter,opt_inf,G,FracCell_idx,FracCell_sub,SRV,N,M,cellsize,Ymax,FracData] = function_calculatetarget(1,...
    stage_displacement,ExDistance,Act_fracture,area,reservoir_data.dx,reservoir_data.dy,reservoir_data.Ymax,'OUT_evaluate', false, 0,nf_control);
 
if exist('HeightCompare','var') && ~isempty(HeightCompare)

    outDirH = fullfile(currentFolder, 'OUT_evaluate', 'HeightCompare');
    if ~exist(outDirH,'dir')
        mkdir(outDirH);
    end

    % 重新构建 propped/conductive map，保证评价阶段拿到完整的 created-propped-conductive 链条。
    if exist('ProppantResult','var') && ~isempty(ProppantResult)
        [ConductiveMapEval, ProppedMapEval, ConductivityMapEval, ConductiveSummary] = function_buildConductiveMap(Act_fracture, Perforation_Data, reservoir_data, ProppantResult);
    else
        ConductiveMapEval = zeros(size(Act_fracture));
        ProppedMapEval = zeros(size(Act_fracture));
        ConductivityMapEval = zeros(size(Act_fracture));
    end
    if exist('ConductiveMap','var') && ~isempty(ConductiveMap)
        ConductiveMapEval = ConductiveMap;
    end
    if exist('ProppedMap','var') && ~isempty(ProppedMap)
        ProppedMapEval = ProppedMap;
    end

    VolumeSummary = struct([]);
    HeightStatsRows = cell(numel(HeightCompare), 7);
    CheckRows = cell(numel(HeightCompare), 5);

    for hm_i = 1:numel(HeightCompare)
        Volume3D = function_calculatetarget_3DHeight( ...
            Act_fracture, ProppedMapEval, ConductiveMapEval, SRV, ...
            HeightCompare(hm_i).HeightMap, reservoir_data.dx, reservoir_data.dy, ...
            ExDistance, HeightCompare(hm_i).WidthMap, HeightCompare(hm_i).heightLabel);
        if hm_i == 1
            VolumeSummary = Volume3D;
        else
            VolumeSummary(hm_i,1) = Volume3D;
        end

        % 评价目录也保留每种缝高模型的缝高场和开度场，便于和三维体积表逐项核对。
        writematrix(HeightCompare(hm_i).HeightMap, fullfile(outDirH, [HeightCompare(hm_i).heightName, '_HeightMap.xlsx']));
        writematrix(HeightCompare(hm_i).WidthMap,  fullfile(outDirH, [HeightCompare(hm_i).heightName, '_WidthMap.xlsx']));
        function_showTableInMATLAB(HeightCompare(hm_i).HeightMap, ['评价-', HeightCompare(hm_i).heightLabel, '缝高场'], 80);
        function_showTableInMATLAB(HeightCompare(hm_i).WidthMap, ['评价-', HeightCompare(hm_i).heightLabel, '开度场'], 80);

        HeightStatsRows{hm_i,1} = HeightCompare(hm_i).heightLabel;
        HeightStatsRows{hm_i,2} = HeightCompare(hm_i).Stats.meanH;
        HeightStatsRows{hm_i,3} = HeightCompare(hm_i).Stats.maxH;
        HeightStatsRows{hm_i,4} = HeightCompare(hm_i).Stats.minH;
        HeightStatsRows{hm_i,5} = HeightCompare(hm_i).Stats.meanW;
        HeightStatsRows{hm_i,6} = HeightCompare(hm_i).Stats.maxW;
        HeightStatsRows{hm_i,7} = HeightCompare(hm_i).Stats.minW;

        CheckRows{hm_i,1} = HeightCompare(hm_i).heightLabel;
        CheckRows{hm_i,2} = Volume3D.ConductiveSRV_m3 <= Volume3D.ProppedSRV_m3 + eps;
        CheckRows{hm_i,3} = Volume3D.ProppedSRV_m3 <= Volume3D.CreatedSRV_m3 + eps;
        CheckRows{hm_i,4} = Volume3D.NoNaNInf;
        CheckRows{hm_i,5} = Volume3D.NonEmptyHeightMap;
    end

    T_volume_summary = struct2table(VolumeSummary);
    T_height_stats = cell2table(HeightStatsRows, ...
        'VariableNames', {'HeightModel','MeanHeight_m','MaxHeight_m','MinHeight_m', ...
                          'MeanWidth_m','MaxWidth_m','MinWidth_m'});
    T_checks = cell2table(CheckRows, ...
        'VariableNames', {'HeightModel','ConductiveLEPropped','ProppedLECreated','NoNaNInf','NonEmptyHeightMap'});

    compareFile = fullfile(outDirH, '三种缝高模型三维体积对比.xlsx');
    if isfile(compareFile)
        delete(compareFile);
    end
    writetable(T_volume_summary, compareFile, 'Sheet', 'Summary');
    writetable(T_height_stats, compareFile, 'Sheet', 'HeightStats');
    writetable(T_checks, compareFile, 'Sheet', 'Checks');
    function_showTableInMATLAB(T_volume_summary, '三种缝高模型三维体积对比');
    function_showTableInMATLAB(T_height_stats, '三种缝高模型缝高开度统计');
    function_showTableInMATLAB(T_checks, '三种缝高模型检查结果');

    function_plotHeightCompareResults(HeightCompare, T_volume_summary, Act_fracture, ProppedMapEval, ConductiveMapEval, reservoir_data, outDirH);

    diagnosticsDir = fullfile(currentFolder, 'OUT_evaluate', 'Diagnostics');
    if ~exist(diagnosticsDir, 'dir')
        mkdir(diagnosticsDir);
    end
    % 直缝半解析基准验证、压力贡献图和支撑剂剖面图共同构成 P3D 有效性的证据链。
    function_exportStraightFractureValidation(X_arr_all, H_arr_all, W_arr_all, outDirH, diagnosticsDir);
    if exist('PressureDiagnostics','var') && ~isempty(PressureDiagnostics)
        function_exportPressureDiagnostics(PressureDiagnostics, diagnosticsDir);
    end
    [PlacedFractionMapEval, RelativeConductivityMapEval, BridgedMapEval] = ...
        function_plotProppantDiagnostics(ProppantResult, Act_fracture, Perforation_Data, reservoir_data, diagnosticsDir);
    function_plotDiagnosticMaps(HeightCompare, Act_fracture, ProppedMapEval, ConductiveMapEval, ...
        ConductivityMapEval, PlacedFractionMapEval, RelativeConductivityMapEval, BridgedMapEval, reservoir_data, diagnosticsDir);
end

 %%%%%%%%%%%%%%%%%%%   %%%%%%%%%%%作图%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if evaluate_graph==1  %是否出压裂效果图
    if type == 0
    SRV2g111(Act_fracture,reservoir_data.numStage,FracCell_sub,Ymax,cellsize,reservoir_data.NF_type,reservoir_data.NF_length,reservoir_data.NF_space,'OUT_evaluate','初始有效改造体积范围.jpg',evaluate_graph,CONTROL5,reservoir_data.Xmax);
    else
    plotFracResults(Act_fracture,G, FracCell_idx, FracCell_sub, SRV,  cellsize, Ymax, FracData, iteration,reservoir_data.NF_type,reservoir_data.NF_length,reservoir_data.NF_space,'OUT_evaluate','初始有效改造体积范围.jpg',evaluate_graph,CONTROL5)
    end
end
end
%% 缝网优化模块
 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%初始化与清空数据%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
currentFile   = mfilename('fullpath');                  % 获取当前脚本所在的完整路径
currentFolder = fileparts(currentFile);                 % 获取不含文件名的路径
% 定义输出文件夹的相对路径
savePath2 = fullfile(currentFolder, 'OUT_optimize');    % 输出文件夹的完整路径
if mode_control == 3
jpgPattern = fullfile(savePath2, '*.jpg');
existingJPG = dir(jpgPattern);                         % 获取 .jpg 文件列表
for k = 1:numel(existingJPG)
    delete( fullfile(savePath2, existingJPG(k).name) ); % 删除每个 .jpg
end
xlsxPattern = fullfile(savePath2, '*.xlsx');
existingXLSX = dir(xlsxPattern);                       % 获取 .xlsx 文件列表
for k = 1:numel(existingXLSX)
    delete( fullfile(savePath2, existingXLSX(k).name) );% 删除每个 .xlsx
end
end
  %加一个判断语句，*OPTMODE
 if  mode_control==3
    [opt_counter,opt_inf,G,FracCell_idx,FracCell_sub,SRV,N,M,cellsize,Ymax,FracData] = function_calculatetarget(1,stage_displacement,ExDistance,Act_fracture,area,reservoir_data.dx,reservoir_data.dy,reservoir_data.Ymax,'OUT_evaluate', false, 0,nf_control);
    obj(opt_counter,1) = opt_inf(1,2);
    obj_temp = obj(opt_counter,1);
    opt_inf_temp = opt_inf;
    % 优化数组，分别放置迭代次数，弥合系数，总体积，有效改造体积，重复改造体积，射孔位置（依次排列），每段排量（依次排列），
    opt_prog(opt_counter, :) = [opt_inf, perf', stage_displacement'];   
    theta1 = perf;     %存放射孔位置
    theta2 = stage_displacement;  %存放每段排量
    dim1 = length(theta1);
    dim2 = length(theta2);   %段数
    % optimization function 
    %输入文件要有一行Iterative_graph
    CONTROL=Hydraulic.value;%是否压裂的参数赋值给CONTROL
    [opt_prog,network,G,FracCell_idx,FracCell_sub,SRV,cellsize] = function_optimization(iterative_graph,opt_counter,iteration,a,c,A,alpha,gamma,dim1,dim2,theta1,theta2,frac_data_opt,Perforation_Data_opt,frac_data_init,Perforation_Data_init,frac_monitor_data,monitor_ctrl,reservoir_data,ExDistance,area,perf,stage_displacement,obj_temp,opt_inf_temp,CONTROL3,CONTROL4,CONTROL5,type,nf_control,evaluate_graph,CONTROL); 
    % 这一步要输出所有步的数据，每一步的裂缝扩展的excel，图，压裂效果评价的excel，图 放到这个里面，OUT_optimize
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%作图模块%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %判断每一步的结果是否需要出
    if iterative_graph==1  
              if type == 0
                   SRV2g111(network,reservoir_data.numStage,FracCell_sub,Ymax,cellsize,reservoir_data.NF_type,reservoir_data.NF_length,reservoir_data.NF_space,'OUT_optimize','优化后有效改造体积范围.jpg',evaluate_graph,CONTROL5);
              else
                   plotFracResults(network,G, FracCell_idx, FracCell_sub, SRV,  cellsize, Ymax, FracData, iteration,reservoir_data.NF_type,reservoir_data.NF_length,reservoir_data.NF_space,'OUT_optimize','优化后有效改造体积范围.jpg',evaluate_graph,CONTROL5)
              end     
    end    
    scriptDir = fileparts(mfilename('fullpath'));
    outDir    = fullfile(scriptDir, 'Opt_Result');
    if ~exist(outDir,'dir')
        mkdir(outDir);
    end
    % 拼接正确的文件名
    outFile = fullfile(outDir, 'Result.xlsx');
    writematrix(opt_prog, outFile, 'Sheet', 'Sheet1');
    function_showTableInMATLAB(opt_prog, '优化过程结果', 300);
    % 1) 迭代编号
    iters = (1:size(opt_prog,1))';     

    % 2) 提取 bridging_coefficient
    bc = opt_prog(:,2);

    % 3) 画图
%     figure;
%     plot(iters, bc, '-o', ...
%      'LineWidth',    1.5, ...
%      'MarkerSize',   6, ...
%      'MarkerFaceColor','b');
%     xlabel('迭代次数','FontSize',12);
%     %ylabel('Bridging Coefficient','FontSize',12);
%     title('优化目标(弥合系数)','FontSize',14);
%     grid on;
%     xticks(min(iters):max(iters));
%     xtickformat('
%     disp('缝网优化程序结束');
end

