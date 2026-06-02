% A_MAIN_ComplexNetwork
% v0.5 复杂缝网络图压力-支撑剂-导流耦合入口。
% 说明：
% 1) 本入口不覆盖旧 A_MAIN.m，也不删除旧 1D 支撑剂廊道模型。
% 2) 当前版本优先复用 OUT_propagate\裂缝形态数据.xlsx 中的复杂缝矩阵。
% 3) 在复杂缝网络图上计算压力、边流量、支撑剂铺置、桥堵和闭合后导流能力。
% 4) Excel 结果保存到 OUT_evaluate\ComplexNetwork，核心诊断图只在 MATLAB 窗口显示。

clc; clear; close all;
set(0, 'DefaultFigureVisible', 'on');   % v0.5 网络诊断图直接显示，不保存 jpg。

%% 读取基础输入
reservoir_data = readReservoirData(fullfile('INPUT', 'Basic_Parameters.txt'));
[~, monitor_ctrl, Perforation_Data] = readFracMonitorData(fullfile('INPUT', 'Fracturing_section_parameters.txt'));
[frac_data, ~] = readFracturingData(fullfile('INPUT', 'Fracturing_construction_parameters.txt'));
cfg = readProppantData(fullfile('INPUT', 'Proppant_parameters.txt'));

outDir = fullfile(pwd, 'OUT_evaluate', 'ComplexNetwork');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

%% 读取已有复杂缝矩阵和 P3D 缝高/开度场
fractureFile = fullfile('OUT_propagate', '裂缝形态数据.xlsx');
if ~isfile(fractureFile)
    error(['未找到 OUT_propagate\\裂缝形态数据.xlsx。请先运行 A_MAIN.m 得到复杂缝形态，', ...
        '再运行 A_MAIN_ComplexNetwork.m 做网络图压力-支撑剂-导流耦合。']);
end
Act_fracture = readmatrix(fractureFile);
Act_fracture(~isfinite(Act_fracture)) = 0;

heightFile = fullfile('OUT_propagate', 'HeightCompare', 'P3DHeight_HeightMap.xlsx');
widthFile  = fullfile('OUT_propagate', 'HeightCompare', 'P3DHeight_WidthMap.xlsx');
if isfile(heightFile)
    HeightMap = readmatrix(heightFile);
else
    HeightMap = zeros(size(Act_fracture)) + 10;
end
if isfile(widthFile)
    WidthMap = readmatrix(widthFile);
else
    WidthMap = zeros(size(Act_fracture)) + 0.003;
end
HeightMap = fitMatrixSize(HeightMap, size(Act_fracture), 10);
WidthMap = fitMatrixSize(WidthMap, size(Act_fracture), 0.003);

%% 构建复杂缝网络图
graph = function_buildFractureGraph(Act_fracture, HeightMap, WidthMap, ...
    reservoir_data, Perforation_Data, cfg);
if graph.numEdges == 0
    error('复杂缝网络为空，无法进行网络压力-支撑剂计算。');
end

%% 构造施工时间表，并按段逐步推进
sectionNames = fieldnames(frac_data);
allPressureRows = [];
state = [];
history = struct('time_min', {}, 'pressure_MPa', {}, 'graph', {}, 'state', {});

for stageID = 1:min(numel(sectionNames), max(Perforation_Data(:,1)))
    schedule = function_buildTreatmentSchedule(frac_data, stageID, cfg, ...
        fullfile('INPUT', 'Dynamic_proppant_schedule.txt'));
    if isempty(schedule.time_s)
        continue;
    end

    stageMask = graph.edgeStage == stageID;
    if ~any(stageMask)
        continue;
    end

    for it = 1:numel(schedule.time_s)
        if it == 1
            dt_s = 0;
            phiIn = 0;
        else
            dt_s = max(schedule.time_s(it) - schedule.time_s(it-1), 0);
            phiIn = schedule.phi_s(it);
        end

        qTotal_m3_s = max(schedule.rate_m3_s(it), 0);
        measuredP_MPa = max(schedule.pressure_MPa(it), reservoir_data.PP);

        [graph, pInfo] = function_solveFractureNetworkPressure(graph, state, ...
            stageID, qTotal_m3_s, measuredP_MPa, monitor_ctrl, reservoir_data, cfg);

        state = function_updateNetworkProppant(graph, state, stageID, ...
            phiIn, dt_s, cfg);

        [graph, pInfo] = function_solveFractureNetworkPressure(graph, state, ...
            stageID, qTotal_m3_s, measuredP_MPa, monitor_ctrl, reservoir_data, cfg);

        hidx = numel(history) + 1;
        history(hidx).time_min = schedule.time_s(it) / 60;
        history(hidx).pressure_MPa = measuredP_MPa;
        history(hidx).graph = graph;
        history(hidx).state = state;

        allPressureRows = [allPressureRows; stageID, it, schedule.time_s(it)/60, ...
            measuredP_MPa, pInfo.modelPressure_MPa, qTotal_m3_s * 60, ...
            pInfo.maxPressureDrop_MPa, pInfo.perforationFriction_MPa, ...
            pInfo.bridgePenalty_MPa, pInfo.meanRelativeConductivity, ...
            pInfo.rawModelPressure_MPa, pInfo.pressureCalibrationFactor]; %#ok<AGROW>
    end
end

%% 输出少量核心结果
result = function_exportComplexNetworkResults(graph, state, history, ...
    allPressureRows, Act_fracture, outDir, cfg);

fprintf('v0.5 复杂缝网络图耦合完成。\n');
fprintf('Created area = %.2f m2, Propped area = %.2f m2, Conductive area = %.2f m2。\n', ...
    result.CreatedArea_m2, result.ProppedArea_m2, result.ConductiveArea_m2);
fprintf('结果目录：%s\n', outDir);

function A = fitMatrixSize(A, targetSize, fallback)
if isempty(A)
    A = fallback * ones(targetSize);
    return;
end
A(~isfinite(A)) = fallback;
if isequal(size(A), targetSize)
    return;
end
B = fallback * ones(targetSize);
nr = min(size(A,1), targetSize(1));
nc = min(size(A,2), targetSize(2));
B(1:nr, 1:nc) = A(1:nr, 1:nc);
A = B;
end
