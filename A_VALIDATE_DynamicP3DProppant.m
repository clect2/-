% A_VALIDATE_DynamicP3DProppant
% v0.4 动态 P3D-压力-支撑剂验证入口。
% 说明：
% 1) 本脚本只做单簇、单翼、直缝验证，不改旧的复杂缝网主流程。
% 2) 第 1 个时间步强制认为是前置液，只扩展裂缝，不进入支撑剂。
% 3) 第 2 个时间步开始读取入口砂浓度，动态更新支撑剂、压力和导流能力。
% 4) 本脚本不保存 Excel、图片或 MAT 文件，只在 MATLAB 窗口显示 3 个核心图。

clc; clear; close all;
set(0, 'DefaultFigureVisible', 'on');
set(0, 'DefaultFigureWindowStyle', 'normal');  % 强制使用独立普通图窗，避免图窗被停靠或隐藏。

%% ---------------- 用户可改的验证对象 ----------------
stageID = 1;      % 验证第几段。当前 INPUT 有 3 段，可改为 1、2 或 3。
clusterID = 1;    % 验证当前段内第几簇。
wingID = 1;       % 验证哪一翼。1 和 2 都按正向缝长坐标处理。

%% ---------------- 读取当前工程输入 ----------------
[fracData, ~] = readFracturingData(fullfile('INPUT', 'Fracturing_construction_parameters.txt'));
[~, monitorCtrl, PerforationData] = readFracMonitorData(fullfile('INPUT', 'Fracturing_section_parameters.txt'));
reservoirData = readReservoirData(fullfile('INPUT', 'Basic_Parameters.txt'));
proppantCfg = readProppantData(fullfile('INPUT', 'Proppant_parameters.txt'));

%% ---------------- 构造动态施工时间表 ----------------
% 优先读取 INPUT\Dynamic_proppant_schedule.txt；若不存在，就用当前压裂压力排量数据和默认砂浓度 ramp。
schedule = function_buildDynamicSchedule(fracData, stageID, proppantCfg, fullfile('INPUT', 'Dynamic_proppant_schedule.txt'));
if isempty(schedule.time_s)
    error('动态验证失败：没有读到第 %d 段施工数据。', stageID);
end

%% ---------------- 构造 P3D 参数 ----------------
p3dParams = function_dynamicP3DParams(monitorCtrl, reservoirData, PerforationData, stageID, clusterID, wingID, proppantCfg);

%% ---------------- 动态时间步循环 ----------------
state = [];
history = repmat(emptyDynamicHistory(), numel(schedule.time_s), 1);

for it = 1:numel(schedule.time_s)
    t_s = schedule.time_s(it);
    if it == 1
        dt_s = 0;
    else
        dt_s = max(schedule.time_s(it) - schedule.time_s(it-1), 0);
    end

    qTotal_m3_s = max(schedule.rate_m3_s(it), 0);
    qWing_m3_s = qTotal_m3_s / max(p3dParams.numClusters, 1) / 2;
    pWell_MPa = max(schedule.pressure_MPa(it), reservoirData.PP);

    % 第 1 个时间步作为前置液阶段，入口支撑剂体积分数强制为 0。
    if it == 1
        phiIn = 0;
    else
        phiIn = max(schedule.phi_s(it), 0);
    end

    % 第一次先按清洁液几何计算 P3D 剖面，得到当前裂缝长度、缝高和开度。
    profile0 = function_dynamicP3DProfile(qWing_m3_s, max(t_s, 60), pWell_MPa, p3dParams, proppantCfg, []);

    % 依据当前 P3D 剖面更新一维支撑剂状态。
    state = function_updateDynamicProppant1D(state, profile0, phiIn, dt_s, schedule.proppantType{it}, proppantCfg);

    % 用更新后的砂床、桥堵和混合黏度重新计算沿缝长压力剖面。
    profile = function_dynamicP3DProfile(qWing_m3_s, max(t_s, 60), pWell_MPa, p3dParams, proppantCfg, state);

    % 把当前时刻存入内存历史。注意：不写文件，只用于画图。
    history(it).time_s = t_s;
    history(it).time_min = t_s / 60;
    history(it).rate_m3_s = qWing_m3_s;
    history(it).pressureWell_MPa = pWell_MPa;
    history(it).phiIn = phiIn;
    history(it).proppantType = schedule.proppantType{it};
    history(it).profile = profile;
    history(it).state = state;
end

%% ---------------- 控制台检查 ----------------
lastState = history(end).state;
createdLength = max(history(end).profile.x_m);
proppedLength = sum(lastState.dx_m(lastState.propped));
conductiveLength = sum(lastState.dx_m(lastState.conductive));
fprintf('v0.4 动态验证完成：第 %d 段，第 %d 簇，第 %d 翼。\n', stageID, clusterID, wingID);
fprintf('created length = %.2f m, propped length = %.2f m, conductive length = %.2f m。\n', createdLength, proppedLength, conductiveLength);
fprintf('检查关系：conductive <= propped <= created，应为 %.2f <= %.2f <= %.2f。\n', conductiveLength, proppedLength, createdLength);

%% ---------------- 只显示图，不保存 ----------------
function_plotDynamicP3DProppant(history, proppantCfg);
figHandles = findall(0, 'Type', 'figure');
fprintf('已打开 %d 个动态图窗。若界面没有弹出，请在 MATLAB 命令窗口输入 figure(figHandles(1)) 或检查图窗是否被最小化。\n', numel(figHandles));

function h = emptyDynamicHistory()
h = struct('time_s', 0, 'time_min', 0, 'rate_m3_s', 0, 'pressureWell_MPa', 0, ...
    'phiIn', 0, 'proppantType', '', 'profile', [], 'state', []);
end