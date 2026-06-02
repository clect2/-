function state = function_initProppantState(stageID, clusterID, globalClusterID, ...
    X_arr_segment, H_arr_segment, W_arr_segment, H_default, L_default, dy, cfg)
%FUNCTION_INITPROPPANTSTATE 初始化每个簇两翼的 1D 支撑剂状态。
%%先把一个簇的东西两翼，整理成两条一维裂缝廊道
% 后面支撑剂输运、铺置、桥堵、导流能力计算都在这个 state 结构体上继续更新。
%裂缝在哪些网格扩展；
%每段裂缝长度多少；
%每个位置的缝高 H；
%每个位置的开度 W。

%这个位置能容纳多少砂；
%实际铺置了多少砂；
%是否桥堵；
%是否被支撑；
%闭合后有没有导流能力。


%%
% 复杂裂缝仍由二维网格控制；支撑剂只沿等效主缝廊道输运，以降低计算量。
if nargin < 10 || isempty(cfg)  %cfg：支撑剂参数结构体
    cfg = readProppantData('');
end

state = struct();
state.stage = stageID;%当前是第几段
state.cluster = clusterID;%当前段内第几簇
state.globalCluster = globalClusterID;%全模型中的全局簇编号
state.enabled = cfg.enabled;
state.lastTime = 0;
state.wing = repmat(emptyWing(), 1, 2);

for wingID = 1:2  %wingID= 1 和 wingID = 2 分别代表当前簇的两翼。

    x = getCellArrayValue(X_arr_segment, wingID);  %X_arr_segment当前簇两翼的距离剖面
    h = getCellArrayValue(H_arr_segment, wingID);  %H_arr_segment当前簇两翼的开度剖面
    w = getCellArrayValue(W_arr_segment, wingID);

    Lwing = safeWingLength(L_default, wingID);     %L_default默认两翼长度
    if isempty(x)
        nSeg = max(2, ceil(max(Lwing, dy) / max(dy, 1e-6)) + 1);
        x = linspace(0, max(Lwing, dy), nSeg);
    end

    x = x(:).';
    if numel(x) < 2
        x = [0, max(Lwing, dy)];
    end
    x = sort(unique(max(x, 0)));  %左翼虽然在物理坐标里可能是负方向，但在这个一维支撑剂模型里仍然用正距离表示

    h = fitProfile(h, x, H_default);         %H_default默认缝高
    w = fitProfile(w, x, 0.003);   %把 h 和 w 插值到 x 的位置上。如果没有开度数据，就默认0.003m
    w = max(w, cfg.minWidth);       %防止开度为 0 或过小。

    wing = emptyWing();
    wing.wingID = wingID;
    wing.x = x;         %当前翼上的一维距离坐标
    wing.dx = profileDx(x);  %计算每个位置点对应的长度间隔
    wing.height = max(h, 0.1);
    wing.width = w;
    wing.createdLength = 0;
    wing.placedMass = zeros(size(x));
    wing.mobileMass = zeros(size(x));
    wing.placedFraction = zeros(size(x));
    wing.bridged = false(size(x));
    wing.proppedMask = false(size(x));
    wing.conductiveMask = false(size(x));
    wing.relativeConductivity = zeros(size(x));
    wing.kfw = zeros(size(x));
    wing.q_m3_s = 0;
    wing.sourceConcentration = 0;
    wing.proppedLength = 0;
    wing.conductiveLength = 0;
    wing.createdVolume = 0;
    wing.proppedVolume = 0;
    wing.conductiveVolume = 0;
    wing.lastTime = 0;
    state.wing(wingID) = wing;
end
end

function wing = emptyWing()
wing = struct( ...
    'wingID', 0, ...
    'x', [], ...
    'dx', [], ...
    'height', [], ...
    'width', [], ...
    'createdLength', 0, ...
    'placedMass', [], ...
    'mobileMass', [], ...
    'placedFraction', [], ...
    'bridged', [], ...
    'proppedMask', [], ...
    'conductiveMask', [], ...
    'relativeConductivity', [], ...
    'kfw', [], ...
    'q_m3_s', 0, ...
    'sourceConcentration', 0, ...
    'proppedLength', 0, ...
    'conductiveLength', 0, ...
    'createdVolume', 0, ...
    'proppedVolume', 0, ...
    'conductiveVolume', 0, ...
    'lastTime', 0);
end

function value = getCellArrayValue(sourceCell, wingID)
value = [];
try
    if ~isempty(sourceCell) && numel(sourceCell) >= wingID
        value = sourceCell{1, wingID};
    end
catch
    value = [];
end
value = value(:).';
value = value(isfinite(value));
end

function Lwing = safeWingLength(L_default, wingID)
Lwing = 1;
if isempty(L_default)
    return;
end
if numel(L_default) >= wingID
    Lwing = L_default(wingID);
elseif numel(L_default) >= 1
    Lwing = L_default(1);
end
if ~isfinite(Lwing) || Lwing <= 0
    Lwing = 1;
end
end

function prof = fitProfile(prof, x, fallback)
prof = prof(:).';
prof = prof(isfinite(prof));
if isempty(prof)
    prof = fallback * ones(size(x));
elseif numel(prof) == numel(x)
    % already aligned
else
    xi = linspace(min(x), max(x), numel(prof));
    prof = interp1(xi, prof, x, 'linear', 'extrap');
end
prof(~isfinite(prof)) = fallback;
end

function dx = profileDx(x)
if numel(x) < 2
    dx = ones(size(x));
    return;
end
edges = zeros(size(x));
edges(1) = max(x(2) - x(1), eps);
for k = 2:numel(x)
    edges(k) = max(x(k) - x(k-1), eps);
end
dx = edges;
end
