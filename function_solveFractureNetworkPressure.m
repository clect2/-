function [graph, info] = function_solveFractureNetworkPressure(graph, state, stageID, qTotal_m3_s, measuredP_MPa, monitor_ctrl, reservoir_data, cfg)
%FUNCTION_SOLVEFRACTURENETWORKPRESSURE 在复杂缝网络上数值求解压力和边流量。
% 网络边导流系数：g = H * w^3 / (12 * mu * L)。
% 射孔节点作为注入源，裂缝末端节点作为定压边界，求得每条边的流量。

if nargin < 8 || isempty(cfg)
    cfg = readProppantData('');
end
if nargin < 7 || isempty(reservoir_data)
    reservoir_data = struct('PP', 0);
end

ne = graph.numEdges;
nn = graph.numNodes;
info = defaultInfo(stageID);
if ne == 0 || nn == 0
    return;
end

qTotal_m3_s = max(qTotal_m3_s, 0);
closure_MPa = estimateClosureStress(monitor_ctrl, stageID, cfg);
pClosure_Pa = max([closure_MPa, reservoir_data.PP, 0]) * 1e6;
info.closurePressure_MPa = pClosure_Pa / 1e6;

activeEdge = graph.edgeStage == stageID;
if ~any(activeEdge) || qTotal_m3_s <= 0
    graph.nodePressure_MPa = max(pClosure_Pa / 1e6, 0) * ones(nn, 1);
    graph.edgeFlow_m3_s = zeros(ne, 1);
    graph.edgePressureDrop_MPa = zeros(ne, 1);
    return;
end

[flowHeight, muMix, bridgeMask, relCond] = stateFieldsForPressure(graph, state, cfg);
wEff = max(graph.edgeWidth_m, cfg.minWidth);
gEdge = flowHeight .* (wEff .^ 3) ./ max(12 .* muMix .* graph.edgeLength_m, 1e-18);
gEdge(~activeEdge) = 0;
gEdge(bridgeMask & activeEdge) = 0.05 * gEdge(bridgeMask & activeEdge);
gEdge = max(gEdge, 0);

eIdx = find(activeEdge & gEdge > 0);
if isempty(eIdx)
    graph.nodePressure_MPa = max(measuredP_MPa, pClosure_Pa/1e6) * ones(nn, 1);
    graph.edgeFlow_m3_s = zeros(ne, 1);
    graph.edgePressureDrop_MPa = zeros(ne, 1);
    return;
end

B = sparse(numel(eIdx), nn);
for k = 1:numel(eIdx)
    e = eIdx(k);
    B(k, graph.edgeN1(e)) = 1;
    B(k, graph.edgeN2(e)) = -1;
end
G = spdiags(gEdge(eIdx), 0, numel(eIdx), numel(eIdx));
Lmat = B' * G * B;

sourceNode = getSourceNode(graph, stageID);
activeNodes = unique([graph.edgeN1(eIdx); graph.edgeN2(eIdx)]);
if ~ismember(sourceNode, activeNodes)
    dSource = hypot(graph.nodeX_m(activeNodes) - graph.nodeX_m(sourceNode), ...
        graph.nodeY_m(activeNodes) - graph.nodeY_m(sourceNode));
    [~, nearID] = min(dSource);
    sourceNode = activeNodes(nearID);
end
degree = accumarray([graph.edgeN1(eIdx); graph.edgeN2(eIdx)], 1, [nn, 1], @sum, 0);
fixed = false(nn, 1);
fixed(activeNodes(degree(activeNodes) <= 1)) = true;
fixed(sourceNode) = false;
if ~any(fixed(activeNodes))
    d = hypot(graph.nodeX_m(activeNodes) - graph.nodeX_m(sourceNode), ...
        graph.nodeY_m(activeNodes) - graph.nodeY_m(sourceNode));
    [~, farID] = max(d);
    fixed(activeNodes(farID)) = true;
end
unknown = activeNodes(~fixed(activeNodes));
fixedNodes = find(fixed);

b = zeros(nn, 1);
b(sourceNode) = qTotal_m3_s;

p = pClosure_Pa * ones(nn, 1);
if ~isempty(unknown)
    Luu = Lmat(unknown, unknown);
    Luf = Lmat(unknown, fixedNodes);
    rhs = b(unknown) - Luf * p(fixedNodes);
    nCheck = min(size(Luu, 1), 20);
    if nCheck > 0 && rcond(full(Luu(1:nCheck, 1:nCheck))) < 1e-14
        diagScale = max(abs(diag(Luu)));
        if isempty(diagScale) || ~isfinite(diagScale) || diagScale <= 0
            diagScale = 1e-18;
        end
        Luu = Luu + speye(size(Luu)) * diagScale * 1e-9;
    end
    p(unknown) = Luu \ rhs;
end
p(~isfinite(p)) = pClosure_Pa;
p = max(p, pClosure_Pa);

rawEdgeFlow = zeros(ne, 1);
rawEdgeDrop = zeros(ne, 1);
for e = eIdx(:).'
    dp = p(graph.edgeN1(e)) - p(graph.edgeN2(e));
    rawEdgeFlow(e) = gEdge(e) * dp;
    rawEdgeDrop(e) = abs(dp) / 1e6;
end

perfFriction = cfg.perfFrictionCoeffMPa * (qTotal_m3_s * 60) ^ 2;
bridgePenalty = cfg.bridgePressurePenaltyMPa * mean(double(bridgeMask(activeEdge)), 'omitnan');
rawModelP = max(p(activeNodes)) / 1e6 + perfFriction + bridgePenalty;

% 说明：狭缝流公式只描述已打开裂缝内的黏性压降，常会低估现场泵压。
% 这里保留网络求得的流量分配，但用实测压力反推一个等效阻力系数，
% 把近井曲折、粗糙缝面、未解析小分支等阻力折算到网络压力场中。
% 这样得到的是“压力校正后的网络压力分布”，更适合当前反演和图件解释。
closure_MPa = pClosure_Pa / 1e6;
rawNetworkDrop_MPa = max(max(p(activeNodes)) / 1e6 - closure_MPa, 0);
targetNetworkDrop_MPa = measuredP_MPa - closure_MPa - perfFriction - bridgePenalty;
pressureScale = 1;
if isfinite(targetNetworkDrop_MPa) && targetNetworkDrop_MPa > 0 && rawNetworkDrop_MPa > 1e-9
    pressureScale = targetNetworkDrop_MPa / rawNetworkDrop_MPa;
    pressureScale = min(max(pressureScale, 0.05), 1.0e6);
    p(activeNodes) = pClosure_Pa + (p(activeNodes) - pClosure_Pa) * pressureScale;
end

edgeFlow = rawEdgeFlow;
edgeDrop = rawEdgeDrop * pressureScale;
calibratedConductance = gEdge;
calibratedConductance(eIdx) = gEdge(eIdx) ./ max(pressureScale, eps);
modelP = max(p(activeNodes)) / 1e6 + perfFriction + bridgePenalty;

graph.nodePressure_MPa = p / 1e6;
graph.edgeFlow_m3_s = edgeFlow;
graph.edgePressureDrop_MPa = edgeDrop;
graph.edgeConductance = calibratedConductance;

info.rawModelPressure_MPa = max(rawModelP, 0);
info.pressureCalibrationFactor = pressureScale;
info.modelPressure_MPa = max(modelP, 0);
info.measuredPressure_MPa = measuredP_MPa;
info.maxPressureDrop_MPa = max(edgeDrop(activeEdge), [], 'omitnan');
info.perforationFriction_MPa = perfFriction;
info.bridgePenalty_MPa = bridgePenalty;
info.meanRelativeConductivity = mean(relCond(activeEdge), 'omitnan');
if ~isfinite(info.meanRelativeConductivity)
    info.meanRelativeConductivity = 0;
end
end

function [flowHeight, muMix, bridgeMask, relCond] = stateFieldsForPressure(graph, state, cfg)
ne = graph.numEdges;
flowHeight = graph.edgeHeight_m;
muMix = 0.003 * ones(ne, 1);
bridgeMask = false(ne, 1);
relCond = ones(ne, 1);
if isempty(state) || ~isstruct(state) || ~isfield(state, 'flowHeight_m') || numel(state.flowHeight_m) ~= ne
    return;
end
flowHeight = min(max(state.flowHeight_m(:), 0.05), graph.edgeHeight_m);
if isfield(state, 'muMix_Pa_s')
    muMix = max(state.muMix_Pa_s(:), 0.0005);
end
if isfield(state, 'bridged')
    bridgeMask = logical(state.bridged(:));
end
if isfield(state, 'relativeConductivity')
    relCond = max(state.relativeConductivity(:), 0);
end
end

function sourceNode = getSourceNode(graph, stageID)
sourceNode = [];
if isfield(graph, 'sourceNode') && numel(graph.sourceNode) >= stageID && isfinite(graph.sourceNode(stageID))
    sourceNode = graph.sourceNode(stageID);
end
if isempty(sourceNode)
    idx = find(graph.nodeStage == stageID, 1, 'first');
    if isempty(idx)
        idx = 1;
    end
    sourceNode = idx;
end
end

function closure = estimateClosureStress(monitor_ctrl, stageID, cfg)
closure = cfg.closureStressMPa;
try
    allData = monitor_ctrl.ALLDATA;
    if ~isempty(allData) && size(allData,2) >= 13
        stageRows = min(max(stageID, 1), size(allData,1));
        c = allData(stageRows, 13);
        if isfinite(c) && c > 0
            closure = c;
        end
    end
catch
end
end

function info = defaultInfo(stageID)
info = struct('stageID', stageID, 'closurePressure_MPa', 0, ...
    'modelPressure_MPa', 0, 'rawModelPressure_MPa', 0, ...
    'pressureCalibrationFactor', 1, 'measuredPressure_MPa', 0, ...
    'maxPressureDrop_MPa', 0, 'perforationFriction_MPa', 0, ...
    'bridgePenalty_MPa', 0, 'meanRelativeConductivity', 0);
end
