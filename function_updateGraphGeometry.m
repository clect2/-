function [graph, state] = function_updateGraphGeometry(oldGraph, oldState, Act_fracture, HeightMap, WidthMap, reservoir_data, Perforation_Data, cfg)
%FUNCTION_UPDATEGRAPHGEOMETRY 根据新的裂缝矩阵更新复杂缝网络。
% 当前 v0.5 最小闭环主要使用最终复杂缝矩阵；保留本函数是为了下一步接入裂缝扩展内循环。

if nargin < 8 || isempty(cfg)
    cfg = readProppantData('');
end

graph = function_buildFractureGraph(Act_fracture, HeightMap, WidthMap, reservoir_data, Perforation_Data, cfg);
state = [];
if nargin < 2 || isempty(oldState) || ~isstruct(oldState) || graph.numEdges == 0
    return;
end

state = initNetworkState(graph, cfg);
if isempty(oldGraph) || ~isstruct(oldGraph) || ~isfield(oldGraph, 'edgeX_m')
    return;
end

% 用边中点最近邻继承上一时刻的支撑剂状态，避免裂缝扩展后状态丢失。
oldXY = [oldGraph.edgeX_m(:), oldGraph.edgeY_m(:)];
newXY = [graph.edgeX_m(:), graph.edgeY_m(:)];
if isempty(oldXY) || isempty(newXY)
    return;
end
for e = 1:graph.numEdges
    d2 = (oldXY(:,1) - newXY(e,1)).^2 + (oldXY(:,2) - newXY(e,2)).^2;
    [dMin, idx] = min(d2);
    if isfinite(dMin) && dMin <= max(reservoir_data.dx, reservoir_data.dy)^2 * 2
        fields = {'mobilePhi','settledVolume_m3','bedHeight_m','flowHeight_m', ...
            'bridged','propped','conductive','relativeConductivity','kfw_postClosure', ...
            'muMix_Pa_s','closedAfterShutIn'};
        for k = 1:numel(fields)
            f = fields{k};
            if isfield(oldState, f) && numel(oldState.(f)) >= idx && isfield(state, f)
                state.(f)(e) = oldState.(f)(idx);
            end
        end
    end
end
end

function state = initNetworkState(graph, cfg)
ne = graph.numEdges;
state = struct();
state.mobilePhi = zeros(ne, 1);
state.settledVolume_m3 = zeros(ne, 1);
state.bedHeight_m = zeros(ne, 1);
state.flowHeight_m = graph.edgeHeight_m;
state.bridged = false(ne, 1);
state.propped = false(ne, 1);
state.conductive = false(ne, 1);
state.relativeConductivity = zeros(ne, 1);
state.kfw_postClosure = zeros(ne, 1);
state.muMix_Pa_s = 0.003 * ones(ne, 1);
state.closedAfterShutIn = true(ne, 1);
state.injectedSolid_m3 = 0;
state.settledSolid_m3 = 0;
state.mobileSolid_m3 = 0;
state.lostSolid_m3 = 0;
state.massBalanceError = 0;
state.cfgSnapshot = cfg;
end
