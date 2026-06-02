function summary = function_exportComplexNetworkResults(graph, state, history, pressureRows, Act_fracture, outDir, cfg)
%FUNCTION_EXPORTCOMPLEXNETWORKRESULTS 输出复杂缝网络图耦合的少量核心结果。
% 只保存 Excel，核心诊断图直接在 MATLAB 窗口显示，不保存图片文件。

if nargin < 7 || isempty(cfg)
    cfg = readProppantData('');
end
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

[ny, nx] = size(Act_fracture);
ProppedMap = zeros(ny, nx);
ConductiveMap = zeros(ny, nx);
ConductivityMap = zeros(ny, nx);
PressureMap = nan(ny, nx);
PhiMap = zeros(ny, nx);
BedMap = zeros(ny, nx);

if isempty(state) || ~isstruct(state) || ~isfield(state, 'propped')
    state = emptyStateLikeGraph(graph);
end

% 压力图不使用最终停泵状态，而是选取最后一个仍有流量的历史快照。
% 否则关停段会把全网压力重置为闭合压力，图上看起来就会完全一样。
pressureGraph = selectPressureGraph(history, graph);

for e = 1:graph.numEdges
    cellID = graph.edgeCell(e);
    if cellID < 1 || cellID > numel(Act_fracture)
        continue;
    end
    if state.propped(e)
        ProppedMap(cellID) = Act_fracture(cellID);
    end
    if state.conductive(e)
        ConductiveMap(cellID) = Act_fracture(cellID);
    end
    ConductivityMap(cellID) = state.relativeConductivity(e);
    PhiMap(cellID) = state.mobilePhi(e);
    BedMap(cellID) = state.bedHeight_m(e);
end
for n = 1:pressureGraph.numNodes
    cellID = pressureGraph.nodeCell(n);
    if cellID >= 1 && cellID <= numel(Act_fracture)
        PressureMap(cellID) = pressureGraph.nodePressure_MPa(n);
    end
end

dxdy = inferCellArea(graph, Act_fracture);
createdArea = nnz(Act_fracture > 0) * dxdy;
proppedArea = nnz(ProppedMap > 0) * dxdy;
conductiveArea = nnz(ConductiveMap > 0) * dxdy;
createdVolume = sum(graph.edgeHeight_m .* graph.edgeWidth_m .* graph.edgeLength_m, 'omitnan');
proppedVolume = sum(graph.edgeHeight_m(state.propped) .* graph.edgeWidth_m(state.propped) .* graph.edgeLength_m(state.propped), 'omitnan');
conductiveVolume = sum(graph.edgeHeight_m(state.conductive) .* graph.edgeWidth_m(state.conductive) .* graph.edgeLength_m(state.conductive), 'omitnan');

summary = struct();
summary.CreatedArea_m2 = createdArea;
summary.ProppedArea_m2 = min(proppedArea, createdArea);
summary.ConductiveArea_m2 = min(conductiveArea, summary.ProppedArea_m2);
summary.CreatedFractureVolume_m3 = max(createdVolume, 0);
summary.ProppedFractureVolume_m3 = min(max(proppedVolume, 0), summary.CreatedFractureVolume_m3);
summary.ConductiveFractureVolume_m3 = min(max(conductiveVolume, 0), summary.ProppedFractureVolume_m3);
summary.MeanRelativeConductivity = mean(state.relativeConductivity, 'omitnan');
summary.BridgedEdgeFraction = mean(double(state.bridged), 'omitnan');
summary.MassBalanceError = state.massBalanceError;

writeCoreTables(outDir, pressureRows, graph, state, summary);
writeCoreMaps(outDir, ProppedMap, ConductiveMap, ConductivityMap, PressureMap, PhiMap, BedMap);
plotCoreFigures(outDir, Act_fracture, ProppedMap, ConductiveMap, ConductivityMap, PressureMap, PhiMap, BedMap, history);
end

function writeCoreTables(outDir, pressureRows, graph, state, summary)
if ~isempty(pressureRows)
    pressureNames = {'Stage','TimeIndex','Time_min', ...
        'MeasuredPressure_MPa','ModelPressure_MPa','Rate_m3_min', ...
        'NetworkPressureDrop_MPa','PerforationFriction_MPa','BridgePenalty_MPa', ...
        'MeanRelativeConductivity','RawModelPressure_MPa','PressureCalibrationFactor'};
    pressureNames = pressureNames(1:min(size(pressureRows, 2), numel(pressureNames)));
    T = array2table(pressureRows(:,1:numel(pressureNames)), 'VariableNames', pressureNames);
    writetable(T, fullfile(outDir, 'ComplexNetworkPressureFit.xlsx'));
end

SummaryTable = struct2table(summary);
writetable(SummaryTable, fullfile(outDir, 'ComplexNetworkConductiveSummary.xlsx'));

EdgeTable = table((1:graph.numEdges).', graph.edgeStage(:), graph.edgeX_m(:), graph.edgeY_m(:), ...
    graph.edgeLength_m(:), graph.edgeHeight_m(:), graph.edgeWidth_m(:), ...
    graph.edgeFlow_m3_s(:), graph.edgePressureDrop_MPa(:), state.mobilePhi(:), ...
    state.bedHeight_m(:), state.relativeConductivity(:), state.bridged(:), ...
    state.propped(:), state.conductive(:), state.closedAfterShutIn(:), ...
    'VariableNames', {'EdgeID','Stage','X_m','Y_m','Length_m','Height_m','Width_m', ...
    'Flow_m3_s','PressureDrop_MPa','MobilePhi','BedHeight_m','RelativeConductivity', ...
    'Bridged','Propped','Conductive','ClosedAfterShutIn'});
writetable(EdgeTable, fullfile(outDir, 'ComplexNetworkEdgeState.xlsx'));
end

function writeCoreMaps(outDir, ProppedMap, ConductiveMap, ConductivityMap, PressureMap, PhiMap, BedMap)
writematrix(ProppedMap, fullfile(outDir, 'ProppedMap_network.xlsx'));
writematrix(ConductiveMap, fullfile(outDir, 'ConductiveMap_network.xlsx'));
writematrix(ConductivityMap, fullfile(outDir, 'RelativeConductivityMap_network.xlsx'));
writematrix(PressureMap, fullfile(outDir, 'PressureMap_network.xlsx'));
writematrix(PhiMap, fullfile(outDir, 'MobilePhiMap_network.xlsx'));
writematrix(BedMap, fullfile(outDir, 'BedHeightMap_network.xlsx'));
end

function plotCoreFigures(~, Act_fracture, ProppedMap, ConductiveMap, ConductivityMap, PressureMap, PhiMap, BedMap, history)
%PLOTCOREFIGURES 逐个显示复杂缝网络诊断图。
% 说明：这里只负责在 MATLAB 窗口中显示图件，不保存 JPG/PNG/PDF。
% 每个物理量单独一个 figure，避免多张图挤在同一窗口里看不清。

showMatrixFigure(Act_fracture > 0, '造缝区域 created', '横向网格位置 / m', '裂缝延伸方向 / m', true, [80 80 720 620]);

% created/propped/conductive 三类裂缝状态叠加图：
% 红色表示有导流能力裂缝，绿色表示铺砂但导流能力不足裂缝，蓝色表示已造缝但未铺砂裂缝。
overlay = zeros([size(Act_fracture), 3]);
overlay(:,:,1) = ConductiveMap > 0;
overlay(:,:,2) = ProppedMap > 0 & ConductiveMap == 0;
overlay(:,:,3) = Act_fracture > 0 & ProppedMap == 0;
figure('Name','created/propped/conductive 叠加图', 'Visible','on', 'Color','w', 'Position',[130 100 720 620]);
image(overlay); axis image; set(gca,'YDir','normal');
title('created/propped/conductive 叠加图');
xlabel('横向网格位置 / m'); ylabel('裂缝延伸方向 / m');
box on; drawnow;

showMatrixFigure(ConductivityMap, '相对导流能力', '横向网格位置 / m', '裂缝延伸方向 / m', true, [180 120 720 620]);
showMatrixFigure(PhiMap, '悬浮砂体积分数', '横向网格位置 / m', '裂缝延伸方向 / m', true, [230 140 720 620]);
showMatrixFigure(PressureMap, '网络压力分布 / MPa', '横向网格位置 / m', '裂缝延伸方向 / m', true, [280 160 720 620]);
showMatrixFigure(BedMap, '砂床高度 / m', '横向网格位置 / m', '裂缝延伸方向 / m', true, [330 180 720 620]);

if ~isempty(history)
    p = arrayfun(@(h) mean(h.graph.nodePressure_MPa, 'omitnan'), history);
    t = [history.time_min];
    figure('Name','复杂缝网络平均压力历史', 'Visible','on', 'Color','w', 'Position',[380 200 760 420]);
    plot(t, p, 'LineWidth', 1.5); grid on; box on;
    xlabel('施工时间 / min'); ylabel('网络平均压力 / MPa');
    title('复杂缝网络平均压力历史');
    drawnow;
end
shg;
end

function showMatrixFigure(M, figName, xLabelText, yLabelText, showBar, figPos)
%SHOWMATRIXFIGURE 显示单个二维场图。
% M 为要显示的二维矩阵；showBar 控制是否显示颜色条；figPos 控制窗口位置。
if nargin < 6 || isempty(figPos)
    figPos = [140 100 720 620];
end
figure('Name', figName, 'Visible','on', 'Color','w', 'Position',figPos);
hImg = imagesc(M); axis image; set(gca,'YDir','normal');
if any(isnan(M(:)))
    set(hImg, 'AlphaData', isfinite(M));
    set(gca, 'Color', [1 1 1]);
end
title(figName);
xlabel(xLabelText); ylabel(yLabelText);
if showBar
    colorbar;
end
box on; drawnow;
end
function pressureGraph = selectPressureGraph(history, fallbackGraph)
%SELECTPRESSUREGRAPH 选择用于显示压力分布的网络快照。
% 优先选择最后一个仍有边流量的时间步；若全部为停泵状态，则退回最终 graph。
pressureGraph = fallbackGraph;
if isempty(history)
    return;
end
for k = numel(history):-1:1
    if ~isfield(history(k), 'graph') || isempty(history(k).graph)
        continue;
    end
    g = history(k).graph;
    if ~isfield(g, 'edgeFlow_m3_s') || ~isfield(g, 'nodePressure_MPa')
        continue;
    end
    totalFlow = sum(abs(g.edgeFlow_m3_s), 'omitnan');
    finitePressure = g.nodePressure_MPa(isfinite(g.nodePressure_MPa));
    if totalFlow > 1e-12 && ~isempty(finitePressure)
        pressureGraph = g;
        return;
    end
end
end
function A = inferCellArea(graph, Act_fracture)
if graph.numNodes > 1
    ux = unique(round(graph.nodeX_m * 1e9) / 1e9);
    uy = unique(round(graph.nodeY_m * 1e9) / 1e9);
    dx = min(diff(sort(ux)));
    dy = min(diff(sort(uy)));
    if isempty(dx) || ~isfinite(dx) || dx <= 0
        dx = 1;
    end
    if isempty(dy) || ~isfinite(dy) || dy <= 0
        dy = 1;
    end
    A = dx * dy;
else
    A = 1 / max(nnz(Act_fracture > 0), 1);
end
end

function state = emptyStateLikeGraph(graph)
ne = graph.numEdges;
state = struct('mobilePhi', zeros(ne,1), 'settledVolume_m3', zeros(ne,1), ...
    'bedHeight_m', zeros(ne,1), 'flowHeight_m', graph.edgeHeight_m, ...
    'bridged', false(ne,1), 'propped', false(ne,1), 'conductive', false(ne,1), ...
    'relativeConductivity', zeros(ne,1), 'kfw_postClosure', zeros(ne,1), ...
    'muMix_Pa_s', 0.003*ones(ne,1), 'closedAfterShutIn', true(ne,1), ...
    'injectedSolid_m3', 0, 'mobileSolid_m3', 0, 'settledSolid_m3', 0, ...
    'lostSolid_m3', 0, 'massBalanceError', 0);
end
