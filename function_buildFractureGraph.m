function graph = function_buildFractureGraph(Act_fracture, HeightMap, WidthMap, reservoir_data, Perforation_Data, cfg)
%FUNCTION_BUILDFRACTUREGRAPH 将二维复杂裂缝矩阵转换为节点-边网络。
% 每一个非零裂缝网格是一个节点，相邻裂缝网格之间的连接是一条边。
% 后续压力、流量、支撑剂浓度、砂床和导流能力都在边上计算。

if nargin < 6 || isempty(cfg)
    cfg = readProppantData('');
end

Act_fracture(~isfinite(Act_fracture)) = 0;
[ny, nx] = size(Act_fracture);
dx = reservoir_data.dx;
dy = reservoir_data.dy;

active = Act_fracture > 0;
nodeIndex = zeros(ny, nx);
activeCells = find(active);
numNodes = numel(activeCells);
nodeIndex(activeCells) = 1:numNodes;

[nodeRow, nodeCol] = ind2sub([ny, nx], activeCells);
nodeStage = Act_fracture(activeCells);
nodeX_m = (nodeCol - 0.5) * dx;
nodeY_m = (ny - nodeRow + 0.5) * dy;

edgeN1 = [];
edgeN2 = [];
edgeLength = [];
edgeCell = [];

% 横向和纵向邻接都作为网络边；对角连接暂不加入，避免虚假捷径。
for id = 1:numNodes
    r = nodeRow(id);
    c = nodeCol(id);
    n1 = nodeIndex(r, c);
    if c < nx && nodeIndex(r, c + 1) > 0
        edgeN1(end+1,1) = n1; %#ok<AGROW>
        edgeN2(end+1,1) = nodeIndex(r, c + 1); %#ok<AGROW>
        edgeLength(end+1,1) = dx; %#ok<AGROW>
        edgeCell(end+1,1) = activeCells(id); %#ok<AGROW>
    end
    if r < ny && nodeIndex(r + 1, c) > 0
        edgeN1(end+1,1) = n1; %#ok<AGROW>
        edgeN2(end+1,1) = nodeIndex(r + 1, c); %#ok<AGROW>
        edgeLength(end+1,1) = dy; %#ok<AGROW>
        edgeCell(end+1,1) = activeCells(id); %#ok<AGROW>
    end
end

numEdges = numel(edgeN1);
edgeStage = zeros(numEdges, 1);
edgeHeight = zeros(numEdges, 1);
edgeWidth = zeros(numEdges, 1);
edgeX = zeros(numEdges, 1);
edgeY = zeros(numEdges, 1);
for e = 1:numEdges
    n1 = edgeN1(e);
    n2 = edgeN2(e);
    edgeStage(e) = mode([nodeStage(n1), nodeStage(n2)]);
    [r1, c1] = ind2sub([ny, nx], activeCells(n1));
    [r2, c2] = ind2sub([ny, nx], activeCells(n2));
    h = mean([HeightMap(r1,c1), HeightMap(r2,c2)], 'omitnan');
    w = mean([WidthMap(r1,c1), WidthMap(r2,c2)], 'omitnan');
    edgeHeight(e) = max(h, 0.1);
    edgeWidth(e) = max(w, cfg.minWidth);
    edgeX(e) = mean([nodeX_m(n1), nodeX_m(n2)]);
    edgeY(e) = mean([nodeY_m(n1), nodeY_m(n2)]);
end

sourceNode = chooseStageSourceNodes(nodeStage, nodeX_m, nodeY_m, edgeN1, edgeN2, Perforation_Data);

graph = struct();
graph.numNodes = numNodes;
graph.numEdges = numEdges;
graph.nodeIndex = nodeIndex;
graph.nodeCell = activeCells;
graph.nodeRow = nodeRow;
graph.nodeCol = nodeCol;
graph.nodeX_m = nodeX_m(:);
graph.nodeY_m = nodeY_m(:);
graph.nodeStage = nodeStage(:);
graph.sourceNode = sourceNode;
graph.edgeN1 = edgeN1;
graph.edgeN2 = edgeN2;
graph.edgeLength_m = max(edgeLength, eps);
graph.edgeCell = edgeCell;
graph.edgeStage = edgeStage;
graph.edgeHeight_m = edgeHeight;
graph.edgeWidth_m = edgeWidth;
graph.edgeX_m = edgeX;
graph.edgeY_m = edgeY;
graph.edgeFlow_m3_s = zeros(numEdges, 1);
graph.edgePressureDrop_MPa = zeros(numEdges, 1);
graph.edgeConductance = zeros(numEdges, 1);
graph.nodePressure_MPa = zeros(numNodes, 1);
graph.createdMask = true(numEdges, 1);
end

function sourceNode = chooseStageSourceNodes(nodeStage, nodeX, nodeY, edgeN1, edgeN2, Perforation_Data)
stageIDs = unique(nodeStage(:));
stageIDs(stageIDs == 0) = [];
sourceNode = nan(max(stageIDs), 1);
degree = accumarray([edgeN1; edgeN2], 1, [numel(nodeStage), 1], @sum, 0);
for ii = 1:numel(stageIDs)
    sid = stageIDs(ii);
    idx = find(nodeStage == sid);
    if isempty(idx)
        continue;
    end
    cx = mean(nodeX(idx), 'omitnan');
    cy = mean(nodeY(idx), 'omitnan');
    if sid <= size(Perforation_Data, 1)
        nC = Perforation_Data(sid, 2);
        if isfinite(nC) && nC >= 1
            cols = 3:2:(2 + 2*nC);
            cols = cols(cols <= size(Perforation_Data, 2));
            vals = Perforation_Data(sid, cols);
            vals = vals(isfinite(vals));
            if ~isempty(vals)
                cx = mean(vals);
            end
        end
    end
    score = hypot(nodeX(idx) - cx, nodeY(idx) - cy) ./ max(max(hypot(nodeX(idx)-cx, nodeY(idx)-cy)), eps) ...
        - 0.15 * degree(idx) ./ max(max(degree(idx)), 1);
    [~, best] = min(score);
    sourceNode(sid) = idx(best);
end
end
