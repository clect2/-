function Volume3D = function_calculatetarget_3DHeight(Act_fracture, ProppedMap, ConductiveMap, SRV, HeightMap, dx, dy, ExDistance, WidthMap, modelName)
%FUNCTION_CALCULATETARGET_3DHEIGHT 计算三种缝高模型下的 created/propped/conductive 三维体积。
% 核心思想：二维缝网仍描述裂缝平面形态，缝高场把二维面积积分为三维 SRV；开度场用于估算裂缝孔隙体积。
if nargin < 9 || isempty(WidthMap)
    WidthMap = zeros(size(Act_fracture));
end
if nargin < 10 || isempty(modelName)
    modelName = 'HeightModel';
end
if nargin < 8 || isempty(ExDistance)
    ExDistance = 0;
end
if nargin < 7 || isempty(dy)
    dy = dx;
end
if isempty(ProppedMap)
    ProppedMap = zeros(size(Act_fracture));
end
if isempty(ConductiveMap)
    ConductiveMap = zeros(size(Act_fracture));
end

HeightMap = resizeLike(HeightMap, size(Act_fracture));
WidthMap = resizeLike(WidthMap, size(Act_fracture));
ProppedMap = resizeLike(ProppedMap, size(Act_fracture));
ConductiveMap = resizeLike(ConductiveMap, size(Act_fracture));

HeightMap(~isfinite(HeightMap) | HeightMap < 0) = 0;
WidthMap(~isfinite(WidthMap) | WidthMap < 0) = 0;

createdMask = Act_fracture > 0;
proppedMask = (ProppedMap > 0) & createdMask;
conductiveMask = (ConductiveMap > 0) & proppedMask;

cellArea = dx * dy;
cellLength = max(dx, dy);

[createdSRV, createdRepeatedSRV] = stageExpandedVolume(Act_fracture, HeightMap, dx, dy, ExDistance);
[proppedSRV, proppedRepeatedSRV] = stageExpandedVolume(ProppedMap .* proppedMask, HeightMap, dx, dy, ExDistance);
[conductiveSRV, conductiveRepeatedSRV] = stageExpandedVolume(ConductiveMap .* conductiveMask, HeightMap, dx, dy, ExDistance);

Volume3D = struct();
Volume3D.HeightModel = char(modelName);
Volume3D.CreatedArea2D_m2 = nnz(createdMask) * cellArea;
Volume3D.ProppedArea2D_m2 = min(nnz(proppedMask) * cellArea, Volume3D.CreatedArea2D_m2);
Volume3D.ConductiveArea2D_m2 = min(nnz(conductiveMask) * cellArea, Volume3D.ProppedArea2D_m2);
Volume3D.CreatedFractureVolume_m3 = fractureVoidVolume(createdMask, HeightMap, WidthMap, cellLength);
Volume3D.ProppedFractureVolume_m3 = min(fractureVoidVolume(proppedMask, HeightMap, WidthMap, cellLength), Volume3D.CreatedFractureVolume_m3);
Volume3D.ConductiveFractureVolume_m3 = min(fractureVoidVolume(conductiveMask, HeightMap, WidthMap, cellLength), Volume3D.ProppedFractureVolume_m3);
Volume3D.CreatedSRV_m3 = max(createdSRV, 0);
Volume3D.ProppedSRV_m3 = min(max(proppedSRV, 0), Volume3D.CreatedSRV_m3);
Volume3D.ConductiveSRV_m3 = min(max(conductiveSRV, 0), Volume3D.ProppedSRV_m3);
Volume3D.CreatedRepeatedSRV_m3 = max(createdRepeatedSRV, 0);
Volume3D.ProppedRepeatedSRV_m3 = min(max(proppedRepeatedSRV, 0), Volume3D.CreatedRepeatedSRV_m3);
Volume3D.ConductiveRepeatedSRV_m3 = min(max(conductiveRepeatedSRV, 0), Volume3D.ProppedRepeatedSRV_m3);
Volume3D.ProppedCreatedSRVRatio = safeRatio(Volume3D.ProppedSRV_m3, Volume3D.CreatedSRV_m3);
Volume3D.ConductiveProppedSRVRatio = safeRatio(Volume3D.ConductiveSRV_m3, Volume3D.ProppedSRV_m3);
Volume3D.HasSRVStruct = ~isempty(SRV);
Volume3D.NoNaNInf = allFiniteStruct(Volume3D);
Volume3D.NonEmptyHeightMap = any(HeightMap(createdMask) > 0);
end

function mapOut = resizeLike(mapIn, targetSize)
mapOut = zeros(targetSize);
if isempty(mapIn)
    return;
end
rows = min(targetSize(1), size(mapIn, 1));
cols = min(targetSize(2), size(mapIn, 2));
mapOut(1:rows, 1:cols) = mapIn(1:rows, 1:cols);
end

function v = fractureVoidVolume(mask, heightMap, widthMap, cellLength)
% 裂缝孔隙体积按高度、开度和网格代表长度积分。
if ~any(mask(:))
    v = 0;
    return;
end
v = sum(heightMap(mask) .* widthMap(mask) .* cellLength, 'omitnan');
if ~isfinite(v)
    v = 0;
end
end

function [srvVolume, repeatedVolume] = stageExpandedVolume(stageMap, heightMap, dx, dy, ExDistance)
% 对每一段分别扩展有效动用范围，交叠单元计入重复改造体积。
stageIDs = unique(stageMap(:));
stageIDs(stageIDs == 0 | ~isfinite(stageIDs)) = [];
countMap = zeros(size(stageMap));
heightUnion = zeros(size(stageMap));

for k = 1:numel(stageIDs)
    sourceMask = stageMap == stageIDs(k);
    if ~any(sourceMask(:))
        continue;
    end
    expandedMask = expandMaskByDistance(sourceMask, dx, dy, ExDistance);
    localHeight = heightMap;
    sourceHeight = heightMap(sourceMask & heightMap > 0);
    if isempty(sourceHeight)
        meanHeight = mean(heightMap(heightMap > 0), 'omitnan');
    else
        meanHeight = mean(sourceHeight, 'omitnan');
    end
    if ~isfinite(meanHeight) || meanHeight <= 0
        meanHeight = 0;
    end
    fillMask = expandedMask & localHeight <= 0;
    localHeight(fillMask) = meanHeight;
    countMap(expandedMask) = countMap(expandedMask) + 1;
    heightUnion(expandedMask) = max(heightUnion(expandedMask), localHeight(expandedMask));
end

cellArea = dx * dy;
unionMask = countMap > 0;
repeatedMask = countMap > 1;
srvVolume = sum(heightUnion(unionMask), 'omitnan') * cellArea;
repeatedVolume = sum(heightUnion(repeatedMask), 'omitnan') * cellArea;
if ~isfinite(srvVolume), srvVolume = 0; end
if ~isfinite(repeatedVolume), repeatedVolume = 0; end
end

function expanded = expandMaskByDistance(mask, dx, dy, ExDistance)
% 不依赖图像处理工具箱的矩形邻域扩展，用于有效动用范围计算。
expanded = false(size(mask));
if ~any(mask(:))
    return;
end
rx = max(0, ceil(ExDistance / max(dy, eps)));
ry = max(0, ceil(ExDistance / max(dx, eps)));
[rows, cols] = find(mask);
for p = 1:numel(rows)
    r0 = max(1, rows(p) - rx);
    r1 = min(size(mask, 1), rows(p) + rx);
    c0 = max(1, cols(p) - ry);
    c1 = min(size(mask, 2), cols(p) + ry);
    expanded(r0:r1, c0:c1) = true;
end
end

function r = safeRatio(a, b)
if b <= 0 || ~isfinite(b)
    r = 0;
else
    r = a / b;
end
if ~isfinite(r)
    r = 0;
end
end

function ok = allFiniteStruct(s)
ok = true;
fields = fieldnames(s);
for k = 1:numel(fields)
    val = s.(fields{k});
    if isnumeric(val) && any(~isfinite(val(:)))
        ok = false;
        return;
    end
end
end
