function [ConductiveMap, ProppedMap, ConductivityMap, ConductiveSummary] = ...
    function_buildConductiveMap(Act_fracture, Perforation_Data, reservoir_data, ProppantResult)
%FUNCTION_BUILDCONDUCTIVEMAP 将 1D 支撑剂导流结果回映射到二维裂缝矩阵。
% 这样可以同时输出 created/propped/conductive 三类裂缝面积和体积。
[ny, nx] = size(Act_fracture);
ConductiveMap = zeros(ny, nx);
ProppedMap = zeros(ny, nx);
ConductivityMap = zeros(ny, nx);

dx = reservoir_data.dx;
dy = reservoir_data.dy;

createdArea = nnz(Act_fracture > 0) * dx * dy;
proppedArea = 0;
conductiveArea = 0;
createdSRV = 0;
proppedSRV = 0;
conductiveSRV = 0;
createdLength = 0;
proppedLength = 0;
conductiveLength = 0;

segIDs = unique(Act_fracture(:));
segIDs(segIDs == 0) = [];

for ss = 1:numel(segIDs)
    segID = segIDs(ss);
    if segID > size(Perforation_Data, 1)
        continue;
    end

    nC = Perforation_Data(segID, 2);
    if ~isfinite(nC) || nC <= 0
        continue;
    end

    mask = Act_fracture == segID;
    idx = find(mask);
    if isempty(idx)
        continue;
    end

    [rr, cc] = ind2sub(size(mask), idx);
    xNode = (ny + 1 - rr) * dy;
    yNode = cc * dx;

    perfX = zeros(nC, 1);
    perfY = zeros(nC, 1);
    for c = 1:nC
        xCol = 3 + 2 * (c - 1);
        yCol = 4 + 2 * (c - 1);
        if xCol <= size(Perforation_Data, 2)
            perfY(c) = Perforation_Data(segID, xCol);
        else
            perfY(c) = mean(yNode);
        end
        if yCol <= size(Perforation_Data, 2) && isfinite(Perforation_Data(segID, yCol))
            perfX(c) = ny * dy / 2 + Perforation_Data(segID, yCol);
        else
            perfX(c) = ny * dy / 2;
        end
    end

    cid = ones(numel(idx), 1);
    dMin = inf(numel(idx), 1);
    for c = 1:nC
        d2 = (xNode - perfX(c)).^2 + (yNode - perfY(c)).^2;
        take = d2 < dMin;
        cid(take) = c;
        dMin(take) = d2(take);
    end

    for p = 1:numel(idx)
        c = cid(p);
        if segID > size(ProppantResult, 1) || c > size(ProppantResult, 2) ...
                || isempty(ProppantResult{segID, c})
            continue;
        end

        state = ProppantResult{segID, c};
        wingID = 1;
        if xNode(p) < perfX(c)
            wingID = 2;
        end
        if wingID > numel(state.wing)
            continue;
        end

        wing = state.wing(wingID);
        dist = abs(xNode(p) - perfX(c));
        propped = sampleLogicalProfile(wing.x, wing.proppedMask, dist);
        conductive = sampleLogicalProfile(wing.x, wing.conductiveMask, dist);
        relCond = sampleNumericProfile(wing.x, wing.relativeConductivity, dist);
        height = sampleNumericProfile(wing.x, wing.height, dist);

        createdSRV = createdSRV + max(height, 0) * dx * dy;
        if propped
            ProppedMap(idx(p)) = segID;
            proppedArea = proppedArea + dx * dy;
            proppedSRV = proppedSRV + max(height, 0) * dx * dy;
        end
        if conductive
            ConductiveMap(idx(p)) = segID;
            conductiveArea = conductiveArea + dx * dy;
            conductiveSRV = conductiveSRV + max(height, 0) * dx * dy;
        end
        ConductivityMap(idx(p)) = relCond;
    end
end

for i = 1:numel(ProppantResult)
    if isempty(ProppantResult{i})
        continue;
    end
    state = ProppantResult{i};
    for wingID = 1:numel(state.wing)
        createdLength = createdLength + state.wing(wingID).createdLength;
        proppedLength = proppedLength + state.wing(wingID).proppedLength;
        conductiveLength = conductiveLength + state.wing(wingID).conductiveLength;
    end
end

ConductiveSummary = struct();
ConductiveSummary.CreatedArea2D_m2 = createdArea;
ConductiveSummary.ProppedArea2D_m2 = min(proppedArea, createdArea);
ConductiveSummary.ConductiveArea2D_m2 = min(conductiveArea, proppedArea);
ConductiveSummary.CreatedSRV_m3 = max(createdSRV, 0);
ConductiveSummary.ProppedSRV_m3 = min(max(proppedSRV, 0), ConductiveSummary.CreatedSRV_m3);
ConductiveSummary.ConductiveSRV_m3 = min(max(conductiveSRV, 0), ConductiveSummary.ProppedSRV_m3);
ConductiveSummary.CreatedLength_m = createdLength;
ConductiveSummary.ProppedLength_m = min(proppedLength, createdLength);
ConductiveSummary.ConductiveLength_m = min(conductiveLength, proppedLength);
end

function val = sampleLogicalProfile(x, profile, dist)
if isempty(x) || isempty(profile)
    val = false;
    return;
end
x = x(:);
profile = logical(profile(:));
[~, idx] = min(abs(x - dist));
val = profile(idx);
end

function val = sampleNumericProfile(x, profile, dist)
if isempty(x) || isempty(profile)
    val = 0;
    return;
end
x = x(:);
profile = profile(:);
valid = isfinite(x) & isfinite(profile);
x = x(valid);
profile = profile(valid);
if isempty(x)
    val = 0;
    return;
end
[x, idx] = sort(x);
profile = profile(idx);
dist = min(max(dist, min(x)), max(x));
val = interp1(x, profile, dist, 'linear', 'extrap');
if ~isfinite(val)
    val = 0;
end
end
