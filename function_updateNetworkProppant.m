function state = function_updateNetworkProppant(graph, state, stageID, phiIn, dt_s, cfg)
%FUNCTION_UPDATENETWORKPROPPANT 在复杂缝网络边上更新支撑剂输运、沉降和导流能力。
% 采用边有限体积近似：A*phi 的变化由上游节点浓度、边流量、沉降和桥堵共同控制。

if nargin < 6 || isempty(cfg)
    cfg = readProppantData('');
end
phiIn = min(max(phiIn, 0), min(0.45, cfg.maxPackFraction * 0.95));
dt_s = max(dt_s, 0);
ne = graph.numEdges;
if isempty(state) || ~isstruct(state) || ~isfield(state, 'mobilePhi') || numel(state.mobilePhi) ~= ne
    state = initNetworkState(graph, cfg);
end
if ne == 0
    return;
end

active = graph.edgeStage == stageID;
edgeVolume = max(graph.edgeHeight_m .* graph.edgeWidth_m .* graph.edgeLength_m, 1e-12);
mobileSolid = max(state.mobilePhi(:), 0) .* edgeVolume;
settledSolid = max(state.settledVolume_m3(:), 0);

if dt_s > 0 && any(active)
    qAbs = abs(graph.edgeFlow_m3_s(:));
    qAbs(~active) = 0;
    velocity = qAbs ./ max(state.flowHeight_m(:) .* graph.edgeWidth_m, 1e-12);
    activeVelocity = velocity(active & isfinite(velocity) & velocity > 0);
    if isempty(activeVelocity)
        nSub = 1;
    else
        maxSubDt = 0.45 * min(graph.edgeLength_m(active)) / max(activeVelocity);
        maxSubDt = min(max(maxSubDt, 0.5), 30);
        nSub = max(1, ceil(dt_s / maxSubDt));
    end
    dtSub = dt_s / nSub;

    for isub = 1:nSub
        phiOld = min(max(mobileSolid ./ edgeVolume, 0), cfg.maxPackFraction * 0.95);
        nodePhi = computeNodePhi(graph, phiOld, phiIn, stageID);

        mobileNew = mobileSolid;
        injectedThisSub = 0;
        for e = find(active).'
            q = graph.edgeFlow_m3_s(e);
            if q >= 0
                upNode = graph.edgeN1(e);
            else
                upNode = graph.edgeN2(e);
            end
            phiUp = nodePhi(upNode);
            if state.bridged(e)
                phiUp = 0.05 * phiUp;
            end
            solidChange = abs(q) * (phiUp - phiOld(e)) * dtSub;
            mobileNew(e) = mobileNew(e) + solidChange;
            if isSourceNode(graph, upNode, stageID)
                injectedThisSub = injectedThisSub + max(abs(q) * phiIn * dtSub, 0);
            end
        end
        mobileNew = min(max(mobileNew, 0), cfg.maxPackFraction * edgeVolume);

        phiBeforeSettle = min(max(mobileNew ./ edgeVolume, 0), cfg.maxPackFraction * 0.95);
        vs = settlingVelocityNetwork(cfg, phiBeforeSettle);
        settleFrac = min(max(vs .* dtSub ./ max(graph.edgeHeight_m, 0.05), 0), 0.25);
        capacity = max(edgeVolume .* cfg.maxPackFraction - settledSolid, 0);
        settledNow = min(mobileNew .* settleFrac, capacity);
        mobileNew = mobileNew - settledNow;
        settledSolid = settledSolid + settledNow;

        [settledSolid, mobileNew] = erodeBedIfNeeded(graph, state, settledSolid, mobileNew, cfg, dtSub);
        mobileSolid = max(mobileNew, 0);
        state.injectedSolid_m3 = state.injectedSolid_m3 + injectedThisSub;
    end
end

state.mobilePhi = min(max(mobileSolid ./ edgeVolume, 0), cfg.maxPackFraction * 0.95);
state.settledVolume_m3 = max(settledSolid, 0);
state.bedHeight_m = state.settledVolume_m3 ./ max(graph.edgeWidth_m .* graph.edgeLength_m .* cfg.maxPackFraction, 1e-12);
state.bedHeight_m = min(max(state.bedHeight_m, 0), 0.98 .* graph.edgeHeight_m);
state.flowHeight_m = max(graph.edgeHeight_m - state.bedHeight_m, 0.05);

bridgeByWidth = graph.edgeWidth_m ./ max(cfg.particleDiameter, eps) < cfg.bridgeRatio;
bridgeByBed = state.bedHeight_m ./ max(graph.edgeHeight_m, eps) > 0.85;
state.bridged = state.bridged | (active & (bridgeByWidth | bridgeByBed));

placedFraction = min(state.settledVolume_m3 ./ max(edgeVolume .* cfg.maxPackFraction, eps), 1);
state.propped = placedFraction >= cfg.proppedThreshold;
stressFactor = exp(-cfg.stressDecayCoefficient .* cfg.closureStressMPa);
baseKfw = (max(graph.edgeWidth_m, cfg.minWidth) .^ 3) ./ 12;
bridgeFactor = ones(ne, 1);
bridgeFactor(state.bridged) = 0.05;
state.kfw_postClosure = baseKfw .* (placedFraction .^ 1.5) .* stressFactor .* bridgeFactor;
state.kfw_postClosure(~state.propped) = 0;
maxKfw = max(state.kfw_postClosure);
if isfinite(maxKfw) && maxKfw > 0
    state.relativeConductivity = state.kfw_postClosure ./ maxKfw;
else
    state.relativeConductivity = zeros(ne, 1);
end
state.conductive = state.propped & state.relativeConductivity >= cfg.conductiveThreshold;
state.closedAfterShutIn = ~state.conductive;
state.muMix_Pa_s = mixtureViscosityNetwork(0.003, state.mobilePhi, cfg.maxPackFraction);

state.mobileSolid_m3 = sum(state.mobilePhi .* edgeVolume);
state.settledSolid_m3 = sum(state.settledVolume_m3);
denom = max(state.injectedSolid_m3, eps);
state.massBalanceError = abs(state.injectedSolid_m3 - state.mobileSolid_m3 - state.settledSolid_m3 - state.lostSolid_m3) / denom;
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
state.mobileSolid_m3 = 0;
state.settledSolid_m3 = 0;
state.lostSolid_m3 = 0;
state.massBalanceError = 0;
state.cfgSnapshot = cfg;
end

function nodePhi = computeNodePhi(graph, edgePhi, phiIn, stageID)
nn = graph.numNodes;
nodePhi = zeros(nn, 1);
weight = zeros(nn, 1);
for e = find(graph.edgeStage == stageID).'
    q = graph.edgeFlow_m3_s(e);
    if q >= 0
        dn = graph.edgeN2(e);
    else
        dn = graph.edgeN1(e);
    end
    w = abs(q);
    nodePhi(dn) = nodePhi(dn) + w * edgePhi(e);
    weight(dn) = weight(dn) + w;
end
take = weight > 0;
nodePhi(take) = nodePhi(take) ./ weight(take);
src = getStageSourceNode(graph, stageID);
nodePhi(src) = phiIn;
end

function tf = isSourceNode(graph, nodeID, stageID)
tf = nodeID == getStageSourceNode(graph, stageID);
end

function src = getStageSourceNode(graph, stageID)
src = 1;
if isfield(graph, 'sourceNode') && numel(graph.sourceNode) >= stageID && isfinite(graph.sourceNode(stageID))
    src = graph.sourceNode(stageID);
end
end

function vs = settlingVelocityNetwork(cfg, phi)
g = 9.81;
mu = 0.003;
rhoDiff = max(cfg.proppantDensity - cfg.fluidDensity, 1);
vs0 = rhoDiff * g * cfg.particleDiameter^2 / (18 * mu);
hindered = max(0, 1 - min(phi, 0.55)).^4.65;
vs = min(max(vs0 .* hindered, 0), 0.2);
end

function [settledSolid, mobileSolid] = erodeBedIfNeeded(graph, state, settledSolid, mobileSolid, cfg, dtSub)
flowVelocity = abs(graph.edgeFlow_m3_s(:)) ./ max(state.flowHeight_m(:) .* graph.edgeWidth_m, 1e-12);
erosionDrive = max(flowVelocity ./ max(cfg.criticalSuspensionVelocity, 0.01) - 1, 0);
erosionFrac = min(cfg.bedErosionCoefficient .* erosionDrive .* dtSub ./ 60, 0.20);
eroded = settledSolid .* erosionFrac;
settledSolid = max(settledSolid - eroded, 0);
mobileSolid = mobileSolid + eroded;
end

function mu = mixtureViscosityNetwork(muFluid, phi, phiMax)
phiMax = min(max(phiMax, 0.1), 0.75);
phi = min(max(phi, 0), 0.95 * phiMax);
mu = muFluid .* (1 - phi ./ phiMax) .^ (-2.5 * phiMax);
mu(~isfinite(mu)) = muFluid;
end
