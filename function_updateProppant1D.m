function [state, metrics] = function_updateProppant1D(state, timeIndex, tMax, ...
    qTotal_m3_min, measuredPressureMPa, closureStressMPa, currentLengths, cfg)
%FUNCTION_UPDATEPROPPANT1D 更新降阶支撑剂运移、沉降、桥堵和铺置状态。
% 该函数是支撑剂模块的核心：用 1D 等效输运代替复杂缝网的颗粒级计算。
if nargin < 8 || isempty(cfg)
    cfg = readProppantData('');
end
if nargin < 7 || isempty(currentLengths)
    currentLengths = [];
end
if nargin < 6 || isempty(closureStressMPa) || ~isfinite(closureStressMPa)
    closureStressMPa = cfg.closureStressMPa;
end
if nargin < 5 || isempty(measuredPressureMPa)
    measuredPressureMPa = 0;
end

metrics = emptyMetrics();
if isempty(state) || ~isfield(state, 'wing')
    return;
end

timeIndex = max(timeIndex, 0);
tMax = max(tMax, 1);
qTotal_m3_min = max(qTotal_m3_min, 0);
qTotal_m3_s = qTotal_m3_min / 60;
% 按当前导流能力在两翼之间分配流量；无铺砂时用开度三次方估计水力导流。
wingWeights = wingFlowWeights(state);
sourceC = sourceConcentration(timeIndex, tMax, cfg);

for wingID = 1:numel(state.wing)
    wing = state.wing(wingID);
    qWing_m3_s = qTotal_m3_s * wingWeights(wingID);

    if ~isempty(currentLengths) && numel(currentLengths) >= wingID ...
            && isfinite(currentLengths(wingID)) && currentLengths(wingID) > 0
        wing.createdLength = min(max(currentLengths(wingID), wing.createdLength), max(wing.x));
    end

    dt_s = max((timeIndex - wing.lastTime) * 60, 0);
    activeMask = wing.x <= max(wing.createdLength, min(wing.x));

    if cfg.enabled && dt_s > 0 && qWing_m3_s > 0 && any(activeMask)
        area = max(wing.width .* wing.height, cfg.minWidth);
        meanArea = mean(area(activeMask), 'omitnan');
        velocity = qWing_m3_s / max(meanArea, 1e-8);
        % 用简化运移前缘描述支撑剂可到达范围，避免复杂缝网内的颗粒级 CFD。
        transportReach = min(wing.createdLength, ...
            cfg.minTransportLength + velocity * dt_s * cfg.transportEfficiency);

        % 桥堵判据：局部开度小于若干倍粒径时，桥堵点之后暂不继续输砂。
        bridgeMask = wing.width < cfg.bridgeRatio * cfg.particleDiameter;
        eligible = activeMask & wing.x <= transportReach;
        firstBridge = find(eligible & bridgeMask, 1, 'first');
        if ~isempty(firstBridge)
            eligible((firstBridge + 1):end) = false;
            wing.bridged(firstBridge) = true;
        end

        injectedMass = sourceC * qWing_m3_s * dt_s * cfg.slurryEfficiency ...
            * (1 - cfg.branchLossFraction);
        if injectedMass > 0 && any(eligible)
            xScale = max(0.35 * max(wing.createdLength, 1), 1);
            % 用 Stokes 沉降速度估计沿程沉降折减，缝高越小沉降影响越明显。
            settlingVelocity = settlingVelocityStokes(cfg);
            travelTime = wing.x ./ max(velocity, 1e-8);
            settlingSurvival = exp(-settlingVelocity .* travelTime ./ max(wing.height, 0.1));
            bias = exp(-wing.x ./ xScale) .* settlingSurvival;
            bias(~eligible) = 0;
            if sum(bias) <= 0
                bias(eligible) = 1;
            end

            segmentMass = injectedMass .* bias ./ sum(bias);
            [~, ~, ~, ~, ~, capacityMass] = function_calculateConductivity( ...
                wing.width, wing.height, wing.dx, wing.placedMass, closureStressMPa, cfg);
            % 单元可接收的支撑剂质量受闭合空间和最大堆积分数约束。
            freeCapacity = max(capacityMass - wing.placedMass, 0);
            addedMass = min(segmentMass, freeCapacity);
            wing.placedMass = wing.placedMass + addedMass;
        end
    end

    % 每个时间步末根据铺置量和闭合应力重新计算导流能力。
    [wing.kfw, wing.relativeConductivity, wing.proppedMask, ...
        wing.conductiveMask, wing.placedFraction] = function_calculateConductivity( ...
        wing.width, wing.height, wing.dx, wing.placedMass, closureStressMPa, cfg);

    wing.q_m3_s = qWing_m3_s;
    wing.sourceConcentration = sourceC;
    wing.lastTime = timeIndex;
    wing = updateWingMetrics(wing);
    state.wing(wingID) = wing;
end

state.lastTime = timeIndex;
metrics = summarizeState(state, measuredPressureMPa);
end

function c = sourceConcentration(timeIndex, tMax, cfg)
f = min(max(timeIndex / max(tMax, 1), 0), 1);
if f <= cfg.padFraction
    c = 0;
elseif f <= cfg.rampEndFraction
    c = cfg.maxConcentration * (f - cfg.padFraction) ...
        / max(cfg.rampEndFraction - cfg.padFraction, eps);
else
    c = cfg.maxConcentration;
end
end

function vs = settlingVelocityStokes(cfg)
g = 9.81;
mu = 0.003; % Pa*s，简化代表滑溜水/压裂液黏度
rhoDiff = max(cfg.proppantDensity - cfg.fluidDensity, 1);
vs = rhoDiff * g * cfg.particleDiameter^2 / (18 * mu);
vs = min(max(vs, 0), 0.2);
end

function weights = wingFlowWeights(state)
nWing = numel(state.wing);
weights = ones(1, nWing) ./ max(nWing, 1);
conductance = zeros(1, nWing);
for wingID = 1:nWing
    wing = state.wing(wingID);
    if ~isempty(wing.kfw) && any(wing.kfw > 0)
        active = wing.x <= max(wing.createdLength, 0);
        conductance(wingID) = mean(wing.kfw(active), 'omitnan');
    else
        active = wing.x <= max(wing.createdLength, 0);
        if any(active)
            conductance(wingID) = mean((wing.width(active) .^ 3) ./ 12, 'omitnan');
        end
    end
end
if any(isfinite(conductance) & conductance > 0)
    conductance(~isfinite(conductance) | conductance < 0) = 0;
    weights = conductance ./ sum(conductance);
end
end

function wing = updateWingMetrics(wing)
activeMask = wing.x <= wing.createdLength;
wing.createdVolume = sum(wing.height(activeMask) .* wing.width(activeMask) .* wing.dx(activeMask));
wing.proppedLength = sum(wing.dx(activeMask & wing.proppedMask));
wing.conductiveLength = sum(wing.dx(activeMask & wing.conductiveMask));
wing.proppedVolume = sum(wing.height(activeMask & wing.proppedMask) ...
    .* wing.width(activeMask & wing.proppedMask) .* wing.dx(activeMask & wing.proppedMask));
wing.conductiveVolume = sum(wing.height(activeMask & wing.conductiveMask) ...
    .* wing.width(activeMask & wing.conductiveMask) .* wing.dx(activeMask & wing.conductiveMask));
end

function metrics = summarizeState(state, measuredPressureMPa)
metrics = emptyMetrics();
metrics.measuredPressureMPa = measuredPressureMPa;
for wingID = 1:numel(state.wing)
    wing = state.wing(wingID);
    metrics.createdLength = metrics.createdLength + wing.createdLength;
    metrics.proppedLength = metrics.proppedLength + wing.proppedLength;
    metrics.conductiveLength = metrics.conductiveLength + wing.conductiveLength;
    metrics.createdVolume = metrics.createdVolume + wing.createdVolume;
    metrics.proppedVolume = metrics.proppedVolume + wing.proppedVolume;
    metrics.conductiveVolume = metrics.conductiveVolume + wing.conductiveVolume;
    metrics.bridgedSegments = metrics.bridgedSegments + nnz(wing.bridged);
    metrics.meanRelativeConductivity = metrics.meanRelativeConductivity ...
        + mean(wing.relativeConductivity, 'omitnan');
end
if numel(state.wing) > 0
    metrics.meanRelativeConductivity = metrics.meanRelativeConductivity / numel(state.wing);
end
end

function metrics = emptyMetrics()
metrics = struct( ...
    'createdLength', 0, ...
    'proppedLength', 0, ...
    'conductiveLength', 0, ...
    'createdVolume', 0, ...
    'proppedVolume', 0, ...
    'conductiveVolume', 0, ...
    'bridgedSegments', 0, ...
    'meanRelativeConductivity', 0, ...
    'measuredPressureMPa', 0);
end
