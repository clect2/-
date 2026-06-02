function [Pw, info] = function_net_pressure_coupled(n, K, E, H_i, q, P_operation, ...
    L_v, Lsum_t, tt, stageID, cluster_index, proppantState, cfg)
%FUNCTION_NET_PRESSURE_COUPLED 压力-P3D-支撑剂导流耦合压力模型。
% 输出压力单位为 MPa，与现场泵压数据保持一致；低导流能力和桥堵会形成附加压力。
if nargin < 13 || isempty(cfg)
    cfg = readProppantData('');
end
if nargin < 12
    proppantState = [];
end

info = struct();
info.basePressureMPa = 0;
info.perfFrictionMPa = 0;
info.bridgePenaltyMPa = 0;
info.conductivityPenaltyMPa = 0;
info.avgRelativeConductivity = 1;
info.bridgedFraction = 0;
info.stage = stageID;
info.cluster = cluster_index;

q = max(q, 0);
H_i = max(H_i, 0.1);
Lsum_t = max(Lsum_t, 1);

if isempty(P_operation) || size(P_operation, 1) < max(tt, 1) || ~isfinite(P_operation(max(tt,1), 2))
    prevPressure = 0;
else
    prevPressure = P_operation(max(tt,1), 2);
end

% 停泵或关井段不计算新的摩阻增量，压力保持非负并返回。
if q <= 0
    Pw = max(prevPressure, 0);
    info.basePressureMPa = Pw;
    return;
end

E1_i = E(cluster_index, 1);
E2_i = E(cluster_index, 2);
E_eff = max(E1_i + E2_i, eps);
n_i = max(n, 0.05);
K_i = max(K, eps);

alpha = 2 * (((2 * (2 * n_i + 1)) / n_i) ^ n_i);
A = (pi / 2) ^ (-((2 * n_i + 1) / (2 * n_i + 2)));
B = K_i * E_eff ^ (2 * n_i + 1);
C = (q ^ n_i) / ((H_i ^ n_i) * (Lsum_t ^ (2 * n_i)));
growthDrop = L_v * 0.1 + Lsum_t * 0.001;
netPressure = alpha * A * ((B * C) ^ (1 / (2 * n_i + 2))) - growthDrop;
if ~isfinite(netPressure)
    netPressure = 0;
end

q_m3_min = q;
% 简化射孔/近井摩阻：用排量平方项表征高排量下的额外压耗。
perfFriction = cfg.perfFrictionCoeffMPa * q_m3_min ^ 2;

% 支撑剂反馈：平均导流能力越低、桥堵比例越高，模型压力越高。
[avgRelCond, bridgedFraction] = proppantFeedback(proppantState);
conductivityPenalty = cfg.conductivityPressureCoeffMPa * max(0, 1 - avgRelCond);
bridgePenalty = cfg.bridgePressurePenaltyMPa * bridgedFraction;

Pw = prevPressure + netPressure + perfFriction + conductivityPenalty + bridgePenalty;
Pw = max(Pw, 0);

info.basePressureMPa = prevPressure + netPressure;
info.perfFrictionMPa = perfFriction;
info.bridgePenaltyMPa = bridgePenalty;
info.conductivityPenaltyMPa = conductivityPenalty;
info.avgRelativeConductivity = avgRelCond;
info.bridgedFraction = bridgedFraction;
end

function [avgRelCond, bridgedFraction] = proppantFeedback(state)
avgRelCond = 1;
bridgedFraction = 0;
if isempty(state) || ~isstruct(state) || ~isfield(state, 'wing')
    return;
end

condVals = [];
bridgeCount = 0;
activeCount = 0;
for wingID = 1:numel(state.wing)
    wing = state.wing(wingID);
    if isempty(wing.x)
        continue;
    end
    active = wing.x <= max(wing.createdLength, 0);
    activeCount = activeCount + nnz(active);
    bridgeCount = bridgeCount + nnz(active & wing.bridged);
    if any(active)
        condVals = [condVals, wing.relativeConductivity(active)]; %#ok<AGROW>
    end
end

if ~isempty(condVals)
    avgRelCond = mean(condVals, 'omitnan');
    if ~isfinite(avgRelCond)
        avgRelCond = 1;
    end
end
if activeCount > 0
    bridgedFraction = min(bridgeCount / activeCount, 1);
end
end
