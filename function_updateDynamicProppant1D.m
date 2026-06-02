function state = function_updateDynamicProppant1D(state, profile, phiIn, dt_s, proppantType, cfg)
%FUNCTION_UPDATEDYNAMICPROPPANT1D 动态一维支撑剂输运、沉降、桥堵和导流更新。
% 这里使用有限体积上风格式近似：
% A = H*w, d(A*phi)/dt + d(q*phi)/dx = -settling - bridging。
% 注意：该函数只更新内存状态，不保存任何文件。

if nargin < 6 || isempty(cfg)
    cfg = readProppantData('');
end
if nargin < 5 || isempty(proppantType)
    proppantType = '默认石英砂';
end
phiIn = min(max(phiIn, 0), 0.45);
dt_s = max(dt_s, 0);

x = profile.x_m(:).';
H = max(profile.H_m(:).', 0.05);
w = max(profile.w_m(:).', cfg.minWidth);
q = max(profile.q_m3_s(:).', 0);
N = numel(x);
if N < 2
    state = initStateFromProfile(profile, cfg, proppantType);
    return;
end

dx = profileDx(x);
if isempty(state) || ~isfield(state, 'x_m') || isempty(state.x_m)
    state = initStateFromProfile(profile, cfg, proppantType);
else
    state = alignState(state, x, H, w, dx, cfg);
end

[dp_m, rhoP] = proppantTypeToParticle(proppantType, cfg);
state.particleDiameter_m = dp_m;
state.proppantDensity_kg_m3 = rhoP;
state.proppantType = proppantType;

cellVolume = max(H .* w .* dx, 1e-12);
mobileVolume = max(state.mobilePhi, 0) .* cellVolume;

if dt_s > 0 && any(q > 0)
    % 采用 CFL 小步长推进，避免入口砂在一个大时间步内全部堆在第一个网格。
    % 物理含义：支撑剂先作为悬浮固相随液体对流前进，再按沉降速度逐步沉积成砂床。
    velocity = q ./ max(H .* w, 1e-12);
    activeVelocity = velocity(isfinite(velocity) & velocity > 0);
    if isempty(activeVelocity)
        maxSubDt = dt_s;
    else
        maxSubDt = 0.45 * min(dx) / max(activeVelocity);
    end
    maxSubDt = min(max(maxSubDt, 0.5), 30);  % 每个子步最多 30 s，保证数值前缘不会跳太远。
    nSub = max(1, ceil(dt_s / maxSubDt));
    dtSub = dt_s / nSub;

    for isub = 1:nSub
        cellVolume = max(H .* w .* dx, 1e-12);
        phiOld = min(max(mobileVolume ./ cellVolume, 0), cfg.maxPackFraction * 0.95);
        mobileNew = mobileVolume;

        % 构造界面流量。P3D 中 q(x) 沿缝长递减，表示沿程滤失后剩余的轴向流量。
        qFace = zeros(1, N + 1);
        qFace(1) = q(1);
        for kf = 2:N
            qFace(kf) = min(q(kf-1), q(kf));
        end
        qFace(N + 1) = 0;

        for k = 1:N
            if k == 1
                phiUp = phiIn;
            else
                phiUp = phiOld(k-1);
            end

            % 若上游已经桥堵，则下游可进入的砂通量降低，但不完全清零，代表少量绕流或细砂通过。
            if k > 1 && any(state.bridged(1:k-1))
                phiUp = 0.2 * phiUp;
            end

            solidIn = qFace(k) * phiUp * dtSub;
            solidOut = qFace(k+1) * phiOld(k) * dtSub;
            solidOut = min(max(solidOut, 0), mobileVolume(k));
            mobileNew(k) = mobileNew(k) + solidIn - solidOut;
        end
        mobileNew = max(mobileNew, 0);

        % 沉降容量受单元可容纳砂床体积限制，超过容量的部分继续作为悬浮相保留。
        phiBeforeSettle = min(mobileNew ./ cellVolume, cfg.maxPackFraction * 0.95);
        vs = settlingVelocity(dp_m, rhoP, cfg, phiBeforeSettle);
        settleFrac = min(max(vs .* dtSub ./ max(H, 0.05), 0), 0.25);
        settleTry = mobileNew .* settleFrac;
        capacity = max(H .* w .* dx .* cfg.maxPackFraction - state.settledVolume_m3, 0);
        settledNow = min(settleTry, capacity);
        mobileVolume = max(mobileNew - settledNow, 0);
        state.settledVolume_m3 = state.settledVolume_m3 + settledNow;

        % 高速流动会把部分刚形成的砂床重新带起。
        % 这一步不是 CFD 级别的颗粒起动模型，而是工程化的再悬浮修正。
        % 目的是避免大时间步下入口附近被数值性“瞬间砂堵”，同时保留质量守恒。
        currentBedHeight = state.settledVolume_m3 ./ max(w .* dx .* cfg.maxPackFraction, 1e-12);
        currentFlowHeight = max(H - min(currentBedHeight, 0.98 .* H), 0.05);
        flowVelocity = q ./ max(currentFlowHeight .* w, 1e-12);
        erosionDrive = max(flowVelocity ./ max(cfg.criticalSuspensionVelocity, 0.01) - 1, 0);
        erosionFrac = min(cfg.bedErosionCoefficient .* erosionDrive .* dtSub ./ 60, 0.20);
        erodedVolume = state.settledVolume_m3 .* erosionFrac;
        state.settledVolume_m3 = max(state.settledVolume_m3 - erodedVolume, 0);
        mobileVolume = mobileVolume + erodedVolume;
    end

    state.mobilePhi = min(max(mobileVolume ./ cellVolume, 0), cfg.maxPackFraction * 0.95);
end

state.bedHeight_m = state.settledVolume_m3 ./ max(w .* dx .* cfg.maxPackFraction, 1e-12);
state.bedHeight_m = min(max(state.bedHeight_m, 0), 0.98 .* H);
state.flowHeight_m = max(H - state.bedHeight_m, 0.05);

bridgeByWidth = w ./ max(dp_m, eps) < cfg.bridgeRatio;
bridgeByBed = state.bedHeight_m ./ max(H, eps) > 0.85;
state.bridged = state.bridged | bridgeByWidth | bridgeByBed;

packRatio = state.bedHeight_m ./ max(H, eps);
stressFactor = exp(-cfg.stressDecayCoefficient * cfg.closureStressMPa);
bridgeFactor = ones(size(packRatio));
bridgeFactor(state.bridged) = 0.05;
state.relativeConductivity = min(max(packRatio ./ max(cfg.maxPackFraction, eps), 0), 1) .* stressFactor .* bridgeFactor;
state.propped = packRatio >= cfg.proppedThreshold;
state.conductive = state.propped & state.relativeConductivity >= cfg.conductiveThreshold;
% created 代表施工时被打开过；propped 代表闭合后有砂支撑；conductive 代表闭合应力作用后仍有有效导流能力。
% 因此 closedAfterShutIn = true 的单元，在生产评价中应退化为基质或极低裂缝渗流通道，不再计入有效导流裂缝。
state.closedAfterShutIn = ~state.conductive;
state.muMix_Pa_s = mixtureViscosity(0.003, state.mobilePhi, cfg.maxPackFraction);
state.createdLength_m = max(x);
end

function state = initStateFromProfile(profile, cfg, proppantType)
x = profile.x_m(:).';
H = max(profile.H_m(:).', 0.05);
w = max(profile.w_m(:).', cfg.minWidth);
dx = profileDx(x);
[dp_m, rhoP] = proppantTypeToParticle(proppantType, cfg);
state = struct();
state.x_m = x;
state.H_m = H;
state.w_m = w;
state.dx_m = dx;
state.mobilePhi = zeros(size(x));
state.settledVolume_m3 = zeros(size(x));
state.bedHeight_m = zeros(size(x));
state.flowHeight_m = H;
state.bridged = false(size(x));
state.propped = false(size(x));
state.conductive = false(size(x));
state.relativeConductivity = zeros(size(x));
state.closedAfterShutIn = true(size(x));
state.muMix_Pa_s = 0.003 .* ones(size(x));
state.createdLength_m = max(x);
state.particleDiameter_m = dp_m;
state.proppantDensity_kg_m3 = rhoP;
state.proppantType = proppantType;
end

function state = alignState(state, x, H, w, dx, cfg)
oldX = state.x_m;
state.mobilePhi = interp1(oldX, state.mobilePhi, x, 'linear', 0);
state.settledVolume_m3 = interp1(oldX, state.settledVolume_m3, x, 'linear', 0);
state.bedHeight_m = interp1(oldX, state.bedHeight_m, x, 'linear', 0);
state.flowHeight_m = interp1(oldX, state.flowHeight_m, x, 'linear', 'extrap');
state.bridged = interp1(oldX, double(state.bridged), x, 'nearest', 0) > 0.5;
state.propped = interp1(oldX, double(state.propped), x, 'nearest', 0) > 0.5;
state.conductive = interp1(oldX, double(state.conductive), x, 'nearest', 0) > 0.5;
state.relativeConductivity = interp1(oldX, state.relativeConductivity, x, 'linear', 0);
if isfield(state, 'closedAfterShutIn')
    state.closedAfterShutIn = interp1(oldX, double(state.closedAfterShutIn), x, 'nearest', 1) > 0.5;
else
    state.closedAfterShutIn = true(size(x));
end
state.muMix_Pa_s = interp1(oldX, state.muMix_Pa_s, x, 'linear', 0.003);
state.x_m = x;
state.H_m = H;
state.w_m = w;
state.dx_m = dx;
state.flowHeight_m = min(max(state.flowHeight_m, 0.05), H);
state.mobilePhi = min(max(state.mobilePhi, 0), cfg.maxPackFraction * 0.95);
state.settledVolume_m3 = max(state.settledVolume_m3, 0);
end

function dx = profileDx(x)
if numel(x) < 2
    dx = ones(size(x));
    return;
end
dx = [max(x(2)-x(1), eps), max(diff(x), eps)];
end

function [dp_m, rhoP] = proppantTypeToParticle(name, cfg)
name = char(name);
dp_m = cfg.particleDiameter;
rhoP = cfg.proppantDensity;
if contains(name, '40/70')
    dp_m = 0.00032;
elseif contains(name, '30/50')
    dp_m = 0.00045;
elseif contains(name, '100')
    dp_m = 0.00015;
elseif contains(name, '200')
    dp_m = 0.000075;
end
if contains(name, '覆膜')
    rhoP = 2600;
elseif contains(name, '陶粒')
    rhoP = 2800;
end
end

function vs = settlingVelocity(dp, rhoP, cfg, phi)
g = 9.81;
mu = 0.003;
rhoDiff = max(rhoP - cfg.fluidDensity, 1);
vs0 = rhoDiff * g * dp.^2 ./ (18 * mu);
hindered = max(0, 1 - min(phi, 0.55)).^4.65;
wallCorrection = 0.75;
vs = min(max(vs0 .* hindered .* wallCorrection, 0), 0.2);
end

function mu = mixtureViscosity(muFluid, phi, phiMax)
phiMax = min(max(phiMax, 0.1), 0.75);
phi = min(max(phi, 0), 0.95 * phiMax);
mu = muFluid .* (1 - phi ./ phiMax) .^ (-2.5 * phiMax);
mu(~isfinite(mu)) = muFluid;
end