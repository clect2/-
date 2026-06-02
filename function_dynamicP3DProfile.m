function profile = function_dynamicP3DProfile(qWing_m3_s, t_s, pWell_MPa, params, cfg, state)
%FUNCTION_DYNAMICP3DPROFILE 生成动态 P3D 高宽剖面和沿缝长压力剖面。
% 关键公式：dp/dx = 12 * mu_mix * q(x) / (H(x) * w(x)^3)。
% 如果传入 state，则用砂床高度、混合黏度和桥堵状态修正压力损失。

if nargin < 6
    state = [];
end
if nargin < 5 || isempty(cfg)
    cfg = readProppantData('');
end
qWing_m3_s = max(qWing_m3_s, 0);
t_s = max(t_s, 1);
pWell_MPa = max(pWell_MPa, 0);

profile = emptyProfile();
if qWing_m3_s <= 0
    profile.x_m = [0, 1];
    profile.H_m = [params.heightFallback_m, 0];
    profile.w_m = [params.minWidthPressure_m, params.minWidthPressure_m];
    profile.q_m3_s = [0, 0];
    profile.dpdx_Pa_m = [0, 0];
    profile.p_MPa = [pWell_MPa, pWell_MPa];
    profile.pNet_MPa = profile.p_MPa - params.closureStress_MPa;
    return;
end

pForHeight_Pa = max(pWell_MPa, params.closureStress_MPa + 0.1) * 1e6;
[d1, d2, ~, ~] = function_height_P3D(pForHeight_Pa, params.KIC_Pa_m05, params.KIC_Pa_m05, ...
    params.upperStress_MPa * 1e6, params.closureStress_MPa * 1e6, params.lowerStress_MPa * 1e6);

try
    [~, Lf, x_arr, q_arr, W_arr, H_arr, ~, ~, ~] = function_length_P3D(qWing_m3_s, t_s, ...
        params.Ep_legacy, params.nu, params.leakoff_m_s05, params.spurtLoss_m3_m2, ...
        1, d1, d2, params.initialWidth_m, params.B, 0);
catch
    Lf = max((qWing_m3_s * t_s) ^ 0.5 * 10, 1);
    x_arr = linspace(0, Lf, max(20, ceil(Lf)));
    H_arr = params.heightFallback_m .* sqrt(max(0, 1 - (x_arr ./ max(Lf, eps)).^2));
    W_arr = params.initialWidth_m .* (1 - x_arr ./ max(Lf, eps)).^0.25;
    q_arr = qWing_m3_s .* max(0, 1 - x_arr ./ max(Lf, eps));
end

x = x_arr(:).';
H = H_arr(:).';
w = W_arr(:).';
q = q_arr(:).';
if numel(x) < 2 || max(x) <= 0
    x = linspace(0, max(Lf, 1), 30);
    H = params.heightFallback_m .* sqrt(max(0, 1 - (x ./ max(x)).^2));
    w = params.initialWidth_m .* max(0.05, (1 - x ./ max(x)).^0.25);
    q = qWing_m3_s .* max(0, 1 - x ./ max(x));
end
H = max(H, 0.05);
w = max(w, params.minWidthPressure_m);
q = max(q, 0);

flowHeight = H;
muMix = params.fluidViscosity_Pa_s .* ones(size(x));
bridgeMultiplier = ones(size(x));
if ~isempty(state) && isfield(state, 'x_m') && ~isempty(state.x_m)
    flowHeight = interp1(state.x_m, state.flowHeight_m, x, 'linear', 'extrap');
    muMix = interp1(state.x_m, state.muMix_Pa_s, x, 'linear', 'extrap');
    bridged = interp1(state.x_m, double(state.bridged), x, 'nearest', 'extrap') > 0.5;
    flowHeight = min(max(flowHeight, 0.05), H);
    muMix = max(muMix, params.fluidViscosity_Pa_s);
    bridgeMultiplier(bridged) = 1 + cfg.bridgePressurePenaltyMPa;
end

w3 = max(w, params.minWidthPressure_m) .^ 3;
dpdx = 12 .* muMix .* q ./ max(flowHeight .* w3, 1e-12) .* bridgeMultiplier;
dpdx(~isfinite(dpdx)) = 0;
dpdx = max(dpdx, 0);
pressureDrop_Pa = cumtrapz(x, dpdx);
p_MPa = pWell_MPa - pressureDrop_Pa ./ 1e6;
p_MPa(~isfinite(p_MPa)) = pWell_MPa;
% 沿程压力不能低于孔隙压力。低于孔压的部分在工程意义上不再是有效张开裂缝压力。
p_MPa = max(p_MPa, params.porePressure_MPa);
pNet_MPa = p_MPa - params.closureStress_MPa;

profile.x_m = x;
profile.H_m = H;
profile.w_m = w;
profile.q_m3_s = q;
profile.dpdx_Pa_m = dpdx;
profile.p_MPa = p_MPa;
profile.pNet_MPa = pNet_MPa;
profile.flowHeight_m = flowHeight;
profile.muMix_Pa_s = muMix;
end

function profile = emptyProfile()
profile = struct('x_m', [], 'H_m', [], 'w_m', [], 'q_m3_s', [], 'dpdx_Pa_m', [], ...
    'p_MPa', [], 'pNet_MPa', [], 'flowHeight_m', [], 'muMix_Pa_s', []);
end