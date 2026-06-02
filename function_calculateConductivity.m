function [kfw, relCond, proppedMask, conductiveMask, placedFraction, capacityMass] = ...
    function_calculateConductivity(width, height, dx, placedMass, closureStressMPa, cfg)
%FUNCTION_CALCULATECONDUCTIVITY 将支撑剂铺置量转换为闭合后的导流能力。
% 输出包括相对导流能力、等效 kfw、propped 单元和 conductive 单元。
if nargin < 6 || isempty(cfg)
    cfg = readProppantData('');
end

width = max(width, cfg.minWidth);
height = max(height, 0.1);
dx = max(dx, eps);
placedMass = max(placedMass, 0);

fracVolume = width .* height .* dx;
capacityMass = cfg.maxPackFraction .* cfg.proppantDensity .* fracVolume;
capacityMass = max(capacityMass, eps);

placedFraction = min(placedMass ./ capacityMass, 1);
proppedMask = placedFraction >= cfg.proppedThreshold;

stressFactor = exp(-cfg.stressDecayCoefficient .* max(closureStressMPa, 0));
baseKfw = (width .^ 3) ./ 12;
kfw = baseKfw .* (placedFraction .^ 1.5) .* stressFactor;   %考虑支撑剂铺置和闭合应力后的导流能力
kfw(~proppedMask) = 0;                                      %考虑支撑剂铺置和闭合应力后的导流能力

maxKfw = max(kfw);
if isempty(maxKfw) || maxKfw <= 0 || ~isfinite(maxKfw)
    relCond = zeros(size(kfw));
else
    relCond = kfw ./ maxKfw;
end

conductiveMask = proppedMask & relCond >= cfg.conductiveThreshold;
end
