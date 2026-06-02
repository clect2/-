function H_eff = function_getProppantEffectiveHeight(state, fallbackH)
%FUNCTION_GETPROPPANTEFFECTIVEHEIGHT 从支撑剂状态中计算当前有效缝高。

if nargin < 2 || isempty(fallbackH) || ~isfinite(fallbackH) || fallbackH <= 0
    fallbackH = 1;
end

if isempty(state) || ~isstruct(state) || ~isfield(state, 'wing')
    H_eff = fallbackH;
    return;
end

intH = 0;
totalL = 0;
for wingID = 1:numel(state.wing)
    wing = state.wing(wingID);
    if isempty(wing.x)
        continue;
    end
    active = wing.x <= max(wing.createdLength, 0);
    if ~any(active)
        continue;
    end
    intH = intH + sum(wing.height(active) .* wing.dx(active));
    totalL = totalL + sum(wing.dx(active));
end

if totalL <= 0
    H_eff = fallbackH;
else
    H_eff = intH / totalL;
end

if ~isfinite(H_eff) || H_eff <= 0
    H_eff = fallbackH;
end
end
