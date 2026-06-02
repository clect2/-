function wingLengths = function_estimateWingLengths(fracture, dy)
%FUNCTION_ESTIMATEWINGLENGTHS 根据二维裂缝矩阵估算每个翼的已形成主缝长度。

if nargin < 2 || isempty(dy)
    dy = 1;
end

[ymax, ~, nWing] = size(fracture);
wingLengths = zeros(1, nWing);

for wingID = 1:nWing
    mask = fracture(:, :, wingID) > 0;
    rows = find(any(mask, 2));          %沿着列方向检查每一行有没有裂缝 ,  得到有裂缝的行号, 从最靠上的裂缝位置一直算到矩阵底部
    if isempty(rows)
        wingLengths(wingID) = 0;
    else
        wingLengths(wingID) = max(0, ymax - min(rows) + 1) * dy;
    end
end
end
