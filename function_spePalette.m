function palette = function_spePalette()
%FUNCTION_SPEPALETTE 返回 SPE/Petroleum Science 风格的色盲友好配色。
% 颜色用于论文图中的 created/propped/conductive 对比，避免使用彩虹色作为分类主色。
palette.blue       = [0, 114, 178] / 255;
palette.orange     = [230, 159, 0] / 255;
palette.green      = [0, 158, 115] / 255;
palette.red        = [213, 94, 0] / 255;
palette.gray       = [0.55, 0.55, 0.55];
palette.lightGray  = [0.88, 0.88, 0.88];
palette.darkGray   = [0.20, 0.20, 0.20];
palette.created    = palette.gray;
palette.propped    = palette.blue;
palette.conductive = palette.orange;
palette.repeated   = palette.red;
palette.grid       = [0.86, 0.86, 0.86];
palette.heightMap  = localHeightColormap(256);
end

function cmap = localHeightColormap(n)
% 由浅灰蓝到深蓝的连续色图，用于缝高场，保证黑白打印时仍有层次。
if nargin < 1 || isempty(n)
    n = 256;
end
c1 = [0.94, 0.97, 1.00];
c2 = [0.00, 0.32, 0.62];
t = linspace(0, 1, n).';
cmap = c1 .* (1 - t) + c2 .* t;
end
