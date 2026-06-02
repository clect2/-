function function_applySPEFigureStyle(figHandle, axesHandles, figureType)
%FUNCTION_APPLYSPEFIGURESTYLE 统一设置 SPE/Petroleum Science 投稿图格式。
% 默认白底、中文微软雅黑字体、内刻度、细网格和适合论文排版的厘米尺寸。
if nargin < 1 || isempty(figHandle)
    figHandle = gcf;
end
if nargin < 2 || isempty(axesHandles)
    axesHandles = findall(figHandle, 'Type', 'axes');
end
if nargin < 3 || isempty(figureType)
    figureType = 'map';
end

switch lower(figureType)
    case 'bar'
        figSize = [12, 8];
    case 'wide'
        figSize = [16, 9];
    otherwise
        figSize = [16, 10];
end

set(figHandle, 'Color', 'w', 'Visible', 'off', 'Units', 'centimeters', 'Position', [4, 4, figSize]);
fontName = 'Microsoft YaHei';
set(figHandle, 'PaperUnits', 'centimeters', 'PaperPosition', [0, 0, figSize], 'PaperPositionMode', 'manual');

for k = 1:numel(axesHandles)
    ax = axesHandles(k);
    if ~isgraphics(ax)
        continue;
    end
    set(ax, 'FontName', fontName, 'FontSize', 9, 'LineWidth', 1.0, ...
        'Box', 'on', 'TickDir', 'in', 'Layer', 'top', 'XMinorTick', 'off', 'YMinorTick', 'off');
    try
        ax.GridColor = [0.86, 0.86, 0.86];
        ax.GridAlpha = 0.35;
    catch
    end
    xlabel(ax, get(get(ax, 'XLabel'), 'String'), 'FontName', fontName, 'FontSize', 10);
    ylabel(ax, get(get(ax, 'YLabel'), 'String'), 'FontName', fontName, 'FontSize', 10);
    zlabel(ax, get(get(ax, 'ZLabel'), 'String'), 'FontName', fontName, 'FontSize', 10);
end

% 图例、色标和面板标注也统一为中文字体，避免导出论文图时字体不一致。
try
    set(findall(figHandle, 'Type', 'text'), 'FontName', fontName);
    set(findall(figHandle, 'Type', 'legend'), 'FontName', fontName, 'FontSize', 9, 'Box', 'off');
catch
end
end
