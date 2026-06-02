function function_exportFigureSPE(figHandle, outBase)
%FUNCTION_EXPORTFIGURESPE 统一导出图件；当前版本只保存 JPG，并保留 MATLAB 图窗显示。
if nargin < 1 || isempty(figHandle)
    figHandle = gcf;
end
if nargin < 2 || isempty(outBase)
    error('输出文件基础路径 outBase 不能为空。');
end

[outDir, nameOnly, ext] = fileparts(outBase);
if isempty(outDir)
    outDir = pwd;
end
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
if ~isempty(ext)
    outBase = fullfile(outDir, nameOnly);
else
    outBase = fullfile(outDir, nameOnly);
end

set(figHandle, 'Color', 'w', 'Visible', 'off', 'InvertHardcopy', 'off', 'PaperPositionMode', 'auto');
legacyExt = {'.png', '.tif', '.pdf'};
for k = 1:numel(legacyExt)
    oldFile = [outBase, legacyExt{k}];
    if isfile(oldFile)
        delete(oldFile);
    end
end
fileName = [outBase, '.jpg'];
try
    if exist('exportgraphics', 'file') == 2
        exportgraphics(figHandle, fileName, 'Resolution', 600);
        return;
    end
catch
end
print(figHandle, fileName, '-djpeg', '-r600');
end
