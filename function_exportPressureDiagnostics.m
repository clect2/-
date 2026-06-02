function [T_time, T_summary] = function_exportPressureDiagnostics(PressureDiagnostics, diagnosticsDir)
%FUNCTION_EXPORTPRESSUREDIAGNOSTICS 导出并绘制每段每簇压力贡献诊断。
% 该表把模型压力拆成基础净压、射孔摩阻、低导流惩罚和桥堵惩罚，便于解释压力拟合。
if nargin < 2 || isempty(diagnosticsDir)
    diagnosticsDir = fullfile(pwd, 'OUT_evaluate', 'Diagnostics');
end
if ~exist(diagnosticsDir, 'dir'), mkdir(diagnosticsDir); end
pressureDir = fullfile(diagnosticsDir, 'Pressure');
if ~exist(pressureDir, 'dir'), mkdir(pressureDir); end
clearDiagnosticFiles(pressureDir);

headers = pressureHeaders();
allRows = [];
summaryRows = {};
for stageID = 1:size(PressureDiagnostics, 1)
    for clusterID = 1:size(PressureDiagnostics, 2)
        rows = [];
        try
            rows = PressureDiagnostics{stageID, clusterID};
        catch
            rows = [];
        end
        if isempty(rows)
            continue;
        end
        allRows = [allRows; rows]; %#ok<AGROW>
        summaryRows(end+1, :) = summarizeRows(rows, stageID, clusterID); %#ok<AGROW>
        plotPressureRows(rows, pressureDir);
    end
end

if isempty(allRows)
    T_time = array2table(zeros(0, numel(headers)), 'VariableNames', headers);
else
    T_time = array2table(allRows, 'VariableNames', headers);
end
summaryHeaders = {'Stage','Cluster','GlobalCluster','RMSE_MPa','MAE_MPa','MaxAbsError_MPa', ...
    'MeanEffectiveHeight_m','MeanRate_m3_min','ZeroRateNonNegative','NoNaNInf'};
if isempty(summaryRows)
    T_summary = cell2table(cell(0, numel(summaryHeaders)), 'VariableNames', summaryHeaders);
else
    T_summary = cell2table(summaryRows, 'VariableNames', summaryHeaders);
end

outFile = fullfile(diagnosticsDir, 'PressureDiagnostics.xlsx');
if isfile(outFile), delete(outFile); end
writetable(T_time, outFile, 'Sheet', 'TimeSeries', 'WriteMode', 'overwrite');
writetable(T_summary, outFile, 'Sheet', 'FitSummary', 'WriteMode', 'overwrite');
function_showTableInMATLAB(T_summary, '压力诊断拟合误差汇总');
function_showTableInMATLAB(T_time, '压力诊断时序数据', 300);
end

function headers = pressureHeaders()
headers = {'Stage','Cluster','GlobalCluster','TimeIndex','Time_min','MeasuredPressure_MPa', ...
    'ModelPressure_MPa','EffectiveRate_m3_min','EffectiveHeight_m','CreatedLength_m','Lsum_m', ...
    'BasePressure_MPa','PerfFriction_MPa','ConductivityPenalty_MPa','BridgePenalty_MPa', ...
    'AvgRelativeConductivity','BridgedFraction','GrowthIterations'};
end

function row = summarizeRows(rows, stageID, clusterID)
valid = isfinite(rows(:,6)) & isfinite(rows(:,7));
err = rows(valid,7) - rows(valid,6);
if isempty(err)
    rmse = 0; mae = 0; maxAbs = 0;
else
    rmse = sqrt(mean(err.^2, 'omitnan'));
    mae = mean(abs(err), 'omitnan');
    maxAbs = max(abs(err));
end
zeroRate = rows(:,8) <= eps;
zeroRateNonNegative = all(rows(zeroRate,7) >= 0);
row = {stageID, clusterID, rows(1,3), rmse, mae, maxAbs, ...
    mean(rows(:,9), 'omitnan'), mean(rows(:,8), 'omitnan'), zeroRateNonNegative, all(isfinite(rows(:)))};
end

function plotPressureRows(rows, outDir)
palette = function_spePalette();
time = rows(:,5);
if all(time == 0) || numel(unique(time)) < 2
    time = rows(:,4);
end
fig = figure('Color', 'w', 'Visible', 'off');
ax1 = subplot(3,1,1);
plot(ax1, time, rows(:,6), '-', 'Color', palette.darkGray, 'LineWidth', 1.4); hold(ax1, 'on');
plot(ax1, time, rows(:,7), '-', 'Color', palette.blue, 'LineWidth', 1.5);
ylabel(ax1, '压力 / MPa');
title(ax1, sprintf('第%d段 第%d簇：压力拟合与压力贡献', rows(1,1), rows(1,2)));
legend(ax1, {'实测压力', '模型压力'}, 'Location', 'best', 'Box', 'off');
grid(ax1, 'on');

ax2 = subplot(3,1,2);
plot(ax2, time, rows(:,12), '-', 'Color', palette.blue, 'LineWidth', 1.2); hold(ax2, 'on');
plot(ax2, time, rows(:,13), '-', 'Color', palette.orange, 'LineWidth', 1.2);
plot(ax2, time, rows(:,14), '-', 'Color', palette.green, 'LineWidth', 1.2);
plot(ax2, time, rows(:,15), '-', 'Color', palette.red, 'LineWidth', 1.2);
ylabel(ax2, '压力贡献 / MPa');
legend(ax2, {'基础净压', '射孔摩阻', '低导流惩罚', '桥堵惩罚'}, 'Location', 'best', 'Box', 'off');
grid(ax2, 'on');

ax3 = subplot(3,1,3);
stackData = max(rows(:,13:15), 0);
hArea = area(ax3, time, stackData, 'LineStyle', 'none');
areaColors = [palette.orange; palette.green; palette.red];
for k = 1:min(numel(hArea), size(areaColors, 1))
    hArea(k).FaceColor = areaColors(k,:);
    hArea(k).FaceAlpha = 0.75;
end
ylabel(ax3, '附加压力 / MPa');
xlabel(ax3, '时间 / min');
grid(ax3, 'on');
function_applySPEFigureStyle(fig, findall(fig, 'Type', 'axes'), 'wide');
baseName = sprintf('Stage_%02d_Cluster_%02d_pressure_diagnostics', rows(1,1), rows(1,2));
function_exportFigureSPE(fig, fullfile(outDir, baseName));
% 保留图窗显示，不关闭。
end

function clearDiagnosticFiles(folderPath)
% 只清理当前诊断子目录的旧图件，避免不同算例的簇/翼图残留。
patterns = {'*.jpg','*.png','*.tif','*.pdf','*.xlsx'};
for k = 1:numel(patterns)
    files = dir(fullfile(folderPath, patterns{k}));
    for i = 1:numel(files)
        delete(fullfile(folderPath, files(i).name));
    end
end
end

