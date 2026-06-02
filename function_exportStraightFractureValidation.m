function T_summary = function_exportStraightFractureValidation(X_arr_all, H_arr_all, W_arr_all, summaryDir, diagnosticsDir)
%FUNCTION_EXPORTSTRAIGHTFRACTUREVALIDATION 生成三种缝高模型的直缝半解析基准验证。
% 参考解采用当前 P3D 半解析剖面，固定缝高和线性衰减缝高作为简化模型对照。
if nargin < 4 || isempty(summaryDir)
    summaryDir = fullfile(pwd, 'OUT_evaluate', 'HeightCompare');
end
if nargin < 5 || isempty(diagnosticsDir)
    diagnosticsDir = fullfile(pwd, 'OUT_evaluate', 'Diagnostics');
end
if ~exist(summaryDir, 'dir'), mkdir(summaryDir); end
profileDir = fullfile(diagnosticsDir, 'HeightProfiles');
if ~exist(profileDir, 'dir'), mkdir(profileDir); end
clearDiagnosticFiles(profileDir);

rows = {};
modelNames = {'固定缝高', '线性衰减缝高', 'P3D缝高剖面'};

for stageID = 1:size(X_arr_all, 1)
    for clusterID = 1:size(X_arr_all, 2)
        X_cell = safeCell(X_arr_all, stageID, clusterID);
        H_cell = safeCell(H_arr_all, stageID, clusterID);
        W_cell = safeCell(W_arr_all, stageID, clusterID);
        if isempty(X_cell)
            continue;
        end
        for wingID = 1:2
            x = getWingProfile(X_cell, wingID);
            hRef = getWingProfile(H_cell, wingID);
            wRef = getWingProfile(W_cell, wingID);
            if numel(x) < 2 || isempty(hRef)
                continue;
            end
            x = sort(unique(max(x(:), 0)));
            hRef = fitProfileToX(hRef, x, max(hRef(:)));
            wRef = fitProfileToX(wRef, x, 0.003);
            hRef = max(hRef, 0.1);
            wRef = max(wRef, 1e-5);

            L = max(x);
            hMax = max(hRef);
            hModels = cell(1, 3);
            hModels{1} = hMax * ones(size(x));
            hModels{2} = hMax * max(0, 1 - x ./ max(L, eps));
            hModels{3} = hRef;

            refVolume = trapz(x, hRef .* wRef);
            refLoss = localPressureLossIndex(x, hRef, wRef);
            refLossSum = sum(refLoss, 'omitnan');

            for modelID = 1:3
                hModel = hModels{modelID};
                err = hModel - hRef;
                modelVolume = trapz(x, hModel .* wRef);
                modelLoss = localPressureLossIndex(x, hModel, wRef);
                rows(end+1, :) = {stageID, clusterID, wingID, modelNames{modelID}, ...
                    sqrt(mean(err.^2, 'omitnan')), mean(err, 'omitnan'), ...
                    max(abs(err)), modelVolume, safeRelError(modelVolume, refVolume), ...
                    sum(modelLoss, 'omitnan'), safeRelError(sum(modelLoss, 'omitnan'), refLossSum)}; %#ok<AGROW>
            end

            plotStraightBenchmark(x, hRef, hModels, wRef, modelNames, stageID, clusterID, wingID, profileDir);
        end
    end
end

headers = {'Stage','Cluster','Wing','HeightModel','HeightRMSE_m','HeightMeanError_m', ...
    'HeightMaxAbsError_m','FractureVolumeIndex_m2','VolumeRelativeError', ...
    'PressureLossIndex','PressureLossRelativeError'};
if isempty(rows)
    T_summary = cell2table(cell(0, numel(headers)), 'VariableNames', headers);
else
    T_summary = cell2table(rows, 'VariableNames', headers);
end
outFile = fullfile(summaryDir, '三种缝高模型直缝基准验证.xlsx');
if isfile(outFile), delete(outFile); end
writetable(T_summary, outFile, 'Sheet', 'Summary', 'WriteMode', 'overwrite');
function_showTableInMATLAB(T_summary, '三种缝高模型直缝基准验证');
end

function c = safeCell(C, i, j)
c = [];
try
    if i <= size(C, 1) && j <= size(C, 2)
        c = C{i, j};
    end
catch
    c = [];
end
end

function v = getWingProfile(C, wingID)
v = [];
try
    if ~isempty(C) && numel(C) >= wingID
        v = C{1, wingID};
    end
catch
    v = [];
end
v = v(:);
v = v(isfinite(v));
end

function y = fitProfileToX(yIn, x, fallback)
yIn = yIn(:);
yIn = yIn(isfinite(yIn));
if isempty(yIn)
    y = fallback * ones(size(x));
elseif numel(yIn) == numel(x)
    y = yIn(:);
else
    xi = linspace(min(x), max(x), numel(yIn));
    y = interp1(xi(:), yIn(:), x(:), 'linear', 'extrap');
end
y(~isfinite(y)) = fallback;
y = y(:);
end

function lossIndex = localPressureLossIndex(x, h, w)
% 局部水力阻力指数用于比较缝高模型对压力响应的影响，数值越大代表越难输流。
dx = localDx(x);
lossIndex = dx ./ max(h(:) .* (w(:) .^ 3), eps);
lossIndex(~isfinite(lossIndex)) = 0;
end

function dx = localDx(x)
x = x(:);
if numel(x) < 2
    dx = ones(size(x));
else
    dx = [max(diff(x), eps); max(x(end) - x(end-1), eps)];
end
end

function r = safeRelError(a, b)
if ~isfinite(b) || abs(b) <= eps
    r = 0;
else
    r = (a - b) / b;
end
if ~isfinite(r), r = 0; end
end

function plotStraightBenchmark(x, hRef, hModels, wRef, modelNames, stageID, clusterID, wingID, outDir)
palette = function_spePalette();
fig = figure('Color', 'w', 'Visible', 'off');
ax1 = subplot(3,1,1);
hold(ax1, 'on');
plot(ax1, x, hModels{1}, '-', 'Color', palette.gray, 'LineWidth', 1.2);
plot(ax1, x, hModels{2}, '-', 'Color', palette.green, 'LineWidth', 1.2);
plot(ax1, x, hModels{3}, '-', 'Color', palette.blue, 'LineWidth', 1.5);
ylabel(ax1, '缝高 / m');
title(ax1, sprintf('第%d段 第%d簇 第%d翼：直缝缝高基准验证', stageID, clusterID, wingID));
legend(ax1, modelNames, 'Location', 'northeast', 'Box', 'off');
grid(ax1, 'on');

ax2 = subplot(3,1,2);
plot(ax2, x, wRef * 1000, '-', 'Color', palette.orange, 'LineWidth', 1.4);
ylabel(ax2, '开度 / mm');
grid(ax2, 'on');

ax3 = subplot(3,1,3);
hold(ax3, 'on');
lossColors = [palette.gray; palette.green; palette.blue];
for k = 1:3
    loss = localPressureLossIndex(x, hModels{k}, wRef);
    loss = loss ./ max(max(loss), eps);
    plot(ax3, x, loss, 'Color', lossColors(k,:), 'LineWidth', 1.2);
end
xlabel(ax3, '距射孔距离 / m');
ylabel(ax3, '归一化水力阻力 / -');
grid(ax3, 'on');
function_applySPEFigureStyle(fig, findall(fig, 'Type', 'axes'), 'wide');
baseName = sprintf('Stage_%02d_Cluster_%02d_Wing_%d_height_benchmark', stageID, clusterID, wingID);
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

