function [ftacturing_time, ftacturing_preasure, ftacturing_displacement, t_max] = function_FractureCurve(allsheets, inputFile, outputFolder)
% function_FractureCurve
% Plot pumping-pressure matching curves and injection-rate curves for each stage.
% The figure style is adjusted for high-quality SCI manuscript figures.
%
% Inputs:
%   allsheets    : cell/string/char array of Excel sheet names.
%   inputFile    : optional, full Excel file path. If omitted, the function
%                  searches for an Excel file in OUT_propagate automatically.
%   outputFolder : optional, output folder for figures. If omitted, figures
%                  are saved to OUT_propagate.
%
% Expected columns in each sheet:
%   Column 1: measured time, min
%   Column 2: measured pumping pressure, MPa
%   Column 3: injection rate, m^3/min
%   Column 4: fitting time, min
%   Column 5: fitted pumping pressure, MPa
%
% Output figures:
%   Only JPG files are exported, with 600 dpi resolution.

    if nargin < 1 || isempty(allsheets)
        error('The sheet-name list ''allsheets'' is required.');
    end

    if ischar(allsheets) || isstring(allsheets)
        allsheets = cellstr(allsheets);
    end

    currentFile = mfilename('fullpath');
    currentFolder = fileparts(currentFile);

    if nargin < 3 || isempty(outputFolder)
        outputFolder = fullfile(currentFolder, 'OUT_propagate');
        if ~exist(outputFolder, 'dir') && exist(fullfile(pwd, 'OUT_propagate'), 'dir')
            outputFolder = fullfile(pwd, 'OUT_propagate');
        end
    end

    if nargin < 2 || isempty(inputFile)
        inputFile = localFindExcelFile(currentFolder, allsheets);
    end

    if ~isfile(inputFile)
        error(['Input file was not found: %s\n', ...
               'Please pass the Excel file explicitly, for example:\n', ...
               'function_FractureCurve(allsheets, fullfile(pwd, ''OUT_propagate'', ''your_file.xlsx''));'], inputFile);
    end

    if ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
    end

    allData = cell(length(allsheets), 1);
    for i = 1:length(allsheets)
        sheetName = allsheets{i};
        fprintf('Reading sheet: %s\n', sheetName);
        try
            allData{i} = readtable(inputFile, 'Sheet', sheetName, 'VariableNamingRule', 'preserve');
        catch
            allData{i} = readtable(inputFile, 'Sheet', sheetName);
        end
    end

    % Journal-style colors.
    colorPumping = [0, 114, 178] / 255;     % blue
    colorFit     = [220, 20, 20] / 255;     % red
    colorRate    = [0, 150, 100] / 255;     % green
    colorGrid    = [0.86, 0.86, 0.86];

    ftacturing_time = [];
    ftacturing_preasure = [];
    ftacturing_displacement = [];
    t_max = [];

    for i = 1:length(allsheets)
        single_segment_data = localTableToNumericArray(allData{i});

        if size(single_segment_data, 2) < 5
            error('Sheet %s must contain at least five numeric columns.', allsheets{i});
        end

        ftacturing_time = single_segment_data(:, 1);
        ftacturing_preasure = single_segment_data(:, 2);
        ftacturing_displacement = single_segment_data(:, 3);
        fitting_time = single_segment_data(:, 4);
        fitting_preasure = single_segment_data(:, 5);

        ftacturing_time = ftacturing_time(:);
        ftacturing_preasure = ftacturing_preasure(:);
        ftacturing_displacement = ftacturing_displacement(:);
        fitting_time = fitting_time(:);
        fitting_preasure = fitting_preasure(:);

        nRows = length(ftacturing_time);
        t_max = nRows;

        % If the measured time column is empty or all zeros, use sequence time.
        if all(~isfinite(ftacturing_time)) || all(ftacturing_time == 0 | isnan(ftacturing_time))
            ftacturing_time = (1:nRows).';
        end

        measuredMask = isfinite(ftacturing_time) & isfinite(ftacturing_preasure) & isfinite(ftacturing_displacement);
        fitMask = isfinite(fitting_time) & isfinite(fitting_preasure) & fitting_time ~= 0 & fitting_preasure ~= 0;

        plotTime = ftacturing_time(measuredMask);
        plotPressure = ftacturing_preasure(measuredMask);
        plotRate = ftacturing_displacement(measuredMask);
        plotFitTime = fitting_time(fitMask);
        plotFitPressure = fitting_preasure(fitMask);

        if isempty(plotTime) || isempty(plotPressure)
            warning('Sheet %s has no valid pumping-pressure data. This sheet is skipped.', allsheets{i});
            continue;
        end

        fig = figure('Color', 'w', ...
                     'Units', 'centimeters', ...
                     'Position', [5, 5, 16, 9], ...
                     'Renderer', 'painters', ...
                     'Visible', 'off');
        ax = axes(fig);
        hold(ax, 'on');
        grid(ax, 'on');
        box(ax, 'off');  % hide default top ticks; a clean top border is added manually below

        % Left axis: pumping pressure.
        yyaxis(ax, 'left');
        hPressure = plot(ax, plotTime, plotPressure, '-', ...
                         'Color', colorPumping, ...
                         'LineWidth', 1.6);
        hold(ax, 'on');

        if ~isempty(plotFitTime)
            hFit = plot(ax, plotFitTime, plotFitPressure, '-', ...
                        'Color', colorFit, ...
                        'LineWidth', 1.8);
        else
            hFit = gobjects(0);
        end

        ylabel(ax, '施工压力 / MPa', ...
               'FontName', 'Microsoft YaHei', ...
               'FontSize', 10, ...
               'Color', colorPumping);
        ax.YAxis(1).Color = colorPumping;

        pressureValues = [plotPressure; plotFitPressure];
        pressureValues = pressureValues(isfinite(pressureValues));
        if ~isempty(pressureValues)
            pMin = min(pressureValues);
            pMax = max(pressureValues);
            pPad = max(1.0, 0.08 * (pMax - pMin));
            ylim(ax, [pMin - pPad, pMax + pPad]);
        end

        % Right axis: injection rate.
        % The right-axis upper limit is enlarged so that the injection-rate
        % curve is placed in the lower-middle part of the figure.
        yyaxis(ax, 'right');
        hRate = plot(ax, plotTime, plotRate, '-', ...
                     'Color', colorRate, ...
                     'LineWidth', 1.5);
        ylabel(ax, '排量 / m^3/min', ...
               'FontName', 'Microsoft YaHei', ...
               'FontSize', 10, ...
               'Color', colorRate);
        ax.YAxis(2).Color = colorRate;

        rateValues = plotRate(isfinite(plotRate));
        if ~isempty(rateValues)
            rMax = max(rateValues);
            if rMax <= 0
                ylim(ax, [0, 1]);
                yticks(ax, 0:0.5:1);
            else
                rTop = 3.0 * rMax;
                ylim(ax, [0, rTop]);
                yticks(ax, linspace(0, rTop, 4));
            end
        end

        % Shared x-axis.
        xlabel(ax, '时间 / min', ...
               'FontName', 'Microsoft YaHei', ...
               'FontSize', 10, ...
               'Interpreter', 'tex');

        xValues = [plotTime; plotFitTime];
        xValues = xValues(isfinite(xValues));
        if ~isempty(xValues)
            xMin = min(xValues);
            xMax = max(xValues);
            if xMin == xMax
                xlim(ax, [xMin - 1, xMax + 1]);
            else
                xlim(ax, [xMin, xMax]);
            end
        end

        % Axis formatting: inward ticks, no minor ticks on the injection-rate axis,
        % and no top-axis ticks because the box is turned off.
        set(ax, 'FontName', 'Microsoft YaHei', ...
                'FontSize', 9, ...
                'LineWidth', 0.9, ...
                'TickDir', 'in', ...
                'TickLength', [0.008, 0.008], ...
                'Layer', 'top', ...
                'XMinorTick', 'off', ...
                'YMinorTick', 'off');

        try
            ax.YAxis(1).MinorTick = 'off';
            ax.YAxis(2).MinorTick = 'off';
        catch
            % Compatibility with older MATLAB versions.
        end

        try
            ax.GridColor = colorGrid;
            ax.GridAlpha = 0.22;
            ax.MinorGridAlpha = 0.08;
        catch
            % Compatibility with older MATLAB versions.
        end

        % Add a black top border without displaying top-axis ticks.
        % The default box is kept off because MATLAB would otherwise show top ticks.
        yyaxis(ax, 'left');
        xLimitsForTopBorder = xlim(ax);
        yLimitsForTopBorder = ylim(ax);
        hTopBorder = plot(ax, xLimitsForTopBorder, ...
                          [yLimitsForTopBorder(2), yLimitsForTopBorder(2)], ...
                          'k-', ...
                          'LineWidth', 0.9, ...
                          'HandleVisibility', 'off', ...
                          'Clipping', 'off');
        try
            uistack(hTopBorder, 'top');
        catch
            % Compatibility with older MATLAB versions.
        end

        yyaxis(ax, 'left');
        if isempty(hFit)
            lgd = legend(ax, [hPressure, hRate], ...
                         {'实测压力', '排量'}, ...
                         'Location', 'northeast');
        else
            lgd = legend(ax, [hPressure, hFit, hRate], ...
                         {'实测压力', '拟合压力', '排量'}, ...
                         'Location', 'northeast');
        end
        set(lgd, 'FontName', 'Microsoft YaHei', ...
                 'FontSize', 8.5, ...
                 'Box', 'off');

        % 中文图题便于直接在 MATLAB 窗口中检查。
        title(ax, sprintf('第%d段施工压力拟合', i), 'FontName', 'Microsoft YaHei', 'FontSize', 11);
        set(fig, 'PaperPositionMode', 'auto');

        baseFileName = sprintf('Stage_%02d_pressure_matching', i);
        jpgPath = fullfile(outputFolder, [baseFileName, '.jpg']);

        try
            exportgraphics(fig, jpgPath, 'Resolution', 600);
        catch
            print(fig, jpgPath, '-djpeg', '-r600');
        end

        % 保留图窗显示，不关闭。
    end
end

function inputFile = localFindExcelFile(currentFolder, allsheets)
% Find the most likely Excel file without relying on a Chinese file name.

    searchFolders = { ...
        fullfile(currentFolder, 'OUT_propagate'), ...
        fullfile(pwd, 'OUT_propagate'), ...
        currentFolder, ...
        pwd};

    candidates = {};
    for k = 1:numel(searchFolders)
        folderNow = searchFolders{k};
        if ~exist(folderNow, 'dir')
            continue;
        end

        files1 = dir(fullfile(folderNow, '*.xlsx'));
        files2 = dir(fullfile(folderNow, '*.xls'));
        filesNow = [files1; files2];

        for j = 1:numel(filesNow)
            fileName = filesNow(j).name;
            if startsWith(fileName, '~$')
                continue;
            end
            candidates{end + 1, 1} = fullfile(folderNow, fileName); %#ok<AGROW>
        end
    end

    candidates = unique(candidates, 'stable');

    if isempty(candidates)
        error(['No Excel file was found in OUT_propagate or the current working folder.\n', ...
               'Please pass the Excel file explicitly as the second input argument.']);
    end

    if numel(candidates) == 1
        inputFile = candidates{1};
        fprintf('Using Excel file: %s\n', inputFile);
        return;
    end

    scores = zeros(numel(candidates), 1);
    requiredSheets = cellstr(allsheets);

    for i = 1:numel(candidates)
        [~, baseName, extName] = fileparts(candidates{i});
        lowerName = lower([baseName, extName]);

        % Give a small priority to English pressure-matching file names.
        if contains(lowerName, 'pressure') || contains(lowerName, 'matching') || contains(lowerName, 'fit')
            scores(i) = scores(i) + 20;
        end

        % Give priority to the Excel file that contains the requested sheets.
        try
            [~, sheetList] = xlsfinfo(candidates{i});
            if ~isempty(sheetList)
                matchCount = sum(ismember(requiredSheets, sheetList));
                scores(i) = scores(i) + 100 * matchCount;
            end
        catch
            % Ignore files that cannot be inspected here.
        end
    end

    [bestScore, bestIdx] = max(scores);

    if bestScore == 0
        msg = sprintf('Several Excel files were found, but none could be matched confidently:\n');
        for i = 1:numel(candidates)
            msg = sprintf('%s  %d) %s\n', msg, i, candidates{i});
        end
        msg = sprintf('%sPlease pass the correct Excel file as the second input argument.', msg);
        error('%s', msg);
    end

    inputFile = candidates{bestIdx};
    fprintf('Using Excel file: %s\n', inputFile);
end

function numericArray = localTableToNumericArray(T)
% Convert table data to a numeric array robustly.

    raw = table2cell(T);
    numericArray = nan(size(raw));

    for r = 1:size(raw, 1)
        for c = 1:size(raw, 2)
            value = raw{r, c};
            if isnumeric(value)
                if isscalar(value)
                    numericArray(r, c) = value;
                end
            elseif islogical(value)
                numericArray(r, c) = double(value);
            elseif ischar(value) || isstring(value)
                numericArray(r, c) = str2double(value);
            end
        end
    end
end
