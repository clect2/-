function function_exportProppantResults(ProppantResult, ConductiveSummary, outputDir)
%FUNCTION_EXPORTPROPPANTRESULTS 导出支撑剂铺置和有效导流裂缝统计结果。

if nargin < 3 || isempty(outputDir)
    outputDir = 'OUT_propagate';
end

currentFile = mfilename('fullpath');
currentFolder = fileparts(currentFile);
outFolder = fullfile(currentFolder, outputDir);
if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end

outFile = fullfile(outFolder, 'ProppantSummary.xlsx');
if isfile(outFile)
    delete(outFile);
end

rows = {};
for i = 1:numel(ProppantResult)
    if isempty(ProppantResult{i})
        continue;
    end
    state = ProppantResult{i};
    for wingID = 1:numel(state.wing)
        wing = state.wing(wingID);
        if isempty(wing.x)
            continue;
        end
        rows(end+1, :) = { ...
            state.stage, state.cluster, state.globalCluster, wingID, ...
            wing.createdLength, wing.proppedLength, wing.conductiveLength, ...
            wing.createdVolume, wing.proppedVolume, wing.conductiveVolume, ...
            mean(wing.width, 'omitnan') * 1000, ...
            max(wing.relativeConductivity), ...
            nnz(wing.bridged), wing.sourceConcentration}; %#ok<AGROW>
    end
end

headers = {'Stage','Cluster','GlobalCluster','Wing', ...
    'CreatedLength_m','ProppedLength_m','ConductiveLength_m', ...
    'CreatedFractureVolume_m3','ProppedFractureVolume_m3','ConductiveFractureVolume_m3', ...
    'MeanWidth_mm','MaxRelativeConductivity','BridgedSegments','SourceConcentration_kg_m3'};

if isempty(rows)
    T = cell2table(cell(0, numel(headers)), 'VariableNames', headers);
else
    T = cell2table(rows, 'VariableNames', headers);
end
writetable(T, outFile, 'Sheet', 'WingSummary', 'WriteMode', 'overwrite');
function_showTableInMATLAB(T, '支撑剂铺置翼汇总');

if nargin >= 2 && ~isempty(ConductiveSummary)
    S = struct2table(ConductiveSummary);
    writetable(S, outFile, 'Sheet', 'ConductiveSummary', 'WriteMode', 'overwrite');
    function_showTableInMATLAB(S, '有效导流汇总');
end
end
