function schedule = function_buildTreatmentSchedule(fracData, stageID, cfg, scheduleFile)
%FUNCTION_BUILDTREATMENTSCHEDULE 构造复杂缝网络模型使用的施工时间表。
% 输出砂浓度统一为固相体积分数 phi_s。若存在现场累计砂量，优先用累计砂量差分。

if nargin < 3 || isempty(cfg)
    cfg = readProppantData('');
end
if nargin < 4
    scheduleFile = '';
end

schedule = emptySchedule();
if ~isempty(scheduleFile) && isfile(scheduleFile)
    schedule = readExternalSchedule(scheduleFile, stageID, cfg);
    if ~isempty(schedule.time_s)
        return;
    end
end

sectionNames = fieldnames(fracData);
if stageID > numel(sectionNames)
    return;
end
raw = fracData.(sectionNames{stageID});
if isempty(raw) || size(raw,2) < 3
    return;
end

time_min = raw(:,1);
pressure_MPa = raw(:,2);
rate_m3_min = raw(:,3);
valid = isfinite(time_min) & isfinite(rate_m3_min);
time_min = time_min(valid);
pressure_MPa = fillMissingLocal(pressure_MPa(valid), 0);
rate_m3_min = rate_m3_min(valid);
if isempty(time_min)
    return;
end

time_s = max(time_min, 0) * 60;
rate_m3_s = max(rate_m3_min, 0) / 60;
dt_s = [0; max(diff(time_s), 0)];
cumFluid_m3 = cumsum(rate_m3_s .* dt_s);

phiMax = massConcentrationToPhi(cfg.maxConcentration, cfg.proppantDensity, 'perSlurry');
frac = zeros(size(time_s));
if max(time_s) > 0
    frac = time_s ./ max(time_s);
end
phi_s = zeros(size(time_s));
for k = 1:numel(phi_s)
    if frac(k) <= cfg.padFraction
        phi_s(k) = 0;
    elseif frac(k) <= cfg.rampEndFraction
        phi_s(k) = phiMax * (frac(k) - cfg.padFraction) / max(cfg.rampEndFraction - cfg.padFraction, eps);
    else
        phi_s(k) = phiMax;
    end
end
phi_s(1) = 0;
cumSand_m3 = cumsum(rate_m3_s .* phi_s .* dt_s);

schedule.time_s = time_s;
schedule.pressure_MPa = pressure_MPa;
schedule.rate_m3_s = rate_m3_s;
schedule.cumFluid_m3 = cumFluid_m3;
schedule.sandRatio_frac = phi_s;
schedule.cumSand_m3 = cumSand_m3;
schedule.phi_s = min(max(phi_s, 0), min(0.45, cfg.maxPackFraction * 0.95));
schedule.proppantType = repmat({'默认石英砂'}, size(time_s));
end

function schedule = readExternalSchedule(filename, stageID, cfg)
% 标准列：
% stage time_min pressure_MPa rate_m3_min cumFluid_m3 sandRatio_percent cumSand_m3 additive_percent proppantType
schedule = emptySchedule();
fid = fopen(filename, 'r');
if fid < 0
    return;
end
cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>
rows = [];
types = {};
while ~feof(fid)
    line = strtrim(fgetl(fid));
    if isempty(line) || startsWith(line, '--') || startsWith(line, '#') || strcmp(line, '/')
        continue;
    end
    parts = strsplit(line);
    nums = str2double(parts(1:min(8, numel(parts))));
    if numel(nums) < 8 || any(~isfinite(nums(1:4))) || nums(1) ~= stageID
        continue;
    end
    rows = [rows; nums(1:8)]; %#ok<AGROW>
    if numel(parts) >= 9
        types{end+1,1} = strjoin(parts(9:end), ' '); %#ok<AGROW>
    else
        types{end+1,1} = '现场支撑剂'; %#ok<AGROW>
    end
end
if isempty(rows)
    return;
end

time_s = rows(:,2) * 60;
rate_m3_s = max(rows(:,4), 0) / 60;
cumFluid = rows(:,5);
sandRatio = rows(:,6) / 100;
cumSand = rows(:,7);
phi_s = sandRatio;
if numel(cumSand) > 1 && any(diff(cumSand) > 0)
    dFluid = [cumFluid(1); max(diff(cumFluid), 0)];
    dSand = [cumSand(1); max(diff(cumSand), 0)];
    phiFromCum = dSand ./ max(dFluid + dSand, eps);
    use = isfinite(phiFromCum) & phiFromCum >= 0;
    phi_s(use) = phiFromCum(use);
end
phi_s = min(max(phi_s, 0), min(0.45, cfg.maxPackFraction * 0.95));
phi_s(1) = 0;

schedule.time_s = time_s;
schedule.pressure_MPa = rows(:,3);
schedule.rate_m3_s = rate_m3_s;
schedule.cumFluid_m3 = cumFluid;
schedule.sandRatio_frac = sandRatio;
schedule.cumSand_m3 = cumSand;
schedule.phi_s = phi_s;
schedule.proppantType = types;
end

function phi = massConcentrationToPhi(cMass, rhoP, basis)
rhoP = max(rhoP, 1);
if strcmpi(basis, 'perCleanFluid')
    vp = cMass ./ rhoP;
    phi = vp ./ (1 + vp);
else
    phi = cMass ./ rhoP;
end
phi = min(max(phi, 0), 0.45);
end

function v = fillMissingLocal(v, fallback)
bad = ~isfinite(v);
if all(bad)
    v(:) = fallback;
elseif any(bad)
    good = find(~bad);
    v(bad) = interp1(good, v(good), find(bad), 'nearest', 'extrap');
end
end

function s = emptySchedule()
s = struct('time_s', [], 'pressure_MPa', [], 'rate_m3_s', [], ...
    'cumFluid_m3', [], 'sandRatio_frac', [], 'cumSand_m3', [], ...
    'phi_s', [], 'proppantType', {{}});
end
