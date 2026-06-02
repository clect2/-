function schedule = function_buildDynamicSchedule(fracData, stageID, cfg, scheduleFile)
%FUNCTION_BUILDDYNAMICSCHEDULE 构造动态验证用的现场施工时间表。
% 优先级：
% 1) 若存在 INPUT\Dynamic_proppant_schedule.txt，则按标准列读取真实砂比、累计砂量和粒径。
% 2) 若不存在，则使用当前 INPUT 中的压力排量数据，并用 Proppant_parameters.txt 中的默认 ramp 生成入口 phi_s。
% 输出字段单位：
% time_s: s; pressure_MPa: MPa; rate_m3_s: m3/s; cumFluid_m3: m3;
% sandRatio_frac: 小数体积分数; cumSand_m3: m3; phi_s: 小数体积分数。

schedule = emptySchedule();
if nargin < 4
    scheduleFile = '';
end

if ~isempty(scheduleFile) && isfile(scheduleFile)
    schedule = readStandardSchedule(scheduleFile, stageID, cfg);
    if ~isempty(schedule.time_s)
        return;
    end
end

sectionNames = fieldnames(fracData);
if isempty(sectionNames) || stageID > numel(sectionNames)
    return;
end
raw = fracData.(sectionNames{stageID});
if isempty(raw) || size(raw, 2) < 3
    return;
end

time_min = raw(:, 1);
pressure_MPa = raw(:, 2);
rate_m3_min = raw(:, 3);
valid = isfinite(time_min) & isfinite(rate_m3_min);
time_min = time_min(valid);
pressure_MPa = pressure_MPa(valid);
rate_m3_min = rate_m3_min(valid);
if isempty(time_min)
    return;
end

rate_m3_s = max(rate_m3_min, 0) ./ 60;
time_s = max(time_min, 0) .* 60;
if numel(time_s) > 1
    dt_s = [0; max(diff(time_s), 0)];
else
    dt_s = 0;
end
cumFluid_m3 = cumsum(rate_m3_s .* dt_s);

% 没有现场砂比时，用默认 ramp 生成体积分数。这里先把 maxConcentration 看作 kg/m3 slurry。
phiMax = concentrationMassToVolumeFraction(cfg.maxConcentration, cfg.proppantDensity);
f = zeros(size(time_s));
if max(time_s) > 0
    f = time_s ./ max(time_s);
end
phi_s = zeros(size(time_s));
for k = 1:numel(time_s)
    if f(k) <= cfg.padFraction
        phi_s(k) = 0;
    elseif f(k) <= cfg.rampEndFraction
        phi_s(k) = phiMax * (f(k) - cfg.padFraction) / max(cfg.rampEndFraction - cfg.padFraction, eps);
    else
        phi_s(k) = phiMax;
    end
end
phi_s(1) = 0;
cumSand_m3 = cumsum(rate_m3_s .* phi_s .* dt_s);

schedule.time_s = time_s;
schedule.pressure_MPa = fillmissingLocal(pressure_MPa, 0);
schedule.rate_m3_s = rate_m3_s;
schedule.cumFluid_m3 = cumFluid_m3;
schedule.sandRatio_frac = phi_s;
schedule.cumSand_m3 = cumSand_m3;
schedule.phi_s = phi_s;
schedule.additive_frac = zeros(size(time_s));
schedule.proppantType = repmat({'默认石英砂'}, size(time_s));
end

function schedule = readStandardSchedule(filename, stageID, cfg)
% 标准文本格式建议列：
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
    if numel(nums) < 8 || any(~isfinite(nums(1:4)))
        continue;
    end
    if nums(1) ~= stageID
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

time_s = rows(:,2) .* 60;
rate_m3_s = max(rows(:,4), 0) ./ 60;
cumFluid = rows(:,5);
sandRatio = rows(:,6) ./ 100;
cumSand = rows(:,7);
phi_s = sandRatio;
if numel(cumFluid) > 1 && any(isfinite(cumSand)) && any(diff(cumSand) > 0)
    dFluid = [cumFluid(1); max(diff(cumFluid), 0)];
    dSand = [cumSand(1); max(diff(cumSand), 0)];
    phi_from_cum = dSand ./ max(dFluid + dSand, eps);
    useCum = isfinite(phi_from_cum) & phi_from_cum >= 0;
    phi_s(useCum) = phi_from_cum(useCum);
end
phi_s = min(max(phi_s, 0), min(cfg.maxPackFraction, 0.45));
phi_s(1) = 0;

schedule.time_s = time_s;
schedule.pressure_MPa = rows(:,3);
schedule.rate_m3_s = rate_m3_s;
schedule.cumFluid_m3 = cumFluid;
schedule.sandRatio_frac = sandRatio;
schedule.cumSand_m3 = cumSand;
schedule.phi_s = phi_s;
schedule.additive_frac = rows(:,8) ./ 100;
schedule.proppantType = types;
end

function phi = concentrationMassToVolumeFraction(cMass, rhoP)
% cMass 若为 kg/m3 slurry，则体积分数约等于 cMass/rhoP。
rhoP = max(rhoP, 1);
phi = cMass ./ rhoP;
phi = min(max(phi, 0), 0.45);
end

function v = fillmissingLocal(v, fallback)
if isempty(v)
    return;
end
bad = ~isfinite(v);
if all(bad)
    v(:) = fallback;
else
    goodIdx = find(~bad);
    badIdx = find(bad);
    v(bad) = interp1(goodIdx, v(goodIdx), badIdx, 'nearest', 'extrap');
end
end

function s = emptySchedule()
s = struct('time_s', [], 'pressure_MPa', [], 'rate_m3_s', [], 'cumFluid_m3', [], ...
    'sandRatio_frac', [], 'cumSand_m3', [], 'phi_s', [], 'additive_frac', [], 'proppantType', {{}});
end