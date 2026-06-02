function params = function_dynamicP3DParams(monitorCtrl, reservoirData, PerforationData, stageID, clusterID, wingID, cfg)
%FUNCTION_DYNAMICP3DPARAMS 从现有输入中抽取单簇直缝 P3D 验证参数。
% 本函数只服务 v0.4 动态验证入口，不影响旧主流程。

if nargin < 7 || isempty(cfg)
    cfg = readProppantData('');
end
allData = monitorCtrl.ALLDATA;
if isempty(allData)
    error('Fracturing_section_parameters.txt 中没有 ALLDATA，无法构造 P3D 参数。');
end

if stageID <= size(PerforationData, 1)
    numClusters = PerforationData(stageID, 2);
else
    numClusters = 1;
end
if ~isfinite(numClusters) || numClusters < 1
    numClusters = 1;
end

globalCluster = sum(max(PerforationData(1:max(stageID-1,0),2), 0), 'omitnan') + clusterID;
globalCluster = max(1, min(globalCluster, size(allData, 1)));

params = struct();
params.stageID = stageID;
params.clusterID = clusterID;
params.wingID = wingID;
params.globalCluster = globalCluster;
params.numClusters = numClusters;
params.fluidViscosity_Pa_s = 0.003;       % 动态压力剖面使用的滑溜水等效黏度
params.porePressure_MPa = reservoirData.PP;
params.KIC_Pa_m05 = reservoirData.KIC * 1e6;
params.closureStress_MPa = allData(globalCluster, 13);
if ~isfinite(params.closureStress_MPa) || params.closureStress_MPa <= 0
    params.closureStress_MPa = cfg.closureStressMPa;
end
params.upperStress_MPa = params.closureStress_MPa + 6;
params.lowerStress_MPa = params.closureStress_MPa + 8;
params.nu = allData(globalCluster, 6);
if ~isfinite(params.nu) || params.nu <= 0 || params.nu >= 0.49
    params.nu = 0.25;
end
E_GPa = allData(globalCluster, 4);
if ~isfinite(E_GPa) || E_GPa <= 0
    E_GPa = 30;
end
% 为兼容已有 function_length_P3D 的量纲写法，保留旧程序中的 Ep 缩放方式。
params.Ep_legacy = E_GPa * 1e3 / max(1 - params.nu^2, 0.1);
Clv = allData(globalCluster, 8);
if ~isfinite(Clv) || Clv <= 0
    Clv = 0.0001;
end
params.leakoff_m_s05 = max((Clv * 0.1) / 2, 1e-6);
params.spurtLoss_m3_m2 = 0.00005;
params.initialWidth_m = 0.004;
params.B = 1;
params.heightFallback_m = allData(globalCluster, 3) + 10;
params.minWidthPressure_m = max(cfg.minWidth, 1e-4);
end