function  [iteration,opt_inf,G,FracCell_idx,FracCell_sub,SRV,N,M,cellsize,Ymax,FracData] = function_calculatetarget(iteration,stage_displacement,ExDistance,model,area,dx,dy,Ymax,outputDir, isIterative, k,nf_control)
    % 该目标函数用于计算输出每个迭代步对应的目标函数，
    % iteration代表优化模式，在模型计算中没有用到，
    % opt_inf，优化指标数组，包含迭代次数，各类体积，弥合系数等

    %% 1. 数据预处理
    FracData = flipud(model);                  % 翻转行坐标
    NStage   = numel(stage_displacement(:,1)); % 裂缝段数量
    [M, N]   = size(FracData);
    cellsize = [dx, dy];
    % 生成网格
    G = cartGrid([N, M], [N, M].*cellsize);

     ExGrid_X = ceil(ExDistance/cellsize(1));
     ExGrid_Y = ceil(ExDistance/cellsize(2));
%     ExGrid_X = ExDistance/cellsize(1);
%     ExGrid_Y = ExDistance/cellsize(2);

    FracCell_idx = zeros([],1);
    FracCell_sub = zeros([],2);

    %% 2. 裂缝扩展区域计算
    for i = 1 : NStage
        % 原裂缝单元
        SRV.Frac{i,1}.Index = find(FracData' == i);
        [SRV.Frac{i,1}.Subscript(:,1), SRV.Frac{i,1}.Subscript(:,2)] = find(FracData == i);

        % 扩展
        sub = SRV.Frac{i,1}.Subscript;
        SRV.Stage{i,1}.Subscript = [];
        for j = 1 : size(sub,1)
            [A, B] = meshgrid( ...
                (sub(j,2)-ExGrid_Y):(sub(j,2)+ExGrid_Y), ...
                (sub(j,1)-ExGrid_X):(sub(j,1)+ExGrid_X) ...
            );
            SRV.Stage{i,1}.Subscript = [SRV.Stage{i,1}.Subscript; A(:), B(:)];
        end
        SRV.Stage{i,1}.Subscript = unique(SRV.Stage{i,1}.Subscript, 'rows');
        SRV.Stage{i,1}.Index = sub2ind([N, M], ...
            SRV.Stage{i,1}.Subscript(:,1), SRV.Stage{i,1}.Subscript(:,2));

        FracCell_idx = [FracCell_idx; SRV.Frac{i,1}.Index];
        FracCell_sub = [FracCell_sub; SRV.Frac{i,1}.Subscript];
    end

    %% 3. 并集 & 交集计算
    SRV.Union     = [];
    SRV.Intersect = [];
    for i = 1 : NStage
        for j = i+1 : NStage
            SRV.Union     = [SRV.Union; ...
                union( SRV.Stage{i,1}.Index, SRV.Stage{j,1}.Index, 'stable' )];
            SRV.Intersect = [SRV.Intersect; ...
                intersect( SRV.Stage{i,1}.Index, SRV.Stage{j,1}.Index, 'stable' )];
        end
    end
    SRV.Union     = unique(SRV.Union);
    SRV.Intersect = unique(SRV.Intersect);

    %% 4. 目标函数计算
    effective_volume     = numel(SRV.Union);                   % 并集格子数
    repeated_volume      = numel(SRV.Intersect);               % 交集格子数
    total_volume         = area;                                % 你提供的总面积
    bridging_coefficient = (effective_volume - repeated_volume) / area;

    % 原有输出矩阵
    opt_inf(1, :) = [iteration, bridging_coefficient, total_volume, ...
                     effective_volume, repeated_volume];

    %% 5. 导出到 Excel（位于当前函数所在目录的 outputDir 子目录下）
    currDir = fileparts(mfilename('fullpath'));
    evalDir = fullfile(currDir, outputDir);
    if ~exist(evalDir, 'dir')
        mkdir(evalDir);
    end

    % 动态生成文件名
    if strcmp(outputDir, 'OUT_optimize')
        if isIterative
            fileName = sprintf('压裂效果评价_迭代%d.xlsx', k);
        else
            fileName = 'optimization_results.xlsx';
        end
    else
        if nf_control == 1
            fileName = 'evaluation_results.xlsx';
        end
    end
    outputFile = fullfile(evalDir, fileName);

    % 非迭代模式时清空旧文件
    if ~isIterative || ~strcmp(outputDir, 'OUT_optimize')
        if exist(outputFile, 'file')
            delete(outputFile);
        end
    end

    % 写入 Excel
    headers = {'effective_volume', 'repeated_volume', 'total_volume', 'bridging_coefficient'};
    data    = [effective_volume, repeated_volume, total_volume, bridging_coefficient];
    T       = array2table(data, 'VariableNames', headers);
    writetable(T, outputFile);
    function_showTableInMATLAB(T, '压裂效果评价汇总');
end
