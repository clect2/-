function plotFracResults(network,G, FracCell_idx, FracCell_sub, SRV, cellsize, Ymax, FracData, iteration, NF_type, NF_length, NF_space,outputDirName, fileName,evaluate_graph,CONTROL5)
    %% 生成天然裂缝背景
        %% 1. 网格尺寸与物理范围
    [M, N] = size(network);
     cs    = cellsize(1);      % 确保标量
    x_max = N ;
    y_max = M * cs;

    %% 2. 生成天然裂缝背景
    emptyMat = zeros(M, N);
    if CONTROL5 == 2
        % 只有 CONTROL5==2 时才真正生成天然裂缝
        if NF_type ~= 6
            All_NF = function_naturefracture1(emptyMat, NF_space, NF_length, NF_type);
        else
            All_NF = function_ts_nf1(emptyMat, NF_space, NF_length, NF_type);
        end
    else
        % CONTROL5==1 时不显示天然裂缝，直接全零
        All_NF = zeros(M, N);
    end
    % 新建图形窗口
    figure;
    % 绘制背景网格
    bgGrid = cartGrid([1, 1], [N, M*cellsize]);
    plotGrid(bgGrid, 'FaceColor', 'none');
    hold on;
    % 绘制原始裂缝区域（黄色）
    plotGrid(G, FracCell_idx, 'FaceColor', 'y');
    % 若不存在按阶段分的扩展区域，则退回到统一绘制（蓝色）
    plotGrid(G, SRV.Union, 'FaceColor', 'b', 'EdgeAlpha', 0, 'FaceAlpha', 0.5);
    % 绘制扩展区域的交集部分，固定采用品红色（半透明）
    plotGrid(G, SRV.Intersect, 'FaceColor', 'm', 'EdgeAlpha', 0, 'FaceAlpha', 0.8);
%     % 绘制井轨迹和射孔点
%     perf_idx = find(FracCell_sub(:, 1) == Ymax);
%     pefLoc = [FracCell_sub(perf_idx, 2)*cellsize(1), FracCell_sub(perf_idx, 1)*cellsize(2)];
%     wellLoc = pefLoc;
%     wellLoc(1, 1) = 1;     % 将井轨迹起点的x设为1
%     wellLoc(end, 1) = N;   % 井轨迹终点的x设为N
%     plot(wellLoc(:, 1), wellLoc(:, 2), 'b-', 'LineWidth', 4);
%     scatter(pefLoc(:, 1), pefLoc(:, 2), 50, 'o', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'r');
    
%     % 绘制中轴线
%     [x, y] = find(FracData(M/2, :) >= 1);
%     x = x * (M / 2);
%     plot(y, x, 'k-', 'LineWidth', 2);
%     scatter(y, x, 'r', 'filled');
    
    % 设置坐标范围与轴标签
    axis([0 N 0 M* cs]);
    xlabel('裂缝带宽 / m', 'FontSize', 12);
    ylabel('裂缝缝长 / m', 'FontSize', 12);
    title('有效改造体积范围', 'FontSize', 14);
  
   if CONTROL5 == 2
        % 只有 CONTROL5==2 时才绘制天然裂缝
        [r_nf,c_nf] = find(All_NF);
        plot((c_nf-1), y_max-(r_nf-1)*cs, 'k.', 'MarkerSize',3);
    end
    % 5.5 参考线处理
    y_line = y_max/2;
    perfCols_all = find(network(round(M/2),:)~=0);
    if ~isempty(perfCols_all)
        x_pts = (perfCols_all-1)*cs;
        line([x_pts(1) x_pts(end)], [y_line y_line], 'Color','r','LineWidth',1.5);
        plot(x_pts, repmat(y_line,size(x_pts)), 'ro', 'MarkerSize',6,'MarkerFaceColor','r');
    end
    rectangle('Position',[0 0 x_max y_max],...
              'EdgeColor','k','LineWidth',1.5);
    hold off;
    %% 自动保存主图为 JPG
    if evaluate_graph == 1
        currentDir = fileparts(mfilename('fullpath'));
        evalDir1 = fullfile(currentDir, outputDirName);
        if ~exist(evalDir1, 'dir')
            mkdir(evalDir1);
        end
        
        % 如果未指定 fileName，则使用默认名称
        if nargin < 12 || isempty(fileName)
            fileName = '有效改造体积.jpg';
        end
        
        outFile = fullfile(evalDir1, fileName);
        set(gcf, 'PaperPositionMode', 'auto');
        print(gcf, outFile, '-djpeg', '-r300');
    end
end