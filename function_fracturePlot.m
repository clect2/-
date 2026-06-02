function [Act_fracture] = function_fracturePlot(Act_fracture, Perforation_Data, All_NF_fracture, ...
    saveFolder, k, iterative_graph, CONTROL5, reservoir_data, X_arr_all, H_arr_all, W_arr_all, T_graph)


if nargin < 12
    T_graph = 1;
end

reservoiring_data = fieldnames(reservoir_data);

%% ---------------- 二维裂缝形态图 ----------------
[ymax, xmax] = size(Act_fracture);
dx = reservoir_data.(reservoiring_data{3});
dy = reservoir_data.(reservoiring_data{4});

baseDir = fileparts(mfilename('fullpath'));
saveDir = resolveSaveDir(baseDir, saveFolder);

%% ========================= 2维=========================
if CONTROL5==1 || CONTROL5==2
    figure('Color','w'); hold on;
    axis equal;
    axis([0 xmax*dx 0 ymax*dy]);

    % 
    if strcmp(saveFolder,'OUT_propagate')
        title('单井裂缝反演形态');
    elseif strcmp(saveFolder,'OUT_optimize')
        if iterative_graph==0
            title(sprintf('第%d步优化后的裂缝反演形态',k));
        else
            title('优化后的裂缝反演形态');
        end
    else
        title('裂缝反演形态');
    end
        set(gca, ...
        'FontSize', 16);                % 显示边框
    % 颜色
    seg_colors = {'k','m','b','g'};
    cmap2d = containers.Map('KeyType','double','ValueType','char');
    for i = 1:300
        cmap2d(i) = seg_colors{mod(i-1,numel(seg_colors))+1};
    end

    for ii = 1:ymax-1
        for jj = 1:xmax-1
            sid = Act_fracture(ii,jj);
            if sid<=0, continue; end
            c = cmap2d(sid);

            x = jj*dx;
            y = (ymax+1-ii)*dy;

            if Act_fracture(ii,jj+1)>=1
                line([x x+dx],[y y],'Color',c,'LineWidth',0.1);
            end
            if Act_fracture(ii+1,jj+1)>=1
                line([x x+dx],[y y-dy],'Color',c,'LineWidth',0.1);
            end
            if Act_fracture(ii+1,jj)>=1
                line([x x],[y y-dy],'Color',c,'LineWidth',0.1);
            end
            if ii>1 && Act_fracture(ii-1,jj+1)>=1
                line([x x+dx],[y y+dy],'Color',c,'LineWidth',0.1);
            end
        end
    end

    xlabel('裂缝带宽 / m','FontSize', 20);
    ylabel('裂缝缝长 / m','FontSize', 20);

    % 
    plotPerforations2D(Perforation_Data, xmax, ymax, dx, dy);

    % 天然裂缝
    if CONTROL5==2 && ~isempty(All_NF_fracture)
        for ii=1:ymax-1
            for jj=1:xmax-1
                if All_NF_fracture(ii,jj)==1
                    x = jj*dx;
                    y = (ymax+1-ii)*dy;
                    if All_NF_fracture(ii,jj+1)==1
                        line([x x+dx],[y y],'Color','k','LineWidth',0.1);
                    end
                    if All_NF_fracture(ii+1,jj+1)==1
                        line([x x+dx],[y y-dy],'Color','k','LineWidth',0.1);
                    end
                    if All_NF_fracture(ii+1,jj)==1
                        line([x x],[y y-dy],'Color','k','LineWidth',0.1);
                    end
                    if ii>1 && All_NF_fracture(ii-1,jj+1)==1
                        line([x x+dx],[y y+dy],'Color','k','LineWidth',0.1);
                    end
                end
            end
        end
    end

    
    plot([0 xmax*dx xmax*dx 0 0],[0 0 ymax*dy ymax*dy 0],'k-','LineWidth',0.5);

    if ~exist(saveDir,'dir'); mkdir(saveDir); end
    saveas(gcf, fullfile(saveDir,'裂缝反演形态.jpg'));
end

%% ========================= 3维  =========================
if T_graph==0 || isempty(X_arr_all) || isempty(H_arr_all) || isempty(W_arr_all)
    fprintf('警告：剖面数据为空，跳过3D绘图\n');
    return;
end

% ========= 3D =========
z_exag    = 1;
z_scale   = 8;    %Z 方向缩放系数（scale）
use_diag  = true;   %曲面网格是否用对角线三角化来拼接  加强连通
fill_gap  = true;   %是否对缝面中的f空洞/断裂"做补洞或桥接。

topFrac   = 0.25;   %上部区域占总高度的比例

alphaTop  = 0.98;   %上部/下部的透明度（alpha）
alphaBot  = 0.98;

thick_m    = 1;   %裂缝"厚度"
half_thick = thick_m/2;

cmap_dark = 0.65;   %三维裂缝色彩暗化系数

% 添加调试信息
% fprintf('剖面数据大小：X_arr_all=%dx%d cell\n', size(X_arr_all, 1), size(X_arr_all, 2));
% fprintf('H_arr_all=%dx%d cell\n', size(H_arr_all, 1), size(H_arr_all, 2));
% fprintf('W_arr_all=%dx%d cell\n', size(W_arr_all, 1), size(W_arr_all, 2));

%% ========================= 三维裂缝形态图 =========================
Act_fracture_vis = Act_fracture;

if use_diag
    for i=1:ymax-1
        for j=1:xmax-1
            s0=Act_fracture_vis(i,j);
            if s0>0 && Act_fracture_vis(i+1,j+1)==s0 && ...
                    Act_fracture_vis(i,j+1)==0 && Act_fracture_vis(i+1,j)==0
                Act_fracture_vis(i,j+1)=s0;
                Act_fracture_vis(i+1,j)=s0;
            end
        end
    end
    for i=1:ymax-1
        for j=2:xmax-1
            s0=Act_fracture_vis(i,j);
            if s0>0 && Act_fracture_vis(i+1,j-1)==s0 && ...
                    Act_fracture_vis(i,j-1)==0 && Act_fracture_vis(i+1,j)==0
                Act_fracture_vis(i,j-1)=s0;
                Act_fracture_vis(i+1,j)=s0;
            end
        end
    end
end

if fill_gap
    for i=1:ymax
        for j=2:xmax-1
            if Act_fracture_vis(i,j)==0 && Act_fracture_vis(i,j-1)>0 && ...
                    Act_fracture_vis(i,j-1)==Act_fracture_vis(i,j+1)
                Act_fracture_vis(i,j)=Act_fracture_vis(i,j-1);
            end
        end
    end
    for i=2:ymax-1
        for j=1:xmax
            if Act_fracture_vis(i,j)==0 && Act_fracture_vis(i-1,j)>0 && ...
                    Act_fracture_vis(i-1,j)==Act_fracture_vis(i+1,j)
                Act_fracture_vis(i,j)=Act_fracture_vis(i-1,j);
            end
        end
    end
end

%% ========================= 3D  Z / W =========================
[Wmin_global,Wmax_global]=getGlobalMinMaxW(W_arr_all);

Z    = zeros(size(Act_fracture_vis));
Wmat = nan(size(Act_fracture_vis));

% 记录每个段的"像素→簇ID"矩阵
seg_ids = unique(Act_fracture_vis(:));
seg_ids(seg_ids==0) = [];
clusterIdVis = cell(max(seg_ids),1);


for ss=1:numel(seg_ids)
    seg_id = seg_ids(ss);
    
    % ---------- 获取该段所有簇的射孔坐标 ----------
    [perfPoints, nC] = getPerforationPointsForSegment(Perforation_Data, seg_id, xmax, ymax, dx, dy);
    if nC <= 0
        
        continue; 
    end
     % 该段的射孔点（每簇一个）
    perfX = perfPoints(:, 1);  % 缝长方向
    perfY = perfPoints(:, 2);   %带宽方向
    
     % ---------- 该段像素 ----------
    mask = (Act_fracture_vis == seg_id);
    idx  = find(mask);
    if isempty(idx), continue; end
    
    % 物理坐标
    [rr, cc] = ind2sub(size(mask), idx);
    Xnode = (ymax + 1 - rr) * dy;  % 缝长方向
    Ynode = cc * dx;               % 带宽方向 
    
    % ---------- 像素 → 最近簇 ----------
    N = numel(idx);
    cid_vec = ones(N, 1);
    min_d2 = inf(N, 1);
    
    for c = 1:nC
        d2 = (Xnode - perfX(c)).^2 + (Ynode - perfY(c)).^2;
        take = d2 < min_d2;
        cid_vec(take) = c;
        min_d2(take) = d2(take);
    end
    
    clusterIdMat = zeros(size(mask));
    clusterIdMat(idx) = cid_vec;
    clusterIdVis{seg_id} = clusterIdMat;
    
    % ---------- 对每个簇独立计算 ----------
    for c = 1:nC
        % 获取该簇的像素
        cluster_mask = (clusterIdMat == c);
        cluster_idx = find(cluster_mask);
        if isempty(cluster_idx), continue; end
        
        % 获取该簇的剖面数据
        [xE, xW, hE, hW, wE, wW] = getProfiles(X_arr_all, H_arr_all, W_arr_all, seg_id, c);
        
        % 获取该簇的最大剖面参数
        aE = max0(xE); aW = max0(xW);
        bE = max0(hE); bW = max0(hW);
        
	% 调试信息：打印剖面参数
        %fprintf('         aE=%.2f, bE=%.2f, aW=%.2f, bW=%.2f\n', aE, bE, aW, bW);
        
        % 如果高度数据为空，使用默认值
        if bE <= 0
            bE = 1; 
            fprintf('        警告：hE为空，使用默认高度bE=1\n');
        end
        if bW <= 0
            bW = 1;
            fprintf('        警告：hE为空，使用默认高度bE=1\n');
        end
        if aE <= 0
            aE = 50;
           fprintf('        警告：hE为空，使用默认高度bE=1\n');
        end
        if aW <= 0
            aW = 50;
            fprintf('        警告：hE为空，使用默认高度bE=1\n');
        end
        

        % --- Use distance along fracture-length axis (Xp) from perforation center ---
        %     This ensures height decays from the cluster center to both sides.
        [ii_list, jj_list] = ind2sub(size(mask), cluster_idx);
        Xp_list = (ymax + 1 - ii_list) * dy;          % length-direction coordinate
        D_list  = abs(Xp_list - perfX(c));            % distance from center along length axis
        isEast_list = (Xp_list >= perfX(c));          % East/West decided by length axis

        DmaxE = max(D_list(isEast_list));
        DmaxW = max(D_list(~isEast_list));

        aE_use = aE;  aW_use = aW;
        if ~isempty(DmaxE) && isfinite(DmaxE) && DmaxE > 0
            aE_use = min(aE, DmaxE);
        end
        if ~isempty(DmaxW) && isfinite(DmaxW) && DmaxW > 0
            aW_use = min(aW, DmaxW);
        end
        aE_use = max(aE_use, 1e-6);
        aW_use = max(aW_use, 1e-6);
   
	% 计算该簇每个像素到射孔点的距离和高度
        for kk = 1:length(cluster_idx)
            [ii, jj] = ind2sub(size(mask), cluster_idx(kk));
            
            % 
            Xp = (ymax + 1 - ii) * dy;
            Yp = jj * dx;
            D = abs(Xp - perfX(c));
            isEast = (Xp >= perfX(c));
            
            if isEast
                Z(ii, jj) = ellipseZ(D, aE_use, bE);
                Wmat(ii, jj) = sampleProfileClamp(D, xE, wE);
            else
                Z(ii, jj) = ellipseZ(D, aW_use, bW);
                Wmat(ii, jj) = sampleProfileClamp(D, xW, wW);
            end
            

            if ~isfinite(Wmat(ii, jj))
                Wmat(ii, jj) = Wmin_global;
            end
        end
    end
end


%% ========================= 3D绘图=========================
figure('Color','w'); hold on;
set(gcf,'Renderer','opengl');

cmap=parula(256);
cmap=max(min(cmap*cmap_dark,1),0);
colormap(cmap);

% 确保色标范围合理
if Wmax_global > Wmin_global
    caxis([Wmin_global Wmax_global]);
else
    caxis([0 1]);
end

% cb = colorbar;
% cb.Label.String = ' W (m)';
% 
% seg_colors={'k','m','b','g'};

%%修改图例
% --- 修改：图例 (Colorbar) 设置 ---
cb = colorbar;
cb.Label.String = '裂缝开度 / m';
cb.Label.FontSize = 18;       % 放大图例标题字体
cb.Label.FontWeight = 'bold'; % 图例标题加粗
cb.FontSize = 15;             % 放大图例刻度数字
% 调整图例宽度
cb_pos = cb.Position;
cb_pos(3) = 0.02;             % 将宽度设置为0.05 (默认通常约为0.02)，即变宽
cb.Position = cb_pos;

seg_colors={'k','m','b','g'};

% 如果没有有效的高度，添加警告
if max(Z(:)) <= 0
    text(xmax*dx/2, xmax*dx/2, 50, '警告：没有有效的高度数据', ...
        'HorizontalAlignment', 'center', 'FontSize', 14, 'Color', 'red');
end



for ii=1:ymax-1
    for jj=1:xmax-1
        sid = Act_fracture_vis(ii,jj);
        if sid<=0, continue; end
        
        % 跳过没有对应簇编号的网格
        if sid>numel(clusterIdVis) || isempty(clusterIdVis{sid})
            continue;
        end
        cid1 = clusterIdVis{sid}(ii,jj);
        if cid1<=0, continue; end
        
        base_rgb = colorChar2RGB(seg_colors{mod(sid-1,4)+1});
        
       Y1 = (ymax+1-ii)*dy;  % Y轴现在由行(ii)控制 -> Width
        X1 = jj*dx;           % X轴现在由列(jj)控制 -> Length
        Z1 = z_exag * Z(ii,jj);
        W1 = Wmat(ii,jj);
        if ~isfinite(W1), W1 = Wmin_global; end
        
        % 如果高度接近0，跳过绘制
        if Z1 < 0.1, continue; end
        
        % 右邻：同段 同簇 才连
       if jj<xmax && Act_fracture_vis(ii,jj+1)==sid && clusterIdVis{sid}(ii,jj+1)==cid1
            Z2 = z_exag * Z(ii,jj+1);
            if Z2 > 0.1 
                W2 = Wmat(ii,jj+1); if ~isfinite(W2), W2=Wmin_global; end
                % Draw: X1->(jj+1)*dx, Y1->Y1 (X变, Y不变)
                drawCurtainW_thick_scheme2(X1,Y1,Z1,W1, (jj+1)*dx,Y1,Z2,W2, base_rgb,half_thick,topFrac,alphaTop,alphaBot);
            end
        end
        
        % --- 【关键修改点 3】下邻 (ii+1) 的连线逻辑 ---
        % ii 变化 -> Y 变化 (Width变化), X 不变
        if ii<ymax && Act_fracture_vis(ii+1,jj)==sid && clusterIdVis{sid}(ii+1,jj)==cid1
            Z2 = z_exag * Z(ii+1,jj);
            if Z2 > 0.1 
                W2 = Wmat(ii+1,jj); if ~isfinite(W2), W2=Wmin_global; end
                % Draw: X1->X1, Y1->(ymax-ii)*dy (X不变, Y变)
                drawCurtainW_thick_scheme2(X1,Y1,Z1,W1, X1,(ymax-ii)*dy,Z2,W2, base_rgb,half_thick,topFrac,alphaTop,alphaBot);
            end
        end
        
        % --- 【关键修改点 4】对角 (ii+1, jj+1) 的连线逻辑 ---
        if use_diag && ii<ymax && jj<xmax && Act_fracture_vis(ii+1,jj+1)==sid && clusterIdVis{sid}(ii+1,jj+1)==cid1
            Z2 = z_exag * Z(ii+1,jj+1);
            if Z2 > 0.1 
                W2 = Wmat(ii+1,jj+1); if ~isfinite(W2), W2=Wmin_global; end
                % Draw: X变, Y变
                drawCurtainW_thick_scheme2(X1,Y1,Z1,W1, (jj+1)*dx,(ymax-ii)*dy,Z2,W2, base_rgb,half_thick,topFrac,alphaTop,alphaBot);
            end
        end
        
        % 对角2 (ii-1, jj+1)
        if use_diag && ii>1 && jj<xmax && Act_fracture_vis(ii-1,jj+1)==sid && clusterIdVis{sid}(ii-1,jj+1)==cid1
            Z2 = z_exag * Z(ii-1,jj+1);
            if Z2 > 0.1 
                W2 = Wmat(ii-1,jj+1); if ~isfinite(W2), W2=Wmin_global; end
                drawCurtainW_thick_scheme2(X1,Y1,Z1,W1, (jj+1)*dx,(ymax+2-ii)*dy,Z2,W2, base_rgb,half_thick,topFrac,alphaTop,alphaBot);
            end
        end
    end
end

xlabel('裂缝缝长 / m','FontSize', 20);
ylabel('裂缝带宽 / m','FontSize', 20);
zlabel('裂缝高度 / m','FontSize', 20);

% set(gca, ...
%     'FontSize', 15, ...          % 刻度数字大小
%     'FontName', 'Microsoft YaHei', ...     % 字体
%     'LineWidth', 1.5);           % 坐标轴线宽
% 
% % 单独调整X轴
% ax = gca;
% ax.XAxis.FontSize = 10;
% ax.YAxis.FontSize = 10;
% ax.ZAxis.FontSize = 10;
% 
% % 调整网格线
% grid on;
% grid minor; % 添加次要网格线
% set(gca, 'GridLineStyle', ':', 'GridAlpha', 0.3);

% --- 定义中文字体===================================================================== ---
% Windows系统通常使用 'SimHei' (黑体) 或 'Microsoft YaHei'
% Mac系统请改为 'Songti SC'
%                         cnFont = 'SimHei';
%                         cmap=parula(256);
%                         cmap=max(min(cmap*cmap_dark,1),0);
%                         colormap(cmap);
%                         
%                         % --- 修改：坐标轴标签放大 ---
%                         xlabel('裂缝缝长 (m)', 'FontSize', 18, 'FontWeight', 'bold');
%                         ylabel('裂缝带宽 (m)', 'FontSize', 18, 'FontWeight', 'bold');
%                         zlabel('裂缝高度 (m)', 'FontSize', 18, 'FontWeight', 'bold');
%                         
%                         % --- 修改：坐标轴刻度数字放大及网格设置 ---
%                         set(gca, ...
%                             'FontSize', 16, ...          
%                             'FontName', cnFont, ...      % <--- 关键修改：将 Microsoft YaHei 改为 SimHei
%                             'LineWidth', 2.0, ...        
%                             'Box', 'on');
grid on;       % 打开网格
grid minor;    % 打开次网格（如果觉得太乱可以注释掉这一行）
set(gca, 'GridLineStyle', '-', 'GridAlpha', 0.4); % 使用实线网格，增加透明度使其可见但不过分抢眼
xlim([0 xmax*dx]);
ylim([0 ymax*dy]);


if strcmp(saveFolder, 'OUT_propagate')
    myTitle = '单井三维裂缝形态';
elseif strcmp(saveFolder, 'OUT_optimize')
    if iterative_graph == 0
        myTitle = sprintf('第%d步优化后的三维裂缝形态', k);
    else
        myTitle = '优化后的三维裂缝形态';
    end
else
    myTitle = '三维裂缝形态';
end
title(myTitle);

grid on;
view(-150, 30);
 set(gca, 'YDir', 'reverse');  % 针对带宽轴 (800的那一边)
 set(gca, 'XDir', 'reverse');  % 针对缝长轴 (如果需要)
% 1. 创建正面光并调暗
h_front = camlight('headlight'); 
set(h_front, 'Color', [0.4 0.4 0.4]); % 将亮度降为 40%

% 2. 创建一个强侧光
camlight('right');
material shiny;        % 增加高光，突出表面细微的褶皱

% 纵横比
x_range = xmax*dy;
y_range = ymax*dx;
z_range = max(Z(:))*z_exag; 
if z_range<=0, z_range=50; end % 如果没有高度，设置一个默认值

aspect_ratio = [x_range, y_range, z_range];
aspect_ratio = aspect_ratio / max(aspect_ratio);
pbaspect([aspect_ratio(1), aspect_ratio(2), z_scale*aspect_ratio(3)]);

% 设置Z轴范围
zlim([-z_range*1.2 z_range*1.2]);

% if ~exist(saveDir,'dir'); mkdir(saveDir); end
% saveas(gcf,fullfile(saveDir,'单井三维裂缝形态.jpg'));
% 
% end 
if ~exist(saveDir,'dir'); mkdir(saveDir); end

% 保存主三维视角图
fig_main3d = gcf;
ax_main3d  = gca;
saveas(fig_main3d, fullfile(saveDir,'单井三维裂缝形态.jpg'));
% ===== 主函数结束 =====


%% ========================= 子函数 =========================
function saveDir=resolveSaveDir(baseDir,saveFolder)
if isempty(saveFolder)
    saveDir=baseDir;
elseif strcmp(saveFolder,'OUT_propagate')||strcmp(saveFolder,'OUT_optimize')
    saveDir=fullfile(baseDir,saveFolder);
else
    saveDir=saveFolder;
end
end

% --------- 2D射孔绘制---------
function plotPerforations2D(Perforation_Data, xmax, ymax, dx, dy)
if isempty(Perforation_Data), return; end

x = Perforation_Data(:,3:2:end);
y = Perforation_Data(:,4:2:end);
xx = reshape(x',1,[]);
yy = reshape(y',1,[]);
X = xx(~isnan(xx));
Y = yy(~isnan(yy));

nPoint = sum(Perforation_Data(:,2));
if nPoint <= 0, return; end

points = zeros(nPoint,2);
xmax_ex = 100;

for ii = 1:nPoint
    XX = ymax*dy/2 + Y(ii);            
    YY = xmax_ex/2 + X(1) - X(ii);     
    points(ii,:) = [XX, YY];
end

marker_size = 3;
for jj = 1:size(points,1)
    plot(points(jj,2), points(jj,1), 'ro', 'MarkerFaceColor','r', 'MarkerSize', marker_size);
end

% 多个射孔点之间用线连接，便于检查同段簇位置
if size(points,1) >= 2
    plot(points(:, 2), points(:, 1), 'r-', 'LineWidth', 1.5);
end
end

% --------- 3D用：获取某段所有簇的射孔点坐标 ---------
function [perfPoints, nC] = getPerforationPointsForSegment(P, seg_id, xmax, ymax, dx, dy)
% 获取某段所有簇的射孔点坐标
% 输入：
%   P - Perforation_Data矩阵
%   seg_id - 段ID
%   xmax, ymax - 网格尺寸
%   dx, dy - 网格步长
% 输出：
%   perfPoints - [nC x 2]矩阵，每行是(perfX, perfY)
%   nC - 簇数

perfPoints = [];
nC = 0;

if isempty(P), return; end

% 查找该段
r = find(P(:, 1) == seg_id, 1);
if isempty(r), return; end

nC = P(r, 2);
if nC <= 0, return; end

% 提取X和Y坐标
x_vals = [];
y_vals = [];

for c = 1:nC
    colX = 2 + 2*c - 1;  
    colY = 2 + 2*c;      
    
    if colX <= size(P, 2)
        x_val = P(r, colX);
        if ~isnan(x_val)
            x_vals = [x_vals; x_val];
            
            % 读取对应的 Y 坐标；若缺失则置为 0
            if colY <= size(P, 2)
                y_val = P(r, colY);
                if isnan(y_val)
                    y_val = 0;  
                end
            else
                y_val = 0;
            end
            y_vals = [y_vals; y_val];
        end
    end
end

% 更新实际簇数
nC = length(x_vals);
if nC <= 0, return; end

 %坐标转换 - 与2D保持一致
xmax_ex = 100;
Xref = x_vals(1);  % 第一簇的X作为参考

perfPoints = zeros(nC, 2);
for c = 1:nC
    % 缝长方向：ymax*dy/2 + Y
    perfPoints(c, 1) = ymax * dy / 2 + y_vals(c);
    
    % 带宽方向：xmax_ex/2 + Xref - X
    perfPoints(c, 2) = xmax_ex / 2 + Xref - x_vals(c);
end
end

function [xE,xW,hE,hW,wE,wW]=getProfiles(X,H,W,s,c)
xE=[];xW=[];hE=[];hW=[];wE=[];wW=[];
try
    if size(X,1)>=s && size(X,2)>=c && ~isempty(X{s,c}) && iscell(X{s,c}) && numel(X{s,c})>=2
        xE = X{s,c}{1}; xW = X{s,c}{2};
    end
    if size(H,1)>=s && size(H,2)>=c && ~isempty(H{s,c}) && iscell(H{s,c}) && numel(H{s,c})>=2
        hE = H{s,c}{1}; hW = H{s,c}{2};
    end
    if size(W,1)>=s && size(W,2)>=c && ~isempty(W{s,c}) && iscell(W{s,c}) && numel(W{s,c})>=2
        wE = W{s,c}{1}; wW = W{s,c}{2};
    end
catch
    % 忽略错误
end
end

function v=max0(x)
v=0;
if isempty(x), return; end
x=x(:); x=x(isfinite(x));
if isempty(x), return; end
v=max(x);
end

function z=ellipseZ(D,a,b)
if a<=0||b<=0||~isfinite(D)
    z=0; return;
end
r=min(max(D/a,0),1);
z=b*sqrt(max(0,1-r^2));
end

function [Wmin,Wmax]=getGlobalMinMaxW(W)
v=[];
for i=1:numel(W)
    wi = W{i};
    if isempty(wi), continue; end
    if iscell(wi)
        for j=1:numel(wi)
            wj = wi{j};
            if isnumeric(wj) && ~isempty(wj)
                v=[v; wj(:)];
            end
        end
    elseif isnumeric(wi)
        v=[v; wi(:)];
    end
end
v=v(isfinite(v));
if isempty(v)
    Wmin=0; Wmax=1;
else
    Wmin=min(v); Wmax=max(v);
    if Wmax <= Wmin + 1e-15
        Wmax = Wmin + 1;
    end
end
end

%
function w=sampleProfileClamp(D,x,wv)
w=NaN;
if ~isfinite(D) || isempty(x) || isempty(wv), return; end
x=x(:); wv=wv(:);
ok=isfinite(x)&isfinite(wv);
x=x(ok); wv=wv(ok);
if isempty(x), return; end
[x,idx]=sort(x); wv=wv(idx);

if D<=x(1)
    w=wv(1);
elseif D>=x(end)
    w=wv(end);
else
    w=interp1(x,wv,D,'linear');
end
end

function rgb=colorChar2RGB(c)
switch c
    case 'k', rgb=[0 0 0];
    case 'm', rgb=[1 0 1];
    case 'b', rgb=[0 0 1];
    case 'g', rgb=[0 1 0];
    otherwise, rgb=[0 0 0];
end
end

function drawCurtainW_thick_scheme2(x1,y1,z1,w1, x2,y2,z2,w2, base_rgb, half_thick, topFrac, alphaTop, alphaBot)
    if ~all(isfinite([x1 y1 z1 w1 x2 y2 z2 w2])), return; end
    if z1<1e-6 && z2<1e-6, return; end

    % --- 1. 对称高度计算 ---
    z1_top = z1/2;  z1_bot = -z1/2;
    z2_top = z2/2;  z2_bot = -z2/2;

    % --- 2. 法向偏移顶点 ---
    dxl = x2-x1; dyl = y2-y1; L = hypot(dxl,dyl);
    if L < 1e-12, return; end
    nx = -dyl/L; ny = dxl/L;

    p1a = [x1+nx*half_thick, y1+ny*half_thick];
    p2a = [x2+nx*half_thick, y2+ny*half_thick];
    p1b = [x1-nx*half_thick, y1-ny*half_thick];
    p2b = [x2-nx*half_thick, y2-ny*half_thick];

    % 开度颜色
    C = [w1; w2; w2; w1];

    % --- 3. 绘制六面体表面 ---
    
    % A. 侧面 A (正向偏移)
    patch('Vertices',[p1a z1_bot; p2a z2_bot; p2a z2_top; p1a z1_top], ...
          'Faces',[1 2 3 4], 'FaceVertexCData', C, 'FaceColor','interp', ...
          'EdgeColor','none', 'FaceAlpha', alphaBot);

    % B. 侧面 B (负向偏移)
    patch('Vertices',[p1b z1_bot; p2b z2_bot; p2b z2_top; p1b z1_top], ...
          'Faces',[1 2 3 4], 'FaceVertexCData', C, 'FaceColor','interp', ...
          'EdgeColor','none', 'FaceAlpha', alphaBot);

    % C. 顶面封口 (这是你现在的缺口所在)
    % 注意顶点顺序：p1a -> p2a -> p2b -> p1b 形成一个环
    patch('Vertices',[p1a z1_top; p2a z2_top; p2b z2_top; p1b z1_top], ...
          'Faces',[1 2 3 4], 'FaceColor', base_rgb, ...
          'EdgeColor','none', 'FaceAlpha', alphaTop);

    % D. 底面封口
    patch('Vertices',[p1a z1_bot; p2a z2_bot; p2b z2_bot; p1b z1_bot], ...
          'Faces',[1 2 3 4], 'FaceColor', base_rgb, ...
          'EdgeColor','none', 'FaceAlpha', alphaTop);
     % --- 强化边缘：这是让“片状”明显的关键 ---

    % 使用比背景稍深或特定的段颜色勾勒上下椭圆轮廓

    line([x1, x2], [y1, y2], [z1_top, z2_top], 'Color', base_rgb, 'LineWidth', 1.5);

    line([x1, x2], [y1, y2], [z1_bot, z2_bot], 'Color', base_rgb, 'LineWidth', 1.5);
end
end
