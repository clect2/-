function function_segment3DPlot(Act_fracture, Perforation_Data, All_NF_fracture, ...
    reservoir_data, X_arr_all, H_arr_all, W_arr_all, saveFolder)
% =========================================================================
% 功能：
%   针对每一段裂缝，单独输出三维裂缝形态图。
%
% 重要说明：
%   1. 本函数不再调用 function_fracturePlot；
%   2. 本函数不再合并 all_act_fracture 里的 cell；
%   3. 如果 Act_fracture 是 cell，则每个 cell 单独作为一段处理；
%   4. 允许每段裂缝矩阵尺寸不一致；
%   5. 输出图片：
%      第1段三维裂缝形态.jpg
%      第2段三维裂缝形态.jpg
%      ...
% =========================================================================

if nargin < 8 || isempty(saveFolder)
    saveFolder = 'OUT_propagate';
end

if isempty(Act_fracture) || isempty(X_arr_all) || isempty(H_arr_all) || isempty(W_arr_all)
    fprintf('警告：输入数据为空，跳过单段三维裂缝绘图。\n');
    return;
end

% reservoir_data 中取 dx、dy
reservoiring_data = fieldnames(reservoir_data);
dx = reservoir_data.(reservoiring_data{3});
dy = reservoir_data.(reservoiring_data{4});

% 保存路径
baseDir = fileparts(mfilename('fullpath'));
saveDir = resolveSaveDir(baseDir, saveFolder);
if ~exist(saveDir, 'dir')
    mkdir(saveDir);
end

% ========================= 关键：不合并 cell，逐段处理 =========================
if iscell(Act_fracture)
    Act_fracture_cell = Act_fracture;
    stage_ids = 1:numel(Act_fracture_cell);
else
    % 如果输入本身是整井矩阵，则按其中的段号拆分
    temp_seg_ids = unique(Act_fracture(:));
    temp_seg_ids(temp_seg_ids <= 0) = [];

    Act_fracture_cell = cell(numel(temp_seg_ids), 1);
    stage_ids = zeros(numel(temp_seg_ids), 1);

    for kk = 1:numel(temp_seg_ids)
        sid = temp_seg_ids(kk);
        temp = zeros(size(Act_fracture));
        temp(Act_fracture == sid) = sid;

        Act_fracture_cell{kk} = temp;
        stage_ids(kk) = sid;
    end
end

if isempty(Act_fracture_cell)
    fprintf('警告：没有有效裂缝段，跳过单段三维裂缝绘图。\n');
    return;
end

% ========================= 绘图参数 =========================
z_exag    = 1;
z_scale   = 12;
use_diag  = true;
fill_gap  = true;

topFrac   = 0.25;
alphaTop  = 0.98;
alphaBot  = 0.98;

thick_m    = 1;
half_thick = thick_m / 2;

cmap_dark = 0.65;

% 全局开度范围，保证所有单段图色标一致
[Wmin_global, Wmax_global] = getGlobalMinMaxW(W_arr_all);

seg_colors = {'k','m','b','g'};

fprintf('开始绘制单段三维裂缝图，共 %d 段。\n', numel(Act_fracture_cell));

% =========================================================================
% 主循环：每一个 cell 单独作为一段处理
% =========================================================================
for ss = 1:numel(Act_fracture_cell)

    seg_id = stage_ids(ss);
    Act_fracture_i = Act_fracture_cell{ss};

    if isempty(Act_fracture_i) || ~isnumeric(Act_fracture_i)
        fprintf('第%d段裂缝矩阵为空或不是数值矩阵，跳过。\n', seg_id);
        continue;
    end

    [ymax, xmax] = size(Act_fracture_i);

    % 当前段裂缝矩阵
    % 不管原矩阵里是 1、簇编号，还是其他正值，这里统一改成当前段号 seg_id
    Act_fracture_vis = zeros(size(Act_fracture_i));
    Act_fracture_vis(Act_fracture_i > 0) = seg_id;

    if ~any(Act_fracture_vis(:) > 0)
        fprintf('第%d段裂缝矩阵无有效裂缝像素，跳过。\n', seg_id);
        continue;
    end

    %% ========================= 对角连接增强 =========================
    if use_diag
        for i = 1:ymax-1
            for j = 1:xmax-1
                s0 = Act_fracture_vis(i,j);
                if s0 > 0 && Act_fracture_vis(i+1,j+1) == s0 && ...
                        Act_fracture_vis(i,j+1) == 0 && Act_fracture_vis(i+1,j) == 0
                    Act_fracture_vis(i,j+1) = s0;
                    Act_fracture_vis(i+1,j) = s0;
                end
            end
        end

        for i = 1:ymax-1
            for j = 2:xmax-1
                s0 = Act_fracture_vis(i,j);
                if s0 > 0 && Act_fracture_vis(i+1,j-1) == s0 && ...
                        Act_fracture_vis(i,j-1) == 0 && Act_fracture_vis(i+1,j) == 0
                    Act_fracture_vis(i,j-1) = s0;
                    Act_fracture_vis(i+1,j) = s0;
                end
            end
        end
    end

    %% ========================= 补洞增强 =========================
    if fill_gap
        for i = 1:ymax
            for j = 2:xmax-1
                if Act_fracture_vis(i,j) == 0 && Act_fracture_vis(i,j-1) > 0 && ...
                        Act_fracture_vis(i,j-1) == Act_fracture_vis(i,j+1)
                    Act_fracture_vis(i,j) = Act_fracture_vis(i,j-1);
                end
            end
        end

        for i = 2:ymax-1
            for j = 1:xmax
                if Act_fracture_vis(i,j) == 0 && Act_fracture_vis(i-1,j) > 0 && ...
                        Act_fracture_vis(i-1,j) == Act_fracture_vis(i+1,j)
                    Act_fracture_vis(i,j) = Act_fracture_vis(i-1,j);
                end
            end
        end
    end

    %% ========================= 当前段 Z / W / clusterId 计算 =========================
    Z    = zeros(size(Act_fracture_vis));
    Wmat = nan(size(Act_fracture_vis));

    clusterIdMat = zeros(size(Act_fracture_vis));

    % 获取该段所有簇的射孔点
    [perfPoints, nC] = getPerforationPointsForSegment(Perforation_Data, seg_id, xmax, ymax, dx, dy);

    if nC <= 0
        fprintf('第%d段没有找到射孔数据，跳过。\n', seg_id);
        continue;
    end

    perfX = perfPoints(:,1);
    perfY = perfPoints(:,2);

    mask = (Act_fracture_vis == seg_id);
    idx  = find(mask);

    if isempty(idx)
        fprintf('第%d段无有效裂缝像素，跳过。\n', seg_id);
        continue;
    end

    [rr, cc] = ind2sub(size(mask), idx);
    Xnode = (ymax + 1 - rr) * dy;
    Ynode = cc * dx;

    % 像素归属到最近簇
    N = numel(idx);
    cid_vec = ones(N,1);
    min_d2  = inf(N,1);

    for c = 1:nC
        d2 = (Xnode - perfX(c)).^2 + (Ynode - perfY(c)).^2;
        take = d2 < min_d2;
        cid_vec(take) = c;
        min_d2(take)  = d2(take);
    end

    clusterIdMat(idx) = cid_vec;

    % 对每个簇计算高度和开度
    for c = 1:nC

        cluster_mask = (clusterIdMat == c);
        cluster_idx  = find(cluster_mask);

        if isempty(cluster_idx)
            continue;
        end

        [xE, xW, hE, hW, wE, wW] = getProfiles(X_arr_all, H_arr_all, W_arr_all, seg_id, c);

        aE = max0(xE);
        aW = max0(xW);
        bE = max0(hE);
        bW = max0(hW);

        if bE <= 0, bE = 1;  end
        if bW <= 0, bW = 1;  end
        if aE <= 0, aE = 50; end
        if aW <= 0, aW = 50; end

        [ii_list, ~] = ind2sub(size(mask), cluster_idx);
        Xp_list = (ymax + 1 - ii_list) * dy;
        D_list  = abs(Xp_list - perfX(c));
        isEast_list = (Xp_list >= perfX(c));

        DmaxE = max(D_list(isEast_list));
        DmaxW = max(D_list(~isEast_list));

        aE_use = aE;
        aW_use = aW;

        if ~isempty(DmaxE) && isfinite(DmaxE) && DmaxE > 0
            aE_use = min(aE, DmaxE);
        end

        if ~isempty(DmaxW) && isfinite(DmaxW) && DmaxW > 0
            aW_use = min(aW, DmaxW);
        end

        aE_use = max(aE_use, 1e-6);
        aW_use = max(aW_use, 1e-6);

        for kk = 1:length(cluster_idx)

            [ii, jj] = ind2sub(size(mask), cluster_idx(kk));

            Xp = (ymax + 1 - ii) * dy;
            D  = abs(Xp - perfX(c));
            isEast = (Xp >= perfX(c));

            if isEast
                Z(ii,jj)    = ellipseZ(D, aE_use, bE);
                Wmat(ii,jj) = sampleProfileClamp(D, xE, wE);
            else
                Z(ii,jj)    = ellipseZ(D, aW_use, bW);
                Wmat(ii,jj) = sampleProfileClamp(D, xW, wW);
            end

            if ~isfinite(Wmat(ii,jj))
                Wmat(ii,jj) = Wmin_global;
            end
        end
    end

    %% ========================= 判断该段是否有有效高度 =========================
    mask_seg = (Act_fracture_vis == seg_id) & (Z > 0.1);

    if ~any(mask_seg(:))
        fprintf('第%d段无有效高度数据，跳过。\n', seg_id);
        continue;
    end

    %% ========================= 绘制当前段三维图 =========================
    figure('Color','w', ...
        'Name', sprintf('第%d段三维裂缝形态', seg_id), ...
        'NumberTitle', 'off');
    hold on;
    set(gcf, 'Renderer', 'opengl');

    cmap = parula(256);
    cmap = max(min(cmap * cmap_dark, 1), 0);
    colormap(cmap);

    if Wmax_global > Wmin_global
        caxis([Wmin_global Wmax_global]);
    else
        caxis([0 1]);
    end

    cb = colorbar;
    cb.Label.String = '裂缝开度 / m';
    cb.Label.FontSize = 18;
    cb.Label.FontWeight = 'bold';
    cb.FontSize = 15;

    cb_pos = cb.Position;
    cb_pos(3) = 0.02;
    cb.Position = cb_pos;

    base_rgb = colorChar2RGB(seg_colors{mod(seg_id-1, numel(seg_colors)) + 1});

    for ii = 1:ymax-1
        for jj = 1:xmax-1

            sid = Act_fracture_vis(ii,jj);

            if sid ~= seg_id
                continue;
            end

            cid1 = clusterIdMat(ii,jj);

            if cid1 <= 0
                continue;
            end

            Y1 = (ymax + 1 - ii) * dy;
            X1 = jj * dx;
            Z1 = z_exag * Z(ii,jj);
            W1 = Wmat(ii,jj);

            if ~isfinite(W1)
                W1 = Wmin_global;
            end

            if Z1 < 0.1
                continue;
            end

            % ---------- 右邻 ----------
            if jj < xmax && ...
                    Act_fracture_vis(ii,jj+1) == seg_id && ...
                    clusterIdMat(ii,jj+1) == cid1

                Z2 = z_exag * Z(ii,jj+1);

                if Z2 > 0.1
                    W2 = Wmat(ii,jj+1);
                    if ~isfinite(W2), W2 = Wmin_global; end

                    drawCurtainW_thick_scheme2( ...
                        X1, Y1, Z1, W1, ...
                        (jj+1)*dx, Y1, Z2, W2, ...
                        base_rgb, half_thick, topFrac, alphaTop, alphaBot);
                end
            end

            % ---------- 下邻 ----------
            if ii < ymax && ...
                    Act_fracture_vis(ii+1,jj) == seg_id && ...
                    clusterIdMat(ii+1,jj) == cid1

                Z2 = z_exag * Z(ii+1,jj);

                if Z2 > 0.1
                    W2 = Wmat(ii+1,jj);
                    if ~isfinite(W2), W2 = Wmin_global; end

                    drawCurtainW_thick_scheme2( ...
                        X1, Y1, Z1, W1, ...
                        X1, (ymax-ii)*dy, Z2, W2, ...
                        base_rgb, half_thick, topFrac, alphaTop, alphaBot);
                end
            end

            % ---------- 对角邻接 1 ----------
            if use_diag && ii < ymax && jj < xmax && ...
                    Act_fracture_vis(ii+1,jj+1) == seg_id && ...
                    clusterIdMat(ii+1,jj+1) == cid1

                Z2 = z_exag * Z(ii+1,jj+1);

                if Z2 > 0.1
                    W2 = Wmat(ii+1,jj+1);
                    if ~isfinite(W2), W2 = Wmin_global; end

                    drawCurtainW_thick_scheme2( ...
                        X1, Y1, Z1, W1, ...
                        (jj+1)*dx, (ymax-ii)*dy, Z2, W2, ...
                        base_rgb, half_thick, topFrac, alphaTop, alphaBot);
                end
            end

            % ---------- 对角邻接 2 ----------
            if use_diag && ii > 1 && jj < xmax && ...
                    Act_fracture_vis(ii-1,jj+1) == seg_id && ...
                    clusterIdMat(ii-1,jj+1) == cid1

                Z2 = z_exag * Z(ii-1,jj+1);

                if Z2 > 0.1
                    W2 = Wmat(ii-1,jj+1);
                    if ~isfinite(W2), W2 = Wmin_global; end

                    drawCurtainW_thick_scheme2( ...
                        X1, Y1, Z1, W1, ...
                        (jj+1)*dx, (ymax+2-ii)*dy, Z2, W2, ...
                        base_rgb, half_thick, topFrac, alphaTop, alphaBot);
                end
            end
        end
    end

    %% ========================= 坐标轴与样式 =========================
    xlabel('裂缝缝长 / m', 'FontSize', 20);
    ylabel('裂缝带宽 / m', 'FontSize', 20);
    zlabel('裂缝高度 / m', 'FontSize', 20);

    title(sprintf('第%d段三维裂缝形态', seg_id), ...
        'FontSize', 14, ...
        'FontWeight', 'bold');

    grid on;
    grid minor;
    box on;

    set(gca, ...
        'FontSize', 15, ...
        'GridLineStyle', '-', ...
        'GridAlpha', 0.4);

    % 和整井图保持一致的视角
    view(-150, 30);

    set(gca, 'YDir', 'reverse');
    set(gca, 'XDir', 'reverse');

    h_front = camlight('headlight');
    set(h_front, 'Color', [0.4 0.4 0.4]);
    camlight('right');
    material shiny;

    %% ========================= 自动聚焦当前段 =========================
    [rr_seg, cc_seg] = find(mask_seg);

    x_seg = cc_seg * dx;
    y_seg = (ymax + 1 - rr_seg) * dy;

    margin_x = 30;
    margin_y = 30;

    xlim([max(0, min(x_seg)-margin_x), min(xmax*dx, max(x_seg)+margin_x)]);
    ylim([max(0, min(y_seg)-margin_y), min(ymax*dy, max(y_seg)+margin_y)]);

    z_range = max(Z(mask_seg)) * z_exag;

    if z_range <= 0
        z_range = 50;
    end

    zlim([-z_range*1.2, z_range*1.2]);

    x_range = max(x_seg) - min(x_seg);
    y_range = max(y_seg) - min(y_seg);

    if x_range <= 0
        x_range = xmax * dx;
    end

    if y_range <= 0
        y_range = ymax * dy;
    end

    aspect_ratio = [x_range, y_range, z_range];
    aspect_ratio = aspect_ratio / max(aspect_ratio);

    pbaspect([aspect_ratio(1), aspect_ratio(2), z_scale*aspect_ratio(3)]);

    %% ========================= 保存当前段图 =========================
    saveName = sprintf('第%d段三维裂缝形态.jpg', seg_id);
    saveas(gcf, fullfile(saveDir, saveName));

    fprintf('第%d段三维裂缝形态图已保存：%s\n', seg_id, saveName);
end

fprintf('单段三维裂缝图绘制完成。\n');

end


%% =========================================================================
% 子函数：保存路径
% =========================================================================
function saveDir = resolveSaveDir(baseDir, saveFolder)

if isempty(saveFolder)
    saveDir = baseDir;
elseif strcmp(saveFolder,'OUT_propagate') || strcmp(saveFolder,'OUT_optimize')
    saveDir = fullfile(baseDir, saveFolder);
else
    saveDir = saveFolder;
end

end


%% =========================================================================
% 子函数：获取某段所有簇的射孔点坐标
% =========================================================================
function [perfPoints, nC] = getPerforationPointsForSegment(P, seg_id, xmax, ymax, dx, dy)

perfPoints = [];
nC = 0;

if isempty(P)
    return;
end

r = find(P(:,1) == seg_id, 1);

if isempty(r)
    return;
end

nC = P(r,2);

if nC <= 0
    return;
end

x_vals = [];
y_vals = [];

for c = 1:nC

    colX = 2 + 2*c - 1;
    colY = 2 + 2*c;

    if colX <= size(P,2)

        x_val = P(r,colX);

        if ~isnan(x_val)

            x_vals = [x_vals; x_val]; %#ok<AGROW>

            if colY <= size(P,2)
                y_val = P(r,colY);

                if isnan(y_val)
                    y_val = 0;
                end
            else
                y_val = 0;
            end

            y_vals = [y_vals; y_val]; %#ok<AGROW>
        end
    end
end

nC = length(x_vals);

if nC <= 0
    return;
end

xmax_ex = 100;
Xref = x_vals(1);

perfPoints = zeros(nC,2);

for c = 1:nC
    perfPoints(c,1) = ymax * dy / 2 + y_vals(c);
    perfPoints(c,2) = xmax_ex / 2 + Xref - x_vals(c);
end

end


%% =========================================================================
% 子函数：获取剖面数据
% =========================================================================
function [xE,xW,hE,hW,wE,wW] = getProfiles(X,H,W,s,c)

xE=[]; xW=[]; hE=[]; hW=[]; wE=[]; wW=[];

try
    if size(X,1) >= s && size(X,2) >= c && ~isempty(X{s,c}) && iscell(X{s,c}) && numel(X{s,c}) >= 2
        xE = X{s,c}{1};
        xW = X{s,c}{2};
    end

    if size(H,1) >= s && size(H,2) >= c && ~isempty(H{s,c}) && iscell(H{s,c}) && numel(H{s,c}) >= 2
        hE = H{s,c}{1};
        hW = H{s,c}{2};
    end

    if size(W,1) >= s && size(W,2) >= c && ~isempty(W{s,c}) && iscell(W{s,c}) && numel(W{s,c}) >= 2
        wE = W{s,c}{1};
        wW = W{s,c}{2};
    end
catch
end

end


%% =========================================================================
% 子函数：安全最大值
% =========================================================================
function v = max0(x)

v = 0;

if isempty(x)
    return;
end

x = x(:);
x = x(isfinite(x));

if isempty(x)
    return;
end

v = max(x);

end


%% =========================================================================
% 子函数：椭圆高度
% =========================================================================
function z = ellipseZ(D,a,b)

if a <= 0 || b <= 0 || ~isfinite(D)
    z = 0;
    return;
end

r = min(max(D/a,0),1);
z = b * sqrt(max(0,1-r^2));

end


%% =========================================================================
% 子函数：全局开度范围
% =========================================================================
function [Wmin,Wmax] = getGlobalMinMaxW(W)

v = [];

for i = 1:numel(W)

    wi = W{i};

    if isempty(wi)
        continue;
    end

    if iscell(wi)
        for j = 1:numel(wi)
            wj = wi{j};

            if isnumeric(wj) && ~isempty(wj)
                v = [v; wj(:)]; %#ok<AGROW>
            end
        end
    elseif isnumeric(wi)
        v = [v; wi(:)]; %#ok<AGROW>
    end
end

v = v(isfinite(v));

if isempty(v)
    Wmin = 0;
    Wmax = 1;
else
    Wmin = min(v);
    Wmax = max(v);

    if Wmax <= Wmin + 1e-15
        Wmax = Wmin + 1;
    end
end

end


%% =========================================================================
% 子函数：开度插值
% =========================================================================
function w = sampleProfileClamp(D,x,wv)

w = NaN;

if ~isfinite(D) || isempty(x) || isempty(wv)
    return;
end

x  = x(:);
wv = wv(:);

ok = isfinite(x) & isfinite(wv);

x  = x(ok);
wv = wv(ok);

if isempty(x)
    return;
end

[x,idx] = sort(x);
wv = wv(idx);

if D <= x(1)
    w = wv(1);
elseif D >= x(end)
    w = wv(end);
else
    w = interp1(x, wv, D, 'linear');
end

end


%% =========================================================================
% 子函数：颜色字符转 RGB
% =========================================================================
function rgb = colorChar2RGB(c)

switch c
    case 'k'
        rgb = [0 0 0];
    case 'm'
        rgb = [1 0 1];
    case 'b'
        rgb = [0 0 1];
    case 'g'
        rgb = [0 1 0];
    otherwise
        rgb = [0 0 0];
end

end


%% =========================================================================
% 子函数：绘制带厚度的三维裂缝幕面
% =========================================================================
function drawCurtainW_thick_scheme2(x1,y1,z1,w1, x2,y2,z2,w2, ...
    base_rgb, half_thick, topFrac, alphaTop, alphaBot)

if ~all(isfinite([x1 y1 z1 w1 x2 y2 z2 w2]))
    return;
end

if z1 < 1e-6 && z2 < 1e-6
    return;
end

z1_top = z1/2;
z1_bot = -z1/2;

z2_top = z2/2;
z2_bot = -z2/2;

dxl = x2 - x1;
dyl = y2 - y1;

L = hypot(dxl,dyl);

if L < 1e-12
    return;
end

nx = -dyl / L;
ny =  dxl / L;

p1a = [x1 + nx*half_thick, y1 + ny*half_thick];
p2a = [x2 + nx*half_thick, y2 + ny*half_thick];

p1b = [x1 - nx*half_thick, y1 - ny*half_thick];
p2b = [x2 - nx*half_thick, y2 - ny*half_thick];

C = [w1; w2; w2; w1];

patch('Vertices',[p1a z1_bot; p2a z2_bot; p2a z2_top; p1a z1_top], ...
      'Faces',[1 2 3 4], ...
      'FaceVertexCData', C, ...
      'FaceColor','interp', ...
      'EdgeColor','none', ...
      'FaceAlpha', alphaBot);

patch('Vertices',[p1b z1_bot; p2b z2_bot; p2b z2_top; p1b z1_top], ...
      'Faces',[1 2 3 4], ...
      'FaceVertexCData', C, ...
      'FaceColor','interp', ...
      'EdgeColor','none', ...
      'FaceAlpha', alphaBot);

patch('Vertices',[p1a z1_top; p2a z2_top; p2b z2_top; p1b z1_top], ...
      'Faces',[1 2 3 4], ...
      'FaceColor', base_rgb, ...
      'EdgeColor','none', ...
      'FaceAlpha', alphaTop);

patch('Vertices',[p1a z1_bot; p2a z2_bot; p2b z2_bot; p1b z1_bot], ...
      'Faces',[1 2 3 4], ...
      'FaceColor', base_rgb, ...
      'EdgeColor','none', ...
      'FaceAlpha', alphaTop);

line([x1, x2], [y1, y2], [z1_top, z2_top], ...
    'Color', base_rgb, ...
    'LineWidth', 1.5);

line([x1, x2], [y1, y2], [z1_bot, z2_bot], ...
    'Color', base_rgb, ...
    'LineWidth', 1.5);

end