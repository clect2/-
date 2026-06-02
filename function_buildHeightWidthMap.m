function [HeightMap, WidthMap, HeightStats] = function_buildHeightWidthMap( ...
    Act_fracture, Perforation_Data, reservoir_data, ...
    X_arr_all, H_arr_all, W_arr_all, heightMode, H_default)
%FUNCTION_BUILDHEIGHTWIDTHMAP
% 根据二维裂缝矩阵 Act_fracture 构建缝高场 HeightMap 和开度场 WidthMap
%
% heightMode:
%   1 = 固定缝高
%   2 = 线性衰减缝高
%   3 = P3D 缝高剖面
%
% 输出:
%   HeightMap : 与 Act_fracture 同尺寸的缝高矩阵，单位 m
%   WidthMap  : 与 Act_fracture 同尺寸的开度矩阵，单位 m
%   HeightStats : 缝高/开度统计结构体

    if nargin < 8 || isempty(heightMode)
        heightMode = 3;
    end

    if nargin < 9 || isempty(H_default)
        H_default = 10;
    end

    [ymax, xmax] = size(Act_fracture);

    dx = reservoir_data.dx;
    dy = reservoir_data.dy;

    HeightMap = zeros(ymax, xmax);
    WidthMap  = zeros(ymax, xmax);

    seg_ids = unique(Act_fracture(:));
    seg_ids(seg_ids == 0) = [];

    for ss = 1:numel(seg_ids)

        seg_id = seg_ids(ss);

        if seg_id > size(Perforation_Data,1)
            continue;
        end

        nC = Perforation_Data(seg_id,2);
        if isnan(nC) || nC <= 0
            continue;
        end

        % 当前段裂缝像素
        mask = (Act_fracture == seg_id);
        idx  = find(mask);
        if isempty(idx)
            continue;
        end

        [rr, cc] = ind2sub(size(mask), idx);

        % 物理坐标
        Xnode = (ymax + 1 - rr) * dy;   % 缝长方向坐标
        Ynode = cc * dx;                % 井筒/带宽方向坐标

        % 当前段所有射孔簇坐标
        perfX = zeros(nC,1);   % 缝长方向
        perfY = zeros(nC,1);   % 带宽方向

        for c = 1:nC
            x_col = 3 + 2*(c-1);
            y_col = 4 + 2*(c-1);

            if x_col <= size(Perforation_Data,2)
                perfY(c) = Perforation_Data(seg_id, x_col);
            else
                perfY(c) = mean(Ynode);
            end

            if y_col <= size(Perforation_Data,2) && ~isnan(Perforation_Data(seg_id,y_col))
                perfX(c) = ymax*dy/2 + Perforation_Data(seg_id, y_col);
            else
                perfX(c) = ymax*dy/2;
            end
        end

        % 每个裂缝像素归属最近射孔簇
        cid_vec = ones(numel(idx),1);
        min_d2  = inf(numel(idx),1);

        for c = 1:nC
            d2 = (Xnode - perfX(c)).^2 + (Ynode - perfY(c)).^2;
            take = d2 < min_d2;
            cid_vec(take) = c;
            min_d2(take) = d2(take);
        end

        % 对每个簇赋予高度和开度
        for c = 1:nC

            local_idx = idx(cid_vec == c);
            if isempty(local_idx)
                continue;
            end

            [r_local, c_local] = ind2sub(size(mask), local_idx);

            Xp = (ymax + 1 - r_local) * dy;
            D  = abs(Xp - perfX(c));

            isEast = Xp >= perfX(c);

            % 读取该段该簇的东西两翼剖面
            [xE, hE, wE] = getOneWingProfile(X_arr_all, H_arr_all, W_arr_all, seg_id, c, 1);
            [xW, hW, wW] = getOneWingProfile(X_arr_all, H_arr_all, W_arr_all, seg_id, c, 2);

            % 最大高度、最大半长
            aE = safeMax(xE);
            aW = safeMax(xW);

            bE = safeMax(hE);
            bW = safeMax(hW);

            if aE <= 0, aE = max(D); end
            if aW <= 0, aW = max(D); end
            if bE <= 0, bE = H_default; end
            if bW <= 0, bW = H_default; end

            for kk = 1:numel(local_idx)

                ii = r_local(kk);
                jj = c_local(kk);

                if isEast(kk)
                    a = aE;
                    b = bE;
                    x_prof = xE;
                    h_prof = hE;
                    w_prof = wE;
                else
                    a = aW;
                    b = bW;
                    x_prof = xW;
                    h_prof = hW;
                    w_prof = wW;
                end

                d = D(kk);

                HeightMap(ii,jj) = calcHeightByMode(d, a, b, x_prof, h_prof, heightMode);
                WidthMap(ii,jj)  = sampleProfileClamp(d, x_prof, w_prof);

            end
        end
    end

    % 统计
    validH = HeightMap(Act_fracture > 0 & HeightMap > 0);
    validW = WidthMap(Act_fracture > 0 & WidthMap > 0);

    if isempty(validH)
        HeightStats.meanH = 0;
        HeightStats.maxH  = 0;
        HeightStats.minH  = 0;
    else
        HeightStats.meanH = mean(validH, 'omitnan');
        HeightStats.maxH  = max(validH, [], 'omitnan');
        HeightStats.minH  = min(validH, [], 'omitnan');
    end

    if isempty(validW)
        HeightStats.meanW = 0;
        HeightStats.maxW  = 0;
        HeightStats.minW  = 0;
    else
        HeightStats.meanW = mean(validW, 'omitnan');
        HeightStats.maxW  = max(validW, [], 'omitnan');
        HeightStats.minW  = min(validW, [], 'omitnan');
    end

    HeightStats.heightMode = heightMode;

end


function [x_prof, h_prof, w_prof] = getOneWingProfile(X_arr_all, H_arr_all, W_arr_all, seg_id, c, wingID)

    x_prof = [];
    h_prof = [];
    w_prof = [];

    try
        if seg_id <= size(X_arr_all,1) && c <= size(X_arr_all,2)

            X_cell = X_arr_all{seg_id,c};
            H_cell = H_arr_all{seg_id,c};
            W_cell = W_arr_all{seg_id,c};

            if ~isempty(X_cell) && numel(X_cell) >= wingID
                x_prof = X_cell{1,wingID};
            end

            if ~isempty(H_cell) && numel(H_cell) >= wingID
                h_prof = H_cell{1,wingID};
            end

            if ~isempty(W_cell) && numel(W_cell) >= wingID
                w_prof = W_cell{1,wingID};
            end
        end
    catch
        x_prof = [];
        h_prof = [];
        w_prof = [];
    end

    x_prof = x_prof(:);
    h_prof = h_prof(:);
    w_prof = w_prof(:);
end


function val = safeMax(x)
    if isempty(x)
        val = 0;
    else
        x = x(isfinite(x));
        if isempty(x)
            val = 0;
        else
            val = max(x);
        end
    end
end


function Hlocal = calcHeightByMode(D, a, b, x_prof, h_prof, heightMode)

    if a <= 0
        Hlocal = b;
        return;
    end

    eta = min(max(D/a, 0), 1);

    switch heightMode

        case 1
            % 固定缝高
            Hlocal = b;

        case 2
            % 线性衰减缝高
            Hlocal = b * (1 - eta);

        case 3
            % P3D 剖面插值
            if ~isempty(x_prof) && ~isempty(h_prof) && numel(x_prof) == numel(h_prof)
                Hlocal = sampleProfileClamp(D, x_prof, h_prof);
            else
                % 没有剖面时退化为抛物型
                Hlocal = b * max(0, 1 - eta.^2);
            end

        otherwise
            Hlocal = b * max(0, 1 - eta.^2);
    end

    if ~isfinite(Hlocal) || Hlocal < 0
        Hlocal = 0;
    end
end


function val = sampleProfileClamp(D, x_prof, y_prof)

    if isempty(x_prof) || isempty(y_prof) || numel(x_prof) ~= numel(y_prof)
        val = NaN;
        return;
    end

    x_prof = x_prof(:);
    y_prof = y_prof(:);

    valid = isfinite(x_prof) & isfinite(y_prof);

    x_prof = x_prof(valid);
    y_prof = y_prof(valid);

    if isempty(x_prof)
        val = NaN;
        return;
    end

    [x_prof, idx] = sort(x_prof);
    y_prof = y_prof(idx);

    D = min(max(D, min(x_prof)), max(x_prof));

    val = interp1(x_prof, y_prof, D, 'linear', 'extrap');

    if ~isfinite(val)
        val = y_prof(1);
    end
end
