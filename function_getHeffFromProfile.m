function [H_eff, H_info] = function_getHeffFromProfile(H_arr_segment, H_default, heightMode, X_arr_segment)
%FUNCTION_GETHEFFFROMPROFILE
% 根据当前簇两翼缝高剖面计算等效缝高
%
% heightMode:
%   0 = 固定缝高
%   3 = 线性衰减缝高
%   1 = P3D缝高
%
% 说明：
%   若输入 X_arr_segment，则采用真实距离积分；
%   若未输入 X_arr_segment，则默认高度数组点距相等，用点序号近似距离。

    if nargin < 3 || isempty(heightMode)
        heightMode = 1;   % 默认使用 P3D
    end

    if nargin < 2 || isempty(H_default)
        H_default = 10;
    end

    if nargin < 4
        X_arr_segment = [];
    end

    % 固定缝高：直接返回默认缝高
    if heightMode == 0
        H_eff = H_default;
        H_info.method = 'constant height';
        H_info.H_eff = H_eff;
        H_info.meanH = H_eff;
        H_info.maxH = H_eff;
        H_info.minH = H_eff;
        H_info.totalLength = 0;
        return;
    end

    % 初始化积分量
    totalLength = 0;
    intH = 0;
    H_all = [];

    % 两翼循环
    for wing = 1:2

        h = [];
        x = [];

        % 读取当前翼缝高
        if ~isempty(H_arr_segment) && numel(H_arr_segment) >= wing
            h = H_arr_segment{1, wing};
        end

        if isempty(h)
            continue;
        end

        h = h(:);
        h = h(isfinite(h) & h > 0);

        if isempty(h)
            continue;
        end

        % 读取当前翼距离坐标
        if ~isempty(X_arr_segment) && numel(X_arr_segment) >= wing && ~isempty(X_arr_segment{1, wing})
            x = X_arr_segment{1, wing};
            x = x(:);
        else
            % 如果没有 x，用点序号近似，等价于默认等间距
            x = (0:numel(h)-1)';
        end

        % 保证 x 和 h 长度一致
        n = min(numel(x), numel(h));
        x = x(1:n);
        h = h(1:n);

        valid = isfinite(x) & isfinite(h) & h > 0;
        x = x(valid);
        h = h(valid);

        if numel(x) < 2
            continue;
        end

        % 排序，避免 trapz 出错
        [x, idx] = sort(x);
        h = h(idx);

        % 去除重复 x
        [x, uniqueIdx] = unique(x, 'stable');
        h = h(uniqueIdx);

        if numel(x) < 2
            continue;
        end

        Lwing = max(x) - min(x);

        if Lwing <= 0
            continue;
        end

        H_all = [H_all; h];

        switch heightMode

            case 1
                % P3D：按真实剖面做长度加权平均
                % H_eff = ∫H(x)dx / L
                intH = intH + trapz(x, h);
                totalLength = totalLength + Lwing;

            case 3
                % 线性衰减：
                % H(x)=Hmax*(1-x/L)，平均值为 0.5*Hmax
                Hmax_wing = max(h);
                intH = intH + 0.5 * Hmax_wing * Lwing;
                totalLength = totalLength + Lwing;

            otherwise
                % 其他情况退化为 P3D 剖面平均
                intH = intH + trapz(x, h);
                totalLength = totalLength + Lwing;
        end
    end

    % 如果没有有效剖面，回退默认值
    if totalLength <= 0 || isempty(H_all)
        if heightMode == 3
            H_eff = 0.5 * H_default;
        else
            H_eff = H_default;
        end

        H_info.method = 'fallback';
        H_info.H_eff = H_eff;
        H_info.meanH = H_eff;
        H_info.maxH = H_eff;
        H_info.minH = H_eff;
        H_info.totalLength = 0;
        return;
    end

    % 两翼长度加权等效缝高
    H_eff = intH / totalLength;

    % 防止异常值
    if ~isfinite(H_eff) || H_eff <= 0
        H_eff = H_default;
    end

    % 输出统计信息
    H_info.method = getMethodName(heightMode);
    H_info.H_eff = H_eff;
    H_info.meanH = mean(H_all, 'omitnan');
    H_info.maxH = max(H_all);
    H_info.minH = min(H_all);
    H_info.totalLength = totalLength;

end


function name = getMethodName(heightMode)

    switch heightMode
        case 0
            name = 'constant height';
        case 1
            name = 'P3D length-weighted height';
        case 3
            name = 'linear decay equivalent height';
        otherwise
            name = 'default length-weighted height';
    end

end