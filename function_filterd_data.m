function [Filtered_data] = function_filterd_data(Fracturing_data)
    % function_filterd_data 根据排量出现频率最多的值（±0.5范围内）过滤数据
    % 并把过滤后的第一列重置为从 1 开始
    
    % 提取排量数据（第三列）
    displacement = Fracturing_data(:, 3);

    % 排除排量为0的行
    nonzero_idx = (displacement ~= 0);
    if ~any(nonzero_idx)
        % 如果所有排量都是0
        Filtered_data = [];
        return;
    end
    
    % 只保留非零排量数据
    displacement_no0 = displacement(nonzero_idx);
    Fracturing_data_no0 = Fracturing_data(nonzero_idx, :);

    % 统计各个非零排量值出现的次数
    [unique_rates, ~, idx] = unique(displacement_no0);
    counts = accumarray(idx, 1);

    % 找到出现次数最多的非零排量值
    [~, max_idx] = max(counts);
    mostFreqValue = unique_rates(max_idx);

    % 设置过滤范围：mostFreqValue ± 0.5
    lower_bound = mostFreqValue - 0.5;
    upper_bound = mostFreqValue + 0.5;

    % 根据排量范围过滤数据（只在非零数据中进行过滤）
    valid_idx = (displacement_no0 >= lower_bound) & (displacement_no0 <= upper_bound);
    Filtered_data = Fracturing_data_no0(valid_idx, :);

    % ============ 将第一列从1开始重新计数 ============ 
    nRows = size(Filtered_data, 1);
    Filtered_data(:, 1) = (1:nRows)';
end
