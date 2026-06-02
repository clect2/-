function  [perf_value_untransfer,const_value_untransfer] = fuction_untransfer(perf,const)
    % 进行反对数坐标变换
    cluster_total = 0;
    for i =1:numel(perf(1,:))
        cluster_stage = perf(1,i);
        cluster_total = cluster_total+perf(1,i);
        perf_value_untransfer(cluster_total-cluster_stage+1:cluster_total,1) = perf(2:cluster_stage+1,i);
    end
    const_value_untransfer = const(:,2);
end

