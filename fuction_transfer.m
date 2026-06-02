function [perf_transfered] = fuction_transfer(perf_transfer,perf)
    % 进行对数坐标变换
    cluster_total = 0;
    for i =1:numel(perf(1,:))
        cluster_stage = perf(1,i);
        cluster_total = cluster_total+perf(1,i);
        perf_transfered(1,i) = perf(1,i);
        perf_transfered(2:cluster_stage+1,i) = perf_transfer(cluster_total-cluster_stage+1:cluster_total,1);
    end
end
