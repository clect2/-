function [ q ] = function_q( Qt,t,fracture,fracture_t,fracture_loss_t,fracturing_cluster,H,L,xmax,ymax,i ,cluster_index)
%FUNCTION_Q 计算当前时间步的裂缝有效入缝流量。
% 流程：先按已开启裂缝单元累计 Carter 型滤失量，再用施工总排量扣除滤失量。
% 修正点：原程序在循环中覆盖 ql，本版本改为累加 ql，并限制 q 不小于 0。
C=0.0015;
% 当前时间步施工总排量，单位沿用输入文件 m3/min。
    Q=Qt(t,2);
% 计算每个已开启裂缝单元的滤失历时。
    for k=1:fracturing_cluster*2
        for i=1:ymax
            for j=1:xmax
                if (fracture(i,j,k)==1)
                    fracture_loss_t(i,j,k)=t-fracture_t(i,j,k);
                end
            end
        end
    end
% 累计滤失量，H 为等效缝高，L 为网格代表长度。
    ql=0;
    for k=1:fracturing_cluster*2
        for i=1:ymax
            for j=1:xmax
                if (fracture(i,j,k)==1)&&(fracture_loss_t(i,j,k)>0)
                    ql=ql+(C/sqrt(fracture_loss_t(i,j,k)))*2*H*L;
                end
            end
        end
    end
% 有效入缝流量不能为负，停泵段会返回 0。
    q=max(Q-ql,0);
end
