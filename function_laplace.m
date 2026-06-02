function [ fracture_kic ] = function_laplace( fracture,fracture_kic,fracturing_cluster,xmax,ymax )
%FUNCTION_LAPLACE 此处显示有关此函数的摘要
%   laplace迭代更新
    fracture_kic_cycle=fracture_kic;
    for k=1:fracturing_cluster*2
        for i=2:ymax-1
            for j=2:xmax-1
                if (fracture(i,j,k)==0)
                    fracture_kic_cycle(i,j,k)=(fracture_kic(i,j+1,k)+fracture_kic(i+1,j,k)+fracture_kic_cycle(i-1,j,k)+fracture_kic_cycle(i,j-1,k))/4;
                end
            end
        end
    end
    fracture_kic=fracture_kic_cycle;
    for k=1:fracturing_cluster*2
        for i=ymax-1:-1:2
            for j=xmax-1:-1:2
                if (fracture(i,j,k)==0)
                    fracture_kic_cycle(i,j,k)=(fracture_kic_cycle(i,j+1,k)+fracture_kic_cycle(i+1,j,k)+fracture_kic(i-1,j,k)+fracture_kic(i,j-1,k))/4;
                end
            end
        end
    end
    fracture_kic=fracture_kic_cycle;
end

