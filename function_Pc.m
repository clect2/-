function [ P_c ] = function_Pc( n,K,E,H_i,fracture,q,L,well_h,ftacturing_preasure,Density_value,fracturing_cluster,ymax,xmax,i,cluster_index )
%FUNCTION_PC 此处显示有关此函数的摘要
%   读取每一段参数
    E1_i=E(cluster_index,1);
    E2_i=E(cluster_index,2);  
    E=E1_i+E2_i;
%     H_i=H(cluster_index);
    well_h_i=well_h(cluster_index);
    n_i=n;
    K_i=K;
    Density_value_i=Density_value;
%   计算净液注压力
    P_h=Density_value_i*9.8*well_h_i*10^(-6);
%   计算射孔裂缝长度
    Lsum=0;
    for k=1:fracturing_cluster*2
        for i=1:ymax
            for j=1:xmax
                if (fracture(i,j,k)==1)
                    Lsum=Lsum+1;
                end
            end
        end
    end
    Lsum=Lsum*L;
%   计算裂缝缝口净压力
    alpa=2*(((2*(2*n_i+1))/n_i)^n_i);
    A=(pi/2)^(-((2*n_i+1)/(2*n_i+2)));
    B=K_i*E^(2*n_i+1);
    D=Lsum*0.05;
    C=(q^n_i)/((H_i^n_i)*(Lsum)^(2*n_i));
    Pw=alpa*A*((B*C)^(1/(2*n_i+2)))-D;
%   闭合压力
    P_c=P_h+ftacturing_preasure(1,1)-Pw;
end

