function [ Pw ] = function_net_pressure( n,K,E,H_i,q,P_operation,L_v,Lsum_t,tt,i,cluster_index )
%FUNCTION_NET_PRESSURE 此处显示有关此函数的摘要
%   读取每一段参数
    E1_i=E(cluster_index,1);
    E2_i=E(cluster_index,2);  
    E=E1_i+E2_i;
%     H_i=H(cluster_index);
    n_i=n;
    K_i=K;
%   计算缝口净压力
    alpa=2*(((2*(2*n_i+1))/n_i)^n_i);
    A=(3.1415926/2)^(-((2*n_i+1)/(2*n_i+2)));
    B=K_i*E^(2*n_i+1);
    D=L_v*0.1+Lsum_t*0.001;
    C=(q^n_i)/((H_i^n_i)*(Lsum_t)^(2*n_i));
    MM=alpa*A*((B*C)^(1/(2*n_i+2)));
    Pw=MM-D;
    Pw=Pw+P_operation(tt,2);
end

