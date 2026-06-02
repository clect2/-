function [act_fracture_section] = function_cluster_position(act_fracture_section,act_fracture,xmax,ymax,rel,i,j)
%FUNCTION_ 此处显示有关此函数的摘要
%   此处显示详细说明
b=j;
for iii=1:i
    rel_i=rel(i,:);
    first_cluster=rel(i,1);
    rel_cluster=rel_i-first_cluster;
%% 相对位置
% rel_location=Xmax_location-xmax_location;
 for ii=1:2*ymax
        for j=1:xmax
            if act_fracture(ii,j)==i
                act_fracture_section(ii,j+rel_cluster(1,b))=i;
            end
        end
 end
end
