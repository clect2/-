function [Act_fracture] = function_rel_position(Act_fracture,act_fracture_section,ymax,rel_location,i)
%FUNCTION_ 此处显示有关此函数的摘要
%   此处显示详细说明
xmax=size(act_fracture_section,2);
%% 相对位置
% rel_location=Xmax_location-xmax_location;
 for ii=1:2*ymax
        for j=1:xmax
            if act_fracture_section(ii,j)==i
                Act_fracture(ii,j+rel_location(i))=i;
            end
        end
 end
