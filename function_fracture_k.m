function [fracture_k] = function_fracture_k(fracturing_cluster,fracture,xmax,ymax)
%FUNCTION_FRACTURE_K 此处显示有关此函数的摘要
%   此处显示详细说明
for kk=1:fracturing_cluster*2
          crack=fracture(:,:,kk);
          [ A ] = function_denoising( crack,xmax,ymax );
          fracture_k(:,:,kk)=A;
end

