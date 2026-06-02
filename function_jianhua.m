function [ crack_deno ] = function_jianhua( sec_crack )
    % ¾Ö²¿ÁÑ·ì¼ò»¯
    [ymax,xmax,perf_N]=size(sec_crack);
    crack_deno=zeros(ymax,xmax);
    crack1=zeros(ymax,xmax,perf_N);
    for k=1:perf_N
        crack=sec_crack(:,:,k);
        [ A ] = function_denoising( crack,xmax,ymax );
        crack1(:,:,k)=A;
    end
    for k=1:perf_N
        for i=1:ymax
            for j=1:xmax
                if crack1(i,j,k)==1
                   crack_deno(i,j)=1;
                end
            end
        end
    end 
end

