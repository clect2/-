function [ sec_fracture,Bound_xmax,section_xmax,section_ymax,perf_N ] = function_secBoundary( N,perf,perf_Y,Ymax,dx )
    % 对第N段时段的边界范围进行处理
    Bound_xmax=perf(2,N);
    Bound_xmin=perf(2,N);
    Bx=30;
    for i=3:perf_Y
        if (perf(i,N)==0)
            continue
        else
            if perf(i,N)>=Bound_xmax
               Bound_xmax=perf(i,N);
            end
            if perf(i,N)<=Bound_xmin
               Bound_xmin=perf(i,N);
            end
        end
    end
    Bound_xmax=Bound_xmax+Bx;
    Bound_xmin=Bound_xmin-Bx;
    section_xmax=fix((Bound_xmax-Bound_xmin)/dx);
    section_ymax=Ymax;
    sec_fracture=zeros(section_ymax,section_xmax);
    % 统计非零射孔数
    perf_N=sum(perf(2:perf_Y,N)~=0);        
end

