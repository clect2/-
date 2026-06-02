function [ fracturing_cluster,fracturing_location,xmax,act_fracture,xmax_location] = function_Perf_classify( Perforation_data,ymax,dx )
% 将压裂射孔数据体对应的数据提取出来
   fracturing_cluster = Perforation_data(:,1);
   fracturing_location = Perforation_data(:,2:2:end);
   xmax_ex=100;
   % 整体的矩阵
   t=0;
   for j=1:fracturing_cluster
       t=t+1;
       if (t==1)
           xmax_location=fracturing_location(1,j);
           xmin_location=fracturing_location(1,j);
       else
           if (xmax_location<fracturing_location(1,j))
               xmax_location=fracturing_location(1,j);
           end
           if (xmin_location>fracturing_location(1,j))
               xmin_location=fracturing_location(1,j);
           end
       end
   end
%    xmax_location=xmax_location+fix((xmax_ex/2)*dx);
%    xmin_location=xmin_location-fix((xmax_ex/2)*dx);
   xmax_location=xmax_location+fix((xmax_ex/2));
   xmin_location=xmin_location-fix((xmax_ex/2));
   distance_location=fix(xmax_location-xmin_location);
   xmax=ceil(distance_location/dx);
   act_fracture=zeros(2*ymax,xmax);     
end

