function [ Act_fracture,Xmax_location,Xmin_location]= function_Act_fracture( Perforation_Data,ymax,dx,xmax_ex )
   % 将压裂射孔数据体对应的数据提取出来
   [fracturing_section,~] = size(Perforation_Data);                         %fracturing_section=Perforation_data的行数
   fracturing_cluster = Perforation_Data(:,2);
   fracturing_location = Perforation_Data(:,3:2:end);
   %% Ymax++射孔纵向长度，避免超边界
   % fracturing_location_Y=Perforation_Data(:,4:2:end);
   % max_Y=max(fracturing_location_Y,[],'all','omitnan');
   % min_Y=min(fracturing_location_Y,[],'all','omitnan');
   % Add_Y=max_Y-min_Y;
   % x方向左右边界增加网格（左右增加xmax_ex/2个网格）
   t=0;
   %% 嵌套循环：查找最大和最小位置xmax_location、xmin_location
   for i=1:fracturing_section
       for j=1:fracturing_cluster(i,1)
           t=t+1;
           if (t==1)
               Xmax_location=fracturing_location(i,j);
               Xmin_location=fracturing_location(i,j);
           else
               if (Xmax_location<fracturing_location(i,j))
                   Xmax_location=fracturing_location(i,j);
               end
               if (Xmin_location>fracturing_location(i,j))
                   Xmin_location=fracturing_location(i,j);
               end
           end
       end
   end
   %% 调整位置坐标
   Xmax_location=Xmax_location+fix((xmax_ex/2)*dx);
   Xmin_location=Xmin_location-fix((xmax_ex/2)*dx);
   distance_location=fix(Xmax_location-Xmin_location);
   Xmax=distance_location/dx;
   Act_fracture=zeros(2*ymax,Xmax);
end



