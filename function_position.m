function [act_fracture] = function_position(Perforation_Data,act_fracture,fracture_k,ymax,xmax,fracturing_cluster,i)
%FRACTURE_POSITION 此处显示有关此函数的摘要
fracturing_location_Y=Perforation_Data(:,4:2:end);
Y=0;
for k=1:fracturing_cluster
    for ii=1:ymax
        for jj=1:xmax
            if fracture_k(ii,jj,k)>=1
                act_fracture(ii-(fracturing_location_Y(i,k)-Y),jj)=1;                                        % 直接更新act_fracture
            end
        end
    end
    for ii=1:ymax
        for jj=1:xmax
            if fracture_k(ii,jj,k+fracturing_cluster)>=1
                act_fracture(2*ymax+1-ii-(fracturing_location_Y(i,k)-Y),jj)=1;                               % 反转y轴更新act_fracture
            end
        end
    end
end


    act_fracture=i*act_fracture;

end