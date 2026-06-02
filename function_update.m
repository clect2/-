function [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle)
%FUNCTION_UPDATE 此处显示有关此函数的摘要
   [ymax,xmax]=size(fracture_cycle);
   fracture_kic_cycle0=fracture_kic_cycle;
   for i=2:ymax-1
       for j=2:xmax-1
           if (fracture_cycle(i,j)==0)
               fracture_kic_cycle0(i,j)=(fracture_kic_cycle(i,j+1)+fracture_kic_cycle(i+1,j)+fracture_kic_cycle0(i-1,j)+fracture_kic_cycle0(i,j-1))/4;
           end
       end
   end
   fracture_kic_cycle=fracture_kic_cycle0;
   for i=ymax-1:-1:2
       for j=xmax-1:-1:2
           if (fracture_cycle(i,j)==0)
               fracture_kic_cycle0(i,j)=(fracture_kic_cycle0(i,j+1)+fracture_kic_cycle0(i+1,j)+fracture_kic_cycle(i-1,j)+fracture_kic_cycle(i,j-1))/4;
           end
       end
   end
   fracture_kic_cycle=fracture_kic_cycle0;
end

