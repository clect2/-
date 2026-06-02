function [all_NF_fracture] = Function_NFplot(all_NF_fracture,fracturing_section)
%FUNCTION_NFPLOT 此处显示有关此函数的摘要
   %   此处显示详细说明
    [ymax,xmax]=size(all_NF_fracture);
    figure(fracturing_section+1)
    axis equal
    axis([0 xmax 0 ymax])
    for i=1:ymax-1
        for j=1:xmax-1
            if (all_NF_fracture(i,j)==1)
                if (all_NF_fracture(i,j+1)==1)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i))],'LineStyle','-','Color','k','LineWidth',0.1)
                    hold on
                end
                if (all_NF_fracture(i+1,j+1)==1)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i+1))],'LineStyle','-','Color','k','LineWidth',0.1)
                    hold on
                end
                if (all_NF_fracture(i+1,j)==1)
                    line([j j],[(ymax+1-i) (ymax+1-(i+1))],'LineStyle','-','Color','k','LineWidth',0.1)
                    hold on
                end
                if (all_NF_fracture(i-1,j+1)==1)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i-1))],'LineStyle','-','Color','k','LineWidth',0.1)
                    hold on
                end
            end
        end
    end

end

