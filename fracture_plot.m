function [ fracture] = fracture_plot(iteration,fracture)
    % 绘制该迭代步下，裂缝模拟结果
    [ymax,xmax]=size(fracture);
    figure(iteration)
    axis([0 xmax 0 ymax])
    for i=1:ymax-1
        for j=1:xmax-1
            if (fracture(i,j)>=1)
                % 第一段
                if (fracture(i,j+1)==1)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                if (fracture(i+1,j+1)==1)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i+1))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                if (fracture(i+1,j)==1)
                    line([j j],[(ymax+1-i) (ymax+1-(i+1))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                if (fracture(i-1,j+1)==1)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i-1))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                
                % 第二段
                if (fracture(i,j+1)==2)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                if (fracture(i+1,j+1)==2)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i+1))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                if (fracture(i+1,j)==2)
                    line([j j],[(ymax+1-i) (ymax+1-(i+1))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                if (fracture(i-1,j+1)==2)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i-1))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                
                % 第三段
                if (fracture(i,j+1)==3)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                if (fracture(i+1,j+1)==3)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i+1))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                if (fracture(i+1,j)==3)
                    line([j j],[(ymax+1-i) (ymax+1-(i+1))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                if (fracture(i-1,j+1)==3)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i-1))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end

                % 剩余段
                if (fracture(i,j+1)>3)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                if (fracture(i+1,j+1)>3)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i+1))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                if (fracture(i+1,j)>3)
                    line([j j],[(ymax+1-i) (ymax+1-(i+1))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end
                if (fracture(i-1,j+1)>3)
                    line([j j+1],[(ymax+1-i) (ymax+1-(i-1))],'LineStyle','-','Color','b','LineWidth',0.1)
                    hold on
                end                
            end
        end
    end
end

