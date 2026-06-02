function [fracture_keq] = function_K(fracture_cycle,sigmayy,sigmaxx,sigmaxy,Pw,ymax,xmax,L,theta)
%FUNCTION_K 此处显示有关此函数的摘要
%  计算应力强度因子
   fracture_keq=zeros(ymax,xmax);
   fracture_k1=zeros(ymax,xmax);
   fracture_k2=zeros(ymax,xmax);
   for i=2:ymax-1
       for j=2:xmax-1
           if fracture_cycle(i,j)==1
              % 上下垂直裂缝
              if fracture_cycle(i+1,j)==1 || fracture_cycle(i-1,j)==1
                 fracture_k1(i,j)=(Pw-sigmaxx(i,j))*sqrt(3.14*L);
                 fracture_k2(i,j)=sigmaxy(i,j)*sqrt(3.14*L);
                 % 计算不同点云方向上的裂缝复合应力强度因子
                 if fracture_cycle(i-1,j)==0   %theta=0
                    alpa=0*pi/180;
                    fracture_keq(i-1,j)=0.5*cos(alpa/2)*(fracture_k1(i,j)*(1+cos(alpa))-3*fracture_k2(i,j)*sin(alpa));
                 end
                 if fracture_cycle(i,j+1)==0  
                    if theta>90
                       alpa=90*pi/180;
                    else
                       alpa=-90*pi/180;
                    end
                    fracture_keq(i,j+1)=0.5*cos(alpa/2)*(fracture_k1(i,j)*(1+cos(alpa))-3*fracture_k2(i,j)*sin(alpa));
                 end
                 if fracture_cycle(i,j-1)==0 
                    if theta>90
                       alpa=-90*pi/180;
                    else
                       alpa=90*pi/180; 
                    end
                    fracture_keq(i,j-1)=0.5*cos(alpa/2)*(fracture_k1(i,j)*(1+cos(alpa))-3*fracture_k2(i,j)*sin(alpa));
                 end
              else
                 fracture_k1(i,j)=(Pw-sigmayy(i,j))*sqrt(3.14*L);
                 fracture_k2(i,j)=sigmaxy(i,j)*sqrt(3.14*L);
                 % 左右水平裂缝
                 if fracture_cycle(i,j-1)==0
                    alpa=0;
                    fracture_keq(i,j-1)=0.5*cos(alpa/2)*(fracture_k1(i,j)*(1+cos(alpa))-3*fracture_k2(i,j)*sin(alpa));
                 end
                 if fracture_cycle(i,j+1)==0
                    alpa=0;
                    fracture_keq(i,j+1)=0.5*cos(alpa/2)*(fracture_k1(i,j)*(1+cos(alpa))-3*fracture_k2(i,j)*sin(alpa));
                 end
                 if fracture_cycle(i-1,j)==0
                    alpa=-90*pi/180;
                    fracture_keq(i-1,j)=0.5*cos(alpa/2)*(fracture_k1(i,j)*(1+cos(alpa))-3*fracture_k2(i,j)*sin(alpa));
                 end
              end
           end
       end
   end
end

