function [ fracture,NF_fracture,fracture_kic,fracture_loss_t,fracture_t,sigmayy,sigmaxx,sigmaxy,R ] = function_init( fracturing_cluster,xmax,ymax,xmax_location,fracturing_location,dx,sigmaH,sigmah,theta,KIC,r1,r2,NF_fracture1,NF_fracture2,i )
%FUNCTION_INIT 此处显示有关此函数的摘要
   r1_i=r1(i);
   r2_i=r2(i);
   sigmaH_i=sigmaH(i);
   sigmah_i=sigmah(i);
   theta_i=theta(i);
%  应力参数赋值
   sigmaxx=zeros(ymax,xmax,fracturing_cluster*2);
   sigmayy=zeros(ymax,xmax,fracturing_cluster*2);
   sigmaxy=zeros(ymax,xmax,fracturing_cluster*2);
%  数值计算
   theta_rad=theta_i*pi/180;  %角度制转成弧度制
   Sigmaxx=0.5*(sigmaH_i+sigmah_i)+0.5*(sigmaH_i-sigmah_i)*cos(2*theta_rad);
   Sigmayy=0.5*(sigmaH_i+sigmah_i)-0.5*(sigmaH_i-sigmah_i)*cos(2*theta_rad);
   Sigmaxy=0.5*(sigmaH_i-sigmah_i)*sin(2*theta_rad);
   for k=1:fracturing_cluster*2
       sigmaxx(:,:,k)=Sigmaxx;
       sigmayy(:,:,k)=Sigmayy;
       sigmaxy(:,:,k)=Sigmaxy;
   end
%  给裂缝初始参数赋值
   fracture=zeros(ymax,xmax,fracturing_cluster*2);
   fracture_kic=zeros(ymax,xmax,fracturing_cluster*2);
   fracture_loss_t=zeros(ymax,xmax,fracturing_cluster*2);
   fracture_t=zeros(ymax,xmax,fracturing_cluster*2);
   R=zeros(ymax,xmax,fracturing_cluster*2);
   NF_fracture=zeros(ymax,xmax,fracturing_cluster*2);
%  分形指数赋值
   dr=0.02;
   for k=1:fracturing_cluster*2
       if mod(k,2)==1
          for i=1:ymax
              R(i,:,k)=r1_i+dr*(ymax-i);
          end
       else
          for i=1:ymax
              R(i,:,k)=r2_i+dr*(ymax-i);
          end
       end
   end
%  赋裂缝初始值
   for k=1:fracturing_cluster
       % 计算当前射孔处位置坐标
       loc=fix((xmax_location-fracturing_location(1,k))/dx);
       fracture(ymax,loc,k)=1;
       fracture(ymax-1,loc,k)=1;
       fracture(ymax,loc,fracturing_cluster+k)=1;
       fracture(ymax-1,loc,fracturing_cluster+k)=1;
   end
   for k=1:fracturing_cluster*2
       for i=1:ymax
           for j=1:xmax
               if fracture(i,j,k)~=1
                  fracture_kic(i,j,k)=(i-1)*100/(ymax-1)*KIC;
               else
                  fracture_kic(i,j,k)=100;
               end
           end
       end
   end
%  天然裂缝对应上
   for k=1:fracturing_cluster*2
       if mod(k,2)==1
          NF_fracture(:,:,k)=NF_fracture1;
       else
          NF_fracture(:,:,k)=NF_fracture2;
       end
   end
end

