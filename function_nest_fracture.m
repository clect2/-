function [ fracture_kic_cycle,fracture_cycle,fracture_t_cycle,L_v ] = function_nest_fracture( fracture_kic_cycle,fracture_cycle,NF_fracture_cycle,fracture_keq,L_v,ymax,xmax,fracture_t_cycle,t,fracture_mico_length,R_cycle )
%FUNCTION_NEST_FRACTURE 此处显示有关此函数的摘要
% 下一步裂缝计算
     gama=0.001;
    % 求扩展概率
     p=zeros(ymax,xmax);
     sum_p=0;
     for ii=2:ymax-1
         for j=2:xmax-1
             if (fracture_cycle(ii,j)==1)
                 if fracture_cycle(ii-1,j)==0 && (fracture_kic_cycle(ii,j)+fracture_keq(ii-1,j)*gama)>fracture_kic_cycle(ii-1,j)
                    p(ii-1,j)=((fracture_kic_cycle(ii,j)+fracture_keq(ii-1,j)*gama)-fracture_kic_cycle(ii-1,j))^R_cycle(ii-1,j);
                    sum_p=sum_p+p(ii-1,j);
                 end
                 if fracture_cycle(ii,j-1)==0 && (fracture_kic_cycle(ii,j)+fracture_keq(ii,j-1)*gama)>fracture_kic_cycle(ii,j-1)
                    p(ii,j-1)=((fracture_kic_cycle(ii,j)+fracture_keq(ii,j-1)*gama)-fracture_kic_cycle(ii,j-1))^R_cycle(ii,j-1);
                    sum_p=sum_p+p(ii,j-1); 
                 end
                 if fracture_cycle(ii,j+1)==0 && (fracture_kic_cycle(ii,j)+fracture_keq(ii,j+1)*gama)>fracture_kic_cycle(ii,j+1)
                    p(ii,j+1)=((fracture_kic_cycle(ii,j)+fracture_keq(ii,j+1)*gama)-fracture_kic_cycle(ii,j+1))^R_cycle(ii,j+1);
                    sum_p=sum_p+p(ii,j+1); 
                 end
                 if fracture_cycle(ii+1,j)==0 && (fracture_kic_cycle(ii,j)+fracture_keq(ii+1,j)*gama)>fracture_kic_cycle(ii+1,j)
                    p(ii+1,j)=((fracture_kic_cycle(ii,j)+fracture_keq(ii+1,j)*gama)-fracture_kic_cycle(ii+1,j))^R_cycle(ii+1,j);
                    sum_p=sum_p+p(ii+1,j);
                 end  
             end
         end
     end
     %**************
     for ii=1:ymax
         for j=1:xmax
             if (p(ii,j)>0)
                 p(ii,j)=p(ii,j)/sum_p;
             end
         end
     end
     %依据概率求取下一个目标点
     point_value=zeros(ymax,xmax);
     
     % 进行为地震长度约束
     require_length=fracture_mico_length;
     require=0;  % 不满足要求
     while (require==0)
            q=rand(1,1);  %重新选择一个概率点
            flag=0;
            ph=0;
            for ii=2:ymax-1
                if (flag==1)
                    break
                end
                for j=2:xmax-1
                    if (flag==1)
                        break
                    end
                    if (p(ii,j)>0)
                        pq=ph;
                        ph=pq+p(ii,j);
                        if ((q>pq)&&(q<=ph))
                           if ((ymax-ii+1)>require_length) || (j<=3) || (j>=xmax-3)
                               flag=1;
                               require=1;
                               break
                           else
                               fracture_cycle(ii,j)=1;
                               fracture_t_cycle(ii,j)=t;
                                L_v=L_v+1;
                                flag=1;
                                require=1;
                                %找根点
                                if (fracture_cycle(ii+1,j)==1)
                                    point_value(ii+1,j)=fracture_kic_cycle(ii+1,j);
                                else
                                    point_value(ii+1,j)=1e-10;
                                end
                                if (fracture_cycle(ii-1,j)==1)
                                    point_value(ii-1,j)=fracture_kic_cycle(ii-1,j);
                                else
                                    point_value(ii-1,j)=1e-10;
                                end
                                if (fracture_cycle(ii,j+1)==1)
                                    point_value(ii,j+1)=fracture_kic_cycle(ii,j+1);
                                else
                                    point_value(ii,j+1)=1e-10;
                                end
                                if (fracture_cycle(ii,j-1)==1)
                                    point_value(ii,j-1)=fracture_kic_cycle(ii,j-1);
                                else
                                    point_value(ii,j-1)=1e-10;
                                end
                                if ((point_value(ii+1,j)>=point_value(ii,j+1))&&(point_value(ii+1,j)>=point_value(ii,j-1))&&(point_value(ii+1,j)>=point_value(ii-1,j)))
                                   fracture_kic_cycle(ii,j)=fracture_kic_cycle(ii+1,j)-gama*fracture_keq(ii,j);
                                   if NF_fracture_cycle(ii,j)==1
                                      [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                      fracture_cycle(ii,j)=2;
                                      % 天然裂缝水平
                                      if NF_fracture_cycle(ii,j-1)==1 || NF_fracture_cycle(ii,j+1)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1   % 向左循环
                                              if NF_fracture_cycle(cycle_i,cycle_j-1)==1 && fracture_cycle(cycle_i,cycle_j-1)==0
                                                 fracture_cycle(cycle_i,cycle_j-1)=2;
                                                 fracture_t_cycle(cycle_i,cycle_j-1)=t;
                                                 L_v=L_v+1;
                                                 fracture_kic_cycle(cycle_i,cycle_j-1)=fracture_kic_cycle(ii,j);
                                                 [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                 cycle_i=ii;
                                                 cycle_j=cycle_j-1;
                                              else
                                                 nf_cycle=0;
                                                 fracture_cycle(cycle_i,cycle_j)=1;
                                              end
                                         end
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1   % 向右循环
                                             if NF_fracture_cycle(cycle_i,cycle_j+1)==1 && fracture_cycle(cycle_i,cycle_j+1)==0
                                                fracture_cycle(cycle_i,cycle_j+1)=2;
                                                fracture_t_cycle(cycle_i,cycle_j+1)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i,cycle_j+1)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                cycle_i=cycle_i;
                                                cycle_j=cycle_j+1;
                                             else
                                                nf_cycle=0;
                                                fracture_cycle(cycle_i,cycle_j)=1;
                                             end
                                         end
                                      end
                                      % 天然裂缝垂直
                                      if NF_fracture_cycle(ii-1,j)==1 || NF_fracture_cycle(ii+1,j)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1   % 向shang循环
                                               if NF_fracture_cycle(cycle_i-1,cycle_j)==1 && fracture_cycle(cycle_i-1,cycle_j)==0
                                                  fracture_cycle(cycle_i-1,cycle_j)=2;
                                                  fracture_t_cycle(cycle_i-1,cycle_j)=t;
                                                  L_v=L_v+1;
                                                  fracture_kic_cycle(cycle_i-1,cycle_j)=fracture_kic_cycle(ii,j);
                                                  [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                  cycle_i=cycle_i-1;
                                                  cycle_j=cycle_j;
                                               else
                                                  nf_cycle=0;
                                                  fracture_cycle(cycle_i,cycle_j)=1;
                                               end
                                         end
                                      end
                                      % 天然裂缝斜向上
                                      if NF_fracture_cycle(ii-1,j+1)==1 || NF_fracture_cycle(ii+1,j-1)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1
                                             if NF_fracture_cycle(cycle_i-1,cycle_j+1)==1 && fracture_cycle(cycle_i-1,cycle_j+1)==0
                                                fracture_cycle(cycle_i-1,cycle_j)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                fracture_cycle(cycle_i-1,cycle_j+1)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j+1)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j+1)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                cycle_i=cycle_i-1;
                                                cycle_j=cycle_j+1;
                                             else
                                                nf_cycle=0;
                                                fracture_cycle(cycle_i,cycle_j)=1;
                                             end
                                         end
                                      end
                                      % 天然裂缝斜向下
                                      if NF_fracture_cycle(ii-1,j-1)==1 || NF_fracture_cycle(ii+1,j+1)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1
                                             if NF_fracture_cycle(cycle_i-1,cycle_j-1)==1 && fracture_cycle(cycle_i-1,cycle_j-1)==0
                                                fracture_cycle(cycle_i-1,cycle_j)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                fracture_cycle(cycle_i-1,cycle_j-1)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j-1)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j-1)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                cycle_i=cycle_i-1;
                                                cycle_j=cycle_j-1;
                                             else
                                                nf_cycle=0;
                                                fracture_cycle(cycle_i,cycle_j)=1;
                                             end
                                         end
                                      end
                                   end
                                end
                                if ((point_value(ii-1,j)>=point_value(ii,j+1))&&(point_value(ii-1,j)>=point_value(ii,j-1))&&(point_value(ii-1,j)>=point_value(ii+1,j)))
                                   fracture_kic_cycle(ii,j)=fracture_kic_cycle(ii-1,j)-gama*fracture_keq(ii,j);
                                   if NF_fracture_cycle(ii,j)==1
                                      [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                      fracture_cycle(ii,j)=2;
                                      % 天然裂缝水平
                                      if NF_fracture_cycle(ii,j-1)==1 || NF_fracture_cycle(ii,j+1)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1   % 向左循环
                                              if NF_fracture_cycle(cycle_i,cycle_j-1)==1 && fracture_cycle(cycle_i,cycle_j-1)==0
                                                 fracture_cycle(cycle_i,cycle_j-1)=2;
                                                 fracture_t_cycle(cycle_i,cycle_j-1)=t;
                                                 L_v=L_v+1;
                                                 fracture_kic_cycle(cycle_i,cycle_j-1)=fracture_kic_cycle(ii,j);
                                                 [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                 cycle_i=ii;
                                                 cycle_j=cycle_j-1;
                                              else
                                                 nf_cycle=0;
                                                 fracture_cycle(cycle_i,cycle_j)=1;
                                              end
                                         end
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1   % 向右循环
                                             if NF_fracture_cycle(cycle_i,cycle_j+1)==1 && fracture_cycle(cycle_i,cycle_j+1)==0
                                                fracture_cycle(cycle_i,cycle_j+1)=2;
                                                fracture_t_cycle(cycle_i,cycle_j+1)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i,cycle_j+1)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                cycle_i=cycle_i;
                                                cycle_j=cycle_j+1;
                                             else
                                                nf_cycle=0;
                                                fracture_cycle(cycle_i,cycle_j)=1;
                                             end
                                         end
                                      end
                                      % 天然裂缝垂直
                                      if NF_fracture_cycle(ii-1,j)==1 || NF_fracture_cycle(ii+1,j)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1   % 向shang循环
                                               if NF_fracture_cycle(cycle_i-1,cycle_j)==1 && fracture_cycle(cycle_i-1,cycle_j)==0
                                                  fracture_cycle(cycle_i-1,cycle_j)=2;
                                                  fracture_t_cycle(cycle_i-1,cycle_j)=t;
                                                  L_v=L_v+1;
                                                  fracture_kic_cycle(cycle_i-1,cycle_j)=fracture_kic_cycle(ii,j);
                                                  [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                  cycle_i=cycle_i-1;
                                                  cycle_j=cycle_j;
                                               else
                                                  nf_cycle=0;
                                                  fracture_cycle(cycle_i,cycle_j)=1;
                                               end
                                         end
                                      end
                                      % 天然裂缝斜向上
                                      if NF_fracture_cycle(ii-1,j+1)==1 || NF_fracture_cycle(ii+1,j-1)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1
                                             if NF_fracture_cycle(cycle_i-1,cycle_j+1)==1 && fracture_cycle(cycle_i-1,cycle_j+1)==0
                                                fracture_cycle(cycle_i-1,cycle_j)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                fracture_cycle(cycle_i-1,cycle_j+1)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j+1)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j+1)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                cycle_i=cycle_i-1;
                                                cycle_j=cycle_j+1;
                                             else
                                                nf_cycle=0;
                                                fracture_cycle(cycle_i,cycle_j)=1;
                                             end
                                         end
                                      end
                                      % 天然裂缝斜向下
                                      if NF_fracture_cycle(ii-1,j-1)==1 || NF_fracture_cycle(ii+1,j+1)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1
                                             if NF_fracture_cycle(cycle_i-1,cycle_j-1)==1 && fracture_cycle(cycle_i-1,cycle_j-1)==0
                                                fracture_cycle(cycle_i-1,cycle_j)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                fracture_cycle(cycle_i-1,cycle_j-1)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j-1)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j-1)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                cycle_i=cycle_i-1;
                                                cycle_j=cycle_j-1;
                                             else
                                                nf_cycle=0;
                                                fracture_cycle(cycle_i,cycle_j)=1;
                                             end
                                         end
                                      end
                                   end
                                end
                                if ((point_value(ii,j+1)>=point_value(ii+1,j))&&(point_value(ii,j+1)>=point_value(ii-1,j))&&(point_value(ii,j+1)>=point_value(ii,j-1)))
                                   fracture_kic_cycle(ii,j)=fracture_kic_cycle(ii,j+1)-gama*fracture_keq(ii,j);
                                   if NF_fracture_cycle(ii,j)==1
                                      [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                      fracture_cycle(ii,j)=2;
                                      % 天然裂缝水平
                                      if NF_fracture_cycle(ii,j-1)==1 || NF_fracture_cycle(ii,j+1)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1   % 向左循环
                                              if NF_fracture_cycle(cycle_i,cycle_j-1)==1 && fracture_cycle(cycle_i,cycle_j-1)==0
                                                 fracture_cycle(cycle_i,cycle_j-1)=2;
                                                 fracture_t_cycle(cycle_i,cycle_j-1)=t;
                                                 L_v=L_v+1;
                                                 fracture_kic_cycle(cycle_i,cycle_j-1)=fracture_kic_cycle(ii,j);
                                                 [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                 cycle_i=ii;
                                                 cycle_j=cycle_j-1;
                                              else
                                                 nf_cycle=0;
                                                 fracture_cycle(cycle_i,cycle_j)=1;
                                              end
                                         end
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1   % 向右循环
                                             if NF_fracture_cycle(cycle_i,cycle_j+1)==1 && fracture_cycle(cycle_i,cycle_j+1)==0
                                                fracture_cycle(cycle_i,cycle_j+1)=2;
                                                fracture_t_cycle(cycle_i,cycle_j+1)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i,cycle_j+1)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                cycle_i=cycle_i;
                                                cycle_j=cycle_j+1;
                                             else
                                                nf_cycle=0;
                                                fracture_cycle(cycle_i,cycle_j)=1;
                                             end
                                         end
                                      end
                                      % 天然裂缝垂直
                                      if NF_fracture_cycle(ii-1,j)==1 || NF_fracture_cycle(ii+1,j)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1   % 向shang循环
                                               if NF_fracture_cycle(cycle_i-1,cycle_j)==1 && fracture_cycle(cycle_i-1,cycle_j)==0
                                                  fracture_cycle(cycle_i-1,cycle_j)=2;
                                                  fracture_t_cycle(cycle_i-1,cycle_j)=t;
                                                  L_v=L_v+1;
                                                  fracture_kic_cycle(cycle_i-1,cycle_j)=fracture_kic_cycle(ii,j);
                                                  [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                  cycle_i=cycle_i-1;
                                                  cycle_j=cycle_j;
                                               else
                                                  nf_cycle=0;
                                                  fracture_cycle(cycle_i,cycle_j)=1;
                                               end
                                         end
                                      end
                                      % 天然裂缝斜向上
                                      if NF_fracture_cycle(ii-1,j+1)==1 || NF_fracture_cycle(ii+1,j-1)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1
                                             if NF_fracture_cycle(cycle_i-1,cycle_j+1)==1 && fracture_cycle(cycle_i-1,cycle_j+1)==0
                                                fracture_cycle(cycle_i-1,cycle_j)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                fracture_cycle(cycle_i-1,cycle_j+1)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j+1)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j+1)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                cycle_i=cycle_i-1;
                                                cycle_j=cycle_j+1;
                                             else
                                                nf_cycle=0;
                                                fracture_cycle(cycle_i,cycle_j)=1;
                                             end
                                         end
                                      end
                                      % 天然裂缝斜向下
                                      if NF_fracture_cycle(ii-1,j-1)==1 || NF_fracture_cycle(ii+1,j+1)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1
                                             if NF_fracture_cycle(cycle_i-1,cycle_j-1)==1 && fracture_cycle(cycle_i-1,cycle_j-1)==0
                                                fracture_cycle(cycle_i-1,cycle_j)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                fracture_cycle(cycle_i-1,cycle_j-1)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j-1)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j-1)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                cycle_i=cycle_i-1;
                                                cycle_j=cycle_j-1;
                                             else
                                                nf_cycle=0;
                                                fracture_cycle(cycle_i,cycle_j)=1;
                                             end
                                         end
                                      end
                                   end
                                end
                                if ((point_value(ii,j-1)>=point_value(ii+1,j))&&(point_value(ii,j-1)>=point_value(ii-1,j))&&(point_value(ii,j-1)>=point_value(ii,j+1)))
                                   fracture_kic_cycle(ii,j)=fracture_kic_cycle(ii,j-1)-gama*fracture_keq(ii,j);
                                   if NF_fracture_cycle(ii,j)==1
                                      [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                      fracture_cycle(ii,j)=2;
                                      % 天然裂缝水平
                                      if NF_fracture_cycle(ii,j-1)==1 || NF_fracture_cycle(ii,j+1)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1   % 向左循环
                                              if NF_fracture_cycle(cycle_i,cycle_j-1)==1 && fracture_cycle(cycle_i,cycle_j-1)==0
                                                 fracture_cycle(cycle_i,cycle_j-1)=2;
                                                 fracture_t_cycle(cycle_i,cycle_j-1)=t;
                                                 L_v=L_v+1;
                                                 fracture_kic_cycle(cycle_i,cycle_j-1)=fracture_kic_cycle(ii,j);
                                                 [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                 cycle_i=ii;
                                                 cycle_j=cycle_j-1;
                                              else
                                                 nf_cycle=0;
                                                 fracture_cycle(cycle_i,cycle_j)=1;
                                              end
                                         end
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1   % 向右循环
                                             if NF_fracture_cycle(cycle_i,cycle_j+1)==1 && fracture_cycle(cycle_i,cycle_j+1)==0
                                                fracture_cycle(cycle_i,cycle_j+1)=2;
                                                fracture_t_cycle(cycle_i,cycle_j+1)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i,cycle_j+1)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                cycle_i=cycle_i;
                                                cycle_j=cycle_j+1;
                                             else
                                                nf_cycle=0;
                                                fracture_cycle(cycle_i,cycle_j)=1;
                                             end
                                         end
                                      end
                                      % 天然裂缝垂直
                                      if NF_fracture_cycle(ii-1,j)==1 || NF_fracture_cycle(ii+1,j)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1   % 向shang循环
                                               if NF_fracture_cycle(cycle_i-1,cycle_j)==1 && fracture_cycle(cycle_i-1,cycle_j)==0
                                                  fracture_cycle(cycle_i-1,cycle_j)=2;
                                                  fracture_t_cycle(cycle_i-1,cycle_j)=t;
                                                  L_v=L_v+1;
                                                  fracture_kic_cycle(cycle_i-1,cycle_j)=fracture_kic_cycle(ii,j);
                                                  [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                  cycle_i=cycle_i-1;
                                                  cycle_j=cycle_j;
                                               else
                                                  nf_cycle=0;
                                                  fracture_cycle(cycle_i,cycle_j)=1;
                                               end
                                         end
                                      end
                                      % 天然裂缝斜向上
                                      if NF_fracture_cycle(ii-1,j+1)==1 || NF_fracture_cycle(ii+1,j-1)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1
                                             if NF_fracture_cycle(cycle_i-1,cycle_j+1)==1 && fracture_cycle(cycle_i-1,cycle_j+1)==0
                                                fracture_cycle(cycle_i-1,cycle_j)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                fracture_cycle(cycle_i-1,cycle_j+1)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j+1)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j+1)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                cycle_i=cycle_i-1;
                                                cycle_j=cycle_j+1;
                                             else
                                                nf_cycle=0;
                                                fracture_cycle(cycle_i,cycle_j)=1;
                                             end
                                         end
                                      end
                                      % 天然裂缝斜向下
                                      if NF_fracture_cycle(ii-1,j-1)==1 || NF_fracture_cycle(ii+1,j+1)==1
                                         cycle_i=ii;
                                         cycle_j=j;
                                         nf_cycle=1;
                                         while nf_cycle==1
                                             if NF_fracture_cycle(cycle_i-1,cycle_j-1)==1 && fracture_cycle(cycle_i-1,cycle_j-1)==0
                                                fracture_cycle(cycle_i-1,cycle_j)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                fracture_cycle(cycle_i-1,cycle_j-1)=2;
                                                fracture_t_cycle(cycle_i-1,cycle_j-1)=t;
                                                L_v=L_v+1;
                                                fracture_kic_cycle(cycle_i-1,cycle_j-1)=fracture_kic_cycle(ii,j);
                                                [fracture_kic_cycle] = function_update(fracture_cycle,fracture_kic_cycle);
                                                cycle_i=cycle_i-1;
                                                cycle_j=cycle_j-1;
                                             else
                                                nf_cycle=0;
                                                fracture_cycle(cycle_i,cycle_j)=1;
                                             end
                                         end
                                      end
                                   end
                                end
                           end
                        end
                    end
                end
            end
     end
end
