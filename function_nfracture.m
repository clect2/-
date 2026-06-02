function [ sec_crack,sec_field ] = function_nfracture( sec_crack,sec_field,R )
    % 进行下一步裂缝计算
    [ymax,xmax,perf_N]=size(sec_crack);
    for k=1:perf_N
    % 求扩展概率
        crack=sec_crack(:,:,k);
        field=sec_field(:,:,k);
        % 取概率
        P=zeros(ymax,xmax);
        sum_P=0;
        for i=2:ymax-1
            for j=2:xmax-1
                if crack(i,j)==1
                   if crack(i-1,j)==0 && field(i-1,j)-field(i,j)>0.5
                      P(i-1,j)=(field(i-1,j)-field(i,j))^R*1.3;
                      sum_P=sum_P+P(i-1,j);
                   end
                   if crack(i+1,j)==0 && field(i+1,j)-field(i,j)>0.5
                      P(i+1,j)=(field(i+1,j)-field(i,j))^R;
                      sum_P=sum_P+P(i+1,j);
                   end
                   if crack(i,j-1)==0 && field(i,j-1)-field(i,j)>0.5
                      P(i,j-1)=(field(i,j-1)-field(i,j))^R;
                      sum_P=sum_P+P(i,j-1);
                   end
                   if crack(i,j+1)==0 && field(i,j+1)-field(i,j)>0.5
                      P(i,j+1)=(field(i,j+1)-field(i,j))^R;
                      sum_P=sum_P+P(i,j+1);
                   end
                end
            end
        end
        % 统计数据
        for i=1:ymax
            for j=1:xmax
                if P(i,j)>0
                   P(i,j)=P(i,j)/sum_P;
                end
            end
        end
        % 依据概率求取下一个目标点
        point_value=zeros(ymax,xmax);
        Q=rand(1,1);
        flag=0;
        ph=0;
        for i=2:ymax-1
            if flag==1
               break
            end
            for j=2:xmax-1
                if flag==1
                   break
                end
                if P(i,j)>0
                   pq=ph;
                   ph=pq+P(i,j);
                   if Q>pq && Q<=ph
                      if j<=3 || j>=(xmax-3)
                         flag=1;
                         break
                      else
                         crack(i,j)=1;
                         flag=1;
                         % 找根点
                         if crack(i+1,j)==1
                            point_value(i+1,j)=field(i+1,j);
                         else
                            point_value(i+1,j)=1e-10;
                         end
                         if crack(i-1,j)==1
                            point_value(i-1,j)=field(i-1,j);
                         else
                            point_value(i-1,j)=1e-10;
                         end
                         if crack(i,j+1)==1
                            point_value(i,j+1)=field(i,j+1);
                         else
                            point_value(i,j+1)=1e-10;
                         end
                         if crack(i,j-1)==1
                            point_value(i,j-1)=field(i,j-1);
                         else
                            point_value(i,j-1)=1e-10;
                         end
                         if point_value(i+1,j)>=point_value(i-1,j) && point_value(i+1,j)>=point_value(i,j+1) && point_value(i+1,j)>=point_value(i,j-1)
                            field(i,j)=field(i+1,j)+0.05;
                         end
                         if point_value(i-1,j)>=point_value(i+1,j) && point_value(i-1,j)>=point_value(i,j+1) && point_value(i-1,j)>=point_value(i,j-1)
                            field(i,j)=field(i-1,j)+0.05;
                         end
                         if point_value(i,j+1)>=point_value(i+1,j) && point_value(i,j+1)>=point_value(i-1,j) && point_value(i,j+1)>=point_value(i,j-1)
                            field(i,j)=field(i,j+1)+0.05;
                         end
                         if point_value(i,j-1)>=point_value(i+1,j) && point_value(i,j-1)>=point_value(i-1,j) && point_value(i,j-1)>=point_value(i,j+1)
                            field(i,j)=field(i,j-1)+0.05;
                         end
                      end
                   end
                end
            end
        end
        % 放位置
        sec_crack(:,:,k)=crack;
        sec_field(:,:,k)=field;
    end 
end

