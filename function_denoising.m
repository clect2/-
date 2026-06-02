function [ A ] = function_denoising( crack,xmax,ymax )
%FUNCTION_DENOISING 此处显示有关此函数的摘要
%   裂缝简化
fracture=zeros(ymax,xmax);
for i=1:ymax
    for j=1:xmax
        if crack(i,j)>=1
           fracture(i,j)=1;
        end
    end
end
A=zeros(ymax,xmax);

%逐步搜索法
A(ymax,:)=fracture(ymax,:);
connection_value=zeros(ymax,xmax);
for i=1:ymax
    for j=1:xmax
        if (A(i,j)==1)
            connection_value(i,j)=1;
        end
    end
end
t=0;
m=1;
while (m>0)
    t=t+1;
    m=0;
    for i=1:ymax
        for j=1:xmax
            if (connection_value(i,j)==t)
                if (i-1>=1)
                    if (fracture(i-1,j)==1)&&(connection_value(i-1,j)==0)
                        connection_value(i-1,j)=connection_value(i,j)+1;
                        m=m+1;
                    end
                end
                if (i+1<=ymax)
                    if (fracture(i+1,j)==1)&&(connection_value(i+1,j)==0)
                        connection_value(i+1,j)=connection_value(i,j)+1;
                        m=m+1;
                    end
                end
                if (j-1>=1)
                    if (fracture(i,j-1)==1)&&(connection_value(i,j-1)==0)
                        connection_value(i,j-1)=connection_value(i,j)+1;
                        m=m+1;
                    end
                end
                if (j+1<=xmax)
                    if (fracture(i,j+1)==1)&&(connection_value(i,j+1)==0)
                        connection_value(i,j+1)=connection_value(i,j)+1;
                        m=m+1;
                    end
                end
                if (m==0)
                    x=j;
                    y=i;
                end
            end
        end
    end
    
end
fracture_line=t;
A(y,x)=1;
%找主干

while (t>1)
    flag=0;
    if (y+1<=ymax)&&(flag==0)
        if (connection_value(y+1,x)==(t-1))
            A(y+1,x)=1;
            y=y+1;
            t=t-1;
            flag=1;
        end
    end
    if (y-1>=1)&&(flag==0)
        if (connection_value(y-1,x)==(t-1))
            A(y-1,x)=1;
            y=y-1;
            t=t-1;
            flag=1;
        end
    end
    if (x-1>=1)&&(flag==0)
        if (connection_value(y,x-1)==(t-1))
            A(y,x-1)=1;
            x=x-1;
            t=t-1;
            flag=1;
        end
    end
    if (x+1<=xmax)&&(flag==0)
        if (connection_value(y,x+1)==(t-1))
            A(y,x+1)=1;
            x=x+1;
            t=t-1;
%             flag=1;
        end
    end
end


%xuanhuan
while (fracture_line>=10)   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 细化程度，越大越细化
    connection_value=zeros(ymax,xmax);
    for i=1:ymax
        for j=1:xmax
            if (A(i,j)==1)
                connection_value(i,j)=1;
            end
        end
    end

    judge=1;
    t=1;
    while (judge>0)
        judge=0;
        for i=ymax:-1:1
            for j=1:xmax
                if (connection_value(i,j)==t)
                    if (i-1>=1)&&(fracture(i-1,j)==1)
                        if (connection_value(i-1,j)==0)
                            connection_value(i-1,j)=connection_value(i,j)+1;
                        end
                    end
                    if (i+1<=ymax)&&(fracture(i+1,j)==1)
                        if (connection_value(i+1,j)==0)
                            connection_value(i+1,j)=connection_value(i,j)+1;
                        end
                    end
                    if (j-1>=1)&&(fracture(i,j-1)==1)
                        if (connection_value(i,j-1)==0)
                            connection_value(i,j-1)=connection_value(i,j)+1;
                        end
                    end
                    if (j+1<=xmax)&&(fracture(i,j+1)==1)
                        if (connection_value(i,j+1)==0)
                            connection_value(i,j+1)=connection_value(i,j)+1;
                        end
                    end
                end
            end
        end
        t=t+1;
        for i=1:ymax
            for j=1:xmax
                if (fracture(i,j)==1)&&(connection_value(i,j)==0)
                    judge=judge+1;
                end
            end
        end
    end

    x=0;
    y=0;
    t=0;
    for i=1:ymax
        for j=1:xmax
            if (connection_value(i,j)>1)
                if (connection_value(i,j)>t)
                    t=connection_value(i,j);
                    y=i;
                    x=j;
                end
            end
        end
    end
    fracture_line=t;
    
    while (t>1)
        flag=0;
        if (x-1>=1)&&(flag==0)
            if (connection_value(y,x-1)==(t-1))
                A(y,x-1)=1;
                x=x-1;
                t=t-1;
                flag=1;
            end
        end
        if (x+1<=xmax)&&(flag==0)
            if (connection_value(y,x+1)==(t-1))
                A(y,x+1)=1;
                x=x+1;
                t=t-1;
                flag=1;
            end
        end
        if (y+1<=ymax)&&(flag==0)
            if (connection_value(y+1,x)==(t-1))
                A(y+1,x)=1;
                y=y+1;
                t=t-1;
                flag=1;
            end
        end
        if (y-1>=1)&&(flag==0)
            if (connection_value(y-1,x)==(t-1))
                A(y-1,x)=1;
                y=y-1;
                t=t-1;
                flag=1;
            end
        end
    end
end


end

