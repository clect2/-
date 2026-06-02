function [all_act_fracture] = function_act_fractureplot(all_act_fracture, Perforation_Data,All_NF,CONTROL5,reservoir_data)
%FUNCTION_FRACTUREPLOT 此处显示有关此函数的摘要
%   此处显示详细说明
    reservoiring_data=fieldnames(reservoir_data);
    dx=reservoir_data.(reservoiring_data{3});        %% X方向网格步长
    dy=reservoir_data.(reservoiring_data{4});        %% Y方向网格步长

    num_act_fracture=length(all_act_fracture);
    if CONTROL5==1
for i=1:num_act_fracture
    act_fracture_i=all_act_fracture{i};
    [ymax,xmax]=size(act_fracture_i);
    figure;
    title(['第 ' num2str(i) ,' 段裂缝反演形态']);
    axis equal
    axis([0 xmax*dx 0 ymax*dy])

%   定义颜色映射规则
    color_map = containers.Map([ 1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28], ...
{'b', 'b', 'b', 'b','b', 'b', 'b', 'b','b', 'b', 'b', 'b','b', 'b', 'b', 'b','b', 'b', 'b', 'b','b', 'b', 'b', 'b','b', 'b', 'b', 'b'});  % 1-黑色，2-蓝色，3-红色，4-绿色，循环这4种颜色

    for ii=1:ymax-1
        for j=1:xmax-1
            if (act_fracture_i(ii,j)>=1)
%   根据 act_fracture_i(i,j) 的值选择颜色
            value = act_fracture_i(ii,j);
            if isKey(color_map, value)
                line_color = color_map(value);
            else
                line_color = 'b'; % 默认颜色为黑色
            end

%   调整坐标点
            x_pos = j * dx;
            y_pos = (ymax+1-ii) * dy;
            x_pos_right = (j+1) * dx;
            y_pos_down = (ymax+1-(ii+1)) * dy;
            y_pos_up = (ymax+1-(ii-1)) * dy;

                if (act_fracture_i(ii,j+1)>=1) % 右侧
                    line([x_pos x_pos_right], [y_pos y_pos], 'LineStyle','-','Color',line_color,'LineWidth',0.1)
                    hold on
                end
                if (act_fracture_i(ii+1,j+1)>=1) % 右下侧
                    line([x_pos x_pos_right], [y_pos y_pos_down],'LineStyle','-','Color',line_color,'LineWidth',0.1)
                    hold on
                end
                if (act_fracture_i(ii+1,j)>=1) % 下侧
                    line([x_pos x_pos], [y_pos y_pos_down],'LineStyle','-','Color',line_color,'LineWidth',0.1)
                    hold on
                end
                if (act_fracture_i(ii-1,j+1)>=1) % 左下侧
                    line([x_pos x_pos_right], [y_pos y_pos_up],'LineStyle','-','Color',line_color,'LineWidth',0.1)
                    hold on
                end
            end
        end
    end
   xlabel('裂缝带宽/m');
   ylabel('裂缝缝长/m');
% %  射孔位置（井筒）标记
%    Y=ymax*dy/2;
%    row_Y = act_fracture_i(Y, :); % 提取第 Y 行的数据
%    non_zero_cols = find(row_Y ~= 0); % 找到非零值的列索引
% 
% % 对应的坐标 (行号固定为 Y，列号为非零值的列索引)
% x_coords = non_zero_cols; % 列索引
% y_coords = Y * ones(size(x_coords)); % 行号固定为 Y
% 
% % 用红点标记非零值的位置
% plot(x_coords, y_coords, 'ro', 'MarkerSize', 2, 'LineWidth', 1.5);
% 
% % 将红点用线连接起来
% plot(x_coords, y_coords, 'r-', 'LineWidth', 1.5);
% hold on
%% 射孔位置（井筒）标记
   x=Perforation_Data(i,3:2:end);
   y=Perforation_Data(i,4:2:end);
   xx=reshape(x',1,[]);
   yy=reshape(y',1,[]);
   X=xx(~isnan(xx));
   Y=yy(~isnan(yy));
   points=zeros(Perforation_Data(i,2),2);
   xmax_ex=100;
   for ii=1:Perforation_Data(i,2)
       XX=ymax*dy/2+Y(1,ii);                                                  % 射孔点X坐标
       YY=xmax_ex/2+X(1,1)-X(1,ii);                                                   % 射孔点Y坐标
   points(ii,:)=[XX,YY];
   end
   %points=[200 50;220 60;230 70;240 80;250 90;260 100;270 110;280 120;290 130];
   marker_size=3;                                                          % 调整点的大小
   for jj=1:size(points,1)
       plot(points(jj,2),points(jj,1),'ro','MarkerFaceColor','r','MarkerSize',marker_size);
       %text(points(i,2),points(i,1),sprintf('(%d,%d)',points(i,2),points(i,1)),'VerticalAlignment','bottom','HorizontalAlignment','right');
   end
   plot(points(:, 2), points(:, 1), 'r-', 'LineWidth', 1.5);
   hold on
 % 边框
 % 边界点的坐标
 x = [0, xmax*dx, xmax*dx, 0, 0]; % x 坐标 (A -> B -> C -> D -> A)
 y = [0, 0, ymax*dy, ymax*dy, 0]; % y 坐标 (A -> B -> C -> D -> A)
 plot(x, y, 'k-', 'LineWidth', 0.5);
%  line([0, 0], [ymax, 0], 'Color', 'k', 'LineWidth', 0.5); % 左边界
%  line([0, xmax], [ymax, xmax], 'Color', 'k', 'LineWidth', 0.5); % 右边界
%  line([0, 0], [0,xmax], 'Color', 'k', 'LineWidth', 0.5); % 下边界
%  line([ymax, 0], [ymax, xmax], 'Color', 'k', 'LineWidth',0.5); % 上边界
 %% 定义保存路径和文件名
    % 获取当前脚本所在的完整路径
    currentFile = mfilename('fullpath');
    currentFolder = fileparts(currentFile); % 获取不含文件名的路径
    % 定义输出文件夹的相对路径
    savePath = fullfile(currentFolder, 'OUT_propagate'); % 输出文件的完整路径
    basefileName = ['第 ' num2str(i) ,' 段裂缝反演形态']; % 文件名
    fileExtension = '.jpg'; % 文件扩展名
    fileName = [basefileName fileExtension];
    fullPath = fullfile(savePath, fileName); % 合并路径和文件名
 % 保存图像到指定位置
    saveas(gcf, fullPath); 
end
    elseif CONTROL5==2
for i=1:num_act_fracture
    act_fracture_i=all_act_fracture{i};
    [ymax,xmax]=size(act_fracture_i);
    figure;
    title(['第 ' num2str(i) ,' 段裂缝反演形态']);
    axis equal
    axis([0 xmax*dx 0 ymax*dy])

%   定义颜色映射规则
    color_map = containers.Map([ 1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28], ...
{'k', 'm', 'b', 'g','k', 'm', 'b', 'g','k', 'm', 'b', 'g','k', 'm', 'b', 'g','k', 'm', 'b', 'g','k', 'm', 'b', 'g','k', 'm', 'b', 'g'});  % 1-黑色，2-蓝色，3-红色，4-绿色，循环这4种颜色

    for ii=1:ymax-1
        for j=1:xmax-1
            if (act_fracture_i(ii,j)>=1)
%   根据 act_fracture_i(i,j) 的值选择颜色
            value = act_fracture_i(ii,j);
            if isKey(color_map, value)
                line_color = color_map(value);
            else
                line_color = 'k'; % 默认颜色为黑色
            end
%   调整坐标点
                x_pos = j * dx;
                y_pos = (ymax+1-ii) * dy;
                x_pos_right = (j+1) * dx;
                y_pos_down = (ymax+1-(ii+1)) * dy;
                y_pos_up = (ymax+1-(ii-1)) * dy;

                if (act_fracture_i(ii,j+1)>=1) % 右侧
                    line([x_pos x_pos_right], [y_pos y_pos], 'LineStyle','-','Color',line_color,'LineWidth',0.1)
                    hold on
                end
                if (act_fracture_i(ii+1,j+1)>=1) % 右下侧
                    line([x_pos x_pos_right], [y_pos y_pos_down], 'LineStyle','-','Color',line_color,'LineWidth',0.1)
                    hold on
                end
                if (act_fracture_i(ii+1,j)>=1) % 下侧
                    line([x_pos x_pos], [y_pos y_pos_down], 'LineStyle','-','Color',line_color,'LineWidth',0.1)
                    hold on
                end
                if (act_fracture_i(ii-1,j+1)>=1) % 左下侧
                    line([x_pos x_pos_right], [y_pos y_pos_up], 'LineStyle','-','Color',line_color,'LineWidth',0.1)
                    hold on
                end
            end
        end
    end
   xlabel('裂缝带宽/m');
   ylabel('裂缝缝长/m');
%% 射孔位置（井筒）标记
   x=Perforation_Data(i,3:2:end);
   y=Perforation_Data(i,4:2:end);
   xx=reshape(x',1,[]);
   yy=reshape(y',1,[]);
   X=xx(~isnan(xx));
   Y=yy(~isnan(yy));
   points=zeros(Perforation_Data(i,2),2);
   xmax_ex=100;
   for ii=1:Perforation_Data(i,2)
       XX=ymax*dy/2+Y(1,ii);                                                  % 射孔点X坐标
       YY=xmax_ex/2+X(1,1)-X(1,ii);                                                   % 射孔点Y坐标
   points(ii,:)=[XX,YY];
   end
   %points=[200 50;220 60;230 70;240 80;250 90;260 100;270 110;280 120;290 130];
   marker_size=3;                                                          % 调整点的大小
   for jj=1:size(points,1)
       plot(points(jj,2),points(jj,1),'ro','MarkerFaceColor','r','MarkerSize',marker_size);
       %text(points(i,2),points(i,1),sprintf('(%d,%d)',points(i,2),points(i,1)),'VerticalAlignment','bottom','HorizontalAlignment','right');
   end
   plot(points(:, 2), points(:, 1), 'r-', 'LineWidth', 1.5);
   hold on

% 天然裂缝作图
%    all_NF_fracture=All_NF{i};
%     for iii=1:ymax-1
%         for jj=1:xmax-1
%             if (all_NF_fracture(iii,jj)==1)
% % 计算缩放后的坐标位置
%             x_pos = jj * dx;
%             y_pos = (ymax+1-iii) * dy;
%             x_pos_right = (jj+1) * dx;
%             y_pos_down = (ymax+1-(iii+1)) * dy;
%             y_pos_up = (ymax+1-(iii-1)) * dy;
%     
%                 if (all_NF_fracture(iii,jj+1) == 1) % 右侧
%                     line([x_pos x_pos_right], [y_pos y_pos], 'LineStyle', '-', 'Color', 'k', 'LineWidth', 0.1)
%                     hold on
%                 end
%                 if (all_NF_fracture(iii+1,jj+1) == 1) % 右下侧
%                     line([x_pos x_pos_right], [y_pos y_pos_down], 'LineStyle', '-', 'Color', 'k', 'LineWidth', 0.1)
%                     hold on
%                 end
%                 if (all_NF_fracture(iii+1,jj) == 1) % 下侧
%                     line([x_pos x_pos], [y_pos y_pos_down], 'LineStyle', '-', 'Color', 'k', 'LineWidth', 0.1)
%                     hold on
%                 end
%                 if (all_NF_fracture(iii-1,jj+1) == 1) % 左下侧
%                     line([x_pos x_pos_right], [y_pos y_pos_up], 'LineStyle', '-', 'Color', 'k', 'LineWidth', 0.1)
%                     hold on
%                 end
%             end
%         end
%     end
% 天然裂缝作图
all_NF_fracture = All_NF{i};

% 天然裂缝矩阵自己的尺寸
[nf_ymax, nf_xmax] = size(all_NF_fracture);

% 防止人工裂缝矩阵和天然裂缝矩阵尺寸不一致
plot_ymax = min(ymax, nf_ymax);
plot_xmax = min(xmax, nf_xmax);

for iii = 2:plot_ymax-1
    for jj = 1:plot_xmax-1

        if all_NF_fracture(iii,jj) == 1

            % 计算缩放后的坐标位置
            x_pos       = jj * dx;
            y_pos       = (ymax + 1 - iii) * dy;
            x_pos_right = (jj + 1) * dx;
            y_pos_down  = (ymax + 1 - (iii + 1)) * dy;
            y_pos_up    = (ymax + 1 - (iii - 1)) * dy;

            % 右侧
            if jj + 1 <= nf_xmax && all_NF_fracture(iii,jj+1) == 1
                line([x_pos x_pos_right], [y_pos y_pos], ...
                    'LineStyle', '-', 'Color', 'k', 'LineWidth', 0.1);
                hold on
            end

            % 右下侧
            if iii + 1 <= nf_ymax && jj + 1 <= nf_xmax && all_NF_fracture(iii+1,jj+1) == 1
                line([x_pos x_pos_right], [y_pos y_pos_down], ...
                    'LineStyle', '-', 'Color', 'k', 'LineWidth', 0.1);
                hold on
            end

            % 下侧
            if iii + 1 <= nf_ymax && all_NF_fracture(iii+1,jj) == 1
                line([x_pos x_pos], [y_pos y_pos_down], ...
                    'LineStyle', '-', 'Color', 'k', 'LineWidth', 0.1);
                hold on
            end

            % 右上侧
            if iii - 1 >= 1 && jj + 1 <= nf_xmax && all_NF_fracture(iii-1,jj+1) == 1
                line([x_pos x_pos_right], [y_pos y_pos_up], ...
                    'LineStyle', '-', 'Color', 'k', 'LineWidth', 0.1);
                hold on
            end

        end
    end
end
 % 边框
 % 边界点的坐标
 x = [0, xmax*dx, xmax*dx, 0, 0]; % x 坐标 (A -> B -> C -> D -> A)
 y = [0, 0, ymax*dy, ymax*dy, 0]; % y 坐标 (A -> B -> C -> D -> A)
 plot(x, y, 'k-', 'LineWidth', 0.5);
%  line([0, 0], [ymax, 0], 'Color', 'k', 'LineWidth', 0.5); % 左边界
%  line([0, xmax], [ymax, xmax], 'Color', 'k', 'LineWidth', 0.5); % 右边界
%  line([0, 0], [0,xmax], 'Color', 'k', 'LineWidth', 0.5); % 下边界
%  line([ymax, 0], [ymax, xmax], 'Color', 'k', 'LineWidth',0.5); % 上边界
 %% 定义保存路径和文件名
    % 获取当前脚本所在的完整路径
    currentFile = mfilename('fullpath');
    currentFolder = fileparts(currentFile); % 获取不含文件名的路径
    % 定义输出文件夹的相对路径
    savePath = fullfile(currentFolder, 'OUT_propagate'); % 输出文件的完整路径
    basefileName = ['第 ' num2str(i) ,' 段裂缝反演形态']; % 文件名
    fileExtension = '.jpg'; % 文件扩展名
    fileName = [basefileName fileExtension];
    fullPath = fullfile(savePath, fileName); % 合并路径和文件名
 % 保存图像到指定位置
    saveas(gcf, fullPath); 
end
    end
end

