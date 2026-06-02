% 主模拟函数：按段、簇、翼进行复杂裂缝扩展反演。
% 新增耦合：压力驱动扩展 + P3D 高度/开度 + 累积滤失 + 降阶支撑剂运移 + 闭合导流评价。
function [stage_displacement,perf,area,fracturing_section,all_act_fracture,All_NF, Act_fracture, Perforation_Data,All_NF_fracture,X_arr_all, H_arr_all,W_arr_all,ProppantResult, ConductiveMap, ProppedMap, ConductiveSummary, PressureDiagnostics] = ...
function_simulation(frac_data_init, monitor_ctrl, Perforation_Data_init,frac_monitor_data, reservoir_data,frac_data_opt,Perforation_Data_opt,iterative_graph,k,outputDir,CONTROL4,CONTROL6)

% CONTROL6 控制缝高模型：旧版本调用没有传入时，默认启用 P3D。
if nargin < 12 || isempty(CONTROL6)
    CONTROL6 = 1;
end
% 读取可选支撑剂输入；文件缺失时使用默认物性和加砂 ramp，保持旧数据可运行。
ProppantConfig = readProppantData(fullfile('INPUT','Proppant_parameters.txt'));
ProppantResult = {};
ConductiveMap = [];
ProppedMap = [];
ConductiveSummary = struct();
PressureDiagnostics = {};

%% 基础数据读取
 % 通过比较frac_data_init和frac_data_opt中排量的大小来定义frac_data
 % 若二者相同，则代表初始方案，此时frac_data=frac_data_init
 % 若二者不同，则代表优化方案，此时frac_data=frac_data_opt
 % 提取第一段的排量数据
 col3_init = frac_data_init.section_one(:, 3);
 col3_opt = frac_data_opt.section_one(:, 3);
 mean_frac_init = mean(col3_init);
 mean_frac_opt = mean(col3_opt);
 if mean_frac_init==mean_frac_opt
    frac_data=frac_data_init;      % 若二者相同，则代表初始方案，此时frac_data=frac_data_init
    Perforation_Data=Perforation_Data_init;
 else
    frac_data=frac_data_opt;       % 若二者不同，则代表优化方案，此时frac_data=frac_data_opt
    Perforation_Data=Perforation_Data_opt;
 end

 columns_to_process = 3:2:size(Perforation_Data, 2);
 selected_columns = Perforation_Data(:, columns_to_process);     % 提取指定列的数据
 min_value = min(selected_columns(~isnan(selected_columns)), [], 'all');    % 找到这些列中的最小值（忽略 NaN 值）
 % 用这几列的值依次减去最小值（忽略 NaN 值）
 for col_idx = 1:length(columns_to_process)
    current_col = columns_to_process(col_idx);
    non_nan_indices = ~isnan(Perforation_Data(:, current_col));
    % 对非 NaN 元素进行减法操作
    Perforation_Data(non_nan_indices, current_col) = ...
    Perforation_Data(non_nan_indices, current_col) - min_value+50;
 end

 % 调用 function_infactor 将读取的数据进一步处理并赋值给相关变量 
 [K,n,Density_value,Xmax,ymax,dx,dy,fracturing_section,P,KIC,NF_space,NF_length,NF_type,well_h,H,E,Posi,Clv,sigmaH,sigmah,theta,r1,r2]... 
     = function_infactor(monitor_ctrl,reservoir_data) ;     
 % 定义孔隙压力：PP；裂缝尖端断裂韧性：KIC；天然裂缝间距：NF_space；天然裂缝长度：NF_length；天然裂缝类型：NF_type
 % 定义井筒高度：well_h；储层厚度：H；杨氏模量：E；泊松比：Posi；综合滤失系数：Clv；最大、最小主应力：sigmaH、sigmah；分形指数：r

 % 计算段与段之间的相对位置，用于后续位置的摆放
rows = 1:size(Perforation_Data,1);
cols = 3:2:size(Perforation_Data,2);

% 确保行和列索引不超出矩阵范围
rows = rows(rows <= size(Perforation_Data,1));
cols = cols(cols <= size(Perforation_Data,2));

% 执行减法操作
rel= Perforation_Data(1, 3) - Perforation_Data(rows, cols);
% % 获取矩阵尺寸
% [m, n] = size(rel);
% 
% global_sorted = sort(rel(:));
% sorted_by_rows_global = reshape(global_sorted, m, n);
% 
% rel = sort(rel(:));
% rel=rel/dx
% 将射孔实际位置转换为全局网格偏移，后续用于把每段裂缝拼回单井平面图。
   rel_location=Perforation_Data(1,3)-Perforation_Data(:,3);
   rel_location=ceil(rel_location/dx);
   perfColsForGrid = 3:2:size(Perforation_Data,2);
   perfValuesForGrid = Perforation_Data(:,perfColsForGrid);
   perfValuesForGrid = perfValuesForGrid(isfinite(perfValuesForGrid));
   if isempty(perfValuesForGrid)
       extraGlobalCols = 120;
   else
       extraGlobalCols = ceil((max(perfValuesForGrid)-min(perfValuesForGrid))/max(dx,eps)) + 140;
   end
% 按射孔跨度自动扩展全局矩阵宽度，防止复杂缝扩展越界。
   Xmax_global = max(ceil(Xmax), max(rel_location(:)) + extraGlobalCols);
   Act_fracture=zeros(2*ymax,Xmax_global);  % Xmax_location，大矩阵右边界；Xmin_location，大矩阵左边界；
   all_act_fracture=cell(1,fracturing_section);
   if NF_type~=6
 [All_NF_fracture] = function_naturefracture1(Act_fracture,NF_space,NF_length,NF_type);
   else
 % 针对×交叉型天然裂缝进行初始化 
 [All_NF_fracture] = function_ts_nf1(Act_fracture,NF_space,NF_length,NF_type);
   end
 All_NF=cell(1,fracturing_section);
% 支撑剂结果按“段-簇”存储，用最大簇数预分配以保证索引稳定。
 maxClusterCount = max(Perforation_Data(:,2), [], 'omitnan');
 if isempty(maxClusterCount) || ~isfinite(maxClusterCount) || maxClusterCount < 1
     maxClusterCount = 1;
 end
 ProppantResult = cell(fracturing_section, ceil(maxClusterCount));
 PressureDiagnostics = cell(fracturing_section, ceil(maxClusterCount));

%% 裂缝反演计算
 % 每一段压裂施工数据、压力拟合数据分别储存在 Time_operation、Preasure_operation、Displacement_operation、PP_operation
 Time_operation=cell(1,fracturing_section);
 Preasure_operation=cell(1,fracturing_section);
 Displacement_operation=cell(1,fracturing_section);
 PP_operation=cell(1,fracturing_section);
 % 更新PP_operation
 PP=cell(1,fracturing_section);
 count=0;
%  count_cluster=0;
 % 使用 for 循环对每一段压裂施工数据进行计算，包括泵压排量数据预处理、射孔数据预处理、天然裂缝初始化、裂缝约束计算、裂缝扩展迭代等
for i=1:fracturing_section
    fprintf('正在模拟第%d段\n', i);
 % 识别第i段的簇数
 cluster_i = Perforation_Data(i,2);
   Perforation_data=Perforation_Data(i,2:end);
   index=find(isnan(Perforation_data));
   if ~isempty(index)
      Perforation_data=Perforation_data(1:index(1,1)-1);
   end 
 % 定义每一段的矩阵
   [act_fracture_section] = function_perf_section( Perforation_data,ymax,dx );
 for j=1:cluster_i
    count=count+1; 
 % 将每一段的射孔分为j簇，模拟得到每一簇的01数据
    Perforation_data_cluster=zeros(1,3);
    Perforation_data_cluster=[1, Perforation_data(1,2*j), Perforation_data(1,2*j+1)];
%     Perforation_Data=Perforation_data_cluster;
 % alldate数据
%    cluster_index = (i-1)*cluster_i + j;
   cluster_index=count;
%    well_h=well_h(cluster_index,:);
%    H=H(cluster_index,:);
%    E=E(cluster_index,:);
%    Posi=Posi(cluster_index,:);
%    Clv=Clv(cluster_index,:);
%    sigmaH=sigmaH(cluster_index,:);
%    sigmah=sigmah(cluster_index,:);
%    theta=theta(cluster_index,:);
%    r1=r1(cluster_index,:);
%    r2=r2(cluster_index,:);
%% 压裂泵压、排量数据预处理模块
   fracturing_data = fieldnames(frac_data);                                % 识别单井压力排量数据(date)
   Fracturing_data=frac_data.(fracturing_data{i});
   [Filtered_data] = function_filterd_data(Fracturing_data);
   ftacturing_time=Filtered_data(:,1);
   ftacturing_preasure=Filtered_data(:,2);
   ftacturing_displacement=Filtered_data(:,3);
   Time_operation{i}=ftacturing_time;
   Preasure_operation{i}=ftacturing_preasure;
   Displacement_operation{i}=ftacturing_displacement;
   [t_max,~]=size(ftacturing_time);   

%    if ~isempty(index)
%       Perforation_data=Perforation_data(1:index(1,1)-1);
%    end                                                                   

 % fracturing_cluster，第i段簇数；fracturing_location，第i段射孔位置；
 % 利用fracturing_location算出：xmax_location，小矩阵右边界；xmin_location，小矩阵左边界；
   [fracturing_cluster,fracturing_location,xmax,act_fracture,xmax_location]...
       = function_Perf_classify( Perforation_data_cluster,ymax,dx);
 
   if NF_type~=6
      [NF_fracture1,NF_fracture2,all_NF_fracture] = function_naturefracture(act_fracture,NF_space,NF_length,NF_type);
   else
 % 针对×交叉型天然裂缝进行初始化 
      [NF_fracture1,NF_fracture2,all_NF_fracture] = function_ts_nf(act_fracture,NF_space,NF_length,NF_type);
   end
 % 天然裂缝作图
%    [all_NF_fracture] = Function_NFplot(all_NF_fracture,fracturing_section);
 
   [fracture,NF_fracture,fracture_kic,fracture_loss_t,fracture_t,sigmayy,sigmaxx,sigmaxy,R] ...
   = function_init( fracturing_cluster,xmax,ymax,xmax_location,fracturing_location,dx,sigmaH,sigmah,theta,KIC,r1,r2,NF_fracture1,NF_fracture2,count); 
 %  更新 fracture_kic 的递增角度
%     [fracture_kic] = function_jiaodu(fracture_kic);

 % 裂缝约束
  % P3D/监测缝长给出当前簇两翼的缝长、缝高和缝宽剖面，不再只用于三维作图。
   [fracture_cons_L,X_arr_segment, H_arr_segment,W_arr] = function_Fracture_const(frac_monitor_data,ftacturing_displacement,cluster_i,E,Posi,H,t_max,Clv,count,cluster_index,CONTROL6,P, KIC, sigmah);
 % 每一段的裂缝半缝长储存在fracture_L
    X_arr_all{i,j} = X_arr_segment;
    H_arr_all{i,j} = H_arr_segment;
    W_arr_all{i,j} = W_arr;
    fracture_cons_L_stage(i,j,1:2) =fracture_cons_L;
    fracture_cons_L_m = fracture_cons_L;
    fracture_cons_L=fracture_cons_L/dy;
 
    %算一个等效的缝高(根据加权来算)
    H_default_cluster = H(cluster_index);
    H_eff = function_getHeffFromProfile(H_arr_segment, H_default_cluster, CONTROL6,X_arr_segment);
    % 初始化降阶支撑剂廊道：每个簇的两翼各建立一条 1D 等效主缝。
    ProppantState = function_initProppantState(i, j, cluster_index, X_arr_segment, ...
        H_arr_segment, W_arr, H_default_cluster, fracture_cons_L_m, dy, ProppantConfig);
    currentWingLengths = function_estimateWingLengths(fracture, dy);
   % 先根据当前流量更新支撑剂运移/沉降/铺置，再把导流能力反馈到压力。
    [ProppantState, ~] = function_updateProppant1D(ProppantState, 0, t_max, ...
        0, ftacturing_preasure(1,1), sigmah(cluster_index), currentWingLengths, ProppantConfig);


 % 扩展计算  
   t=1;
   L=4;
   [Qt] = function_Qt(ftacturing_time,ftacturing_displacement);
   [q] = function_q( Qt,t,fracture,fracture_t,fracture_loss_t,fracturing_cluster,H_eff,L,xmax,ymax,i,cluster_index );
   q = q / max(cluster_i,1);
   [P_c] = function_Pc( n,K,E,H_eff,fracture,q,L,well_h,ftacturing_preasure,Density_value,fracturing_cluster,ymax,xmax,i,cluster_index );
 % 模型计算 
   tt=1;
   P_operation=PP{i};   % 初始化P_operation
   P_operation(1,1)=tt;
   P_operation(1,2)=ftacturing_preasure(1,1);
   % 压力诊断逐时间步记录实测压力、模型压力、排量、等效缝高和各项压力贡献。
   pressureRows = [];
   pressureRows = appendPressureDiagnostic(pressureRows, i, j, cluster_index, 1, ...
       ftacturing_time(1,1), ftacturing_preasure(1,1), ftacturing_preasure(1,1), ...
       q, H_eff, sum(currentWingLengths(:), 'omitnan'), 0, defaultPressureInfo(i, cluster_index), 0);

 % 循环计算：在每次时间步长内，计算当前流量下的井底净压力，并通过迭代更新裂缝参数
  for t=2:5:t_max
 % 计算当前时刻下的流量q
   currentWingLengths = function_estimateWingLengths(fracture, dy);
   % 支撑剂输运使用当前创建缝长对应的 P3D 有效缝高，而不是固定高度。
   H_eff_dynamic = function_getProppantEffectiveHeight(ProppantState, H_eff);
   [ q ] = function_q( Qt,t,fracture,fracture_t,fracture_loss_t,fracturing_cluster,H_eff_dynamic,L,xmax,ymax,i,cluster_index );
   q = q / max(cluster_i,1);
   % 先根据当前流量更新支撑剂运移/沉降/铺置，再把导流能力反馈到压力。
   [ProppantState, ~] = function_updateProppant1D(ProppantState, t, t_max, ...
       q, ftacturing_preasure(t,1), sigmah(cluster_index), currentWingLengths, ProppantConfig);
 % 计算当前流量q下的井底净压力
   L_v=0; 
   [ Lsum_t ] = function_Lsum( fracture,fracturing_cluster,ymax,xmax,L );
   % 耦合压力由净压、射孔/近井摩阻、支撑剂桥堵和低导流附加阻力组成。
   [ Pw, pressureInfo ] = function_net_pressure_coupled( n,K,E,H_eff_dynamic,q,P_operation,L_v,Lsum_t,tt,i,cluster_index,ProppantState,ProppantConfig ); % 压力结果已包含导流反馈
 growthIter = 0;
  % 压力闭环：模型压力高于实测时继续扩展；停泵/零排量时不强行生长。
 while (q > 0 && ftacturing_preasure(t,1)<Pw)
   growthIter = growthIter + 1;
   if growthIter > max(20, 2*xmax*ymax)
       warning('Growth loop reached the safety limit at stage %d cluster %d time %d.', i, j, t);
       break;
   end
 % laplace迭代更新
   [ fracture_kic ] = function_laplace( fracture,fracture_kic,fracturing_cluster,xmax,ymax );
 % 循环增加裂缝 
   for kk=1:fracturing_cluster*2
   fracture_cycle=fracture(:,:,kk);
   R_cycle=R(:,:,kk);
   fracture_kic_cycle=fracture_kic(:,:,kk);
   fracture_t_cycle=fracture_t(:,:,kk);
   NF_fracture_cycle=NF_fracture(:,:,kk);
 % 计算应力强度因子
%     if mod(kk,2)==1
%        fracture_mico_length=fracture_cons_L(1,1);
%     else

%        fracture_mico_length=fracture_cons_L(1,2);
%     end
    if kk <= fracturing_cluster
       fracture_mico_length=fracture_cons_L(1,1);
    else
       fracture_mico_length=fracture_cons_L(1,2);
    end
   [fracture_keq] = function_K(fracture_cycle,sigmayy(:,:,kk),sigmaxx(:,:,kk),sigmaxy(:,:,kk),Pw,ymax,xmax,L,theta);
 % 更新裂缝参数


   [ fracture_kic_cycle,fracture_cycle,fracture_t_cycle,L_v ] ...
= function_nest_fracture( fracture_kic_cycle,fracture_cycle,NF_fracture_cycle,fracture_keq,L_v,ymax,xmax,fracture_t_cycle,t,fracture_mico_length,R_cycle );
 
   nonZeroRows = any(fracture_cycle ~= 0, 2);
   row_index = find(nonZeroRows, 1, 'first');                  % 裂缝位置最高点
    if any((ymax-row_index)>fracture_mico_length-3)
       fracture(:,:,kk)=fracture_cycle;
       fracture_kic(:,:,kk)=ones(ymax,xmax)*100;
       %fracture_kic(:,:,kk)=flip(fracture_kic,1);
       fracture_t(:,:,kk)=fracture_t_cycle;
       [ fracture_kic ] = function_laplace( fracture,fracture_kic,fracturing_cluster,xmax,ymax );
        continue;
    end
%%%%%%%%%%%%%%%%%%%%%


        fracture(:,:,kk)=fracture_cycle;
        fracture_kic(:,:,kk)=fracture_kic_cycle;
        fracture_t(:,:,kk)=fracture_t_cycle;
   end
   currentWingLengths = function_estimateWingLengths(fracture, dy);
   H_eff_dynamic = function_getProppantEffectiveHeight(ProppantState, H_eff);
   [ q ] = function_q( Qt,t,fracture,fracture_t,fracture_loss_t,fracturing_cluster,H_eff_dynamic,L,xmax,ymax,i,cluster_index );
   q = q / max(cluster_i,1);
   % 先根据当前流量更新支撑剂运移/沉降/铺置，再把导流能力反馈到压力。
   [ProppantState, ~] = function_updateProppant1D(ProppantState, t, t_max, ...
       q, ftacturing_preasure(t,1), sigmah(cluster_index), currentWingLengths, ProppantConfig);
   % 耦合压力由净压、射孔/近井摩阻、支撑剂桥堵和低导流附加阻力组成。
   [ Pw, pressureInfo ] = function_net_pressure_coupled( n,K,E,H_eff_dynamic,q,P_operation,L_v,Lsum_t,tt,i,cluster_index,ProppantState,ProppantConfig );    
 end
 % 参数储存
   Lsum_t_record = function_Lsum(fracture,fracturing_cluster,ymax,xmax,L);
   pressureRows = appendPressureDiagnostic(pressureRows, i, j, cluster_index, t, ...
       ftacturing_time(t,1), ftacturing_preasure(t,1), Pw, q, H_eff_dynamic, ...
       sum(currentWingLengths(:), 'omitnan'), Lsum_t_record, pressureInfo, growthIter);
   tt=tt+1;
   P_operation(tt,1)=t;
   P_operation(tt,2)=Pw;
   PP_operation{i}=P_operation;
  end
   ProppantResult{i,j} = ProppantState;
   PressureDiagnostics{i,j} = pressureRows;

   [fracture_k] = function_fracture_k(fracturing_cluster,fracture,xmax,ymax);
   [act_fracture] = function_position(Perforation_Data,act_fracture,fracture_k,ymax,xmax,fracturing_cluster,i);% 将fracture_k放置至act_fracture
                    
  
   % 旋转act_fracture，当作主应力方向
   [act_fracture] = function_xuanzhuan(act_fracture,i,theta,ymax,count);
   [act_fracture_section] = function_cluster_position(act_fracture_section,act_fracture,xmax,ymax,rel,i,j); % 将act_fracture放置至act_fracture_section
   all_act_fracture{i}=act_fracture_section;
   All_NF{i}=all_NF_fracture;
   [Act_fracture] = function_rel_position(Act_fracture,act_fracture_section,ymax,rel_location,i); % 将act_fracture放置至Act_fracture
 % 排量输出  
   stage_displacement(i,1) = Fracturing_data(1,3);
end
end
%% 数据输出模块
 % 施工压力拟合：输出位置在 function_fracturePlot
   currentFile = mfilename('fullpath');    % 获取当前脚本所在的完整路径
   currentFolder = fileparts(currentFile); % 获取不含文件名的路径
 % 定义输出文件夹的相对路径
   outputFolder = fullfile(currentFolder, 'OUT_propagate');
 % 压力拟合数据
   Pressuredate = fullfile(outputFolder, '压力拟合数据.xlsx');
   if isfile(Pressuredate)
      delete(Pressuredate);
   end
 % 循环处理每个sheet
   for i = 1:fracturing_section
   dataA = Time_operation{i};            % 压裂时间
   dataB = Preasure_operation{i};        % 压裂泵压
   dataC = Displacement_operation{i};    % 压裂排量
   dataD = PP_operation{i};              % 拟合时间+拟合泵压
   paddedD = [dataD; zeros(size(dataA, 1) - size(dataD, 1), 2)];
   combinedData = [dataA, dataB, dataC, paddedD];
   columnHeaders = {'压裂时间', '压裂泵压', '压裂排量', '拟合时间', '拟合泵压'};
   tableData = array2table(combinedData, 'VariableNames', columnHeaders);
   sheetName = sprintf('第%d段', i);  % Excel 工作表名称
   writetable(tableData, Pressuredate, 'Sheet', sheetName, 'WriteMode', 'overwrite');
   function_showTableInMATLAB(tableData, [sheetName, '压力拟合数据'], 300);
   end
    
    outputFolder1 = fullfile(currentFolder, outputDir);
    if ~exist(outputFolder1, 'dir')
        mkdir(outputFolder1);
    end
   Fracturedate = fullfile(outputFolder1, '裂缝形态数据.xlsx');
   if isfile(Fracturedate)
      delete(Fracturedate);
   end
 % 裂缝形态数据（根据模式动态命名）
    if  iterative_graph==0 &&  contains(outputDir, 'optimize')
        fileName = sprintf('裂缝形态数据_迭代%d.xlsx', k);
        Fracturedate = fullfile(outputFolder1, fileName);
    else
        Fracturedate = fullfile(outputFolder1, '裂缝形态数据.xlsx');
    end

     if CONTROL4 == 1
         writematrix(Act_fracture, Fracturedate);
         function_showTableInMATLAB(Act_fracture, '裂缝形态矩阵', 120);
     end
 
% %% 裂缝反演作图模块
%  CONTROLS = fieldnames(monitor_controls);
%  FieldName1 = CONTROLS{1};
%  FieldName2 = CONTROLS{2};
%  FieldName3 = CONTROLS{3};
%  CONTROL1=monitor_controls.(FieldName1);
%  CONTROL2=monitor_controls.(FieldName2);
%  CONTROL3=monitor_controls.(FieldName3);
% 
%  % 天然裂缝作图
%  %[all_NF_fracture] = Function_NFplot(all_NF_fracture,fracturing_section);
% 
%  % 施工压力拟合作图
%  if CONTROL1==1
%    allsheets=sheetnames("OUT_propagate\压力拟合数据.xlsx");
%    [~] = function_FractureCurve(allsheets);
%  end
%  if CONTROL2==1
%    [~] = function_act_fractureplot(all_act_fracture,All_NF); %单段
%  end
% 
%  if CONTROL3==1
%    [~] = function_fracturePlot( Act_fracture, Perforation_Data,All_NF_fracture); %单井
%  end
   
   [row, col] = find(Act_fracture ~= 0);
   if isempty(row) || isempty(col)
       area = 0;
   else
       row_min = min(row);
       row_max = max(row);
       col_min = min(col);
       col_max = max(col);
       area = (row_max - row_min + 1) * (col_max - col_min + 1);
   end
   model_y=2*ymax;
   per_Location = find(Act_fracture(model_y/2, :) ~= 0);
   per_Location = sort(per_Location, 'descend');
   perf = per_Location';
   % 将粒度为“段-簇-翼”的导流结果回映射到二维缝网，输出 created/propped/conductive 对比。
   if exist('ProppantResult','var') && ~isempty(ProppantResult)
       [ConductiveMap, ProppedMap, ConductivityMap, ConductiveSummary] = function_buildConductiveMap(Act_fracture, Perforation_Data, reservoir_data, ProppantResult);
       function_exportProppantResults(ProppantResult, ConductiveSummary, outputDir);
       try
           writematrix(ProppedMap, fullfile(outputFolder1, 'ProppedMap.xlsx'));
           writematrix(ConductiveMap, fullfile(outputFolder1, 'ConductiveMap.xlsx'));
           writematrix(ConductivityMap, fullfile(outputFolder1, 'ConductivityMap.xlsx'));
           function_showTableInMATLAB(ProppedMap, '已支撑裂缝矩阵', 120);
           function_showTableInMATLAB(ConductiveMap, '有效导流裂缝矩阵', 120);
           function_showTableInMATLAB(ConductivityMap, '相对导流能力矩阵', 120);
       catch ME
           warning('Unable to export conductive maps: %s', ME.message);
       end
   end
end

function info = defaultPressureInfo(stageID, clusterIndex)
% 构造空压力贡献结构，保证初始时刻和异常时刻的诊断列稳定。
info = struct();
info.basePressureMPa = 0;
info.perfFrictionMPa = 0;
info.bridgePenaltyMPa = 0;
info.conductivityPenaltyMPa = 0;
info.avgRelativeConductivity = 1;
info.bridgedFraction = 0;
info.stage = stageID;
info.cluster = clusterIndex;
end

function rows = appendPressureDiagnostic(rows, stageID, clusterID, globalCluster, ...
    timeIndex, timeMin, measuredPressure, modelPressure, qEff, heff, ...
    createdLength, lsum, pressureInfo, growthIter)
% 每一行对应一个可画图的压力诊断点，后处理函数直接转为 Excel 和图件。
if isempty(pressureInfo) || ~isstruct(pressureInfo)
    pressureInfo = defaultPressureInfo(stageID, globalCluster);
end
row = [stageID, clusterID, globalCluster, timeIndex, timeMin, measuredPressure, ...
    modelPressure, qEff, heff, createdLength, lsum, ...
    readPressureField(pressureInfo, 'basePressureMPa', modelPressure), ...
    readPressureField(pressureInfo, 'perfFrictionMPa', 0), ...
    readPressureField(pressureInfo, 'conductivityPenaltyMPa', 0), ...
    readPressureField(pressureInfo, 'bridgePenaltyMPa', 0), ...
    readPressureField(pressureInfo, 'avgRelativeConductivity', 1), ...
    readPressureField(pressureInfo, 'bridgedFraction', 0), growthIter];
row(~isfinite(row)) = 0;
rows = [rows; row]; %#ok<AGROW>
end

function value = readPressureField(s, name, fallback)
if isfield(s, name) && isfinite(s.(name))
    value = s.(name);
else
    value = fallback;
end
end

