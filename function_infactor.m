function [K,n,Density_value,Xmax,ymax,dx,dy,fracturing_section,PP,KIC,NF_space,NF_length,NF_type,well_h,H,E,Posi,Clv,sigmaH,sigmah,theta,r1,r2] = function_infactor(monitor_ctrl,reservoir_data)
%FUNCTION_INFACTOR 此处显示有关此函数的摘要
%% 数据读取
% % 压裂施工数据  % 压裂液性质  % 射孔数据  % 裂缝监测数据  % 储层数据
% [frac_data,frac_properties,perforation_positions,frac_monitor_data,reservoir_data]=integrated_function();

%% 压裂施工数据
%fracturing_data = fieldnames(frac_data);
%Fracturing_data=frac_data.(fracturing_data{1});
%% 压裂液性质
fracturing_properties=fieldnames(monitor_ctrl);
% 稠度系数
K=monitor_ctrl.(fracturing_properties{1});
% 流动指数
n=monitor_ctrl.(fracturing_properties{2});
% 流体密度 kg/m3
Density_value=monitor_ctrl.(fracturing_properties{3});
%% 射孔数据
% fracturing_perforation_Data=fieldnames(perforation_positions);
% numsections=length(fracturing_perforation_Data);         % 段数
% % 整合射孔点数据
% Perforation_Data=nan(numsections,20);
% Perforation_Data(:,1) = (1:numsections);
% for i=1:numsections
%     Data=perforation_positions.(fracturing_perforation_Data{i});
%     numclusters=size(Data,1);           % 每一段的簇数
%     Data=Data(:,1:2);
%     % 将当前矩阵的行数作为第二列的第一个元素
%     Perforation_Data(i,2)=numclusters;
%     for j=1:numclusters
%     Perforation_Data(i,1+2*j:2+2*j)=Data(j,:);
%     end 
% end
% maxcluster=max(Perforation_Data(:,2));
% Perforation_Data=Perforation_Data(:,1:2+2*maxcluster);
% Perforation_Data(Perforation_Data(:,3:end)==1)=NaN;
%% 裂缝监测数据
%  裂缝监测数据已经是double√

%% 储层数据
reservoiring_data=fieldnames(reservoir_data);
% 储层范围
Xmax=reservoir_data.(reservoiring_data{1});      %% 储层长
ymax=reservoir_data.(reservoiring_data{2});      %% 储层宽
dx=reservoir_data.(reservoiring_data{3});        %% X方向网格步长
dy=reservoir_data.(reservoiring_data{4});        %% Y方向网格步长
ymax=ceil(ymax/dy);
% 段数
fracturing_section=reservoir_data.(reservoiring_data{5});
% 孔隙压力
PP=reservoir_data.(reservoiring_data{6});
% 裂缝尖端断裂韧性
KIC=reservoir_data.(reservoiring_data{7});
% 天然裂缝间距
NF_space=reservoir_data.(reservoiring_data{8});
% 天然裂缝长度
NF_length=reservoir_data.(reservoiring_data{9});
% 天然裂缝类型
% 0为没有天然裂缝，1为随机方向，2为垂直方向，3为斜向上，4为水平，5为斜向下，6为十交叉型，7为×交叉型
NF_type=reservoir_data.(reservoiring_data{10});

% % 约束控制
% % 0代表KGD约束，1代表监测约束
% isconst=reservoir_data.(reservoiring_data{22}); 
allData=monitor_ctrl.(fracturing_properties{4});
% 井筒高度，m
well_h=allData(:,2);      %% 没用到
% 裂缝高度(储层厚度),m
H= allData(:,3);
% 杨氏模量,Gpa
E=allData(:,4:5);
% E1=allData(:,4);
% E2=allData(:,5);
% 泊松比
Posi=allData(:,6:7);
% Posi1=allData(:,6);
% Posi2=allData(:,7);
% 综合滤失系数,m/min0.5
Clv=allData(:,8:9);
% Clv1=allData(:,8);
% Clv2=allData(:,9);
% 孔隙度
% Poro=allData(:,10);    %% 没用到
% 渗透率,mD
% Perm=allData(:,11);    %% 没用到
% 最大最小主应力,MPa
sigmaH=allData(:,12);
sigmah=allData(:,13);
% 最大主应力方向(角度制 逆时针为正,最大主应力与x轴夹角)
theta=allData(:,14);
% 分形指数
r1=allData(:,15);
r2=allData(:,16);
% 粘度
end

