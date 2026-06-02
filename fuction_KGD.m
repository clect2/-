function  [const_set ] = fuction_KGD(KGD_matrix,Qlv_fixed,new_displacement)
    % 基于KGD模型，计算得到各段修正后缝长约束
    % 杨氏模量,Gpa
    E1=50;
    E2=50;
    % 泊松比
    Posi1=0.4;
    Posi2=0.4;
    % 稠度系数
    K=10;
    % 油层厚度
    H=5;
    % 滤失系数
    Clv=0.001;
    % KGD粘度,mPa*s
    Mu=2;
    % PKN粘度,Pa*s
    %Mu_PKN=2;
    E0=[E1,E2].*10^3;
    Posi=[Posi1,Posi2];
    E=E0./(1-Posi.^2);
    %% 通过各段排量计算各段长度约束
    for stage = 1:numel(KGD_matrix(:,1))
        fracturing_cluster = KGD_matrix(stage,2);
        t_max = KGD_matrix(stage,3);
        fracturing_displacement = new_displacement(stage,:); %优化后排量
        Q=mean(fracturing_displacement)/fracturing_cluster/61;
        t=t_max*60; % s
        L_KGD(1,:)=0.616.*(E.*Q.^3.*t.^4./(12.*Mu.*H.^3)).^(1/6);
        K_KGD(1,:)=0.616.*(12.*Mu.*Q.^3.*t.^2./(E.*H.^3)).^(1/6);
        % 参数计算
        dFL=zeros(t_max,2);
        Lv_t=zeros(t_max,2);
        %% 改进的KGD模型计算（固定滤失系数）
        for i=1:t_max
            if i==1
                Q=fracturing_displacement/fracturing_cluster/60;              % 单位为m^3/s
                t=i*60;                                                            % 单位为s
                dFL(i,:)=0.616.*(E.*Q.^3.*t.^4./(12.*Mu.*H.^3)).^(1/6);
                dFK(i,:)=0.616.*(12.*Mu.*Q.^3.*t.^2./(E.*H.^3)).^(1/6);
                Lv_t(i,1:2)=i*60;
            else
                Q0=fracturing_displacement/fracturing_cluster/60;             % 单位为m^3/s
                % 求滤失量
                Qlv=[ Qlv_fixed(stage,:), Qlv_fixed(stage,:)];
                Q=Q0-Qlv;
                % 算长度
                t1=i*60;
                t2=(i-1)*60;
                FL1=0.616.*(E.*Q.^3.*t1.^4./(12.*Mu.*H.^3)).^(1/6);
                FL2=0.616.*(E.*Q.^3.*t2.^4./(12.*Mu.*H.^3)).^(1/6);
                dFL(i,:)=FL1-FL2;
                % 算开度
                FK1=0.616.*(12.*Mu.*Q.^3.*t1.^2./(E.*H.^3)).^(1/6);
                FK2=0.616.*(12.*Mu.*Q.^3.*t2.^2./(E.*H.^3)).^(1/6);
                dFK(i,:)=FK1-FK2;
                Lv_t(i,:)=t1;
            end
            fracture_KGD_L=sum(dFL);
            fracture_KGD_K=sum(dFK);
        end
        const(:,numel(KGD_matrix(:,1))-stage+1) = fracture_KGD_L(1,1);
        const_set(numel(KGD_matrix(:,1))-stage+1,:) = ceil([stage,fracture_KGD_L(1,1)*2,fracture_KGD_L(1,1),fracture_KGD_L(1,1)]);
        %     fracture_length(stage,:) = fracture_KGD_L(1,1)*2;
        %     informatioin_2(stage,:) = {stage;fracturing_displacement;  Qlv_fixed(stage,:);KGD_matrix(stage,5);fracture_length(stage,:);KGD_matrix(stage,5)-fracture_length(stage,:)};
    end
end