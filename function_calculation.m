function [iteration,opt_inf]=function_calculation(iteration,perf,const,ExDistance,model,well_location)
    % 模拟计算裂缝形态，计算弥合系数
    close all;
    opt_inf = [];    
    [fracture,xmax,ymax,dy,dx,act_xmax,perf_Y,perf_X,const]=function_init(iteration,perf,const,well_location);
    for N=1:perf_X
        [ sec_fracture,Bound_xmax,section_xmax,section_ymax,perf_N ] = function_secBoundary( N,perf,perf_Y,ymax,dx);
        R=2.2;
        [ secup_crack,secdn_crack,secup_field,secdn_field ] = Sec_fracture_init( section_xmax,section_ymax,perf_N,perf(2:perf_N+1,N),Bound_xmax,dx );
        flag=0;
        while flag==0
            for M=1:30
                [ secup_field ] = Laplace( secup_crack,secup_field,perf_N );
                [ secup_crack,secup_field ] = function_nfracture( secup_crack,secup_field,R );
            end
            [ flag ] = function_yueshu( secup_crack,const(N,3) );
        end
        [ crack_deno ] = function_jianhua( secup_crack );
        [Y,X]=size(crack_deno);
        for ii=1:Y
            for jj=1:X
                if crack_deno(ii,jj)==1
                    crack_deno(ii,jj)=N;
                end
            end
        end
        sec_fracture(1:section_ymax/2,:)=crack_deno;
        flag=0;
        while flag==0
            for M=1:30
                [ secdn_field ] = Laplace( secdn_crack,secdn_field,perf_N );
                [ secdn_crack,secdn_field ] = function_nfracture( secdn_crack,secdn_field,R );
            end
            [ flag ] = function_yueshu( secdn_crack,const(N,4) );
        end
        [ crack_deno ] = function_jianhua( secdn_crack );
        [Y,X]=size(crack_deno);
        for ii=1:Y
            for jj=1:X
                if crack_deno(ii,jj)==1
                    crack_deno(ii,jj)=N;
                end
            end
        end
        for t=1:section_ymax/2
            sec_fracture(section_ymax/2+t,:)=crack_deno(section_ymax/2+1-t,:);
        end
        [fracture,model]=function_position( fracture,sec_fracture,act_xmax,Bound_xmax,dx,N,model,iteration,well_location);
    end 
    
    currentWorkingDirectory = pwd;
    folder_path = fileparts(currentWorkingDirectory);
    newFolderName = 'Result_Part1';
    newFolderPath = fullfile(folder_path, newFolderName);
    
    if ~exist(newFolderPath, 'dir')
        mkdir(newFolderPath);
    end
    file_name = ['iteration_' num2str(iteration) '.jpg'];
    saveas(gcf, fullfile(newFolderPath, file_name));
    
    [row, col] = find(model ~= 0);   
    if isempty(row) || isempty(col)
        area = 0;
    else
        row_min = min(row);
        row_max = max(row);
        col_min = min(col);
        col_max = max(col);
        area = (row_max - row_min + 1) * (col_max - col_min + 1);
    end

    
    FracData=model;  
    FracData=flipud(FracData); 
    NStage = numel(const(:,1));
    [M, N]=size(FracData);
    cellsize=[1, 1];
    G=cartGrid([N, M], [N, M].*cellsize);
    ExGrid_X=ExDistance/cellsize(1);
    ExGrid_Y=ExDistance/cellsize(2);
    FracCell_idx =zeros([], 1);
    FracCell_sub =zeros([], 2);
    for i = 1 : NStage
        SRV.Frac{i, 1}.Index = find(FracData' == i);
        [SRV.Frac{i, 1}.Subscript(:, 1), SRV.Frac{i, 1}.Subscript(:, 2)] = find(FracData == i);
        sub = SRV.Frac{i, 1}.Subscript;
        SRV.Stage{i, 1}.Subscript = []; 
        for j = 1 : numel(SRV.Frac{i, 1}.Index)
            [A, B] = meshgrid((sub(j, 2)-ExGrid_Y): (sub(j, 2)+ExGrid_Y), ...
                (sub(j, 1)-ExGrid_X): (sub(j, 1)+ExGrid_X));
            range_point = [A(:), B(:)];
            SRV.Stage{i, 1}.Subscript = [SRV.Stage{i, 1}.Subscript; range_point];
        end

        SRV.Stage{i, 1}.Subscript = unique(SRV.Stage{i, 1}.Subscript, 'rows'); % 去除 Subscript 中重复的行
        SRV.Stage{i, 1}.Index = sub2ind([N, M], SRV.Stage{i, 1}.Subscript(:, 1), SRV.Stage{i, 1}.Subscript(:, 2));
        FracCell_idx = [FracCell_idx; SRV.Frac{i, 1}.Index];
        l_sub = [FracCell_sub; SRV.Frac{i, 1}.Subscript];
    end
    SRV.Union = [];
    SRV.Intersect = [];
    for i = 1 : NStage
        for j = i+1 : NStage
            Union_Tmp = union(SRV.Stage{i, 1}.Index, SRV.Stage{j, 1}.Index, 'rows', 'stable');
            SRV.Union = [SRV.Union; Union_Tmp];
            Intersect_Tmp = intersect(SRV.Stage{i, 1}.Index, SRV.Stage{j, 1}.Index, 'stable');
            SRV.Intersect = [SRV.Intersect; Intersect_Tmp];
        end
    end
    SRV.Union = unique(SRV.Union);
    SRV.Intersect = unique(SRV.Intersect);
    plotGrid(cartGrid([1, 1], [N, M].*cellsize), 'FaceColor', 'none');
    plotGrid(G, FracCell_idx, 'FaceColor', 'y');
    plotGrid(G, SRV.Union, ...
        'FaceColor', 'b', 'EdgeAlpha', 0, 'FaceAlpha', 0.5);
    plotGrid(G, SRV.Intersect, ...
        'FaceColor', 'm', 'EdgeAlpha', 0, 'FaceAlpha', 0.8);
    perf_idx = find(FracCell_sub(:, 1) == 250);
    hold on
    pefLoc = [FracCell_sub(perf_idx, 2)*cellsize(1), ...
        FracCell_sub(perf_idx, 1)*cellsize(2)];
    wellLoc = pefLoc;
    wellLoc(1, 1) = 1;
    wellLoc(end, 1) = N;
    plot(wellLoc(:, 1), wellLoc(:, 2), 'b-', 'LineWidth', 4)
    scatter(pefLoc(:, 1), pefLoc(:, 2), 50, ...
        'Marker', 'o', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'r');
    hold on;
    [x, y] = find(FracData(M/2, :) >= 1);
    x = x * (M / 2); 
    plot(y, x, 'k-', 'LineWidth', 2); 
    hold on;
    scatter(y, x, 'r', 'filled');  
    axis([0 N 0 M]);
    xlabel('横向距离 / m');
    ylabel('纵向距离 / m');
    effective_volume = numel(SRV.Union);
    repeated_volume = numel(SRV.Intersect);
    total_volume = area;
    bridging_coefficient = (effective_volume-repeated_volume)/area;
    opt_inf(1, :) = [iteration, bridging_coefficient, total_volume, effective_volume, repeated_volume];
    original_folder = pwd;
    timestamp = datestr(now, 'yyyymmdd');
    currentWorkingDirectory = pwd;
    folder_path = fileparts(currentWorkingDirectory);
    newFolderName = 'Result_Part2';
    newFolderPath = fullfile(folder_path, newFolderName);

    if ~exist(newFolderPath, 'dir')
        mkdir(newFolderPath);
    end
    file_name = ['iteration_' num2str(iteration) '.jpg'];
    saveas(gcf, fullfile(newFolderPath, file_name));
    cd(original_folder);
    model = [];
end
