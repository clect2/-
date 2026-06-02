function [HeightMap, WidthMap, HeightStats] = function_buildHeightMap( ...
    Act_fracture, Perforation_Data, reservoir_data, ...
    X_arr_all, H_arr_all, W_arr_all, heightMode)

heightMode = 1;  % 固定缝高
heightMode = 2;  % 线性衰减
heightMode = 3;  % P3D缝高



HeightMap   % 与 Act_fracture 同尺寸，每个裂缝网格对应一个缝高
WidthMap    % 与 Act_fracture 同尺寸，每个裂缝网格对应一个开度
HeightStats % 平均缝高、最大缝高、体积等


end