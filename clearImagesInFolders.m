function clearImagesInFolders(folderPaths)
    % 删除上一级目录中的多个文件夹中的所有 PNG 图片文件
    %
    % 参数:
    %   folderPaths - 包含多个文件夹名称的 cell 数组（位于当前路径的上一级目录）

    if ~iscell(folderPaths)
        error('输入参数必须是 cell 数组，例如 {''folder1'', ''folder2''}');
    end

    % 仅删除 PNG 文件（你可以修改 imageFormats 以支持更多图片格式）
    imageFormats = {'*.jpg', '*.png'}; 

    % 遍历所有目标文件夹
    for k = 1:length(folderPaths)
        folderPath = fullfile('..', folderPaths{k});  % 访问上一级目录

        if ~isfolder(folderPath)
            fprintf('警告: 文件夹 "%s" 不存在，跳过。\n', folderPath);
            continue;
        end

        % 遍历所有图片格式并删除文件
        for i = 1:length(imageFormats)
            imageFiles = dir(fullfile(folderPath, imageFormats{i}));

            if isempty(imageFiles)
                fprintf('文件夹 "%s" 中没有 "%s" 格式的图片。\n', folderPath, imageFormats{i});
            end

            for j = 1:length(imageFiles)
                filePath = fullfile(folderPath, imageFiles(j).name);

                if exist(filePath, 'file')
                    try
                        delete(filePath);
                        fprintf('已成功删除: %s\n', filePath);
                    catch ME
                        fprintf('删除失败: %s\n错误信息: %s\n', filePath, ME.message);
                    end
                else
                    fprintf('文件未找到: %s\n', filePath);
                end
            end
        end
    end

    fprintf('所有指定文件夹的 PNG 图片删除完成。\n');
end
