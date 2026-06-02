function clearExcelSheet(filename, sheetname)
    % 清空 Excel 文件中指定工作表的内容（包括数据和格式）
    % 
    % 参数:
    %   filename  - Excel 文件名（字符串，如 'Resualt.xlsx'）
    %   sheetname - 需要清空的工作表名（字符串，如 'Sheet1'）
    
    try
        % 启动 Excel 服务器
        Excel = actxserver('Excel.Application');
        Excel.Visible = false; % 运行在后台

        % 获取当前目录下的 Excel 文件完整路径
        filepath = fullfile(pwd, filename);

        % 打开 Excel 文件
        if exist(filepath, 'file')
            Workbook = Excel.Workbooks.Open(filepath);
        else
            error('文件 %s 不存在', filename);
        end

        % 尝试获取指定工作表
        try
            Sheet = Workbook.Sheets.Item(sheetname);
        catch
            error('Excel 文件中未找到工作表: %s', sheetname);
        end

        % 清空该工作表的所有内容（包括格式）
        Sheet.Cells.Clear;

        % 保存并关闭 Excel 文件
        Workbook.Save;
        Workbook.Close;
        Excel.Quit;

        % 释放 COM 对象
        delete(Excel);
        
        fprintf('Excel 文件 "%s" 的 "%s" 工作表已成功清空。\n', filename, sheetname);
        
    catch ME
        % 捕获错误并显示错误信息
        fprintf('发生错误: %s\n', ME.message);
        if exist('Excel', 'var')
            Excel.Quit;
            delete(Excel);
        end
    end
end
