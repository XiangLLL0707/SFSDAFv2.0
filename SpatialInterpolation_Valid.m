function ClassPoss = SpatialInterpolation_Valid(ClassFraction, Factor, Method)
    % 获取输入尺寸 (低分辨率)
    [xL, yL] = size(ClassFraction);
    
    % 计算目标输出尺寸 (高分辨率)
    xH = round(xL * Factor);
    yH = round(yL * Factor);
    
    % 1. 创建输入网格 (对应原始数据的行列坐标)
    % 注意：图像矩阵索引是 (行, 列)，对应坐标系 (Y, X)
    [Y, X] = meshgrid(1:yL, 1:xL); 
    
    % 2. 提取有效点 (非 NaN 点)
    valid_mask = ~isnan(ClassFraction);
    x_valid = X(valid_mask);
    y_valid = Y(valid_mask);
    z_valid = ClassFraction(valid_mask);
    
    % 3. 创建目标网格 (对应高分辨率的行列坐标)
    % 使用 linspace 确保从 1 到 xL 均匀分布 xH 个点，保证尺寸精确
    [Yq, Xq] = meshgrid(linspace(1, yL, yH), linspace(1, xL, xH));
    
    % 4. 执行插值
    if isempty(z_valid)
        % 如果全图都是云(NaN)，则返回全 NaN 矩阵
        ClassPoss = nan(xH, yH);
    else
        % 使用 griddata 插值，'natural' 或 'cubic' 都可以
        % 注意：griddata 的输入顺序是 x, y, v, xq, yq
        % 这里的 x 对应列坐标(Y矩阵)，y 对应行坐标(X矩阵)
        try
            ClassPoss = griddata(y_valid, x_valid, z_valid, Yq, Xq, Method);
        catch
            % 如果点太少导致插值失败，降级为 nearest
            ClassPoss = griddata(y_valid, x_valid, z_valid, Yq, Xq, 'nearest');
        end
    end
    
    % 处理插值可能产生的边界 NaN (griddata 不擅长外推)
    % 如果有必要，可以将剩余的 NaN 填充为 0 或其他值，这里暂时保持 NaN
end