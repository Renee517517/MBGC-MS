function [mode, members] = mean_shift_single_point(data, start_point, bandwidth, stopThresh)
% 对单个点执行Mean-Shift算法

    mode = start_point;
    members = [];
    maxIter = 100;
    
    for iter = 1:maxIter
        % 计算距离
        dists = sqrt(sum((data - mode).^2, 1));
        
        % 找到带宽内的点
        in_bandwidth = find(dists < bandwidth);
        members = unique([members in_bandwidth]);
        
        if isempty(in_bandwidth)
            break;
        end
        
        % 计算权重
        weights = exp(-dists(in_bandwidth).^2 / (2 * bandwidth^2));
        
        % 计算加权均值
        new_mode = sum(data(:, in_bandwidth) .* weights, 2) / sum(weights);
        
        % 检查收敛
        if norm(new_mode - mode) < stopThresh
            mode = new_mode;
            break;
        end
        
        mode = new_mode;
    end
end