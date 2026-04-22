function [anchor, indices] = mean_shift_anchor(X, bandwidth, m)
% 使用Mean-Shift算法生成锚点
% X: 输入数据矩阵 (n x d)
% bandwidth: Mean-Shift带宽参数
% m: 需要选择的锚点数量

    [n, d] = size(X);
    
    % 使用子采样加速Mean-Shift
    subsample_idx = randperm(n, min(n, 1000));
    X_subsample = X(subsample_idx, :);
    
    [clustCent, ~, ~] = MeanShiftCluster(X_subsample', bandwidth);
    % 确保 clustCent 是列向量组成的矩阵
    if isempty(clustCent)
        mode_points = X(randperm(n, m), :);
    else
        mode_points = clustCent';
        
        % 如果找到的模式点不足，添加随机点
        if size(mode_points, 1) < m
            additional_points = m - size(mode_points, 1);
            rand_idx = randperm(n, additional_points);
            mode_points = [mode_points; X(rand_idx, :)];
        end
    end
    
    % 选择前m个模式点作为锚点
    if size(mode_points, 1) > m
        densities = compute_density(X, mode_points, bandwidth);
        [~, idx] = sort(densities, 'descend');
        anchor = mode_points(idx(1:m), :);
    else
        anchor = mode_points;
    end
    
    % 找到原始数据中最近的点的索引
    indices = knnsearch(X, anchor);
end