function local_bandwidths = compute_local_bandwidth(X, anchors, global_bandwidth)
% 计算每个样本的局部带宽
    n = size(X, 1);
    m = size(anchors, 1);
    
    % 计算所有样本到所有锚点的距离
    D = L2_distance_1(X', anchors');
    
    % 对每个样本，找到最近的锚点距离
    [min_dists, ~] = min(D, [], 2);
    
    % 局部带宽为全局带宽与最近距离的加权平均
    local_bandwidths = global_bandwidth * 0.5 + 0.5 * min_dists;
end