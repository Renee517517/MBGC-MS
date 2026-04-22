function C_new = update_consensus_graph(P, R, alpha, lambda2, n_view)
% 使用SVT更新一致性图C，施加低秩约束

    % 计算加权平均
    sum_alpha = sum(alpha);
    weighted_sum = zeros(size(P));
    for v = 1:n_view
        weighted_sum = weighted_sum + alpha(v) * (P - R{v});
    end
    M = weighted_sum / sum_alpha;

    % 使用奇异值阈值（SVT）求解核范数正则化问题
    [U, S, V] = svd(M, 'econ');
    s = diag(S);
    
    % 软阈值操作
    s_soft = max(s - lambda2 / (2 * sum_alpha), 0);
    
    % 重建矩阵
    C_new = U * diag(s_soft) * V';
    C_new = max(C_new, 0); 
end
