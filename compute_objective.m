function obj = compute_objective(P, C, R, alpha, lambda1, lambda2)
% 计算目标函数值
    n_view = length(R);
    obj1 = 0;
    for v = 1:n_view
        obj1 = obj1 + alpha(v) * norm(C + R{v} - P, 'fro')^2;
    end
    
    obj2 = lambda1 * sum(cellfun(@(x) norm(x, 1), R));
    
    % 计算核范数 (奇异值之和)
    [~, S, ~] = svd(C, 'econ');
    obj3 = lambda2 * sum(diag(S));
    
    obj = obj1 + obj2 + obj3;
end