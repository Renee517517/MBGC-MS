function X_soft = soft_threshold(X, threshold)
% 软阈值函数
    X_soft = sign(X) .* max(abs(X) - threshold, 0);
end