function densities = compute_density(X, points, bandwidth)
% 计算点集的密度估计
    n_points = size(points, 1);
    densities = zeros(n_points, 1);
    
    for i = 1:n_points
        dists = sqrt(sum((X - points(i, :)).^2, 2));
        densities(i) = sum(exp(-dists.^2 / (2 * bandwidth^2)));
    end
end