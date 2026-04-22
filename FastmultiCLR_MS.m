function [P, alpha, label, C, R, convergence_curve] = FastmultiCLR_MS(X, Y_gt, c, anchor_rate, opts, Iter, isGraph)
% 一致性-互补性分解和Mean-Shift锚点

    if (~exist('opts','var'))
        opts.style = 5;  
        opts.toy = 0;
        opts.IterMax = 50;
        opts.lambda1 = 0.01;
        opts.lambda2 = 0.1;
        opts.mean_shift_bandwidth = 0.5;
        opts.anchor_update_interval = 5;
    end
    
    IterMax = opts.IterMax;
    lambda1 = opts.lambda1;
    lambda2 = opts.lambda2;
    bandwidth = opts.mean_shift_bandwidth;
    anchor_update_interval = opts.anchor_update_interval;
    
    if nargin < 6
        isGraph = 0;
    end 
    
    convergence_curve = zeros(Iter, 1);

    if isGraph == 1
        B = X;
        n_view = length(X);
        [n, m] = size(X{1});
    else
        k = 10;
        if isfield(opts,'k')
            k = opts.k;
        end
        
        n_view = length(X);
        n = size(X{1},1);
        XX = [];
        for v = 1:length(X)
            XX = [XX X{v}];
        end
        
        m = fix(n*anchor_rate);
        B = cell(n_view,1);
        centers = cell(n_view,1);
        
        %% 锚点选择
        if opts.style == 5 
            for v = 1:n_view
                [centers{v}, ind] = mean_shift_anchor(X{v}, bandwidth, m);
            end
        else
            % 保留原有的锚点选择方法
            [~,ind,~] = graphgen_anchor(XX,m);
            for v = 1:n_view
                centers{v} = X{v}(ind, :);
            end
        end
        
        %% 自适应带宽构建单视图二分图
        for v = 1:n_view
            % 计算样本到锚点的距离
            D = L2_distance_1(X{v}', centers{v}');
            
            % 计算每个样本的局部带宽
            local_bandwidths = compute_local_bandwidth(X{v}, centers{v}, bandwidth);
            
            % 使用自适应带宽计算相似度
            B{v} = zeros(n, m);
            for ii = 1:n
                % 计算自适应高斯相似度
                adaptive_sim = exp(-D(ii, :).^2 ./ (2 * local_bandwidths(ii)^2));
                
                % 只保留前k个最近锚点的连接
                [~, idx] = sort(D(ii, :), 'ascend');
                adaptive_sim(idx(k+1:end)) = 0;
                
                % 行归一化
                if sum(adaptive_sim) > 0
                    B{v}(ii, :) = adaptive_sim / sum(adaptive_sim);
                else
                    B{v}(ii, idx(1)) = 1; % 至少连接一个最近锚点
                end
            end
        end
    end
    
    %fprintf('Performing t-SNE for visualization (this may take a moment)... \n');
    %tsne_coords = tsne(XX, 'NumDimensions', 2);
    %vis_plot_idx = 1; % 初始化子图索引
    % 仅在需要可视化时才计算 t-SNE（参数敏感性扫描时会关闭 vis_iters）
    if isfield(opts, 'vis_iters') && ~isempty(opts.vis_iters)
        fprintf('Performing t-SNE for visualization (this may take a moment)... \n');
        tsne_coords = tsne(XX, 'NumDimensions', 2);
        vis_plot_idx = 1; % 初始化子图索引
    end

    %% 初始化变量
    alpha(:,1) = ones(n_view,1)./n_view;
    
    % 初始化一致性图C和互补图R
    C = zeros(n, m);
    for v = 1:n_view
        C = C + B{v};
    end
    C = C / n_view;
    
    R = cell(n_view, 1);
    for v = 1:n_view
        R{v} = max(0, B{v} - C); 
    end
    
    P = C; % 初始联合图设为一致性图
    
    % 准备向量化形式用于alpha更新
    for v = 1:n_view
        BB(:,v) = reshape(B{v}, [n*m 1]);
    end
    A_mat = BB'*BB;
    
    %% 主优化循环
    for it = 1:Iter
        % 打印进度
        fprintf('Iteration %d/%d...\n', it, Iter);
        
        %% (a) 更新联合图P 施加拉普拉斯秩约束
        % 基于各视图一致性+互补项的加权和，形成 G
        G = zeros(n, m);
        for v = 1:n_view
            G = G + alpha(v) * (C + R{v});
        end

        % 数值安全：非负投影，避免出现极小负数
        G = max(G, 0);

        % 构造增广相似矩阵 S(G) = [0, G; G', 0]
        S = [sparse(n,n), sparse(G); sparse(G'), sparse(m,m)];

        % 归一化拉普拉斯 L̃ = I - D^{-1/2} S D^{-1/2}
        d  = full(sum(S, 2));              
        d(d == 0) = 1;                      
        Dmh = spdiags(1 ./ sqrt(d), 0, n+m, n+m);
        L = speye(n+m) - Dmh * S * Dmh;    

        % 取L的最小c个特征向量
        opts1 = struct('issym', true, 'isreal', true, 'tol', 1e-4, 'maxit', 500);
        try
            [F, ~] = eigs(L, c, 'smallestreal', opts1);
        catch
            [F, ~] = eigs(double(L), c, 'smallestreal', opts1);
        end

        % 拆分指标向量并用 Ky Fan 投影恢复 P
        F1 = F(1:n,   :);   % 样本端
        F2 = F(n+1:end, :); % 锚点端

        P_new = F1 * F2';          
        P_new = max(P_new, 0);     

        % 行归一化
        rowsum = sum(P_new, 2)+ 1e-8;
        rowsum(rowsum == 0) = 1;   
        P_new = bsxfun(@rdivide, P_new, rowsum);

        % 做行 Top-k 再归一化
        % k = min(k_anchor, m);     
        % P_new = topk_row_sparse(P_new, k);

        P = 0.7 * P + 0.3 * P_new;

        if isfield(opts, 'vis_iters') && ismember(it, opts.vis_iters)
            fprintf('--- Generating visualization for iteration %d ---\n', it);
            
            [label_interim, ~] = kmeans(F1, c, 'Replicates', 5);
            label_mapped = bestMap(Y_gt, label_interim);
            
            % 3. 绘制子图
            subplot(1, length(opts.vis_iters), vis_plot_idx);
            gscatter(tsne_coords(:,1), tsne_coords(:,2), label_mapped);
            title(sprintf('Iteration %d', it));
            if vis_plot_idx == 1; legend('show', 'Location', 'best'); else; legend('hide'); end
            axis off;
            
            vis_plot_idx = vis_plot_idx + 1;
            drawnow;
        end
        
        %% (b) 更新互补图R 使用软阈值
        for v = 1:n_view
            R{v} = soft_threshold(P - C, lambda1 / (2 * alpha(v)));
            R{v} = max(R{v}, 0); 
        end
        
        %% (c) 更新一致性图C 使用核范数正则化
        %C = update_consensus_graph(P, R, alpha, lambda2, n_view);
        C = update_consensus_graph(P, R, alpha(:, it), lambda2, n_view);
        C = max(C, 0); % 确保非负
        
        %% (d) 更新视图权重alpha
        p_vec = reshape(P, [n*m 1]);
        s = 2 * BB' * p_vec;
        [alpha_new, ~] = SimplexQP_acc(A_mat, s);
        alpha(:, it+1) = 0.8 * alpha(:, it) + 0.2 * alpha_new;
        
        %% (e) 计算目标函数值
        obj_val_term1 = 0;
        for v = 1:n_view
            % 加权重构误差项
            obj_val_term1 = obj_val_term1 + alpha(v, it+1) * norm(C + R{v} - P, 'fro')^2;
        end

        % 互补图稀疏正则项
        obj_val_term2 = lambda1 * sum(cellfun(@(x) norm(x, 1), R));

        % 一致性图正则项
        [~, S_C, ~] = svd(C, 'econ');
        obj_val_term3 = lambda2 * sum(diag(S_C));

        % 最终的目标函数值
        obj_value = obj_val_term1 + obj_val_term2 + obj_val_term3;

        % 赋值给收敛曲线
        obj_values(it) = obj_value;
        convergence_curve(it) = obj_value;
        
        %% (f) 检查收敛条件
        if it > 1
            alpha_diff = norm(alpha(:, it+1) - alpha(:, it), 'fro');
            obj_diff = abs(obj_values(it) - obj_values(it-1)) / abs(obj_values(it-1));
            if alpha_diff < 1e-4 && obj_diff < 1e-4
                fprintf('Converged at iteration %d.\n', it);
                break;
            end

        end
        
        %% (g) 定期更新锚点和单视图图
        if mod(it, anchor_update_interval) == 0 && it < Iter && opts.style == 5
            fprintf('Updating anchors at iteration %d...\n', it);
            
            % t更新锚点
            for v = 1:n_view
                [centers{v}, ~] = mean_shift_anchor(X{v}, bandwidth, m);
            end
            
            % 重新计算单视图图
            for v = 1:n_view
                D = L2_distance_1(X{v}', centers{v}');
                local_bandwidths = compute_local_bandwidth(X{v}, centers{v}, bandwidth);
                
                B{v} = zeros(n, m);
                for ii = 1:n
                    adaptive_sim = exp(-D(ii, :).^2 ./ (2 * local_bandwidths(ii)^2));
                    [~, idx] = sort(D(ii, :), 'ascend');
                    adaptive_sim(idx(k+1:end)) = 0;
                    
                    if sum(adaptive_sim) > 0
                        B{v}(ii, :) = adaptive_sim / sum(adaptive_sim);
                    else
                        B{v}(ii, idx(1)) = 1;
                    end
                end
            end
            
            %  warm-start: 用当前值重新初始化C和R
            new_C = zeros(n, m);
            for v = 1:n_view
                new_C = new_C + B{v};
            end
            new_C = new_C / n_view;
            
            % 投影到当前解附近
            C = 0.5 * C + 0.5 * new_C;
            
            for v = 1:n_view
                R{v} = max(0, B{v} - C);
            end
            
            % 更新BB矩阵
            for v = 1:n_view
                BB(:,v) = reshape(B{v}, [n*m 1]);
            end
            A_mat = BB'*BB;
        end
    end
    
    % 截断收敛曲线
    convergence_curve = convergence_curve(1:it);

    % 最终聚类
    G = zeros(n, m);
    for v = 1:n_view
        G = G + alpha(v, end) * (C + R{v});
    end
    [label, ~, P, ~, ~, ~] = coclustering_bipartite_fast1(G, c, IterMax);
end
