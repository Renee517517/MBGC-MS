clear; clc;
code_dir = fileparts(mfilename('fullpath'));
addpath(genpath(code_dir));

%% 数据集设置
ds = {'Toy_Density_NonSpherical'};
datapath = fullfile(code_dir, 'data');

%% 参数
lambda1 = 0.01;    % 互补图稀疏性正则化参数
lambda2 = 0.01;     % 一致性图正则化参数
mean_shift_bandwidth = 0.3; % 均值漂移带宽参数
anchor_update_interval = 5; % 锚点更新间隔

for di = 1:length(ds)
    dataname = ds{di};
    load(fullfile(datapath, [dataname, '.mat']));
    %X = fea; 
    %Y = gt;
    num_views = length(X);
    
    %% 数据预处理
    for v = 1:num_views
        a = max(X{v}(:));
        X{v} = double(X{v}./a);
    end
    
    anchor_rate = 0.5; 
    c = length(unique(Y));
    
    %% 设置选项
    opt1.style = 5; 
    opt1.IterMax = 50;
    opt1.toy = 0;
    opt1.lambda1 = lambda1;
    opt1.lambda2 = lambda2;
    opt1.mean_shift_bandwidth = mean_shift_bandwidth;
    opt1.anchor_update_interval = anchor_update_interval;
    
    %% 显示聚类过程
    figure('Name', sprintf('Clustering Process for %s', dataname), 'Position', [50, 50, 1600, 400]);
    opt1.vis_iters = [1, 25, 50]; 

    tic;
    [P, alpha, label, C, R, convergence_curve] = FastmultiCLR_MS(X, Y, c, anchor_rate, opt1, 50, 0);
    time = toc;
    
    [result] = Clustering8Measure(Y, label);
    
    fprintf('Dataset:%s\t ACC:%.4f\t NMI:%.4f\t Purity:%.4f\t Fscore:%.4f\t Time:%.4f\n\n',...
            dataname, result(1), result(2), result(3), result(6), time);
    
    %fid = fopen('allresult_ms.txt','a');
    %fprintf(fid,'Dataset:%s\t ACC:%.4f\t NMI:%.4f\t Purity:%.4f\t Fscore:%.4f\t Time:%.4f\n\n',...
            %dataname, result(1), result(2), result(3), result(6), time);
    %fclose(fid);



    %% 绘制收敛曲线
    % 目标函数
    figure;
    plot(1:length(convergence_curve), convergence_curve, 'b-', 'LineWidth', 2);
    xlabel('迭代次数');
    ylabel('目标函数值');
    title('(a)目标函数值随迭代次数的变化');
    grid on;
    
    %saveas(gcf, sprintf('convergence_%s.png', dataname));

    % 权重
    figure;
    plot(1:length(alpha), alpha, 'b-', 'LineWidth', 2);
    xlabel('迭代次数');
    ylabel('视图权重\alpha_v');
    title('(b)各视图权重\alpha_v 收敛曲线');
    grid on;
    
    %saveas(gcf, sprintf('alpha_convergence_%s.png', dataname));

%     %% ===== 图1 & 图2：参数与锚点敏感性分析（Caltech101-7） =====
%     % 说明：为了加速扫描，这里关闭 FastmultiCLR_MS 内部的可视化
%     opt_sweep = opt1; 
%     opt_sweep.vis_iters = [];  % 结合①处改动可避免计算 t-SNE
% 
%     % ---------- 图1：正则化参数敏感性分析（β≡lambda1，γ≡lambda2） ----------
%     beta_list  = [1e-4 5e-4 1e-3 5e-3 1e-2 5e-2 1e-1];
%     gamma_list = [1e-4 5e-4 1e-3 5e-3 1e-2 5e-2 1e-1];
% 
%     acc_beta = zeros(numel(beta_list),1);
%     nmi_beta = zeros(numel(beta_list),1);
%     acc_gamma = zeros(numel(gamma_list),1);
%     nmi_gamma = zeros(numel(gamma_list),1);
% 
%     % 扫描 β = lambda1
%     for ib = 1:numel(beta_list)
%         optb = opt_sweep; 
%         optb.lambda1 = beta_list(ib);  % β
%         [~,~,label_b,~,~,~] = FastmultiCLR_MS(X, Y, c, anchor_rate, optb, 50, 0);
%         res_b = Clustering8Measure(Y, label_b);
%         acc_beta(ib) = res_b(1);   % ACC
%         nmi_beta(ib) = res_b(2);   % NMI
%     end
% 
%     % 扫描 γ = lambda2
%     for ig = 1:numel(gamma_list)
%         optg = opt_sweep; 
%         optg.lambda2 = gamma_list(ig); % γ
%         [~,~,label_g,~,~,~] = FastmultiCLR_MS(X, Y, c, anchor_rate, optg, 50, 0);
%         res_g = Clustering8Measure(Y, label_g);
%         acc_gamma(ig) = res_g(1);  % ACC
%         nmi_gamma(ig) = res_g(2);  % NMI
%     end
% 
%     % 绘图：图1（两个子图）
%     figure('Name', '图1 参数敏感性（Caltech101-7）', 'Position', [100,100,1200,450]);
% 
%     subplot(1,2,1);
%     semilogx(beta_list, acc_beta, '-o','LineWidth',1.8); hold on;
%     semilogx(beta_list, nmi_beta, '-s','LineWidth',1.8); grid on;
%     xlabel('\beta'); ylabel('指标值');
%     title('(a) ACC / NMI 随 \beta 变化');
%     legend({'ACC','NMI'}, 'Location','best');
% 
%     subplot(1,2,2);
%     semilogx(gamma_list, acc_gamma, '-o','LineWidth',1.8); hold on;
%     semilogx(gamma_list, nmi_gamma, '-s','LineWidth',1.8); grid on;
%     xlabel('\gamma'); ylabel('指标值');
%     title('(b) ACC / NMI 随 \gamma 变化');
%     legend({'ACC','NMI'}, 'Location','best');
% 
%     % ---------- 图2：锚点数量对性能与效率的影响 ----------
%     anchor_list = 0.1:0.1:0.9;  % 锚点比例（可按需增减）
%     acc_anchor  = zeros(numel(anchor_list),1);
%     nmi_anchor  = zeros(numel(anchor_list),1);
%     time_anchor = zeros(numel(anchor_list),1);
% 
%     for ia = 1:numel(anchor_list)
%         t0 = tic;
%         [~,~,label_a,~,~,~] = FastmultiCLR_MS(X, Y, c, anchor_list(ia), opt_sweep, 50, 0);
%         time_anchor(ia) = toc(t0);
%         res_a = Clustering8Measure(Y, label_a);
%         acc_anchor(ia) = res_a(1);
%         nmi_anchor(ia) = res_a(2);
%     end
% 
%     % 绘图：图2（两个子图）
%     figure('Name', '图2 锚点数量影响（Caltech101-7）', 'Position', [120,120,1200,450]);
% 
%     subplot(1,2,1);
%     plot(anchor_list, acc_anchor, '-o','LineWidth',1.8); hold on;
%     plot(anchor_list, nmi_anchor, '-s','LineWidth',1.8); grid on;
%     xlabel('锚点比例'); ylabel('指标值');
%     title('(a) ACC / NMI 随锚点比例变化');
%     legend({'ACC','NMI'}, 'Location','best');
% 
%     subplot(1,2,2);
%     plot(anchor_list, time_anchor, '-o','LineWidth',1.8); grid on;
%     xlabel('锚点比例'); ylabel('运行时间 (s)');
%     title('(b) 运行时间 随锚点比例变化');

    clear X result time label
end
