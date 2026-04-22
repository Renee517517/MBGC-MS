function [clustCent, data2cluster, cluster2dataCell] = MeanShiftCluster(data, bandwidth)
% Mean-Shift聚类
% 输入: data - 矩阵
%       bandwidth - 带宽参数
% 输出: clustCent - 聚类中心
%       data2cluster - 样本所属的聚类
%       cluster2dataCell - 聚类包含的样本

    [d, N] = size(data);
    
    %% 初始化
    stopThresh = 1e-3 * bandwidth; % 停止阈值
    clustMembsCell = {};           % 聚类成员
    beenVisitedFlag = zeros(1, N); % 访问标记
    numInitPoints = N;             % 使用所有点作为初始点
    clusterVotes = zeros(1, N);    % 聚类投票
    clustCent = [];                %初始化clustCent为空矩阵

    % 点索引
    initPtInds = 1:N;
    
    % 创建等待栏
    % hWait = waitbar(0, 'Running Mean-Shift clustering');
    
    %% 对所有点进行Mean-Shift
    for k = 1:numInitPoints
        ptInd = initPtInds(k);
        if beenVisitedFlag(ptInd)
            continue;
        end
        
        % 获取当前点
        x = data(:, ptInd);
        
        % 运行Mean-Shift直到收敛
        [x, members] = mean_shift_single_point(data, x, bandwidth, stopThresh);
        
        % 检查是否与现有聚类足够接近
        foundCluster = 0;
        for c = 1:length(clustMembsCell)
            distToOther = norm(x - clustCent(:, c));
            if distToOther < bandwidth/2 
                % 合并到现有聚类
                clustMembsCell{c} = unique([clustMembsCell{c} members]);
                clusterVotes(c) = clusterVotes(c) + 1;
                foundCluster = 1;
                break;
            end
        end
        
        if ~foundCluster % 创建新聚类
            clustMembsCell{end+1} = members;
            if isempty(clustCent)
                clustCent = x; 
            else
                clustCent(:, end+1) = x; 
            end
            clusterVotes(end+1) = 1;
        end
        
        % 标记所有成员为已访问
        beenVisitedFlag(members) = 1;
        
        % 更新等待栏
        % waitbar(k/numInitPoints, hWait);
    end
    
    % 关闭等待栏
    % close(hWait);
    
    %% 处理输出
    numClust = length(clustMembsCell);
    data2cluster = zeros(1, N);
    cluster2dataCell = cell(1, numClust);
    
    for c = 1:numClust
        cluster2dataCell{c} = clustMembsCell{c};
        data2cluster(clustMembsCell{c}) = c;
    end
end