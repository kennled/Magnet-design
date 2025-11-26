tic;
load('allBz.mat');         % 加载枚举得到的 allBz / load enumeration results

ring_number = 4;           % 环数 / number of rings

radii_ranges_all = cell(ring_number,1);
y_ranges_all     = cell(ring_number,1);
for ring = 1:ring_number
    radii_ranges_all{ring} = 170:10:300;   % 半径选项 170~300 步长5 / R = 170:5:300 (mm)
        y_ranges_all{ring}     = 0:10:200;     % 磁条高度 0~200 步长5 / Y = 0:5:200 (mm)
end

allFields = cell(ring_number,1);
allParams = cell(ring_number,1);

% 重建 allFields 和 allParams / build parameter & field lists
for ring = 1:ring_number
    R_list = radii_ranges_all{ring};
    y_list = y_ranges_all{ring};
    
    % 总配置数 / total configs
    nConfigs = numel(R_list)*numel(y_list);
    paramsList = zeros(nConfigs,3);       % 每行 [R, gap=0, Y]
    tmpFields  = [];                      % 将累积所有场向量
    
    idx_cfg = 0;
    for ri = 1:numel(R_list)
        for yi = 1:numel(y_list)
            idx_cfg = idx_cfg + 1;
            R = R_list(ri);
            Y = y_list(yi);
            paramsList(idx_cfg,:) = [R, 0, Y];  % G 固定为 0 / gap fixed 0
            
            % 从 allBz 中提取对应的场矩阵 / extract Bz matrix
            Bz_cell = allBz{ring}{ri};     % 第 ri 个半径对应的 cell
            fld = Bz_cell{yi};              % 第 yi 个层数
            tmpFields(idx_cfg,:) = fld(:)';% 展平为行向量
        end
    end
    
    % 去掉含 NaN 的列 / remove columns with any NaN
    validCols = ~any(isnan(tmpFields),1);
    allFields{ring} = tmpFields(:, validCols);
    allParams{ring} = paramsList;
end

% GA 设置 / GA settings
nvars  = ring_number;
lb     = ones(1, nvars);                         % 下界 / lower bounds
ub     = cellfun(@(P) size(P,1), allParams);     % 上界 / upper bounds
intcon = 1:nvars;                                % 整数变量索引

options = optimoptions('ga', 'Display', 'off', 'UseParallel', true, 'PopulationSize', 25000, 'MaxGenerations', 200, 'CrossoverFraction', 0.45, 'EliteCount', round(25000*0.10), 'PlotFcn', {@gaplotbestf});

fun = @(x) gaObjective(x, allFields);

% 运行遗传算法 / run GA
[x_opt, fval, exitflag, output, population, scores] = ...
    ga(@(x) gaObjective(x, allFields), nvars, [], [], [], [], ...
       ones(1,nvars), cellfun(@(P) size(P,1), allParams), [], 1:nvars, options);

% — 1） Extract elite indices
eliteCount = options.EliteCount;
[~, sortedIdx] = sort(scores, 'ascend');
eliteIdx = sortedIdx(1:eliteCount);
elitePop = population(eliteIdx, :);    % 2500×nvars 的索引矩阵

% — 2） Map indices → real params
numElite = size(elitePop,1);
eliteParams = zeros(numElite, nvars*3);
for j = 1:numElite
    popVec = elitePop(j, :);           % 该个体的索引向量
    row = zeros(1, nvars*3);
    for i = 1:nvars
        row((i-1)*3+1 : i*3) = allParams{i}(popVec(i), :);
    end
    eliteParams(j, :) = row;           % 真实 [R,gap,Y] 展平
end

% — 3）k-means on real params
numClusters = 10;
[idxCluster, centers] = kmeans(eliteParams, numClusters, 'Replicates', 10);

% — 4）Compute dist & mins
distMat = squareform(pdist(centers));
distMat(1:numClusters+1:end) = Inf;
[minVal, minIdx] = min(distMat, [], 2);

% — 5）Plot histogram
figure;
histogram(minVal);
title('Histogram of Min Distances per Row');
xlabel('Distance');
ylabel('Frequency');
grid on;


best_param_matrix = zeros(numClusters, nvars*3);
for c = 1:numClusters
    members = find(idxCluster == c);
    [~, loc] = min(scores(members));       % 找到当前组最优个体索引
    bestIdx  = members(loc);
    popVec   = population(bestIdx, :);     % 该个体在各 ring 的配置索引
    best_scores(c) = scores(bestIdx);  
    % 将索引转换为真实参数 [R, gap, Y] 并平铺  
    row = zeros(1, nvars*3);
    for i = 1:nvars
        row((i-1)*3+1 : i*3) = allParams{i}(popVec(i), :);
    end
    best_param_matrix(c, :) = row;
end

disp('=== Best fitness for each of the 5 clusters ===');
disp(best_scores);

% 输出最佳参数 / display best parameters
best_params = zeros(nvars,3);
for i = 1:nvars
    best_params(i,:) = allParams{i}(x_opt(i),:);
end

disp('bestparam [R, gap, Y] per ring:');
disp(best_params);
fprintf('Best fitness: %.4f\n', fval);

%% GA 目标函数 / GA objective function
function f = gaObjective(x, allFields)
    comb = zeros(1, size(allFields{1},2));
    for k = 1:numel(allFields)
        idx = round(x(k));
        comb = comb + allFields{k}(idx,:);
    end
    m = mean(comb);
    if m > 140 && m<160  
        f = (max(comb) - min(comb)) / m*1000000;   
    else
        f = inf;                          
    end
end
toc;