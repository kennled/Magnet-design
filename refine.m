%% 合并参数与 fitness 并剔除重复行 (Carry fitness when deduping, but exclude it from PCA)
numRuns = 1;
dupCounts = zeros(numRuns,1);

for r = 1:numRuns
    fname = sprintf('ga_top2500_run_%02d.mat', r);
    data = load(fname,'resultMatrix');
    params  = data.resultMatrix(:,1:end-1);  % 参数列 / parameter columns
    fitness = data.resultMatrix(:,end);      % fitness 列 / fitness column
    if r == 1
        unionParams  = params;
        unionFitness = fitness;
        dupCounts(r) = 0;
    else
        isDup = ismember(params, unionParams, 'rows');
        dupCounts(r) = sum(isDup);
        newParams  = params(~isDup, :);
        newFitness = fitness(~isDup);
        unionParams  = [unionParams;  newParams];
        unionFitness = [unionFitness; newFitness];
    end
end

%% PCA 分析 (PCA on parameters only, fitness not included)
Z = unionParams;  
% 按步长缩放 / scale by step sizes
stepR = 12; stepG = 10; stepY = 1;
radiusCols = 1:3:size(Z,2);
gapCols    = 2:3:size(Z,2);
yCols      = 3:3:size(Z,2);
Z(:,radiusCols) = Z(:,radiusCols) / stepR;
Z(:,gapCols)    = Z(:,gapCols)    / stepG;
Z(:,yCols)      = Z(:,yCols)      / stepY;

% 执行 PCA / perform PCA
[coeff, score, ~, ~, explained] = pca(Z);

figure;
plot(1:numRuns, dupCounts, '-o', 'LineWidth',1.5);
xlabel('Run Number'); ylabel('Duplicate Rows Count');
title('Duplicate Parameter Rows Across GA Runs');
grid on;

% 绘制累积解释方差 / plot cumulative explained variance
cumExplained = cumsum(explained);
figure;
plot(cumExplained, '-o','LineWidth',1.5);
grid on;
xlabel('Number of Components');
ylabel('Cumulative Explained Variance (%)');
title('PCA Cumulative Explained Variance');
hold on;
yline(90,'--r','90% Threshold','LabelHorizontalAlignment','right');
hold off;

pc1 = score(:,1);
pc2 = score(:,2);
fitnessUnion = unionFitness;             % 对应参数集的 fitness

% 散点图
figure;
scatter(pc1, pc2, 36, fitnessUnion, 'filled');
xlabel('PC1'); ylabel('PC2');
title('Fitness Scatter over PC1-PC2');
colorbar;
colormap jet;

%% 4) K-means 分成 3 组，并在同一张图上用相同 colormap 绘制每组的 fitness 曲面
%  Perform 3-cluster K-means on PC1/PC2, then overlay each cluster’s interpolated fitness surface
[idx, ~] = kmeans([pc1, pc2], 3, 'Replicates', 5);

% 定义统一网格 / define common grid
nx = 50; ny = 50;
xi = linspace(min(pc1), max(pc1), nx);
yi = linspace(min(pc2), max(pc2), ny);
[GX, GY] = meshgrid(xi, yi);

figure; hold on;
for c = 1:3
    % 提取当前簇的点 / extract cluster points
    mask = (idx == c);
    x_c = pc1(mask);
    y_c = pc2(mask);
    f_c = fitnessUnion(mask);
    
    % 插值 / interpolate onto grid
    GZ = griddata(x_c, y_c, f_c, GX, GY, 'natural');
    
    % 绘制曲面，统一使用 FaceColor='interp'，映射到 colormap
    surf(GX, GY, GZ, ...
        'EdgeColor', 'none', ...
        'FaceColor', 'interp', ...
        'FaceAlpha', 0.6);
end

% 统一配色和标注 / common colormap & labels
colormap jet;
colorbar;
xlabel('PC1'); ylabel('PC2'); zlabel('Fitness');
title('Clustered Fitness Surfaces over PC1–PC2');
view(45,30);
grid on;
hold off;

