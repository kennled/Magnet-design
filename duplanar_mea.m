load('allBz.mat');  % 你新保存的包含 degree 的 allBz

z_steps = 0:2:100;
dz = 5;
radius_sphere = 100;

num_r = numel(radii_range);
num_d = numel(degree_range);
num_z = numel(z_steps);

% 每一张图要用到的 z 切片点数（用于平均）
points_per_slice = zeros(num_z,1);
for s = 1:num_z
    zz = z_steps(s);
    r_circle = sqrt(radius_sphere^2 - zz^2);
    if r_circle == 0
        points_per_slice(s) = 1;
    else
        points_per_slice(s) = round(2*pi * r_circle / 5 / 4);
    end
end

% 初始化所有梯度：大小为 [Z, R, D]
gradients = zeros(num_z-1, num_r, num_d);

for r_idx = 1:num_r
    for d_idx = 1:num_d
        Bz_values = allBz{r_idx, d_idx};
        idx = [0; cumsum(points_per_slice)];
        meanBz = zeros(num_z,1);
        for s = 1:num_z
            Bz_slice = Bz_values(idx(s)+1 : idx(s+1));
            meanBz(s) = mean(Bz_slice);
        end
        gradients(:, r_idx, d_idx) = diff(meanBz) / dz;
    end
end



figure;
hold on;

cmap = parula(num_r * num_d);  % 配色表
legend_text = strings(num_r * num_d, 1);

plot_idx = 1;
for r_idx = 1:num_r
    for d_idx = 1:num_d
        grad_line = gradients(:, r_idx, d_idx);
        plot(z_steps(1:end-1), grad_line, 'Color', cmap(plot_idx,:), 'LineWidth', 1.1);
        legend_text(plot_idx) = ['R=', num2str(radii_range(r_idx)), ', deg=', num2str(degree_range(d_idx))];
        plot_idx = plot_idx + 1;
    end
end

xlabel('Z position (mm)');
ylabel('dBz/dz (mT/mm)');
title('Gradient vs Z for all (R, degree) configs');
grid on;
colormap(cmap);

% 可选：加图例（太多时建议不要）
% legend(legend_text, 'Location', 'eastoutside');

hold off;
% 第一步：把所有梯度曲线 reshape 成二维矩阵，每行一个配置
% shape: [num_configs × num_z-1]
grad_mat = reshape(gradients, [num_z-1, num_r * num_d])';  % 转置后每行是一个样本

% 第二步：执行 k-means 聚类
k = 20;
rng(1);  % 保证可重复
[idx_cluster, C] = kmeans(grad_mat, k, 'Distance', 'sqeuclidean', 'Replicates', 5);

% 第三步：可视化每个 cluster 中的曲线
figure;
tiledlayout(4,5, 'Padding', 'compact', 'TileSpacing', 'compact');

for cluster_id = 1:k
    nexttile;
    hold on;
    members = find(idx_cluster == cluster_id);
    for m = 1:length(members)
        plot(z_steps(1:end-1), grad_mat(members(m), :), 'LineWidth', 1);
    end
    plot(z_steps(1:end-1), C(cluster_id,:), 'k--', 'LineWidth', 2); % 聚类中心
    hold off;
    title(['Cluster ', num2str(cluster_id), ' (', num2str(length(members)), ' configs)']);
    xlabel('Z (mm)');
    ylabel('dBz/dz');
    grid on;
end

sgtitle('K-means Clustering of Gradient Curves (k=20)');

% 已有 grad_mat: [num_configs × num_z-1]
[coeff, score_pca, latent, tsquared, explained] = pca(grad_mat);

% explained 是每个主成分解释的百分比（总和约 100）

% --- 📊 画出每个主成分的解释比 ---
figure;
subplot(1,2,1);
bar(explained, 'FaceColor', [0.2 0.6 0.9]);
xlabel('Principal Component');
ylabel('Explained Variance (%)');
title('Explained Variance per PC');
grid on;

% --- 📈 累积解释比例 ---
cum_explained = cumsum(explained);
subplot(1,2,2);
plot(cum_explained, '-o', 'LineWidth', 2, 'Color', [0.8 0.2 0.2]);
xlabel('Number of Components');
ylabel('Cumulative Explained Variance (%)');
title('Cumulative Explained Variance');
grid on;
ylim([0 100]);

sgtitle('PCA Explained Variance Analysis');


%% --- PCA ---
[coeff, score_pca] = pca(grad_mat);
X_pca = score_pca(:, 1:5); 
idx_pca = kmeans(X_pca, k);

% --- t-SNE ---
X_tsne = tsne(grad_mat, 'NumDimensions', 5, 'Perplexity', 30, 'Verbose', 1);
idx_tsne = kmeans(X_tsne, k);

%% PCA
[idx_pca, ~] = kmeans(X_pca, k, 'Replicates', 5);

% STEP 3: 在原始曲线空间画出每个 cluster 的曲线
figure;
tiledlayout(4,5, 'Padding', 'compact', 'TileSpacing', 'compact');

for cluster_id = 1:k
    nexttile;
    hold on;
    members = find(idx_pca == cluster_id);
    for m = 1:length(members)
        plot(z_steps(1:end-1), grad_mat(members(m), :), 'LineWidth', 1);
    end
    % 可选：画出该类所有曲线的均值
    cluster_mean = mean(grad_mat(members, :), 1);
    plot(z_steps(1:end-1), cluster_mean, 'k--', 'LineWidth', 2);  % 聚类中心曲线（近似）
    hold off;
    title(['Cluster ', num2str(cluster_id), ' (', num2str(length(members)), ' configs)']);
    xlabel('Z (mm)');
    ylabel('dBz/dz');
    grid on;
end

sgtitle('Gradient Curve Clusters from PCA + KMeans');
%% tsne
[idx_tsne, ~] = kmeans(X_tsne, k, 'Replicates', 5);

% STEP 3: 在原始曲线空间画出每个 cluster 的曲线
figure;
tiledlayout(4,5, 'Padding', 'compact', 'TileSpacing', 'compact');

for cluster_id = 1:k
    nexttile;
    hold on;
    members = find(idx_tsne == cluster_id);
    for m = 1:length(members)
        plot(z_steps(1:end-1), grad_mat(members(m), :), 'LineWidth', 1);
    end
    % 可选：画出该类所有曲线的均值
    cluster_mean = mean(grad_mat(members, :), 1);
    plot(z_steps(1:end-1), cluster_mean, 'k--', 'LineWidth', 2);  % 聚类中心曲线（近似）
    hold off;
    title(['Cluster ', num2str(cluster_id), ' (', num2str(length(members)), ' configs)']);
    xlabel('Z (mm)');
    ylabel('dBz/dz');
    grid on;
end

sgtitle('Gradient Curve Clusters from TSNE + KMeans');