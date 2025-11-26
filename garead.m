% Load the GA results stored in ga_results.mat
load('ga_results.mat', 'results');

% Extract fitness values from the results structure array
num_runs = numel(results);
fitness_values = zeros(num_runs, 1);
for i = 1:num_runs
    fitness_values(i) = results(i).fitness;
end

% Plot histogram of fitness values
figure;
histogram(fitness_values, 'FaceColor', [0.2, 0.2, 0.8], 'EdgeColor', 'k');
xlabel('Fitness Value');
ylabel('Frequency');
title('Histogram of GA Fitness Values');
%%
fitness_values = zeros(num_runs, 1);
for i = 1:num_runs
    fitness_values(i) = results(i).fitness;
end

% Create design matrix: each row is the best_field 1D array from one run.
num_cols = numel(results(1).best_field);
X = zeros(num_runs, num_cols);
for i = 1:num_runs
    X(i, :) = results(i).best_field;
end

% Mean-center each row (each row's mean becomes 0)
X_mean_centered = X - mean(X, 2);

% Apply k-means clustering to partition into k clusters
k = 5;
[idx, centroids] = kmeans(X_mean_centered, k);

% Define distinct colors for plotting each cluster
colors = lines(k);

% Create one figure containing subplots for each cluster.
% For each cluster, we generate two subplots in one row:
% left: best_field line plots; right: fitness histogram.
figure;
for cluster = 1:k
    % Extract rows and fitness values for the current cluster
    cluster_rows = X_mean_centered(idx == cluster, :);
    cluster_fitness = fitness_values(idx == cluster);
    
    % Subplot for best_field line plots
    subplot(k, 2, (cluster-1)*2 + 1);
    hold on;
    % Plot each individual row in light color
    for r = 1:size(cluster_rows, 1)
        plot(cluster_rows(r, :), 'Color', colors(cluster, :), 'LineWidth', 0.5);
    end
    % Plot the average (mean) line for this cluster in dashed style
    if ~isempty(cluster_rows)
        cluster_mean = mean(cluster_rows, 1);
        plot(cluster_mean, '--', 'Color', colors(cluster, :), 'LineWidth', 2);
    end
    hold off;
    xlabel('Field Column Index');
    ylabel('Mean-Centered Value');
    title(['Cluster ' num2str(cluster) ' Best Fields']);

    % Subplot for fitness histogram
    subplot(k, 2, (cluster-1)*2 + 2);
    if ~isempty(cluster_fitness)
        histogram(cluster_fitness, 'FaceColor', colors(cluster, :), 'EdgeColor', 'k');
    end
    xlabel('Fitness Value');
    ylabel('Frequency');
    title(['Cluster ' num2str(cluster) ' Fitness Histogram']);
end