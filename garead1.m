% Load the GA results from garesult.mat
load('garesult.mat', 'results');

% Extract fitness values
num_runs = numel(results);
fitness_values = zeros(num_runs, 1);
for i = 1:num_runs
    fitness_values(i) = results(i).fitness;
end

% Plot histogram of fitness values
figure;
histogram(fitness_values, 'FaceColor', [0.3, 0.6, 0.9], 'EdgeColor', 'k');
xlabel('Fitness Value');
ylabel('Frequency');
title('Histogram of GA Fitness Values');

% Create matrix: each row is field1d from one GA run
num_cols = numel(results(1).field1d);
field_matrix = zeros(num_runs, num_cols);
for i = 1:num_runs
    field_matrix(i, :) = results(i).field1d;
end

% Mean-center the data (subtract row means)
field_mean_centered = field_matrix - mean(field_matrix, 2);

% Apply k-means clustering
k = 5;
[idx, ~] = kmeans(field_mean_centered, k);

% Define colors for clusters
colors = lines(k);

% Plot fields and fitness histograms by cluster
figure;
for cluster = 1:k
    cluster_fields = field_mean_centered(idx == cluster, :);
    cluster_fitness = fitness_values(idx == cluster);

    % Plot fields for each cluster
    subplot(k, 2, (cluster-1)*2 + 1);
    hold on;
    for j = 1:size(cluster_fields, 1)
        plot(cluster_fields(j, :), 'Color', colors(cluster,:), 'LineWidth', 0.5);
    end
    % Plot cluster average
    if ~isempty(cluster_fields)
        plot(mean(cluster_fields,1), '--', 'Color', colors(cluster,:), 'LineWidth', 2);
    end
    hold off;
    xlabel('Field Column Index');
    ylabel('Mean-Centered Field');
    title(['Cluster ', num2str(cluster), ' Fields']);

    % Plot fitness histogram for each cluster
    subplot(k, 2, (cluster-1)*2 + 2);
    if ~isempty(cluster_fitness)
        histogram(cluster_fitness, 'FaceColor', colors(cluster,:), 'EdgeColor', 'k');
    end
    xlabel('Fitness Value');
    ylabel('Frequency');
    title(['Cluster ', num2str(cluster), ' Fitness']);
end