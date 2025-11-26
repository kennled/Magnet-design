clc;
clear;
tic;
load('allBz.mat');  

radii_ranges = {
    215:5:235,    % Ring 1 radii range
    245:5:265,    % Ring 2 radii range
    140:5:160,     % Ring 3 radii range
    40:5:60      % Ring 4 radii range
};

y_ranges = {
    15:20,         % Ring 1 number-of-layers range
    15:20,         % Ring 2 number-of-layers range
    15:20,         % Ring 3 number-of-layers range
    15:20          % Ring 4 number-of-layers range
};

num_rings = 4;            
new_num_rings = num_rings;
L = 441;  % number of columns in each field

% Prepare data structures for each ring
allIndices = cell(new_num_rings, 1);
allFields  = cell(new_num_rings, 1);

for idx = 1:new_num_rings
    % Use the specified radii and y ranges for ring idx
    current_radii = radii_ranges{idx};
    current_y = y_ranges{idx};
    num_radii = length(current_radii);
    num_y = length(current_y);
    num_samples = num_radii * num_y;
    allIndices{idx} = 1:num_samples;
    
    fieldMatrix = zeros(num_samples, L);
    sampleIdx = 0;
    for r_idx = 1:num_radii
        for y_idx = 1:num_y
            sampleIdx = sampleIdx + 1;
            % Access the inner cell array stored at allBz{idx}
            current_bz = allBz{idx}{r_idx, y_idx};
            fieldMatrix(sampleIdx, :) = current_bz(:)';  
        end
    end
    
    % Filter valid columns (remove any column with NaN)
    validCols = ~any(isnan(fieldMatrix), 1);
    % Since validCols are assumed identical for every ring, we use this one.
    fieldMatrix = fieldMatrix(:, validCols);
    
    allFields{idx} = fieldMatrix;
end

% Generate all combinations of indices (one index per ring)
[grid{1:new_num_rings}] = ndgrid(allIndices{:});
combinations = reshape(cat(new_num_rings+1, grid{:}), [], new_num_rings);

% Preallocate fval vector for each combination.
nComb = size(combinations, 1);
fvals = inf(nComb, 1);

% Parallel evaluation over all combinations
parfor i = 1:nComb
    % Initialize the combined field from each ring.
    combined_field = zeros(1, sum(validCols));  % validCols taken from any ring (assumed identical)
    for j = 1:new_num_rings
        combined_field = combined_field + allFields{j}(combinations(i, j), :);
    end
    
    % Only compute fval if mean is >200; otherwise leave as Inf.
    if mean(combined_field) > 200
        fvals(i) = (max(combined_field) - min(combined_field)) / mean(combined_field);
    else
        fvals(i) = inf;
    end
end

% Find best combination from the computed fvals.
[best_fval, best_idx] = min(fvals);
best_params = combinations(best_idx, :);

% Recompute best combined field (for further analysis or plotting)
best_combined_field = zeros(1, sum(validCols));
for j = 1:new_num_rings
    best_combined_field = best_combined_field + allFields{j}(best_params(j), :);
end

fprintf('Homogeneity = %.4f\n', best_fval);
fprintf('Mean field value = %.4f\n', mean(best_combined_field));

% For each ring, recover the radii and y indices from the linear index in best_params.
for k = 1:new_num_rings
    sampleIdx = best_params(k);  % Linear index for ring k
    current_num_y = length(y_ranges{k});  % Number of y options for ring k
    
    % Recover indices using floor and mod:
    r_idx = floor((sampleIdx - 1) / current_num_y) + 1; % radius index
    y_idx = mod(sampleIdx - 1, current_num_y) + 1;        % y layer index
    
    % Map to actual values from the defined ranges:
    best_radius = radii_ranges{k}(r_idx);
    best_y = y_ranges{k}(y_idx);
    
    fprintf('Ring %d: Best radius = %d, y = %d\n', k, best_radius, best_y);
end

% Plot the best combined field with a line plot
figure;
plot(best_combined_field, '-o');  % Line plot with markers
xlabel('Field Column Index');
ylabel('Field Value');
title('Best Combined Field');
toc;

% 中文说明：
% 1. 本代码首先将每个 ring 根据预设的半径范围和层数范围构建 fieldMatrix，并剔除含有 NaN 的列。
% 2. 接着生成各 ring 的组合（linear indices），并对每个组合使用 parfor 并行计算组合后的磁场，
%    并计算均匀性指标 fval (只有当均值大于200时才计算fval，否则置为 Inf)。
% 3. 之后从 fvals 中找出最佳组合 best_params，并使用公式：
%       sampleIdx = (r_idx - 1)*num_y + y_idx
%    反推出每个 ring 对应的 r_idx 和 y_idx，再从预设范围中获得实际的半径和层数值。
% 4. 最后计算并绘制最佳组合的磁场曲线。
%
% Happy coding! 😎
