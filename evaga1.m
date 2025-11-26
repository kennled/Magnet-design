clc;
clear;
tic;
load('allBz.mat');  % 加载数据

% 定义每个环 (8 个环) 的半径范围和 y 范围
radii_ranges = { ...
    10:5:300, 10:5:300, 10:5:300, 10:5:300, ...
    108:12:300, 108:12:300, 108:12:300, 108:12:300 ...
};

y_ranges = { ...
    1:10, 1:10, 1:10, 1:10, ...
    15, 15, 15, 15 ...
};

num_rings = 8;            
new_num_rings = num_rings;
L = 441;  % 每个 field 的列数

% 构建每个环的数据结构
allIndices = cell(new_num_rings, 1);
allFields  = cell(new_num_rings, 1);

for idx = 1:new_num_rings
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
            % 获取 allBz{idx} 内的 cell 数组数据
            current_bz = allBz{idx}{r_idx, y_idx};
            fieldMatrix(sampleIdx, :) = current_bz(:)';  
        end
    end
    
    % 去除含有 NaN 的列（假定所有环的有效列是相同的）
    validCols = ~any(isnan(fieldMatrix), 1);
    fieldMatrix = fieldMatrix(:, validCols);
    
    allFields{idx} = fieldMatrix;
end

% 为 GA 计算边界：每个决策变量（样本索引）范围在 [1, num_samples] 内
lb = ones(1, new_num_rings);
ub = zeros(1, new_num_rings);
for idx = 1:new_num_rings
    ub(idx) = size(allFields{idx}, 1);
end

% 定义 GA 问题参数
nvars = new_num_rings;
intcon = 1:new_num_rings;  % 所有变量均为整数

% 设定 GA 选项，不显示输出
options = optimoptions('ga', 'Display', 'off');

% 定义目标函数句柄
fun = @(x) objectiveFunction(x, allFields);

% 设置运行次数，并预分配存储结果的结构
num_runs = 1000;
results(num_runs) = struct('fitness', [], 'ring_params', [], 'best_field', []);

% 使用 parfor 并行执行 1000 次 GA 优化
parfor runIdx = 1:num_runs
    % 执行遗传算法
    [x_opt, fval_opt] = ga(fun, nvars, [], [], [], [], lb, ub, [], intcon, options);
    
    % 根据 GA 得到的优化参数重构最佳组合场
    best_combined_field = zeros(1, size(allFields{1}, 2));  % 有效列在所有环中假定相同
    for j = 1:new_num_rings
        best_combined_field = best_combined_field + allFields{j}(round(x_opt(j)), :);
    end
    
    % 直接将结果赋给结构体数组的相应字段
    results(runIdx).fitness = fval_opt;
    results(runIdx).ring_params = round(x_opt);  % 每个环的参数
    results(runIdx).best_field = best_combined_field; % 组合场为 1D 数组
end

toc;

% 可选：保存结果到 .mat 文件
save('ga_results.mat', 'results');

%% Objective Function for GA
function f = objectiveFunction(x, allFields)
    new_num_rings = length(allFields);
    % 获取有效列数（假定各环相同）
    numCols = size(allFields{1}, 2);
    combined_field = zeros(1, numCols);
    % 将各环的数据按 x 中的索引相加
    for j = 1:new_num_rings
        idx = round(x(j));  % 确保为整数索引
        combined_field = combined_field + allFields{j}(idx, :);
    end
    % 仅当组合场的均值在 (200,210) 之间时计算目标值，否则返回 Inf
    m = mean(combined_field);
    if (m > 200) && (m < 210)
        f = (max(combined_field) - min(combined_field)) / m;
    else
        f = inf;
    end
end
