load('allBz_extended.mat','allBz');
z_steps       = 0:2:100; 
radius_sphere = 100; 
numDeg        = numel(degree_range);
layers = 4:-1:1;  % 从第4层到第1层
numZloc = size(allBz,3);
numZ = numel(z_steps);
counts    = arrayfun(@(zz) ...
    max(1, round(2*pi*sqrt(radius_sphere^2-zz^2)/5/4)), ...
    z_steps);
cumCounts = [0, cumsum(counts)];



% 存储每层的最佳角度索引
best_deg_idx_layers = zeros(numel(layers), numZloc);

% GA优化选项
options = optimoptions('ga', ...
    'PopulationSize', 5000, ...    
    'EliteCount',    500,  ...     
    'UseParallel',   true, ...
    'Display',       'iter');

% 每层开始递进优化
accumulated_meanBz = zeros(1, numZ);  % 初始累计场为0
for layer_idx = 1:numel(layers)
    current_layer = layers(layer_idx);
    
    % 先计算该层全正meanBz的候选角度
    candidate_degree_indices = cell(numZloc, 1);
    for z_loc_idx = 1:numZloc
        meanBz = zeros(numDeg, numZ);
        for d_idx = 1:numDeg
            data = allBz{current_layer, d_idx, z_loc_idx};
            for s = 1:numZ
                i0 = cumCounts(s)+1; i1 = cumCounts(s+1);
                meanBz(d_idx,s) = mean(data(i0:i1));
            end
        end
        % 筛选出所有切片均为正值的角度
        deg_all_positive = degree_range(all(meanBz > 0, 2));
        candidate_degree_indices{z_loc_idx} = find(ismember(degree_range, deg_all_positive));
    end
    
    % GA变量上下界
    lb = ones(1, numZloc);
    ub = cellfun(@numel, candidate_degree_indices);
    IntCon = 1:numZloc;
    
    % 定义目标函数
    fitnessFcn = @(x) bz_recursive_objective(x, candidate_degree_indices, ...
                  allBz, accumulated_meanBz, current_layer, cumCounts, numZ, degree_range);
    
    % 执行GA优化
    [x_best, fval] = ga(fitnessFcn, numZloc, [], [], [], [], lb, ub, [], IntCon, options);
    
    % 存储每层最佳角度索引
    best_deg_idx_layers(layer_idx,:) = x_best;
    
    % 计算当前层优化后的场并累加，用于下一层优化
    for z = 1:numZloc
        chosen_deg_idx = candidate_degree_indices{z}(x_best(z));
        data = allBz{current_layer, chosen_deg_idx, z};
        temp = zeros(1,numZ);
        for s = 1:numZ
            i0 = cumCounts(s)+1;
            i1 = cumCounts(s+1);
            temp(s) = mean(data(i0:i1));
        end
        accumulated_meanBz = accumulated_meanBz + temp;
    end
end

% 绘制最终累积曲线
figure;
plot(z_steps, accumulated_meanBz, 'LineWidth', 2);
xlabel('z (mm)');
ylabel('Final Accumulated Mean B_z (mT)');
title('Final Optimized Mean B_z after Recursive GA');
grid on;

% 输出每层每个位置的最佳角度
for layer_idx = 1:numel(layers)
    layer_num = layers(layer_idx);
    fprintf('----- 最佳角度 (Layer %d) -----\n', layer_num);
    T = table((1:numZloc)', base_z_location', ...
        degree_range(candidate_degree_indices{1}(best_deg_idx_layers(layer_idx,:)'))', ...
        'VariableNames', {'z_loc_idx','base_z (mm)','best_degree (°)'});
    disp(T);
end

% 递进目标函数定义（重点）
function cost = bz_recursive_objective(x, candidate_idx_list, ...
    allBz, accumulated_meanBz, layer, cumCounts, numZ, degree_range)

    numZloc = numel(x);
    meanBz_current = zeros(1, numZ);

    for z = 1:numZloc
        chosen_idx = candidate_idx_list{numZloc+1-z}(x(numZloc+1-z));
        data = allBz{layer, chosen_idx, numZloc+1-z};
        sliceBz = zeros(1,numZ);
        for s = 1:numZ
            i0 = cumCounts(s)+1;
            i1 = cumCounts(s+1);
            sliceBz(s) = mean(data(i0:i1));
        end
        meanBz_current = meanBz_current + sliceBz;
    end

    % 叠加之前的累计场
    total_meanBz = accumulated_meanBz + meanBz_current;
    
    % 优化目标：平坦度
    delta = max(total_meanBz) - min(total_meanBz);
    avg   = mean(total_meanBz);
    cost  = delta / avg * 1000000;  % 越平坦，cost越小
end

