load('allBz_selected_locations.mat','allBz','x_fill','y_fill');
degree_range = -178:2:180;
z_steps       = 0:2:100; 
radius_sphere = 100; 
numDeg        = numel(degree_range);
numZ = numel(z_steps);
counts    = arrayfun(@(zz) max(1, round(2*pi*sqrt(radius_sphere^2-zz^2)/5/4)), z_steps);
cumCounts = [0, cumsum(counts)];

% 定义三个区域的坐标索引
numRegions = numel(region_indices);

% 存储每个区域的最佳角度索引
best_deg_idx_regions = cell(numRegions,1);

% GA优化选项
options = optimoptions('ga', ...
    'PopulationSize', 5000, ...    
    'EliteCount',    2500,  ...     
    'Display',       'iter');

% 每个区域开始递进优化
accumulated_meanBz = zeros(1, numZ);  % 初始累计场为0
candidate_degree_indices_regions = cell(numRegions, 1); % <-- 新增这行！

for region_idx = 1:numRegions
    current_region_indices = region_indices{region_idx};
    numLocs = numel(current_region_indices);   
    candidate_degree_indices_regions{region_idx} = cell(numLocs, 1); % <-- 修改！
    for loc_idx = 1:numLocs
        meanBz = zeros(numDeg, numZ);
        for d_idx = 1:numDeg
            data = allBz{current_region_indices(loc_idx), d_idx};
            for s = 1:numZ
                i0 = cumCounts(s)+1; i1 = cumCounts(s+1);
                meanBz(d_idx,s) = mean(data(i0:i1));
            end
        end
        candidate_degree_indices_regions{region_idx}{loc_idx} = find(all(meanBz > 0, 2));
        %in current loc_idx only keep those d_idx give all meanBz>0 as
        %candidate

    end
    
    % GA变量上下界
    lb = ones(1, numLocs);
    ub = cellfun(@numel, candidate_degree_indices_regions{region_idx})';
    IntCon = 1:numLocs;
%你这一步如果是连续的变量 要注意对应到真实的allbz时对应的degree和loc是什么

    
    % 定义目标函数
    fitnessFcn = @(x) bz_recursive_objective(x, candidate_degree_indices_regions{region_idx}, ...
                  allBz, accumulated_meanBz, current_region_indices, cumCounts, numZ);
    
    % 执行GA优化
    [x_best, fval] = ga(fitnessFcn, numLocs, [], [], [], [], lb, ub, [], IntCon, options);
    
    % 存储最佳角度索引
    best_deg_idx_regions{region_idx} = x_best;
    
    % 更新累计场
    for loc = 1:numLocs
        chosen_deg_idx = candidate_degree_indices_regions{region_idx}{loc}(x_best(loc));
        data = allBz{current_region_indices(loc), chosen_deg_idx};
        temp = zeros(1,numZ);
        for s = 1:numZ
            i0 = cumCounts(s)+1; i1 = cumCounts(s+1);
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
title('Final Optimized Mean B_z after Recursive GA (3 Regions)');
grid on;

% 输出每个区域最佳角度
for region_idx = 1:numRegions
    fprintf('----- 最佳角度 (Region %d) -----\n', region_idx);
    region_locs = region_indices{region_idx};
    best_degrees = zeros(numel(region_locs),1);
    for k = 1:numel(region_locs)
        candidate_indices = candidate_degree_indices_regions{region_idx}{k};
        chosen_index = best_deg_idx_regions{region_idx}(k);
        best_degrees(k) = degree_range(candidate_indices(chosen_index));
    end
    T = table(region_locs, x_fill(region_locs), y_fill(region_locs), best_degrees, ...
        'VariableNames', {'loc_idx','x (mm)','y (mm)','best_degree (°)'});
    disp(T);
end


%% 递进目标函数定义
function cost = bz_recursive_objective(x, candidate_idx_list, ...
    allBz, accumulated_meanBz, region_locs, cumCounts, numZ)

    numLocs = numel(x);
    meanBz_current = zeros(1, numZ);

    for loc = 1:numLocs
        relative_idx = x(loc);  
        actual_degree_idx = candidate_idx_list{loc}(relative_idx);  
        data = allBz{region_locs(loc), actual_degree_idx};
        sliceBz = zeros(1,numZ);
        for s = 1:numZ
            i0 = cumCounts(s)+1;
            i1 = cumCounts(s+1);
            sliceBz(s) = mean(data(i0:i1));
        end
        meanBz_current = meanBz_current + sliceBz;
    end
    

    total_meanBz = accumulated_meanBz + meanBz_current;
    %这一步要注意在之前ga出来的场的基础上加
    % 优化目标：平坦度
    delta = max(total_meanBz) - min(total_meanBz);
    avg   = mean(total_meanBz);
    cost  = delta / avg * 1e6;
end
