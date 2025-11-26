% —— 3D 极坐标批量子图（仅 meanBz>0） —— 
load('allBz_extended.mat','allBz');
degree_range = -178:2:180;
radius_sphere = 100; 
z_steps       = 0:2:100;            
numDeg        = numel(degree_range);
numZloc       = size(allBz,3);      
numZ          = numel(z_steps);


% 1. 预计算 counts & 累积和
counts    = arrayfun(@(zz) ...
    max(1, round(2*pi*sqrt(radius_sphere^2-zz^2)/5/4)), ...
    z_steps);
cumCounts = [0, cumsum(counts)];

cmap        = jet(numDeg);       
colormap(cmap);
minD = min(degree_range);
maxD = max(degree_range);
caxis([minD, maxD]);
set(groot, 'defaultAxesColorOrder', cmap);

% 3. 子图布局
nCols = ceil(sqrt(numZloc));
nRows = ceil(numZloc/nCols);

for z_loc_idx = 1:numZloc
    ax = subplot(nRows, nCols, z_loc_idx);
    hold(ax,'on');
    
    % 计算 meanBz 矩阵
    meanBz = zeros(numDeg, numZ);
    for d_idx = 1:numDeg
        data = allBz{4, d_idx, z_loc_idx};
        for s = 1:numZ
            i0 = cumCounts(s)+1; i1 = cumCounts(s+1);
            meanBz(d_idx,s) = mean(data(i0:i1));
        end
    end
    
    % 绘制仅 meanBz>0 的 3D 极坐标线
    for d_idx = 1:numDeg
        theta = deg2rad(degree_range(d_idx));
        r = meanBz(d_idx,:);
        z = z_steps;
        mask = (r > 0);  % 只保留正值
        x = r(mask).*cos(theta);
        y = r(mask).*sin(theta);
        z = z(mask);
        plot3(ax, x, y, z, 'Color', cmap(d_idx,:), 'LineWidth',1.2);
    end
    
    hold(ax,'off');
    xlabel(ax,'X = r·cosθ (mT)');
    ylabel(ax,'Y = r·sinθ (mT)');
    zlabel(ax,'z (mm)');
    title(ax,sprintf('z\\_loc\\_idx = %d', z_loc_idx));
    grid(ax,'on');
    view(ax,45,30);
end


hcb = colorbar('Position',[0.92 0.11 0.02 0.815]);
hcb.Label.String  = 'Rotation Degree (°)';
% 改成 -180:60:180 的刻度
ticks = -180:60:180;
hcb.Ticks        = ticks;
hcb.TickLabels   = arrayfun(@(d) sprintf('%d°',d), ticks, 'UniformOutput', false);

numDeg        = numel(degree_range);
numZloc       = size(allBz,3);  % z_location 数量
numZ          = numel(z_steps);

% 1. 计算每个切片的采样点数 & 前缀和  
counts    = arrayfun(@(zz) ...
    max(1, round(2*pi*sqrt(radius_sphere^2-zz^2)/5/4)), ...
    z_steps);
cumCounts = [0, cumsum(counts)];

% 2. 准备 colormap  
colormap(cmap);
minDeg = min(degree_range);
maxDeg = max(degree_range);
caxis([minDeg, maxDeg]);         % 把 colorbar 轴映射到 degree_range

% 3. 子图布局  
figure;
nCols = ceil(sqrt(numZloc));
nRows = ceil(numZloc/nCols);

for z_loc_idx = 1:numZloc
    subplot(nRows, nCols, z_loc_idx);
    hold on;
    for d_idx = 1:numDeg
        data = allBz{1, d_idx, z_loc_idx};
        sliceBz = zeros(numZ,1);
        for s = 1:numZ
            i0 = cumCounts(s) + 1;
            i1 = cumCounts(s+1);
            sliceBz(s) = mean(data(i0:i1));
        end
        % 角度映射到颜色
        t = (degree_range(d_idx)-minDeg)/(maxDeg-minDeg);  % 归一化 [0,1]
        color = interp1(linspace(0,1,size(cmap,1)), cmap, t);
        plot(z_steps, sliceBz, 'Color', color, 'LineWidth', 1.2);
    end
    hold off;
    xlabel('z (mm)'); ylabel('Mean B_z (mT)');
    title(sprintf('z\\_loc\\_idx = %d', z_loc_idx));
    grid on;
end

% 4. 添加统一 colorbar
hcb = colorbar('Position',[0.92 0.11 0.02 0.815]);  % 右侧单独位置
hcb.Label.String = 'Rotation Degree (°)';
caxis([minDeg, maxDeg]); 
hcb.Ticks = linspace(minDeg, maxDeg, 7);           % 7 个刻度
hcb.TickLabels = arrayfun(@(d) sprintf('%d°',round(d)), ...
                  linspace(minDeg,maxDeg,7),'UniformOutput',false);

% 初始化：记录每个 z_loc_idx 中 meanBz 全为正的角度
positive_only_info = cell(numZloc, 1);

for z_loc_idx = 1:numZloc
    meanBz = zeros(numDeg, numZ);
    for d_idx = 1:numDeg
        data = allBz{1, d_idx, z_loc_idx};
        for s = 1:numZ
            i0 = cumCounts(s)+1; i1 = cumCounts(s+1);
            meanBz(d_idx,s) = mean(data(i0:i1));
        end
    end
    
    deg_all_positive = degree_range(all(meanBz > 0, 2));
    positive_only_info{z_loc_idx} = deg_all_positive;
end

numZloc = numel(positive_only_info);
numZ    = numel(z_steps);

% ---- 1. 预处理：生成候选 degree 的 index 映射 ----
candidate_degree_indices = cell(numZloc, 1);
for z = 1:numZloc
    deg_list = positive_only_info{z};  % 实际 degree 数值
    idx_list = find(ismember(degree_range, deg_list));  % 在 degree_range 中的 index
    candidate_degree_indices{z} = idx_list;
end

% 每个 z_loc 选择一个候选角度的 index
nvars = numZloc;
lb = ones(1, nvars);  % 每个 index 从 1 开始
ub = cellfun(@numel, candidate_degree_indices);  % 每个 z_loc 有多少候选角度
IntCon = 1:nvars;

% 目标函数定义
fitnessFcn = @(x) bz_flatness_objective(x, candidate_degree_indices, allBz, degree_range, z_steps, cumCounts);

options = optimoptions('ga', ...
    'PopulationSize', 10000, ...    
    'EliteCount',    1000,  ...     
    'Display',       'iter');

[x_best, fval] = ga(fitnessFcn, nvars, [], [], [], [], lb, ub, [], IntCon, options);

function cost = bz_flatness_objective(x, candidate_idx_list, allBz, degree_range, z_steps, cumCounts)
    numZloc = numel(x);
    numZ = numel(z_steps);
    meanBz_total = zeros(1, numZ);

    for z = 1:numZloc
        deg_candidates = candidate_idx_list{z};
        chosen_idx = deg_candidates(x(z));
        data = allBz{1, chosen_idx, z};  % 提取数据
        sliceBz = zeros(1,numZ);
        for s = 1:numZ
            i0 = cumCounts(s)+1;
            i1 = cumCounts(s+1);
            sliceBz(s) = mean(data(i0:i1));
        end
        meanBz_total = meanBz_total + sliceBz;
    end

    delta = max(meanBz_total) - min(meanBz_total);
    avg   = mean(meanBz_total);
    cost  = delta / avg;  % 越平坦越好
end

% 用 x_best 解出最终曲线
meanBz_final = zeros(1, numZ);
for z = 1:numZloc
    chosen_deg_idx = candidate_degree_indices{z}(x_best(z));
    data = allBz{1, chosen_deg_idx, z};
    temp = zeros(1,numZ);
    for s = 1:numZ
        i0 = cumCounts(s)+1;
        i1 = cumCounts(s+1);
        temp(s) = mean(data(i0:i1));
    end
    meanBz_final = meanBz_final + temp;
end

% 画图
figure;
plot(z_steps, meanBz_final, 'LineWidth', 2);
xlabel('z (mm)');
ylabel('Optimized Mean B_z (mT)');
title('Optimized Curve (GA)');
grid on;

numZloc      = numel(base_z_location);
best_degree  = zeros(1, numZloc);

for z = 1:numZloc
    best_degree(z) = degree_range( x_best(z) );
end

% 输出结果：每个 z_loc 对应哪个 degree
T = table((1:numZloc)', base_z_location', best_degree', ...
    'VariableNames', {'z_loc_idx','base_z (mm)','best_degree (°)'});
disp(T);

