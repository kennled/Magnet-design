%% build_optimal_composite.m
% 从 allBz_extended.mat 读取 allBz，
% 先用已有采样结果算出每个 (r,z) 的 min ppm 和最佳角度，
% 然后：
%   - 选出所有 "最佳角度在 0~90°" 的格子 (applicable)，
%   - 排除 z=100~120, r=0~50 这块出错区域，
%   - 用这些格子的最佳角度和 (R, base_z) 几何，一次性建所有 ring，
%   - 用 MagTetris 计算所有 ring 叠加后的 Bz(z)（z 轴上），
%   - 画图并标出 max / mean / min / delta / ppm。

clear; clc;

dataFile = 'allBz_extended.mat';
S = load(dataFile, 'allBz');
allBz = S.allBz;

[numR, numDeg, numZloc] = size(allBz);

%% 1. 恢复几何参数（和 build_allBz_extended 一致）
block_size = 6;       % [mm]
x_dim = block_size;
y_dim = block_size;
z_dim = block_size;

stepR = 6*sqrt(2);    % R 和 base_z 的步长
R_max = 250;

R_values = 0:stepR:R_max;
if numel(R_values) ~= numR
    R_values = 0:stepR:(numR-1)*stepR;
end

base_z_values = 100:stepR:(100 + (numZloc-1)*stepR);
if numel(base_z_values) ~= numZloc
    base_z_values = 100 + (0:numZloc-1)*stepR;
end

R_outer_values = R_values + y_dim/2;    % 用作 r 轴

%% 2. 球面采样参数（和 simulate_one_combo 完全对应）
degree_range_default = -175:5:180;
if numel(degree_range_default) ~= numDeg
    degree_range = linspace(-175, 180, numDeg);
else
    degree_range = degree_range_default;
end

radius_sphere = 100;            % [mm]
z_steps       = 0:2:radius_sphere;
numZ          = numel(z_steps);

% 每个 z 切片的采样点数（要和 simulate_one_combo 中一致）
counts = zeros(1, numZ);
for s = 1:numZ
    zz = z_steps(s);
    r_circle_sq = radius_sphere^2 - zz^2;
    if r_circle_sq <= 0
        counts(s) = 1;          % 极点
    else
        r_circle = sqrt(r_circle_sq);
        counts(s) = max(1, round(2*pi * r_circle / 5 / 4));
    end
end
cumCounts = [0, cumsum(counts)];

%% 3. 对每个 (r,z) 计算 min ppm & best angle
minPPM_map   = nan(numZloc, numR);   % 行: z_idx, 列: r_idx
anglePPM_map = nan(numZloc, numR);

% 也顺便存下 r_min / r_max / length / ppm(θ)，后面如果想画细节曲线可以用
minPosR_all = cell(numR, numZloc);
maxPosR_all = cell(numR, numZloc);
lenPosR_all = cell(numR, numZloc);
ppm_all     = cell(numR, numZloc);

for z_loc_idx = 1:numZloc
    for r_idx = 1:numR

        meanBz = nan(numDeg, numZ);   % meanBz(d_idx, s)

        for d_idx = 1:numDeg
            data = allBz{r_idx, d_idx, z_loc_idx};

            sliceBz = nan(1, numZ);
            for s = 1:numZ
                i0 = cumCounts(s)   + 1;
                i1 = cumCounts(s+1);
                i1 = min(i1, numel(data));
                if i0 <= i1
                    sliceBz(s) = mean(data(i0:i1));   % 这一圈平均 Bz（单位: µT）
                end
            end
            meanBz(d_idx, :) = sliceBz;
        end

        % 对每个角度，找 r>0 的最小和最大（这里把 Bz 当作“半径”）
        minPosR = nan(numDeg, 1);
        maxPosR = nan(numDeg, 1);
        lenPosR = nan(numDeg, 1);

        for d_idx = 1:numDeg
            rvals = meanBz(d_idx, :);
            r_pos = rvals(rvals > 0 & ~isnan(rvals));
            if ~isempty(r_pos)
                minPosR(d_idx) = min(r_pos);
                maxPosR(d_idx) = max(r_pos);
                lenPosR(d_idx) = maxPosR(d_idx) - minPosR(d_idx);
            end
        end

        den = (maxPosR + minPosR) / 2;
        ppm = (maxPosR - minPosR) ./ den;

        minPosR_all{r_idx, z_loc_idx} = minPosR;
        maxPosR_all{r_idx, z_loc_idx} = maxPosR;
        lenPosR_all{r_idx, z_loc_idx} = lenPosR;
        ppm_all{r_idx, z_loc_idx}     = ppm;

        valid = ~isnan(ppm) & ~isinf(ppm) & (den ~= 0) & (ppm > 0);
        if any(valid)
            [min_val, idx_in_valid] = min(ppm(valid));
            valid_idx = find(valid);
            best_idx  = valid_idx(idx_in_valid);

            minPPM_map(z_loc_idx, r_idx)   = min_val;
            anglePPM_map(z_loc_idx, r_idx) = degree_range(best_idx);
        end
    end
end

%% 4. 定义 applicable 区域 + 排除坏区域 (z=100~120, r=0~50)

% 角度在 0~90° 视为 applicable
app_mask = ~isnan(anglePPM_map) & anglePPM_map >= 0 & anglePPM_map <= 90;

% 坏区域：z ∈ [100,120], r ∈ [0,50]
[ZZ, RR] = ndgrid(base_z_values, R_outer_values);
bad_mask = (ZZ >= 100 & ZZ <= 120 & RR >= 0 & RR <= 50);

% 最终选用的格子
use_mask = app_mask & ~bad_mask;

[z_idx_use, r_idx_use] = find(use_mask);
n_use = numel(z_idx_use);
fprintf('Number of applicable cells used to build rings: %d\n', n_use);

if n_use == 0
    error('没有任何可用的 applicable 格子（排除坏区域后），无法建环。');
end

%% 5. 一次性创建所有 ring 的几何，并放入一个 MagTetris 对象

loc_all  = [];
ang_all  = [];
Ms_all   = [];
dims_all = [];

for k = 1:n_use
    z_loc_idx = z_idx_use(k);
    r_idx     = r_idx_use(k);

    R      = R_values(r_idx);
    base_z = base_z_values(z_loc_idx);
    deg_opt = anglePPM_map(z_loc_idx, r_idx);   % 该格子的最佳角度 0~90°

    [loc_io, ang_io, Ms_ring, dims_ring] = build_ring_geom( ...
        R, base_z, deg_opt, x_dim, y_dim, z_dim);

    loc_all  = [loc_all;  loc_io];
    ang_all  = [ang_all;  ang_io];
    Ms_all   = [Ms_all;   Ms_ring];
    dims_all = [dims_all; dims_ring];
end

fprintf('Total number of magnets in composite: %d\n', size(loc_all,1));

% 建立总的 MagTetris 对象
mt = MagTetris();
mt = mt.AssignCuboid(loc_all, ang_all, Ms_all, dims_all);



%% 6. 沿 z 轴计算 Bz(z)，并统计 max / mean / min / delta / ppm

% 你可以改成 -radius_sphere:1:radius_sphere 看对称性，这里先用 0~100 mm
z_line = 0:1:radius_sphere;
Nz = numel(z_line);
Bz_line_mT = zeros(size(z_line));   

for i = 1:Nz
    zz = z_line(i);
    xg = 0;
    yg = 0;
    [~, ~, Bz_grid] = mt.Field2D(xg, yg, zz, 'z', 1);  % Bz_grid 单位: T
    Bz_line_mT(i) = Bz_grid * 1000;                    % 转 mT
end

Bz_max   = max(Bz_line_mT);
Bz_min   = min(Bz_line_mT);
Bz_mean  = mean(Bz_line_mT);
Bz_delta = Bz_max - Bz_min;

if Bz_max + Bz_min ~= 0
    Bz_ppm = Bz_delta / ((Bz_max + Bz_min)/2);
else
    Bz_ppm = NaN;
end

%% 7. 画 Bz(z) 曲线并在图上标注 max / mean / min / delta / ppm

figure('Name','B_z on axis for composite optimal rings', ...
       'Units','normalized','Position',[0.2 0.2 0.6 0.6]);

plot(z_line, Bz_line_mT, 'LineWidth', 1.5);
grid on;
xlabel('z (mm)');
ylabel('B_z (mT)');
title('B_z on axis for composite optimal rings');

hold on;
yline(Bz_max,  'r--', 'Max',  'LabelVerticalAlignment','bottom');
yline(Bz_mean, 'g--', 'Mean', 'LabelVerticalAlignment','bottom');
yline(Bz_min,  'b--', 'Min',  'LabelVerticalAlignment','top');

% 在右上角标注 delta 和 ppm
txt = sprintf('Max = %.3g mT\nMean = %.3g mT\nMin = %.3g mT\nΔ = %.3g mT\nppm = %.3g', ...
    Bz_max, Bz_mean, Bz_min, Bz_delta, Bz_ppm);
x_text = z_line(round(0.65 * Nz));
y_text = Bz_max;
text(x_text, y_text, txt, 'VerticalAlignment','top', 'BackgroundColor','w');

hold off;
%% 8. 基于 0° 和 90° 格子的中心拟合平滑线，并用 25×25×25 大磁铁填充
% 依赖变量：use_mask, anglePPM_map, minPPM_map, base_z_values, R_outer_values, radius_sphere

angle_list = [0, 90];     % 我们要填充的两条线：0° 和 90°
cube_size  = 25;          % 大磁铁边长 25 mm
half_side  = cube_size/2;

loc_big_all  = [];
ang_big_all  = [];
Ms_big_all   = [];
dims_big_all = [];

for aa = angle_list
    % 1) 选出 angle = aa° 的 applicable 格子
    line_mask = use_mask & abs(anglePPM_map - aa) < 1e-6;
    if ~any(line_mask, 'all')
        warning('没有 angle = %d° 的 applicable 格子，跳过这一条线。', aa);
        continue;
    end
    
    % 2) 对每个 z 行，选 ppm 最小的那一格，作为这一行的代表点
    z_idx_list = find(any(line_mask, 2));
    n_line_pts = numel(z_idx_list);
    
    z_line_raw = zeros(n_line_pts, 1);
    r_line_raw = zeros(n_line_pts, 1);
    
    for ii = 1:n_line_pts
        zi = z_idx_list(ii);
        r_candidates   = find(line_mask(zi, :));
        ppm_candidates = minPPM_map(zi, r_candidates);
        
        [~, best_local] = min(ppm_candidates);
        best_r_idx      = r_candidates(best_local);
        
        z_line_raw(ii) = base_z_values(zi);
        r_line_raw(ii) = R_outer_values(best_r_idx);
    end
    
    % 3) 按 z 排序，去掉 NaN
    [z_line_sorted, order] = sort(z_line_raw);
    r_line_sorted = r_line_raw(order);
    
    valid = ~isnan(z_line_sorted) & ~isnan(r_line_sorted);
    z_line_sorted = z_line_sorted(valid);
    r_line_sorted = r_line_sorted(valid);
    
    if numel(z_line_sorted) < 2
        warning('angle = %d° 的有效点少于 2 个，无法拟合曲线。', aa);
        continue;
    end
    
    % 4) 用 pchip 拟合一条平滑 r(z) 曲线
    z_fine = linspace(min(z_line_sorted), max(z_line_sorted), 500);
    r_fine = pchip(z_line_sorted, r_line_sorted, z_fine);
    
    % 5) 沿着中心线，按 25 mm 贴着曲线“铺砖”
    z_curve = z_fine(:);
    r_curve = r_fine(:);
    n_curve = numel(z_curve);
    
    z_centers = [];
    r_centers = [];
    
    idx_start = 1;                 % 从曲线起点开始
    z_c = z_curve(idx_start);
    r_c = r_curve(idx_start);
    z_centers(end+1,1) = z_c;
    r_centers(end+1,1) = r_c;
    
    max_iter = 2000;               % 防止死循环的小保险
    
    for k = 1:max_iter
        z_c = z_centers(end);
        r_c = r_centers(end);
        
        % loc 到 250 以内：任一坐标超过 250 就停
        if (r_c > 250) || (z_c > 250)
            break;
        end
        
        % 当前磁铁在 r–z 截面上的方块边界
        zB = z_c - half_side;
        zT = z_c + half_side;
        rL = r_c - half_side;
        rR = r_c + half_side;
        
        % 找“曲线在当前方块内”的那些点（从 idx_start 往后）
        idx_vec = (1:n_curve)';
        inside = (z_curve >= zB) & (z_curve <= zT) & ...
                 (r_curve >= rL) & (r_curve <= rR) & ...
                 (idx_vec >= idx_start);
        
        if ~any(inside)
            % 曲线已经不再穿过这一块磁铁了，结束
            break;
        end
        
        idx_inside = find(inside);
        j_last = idx_inside(end);     % 曲线在当前方块内的最后一个点
        if j_last >= n_curve
            break;
        end
        
        % 曲线从这一块“出去”的下一个点
        j_out = j_last + 1;
        z_out = z_curve(j_out);
        r_out = r_curve(j_out);
        
        eps_edge = 1e-6;
        isTop    = (z_out > zT + eps_edge)  && (r_out <= rR + eps_edge);
        isRight  = (r_out > rR + eps_edge)  && (z_out <= zT + eps_edge);
        isCorner = (z_out > zT + eps_edge)  && (r_out > rR + eps_edge);
        
        % 决定下一块磁铁中心
        if isTop || isCorner
            % 从上边 / 右上角离开 → 下一块在 z 方向上再上去一个边长
            z_new = z_c + cube_size;
            if z_new > 250
                break;
            end
            if z_new < min(z_curve) || z_new > max(z_curve)
                break;
            end
            r_new = interp1(z_curve, r_curve, z_new, 'pchip');
            
        elseif isRight
            % 从右边离开 → 下一块在 r 方向上再外扩一个边长
            r_new = r_c + cube_size;
            if r_new > 250
                break;
            end
            cand_mask = (idx_vec >= j_out);
            diffs = abs(r_curve - r_new);
            diffs(~cand_mask) = inf;
            [~, j_best] = min(diffs);
            z_new = z_curve(j_best);
            
        else
            % 判定不清楚时，默认在 z 方向往前走一个边长
            z_new = z_c + cube_size;
            if z_new > 250
                break;
            end
            if z_new < min(z_curve) || z_new > max(z_curve)
                break;
            end
            r_new = interp1(z_curve, r_curve, z_new, 'pchip');
        end
        
        % 更新起点索引：找距离新中心最近的曲线点
        [~, idx_start] = min(abs(z_curve - z_new) + abs(r_curve - r_new));
        
        if (r_new > 250) || (z_new > 250)
            break;
        end
        
        z_centers(end+1,1) = z_new;
        r_centers(end+1,1) = r_new;
    end
    
    n_big = numel(z_centers);
    if n_big == 0
        warning('angle = %d° 的中心线上没有放置任何大磁铁。', aa);
        continue;
    end
    
    % 6) 把这条线上的每个中心 (r,z) 变成一组 25×25×25 的 ring 大磁铁
    loc_big  = [];
    ang_big  = [];
    Ms_big   = [];
    dims_big = [];
    
    for k = 1:n_big
        R_outer_k = r_centers(k);          % 中心线用的是 R_outer
        base_z_k  = z_centers(k);          % 对应 base_z
        degree_k  = aa;                    % 0° 线用 0，90° 线用 90
        
        % build_ring_geom 里的 R 是内半径，r_outer = R + y_dim/2
        R_k = max(0, R_outer_k - cube_size/2);
        
        [loc_io, ang_io, Ms_ring, dims_ring] = build_ring_geom( ...
            R_k, base_z_k, degree_k, cube_size, cube_size, cube_size);
        
        loc_big  = [loc_big;  loc_io];
        ang_big  = [ang_big;  ang_io];
        Ms_big   = [Ms_big;   Ms_ring];
        dims_big = [dims_big; dims_ring];
    end
    
    fprintf('angle = %d°：沿中心线放置了 %d 组 25×25×25 mm ring，大磁铁总数 = %d。\n', ...
            aa, n_big, size(loc_big,1));
    
    % 7) 画这一条线的格子 + 曲线 + 大磁铁中心
    figure('Name', sprintf('%d° cells & smooth center line', aa), ...
           'Units','normalized','Position',[0.2 0.2 0.5 0.6]);
    hold on; grid on;
    imagesc(R_outer_values, base_z_values, double(use_mask)); axis xy;
    colormap(gray);
    h_cells = scatter(r_line_sorted, z_line_sorted, 60, 'r', 'filled');
    h_line  = plot(r_fine, z_fine, 'm-', 'LineWidth', 2);
    h_cent  = scatter(r_centers, z_centers, 40, 'c', 'filled');
    xlabel('r (mm)');
    ylabel('base z (mm)');
    title(sprintf('Smooth centerline & big-magnet centers (%d°)', aa));
    legend([h_cells, h_line, h_cent], ...
           {'best cells','centerline','big magnet centers'}, ...
           'Location','best');
    hold off;
    
    % 8) 累加到总的大磁铁集合里（0° + 90° 一起算场）
    loc_big_all  = [loc_big_all;  loc_big];
    ang_big_all  = [ang_big_all;  ang_big];
    Ms_big_all   = [Ms_big_all;   Ms_big];
    dims_big_all = [dims_big_all; dims_big];
end

if isempty(loc_big_all)
    warning('0° 和 90° 两条线都没有任何大磁铁。');
else
    % 9) 建立大磁铁的 MagTetris 对象并计算 on-axis Bz(z)
    mt_big = MagTetris();
    mt_big = mt_big.AssignCuboid(loc_big_all, ang_big_all, Ms_big_all, dims_big_all);
    
    weight_big = mt_big.Weight();
    fprintf('0°+90° 大磁铁线的总重量: %.1f kg\n', weight_big);
    
    z_line_big = 0:1:radius_sphere;
    Nz_big = numel(z_line_big);
    Bz_line_big_mT = zeros(size(z_line_big));
    
    for i = 1:Nz_big
        zz = z_line_big(i);
        [~, ~, Bz_grid_big] = mt_big.Field2D(0, 0, zz, 'z', 1);  % 单位：T
        Bz_line_big_mT(i) = Bz_grid_big * 1000;                  % 转 mT
    end
    
    Bz_big_max   = max(Bz_line_big_mT);
    Bz_big_min   = min(Bz_line_big_mT);
    Bz_big_mean  = mean(Bz_line_big_mT);
    Bz_big_delta = Bz_big_max - Bz_big_min;
    
    if Bz_big_max + Bz_big_min ~= 0
        Bz_big_ppm = Bz_big_delta / ((Bz_big_max + Bz_big_min)/2);
    else
        Bz_big_ppm = NaN;
    end
    
    fprintf('0°+90° 大磁铁线 Bz on axis (0..%d mm):\n', radius_sphere);
    fprintf('  max   = %.6g mT\n', Bz_big_max);
    fprintf('  mean  = %.6g mT\n', Bz_big_mean);
    fprintf('  min   = %.6g mT\n', Bz_big_min);
    fprintf('  delta = %.6g mT\n', Bz_big_delta);
    fprintf('  ppm   = %.6g\n',   Bz_big_ppm);
    
    % 10) 画大磁铁线的 Bz(z) 曲线
    figure('Name','B_z on axis for 0°+90° big-cube lines', ...
           'Units','normalized','Position',[0.2 0.2 0.6 0.6]);
    plot(z_line_big, Bz_line_big_mT, 'LineWidth', 1.5);
    grid on;
    xlabel('z (mm)');
    ylabel('B_z (mT)');
    title('B_z on axis for 25×25×25 magnet lines (0° & 90° centerlines)');
    hold on;
    yline(Bz_big_max,  'r--', 'Max',  'LabelVerticalAlignment','bottom');
    yline(Bz_big_mean, 'g--', 'Mean', 'LabelVerticalAlignment','bottom');
    yline(Bz_big_min,  'b--', 'Min',  'LabelVerticalAlignment','top');
    txt_big = sprintf('Max = %.3g mT\nMean = %.3g mT\nMin = %.3g mT\nΔ = %.3g mT\nppm = %.3g', ...
        Bz_big_max, Bz_big_mean, Bz_big_min, Bz_big_delta, Bz_big_ppm);
    x_text_big = z_line_big(round(0.65 * Nz_big));
    y_text_big = Bz_big_max;
    text(x_text_big, y_text_big, txt_big, ...
         'VerticalAlignment','top','BackgroundColor','w');
    hold off;
    
    % 11) 画 3D 磁体分布
    FOV = [-300, 300];
    DrawMagnetization( ...
        loc_big_all, ang_big_all, dims_big_all, ...
        FOV, FOV, FOV, ...
        'surface', Bz_grid_big ...
    );
end


%% =====================================================================
%  Helper: 构造某个 (R, base_z, degree) 的 ring 几何
% =====================================================================
function [loc_io, ang_io, Ms_ring, dims_ring] = build_ring_geom( ...
    R, base_z, degree, x_dim, y_dim, z_dim)

    current_base_z = base_z + sqrt(z_dim^2 + y_dim^2) / 2;

    pre_n = num_magnet(R, x_dim);          % 一圈磁体数
    theta = linspace(0, 360, pre_n + 1)';  % 极角 (deg)
    theta(end) = [];

    z_low  = -current_base_z;
    z_high =  current_base_z;

    r_outer = R + y_dim/2;                 % 中心圆半径

    xy  = [r_outer * cosd(theta), r_outer * sind(theta)];
    in  = [xy, repmat(z_low,  pre_n, 1)];
    out = [xy, repmat(z_high, pre_n, 1)];
    loc_io = [in; out];                    % 2*pre_n 块

    ang_io = [ ...
        theta + 90, zeros(pre_n,1), repmat(degree,         pre_n, 1); ...
        theta + 90, zeros(pre_n,1), repmat(180 - degree,   pre_n, 1)];

    dims_ring = repmat([x_dim, y_dim, z_dim], size(loc_io,1), 1);
    Ms_ring   = repmat(1.43, size(loc_io,1), 1);   % 残余磁通密度
end

%% =====================================================================
%  Helper: 估算一圈能放多少块
% =====================================================================
function n = num_magnet(radius, side)
    % radius: 圆半径
    % side  : 方块边长
    n_exact = pi / atan(side/(2*radius));
    n = floor(n_exact) - floor(60/side * radius / 135);
end
