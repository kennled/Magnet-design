clear; clc;

%% ================== 0. 配置参数（Config） ==================
x_dim = 40;             % [mm]
R_inner      = 170;     % [mm] 内侧半径
base_z_plane = 250;     % [mm] 上表面 z = +250

y_dim_cubic = 80;       % 原始 cubic 的 y 方向尺寸 [mm]
z_dim       = 80;       % [mm]

% 轴上采样范围
radius_axis = 100;       % z 从 0 ~ 80 mm
z_step_axis = 2;        % [mm]

%% ================== 1. 构造「合在一起」的单 cubic 环 ==================
[loc_merge, ang_merge, Ms_merge, dims_merge] = build_single_ring( ...
    R_inner, base_z_plane, x_dim, y_dim_cubic, z_dim);

mt_merge = MagTetris();
mt_merge = mt_merge.AssignCuboid(loc_merge, ang_merge, Ms_merge, dims_merge);

[z_axis, Bz_merge_mT, stats_merge] = sample_axis_field_simple( ...
    mt_merge, radius_axis, z_step_axis);

weight = mt_merge.Weight();
fprintf('Weight: %.1f kg\n', weight);

fprintf('  Bz_mean = %.4g mT, ppm = %.4g\n', ...
    stats_merge.Bz_mean, stats_merge.Bz_ppm);

%% ================== 2. 构造「拆成两个环」的几何 ==================
[loc_split, ang_split, Ms_split, dims_split] = build_split_ring_from_cubic( ...
    R_inner, base_z_plane, x_dim, y_dim_cubic, z_dim);

mt_split = MagTetris();
mt_split = mt_split.AssignCuboid(loc_split, ang_split, Ms_split, dims_split);

[z_axis2, Bz_split_mT, stats_split] = sample_axis_field_simple( ...
    mt_split, radius_axis, z_step_axis);

weight = mt_split.Weight();
fprintf('Weight: %.1f kg\n', weight);

fprintf('  Bz_mean = %.4g mT, ppm = %.4g\n', ...
    stats_split.Bz_mean, stats_split.Bz_ppm);

%% ================== 3. 对比 Bz(z) 曲线 ==================
figure('Name', 'Axis B_z: merged vs split');
plot(z_axis,  Bz_merge_mT, '-o', ...
     z_axis2, Bz_split_mT, '-x');
grid on;
xlabel('z (mm)');
ylabel('B_z (mT)');
title(sprintf('Axis B_z: merged cubic vs split rings (R_{in} = %.0f, y = %.0f)', ...
    R_inner, y_dim_cubic));
legend('Merged cubic ring', 'Split into 2 rings', 'Location', 'best');

%% ================== A. 选择你的 base magnet（merged 或 split） ==================
use_split_base = true;  % true: 用 mt_split 作为 basemag；false: 用 mt_merge

if use_split_base
    mt_base   = mt_split;
    loc_base  = loc_split;
    ang_base  = ang_split;
    Ms_base   = Ms_split;
    dims_base = dims_split;
else
    mt_base   = mt_merge;
    loc_base  = loc_merge;
    ang_base  = ang_merge;
    Ms_base   = Ms_merge;
    dims_base = dims_merge;
end

%% ================== B. 先算 base 的轴上 Bz(z) ==================
[z_axis, Bz_base_mT, stats_base] = sample_axis_field_simple(mt_base, radius_axis, z_step_axis);
Bz_total_mT = Bz_base_mT;                 % 当前总场（superposition）
weight_total = mt_base.Weight();

% 最终几何（用于最后真的拼成一个 MagTetris）
loc_all  = loc_base;
ang_all  = ang_base;
Ms_all   = Ms_base;
dims_all = dims_base;

fprintf('\n[BASE] ppm = %.4g, mean = %.4g mT, weight = %.3f kg\n', ...
    stats_base.Bz_ppm, stats_base.Bz_mean, weight_total);

%% ================== C. 你要加的 10 个 rot_ring 参数 ==================
R_ring_inner = 170;                % 你指定的 r=170 (这里对应 R_inner)
x_ring = 12;  y_ring = 12;  z_ring = 12;   % 你没写 ring 的尺寸，我按 12mm cube 先给默认（可改）
dz = 12*sqrt(2);                   % step in z-center-abs
z_center_list = (1:9) * dz;       % 10 points, low -> high

angle_list = 0:5:355;              % rotation scan list

% 记录结果
bestAngle_deg = zeros(numel(z_center_list), 1);
ppm_after     = zeros(numel(z_center_list), 1);
mean_after    = zeros(numel(z_center_list), 1);
delta_after   = zeros(numel(z_center_list), 1);
weight_after  = zeros(numel(z_center_list), 1);

%% ================== D. 逐圈添加：每圈扫描角度，选 ppm 最小 ==================
for k = 1:numel(z_center_list)
    zc = z_center_list(k);
    base_z_plane_ring = zc;
    best_ppm = inf;
    best_rot = NaN;
    best_Bz_ring = [];
    best_loc = []; best_ang = []; best_Ms = []; best_dims = [];
    best_stats = struct();
    best_w_ring = 0;

    for a = 1:numel(angle_list)
        rot = angle_list(a);

        % --- 生成候选 ring（注意：这个函数默认是上下对称两层 ±z） ---
        [loc_r, ang_r, Ms_r, dims_r] = build_rot_ring( ...
            R_ring_inner, base_z_plane_ring, x_ring, y_ring, z_ring, rot);

        % 只算这个 ring 自己的轴上 Bz，再与当前总场叠加（superposition）
        mt_r = MagTetris();
        mt_r = mt_r.AssignCuboid(loc_r, ang_r, Ms_r, dims_r);

        [~, Bz_ring_mT, ~] = sample_axis_field_simple(mt_r, radius_axis, z_step_axis);

        Bz_try = Bz_total_mT + Bz_ring_mT;
        stats_try = stats_from_curve(Bz_try);

        if stats_try.Bz_ppm < best_ppm
            best_ppm     = stats_try.Bz_ppm;
            best_rot     = rot;

            best_Bz_ring = Bz_ring_mT;
            best_loc     = loc_r; best_ang = ang_r; best_Ms = Ms_r; best_dims = dims_r;
            best_stats   = stats_try;
            best_w_ring  = mt_r.Weight();
        end
    end

    % --- 固定加入这一圈（用该圈最优角度） ---
    Bz_total_mT = Bz_total_mT + best_Bz_ring;

    loc_all  = [loc_all;  best_loc];
    ang_all  = [ang_all;  best_ang];
    Ms_all   = [Ms_all;   best_Ms];
    dims_all = [dims_all; best_dims];

    weight_total = weight_total + best_w_ring;

    bestAngle_deg(k) = best_rot;
    ppm_after(k)     = best_stats.Bz_ppm;
    mean_after(k)    = best_stats.Bz_mean;
    delta_after(k)   = best_stats.Bz_delta;
    weight_after(k)  = weight_total;

    fprintf('[Ring %02d] zc=%.3f mm | bestRot=%3d deg | ppm=%.4g | mean=%.4g mT | W=%.3f kg\n', ...
        k, zc, best_rot, best_stats.Bz_ppm, best_stats.Bz_mean, weight_total);
end

%% ================== E. 最后再真正拼成一个 mt_final 验证一下 ==================
mt_final = MagTetris();
mt_final = mt_final.AssignCuboid(loc_all, ang_all, Ms_all, dims_all);

[z_axis3, Bz_final_mT, stats_final] = sample_axis_field_simple(mt_final, radius_axis, z_step_axis);

fprintf('\n[FINAL CHECK] ppm = %.4g, mean = %.4g mT, weight = %.3f kg\n', ...
    stats_final.Bz_ppm, stats_final.Bz_mean, mt_final.Weight());

figure('Name','Axis Bz: base vs after 10 rot_rings');
plot(z_axis, Bz_base_mT, '-o', z_axis3, Bz_final_mT, '-x');
grid on; xlabel('z (mm)'); ylabel('B_z (mT)');
legend('Base', 'Base + 10 rings', 'Location','best');
title('Axis B_z superposition optimization (greedy per ring)');

save('base_plus_10_rot_rings.mat', ...
    'loc_all','ang_all','Ms_all','dims_all', ...
    'z_axis','Bz_base_mT','z_axis3','Bz_final_mT', ...
    'bestAngle_deg','ppm_after','mean_after','delta_after','weight_after','stats_final');
FOV = [-300, 300];
Bz_last = [];

DrawMagnetization( ...
    loc_all, ang_all, dims_all, ...
    FOV, FOV, FOV, ...
    'surface', Bz_last ...
);
%% ================== helper: stats from curve（不用 mt，纯 Bz 数组） ==================
function stats = stats_from_curve(Bz_line_mT)
    Bz_max   = max(Bz_line_mT);
    Bz_min   = min(Bz_line_mT);
    Bz_mean  = mean(Bz_line_mT);
    Bz_delta = Bz_max - Bz_min;

    if (Bz_max + Bz_min) ~= 0
        Bz_ppm = Bz_delta / ((Bz_max + Bz_min)/2) * 1e6;
    else
        Bz_ppm = NaN;
    end

    stats.Bz_max   = Bz_max;
    stats.Bz_min   = Bz_min;
    stats.Bz_mean  = Bz_mean;
    stats.Bz_delta = Bz_delta;
    stats.Bz_ppm   = Bz_ppm;
end


%% ================== 函数定义 ==================
function [loc_io, ang_io, Ms_ring, dims_ring] = build_single_ring( ...
    R_inner, base_z_plane, x_dim, y_dim, z_dim)
% 单环（上下对称），y_dim 为整块厚度：
%   r_center = R_inner + y_dim/2
%   z_center_abs 由 z_center + z_dim/2 = base_z_plane 决定

    pre_n = num_magnet(R_inner, x_dim);      % 环上一圈块数
    theta = linspace(0, 360, pre_n + 1)'; 
    theta(end) = [];

    % z 方向：由约束 z_center + z_dim/2 = base_z_plane 决定
    z_center_abs = base_z_plane - z_dim/2;
    z_low  = -z_center_abs;
    z_high =  z_center_abs;

    % 半径：由约束 y_center - y_dim/2 = R_inner 决定
    r_center = R_inner + y_dim/2;

    xy = [r_center * cosd(theta), ...
          r_center * sind(theta)];

    % 上下两层
    loc_io = [ ...
        xy, repmat(z_low,  pre_n, 1); ...
        xy, repmat(z_high, pre_n, 1)];

    degree = 0;   % 你可以改成别的角度
    ang_io = [ ...
        theta + 90, zeros(pre_n,1), repmat(degree,       pre_n, 1); ...
        theta + 90, zeros(pre_n,1), repmat(180 - degree, pre_n, 1)];

    dims_ring = repmat([x_dim, y_dim, z_dim], 2*pre_n, 1);
    Ms_ring   = repmat(1.43,                 2*pre_n, 1);
end

function [loc_io, ang_io, Ms_ring, dims_ring] = build_split_ring_from_cubic( ...
    R_inner, base_z_plane, x_dim, y_dim_cubic, z_dim)
    pre_n = num_magnet(R_inner, x_dim);
    theta = linspace(0, 360, pre_n + 1)'; 
    theta(end) = [];

    % z 方向同上
    z_center_abs = base_z_plane - z_dim/2;
    z_low  = -z_center_abs;
    z_high =  z_center_abs;

    % 原来粗环的中心半径
    r_center = R_inner + y_dim_cubic/2;

    % 拆成两个半厚度环
    y_half = y_dim_cubic/2;
    r1 = r_center - y_dim_cubic/4;   % 内环中心
    r2 = r_center + y_dim_cubic/4;   % 外环中心

    xy1 = [r1 * cosd(theta), r1 * sind(theta)];
    xy2 = [r2 * cosd(theta), r2 * sind(theta)];

    % 顺序：内环下层, 内环上层, 外环下层, 外环上层
    loc_io = [ ...
        xy1, repmat(z_low,  pre_n, 1); ...
        xy1, repmat(z_high, pre_n, 1); ...
        xy2, repmat(z_low,  pre_n, 1); ...
        xy2, repmat(z_high, pre_n, 1)];

    degree = 0;
    ang_one_ring = [ ...
        theta + 90, zeros(pre_n,1), repmat(degree,       pre_n, 1); ...
        theta + 90, zeros(pre_n,1), repmat(180 - degree, pre_n, 1)];

    % 两个同样磁化方向的环
    ang_io = [ang_one_ring; ang_one_ring];

    % 注意：维持总体积不变 → y 使用 y_half
    dims_in_ring = repmat([x_dim, y_half, z_dim], 2*pre_n, 1);
    dims_out_ring = repmat([x_dim*r2/r1+2, y_half, z_dim], 2*pre_n, 1);
    dims_ring     = [dims_in_ring; dims_out_ring];

    Ms_ring = repmat(1.43, size(dims_ring,1), 1);
end
function n = num_magnet(radius, side)
% 根据半径和方块边长估算一圈能放多少块磁体（你的原始公式）
    n_exact = pi / atan(side / (2*radius));
    n = floor(n_exact) - floor(60/side * radius / 135);
end

function [z_line, Bz_line_mT, stats] = sample_axis_field_simple( ...
    mt, radius_axis, z_step)
% 在 z 轴上采样 Bz，并计算 Max / Min / Mean / Delta / ppm

    z_line = 0:z_step:radius_axis;
    Nz     = numel(z_line);

    Bz_line_mT = zeros(size(z_line));

    for i = 1:Nz
        zz = z_line(i);
        [~, ~, Bz_grid] = mt.Field2D(0, 0, zz, 'z', 1);  % [T]
        Bz_line_mT(i) = Bz_grid * 1000;                  % 转成 mT
    end

    Bz_max   = max(Bz_line_mT);
    Bz_min   = min(Bz_line_mT);
    Bz_mean  = mean(Bz_line_mT);
    Bz_delta = Bz_max - Bz_min;

    if Bz_max + Bz_min ~= 0
        Bz_ppm = Bz_delta / ((Bz_max + Bz_min)/2) * 1e6;
    else
        Bz_ppm = NaN;
    end

    stats.Bz_max   = Bz_max;
    stats.Bz_min   = Bz_min;
    stats.Bz_mean  = Bz_mean;
    stats.Bz_delta = Bz_delta;
    stats.Bz_ppm   = Bz_ppm;
end

function [loc_io, ang_io, Ms_ring, dims_ring] = build_rot_ring( ...
    R_inner, base_z_plane, x_dim, y_dim, z_dim, rotationagle)

    pre_n = num_magnet(R_inner, x_dim);      % 环上一圈块数
    theta = linspace(0, 360, pre_n + 1)'; 
    theta(end) = [];

    % z 方向：由约束 z_center + z_dim/2 = base_z_plane 决定
    z_center_abs = base_z_plane-z_dim*sqrt(2)/2;
    z_low  = -z_center_abs;
    z_high =  z_center_abs;

    % 半径：由约束 y_center - y_dim/2 = R_inner 决定
    r_center = R_inner+y_dim*sqrt(2)/2;

    xy = [r_center * cosd(theta), ...
          r_center * sind(theta)];

    % 上下两层
    loc_io = [ ...
        xy, repmat(z_low,  pre_n, 1); ...
        xy, repmat(z_high, pre_n, 1)];

    degree = rotationagle;   % 你可以改成别的角度
    ang_io = [ ...
        theta + 90, zeros(pre_n,1), repmat(degree,       pre_n, 1); ...
        theta + 90, zeros(pre_n,1), repmat(180 - degree, pre_n, 1)];

    dims_ring = repmat([x_dim, y_dim, z_dim], 2*pre_n, 1);
    Ms_ring   = repmat(1.43,                 2*pre_n, 1);
end
