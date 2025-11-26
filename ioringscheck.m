%% build_allBz_extended.m
% 主脚本：扫描参数组合，计算 allBz 并保存

tic;

%% 1. 几何参数 Geometry setup
radius_sphere = 100;          % [mm] 取样球半径 (sampling sphere radius)

block_size    = 6;           % [mm] 单块永磁体边长 (cubic magnet edge)
x_dim = block_size;
y_dim = block_size;
z_dim = block_size;

base_z_values = 0:24:250;             % 可以写成向量: [0, 20, ...] (can be a vector later)

%% 2. 设计参数网格 Design parameter grid
% 半径 R、倾角 degree、基准 z 位置 base_z
R_values      = 170:24:250;      % 目前只有一个 R，如果以后要扫范围可改成向量
degree_values = -175:5:180;         % 倾角 sweep
% base_z_values 已在上面定义

% 生成所有组合 indices of all parameter combos
[R_idx, D_idx, Z_idx] = ndgrid( ...
    1:numel(R_values), ...
    1:numel(degree_values), ...
    1:numel(base_z_values));

combo_idx    = [R_idx(:), D_idx(:), Z_idx(:)];
total_combos = size(combo_idx, 1);

% 结果容器 Result containers
allBz      = cell(numel(R_values), numel(degree_values), numel(base_z_values));
temp_allBz = cell(total_combos, 1);

%% 3. 并行计算每个参数组合 Parallel loop over all designs
parfor k = 1:total_combos
    temp_allBz{k} = simulate_one_combo( ...
        k, combo_idx, ...
        R_values, degree_values, base_z_values, ...
        x_dim, y_dim, z_dim, ...
        radius_sphere);
end

%% 4. 把线性索引结果塞回 3D cell Restore to 3-D cell array
for k = 1:total_combos
    r_i = combo_idx(k, 1);
    d_i = combo_idx(k, 2);
    z_i = combo_idx(k, 3);
    allBz{r_i, d_i, z_i} = temp_allBz{k};
end

save('allBz_extended.mat', 'allBz');

fprintf('Total elapsed time: %.2f seconds\n', toc);

%% =====================================================================
%% 子函数 / Helper functions
%% =====================================================================

function slice_accum = simulate_one_combo(k, combo_idx, ...
                                          R_values, degree_values, base_z_values, ...
                                          x_dim, y_dim, z_dim, ...
                                          radius_sphere)
    % 解包索引 Unpack indices
    r_idx = combo_idx(k, 1);
    d_idx = combo_idx(k, 2);
    z_idx = combo_idx(k, 3);

    % 对应的参数 Values for this combo
    R      = R_values(r_idx);
    degree = degree_values(d_idx);
    base_z = base_z_values(z_idx);

    %% 3.1 布置永磁体环形几何 Magnet ring geometry
    current_base_z = base_z + sqrt(z_dim^2 + y_dim^2) / 2;
    pre_n = num_magnet(R, x_dim);             % 每圈磁体数 number of blocks on the ring
    theta = linspace(0, 360, pre_n + 1)';     % 极角 (deg)
    theta(end) = [];                          % 去掉重复 360°

    z_low  = -current_base_z;
    z_high =  current_base_z;

    r_outer = R + y_dim/2;                    % 磁体中心圆半径

    % in/out 两层磁体（下/上） Lower & upper rings
    xy     = [r_outer * cosd(theta), r_outer * sind(theta)];
    in     = [xy, repmat(z_low,  pre_n, 1)];
    out    = [xy, repmat(z_high, pre_n, 1)];
    loc_io = [in; out];                       % 2*pre_n blocks

    % 磁化方向 angles of magnetization
    ang_io = [ ...
        theta + 90, zeros(pre_n,1), repmat(degree, pre_n, 1); ...
        theta + 90, zeros(pre_n,1), repmat(180 - degree, pre_n, 1)];
    
    % 每块尺寸 dims of each cuboid
    dims = repmat([x_dim, y_dim, z_dim], size(loc_io,1), 1);

    % 构造 MagTetris 对象 Build magnet model
    mt = MagTetris();
    mt = mt.AssignCuboid(loc_io, ang_io, repmat(1.43, size(loc_io,1), 1), dims);

    %% 3.2 在 1/4 球面上采样 Bz Sample Bz on a quarter of the sphere
    z_steps = 0:2:radius_sphere;     % z 从 0 到 R_sphere，步长 2mm

    slice_accum = [];

    for zz = z_steps
        % 对应截面圆半径 radius of circle at this z
        r_circle_sq = radius_sphere^2 - zz^2;
        if r_circle_sq <= 0
            r_circle = 0;
        else
            r_circle = sqrt(r_circle_sq);
        end

        if r_circle == 0
            % 球顶：只有一个点 single point at the pole
            xg = 0; 
            yg = 0;
            [~, ~, Bz_grid] = mt.Field2D(xg, yg, zz, 'z', 1);
            Bz_slice = diag(Bz_grid);    % 1x1
        else
            % 保留你原来的角度采样策略 keep your original angular sampling
            % 原式: num_angles = round(2*pi * r_circle / 5 / 4);
            num_angles = max(1, round(2*pi * r_circle / 5 / 4));
            angles = linspace(0, pi/2, num_angles);   % 只取 1/4 圆 (0~90°)
            xg = r_circle * cos(angles);
            yg = r_circle * sin(angles);

            [~, ~, Bz_grid] = mt.Field2D(xg, yg, zz, 'z', 1);
            % 用 diag 取 (x_i, y_i) 这条对角线上的点
            Bz_slice = diag(Bz_grid);
        end

        % 存成一条长向量 Stack as one long vector, 转成 mT→µT
        slice_accum = [slice_accum; Bz_slice(:) * 1000];
    end
end

function n = num_magnet(radius, side)
    % 估算一圈能放多少块 Estimate number of magnets on a ring
    n_exact = pi / atan(side/(2*radius));
    n = floor(n_exact) - floor(10 * radius / 135);
end
