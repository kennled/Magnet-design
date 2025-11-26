param_center = repelem(best_params, 2, 1);
ring_number=8;
ori_z=z_dimension;
new_z=ori_z/2;
range=5;
%% — 定义搜索范围：±20，步长1 / define search ranges ±20 step1
radii_ranges_all = cell(ring_number,1);
y_ranges_all     = cell(ring_number,1);
for ring = 1:ring_number
    R0 = param_center(ring,1);
    Y0 = param_center(ring,3);
    radii_ranges_all{ring} = (R0-range):(R0+range);
    y_ranges_all{ring}     = max(0, Y0-range):(Y0+range);
end

%% — 并行构建 allFields & allParams 示例 / Parallel build allFields & allParams
gridLen   = 3012;

allFields = cell(ring_number,1);
allParams = cell(ring_number,1);
hBuild    = waitbar(0,'Building allFields & allParams...');

for ring = 1:ring_number
    R_list = radii_ranges_all{ring};
    Y_list = y_ranges_all{ring};
    
    % 展平所有 (R,Y) 组合 / flatten all (R,Y) combos
    [R_mesh, Y_mesh] = meshgrid(R_list, Y_list);
    R_vec = R_mesh(:);
    Y_vec = Y_mesh(:);
    nConfigs = numel(R_vec);
    
    % 预分配 / pre-allocate
    tmpFields  = nan(nConfigs, gridLen);
    paramsList = nan(nConfigs,3);
    
    % 并行计算每个配置的 Bz / parfor over configs
    parfor idxC = 1:nConfigs
        R = R_vec(idxC);
        Y = Y_vec(idxC);
        paramsList(idxC, :) = [R, 0, Y];
        pre_n = num_magnet(R);       % 每环磁铁数量 / assume circle radius R
        theta = linspace(0,360,pre_n+1)'; theta(end) = [];
        z_low  = -base_z_location - (new_z+spacing)*ring + new_z*0.5;
        z_high =  base_z_location + (new_z+spacing)*ring - new_z*0.5;
        in  = [(R)*cosd(theta), (R)*sind(theta), repmat(z_low, pre_n,1)];
        out = [(R)*cosd(theta), (R)*sind(theta), repmat(z_high,pre_n,1)];
        loc_circle = [in; out];
        % — 1) 在圆上算出每个点相邻两条切线的交点
        planar = loc_circle(:,1:2);      % 圆面上各点
        npts   = size(planar,1);
        P1 = zeros(npts,2);
        P2 = zeros(npts,2);
        for i = 1:npts
            ip1 = mod(i,   npts) + 1;    % 下一个点
            im1 = mod(i-2, npts) + 1;    % 上一个点
        
            % 切线法线向量 = (xi, yi)，方程 a x + b y + c = 0
            a = planar(i,1);  b = planar(i,2);
            c = - (a*planar(i,1) + b*planar(i,2));
            % 下一个点的切线
            a2 = planar(ip1,1);  b2 = planar(ip1,2);
            c2 = - (a2*planar(ip1,1) + b2*planar(ip1,2));
            M1 = [a b; a2 b2];  v1 = [-c; -c2];
            P1(i,:) = (M1 \ v1)';
        
            % 上一个点的切线
            a3 = planar(im1,1);  b3 = planar(im1,2);
            c3 = - (a3*planar(im1,1) + b3*planar(im1,2));
            M2 = [a b; a3 b3];  v2 = [-c; -c3];
            P2(i,:) = (M2 \ v2)';
        end
        
        % — 2) 按 y 轴拉伸到椭圆
        P1_ell = [ P1(:,1), P1(:,2) * ratio ];
        P2_ell = [ P2(:,1), P2(:,2) * ratio ];
        
        % — 3) 根据交点算每条磁条的长度和中心
        dims_x = sqrt(sum((P2_ell - P1_ell).^2, 2))- 300*R/170/pre_n;
        centers = (P1_ell + P2_ell) / 2;
        r_norm = sqrt(sum(centers.^2, 2));      
        r_hat  = centers ./ [r_norm, r_norm];  
        loc_xy = centers + (Y/2) .* r_hat;      
        loc_io = [ ...
          loc_xy(1:pre_n,   :), repmat(z_low,  pre_n,1); 
          loc_xy(pre_n+1:end,:), repmat(z_high,pre_n,1) ...
        ];
        % — 4) 最后生成 dims
        dims = [ dims_x, repmat(Y, size(loc_io,1),1), repmat(new_z, size(loc_io,1),1) ];
        heading = atan2d(loc_io(:,2), loc_io(:,1)) + 90;
        heading(pre_n+1:end) = heading(pre_n+1:end) + 180;
        heading = mod(heading, 360);
        ang_io = [heading,           zeros(size(loc_io,1),2)];
    
        % 计算 Bz / compute Bz
        mt = MagTetris();
        mt = mt.AssignCuboid(loc_io, ang_io, repmat(1.43, size(loc,1),1), dims);
        slice_accum = []; 
        % 计算二维 Bz 场 / compute 2D field
        y_steps = 0:5:100;
        for s = 1:length(y_steps)
            yy = y_steps(s);  % 当前深度位置 (mm)
            r_xy_max = sqrt((radius_sphere^2 - yy^2)/2);  % 计算平面最大半径
            xg = 0:5:r_xy_max;  % x 方向网格 (mm)
            zg = 0:5:r_xy_max;  % z 方向网格 (mm)
            [~, ~, Bz_slice] = mt.Field2D(xg, zg, yy, 'x', 1);
            mask = dist2grid(xg, zg) > radius_sphere;
            Bz_slice(mask) = NaN;
            slice_accum = [slice_accum; Bz_slice(:) * 1000];
        end
        tmpFields(idxC, :) = slice_accum;
    end
    
    % 筛选无 NaN 列 / drop columns with any NaN
    validCols = ~any(isnan(tmpFields),1);
    allFields{ring} = tmpFields(:, validCols);
    allParams{ring} = paramsList;
    
    waitbar(ring/ring_number, hBuild);
end

close(hBuild);



%% — 运行 GA 找 8 层最佳参数 / run GA to get best 8-ring params
nvars  = ring_number;
lb     = ones(1, nvars);
ub     = cellfun(@(P) size(P,1), allParams);
intcon = 1:nvars;
options = optimoptions('ga', 'Display', 'off', 'UseParallel', true, 'PopulationSize', 25000, 'MaxGenerations', 250, 'CrossoverFraction', 0.45, 'EliteCount', round(25000*0.10), 'PlotFcn', {@gaplotbestf});

fun = @(x) gaObjective(x, allFields);
[x_opt, fval] = ga(fun, nvars, [], [], [], [], lb, ub, [], intcon, options);

% 重组最佳参数矩阵 8×3
best_params_new = zeros(ring_number,3);
for ring = 1:ring_number
    best_params_new(ring, :) = allParams{ring}(x_opt(ring), :);
end

%% — 一次性累积 8 层几何 / build all rings at once
loc_all  = [];
ang_all  = [];
dims_all = [];
for ring = 1:ring_number
    R = best_params_new(ring,1);
    Y = best_params_new(ring,3); 
    pre_n = num_magnet(R);       % 每环磁铁数量 / assume circle radius R
    theta = linspace(0,360,pre_n+1)'; theta(end) = [];
    z_low  = -base_z_location - (new_z+spacing)*ring + new_z*0.5;
    z_high =  base_z_location + (new_z+spacing)*ring - new_z*0.5;
    in  = [(R)*cosd(theta), (R)*sind(theta), repmat(z_low, pre_n,1)];
    out = [(R)*cosd(theta), (R)*sind(theta), repmat(z_high,pre_n,1)];
    loc_circle = [in; out];
    % — 1) 在圆上算出每个点相邻两条切线的交点
    planar = loc_circle(:,1:2);      % 圆面上各点
    npts   = size(planar,1);
    P1 = zeros(npts,2);
    P2 = zeros(npts,2);
    for i = 1:npts
        ip1 = mod(i,   npts) + 1;    % 下一个点
        im1 = mod(i-2, npts) + 1;    % 上一个点
    
        % 切线法线向量 = (xi, yi)，方程 a x + b y + c = 0
        a = planar(i,1);  b = planar(i,2);
        c = - (a*planar(i,1) + b*planar(i,2));
        % 下一个点的切线
        a2 = planar(ip1,1);  b2 = planar(ip1,2);
        c2 = - (a2*planar(ip1,1) + b2*planar(ip1,2));
        M1 = [a b; a2 b2];  v1 = [-c; -c2];
        P1(i,:) = (M1 \ v1)';
    
        % 上一个点的切线
        a3 = planar(im1,1);  b3 = planar(im1,2);
        c3 = - (a3*planar(im1,1) + b3*planar(im1,2));
        M2 = [a b; a3 b3];  v2 = [-c; -c3];
        P2(i,:) = (M2 \ v2)';
    end
    
    % — 2) 按 y 轴拉伸到椭圆
    P1_ell = [ P1(:,1), P1(:,2) * ratio ];
    P2_ell = [ P2(:,1), P2(:,2) * ratio ];
    
    % — 3) 根据交点算每条磁条的长度和中心
    dims_x = sqrt(sum((P2_ell - P1_ell).^2, 2))- 300*R/170/pre_n;
    centers = (P1_ell + P2_ell) / 2;
    r_norm = sqrt(sum(centers.^2, 2));      
    r_hat  = centers ./ [r_norm, r_norm];  
    loc_xy = centers + (Y/2) .* r_hat;      
    loc_io = [ ...
      loc_xy(1:pre_n,   :), repmat(z_low,  pre_n,1); 
      loc_xy(pre_n+1:end,:), repmat(z_high,pre_n,1) ...
    ];
    % — 4) 最后生成 dims
    dims = [ dims_x, repmat(Y, size(loc_io,1),1), repmat(new_z, size(loc_io,1),1) ];
    heading = atan2d(loc_io(:,2), loc_io(:,1)) + 90;
    heading(pre_n+1:end) = heading(pre_n+1:end) + 180;
    heading = mod(heading, 360);
    ang_io = [heading, zeros(size(loc_io,1),2)];
    
    loc_all  = [loc_all;  loc_io];
    ang_all  = [ang_all;  ang_io];
    dims_all = [dims_all; dims];
end

%% — 创建 MagTetris 并计算场 / assign & compute field
mt = MagTetris();
mt = mt.AssignCuboid( loc_all, ang_all, ...
    repmat(1.43, size(loc_all,1),1), dims_all );
slice_accum = []; 
% 计算二维 Bz 场 / compute 2D field
y_steps = 0:5:100;
for s = 1:length(y_steps)
    yy = y_steps(s);  % 当前深度位置 (mm)
    r_xy_max = sqrt((radius_sphere^2 - yy^2)/2);  % 计算平面最大半径
    xg = 0:5:r_xy_max;  % x 方向网格 (mm)
    zg = 0:5:r_xy_max;  % z 方向网格 (mm)
    [~, ~, Bz_slice] = mt.Field2D(xg, zg, yy, 'x', 1);
    mask = dist2grid(xg, zg) > radius_sphere;
    Bz_slice(mask) = NaN;
    slice_accum = [slice_accum; Bz_slice(:) * 1000];
end
Bz = slice_accum;
%% — 输出 δ/mean, mean 和重量 / report δ/mean, mean & weight
meanBz  = nanmean(Bz(:));
deltaBz = nanmax(Bz(:)) - nanmin(Bz(:));
fprintf('场 δ/mean = %.4f, mean = %.4f mT\n', deltaBz/meanBz*1000000, meanBz);
fprintf('总重量 = %.1f kg\n', mt.Weight());

%% — 绘制磁化方向 / draw magnetization
FOV = [-300,300];
DrawMagnetization(loc_all, ang_all, dims_all, FOV, FOV, FOV, 'surface', Bz);

toc;

%% — GA 目标函数 / GA objective function
function f = gaObjective(x, allFields)
    comb = zeros(1, size(allFields{1},2));
    for k = 1:numel(allFields)
        idx = round(x(k));
        comb = comb + allFields{k}(idx, :);
    end
    m = mean(comb);
    if m>140 && m<160
        f = (max(comb)-min(comb)) / m*1000000;
    else
        f = inf;
    end
end

%% — 辅助函数 / Helpers
function D = dist2grid(xg, zg)
    [X,Z] = meshgrid(xg, zg);
    D = sqrt(X.^2 + Z.^2);
end

function n = num_magnet(radius)
    side    = 12;
    n_exact = pi / atan(side/(2*radius));
    n = floor(n_exact);
end