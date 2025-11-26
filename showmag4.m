clc; clear; tic;

%% — 参数设置 / Parameter setup
radius_sphere   = 100;           % 琨面半径 / sphere radius (mm)
x_dimension     = 12;            % 磁铁 X 方向尺寸 / magnet size in X (mm)
ring_number     = 8;             % 环数 / number of rings
z_dimension     = 350 / 5/2;            % 每环厚度 / ring thickness (mm)
spacing         = 0;             % 环间间隔 / ring spacing (mm)
base_z_location = 350/5;            % 中心面 Z 坐标 / center plane Z (mm)
ratio = 23/37;                   % 椭圆短半轴与长半轴比值 / ellipticity ratio
Ka_vals = [];                    % 不再使用 Ka/Kb 全部扫描
Kb_vals = [];


best_params = [
    250.0, 1.1680, 1.2486;   % Ring 1 / 环1: R=250.0, Ka=1.1680, Kb=1.2486
    210.0, 1.1381, 1.1776;   % Ring 2 / 环2: R=210.0, Ka=1.1381, Kb=1.1776
    295.0, 1.0644, 1.0316;   % Ring 3 / 环3: R=295.0, Ka=1.0644, Kb=1.0316
    295.0, 1.0305, 1.0316;   % Ring 4 / 环4: R=295.0, Ka=1.0305, Kb=1.0316
    195.0, 1.5077, 1.5419;   % Ring 5 / 环5: R=195.0, Ka=1.5077, Kb=1.5419
    155.0, 1.5484, 1.3609;   % Ring 6 / 环6: R=155.0, Ka=1.5484, Kb=1.3609
    150.0, 2.2733, 2.7405;   % Ring 7 / 环7: R=150.0, Ka=2.2733, Kb=2.7405
    150.0, 2.2133, 1.8081    % Ring 8 / 环8: R=150.0, Ka=2.2133, Kb=1.8081
];

loc_all  = [];
ang_all  = [];
dims_all = [];

for ring = 1:ring_number
    % — 1) 读取这一环的 (R, Ka, Kb) / Read (R, Ka, Kb) —
    R  = best_params(ring, 1);
    Ka = best_params(ring, 2);
    Kb = best_params(ring, 3);
    
    % — 2) 计算椭圆周长等分 / Compute equally spaced points on ellipse —
    a = R;                % 椭圆长半轴
    b = R * ratio;        % 椭圆短半轴
    M = 1e4;
    t_vals = linspace(0, 2*pi, M);
    integrand = sqrt((a*sin(t_vals)).^2 + (b*cos(t_vals)).^2);
    S_cum = cumtrapz(t_vals, integrand);
    L_total = S_cum(end);  % 椭圆周长近似值
    N = round(L_total / (x_dimension + 5));  % 将周长分成 N 段，大致保证每段 ≈ x_dimension
    
    % 等距取点 t_k, x_k, y_k / Get N equally spaced parameters
    s_targets = (0:N-1) * (L_total / N);
    t_k = interp1(S_cum, t_vals, s_targets, 'linear');
    x_k = a * cos(t_k);   % 椭圆上取点的 x 坐标
    y_k = b * sin(t_k);   % 椭圆上取点的 y 坐标
    
    centers = [ x_k(:), y_k(:) ];            % 原始中心坐标 (N×2)
    centers = repmat(centers, 2, 1);         % 上下两层合并 (2N×2)
    dims_x = x_dimension * ones(2*N, 1);     % X 方向尺寸固定 (2N×1)
    r_norm = sqrt(sum(centers.^2, 2));       % 当前半径 (2N×1)
    r_hat  = centers ./ [r_norm, r_norm];    % 单位径向向量 (2N×2)
    
    z_low  = -base_z_location - (z_dimension + spacing)*ring + z_dimension*0.5;
    z_high =  base_z_location + (z_dimension + spacing)*ring - z_dimension*0.5;
    
    % — 3) 计算内椭圆 a_in, b_in 以及外椭圆 a_out, b_out / Inner & outer ellipse —
    a_in  = a;
    b_in  = b;
    a_out = Ka * a_in;
    b_out = Kb * b_in;
    
    % — 4) 沿每个单位径向 r_hat 求外椭圆交点 / Compute intersection t —
    %   公式：t = (a_out*b_out) / sqrt((b_out*u)^2 + (a_out*v)^2)
    t_val = (a_out * b_out) ./ sqrt((b_out * r_hat(:,1)).^2 + (a_out * r_hat(:,2)).^2);
    r_out = t_val;   % (2N×1)
    
    % — 5) 内椭圆半径 r_in / Inner radii —
    r_in = r_norm;  % (2N×1)
    
    % — 6) 计算各磁条厚度 Y_dimension = r_out - r_in，并取整 / Thickness of each block —
    Y_dimension = round(r_out - r_in);  % (2N×1)
    
    % — 7) 根据 centers 和 Y_dimension 求 loc_xy, loc_io, dims, ang_io —
    loc_xy = centers + (Y_dimension/2) .* r_hat;      
    loc_io = [ ...
      loc_xy(1:N,   :), repmat(z_low,  N, 1); 
      loc_xy(N+1:end,:), repmat(z_high, N, 1) ...
    ];  % (2N×3)
    dims = [ dims_x, Y_dimension, repmat(z_dimension, size(loc_io,1),1) ];  % (2N×3)
    
    heading = atan2d(loc_io(:,2), loc_io(:,1)) + 90;
    heading(N+1:end) = heading(N+1:end) + 180;
    heading = mod(heading, 360);    % 保证在 [0,360) 范围内
    ang_io = [ heading, zeros(size(loc_io,1),2) ];  % (2N×3)
    
    % — 8) 累加到全局 / Accumulate into global arrays —
    loc_all  = [ loc_all;  loc_io ];
    ang_all  = [ ang_all;  ang_io ];
    dims_all = [ dims_all; dims ];
end

%% — 9) 创建 MagTetris 并分配磁铁 / Assign all magnets at once —
mt = MagTetris();
mt = mt.AssignCuboid( loc_all, ang_all, ...
    repmat(1.43, size(loc_all,1), 1), dims_all );

%% — 10) 计算二维 Bz 场并采样“对角线” / Compute 2D Bz field on diagonal —
slice_accum = [];
y_steps = 0:5:100;
for s = 1:length(y_steps)
    yy = y_steps(s);  % 当前深度位置 (mm)
    r_circle = sqrt(radius_sphere^2 - yy^2);  
    num_angles = round(2*pi * r_circle / 5 / 4);
    angles = linspace(0, pi/2, num_angles);
    xg = r_circle * cos(angles);   % x 坐标 (mm)
    zg = r_circle * sin(angles);   % z 坐标 (mm)
    [~, ~, Bz_grid] = mt.Field2D(xg, zg, yy, 'x', 1);
    Bz_slice=diag(Bz_grid);
    slice_accum = [slice_accum; Bz_slice(:) * 1000];
end    

Bz = slice_accum;

%% — 11) 输出 δ/mean, mean 和总重量 / Report δ/mean, mean & total weight —
meanBz  = mean(Bz(:));
deltaBz = max(Bz(:)) - min(Bz(:));
fprintf('场 δ/mean = %.4f, mean = %.4f mT\n', deltaBz/meanBz*1e6, meanBz);
fprintf('总重量 = %.1f kg\n', mt.Weight());

%% — 12) 绘制磁化方向及表面场 / Draw magnetization and surface field —
FOV = [-300, 300];
DrawMagnetization(loc_all, ang_all, dims_all, FOV, FOV, FOV, 'surface', Bz);

toc;
