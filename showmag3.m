%% — 累积所有环的几何 / build all rings at once
loc_all   = [];
ang_all   = [];
dims_all  = [];

best_params = [
    250, 0, 42;   % Ring 1: R=285.0, Ka=1.15, Kb=1.00
    210, 0, 29;   % Ring 2: R=230.0, Ka=1.10, Kb=1.05
    295, 0, 19;   % Ring 3: R=240.0, Ka=1.05, Kb=1.00
    295, 0, 9;   % Ring 4: R=300.0, Ka=1.00, Kb=1.00
    195, 0, 99;   % Ring 5: R=290.0, Ka=1.10, Kb=1.35
    155, 0, 85;   % Ring 6: R=185.0, Ka=1.40, Kb=1.30
    150, 0, 191;   % Ring 7: R=185.0, Ka=1.30, Kb=1.35
    150, 0, 182    % Ring 8: R=185.0, Ka=1.60, Kb=2.00
];
for ring = 1:ring_number
    R = best_params(ring,1);
    Y = best_params(ring,3);    % 直接用作磁条高度 / bar height (mm)
    
    % 计算每环磁铁数量和角度 / number & angles
    pre_n = num_magnet(R);
    theta = linspace(0,360,pre_n+1)'; theta(end) = [];
    
    % 计算上下表面 Z 坐标 / compute z positions
    z_in  = -base_z_location - (z_dimension+spacing)*ring + 0.5*z_dimension;
    z_out =  base_z_location + (z_dimension+spacing)*ring - 0.5*z_dimension;
    
    % 入极/出极 位置数组 / in/out positions
    in  = [(R+Y/2)*cosd(theta), (R+Y/2)*sind(theta), repmat(z_in, pre_n,1)];
    out = [(R+Y/2)*cosd(theta), (R+Y/2)*sind(theta), repmat(z_out,pre_n,1)];
    
    % 拼接位置和方向 / append loc & ang
    loc_all = [loc_all; in; out];
    ang_all = [ang_all; [theta+90, zeros(pre_n,2)]; [theta-90, zeros(pre_n,2)]];
    
    % 为每个磁铁指定尺寸 [X, Y, Z] / dims per magnet
    dims_all = [dims_all; repmat([x_dimension, Y, z_dimension], 2*pre_n, 1)];
end

%% — 创建 MagTetris 并计算场 / assign cuboids & compute field
mt = MagTetris();
mt = mt.AssignCuboid(...
    loc_all, ang_all, ...
    repmat(1.43, size(loc_all,1),1), ...         % remanence (T)
    dims_all ...                                  % per-magnet dims
);

%[xg, zg] = deal(0:5:radius_sphere, 0:5:radius_sphere);
%[~,~,Bz]   = mt.Field2D(xg, zg, 0, 'x', 1);
%Bz(dist2grid(xg,zg) > radius_sphere) = NaN;
%Bz = Bz * 1000;  % 转为 mT
slice_accum = [];
y_steps = 0:5:100;
for s = 1:length(y_steps)
    yy = y_steps(s);
    r_circle = sqrt(radius_sphere^2 - yy^2);
    num_angles = round(2*pi * r_circle / 5 / 4);
    angles = linspace(0, pi/2, num_angles);
    xg = r_circle * cos(angles);
    zg = r_circle * sin(angles);
    [~, ~, Bz_grid] = mt.Field2D(xg, zg, yy, 'x', 1);
    Bz_slice=diag(Bz_grid);
    slice_accum = [slice_accum; Bz_slice(:) * 1000];
end
Bz=slice_accum;
%% — 输出 δ/mean、mean 和重量 / report δ/mean, mean & weight
meanBz  = nanmean(Bz(:));
deltaBz = nanmax(Bz(:)) - nanmin(Bz(:));
fprintf('场 δ/mean = %.4f, mean = %.4f mT\n', deltaBz/meanBz*1000000, meanBz);

weight = mt.Weight();
fprintf('总重量 = %.1f kg\n', weight);

%% — 绘制磁化方向 / draw magnetization
FOV = [-300,300];
DrawMagnetization(...
    loc_all, ang_all, dims_all, ...
    FOV, FOV, FOV, ...
    'surface', Bz ...
);

toc;

%% — 辅助函数 / Helpers
function D = dist2grid(xg,zg)
    [X,Z] = meshgrid(xg,zg);
    D = sqrt(X.^2 + Z.^2);
end

function n = num_magnet(radius)
    side    = 12;
    n_exact = pi/atan(side/(2*radius));
    n       = floor(n_exact) - floor(15*radius/135);
end
