clc; clear; tic;
d_c = 12 * sqrt(2);
R = d_c*15;
y_cut = 150;
center = [0, 0];
theta_full = linspace(0, pi, 1000);
circle_x = R * cos(theta_full);
circle_y = R * sin(theta_full);
x_r = sqrt(R^2 - y_cut^2);

% 画半圆和y_cut线
figure; hold on; axis equal;
plot(circle_x, circle_y, 'k-', 'LineWidth', 1.5);
plot([-x_r x_r], [y_cut y_cut], 'r--', 'LineWidth', 1.5);

% 计算填充区域总面积
theta_cap = 2 * acos(y_cut / R);  % 单位：弧度
A_total = (theta_cap / (2*pi)) * pi * R^2 - sqrt(R^2 - y_cut^2) * y_cut;

% 六角密堆积生成
dx = d_c;
dy = sqrt(3) * d_c/2;
[xg, yg] = meshgrid(-d_c*15:dx:d_c*15, 0:dy:R);
xg(2:2:end, :) = xg(2:2:end, :) + d_c/2;

dist = sqrt((xg - center(1)).^2 + (yg - center(2)).^2);
in_halfcircle = yg >= y_cut & dist <= R;
x_fill = xg(in_halfcircle);
y_fill = yg(in_halfcircle);

% 找分界线：从R向下减直到面积达到 2/3 和 1/3
r_upper = R;
r1 = NaN; r2 = NaN;

for r = R:-1:5
    theta_r = 2 * acos(y_cut / r);
    if y_cut > r
        continue; % 防止 sqrt 为复数
    end
    A = (theta_r / (2*pi)) * pi * r^2 - sqrt(r^2 - y_cut^2) * y_cut;
    if isnan(r1) && A <= (2/3) * A_total
        r1 = r;
    end
    if isnan(r2) && A <= (1/3) * A_total
        r2 = r;
        break;  % 找到r2即可结束
    end
end

% 输出找到的分界圆半径
fprintf('r1 (2/3 area) = %.2f\n', r1);
fprintf('r2 (1/3 area) = %.2f\n', r2);

% 分类区域
dist_fill = sqrt(x_fill.^2 + y_fill.^2);
idx1 = dist_fill > r1;
idx2 = dist_fill <= r1 & dist_fill > r2;
idx3 = dist_fill <= r2;

region1 = [x_fill(idx1), y_fill(idx1)];
region2 = [x_fill(idx2), y_fill(idx2)];
region3 = [x_fill(idx3), y_fill(idx3)];

% 画小圆
theta_circ = linspace(0, 2*pi, 100);
for i = 1:length(x_fill)
    xc = x_fill(i) + d_c/2 * cos(theta_circ);
    yc = y_fill(i) + d_c/2 * sin(theta_circ);
    plot(xc, yc, 'b', 'LineWidth', 0.3);
end

% 可视化区域
scatter(region1(:,1), region1(:,2), 10, 'r', 'filled');
scatter(region2(:,1), region2(:,2), 10, 'g', 'filled');
scatter(region3(:,1), region3(:,2), 10, 'm', 'filled');

title('disk packing');
legend('semi', 'y = 150', 'Region 1 ', 'Region 2 ', 'Region 3 ');


%Parameter setup
%radius_sphere = 100;       % sphere radius (mm)

%bian=12;
%x_dimension = 12;          % magnet size in X (mm)
%z_dimensions = bian;
%y_dimension = bian;
%base_z_location = x_fill;
%Define ranges
%radii_range = y_fill-y_dimension/2;
%degree_range = -178:2:180;

%Precompute all combinations
%[R_idx, D_idx, Z_idx] = ndgrid(1:numel(radii_range), 1:numel(degree_range), 1:numel(base_z_location));
%combo_idx = [R_idx(:), D_idx(:), Z_idx(:)];
%total_combos = size(combo_idx, 1);

% Initialize results
%allBz = cell(numel(radii_range), numel(degree_range), numel(base_z_location));  
%temp_allBz = cell(total_combos, 1);

parfor idx = 1:total_combos
    d_idx = combo_idx(idx,2);
    z_idx = combo_idx(idx,3);
    r_idx=combo_idx(idx,1)
    R = radii_range(r_idx);
    degree = degree_range(d_idx);
    z_dimension = z_dimensions;

    current_base_z = base_z_location(z_idx) + z_dimension/2*sqrt(2);
    pre_n = num_magnet(R,x_dimension);
    theta = linspace(0,360,pre_n+1)'; theta(end) = [];
    z_low = -current_base_z;
    z_high = current_base_z;
    in = [(R+y_dimension/2)*cosd(theta), (R+y_dimension/2)*sind(theta), repmat(z_low, pre_n,1)];
    out = [(R+y_dimension/2)*cosd(theta), (R+y_dimension/2)*sind(theta), repmat(z_high,pre_n,1)];
    loc_io = [in; out];
    ang_io = [[theta+90,zeros(pre_n,1),repmat(90-degree, pre_n,1)];
              [theta+90,zeros(pre_n,1),repmat(90+degree, pre_n,1)]];
    dims = repmat([x_dimension, z_dimension, y_dimension], size(loc_io,1),1); 
    
    mt = MagTetris();
    mt = mt.AssignCuboid(loc_io, ang_io, repmat(1.43, size(loc_io,1),1), dims);

    slice_accum = []; 
    z_steps = 0:2:100;
    for s = 1:length(z_steps)
        zz = z_steps(s);
        r_circle = sqrt(radius_sphere^2 - zz^2);
        if r_circle == 0
            xg = 0; yg = 0;
            [~, ~, Bz_grid] = mt.Field2D(xg, yg, zz, 'z', 1);
            Bz_slice = diag(Bz_grid);              
        else
            num_angles = round(2*pi * r_circle / 5 / 4);
            angles = linspace(0, pi/2, num_angles);
            xg = r_circle * cos(angles);            
            yg = r_circle * sin(angles);            
            [~, ~, Bz_grid] = mt.Field2D(xg, yg, zz, 'z', 1);
            Bz_slice = diag(Bz_grid);               
        end
        %if idx==1
        %    FOV = [-300, 300];
        %    DrawMagnetization(loc_io, ang_io, dims,FOV, FOV, FOV,'surface', Bz_grid);
        %end
        slice_accum = [slice_accum; Bz_slice(:) * 1000];
    end

    temp_allBz{idx} = slice_accum;
end

% Restore results to 3D cell array
for idx = 1:total_combos
    r_idx = combo_idx(idx,1);
    d_idx = combo_idx(idx,2);
    z_idx = combo_idx(idx,3);
    allBz{r_idx, d_idx, z_idx} = temp_allBz{idx};
end

save('allBz_extended.mat', 'allBz');

%% Timing

elapsedTime = toc;
fprintf('Total elapsed time: %.2f seconds\n', elapsedTime);

%% Helper functions
function n = num_magnet(radius,side)
    n_exact = pi / atan(side/(2*radius));
    n = floor(n_exact) - floor(10*radius/135);
end
