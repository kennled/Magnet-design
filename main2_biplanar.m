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
valid_pos = x_fill > 0;   % 加入筛选条件
x_fill = x_fill(valid_pos);
y_fill = y_fill(valid_pos);
% ================================
% 分组（打乱顺序 + 每4个为一组）
% ================================
num_points = numel(x_fill);
assert(mod(num_points, 4) == 0, '点数不是4的倍数，无法分组');

rng(1);  
rand_indices = randperm(num_points);
group_size = 4;
num_groups = num_points / group_size;

region_indices = cell(num_groups, 1);
colors = [linspace(1, 0, num_groups)', linspace(1, 0, num_groups)', linspace(0, 1, num_groups)'];

plot(circle_x, circle_y, 'k-', 'LineWidth', 1.5);
plot([-x_r x_r], [y_cut y_cut], 'r--', 'LineWidth', 1.5);
title('Disk Packing with Random Groups');
theta_circ = linspace(0, 2*pi, 100);

for i = 1:num_groups
    group_idx = rand_indices((i-1)*group_size + (1:group_size));
    region_indices{i} = group_idx;
    
    for j = 1:group_size
        idx = group_idx(j);
        xc = x_fill(idx) + d_c/2 * cos(theta_circ);
        yc = y_fill(idx) + d_c/2 * sin(theta_circ);
        fill(xc, yc, colors(i,:), 'EdgeColor', 'k', 'LineWidth', 0.3); 
    end
end

legend('Semi-circle', 'y = 150');



%% Parameter setup
radius_sphere = 100;      
bian = 12;
x_dimension = 12;          
z_dimensions = bian;
y_dimension = bian;

%% Define angles
degree_range = -178:2:180;

%% Use given x, y coordinates directly
valid_idx = find(x_fill > 0); 
num_valid = numel(valid_idx);
combo_idx = combvec(1:num_valid, 1:numel(degree_range))'; 
total_combos = size(combo_idx, 1);

% Initialize results
allBz = cell(num_valid, numel(degree_range));  
temp_allBz = cell(total_combos, 1);

parfor idx = 1:total_combos
    loc_idx = combo_idx(idx,1);
    d_idx   = combo_idx(idx,2);

    % Convert to original index
    original_idx = valid_idx(loc_idx);

    % Extract actual coordinates
    X = x_fill(original_idx);
    Y = y_fill(original_idx);

    % Calculate R based on the actual coordinate
    R = sqrt(X^2 + Y^2) - y_dimension/2;

    degree = degree_range(d_idx);
    z_dimension = z_dimensions;

    current_base_z = X; % Or your defined logic based on position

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
        slice_accum = [slice_accum; Bz_slice(:) * 1000];
        %if idx==1
        %    FOV = [-300, 300];
        %    DrawMagnetization(loc_io, ang_io, dims,FOV, FOV, FOV,'surface', Bz_grid);
        %end
    end

    temp_allBz{idx} = slice_accum;
end

% Restore results to 2D cell array
for idx = 1:total_combos
    loc_idx = combo_idx(idx,1);
    d_idx = combo_idx(idx,2);
    allBz{loc_idx, d_idx} = temp_allBz{idx};
end

save('allBz_selected_locations.mat', 'allBz', 'x_fill', 'y_fill');

%% Timing

elapsedTime = toc;
fprintf('Total elapsed time: %.2f seconds\n', elapsedTime);

%% Helper functions
function n = num_magnet(radius,side)
    n_exact = pi / atan(side/(2*radius));
    n = floor(n_exact) - floor(10*radius/135);
end
