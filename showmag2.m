%% — Parameter setup
radius_sphere   = 100;
base_z_location = 130;
y_dimension     = 12;
x_dimension     = 12;
magnetSize      = 12;
spacing         = 0;
dis_lay         = 0;

ring_number = size(best_params, 1);
z_dimension     = 90/ring_number;
loc_all   = [];
angle_all = [];
dims_all  = [];

%% — 主循环：按 best_params 生成每个 ring 的 loc/angle/dims
for ring = 1:ring_number
    %% 提取本环的最佳参数 / Extract best params
    R         = best_params(ring, 1);  % 半径 R
    gap       = best_params(ring, 2);  % 间隙 gap
    numLayers = best_params(ring, 3);  % 层数

    
    %% —— 复制你原来的“中间过程”，只是把 R,gap,numLayers 用上 —— %%
    % 1) 根据 R 构造初始的 cumulative_loc, angle, dims
    cumulative_loc = [];
    z_positions = [ (base_z_location + 0.5*z_dimension) + (ring-1)*z_dimension, ...
                   (-base_z_location - 0.5*z_dimension - (ring-1)*z_dimension) ];
    for z_val = z_positions
        posList = []; rowPositions = {};
        y_row = R;
        while y_row >= 0
            allowedHalf = sqrt(R^2 - y_row^2);
            n_magnets = 2 * floor(allowedHalf / magnetSize) + 1;
            if n_magnets < 1, n_magnets = 1; end
            x_vals = -((n_magnets-1)/2)*magnetSize : magnetSize : ((n_magnets-1)/2)*magnetSize;
            for j = 1:length(x_vals)
                posList = [posList; x_vals(j), y_row, z_val];
            end
            rowPositions{end+1} = [x_vals', repmat(y_row, length(x_vals),1), repmat(z_val, length(x_vals),1)];
            y_row = y_row - magnetSize;
        end
        % 对称镜像
        posList_neg = [];
        for idx = 1:length(rowPositions)
            cur = rowPositions{idx};
            if cur(1,2) > 0
                mir = cur; mir(:,2) = -mir(:,2);
                posList_neg = [posList_neg; mir];
            end
        end
        cumulative_loc = [cumulative_loc; posList; posList_neg];
    end
    angle  = repmat([0,0,90], size(cumulative_loc,1),1);
    magnet_dims = repmat([12, z_dimension, 12], size(cumulative_loc,1),1);
    
    % 2) 根据 gap 和 numLayers 构造内外圈
    z_inward  = -base_z_location - (z_dimension + spacing)*ring + 0.5*z_dimension;
    z_outward =  base_z_location + (z_dimension + spacing)*ring - 0.5*z_dimension;
    radius_IO = R + gap;
    
    pre_num = num_magnet(radius_IO);
    cumulative_loc_in  = [];
    cumulative_ang_in  = [];
    cumulative_loc_out = [];
    cumulative_ang_out = [];
    for k = 1:numLayers
        curr_r = radius_IO + (dis_lay + y_dimension)*(k-1) + y_dimension/2;
        if num_magnet(curr_r) >= pre_num * 2
            num_m = pre_num * 2;
            pre_num = num_m;
        else
            num_m = pre_num;
        end
        theta = linspace(0,360,num_m+1)'; theta(end) = [];
        loc_in  = [curr_r*cosd(theta), curr_r*sind(theta), repmat(z_inward, num_m,1)];
        loc_out = [curr_r*cosd(theta), curr_r*sind(theta), repmat(z_outward, num_m,1)];
        ang_in  = [theta+90, zeros(num_m,2)];
        ang_out = [theta-90, zeros(num_m,2)];
        cumulative_loc_in  = [cumulative_loc_in; loc_in];
        cumulative_ang_in  = [cumulative_ang_in; ang_in];
        cumulative_loc_out = [cumulative_loc_out; loc_out];
        cumulative_ang_out = [cumulative_ang_out; ang_out];
    end
    
    % 3) 合并本 ring 的所有参数
    combined_loc   = [cumulative_loc; cumulative_loc_in; cumulative_loc_out];
    combined_angle = [angle; cumulative_ang_in; cumulative_ang_out];
    combined_dims  = [magnet_dims; repmat([x_dimension,y_dimension,z_dimension], size(cumulative_loc_in,1)+size(cumulative_loc_out,1),1)];
    
    % 4) 累计到全局数组
    loc_all   = [loc_all;   combined_loc];
    angle_all = [angle_all; combined_angle];
    dims_all  = [dims_all;  combined_dims];
end
n_last   = size(combined_loc,1);
loc_orig = loc_all(1:end-n_last,   :);
ang_orig = angle_all(1:end-n_last, :);
dim_orig = dims_all(1:end-n_last,  :);

%% — 将 loc_all, angle_all, dims_all 传入 MagTetris
mt = MagTetris();
mt = mt.AssignCuboid(loc_all, angle_all, repmat(1.43, size(loc_all,1),1), dims_all);
% Compute the magnetic field on a 2D grid.
x_grid = 0:5:radius_sphere;
z_grid = 0:5:radius_sphere;
[X, Z] = meshgrid(x_grid, z_grid);
distances = sqrt(X.^2 + Z.^2);
[~, ~, Bz_z] = mt.Field2D(x_grid, z_grid, 0, 'x', 1);
Bz_z = Bz_z * 1000;  % Scaling factor
Bz_z(distances > radius_sphere) = NaN;  % Set outside sphere to NaN

%% Plot Using DrawMagnetization
weight = mt.Weight();
fprintf('Weight: %.1f kg\n', weight);

validBz = Bz_z(~isnan(Bz_z));

% Calculate delta (difference between maximum and minimum valid values)
delta = max(validBz) - min(validBz);

% Calculate the mean of the valid values
meanVal = mean(validBz);

% Evaluate delta/mean ratio
ratio = delta / meanVal;

% Display the result
fprintf('Delta/Mean ratio: %f\n', ratio);

figure;
plot(validBz, '-o');
xlabel('Index');
ylabel('Valid Bz');
title('Plot of Valid Bz Values');
FOV_1 = [-300, 300];  % Field of view along x-axis
FOV_2 = [-300, 300];  % Field of view along y-axis
FOV_3 = [-300, 300];  % Field of view along z-axis
DrawMagnetization(loc_all, angle_all, dims_all, FOV_1, FOV_2, FOV_3, 'surface', Bz_z);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 辅助函数 / Helper function
function n = num_magnet(radius)
    side = 12;
    n_exact = pi / atan(side/(2*radius));
    n = floor(n_exact) - floor(15*radius/135);
end 