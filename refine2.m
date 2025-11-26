clc;
clear;
tic;

%% Initial settings
startR = [288, 288, 288,  288,   0, 0, 0,   0];
startG = [ 10,  10,  10,   10,  90, 90, 10,  10];
startY = [ 10,  10,  10,   10,   2,  2,  0,   0];
rad_step = 12; gap_step = 1; y_step = 1; nbr = 4;  % neighbors each side

num_rings       = 8;
radius_sphere   = 100;
base_z_location = 130;
z_dimension     = 120/num_rings;
y_dimension     = 12;
x_dimension     = 12;
spacing         = 0;
dis_lay         = 0;
magnetSize      = 12;
L               = 441;

% Combine starting parameters into one vector
x0 = [startR, startG, startY];

% Define bounds for [R1..R8, G1..G8, Y1..Y8]
lb = [zeros(1,num_rings), 10*ones(1,num_rings), zeros(1,num_rings)];
ub = [300*ones(1,num_rings),300*ones(1,num_rings),10*ones(1,num_rings)];

% Pattern Search options
opts = optimoptions('patternsearch','UseParallel',true,'Display','iter');

% Run patternsearch
[bestX, bestFval] = patternsearch( ...
    @(x)objective_fun(x, num_rings, radius_sphere, base_z_location, ...
        z_dimension, y_dimension, x_dimension, spacing, dis_lay, ...
        magnetSize, L, nbr, rad_step, gap_step, y_step), ...
    x0, [], [], [], [], lb, ub, opts );

% Parse results
bestR = bestX(1:num_rings);
bestG = bestX(num_rings+1:2*num_rings);
bestY = bestX(2*num_rings+1:3*num_rings);

for k = 1:num_rings
    fprintf('Ring %d: Best radius = %d, gap = %d, y = %d\n', ...
        k, bestR(k), bestG(k), bestY(k));
end
fprintf('Homogeneity = %.4f\n', bestFval);
toc;


function fval = objective_fun(x, num_rings, radius_sphere, base_z_location, ...
                              z_dimension, y_dimension, x_dimension, ...
                              spacing, dis_lay, magnetSize, L, nbr, ...
                              rad_step, gap_step, y_step)

    % 重塑为 [num_rings x 3]：每行 [R, gap, numLayers]
    best_params = reshape(x, [num_rings, 3]);

    % 全局累积变量
    loc_all   = [];
    angle_all = [];
    dims_all  = [];

    % 主循环：按 best_params 生成每个 ring 的 loc/angle/dims
    for ring = 1:num_rings
        % 抽出本环参数
        R         = best_params(ring,1);
        gap       = best_params(ring,2);
        numLayers = best_params(ring,3);

        % 1) 根据 R 构造初始 cumulative_loc, angle, dims
        cumulative_loc = [];
        z_dim = z_dimension;
        z_positions = [ (base_z_location + 0.5*z_dim) + (ring-1)*z_dim, ...
                       -(base_z_location + 0.5*z_dim) - (ring-1)*z_dim ];
        for z_val = z_positions
            posList      = [];
            rowPositions = {};
            y_row = R;
            while y_row >= 0
                allowedHalf = sqrt(R^2 - y_row^2);
                n_magnets = 2*floor(allowedHalf/magnetSize) + 1;
                if n_magnets < 1, n_magnets = 1; end
                x_vals = -((n_magnets-1)/2)*magnetSize : magnetSize : ((n_magnets-1)/2)*magnetSize;
                for j = 1:length(x_vals)
                    posList(end+1,:) = [x_vals(j), y_row, z_val]; %#ok<AGROW>
                end
                rowPositions{end+1} = [x_vals', repmat(y_row,length(x_vals),1), repmat(z_val,length(x_vals),1)];
                y_row = y_row - magnetSize;
            end
            % 对称镜像
            posList_neg = [];
            for idx = 1:length(rowPositions)
                cur = rowPositions{idx};
                if cur(1,2) > 0
                    mir = cur; mir(:,2) = -mir(:,2);
                    posList_neg = [posList_neg; mir]; %#ok<AGROW>
                end
            end
            cumulative_loc = [cumulative_loc; posList; posList_neg]; %#ok<AGROW>
        end
        angle  = repmat([0,0,90], size(cumulative_loc,1),1);
        magnet_dims = repmat([12, z_dim, 12], size(cumulative_loc,1),1);

        % 2) 根据 gap 和 numLayers 构造内外圈
        z_inward  = -base_z_location - (z_dim + spacing)*ring + 0.5*z_dim;
        z_outward =  base_z_location + (z_dim + spacing)*ring - 0.5*z_dim;
        radius_IO = R + gap;
        pre_num = num_magnet(radius_IO);
        cumulative_loc_in  = [];
        cumulative_ang_in  = [];
        cumulative_loc_out = [];
        cumulative_ang_out = [];
        for k2 = 1:numLayers
            curr_r = radius_IO + (dis_lay + y_dimension)*(k2-1) + y_dimension/2;
            if num_magnet(curr_r) >= pre_num*2
                num_m = pre_num*2; pre_num = num_m;
            else
                num_m = pre_num;
            end
            theta = linspace(0,360,num_m+1)'; theta(end) = [];
            loc_in  = [curr_r*cosd(theta), curr_r*sind(theta), repmat(z_inward, num_m,1)];
            loc_out = [curr_r*cosd(theta), curr_r*sind(theta), repmat(z_outward, num_m,1)];
            ang_in  = [theta+90, zeros(num_m,2)];
            ang_out = [theta-90, zeros(num_m,2)];
            cumulative_loc_in  = [cumulative_loc_in;  loc_in];  %#ok<AGROW>
            cumulative_ang_in  = [cumulative_ang_in;  ang_in];  %#ok<AGROW>
            cumulative_loc_out = [cumulative_loc_out; loc_out]; %#ok<AGROW>
            cumulative_ang_out = [cumulative_ang_out; ang_out]; %#ok<AGROW>
        end

        % 3) 合并本 ring 的所有参数
        combined_loc   = [cumulative_loc; cumulative_loc_in; cumulative_loc_out];
        combined_angle = [angle; cumulative_ang_in; cumulative_ang_out];
        combined_dims  = [magnet_dims; repmat([x_dimension,y_dimension,z_dimension], ...
                           size(cumulative_loc_in,1)+size(cumulative_loc_out,1),1)];

        % 4) 累计到全局数组
        loc_all   = [loc_all;   combined_loc];   %#ok<AGROW>
        angle_all = [angle_all; combined_angle]; %#ok<AGROW>
        dims_all  = [dims_all;  combined_dims];  %#ok<AGROW>
    end

    % 调用 MagTetris 计算场
    mt = MagTetris();
    mt = mt.AssignCuboid(loc_all, angle_all, repmat(1.43,size(loc_all,1),1), dims_all);
    xg = 0:5:radius_sphere;
    zg = 0:5:radius_sphere;
    [~,~,Bz_z] = mt.Field2D(xg, zg, 0, 'x', 1);
    Bz_z = Bz_z * 1000;
    [X,Z] = meshgrid(xg,zg);
    D = sqrt(X.^2 + Z.^2);
    Bz_z(D>radius_sphere) = NaN;

    % 计算 delta/mean
    validBz = Bz_z(~isnan(Bz_z));
    delta   = max(validBz) - min(validBz);
    meanVal = mean(validBz);

    fval = delta / meanVal;  % 返回目标值
end
%% Helper functions (unchanged)
function n = num_magnet(radius)
    side_length = 12;
    n_exact = pi / atan(side_length/(2*radius));
    n = floor(n_exact) - floor(15*radius/135);
end