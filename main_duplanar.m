clc; clear; tic;

%% Parameter setup
radius_sphere   = 100;           % sphere radius (mm)
x_dimension     = 12;            %  magnet size in X (mm)
z_dimension     = 20;            
base_z_location = 130+z_dimension/2;           
%% define R range
radii_range = 0:12:200;         
%define degree range
degree_range=-5:1:0;

% Precompute all combinations
[R_idx, D_idx] = ndgrid(1:numel(radii_range), 1:numel(degree_range));
combo_idx = [R_idx(:), D_idx(:)];
total_combos = size(combo_idx, 1);

% Initialize results
allBz = cell(numel(radii_range), numel(degree_range));  
% 初始化中间结果
temp_allBz = cell(total_combos, 1);  % 一维 cell，用 total_combos 索引

parfor idx = 1:total_combos
    r_idx = combo_idx(idx,1);
    d_idx = combo_idx(idx,2);
    
    R = radii_range(r_idx);
    degree = degree_range(d_idx);
    y_dimension = 12;

    if R == 0
        pre_n=1;
        theta = linspace(0,360,pre_n+1)'; theta(end) = [];
        z_low  = -base_z_location;
        z_high =  base_z_location;
        in  = [0, 0, repmat(z_low, pre_n,1)];
        out = [0, 0, repmat(z_high,pre_n,1)];
        loc_io = [in; out];
        ang_io = [[theta+90,zeros(pre_n,1),repmat(90, pre_n,1)];
                  [theta+90, zeros(pre_n,1),repmat(90, pre_n,1)]];
        dims = repmat([y_dimension, z_dimension, x_dimension], size(loc_io,1),1);
    else
        pre_n = num_magnet(R);
        theta = linspace(0,360,pre_n+1)'; theta(end) = [];
        z_low  = -base_z_location;
        z_high =  base_z_location;
        in  = [(R+y_dimension/2)*cosd(theta), (R+y_dimension/2)*sind(theta), repmat(z_low, pre_n,1)];
        out = [(R+y_dimension/2)*cosd(theta), (R+y_dimension/2)*sind(theta), repmat(z_high,pre_n,1)];
        loc_io = [in; out];
        ang_io = [[theta+90,zeros(pre_n,1),repmat(90-degree, pre_n,1)];
                  [theta+90, zeros(pre_n,1),repmat(90+degree, pre_n,1)]];
        dims = repmat([y_dimension, z_dimension, x_dimension], size(loc_io,1),1); 
    end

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
        %if idx==50
        %    FOV = [-300, 300];
        %    DrawMagnetization(loc_io, ang_io, dims,FOV, FOV, FOV,'surface', Bz_grid);
        %end
    end

    % 存储到临时结果
    temp_allBz{idx} = slice_accum;
end

% 最后恢复为二维 cell
for idx = 1:total_combos
    r_idx = combo_idx(idx,1);
    d_idx = combo_idx(idx,2);
    allBz{r_idx, d_idx} = temp_allBz{idx};
end

save('allBz.mat', 'allBz');

toc;

%% Helpers
function D = dist2grid(xg,zg)
    [X,Z] = meshgrid(xg,zg);
    D = sqrt(X.^2 + Z.^2);
end

function n = num_magnet(radius)
    side    = 12;
    n_exact = pi / atan(side/(2*radius));
    n       = floor(n_exact) - floor(15*radius/135);
end

