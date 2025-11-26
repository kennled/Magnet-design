%Parameter setup
radius_sphere = 100;       % sphere radius (mm)

bian=12;
x_dimension = bian;          % magnet size in X (mm)
z_dimensions = bian;
y_dimension = bian;
base_z_location = 0;
%Define ranges
radii_range = 175;
degree_range = 0;

%Precompute all combinations
[R_idx, D_idx, Z_idx] = ndgrid(1:numel(radii_range), 1:numel(degree_range), 1:numel(base_z_location));
combo_idx = [R_idx(:), D_idx(:), Z_idx(:)];
total_combos = size(combo_idx, 1);

% Initialize results
allBz = cell(numel(radii_range), numel(degree_range), numel(base_z_location));  
temp_allBz = cell(total_combos, 1);

for idx = 1:total_combos
    d_idx = combo_idx(idx,2);
    z_idx = combo_idx(idx,3);
    r_idx=combo_idx(idx,1);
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
    ang_io = [[theta+90,zeros(pre_n,1),repmat(degree, pre_n,1)];
              [theta+90,zeros(pre_n,1),repmat(180-degree, pre_n,1)]];
    dims = repmat([x_dimension, y_dimension, z_dimension], size(loc_io,1),1); 
    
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
        if idx==1
            FOV = [-300, 300];
            DrawMagnetization(loc_io, ang_io, dims,FOV, FOV, FOV,'surface', Bz_grid);
        end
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