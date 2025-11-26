tic;
% Fixed parameters for each ring: [radius, number of layers]
ring_params = [
    215, 20;   % Ring 1: radius = 215, 20 layers
    255, 20;   % Ring 2: radius = 255, 20 layers
    155, 20;   % Ring 3: radius = 155, 20 layers
    40,  20    % Ring 4: radius = 40,  20 layers
];

radius_sphere = 100;
base_z_location = 130;
num_rings = size(ring_params, 1);

z_dimension = 30;
y_dimension = 12;
x_dimension = 12;
spacing = 0;
dis_lay = 0;

% Preallocate global arrays for all rings
all_locs   = [];
all_angles = [];
all_dims   = [];

for ring = 1:num_rings
    % Extract fixed parameters for the current ring
    radius = ring_params(ring, 1);
    numLayers = ring_params(ring, 2);
    
    % Calculate z positions for inward and outward magnets for current ring
    z_inward  = -base_z_location - (z_dimension + spacing) * ring + (0.5 * z_dimension);
    z_outward =  base_z_location + (z_dimension + spacing) * ring - (0.5 * z_dimension);
    
    % Initialize arrays for both inward and outward magnets for this ring
    cumulative_loc_inward    = [];
    cumulative_loc_outward   = [];
    cumulative_angle_inward  = [];
    cumulative_angle_outward = [];
    
    pre_num = num_magnet(radius);
    
    for k = 1:numLayers
        % Adjust radius per layer
        current_radius = radius + (dis_lay + y_dimension) * (k - 1) + y_dimension/2;
        if num_magnet(current_radius) >= pre_num * 2
            num_magnets_current = pre_num * 2;
            pre_num = num_magnets_current;
        else
            num_magnets_current = pre_num;
        end
        
        % Calculate theta values for current layer
        theta = linspace(0, 360, num_magnets_current + 1);
        theta(end) = []; % Remove duplicate endpoint
        
        % Compute positions for inward and outward magnets
        loc_inward_k  = [ current_radius * cosd(theta)', current_radius * sind(theta)', repmat(z_inward,  num_magnets_current, 1) ];
        loc_outward_k = [ current_radius * cosd(theta)', current_radius * sind(theta)', repmat(z_outward, num_magnets_current, 1) ];
        
        % Compute corresponding magnet angles
        angle_inward_k  = theta' + 90;
        angle_outward_k = theta' - 90;
        
        % Accumulate this layer's data
        cumulative_loc_inward    = [cumulative_loc_inward; loc_inward_k];
        cumulative_loc_outward   = [cumulative_loc_outward; loc_outward_k];
        cumulative_angle_inward  = [cumulative_angle_inward; angle_inward_k];
        cumulative_angle_outward = [cumulative_angle_outward; angle_outward_k];
    end
    
    % Combine both inward and outward for current ring
    loc_pair   = [cumulative_loc_inward; cumulative_loc_outward];
    angle_pair = [ [cumulative_angle_inward; cumulative_angle_outward], zeros(size(loc_pair,1), 2) ];
    magnet_dims = repmat([x_dimension, y_dimension, z_dimension], size(loc_pair, 1), 1);
    
    % Accumulate data from the current ring
    all_locs   = [all_locs; loc_pair];
    all_angles = [all_angles; angle_pair];
    all_dims   = [all_dims; magnet_dims];
end

% Create one MagTetris instance and assign cuboids for all magnets
mt = MagTetris();
mt = mt.AssignCuboid(all_locs, all_angles, repmat(1.43, size(all_locs, 1), 1), all_dims);

% Compute magnetic field on a 2D grid for all rings
x = 0:5:radius_sphere;
z = 0:5:radius_sphere;
[X, Z] = meshgrid(x, z);
distances = sqrt(X.^2 + Z.^2);
[~, ~, Bz_z] = mt.Field2D(x, z, 0, 'x', 1);
Bz_z = Bz_z * 1000;             % Convert to desired units
Bz_z(distances > radius_sphere) = NaN;  % Mask out data outside the sphere

weight = mt.Weight();
fprintf('Weight: %.1f kg\n', weight);

FOV_1 = [-300, 300];  % FOV along the x-axis
FOV_2 = [-300, 300];  % FOV along the y-axis
FOV_3 = [-300, 300];  % FOV along the z-axis
DrawMagnetization(all_locs, all_angles, all_dims, FOV_1, FOV_2, FOV_3, 'surface', Bz_z);

toc;

% Function definition (remains unchanged)
function n = num_magnet(radius)
    side_length = 12; 
    n_exact = pi / atan(side_length/(2*radius));
    n = floor(n_exact) - floor(15*radius/135);
end

validBz = Bz_z(~isnan(Bz_z));

% Calculate delta (difference between maximum and minimum valid values)
delta = max(validBz) - min(validBz);

% Calculate the mean of the valid values
meanVal = mean(validBz);

% Evaluate delta/mean ratio
ratio = delta / meanVal;

% Display the result
fprintf('Delta/Mean ratio: %f\n', ratio);
