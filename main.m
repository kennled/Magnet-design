tic;
% Define separate radii and y ranges for each ring (adjust as needed)
radii_ranges = {
    215:5:235,    % Ring 1 radii range
    245:5:265,    % Ring 2 radii range
    140:5:160,     % Ring 3 radii range
    40:5:60      % Ring 4 radii range
};

y_ranges = {
    15:20,         % Ring 1 number-of-layers range
    15:20,         % Ring 2 number-of-layers range
    15:20,         % Ring 3 number-of-layers range
    15:20          % Ring 4 number-of-layers range
};

radius_sphere = 100;
base_z_location = 130;
num_rings = 4;            
allBz = cell(num_rings, 1);  % Each ring gets its own cell array

z_dimension = 30;
y_dimension = 12;
x_dimension = 12;
spacing = 0;
dis_lay = 0;

for ring = 1:num_rings
    % Calculate z positions for inward and outward magnets for the current ring
    z_inward = -base_z_location - (z_dimension + spacing)*ring + (0.5*z_dimension);
    z_outward = base_z_location + (z_dimension + spacing)*ring - (0.5*z_dimension);
    
    current_radii = radii_ranges{ring};
    current_y_range = y_ranges{ring};  % Each value represents a tested number of layers
    nR = length(current_radii);
    nY = length(current_y_range);
    
    % Preallocate a 1D cell array for parallel results
    tempResult = cell(nR * nY, 1);
    
    % Use parfor to parallelize over all combinations of radii and y_layers.
    parfor idx = 1:(nR * nY)
        % Convert the linear index to subscript indices (i for radii, j_idx for y_layers)
        [i, j_idx] = ind2sub([nR, nY], idx);
        radius = current_radii(i);
        numLayers = current_y_range(j_idx);  % Number of layers for this configuration
        
        % Initialize cumulative arrays for both inward and outward magnets
        cumulative_loc_inward = [];
        cumulative_loc_outward = [];
        cumulative_angle_inward = [];
        cumulative_angle_outward = [];
        pre_num = num_magnet(radius);
        
        % Loop over the layers for current configuration
        for k = 1:numLayers
            current_radius = radius + (dis_lay + y_dimension) * (k - 1) + y_dimension/2;
            if num_magnet(current_radius) >= pre_num * 2
                num_magnets_current = pre_num * 2;
                pre_num = num_magnets_current;
            else
                num_magnets_current = pre_num;
            end
            
            % Calculate theta for current layer
            theta = linspace(0, 360, num_magnets_current + 1);
            theta(end) = [];
            
            % Determine positions for inward and outward magnets
            loc_inward_k = [ current_radius * cosd(theta)', current_radius * sind(theta)', repmat(z_inward, num_magnets_current, 1)];
            loc_outward_k = [ current_radius * cosd(theta)', current_radius * sind(theta)', repmat(z_outward, num_magnets_current, 1)];
            
            % Calculate angles for magnets
            angle_inward_k = theta' + 90;
            angle_outward_k = theta' - 90;
            
            % Accumulate positions and angles across layers
            cumulative_loc_inward = [cumulative_loc_inward; loc_inward_k];
            cumulative_loc_outward = [cumulative_loc_outward; loc_outward_k];
            cumulative_angle_inward = [cumulative_angle_inward; angle_inward_k];
            cumulative_angle_outward = [cumulative_angle_outward; angle_outward_k];
        end
        
        % Combine both sets of magnets
        loc_pair = [cumulative_loc_inward; cumulative_loc_outward];
        angle_pair = [[cumulative_angle_inward; cumulative_angle_outward], zeros(size(loc_pair,1), 2)];
        magnet_dims = repmat([x_dimension, y_dimension, z_dimension], size(loc_pair,1), 1);
        
        % Create a new MagTetris instance and assign cuboids
        mt = MagTetris();
        mt = mt.AssignCuboid(loc_pair, angle_pair, repmat(1.43, size(loc_pair,1), 1), magnet_dims);
        
        % Compute magnetic field on a 2D grid
        x = 0:5:radius_sphere;
        z = 0:5:radius_sphere;
        [X, Z] = meshgrid(x, z);
        distances = sqrt(X.^2 + Z.^2);
        [~, ~, Bz_z] = mt.Field2D(x, z, 0, 'x', 1);
        Bz_z = Bz_z * 1000;
        Bz_z(distances > radius_sphere) = NaN;
        
        % Save the computed field in the temporary cell array at the linear index.
        tempResult{idx} = Bz_z;
    end
    
    % Reshape the 1D cell array back to a 2D cell array with dimensions [nR x nY]
    tempBz = reshape(tempResult, nR, nY);
    allBz{ring} = tempBz;
end

save('allBz.mat', 'allBz');
toc;

% Function definition (can be placed at the end of your script)
function n = num_magnet(radius)
    side_length = 12; 
    n_exact = pi / atan(side_length/(2*radius));
    n = floor(n_exact) - floor(15*radius/135);
end
