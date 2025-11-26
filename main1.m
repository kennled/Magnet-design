tic;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% USER INPUT: Define the number of rings and their configuration
% --- First-Kind Rings (evaluation method using combinations of radii & layers)
first_kind_count = 4;  
% Define radii range and number-of-layers for first-kind rings (cell arrays)
radii_ranges_first = { 
    10:5:300;
    10:5:300;
    10:5:300;
    10:5:300
};    % For first-kind rings
y_ranges_first     = { 
    1:10;
    1:10;
    1:10;
    1:10    
};         % Number of layers options for first-kind rings

% --- Second-Kind Rings (stacking method, built by approximating circles)
second_kind_count = 4;
% Define radii range for second-kind rings; modify as desired.
radii_ranges_second = { 
    108:12:300;
    108:12:300;
    108:12:300;
    108:12:300;
};  
% For second-kind rings, the "y_ranges" value will be used as z_dimension_ring2.
y_ranges_second = { 
    15;
    15;
    15;
    15
    
};  % z_dimension_ring2 for each second-kind ring

% --- Common Parameters:
radius_sphere    = 100;
base_z_location  = 190;
z_dimension      = 15;   % Used in first-kind rings (cuboid z dimension)
y_dimension      = 12;   % also equals magnetSize
x_dimension      = 12;
spacing          = 0;
dis_lay          = 0;
magnetSize=12;

% For second-kind rings, also define:
z_position_ring2 = 130;  % Nominal position for second-kind rings

% Preallocate a cell array to store computed fields from all rings.
allBz = cell(first_kind_count + second_kind_count, 1);


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Process First-Kind Rings using the evaluation method with parfor
for ring = 1:first_kind_count
    % Calculate z positions for inward and outward magnets for this ring.
    z_inward = -base_z_location - (z_dimension + spacing)*ring + (0.5*z_dimension);
    z_outward = base_z_location + (z_dimension + spacing)*ring - (0.5*z_dimension);
    
    current_radii = radii_ranges_first{ring};
    current_y_range = y_ranges_first{ring};  % Each value is a tested number of layers
    nR = length(current_radii);
    nY = length(current_y_range);
    
    % Preallocate a temporary cell array for parallel results.
    tempResult = cell(nR * nY, 1);
    
    % Use parfor to parallelize over all combinations of radii and layer-count.
    parfor idx = 1:(nR*nY)
        % Convert the linear index to subscript indices:
        [i_idx, j_idx] = ind2sub([nR, nY], idx);
        radius = current_radii(i_idx);
        numLayers = current_y_range(j_idx);  % Number of layers for this configuration
        
        % Initialize cumulative arrays for inward and outward magnets.
        cumulative_loc_inward = [];
        cumulative_loc_outward = [];
        cumulative_angle_inward = [];
        cumulative_angle_outward = [];
        pre_num = num_magnet(radius);
        
        % Loop over layers for this configuration.
        for k = 1:numLayers
            current_radius = radius + (dis_lay + y_dimension)*(k - 1) + y_dimension/2;
            if num_magnet(current_radius) >= pre_num * 2
                num_magnets_current = pre_num * 2;
                pre_num = num_magnets_current;
            else
                num_magnets_current = pre_num;
            end
            % Calculate theta values (in degrees).
            theta = linspace(0, 360, num_magnets_current+1);
            theta(end) = [];  % Remove duplicate 360° value.
            
            % Determine positions for inward and outward magnets.
            loc_inward_k  = [ current_radius * cosd(theta)', current_radius * sind(theta)', repmat(z_inward, num_magnets_current, 1)];
            loc_outward_k = [ current_radius * cosd(theta)', current_radius * sind(theta)', repmat(z_outward, num_magnets_current, 1)];
            % Set magnet angles: inward magnets are (theta+90) and outward (theta-90).
            angle_inward_k  = theta' + 90;
            angle_outward_k = theta' - 90;
            
            % Accumulate positions and angles.
            cumulative_loc_inward = [cumulative_loc_inward; loc_inward_k];
            cumulative_loc_outward = [cumulative_loc_outward; loc_outward_k];
            cumulative_angle_inward = [cumulative_angle_inward; angle_inward_k];
            cumulative_angle_outward = [cumulative_angle_outward; angle_outward_k];
        end
        
        % Combine the inward and outward magnet configurations.
        loc_pair = [cumulative_loc_inward; cumulative_loc_outward];
        angle_pair = [[cumulative_angle_inward; cumulative_angle_outward], zeros(size(loc_pair,1), 2)];
        magnet_dims = repmat([x_dimension, y_dimension, z_dimension], size(loc_pair,1), 1);
        
        % Create a new MagTetris instance and assign the cuboids.
        mt = MagTetris();
        mt = mt.AssignCuboid(loc_pair, angle_pair, repmat(1.43, size(loc_pair,1), 1), magnet_dims);
        
        % Compute the magnetic field on a 2D grid.
        x = 0:5:radius_sphere;
        z = 0:5:radius_sphere;
        [X, Z] = meshgrid(x, z);
        distances = sqrt(X.^2 + Z.^2);
        [~, ~, Bz_z] = mt.Field2D(x, z, 0, 'x', 1);
        Bz_z = Bz_z * 1000;
        Bz_z(distances > radius_sphere) = NaN;
        
        % Save the computed field.
        tempResult{idx} = Bz_z;
    end
    % Reshape the 1D cell array to a 2D array with dimensions [nR x nY]
    tempBz = reshape(tempResult, nR, nY);
    allBz{ring} = tempBz;
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Process Second-Kind Rings using the stacking method
for ring = 1:second_kind_count
    % Retrieve current second-kind radii and use y_ranges_second for z_dimension.
    current_radii = radii_ranges_second{ring};
    nR = length(current_radii);
    % For second-kind rings, z_dimension_ring2 is taken from y_ranges_second.
    z_dimension_ring2 = y_ranges_second{ring};  
    tempResult = cell(nR, 1);
    for i = 1:nR
        R = current_radii(i);  % The radius for current stacking circle
        cumulative_loc = [];
        
        % Construct an approximate circle on both z surfaces.
        for z_val = [ (z_position_ring2 + 0.5*z_dimension_ring2)+(ring-1)*z_dimension_ring2, (-z_position_ring2 - 0.5*z_dimension_ring2-(ring-1)*z_dimension_ring2) ]
            posList = [];
            y_row = R;  % Start at the top row (y = R)
            rowPositions = {};  % Store each row for symmetry
            
            while y_row >= 0
                % Calculate allowed horizontal half-width.
                allowedHalf = sqrt(R^2 - y_row^2);
                % Compute number of magnets (ensure an odd number).
                n_magnets = 2 * floor(allowedHalf / magnetSize) + 1;
                if n_magnets < 1
                    n_magnets = 1;
                end
                % Distribute x coordinates symmetrically.
                x_vals = -((n_magnets-1)/2)*magnetSize : magnetSize : ((n_magnets-1)/2)*magnetSize;
                % Record positions for this row.
                for j = 1:length(x_vals)
                    posList = [posList; x_vals(j), y_row, z_val];
                end
                rowPositions{end+1} = [x_vals', repmat(y_row, length(x_vals), 1), repmat(z_val, length(x_vals), 1)];
                y_row = y_row - magnetSize;
            end
            
            % Mirror the rows for positive y (skip y == 0 to avoid duplicates).
            posList_neg = [];
            for idx = 1:length(rowPositions)
                currentRow = rowPositions{idx};
                if currentRow(1,2) > 0
                    mirroredRow = currentRow;
                    mirroredRow(:,2) = -mirroredRow(:,2);
                    posList_neg = [posList_neg; mirroredRow];
                end
            end
            posList = [posList; posList_neg];
            cumulative_loc = [cumulative_loc; posList];
        end
        
        % Set all magnet orientations to [0, 0, 90] (i.e. pointing in +z).
        angle = repmat([0, 0, 90], size(cumulative_loc,1), 1);
        % Use modified z dimension for second-kind rings.
        magnet_dims = repmat([12, z_dimension_ring2, 12], size(cumulative_loc,1), 1);
        
        mt = MagTetris();
        mt = mt.AssignCuboid(cumulative_loc, angle, repmat(1.43, size(cumulative_loc,1), 1), magnet_dims);
        
        % Compute the magnetic field on a 2D grid.
        x = 0:5:radius_sphere;
        z = 0:5:radius_sphere;
        [X, Z] = meshgrid(x,z);
        distances = sqrt(X.^2 + Z.^2);
        [~, ~, Bz_z] = mt.Field2D(x, z, 0, 'x', 1);
        Bz_z = Bz_z * 1000;
        Bz_z(distances > radius_sphere) = NaN;
        
        tempResult{i} = Bz_z;
    end
    % Save the results in allBz with an index offset.
    allBz{first_kind_count + ring} = tempResult;
end

save('allBz.mat', 'allBz');
toc;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Function definition: num_magnet
function n = num_magnet(radius)
    side_length = 12; 
    n_exact = pi / atan(side_length/(2*radius));
    n = floor(n_exact) - floor(15*radius/135);
end 