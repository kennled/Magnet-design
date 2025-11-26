clc;
clear;
tic;

%% Initial settings
% Initial radii ranges for each ring
radii_ranges = {
    220:5:240,    % Ring 1 radii range
    245:5:265,    % Ring 2 radii range
    120:5:140,    % Ring 3 radii range
    70:5:90       % Ring 4 radii range
};

% y ranges remain unchanged
y_ranges = {
    15:20,        % Ring 1 number-of-layers range
    15:20,        % Ring 2 number-of-layers range
    15:20,        % Ring 3 number-of-layers range
    15:20         % Ring 4 number-of-layers range
};

% Other parameters used in both parts:
radius_sphere = 100;
base_z_location = 130;
num_rings = 4;            
z_dimension = 30;
y_dimension = 12;
x_dimension = 12;
spacing = 0;
dis_lay = 0;
L = 441;  % number of columns in each field

max_iter = 100;
iter = 0;
converged = false;

while ~converged && iter < max_iter
    iter = iter + 1;
    fprintf('=== Iteration %d ===\n', iter);
    
    %% Part 1: Compute allBz for current ranges
    % allBz will be a cell array of size [num_rings, 1]. Each element is a 2D cell array
    % with dimensions [num_radii, num_y] for that ring.
    allBz = cell(num_rings,1);
    for ring = 1:num_rings
        current_radii = radii_ranges{ring};
        current_y_range = y_ranges{ring};
        nR = length(current_radii);
        nY = length(current_y_range);
        
        % Compute z positions for this ring
        z_inward = -base_z_location - (z_dimension + spacing)*ring + (0.5*z_dimension);
        z_outward = base_z_location + (z_dimension + spacing)*ring - (0.5*z_dimension);
        
        % Preallocate a 1D cell array to store temporary results
        tempResult = cell(nR * nY, 1);
        
        % Parallel loop over all combinations of radii and y_layers for current ring
        parfor idx = 1:(nR*nY)
            [i, j_idx] = ind2sub([nR, nY], idx);
            radius = current_radii(i);
            numLayers = current_y_range(j_idx);  % Number of layers for this configuration
            
            % Initialize cumulative arrays for magnets
            cumulative_loc_inward = [];
            cumulative_loc_outward = [];
            cumulative_angle_inward = [];
            cumulative_angle_outward = [];
            pre_num = num_magnet(radius);
            
            for k = 1:numLayers
                current_radius = radius + (dis_lay+y_dimension)*(k-1) + y_dimension/2;
                if num_magnet(current_radius) >= pre_num*2
                    num_magnets_current = pre_num*2;
                    pre_num = num_magnets_current;
                else
                    num_magnets_current = pre_num;
                end
                
                % Calculate theta values
                theta = linspace(0,360, num_magnets_current+1);
                theta(end) = [];
                
                % Calculate positions for inward and outward magnets
                loc_inward_k = [current_radius*cosd(theta)', current_radius*sind(theta)', repmat(z_inward, num_magnets_current, 1)];
                loc_outward_k = [current_radius*cosd(theta)', current_radius*sind(theta)', repmat(z_outward, num_magnets_current, 1)];
                
                % Calculate angles for each magnet
                angle_inward_k = theta' + 90;
                angle_outward_k = theta' - 90;
                
                % Accumulate results
                cumulative_loc_inward = [cumulative_loc_inward; loc_inward_k];
                cumulative_loc_outward = [cumulative_loc_outward; loc_outward_k];
                cumulative_angle_inward = [cumulative_angle_inward; angle_inward_k];
                cumulative_angle_outward = [cumulative_angle_outward; angle_outward_k];
            end
            
            % Combine inward and outward magnet data
            loc_pair = [cumulative_loc_inward; cumulative_loc_outward];
            angle_pair = [[cumulative_angle_inward; cumulative_angle_outward], zeros(size(loc_pair,1),2)];
            magnet_dims = repmat([x_dimension, y_dimension, z_dimension], size(loc_pair,1), 1);
            
            % Create a MagTetris instance and assign cuboid magnets
            mt = MagTetris();
            mt = mt.AssignCuboid(loc_pair, angle_pair, repmat(1.43, size(loc_pair,1), 1), magnet_dims);
            
            % Compute the magnetic field on a 2D grid
            x = 0:5:radius_sphere;
            z = 0:5:radius_sphere;
            [X, Z] = meshgrid(x,z);
            distances = sqrt(X.^2+Z.^2);
            [~,~,Bz_z] = mt.Field2D(x, z, 0, 'x', 1);
            Bz_z = Bz_z * 1000;
            Bz_z(distances > radius_sphere) = NaN;
            
            tempResult{idx} = Bz_z;
        end
        
        % Reshape the result into a 2D cell array [nR x nY] for the current ring
        tempBz = reshape(tempResult, nR, nY);
        allBz{ring} = tempBz;
    end
    
    %% Part 2: Evaluate best parameters based on allBz
    % For each ring, build a field matrix from its 2D cell array.
    allIndices = cell(num_rings,1);
    allFields = cell(num_rings,1);
    validCols_all = [];
    for idx = 1:num_rings
        current_radii = radii_ranges{idx};
        current_y = y_ranges{idx};
        num_radii = length(current_radii);
        num_y = length(current_y);
        num_samples = num_radii * num_y;
        allIndices{idx} = 1:num_samples;
        fieldMatrix = zeros(num_samples, L);
        sampleIdx = 0;
        for r_idx = 1:num_radii
            for y_idx = 1:num_y
                sampleIdx = sampleIdx + 1;
                % Access magnet field data from allBz (inner cell array)
                current_bz = allBz{idx}{r_idx, y_idx};
                fieldMatrix(sampleIdx, :) = current_bz(:)';
            end
        end
        
        % Filter out columns containing any NaN
        validCols = ~any(isnan(fieldMatrix), 1);
        if idx == 1
            validCols_all = validCols;  % assume all rings have same valid columns
        end
        fieldMatrix = fieldMatrix(:, validCols);
        allFields{idx} = fieldMatrix;
    end
    
    % Generate all combinations of indices (one index per ring)
    [grid{1:num_rings}] = ndgrid(allIndices{:});
    combinations = reshape(cat(num_rings+1, grid{:}), [], num_rings);
    
    % Preallocate fval vector for each combination.
    nComb = size(combinations, 1);
    fvals = inf(nComb, 1);
    
    % Parallel evaluation over combinations
    parfor i = 1:nComb
        combined_field = zeros(1, sum(validCols_all));
        for j = 1:num_rings
            combined_field = combined_field + allFields{j}(combinations(i,j), :);
        end
        if mean(combined_field) > 200
            fvals(i) = (max(combined_field) - min(combined_field)) / mean(combined_field);
        else
            fvals(i) = inf;
        end
    end
    
    % Find the best combination (lowest fval)
    [best_fval, best_idx] = min(fvals);
    best_params = combinations(best_idx, :);
    
    % Recompute the best combined field (for plotting or reporting)
    best_combined_field = zeros(1, sum(validCols_all));
    for j = 1:num_rings
        best_combined_field = best_combined_field + allFields{j}(best_params(j), :);
    end
    
    % Recover best radii and y for each ring from the linear indices
    best_radii = zeros(num_rings,1);
    best_y = zeros(num_rings,1);
    for k = 1:num_rings
        sampleIdx = best_params(k);  % linear index for ring k
        current_num_y = length(y_ranges{k});
        r_idx = floor((sampleIdx-1) / current_num_y) + 1;   % radius index
        y_idx = mod(sampleIdx-1, current_num_y) + 1;          % y layer index
        best_radii(k) = radii_ranges{k}(r_idx);
        best_y(k) = y_ranges{k}(y_idx);
        fprintf('Ring %d: Best radius = %d, y = %d\n', k, best_radii(k), best_y(k));
    end
    fprintf('Homogeneity = %.4f\n', best_fval);
    fprintf('Mean field value = %.4f\n', mean(best_combined_field));
    
    %% Part 3: Check boundaries and update radii ranges if needed
    update_needed = false;
    for k = 1:num_rings
        current_range = radii_ranges{k};
        % If best radius equals the minimum or maximum, then update
        if best_radii(k) == min(current_range) || best_radii(k) == max(current_range)
            new_min = best_radii(k) - 10;
            new_max = best_radii(k) + 10;
            radii_ranges{k} = new_min:5:new_max;
            update_needed = true;
            fprintf('Ring %d best radius on boundary. Updating radii range to [%d:%d:%d]\n', ...
                k, new_min, 5, new_max);
        end
    end
    
    if ~update_needed
        converged = true;
        fprintf('Optimal parameters found (not on boundaries):\n');
        for k = 1:num_rings
            fprintf('Ring %d: Best radius = %d, y = %d\n', k, best_radii(k), best_y(k));
        end
    else
        fprintf('Some best radii were on boundaries. Ranges updated; iterating again...\n');
    end
    
end

%% Plot the best combined field
figure;
plot(best_combined_field, '-o');
xlabel('Field Column Index');
ylabel('Field Value');
title('Best Combined Field');
toc;

%% Function definition
function n = num_magnet(radius)
    side_length = 12; 
    n_exact = pi / atan(side_length/(2*radius));
    n = floor(n_exact) - floor(15*radius/135);
end
