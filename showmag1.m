tic;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% USER INPUT: Define the number of rings and their configuration
% --- First-Kind Rings (evaluation method using combinations of radii & layers)
first_kind_count = 2;  
% Define radii range and number-of-layers for first-kind rings (cell arrays)
radii_ranges_first = { 
    300;
    15
};    
y_ranges_first     = { 
    10;
    3    
};         

% --- Second-Kind Rings (stacking method, built by approximating circles)
second_kind_count = 2;
% Define radii range for second-kind rings.
radii_ranges_second = { 
    300;
    300
};  
% For second-kind rings, the "y_ranges" value will be used as z_dimension_ring2.
y_ranges_second = { 
    30;
    30
    
};  

% --- Common Parameters:
radius_sphere    = 100;
base_z_location  = 190;
z_dimension      = 30;   % Used in first-kind rings (cuboid z dimension)
y_dimension      = 12;   % also equals magnetSize
x_dimension      = 12;
magnetSize=12;
spacing          = 0;
dis_lay          = 0;

% For second-kind rings, also define:
z_position_ring2 = 130;  % Nominal position for second-kind rings

% Initialize global arrays to store geometry for all rings.
all_locs   = [];
all_angles = [];
all_dims   = [];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Process First-Kind Rings
for ring = 1:first_kind_count
    % Calculate z positions for inward and outward magnets for this ring.
    z_inward = -base_z_location - (z_dimension + spacing)*ring + (0.5*z_dimension);
    z_outward = base_z_location + (z_dimension + spacing)*ring - (0.5*z_dimension);
    
    % Retrieve configuration for this ring.
    radius = radii_ranges_first{ring};  % Scalar value
    numLayers = y_ranges_first{ring};     % Scalar value
    pre_num = num_magnet(radius);
    ring_locs = [];
    ring_angles = [];
    ring_dims = [];
    
    for k = 1:numLayers
        current_radius = radius + (dis_lay + y_dimension)*(k - 1) + y_dimension/2;
        % Compute number of magnets using the custom function.
        
        if num_magnet(current_radius) >= pre_num * 2
            n_magnets = pre_num * 2;
            pre_num = n_magnets;
        else
            n_magnets = pre_num;
        end
        theta = linspace(0, 360, n_magnets+1);
        theta(end) = [];  % Remove duplicate 360° value
        
        % Outward face positions.
        loc_out = [ current_radius * cosd(theta)', current_radius * sind(theta)', repmat(z_outward, n_magnets, 1) ];
        ang_out = theta' - 90;  % Outward magnets face radially outward.
        
        % Inward face positions.
        loc_in = [ current_radius * cosd(theta)', current_radius * sind(theta)', repmat(z_inward, n_magnets, 1) ];
        ang_in = theta' + 90;   % Inward magnets face radially inward.
        
        % Combine inward and outward data for the current layer.
        layer_locs = [loc_out; loc_in];
        layer_angles = [ [ang_out, zeros(n_magnets,2)]; [ang_in, zeros(n_magnets,2)] ];
        layer_dims = repmat([x_dimension, y_dimension, z_dimension], 2*n_magnets, 1);
        
        ring_locs = [ring_locs; layer_locs];
        ring_angles = [ring_angles; layer_angles];
        ring_dims = [ring_dims; layer_dims];
    end
    
    all_locs = [all_locs; ring_locs];
    all_angles = [all_angles; ring_angles];
    all_dims = [all_dims; ring_dims];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Process Second-Kind Rings
for ring = 1:second_kind_count
    current_radii = radii_ranges_second{ring};
    nR = length(current_radii);
    % Obtain z_dimension for this ring from y_ranges_second.
    z_dimension_ring2 = y_ranges_second{ring};  
    ring_locs = [];
    ring_angles = [];
    ring_dims = [];
    for i = 1:nR
        R = current_radii(i);
        cumulative_loc = [];
        
        % Construct an approximate circular arrangement on two z surfaces.
        for z_val = [ (z_position_ring2 + 0.5*z_dimension_ring2+(ring-1)*z_dimension_ring2), (-z_position_ring2 - 0.5*z_dimension_ring2-(ring-1)*z_dimension_ring2) ]
            posList = [];
            y_row = R;
            rowPositions = {};
            
            while y_row >= 0
                allowedHalf = sqrt(R^2 - y_row^2);
                n_magnets = 2 * floor(allowedHalf / magnetSize) + 1;
                if n_magnets < 1, n_magnets = 1; end
                x_vals = -((n_magnets-1)/2)*magnetSize : magnetSize : ((n_magnets-1)/2)*magnetSize;
                for j = 1:length(x_vals)
                    posList = [posList; x_vals(j), y_row, z_val];
                end
                rowPositions{end+1} = [x_vals', repmat(y_row, length(x_vals), 1), repmat(z_val, length(x_vals), 1)];
                y_row = y_row - magnetSize;
            end
            
            % Mirror positive-y rows to get negative-y values (avoiding duplicate y=0).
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
        
        % Set magnet orientation to [0, 0, 90] (i.e. all point in +z).
        angle = repmat([0, 0, 90], size(cumulative_loc,1), 1);
        dims = repmat([12, z_dimension_ring2, 12], size(cumulative_loc,1), 1);
        
        ring_locs = [ring_locs; cumulative_loc];
        ring_angles = [ring_angles; angle];
        ring_dims = [ring_dims; dims];
    end
    
    all_locs = [all_locs; ring_locs];
    all_angles = [all_angles; ring_angles];
    all_dims = [all_dims; ring_dims];
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Function definition: num_magnet
function n = num_magnet(radius)
    side_length = 12; 
    n_exact = pi / atan(side_length/(2*radius));
    n = floor(n_exact) - floor(15*radius/135);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Optional: Create a MagTetris instance and visualize using DrawMagnetization
mt = MagTetris();
mt = mt.AssignCuboid(all_locs, all_angles, repmat(1.43, size(all_locs,1),1), all_dims);
x = 0:5:radius_sphere;
z = 0:5:radius_sphere;
[~, ~, Bz_z] = mt.Field2D(x, z, 0, 'x', 1);
Bz_z = Bz_z * 1000;
[X, Z] = meshgrid(x, z);
distances = sqrt(X.^2 + Z.^2);
Bz_z(distances > radius_sphere) = NaN;

%% Plot Using DrawMagnetization
weight = mt.Weight();
fprintf('Weight: %.1f kg\n', weight);

%FOV_1 = [-300, 300];  % Field of view along x-axis
%FOV_2 = [-300, 300];  % Field of view along y-axis
%FOV_3 = [-300, 300];  % Field of view along z-axis
% DrawMagnetization(all_locs, all_angles, all_dims, FOV_1, FOV_2, FOV_3, 'surface', Bz_z);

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

toc;