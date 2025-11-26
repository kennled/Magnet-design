clc; clear;
%% Parameter setup
radius_sphere   = 100;
base_z_location = 130;

y_dimension     = 12;
x_dimension     = 12;
spacing         = 0;
dis_lay         = 0;
magnetSize      = 12;
ring_number     = 4;
z_dimension     = 90 / ring_number;

% Define parameter arrays for each ring
radii_ranges_all = cell(ring_number,1);
gap_all          = cell(ring_number,1);
y_ranges_all     = cell(ring_number,1);
for ring = 1:ring_number
    radii_ranges_all{ring} = 0:12:300;
    gap_all{ring}          = 10:10:250;
    y_ranges_all{ring}     = 0:10;
end

allBz = cell(ring_number,1);
tic;
hMain = waitbar(0,'Processing rings...');

for ring = 1:ring_number
    R_list = radii_ranges_all{ring};
    gaps   = gap_all{ring};
    y_list = y_ranges_all{ring};
    nR     = numel(R_list);

    % Estimate totalConfigs (one gap if Y==0)
    totalConfigs = 0;
    for r_idx = 1:nR
        R = R_list(r_idx);
        valid_gap_idx = (R + gaps) <= 300;
        gap_list = gaps(valid_gap_idx);
        for yi = 1:numel(y_list)
            if y_list(yi) == 0
                totalConfigs = totalConfigs + 1;
            else
                totalConfigs = totalConfigs + numel(gap_list);
            end
        end
    end
    allBz{ring} = cell(totalConfigs,1);
    cfgCounter = 0;

    for r_idx = 1:nR
        R = R_list(r_idx);
        valid_gap_idx = (R + gaps) <= 300;
        gap_list      = gaps(valid_gap_idx);

        % Generate base ring positions once
        cumulative_loc = [];
        z_positions = [ (base_z_location + 0.5*z_dimension) + (ring-1)*z_dimension, ...
                       -(base_z_location + 0.5*z_dimension) - (ring-1)*z_dimension ];
        for z_val = z_positions
            rows = {};
            y_row = R;
            while y_row >= 0
                allowedHalf = sqrt(R^2 - y_row^2);
                nmag = max(1,2*floor(allowedHalf/magnetSize)+1);
                x_vals = -((nmag-1)/2)*magnetSize : magnetSize : ((nmag-1)/2)*magnetSize;
                pts = [x_vals', repmat(y_row,numel(x_vals),1), repmat(z_val,numel(x_vals),1)];
                cumulative_loc = [cumulative_loc; pts];
                rows{end+1} = pts;
                y_row = y_row - magnetSize;
            end
            for k = 1:numel(rows)
                if rows{k}(1,2) > 0
                    mir = rows{k}; mir(:,2) = -mir(:,2);
                    cumulative_loc = [cumulative_loc; mir];
                end
            end
        end
        angle0 = repmat([0,0,90], size(cumulative_loc,1),1);
        dims0  = repmat([x_dimension,z_dimension,y_dimension], size(cumulative_loc,1),1);

        % Build (gap,layer) pairs: only first gap when Y==0
        pairs = zeros(0,2);
        for gi = 1:numel(gap_list)
            for yi = 1:numel(y_list)
                if y_list(yi) == 0
                    if gi == 1
                        pairs(end+1,:) = [gi, yi];
                    end
                else
                    pairs(end+1,:) = [gi, yi];
                end
            end
        end
        combos = size(pairs,1);
        Bz_local = cell(combos,1);

        parfor combo = 1:combos
            gi = pairs(combo,1);
            yi = pairs(combo,2);
            G = gap_list(gi);
            Y = y_list(yi);

            % Build inner/outer positions
            pre_n = num_magnet(R + G);
            loc_io = [];
            ang_io = [];
            for layer = 1:Y
                curr_r = R + G + (dis_lay+y_dimension)*(layer-1) + y_dimension/2;
                if num_magnet(curr_r) >= pre_n*2
                    nm = pre_n*2; pre_n = nm;
                else
                    nm = pre_n;
                end
                theta = linspace(0,360,nm+1)'; theta(end)=[];
                in  = [curr_r*cosd(theta), curr_r*sind(theta), repmat(-base_z_location-(z_dimension+spacing)*ring+0.5*z_dimension,nm,1)];
                out = [curr_r*cosd(theta), curr_r*sind(theta), repmat( base_z_location+(z_dimension+spacing)*ring-0.5*z_dimension,nm,1)];
                loc_io = [loc_io; in; out];
                ang_io = [ang_io; [theta+90,zeros(nm,2)]; [theta-90,zeros(nm,2)]];
            end

            combined_loc   = [cumulative_loc; loc_io];
            combined_angle = [angle0; ang_io];
            combined_dims  = [dims0; repmat([x_dimension,y_dimension,z_dimension],size(loc_io,1),1)];

            mt = MagTetris();
            mt = mt.AssignCuboid(combined_loc, combined_angle, repmat(1.43,size(combined_loc,1),1), combined_dims);
            [xg,zg] = deal(0:5:radius_sphere, 0:5:radius_sphere);
            [~,~,Bz] = mt.Field2D(xg, zg, 0, 'x', 1);
            Bz(dist2grid(xg,zg) > radius_sphere) = NaN;
            Bz_local{combo} = Bz * 1000;
        end

        % Collect into allBz
        for combo = 1:combos
            cfgCounter = cfgCounter + 1;
            allBz{ring}{cfgCounter} = Bz_local{combo};
        end
    end
    waitbar(ring/ring_number,hMain);
end

close(hMain);
save('allBz.mat','allBz');
toc;

%% Helper functions
function D = dist2grid(xg,zg)
    [X,Z] = meshgrid(xg,zg); D = sqrt(X.^2 + Z.^2);
end

function n = num_magnet(radius)
    side = 12;
    n_exact = pi/atan(side/(2*radius));
    n = floor(n_exact) - floor(15*radius/135);
end