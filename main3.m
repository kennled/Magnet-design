clc; clear; tic;

%% — 参数设置 / Parameter setup
radius_sphere   = 100;           % 球面半径 / sphere radius (mm)
x_dimension     = 12;            % 磁铁 X 方向尺寸 / magnet size in X (mm)
ring_number     = 4;             % 环数 / number of rings
z_dimension     = 350 / (ring_number+1); % 每环厚度 / ring thickness (mm)
spacing         = 0;             % 环间间隔 / ring spacing (mm)
base_z_location = z_dimension;             % 中心面 Z 坐标 / center plane Z (mm)

%% — 定义 R 和 Y 范围 / define R and Y ranges
radii_ranges_all = cell(ring_number,1);
y_ranges_all     = cell(ring_number,1);
for ring = 1:ring_number
    radii_ranges_all{ring} = 170:5:300;   % 半径选项 170~300 步长5 / R = 170:5:300 (mm)
    y_ranges_all{ring}     = 0:5:200;     % 磁条高度 0~120 步长5 / Y = 0:5:120 (mm)
end

allBz = cell(ring_number,1);
hMain = waitbar(0,'Processing rings...');

for ring = 1:ring_number
    R_list = radii_ranges_all{ring};
    Y_list = y_ranges_all{ring};
    
    for r_idx = 1:numel(R_list)
        R = R_list(r_idx);
        combos = numel(Y_list);
        Bz_local = cell(combos,1);

        parfor idx = 1:combos
            Y = Y_list(idx);             % 这就是磁条的 Y 尺寸 / bar height
            loc_io = [];
            ang_io = [];
            pre_n = num_magnet(R);       % 每环磁铁数量 / number of magnets

            % 计算极坐标位置 / compute polar positions
            theta = linspace(0,360,pre_n+1)'; theta(end) = [];
            z_low  = -base_z_location - (z_dimension+spacing)*ring + z_dimension*0.5;
            z_high =  base_z_location + (z_dimension+spacing)*ring - z_dimension*0.5;
            in  = [(R+Y/2)*cosd(theta), (R+Y/2)*sind(theta), repmat(z_low, pre_n,1)];
            out = [(R+Y/2)*cosd(theta), (R+Y/2)*sind(theta), repmat(z_high,pre_n,1)];
            
            loc_io = [in; out];
            ang_io = [ [theta+90, zeros(pre_n,2)]; [theta-90, zeros(pre_n,2)] ];

            % 磁条尺寸：Y 方向直接用 Y（mm） / bar dims: [X, Y, Z]
            dims = repmat([x_dimension, Y, z_dimension], size(loc_io,1),1);

            % Assign all magnets at once
            mt = MagTetris();
            mt = mt.AssignCuboid(...
                loc_io, ang_io, ...
                repmat(1.43, size(loc_io,1),1), ...  % remanence
                dims ...
            );

            % 计算二维 Bz 场 / compute 2D field
            [xg, zg] = deal(0:5:radius_sphere, 0:5:radius_sphere);
            [~,~,Bz] = mt.Field2D(xg, zg, 0, 'x', 1);
            Bz(dist2grid(xg,zg) > radius_sphere) = NaN;
            Bz_local{idx} = Bz * 1000;   % 转为 mT / to mT
        end

        allBz{ring}{r_idx} = Bz_local;
    end

    waitbar(ring/ring_number,hMain);
end

close(hMain);
save('allBz.mat','allBz');
toc;

%% — 辅助函数 / Helpers
function D = dist2grid(xg,zg)
    [X,Z] = meshgrid(xg,zg);
    D = sqrt(X.^2 + Z.^2);
end

function n = num_magnet(radius)
    side    = 12;
    n_exact = pi / atan(side/(2*radius));
    n       = floor(n_exact) - floor(15*radius/135);
end
