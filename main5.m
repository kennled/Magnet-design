clc; clear; tic;

%% — 参数设置 / Parameter setup
radius_sphere   = 100;           % 球面半径 / sphere radius (mm)
x_dimension     = 12;            % 磁铁 X 方向尺寸 / magnet size in X (mm)
ring_number     = 1;             % 环数 / number of rings 改为 8
z_dimension     = 350 / 5/2;            % 每环厚度 / ring thickness (mm)
spacing         = 0;             % 环间间隔 / ring spacing (mm)
base_z_location = 350/5;          % 中心面 Z 坐标 / center plane Z (mm)
ratio           = 23/37;         % 椭圆短半轴与长半轴比值 / ellipticity ratio

% — 8 个环的 “R” 和 “delta” （对应你给出的数值）—
R_values  = [250, 210, 295, 295, 195, 155, 150, 150];  
%           环1   环2   环3   环4   环5   环6   环7   环8
delta_vals= [ 42,   29,   19,    9,    99,   85,   191,   182];  
%           每个环对应的 delta（用于 Ka=1+delta/R），见你提供的列表

%% — 生成各环的半径范围 / define R ranges per ring —
radii_ranges_all = cell(ring_number,1);
for ring = 1:ring_number
    R0 = R_values(ring);
    radii_ranges_all{ring} = R0;
end

%% — 为每个环预计算 Ka 和 Kb 范围 / precompute Ka, Kb for each ring —
Ka_list = zeros(1, ring_number);
Kb_ranges_all = cell(ring_number,1);

for ring = 1:ring_number
    R0    = R_values(ring);
    delta = delta_vals(ring);
    Ka_list(ring) = 1 + delta / R0;
    max_Kb = 1 + delta / (R0 * ratio);
    step_Kb= (5 / R0) * ratio;
    Kb_ranges_all{ring} = 1 : step_Kb :max_Kb;
end

%% — 初始化存储结果的 cell / allocate allBz —
allBz = cell(ring_number,1);
hMain = waitbar(0, 'Processing 8 rings... 😊');

for ring = 1:ring_number
    R_list = radii_ranges_all{ring};    % 当前环的可选半径向量
    Ka     = Ka_list(ring);             % 当前环固定的 Ka
    Kb_vals= Kb_ranges_all{ring};       % 当前环的 Kb 范围
    
    % 为当前环预分配存储结构
    allBz{ring} = cell(numel(R_list), 1);
    
    for i = 1:numel(R_list)
        R = R_list(i);
        
        % —— 计算内椭圆参数等，与原逻辑一致 ——  
        a = R;
        b = R * ratio;
        M = 1e4;
        t_vals = linspace(0, 2*pi, M);
        integrand = sqrt((a*sin(t_vals)).^2 + (b*cos(t_vals)).^2);
        S_cum = cumtrapz(t_vals, integrand);
        L_total = S_cum(end);
        N = round(L_total / (x_dimension + 5));      
        
        s_targets = (0:N-1) * (L_total / N);
        t_k = interp1(S_cum, t_vals, s_targets, 'linear');
        x_k = a * cos(t_k);
        y_k = b * sin(t_k);
        
        centers = [ x_k(:), y_k(:) ];               
        centers = repmat(centers, 2, 1);
        dims_x   = x_dimension * ones(2*N, 1);
        r_norm   = sqrt(sum(centers.^2, 2));
        r_hat    = centers ./ [r_norm, r_norm];      
        
        z_low  = -base_z_location - (z_dimension + spacing)*ring + z_dimension*0.5;
        z_high =  base_z_location + (z_dimension + spacing)*ring - z_dimension*0.5;
        
        % —— 预分配 Bz_local：因为 Ka 是固定的，只需对 Kb 循环 ——  
        Bz_local = cell(1, numel(Kb_vals));
        
        parfor l = 1:numel(Kb_vals)
            Kb = Kb_vals(l);
            
            % 外椭圆长短半轴
            a_out = Ka * a;
            b_out = Kb * b;
            
            % 计算与外椭圆的交点距离
            t_val = (a_out * b_out) ./ sqrt((b_out * r_hat(:,1)).^2 + (a_out * r_hat(:,2)).^2);
            r_out = t_val;
            r_in  = r_norm;
            Y_dimension = round(r_out - r_in);  
            
            % 生成 loc_io、dims、ang_io
            loc_xy = centers + (Y_dimension/2) .* r_hat;      
            loc_io = [ ...
              loc_xy(1:N,   :), repmat(z_low,  N, 1); 
              loc_xy(N+1:end,:), repmat(z_high, N, 1) ...
            ];
            dims = [ dims_x, Y_dimension, repmat(z_dimension, size(loc_io,1),1) ];
            heading = atan2d(loc_io(:,2), loc_io(:,1)) + 90;
            heading(N+1:end) = heading(N+1:end) + 180;
            heading = mod(heading, 360);
            ang_io = [heading, zeros(size(loc_io,1),2)];

            % 分配磁铁
            mt = MagTetris();
            mt = mt.AssignCuboid(...
                loc_io, ang_io, ...
                repmat(1.43, size(loc_io,1),1), ...  
                dims ...
            );
            
            % 计算 2D Bz 场
            slice_accum = [];
            z_steps = 0:5:100;
            for s = 1:length(z_steps)
                zz = z_steps(s);
                r_circle = sqrt(radius_sphere^2 - zz^2);
                num_angles = round(2*pi * r_circle / 5 / 4);
                angles = linspace(0, pi/2, num_angles);
                xg = r_circle * cos(angles);
                yg = r_circle * sin(angles);
                [~, ~, Bz_grid] = mt.Field2D(xg, yg, zz, 'z', 1);
                Bz_slice=diag(Bz_grid);
                slice_accum = [slice_accum; Bz_slice(:) * 1000];
            end
            
            % （可选）第 2 环、第 210 mm、Ka=1.138...、Kb=1.0 时画图示例
            %if ring==1 && R==250 
            %     FOV = [-300, 300];
            %     DrawMagnetization(...
            %         loc_io, ang_io, dims, ...
            %         FOV, FOV, FOV, ...
            %         'surface', Bz_slice ...
            %     );
            %end
            
            Bz_local{l} = slice_accum;
        end
        
        allBz{ring}{i} = Bz_local;
    end
    
    waitbar(ring / ring_number, hMain);
end

close(hMain);
save('allBz.mat', 'allBz');
toc;

%% — 辅助函数 / Helpers
function D = dist2grid(xg, zg)
    [X, Z] = meshgrid(xg, zg);
    D = sqrt(X.^2 + Z.^2);
end
