clc; clear; tic;

%% — 参数设置 / Parameter setup
radius_sphere   = 100;           % 球面半径 / sphere radius (mm)
x_dimension     = 12;            % 磁铁 X 方向尺寸 / magnet size in X (mm)
ring_number     = 8;             % 环数 / number of rings
z_dimension     = 20;            % 每环厚度 / ring thickness (mm)
spacing         = 0;             % 环间间隔 / ring spacing (mm)
base_z_location = 100-z_dimension/2;            % 中心面 Z 坐标 / center plane Z (mm)
ratio = 23/37;                   % 椭圆短半轴与长半轴比值 / ellipticity ratio
a_thick = 0:5:200;              
b_thick = 0:5:200;              

%% — 定义 R 范围 / define R ranges
radii_ranges_all = cell(ring_number,1);
for ring = 1:ring_number
    radii_ranges_all{ring} = 185:5:350;   % 半径选项 185~300 步长200 / R = 185:200:300 (mm)
end

allBz = cell(ring_number,1);
hMain = waitbar(0,'Processing rings... 😊');


for ring = 1:ring_number
    R_list = radii_ranges_all{ring};
    for i = 1:numel(R_list)
        R = R_list(i);
        
        % 先计算椭圆参数、采样点等
        a = R;
        b = R * ratio;
        M = 1e4;
        t_vals = linspace(0, 2*pi, M);
        integrand = sqrt((a*sin(t_vals)).^2 + (b*cos(t_vals)).^2);
        S_cum = cumtrapz(t_vals, integrand);
        L_total = S_cum(end);
        N = round(L_total / (x_dimension + 5));      % 椭圆周长近似等分数
        
        % 等距取点 t_k, x_k, y_k
        s_targets = (0:N-1) * (L_total / N);
        t_k = interp1(S_cum, t_vals, s_targets, 'linear');
        x_k = a * cos(t_k);
        y_k = b * sin(t_k);
        
        centers = [ x_k(:), y_k(:) ];               % 原始中心坐标 (N×2)
        centers = repmat(centers, 2, 1);            % 上下两层 (2N×2)
        dims_x = x_dimension * ones(2*N, 1);       % X 方向尺寸固定
        r_norm = sqrt(sum(centers.^2, 2));         % 到原点距离 (2N×1)
        r_hat  = centers ./ [r_norm, r_norm];      % 单位径向向量 (2N×2)
        
        z_low  = -base_z_location - (z_dimension + spacing)*ring + z_dimension*0.5;
        z_high =  base_z_location + (z_dimension + spacing)*ring - z_dimension*0.5;
        
        % 为并行区块预分配 Bz_local
        Bz_local = cell(length(a_thick), length(b_thick));
        homogeneity_local = nan(length(a_thick), length(b_thick));
        % —— 并行计算 a 维度 / parallelize over a —— 
        parfor k = 1:length(a_thick)
            if a_thick(k) + R > 350
                continue;   
            end
            a_t = a_thick(k);
            localCell = cell(1, length(b_thick));  % 临时存放这一行 l 循环结果
            metrics_row = nan(1, length(b_thick));
            for l = 1:length(b_thick)
                b_t = b_thick(l);
                
                % 计算外椭圆长短半轴
                a_out = a_t + a;
                b_out = b_t + b;
                
                % 沿每个单位径向 r_hat，求与外椭圆的交点 t
                t_val = (a_out * b_out) ./ sqrt((b_out * r_hat(:,1)).^2 + (a_out * r_hat(:,2)).^2);
                r_out = t_val; 
                
                r_in = r_norm;   % 内椭圆半径 (2N×1)
                Y_dimension = round(r_out - r_in);  % (2N×1)
                
                % 计算 loc_io、dims、ang_io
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
                    repmat(1.43, size(loc_io,1),1), ...  % remanence
                    dims ...
                );
                
                % 计算 2D Bz 场
                slice_accum = []; 
                z_steps = 0:5:100;
                metrics_per_slice = zeros(length(z_steps),1);
                for s = 1:length(z_steps)
                    zz = z_steps(s);
                    r_circle = sqrt(radius_sphere^2 - zz^2);
                
                    if r_circle == 0
                        % —— 当球面顶点时，只计算一个点 —— 
                        xg = 0;
                        yg = 0;
                        [~, ~, Bz_grid] = mt.Field2D(xg, yg, zz, 'z', 1);
                        Bz_slice = diag(Bz_grid);               % 对角线元素（单个值）
                    else
                        % —— 常规 1/8 球面采样 —— 
                        num_angles = round(2*pi * r_circle / 5 / 4);
                        angles = linspace(0, pi/2, num_angles);
                        xg = r_circle * cos(angles);            % x 坐标 (mm)
                        yg = r_circle * sin(angles);            % z 坐标 (mm)
                        [~, ~, Bz_grid] = mt.Field2D(xg, yg, zz, 'z', 1);
                        Bz_slice = diag(Bz_grid);               % 对角线取值
                    end
                    mu    = abs(mean(Bz_slice));
                    if mu == 0
                        if max(Bz_slice)==0
                            metrics_per_slice(s)=NaN
                        else
                        metrics_per_slice(s) = std(Bz_slice);  % 或者其他合适的值
                        end
                    else
                        metrics_per_slice(s) = std(Bz_slice) / mu;
                    end
                    % —— 累积并转换到 mT —— 
                    slice_accum = [slice_accum; Bz_slice(:) * 1000];
                end
                % 可视化特定组合
                %if ring==1 && R==185 && k==1 && l==2
                %     FOV = [-300, 300];
                %     DrawMagnetization(...
                %         loc_io, ang_io, dims, ...
                %         FOV, FOV, FOV, ...
                %         'surface', Bz_slice ...
                %     );
                %end
                % 保存当前 (k,l) 对应结果
                metrics_row(l) = sum(metrics_per_slice);
                localCell{1, l} = slice_accum;
            end
            
            Bz_local(k, :) = localCell;  % 并行区结束时，把这一行写回主内存
            homogeneity_local(k, :) = metrics_row; 
        end
        
        % 创建掩码：既不是 NaN，又 ≤ 阈值
        mask = ~isnan(homogeneity_local);
        
        % 找到对应的 (k,l) 索引
        [idx_k, idx_l] = find(mask);
        
        Bz_filtered = cell(numel(idx_k),1);
        paramList    = cell(numel(idx_k),1);
        homo_list     = zeros(numel(idx_k),1); 
        for n = 1:numel(idx_k)
            ik = idx_k(n);
            il = idx_l(n);
            Bz_filtered{n} = Bz_local{ik, il};
            paramList{n}    = struct( ...
                'R',       R, ...
                'a_thick', a_thick(ik), ...
                'b_thick', b_thick(il) );
            homo_list(n)    = homogeneity_local(ik, il);
        end
        
        % 打包到 allBz
         allBz{ring}{i} = struct( ...
            'Bz',         {Bz_filtered}, ...
            'params',     {paramList},   ...
            'homogeneity',{homo_list}    ...  
        );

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
