%% Elliptical stacking + GA over best_param_matrix
orig_z_dimension = z_dimension;
ring_number = 8;
range = 40;

for runID = 1:size(best_param_matrix,1)
    fprintf('=== Optimization Run %d ===\n', runID);
    % — 初始化 z 宽度 & 参数中心
    new_z = orig_z_dimension/2;
    best_params = reshape(best_param_matrix(runID,:), 3, 4)';  % 4×3
    param_center = repelem(best_params, 2, 1);                  % 8×3

    %% — 定义搜索范围：±range / define search ranges
    radii_ranges_all = cell(ring_number,1);
    y_ranges_all     = cell(ring_number,1);
    for ring = 1:ring_number
        R0 = param_center(ring,1);
        Y0 = param_center(ring,3);
        radii_ranges_all{ring} = max(170,(R0-range)):2:(R0+range);
        y_ranges_all{ring}     = max(0, Y0-range):2:(Y0+range);
    end

    %% — 并行构建 allFields & allParams / Parallel build
    allFields = cell(ring_number,1);
    allParams = cell(ring_number,1);
    hBuild = waitbar(0, 'Building fields for run ' + string(runID));

    for ring = 1:ring_number
        R_list = radii_ranges_all{ring};
        Y_list = y_ranges_all{ring};
        [R_mesh, Y_mesh] = meshgrid(R_list, Y_list);
        R_vec = R_mesh(:);
        Y_vec = Y_mesh(:);
        nConfigs = numel(R_vec);

        % 预分配
        tmpFields  = nan(nConfigs, 3012);
        paramsList = nan(nConfigs, 3);

        parfor idxC = 1:nConfigs
            R = R_vec(idxC);
            Y = Y_vec(idxC);
            paramsList(idxC, :) = [R, 0, Y];

            % — 椭圆几何计算 / build ellipse loc & dims
            pre_n  = num_magnet(R);
            theta  = linspace(0,360, pre_n+1)'; theta(end) = [];
            z_low  = -base_z_location - (new_z+spacing)*ring + new_z*0.5;
            z_high =  base_z_location + (new_z+spacing)*ring - new_z*0.5;

            in  = [(R)*cosd(theta), (R)*sind(theta), repmat(z_low,  pre_n,1)];
            out = [(R)*cosd(theta), (R)*sind(theta), repmat(z_high, pre_n,1)];
            loc_circle = [in; out];
            planar = loc_circle(:,1:2);
            npts   = size(planar,1);
            P1 = zeros(npts,2);
            P2 = zeros(npts,2);
            % 计算交点
            for i = 1:npts
                ip1 = mod(i, npts) + 1;
                im1 = mod(i-2, npts) + 1;
                a = planar(i,1); b = planar(i,2);
                c = - (a*planar(i,1) + b*planar(i,2));
                a2 = planar(ip1,1); b2 = planar(ip1,2);
                c2 = - (a2*planar(ip1,1) + b2*planar(ip1,2));
                M1 = [a b; a2 b2]; v1 = [-c; -c2];
                P1(i,:) = (M1 \ v1)';
                a3 = planar(im1,1); b3 = planar(im1,2);
                c3 = - (a3*planar(im1,1) + b3*planar(im1,2));
                M2 = [a b; a3 b3]; v2 = [-c; -c3];
                P2(i,:) = (M2 \ v2)';
            end
            % 拉伸为椭圆
            P1_ell = [P1(:,1), P1(:,2)*ratio];
            P2_ell = [P2(:,1), P2(:,2)*ratio];
            dims_x = sqrt(sum((P2_ell - P1_ell).^2,2)) - 300*R/170/pre_n;
            centers = (P1_ell + P2_ell)/2;
            r_norm  = sqrt(sum(centers.^2,2));
            r_hat   = centers ./ [r_norm, r_norm];
            dirs0 = [
                0  0  1;0 1 1;
                1  0  0;
            ];
            dirs0 = dirs0 ./ vecnorm(dirs0,2,2) * 100;
            dirs0(end+1,:) = [0 0 0];
            rfps=4;
            
            % ——— 主体流程（保持不变） ———
            Y_dimension = Y * ones(size(dims_x));
            loc_xy      = centers + (Y_dimension/2) .* r_hat;      
            loc_io = [ ...
              loc_xy(1:pre_n,   :), repmat(z_low,  pre_n,1); 
              loc_xy(pre_n+1:end,:), repmat(z_high,pre_n,1) ...
            ];
            dims = [ dims_x, Y_dimension, repmat(z_dimension, size(loc_io,1),1) ];
            heading = atan2d(loc_io(:,2), loc_io(:,1)) + 90;
            heading(pre_n+1:end) = heading(pre_n+1:end) + 180;
            heading = mod(heading, 360);
            ang_io = [heading,zeros(size(loc_io,1),2)];
            
            % ——— 2) 预先计算第 1 个磁铁的 firstVals ———
            theta = -mod( atan2(r_hat(1,2), r_hat(1,1)), 2*pi );   
            R1 = [ cos(theta+pi/2), -sin(theta+pi/2),  0;
                   sin(theta+pi/2),  cos(theta+pi/2),  0;
                         0    ,        0   ,  1];
            
            mt1 = MagTetris().AssignCuboid(...
                loc_io(1,:), ang_io(1,:), repmat(1.43,1,1), dims(1,:));
            firstVals = zeros(rfps,1);
            for k = 1:rfps
                p = (R1 * dirs0(k,:)')';
                [~,~, firstVals(k)] = mt1.Field2D(p(1), p(3), p(2), 'x', 1);
            end
            % ——— 3) 只更新前半段，后半段复制 ———
            half_n = size(dims,1)/2;
            for i = 2:half_n
                Yi      = dims(i,2);
                bestY   = Yi;
                theta_i = mod( atan2(r_hat(i,2), r_hat(i,1)), 2*pi );
                
                if theta_i < 0
                    theta_i = theta_i + 2*pi;
                end
                theta_i=-theta_i;
                Ri      = [ ...
                    cos(theta_i+pi/2), -sin(theta_i+pi/2),  0; 
                    sin(theta_i+pi/2),  cos(theta_i+pi/2),  0; 
                             0   ,           0   ,  1 ...
                ];
                % 计算初始 err（注意 loc_i 拼 3 维）
                Yc = bestY;
                xy_i = centers(i,:) + (Yc/2)*r_hat(i,:);
                zi   = (i<=pre_n)*z_low + (i>pre_n)*z_high;
                loc_i    = [xy_i, zi];
                headingi = atan2d(xy_i(2),xy_i(1)) + 90 + (i>pre_n)*180;
                ang_i    = [mod(headingi,360), 0, 0];
                dim_i    = [dims_x(i), Yc, z_dimension];
                mt_i     = MagTetris().AssignCuboid(loc_i, ang_i, repmat(1.43,1,1), dim_i);
                vals_i   = zeros(rfps,1);      
                for k = 1:rfps
                    pk = (Ri * dirs0(k,:)')';
                    [~,~, vals_i(k)] = mt_i.Field2D(pk(1), pk(3), pk(2), 'x', 1);
                    
                end
                bestErr = sum(abs(vals_i - firstVals));
                vals_i_initial = vals_i;  % 在你原代码的这行下面加
                % 穷尽所有 y
                for y = Yi-1 : -1 : 0
                    % 计算 err
                    xy_i   = centers(i,:) + (y/2)*r_hat(i,:);
                    zi     = (i<=pre_n)*z_low + (i>pre_n)*z_high;
                    loc_i  = [xy_i, zi];
                    headingi = atan2d(xy_i(2),xy_i(1)) + 90 + (i>pre_n)*180;
                    ang_i  = [mod(headingi,360), 0, 0];
                    dim_i  = [dims_x(i), y, z_dimension];
                    mt_i   = MagTetris().AssignCuboid(loc_i, ang_i, repmat(1.43,1,1), dim_i);
            
                    vals_i = zeros(rfps,1);
                    for k = 1:rfps
                        pk = (Ri * dirs0(k,:)')';
                        [~,~, vals_i(k)] = mt_i.Field2D(pk(1), pk(3), pk(2), 'x', 1);
                    end
                    err = sum(abs(vals_i - firstVals));
                    % 更新最优
                    if err < bestErr
                        bestErr = err;
                        bestY   = y;
                    end
                end
                Y_dimension(i) = bestY;
               
            end

            % 后半段镜像
            Y_dimension(half_n+1:end) = Y_dimension(1:half_n);
            
            % ——— 4) 最终更新 loc_io, dims, ang_io ———
            loc_xy = centers + (Y_dimension/2) .* r_hat;      
            loc_io = [ ...
              loc_xy(1:pre_n,   :), repmat(z_low,  pre_n,1); 
              loc_xy(pre_n+1:end,:), repmat(z_high,pre_n,1) ...
            ];
            dims = [ dims_x, Y_dimension, repmat(z_dimension, size(loc_io,1),1) ];
            heading = atan2d(loc_io(:,2), loc_io(:,1)) + 90;
            heading(pre_n+1:end) = heading(pre_n+1:end) + 180;
            heading = mod(heading, 360);
            ang_io = [heading,zeros(size(loc_io,1),2)];


            % 计算场 sliceAccumulate
            mt = MagTetris();
            mt = mt.AssignCuboid(loc_io, ang_io, repmat(1.43, size(loc_io,1),1), dims);
            slice_accum = [];
            y_steps = 0:5:100;
            for s = 1:length(y_steps)
                yy = y_steps(s);
                r_xy_max = sqrt((radius_sphere^2 - yy^2)/2);
                xg = 0:5:r_xy_max;
                zg = 0:5:r_xy_max;
                [~,~,Bz_slice] = mt.Field2D(xg, zg, yy, 'x', 1);
                mask = dist2grid(xg, zg) > radius_sphere;
                Bz_slice(mask) = NaN;
                slice_accum = [slice_accum; Bz_slice(:)*1000];
            end
            tmpFields(idxC,:) = slice_accum;
        end

        validCols = ~any(isnan(tmpFields),1);
        allFields{ring} = tmpFields(:, validCols);
        allParams{ring} = paramsList;
        waitbar(ring/ring_number, hBuild);
    end
    close(hBuild);

    %% — 运行 GA / run GA
    nvars  = ring_number;
    lb     = ones(1,nvars);
    ub     = cellfun(@(C) size(C,1), allParams);
    intcon = 1:nvars;
    options = optimoptions('ga','UseParallel',true,'Display','off', ...
               'PopulationSize',25000,'MaxGenerations',250,'CrossoverFraction',0.45, ...
               'EliteCount',round(25000*0.10));
    fun = @(x) gaObjective(x, allFields);
    [x_opt, fval] = ga(fun, nvars, [],[],[],[], lb, ub, [], intcon, options);

    best_params_new = zeros(ring_number,3);
    for ring = 1:ring_number
        best_params_new(ring,:) = allParams{ring}(x_opt(ring),:);
    end

    %% — 构建最终几何 & 计算 & 输出
    loc_all = []; ang_all = []; dims_all = [];
    for ring = 1:ring_number
        R = best_params_new(ring,1);
        Y = best_params_new(ring,3);
        pre_n = num_magnet(R);
        theta = linspace(0,360,pre_n+1)'; theta(end)=[];
        z_low  = -base_z_location - (new_z+spacing)*ring + new_z*0.5;
        z_high =  base_z_location + (new_z+spacing)*ring - new_z*0.5;
        in  = [(R)*cosd(theta),(R)*sind(theta), repmat(z_low, pre_n,1)];
        out = [(R)*cosd(theta),(R)*sind(theta), repmat(z_high,pre_n,1)];
        loc_circle = [in; out];
        planar = loc_circle(:,1:2);
        npts   = size(planar,1);
        P1 = zeros(npts,2); P2 = zeros(npts,2);
        for i = 1:npts
            ip1 = mod(i, npts) + 1; im1 = mod(i-2, npts) + 1;
            a = planar(i,1); b = planar(i,2); c = - (a*planar(i,1) + b*planar(i,2));
            a2 = planar(ip1,1); b2 = planar(ip1,2); c2 = - (a2*planar(ip1,1) + b2*planar(ip1,2));
            M1=[a b;a2 b2]; v1=[-c; -c2]; P1(i,:)=(M1\v1)';
            a3=planar(im1,1); b3=planar(im1,2); c3=-(a3*planar(im1,1)+b3*planar(im1,2));
            M2=[a b;a3 b3]; v2=[-c;-c3]; P2(i,:)=(M2\v2)';
        end
        P1_ell=[P1(:,1),P1(:,2)*ratio]; P2_ell=[P2(:,1),P2(:,2)*ratio];
        dims_x=sqrt(sum((P2_ell-P1_ell).^2,2))-300*R/170/pre_n;
        centers=(P1_ell+P2_ell)/2; r_norm=sqrt(sum(centers.^2,2)); r_hat=centers./[r_norm,r_norm];
        dirs0 = [
            0  0  1;0 1 1;
            1  0  0;
        ];
        dirs0 = dirs0 ./ vecnorm(dirs0,2,2) * 100;
        dirs0(end+1,:) = [0 0 0];
        rfps=4;
        
        % ——— 主体流程（保持不变） ———
        Y_dimension = Y * ones(size(dims_x));
        loc_xy      = centers + (Y_dimension/2) .* r_hat;      
        loc_io = [ ...
          loc_xy(1:pre_n,   :), repmat(z_low,  pre_n,1); 
          loc_xy(pre_n+1:end,:), repmat(z_high,pre_n,1) ...
        ];
        dims = [ dims_x, Y_dimension, repmat(z_dimension, size(loc_io,1),1) ];
        heading = atan2d(loc_io(:,2), loc_io(:,1)) + 90;
        heading(pre_n+1:end) = heading(pre_n+1:end) + 180;
        heading = mod(heading, 360);
        ang_io = [heading,zeros(size(loc_io,1),2)];
        
        % ——— 2) 预先计算第 1 个磁铁的 firstVals ———
        theta = -mod( atan2(r_hat(1,2), r_hat(1,1)), 2*pi );   
        R1 = [ cos(theta+pi/2), -sin(theta+pi/2),  0;
               sin(theta+pi/2),  cos(theta+pi/2),  0;
                     0    ,        0   ,  1];
        
        mt1 = MagTetris().AssignCuboid(...
            loc_io(1,:), ang_io(1,:), repmat(1.43,1,1), dims(1,:));
        firstVals = zeros(rfps,1);
        for k = 1:rfps
            p = (R1 * dirs0(k,:)')';
            [~,~, firstVals(k)] = mt1.Field2D(p(1), p(3), p(2), 'x', 1);
        end
        % ——— 3) 只更新前半段，后半段复制 ———
        half_n = size(dims,1)/2;
        for i = 2:half_n
            Yi      = dims(i,2);
            bestY   = Yi;
            theta_i = mod( atan2(r_hat(i,2), r_hat(i,1)), 2*pi );
            
            if theta_i < 0
                theta_i = theta_i + 2*pi;
            end
            theta_i=-theta_i;
            Ri      = [ ...
                cos(theta_i+pi/2), -sin(theta_i+pi/2),  0; 
                sin(theta_i+pi/2),  cos(theta_i+pi/2),  0; 
                         0   ,           0   ,  1 ...
            ];
            % 计算初始 err（注意 loc_i 拼 3 维）
            Yc = bestY;
            xy_i = centers(i,:) + (Yc/2)*r_hat(i,:);
            zi   = (i<=pre_n)*z_low + (i>pre_n)*z_high;
            loc_i    = [xy_i, zi];
            headingi = atan2d(xy_i(2),xy_i(1)) + 90 + (i>pre_n)*180;
            ang_i    = [mod(headingi,360), 0, 0];
            dim_i    = [dims_x(i), Yc, z_dimension];
            mt_i     = MagTetris().AssignCuboid(loc_i, ang_i, repmat(1.43,1,1), dim_i);
            vals_i   = zeros(rfps,1);      
            for k = 1:rfps
                pk = (Ri * dirs0(k,:)')';
                [~,~, vals_i(k)] = mt_i.Field2D(pk(1), pk(3), pk(2), 'x', 1);
                
            end
            bestErr = sum(abs(vals_i - firstVals));
            vals_i_initial = vals_i;  % 在你原代码的这行下面加
            % 穷尽所有 y
            for y = Yi-1 : -1 : 0
                % 计算 err
                xy_i   = centers(i,:) + (y/2)*r_hat(i,:);
                zi     = (i<=pre_n)*z_low + (i>pre_n)*z_high;
                loc_i  = [xy_i, zi];
                headingi = atan2d(xy_i(2),xy_i(1)) + 90 + (i>pre_n)*180;
                ang_i  = [mod(headingi,360), 0, 0];
                dim_i  = [dims_x(i), y, z_dimension];
                mt_i   = MagTetris().AssignCuboid(loc_i, ang_i, repmat(1.43,1,1), dim_i);
        
                vals_i = zeros(rfps,1);
                for k = 1:rfps
                    pk = (Ri * dirs0(k,:)')';
                    [~,~, vals_i(k)] = mt_i.Field2D(pk(1), pk(3), pk(2), 'x', 1);
                end
                err = sum(abs(vals_i - firstVals));
                % 更新最优
                if err < bestErr
                    bestErr = err;
                    bestY   = y;
                end
            end
            Y_dimension(i) = bestY;
           
        end

        % 后半段镜像
        Y_dimension(half_n+1:end) = Y_dimension(1:half_n);
        
        % ——— 4) 最终更新 loc_io, dims, ang_io ———
        loc_xy = centers + (Y_dimension/2) .* r_hat;      
        loc_io = [ ...
          loc_xy(1:pre_n,   :), repmat(z_low,  pre_n,1); 
          loc_xy(pre_n+1:end,:), repmat(z_high,pre_n,1) ...
        ];
        dims = [ dims_x, Y_dimension, repmat(z_dimension, size(loc_io,1),1) ];
        heading = atan2d(loc_io(:,2), loc_io(:,1)) + 90;
        heading(pre_n+1:end) = heading(pre_n+1:end) + 180;
        heading = mod(heading, 360);
        ang_io = [heading,zeros(size(loc_io,1),2)];

        loc_all=[loc_all; loc_io]; ang_all=[ang_all; ang_io]; dims_all=[dims_all; dims];
    end
    mt=MagTetris(); mt=mt.AssignCuboid(loc_all, ang_all, repmat(1.43,size(loc_all,1),1), dims_all);
    slice_accum=[]; y_steps=0:5:100;
    for s=1:length(y_steps)
        yy=y_steps(s); r_xy_max=sqrt((radius_sphere^2-yy^2)/2);
        xg=0:5:r_xy_max; zg=0:5:r_xy_max;
        [~,~,Bz_slice]=mt.Field2D(xg,zg,yy,'x',1);
        mask=dist2grid(xg,zg)>radius_sphere; Bz_slice(mask)=NaN;
        slice_accum=[slice_accum; Bz_slice(:)*1000];
    end
    Bz=slice_accum;
    meanBz=nanmean(Bz(:)); deltaBz=nanmax(Bz(:))-nanmin(Bz(:));
    fprintf('Run %d → δ/mean = %.4f, mean = %.4f mT\n', runID, deltaBz/meanBz*1e6, meanBz);
    fprintf('Weight = %.1f kg\n', mt.Weight());
    
    % 存储结果
    eval(sprintf('loc_all_run%d = loc_all;', runID));
    eval(sprintf('ang_all_run%d = ang_all;', runID));
    eval(sprintf('dims_all_run%d = dims_all;', runID));
    eval(sprintf('Bz_run%d = Bz;', runID));
    eval(sprintf('param%d = best_params_new;', runID));
end

%% — GA 目标函数
function f = gaObjective(x, allFields)
    comb = zeros(1, size(allFields{1},2));
    for k=1:numel(allFields)
        idx = round(x(k)); comb = comb + allFields{k}(idx,:);
    end
    m=mean(comb);
    if m>140 && m<160
        f=(max(comb)-min(comb))/m*1e6;
    else
        f=inf;
    end
end

%% — Helpers
function D=dist2grid(xg,zg)
    [X,Z]=meshgrid(xg,zg);
    D=sqrt(X.^2+Z.^2);
end

function n=num_magnet(radius)
    side=12; n_exact=pi/atan(side/(2*radius));
    n=floor(n_exact);
end
