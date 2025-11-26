orig_z_dimension = z_dimension;
ring_number = 8;

for runID = 1:size(best_param_matrix,1)
    fprintf('=== Optimization Run %d ===\n', runID);
    new_z_dimension = orig_z_dimension/2;
    % — 1）根据 best_param_matrix 的第 runID 行构造 4×3 best_params
    best_params = reshape(best_param_matrix(runID,:), 3, 4)';  % 4 rows, 3 cols
    % — 2）扩展为 8×3 的 param_center
    param_center = repelem(best_params, 2, 1);  % 每行复制两次
    
    %% — 定义搜索范围：±20，步长1 / define search ranges ±20 step1
    radii_ranges_all = cell(ring_number,1);
    y_ranges_all     = cell(ring_number,1);
    for ring = 1:ring_number
        R0 = param_center(ring,1);
        Y0 = param_center(ring,3);
        radii_ranges_all{ring} = (R0-20):(R0+20);
        y_ranges_all{ring}     = max(0, Y0-20):(Y0+20);
    end

    %% — 并行构建 allFields & allParams / Parallel build
    [xg, zg] = deal(0:5:radius_sphere, 0:5:radius_sphere);
    gridLen   = numel(xg) * numel(zg);
    allFields = cell(ring_number,1);
    allParams = cell(ring_number,1);
    hBuild    = waitbar(0,'Building allFields & allParams...');

    for ring = 1:ring_number
        R_list = radii_ranges_all{ring};
        Y_list = y_ranges_all{ring};
        [R_mesh, Y_mesh] = meshgrid(R_list, Y_list);
        R_vec = R_mesh(:);
        Y_vec = Y_mesh(:);
        nConfigs = numel(R_vec);

        tmpFields  = nan(nConfigs, gridLen);
        paramsList = nan(nConfigs,3);

        parfor idxC = 1:nConfigs
            R = R_vec(idxC);
            Y = Y_vec(idxC);
            paramsList(idxC, :) = [R, 0, Y];

            % 构造几何 / build geometry
            pre_n = num_magnet(R);
            theta = linspace(0,360,pre_n+1)'; theta(end) = [];
            z_in  = -base_z_location - (new_z_dimension+spacing)*ring + 0.5*new_z_dimension;
            z_out =  base_z_location + (new_z_dimension+spacing)*ring - 0.5*new_z_dimension;
            in  = [(R+Y/2)*cosd(theta), (R+Y/2)*sind(theta), repmat(z_in,  pre_n,1)];
            out = [(R+Y/2)*cosd(theta), (R+Y/2)*sind(theta), repmat(z_out, pre_n,1)];
            loc = [in; out];
            ang = [[theta+90, zeros(pre_n,2)]; [theta-90, zeros(pre_n,2)]];
            dims = repmat([x_dimension, Y, new_z_dimension], 2*pre_n,1);

            % 计算 Bz / compute Bz
            mt = MagTetris();
            mt = mt.AssignCuboid(loc, ang, repmat(1.43, size(loc,1),1), dims);
            [~,~,Bz] = mt.Field2D(xg, zg, 0, 'x', 1);
            mask = dist2grid(xg, zg) > radius_sphere;
            Bz(mask) = NaN;
            Bz_mT = Bz * 1000;

            tmpFields(idxC, :) = Bz_mT(:)';  % flatten to row
        end

        validCols = ~any(isnan(tmpFields),1);
        allFields{ring} = tmpFields(:, validCols);
        allParams{ring} = paramsList;

        waitbar(ring/ring_number, hBuild);
    end
    close(hBuild);

    %% — 运行 GA 找 8 层最佳参数 / run GA
    nvars  = ring_number;
    lb     = ones(1, nvars);
    ub     = cellfun(@(P) size(P,1), allParams);
    intcon = 1:nvars;
    options = optimoptions('ga', 'Display','off', 'UseParallel',true, ...
                           'PopulationSize',25000, 'MaxGenerations',250, ...
                           'CrossoverFraction',0.45, 'EliteCount',round(25000*0.10), ...
                           'PlotFcn',{@gaplotbestf});

    fun = @(x) gaObjective(x, allFields);
    [x_opt, fval] = ga(fun, nvars, [], [], [], [], lb, ub, [], intcon, options);

    best_params_new = zeros(ring_number,3);
    for ring = 1:ring_number
        best_params_new(ring, :) = allParams{ring}(x_opt(ring), :);
    end

    %% — 一次性累积 8 层几何 & 计算场 & 输出 / build, compute & report
    loc_all  = [];
    ang_all  = [];
    dims_all = [];
    for ring = 1:ring_number
        R = best_params_new(ring,1);
        Y = best_params_new(ring,3);
        pre_n = num_magnet(R);
        theta = linspace(0,360,pre_n+1)'; theta(end) = [];

        z_in  = -base_z_location - (new_z_dimension+spacing)*ring + 0.5*new_z_dimension;
        z_out =  base_z_location + (new_z_dimension+spacing)*ring - 0.5*new_z_dimension;

        in  = [(R+Y/2)*cosd(theta), (R+Y/2)*sind(theta), repmat(z_in,  pre_n,1)];
        out = [(R+Y/2)*cosd(theta), (R+Y/2)*sind(theta), repmat(z_out, pre_n,1)];

        loc_all  = [loc_all; in; out];
        ang_all  = [ang_all; [theta+90, zeros(pre_n,2)]; [theta-90, zeros(pre_n,2)]];
        dims_all = [dims_all; repmat([x_dimension, Y, new_z_dimension], 2*pre_n,1)];
    end

    mt = MagTetris();
    mt = mt.AssignCuboid(loc_all, ang_all, repmat(1.43, size(loc_all,1),1), dims_all);
    [~,~,Bz] = mt.Field2D(xg, zg, 0, 'x', 1);
    Bz(dist2grid(xg, zg) > radius_sphere) = NaN;
    Bz = Bz * 1000;

    meanBz  = nanmean(Bz(:));
    deltaBz = nanmax(Bz(:)) - nanmin(Bz(:));
    fprintf('Run %d → δ/mean = %.4f, mean = %.4f mT\n', runID, deltaBz/meanBz*1e6, meanBz);
    fprintf('Weight = %.1f kg\n', mt.Weight());

    % — 存储本次运行的数据
    eval(sprintf('loc_all_run%d = loc_all;', runID));
    eval(sprintf('ang_all_run%d = ang_all;', runID));
    eval(sprintf('dims_all_run%d = dims_all;', runID));
    eval(sprintf('Bz_run%d = Bz;', runID));
    eval(sprintf('param%d= best_params_new;',runID));
end

%% — GA 目标函数 / GA objective function
function f = gaObjective(x, allFields)
    comb = zeros(1, size(allFields{1},2));
    for k = 1:numel(allFields)
        idx = round(x(k));
        comb = comb + allFields{k}(idx, :);
    end
    m = mean(comb);
    if m > 140 && m < 160
        f = (max(comb) - min(comb)) / m * 1e6;
    else
        f = inf;
    end
end

%% — 辅助函数 / Helpers
function D = dist2grid(xg, zg)
    [X,Z] = meshgrid(xg, zg);
    D = sqrt(X.^2 + Z.^2);
end

function n = num_magnet(radius)
    side    = 12;
    n_exact = pi / atan(side/(2*radius));
    n       = floor(n_exact) - floor(15*radius/135);
end
