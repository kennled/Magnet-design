load('allBz_extended.mat');  % 加载新的带z_dimension的Bz数据

z_steps = 0:2:100;
dz = 5;

num_r = numel(radii_range);
num_d = numel(degree_range);
num_zdim = numel(base_z_location);
num_z = numel(z_steps);

% --- 预处理：把 allBz 转成 [z × R × D × Zdim] 的数值矩阵 ---
Bz_mat = NaN(numel(allBz{1,1,1}), num_r, num_d, num_zdim);
for r_idx = 1:num_r
    for d_idx = 1:num_d
        for zdim_idx = 1:num_zdim
            Bz = allBz{r_idx, d_idx, zdim_idx};
            if ~isempty(Bz)
                Bz_mat(:, r_idx, d_idx, zdim_idx) = Bz(:); 
            end
        end
    end
end

% --- GA 设置 ---
fitnessFcn = @(x) bz_fitness(x, Bz_mat);
nvars = num_zdim;
lb = -1 * ones(1, num_zdim);
ub = (num_d - 1) * ones(1, num_zdim);  
IntCon = 1:num_zdim;

options = optimoptions('ga', ...
    'Display', 'iter', ...
    'UseParallel', true);

[x_best, fval] = ga(fitnessFcn, nvars, [], [], [], [], lb, ub, [], IntCon, options);

function cost = bz_fitness(x, Bz_mat)
    x = round(x);
    num_z = size(Bz_mat,1);
    total_Bz = zeros(num_z,1);
    num_r = size(Bz_mat,2);
    
    for zdim = 1:length(x)
        idx = x(zdim);
        if idx >= 0
            r    = mod(idx, num_r) + 1;   
            d    = floor(idx/num_r) + 1; 
            total_Bz = total_Bz + Bz_mat(:, r, d, zdim);
        end
    end

    meanBz = mean(total_Bz);
    deltaBz = max(total_Bz) - min(total_Bz);
    if meanBz < 80
        cost = inf;
    else
        cost = deltaBz / meanBz * 1e6;
    end
end
