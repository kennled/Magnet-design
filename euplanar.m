load('allBz.mat');  % 你的 Bz 数据
z_steps = 0:2:100;
dz = 5;

num_r = numel(radii_range);
num_d = numel(degree_range);
num_z = numel(z_steps);

% --- 预处理：把 allBz 转成 [z × R × D] 的数值矩阵 ---
Bz_mat = NaN(numel(allBz{1,1}), num_r, num_d);  % 自动取 Bz 长度为 num_z
for r_idx = 1:num_r
    for d_idx = 1:num_d
        Bz = allBz{r_idx, d_idx};
        if ~isempty(Bz)
            Bz_mat(:, r_idx, d_idx) = Bz(:);  % 直接使用整条曲线
        end
    end
end

% --- GA 设置 ---
fitnessFcn = @(x) bz_fitness(x, Bz_mat);  % 自定义函数
nvars = num_r;  % 每个 R 一个变量
lb = -1 * ones(1, num_r);  % -1 代表 skip
ub = (num_d-1) * ones(1, num_r);
IntCon = 1:num_r;

options = optimoptions('ga', ...
    'PopulationSize', 1000, ...         % 种群数量
    'MaxGenerations', 200, ...         % 最大迭代次数
    'CrossoverFraction', 0.5, ...      % 交叉比例（0.0 ~ 1.0）
    'Display', 'iter', ...
    'UseParallel', true);

[x_best, fval] = ga(fitnessFcn, nvars, [], [], [], [], lb, ub, [], IntCon, options);
function cost = bz_fitness(x, Bz_mat)
    x = round(x);  % 保证整数
    num_z = size(Bz_mat,1);
    total_Bz = zeros(num_z,1);
    for r = 1:length(x)
        d = x(r);
        if d >= 0  % -1 代表跳过
            total_Bz = total_Bz + Bz_mat(:, r, d+1);  % MATLAB 从1开始索引
        end
    end
    meanBz = mean(total_Bz);
    deltaBz = max(total_Bz) - min(total_Bz);
    if meanBz < 50
        cost = inf;  % 惩罚
    else
        cost = deltaBz / meanBz*1000000;
    end
end

