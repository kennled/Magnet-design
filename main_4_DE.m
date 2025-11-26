%% ————— 1) 计算所有 Ring 的低 1% 同质性 & 梯度 —————
load('allBz.mat');
radius_sphere = 100;
z_steps = 0:5:100;  % z 切片位置
numRings = numel(allBz);

% 预分配一个结构体数组保存结果
results = repmat( ...
    struct( ...
        'lowIdx',   [], ...    % 低 1% 同质性索引
        'meanBz',   {{}}, ...  % meanBz cell
        'gradBz',   {{}}, ...  % gradBz cell
        'rawBz',    {{}} ...   % 原始 Bz cell
    ), ...
    numRings, 1 ...
);

% 加载并展平成向量
R_all = []; a_all = []; b_all = []; h_all = []; ring_all = [];
for ring = 1:numRings
    C = allBz{ring};
    for i = 1:numel(C)
        E = C{i};
        for n = 1:numel(E.homogeneity)
            R_all(end+1)     = E.params{n}.R;
            a_all(end+1)     = E.params{n}.a_thick;
            b_all(end+1)     = E.params{n}.b_thick;
            h_all(end+1)     = E.homogeneity(n);
            ring_all(end+1)  = ring;
        end
    end
    
    % 找出低 1% 同质性的索引
    maskRing = (ring_all == ring);
    thr1 = prctile(h_all(maskRing), 2);
    results(ring).lowIdx = find(maskRing & (h_all <= thr1));
    
    % 对每个低 1% 配置计算 meanBz 和 gradBz
    C = allBz{ring};
    for k = 1:numel(results(ring).lowIdx)
        idx = results(ring).lowIdx(k);
        % 提取对应参数
        Rv = R_all(idx); av = a_all(idx); bv = b_all(idx);
        % 定位 struct 并重建 meanBz
        for i = 1:numel(C)
            E = C{i};
            for n = 1:numel(E.params)
                P = E.params{n};
                if P.R==Rv && P.a_thick==av && P.b_thick==bv
                    Bz_vec = E.Bz{n};
                    r_circle = sqrt(radius_sphere^2 - z_steps.^2);
                    M = max(1, round(pi * r_circle / 10));
                    meanBz = zeros(size(z_steps));
                    ptr = 1;
                    for s = 1:length(z_steps)
                        seg = Bz_vec(ptr : ptr+M(s)-1);
                        meanBz(s) = mean(seg);
                        ptr = ptr + M(s);
                    end
                    % 存储
                    results(ring).meanBz{k} = meanBz;
                    results(ring).gradBz{k} = gradient(meanBz, z_steps);
                    results(ring).rawBz{k} = Bz_vec; 
                end
            end
        end
    end
end

%% ————— 2) 绘制 Ring 1,4,8 的图像 —————
plotRings = [1, 4, 8];
for r = plotRings
    idxList = results(r).lowIdx;
    % 散点图
    figure;
    scatter3( ...
      R_all(idxList), a_all(idxList), b_all(idxList), ...
      50, h_all(idxList), 'filled' );
    colormap autumn; colorbar;
    xlabel('R (mm)'); ylabel('a\_thick (mm)'); zlabel('b\_thick (mm)');
    title(sprintf('Ring %d bottom 1%% homogeneity', r));
    grid on; axis tight;

    % 梯度曲线图
    figure; hold on;
    cmap = lines(numel(idxList));
    for j = 1:numel(idxList)
        plot(z_steps, results(r).gradBz{j}, 'LineWidth', 1.5, 'Color', cmap(j,:));
    end
    xlabel('z (mm)'); ylabel('dB_z/dz (mT/mm)');
    title(sprintf('Ring %d gradient', r));
    legend(arrayfun(@(k) sprintf('cfg #%d', k), 1:numel(idxList), 'UniformOutput',false), ...
           'Location','best');
    grid on; hold off;
end

z_steps = 0:5:100;
%% —— 差分进化（DE）优化示例 / DE Optimization Example —— 
% 假设你已经有变量：results, z_steps, numCfg, numRings
% 假定 computeFitness 已经定义（见下方）

% 参数设置 / Parameters
popSize = 200;        % 种群大小 / population size
F       = 0.8;        % 变异缩放因子 / mutation factor
CR      = 0.9;        % 交叉概率 / crossover probability
maxGen  = 150;        % 最大迭代代数 / max generations

% 变量区间 / bounds
lb = ones(1, numRings);   % 下界：全 1
ub = numCfg;              % 上界：每个环可选配置数量

% 初始化种群 / initialize population
pop = zeros(popSize, numRings);
for i = 1:popSize
    pop(i,:) = arrayfun(@(r) randi([lb(r), ub(r)]), 1:numRings);
end

% 初始适应度 / initial fitness
fitness = zeros(popSize,1);
for i = 1:popSize
    fitness(i) = computeFitness(pop(i,:), results, z_steps);
end

% DE 主循环 / DE main loop
for gen = 1:maxGen
    for i = 1:popSize
        % 1) 选取三个不同个体 / pick r1,r2,r3 ≠ i
        ids = randperm(popSize);
        ids(ids==i) = [];
        r1 = ids(1); r2 = ids(2); r3 = ids(3);
        
        % 2) 变异 / mutation
        mutant = pop(r1,:) + F * (pop(r2,:) - pop(r3,:));
        mutant = round(mutant);                              % 整数化 / integer
        mutant = max(lb, min(ub, mutant));                   % 边界约束 / bound

        % 3) 交叉 / crossover
        trial = pop(i,:);
        jrand = randi(numRings);
        for j = 1:numRings
            if rand <= CR || j == jrand
                trial(j) = mutant(j);
            end
        end

        % 4) 选择 / selection
        f_trial = computeFitness(trial, results, z_steps);
        if f_trial < fitness(i)
            pop(i,:)   = trial;
            fitness(i) = f_trial;
        end
    end
    
    % （可选）显示每代最佳 / display best each generation
    [bestF, bestIdx] = min(fitness);
    fprintf('Gen %3d | Best fitness = %.4f\n', gen, bestF);
end

% 输出最终结果 / final best
[bestF, bestIdx] = min(fitness);
bestSol = pop(bestIdx,:);
fprintf('\n最佳适应度 Best fitness: %.4f\n', bestF);
fprintf('最佳组合 Best solution: [%s]\n', num2str(bestSol));

%% —— 辅助函数 computeFitness —— 
function score = computeFitness(x, results, z_steps)
    % x: 1×numRings 整数向量，表示每个 Ring 的配置编号
    sumGrad = zeros(size(z_steps));
    % 假定所有 rawBz 向量等长
    rawLen  = numel(results(1).rawBz{1});
    sumBz   = zeros(rawLen,1);
    for r = 1:length(x)
        sumGrad = sumGrad + results(r).gradBz{x(r)};  % 梯度叠加
        sumBz   = sumBz   + results(r).rawBz{x(r)};   % 原始 Bz 叠加
    end
    if mean(sumBz) > 50
        score = (max(sumBz)-min(sumBz)) / mean(sumBz);  % L2 范数 / L2 norm
    else
        score = Inf;
    end
end
