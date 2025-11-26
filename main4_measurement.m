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

%% 假设你已经有了 results(r).gradBz{k}，其中 gradBz{k} 是 1×N 向量
z_steps = 0:5:100;

% 1) 准备每个 Ring 可选配置数量
numRings = 8;
numCfg = zeros(1,numRings);
for r = 1:numRings
    numCfg(r) = numel(results(r).gradBz);
end

% 2) 定义适应度函数：取 8 个配置（一个 per ring），
%    把它们的 gradBz 相加后，和零向量的距离（L2 范数）越小越好。
fitness = @(x) computeFitness(x, results, z_steps);

% 3) GA 参数
IntCon = 1:numRings;                 % 全部变量都是整数
lb = ones(1,numRings);               % 下界都是 1
ub = numCfg;                         % 上界：每个 ring 的配置数
opts = optimoptions('ga', ...
    'PopulationSize',100000, ...
    'MaxGenerations',100, ...
    'CrossoverFraction',0.5, ...
    'EliteCount',round(0.5*10000), ...
    'UseParallel',true, ...
    'PlotFcn',{@gaplotbestf,@gaplotbestindiv} ...  % <— add this!
);

% 运行 GA，并收集所有输出
[nx, fval, exitflag, output, population, scores] = ga( ...
    fitness, numRings, [],[],[],[], lb, ub, [], IntCon, opts);

% 从 scores 中排序，取前 EliteCount 个最小值
eliteCount = opts.EliteCount;  
[sortedScores, idx] = sort(scores);
lastElites = population(idx(1:eliteCount), :);  % 精英向量
lastEliteScores = sortedScores(1:eliteCount);

%% --- 辅助函数：计算适应度 ---
function score = computeFitness(x, results, z_steps)
    % x 是长度 8 的整数向量，每个元素是对应 ring 的配置号
    sumGrad = zeros(size(z_steps));
    sumBz  = zeros(507,1 );
    for r = 1:length(x)
        sumGrad = sumGrad + results(r).gradBz{x(r)};
        Bz_vec = results(r).rawBz{ x(r) };
        sumBz  = sumBz + Bz_vec;
    end
    if mean(sumBz)>50
        score = (max(sumBz)-min(sumBz)) / mean(sumBz);
    else
        score= Inf;
    end
end

