%% 1) 加载 allBz.mat 和你的全场仿真结果 Bz_z
load('allBz.mat');
% 假设你已经有 Bz_z（来自一次性完整仿真）在 workspace 中

%% 2) 找到第一个非空 Bz 向量长度 M
M = [];
for ring = 1:numel(allBz)
    for ri = 1:numel(allBz{ring})
        cells = allBz{ring}{ri};
        if ~isempty(cells)
            for cfg = 1:numel(cells)
                if ~isempty(cells{cfg})
                    M = numel(cells{cfg});
                    break;
                end
            end
        end
        if ~isempty(M), break; end
    end
    if ~isempty(M), break; end
end
if isempty(M)
    error('allBz 中没有找到任何非空的 Bz 向量！');
end

%% 3) 初始化全真 mask，然后对每个 ring 求交集
mask = true(1, M);  % GA 用的那一套格点

for ring = 1:numel(allBz)
    fields_r = zeros(0, M);
    for ri = 1:numel(allBz{ring})
        BzCells = allBz{ring}{ri};
        if isempty(BzCells), continue; end
        for cfg = 1:numel(BzCells)
            fields_r(end+1, :) = BzCells{cfg}(:)';  %#ok<AGROW>
        end
    end
    % 剔除任何带 NaN 的列，并和当前 mask 取交集
    mask = mask & ~any(isnan(fields_r), 1);
end

%% 4) 在全场仿真结果上用这个 mask
flatBz  = Bz_z(:)';        % 展平成行向量
combSim = flatBz(mask);    % 只保留交集内的格点

%% 5) 计算并打印 homogeneity ratio
sim_ratio = (max(combSim) - min(combSim)) / mean(combSim);
fprintf('［交集 mask 全场仿真］ratio = %.4f\n', sim_ratio);
