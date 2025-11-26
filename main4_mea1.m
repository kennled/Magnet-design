%% 6) 针对最后一代精英，提取 meanBz，计算 delta(Bz)/mean(Bz)，并筛选 & 排序
nElites = size(lastElites,1);
sumBz_cell     = cell(nElites,1);
mean_sumBz     = zeros(nElites,1);
delta_ratio    = zeros(nElites,1);

for ei = 1:nElites
    combo = lastElites(ei,:);         % 每个环选第 combo(r) 个 lowIdx
    rawLen = numel(results(1).rawBz{1});  % 假设每条 BzVec 长度一样
    sumBz  = zeros(rawLen,1 );
    
    for r = 1:numRings
        Bz_vec = results(r).rawBz{ combo(r) };
        sumBz  = sumBz + Bz_vec;
    end
    
    sumBz_cell{ei}  = sumBz;

    mean_sumBz(ei)  = mean(sumBz);
    delta_ratio(ei) = (max(sumBz)-min(sumBz)) / mean_sumBz(ei);
end

%% —— 过滤 & 排序，取出最小的 10 个 —— 
mask      = mean_sumBz >= 100;        % 只要 mean ≥ 140
validIdx  = find(mask);
[~, ord]  = sort(delta_ratio(mask));
sel       = validIdx(ord(1 : min(10, numel(ord))));

%% —— 输出结果 —— 
fprintf('No.\tmeanBz\t\tdelta/mean\n');
for i = sel'
    fprintf('%2d\t%8.2f\t%8.4f\n', i, mean_sumBz(i), delta_ratio(i));
end