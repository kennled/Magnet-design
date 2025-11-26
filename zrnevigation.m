%% visualize_minppm_heatmap.m
% 读取 allBz_extended.mat（只要求里面有 allBz）
% 输出：
% 1) 热力图：min ppm 对应角度（只显示 0–90°，其它红色 non-applicable）
% 2) 热力图：min ppm 数值（只显示“角度在 0–90°”的区域，其它红色 non-applicable）
% 3) 只对 z ∈ [100,120] & r ∈ [0,50] 且“最优角度在 0–90°”的 (r,z) 画
%    r_min / r_max / length / ppm vs degree (0–90°) 的多 subplot 大图

%% 0. Load data
dataFile = 'allBz_extended.mat';
S = load(dataFile);
allBz = S.allBz;

% allBz 维度：allBz(r_idx, degree_idx, z_loc_idx)
[numR, numDeg, numZloc] = size(allBz);

%% 1. Reconstruct geometry grids (要和构建脚本保持一致)
% 原 build_allBz_extended.m:
% block_size    = 6;
% R_values      = 0:6*sqrt(2):250;
% base_z_values = 100:6*sqrt(2):250;

block_size = 6;            % [mm]
y_dim      = block_size;   % y 方向尺寸

stepR   = 6*sqrt(2);       % radius / z 的步长
R_max   = 250;
R_values = 0:stepR:R_max;

% 如果之前截断导致长度不匹配，用 numR 修正
if numel(R_values) ~= numR
    R_values = 0:stepR:(numR-1)*stepR;
end

z_min          = 100;
base_z_values  = z_min + (0:numZloc-1) * stepR;

% 外圈半径（用作横坐标 r）
R_outer_values = R_values + y_dim/2;

%% 2. Sampling on the quarter-sphere (必须与 simulate_one_combo 一致)
degree_range_default = -175:5:180;
if numel(degree_range_default) ~= numDeg
    % 保险起见（一般不会走到）
    degree_range = linspace(-175, 180, numDeg);
else
    degree_range = degree_range_default;
end

radius_sphere = 100;          % [mm] 采样球半径
z_steps       = 0:2:radius_sphere;
numZ          = numel(z_steps);

% 每个 z 切片上采样点数（要和 simulate_one_combo 中的逻辑一致）
counts = zeros(1, numZ);
for s = 1:numZ
    zz = z_steps(s);
    r_circle_sq = radius_sphere^2 - zz^2;
    if r_circle_sq <= 0
        counts(s) = 1;   % 球顶只有一个点
    else
        r_circle = sqrt(r_circle_sq);
        counts(s) = max(1, round(2*pi * r_circle / 5 / 4));
    end
end
cumCounts = [0, cumsum(counts)];

%% 3. 分配容器：行 = z_loc, 列 = r_idx
minPPM_map    = nan(numZloc, numR);   % 最小 ppm
anglePPM_map  = nan(numZloc, numR);   % 该最小 ppm 的角度
minPosR_all   = cell(numR, numZloc);  % 每个 (r,z) 的 r_min(θ)
maxPosR_all   = cell(numR, numZloc);  % 每个 (r,z) 的 r_max(θ)
lenPosR_all   = cell(numR, numZloc);  % 每个 (r,z) 的 length(θ)
ppm_all       = cell(numR, numZloc);  % 每个 (r,z) 的 ppm(θ)

%% 4. Loop over all (z_loc, r_idx) and compute min ppm & best angle
for z_loc_idx = 1:numZloc
    for r_idx = 1:numR

        % meanBz(d_idx, s): 该 (r,z_loc) 下，每个角度 d_idx、每个 z_step 的平均 Bz
        meanBz = nan(numDeg, numZ);

        for d_idx = 1:numDeg
            data = allBz{r_idx, d_idx, z_loc_idx};   % 1D 叠起来的所有采样点

            sliceBz = nan(1, numZ);
            for s = 1:numZ
                i0 = cumCounts(s)   + 1;
                i1 = cumCounts(s+1);
                i1 = min(i1, numel(data));

                if i0 <= i1
                    % 这一条 z 切片的平均 Bz
                    sliceBz(s) = mean(data(i0:i1));
                end
            end

            meanBz(d_idx, :) = sliceBz;
        end

        % 对每个角度 d_idx，把 meanBz(d_idx,:) 当作“半径 r(θ)”来算 ppm
        minPosR = nan(numDeg, 1);
        maxPosR = nan(numDeg, 1);
        lenPosR = nan(numDeg, 1);

        for d_idx = 1:numDeg
            rvals = meanBz(d_idx, :);                  % 这里把 Bz 当作“r”
            r_pos = rvals(rvals > 0 & ~isnan(rvals));  % 只看正值

            if ~isempty(r_pos)
                minPosR(d_idx) = min(r_pos);
                maxPosR(d_idx) = max(r_pos);
                lenPosR(d_idx) = maxPosR(d_idx) - minPosR(d_idx);
            end
        end

        den = (maxPosR + minPosR) / 2;
        ppm = (maxPosR - minPosR) ./ den;

        % 存下来，后面画曲线要用
        minPosR_all{r_idx, z_loc_idx} = minPosR;
        maxPosR_all{r_idx, z_loc_idx} = maxPosR;
        lenPosR_all{r_idx, z_loc_idx} = lenPosR;
        ppm_all{r_idx, z_loc_idx}     = ppm;

        valid = ~isnan(ppm) & ~isinf(ppm) & (den ~= 0) & (ppm > 0);

        if any(valid)
            [min_val, idx_in_valid] = min(ppm(valid));

            valid_idx = find(valid);
            best_idx  = valid_idx(idx_in_valid);

            minPPM_map(z_loc_idx, r_idx)   = min_val;
            anglePPM_map(z_loc_idx, r_idx) = degree_range(best_idx);
        end
    end
end

%% 5. Heatmap 1: angle of min ppm (只显示 0–90°，其它红色 non-applicable)

% 构造角度图：0–90° 保留角度值，其它标记为 100（映射到 colormap 最后一格 = 红色）
angle_plot = anglePPM_map;
invalid_angle = isnan(angle_plot) | angle_plot < 0 | angle_plot > 90;
angle_plot(invalid_angle) = 100;   % non-applicable 标记

figure('Name','Angle of min ppm (0–90° only)', ...
       'Units','normalized', 'Position',[0.05 0.1 0.6 0.7]);

imagesc(R_outer_values, base_z_values, angle_plot);
set(gca, 'YDir', 'normal');
xlabel('r = R_{out} (mm)');
ylabel('z (mm)');
title('Degree of minimum ppm (0–90^\circ, red = non-applicable)');

% 颜色范围：0–100，0–90 用正常色，100 = 红色
caxis([0 100]);
nCol = 256;
cmap = parula(nCol);
cmap(end, :) = [1 0 0];   % 最后一格：红色 = non-applicable
colormap(cmap);

hcb2 = colorbar;
hcb2.Label.String = 'Degree (^\circ)   (red = non-applicable)';

axis tight;

%% 6. Heatmap 2: minimum ppm（non-applicable 区域同样标红）

ppm_plot = minPPM_map;

% 跟角度一样：最优角度不在 0–90° 或 ppm 本身无效 -> non-applicable
invalid_ppm = invalid_angle | isnan(ppm_plot) | isinf(ppm_plot);

% 有效 ppm 的范围
valid_vals = ppm_plot(~invalid_ppm);
if isempty(valid_vals)
    warning('No valid ppm values found.');
    ppm_min = 0;
    ppm_max = 1;
else
    ppm_min = min(valid_vals);
    ppm_max = max(valid_vals);
end

% 让 non-applicable 对应到色条的最后一格
flag_val = ppm_max + max(eps, 0.05 * (ppm_max - ppm_min));
ppm_plot(invalid_ppm) = flag_val;

figure('Name','Min ppm heatmap (red = non-applicable)', ...
       'Units','normalized', 'Position',[0.35 0.1 0.6 0.7]);

imagesc(R_outer_values, base_z_values, ppm_plot);
set(gca, 'YDir', 'normal');
xlabel('r = R_{out} (mm)');
ylabel('z (mm)');
title('Minimum ppm over degree (red = non-applicable)');

caxis([ppm_min, flag_val]);
cmap2 = parula(nCol);
cmap2(end, :) = [1 0 0];  % non-applicable = 红色
colormap(cmap2);

hcb = colorbar;
hcb.Label.String = 'min ppm (valid), red = non-applicable';
axis tight;

%% 7. 曲线图：只画 z ∈ [100,120] & r ∈ [0,50] 且“最优角度在 0–90°”的 (r,z)

% 先找出 z、r 的索引范围
z_sel = find(base_z_values >= 100 & base_z_values <= 120);
r_sel = find(R_outer_values >= 0   & R_outer_values <= 50);

pairs = [];   % 每行一对 [z_loc_idx, r_idx]
for zi = z_sel(:)'
    for ri = r_sel(:)'
        if ~invalid_angle(zi, ri)
            pairs = [pairs; zi, ri]; %#ok<AGROW>
        end
    end
end

n_valid = size(pairs, 1);

if n_valid > 0
    figure('Name','r_{min}, r_{max}, length, ppm vs degree (0–90^\circ) in selected region', ...
           'Units','normalized', 'Position',[0.05 0.05 0.9 0.9]);

    nCols = ceil(sqrt(n_valid));
    nRows = ceil(n_valid / nCols);

    % 只取 0–90 的角度索引
    mask_deg_0_90 = (degree_range >= 0 & degree_range <= 90);
    deg_0_90 = degree_range(mask_deg_0_90);

    for k = 1:n_valid
        z_loc_idx = pairs(k, 1);
        r_idx     = pairs(k, 2);

        subplot(nRows, nCols, k);
        hold on;

        minPosR = minPosR_all{r_idx, z_loc_idx};
        maxPosR = maxPosR_all{r_idx, z_loc_idx};
        lenPosR = lenPosR_all{r_idx, z_loc_idx};
        ppm_vec = ppm_all{r_idx, z_loc_idx};

        rmin_plot    = minPosR(mask_deg_0_90);
        rmax_plot    = maxPosR(mask_deg_0_90);
        len_plot     = lenPosR(mask_deg_0_90);
        ppm_plot_deg = ppm_vec(mask_deg_0_90);

        % 左轴：r_min, r_max, length
        yyaxis left;
        h1 = plot(deg_0_90, rmin_plot, 'b-', 'LineWidth', 0.8);
        h2 = plot(deg_0_90, rmax_plot, 'r-', 'LineWidth', 0.8);
        h3 = plot(deg_0_90, len_plot,  'k-', 'LineWidth', 0.8);
        ylabel('r (mT)');

        % 右轴：ppm
        yyaxis right;
        h4 = plot(deg_0_90, ppm_plot_deg, 'm-', 'LineWidth', 0.8);
        ylabel('ppm');

        % 标出这对 (r,z) 的最优角度（一定在 0–90° 内）
        x_best = anglePPM_map(z_loc_idx, r_idx);
        if ~isnan(x_best)
            yyaxis left;
            y_all = [rmin_plot(:); rmax_plot(:); len_plot(:)];
            y_all = y_all(~isnan(y_all));
            if ~isempty(y_all)
                y_low  = min(y_all);
                y_high = max(y_all);
                plot([x_best x_best], [y_low y_high], 'r--', 'LineWidth', 1.0);
            end
        end

        xlabel('Degree (^\circ)');
        title(sprintf('z = %.1f mm, R_{out} = %.1f mm', ...
            base_z_values(z_loc_idx), R_outer_values(r_idx)));

        % 只在第一个 subplot 放 legend，避免太挤
        if k == 1
            yyaxis left;
            legend([h1 h2 h3 h4], ...
                {'r_{min}', 'r_{max}', 'length', 'ppm'}, ...
                'Location', 'bestoutside', 'FontSize', 7);
        end

        grid on;
        hold off;
    end
else
    warning('在 z∈[100,120], r∈[0,50] 范围内，没有任何 (r,z) 的最优角度落在 0–90°，无法生成曲线图。');
end

%% =====================================================================
%  8. 计算 applicable 格子绕一圈的总体积 (m^3)
%  - 使用前面已经算好的:
%       base_z_values      (1 x numZloc)
%       R_outer_values     (1 x numR)
%       stepR              (scalar, = 6*sqrt(2))
%       invalid_angle      (numZloc x numR, true = non-applicable)
% =====================================================================

% 体素尺寸 (mm)
dR = stepR;      % Δr
dZ = stepR;      % Δz

% 1) 全局所有 applicable 格子
app_mask_all = ~invalid_angle;   % true = 最优角度在 0–90°

% 找出所有 applicable 的 (z_idx, r_idx)
[z_idx_all, r_idx_all] = find(app_mask_all);

% 对应的半径 (mm)
r_all = R_outer_values(r_idx_all);

% 每个格子体积 (mm^3) ~ 2π r Δr Δz
V_mm3_all = sum( 2*pi * r_all .* dR .* dZ );

% 转成 m^3
V_m3_all = V_mm3_all * 1e-9;

fprintf('Total volume of ALL applicable cells (0–90 deg), revolved: %.6e m^3\n', V_m3_all);

%% 2) 只算 z ∈ [100,120], r ∈ [0,50] 的 applicable 格子

% z, r 的物理范围 (mm)
z_low  = 100;
z_high = 120;
r_low  = 0;
r_high = 50;

% 构造 ROI mask
[ZZ, RR] = ndgrid(base_z_values, R_outer_values);  % ZZ/ RR: (numZloc x numR)
roi_mask = (ZZ >= z_low & ZZ <= z_high & RR >= r_low & RR <= r_high);

% applicable 且在 ROI 内
app_mask_roi = app_mask_all & roi_mask;

[z_idx_roi, r_idx_roi] = find(app_mask_roi);
r_roi = R_outer_values(r_idx_roi);

V_mm3_roi = sum( 2*pi * r_roi .* dR .* dZ );
V_m3_roi  = V_mm3_roi * 1e-9;

fprintf('Total volume of applicable cells in ROI (z in [%g,%g], r in [%g,%g]): %.6e m^3\n', ...
    z_low, z_high, r_low, r_high, V_m3_roi);
