%% =====================================================================
%% Visualization of allBz_extended  (多半径 + 不挤版)
%%  - 列: 不同半径 R_out（左小右大）
%%  - 行: 不同 base_z（上大下小）
%%  - 加入 z / R 抽样 + 分页，避免 subplot 太挤
%% =====================================================================

%% ------------------- 0. 加载数据 -------------------
if ~exist('allBz','var')
    S = load('allBz_extended.mat');   % 建议保存时包含 R_values, base_z_values, y_dim
    allBz = S.allBz;

    if isfield(S,'R_values'),      R_values      = S.R_values;      end
    if isfield(S,'base_z_values'), base_z_values = S.base_z_values; end
    if isfield(S,'y_dim'),         y_dim         = S.y_dim;         end
end

%% ------------------- 1. 基本参数 -------------------
degree_range  = -175:5:180;     % 旋转角度 sweep
radius_sphere = 100;            % [mm] 采样球半径
z_steps       = 0:2:radius_sphere;

numDeg             = numel(degree_range);
[numR, ~, numZloc] = size(allBz);   % 1: radius index, 3: z_location index
numZ               = numel(z_steps);

% 如果没存 base_z_values，就用索引代替
if ~exist('base_z_values','var') || numel(base_z_values) ~= numZloc
    base_z_values = 1:numZloc;
end

% 如果有 R_values + y_dim，则算外圈半径 R_out；否则用索引代替
if exist('R_values','var') && exist('y_dim','var') && numel(R_values) == numR
    R_outer_values = R_values + y_dim/2;
else
    R_outer_values = 1:numR;
end

% 每个 z 切片对应采样点数（要和 simulate_one_combo 相同）
counts = arrayfun(@(zz) ...
    max(1, round(2*pi*sqrt(max(radius_sphere^2 - zz^2, 0))/5/4)), ...
    z_steps);
cumCounts = [0, cumsum(counts)];

% 角度 colormap
cmap   = jet(numDeg);
minDeg = min(degree_range);
maxDeg = max(degree_range);

% 行顺序：上大下小
order_z = numZloc:-1:1;

%% ------------------- 2. 抽样 + 分页参数 -------------------
% 自己可以改：
stepZ       = 2;   % 每隔多少个 z 取一个 (1=全取, 2=取一半, 3=取三分之一...)
stepR       = 1;   % 半径太多的话也可以>1
rows_per_fig = 4;  % 每张 figure 最多显示几行 z (建议 3~5)

% 实际用于绘图的 z / r 索引
z_idx_list_full = order_z;                  % 全部 z，从大到小
z_idx_list      = z_idx_list_full(1:stepZ:end);
r_idx_list      = 1:stepR:numR;

nRows_total = numel(z_idx_list);            % 总共多少行要画
nCols       = numel(r_idx_list);            % 每行多少列（半径个数）

% 分成多个 figure，每个最多 rows_per_fig 行
num_row_blocks = ceil(nRows_total / rows_per_fig);


%% =====================================================================
%% 3. 图一：3D “极坐标”视角，只画 meanBz>0
%% =====================================================================
for blk = 1:num_row_blocks
    row_start = (blk-1)*rows_per_fig + 1;
    row_end   = min(blk*rows_per_fig, nRows_total);
    row_idx_in_block = row_start:row_end;
    nRows_fig = numel(row_idx_in_block);

    figure('Units','normalized','Position',[0 0 1 1]);
    colormap(cmap);

    for ii = 1:nRows_fig
        row_global = row_idx_in_block(ii);
        z_loc_idx  = z_idx_list(row_global);
        z_base     = base_z_values(z_loc_idx);

        for jj = 1:nCols
            r_idx = r_idx_list(jj);
            R_out = R_outer_values(r_idx);

            ax = subplot(nRows_fig, nCols, (ii-1)*nCols + jj);
            hold(ax, 'on');

            % 计算 meanBz(d_idx, s)
            meanBz = zeros(numDeg, numZ);
            for d_idx = 1:numDeg
                data = allBz{r_idx, d_idx, z_loc_idx};

                for s = 1:numZ
                    i0 = cumCounts(s)   + 1;
                    i1 = cumCounts(s+1);
                    i1 = min(i1, numel(data));

                    if i0 <= i1
                        meanBz(d_idx, s) = mean(data(i0:i1));
                    else
                        meanBz(d_idx, s) = NaN;
                    end
                end
            end

            % 画 meanBz>0 的 3D 曲线
            for d_idx = 1:numDeg
                theta = deg2rad(degree_range(d_idx));
                rvals = meanBz(d_idx, :);
                zvals = z_steps;

                mask = (rvals > 0);
                if ~any(mask), continue; end

                x = rvals(mask) .* cos(theta);
                y = rvals(mask) .* sin(theta);
                z = zvals(mask);

                plot3(ax, x, y, z, 'Color', cmap(d_idx, :), 'LineWidth', 1.0);
            end

            xlabel(ax, 'X = r·cosθ (mT)');
            ylabel(ax, 'Y = r·sinθ (mT)');
            zlabel(ax, 'Z (mm)');
            title(ax, sprintf('3D: z = %.0f mm, R_{out} = %.1f mm', ...
                              z_base, R_out));
            grid(ax, 'on');
            view(ax, 45, 30);
            caxis(ax, [minDeg, maxDeg]);

            hold(ax, 'off');
        end
    end

    hcb = colorbar;
    hcb.Label.String = 'Rotation Degree (°)';
    hcb.Ticks        = -180:60:180;
end


%% =====================================================================
%% 4. 图二：z–Bz 曲线 + 预计算 r_min / r_max / length
%% =====================================================================
% 预分配（只存用到的 r/z 组合）
minPosR_all = cell(numR, numZloc);
maxPosR_all = cell(numR, numZloc);
lenPosR_all = cell(numR, numZloc);
positive_only_info = cell(numR, numZloc);

for blk = 1:num_row_blocks
    row_start = (blk-1)*rows_per_fig + 1;
    row_end   = min(blk*rows_per_fig, nRows_total);
    row_idx_in_block = row_start:row_end;
    nRows_fig = numel(row_idx_in_block);

    figure('Units','normalized','Position',[0 0 1 1]);
    colormap(cmap);

    for ii = 1:nRows_fig
        row_global = row_idx_in_block(ii);
        z_loc_idx  = z_idx_list(row_global);
        z_base     = base_z_values(z_loc_idx);

        for jj = 1:nCols
            r_idx = r_idx_list(jj);
            R_out = R_outer_values(r_idx);

            ax = subplot(nRows_fig, nCols, (ii-1)*nCols + jj);
            hold(ax, 'on');

            meanBz = zeros(numDeg, numZ);

            for d_idx = 1:numDeg
                data = allBz{r_idx, d_idx, z_loc_idx};
                sliceBz = zeros(numZ, 1);

                for s = 1:numZ
                    i0 = cumCounts(s)   + 1;
                    i1 = cumCounts(s+1);
                    i1 = min(i1, numel(data));

                    if i0 <= i1
                        sliceBz(s) = mean(data(i0:i1));
                    else
                        sliceBz(s) = NaN;
                    end
                end

                meanBz(d_idx, :) = sliceBz;

                % 角度映射到 colormap
                t = (degree_range(d_idx) - minDeg) / (maxDeg - minDeg);
                color = interp1(linspace(0,1,size(cmap,1)), cmap, t);

                plot(ax, z_steps, sliceBz, 'Color', color, 'LineWidth', 1.0);
            end

            % 计算该 (r_idx, z_loc_idx) 的 r_min / r_max / length
            minPosR = nan(numDeg,1);
            maxPosR = nan(numDeg,1);
            lenPosR = nan(numDeg,1);

            for d_idx = 1:numDeg
                rvals = meanBz(d_idx, :);
                r_pos = rvals(rvals > 0 & ~isnan(rvals));

                if ~isempty(r_pos)
                    minPosR(d_idx) = min(r_pos);
                    maxPosR(d_idx) = max(r_pos);
                    lenPosR(d_idx) = maxPosR(d_idx) - minPosR(d_idx);
                end
            end

            minPosR_all{r_idx, z_loc_idx} = minPosR;
            maxPosR_all{r_idx, z_loc_idx} = maxPosR;
            lenPosR_all{r_idx, z_loc_idx} = lenPosR;

            deg_all_positive = degree_range(all(meanBz > 0, 2));
            positive_only_info{r_idx, z_loc_idx} = deg_all_positive;

            xlabel(ax, 'z (mm)');
            ylabel(ax, 'Mean B_z (mT)');
            title(ax, sprintf('z–B_z: z = %.0f mm, R_{out} = %.1f mm', ...
                              z_base, R_out));
            grid(ax, 'on');
            caxis(ax, [minDeg, maxDeg]);

            hold(ax, 'off');
        end
    end

    hcb = colorbar;
    hcb.Label.String = 'Rotation Degree (°)';
    hcb.Ticks        = -180:60:180;
end


%% =====================================================================
%% 5. 图三：俯视图 XY（径向线 [r_min, r_max]）
%% =====================================================================
for blk = 1:num_row_blocks
    row_start = (blk-1)*rows_per_fig + 1;
    row_end   = min(blk*rows_per_fig, nRows_total);
    row_idx_in_block = row_start:row_end;
    nRows_fig = numel(row_idx_in_block);

    figure('Units','normalized','Position',[0 0 1 1]);
    colormap(cmap);

    for ii = 1:nRows_fig
        row_global = row_idx_in_block(ii);
        z_loc_idx  = z_idx_list(row_global);
        z_base     = base_z_values(z_loc_idx);

        for jj = 1:nCols
            r_idx = r_idx_list(jj);
            R_out = R_outer_values(r_idx);

            ax = subplot(nRows_fig, nCols, (ii-1)*nCols + jj);
            hold(ax, 'on');

            minPosR = minPosR_all{r_idx, z_loc_idx};
            maxPosR = maxPosR_all{r_idx, z_loc_idx};
            lenPosR = lenPosR_all{r_idx, z_loc_idx};

            for d_idx = 1:numDeg
                if isnan(lenPosR(d_idx)) || lenPosR(d_idx) <= 0
                    continue;
                end

                theta = deg2rad(degree_range(d_idx));
                r1 = minPosR(d_idx);
                r2 = maxPosR(d_idx);

                x = [r1, r2] * cos(theta);
                y = [r1, r2] * sin(theta);

                plot(ax, x, y, 'Color', cmap(d_idx,:), 'LineWidth', 1.0);
            end

            axis(ax, 'equal');
            xlabel(ax, 'X (mT)');
            ylabel(ax, 'Y (mT)');
            title(ax, sprintf('Top view: z = %.0f mm, R_{out} = %.1f mm', ...
                              z_base, R_out));
            grid(ax, 'on');
            caxis(ax, [minDeg, maxDeg]);

            hold(ax, 'off');
        end
    end

    hcb = colorbar;
    hcb.Label.String = 'Rotation Degree (°)';
    hcb.Ticks        = -180:60:180;
end


%% =====================================================================
%% 6. 图四：r_min / r_max / length vs angle + 最小 ppm 角度
%% =====================================================================
for blk = 1:num_row_blocks
    row_start = (blk-1)*rows_per_fig + 1;
    row_end   = min(blk*rows_per_fig, nRows_total);
    row_idx_in_block = row_start:row_end;
    nRows_fig = numel(row_idx_in_block);

    figure('Units','normalized','Position',[0 0 1 1]);

    ppm_all = cell(numR, numZloc);

    for ii = 1:nRows_fig
        row_global = row_idx_in_block(ii);
        z_loc_idx  = z_idx_list(row_global);
        z_base     = base_z_values(z_loc_idx);

        for jj = 1:nCols
            r_idx = r_idx_list(jj);
            R_out = R_outer_values(r_idx);

            ax = subplot(nRows_fig, nCols, (ii-1)*nCols + jj);
            hold(ax, 'on');

            minPosR = minPosR_all{r_idx, z_loc_idx};
            maxPosR = maxPosR_all{r_idx, z_loc_idx};
            lenPosR = lenPosR_all{r_idx, z_loc_idx};

            % 三条主曲线
            h1 = plot(ax, degree_range, minPosR, 'b-', 'LineWidth', 1.0);
            h2 = plot(ax, degree_range, maxPosR, 'r-', 'LineWidth', 1.0);
            h3 = plot(ax, degree_range, lenPosR, 'k-', 'LineWidth', 1.0);

            % ppm 计算
            den = (maxPosR + minPosR) / 2;
            ppm = (maxPosR - minPosR) ./ den;
            valid = ~isnan(ppm) & ~isinf(ppm) & (den ~= 0) & (ppm > 0);
            ppm_all{r_idx, z_loc_idx} = ppm;

            if any(valid)
                [ppm_min_val, idx_in_valid] = min(ppm(valid));
                valid_idx = find(valid);
                idx_best  = valid_idx(idx_in_valid);
                x_best    = degree_range(idx_best);

                % y 范围
                y_all = [minPosR(:); maxPosR(:); lenPosR(:)];
                y_all = y_all(~isnan(y_all));
                y_low  = min(y_all);
                y_high = max(y_all);

                % 竖直红虚线
                h4 = plot(ax, [x_best x_best], [y_low y_high], 'r--', 'LineWidth', 1.5);

                text(ax, x_best, y_high, ...
                    sprintf('min ppm = %.3g at %d^\\circ', ppm_min_val, x_best), ...
                    'HorizontalAlignment','center', ...
                    'VerticalAlignment','bottom', ...
                    'FontSize',8, 'Color','r');

                lgd = legend(ax, [h1 h2 h3 h4], ...
                    {'r_{min}', 'r_{max}', 'length', 'min ppm angle'}, ...
                    'Location','eastoutside', 'FontSize',7);
            else
                lgd = legend(ax, [h1 h2 h3], ...
                    {'r_{min}', 'r_{max}', 'length'}, ...
                    'Location','eastoutside', 'FontSize',7);
            end
            set(lgd, 'Box','off');

            xlabel(ax, 'Degree (°)');
            ylabel(ax, 'r (mT)');
            title(ax, sprintf('r_{min}, r_{max}, length\nz = %.0f mm, R_{out} = %.1f mm', ...
                              z_base, R_out));
            grid(ax, 'on');

            hold(ax, 'off');
        end
    end
end
