%% ================== MagDes_GreedyFull.m ==================
% CN: parfor 预计算 rot-ring 库，再贪心放 main rings（要求轴上 Bz 全为正），
%     再放 shim rings（不要求全正），每一步输出：
%     "可选选项地图 + mean-ppm scatter"（保存到文件夹）
%     MAIN 选择策略：每步先筛 mean 前20%，再在其中选 ppm 最小
% EN: Precompute rot-ring libs with parfor, greedy place main rings (all-positive axis Bz),
%     then shim rings (no positivity constraint), saving step plots.
%     MAIN selection rule: keep top-20% highest mean, then choose min-ppm within that subset.

clear; clc;

%% -------- Base magnet (your original style) --------
x_dim = 40;
R_inner      = 170;
base_z_plane = 250;

y_dim_cubic = 80;
z_dim       = 80;

radius_axis = 100;
z_step_axis = 2;
z_axis = 0:z_step_axis:radius_axis;

use_split_base = true;

[loc_merge, ang_merge, Ms_merge, dims_merge] = build_single_ring(R_inner, base_z_plane, x_dim, y_dim_cubic, z_dim);
mt_merge = MagTetris().AssignCuboid(loc_merge, ang_merge, Ms_merge, dims_merge);

[loc_split, ang_split, Ms_split, dims_split] = build_split_ring_from_cubic(R_inner, base_z_plane, x_dim, y_dim_cubic, z_dim);
mt_split = MagTetris().AssignCuboid(loc_split, ang_split, Ms_split, dims_split);

if use_split_base
    mt_base   = mt_split;
    loc_base  = loc_split;  ang_base  = ang_split;
    Ms_base   = Ms_split;   dims_base = dims_split;
else
    mt_base   = mt_merge;
    loc_base  = loc_merge;  ang_base  = ang_merge;
    Ms_base   = Ms_merge;   dims_base = dims_merge;
end

[~, Bz_base_mT, stats_base] = sample_axis_field_simple(mt_base, radius_axis, z_step_axis);
fprintf('[BASE] ppm = %.4g | mean = %.4g mT | weight = %.3f kg\n', ...
    stats_base.Bz_ppm, stats_base.Bz_mean, mt_base.Weight());

%% -------- Candidate grids (custom block sizes) --------
block_side      = 15;   % main ring block side (mm)
shim_block_side = 15;    % shim ring block side (mm)

step = 3*sqrt(2);

R_grid     = 170 : step : (250 - block_side);
R_shimgrid = 170 : step : (250 - shim_block_side);

Z_grid     = block_side*sqrt(2)      : step : 250-z_dim;
Zshim_grid = shim_block_side*sqrt(2) : step : 250-z_dim;

A_grid  = 0 : 5 : 355;

exclusionDist = max(block_side, shim_block_side) * sqrt(2);

assert(~isempty(R_grid)     && ~isempty(Z_grid),     'Main grid empty: check block_side.');
assert(~isempty(R_shimgrid) && ~isempty(Zshim_grid), 'Shim grid empty: check shim_block_side.');

%% ===== MAIN selection control (NEW) =====
main_meanTopFrac = 1;   % keep top 20% highest mean at each step (MAIN only)

%% ================== 1) Precompute MAIN ring library (parfor) ==================
libMain_file = sprintf('rotRingLib_%d_axis.mat', block_side);
libMain = precompute_rot_ring_axisBz_lib( ...
    libMain_file, R_grid, Z_grid, A_grid, ...
    block_side, radius_axis, z_step_axis);

appMaskMain = reshape(libMain.allPositiveMask, [numel(R_grid), numel(Z_grid), numel(A_grid)]);
appAnglesMain = mask_to_angle_cell(appMaskMain, A_grid);
fprintf('[MAIN block=%d] example (R=%.1f, Z=%.1f): %d applicable angles\n', ...
    block_side, R_grid(1), Z_grid(1), numel(appAnglesMain{1,1}));

%% ================== 2) Place MAIN rings (require all-positive axis Bz) ==================
nPlaceMain = 0;
[selMain, Bz_afterMain, histMain, usedCentersMain, loc_addMain, ang_addMain, Ms_addMain, dims_addMain] = ...
    greedy_place_from_lib(Bz_base_mT, libMain, R_grid, Z_grid, A_grid, ...
    nPlaceMain, true, exclusionDist, [], main_meanTopFrac);

%% ================== 3) Precompute SHIM ring library (parfor) ==================
libShim_file = sprintf('rotRingLib_%d_axis.mat', shim_block_side);
libShim = precompute_rot_ring_axisBz_lib( ...
    libShim_file, R_shimgrid, Zshim_grid, A_grid, ...
    shim_block_side, radius_axis, z_step_axis);

%% ================== 4) Place SHIM rings (no positivity constraint) ==================
nPlaceShim = 20;
[selShim, Bz_finalGreedy, histShim, usedCentersAll, loc_addShim, ang_addShim, Ms_addShim, dims_addShim] = ...
    greedy_place_from_lib(Bz_afterMain, libShim, R_shimgrid, Zshim_grid, A_grid, ...
    nPlaceShim, false, exclusionDist, usedCentersMain, 0);

%% ================== 5) Final validate by rebuilding MagTetris ==================
loc_all  = [loc_base;  loc_addMain;  loc_addShim];
ang_all  = [ang_base;  ang_addMain;  ang_addShim];
Ms_all   = [Ms_base;   Ms_addMain;   Ms_addShim];
dims_all = [dims_base; dims_addMain; dims_addShim];

mt_final = MagTetris().AssignCuboid(loc_all, ang_all, Ms_all, dims_all);
[~, Bz_final_mT, stats_final] = sample_axis_field_simple(mt_final, radius_axis, z_step_axis);

fprintf('\n[FINAL CHECK] ppm = %.4g | mean = %.4g mT | weight = %.3f kg\n', ...
    stats_final.Bz_ppm, stats_final.Bz_mean, mt_final.Weight());

figure('Name','Axis Bz: base vs greedy-final');
plot(z_axis, Bz_base_mT, '-o', z_axis, Bz_final_mT, '-x');
grid on; xlabel('z (mm)'); ylabel('B_z (mT)');
legend('Base', sprintf('Base + %d*(%dmm) + %d*(%dmm)', nPlaceMain, block_side, nPlaceShim, shim_block_side), ...
    'Location','best');
title('Axis B_z after greedy placement');

save('greedy_rotRing_shim_result.mat', ...
    'block_side','shim_block_side','exclusionDist','step', ...
    'R_grid','Z_grid','R_shimgrid','Zshim_grid','A_grid','z_axis', ...
    'selMain','selShim','histMain','histShim','usedCentersMain','usedCentersAll', ...
    'Bz_base_mT','Bz_afterMain','Bz_finalGreedy','Bz_final_mT','stats_final', ...
    'loc_all','ang_all','Ms_all','dims_all','appAnglesMain','main_meanTopFrac');

disp('Saved: greedy_rotRing_shim_result.mat');
weight = mt_final.Weight();
fprintf('Weight: %.1f kg\n', weight);

FOV = [-300, 300];
Bz_last = [];
DrawMagnetization( ...
    loc_all, ang_all, dims_all, ...
    FOV, FOV, FOV, ...
    'surface', Bz_last ...
);

%% ================== Local functions ==================

function lib = precompute_rot_ring_axisBz_lib(saveFile, R_grid, Z_grid, A_grid, blockSize, radius_axis, z_step_axis)
% CN: 预计算所有 (R,Z,angle) 的轴上 Bz(z)
% EN: Precompute axis Bz(z) for all (R,Z,angle) candidates

    if exist(saveFile, 'file')
        tmp = load(saveFile);
        lib = tmp.lib;
        if isequal(lib.R_grid, R_grid) && isequal(lib.Z_grid, Z_grid) && isequal(lib.A_grid, A_grid) ...
                && lib.blockSize == blockSize && lib.radius_axis == radius_axis && lib.z_step_axis == z_step_axis
            fprintf('[LOAD] %s\n', saveFile);
            return;
        else
            warning('Saved lib mismatch -> recompute: %s', saveFile);
        end
    end

    Nr   = numel(R_grid);
    Nz   = numel(Z_grid);
    Na   = numel(A_grid);
    Nc   = Nr * Nz * Na;

    z_axis = 0:z_step_axis:radius_axis;
    NzAxis = numel(z_axis);

    BzAxis          = zeros(NzAxis, Nc, 'single');
    allPositiveMask = false(1, Nc);

    idxR = zeros(1, Nc, 'uint16');
    idxZ = zeros(1, Nc, 'uint16');
    idxA = zeros(1, Nc, 'uint16');

    p = gcp('nocreate');
    if isempty(p)
        parpool('local');
    end

    fprintf('[PRECOMPUTE] block=%d | Nr=%d Nz=%d Na=%d => Ncand=%d\n', blockSize, Nr, Nz, Na, Nc);

    parfor c = 1:Nc
        [ir, iz, ia] = ind2sub([Nr, Nz, Na], c);

        R_in  = R_grid(ir);
        Z_top = Z_grid(iz);
        ang   = A_grid(ia);

        [loc_r, ang_r, Ms_r, dims_r] = build_rot_ring(R_in, Z_top, blockSize, blockSize, blockSize, ang);

        mt_r = MagTetris();
        mt_r = mt_r.AssignCuboid(loc_r, ang_r, Ms_r, dims_r);

        [~, Bz_curve_mT, ~] = sample_axis_field_simple(mt_r, radius_axis, z_step_axis);

        BzAxis(:, c) = single(Bz_curve_mT(:));
        allPositiveMask(c) = all(Bz_curve_mT(:) > 0);

        idxR(c) = ir; idxZ(c) = iz; idxA(c) = ia;
    end

    lib = struct();
    lib.BzAxis          = BzAxis;
    lib.allPositiveMask = allPositiveMask;
    lib.idxR = idxR; lib.idxZ = idxZ; lib.idxA = idxA;

    lib.R_grid = R_grid;
    lib.Z_grid = Z_grid;
    lib.A_grid = A_grid;

    lib.blockSize   = blockSize;
    lib.radius_axis = radius_axis;
    lib.z_step_axis = z_step_axis;

    save(saveFile, 'lib', '-v7.3');
    fprintf('[SAVE] %s\n', saveFile);
end

function angleCell = mask_to_angle_cell(appMask, A_grid)
% appMask: [Nr x Nz x Na] logical
    [Nr, Nz, ~] = size(appMask);
    angleCell = cell(Nr, Nz);
    for ir = 1:Nr
        for iz = 1:Nz
            ok = squeeze(appMask(ir, iz, :));
            angleCell{ir, iz} = A_grid(ok);
        end
    end
end

function availPos = apply_exclusion(availPos, R_grid, Z_grid, Rsel, Zsel, exclusionDist)
    [RR, ZZ] = ndgrid(R_grid, Z_grid);
    dist = hypot(RR - Rsel, ZZ - Zsel);
    availPos(dist <= exclusionDist) = false;
end

function [sel, Bz_total, hist, usedCenters, loc_add, ang_add, Ms_add, dims_add] = ...
    greedy_place_from_lib(Bz_start, lib, R_grid, Z_grid, A_grid, nSteps, requirePositive, exclusionDist, usedCentersInit, meanTopFrac)

    if nargin < 10 || isempty(meanTopFrac)
        meanTopFrac = 0;
    end

    Nr = numel(R_grid);
    Nz = numel(Z_grid);

    Bz_total = Bz_start(:);
    availPos = true(Nr, Nz);

    usedCenters = [];
    if nargin >= 9 && ~isempty(usedCentersInit)
        usedCenters = usedCentersInit;
        for u = 1:size(usedCentersInit,1)
            availPos = apply_exclusion(availPos, R_grid, Z_grid, usedCentersInit(u,1), usedCentersInit(u,2), exclusionDist);
        end
    end

    % ---------- output folder (auto) ----------
    outDir = sprintf('greedy_stepplots_block%d', lib.blockSize);
    if requirePositive
        outDir = [outDir '_posOnly'];
    else
        outDir = [outDir '_noPosReq'];
    end
    if meanTopFrac > 0
        outDir = sprintf('%s_meanTop%02d', outDir, round(meanTopFrac*100));
    end
    if ~exist(outDir,'dir'); mkdir(outDir); end

    sel = struct('step',{},'ir',{},'iz',{},'ia',{},'R',{},'Z',{},'angle',{},'ppm',{},'mean',{},'delta',{},'meanTopFrac',{},'meanThresh',{});
    hist.ppm   = nan(nSteps,1);
    hist.mean  = nan(nSteps,1);
    hist.delta = nan(nSteps,1);

    loc_add = []; ang_add = []; Ms_add = []; dims_add = [];

    Nc_lib = size(lib.BzAxis, 2);
    assert(numel(lib.idxR) == Nc_lib && numel(lib.idxZ) == Nc_lib && numel(lib.idxA) == Nc_lib, ...
        'lib index vectors do not match BzAxis columns.');
    assert(numel(lib.allPositiveMask) == Nc_lib, 'allPositiveMask length mismatch.');

    linPosAll = sub2ind([Nr, Nz], double(lib.idxR(:)), double(lib.idxZ(:)));

    for s = 1:nSteps

        posOK = availPos(linPosAll).';  % 1 x Nc_lib logical

        if requirePositive
            candMask = posOK & lib.allPositiveMask;
        else
            candMask = posOK;
        end
        candIdx = find(candMask);

        if isempty(candIdx)
            warning('No candidates left at step %d.', s);
            break;
        end

        BzCand = double(lib.BzAxis(:, candIdx));   % [NzAxis x Ncand]
        BzTry  = BzCand + Bz_total;               % try-add onto current total

        BzMax   = max(BzTry, [], 1);
        BzMin   = min(BzTry, [], 1);
        BzMean  = mean(BzTry, 1);
        BzDelta = BzMax - BzMin;

        denom = (BzMax + BzMin)/2;
        ppm = BzDelta ./ denom * 1e6;
        ppm(~isfinite(ppm)) = inf;

        % ===== NEW: mean-top filter (MAIN only) =====
        meanThresh = -inf;
        selectMask = isfinite(ppm);
        if meanTopFrac > 0
            meanThresh = mean_top_threshold(BzMean, meanTopFrac);  % keep mean >= thresh
            selectMask = selectMask & (BzMean >= meanThresh);
        end

        candIdx2 = candIdx(selectMask);
        ppm2     = ppm(selectMask);

        if isempty(candIdx2)
            warning('Step %d: meanTopFrac filter produced empty set. Fallback to global min-ppm.', s);
            [~, j0] = min(ppm);
            bestCand = candIdx(j0);
        else
            [~, j] = min(ppm2);
            bestCand = candIdx2(j);
        end

        ir = double(lib.idxR(bestCand));
        iz = double(lib.idxZ(bestCand));
        ia = double(lib.idxA(bestCand));

        Rsel = R_grid(ir);
        Zsel = Z_grid(iz);
        Asel = A_grid(ia);

        % ----- save plots for THIS step BEFORE exclusion updates -----
        availPos_pre    = availPos;
        usedCenters_pre = usedCenters;

        cand_ir = double(lib.idxR(candIdx));
        cand_iz = double(lib.idxZ(candIdx));
        linPosCand = sub2ind([Nr, Nz], cand_ir, cand_iz);

        bestppmPos  = inf(Nr*Nz, 1);
        bestmeanPos = nan(Nr*Nz, 1);

        for k = 1:numel(candIdx)
            lin = linPosCand(k);
            if ppm(k) < bestppmPos(lin)
                bestppmPos(lin)  = ppm(k);
                bestmeanPos(lin) = BzMean(k);
            end
        end

        ppmMap  = reshape(bestppmPos,  [Nr, Nz]);
        meanMap = reshape(bestmeanPos, [Nr, Nz]);

        ppmMap(~availPos_pre)  = NaN;
        meanMap(~availPos_pre) = NaN;

        bestCurve = Bz_total + double(lib.BzAxis(:,bestCand));
        st_best   = stats_from_curve(bestCurve);

        save_step_plots(outDir, s, lib.blockSize, R_grid, Z_grid, ...
            meanMap, ppmMap, BzMean, ppm, ...
            mean(bestCurve), st_best.Bz_ppm, ...
            Rsel, Zsel, Asel, usedCenters_pre, meanTopFrac, meanThresh);

        % ----- accept this ring -----
        Bz_total = bestCurve;
        st = stats_from_curve(Bz_total);

        sel(s).step  = s;
        sel(s).ir    = ir; sel(s).iz = iz; sel(s).ia = ia;
        sel(s).R     = Rsel; sel(s).Z = Zsel; sel(s).angle = Asel;
        sel(s).ppm   = st.Bz_ppm;
        sel(s).mean  = st.Bz_mean;
        sel(s).delta = st.Bz_delta;
        sel(s).meanTopFrac = meanTopFrac;
        sel(s).meanThresh  = meanThresh;

        hist.ppm(s)   = st.Bz_ppm;
        hist.mean(s)  = st.Bz_mean;
        hist.delta(s) = st.Bz_delta;

        fprintf('[Step %02d | block=%d] (R=%.3f,Z=%.3f,ang=%d) => ppm=%.4g | mean=%.4g mT', ...
            s, lib.blockSize, Rsel, Zsel, Asel, st.Bz_ppm, st.Bz_mean);
        if meanTopFrac > 0
            fprintf(' | meanTop>=%.4g (top %.0f%%)\n', meanThresh, meanTopFrac*100);
        else
            fprintf('\n');
        end

        [loc_r, ang_r, Ms_r, dims_r] = build_rot_ring(Rsel, Zsel, lib.blockSize, lib.blockSize, lib.blockSize, Asel);
        loc_add  = [loc_add;  loc_r];
        ang_add  = [ang_add;  ang_r];
        Ms_add   = [Ms_add;   Ms_r];
        dims_add = [dims_add; dims_r];

        usedCenters = [usedCenters; [Rsel, Zsel]];
        availPos = apply_exclusion(availPos, R_grid, Z_grid, Rsel, Zsel, exclusionDist);
    end
end

function thr = mean_top_threshold(v, topFrac)
% No toolbox: keep mean in topFrac (e.g. 0.2 => top 20%)
    vv = v(isfinite(v));
    if isempty(vv)
        thr = -inf;
        return;
    end
    vv = sort(vv(:), 'ascend');
    n = numel(vv);
    k = max(1, ceil((1 - topFrac) * n));   % ~80th percentile for top 20%
    thr = vv(k);
end

function save_step_plots(outDir, stepIdx, blockSize, R_grid, Z_grid, ...
    meanMap_RZ, ppmMap_RZ, candMean, candPPM, chosenMean, chosenPPM, chosenR, chosenZ, chosenA, usedCenters, meanTopFrac, meanThresh)

    % 1) Mean heatmap
    fig1 = figure('Visible','off','Name','MeanHeat','Units','pixels','Position',[50 50 700 520]);
    imagesc(R_grid, Z_grid, meanMap_RZ.'); set(gca,'YDir','normal');
    xlabel('R\_inner (mm)'); ylabel('Z\_top (mm)');
    if meanTopFrac > 0
        title(sprintf('Step %02d | block=%d | Best-PPM Candidate Mean (mT) | meanTop>=%.3g', stepIdx, blockSize, meanThresh));
    else
        title(sprintf('Step %02d | block=%d | Best-PPM Candidate Mean (mT)', stepIdx, blockSize));
    end
    colorbar;
    hold on;
    if ~isempty(usedCenters)
        plot(usedCenters(:,1), usedCenters(:,2), 'kx', 'LineWidth', 1.5, 'MarkerSize', 8);
    end
    plot(chosenR, chosenZ, 'kp', 'LineWidth', 2, 'MarkerSize', 14);
    exportgraphics(fig1, fullfile(outDir, sprintf('step%02d_block%d_meanHeat.png', stepIdx, blockSize)), 'Resolution', 200);
    savefig(fig1, fullfile(outDir, sprintf('step%02d_block%d_meanHeat.fig', stepIdx, blockSize)));
    close(fig1);

    % 2) PPM heatmap
    fig2 = figure('Visible','off','Name','PPMHeat','Units','pixels','Position',[50 50 700 520]);
    imagesc(R_grid, Z_grid, ppmMap_RZ.'); set(gca,'YDir','normal');
    xlabel('R\_inner (mm)'); ylabel('Z\_top (mm)');
    title(sprintf('Step %02d | block=%d | Best-PPM Candidate PPM', stepIdx, blockSize));
    colorbar;
    hold on;
    if ~isempty(usedCenters)
        plot(usedCenters(:,1), usedCenters(:,2), 'kx', 'LineWidth', 1.5, 'MarkerSize', 8);
    end
    plot(chosenR, chosenZ, 'kp', 'LineWidth', 2, 'MarkerSize', 14);
    exportgraphics(fig2, fullfile(outDir, sprintf('step%02d_block%d_ppmHeat.png', stepIdx, blockSize)), 'Resolution', 200);
    savefig(fig2, fullfile(outDir, sprintf('step%02d_block%d_ppmHeat.fig', stepIdx, blockSize)));
    close(fig2);

    % 3) Scatter: x=meanBz, y=ppm
    fig3 = figure('Visible','off','Name','MeanVsPPM','Units','pixels','Position',[50 50 700 520]);
    scatter(candMean, candPPM, '.'); grid on;
    xlabel('Mean B_z on axis (mT)'); ylabel('PPM');
    if meanTopFrac > 0
        title(sprintf('Step %02d | block=%d | meanBz vs ppm (meanTop>=%.3g)', stepIdx, blockSize, meanThresh));
        hold on;
        xline(meanThresh, '--'); % threshold guide
    else
        title(sprintf('Step %02d | block=%d | meanBz vs ppm (candidates)', stepIdx, blockSize));
        hold on;
    end
    plot(chosenMean, chosenPPM, 'kp', 'LineWidth', 2, 'MarkerSize', 14);
    text(chosenMean, chosenPPM, sprintf('  chosen (R=%.1f,Z=%.1f,A=%d)', chosenR, chosenZ, chosenA), ...
        'VerticalAlignment','bottom', 'Interpreter','none');
    exportgraphics(fig3, fullfile(outDir, sprintf('step%02d_block%d_scatter.png', stepIdx, blockSize)), 'Resolution', 200);
    savefig(fig3, fullfile(outDir, sprintf('step%02d_block%d_scatter.fig', stepIdx, blockSize)));
    close(fig3);
end

function stats = stats_from_curve(Bz_line_mT)
    Bz_max   = max(Bz_line_mT);
    Bz_min   = min(Bz_line_mT);
    Bz_mean  = mean(Bz_line_mT);
    Bz_delta = Bz_max - Bz_min;

    if (Bz_max + Bz_min) ~= 0
        Bz_ppm = Bz_delta / ((Bz_max + Bz_min)/2) * 1e6;
    else
        Bz_ppm = NaN;
    end

    stats.Bz_max   = Bz_max;
    stats.Bz_min   = Bz_min;
    stats.Bz_mean  = Bz_mean;
    stats.Bz_delta = Bz_delta;
    stats.Bz_ppm   = Bz_ppm;
end

function [z_line, Bz_line_mT, stats] = sample_axis_field_simple(mt, radius_axis, z_step)
    z_line = 0:z_step:radius_axis;
    Nz     = numel(z_line);
    Bz_line_mT = zeros(size(z_line));

    for i = 1:Nz
        zz = z_line(i);
        [~, ~, Bz_grid] = mt.Field2D(0, 0, zz, 'z', 1);  % [T]
        Bz_line_mT(i) = Bz_grid * 1000;                  % [mT]
    end

    stats = stats_from_curve(Bz_line_mT);
end

%% ===== geometry builders =====
function [loc_io, ang_io, Ms_ring, dims_ring] = build_single_ring(R_inner, base_z_plane, x_dim, y_dim, z_dim)
    pre_n = num_magnet(R_inner, x_dim);
    theta = linspace(0, 360, pre_n + 1)'; theta(end) = [];

    z_center_abs = base_z_plane - z_dim/2;
    z_low  = -z_center_abs;
    z_high =  z_center_abs;

    r_center = R_inner + y_dim/2;
    xy = [r_center*cosd(theta), r_center*sind(theta)];

    loc_io = [xy, repmat(z_low,  pre_n, 1); xy, repmat(z_high, pre_n, 1)];

    degree = 0;
    ang_io = [theta+90, zeros(pre_n,1), repmat(degree,       pre_n, 1); ...
              theta+90, zeros(pre_n,1), repmat(180-degree,   pre_n, 1)];

    dims_ring = repmat([x_dim, y_dim, z_dim], 2*pre_n, 1);
    Ms_ring   = repmat(1.43,                2*pre_n, 1);
end

function [loc_io, ang_io, Ms_ring, dims_ring] = build_split_ring_from_cubic(R_inner, base_z_plane, x_dim, y_dim_cubic, z_dim)
    pre_n = num_magnet(R_inner, x_dim);
    theta = linspace(0, 360, pre_n + 1)'; theta(end) = [];

    z_center_abs = base_z_plane - z_dim/2;
    z_low  = -z_center_abs;
    z_high =  z_center_abs;

    r_center = R_inner + y_dim_cubic/2;

    y_half = y_dim_cubic/2;
    r1 = r_center - y_dim_cubic/4;
    r2 = r_center + y_dim_cubic/4;

    xy1 = [r1*cosd(theta), r1*sind(theta)];
    xy2 = [r2*cosd(theta), r2*sind(theta)];

    loc_io = [xy1, repmat(z_low,  pre_n, 1); ...
              xy1, repmat(z_high, pre_n, 1); ...
              xy2, repmat(z_low,  pre_n, 1); ...
              xy2, repmat(z_high, pre_n, 1)];

    degree = 0;
    ang_one_ring = [theta+90, zeros(pre_n,1), repmat(degree,       pre_n, 1); ...
                    theta+90, zeros(pre_n,1), repmat(180-degree,   pre_n, 1)];
    ang_io = [ang_one_ring; ang_one_ring];

    dims_in_ring  = repmat([x_dim, y_half, z_dim], 2*pre_n, 1);
    dims_out_ring = repmat([x_dim*r2/r1+2, y_half, z_dim], 2*pre_n, 1);
    dims_ring     = [dims_in_ring; dims_out_ring];

    Ms_ring = repmat(1.43, size(dims_ring,1), 1);
end

function [loc_io, ang_io, Ms_ring, dims_ring] = build_rot_ring(R_inner, base_z_plane, x_dim, y_dim, z_dim, rotationAngle)
    pre_n = num_magnet(R_inner, x_dim);
    theta = linspace(0, 360, pre_n + 1)'; theta(end) = [];

    z_center_abs = base_z_plane - z_dim*sqrt(2)/2;
    z_low  = -z_center_abs;
    z_high =  z_center_abs;

    r_center = R_inner + y_dim*sqrt(2)/2;
    xy = [r_center*cosd(theta), r_center*sind(theta)];

    loc_io = [xy, repmat(z_low,  pre_n, 1); ...
              xy, repmat(z_high, pre_n, 1)];

    degree = rotationAngle;
    ang_io = [theta+90, zeros(pre_n,1), repmat(degree,       pre_n, 1); ...
              theta+90, zeros(pre_n,1), repmat(180-degree,   pre_n, 1)];

    dims_ring = repmat([x_dim, y_dim, z_dim], 2*pre_n, 1);
    Ms_ring   = repmat(1.43,                2*pre_n, 1);
end

function n = num_magnet(radius, side)
    n_exact = pi / atan(side / (2*radius));
    n = floor(n_exact) - floor(60/side * radius / 135);
end
