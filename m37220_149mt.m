%% ================== MagDes_Exhaustive3Rings_150mT.m ==================
% CN: 只加 3 个 ring（组合不是排列），遍历 (R,Z,angle) + 磁铁数量 n, n-2, n-4, n-8，
%     预计算单环轴上 Bz 曲线并缓存，然后枚举所有“合法三环组合”(不重合/不太近)，找最小偏差的 150mT flatline。
% EN: Add exactly 3 rings (combination not permutation). Sweep (R,Z,angle) + magnet count n,n-2,n-4,n-8.
%     Precompute & cache single-ring axis Bz, enumerate all valid 3-ring combos (no overlap/too-close), minimize deviation to 150mT flatline.

clear; clc; close all;

%% ================== 0) User knobs ==================
% ---- Target ----
target_mT_value = 150;
radius_axis     = 100;
z_step_axis     = 2;
z_axis          = (0:z_step_axis:radius_axis).';
NzAxis          = numel(z_axis);
target_mT       = target_mT_value * ones(NzAxis,1);

% ---- Candidate ring cube size (set here) ----
block_side = 40;                  % mm

% ---- Candidate sweep grids (edit freely) ----
step  = 3*sqrt(2);                % your grid step
R_grid = 170 : step : (250 - block_side);
Z_grid = block_side*sqrt(2) : step : (250 - 80);   % keep consistent with base z_dim=80 below
A_grid = 0 : 5 : 355;

% ---- Magnet count options: n, n-2, n-4, n-8 ----
nOff_grid = [0];            % pre_n = pre_n0 - nOff

% ---- Overlap/too-close pruning (reuse your existing idea) ----
exclusionDist = block_side * sqrt(2);

% ---- Size controls (set Inf for “keep all options”) ----
topK_per_pos = Inf;               % per (R,Z) keep best K (by single-ring SSE). Inf = keep all.
topL_pair    = 200;               % per (posP,posQ) keep best L pairs to combine with 3rd ring (speed knob)

% ---- Cache files ----
libFile      = sprintf('ringLib_%d_axis_nOff.mat', block_side);
tripletFile  = sprintf('validTriplets_%d_excl%.2f.mat', block_side, exclusionDist);

%% ================== 1) Build base magnet & sample axis ==================
x_dim = 40;
R_inner      = 170;
base_z_plane = 250;

y_dim_cubic = 80;
z_dim       = 80;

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
Bz_base_mT = Bz_base_mT(:);

fprintf('[BASE] ppm=%.4g | mean=%.4f mT | weight=%.3f kg\n', ...
    stats_base.Bz_ppm, stats_base.Bz_mean, mt_base.Weight());

r0 = Bz_base_mT - target_mT;                 % residual (base - target)
r0_norm2 = sum(r0.^2);

%% ================== 2) Precompute single-ring candidate lib (cache) ==================
lib = precompute_ring_axis_lib_nOff( ...
    libFile, R_grid, Z_grid, A_grid, nOff_grid, ...
    block_side, radius_axis, z_step_axis);

Ncand = size(lib.BzAxis,2);
fprintf('[LIB] Loaded Ncand=%d\n', Ncand);

%% ================== 3) Group by position (R,Z), optional topK per pos ==================
[posXY, posID, posGroups] = group_candidates_by_position(lib.R(:), lib.Z(:));
P = size(posXY,1);
fprintf('[POS] Unique positions P=%d\n', P);

% Optional: keep topK per position (by best single-ring SSE w.r.t target)
if isfinite(topK_per_pos)
    keepMask = false(Ncand,1);
    for p = 1:P
        idx = posGroups{p};
        if isempty(idx), continue; end
        Bp = double(lib.BzAxis(:,idx));      % [NzAxis x Mp]
        E  = Bp + r0;                         % residual if choose single ring
        sse = sum(E.^2, 1);
        k = min(topK_per_pos, numel(idx));
        [~, ord] = mink_fallback(sse, k);
        keepMask(idx(ord)) = true;
    end
    lib = subselect_lib(lib, keepMask);
    [posXY, posID, posGroups] = group_candidates_by_position(lib.R(:), lib.Z(:)); %#ok<ASGLU>
    P = size(posXY,1);
    Ncand = size(lib.BzAxis,2);
    fprintf('[TOPK] Kept Ncand=%d, P=%d\n', Ncand, P);
end

%% ================== 4) Precompute valid triplets of positions (cache) ==================
if exist(tripletFile,'file')
    tmp = load(tripletFile);
    if isfield(tmp,'triplets') && isfield(tmp,'posXY') && isequal(tmp.posXY, posXY)
        triplets = tmp.triplets;
        fprintf('[TRIPLET] Loaded %d valid triplets from %s\n', size(triplets,1), tripletFile);
    else
        warning('Triplet cache mismatch -> recompute.');
        triplets = build_valid_triplets(posXY, exclusionDist);
        save(tripletFile,'triplets','posXY','exclusionDist','-v7.3');
        fprintf('[TRIPLET] Saved %d valid triplets -> %s\n', size(triplets,1), tripletFile);
    end
else
    triplets = build_valid_triplets(posXY, exclusionDist);
    save(tripletFile,'triplets','posXY','exclusionDist','-v7.3');
    fprintf('[TRIPLET] Saved %d valid triplets -> %s\n', size(triplets,1), tripletFile);
end

%% ================== 5) Exhaustive search over triplets (combo not permutation) ==================
% Precompute per-candidate dot/norm2 for fast SSE
B = double(lib.BzAxis);                       % [NzAxis x Ncand]
cand_norm2 = sum(B.^2, 1);                    % [1 x Ncand]
cand_dot_r0 = (r0.' * B);                     % [1 x Ncand]

best = struct('sse', inf, 'idx', [], 'pos', [], 'errMax', inf);

fprintf('[SEARCH] Triplets=%d ...\n', size(triplets,1));

for t = 1:size(triplets,1)
    p = triplets(t,1); q = triplets(t,2); r = triplets(t,3);

    idxP = posGroups{p}; idxQ = posGroups{q}; idxR = posGroups{r};
    if isempty(idxP) || isempty(idxQ) || isempty(idxR), continue; end

    % matrices for P & Q
    BP = B(:, idxP); BQ = B(:, idxQ);
    n2P = cand_norm2(idxP); n2Q = cand_norm2(idxQ);
    d0P = cand_dot_r0(idxP); d0Q = cand_dot_r0(idxQ);

    % Cross term: BP'BQ
    crossPQ = (BP.' * BQ);                    % [Mp x Mq]

    % SSE for choosing (i in P, j in Q):
    % ||r0 + Bi + Bj||^2 = r0^2 + 2*r0'Bi + 2*r0'Bj + 2*Bi'Bj + ||Bi||^2 + ||Bj||^2
    sse2 = r0_norm2 ...
         + 2*(d0P(:) + d0Q(:).') ...
         + 2*crossPQ ...
         + (n2P(:) + n2Q(:).');

    % keep topL best pairs
    [pairVals, pairLin] = mink_fallback(sse2(:), min(topL_pair, numel(sse2)));

    % For each kept pair, find best option in R
    BR = B(:, idxR);
    n2R = cand_norm2(idxR);
    % We'll compute bestR given s = r0 + Bi + Bj:
    for kPair = 1:numel(pairLin)
        [ip, iq] = ind2sub(size(sse2), pairLin(kPair));
        Bi = BP(:, ip);
        Bj = BQ(:, iq);

        s = r0 + Bi + Bj;                     % [NzAxis x 1]
        s_norm2 = sum(s.^2);
        s_dot_BR = (s.' * BR);                % [1 x Mr]

        % SSE3(k) = ||s + BR(:,k)||^2 = s^2 + 2*s'BR + ||BR||^2
        sse3_all = s_norm2 + 2*s_dot_BR + n2R;
        [sse3_best, irBest] = min(sse3_all);

        if sse3_best < best.sse
            best.sse = sse3_best;

            idx_i = idxP(ip);
            idx_j = idxQ(iq);
            idx_k = idxR(irBest);

            best.idx = [idx_i; idx_j; idx_k];
            best.pos = [p; q; r];

            % quick max-abs error estimate (optional)
            Bfinal = Bz_base_mT + B(:,idx_i) + B(:,idx_j) + B(:,idx_k);
            err = Bfinal - target_mT;
            best.errMax = max(abs(err));
        end
    end
end

fprintf('[BEST] SSE=%.6g | max|err|=%.4f mT\n', best.sse, best.errMax);
fprintf('       idx=%d, %d, %d\n', best.idx(1), best.idx(2), best.idx(3));
disp('       (R,Z,ang,nOff):');
for k=1:3
    ii = best.idx(k);
    fprintf('       #%d: R=%.3f Z=%.3f ang=%.1f nOff=%d\n', ...
        k, lib.R(ii), lib.Z(ii), lib.angle(ii), lib.nOff(ii));
end

%% ================== 6) Rebuild final magnet, validate stats, visualize ==================
selIdx = best.idx(:);

loc_add = []; ang_add = []; Ms_add = []; dims_add = [];
for k = 1:3
    i = selIdx(k);
    [loc_r, ang_r, Ms_r, dims_r] = build_rot_ring_nOff( ...
        lib.R(i), lib.Z(i), lib.blockSize(i), lib.blockSize(i), lib.blockSize(i), ...
        lib.angle(i), lib.nOff(i));
    loc_add  = [loc_add;  loc_r];
    ang_add  = [ang_add;  ang_r];
    Ms_add   = [Ms_add;   Ms_r];
    dims_add = [dims_add; dims_r];
end

loc_all  = [loc_base;  loc_add];
ang_all  = [ang_base;  ang_add];
Ms_all   = [Ms_base;   Ms_add];
dims_all = [dims_base; dims_add];

mt_final = MagTetris().AssignCuboid(loc_all, ang_all, Ms_all, dims_all);
[~, Bz_final_mT, stats_final] = sample_axis_field_simple(mt_final, radius_axis, z_step_axis);
Bz_final_mT = Bz_final_mT(:);

err = Bz_final_mT - target_mT;
fprintf('\n[FINAL] ppm=%.4g | mean=%.4f mT | weight=%.3f kg\n', ...
    stats_final.Bz_ppm, stats_final.Bz_mean, mt_final.Weight());
fprintf('[FINAL] max|err|=%.4f mT | L2=%.6g\n', max(abs(err)), norm(err));

figure('Name','Axis Bz: base vs final vs target');
plot(z_axis, Bz_base_mT, '-o'); hold on;
plot(z_axis, Bz_final_mT, '-x');
plot(z_axis, target_mT, '--');
grid on; xlabel('z (mm)'); ylabel('B_z (mT)');
legend('Base','Final (3 rings)','Target=150mT','Location','best');
title(sprintf('3-Ring Combo | mean=%.3f mT | ppm=%.3g | max|err|=%.3f mT', ...
    stats_final.Bz_mean, stats_final.Bz_ppm, max(abs(err))));

% Visualize magnetization
FOV = [-300, 300];
try
    DrawMagnetization(loc_all, ang_all, dims_all, FOV, FOV, FOV, 'surface', []);
catch
    warning('DrawMagnetization not found or failed. Skipped.');
end

save('exhaustive3rings_150mT_result.mat', ...
    'target_mT_value','radius_axis','z_step_axis','z_axis','target_mT', ...
    'block_side','step','R_grid','Z_grid','A_grid','nOff_grid','exclusionDist', ...
    'topK_per_pos','topL_pair', ...
    'lib','best','selIdx','Bz_base_mT','Bz_final_mT','stats_final', ...
    'loc_all','ang_all','Ms_all','dims_all');
disp('Saved: exhaustive3rings_150mT_result.mat');

%% ================== Local functions ==================

function lib = precompute_ring_axis_lib_nOff(saveFile, R_grid, Z_grid, A_grid, nOff_grid, blockSize, radius_axis, z_step_axis)
% Precompute & cache single-ring axis Bz(z) for all (R,Z,angle,nOff)

    if exist(saveFile,'file')
        tmp = load(saveFile);
        if isfield(tmp,'lib')
            lib = tmp.lib;
            ok = isfield(lib,'BzAxis') && isfield(lib,'R') && isfield(lib,'Z') && isfield(lib,'angle') ...
                 && isfield(lib,'nOff') && isfield(lib,'blockSize') && isfield(lib,'radius_axis') ...
                 && isfield(lib,'z_step_axis') && isfield(lib,'R_grid') && isfield(lib,'Z_grid') ...
                 && isfield(lib,'A_grid') && isfield(lib,'nOff_grid');
                % --- blockSize check must be scalar logical ---
                blockOK = false;
                
                % preferred: scalar meta field
                if isfield(lib,'blockSizeScalar') && isscalar(lib.blockSizeScalar)
                    blockOK = (lib.blockSizeScalar == blockSize);
                elseif isfield(lib,'blockSize')
                    if isscalar(lib.blockSize)
                        blockOK = (lib.blockSize == blockSize);
                    else
                        blockOK = all(lib.blockSize(:) == blockSize);   % <-- key fix
                    end
                end
                
                if ok && isequal(lib.R_grid,R_grid) && isequal(lib.Z_grid,Z_grid) && isequal(lib.A_grid,A_grid) ...
                      && isequal(lib.nOff_grid,nOff_grid) && blockOK ...
                      && isscalar(lib.radius_axis) && lib.radius_axis==radius_axis ...
                      && isscalar(lib.z_step_axis) && lib.z_step_axis==z_step_axis

                fprintf('[LOAD] %s\n', saveFile);
                return;
            else
                warning('Lib mismatch -> recompute: %s', saveFile);
            end
        end
    end

    Nr = numel(R_grid); Nz = numel(Z_grid); Na = numel(A_grid); Nd = numel(nOff_grid);
    Nc = Nr*Nz*Na*Nd;

    z_axis = (0:z_step_axis:radius_axis).';
    NzAxis = numel(z_axis);

    BzAxis   = zeros(NzAxis, Nc, 'single');
    weight   = zeros(1, Nc, 'single');

    Rv = zeros(1, Nc, 'single');
    Zv = zeros(1, Nc, 'single');
    Av = zeros(1, Nc, 'single');
    Dv = zeros(1, Nc, 'int16');
    Bs = blockSize * ones(1, Nc, 'single');

    p = gcp('nocreate');
    if isempty(p), parpool('local'); end

    fprintf('[PRECOMPUTE] block=%d | Ncand=%d\n', blockSize, Nc);

    parfor c = 1:Nc
        [ir, iz, ia, id] = ind2sub([Nr, Nz, Na, Nd], c);

        R_in  = R_grid(ir);
        Z_top = Z_grid(iz);
        ang   = A_grid(ia);
        nOff  = nOff_grid(id);

        [loc_r, ang_r, Ms_r, dims_r] = build_rot_ring_nOff(R_in, Z_top, blockSize, blockSize, blockSize, ang, nOff);
        mt_r = MagTetris().AssignCuboid(loc_r, ang_r, Ms_r, dims_r);

        [~, Bz_curve_mT, ~] = sample_axis_field_simple(mt_r, radius_axis, z_step_axis);

        BzAxis(:,c) = single(Bz_curve_mT(:));
        weight(c)   = single(mt_r.Weight());

        Rv(c)=single(R_in);  Zv(c)=single(Z_top);
        Av(c)=single(ang);   Dv(c)=int16(nOff);
    end

    lib = struct();
    lib.BzAxis = BzAxis;
    lib.weight = weight;
    lib.R = double(Rv(:));
    lib.Z = double(Zv(:));
    lib.angle = double(Av(:));
    lib.nOff  = double(Dv(:));
    lib.blockSize = double(Bs(:));

    lib.R_grid = R_grid;
    lib.Z_grid = Z_grid;
    lib.A_grid = A_grid;
    lib.nOff_grid = nOff_grid;

    lib.radius_axis = radius_axis;
    lib.z_step_axis = z_step_axis;

    save(saveFile,'lib','-v7.3');
    fprintf('[SAVE] %s\n', saveFile);
end

function lib2 = subselect_lib(lib, keepMask)
    keep = find(keepMask(:));
    lib2 = lib;
    lib2.BzAxis = lib.BzAxis(:, keep);
    lib2.weight = lib.weight(keep);
    lib2.R      = lib.R(keep);
    lib2.Z      = lib.Z(keep);
    lib2.angle  = lib.angle(keep);
    lib2.nOff   = lib.nOff(keep);
    lib2.blockSize = lib.blockSize(keep);
end

function [posXY, posID, posGroups] = group_candidates_by_position(R, Z)
    XY = [R(:), Z(:)];
    [posXY, ~, posID] = unique(XY, 'rows');   % posID in 1..P
    P = size(posXY,1);
    posGroups = cell(P,1);
    for i = 1:numel(posID)
        p = posID(i);
        posGroups{p}(end+1) = i; %#ok<AGROW>
    end
end

function triplets = build_valid_triplets(posXY, exclusionDist)
% Build all valid (p<q<r) triplets such that pairwise distance > exclusionDist

    P = size(posXY,1);

    % conflict adjacency (sparse) : conf(p,q)=true if too close
    conf = sparse(P,P);
    for p = 1:P
        d = hypot(posXY(:,1)-posXY(p,1), posXY(:,2)-posXY(p,2));
        qIdx = find(d <= exclusionDist & (1:P)' > p);
        if ~isempty(qIdx)
            conf(p, qIdx) = 1;
        end
    end
    conf = conf + conf.';  % symmetric

    triplets = zeros(0,3,'uint32');

    % enumerate p<q<r with pruning
    for p = 1:P-2
        badP = find(conf(p,:));
        for q = p+1:P-1
            if conf(p,q), continue; end
            % r must be > q and not conflict with p or q
            badPQ = false(P,1);
            badPQ(badP) = true;
            badPQ(find(conf(q,:))) = true; %#ok<FNDSB>
            % allow only r>q
            rList = find(~badPQ & ( (1:P)' > q ));
            if isempty(rList), continue; end
            triplets = [triplets; uint32([repmat(p,numel(rList),1), repmat(q,numel(rList),1), rList(:)])]; %#ok<AGROW>
        end
    end
end

function [idx, ord] = mink_fallback(x, k)
% returns k smallest values + indices (works even if mink not available)
    if exist('mink','file') == 2
        [idx, ord] = mink(x, k);
    else
        [sx, so] = sort(x(:), 'ascend');
        k = min(k, numel(sx));
        idx = sx(1:k);
        ord = so(1:k);
    end
end

%% ===== field sampling & stats =====
function [z_line, Bz_line_mT, stats] = sample_axis_field_simple(mt, radius_axis, z_step)
    z_line = (0:z_step:radius_axis).';
    Nz     = numel(z_line);
    Bz_line_mT = zeros(size(z_line));
    for i = 1:Nz
        zz = z_line(i);
        [~, ~, Bz_grid] = mt.Field2D(0, 0, zz, 'z', 1);  % [T]
        Bz_line_mT(i) = Bz_grid * 1000;                  % [mT]
    end
    stats = stats_from_curve(Bz_line_mT);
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

function [loc_io, ang_io, Ms_ring, dims_ring] = build_rot_ring_nOff(R_inner, base_z_plane, x_dim, y_dim, z_dim, rotationAngle, nOff)
% CN: 磁铁数 = pre_n0 - nOff (nOff in {0,2,4,8})
% EN: magnets per ring = pre_n0 - nOff

    if nargin < 7 || isempty(nOff), nOff = 0; end
    nOff = max(0, round(nOff));

    pre_n0 = num_magnet(R_inner, x_dim);
    pre_n  = max(3, pre_n0 - nOff);   % keep >=3 to avoid degenerate ring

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
