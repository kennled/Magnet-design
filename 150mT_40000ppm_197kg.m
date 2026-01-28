%% ================== MagDes_Exhaustive3Rings_150mT_CLEAN.m ==================
% EN: Add exactly 3 rings (combination not permutation). Precompute single-ring axis Bz cache,
%     build valid position triplets (no overlap/too-close), then fully exhaustive search
%     over all (i,j,k) candidates within each triplet to minimize SSE to 150 mT flatline.

clear; clc; close all;

%% ================== 0) User knobs ==================
target_mT_value = 150;
radius_axis     = 100;
z_step_axis     = 2;
z_axis          = (0:z_step_axis:radius_axis).';
NzAxis          = numel(z_axis);
target_mT       = target_mT_value * ones(NzAxis,1);

block_side = 40;                         % mm (candidate ring cube size)

step   = 3*sqrt(2);                      % grid step
R_grid = 170 : step : (250 - block_side*sqrt(2));
Z_grid = block_side*sqrt(2) : step : (250 - 80);   % consistent with base z_dim=80
A_grid = 0 : 5 : 355;
nOff_grid = [0];

exclusionDist = block_side * sqrt(2);

libFile     = sprintf('ringLib_%d_axis_nOff.mat', block_side);
tripletFile = sprintf('validTriplets_%d_excl%.2f.mat', block_side, exclusionDist);

%% ================== 1) Build base magnet & sample axis ==================
x_dim        = 40;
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

r0       = Bz_base_mT - target_mT;     % residual (base - target)
r0_norm2 = sum(r0.^2);

%% ================== 2) Precompute single-ring lib (cache) ==================
lib = precompute_ring_axis_lib_nOff( ...
    libFile, R_grid, Z_grid, A_grid, nOff_grid, ...
    block_side, radius_axis, z_step_axis);

Ncand = size(lib.BzAxis,2);
fprintf('[LIB] Loaded Ncand=%d\n', Ncand);

%% ================== 3) Group by position (R,Z) ==================
[posXY, posGroups] = group_candidates_by_position(lib.R, lib.Z);
P = size(posXY,1);
fprintf('[POS] Unique positions P=%d\n', P);

%% ================== 4) Build / load valid triplets of positions ==================
if exist(tripletFile,'file')
    tmp = load(tripletFile);
    if isfield(tmp,'triplets') && isfield(tmp,'posXY') && isequal(tmp.posXY, posXY) ...
            && isfield(tmp,'exclusionDist') && tmp.exclusionDist == exclusionDist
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

%% ================== 5) Fully exhaustive search over triplets ==================
B = double(lib.BzAxis);                 % [NzAxis x Ncand]
n2 = sum(B.^2, 1);                      % [1 x Ncand]
d0 = (r0.' * B);                        % [1 x Ncand]

best.sse    = inf;
best.idx    = zeros(3,1);
best.pos    = zeros(3,1);
best.errMax = inf;

fprintf('[SEARCH] Triplets=%d (fully exhaustive inside each triplet)\n', size(triplets,1));

for t = 1:size(triplets,1)
    p = triplets(t,1); q = triplets(t,2); r = triplets(t,3);

    idxP = posGroups{p}; idxQ = posGroups{q}; idxR = posGroups{r};
    if isempty(idxP) || isempty(idxQ) || isempty(idxR), continue; end

    BP = B(:, idxP);  BQ = B(:, idxQ);  BR = B(:, idxR);
    n2P = n2(idxP);   n2Q = n2(idxQ);   n2R = n2(idxR);
    d0P = d0(idxP);   d0Q = d0(idxQ);   d0R = d0(idxR);

    % Cross terms
    crossPQ = BP.' * BQ;       % [Mp x Mq]
    crossPR = BP.' * BR;       % [Mp x Mr]
    crossQR = BQ.' * BR;       % [Mq x Mr]

    % Base part for (i,j): r0^2 + ||Bi||^2+||Bj||^2 + 2*r0'Bi+2*r0'Bj + 2*Bi'Bj
    aP = (n2P(:) + 2*d0P(:));              % [Mp x 1]
    aQ = (n2Q(:) + 2*d0Q(:));              % [Mq x 1]
    basePair = r0_norm2 + bsxfun(@plus, aP, aQ.') + 2*crossPQ;  % [Mp x Mq]

    % R-only constant: ||Bk||^2 + 2*r0'Bk
    constR = (n2R + 2*d0R);                % [1 x Mr]

    % For each i in P:
    % SSE(i,j,k) = basePair(i,j) + constR(k) + 2*Bi'Bk + 2*Bj'Bk
    % => for fixed i,j, best k is min over k of [constR + 2*crossPR(i,:) + 2*crossQR(j,:)]
    Mp = numel(idxP);
    for ip = 1:Mp
        Ti = constR + 2*crossPR(ip,:);                 % [1 x Mr]
        M  = bsxfun(@plus, 2*crossQR, Ti);             % [Mq x Mr]
        [minR_for_j, kBest_for_j] = min(M, [], 2);     % each j picks best k

        sseRow = basePair(ip,:).' + minR_for_j;        % [Mq x 1]
        [sseMin, iq] = min(sseRow);

        if sseMin < best.sse
            ik = kBest_for_j(iq);

            best.sse = sseMin;
            best.idx = [idxP(ip); idxQ(iq); idxR(ik)];
            best.pos = [p; q; r];

            Bfinal = Bz_base_mT + B(:,best.idx(1)) + B(:,best.idx(2)) + B(:,best.idx(3));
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
        lib.R(i), lib.Z(i), block_side, block_side, block_side, ...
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

FOV = [-300, 300];
try
    DrawMagnetization(loc_all, ang_all, dims_all, FOV, FOV, FOV, 'surface', []);
catch
    warning('DrawMagnetization not found or failed. Skipped.');
end

save('exhaustive3rings_150mT_result.mat', ...
    'target_mT_value','radius_axis','z_step_axis','z_axis','target_mT', ...
    'block_side','step','R_grid','Z_grid','A_grid','nOff_grid','exclusionDist', ...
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
              && isfield(lib,'nOff') && isfield(lib,'blockSize') ...
              && isfield(lib,'radius_axis') && isfield(lib,'z_step_axis') ...
              && isfield(lib,'R_grid') && isfield(lib,'Z_grid') && isfield(lib,'A_grid') && isfield(lib,'nOff_grid');

            if ok && isequal(lib.R_grid,R_grid) && isequal(lib.Z_grid,Z_grid) && isequal(lib.A_grid,A_grid) ...
                    && isequal(lib.nOff_grid,nOff_grid) && isscalar(lib.blockSize) && lib.blockSize==blockSize ...
                    && lib.radius_axis==radius_axis && lib.z_step_axis==z_step_axis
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

    BzAxis = zeros(NzAxis, Nc, 'single');
    weight = zeros(1, Nc, 'single');

    Rv = zeros(1, Nc, 'single');
    Zv = zeros(1, Nc, 'single');
    Av = zeros(1, Nc, 'single');
    Dv = zeros(1, Nc, 'int16');

    if isempty(gcp('nocreate')), parpool('local'); end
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
    lib.R      = double(Rv(:));
    lib.Z      = double(Zv(:));
    lib.angle  = double(Av(:));
    lib.nOff   = double(Dv(:));

    lib.blockSize  = double(blockSize);
    lib.R_grid     = R_grid;
    lib.Z_grid     = Z_grid;
    lib.A_grid     = A_grid;
    lib.nOff_grid  = nOff_grid;
    lib.radius_axis= radius_axis;
    lib.z_step_axis= z_step_axis;

    save(saveFile,'lib','-v7.3');
    fprintf('[SAVE] %s\n', saveFile);
end

function [posXY, posGroups] = group_candidates_by_position(R, Z)
    XY = [R(:), Z(:)];
    [posXY, ~, posID] = unique(XY, 'rows');     % posID in 1..P
    posGroups = accumarray(posID, (1:numel(posID))', [], @(v){v});
end

function triplets = build_valid_triplets(posXY, exclusionDist)
% Build all valid (p<q<r) triplets such that pairwise distance > exclusionDist

    P = size(posXY,1);
    conf = sparse(P,P);

    for p = 1:P
        d = hypot(posXY(:,1)-posXY(p,1), posXY(:,2)-posXY(p,2));
        qIdx = find(d <= exclusionDist & (1:P)' > p);
        if ~isempty(qIdx), conf(p, qIdx) = 1; end
    end
    conf = conf + conf.';  % symmetric

    triplets = zeros(0,3,'uint32');

    for p = 1:P-2
        badP = find(conf(p,:));
        for q = p+1:P-1
            if conf(p,q), continue; end
            badPQ = false(P,1);
            badPQ(badP) = true;
            badPQ(find(conf(q,:))) = true; %#ok<FNDSB>
            rList = find(~badPQ & ((1:P)' > q));
            if isempty(rList), continue; end
            triplets = [triplets; uint32([repmat(p,numel(rList),1), repmat(q,numel(rList),1), rList(:)])]; %#ok<AGROW>
        end
    end
end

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
% magnets per ring = pre_n0 - nOff (nOff in {0,2,4,8}, or any >=0 int)

    if nargin < 7 || isempty(nOff), nOff = 0; end
    nOff = max(0, round(nOff));

    pre_n0 = num_magnet(R_inner, x_dim);
    pre_n  = max(3, pre_n0 - nOff);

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
