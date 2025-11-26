%% Genetic Algorithm Code (adapted enumeration)
tic;
load('allBz.mat');

ring_number=4;

radii_ranges_all = cell(ring_number,1);
gap_all          = cell(ring_number,1);
y_ranges_all     = cell(ring_number,1);

for ring = 1:ring_number
    radii_ranges_all{ring} = 0:12:300;
    gap_all{ring}          = 10:10:250;
    y_ranges_all{ring}     = 0:10;
end

for run_time=1:1
    %% 1) Construct allFields and allParams
    num_rings = ring_number;
    sampleVec = allBz{1}{1}(:)';
    L = numel(sampleVec);
    allFields = cell(num_rings,1);
    allParams = cell(num_rings,1);
    
    for ring = 1:num_rings
        R_list = radii_ranges_all{ring};
        gaps   = gap_all{ring};
        y_list = y_ranges_all{ring};
    
        % Rebuild params list matching allBz enumeration
        paramsList = [];
        for r_idx = 1:numel(R_list)
            R = R_list(r_idx);
            valid_gap_idx = (R + gaps) <= 300;
            gap_list = gaps(valid_gap_idx);
            for gi = 1:numel(gap_list)
                for yi = 1:numel(y_list)
                    if y_list(yi) == 0
                        if gi == 1
                            paramsList = [paramsList; R, gap_list(gi), 0];
                        end
                    else
                        paramsList = [paramsList; R, gap_list(gi), y_list(yi)];
                    end
                end
            end
        end
        nConfigs = size(paramsList,1);
    
        tmpFields = zeros(nConfigs, L);
        for cfg = 1:nConfigs
            fld = allBz{ring}{cfg};
            tmpFields(cfg,:) = fld(:)';
        end
    
        validCols = ~any(isnan(tmpFields),1);
        allFields{ring} = tmpFields(:, validCols);
        allParams{ring} = paramsList;
        fprintf('Ring %d: %d configs → %d valid cols\n', ring, nConfigs, sum(validCols));
    end
    
    %% 2) GA settings
    nvars   = num_rings;
    lb      = ones(1, nvars);
    ub      = cellfun(@(F) size(F,1), allFields);
    intcon  = 1:nvars;
    options = optimoptions('ga', 'Display', 'off', 'UseParallel', true, 'PopulationSize', 25000, 'MaxGenerations', 250, 'CrossoverFraction', 0.45, 'EliteCount', round(25000*0.10), 'PlotFcn', {@gaplotbestf});
    fun = @(x) gaObjective(x, allFields);
    
    %% 3) Run GA
    [x_opt, fval, exitflag, output, population, scores] = ga(fun, nvars, [], [], [], [], lb, ub, [], intcon, options);
    best_idx    = x_opt;
    best_params = zeros(num_rings,3);
    for i = 1:num_rings
        best_params(i,:) = allParams{i}(best_idx(i), :);
    end
    
    %% 4) Output results
    disp('Best parameters [R, gap, layers] per ring:');
    disp(best_params);
    fprintf('Best fitness = %.4f\n', fval);
    
    num_top = min(2500, numel(scores));
    [sorted_scores, idx_sort] = sort(scores, 'ascend');
    top_idx = idx_sort(1:num_top);
    resultMatrix = zeros(num_top, nvars*3 + 1);
    for i = 1:num_top
        indiv = population(top_idx(i), :);
        param_row = zeros(1, nvars*3);
        for k = 1:nvars
            param_row((k-1)*3+1 : k*3) = allParams{k}(indiv(k), :);
        end
        resultMatrix(i, :) = [param_row, sorted_scores(i)];
    end
    fname = sprintf('ga_top2500_run_%02d.mat', run_time);
    save(fname,'resultMatrix','population','scores');
    toc;
end

%% GA objective function
function f = gaObjective(x, allFields)
    comb = zeros(1, size(allFields{1},2));
    for k = 1:numel(allFields)
        idx  = round(x(k));
        comb = comb + allFields{k}(idx, :);
    end
    m = mean(comb);
    if m > 100 && m<160
        f = (max(comb) - min(comb)) / m;
    else
        f = inf;
    end
end
