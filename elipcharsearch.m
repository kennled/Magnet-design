% 假设你已经运行完前面的计算并保存了 allBz.mat
load('allBz.mat', 'allBz');
radius_sphere = 100;    % 与前面脚本一致
y_steps = 0:5:100;      % 采样平面

% —— 选择 ring1, R_index=1 (R=185), Ka_index=1 (Ka=1), Kb_index=1 (Kb=1)
ring_idx = 5;
R_idx    = 20;   % 第一个 R 值
Ka_idx   = 3;   % 第一个 Ka 值
Kb_idx   = 1;   % 第一个 Kb 值
%% 

% 拿到 Bz 向量
Bz_vec = allBz{ring_idx}{R_idx}{Ka_idx, Kb_idx};

% 重构三维坐标
pts = [];
vals = [];
cnt = 1;
for s = 1:length(y_steps)
    yy = y_steps(s);
    r_circle = sqrt(radius_sphere^2 - yy^2);
    if r_circle == 0
        % —— 当球面顶点时，只计算一个点 —— 
        x = 0;
        z = 0;
        pts(cnt,:)  = [x, yy, z];
        vals(cnt)   = Bz_vec(cnt);
        cnt=cnt+1;
    else
    num_angles = round(2*pi * r_circle / 5 / 4);
    angles = linspace(0, pi/2, num_angles);
    for m = 1:length(angles)
        x = r_circle * cos(angles(m));
        z = r_circle * sin(angles(m));
        pts(cnt,:)  = [x, yy, z];
        vals(cnt)   = Bz_vec(cnt);
        cnt = cnt + 1;
    end
    end
end

% 画散点 + 色标
figure;
scatter3(pts(:,1), pts(:,2), pts(:,3), 36, vals, 'filled');
axis equal; grid on;
xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)');
title(sprintf('Ring %d, R=%.1f, Ka=%.1f, Kb=%.1f', ...
    ring_idx, 185 + (R_idx-1)*5, 1 + (Ka_idx-1)*0.1, 1 + (Kb_idx-1)*0.1));
DT = delaunayTriangulation(pts);
tri = DT.ConnectivityList;

% 绘制带插值的表面
figure;
h = trisurf(tri, pts(:,1), pts(:,2), pts(:,3), vals, ...
    'EdgeColor','none');   % 去掉网格线
shading interp;            % 插值着色，让表面光滑
colormap jet;              % 你可以换成 parula、hot 等
colorbar;
axis equal; grid on;
xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)');
title(sprintf('Ring %d Smooth Surface', ring_idx));