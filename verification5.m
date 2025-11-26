%% 对每个 ring 扫描 offset & thick 并叠加 3D 曲面  
clear; close all;

% —— 基本参数 ——  
z_location0  = 100;             % 第一个环的初始 z 方向中心  
z_dimension  = 20;              % 环间隔（也是磁铁在 z 方向的长度）  
ring_offsets = 0 : z_dimension : 250;  % 每个环相对 z_location0 的偏移  

offsets = 185 : 1 : 350;        % y 方向 offset 范围  
thicks  = 0   : 1 : (350-185);  % 磁铁厚度范围  


FOV_z = -100 : 1 : 100;  
idx0   = find(FOV_z ==  0);     % z=0 索引  
idx100 = find(FOV_z == 100);    % z=100 索引  

% 预分配  
numO = numel(offsets);  
numT = numel(thicks);  
numR = numel(ring_offsets);

Values = nan(numO, numT, numR);

% —— 逐 ring 计算 Values(:,:,r) ——  
for r = 1 : numR
    z_loc = z_location0 + ring_offsets(r);
    for i = 1 : numO
        off = offsets(i);
        for j = 1 : numT
            th = thicks(j);
            if off + th > 350
                continue;  % 越界跳过
            end
            % y 方向中心 = off + th/2  
            y_loc = off + th/2;
            MT = MagTetris();
            MT = MT.AssignCuboid([0, y_loc, z_loc], [0,0,0], [1.43], [12, th, z_dimension]);
            [~, ~, Bz] = MT.Field2D(0, FOV_z, 0, 'x', 1);
            Bz_sum = Bz + flip(Bz);
            % 存储 z=0 与 z=100 差值  
            Values(i,j,r) = Bz_sum(idx0) - Bz_sum(idx100);
        end
    end
end

% —— 将 offset & thick 网格化 ——  
[OffG, ThickG] = meshgrid(offsets, thicks);

% —— 绘制叠加的 3D 曲面 ——  
figure; hold on; grid on;
colors = parula(numR);  % 不同 ring 用不同颜色
for r = 1 : numR
    surf(OffG', ThickG', Values(:,:,r), ...
         'FaceColor', colors(r,:), ...
         'FaceAlpha', 0.2, 'EdgeColor', 'none');
end
xlabel('offset (mm)');  
ylabel('thick (mm)');  
zlabel('B_z(0) - B_z(100) (T)');  
view(45,30);
legend(arrayfun(@(o) sprintf('ring @ %d mm', z_location0+o), ring_offsets, 'Uni',0), ...
       'Location','northeastoutside');
