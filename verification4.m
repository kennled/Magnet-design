%% 批量扫描 offset 和 thick 并绘制 3D 曲面  
clear; close all;

% 参数范围设定  
offsets = 185 : 1 : 350;                  % offset 从 185 到 350，步长 5  
thicks  = 0   : 1 : (350 - 185);          % thick 从 0 到 165，步长 5  
z_dimension = 20;                         % 磁铁在 z 方向长度  
z_location  = 300;                        % z 方向偏移  
FOV_z = -100 : 1 : 100;                   % z 测点范围  

% 预分配结果矩阵  
values = nan(numel(offsets), numel(thicks));  
idx0   = find(FOV_z ==  0);               % z = 0 的索引  
idx100 = find(FOV_z == 100);              % z = 100 的索引  

% 主循环  
for i = 1 : numel(offsets)
    for j = 1 : numel(thicks)
        off = offsets(i);
        th  = thicks(j);
        % 限制：offset + thick ≤ 350  
        if off + th > 350
            continue;
        end
        
        % 计算 y 方向中心位置  
        y_loc = off + th/2;
        loc_all_list   = [0, y_loc, z_location];
        angle_all      = [0, 0, 0];
        magnet_dim_all = [12, th, z_dimension];
        Br_all         = [1.43];
        
        % 建立磁铁模型并计算 Bz  
        MT = MagTetris();
        MT = MT.AssignCuboid(loc_all_list, angle_all, Br_all, magnet_dim_all);
        [~, ~, Bz] = MT.Field2D(0, FOV_z, 0, 'x', 1);
        Bz_mirror = flip(Bz);
        Bz_sum    = Bz + Bz_mirror;
        
        % 取 z=0 与 z=100 的差值  
        values(i,j) = Bz_sum(idx0) - Bz_sum(idx100);
    end
end

% 将网格展开用于绘图  
[OffGrid, ThickGrid] = meshgrid(offsets, thicks);

% 绘制 3D 曲面  
figure;
surf(OffGrid', ThickGrid', values, 'EdgeColor', 'none');
xlabel('offset (mm)');  
ylabel('thick (mm)');  
zlabel('B_z(0) - B_z(100) (T)');  
view(45,30);  
grid on;

