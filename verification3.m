%% 批量扫描 offset 并绘制 Bz(z) 曲线  
clear; close all;

thick       = 100;                % 固定磁铁厚度为 100 mm  
z_dimension = 20;                 % 磁铁在 z 方向上的长度  
z_location  = 100;                % 在 z 方向上相对于中心的偏移  
FOV_z       = -100 : 1 : 100;     % z 方向测点范围  

surface = 'x';  % x = 常数面（即 y–z 平面）  
FOV_x   = 0;    % x 固定为 0  
FOV_y   = 0;    % y 固定为 0  

figure; hold on; grid on;
colormap(parula(11));  % 预设 11 种颜色（offset 从 0 到 100 共 11 步）
legend_entries = {};

% 循环 let offset 从 0 到 100，步长 10  
for offset = 0 : 10 : 100
    % —— 定义磁铁在 y 方向的新位置 ——  
    y_loc = 185 + thick/2 + offset;
    loc_all_list   = [0, y_loc, z_location];
    angle_all      = [0, 0, 0];
    magnet_dim_all = [12, thick, z_dimension];
    Br_all         = [1.43];
    
    MT = MagTetris();
    MT = MT.AssignCuboid(loc_all_list, angle_all, Br_all, magnet_dim_all);
    
    n_per_group = 1;
    [~, ~, Bz] = MT.Field2D(FOV_y, FOV_z, FOV_x, surface, n_per_group);
    Bz_mirror = flip(Bz);
    Bz_sum    = Bz + Bz_mirror;
    
    plot(FOV_z, Bz_sum * 1e3, 'LineWidth', 1.2);
    legend_entries{end+1} = sprintf('offset = %d mm', offset); %#ok<SAGROW>
end

% —— 图形美化 ——  
xlabel('z (mm)', 'FontSize', 12);  
ylabel('B_z (mT)', 'FontSize', 12);  
legend(legend_entries, 'Location', 'best');

