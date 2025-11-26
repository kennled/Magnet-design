clear; close all;

thick        = 100;      % 固定磁铁在 y 方向的厚度 (mm)
z_dimension  = 20;       % 固定磁铁在 z 方向的长度 (mm)
z_location0  = 100;      % 初始 z 方向偏移 (mm)

FOV_x        = 0;
FOV_y        = 0;
surface      = 'x';      % 测量面：x=const (y–z 平面)
n_per_group  = 1;

figure; hold on; grid on;
colormap(parula(numel(10:z_dimension:250)));
legend_entries = {};

for offset = 0 : z_dimension : 250
    % —— 更新磁铁中心 z 坐标 ——  
    z_location = z_location0 + offset;
    loc_all_list   = [0, 185 + thick/2, z_location];
    angle_all      = [0, 0, 0];
    magnet_dim_all = [12, thick, z_dimension];
    Br_all         = [1.43];
    
    MT = MagTetris();
    MT = MT.AssignCuboid(loc_all_list, angle_all, Br_all, magnet_dim_all);
    
    % —— 测量区域 ——  
    FOV_z = -100 : 1 : 100;
    
    % —— 计算 Bz ——  
    [~, ~, Bz] = MT.Field2D(FOV_y, FOV_z, FOV_x, surface, n_per_group);
    Bz_mirror = flip(Bz);            % 关于 x=0 镜像  
    Bz_sum    = Bz + Bz_mirror;
    % —— 绘图：x 轴做平移，曲线向左“移动” offset ——  
    plot(FOV_z , Bz_sum * 1e3, 'LineWidth', 1.2);
    legend_entries{end+1} = sprintf('offset = %d mm', offset);
end

% —— 图形标注 ——  
xlabel('z (mm)', 'FontSize', 12);
ylabel('B_z (mT)',  'FontSize', 12);
legend(legend_entries, 'Location', 'best');
