%% 批量扫描 thick 并绘制 Bz(z) 曲线
clear; close all;

z_dimension = 20;    % 磁铁在 z 方向上的长度
z_location  = 100;   % 在 z 方向上相对于中心的偏移
FOV_z = -100 : 1 : 100;   % z 方向测点范围

surface = 'x';       % x = 常数面（即 y–z 平面）
FOV_x = 0;           % x 固定为 0
FOV_y = 0;           % y 固定为 0

figure; hold on; grid on;
colormap(parula(10));   % 预设几种颜色

legend_entries = {};    % 用来存放图例文字

% 循环让 thick 从 5 到 50，步长 5
for thick = 5 : 10 : 100
    % —— 定义磁铁的几何信息 ——  
    loc_all_list   = [ 0, 185 + thick/2, z_location ];
    angle_all      = [ 0, 0, 0 ];
    magnet_dim_all = [ 12, thick, z_dimension ];
    Br_all         = [ 1.43 ];
    
    MT = MagTetris();
    MT = MT.AssignCuboid(loc_all_list, angle_all, Br_all, magnet_dim_all);
    
    n_per_group = 1;
    % 因为 FOV_y 和 FOV_x 都是单元素，Field2D 会返回 1×length(FOV_z) 的 Bz
    [~, ~, Bz] = MT.Field2D(FOV_y, FOV_z, FOV_x, surface, n_per_group);
    Bz_mirror = flip(Bz);             
    Bz_sum    = Bz + Bz_mirror;
    % 画出 Bz 随 z 的变化
    plot(FOV_z, Bz_sum * 1e3, 'LineWidth', 1.2);
    legend_entries{end+1} = sprintf('thick = %d mm', thick); %#ok<SAGROW>
end

% —— 图形美化 ——  
xlabel('z (mm)', 'FontSize', 12);  
ylabel('B_z (mT)', 'FontSize', 12);  
legend(legend_entries, 'Location', 'best');
