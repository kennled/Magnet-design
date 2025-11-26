clear; close all;

thick     = 100;       % 固定磁铁在 y 方向的厚度
z_location = 100;     % z 方向偏移
FOV_x     = 0;        % x 固定为 0
FOV_y     = 0;        % y 固定为 0
surface   = 'x';      % x = 常数面（y–z 平面）
n_per_group = 1;      % 默认即可

figure; hold on; grid on;
colormap(parula(9));  % 预设多种颜色

legend_entries = {};  % 储存图例文字

% 循环让 z_dimension 取 10:5:50
for z_dimension = 10 : 5: 50
    % —— 1. 计算 FOV_z ——  
    % 对应上一段代码：FOV_z = -z_dimension/2-50 : 1 : z_dimension/2+50
    FOV_z = -100 : 1 :  100;
    
    % —— 2. 定义磁铁几何信息 ——  
    % 磁铁中心在 (x=0, y=185+thick/2, z=z_dimension/2+z_location)
    loc_all_list   = [ 0, 185 + thick/2, z_location ];
    angle_all      = [ 0, 0, 0 ];
    magnet_dim_all = [ 12, thick, z_dimension ];
    Br_all         = [ 1.43 ];
    
    MT = MagTetris();
    MT = MT.AssignCuboid(loc_all_list, angle_all, Br_all, magnet_dim_all);
    
    % —— 3. 用 Field2D 在 (x=0, y=0) 处沿 z 轴取场 ——  
    [~, ~, Bz] = MT.Field2D(FOV_y, FOV_z, FOV_x, surface, n_per_group);
    
    % —— 4. 绘图 ——  
    plot(FOV_z, Bz * 1e3, 'LineWidth', 1.2);
    legend_entries{end+1} = sprintf('z\\_dim = %d mm', z_dimension); %#ok<SAGROW>
end

% —— 图形标注 ——  
xlabel('z (mm)', 'FontSize', 12);  
ylabel('B_z (mT)', 'FontSize', 12);  
legend(legend_entries, 'Location', 'best');
move the datapoints for z_dimension left for z_dimension just modified the plot and x axis will be off set