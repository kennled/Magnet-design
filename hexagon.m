
d_c = 12 * sqrt(2);
R = d_c*15;
y_cut = 150;
center = [0, 0];
theta_full = linspace(0, pi, 1000);
circle_x = R * cos(theta_full);
circle_y = R * sin(theta_full);
x_r = sqrt(R^2 - y_cut^2);

% 画半圆和y_cut线
figure; hold on; axis equal;
plot(circle_x, circle_y, 'k-', 'LineWidth', 1.5);
plot([-x_r x_r], [y_cut y_cut], 'r--', 'LineWidth', 1.5);

% 计算填充区域总面积
theta_cap = 2 * acos(y_cut / R);  % 单位：弧度
A_total = (theta_cap / (2*pi)) * pi * R^2 - sqrt(R^2 - y_cut^2) * y_cut;

% 六角密堆积生成
dx = d_c;
dy = sqrt(3) * d_c/2;
[xg, yg] = meshgrid(-d_c*15:dx:d_c*15, 0:dy:R);
xg(2:2:end, :) = xg(2:2:end, :) + d_c/2;

dist = sqrt((xg - center(1)).^2 + (yg - center(2)).^2);
in_halfcircle = yg >= y_cut & dist <= R;
x_fill = xg(in_halfcircle);
y_fill = yg(in_halfcircle);

% 找分界线：从R向下减直到面积达到 2/3 和 1/3
r_upper = R;
r1 = NaN; r2 = NaN;

for r = R:-1:5
    theta_r = 2 * acos(y_cut / r);
    if y_cut > r
        continue; % 防止 sqrt 为复数
    end
    A = (theta_r / (2*pi)) * pi * r^2 - sqrt(r^2 - y_cut^2) * y_cut;
    if isnan(r1) && A <= (2/3) * A_total
        r1 = r;
    end
    if isnan(r2) && A <= (1/3) * A_total
        r2 = r;
        break;  % 找到r2即可结束
    end
end

% 输出找到的分界圆半径
fprintf('r1 (2/3 area) = %.2f\n', r1);
fprintf('r2 (1/3 area) = %.2f\n', r2);

% 分类区域
dist_fill = sqrt(x_fill.^2 + y_fill.^2);
idx1 = dist_fill > r1;
idx2 = dist_fill <= r1 & dist_fill > r2;
idx3 = dist_fill <= r2;

region1 = [x_fill(idx1), y_fill(idx1)];
region2 = [x_fill(idx2), y_fill(idx2)];
region3 = [x_fill(idx3), y_fill(idx3)];

% 画小圆
theta_circ = linspace(0, 2*pi, 100);
for i = 1:length(x_fill)
    xc = x_fill(i) + d_c/2 * cos(theta_circ);
    yc = y_fill(i) + d_c/2 * sin(theta_circ);
    plot(xc, yc, 'b', 'LineWidth', 0.3);
end

% 可视化区域
scatter(region1(:,1), region1(:,2), 10, 'r', 'filled');
scatter(region2(:,1), region2(:,2), 10, 'g', 'filled');
scatter(region3(:,1), region3(:,2), 10, 'm', 'filled');

title('disk packing');
legend('semi', 'y = 150', 'Region 1 ', 'Region 2 ', 'Region 3 ');

disp('Region 1:');
disp(region1);
disp('Region 2:');
disp(region2);
disp('Region 3:');
disp(region3);
