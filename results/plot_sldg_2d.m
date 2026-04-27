clear; clc;

% 1. 读入并剔除空行
data = readmatrix('2d_solution_data.csv');
data = data(all(~isnan(data),2),:);

x  = data(:,1);
y  = data(:,2);
uh = data(:,3);
ue = data(:,4);

% 2. 网格尺寸（你在 C++ 里是这样排的）
numEleX = 100;  numEleY = 100;  numDof = 2;
NX = numEleX * numDof;  
NY = numEleY * numDof;
assert(numel(x)==NX*NY, "点数不对！");

% 3. reshape 回网格
Xg  = reshape(x , NX, NY)';   % NY 行 × NX 列
Yg  = reshape(y , NX, NY)';
Zuh = reshape(uh, NX, NY)';
Zue = reshape(ue, NX, NY)';

% 4. 同一张图里叠加两张 surface，用固定颜色
figure;
h1 = surf(Xg, Yg, Zuh, ...
    'FaceColor', [0 0.4470 0.7410], ...  % 默认的 MATLAB 蓝
    'EdgeColor','none', ...
    'FaceAlpha', 0.7 );
hold on;
 h2 = surf(Xg, Yg, Zue, ...
     'FaceColor', [0.8500 0.3250 0.0980], ... % 默认的 MATLAB 红
     'EdgeColor','none', ...
     'FaceAlpha', 0.4 );
hold off;

% 5. 美化
% shading interp;    % 关掉插值色块，因为我们已经用固定色
colormap([]);        % 清空全局 colormap 映射
xlabel('x'); ylabel('y'); zlabel('u');
legend([h1,h2], 'u_h (数值解)', 'u_e (精确解)', 'Location','best');

view(45,30);
axis tight;
grid on;
