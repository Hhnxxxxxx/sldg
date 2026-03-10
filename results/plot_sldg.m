% 读取数据
data = readmatrix('solution_data.csv');
x  = data(:,1);
uh = data(:,2);
ue = data(:,3);

% 绘图
figure;
plot(x, uh, 'b-', 'LineWidth', 1.5); 
hold on;
% % plot(x, ue, 'r--', 'LineWidth', 1.5);
hold off;
xlabel('x');
ylabel('u(x)');
legend('u_h (数值解)', 'u_e (精确解)', 'Location', 'Best');
title('DG 数值解 vs 精确解');
xlim([0, 2*pi]);  % 如果你的域是 [0,2*pi]
grid on;
