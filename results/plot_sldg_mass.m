% mass_plot.m
% 假设 mass_history.csv 在当前工作目录
data = readmatrix('mass_history.csv');
time = data(:,1);
mass = data(:,2);

% 1）总质量随时间曲线
figure;
plot(time, mass, '-o');
xlabel('Time');
ylabel('Total Mass');
title('Mass Conservation');
grid on;

