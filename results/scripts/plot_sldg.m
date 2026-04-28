script_dir = fileparts(mfilename('fullpath'));
data_file = fullfile(script_dir, '..', 'data', 'solution_data_1d.csv');

% Read 1D solution data: x, numerical solution, exact solution.
data = readmatrix(data_file);
x  = data(:,1);
uh = data(:,2);
ue = data(:,3);

figure;
plot(x, uh, 'b-', 'LineWidth', 1.5); 
hold on;
plot(x, ue, 'r--', 'LineWidth', 1.5);
hold off;
xlabel('x');
ylabel('u(x)');
legend('u_h (numerical)', 'u_e (exact)', 'Location', 'Best');
title('DG Numerical Solution vs Exact Solution');
xlim([0, 2*pi]);
grid on;
