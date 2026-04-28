script_dir = fileparts(mfilename('fullpath'));
data_file = fullfile(script_dir, '..', 'data', 'mass_history.csv');

% Read mass history data: time, total mass.
data = readmatrix(data_file);
time = data(:,1);
mass = data(:,2);

figure;
plot(time, mass, '-o');
xlabel('Time');
ylabel('Total Mass');
title('Mass Conservation');
grid on;
