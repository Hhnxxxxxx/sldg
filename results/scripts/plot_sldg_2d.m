clear; clc;

script_dir = fileparts(mfilename('fullpath'));
data_file = fullfile(script_dir, '..', 'data', '2d_solution_data.csv');

% Read 2D solution data and remove empty rows.
data = readmatrix(data_file);
data = data(all(~isnan(data),2),:);

x  = data(:,1);
y  = data(:,2);
uh = data(:,3);
ue = data(:,4);

numEleX = 100;  numEleY = 100;  numDof = 2;
NX = numEleX * numDof;  
NY = numEleY * numDof;
assert(numel(x)==NX*NY, "Unexpected number of 2D plot points.");

Xg  = reshape(x , NX, NY)';
Yg  = reshape(y , NX, NY)';
Zuh = reshape(uh, NX, NY)';
Zue = reshape(ue, NX, NY)';

figure;
h1 = surf(Xg, Yg, Zuh, ...
    'FaceColor', [0 0.4470 0.7410], ...
    'EdgeColor','none', ...
    'FaceAlpha', 0.7 );
hold on;
 h2 = surf(Xg, Yg, Zue, ...
     'FaceColor', [0.8500 0.3250 0.0980], ...
     'EdgeColor','none', ...
     'FaceAlpha', 0.4 );
hold off;

colormap([]);
xlabel('x'); ylabel('y'); zlabel('u');
legend([h1,h2], 'u_h (numerical)', 'u_e (exact)', 'Location','best');

view(45,30);
axis tight;
grid on;
