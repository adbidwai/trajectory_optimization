% Gradient Cylinder & Wireframe Cuboid
clear; clc; close all;

% --- 1. Define Colors ---
% Previous Periwinkle for the Cuboid
colorCuboid = [0.65, 0.65, 0.95]; 

% Define the Gradient Colors for the Cylinder (Pink to Purple)
pinkColor   = [0.9, 0.2, 0.8];
purpleColor = [0.4, 0.1, 0.7];

% --- 2. Setup Mesh Grid ---
numPoints = 60; % Increased resolution for smoother gradient
eta = linspace(-pi/2, pi/2, numPoints);
omega = linspace(-pi, pi, numPoints);
[ETA, OMEGA] = meshgrid(eta, omega);

figure('Color', 'white', 'Position', [100, 100, 1000, 500]);

% ==========================================
% SUBPLOT 1: GRADIENT CYLINDER
% ==========================================
e1_cyl = 0.1; 
e2_cyl = 1.0; 

% Generate Cylinder Data
[x1, y1, z1] = getSuperellipsoid(ETA, OMEGA, 2, 2, 4, e1_cyl, e2_cyl);

subplot(1, 2, 1);

% Plot the mesh
h1 = mesh(x1, y1, z1);

% --- GRADIENT MAGIC ---
% We map the color to the X-coordinate (horizontal gradient)
% 'CData' determines the color value at each point
set(h1, 'CData', x1); 
set(h1, 'FaceColor', 'none'); 
set(h1, 'EdgeColor', 'interp'); % This tells MATLAB to interpolate colors along the lines

% Create a custom colormap that blends from Pink to Purple
% 256 steps between the two colors
r = linspace(purpleColor(1), pinkColor(1), 256)';
g = linspace(purpleColor(2), pinkColor(2), 256)';
b = linspace(purpleColor(3), pinkColor(3), 256)';
customMap = [r, g, b];
colormap(subplot(1,2,1), customMap); % Apply only to this subplot

axis equal; grid on;
title('Gradient Cylinder (Pink to Purple)');
view(0, 10); % Front view to see the gradient clearly

% ==========================================
% SUBPLOT 2: CUBOID (Solid Color)
% ==========================================
e1_box = 0.1; 
e2_box = 0.1; 

[x2, y2, z2] = getSuperellipsoid(ETA, OMEGA, 3, 2, 2, e1_box, e2_box);

subplot(1, 2, 2);
h2 = mesh(x2, y2, z2);

% Solid color for the cuboid
set(h2, 'EdgeColor', colorCuboid, 'FaceColor', 'none');

axis equal; grid on;
title('Cuboid (Periwinkle)');
view(45, 30);


% ==========================================
% HELPER FUNCTION
% ==========================================
function [x, y, z] = getSuperellipsoid(ETA, OMEGA, a, b, c, e1, e2)
    cosEta = cos(ETA);
    sinEta = sin(ETA);
    cosOmega = cos(OMEGA);
    sinOmega = sin(OMEGA);

    x = a .* sign(cosEta) .* (abs(cosEta).^e1) .* sign(cosOmega) .* (abs(cosOmega).^e2);
    y = b .* sign(cosEta) .* (abs(cosEta).^e1) .* sign(sinOmega) .* (abs(sinOmega).^e2);
    z = c .* sign(sinEta) .* (abs(sinEta).^e1);
end