clear; clc; close all;

%% 1. Environment Setup
param = struct;

% Start and Goal (Just for plotting markers)
param.x0hat = zeros(6, 1);       
param.xfhat = [4; 7; 0; 0; 0; 0]; 

% --- OBSTACLE DEFINITIONS ---

% Obstacle 1: Finite Cylinder
param.obs(1).type = 2; 
param.obs(1).cen  = [4; 4; 4];    
param.obs(1).dim  = [2; 0; 4];    % Radius=2, Half-Height=4

% Obstacle 2: Cuboid (Box)
param.obs(2).type = 3; 
param.obs(2).cen  = [7; 8; 2];    
param.obs(2).dim  = [1.5; 1.5; 2.0]; % [rx, ry, rz]

% Obstacle 3: Sphere
param.obs(3).type = 1; 
param.obs(3).cen  = [2; 7; 1.5];
param.obs(3).dim  = [1.5; 0; 0];  % Radius

%% 2. Plotting Routine
figure('Position', [100, 100, 1000, 800], 'Color', 'w')
hold on
grid on
axis equal
xlabel('X'); ylabel('Y'); zlabel('Z');
view(3)
xlim([-2 12]); ylim([-2 12]); zlim([0 12]);

% --- Draw Obstacles ---
for i = 1:length(param.obs)
    c = param.obs(i).cen;
    d = param.obs(i).dim;
    
    if param.obs(i).type == 1 % Sphere
        [X, Y, Z] = sphere(30);
        surf(X*d(1)+c(1), Y*d(1)+c(2), Z*d(1)+c(3), ...
             'FaceColor', 'r', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
             
    elseif param.obs(i).type == 2 % Finite Cylinder
        % 1. Plot SOLID "True" Cylinder (Visual Reference)
        [X, Y, Z] = cylinder(d(1), 30);
        Z = Z * (2*d(3)) - d(3); % Scale Z to [-Height, +Height]
        surf(X+c(1), Y+c(2), Z+c(3), ...
             'FaceColor', 'b', 'FaceAlpha', 0.1, 'EdgeColor', 'none');
        
        % 2. Plot WIREFRAME "Approximation" (Super-Ellipsoid: r^2 + z^10 = 1)
        z_vals = linspace(-d(3), d(3), 40);
        % Solve for radius at each height: r(z) = R * sqrt(1 - (z/H)^10)
        r_vals = d(1) * sqrt(1 - (z_vals./d(3)).^10); 
        
        [Theta, Z_grid] = meshgrid(linspace(0, 2*pi, 30), z_vals);
        [~, R_grid] = meshgrid(linspace(0, 2*pi, 30), r_vals);
        
        X_approx = R_grid .* cos(Theta) + c(1);
        Y_approx = R_grid .* sin(Theta) + c(2);
        Z_approx = Z_grid + c(3);
        
        mesh(X_approx, Y_approx, Z_approx, ...
             'EdgeColor', [1 0.8 0], 'FaceColor', 'none', 'EdgeAlpha', 0.5); % Yellow wireframe
             
    elseif param.obs(i).type == 3 % Cuboid
        % 1. Plot SOLID "True" Box (Visual Reference)
        % Define corners of a cube relative to center
        v = [-d(1) -d(2) -d(3);  d(1) -d(2) -d(3);  d(1)  d(2) -d(3); -d(1)  d(2) -d(3); ...
             -d(1) -d(2)  d(3);  d(1) -d(2)  d(3);  d(1)  d(2)  d(3); -d(1)  d(2)  d(3)];
        f = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
        v = v + c'; % Shift to center
        patch('Vertices', v, 'Faces', f, 'FaceColor', 'm', 'FaceAlpha', 0.1, 'EdgeColor', 'm');
        
        % 2. Plot WIREFRAME "Approximation" (TRUE Super-Ellipsoid)
        p = 10; % Power matching the ODE function
        
        % Create angle grids
        num_pts = 40;
        eta = linspace(-pi/2, pi/2, num_pts);
        omega = linspace(-pi, pi, num_pts);
        [ETA, OMEGA] = meshgrid(eta, omega);
        
        % Pre-calculate trig terms
        cos_eta = sign(cos(ETA)) .* abs(cos(ETA)).^(2/p);
        sin_eta = sign(sin(ETA)) .* abs(sin(ETA)).^(2/p);
        cos_omg = sign(cos(OMEGA)) .* abs(cos(OMEGA)).^(2/p);
        sin_omg = sign(sin(OMEGA)) .* abs(sin(OMEGA)).^(2/p);
        
        % Generate Coordinates
        X_se = d(1) * cos_eta .* cos_omg + c(1);
        Y_se = d(2) * cos_eta .* sin_omg + c(2);
        Z_se = d(3) * sin_eta + c(3);
        
        % Plot the mesh
        mesh(X_se, Y_se, Z_se, 'EdgeColor', [0 0.8 0], 'FaceColor', 'none', 'EdgeAlpha', 0.6);
    end
end

% --- Draw Start & Goal ---
plot3(param.x0hat(1), param.x0hat(2), param.x0hat(3), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
plot3(param.xfhat(1), param.xfhat(2), param.xfhat(3), 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k');

title('Environment: Solid = Actual Limit, Wireframe = Math Approximation')
legend('Sphere', 'Solid Cyl', 'Smooth Approx', 'Solid Box', 'Ellipsoid Approx', 'Start', 'Goal')