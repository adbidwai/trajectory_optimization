clear; clc; close all;

%% 1. Parameters
param = struct;
param.n_rob = 2; 
param.dim = 3;   
param.nx = 12;   % [p1; v1; p2; v2]
param.nu = 6;    % [a1; a2]

% Initial and Final States
% Robot 1: [0,0,0] -> [10,10,5]
% Robot 2: [10,10,0] -> [0,0,5]
% (Swapping sides with slight elevation change)
p1_start = [0; 0; 0];    p1_goal = [10; 10; 5];
p2_start = [10; 10; 0];  p2_goal = [0; 0; 5];

param.x0 = [p1_start; zeros(3,1); p2_start; zeros(3,1)];
param.xf = [p1_goal;  zeros(3,1); p2_goal;  zeros(3,1)];

% Time and Discretization
param.tf = 10; 
param.N = 20; 
param.dt = param.tf / (param.N - 1);

% Limits
param.umax = 4;        % Max acceleration
param.velmax = 4;      % Max velocity
param.obst_cen = [5; 5; 2]; 
param.obst_rad = 2.5;  % Radius of obstacle
param.rob_rad = 0.5;   % Radius of robot (for inter-collision)
param.safe_dist = 1.5; % Safety distance between robots

%% 2. Dynamics (Double Integrator)
% Continuous: x_dot = [0 I; 0 0]x + [0; I]u
% Discrete (Exact ZOH):
% p(k+1) = p(k) + v(k)dt + 0.5*a(k)dt^2
% v(k+1) = v(k) + a(k)dt

A_blk = [eye(3), eye(3)*param.dt; zeros(3), eye(3)];
B_blk = [0.5*eye(3)*param.dt^2; eye(3)*param.dt];

% Combined system (Robot 1 + Robot 2)
param.Ad = blkdiag(A_blk, A_blk);
param.Bd = blkdiag(B_blk, B_blk);

%% 3. Initialization (Straight Line Guess)
x_bar = zeros(param.nx, param.N);
u_bar = zeros(param.nu, param.N-1);

for i = 1:param.nx
    x_bar(i, :) = linspace(param.x0(i), param.xf(i), param.N);
end

%% 4. Sequential Convex Programming (SCP) Loop
max_iter = 15;
tol = 1e-2;
tr_radius = 50; % Trust region radius

fprintf('Starting SCP Optimization...\n');

for iter = 1:max_iter
    yalmip('clear');
    
    % --- Variables ---
    x = sdpvar(param.nx, param.N, 'full');
    u = sdpvar(param.nu, param.N-1, 'full');
    
    % --- Cost Function ---
    % Minimize Control Effort + Deviation from previous trajectory (Trust Region)
    obj = 0;
    
    % --- Constraints ---
    constr = [];
    
    % 1. Boundary Conditions
    constr = [constr, x(:, 1) == param.x0];
    constr = [constr, x(:, param.N) == param.xf];
    
    for k = 1:param.N-1
        % 2. Dynamics
        constr = [constr, x(:, k+1) == param.Ad * x(:, k) + param.Bd * u(:, k)];
        
        % 3. Control Limits (Acceleration)
        % Using infinity norm (box constraint) for speed/robustness
        constr = [constr, -param.umax <= u(:, k) <= param.umax];
        
        % 4. Velocity Limits
        % v1 = x(4:6, k+1); v2 = x(10:12, k+1)
        constr = [constr, cone(x(4:6, k+1), param.velmax)];
        constr = [constr, cone(x(10:12, k+1), param.velmax)];
        
        % --- Linearized Collision Avoidance ---
        % We need the position from the PREVIOUS iteration (x_bar) to linearize
        
        % Robot 1 Position (current var and prev val)
        p1 = x(1:3, k+1); 
        p1_prev = x_bar(1:3, k+1);
        
        % Robot 2 Position
        p2 = x(7:9, k+1);
        p2_prev = x_bar(7:9, k+1);
        
        % A. Obstacle Avoidance (Convexification)
        % Constraint: ||p - c|| >= R
        % Linearized: ||p_prev - c|| + n' * (p - p_prev) >= R
        % where n is the normalized vector pointing from obstacle to robot
        
        % For Robot 1
        vec_o1 = p1_prev - param.obst_cen;
        dist_o1 = norm(vec_o1);
        if dist_o1 < 1e-3, vec_o1 = [1;0;0]; dist_o1 = 1; end % Prevent div/0
        normal_o1 = vec_o1 / dist_o1;
        constr = [constr, dist_o1 + normal_o1' * (p1 - p1_prev) >= param.obst_rad + param.rob_rad];
        
        % For Robot 2
        vec_o2 = p2_prev - param.obst_cen;
        dist_o2 = norm(vec_o2);
        if dist_o2 < 1e-3, vec_o2 = [1;0;0]; dist_o2 = 1; end
        normal_o2 = vec_o2 / dist_o2;
        constr = [constr, dist_o2 + normal_o2' * (p2 - p2_prev) >= param.obst_rad + param.rob_rad];
        
        % B. Inter-Robot Collision Avoidance
        % Constraint: ||p1 - p2|| >= R_safe
        % Linearized: ||p1_prev - p2_prev|| + n' * ((p1 - p2) - (p1_prev - p2_prev)) >= R_safe
        
        vec_r = p1_prev - p2_prev;
        dist_r = norm(vec_r);
        if dist_r < 1e-3, vec_r = [1;0;0]; dist_r = 1; end
        normal_r = vec_r / dist_r;
        
        constr = [constr, dist_r + normal_r' * ((p1 - p2) - (p1_prev - p2_prev)) >= param.safe_dist];
        
        % --- Objective Accumulation ---
        % Minimize Acceleration^2
        obj = obj + (u(:,k)' * u(:,k));
        
        % Trust Region (Soft constraint to keep linearization valid)
        % Penalize deviation from x_bar
        obj = obj + 10 * ((x(:,k) - x_bar(:,k))' * (x(:,k) - x_bar(:,k)));
    end
    
    % --- Solve ---
    % Use 'mosek' if available, otherwise 'quadprog' or 'fmincon' (via YALMIP standard)
    options = sdpsettings('verbose', 0, 'solver', 'mosek'); 
    sol = optimize(constr, obj, options);
    
    if sol.problem ~= 0
        warning('Solver warning: %s', sol.info);
    end
    
    % --- Update ---
    x_opt = value(x);
    u_opt = value(u);
    
    % Check Convergence
    diff = norm(x_opt - x_bar, 'fro');
    fprintf('Iter %d: Deviation = %.4f\n', iter, diff);
    
    x_bar = x_opt;
    u_bar = u_opt;
    
    if diff < tol
        fprintf('Converged!\n');
        break;
    end
end

%% 5. Plotting
figure('Position', [100, 100, 1000, 800], 'Color', 'w');
hold on; grid on; axis equal; view(3);

% Draw Obstacle
[Xs, Ys, Zs] = sphere(30);
surf(Xs*param.obst_rad + param.obst_cen(1), ...
     Ys*param.obst_rad + param.obst_cen(2), ...
     Zs*param.obst_rad + param.obst_cen(3), ...
     'FaceColor', [0.8 0.2 0.2], 'EdgeColor', 'none', 'FaceAlpha', 0.6);

% Plot Trajectories
p1_opt = x_bar(1:3, :);
p2_opt = x_bar(7:9, :);

plot3(p1_opt(1,:), p1_opt(2,:), p1_opt(3,:), 'b-o', 'LineWidth', 2, 'DisplayName', 'Robot 1');
plot3(p2_opt(1,:), p2_opt(2,:), p2_opt(3,:), 'g-o', 'LineWidth', 2, 'DisplayName', 'Robot 2');

% Start/Goal markers
plot3(param.x0(1), param.x0(2), param.x0(3), 'bs', 'MarkerFaceColor', 'b', 'DisplayName', 'R1 Start');
plot3(param.xf(1), param.xf(2), param.xf(3), 'bx', 'LineWidth', 3, 'DisplayName', 'R1 Goal');
plot3(param.x0(7), param.x0(8), param.x0(9), 'gs', 'MarkerFaceColor', 'g', 'DisplayName', 'R2 Start');
plot3(param.xf(7), param.xf(8), param.xf(9), 'gx', 'LineWidth', 3, 'DisplayName', 'R2 Goal');

xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
title('Multi-Robot 3D Trajectory Optimization (SCP)');
legend('Obstacle', 'Robot 1', 'Robot 2', 'Start', 'Goal');
lighting gouraud; camlight;

% Velocity Profile Check
figure;
v1_norm = sqrt(sum(x_bar(4:6,:).^2, 1));
v2_norm = sqrt(sum(x_bar(10:12,:).^2, 1));
plot(linspace(0, param.tf, param.N), v1_norm, 'b', 'LineWidth', 2); hold on;
plot(linspace(0, param.tf, param.N), v2_norm, 'g', 'LineWidth', 2);
yline(param.velmax, 'r--');
xlabel('Time (s)'); ylabel('Speed (m/s)');
legend('Robot 1', 'Robot 2', 'Max Speed');
title('Velocity Profiles');
grid on;