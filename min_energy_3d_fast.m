clear; clc; close all;

% 3D with fast. discard this idea in my opinion

%% 1. Parameters
param = struct;
param.nx = 6;      % # of states (x, y, z, vx, vy, vz)
param.nu = 3;      % # of inputs (ax, ay, az)
param.x0hat = zeros(param.nx, 1);       % initial state
param.xfhat = [10; 10; 10; 0; 0; 0];    % final state
param.tf = 10;     % final time
param.N = 30;      % # of discretization points (Increased for smoothness)
param.dt = param.tf / (param.N - 1);
param.tstamps = linspace(0, param.tf, param.N); 

param.umax = 3 * ones(param.nu, 1);  % Input bounds
param.umin = -param.umax;
param.velmax = 2.0;                  % Max velocity
param.obst_cen = [5; 5; 5];          % Obstacle center
param.obst_rad = 2.5;                % Obstacle radius

% Continuous-time Linear Dynamics (Double Integrator)
param.Ac = [zeros(3,3), eye(3); zeros(3,6)];
param.Bc = [zeros(3,3); eye(3)];

% Mappings
param.xbar2pos = [eye(3), zeros(3,3)];
param.xbar2vel = [zeros(3,3), eye(3)];

% Pre-allocate arrays
Ak = zeros(param.nx+2, param.nx+2, param.N-1);
Bk = zeros(param.nx+2, param.nu, param.N-1);
ck = zeros(param.nx+2, param.N-1);

%% 2. Initialization (Curved Guess)
% Trick 2: Don't initialize straight through the obstacle.
% We create a spline that curves slightly in the Y-direction.
mid_point = [5; 8; 5; 1; 0; 1]; % Waypoint around obstacle
xi_tilde = zeros(param.nx+2, param.N);

% Spline interpolation for initial guess
t_guess = [0, 0.5, 1];
waypoints = [param.x0hat, mid_point, param.xfhat];
for i = 1:param.nx
    xi_tilde(i, :) = spline(t_guess, waypoints(i,:), linspace(0,1,param.N));
end

% Initial controls (zero)
eta_tilde = zeros(param.nu, param.N-1); 

%% 3. Prox-Linear Optimization Loop
maxiter = 50;      % Max iterations (usually converges in <10 now)
eps_tol = 1e-2;    % Convergence tolerance
gam = 50;          % Penalty weight
rho = 1/gam;       % Trust region weight
eps_path = 1e-4;   % Constraint tolerance

fprintf('Starting Optimization...\n');

for iter = 1:maxiter
    % --- Linearization Phase (Fast RK4 + Analytical Gradients) ---
    for k = 1:param.N-1
        x_curr = xi_tilde(1:param.nx, k);
        u_curr = eta_tilde(:, k);
        
        % 1. RK4 Integration for Next State Prediction
        k1 = dyn_func(x_curr, u_curr, param);
        k2 = dyn_func(x_curr + 0.5*param.dt*k1, u_curr, param);
        k3 = dyn_func(x_curr + 0.5*param.dt*k2, u_curr, param);
        k4 = dyn_func(x_curr + param.dt*k3, u_curr, param);
        x_next_pred = x_curr + (param.dt/6)*(k1 + 2*k2 + 2*k3 + k4);
        
        % 2. Analytical Jacobians for Cost/Dynamics
        [f_aug, A_aug, B_aug] = get_aug_jacobians(x_curr, u_curr, param);
        
        % 3. Discretize (Euler Approximation for Sensitivity is sufficient for SCP)
        Ak(:,:,k) = eye(param.nx+2) + A_aug * param.dt;
        Bk(:,:,k) = B_aug * param.dt;
        
        % 4. Compute Linearization Offset (ck)
        % We need the "nonlinear" evolution of the augmented state (including cost)
        % Cost states (7 & 8) are purely accumulators, so we integrate f_aug
        cost_derivs = f_aug(param.nx+1:end); 
        
        % Predicted full state at k+1 based on nonlinear model
        xi_next_nonlinear = [x_next_pred; xi_tilde(param.nx+1:end, k) + cost_derivs * param.dt];
        
        % ck = f(x_bar, u_bar) - A_bar * x_bar - B_bar * u_bar
        ck(:, k) = xi_next_nonlinear - Ak(:,:,k) * xi_tilde(:, k) - Bk(:,:,k) * eta_tilde(:, k);
    end
    
    % --- Optimization Phase (YALMIP) ---
    yalmip('clear')
    
    xi = sdpvar(param.nx+2, param.N, 'full');
    eta = sdpvar(param.nu, param.N-1, 'full');
    q = sdpvar(param.nx+2, param.N-1, 'full'); % Virtual control for slack
    
    constr = [];
    
    % Boundary Conditions
    constr = [constr, xi(:, 1) == [param.x0hat; 0; 0]];
    constr = [constr, xi(1:param.nx, param.N) == param.xfhat];
    
    for k = 1:param.N-1
        % Linearized Dynamics constraint
        constr = [constr, xi(:, k+1) == Ak(:,:,k)*xi(:,k) + Bk(:,:,k)*eta(:,k) + ck(:,k) + q(:,k)];
        
        % Input Constraints
        constr = [constr, param.umin <= eta(:,k) <= param.umax];
        
        % Slack variable positivity
        constr = [constr, q(:,k) >= 0]; % Only positive slack needed for soft-constraint formulation
    end
    
    % Enforce Hard Constraints on Virtual States (Accumulated Penalty should be low)
    constr = [constr, xi(param.nx+1:end, :) <= eps_path];
    
    % Objective Function
    % Minimize: Energy + Slack Penalty + Trust Region (Proximal term)
    obj = sum(sum(eta.^2)) + ... % Min Energy
          gam * sum(sum(q)) + ... % Heavy penalty on dynamics violation
          (0.5/rho) * (sum(sum((xi - xi_tilde).^2)) + sum(sum((eta - eta_tilde).^2))); % Trust region
          
    options = sdpsettings('verbose', 0, 'solver', 'mosek'); 
    % If you don't have MOSEK, use 'quadprog' or 'osqp'
    
    sol = optimize(constr, obj, options);
    
    if sol.problem ~= 0
        warning('Solver warning: %s', sol.info);
    end
    
    % --- Updates ---
    xi_new = value(xi);
    eta_new = value(eta);
    
    % Calculate step size
    step_norm = norm(xi_new - xi_tilde, 'fro') + norm(eta_new - eta_tilde, 'fro');
    slack_norm = sum(sum(value(q)));
    
    fprintf('Iter %d | Slack: %.4e | Step: %.4e\n', iter, slack_norm, step_norm);
    
    if step_norm < eps_tol && slack_norm < eps_tol
        fprintf('Converged in %d iterations.\n', iter);
        xi_tilde = xi_new;
        eta_tilde = eta_new;
        break;
    end
    
    xi_tilde = xi_new;
    eta_tilde = eta_new;
end

%% 4. Plotting Results
x_opt = xi_tilde(1:param.nx, :);
u_opt = eta_tilde;

% --- Plot 1: 3D Trajectory ---
figure('Position', [100, 100, 800, 600], 'Color', 'w')
% Draw Obstacle
[X, Y, Z] = sphere(30);
surf(X*param.obst_rad + param.obst_cen(1), ...
     Y*param.obst_rad + param.obst_cen(2), ...
     Z*param.obst_rad + param.obst_cen(3), ...
     'FaceColor', [0.8 0.2 0.2], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
hold on
% Plot Path
plot3(x_opt(1,:), x_opt(2,:), x_opt(3,:), 'b.-', 'LineWidth', 2, 'MarkerSize', 15);
plot3(param.x0hat(1), param.x0hat(2), param.x0hat(3), 'go', 'MarkerSize', 10, 'LineWidth', 3);
plot3(param.xfhat(1), param.xfhat(2), param.xfhat(3), 'ko', 'MarkerSize', 10, 'LineWidth', 3);

% Decorations
grid on; axis equal;
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
title(sprintf('Optimal Trajectory (Converged in %d iters)', iter));
view(3); camlight; lighting gouraud;
legend('Obstacle', 'Trajectory', 'Start', 'Goal');

% --- Plot 2: Velocity & Input ---
figure('Position', [920, 100, 600, 600], 'Color', 'w')
subplot(2,1,1);
speed = sqrt(sum(x_opt(4:6,:).^2, 1));
plot(param.tstamps, speed, 'b-', 'LineWidth', 2); hold on;
yline(param.velmax, 'r--', 'Max Speed');
ylabel('Speed (m/s)'); title('Velocity Profile'); grid on;

subplot(2,1,2);
stairs(param.tstamps(1:end-1), u_opt', 'LineWidth', 1.5);
ylabel('Input (m/s^2)'); xlabel('Time (s)'); title('Control Inputs');
legend('u_x', 'u_y', 'u_z'); grid on;


%% 5. Helper Functions (Placed at end of script)

function dx = dyn_func(x, u, param)
    % Simple Double Integrator: x_dot = v, v_dot = u
    dx = param.Ac * x + param.Bc * u;
end

function [f_aug, A_aug, B_aug] = get_aug_jacobians(x, u, param)
    % Calculates Augmented Dynamics and Analytical Jacobians
    
    % 1. Extract Info
    pos = x(1:3);
    vel = x(4:6);
    
    % 2. Constraint Violations
    % Obstacle: 1 - ||d||^2 / R^2 <= 0
    dist_sq = sum((pos - param.obst_cen).^2);
    g_obst = 1 - dist_sq / (param.obst_rad^2);
    
    % Velocity: ||v||^2 / Vmax^2 - 1 <= 0
    vel_sq = sum(vel.^2);
    g_vel = vel_sq / (param.velmax^2) - 1;
    
    % 3. Penalty Terms (0.5 * max(0, g)^2)
    pen_obst = 0.5 * max(0, g_obst)^2;
    pen_vel  = 0.5 * max(0, g_vel)^2;
    pen_input = 0.5 * sum(u.^2); % Cost of input (optional to linearize)
    
    % Augmented State Dynamics f_aug
    dx_phys = param.Ac * x + param.Bc * u;
    f_aug = [dx_phys; 
             pen_vel + pen_obst;  % State 7: Constraints accumulation
             pen_input];          % State 8: Input cost accumulation
             
    % 4. Analytical Gradients
    A_aug = zeros(param.nx+2);
    B_aug = zeros(param.nx+2, param.nu);
    
    % Physical blocks
    A_aug(1:param.nx, 1:param.nx) = param.Ac;
    B_aug(1:param.nx, :) = param.Bc;
    
    % Gradient of Obstacle Penalty
    if g_obst > 0
        % Chain rule: d/dx (0.5 * g^2) = g * dg/dx
        dg_dpos = -2 * (pos - param.obst_cen)' / (param.obst_rad^2);
        grad_obst = g_obst * [dg_dpos, zeros(1,3)];
        A_aug(param.nx+1, 1:6) = A_aug(param.nx+1, 1:6) + grad_obst;
    end
    
    % Gradient of Velocity Penalty
    if g_vel > 0
        dg_dvel = 2 * vel' / (param.velmax^2);
        grad_vel = g_vel * [zeros(1,3), dg_dvel];
        A_aug(param.nx+1, 1:6) = A_aug(param.nx+1, 1:6) + grad_vel;
    end
    
    % Gradient of Input Cost
    B_aug(param.nx+2, :) = u'; % d/du (0.5 u^T u) = u^T
end