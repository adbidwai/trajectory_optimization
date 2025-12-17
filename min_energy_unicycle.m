clear; clc; close all;

%% Parameters
param = struct; 
param.nx = 3; % State: [x; y; theta]
param.nu = 2; % Input: [v; omega]

% Initial and Final States [x; y; theta]
param.x0hat = [0; 0; 0];      
param.xfhat = [10; 10; pi/2]; 

param.tf = 10; 
param.N = 20; % Increased discretization slightly for curvature
param.tstamps = linspace(0, param.tf, param.N);

% Input bounds: [max_linear_vel; max_angular_vel]
param.umax = [2.0; 1.5]; 
param.umin = [-0.5; -1.5]; % Allow small reverse speed, symm angular

% Obstacle
param.obst_cen = [5; 4.5]; 
param.obst_rad = 2.0; 

% Matrix mapping augmented state to position (x,y)
% Augmented state is [x; y; theta; cost_obst; cost_input]
param.xbar2pos = [eye(2), zeros(2, 1), zeros(2, 2)];

% Storage for linearization matrices
Ak = zeros(param.nx+2, param.nx+2, param.N-1); 
Bk = zeros(param.nx+2, param.nu, param.N-1);   
ck = zeros(param.nx+2, param.N-1);             

%% Prox-linear method
maxiter = 100; % Usually converges faster than 1000
eps_tol = 1e-2; 
gam = 5e1; % Penalty parameter
rho = 1/gam; 
eps_path = 1e-4; 

% Initialization: Straight line guess
xi_tilde = zeros(param.nx+2, param.N);
xi_tilde(1,:) = linspace(param.x0hat(1), param.xfhat(1), param.N);
xi_tilde(2,:) = linspace(param.x0hat(2), param.xfhat(2), param.N);
% Initialize inputs with some forward velocity
eta_tilde = zeros(param.nu, param.N-1);
eta_tilde(1,:) = 1.0; 

for iter = 1:maxiter
    % --- Linearization Phase ---
    for k = 1:param.N-1
        % Initial condition for ODE (State + STM + STM_B)
        init_val = [eta_tilde(:, k); xi_tilde(:, k); ...
                    reshape(eye(param.nx+2), [], 1); ...
                    reshape(zeros(param.nx+2, param.nu), [], 1)];
                    
        [~, int_hist] = ode45(@(t, y) unicycle_dyn_ode(t, y, param), ...
            [param.tstamps(k), param.tstamps(k+1)], init_val);
            
        coeff = int_hist(end, :)';
        xbar = coeff(param.nu+1:param.nu+param.nx+2);
        
        % Extract matrices
        idx_Ak_start = param.nu + param.nx + 3;
        idx_Ak_end = param.nu + (param.nx+2)*(param.nx+3);
        idx_Bk_start = param.nu + (param.nx+2)*(param.nx+3) + 1;
        idx_Bk_end = param.nu + (param.nx+2)*(param.nu + param.nx + 3);
        
        Ak(:, :, k) = reshape(coeff(idx_Ak_start:idx_Ak_end), param.nx+2, param.nx+2);
        Bk(:, :, k) = reshape(coeff(idx_Bk_start:idx_Bk_end), param.nx+2, param.nu);
        ck(:, k) = -Ak(:, :, k) * xi_tilde(:, k) - Bk(:, :, k) * eta_tilde(:, k) + xbar;
    end
    
    % --- Optimization Phase (SCP) ---
    yalmip('clear')
    
    xi = sdpvar(param.nx+2, param.N, 'full');
    eta = sdpvar(param.nu, param.N-1, 'full');
    q = sdpvar(param.nx+2, param.N-1, 'full'); % Virtual control slack
    r = sdpvar(param.nx+2, param.N-1, 'full'); % Virtual control slack
    
    % Boundary conditions (Hard constraint on start, Hard on end)
    constr = [xi(1:param.nx, 1) == param.x0hat, ...
              xi(4:5, 1) == 0, ...
              xi(1:param.nx, param.N) == param.xfhat];
              
    for k = 1:param.N-1
        % Linearized Dynamics Constraints
        constr = [constr, xi(:, k+1) == Ak(:, :, k) * xi(:, k) + Bk(:, :, k) * eta(:, k) + ck(:, k) + q(:, k) - r(:, k)];
        
        % Input Bounds
        constr = [constr, eta(:, k) <= param.umax, ...
                  eta(:, k) >= param.umin];
                  
        % Path constraint: Ensure accumulated cost (obstacle violation) stays low
        constr = [constr, xi(param.nx+1, k+1) <= eps_path]; 
    end
    
    constr = [constr, q >= 0, r >= 0];
    
    % Objective: Minimize final costs + penalties + trust region
    % xi(end, end) is the integrated energy cost
    obj = xi(end, end) + ...
          gam * sum(sum(q + r)) + ...
          (0.5/rho) * sum(sum((xi - xi_tilde).^2)) + ...
          (0.5/rho) * sum(sum((eta - eta_tilde).^2));
          
    options = sdpsettings('verbose', 0, 'solver', 'mosek');
    solution = optimize(constr, obj, options);
    
    if solution.problem ~= 0
        warning('Optimization issue: %s', solution.info);
    end
    
    xi_opt = value(xi);
    eta_opt = value(eta);
    constr_vio = sum(sum(value(q) + value(r)));
    
    step = (sum(sum((xi_opt - xi_tilde).^2)) + sum(sum((eta_opt - eta_tilde).^2)))^0.5;
    
    fprintf('Iter %d | Slack: %.4e | Step: %.4e\n', iter, constr_vio, step);

    if step <= eps_tol && constr_vio <= eps_tol
        fprintf('Converged.\n');
        break
    else
        xi_tilde = xi_opt;
        eta_tilde = eta_opt;
    end
end

%% Simulation and Plotting
xopt = zeros(param.nx, param.N);
xopt(:, 1) = param.x0hat;
x_hist = [];
t_hist = [];

% Simulate actual nonlinear dynamics with optimal inputs
for k = 1:param.N-1
    [t, int_hist] = ode45(@(t, y) unicycle_sim_ode(t, y, eta_opt(:, k)), ...
        [param.tstamps(k), param.tstamps(k+1)], xopt(:, k));
    x_hist = [x_hist, int_hist(2:end, :)'];
    t_hist = [t_hist, t(2:end, :)'];
    xopt(:, k+1) = x_hist(:, end);
end

% Plot 1: Trajectory X-Y
figure('Position', [100, 100, 700, 700])
rectangle('Position', [param.obst_cen(1)-param.obst_rad, param.obst_cen(2)-param.obst_rad, ...
    2*param.obst_rad, 2*param.obst_rad], 'Curvature', [1 1], ...
    'EdgeColor', 'k', 'FaceColor', [0.8 0.8 0.8], 'LineWidth', 1)
hold on
plot(x_hist(1, :), x_hist(2, :), 'b-', 'LineWidth', 2, 'DisplayName', 'Trajectory')
% Plot Orientation Quivers
% Extract velocity (v) from the optimal inputs (eta_opt)
% Note: eta_opt is shorter than xopt by 1, so we append the last input or 0
V_mag = [eta_opt(1, 1:2:end), 0]; 

quiver(xopt(1, 1:2:end), xopt(2, 1:2:end), ...
       V_mag .* cos(xopt(3, 1:2:end)), ...    % Scale x-component by speed
       V_mag .* sin(xopt(3, 1:2:end)), ...    % Scale y-component by speed
       0, ...                                 % Set scale to 0 to disable auto-scaling
       'r', 'LineWidth', 1.5, 'DisplayName', 'Velocity Vector');


quiver(xopt(1, 1:2:end), xopt(2, 1:2:end), cos(xopt(3, 1:2:end)), sin(xopt(3, 1:2:end)), ...
       0.5, 'r', 'LineWidth', 1.5, 'DisplayName', 'Heading');
scatter(param.x0hat(1), param.x0hat(2), 100, 'go', 'filled', 'DisplayName', 'Start');
scatter(param.xfhat(1), param.xfhat(2), 100, 'rx', 'LineWidth', 2, 'DisplayName', 'Goal');
legend; grid on; axis equal;
title('Unicycle Trajectory Optimization');
xlabel('X [m]'); ylabel('Y [m]');

% Plot 2: Inputs
figure('Position', [810, 100, 600, 500])
subplot(2,1,1);
stairs(param.tstamps(1:end-1), eta_opt(1, :), 'LineWidth', 2);
ylabel('Velocity v [m/s]'); grid on;
yline(param.umax(1), 'r--'); yline(param.umin(1), 'r--');
title('Control Inputs');

subplot(2,1,2);
stairs(param.tstamps(1:end-1), eta_opt(2, :), 'LineWidth', 2);
ylabel('Angular Vel \omega [rad/s]'); grid on; xlabel('Time [s]');
yline(param.umax(2), 'r--'); yline(param.umin(2), 'r--');


%% ODE Functions

% 1. ODE for Linearization (Propagates State + Jacobians)
function dydt = unicycle_dyn_ode(t, y, param)
    u = y(1:param.nu); % u = [v; omega]
    v = u(1); 
    w = u(2);
    
    xbar = y(param.nu+1:param.nu+param.nx+2); 
    % xbar = [x; y; theta; J_obst; J_input]
    px = xbar(1); py = xbar(2); theta = xbar(3);
    
    % --- Jacobians Extraction ---
    idx_Phix_start = param.nu + param.nx + 3;
    idx_Phix_end = param.nu + (param.nx+2)*(param.nx+3);
    Phi_x = reshape(y(idx_Phix_start:idx_Phix_end), param.nx+2, param.nx+2);
    
    idx_Phiu_start = param.nu + (param.nx+2)*(param.nx+3) + 1;
    idx_Phiu_end = param.nu + (param.nx+2)*(param.nu + param.nx + 3);
    Phi_u = reshape(y(idx_Phiu_start:idx_Phiu_end), param.nx+2, param.nu);
    
    % --- Dynamics Derivatives ---
    % 1. Kinematics: dot_x = v*cos(th), dot_y = v*sin(th), dot_th = w
    
    % 2. Obstacle Cost
    dist_sq = norm([px; py] - param.obst_cen)^2;
    obst_val = 1 - (1/param.obst_rad^2) * dist_sq;
    cost_obst = 50 * max(obst_val, 0)^2; % Soft penalty multiplier
    
    % Derivative of obstacle cost w.r.t position
    d_obst_dpos = zeros(1, 2);
    if obst_val > 0
        % Chain rule: 2 * 50 * val * (-1/rad^2) * 2 * (pos - cen)
        d_obst_dpos = 100 * obst_val * (-1/param.obst_rad^2) * 2 * ([px; py] - param.obst_cen)';
    end
    
    % --- Jacobian Matrices ---
    
    % df/dx (State Jacobian) 5x5
    % States: [x, y, th, J_obs, J_in]
    % Rows:   [dx, dy, dth, dJ_obs, dJ_in]
    PfbarPxbar = zeros(param.nx+2, param.nx+2);
    
    % Unicycle Jacobian part
    % d(v*cos(th))/dth = -v*sin(th)
    PfbarPxbar(1, 3) = -v * sin(theta);
    % d(v*sin(th))/dth = v*cos(th)
    PfbarPxbar(2, 3) =  v * cos(theta);
    
    % Cost Jacobian part
    PfbarPxbar(4, 1:2) = d_obst_dpos; 
    
    % df/du (Input Jacobian) 5x2
    % Inputs: [v, w]
    PfbarPu = zeros(param.nx+2, param.nu);
    
    % Kinematics w.r.t inputs
    PfbarPu(1, 1) = cos(theta); % dx/dv
    PfbarPu(2, 1) = sin(theta); % dy/dv
    PfbarPu(3, 2) = 1;          % dth/dw
    
    % Input Cost w.r.t inputs (d(0.5*u'u)/du = u')
    PfbarPu(5, :) = u';
    
    % --- State Evolution ---
    DxbarDt = [v * cos(theta); ...
               v * sin(theta); ...
               w; ...
               cost_obst; ...
               0.5 * norm(u)^2];
               
    % --- STM Evolution ---
    DPhi_xDt = PfbarPxbar * Phi_x; 
    DPhi_uDt = PfbarPxbar * Phi_u + PfbarPu; 
    
    % Output
    dydt = [zeros(param.nu, 1); DxbarDt; reshape(DPhi_xDt, [], 1); reshape(DPhi_uDt, [], 1)]; 
end

% 2. Simple ODE for final simulation
function dydt = unicycle_sim_ode(t, x, u)
    v = u(1);
    w = u(2);
    theta = x(3);
    dydt = [v * cos(theta); v * sin(theta); w];
end