clear; clc; close all;

%% Parameters (Updated for 3D)
param = struct;
param.nx = 6;      % # of states (x, y, z, vx, vy, vz)
param.nu = 3;      % # of inputs (ax, ay, az)
param.x0hat = zeros(param.nx, 1);       % initial state [0;0;0; 0;0;0]
param.xfhat = [10; 10; 10; 0; 0; 0];    % final state [10;10;10; 0;0;0]
param.tf = 10;     % final time
param.N = 20;      % # of discretization points
param.tstamps = linspace(0, param.tf, param.N); 

param.umax = 3 * ones(param.nu, 1);  % upper bound on input
param.umin = -param.umax;            % lower bound on input
param.velmax = 2;                    % maximum velocity
param.obst_cen = [5; 4.5; 5];        % center location of the obstacle (3D)
param.obst_rad = 3;                  % radius of the obstacle

% Continuous-time dynamics matrices (3D Double Integrator)
% x_dot = v, v_dot = u
param.Ac = [zeros(3, 3), eye(3); zeros(3, 6)];
param.Bc = [zeros(3, 3); eye(3)];

% Mapping matrices (Updated for 6 states + 2 aux states)
% Maps augmented state vector (size 8) to Position (3x1)
param.xbar2pos = [eye(3), zeros(3, 3), zeros(3, 2)];
% Maps augmented state vector (size 8) to Velocity (3x1)
param.xbar2vel = [zeros(3, 3), eye(3), zeros(3, 2)];

% Pre-allocate arrays
Ak = zeros(param.nx+2, param.nx+2, param.N-1);
Bk = zeros(param.nx+2, param.nu, param.N-1);
ck = zeros(param.nx+2, param.N-1);

%% Prox-Linear Method Setup
maxiter = 1000;    
eps_tol = 1e-3;    
gam = 1e2;         
rho = 1/gam;       
eps_path = 1e-6;   

% Initialization (Straight Line in 3D)
xi_tilde = zeros(param.nx+2, param.N);
for i = 1:param.nx
    xi_tilde(i, :) = linspace(param.x0hat(i), param.xfhat(i), param.N);
end
eta_tilde = zeros(param.nu, param.N-1); 

for iter = 1:maxiter
    % --- Linearization Phase ---
    for k = 1:param.N-1
        % Initial value for ODE integration
        init_val = [eta_tilde(:, k); xi_tilde(:, k); ...
                    reshape(eye(param.nx+2), [], 1); ...
                    reshape(zeros(param.nx+2, param.nu), [], 1)];
                    
        [~, int_hist] = ode45(@(t, y) me_dyn_ode(t, y, param), ...
            [param.tstamps(k), param.tstamps(k+1)], init_val);
            
        coeff = int_hist(end, :)';
        xbar = coeff(param.nu+1:param.nu+param.nx+2);
        
        % Reshaping Indices
        idx_Ak_start = param.nu + param.nx + 3;
        idx_Ak_end = param.nu + (param.nx+2)*(param.nx+3);
        
        idx_Bk_start = param.nu + (param.nx+2)*(param.nx+3) + 1;
        idx_Bk_end = param.nu + (param.nx+2)*(param.nu + param.nx + 3);

        Ak(:, :, k) = reshape(coeff(idx_Ak_start:idx_Ak_end), param.nx+2, param.nx+2);
        Bk(:, :, k) = reshape(coeff(idx_Bk_start:idx_Bk_end), param.nx+2, param.nu);
        ck(:, k) = -Ak(:, :, k) * xi_tilde(:, k) - Bk(:, :, k) * eta_tilde(:, k) + xbar;
    end

    % --- Optimization Phase (YALMIP) ---
    yalmip('clear')
    
    xi = sdpvar(param.nx+2, param.N, 'full');
    eta = sdpvar(param.nu, param.N-1, 'full');
    q = sdpvar(param.nx+2, param.N-1, 'full'); 
    r = sdpvar(param.nx+2, param.N-1, 'full'); 
    
    % Boundary Conditions
    constr = [xi(:, 1) == [param.x0hat; zeros(2, 1)], ...
              xi(1:param.nx, param.N) == param.xfhat];

    for k = 1:param.N-1
        % Linearized Dynamics
        constr = [constr, xi(:, k+1) == Ak(:, :, k) * xi(:, k) + ...
                  Bk(:, :, k) * eta(:, k) + ck(:, k) + q(:, k) - r(:, k)];
        
        % Input & Path Constraints
        constr = [constr, eta(:, k) <= param.umax, ...
                  eta(:, k) >= param.umin, ...
                  xi(param.nx+1, k+1) <= eps_path]; 
                  
        % Velocity Constraint
        constr = [constr, norm(param.xbar2vel * xi(:, k+1)) <= param.velmax];
    end
    
    constr = [constr, q >= 0, r >= 0];
    
    obj = xi(end, end) + gam * sum(sum(q + r)) + ...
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
    
    fprintf('Iter %d | Violation: %.4e | Step: %.4e\n', iter, constr_vio, step);

    if step <= eps_tol && constr_vio <= eps_tol
        fprintf('Converged!\n');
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

for k = 1:param.N-1
    [t, int_hist] = ode45(@(t, x) reshape(param.Ac * x + param.Bc * eta_opt(:, k), [], 1), ...
        [param.tstamps(k), param.tstamps(k+1)], xopt(:, k));
    x_hist = [x_hist, int_hist(2:end, :)'];
    t_hist = [t_hist, t(2:end, :)'];
    xopt(:, k+1) = x_hist(:, end);
end

% --- Plot 1: 3D Trajectory ---
figure('Position', [100, 100, 800, 600])

% Draw 3D Obstacle (Sphere)
[X, Y, Z] = sphere(30);
surf(X*param.obst_rad + param.obst_cen(1), ...
     Y*param.obst_rad + param.obst_cen(2), ...
     Z*param.obst_rad + param.obst_cen(3), ...
     'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
hold on

% Plot Trajectory
p1 = plot3(x_hist(1, :), x_hist(2, :), x_hist(3, :), 'b', 'LineWidth', 2);
p2 = plot3(xopt(1, :), xopt(2, :), xopt(3, :), 'ro', 'MarkerSize', 6, 'MarkerFaceColor', 'r');
p3 = plot3(param.x0hat(1), param.x0hat(2), param.x0hat(3), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
p4 = plot3(param.xfhat(1), param.xfhat(2), param.xfhat(3), 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k');

hold off
axis equal
grid on
xlabel('X'); ylabel('Y'); zlabel('Z');
title('3D Optimal Trajectory (Minimum Energy)')
legend([p1 p2 p3 p4], {'Trajectory', 'Waypoints', 'Start', 'Goal'})
view(3) % Set standard 3D view

% --- Plot 2: Velocity Profile ---
vel_hist = x_hist(4:6, :); % Velocity is now indices 4,5,6
figure('Position', [920, 100, 600, 400])
plot(t_hist, sum(vel_hist.^2).^0.5, 'b', 'LineWidth', 2)
hold on
plot(param.tstamps, sum(xopt(4:6, :).^2).^0.5, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r')
plot([0 param.tf], [param.velmax param.velmax], 'k--', 'LineWidth', 2) 
ylim([0, 1.5*param.velmax])
grid on
title('Velocity Profile')
xlabel('Time (s)'); ylabel('Speed (m/s)');
legend('Speed', 'Waypoints', 'Max Speed Limit')

%% ODE Function (Generic, works for 3D if matrices are correct)
function dydt = me_dyn_ode(t, y, param)
    u = y(1:param.nu); 
    xbar = y(param.nu+1:param.nu+param.nx+2); 
    x = xbar(1:param.nx); 
    
    % Extract Jacobians
    idx_Phix_start = param.nu + param.nx + 3;
    idx_Phix_end = param.nu + (param.nx+2)*(param.nx+3);
    Phi_x = reshape(y(idx_Phix_start:idx_Phix_end), param.nx+2, param.nx+2);
    
    idx_Phiu_start = param.nu + (param.nx+2)*(param.nx+3) + 1;
    idx_Phiu_end = param.nu + (param.nx+2)*(param.nu + param.nx + 3);
    Phi_u = reshape(y(idx_Phiu_start:idx_Phiu_end), param.nx+2, param.nu);
    
    % Helper terms for penalty gradients (Norms work naturally in 3D)
    vel_term_val = (1/param.velmax^2) * norm(param.xbar2vel * xbar)^2 - 1;
    obst_term_val = 1 - (1/param.obst_rad^2) * norm(param.xbar2pos * xbar - param.obst_cen)^2;
    
    d_vel_dxbar = (vel_term_val > 0) * (1/param.velmax^2) * (param.xbar2vel * xbar)' * param.xbar2vel;
    d_obst_dxbar = (obst_term_val > 0) * (-(1/param.obst_rad^2) * (param.xbar2pos * xbar - param.obst_cen)' * param.xbar2pos);

    % Partial fbar / partial xbar
    PfbarPxbar = [param.Ac, zeros(param.nx, 2); ...
                  d_vel_dxbar + d_obst_dxbar; ...
                  zeros(1, param.nx+2)];
    
    % Partial fbar / partial u
    PfbarPu = [param.Bc; zeros(1, param.nu); u'];
    
    % Dynamics
    cost_vel = 0.5 * max(vel_term_val, 0)^2;
    cost_obst = 0.5 * max(obst_term_val, 0)^2;
    
    DxbarDt = [param.Ac * x + param.Bc * u; ...
               cost_vel + cost_obst; ...
               0.5 * norm(u)^2]; 
               
    DPhi_xDt = PfbarPxbar * Phi_x; 
    DPhi_uDt = PfbarPxbar * Phi_u + PfbarPu; 
    
    dydt = [zeros(param.nu, 1); DxbarDt; reshape(DPhi_xDt, [], 1); reshape(DPhi_uDt, [], 1)]; 
end