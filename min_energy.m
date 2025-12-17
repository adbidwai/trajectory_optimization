% clear; clc; close all;
% 
% %% Parameters
% param = struct; % structure variable for all parameters
% param.nx = 4; % # of states
% param.nu = 2; % # of inputs
% param.x0hat = zeros(param.nx, 1); % initial state
% param.xfhat = [10; 10; 0; 0]; % final state
% param.tf = 10; % final time
% param.N = 12; % # of discretization points
% param.tstamps = linspace(0, param.tf, param.N); % time stamps
% param.umax = 3 * ones(param.nu, 1); % upper bound on input
% param.umin = -param.umax; % lower bound on input
% param.velmax = 2; % maximum velocity
% param.obst_cen = [5; 4.5]; % center location of the obstacle
% param.obst_rad = 3; % radius of the obstacle
% 
% % parameters of the continuous-time dynamics
% param.Ac = [zeros(2, 2), eye(2); zeros(2, 4)];
% param.Bc = [zeros(2, 2); eye(2)];
% 
% % matrix that maps the augmented state to position
% param.xbar2pos = [eye(2), zeros(2, 2), zeros(2, 2)];
% % matrix that maps the augmented state to velocity
% param.xbar2vel = [zeros(2, 2), eye(2), zeros(2, 2)];
% 
% Ak = zeros(param.nx+2, param.nx+2, param.N-1); % parameters for linearized dynamics: Ak
% Bk = zeros(param.nx+2, param.nu, param.N-1);   % parameters for linearized dynamics: Bk
% ck = zeros(param.nx+2, param.N-1);             % parameters for linearized dynamics: ck
% 
% %% Prox-linear method
% maxiter = 1000; % max iters for prox-linear
% eps_tol = 5e-3; % stopping tolerance (renamed from eps)
% gam = 1e1; % exact penalty parameter
% rho = 1/gam; % weight parameter in prox-linear
% eps_path = 1e-6; % relaxation parameters for path constraint violation
% 
% xi_tilde = rand(param.nx+2, param.N); % linearization point of the state sequence
% eta_tilde = rand(param.nu, param.N-1); % linearization point of the input sequence
% 
% for iter = 1:maxiter
%     % Linearization
%     for k = 1:param.N-1
%         init_val = [eta_tilde(:, k); xi_tilde(:, k); ...
%                     reshape(eye(param.nx+2), [], 1); ...
%                     reshape(zeros(param.nx+2, param.nu), [], 1)];
% 
%         [~, int_hist] = ode45(@(t, y) me_dyn_ode(t, y, param), ...
%             [param.tstamps(k), param.tstamps(k+1)], init_val);
% 
%         coeff = int_hist(end, :)';
%         xbar = coeff(param.nu+1:param.nu+param.nx+2);
% 
%         % Calculate indices for reshaping to make code readable
%         idx_Ak_start = param.nu + param.nx + 3;
%         idx_Ak_end = param.nu + (param.nx+2)*(param.nx+3);
% 
%         idx_Bk_start = param.nu + (param.nx+2)*(param.nx+3) + 1;
%         idx_Bk_end = param.nu + (param.nx+2)*(param.nu + param.nx + 3);
% 
%         Ak(:, :, k) = reshape(coeff(idx_Ak_start:idx_Ak_end), param.nx+2, param.nx+2);
%         Bk(:, :, k) = reshape(coeff(idx_Bk_start:idx_Bk_end), param.nx+2, param.nu);
%         ck(:, k) = -Ak(:, :, k) * xi_tilde(:, k) - Bk(:, :, k) * eta_tilde(:, k) + xbar;
%     end
% 
%     % optimizing via prox-linear
%     yalmip('clear')
% 
%     % variables for trajectory optimization
%     xi = sdpvar(param.nx+2, param.N, 'full');
%     % variables for the state trajectory
%     eta = sdpvar(param.nu, param.N-1, 'full');
%     % variables for the input trajectory
%     q = sdpvar(param.nx+2, param.N-1, 'full');
%     % slack variables for relaxing dynamics constraints
%     r = sdpvar(param.nx+2, param.N-1, 'full');
% 
%     % initial & final state constraint / boundary condition
%     constr = [xi(:, 1) == [param.x0hat; zeros(2, 1)], ...
%               xi(1:param.nx, param.N) == param.xfhat];
% 
%     for k = 1:param.N-1
%         % dynamics constraints
%         constr = [constr, xi(:, k+1) == Ak(:, :, k) * xi(:, k) + Bk(:, :, k) * eta(:, k) + ck(:, k) + q(:, k) - r(:, k)];
% 
%         % input bounds and path constraints
%         constr = [constr, eta(:, k) <= param.umax, ...
%                   eta(:, k) >= param.umin, ...
%                   xi(param.nx+1, k+1) <= eps_path]; 
% 
%         % velocity constraints
%         constr = [constr, norm(param.xbar2vel * xi(:, k+1)) <= param.velmax];
%     end
% 
%     constr = [constr, q >= zeros(param.nx+2, param.N-1), r >= zeros(param.nx+2, param.N-1)];
% 
%     obj = xi(end, end) + gam * sum(sum(q + r)) + ...
%           (0.5/rho) * sum(sum((xi - xi_tilde).^2)) + ...
%           (0.5/rho) * sum(sum((eta - eta_tilde).^2));
% 
%     options = sdpsettings('verbose', 0, 'solver', 'mosek');
%     solution = optimize(constr, obj, options);
% 
%     if solution.problem ~= 0
%         warning('Optimization failed or infeasible');
%     end
% 
%     xi_opt = value(xi); % optimal state trajectory
%     eta_opt = value(eta); % optimal input trajectory
%     constr_vio = sum(sum(value(q) + value(r))); % compute constraint violation
% 
%     step = (sum(sum((xi_opt - xi_tilde).^2)) + sum(sum((eta_opt - eta_tilde).^2)))^0.5; % compute step length
% 
%     if step <= eps_tol && constr_vio <= eps_tol
%         break
%     else
%         xi_tilde = xi_opt;
%         eta_tilde = eta_opt;
%         fprintf('iteration %d, slack magnitude %f, step length %f\n', iter, constr_vio, step);
%     end
% end
% 
% %% Simulation and Plotting
% xopt = zeros(param.nx, param.N);
% xopt(:, 1) = param.x0hat;
% x_hist = [];
% t_hist = [];
% 
% for k = 1:param.N-1
%     [t, int_hist] = ode45(@(t, x) reshape(param.Ac * x + param.Bc * eta_opt(:, k), [], 1), ...
%         [param.tstamps(k), param.tstamps(k+1)], xopt(:, k));
%     x_hist = [x_hist, int_hist(2:end, :)'];
%     t_hist = [t_hist, t(2:end, :)'];
%     xopt(:, k+1) = x_hist(:, end);
% end
% 
% % Plot Trajectory
% figure('Position', [100, 100, 700, 700])
% % Draw Obstacle using rectangle instead of custom 'circles' function
% rectangle('Position', [param.obst_cen(1)-param.obst_rad, param.obst_cen(2)-param.obst_rad, ...
%     2*param.obst_rad, 2*param.obst_rad], 'Curvature', [1 1], ...
%     'EdgeColor', 0.8*ones(1, 3), 'FaceColor', 0.8*ones(1, 3), 'LineWidth', 1)
% hold on
% plot(x_hist(1, :), x_hist(2, :), 'b', 'LineWidth', 2)
% plot(xopt(1, :), xopt(2, :), 'ro', 'MarkerSize', 10, ...
%     'MarkerEdgeColor', 'red', 'MarkerFaceColor', [1, 0.6, 0.6])
% hold off
% axis equal
% 
% % Plot Velocity
% vel_hist = x_hist(3:4, :);
% figure('Position', [100, 100, 700, 700])
% plot(t_hist, sum(vel_hist.^2).^0.5, 'b', 'LineWidth', 2)
% hold on
% plot(param.tstamps, sum(xopt(3:4, :).^2).^0.5, 'ro', 'MarkerSize', 10, ...
%     'MarkerEdgeColor', 'red', 'MarkerFaceColor', [1, 0.6, 0.6])
% ylim([0, 1.5*param.velmax])
% 
% 
% %% ODE Function
% function dydt = me_dyn_ode(t, y, param)
%     u = y(1:param.nu); % extract input
%     xbar = y(param.nu+1:param.nu+param.nx+2); % extract augmented state
%     x = xbar(1:param.nx); % extract state
% 
%     % extract state-to-state Jacobian
%     idx_Phix_start = param.nu + param.nx + 3;
%     idx_Phix_end = param.nu + (param.nx+2)*(param.nx+3);
%     Phi_x = reshape(y(idx_Phix_start:idx_Phix_end), param.nx+2, param.nx+2);
% 
%     % extract input-to-state Jacobian
%     idx_Phiu_start = param.nu + (param.nx+2)*(param.nx+3) + 1;
%     idx_Phiu_end = param.nu + (param.nx+2)*(param.nu + param.nx + 3);
%     Phi_u = reshape(y(idx_Phiu_start:idx_Phiu_end), param.nx+2, param.nu);
% 
%     % parameters for ODEs
% 
%     % Helper terms for readability of derivatives
%     vel_term_val = (1/param.velmax^2) * norm(param.xbar2vel * xbar)^2 - 1;
%     obst_term_val = 1 - (1/param.obst_rad^2) * norm(param.xbar2pos * xbar - param.obst_cen)^2;
% 
%     d_vel_dxbar = (vel_term_val > 0) * (1/param.velmax^2) * (param.xbar2vel * xbar)' * param.xbar2vel;
%     d_obst_dxbar = (obst_term_val > 0) * (-(1/param.obst_rad^2) * (param.xbar2pos * xbar - param.obst_cen)' * param.xbar2pos);
% 
%     % continuous-time derivatives: partial fbar / partial xbar
%     PfbarPxbar = [param.Ac, zeros(param.nx, 2); ...
%                   d_vel_dxbar + d_obst_dxbar; ...
%                   zeros(1, param.nx+2)];
% 
%     % continuous-time derivatives: partial fbar / partial u
%     PfbarPu = [param.Bc; zeros(1, param.nu); u'];
% 
%     % ODE
%     DuDt = zeros(param.nu, 1); % ZOH: constant input
% 
%     % continuous-time dynamics for augmented state
%     cost_vel = 0.5 * max(vel_term_val, 0)^2;
%     cost_obst = 0.5 * max(obst_term_val, 0)^2;
% 
%     DxbarDt = [param.Ac * x + param.Bc * u; ...
%                cost_vel + cost_obst; ...
%                0.5 * norm(u)^2];
% 
%     DPhi_xDt = PfbarPxbar * Phi_x; % continuous-time dynamics for Jacobians: Ak
%     DPhi_uDt = PfbarPxbar * Phi_u + PfbarPu; % continuous-time dynamics for Jacobians: Bk
% 
%     % reshape into vector
%     dydt = [DuDt; DxbarDt; reshape(DPhi_xDt, [], 1); reshape(DPhi_uDt, [], 1)]; 
% end


clear; clc; close all;

%% Parameters
param = struct;
param.nx = 4;      % # of states
param.nu = 2;      % # of inputs
param.x0hat = zeros(param.nx, 1);    % initial state
param.xfhat = [10; 10; 0; 0];        % final state
param.tf = 10;     % final time (Fixed for min-energy)
param.N = 20;      % # of discretization points (Increased slightly for smoothness)
param.tstamps = linspace(0, param.tf, param.N); 

param.umax = 3 * ones(param.nu, 1);  % upper bound on input
param.umin = -param.umax;            % lower bound on input
param.velmax = 2;                    % maximum velocity
param.obst_cen = [5; 4.5];           % center location of the obstacle
param.obst_rad = 3;                  % radius of the obstacle

% Continuous-time dynamics matrices
param.Ac = [zeros(2, 2), eye(2); zeros(2, 4)];
param.Bc = [zeros(2, 2); eye(2)];

% Mapping matrices
param.xbar2pos = [eye(2), zeros(2, 2), zeros(2, 2)];
param.xbar2vel = [zeros(2, 2), eye(2), zeros(2, 2)];

% Pre-allocate arrays
Ak = zeros(param.nx+2, param.nx+2, param.N-1);
Bk = zeros(param.nx+2, param.nu, param.N-1);
ck = zeros(param.nx+2, param.N-1);

%% Prox-Linear Method Setup
maxiter = 1000;    
eps_tol = 1e-3;    % Stopping tolerance
gam = 1e2;         % Penalty parameter (Increased for better constraint satisfaction)
rho = 1/gam;       
eps_path = 1e-6;   

% --- EDIT: Better Initialization (Line instead of Random) ---
xi_tilde = zeros(param.nx+2, param.N);
for i = 1:param.nx
    xi_tilde(i, :) = linspace(param.x0hat(i), param.xfhat(i), param.N);
end
eta_tilde = zeros(param.nu, param.N-1); % Start with zero inputs
% -----------------------------------------------------------

for iter = 1:maxiter
    % --- Linearization Phase ---
    for k = 1:param.N-1
        % Initial value for ODE integration (States + Jacobians)
        init_val = [eta_tilde(:, k); xi_tilde(:, k); ...
                    reshape(eye(param.nx+2), [], 1); ...
                    reshape(zeros(param.nx+2, param.nu), [], 1)];
                    
        [~, int_hist] = ode45(@(t, y) me_dyn_ode(t, y, param), ...
            [param.tstamps(k), param.tstamps(k+1)], init_val);
            
        coeff = int_hist(end, :)';
        xbar = coeff(param.nu+1:param.nu+param.nx+2);
        
        % Readable Indices for Reshaping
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
    q = sdpvar(param.nx+2, param.N-1, 'full'); % virtual control for dynamics
    r = sdpvar(param.nx+2, param.N-1, 'full'); % virtual control for dynamics
    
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
    
    % Objective: Minimize Energy (accumulated in xi(end,end)) + Penalty + Trust Region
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
    
    % Step size calculation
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

% --- Plot 1: Trajectory ---
figure('Position', [100, 100, 700, 700])
% Draw Obstacle
rectangle('Position', [param.obst_cen(1)-param.obst_rad, param.obst_cen(2)-param.obst_rad, ...
    2*param.obst_rad, 2*param.obst_rad], 'Curvature', [1 1], ...
    'EdgeColor', [0.6 0.6 0.6], 'FaceColor', [0.8 0.8 0.8], 'LineWidth', 1)
hold on
p1 = plot(x_hist(1, :), x_hist(2, :), 'b', 'LineWidth', 2);
p2 = plot(xopt(1, :), xopt(2, :), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
p3 = plot(param.x0hat(1), param.x0hat(2), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
p4 = plot(param.xfhat(1), param.xfhat(2), 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
hold off
axis equal
grid on
title('Optimal Trajectory (Minimum Energy)')
legend([p1 p2 p3 p4], {'Trajectory', 'Waypoints', 'Start', 'Goal'})

% --- Plot 2: Velocity Profile ---
vel_hist = x_hist(3:4, :);
figure('Position', [820, 100, 700, 400])
plot(t_hist, sum(vel_hist.^2).^0.5, 'b', 'LineWidth', 2)
hold on
plot(param.tstamps, sum(xopt(3:4, :).^2).^0.5, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r')
plot([0 param.tf], [param.velmax param.velmax], 'k--', 'LineWidth', 2) % Limit line
ylim([0, 1.5*param.velmax])
grid on
title('Velocity Profile')
xlabel('Time (s)'); ylabel('Speed (m/s)');
legend('Speed', 'Waypoints', 'Max Speed Limit')

%% ODE Function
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
    
    % Helper terms for penalty gradients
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
               0.5 * norm(u)^2]; % Energy Accumulation
               
    DPhi_xDt = PfbarPxbar * Phi_x; 
    DPhi_uDt = PfbarPxbar * Phi_u + PfbarPu; 
    
    dydt = [zeros(param.nu, 1); DxbarDt; reshape(DPhi_xDt, [], 1); reshape(DPhi_uDt, [], 1)]; 
end