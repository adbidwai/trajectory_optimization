clear; clc; close all;

%% Parameters
param = struct; % structure variable for all parameters
param.nx = 4; % # of states
param.nu = 2; % # of inputs
param.x0hat = zeros(param.nx, 1); % initial state
param.xfhat = [10; 10; 0; 0]; % final state
param.tmin = 5; % min time
param.tmax = 20; % max time
param.N = 10; % # of discretization points
param.taustamps = linspace(0, 1, param.N); % time stamps
param.umax = 1 * ones(param.nu, 1); % upper bound on input
param.umin = -param.umax; % lower bound on input
param.velmax = 3; % maximum speed
param.obst_cen = [5; 4.5]; % center location of the obstacle
param.obst_rad = 3; % radius of the obstacle

% parameters of the continuous-time dynamics
param.Ac = [zeros(2, 2), eye(2); zeros(2, 4)];
param.Bc = [zeros(2, 2); eye(2)];

% matrix that maps the augmented state to position
param.xbar2pos = [eye(2), zeros(2, 2), zeros(2, 2)]; 
% matrix that maps the augmented state to velocity
param.xbar2vel = [zeros(2, 2), eye(2), zeros(2, 2)]; 

Ak = zeros(param.nx+2, param.nx+2, param.N-1); % parameters for linearized dynamics: Ak
Bk = zeros(param.nx+2, param.nu+1, param.N-1); % parameters for linearized dynamics: Bk
ck = zeros(param.nx+2, param.N-1); % parameters for linearized dynamics: ck

%% Optimization Loop
maxiter = 300; % max iters for prox-linear
eps_tol = 5e-3; % stopping tolerance for prox-linear (renamed from eps to avoid shadowing)
gam = 1e2; % exact penalty parameter
rho = 1/gam; % weight parameter in prox-linear
eps_path = 1e-6; % relaxation parameters for path constraint violation

xi_tilde = rand(param.nx+2, param.N); % linearization point of the state sequence
eta_tilde = rand(param.nu+1, param.N-1); % linearization point of the input sequence

for iter = 1:maxiter
    % Linearization
    for k = 1:param.N-1
        init_val = [eta_tilde(:, k); xi_tilde(:, k); reshape(eye(param.nx+2), [], 1); zeros((param.nx+2)*(param.nu+1), 1)];
        
        [~, int_hist] = ode45(@(t, y) mt_dyn_ode(t, y, param), ...
            [param.taustamps(k), param.taustamps(k+1)], init_val);
            
        coeff = int_hist(end, :)';
        xbar = coeff(param.nu+2:param.nu+param.nx+3);
        
        % Reshape indices calculation
        idx_Ak_start = param.nu + param.nx + 4;
        idx_Ak_end = param.nu + 1 + (param.nx+2)*(param.nx+3);
        
        idx_Bk_start = param.nu + 2 + (param.nx+2)*(param.nx+3);
        idx_Bk_end = param.nu + 1 + (param.nx+2)*(param.nu + param.nx + 4);

        Ak(:, :, k) = reshape(coeff(idx_Ak_start:idx_Ak_end), param.nx+2, param.nx+2);
        Bk(:, :, k) = reshape(coeff(idx_Bk_start:idx_Bk_end), param.nx+2, param.nu+1);
        ck(:, k) = -Ak(:, :, k) * xi_tilde(:, k) - Bk(:, :, k) * eta_tilde(:, k) + xbar;
    end

    % optimizing via prox-linear
    yalmip('clear')
    
    % variables for trajectory optimization
    xi = sdpvar(param.nx+2, param.N, 'full');
    % variables for the state trajectory
    eta = sdpvar(param.nu+1, param.N-1, 'full'); 
    % variables for the input trajectory
    q = sdpvar(param.nx+2, param.N-1, 'full'); 
    % slack variables for relaxing dynamics constraints
    r = sdpvar(param.nx+2, param.N-1, 'full'); 

    % dynamics constraints for trajectory optimization
    constr = [xi(:, 1) == [param.x0hat; zeros(2, 1)], ...
              xi(1:param.nx, param.N) == param.xfhat]; 
              
    % Loop for constraints
    for k = 1:param.N-1
        % Linearized dynamics constraints
        constr = [constr, xi(:, k+1) == Ak(:, :, k) * xi(:, k) + Bk(:, :, k) * eta(:, k) + ck(:, k) + q(:, k) - r(:, k)];
        
        % Input/Time bounds and path constraints
        constr = [constr, eta(:, k) <= [param.umax; param.tmax], ...
                  eta(:, k) >= [param.umin; param.tmin], ...
                  xi(param.nx+1, k+1) <= eps_path];
                  
        % Velocity constraint
        constr = [constr, norm(param.xbar2vel * xi(:, k+1)) <= param.velmax];
    end

    constr = [constr, q >= zeros(param.nx+2, param.N-1), r >= zeros(param.nx+2, param.N-1)];
    
    obj = xi(end, end) + gam * sum(sum(q + r)) + ...
          (0.5/rho) * (sum(sum((xi - xi_tilde).^2)) + sum(sum((eta - eta_tilde).^2)));
          
    options = sdpsettings('verbose', 0, 'solver', 'mosek');
    solution = optimize(constr, obj, options);
    
    if solution.problem ~= 0
        warning('Optimization failed or infeasible');
    end

    xi_opt = value(xi); % optimal state trajectory
    eta_opt = value(eta); % optimal input trajectory
    
    % Compute constraint violation
    constr_vio = sum(sum(value(q) + value(r))); 
    
    % Compute step length
    step = (sum(sum((xi_opt - xi_tilde).^2)) + sum(sum((eta_opt - eta_tilde).^2)))^0.5; 
    
    if step <= eps_tol && constr_vio <= eps_tol
        break
    else
        xi_tilde = xi_opt;
        eta_tilde = eta_opt;
        fprintf('iteration %d, slack magnitude %f, step length %f\n', iter, constr_vio, step);
    end
end

%% Simulation and Plotting
xopt = zeros(param.nx, param.N);
xopt(:, 1) = param.x0hat;
x_hist = [];
t_hist = [];
ts = zeros(1, param.N);

for k = 1:param.N-1
    ts(k+1) = ts(k) + eta_opt(end, k) * (param.taustamps(k+1) - param.taustamps(k));
end

for k = 1:param.N-1
    [t, int_hist] = ode45(@(t, x) reshape(param.Ac * x + param.Bc * eta_opt(1:param.nu, k), [], 1), ...
        [ts(k), ts(k+1)], xopt(:, k));
    x_hist = [x_hist, int_hist(2:end, :)'];
    t_hist = [t_hist, t(2:end, :)'];
    xopt(:, k+1) = x_hist(:, end);
end

% Plot Trajectory
figure('Position', [100, 100, 700, 700])
% Draw Obstacle (requires a circle function or rectangle curvature, assuming simple fill here)
rectangle('Position', [param.obst_cen(1)-param.obst_rad, param.obst_cen(2)-param.obst_rad, ...
    2*param.obst_rad, 2*param.obst_rad], 'Curvature', [1 1], ...
    'EdgeColor', 0.8*ones(1, 3), 'FaceColor', 0.8*ones(1, 3), 'LineWidth', 1)
hold on
plot(x_hist(1, :), x_hist(2, :), 'b', 'LineWidth', 2)
plot(xopt(1, :), xopt(2, :), 'ro', 'MarkerSize', 10, 'MarkerEdgeColor', 'red', 'MarkerFaceColor', [1, 0.6, 0.6])
hold off
axis equal

% Plot Velocity Profile
vel_hist = x_hist(3:4, :);
figure('Position', [100, 100, 700, 700])
plot(t_hist, sum(vel_hist.^2).^0.5, 'b', 'LineWidth', 2)
hold on
plot(ts, sum(xopt(3:4, :).^2).^0.5, 'ro', 'MarkerSize', 10, 'MarkerEdgeColor', 'red', 'MarkerFaceColor', [1, 0.6, 0.6])
ylim([0, 1.5*param.velmax])
hold off

%% Helper Function
function dydt = mt_dyn_ode(t, y, param)
    u = y(1:param.nu); % extract input
    s = y(param.nu+1);
    xbar = y(param.nu+2:param.nu+param.nx+3); % extract augmented state
    x = xbar(1:param.nx); % extract state
    
    % extract state-to-state Jacobian
    idx_Phix_start = param.nu + param.nx + 4;
    idx_Phix_end = param.nu + 1 + (param.nx+2)*(param.nx+3);
    Phi_x = reshape(y(idx_Phix_start:idx_Phix_end), param.nx+2, param.nx+2);
    
    % extract input-to-state Jacobian
    idx_Phiu_start = param.nu + 2 + (param.nx+2)*(param.nx+3);
    idx_Phiu_end = param.nu + 1 + (param.nx+2)*(param.nu + param.nx + 4);
    Phi_u = reshape(y(idx_Phiu_start:idx_Phiu_end), param.nx+2, param.nu+1);
    
    % parameters for ODEs
    % continuous-time derivatives: partial fbar / partial xbar
    
    % Helper terms for readability
    vel_term = (1/param.velmax^2) * norm(param.xbar2vel * xbar)^2 - 1;
    obst_term = 1 - (1/param.obst_rad^2) * norm(param.xbar2pos * xbar - param.obst_cen)^2;
    
    d_vel_dxbar = (vel_term > 0) * (1/param.velmax^2) * (param.xbar2vel * xbar)' * param.xbar2vel;
    d_obst_dxbar = (obst_term > 0) * (-(1/param.obst_rad^2) * (param.xbar2pos * xbar - param.obst_cen)' * param.xbar2pos);
    
    PfbarPxbar = s * [param.Ac, zeros(param.nx, 2); ...
                      d_vel_dxbar + d_obst_dxbar; ...
                      zeros(1, param.nx+2)];

    % continuous-time derivatives: partial fbar / partial u
    % Calculate cost derivatives (penalty terms in dynamics)
    cost_vel = 0.5 * max(vel_term, 0)^2;
    cost_obst = 0.5 * max(obst_term, 0)^2;
    
    PfbarPubar = [s * param.Bc, param.Ac * x + param.Bc * u; ...
                  zeros(1, param.nu), cost_vel + cost_obst; ...
                  zeros(1, param.nu), 1];
                  
    % ODEs
    DuDt = zeros(param.nu+1, 1); % ZOH: constant input
    
    DxbarDt = s * [param.Ac * x + param.Bc * u; ...
                   cost_vel + cost_obst; ...
                   1]; % continuous-time dynamics for augmented state
                   
    DPhi_xDt = PfbarPxbar * Phi_x; % continuous-time dynamics for Jacobians: Ak
    DPhi_uDt = PfbarPxbar * Phi_u + PfbarPubar; % continuous-time dynamics for Jacobians: Bk
    
    % reshape into vector
    dydt = [DuDt; DxbarDt; reshape(DPhi_xDt, [], 1); reshape(DPhi_uDt, [], 1)]; 
end