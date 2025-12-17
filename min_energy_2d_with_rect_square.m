clear; clc; close all;


%rectangles and sqaures are modelled as super ellipses

%% Parameters
param = struct; 
param.nx = 4; % # of states
param.nu = 2; % # of inputs

% -- Initial and Final Conditions --
param.x0hat = zeros(param.nx, 1); 
param.xfhat = [10; 10; 0; 0]; 
param.tf = 10; 
param.N = 15; % Increased N slightly for better resolution around new obstacles
param.tstamps = linspace(0, param.tf, param.N); 

% -- Constraints --
param.umax = 3 * ones(param.nu, 1); 
param.umin = -param.umax; 
param.velmax = 2; 

% -- Obstacle 1: Circle --
param.obst_cen = [5; 5]; % Moved slightly to make room
param.obst_rad = 2.0; 

% -- Obstacle 2: Square --
param.sq_cen = [2.5; 2.5]; 
param.sq_side = 1.5; % Length of one side

% -- Obstacle 3: Rectangle --
param.rect_cen = [7.5; 7.5];
param.rect_width = 1.5; 
param.rect_height = 3.0;

% -- Dynamics Matrices --
param.Ac = [zeros(2, 2), eye(2); zeros(2, 4)];
param.Bc = [zeros(2, 2); eye(2)];
param.xbar2pos = [eye(2), zeros(2, 2), zeros(2, 2)];
param.xbar2vel = [zeros(2, 2), eye(2), zeros(2, 2)];

% -- Preallocation --
Ak = zeros(param.nx+2, param.nx+2, param.N-1); 
Bk = zeros(param.nx+2, param.nu, param.N-1);   
ck = zeros(param.nx+2, param.N-1);             

%% Prox-linear method
maxiter = 1000; 
eps_tol = 5e-3; 
gam = 1e1; 
rho = 1/gam; 
eps_path = 1e-6; 

% Initialization
xi_tilde = rand(param.nx+2, param.N); 
eta_tilde = rand(param.nu, param.N-1); 

fprintf('Starting Optimization...\n');

for iter = 1:maxiter
    % --- Linearization ---
    for k = 1:param.N-1
        init_val = [eta_tilde(:, k); xi_tilde(:, k); ...
                    reshape(eye(param.nx+2), [], 1); ...
                    reshape(zeros(param.nx+2, param.nu), [], 1)];
                    
        [~, int_hist] = ode45(@(t, y) me_dyn_ode(t, y, param), ...
            [param.tstamps(k), param.tstamps(k+1)], init_val);
            
        coeff = int_hist(end, :)';
        xbar = coeff(param.nu+1:param.nu+param.nx+2);
        
        idx_Ak_start = param.nu + param.nx + 3;
        idx_Ak_end = param.nu + (param.nx+2)*(param.nx+3);
        idx_Bk_start = param.nu + (param.nx+2)*(param.nx+3) + 1;
        idx_Bk_end = param.nu + (param.nx+2)*(param.nu + param.nx + 3);
        
        Ak(:, :, k) = reshape(coeff(idx_Ak_start:idx_Ak_end), param.nx+2, param.nx+2);
        Bk(:, :, k) = reshape(coeff(idx_Bk_start:idx_Bk_end), param.nx+2, param.nu);
        ck(:, k) = -Ak(:, :, k) * xi_tilde(:, k) - Bk(:, :, k) * eta_tilde(:, k) + xbar;
    end
    
    % --- Optimization via YALMIP ---
    yalmip('clear')
    
    xi = sdpvar(param.nx+2, param.N, 'full');
    eta = sdpvar(param.nu, param.N-1, 'full');
    q = sdpvar(param.nx+2, param.N-1, 'full');
    r = sdpvar(param.nx+2, param.N-1, 'full');
    
    constr = [xi(:, 1) == [param.x0hat; zeros(2, 1)], ...
              xi(1:param.nx, param.N) == param.xfhat];
              
    for k = 1:param.N-1
        % Dynamics
        constr = [constr, xi(:, k+1) == Ak(:, :, k) * xi(:, k) + Bk(:, :, k) * eta(:, k) + ck(:, k) + q(:, k) - r(:, k)];
        
        % Input bounds
        constr = [constr, eta(:, k) <= param.umax, ...
                  eta(:, k) >= param.umin, ...
                  xi(param.nx+1, k+1) <= eps_path]; 
                  
        % Velocity constraints
        constr = [constr, norm(param.xbar2vel * xi(:, k+1)) <= param.velmax];
    end
    
    constr = [constr, q >= zeros(param.nx+2, param.N-1), r >= zeros(param.nx+2, param.N-1)];
    
    obj = xi(end, end) + gam * sum(sum(q + r)) + ...
          (0.5/rho) * sum(sum((xi - xi_tilde).^2)) + ...
          (0.5/rho) * sum(sum((eta - eta_tilde).^2));
          
    options = sdpsettings('verbose', 0, 'solver', 'mosek');
    solution = optimize(constr, obj, options);
    
    if solution.problem ~= 0
        warning('Optimization failed or infeasible');
    end
    
    xi_opt = value(xi); 
    eta_opt = value(eta); 
    constr_vio = sum(sum(value(q) + value(r))); 
    
    step = (sum(sum((xi_opt - xi_tilde).^2)) + sum(sum((eta_opt - eta_tilde).^2)))^0.5; 
    
    if step <= eps_tol && constr_vio <= eps_tol
        fprintf('Converged at iteration %d\n', iter);
        break
    else
        xi_tilde = xi_opt;
        eta_tilde = eta_opt;
        if mod(iter, 10) == 0 || iter == 1
            fprintf('iteration %d, slack magnitude %f, step length %f\n', iter, constr_vio, step);
        end
    end
end

% %% Simulation and Plotting
% xopt = zeros(param.nx, param.N);
% xopt(:, 1) = param.x0hat;
% x_hist = [];
% t_hist = [];
% for k = 1:param.N-1
%     [t, int_hist] = ode45(@(t, x) reshape(param.Ac * x + param.Bc * eta_opt(:, k), [], 1), ...
%         [param.tstamps(k), param.tstamps(k+1)], xopt(:, k));
%     x_hist = [x_hist, int_hist(2:end, :)'];
%     t_hist = [t_hist, t(2:end, :)'];
%     xopt(:, k+1) = x_hist(:, end);
% end
% 
% % Plot Trajectory
% figure('Position', [100, 100, 800, 800])
% hold on
% grid on
% 
% % 1. Draw Circle
% rectangle('Position', [param.obst_cen(1)-param.obst_rad, param.obst_cen(2)-param.obst_rad, ...
%     2*param.obst_rad, 2*param.obst_rad], 'Curvature', [1 1], ...
%     'EdgeColor', 'k', 'FaceColor', [0.6, 0.6, 0.6], 'LineWidth', 1)
% 
% % 2. Draw Square (Position is [x_left, y_bottom, width, height])
% sq_w = param.sq_side;
% rectangle('Position', [param.sq_cen(1)-sq_w/2, param.sq_cen(2)-sq_w/2, sq_w, sq_w], ...
%     'Curvature', [0 0], 'EdgeColor', 'k', 'FaceColor', [0.4, 0.6, 0.8], 'LineWidth', 1);
% 
% % 3. Draw Rectangle
% rw = param.rect_width; rh = param.rect_height;
% rectangle('Position', [param.rect_cen(1)-rw/2, param.rect_cen(2)-rh/2, rw, rh], ...
%     'Curvature', [0 0], 'EdgeColor', 'k', 'FaceColor', [0.8, 0.6, 0.4], 'LineWidth', 1);
% 
% % Draw Trajectory
% plot(x_hist(1, :), x_hist(2, :), 'b', 'LineWidth', 2)
% plot(xopt(1, :), xopt(2, :), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r')
% 
% % Draw Start and End
% plot(param.x0hat(1), param.x0hat(2), 'gp', 'MarkerSize', 15, 'MarkerFaceColor', 'g');
% plot(param.xfhat(1), param.xfhat(2), 'kp', 'MarkerSize', 15, 'MarkerFaceColor', 'y');
% 
% xlabel('X Position'); ylabel('Y Position');
% title('Trajectory with Circle, Square, and Rectangle Obstacles');
% axis equal
% xlim([-1 12]); ylim([-1 12]);
% hold off
% 
% % Plot Velocity
% vel_hist = x_hist(3:4, :);
% figure('Position', [910, 100, 600, 400])
% plot(t_hist, sum(vel_hist.^2).^0.5, 'b', 'LineWidth', 2)
% hold on
% yline(param.velmax, 'r--', 'Max Velocity');
% xlabel('Time [s]'); ylabel('Velocity Magnitude [m/s]');
% title('Velocity Profile');
% grid on;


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

% --- Visualization Parameters ---
p_ord = 10; % Must match the P_ord used in the ODE function
theta = linspace(0, 2*pi, 500); % Resolution for superellipse drawing

figure('Position', [100, 100, 800, 800])
hold on
grid on

% 1. Draw Circle (Ideal + Actual are the same for circle)
rectangle('Position', [param.obst_cen(1)-param.obst_rad, param.obst_cen(2)-param.obst_rad, ...
    2*param.obst_rad, 2*param.obst_rad], 'Curvature', [1 1], ...
    'EdgeColor', 'k', 'FaceColor', [0.8, 0.8, 0.8], 'LineWidth', 1)

% 2. Draw Square 
% A. The Ideal Hard Shape
sq_w = param.sq_side;
rectangle('Position', [param.sq_cen(1)-sq_w/2, param.sq_cen(2)-sq_w/2, sq_w, sq_w], ...
    'Curvature', [0 0], 'EdgeColor', 'k', 'FaceColor', [0.7, 0.8, 0.9], 'LineWidth', 1);

% B. The Superellipse Approximation (What the solver sees)
sq_a = param.sq_side / 2; % semi-width
sq_x = param.sq_cen(1) + sq_a * sign(cos(theta)) .* abs(cos(theta)).^(2/p_ord);
sq_y = param.sq_cen(2) + sq_a * sign(sin(theta)) .* abs(sin(theta)).^(2/p_ord);
plot(sq_x, sq_y, 'm--', 'LineWidth', 2, 'DisplayName', 'Superellipse Boundary');

% 3. Draw Rectangle
% A. The Ideal Hard Shape
rw = param.rect_width; rh = param.rect_height;
rectangle('Position', [param.rect_cen(1)-rw/2, param.rect_cen(2)-rh/2, rw, rh], ...
    'Curvature', [0 0], 'EdgeColor', 'k', 'FaceColor', [0.9, 0.8, 0.7], 'LineWidth', 1);

% B. The Superellipse Approximation
rect_a = param.rect_width / 2;  % semi-width
rect_b = param.rect_height / 2; % semi-height
rect_x = param.rect_cen(1) + rect_a * sign(cos(theta)) .* abs(cos(theta)).^(2/p_ord);
rect_y = param.rect_cen(2) + rect_b * sign(sin(theta)) .* abs(sin(theta)).^(2/p_ord);
plot(rect_x, rect_y, 'm--', 'LineWidth', 2); % No display name to avoid duplicate legend

% 4. Draw Trajectory
h_traj = plot(x_hist(1, :), x_hist(2, :), 'b', 'LineWidth', 2, 'DisplayName', 'Trajectory');
plot(xopt(1, :), xopt(2, :), 'ro', 'MarkerSize', 6, 'MarkerFaceColor', 'r', 'DisplayName', 'Nodes')

% 5. Draw Start and End
plot(param.x0hat(1), param.x0hat(2), 'gp', 'MarkerSize', 15, 'MarkerFaceColor', 'g', 'DisplayName', 'Start');
plot(param.xfhat(1), param.xfhat(2), 'kp', 'MarkerSize', 15, 'MarkerFaceColor', 'y', 'DisplayName', 'Target');

xlabel('X Position'); ylabel('Y Position');
title(sprintf('Trajectory with Superellipse Overlay (P=%d)', p_ord));
axis equal
xlim([-1 12]); ylim([-1 12]);
legend([h_traj], 'Trajectory', 'Location', 'best') % Simple legend
hold off

% Plot Velocity
vel_hist = x_hist(3:4, :);
figure('Position', [910, 100, 600, 400])
plot(t_hist, sum(vel_hist.^2).^0.5, 'b', 'LineWidth', 2)
hold on
yline(param.velmax, 'r--', 'Max Velocity');
xlabel('Time [s]'); ylabel('Velocity Magnitude [m/s]');
title('Velocity Profile');
grid on;

%% ODE Function
function dydt = me_dyn_ode(t, y, param)
    u = y(1:param.nu); 
    xbar = y(param.nu+1:param.nu+param.nx+2); 
    x = xbar(1:param.nx); 
    pos = x(1:2);
    
    % Extract Jacobians
    idx_Phix_start = param.nu + param.nx + 3;
    idx_Phix_end = param.nu + (param.nx+2)*(param.nx+3);
    Phi_x = reshape(y(idx_Phix_start:idx_Phix_end), param.nx+2, param.nx+2);
    
    idx_Phiu_start = param.nu + (param.nx+2)*(param.nx+3) + 1;
    idx_Phiu_end = param.nu + (param.nx+2)*(param.nu + param.nx + 3);
    Phi_u = reshape(y(idx_Phiu_start:idx_Phiu_end), param.nx+2, param.nu);
    
    % --- 1. Velocity Constraint Term ---
    vel_term_val = (1/param.velmax^2) * norm(param.xbar2vel * xbar)^2 - 1;
    d_vel_dxbar = (vel_term_val > 0) * (1/param.velmax^2) * (param.xbar2vel * xbar)' * param.xbar2vel;
    
    % --- 2. Circular Obstacle Term ---
    % 1 - (dist/rad)^2
    obst_term_val = 1 - (1/param.obst_rad^2) * norm(param.xbar2pos * xbar - param.obst_cen)^2;
    d_obst_dxbar = (obst_term_val > 0) * (-(1/param.obst_rad^2) * (param.xbar2pos * xbar - param.obst_cen)' * param.xbar2pos);

    % --- 3. Square Obstacle Term (Super-ellipse approximation) ---
    % Using p-norm approximation for differentiability: (dx/w)^P + (dy/w)^P <= 1
    % We use P=6 for a "boxy" shape that is still smooth.
    P_ord = 100;
    dx_sq = (pos(1) - param.sq_cen(1)) / (param.sq_side/2);
    dy_sq = (pos(2) - param.sq_cen(2)) / (param.sq_side/2);
    
    % Term is positive if inside obstacle
    sq_dist_norm = (dx_sq)^P_ord + (dy_sq)^P_ord;
    sq_term_val = 1 - sq_dist_norm; 
    
    if sq_term_val > 0
        % Chain rule for gradient
        % d(sq_term)/dx = - P * (dx)^(P-1) * (1/half_width)
        d_sq_dx = -P_ord * (dx_sq)^(P_ord-1) * (2/param.sq_side);
        d_sq_dy = -P_ord * (dy_sq)^(P_ord-1) * (2/param.sq_side);
        d_sq_dxbar = [d_sq_dx, d_sq_dy, 0, 0, 0, 0];
    else
        d_sq_dxbar = zeros(1, param.nx+2);
    end
    
    % --- 4. Rectangular Obstacle Term ---
    % Similar logic with different widths for x and y
    dx_rect = (pos(1) - param.rect_cen(1)) / (param.rect_width/2);
    dy_rect = (pos(2) - param.rect_cen(2)) / (param.rect_height/2);
    
    rect_dist_norm = (dx_rect)^P_ord + (dy_rect)^P_ord;
    rect_term_val = 1 - rect_dist_norm;
    
    if rect_term_val > 0
        d_rect_dx = -P_ord * (dx_rect)^(P_ord-1) * (2/param.rect_width);
        d_rect_dy = -P_ord * (dy_rect)^(P_ord-1) * (2/param.rect_height);
        d_rect_dxbar = [d_rect_dx, d_rect_dy, 0, 0, 0, 0];
    else
        d_rect_dxbar = zeros(1, param.nx+2);
    end
    
    % --- Combine Costs and Derivatives ---
    
    % Total gradient w.r.t augmented state
    total_grad_xbar = d_vel_dxbar + d_obst_dxbar + d_sq_dxbar + d_rect_dxbar;
    
    PfbarPxbar = [param.Ac, zeros(param.nx, 2); ...
                  total_grad_xbar; ...
                  zeros(1, param.nx+2)];
    
    PfbarPu = [param.Bc; zeros(1, param.nu); u'];
    
    DuDt = zeros(param.nu, 1);
    
    % Sum of costs (penalties)
    cost_vel  = 0.5 * max(vel_term_val, 0)^2;
    cost_circ = 0.5 * max(obst_term_val, 0)^2;
    cost_sq   = 0.5 * max(sq_term_val, 0)^2;
    cost_rect = 0.5 * max(rect_term_val, 0)^2;
    
    DxbarDt = [param.Ac * x + param.Bc * u; ...
               cost_vel + cost_circ + cost_sq + cost_rect; ...
               0.5 * norm(u)^2];
               
    DPhi_xDt = PfbarPxbar * Phi_x; 
    DPhi_uDt = PfbarPxbar * Phi_u + PfbarPu; 
    
    dydt = [DuDt; DxbarDt; reshape(DPhi_xDt, [], 1); reshape(DPhi_uDt, [], 1)]; 
end