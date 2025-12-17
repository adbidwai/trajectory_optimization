clear; clc; close all;

%% 1. Parameters
param = struct;
param.nx = 6;      % State: x, y, z, vx, vy, vz
param.nu = 3;      % Input: ax, ay, az
param.x0hat = zeros(param.nx, 1);       % Start: [0;0;0; 0;0;0]
param.xfhat = [10; 10; 10; 0; 0; 0];    % End:   [10;10;10; 0;0;0]
param.tf = 10;     
param.N = 30;      % Discretization points
param.tstamps = linspace(0, param.tf, param.N); 
param.umax = 5 * ones(param.nu, 1); 
param.umin = -param.umax;            
param.velmax = 3.0;                  

% --- OBSTACLE DEFINITIONS (CORRECTED FOR GROUNDING) ---
% Obstacle 1: Finite Cylinder
% Radius=2, Half-Height=4. To sit on ground, Z_cen must be 4.
param.obs(1).type = 2; 
param.obs(1).cen  = [4; 4; 4];    
param.obs(1).dim  = [2; 0; 4];    

% Obstacle 2: Cuboid (Box)
% Half-Height=2.0. To sit on ground, Z_cen must be 2.0.
param.obs(2).type = 3; 
param.obs(2).cen  = [7; 8; 2];    % <--- CHANGED from 6 to 2
param.obs(2).dim  = [1.5; 1.5; 2.0]; 

% Obstacle 3: Sphere
% Radius=1.5. To sit on ground, Z_cen must be 1.5.
param.obs(3).type = 1; 
param.obs(3).cen  = [2; 7; 1.5];  % <--- CHANGED from 2 to 1.5
param.obs(3).dim  = [1.5; 0; 0];  

% Dynamics & Mappings
param.Ac = [zeros(3, 3), eye(3); zeros(3, 6)];
param.Bc = [zeros(3, 3); eye(3)];
param.xbar2pos = [eye(3), zeros(3, 3), zeros(3, 2)];
param.xbar2vel = [zeros(3, 3), eye(3), zeros(3, 2)];

% Pre-allocation
Ak = zeros(param.nx+2, param.nx+2, param.N-1);
Bk = zeros(param.nx+2, param.nu, param.N-1);
ck = zeros(param.nx+2, param.N-1);

%% 2. Prox-Linear Method Setup
maxiter = 50;    
eps_tol = 1e-2;    
gam = 50;         
rho = 1/gam;       
eps_path = 1e-3;   

% --- Initialization ---
xi_tilde = zeros(param.nx+2, param.N);
mid_pt = [5; 5; 5; 0; 0; 0]; % Simple heuristic midpoint
split_idx = round(param.N/2);
for i = 1:param.nx
    xi_tilde(i, 1:split_idx) = linspace(param.x0hat(i), mid_pt(i), split_idx);
    xi_tilde(i, split_idx:end) = linspace(mid_pt(i), param.xfhat(i), param.N - split_idx + 1);
end
eta_tilde = zeros(param.nu, param.N-1); 

fprintf('Starting Optimization...\n');
for iter = 1:maxiter
    % --- Linearization Phase ---
    for k = 1:param.N-1
        init_val = [eta_tilde(:, k); xi_tilde(:, k); ...
                    reshape(eye(param.nx+2), [], 1); ...
                    reshape(zeros(param.nx+2, param.nu), [], 1)];
        [~, int_hist] = ode45(@(t, y) me_dyn_ode(t, y, param), ...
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
    
    % --- Optimization Phase (YALMIP) ---
    yalmip('clear')
    xi = sdpvar(param.nx+2, param.N, 'full');
    eta = sdpvar(param.nu, param.N-1, 'full');
    q = sdpvar(param.nx+2, param.N-1, 'full'); 
    r = sdpvar(param.nx+2, param.N-1, 'full'); 
    
    constr = [xi(:, 1) == [param.x0hat; zeros(2, 1)], ...
              xi(1:param.nx, param.N) == param.xfhat];
          
    for k = 1:param.N-1
        constr = [constr, xi(:, k+1) == Ak(:, :, k) * xi(:, k) + ...
                  Bk(:, :, k) * eta(:, k) + ck(:, k) + q(:, k) - r(:, k)];
        constr = [constr, eta(:, k) <= param.umax, ...
                  eta(:, k) >= param.umin, ...
                  xi(param.nx+1, k+1) <= eps_path]; 
        constr = [constr, norm(param.xbar2vel * xi(:, k+1)) <= param.velmax];
    end
    constr = [constr, q >= 0, r >= 0];
    
    obj = xi(end, end) + gam * sum(sum(q + r)) + ...
          (0.5/rho) * sum(sum((xi - xi_tilde).^2)) + ...
          (0.5/rho) * sum(sum((eta - eta_tilde).^2));
          
    options = sdpsettings('verbose', 0, 'solver', 'mosek'); 
    solution = optimize(constr, obj, options);
    
    if solution.problem ~= 0
        warning('Solver warning: %s', solution.info);
    end
    
    xi_opt = value(xi);
    eta_opt = value(eta);
    
    step = (sum(sum((xi_opt - xi_tilde).^2)) + sum(sum((eta_opt - eta_tilde).^2)))^0.5;
    vio = sum(sum(value(q) + value(r)));
    
    fprintf('Iter %d | Vio: %.3e | Step: %.3e\n', iter, vio, step);
    if step <= eps_tol && vio <= eps_tol
        fprintf('Converged!\n');
        break
    else
        xi_tilde = xi_opt;
        eta_tilde = eta_opt;
    end
end

%% 3. Simulation & Plotting
xopt = zeros(param.nx, param.N);
xopt(:, 1) = param.x0hat;
x_hist = [];
for k = 1:param.N-1
    [~, int_hist] = ode45(@(t, x) reshape(param.Ac * x + param.Bc * eta_opt(:, k), [], 1), ...
        [param.tstamps(k), param.tstamps(k+1)], xopt(:, k));
    x_hist = [x_hist, int_hist(2:end, :)'];
    xopt(:, k+1) = x_hist(:, end);
end

figure('Position', [100, 100, 1000, 800])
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
             'FaceColor', 'r', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
             
    elseif param.obs(i).type == 2 % Finite Cylinder
        % 1. Solid Visual Reference
        [X, Y, Z] = cylinder(d(1), 30);
        Z = Z * (2*d(3)) - d(3); % Scale Z to [-H, +H]
        surf(X+c(1), Y+c(2), Z+c(3), ...
             'FaceColor', 'b', 'FaceAlpha', 0.1, 'EdgeColor', 'none');
        
        % 2. Math Approximation Wireframe
        z_vals = linspace(-d(3), d(3), 40);
        % r^2/R^2 + (z/H)^10 = 1  => r = R * sqrt(1 - (z/H)^10)
        r_vals = d(1) * sqrt(max(0, 1 - (z_vals./d(3)).^10)); 
        [Theta, Z_grid] = meshgrid(linspace(0, 2*pi, 30), z_vals);
        [~, R_grid] = meshgrid(linspace(0, 2*pi, 30), r_vals);
        
        X_approx = R_grid .* cos(Theta) + c(1);
        Y_approx = R_grid .* sin(Theta) + c(2);
        Z_approx = Z_grid + c(3);
        
        mesh(X_approx, Y_approx, Z_approx, ...
             'EdgeColor', [0.2 0.2 1], 'FaceColor', 'none', 'EdgeAlpha', 0.4);
             
    elseif param.obs(i).type == 3 % Cuboid
        % 1. Solid Visual Reference
        v = [-d(1) -d(2) -d(3);  d(1) -d(2) -d(3);  d(1)  d(2) -d(3); -d(1)  d(2) -d(3); ...
             -d(1) -d(2)  d(3);  d(1) -d(2)  d(3);  d(1)  d(2)  d(3); -d(1)  d(2)  d(3)];
        f = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
        v = v + c'; 
        patch('Vertices', v, 'Faces', f, 'FaceColor', 'm', 'FaceAlpha', 0.1, 'EdgeColor', 'm');
        
        % 2. Math Approximation Wireframe (Super-Ellipsoid p=10)
        p = 10; 
        num_pts = 40;
        eta = linspace(-pi/2, pi/2, num_pts);
        omega = linspace(-pi, pi, num_pts);
        [ETA, OMEGA] = meshgrid(eta, omega);
        
        cos_eta = sign(cos(ETA)) .* abs(cos(ETA)).^(2/p);
        sin_eta = sign(sin(ETA)) .* abs(sin(ETA)).^(2/p);
        cos_omg = sign(cos(OMEGA)) .* abs(cos(OMEGA)).^(2/p);
        sin_omg = sign(sin(OMEGA)) .* abs(sin(OMEGA)).^(2/p);
        
        X_se = d(1) * cos_eta .* cos_omg + c(1);
        Y_se = d(2) * cos_eta .* sin_omg + c(2);
        Z_se = d(3) * sin_eta + c(3);
        
        mesh(X_se, Y_se, Z_se, 'EdgeColor', [0.8 0 0.8], 'FaceColor', 'none', 'EdgeAlpha', 0.4);
    end
end

plot3(x_hist(1, :), x_hist(2, :), x_hist(3, :), 'k', 'LineWidth', 2);
plot3(param.x0hat(1), param.x0hat(2), param.x0hat(3), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
plot3(param.xfhat(1), param.xfhat(2), param.xfhat(3), 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
title('Grounded Obstacle Avoidance')

%% 4. ODE Function
function dydt = me_dyn_ode(t, y, param)
    u = y(1:param.nu); 
    xbar = y(param.nu+1:param.nu+param.nx+2); 
    x = xbar(1:param.nx); 
    
    idx_Phix_start = param.nu + param.nx + 3;
    idx_Phix_end = param.nu + (param.nx+2)*(param.nx+3);
    Phi_x = reshape(y(idx_Phix_start:idx_Phix_end), param.nx+2, param.nx+2);
    
    idx_Phiu_start = param.nu + (param.nx+2)*(param.nx+3) + 1;
    idx_Phiu_end = param.nu + (param.nx+2)*(param.nu + param.nx + 3);
    Phi_u = reshape(y(idx_Phiu_start:idx_Phiu_end), param.nx+2, param.nu);
    
    pos = param.xbar2pos * xbar;
    
    penalty_weight = 500; 
    
    total_obst_cost = 0;
    d_total_obst_dxbar = zeros(1, param.nx+2);
    
    for i = 1:length(param.obs)
        c = param.obs(i).cen;
        d = param.obs(i).dim;
        val = 0;
        grad_pos = zeros(1, 3);
        
        if param.obs(i).type == 1 % Sphere (p=2)
            dist_sq = norm(pos - c)^2;
            val = 1 - dist_sq / d(1)^2;
            if val > 0
                grad_pos = -2 * (pos - c)' / d(1)^2;
            end
            
        elseif param.obs(i).type == 2 % Finite Cylinder
            rad = d(1);
            h   = d(3);
            % Approximation: (r/R)^2 + (z/H)^10 = 1
            term_xy = ((pos(1)-c(1))^2 + (pos(2)-c(2))^2) / rad^2;
            term_z  = ((pos(3)-c(3))/h)^10; 
            
            val = 1 - (term_xy + term_z);
            if val > 0
                % Derivative of x^2 is 2x
                grad_xy = -2 * [pos(1)-c(1), pos(2)-c(2)] / rad^2;
                % Derivative of z^10 is 10*z^9
                grad_z  = -10 * (pos(3)-c(3))^9 / h^10;
                grad_pos = [grad_xy, grad_z];
            end
            
        elseif param.obs(i).type == 3 % Cuboid (Box)
            % Approximation: (x/rx)^10 + (y/ry)^10 + (z/rz)^10 = 1
            p = 10;
            term_x = ((pos(1)-c(1))/d(1))^p;
            term_y = ((pos(2)-c(2))/d(2))^p;
            term_z = ((pos(3)-c(3))/d(3))^p;
            
            val = 1 - (term_x + term_y + term_z);
            if val > 0
                % Derivative of x^10 is 10*x^9
                grad_pos = [ -p * (pos(1)-c(1))^(p-1) / d(1)^p, ...
                             -p * (pos(2)-c(2))^(p-1) / d(2)^p, ...
                             -p * (pos(3)-c(3))^(p-1) / d(3)^p ];
            end
        end
        
        cost_i = 0.5 * penalty_weight * max(val, 0)^2;
        total_obst_cost = total_obst_cost + cost_i;
        
        if val > 0
            d_cost_dpos = penalty_weight * val * grad_pos;
            d_total_obst_dxbar = d_total_obst_dxbar + d_cost_dpos * param.xbar2pos;
        end
    end
    
    vel_term_val = (1/param.velmax^2) * norm(param.xbar2vel * xbar)^2 - 1;
    cost_vel = 0.5 * max(vel_term_val, 0)^2;
    d_vel_dxbar = (vel_term_val > 0) * (1/param.velmax^2) * (param.xbar2vel * xbar)' * param.xbar2vel;
    
    PfbarPxbar = [param.Ac, zeros(param.nx, 2); ...
                  d_vel_dxbar + d_total_obst_dxbar; ...
                  zeros(1, param.nx+2)];
    
    PfbarPu = [param.Bc; zeros(1, param.nu); u'];
    
    DxbarDt = [param.Ac * x + param.Bc * u; ...
               cost_vel + total_obst_cost; ...
               0.5 * norm(u)^2]; 
               
    DPhi_xDt = PfbarPxbar * Phi_x; 
    DPhi_uDt = PfbarPxbar * Phi_u + PfbarPu; 
    
    dydt = [zeros(param.nu, 1); DxbarDt; reshape(DPhi_xDt, [], 1); reshape(DPhi_uDt, [], 1)]; 
end