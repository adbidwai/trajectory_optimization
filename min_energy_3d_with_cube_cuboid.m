% clear; clc; close all;
% 
% %% 1. Parameters
% param = struct;
% param.nx = 6;      % State: x, y, z, vx, vy, vz
% param.nu = 3;      % Input: ax, ay, az
% param.x0hat = zeros(param.nx, 1);       % Start: [0;0;0; 0;0;0]
% param.xfhat = [10; 10; 2; 0; 0; 0];    % End:   [10;10;10; 0;0;0]
% param.tf = 10;     
% param.N = 30;      % Discretization points
% param.tstamps = linspace(0, param.tf, param.N); 
% 
% param.umax = 5 * ones(param.nu, 1);  % Slightly higher authority for turns
% param.umin = -param.umax;            
% param.velmax = 3.0;                  
% 
% % --- OBSTACLE DEFINITIONS ---
% % Obstacle 1: Finite Cylinder (The problematic one)
% param.obs(1).type = 2; 
% param.obs(1).cen  = [4; 4; 4];    % Center 
% param.obs(1).dim  = [2; 0; 4];    % Radius=2, Half-Height=4 (Total Height=8)
% 
% % Obstacle 2: Cuboid (Box)
% param.obs(2).type = 3; 
% param.obs(2).cen  = [7; 8; 6];    
% param.obs(2).dim  = [1.5; 1.5; 2.0]; % [rx, ry, rz]
% 
% % Obstacle 3: Sphere
% param.obs(3).type = 1; 
% param.obs(3).cen  = [2; 7; 2];
% param.obs(3).dim  = [1.5; 0; 0];  % Radius
% 
% % Continuous-time dynamics
% param.Ac = [zeros(3, 3), eye(3); zeros(3, 6)];
% param.Bc = [zeros(3, 3); eye(3)];
% 
% % Mappings
% param.xbar2pos = [eye(3), zeros(3, 3), zeros(3, 2)];
% param.xbar2vel = [zeros(3, 3), eye(3), zeros(3, 2)];
% 
% % Pre-allocation
% Ak = zeros(param.nx+2, param.nx+2, param.N-1);
% Bk = zeros(param.nx+2, param.nu, param.N-1);
% ck = zeros(param.nx+2, param.N-1);
% 
% %% 2. Prox-Linear Method Setup
% maxiter = 50;    
% eps_tol = 1e-2;    
% gam = 50;         
% rho = 1/gam;       
% eps_path = 1e-3;   
% 
% % --- FIX 1: "Dog-Leg" Initialization ---
% % Instead of a straight line (which goes through the cylinder),
% % we initialize with a path that goes AROUND.
% xi_tilde = zeros(param.nx+2, param.N);
% 
% % We define a "waypoint" to pull the initial guess to the side
% % Start is [0,0,0], Obstacle is at [4,4,4]. 
% % Let's guess a point at [2, 8, 5] to go around the "left/top"
% mid_pt = [2; 8; 5; 0; 0; 0]; 
% split_idx = round(param.N/2);
% 
% for i = 1:param.nx
%     % First leg: Start -> Midpoint
%     xi_tilde(i, 1:split_idx) = linspace(param.x0hat(i), mid_pt(i), split_idx);
%     % Second leg: Midpoint -> Goal
%     xi_tilde(i, split_idx:end) = linspace(mid_pt(i), param.xfhat(i), param.N - split_idx + 1);
% end
% eta_tilde = zeros(param.nu, param.N-1); 
% 
% fprintf('Starting Optimization...\n');
% 
% for iter = 1:maxiter
%     % --- Linearization Phase ---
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
%         idx_Ak_start = param.nu + param.nx + 3;
%         idx_Ak_end = param.nu + (param.nx+2)*(param.nx+3);
%         idx_Bk_start = param.nu + (param.nx+2)*(param.nx+3) + 1;
%         idx_Bk_end = param.nu + (param.nx+2)*(param.nu + param.nx + 3);
% 
%         Ak(:, :, k) = reshape(coeff(idx_Ak_start:idx_Ak_end), param.nx+2, param.nx+2);
%         Bk(:, :, k) = reshape(coeff(idx_Bk_start:idx_Bk_end), param.nx+2, param.nu);
%         ck(:, k) = -Ak(:, :, k) * xi_tilde(:, k) - Bk(:, :, k) * eta_tilde(:, k) + xbar;
%     end
% 
%     % --- Optimization Phase (YALMIP) ---
%     yalmip('clear')
%     xi = sdpvar(param.nx+2, param.N, 'full');
%     eta = sdpvar(param.nu, param.N-1, 'full');
%     q = sdpvar(param.nx+2, param.N-1, 'full'); 
%     r = sdpvar(param.nx+2, param.N-1, 'full'); 
% 
%     constr = [xi(:, 1) == [param.x0hat; zeros(2, 1)], ...
%               xi(1:param.nx, param.N) == param.xfhat];
% 
%     for k = 1:param.N-1
%         constr = [constr, xi(:, k+1) == Ak(:, :, k) * xi(:, k) + ...
%                   Bk(:, :, k) * eta(:, k) + ck(:, k) + q(:, k) - r(:, k)];
%         constr = [constr, eta(:, k) <= param.umax, ...
%                   eta(:, k) >= param.umin, ...
%                   xi(param.nx+1, k+1) <= eps_path]; 
%         constr = [constr, norm(param.xbar2vel * xi(:, k+1)) <= param.velmax];
%     end
%     constr = [constr, q >= 0, r >= 0];
% 
%     obj = xi(end, end) + gam * sum(sum(q + r)) + ...
%           (0.5/rho) * sum(sum((xi - xi_tilde).^2)) + ...
%           (0.5/rho) * sum(sum((eta - eta_tilde).^2));
% 
%     options = sdpsettings('verbose', 0, 'solver', 'mosek'); % Use mosek/gurobi/osqp
%     solution = optimize(constr, obj, options);
% 
%     if solution.problem ~= 0
%         warning('Solver warning: %s', solution.info);
%     end
% 
%     xi_opt = value(xi);
%     eta_opt = value(eta);
% 
%     step = (sum(sum((xi_opt - xi_tilde).^2)) + sum(sum((eta_opt - eta_tilde).^2)))^0.5;
%     vio = sum(sum(value(q) + value(r)));
% 
%     fprintf('Iter %d | Vio: %.3e | Step: %.3e\n', iter, vio, step);
%     if step <= eps_tol && vio <= eps_tol
%         fprintf('Converged!\n');
%         break
%     else
%         xi_tilde = xi_opt;
%         eta_tilde = eta_opt;
%     end
% end
% 
% %% 3. Simulation & Plotting
% xopt = zeros(param.nx, param.N);
% xopt(:, 1) = param.x0hat;
% x_hist = [];
% for k = 1:param.N-1
%     [~, int_hist] = ode45(@(t, x) reshape(param.Ac * x + param.Bc * eta_opt(:, k), [], 1), ...
%         [param.tstamps(k), param.tstamps(k+1)], xopt(:, k));
%     x_hist = [x_hist, int_hist(2:end, :)'];
%     xopt(:, k+1) = x_hist(:, end);
% end
% 
% figure('Position', [100, 100, 1000, 700])
% hold on
% grid on
% axis equal
% xlabel('X'); ylabel('Y'); zlabel('Z');
% view(3)
% xlim([-2 12]); ylim([-2 12]); zlim([0 12]);
% 
% % --- Draw Obstacles ---
% for i = 1:length(param.obs)
%     c = param.obs(i).cen;
%     d = param.obs(i).dim;
% 
%     if param.obs(i).type == 1 % Sphere
%         [X, Y, Z] = sphere(20);
%         surf(X*d(1)+c(1), Y*d(1)+c(2), Z*d(1)+c(3), ...
%              'FaceColor', 'r', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
% 
%     elseif param.obs(i).type == 2 % Finite Cylinder
%         [X, Y, Z] = cylinder(d(1), 20);
%         Z = Z * (2*d(3)) - d(3); % Scale Z from [-1,1] to [-Height, Height]
%         surf(X+c(1), Y+c(2), Z+c(3), ...
%              'FaceColor', 'b', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
% 
%     elseif param.obs(i).type == 3 % Cuboid (Ellipsoid Visual)
%         [X, Y, Z] = sphere(20);
%         surf(X*d(1)+c(1), Y*d(2)+c(2), Z*d(3)+c(3), ...
%              'FaceColor', 'm', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
%     end
% end
% 
% % --- Draw Trajectory ---
% plot3(x_hist(1, :), x_hist(2, :), x_hist(3, :), 'k', 'LineWidth', 2);
% plot3(param.x0hat(1), param.x0hat(2), param.x0hat(3), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
% plot3(param.xfhat(1), param.xfhat(2), param.xfhat(3), 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
% 
% % Show Initial Guess (Dashed Line) to see the "Nudge"
% plot3(xi_tilde(1,:), xi_tilde(2,:), xi_tilde(3,:), 'g--', 'LineWidth', 1);
% 
% title('Trajectory Optimization with Fixed Obstacle Avoidance')
% legend('Sphere', 'Finite Cyl', 'Cuboid', 'Final Path', 'Start', 'Goal', 'Initial Guess')
% 
% %% 4. ODE Function
% function dydt = me_dyn_ode(t, y, param)
%     u = y(1:param.nu); 
%     xbar = y(param.nu+1:param.nu+param.nx+2); 
%     x = xbar(1:param.nx); 
% 
%     idx_Phix_start = param.nu + param.nx + 3;
%     idx_Phix_end = param.nu + (param.nx+2)*(param.nx+3);
%     Phi_x = reshape(y(idx_Phix_start:idx_Phix_end), param.nx+2, param.nx+2);
% 
%     idx_Phiu_start = param.nu + (param.nx+2)*(param.nx+3) + 1;
%     idx_Phiu_end = param.nu + (param.nx+2)*(param.nu + param.nx + 3);
%     Phi_u = reshape(y(idx_Phiu_start:idx_Phiu_end), param.nx+2, param.nu);
% 
%     pos = param.xbar2pos * xbar;
% 
%     % --- FIX 2: High Penalty Weight ---
%     % Increases the cost of hitting an obstacle significantly
%     penalty_weight = 500; 
% 
%     total_obst_cost = 0;
%     d_total_obst_dxbar = zeros(1, param.nx+2);
% 
%     for i = 1:length(param.obs)
%         c = param.obs(i).cen;
%         d = param.obs(i).dim;
%         val = 0;
%         grad_pos = zeros(1, 3);
% 
%         if param.obs(i).type == 1 % Sphere
%             dist_sq = norm(pos - c)^2;
%             val = 1 - dist_sq / d(1)^2;
%             if val > 0
%                 grad_pos = -2 * (pos - c)' / d(1)^2;
%             end
% 
%         elseif param.obs(i).type == 2 % Finite Cylinder
%             % Equation: (r_xy/R)^2 + ((z-cz)/H)^4 <= 1
%             rad = d(1);
%             h   = d(3);
% 
%             term_xy = ((pos(1)-c(1))^2 + (pos(2)-c(2))^2) / rad^2;
%             term_z  = ((pos(3)-c(3))/h)^4; 
% 
%             val = 1 - (term_xy + term_z);
% 
%             if val > 0
%                 grad_pos = [ -2*(pos(1)-c(1))/rad^2, ...
%                              -2*(pos(2)-c(2))/rad^2, ...
%                              -4*((pos(3)-c(3))^3) / h^4 ]; 
%             end
% 
%         elseif param.obs(i).type == 3 % Cuboid (Ellipsoid)
%             term_x = ((pos(1)-c(1))/d(1))^2;
%             term_y = ((pos(2)-c(2))/d(2))^2;
%             term_z = ((pos(3)-c(3))/d(3))^2;
%             val = 1 - (term_x + term_y + term_z);
%             if val > 0
%                 grad_pos = [ -2*(pos(1)-c(1))/d(1)^2, ...
%                              -2*(pos(2)-c(2))/d(2)^2, ...
%                              -2*(pos(3)-c(3))/d(3)^2 ];
%             end
%         end
% 
%         % Apply Weight to Cost and Gradient
%         cost_i = 0.5 * penalty_weight * max(val, 0)^2;
%         total_obst_cost = total_obst_cost + cost_i;
% 
%         if val > 0
%             d_cost_dpos = penalty_weight * val * grad_pos;
%             d_total_obst_dxbar = d_total_obst_dxbar + d_cost_dpos * param.xbar2pos;
%         end
%     end
% 
%     % Velocity Limit
%     vel_term_val = (1/param.velmax^2) * norm(param.xbar2vel * xbar)^2 - 1;
%     cost_vel = 0.5 * max(vel_term_val, 0)^2;
%     d_vel_dxbar = (vel_term_val > 0) * (1/param.velmax^2) * (param.xbar2vel * xbar)' * param.xbar2vel;
% 
%     % Total Gradients
%     PfbarPxbar = [param.Ac, zeros(param.nx, 2); ...
%                   d_vel_dxbar + d_total_obst_dxbar; ...
%                   zeros(1, param.nx+2)];
% 
%     PfbarPu = [param.Bc; zeros(1, param.nu); u'];
% 
%     DxbarDt = [param.Ac * x + param.Bc * u; ...
%                cost_vel + total_obst_cost; ...
%                0.5 * norm(u)^2]; 
% 
%     DPhi_xDt = PfbarPxbar * Phi_x; 
%     DPhi_uDt = PfbarPxbar * Phi_u + PfbarPu; 
% 
%     dydt = [zeros(param.nu, 1); DxbarDt; reshape(DPhi_xDt, [], 1); reshape(DPhi_uDt, [], 1)]; 
% end



% clear; clc; close all;
% 
% %% 1. Parameters
% param = struct;
% param.nx = 6;      % State: x, y, z, vx, vy, vz
% param.nu = 3;      % Input: ax, ay, az
% param.x0hat = zeros(param.nx, 1);       % Start: [0;0;0; 0;0;0]
% param.xfhat = [4; 7; 0; 0; 0; 0];    % End:   [10;10;10; 0;0;0]
% param.tf = 10;     
% param.N = 30;      % Discretization points
% param.tstamps = linspace(0, param.tf, param.N); 
% 
% param.umax = 5 * ones(param.nu, 1); 
% param.umin = -param.umax;            
% param.velmax = 3.0;                  
% 
% % --- OBSTACLE DEFINITIONS ---
% % Obstacle 1: Finite Cylinder (The problematic one)
% param.obs(1).type = 2; 
% param.obs(1).cen  = [4; 4; 4];    
% param.obs(1).dim  = [2; 0; 4];    % Radius=2, Half-Height=4
% 
% % Obstacle 2: Cuboid (Box)
% param.obs(2).type = 3; 
% param.obs(2).cen  = [7; 8; 2];    
% param.obs(2).dim  = [1.5; 1.5; 2.0]; % [rx, ry, rz]
% 
% % Obstacle 3: Sphere
% param.obs(3).type = 1; 
% param.obs(3).cen  = [2; 7; 1.5];
% param.obs(3).dim  = [1.5; 0; 0];  % Radius
% 
% % Dynamics & Mappings
% param.Ac = [zeros(3, 3), eye(3); zeros(3, 6)];
% param.Bc = [zeros(3, 3); eye(3)];
% param.xbar2pos = [eye(3), zeros(3, 3), zeros(3, 2)];
% param.xbar2vel = [zeros(3, 3), eye(3), zeros(3, 2)];
% 
% % Pre-allocation
% Ak = zeros(param.nx+2, param.nx+2, param.N-1);
% Bk = zeros(param.nx+2, param.nu, param.N-1);
% ck = zeros(param.nx+2, param.N-1);
% 
% %% 2. Prox-Linear Method Setup
% maxiter = 50;    
% eps_tol = 1e-2;    
% gam = 50;         
% rho = 1/gam;       
% eps_path = 1e-3;   
% 
% % --- FIX 1: "Dog-Leg" Initialization ---
% xi_tilde = zeros(param.nx+2, param.N);
% mid_pt = [2; 8; 5; 0; 0; 0]; 
% split_idx = round(param.N/2);
% for i = 1:param.nx
%     xi_tilde(i, 1:split_idx) = linspace(param.x0hat(i), mid_pt(i), split_idx);
%     xi_tilde(i, split_idx:end) = linspace(mid_pt(i), param.xfhat(i), param.N - split_idx + 1);
% end
% eta_tilde = zeros(param.nu, param.N-1); 
% 
% fprintf('Starting Optimization...\n');
% 
% for iter = 1:maxiter
%     % --- Linearization Phase ---
%     for k = 1:param.N-1
%         init_val = [eta_tilde(:, k); xi_tilde(:, k); ...
%                     reshape(eye(param.nx+2), [], 1); ...
%                     reshape(zeros(param.nx+2, param.nu), [], 1)];
%         [~, int_hist] = ode45(@(t, y) me_dyn_ode(t, y, param), ...
%             [param.tstamps(k), param.tstamps(k+1)], init_val);
%         coeff = int_hist(end, :)';
%         xbar = coeff(param.nu+1:param.nu+param.nx+2);
% 
%         % Extract matrices
%         idx_Ak_start = param.nu + param.nx + 3;
%         idx_Ak_end = param.nu + (param.nx+2)*(param.nx+3);
%         idx_Bk_start = param.nu + (param.nx+2)*(param.nx+3) + 1;
%         idx_Bk_end = param.nu + (param.nx+2)*(param.nu + param.nx + 3);
% 
%         Ak(:, :, k) = reshape(coeff(idx_Ak_start:idx_Ak_end), param.nx+2, param.nx+2);
%         Bk(:, :, k) = reshape(coeff(idx_Bk_start:idx_Bk_end), param.nx+2, param.nu);
%         ck(:, k) = -Ak(:, :, k) * xi_tilde(:, k) - Bk(:, :, k) * eta_tilde(:, k) + xbar;
%     end
% 
%     % --- Optimization Phase (YALMIP) ---
%     yalmip('clear')
%     xi = sdpvar(param.nx+2, param.N, 'full');
%     eta = sdpvar(param.nu, param.N-1, 'full');
%     q = sdpvar(param.nx+2, param.N-1, 'full'); 
%     r = sdpvar(param.nx+2, param.N-1, 'full'); 
% 
%     constr = [xi(:, 1) == [param.x0hat; zeros(2, 1)], ...
%               xi(1:param.nx, param.N) == param.xfhat];
% 
%     for k = 1:param.N-1
%         constr = [constr, xi(:, k+1) == Ak(:, :, k) * xi(:, k) + ...
%                   Bk(:, :, k) * eta(:, k) + ck(:, k) + q(:, k) - r(:, k)];
%         constr = [constr, eta(:, k) <= param.umax, ...
%                   eta(:, k) >= param.umin, ...
%                   xi(param.nx+1, k+1) <= eps_path]; 
%         constr = [constr, norm(param.xbar2vel * xi(:, k+1)) <= param.velmax];
%     end
%     constr = [constr, q >= 0, r >= 0];
% 
%     obj = xi(end, end) + gam * sum(sum(q + r)) + ...
%           (0.5/rho) * sum(sum((xi - xi_tilde).^2)) + ...
%           (0.5/rho) * sum(sum((eta - eta_tilde).^2));
% 
%     options = sdpsettings('verbose', 0, 'solver', 'mosek'); 
%     solution = optimize(constr, obj, options);
% 
%     if solution.problem ~= 0
%         warning('Solver warning: %s', solution.info);
%     end
% 
%     xi_opt = value(xi);
%     eta_opt = value(eta);
% 
%     step = (sum(sum((xi_opt - xi_tilde).^2)) + sum(sum((eta_opt - eta_tilde).^2)))^0.5;
%     vio = sum(sum(value(q) + value(r)));
% 
%     fprintf('Iter %d | Vio: %.3e | Step: %.3e\n', iter, vio, step);
%     if step <= eps_tol && vio <= eps_tol
%         fprintf('Converged!\n');
%         break
%     else
%         xi_tilde = xi_opt;
%         eta_tilde = eta_opt;
%     end
% end
% 
% %% 3. Simulation & Plotting (Updated Visualization)
% xopt = zeros(param.nx, param.N);
% xopt(:, 1) = param.x0hat;
% x_hist = [];
% for k = 1:param.N-1
%     [~, int_hist] = ode45(@(t, x) reshape(param.Ac * x + param.Bc * eta_opt(:, k), [], 1), ...
%         [param.tstamps(k), param.tstamps(k+1)], xopt(:, k));
%     x_hist = [x_hist, int_hist(2:end, :)'];
%     xopt(:, k+1) = x_hist(:, end);
% end
% 
% figure('Position', [100, 100, 1200, 800])
% hold on
% grid on
% axis equal
% xlabel('X'); ylabel('Y'); zlabel('Z');
% view(3)
% xlim([-2 12]); ylim([-2 12]); zlim([0 12]);
% 
% % --- Draw Obstacles ---
% for i = 1:length(param.obs)
%     c = param.obs(i).cen;
%     d = param.obs(i).dim;
% 
%     if param.obs(i).type == 1 % Sphere
%         [X, Y, Z] = sphere(20);
%         surf(X*d(1)+c(1), Y*d(1)+c(2), Z*d(1)+c(3), ...
%              'FaceColor', 'r', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
% 
%     elseif param.obs(i).type == 2 % Finite Cylinder
%         % 1. Plot SOLID "True" Cylinder (Visual Reference)
%         [X, Y, Z] = cylinder(d(1), 30);
%         Z = Z * (2*d(3)) - d(3); % Scale Z to [-Height, +Height]
%         surf(X+c(1), Y+c(2), Z+c(3), ...
%              'FaceColor', 'b', 'FaceAlpha', 0.1, 'EdgeColor', 'none');
% 
%         % 2. Plot WIREFRAME "Approximation" (Super-Ellipsoid: r^2 + z^4 = 1)
%         % Create parametric grid for the smooth shape
%         z_vals = linspace(-d(3), d(3), 40);
%         % Solve for radius at each height: r(z) = R * sqrt(1 - (z/H)^4)
%         r_vals = d(1) * sqrt(1 - (z_vals./d(3)).^10); 
% 
%         [Theta, Z_grid] = meshgrid(linspace(0, 2*pi, 30), z_vals);
%         [~, R_grid] = meshgrid(linspace(0, 2*pi, 30), r_vals);
% 
%         X_approx = R_grid .* cos(Theta) + c(1);
%         Y_approx = R_grid .* sin(Theta) + c(2);
%         Z_approx = Z_grid + c(3);
% 
%         mesh(X_approx, Y_approx, Z_approx, ...
%              'EdgeColor', [1 0.8 0], 'FaceColor', 'none', 'EdgeAlpha', 0.5); % Yellow wireframe
% 
%     elseif param.obs(i).type == 3 % Cuboid
%         % 1. Plot SOLID "True" Box (Visual Reference)
%         % Define corners of a cube relative to center
%         v = [-d(1) -d(2) -d(3);  d(1) -d(2) -d(3);  d(1)  d(2) -d(3); -d(1)  d(2) -d(3); ...
%              -d(1) -d(2)  d(3);  d(1) -d(2)  d(3);  d(1)  d(2)  d(3); -d(1)  d(2)  d(3)];
%         f = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
%         v = v + c'; % Shift to center
%         patch('Vertices', v, 'Faces', f, 'FaceColor', 'm', 'FaceAlpha', 0.1, 'EdgeColor', 'm');
% 
% 
%         % 2. Plot WIREFRAME "Approximation" (TRUE Super-Ellipsoid)
% 
%         % This Power 'p' MUST match the power used in 'me_dyn_ode'
%         p = 10; % Try 4 for rounded, 10 for boxy
% 
%         % Create angle grids
%         num_pts = 40;
%         eta = linspace(-pi/2, pi/2, num_pts);
%         omega = linspace(-pi, pi, num_pts);
%         [ETA, OMEGA] = meshgrid(eta, omega);
% 
%         % Parametric Super-Ellipsoid Equations
%         % Note: We use 2/p because the constraint is x^p. 
%         % If p=2 (sphere), exponent is 1. If p=10 (box), exponent is 0.2.
% 
%         % Pre-calculate trig terms to keep lines short
%         cos_eta = sign(cos(ETA)) .* abs(cos(ETA)).^(2/p);
%         sin_eta = sign(sin(ETA)) .* abs(sin(ETA)).^(2/p);
%         cos_omg = sign(cos(OMEGA)) .* abs(cos(OMEGA)).^(2/p);
%         sin_omg = sign(sin(OMEGA)) .* abs(sin(OMEGA)).^(2/p);
% 
%         % Generate Coordinates
%         X_se = d(1) * cos_eta .* cos_omg + c(1);
%         Y_se = d(2) * cos_eta .* sin_omg + c(2);
%         Z_se = d(3) * sin_eta + c(3);
% 
%         % Plot the mesh
%         mesh(X_se, Y_se, Z_se, 'EdgeColor', [0 0.8 0], 'FaceColor', 'none', 'EdgeAlpha', 0.6);
%     end
%     %     % 2. Plot WIREFRAME "Approximation" (Ellipsoid)
%     %     [X, Y, Z] = sphere(20);
%     %     mesh(X*d(1)+c(1), Y*d(2)+c(2), Z*d(3)+c(3), ...
%     %          'EdgeColor', [0 0.8 0], 'FaceColor', 'none', 'EdgeAlpha', 0.6); % Green wireframe
%     % end
% 
% end
% 
% % --- Draw Trajectory ---
% plot3(x_hist(1, :), x_hist(2, :), x_hist(3, :), 'k', 'LineWidth', 2);
% plot3(param.x0hat(1), param.x0hat(2), param.x0hat(3), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
% plot3(param.xfhat(1), param.xfhat(2), param.xfhat(3), 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
% plot3(xi_tilde(1,:), xi_tilde(2,:), xi_tilde(3,:), 'g--', 'LineWidth', 1); % Initial Guess
% 
% title('Trajectory Optimization: Solid = Reality, Wireframe = Math Approx')
% legend('Sphere', 'Solid Cyl', 'Smooth Approx', 'Solid Box', 'Ellipsoid Approx', 'Final Path', 'Start', 'Goal', 'Initial Guess')
% 
% %% 4. ODE Function
% function dydt = me_dyn_ode(t, y, param)
%     u = y(1:param.nu); 
%     xbar = y(param.nu+1:param.nu+param.nx+2); 
%     x = xbar(1:param.nx); 
% 
%     idx_Phix_start = param.nu + param.nx + 3;
%     idx_Phix_end = param.nu + (param.nx+2)*(param.nx+3);
%     Phi_x = reshape(y(idx_Phix_start:idx_Phix_end), param.nx+2, param.nx+2);
% 
%     idx_Phiu_start = param.nu + (param.nx+2)*(param.nx+3) + 1;
%     idx_Phiu_end = param.nu + (param.nx+2)*(param.nu + param.nx + 3);
%     Phi_u = reshape(y(idx_Phiu_start:idx_Phiu_end), param.nx+2, param.nu);
% 
%     pos = param.xbar2pos * xbar;
% 
%     penalty_weight = 500; 
% 
%     total_obst_cost = 0;
%     d_total_obst_dxbar = zeros(1, param.nx+2);
% 
%     for i = 1:length(param.obs)
%         c = param.obs(i).cen;
%         d = param.obs(i).dim;
%         val = 0;
%         grad_pos = zeros(1, 3);
% 
%         if param.obs(i).type == 1 % Sphere
%             dist_sq = norm(pos - c)^2;
%             val = 1 - dist_sq / d(1)^2;
%             if val > 0
%                 grad_pos = -2 * (pos - c)' / d(1)^2;
%             end
% 
%         elseif param.obs(i).type == 2 % Finite Cylinder (Super-Ellipsoid)
%             rad = d(1);
%             h   = d(3);
%             term_xy = ((pos(1)-c(1))^2 + (pos(2)-c(2))^2) / rad^2;
%             term_z  = ((pos(3)-c(3))/h)^10; 
%             val = 1 - (term_xy + term_z);
%             if val > 0
%                 grad_pos = [ -2*(pos(1)-c(1))/rad^2, ...
%                              -2*(pos(2)-c(2))/rad^2, ...
%                              -4*((pos(3)-c(3))^3) / h^10 ]; 
%             end
% 
%         elseif param.obs(i).type == 3 % Cuboid (Ellipsoid)
%             term_x = ((pos(1)-c(1))/d(1))^10;
%             term_y = ((pos(2)-c(2))/d(2))^10;
%             term_z = ((pos(3)-c(3))/d(3))^10;
%             val = 1 - (term_x + term_y + term_z);
%             if val > 0
%                 grad_pos = [ -2*(pos(1)-c(1))/d(1)^10, ...
%                              -2*(pos(2)-c(2))/d(2)^10, ...
%                              -2*(pos(3)-c(3))/d(3)^10 ];
%             end
%         end
% 
%         cost_i = 0.5 * penalty_weight * max(val, 0)^2;
%         total_obst_cost = total_obst_cost + cost_i;
% 
%         if val > 0
%             d_cost_dpos = penalty_weight * val * grad_pos;
%             d_total_obst_dxbar = d_total_obst_dxbar + d_cost_dpos * param.xbar2pos;
%         end
%     end
% 
%     vel_term_val = (1/param.velmax^2) * norm(param.xbar2vel * xbar)^2 - 1;
%     cost_vel = 0.5 * max(vel_term_val, 0)^2;
%     d_vel_dxbar = (vel_term_val > 0) * (1/param.velmax^2) * (param.xbar2vel * xbar)' * param.xbar2vel;
% 
%     PfbarPxbar = [param.Ac, zeros(param.nx, 2); ...
%                   d_vel_dxbar + d_total_obst_dxbar; ...
%                   zeros(1, param.nx+2)];
% 
%     PfbarPu = [param.Bc; zeros(1, param.nu); u'];
% 
%     DxbarDt = [param.Ac * x + param.Bc * u; ...
%                cost_vel + total_obst_cost; ...
%                0.5 * norm(u)^2]; 
% 
%     DPhi_xDt = PfbarPxbar * Phi_x; 
%     DPhi_uDt = PfbarPxbar * Phi_u + PfbarPu; 
% 
%     dydt = [zeros(param.nu, 1); DxbarDt; reshape(DPhi_xDt, [], 1); reshape(DPhi_uDt, [], 1)]; 
% end


clear; clc; close all;

%% 1. Parameters
param = struct;
param.nx = 6;      % State: x, y, z, vx, vy, vz
param.nu = 3;      % Input: ax, ay, az
param.x0hat = zeros(param.nx, 1);       % Start
param.xfhat = [4; 7; 0; 0; 0; 0];       % End
param.tf = 10;     
param.N = 30;      % Discretization points
param.tstamps = linspace(0, param.tf, param.N); 

param.umax = 5 * ones(param.nu, 1); 
param.umin = -param.umax;            
param.velmax = 3.0;                  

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
mid_pt = [2; 8; 5; 0; 0; 0]; 
split_idx = round(param.N/2);

% Linear initialization with a waypoint (Dog-leg)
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
        
        % Hard Control Constraints
        constr = [constr, eta(:, k) <= param.umax, ...
                  eta(:, k) >= param.umin];
        
        % Trust region / Slack constraints
        constr = [constr, xi(param.nx+1, k+1) <= eps_path]; 
        
        % Velocity Constraint (Linearized check for safety, though cost handles it too)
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

%% 3. Simulation & Plotting (Updated)
%% 3. Simulation & Plotting (Updated with Legend Fix)
xopt = zeros(param.nx, param.N);
xopt(:, 1) = param.x0hat;

% Track dense history for plotting
x_hist = [];
t_hist = []; 

for k = 1:param.N-1
    [t_seg, int_hist] = ode45(@(t, x) reshape(param.Ac * x + param.Bc * eta_opt(:, k), [], 1), ...
        [param.tstamps(k), param.tstamps(k+1)], xopt(:, k));
    
    % Store history (excluding first point to avoid duplication)
    if k == 1
        x_hist = [x_hist, int_hist'];
        t_hist = [t_hist; t_seg];
    else
        x_hist = [x_hist, int_hist(2:end, :)'];
        t_hist = [t_hist; t_seg(2:end)];
    end
    
    xopt(:, k+1) = x_hist(:, end);
end

% --- FIGURE 1: 3D TRAJECTORY ---
figure('Name', '3D Trajectory', 'Position', [50, 100, 900, 700], 'Color', 'w')
hold on; grid on; axis equal;
xlabel('X'); ylabel('Y'); zlabel('Z');
view(3);
xlim([-2 12]); ylim([-2 12]); zlim([0 12]);

% Initialize graphic handles to avoid "undefined variable" errors if an obstacle type is missing
h_sphere = gobjects(1);
h_cyl    = gobjects(1);
h_approx = gobjects(1);
h_box    = gobjects(1);

% Draw Obstacles
for i = 1:length(param.obs)
    c = param.obs(i).cen;
    d = param.obs(i).dim;
    if param.obs(i).type == 1 % Sphere
        [X, Y, Z] = sphere(20);
        h_sphere = surf(X*d(1)+c(1), Y*d(1)+c(2), Z*d(1)+c(3), ...
             'FaceColor', 'r', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    elseif param.obs(i).type == 2 % Finite Cylinder
        [X, Y, Z] = cylinder(d(1), 30);
        Z = Z * (2*d(3)) - d(3); 
        h_cyl = surf(X+c(1), Y+c(2), Z+c(3), ...
             'FaceColor', 'b', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        % Wireframe approx
        z_vals = linspace(-d(3), d(3), 20);
        r_vals = d(1) * sqrt(1 - (z_vals./d(3)).^10); 
        [Theta, Z_grid] = meshgrid(linspace(0, 2*pi, 20), z_vals);
        [~, R_grid] = meshgrid(linspace(0, 2*pi, 20), r_vals);
        h_approx = mesh(R_grid.*cos(Theta)+c(1), R_grid.*sin(Theta)+c(2), Z_grid+c(3), ...
             'EdgeColor', [0.2 0.2 0.8], 'FaceColor', 'none', 'EdgeAlpha', 0.4); 
    elseif param.obs(i).type == 3 % Cuboid
        v = [-d(1) -d(2) -d(3); d(1) -d(2) -d(3); d(1) d(2) -d(3); -d(1) d(2) -d(3); ...
             -d(1) -d(2) d(3); d(1) -d(2) d(3); d(1) d(2) d(3); -d(1) d(2) d(3)];
        f = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
        h_box = patch('Vertices', v+c', 'Faces', f, 'FaceColor', 'm', 'FaceAlpha', 0.1, 'EdgeColor', 'm');
    end
end

h_path  = plot3(x_hist(1, :), x_hist(2, :), x_hist(3, :), 'k', 'LineWidth', 2);
h_start = plot3(param.x0hat(1), param.x0hat(2), param.x0hat(3), 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g');
h_end   = plot3(param.xfhat(1), param.xfhat(2), param.xfhat(3), 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
h_guess = plot3(xi_tilde(1,:), xi_tilde(2,:), xi_tilde(3,:), 'g--', 'LineWidth', 1);

title('Trajectory Optimization'); 

% Create legend using specific handles and renaming "Box" to "Cuboid"
legend([h_sphere, h_cyl, h_approx, h_box, h_path, h_start, h_end, h_guess], ...
       {'Sphere', 'Cylinder', 'Approx', 'Cuboid', 'Path', 'Start', 'End', 'Guess'}, ...
       'Location', 'best');

% --- FIGURE 2: CONSTRAINT SATISFACTION ---
figure('Name', 'Constraint Satisfaction', 'Position', [960, 100, 700, 700], 'Color', 'w');

% 1. Velocity Constraint
subplot(2, 1, 1);
hold on; grid on;
vel_mag = sqrt(x_hist(4,:).^2 + x_hist(5,:).^2 + x_hist(6,:).^2);
plot(t_hist, vel_mag, 'LineWidth', 2, 'Color', 'b');
yline(param.velmax, 'r--', 'LineWidth', 2, 'Label', 'Max Velocity');
ylabel('Velocity Magnitude (m/s)');
xlabel('Time (s)');
title('Velocity Constraint Check');
ylim([0, max(max(vel_mag), param.velmax)*1.2]);

% 2. Obstacle Constraints
subplot(2, 1, 2);
hold on; grid on;
colors = {'r', 'b', 'm'};
names = {'Sphere', 'Cylinder', 'Cuboid'};

for i = 1:length(param.obs)
    c = param.obs(i).cen;
    d = param.obs(i).dim;
    obs_val = zeros(1, length(t_hist));
    
    for j = 1:length(t_hist)
        pos = x_hist(1:3, j);
        if param.obs(i).type == 1 % Sphere
            % h(x) = 1 - (dist/R)^2. Collision if > 0.
            obs_val(j) = 1 - (norm(pos - c)^2 / d(1)^2);
            
        elseif param.obs(i).type == 2 % Cylinder (Power 10 approximation)
            term_xy = ((pos(1)-c(1))^2 + (pos(2)-c(2))^2) / d(1)^2;
            term_z  = ((pos(3)-c(3))/d(3))^10; 
            obs_val(j) = 1 - (term_xy + term_z);
            
        elseif param.obs(i).type == 3 % Box (Power 10 approximation)
            term_x = ((pos(1)-c(1))/d(1))^10;
            term_y = ((pos(2)-c(2))/d(2))^10;
            term_z = ((pos(3)-c(3))/d(3))^10;
            obs_val(j) = 1 - (term_x + term_y + term_z);
        end
    end
    plot(t_hist, obs_val, 'LineWidth', 2, 'Color', colors{i});
end

yline(0, 'k--', 'LineWidth', 1.5, 'Label', 'Collision Boundary');
ylabel('Constraint Value h(x)');
xlabel('Time (s)');
title('Obstacle Avoidance Check (Violation if > 0)');
legend(names, 'Location', 'best');
ylim([-2 1.5]); % Zoom in near the boundary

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
    
    % --- Penalty Weight ---
    penalty_weight = 500; 
    
    total_obst_cost = 0;
    d_total_obst_dxbar = zeros(1, param.nx+2);
    
    for i = 1:length(param.obs)
        c = param.obs(i).cen;
        d = param.obs(i).dim;
        val = 0;
        grad_pos = zeros(1, 3);
        
        % NOTE: Gradients must match the Power laws used!
        % Derivative of (u)^p is p*u^(p-1) * u'
        
        if param.obs(i).type == 1 % Sphere (Power 2)
            dist_sq = norm(pos - c)^2;
            val = 1 - dist_sq / d(1)^2;
            if val > 0
                % d/dx (1 - (x-c)^2/r^2) = -2(x-c)/r^2
                grad_pos = -2 * (pos - c)' / d(1)^2;
            end
            
        elseif param.obs(i).type == 2 % Finite Cylinder (Power 10 for Z)
            rad = d(1); h = d(3);
            term_xy = ((pos(1)-c(1))^2 + (pos(2)-c(2))^2) / rad^2;
            term_z_raw = (pos(3)-c(3))/h;
            term_z  = term_z_raw^10; 
            
            val = 1 - (term_xy + term_z);
            if val > 0
                % d/dx term_xy = 2(x-c)/r^2
                % d/dz term_z  = 10 * ((z-c)/h)^9 * (1/h)
                grad_pos = [ -2*(pos(1)-c(1))/rad^2, ...
                             -2*(pos(2)-c(2))/rad^2, ...
                             -10 * (term_z_raw^9) / h ]; 
            end
            
        elseif param.obs(i).type == 3 % Cuboid (Power 10)
            tx = (pos(1)-c(1))/d(1);
            ty = (pos(2)-c(2))/d(2);
            tz = (pos(3)-c(3))/d(3);
            
            val = 1 - (tx^10 + ty^10 + tz^10);
            
            if val > 0
                % d/dx (x/r)^10 = 10 * (x/r)^9 * 1/r
                grad_pos = [ -10 * (tx^9)/d(1), ...
                             -10 * (ty^9)/d(2), ...
                             -10 * (tz^9)/d(3) ];
            end
        end
        
        cost_i = 0.5 * penalty_weight * max(val, 0)^2;
        total_obst_cost = total_obst_cost + cost_i;
        
        if val > 0
            d_cost_dpos = penalty_weight * val * grad_pos;
            d_total_obst_dxbar = d_total_obst_dxbar + d_cost_dpos * param.xbar2pos;
        end
    end

    % Velocity Limit Cost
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