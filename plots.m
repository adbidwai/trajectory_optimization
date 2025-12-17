clear; clc; close all;

% Define Shape Parameters
center = [0, 0];
width = 4;   % Total width (side length)
height = 4;  % Total height
a = width / 2;
b = height / 2;

% Resolution for drawing smooth curves
theta = linspace(0, 2*pi, 1000);

% --- Calculate Shapes ---

% 1. Standard Circle/Ellipse (n = 2)
n_ellipse = 2;
x_ell = center(1) + a * sign(cos(theta)) .* abs(cos(theta)).^(2/n_ellipse);
y_ell = center(2) + b * sign(sin(theta)) .* abs(sin(theta)).^(2/n_ellipse);

% 2. Intermediate Superellipse (n = 4) - "Squircle"
n_mid = 4;
x_mid = center(1) + a * sign(cos(theta)) .* abs(cos(theta)).^(2/n_mid);
y_mid = center(2) + b * sign(sin(theta)) .* abs(sin(theta)).^(2/n_mid);

% 3. High-Order Approximation (n = 10) - Used in Optimization
n_opt = 10;
x_opt = center(1) + a * sign(cos(theta)) .* abs(cos(theta)).^(2/n_opt);
y_opt = center(2) + b * sign(sin(theta)) .* abs(sin(theta)).^(2/n_opt);

% 4. True Square (Reference)
x_sq = [center(1)-a, center(1)+a, center(1)+a, center(1)-a, center(1)-a];
y_sq = [center(2)-b, center(2)-b, center(2)+b, center(2)+b, center(2)-b];

% --- Plotting ---
figure('Position', [100, 100, 700, 600], 'Color', 'w');
hold on; grid on; axis equal;

% Plot lines with varying styles
plot(x_sq, y_sq, 'k-', 'LineWidth', 3, 'DisplayName', 'True Square (Target)');
plot(x_opt, y_opt, 'r-', 'LineWidth', 2, 'DisplayName', sprintf('Superellipse (n=%d)', n_opt));
plot(x_mid, y_mid, 'b--', 'LineWidth', 2, 'DisplayName', sprintf('Superellipse (n=%d)', n_mid));
plot(x_ell, y_ell, 'g:', 'LineWidth', 2, 'DisplayName', 'Standard Ellipse (n=2)');

% Annotations and Labels
legend('Location', 'best', 'FontSize', 12);
title('Superellipse Approximation of Square Geometry', 'FontSize', 14, 'FontWeight', 'bold');
xlabel('X (normalized width)', 'FontSize', 12);
ylabel('Y (normalized height)', 'FontSize', 12);

% Add the Equation to the plot for context
eq_str = '$$ \left| \frac{x}{a} \right|^n + \left| \frac{y}{b} \right|^n = 1 $$';
text(0, 0, eq_str, 'Interpreter', 'latex', 'FontSize', 18, 'HorizontalAlignment', 'center', 'BackgroundColor', 'w', 'EdgeColor', 'k');

xlim([-3 3]); ylim([-3 3]);
hold off;


clear; clc; close all;

% Define Shape Parameters for Rectangle
center = [0, 0];
width = 6;     % Different width
height = 3;    % Different height
a = width / 2; % semi-width
b = height / 2; % semi-height

% Resolution for drawing smooth curves
theta = linspace(0, 2*pi, 1000);

% --- Calculate Shapes ---

% 1. Standard Ellipse (n = 2)
n_ellipse = 2;
x_ell = center(1) + a * sign(cos(theta)) .* abs(cos(theta)).^(2/n_ellipse);
y_ell = center(2) + b * sign(sin(theta)) .* abs(sin(theta)).^(2/n_ellipse);

% 2. Intermediate Superellipse (n = 4)
n_mid = 4;
x_mid = center(1) + a * sign(cos(theta)) .* abs(cos(theta)).^(2/n_mid);
y_mid = center(2) + b * sign(sin(theta)) .* abs(sin(theta)).^(2/n_mid);

% 3. High-Order Approximation (n = 10) - Used in Optimization
n_opt = 10;
x_opt = center(1) + a * sign(cos(theta)) .* abs(cos(theta)).^(2/n_opt);
y_opt = center(2) + b * sign(sin(theta)) .* abs(sin(theta)).^(2/n_opt);

% 4. True Rectangle (Reference)
x_rect = [center(1)-a, center(1)+a, center(1)+a, center(1)-a, center(1)-a];
y_rect = [center(2)-b, center(2)-b, center(2)+b, center(2)+b, center(2)-b];

% --- Plotting ---
figure('Position', [100, 100, 800, 500], 'Color', 'w'); % Slightly wider figure
hold on; grid on; axis equal;

% Plot lines with same style as previous code
plot(x_rect, y_rect, 'k-', 'LineWidth', 3, 'DisplayName', 'True Rectangle (Target)');
plot(x_opt, y_opt, 'r-', 'LineWidth', 2, 'DisplayName', sprintf('Superellipse (n=%d)', n_opt));
plot(x_mid, y_mid, 'b--', 'LineWidth', 2, 'DisplayName', sprintf('Superellipse (n=%d)', n_mid));
plot(x_ell, y_ell, 'g:', 'LineWidth', 2, 'DisplayName', 'Standard Ellipse (n=2)');

% Annotations and Labels
legend('Location', 'best', 'FontSize', 12);
title('Superellipse Approximation of Rectangular Geometry', 'FontSize', 14, 'FontWeight', 'bold');
xlabel('X (normalized width)', 'FontSize', 12);
ylabel('Y (normalized height)', 'FontSize', 12);

% Add the Equation to the plot for context
eq_str = '$$ \left| \frac{x}{a} \right|^n + \left| \frac{y}{b} \right|^n = 1 $$';
text(0, 0, eq_str, 'Interpreter', 'latex', 'FontSize', 18, ...
    'HorizontalAlignment', 'center', 'BackgroundColor', 'w', 'EdgeColor', 'k');

% Adjust limits to fit the rectangle nicely
xlim([-4 4]); ylim([-2.5 2.5]);
hold off;