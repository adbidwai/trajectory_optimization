function plot_gaussian_contour()
    % 1. Setup the Grid
    % Create a grid of (x,y) points from -3 to 3
    grid_size = 100;
    x = linspace(-10, 10, grid_size);
    y = linspace(-10, 10, grid_size);
    [X, Y] = meshgrid(x, y);

    % 2. Calculate the 2D Gaussian Distribution (The "Hill")
    % We use a standard Gaussian formula: exp(-(x^2 + y^2))
    % Adjusting 'sigma' changes the width (uncertainty)
    sigma = 3.0; 
    Z = exp(-(X.^2 + Y.^2) / (2 * sigma^2));

    % 3. Create the Plot
    figure;
    
    % contourf creates filled 2D contour plots.
    % '12' is the number of distinct "rings" or levels to draw.
    contourf(X, Y, Z, 12, 'LineColor', 'k'); 
    
    % 4. Style the Plot to match your image
    colormap parula;       % 'parula' matches the Blue -> Green -> Yellow gradient
    axis square;           % Ensures the plot is a perfect square
    axis off;              % Hides the numbers and tick marks
    
    % Optional: Add a title
    title('2D Uncertainty Distribution');
end