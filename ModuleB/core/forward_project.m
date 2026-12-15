function [sinogram, theta, xp] = forward_project(img, num_angles)
%FORWARD_PROJECT Computes the parallel-beam forward projection (sinogram) of a 2D image.
    if nargin < 1 || isempty(img)
        img = generate_phantom(256, 'Modified Shepp-Logan');
    end
    if nargin < 2 || isempty(num_angles)
        num_angles = 180;
    end

    validateattributes(img, {'numeric'}, {'2d', 'real', 'nonempty'}, mfilename, 'img', 1);
    validateattributes(num_angles, {'numeric'}, {'scalar', 'integer', 'positive'}, mfilename, 'num_angles', 2);

    img = double(img);
    theta = linspace(0, 180, num_angles + 1);
    theta(end) = [];
    [sinogram, xp] = radon(img, theta);

    if nargout == 0
        fig = figure('Color', 'w', 'Name', 'Forward Projection Preview');
        ax = axes(fig);
        imagesc(ax, theta, xp, sinogram);
        colormap(ax, gray); axis(ax, 'tight', 'xy');
        ax.XColor = 'k'; ax.YColor = 'k';
        xlabel(ax, 'Projection Angle \theta (degrees)', 'Color', 'k');
        ylabel(ax, 'Detector Position x'' (pixels)', 'Color', 'k');
        title(ax, sprintf('Sinogram (%d Angles)', num_angles), 'Color', 'k');
        cb = colorbar(ax); cb.Color = 'k';
        fprintf('[OK] Forward projection complete. Sinogram size: %dx%d\n', ...
            size(sinogram, 1), size(sinogram, 2));
    end
end
