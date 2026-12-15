function x_cross = find_first_crossing(x_vals, y_vals, target)
    x_cross = NaN;
    for k = 1:(numel(y_vals) - 1)
        if y_vals(k) <= target && y_vals(k + 1) >= target
            dy = y_vals(k + 1) - y_vals(k);
            if dy <= eps
                x_cross = x_vals(k);
            else
                frac = (target - y_vals(k)) / dy;
                x_cross = x_vals(k) + frac * (x_vals(k + 1) - x_vals(k));
            end
            return;
        end
    end
end
