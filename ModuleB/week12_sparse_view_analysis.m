function out = week12_sparse_view_analysis(num_seeds)
%WEEK12_SPARSE_VIEW_ANALYSIS Module B, Semester I Weeks 11-12: view count and streak artefacts.
%
% Three experiments on the Modified Shepp-Logan phantom and, if found, one
% LIDC-IDRI slice (same settings as Weeks 9-10: N = 256, mu_scale = 0.02):
%
%   A. View-count vs quality. PSNR and SSIM for each filter at
%      360 ... 18 views, noiseless and at I0 = 1e5 and 1e4 photons/ray.
%
%   B. Streak artefacts. For noiseless data the streak image is
%      recon(V views) - recon(720 views), same filter, so only the effect of
%      angular undersampling remains. Reported: streak std inside the object
%      and in the surrounding air, and its radial profile. The radial
%      profile is compared with the rule of thumb from the sampling argument
%      in Kak & Slaney (Ch. 5): with V views over 180 degrees and detector
%      spacing 1 px, the image is free of view aliasing out to a radius of
%      about r_free = V / pi pixels. Treat this as an approximate prediction.
%
%   C. Fixed photon budget. Total photons per detector bin are held at
%      B = 180 x 1e4. With V views each view gets I0 = B / V. This asks
%      whether, for the same dose, fewer views with more photons each are
%      better or worse than many views with fewer photons.
%
% Usage (from the ModuleB folder that contains run_moduleB.m):
%   week12_sparse_view_analysis       % 5 realisations for noisy cases
%   week12_sparse_view_analysis(2)    % quick check
%
% Outputs: results/tables/week12_*.csv and results/figures/week12_*.png
% Student project only; not a medical device and not for diagnosis.

    if nargin < 1 || isempty(num_seeds)
        num_seeds = 5;
    end
    validateattributes(num_seeds, {'numeric'}, {'scalar', 'integer', '>=', 1}, mfilename, 'num_seeds', 1);

    % ------------------------------------------------------------------
    % Configuration
    % ------------------------------------------------------------------
    cfg.N = 256;
    cfg.mu_scale = 0.02;
    cfg.views = [360, 180, 120, 90, 60, 45, 30, 18];   % descending
    cfg.dense_views = 720;                              % reference for streak images
    cfg.noisy_doses = [1e5, 1e4];
    cfg.budget = 180 * 1e4;                             % fixed total photons per detector bin
    cfg.seed_base = 20000;
    cfg.grid_views = [180, 60, 30, 18];                 % shown in the streak figure
    cfg.annulus_width = 4;                              % px, for the radial profile

    filters = {
        'Ram-Lak',         'ram-lak',     1.0;
        'Shepp-Logan',     'shepp-logan', 1.0;
        'Cosine',          'cosine',      1.0;
        'Hann',            'hann',        1.0;
        'Ram-Lak (c=0.6)', 'ram-lak',     0.6
    };
    num_filters = size(filters, 1);
    num_views = numel(cfg.views);

    repo_root = fileparts(mfilename('fullpath'));
    addpath(fullfile(repo_root, 'core'));
    tables_dir = fullfile(repo_root, 'results', 'tables');
    figures_dir = fullfile(repo_root, 'results', 'figures');
    if ~isfolder(tables_dir), mkdir(tables_dir); end
    if ~isfolder(figures_dir), mkdir(figures_dir); end

    % ------------------------------------------------------------------
    % Images and masks
    % ------------------------------------------------------------------
    images = struct('name', {}, 'img', {});
    images(end + 1) = struct('name', 'Phantom', 'img', generate_phantom(cfg.N, 'Modified Shepp-Logan'));
    dcm_path = find_dicom(repo_root);
    if isempty(dcm_path)
        fprintf('[INFO] No DICOM slice found; Weeks 11-12 run on the phantom only.\n');
    else
        images(end + 1) = struct('name', 'CT', 'img', read_ct_slice(dcm_path, cfg.N));
        fprintf('[OK] CT slice: %s\n', dcm_path);
    end

    [X, Y] = meshgrid(1:cfg.N, 1:cfg.N);
    c = (cfg.N + 1) / 2;
    R = sqrt((X - c).^2 + (Y - c).^2);
    fov = R <= 0.48 * cfg.N;
    se = strel('disk', 3);

    rows_views = {};
    rows_streak = {};
    rows_budget = {};
    out = struct();

    for im = 1:numel(images)
        name = images(im).name;
        img = images(im).img;
        object_mask = imerode(img > 0.05, se) & fov;
        air_mask = imerode(img < 0.02, se) & fov;
        fprintf('\n[INFO] Weeks 11-12 on %s\n', name);

        % Dense noiseless reference reconstructions (one per filter).
        [sino_dense, ~, info_dense] = simulate_lowdose_sinogram(img, cfg.dense_views, Inf, cfg.mu_scale);
        recon_dense = cell(1, num_filters);
        for f = 1:num_filters
            recon_dense{f} = reconstruct_fbp_custom(sino_dense, info_dense.theta, filters{f, 2}, filters{f, 3}, cfg.N);
        end

        r_edges = 0:cfg.annulus_width:floor(0.48 * cfg.N);
        r_centres = r_edges(1:end - 1) + cfg.annulus_width / 2;
        radial = nan(num_views, num_filters, numel(r_centres));
        streak_obj = nan(num_views, num_filters);
        streak_air = nan(num_views, num_filters);
        grid_recon = cell(numel(cfg.grid_views), num_filters);
        grid_streak = cell(numel(cfg.grid_views), num_filters);

        psnr_clean = nan(num_views, num_filters);
        ssim_clean = nan(num_views, num_filters);

        % ---------------- A (noiseless) and B ----------------
        for v = 1:num_views
            V = cfg.views(v);
            [sino, ~, info] = simulate_lowdose_sinogram(img, V, Inf, cfg.mu_scale);
            for f = 1:num_filters
                recon = reconstruct_fbp_custom(sino, info.theta, filters{f, 2}, filters{f, 3}, cfg.N);
                m = compute_image_metrics(recon, img);
                psnr_clean(v, f) = m.PSNR;
                ssim_clean(v, f) = m.SSIM;

                streak = recon - recon_dense{f};
                streak_obj(v, f) = std(streak(object_mask));
                streak_air(v, f) = std(streak(air_mask));
                for k = 1:numel(r_centres)
                    ring = R >= r_edges(k) & R < r_edges(k + 1);
                    radial(v, f, k) = std(streak(ring));
                end

                g = find(cfg.grid_views == V, 1);
                if ~isempty(g)
                    grid_recon{g, f} = recon;
                    grid_streak{g, f} = streak;
                end

                rows_views(end + 1, :) = {name, V, Inf, filters{f, 1}, 1, m.PSNR, 0, m.SSIM, 0}; %#ok<AGROW>
                rows_streak(end + 1, :) = {name, V, filters{f, 1}, streak_obj(v, f), streak_air(v, f), ...
                    V / pi, streak_obj(v, f) / streak_obj(v, 1)}; %#ok<AGROW>
            end
        end
        fprintf('  noiseless view sweep done\n');

        % ---------------- A (noisy) ----------------
        psnr_noisy = nan(numel(cfg.noisy_doses), num_views, num_filters);
        ssim_noisy = nan(numel(cfg.noisy_doses), num_views, num_filters);
        for d = 1:numel(cfg.noisy_doses)
            I0 = cfg.noisy_doses(d);
            for v = 1:num_views
                V = cfg.views(v);
                p_s = nan(num_filters, num_seeds);
                s_s = nan(num_filters, num_seeds);
                for s = 1:num_seeds
                    seed = cfg.seed_base + 1000 * d + 100 * v + s;
                    [sino, ~, info] = simulate_lowdose_sinogram(img, V, I0, cfg.mu_scale, seed);
                    for f = 1:num_filters
                        recon = reconstruct_fbp_custom(sino, info.theta, filters{f, 2}, filters{f, 3}, cfg.N);
                        m = compute_image_metrics(recon, img);
                        p_s(f, s) = m.PSNR;
                        s_s(f, s) = m.SSIM;
                    end
                end
                for f = 1:num_filters
                    psnr_noisy(d, v, f) = mean(p_s(f, :));
                    ssim_noisy(d, v, f) = mean(s_s(f, :));
                    rows_views(end + 1, :) = {name, V, I0, filters{f, 1}, num_seeds, ...
                        mean(p_s(f, :)), std(p_s(f, :), 0), mean(s_s(f, :)), std(s_s(f, :), 0)}; %#ok<AGROW>
                end
            end
            fprintf('  noisy view sweep at I0 = %g done\n', I0);
        end

        % ---------------- C (fixed budget) ----------------
        psnr_budget = nan(num_views, num_filters);
        ssim_budget = nan(num_views, num_filters);
        for v = 1:num_views
            V = cfg.views(v);
            I0 = cfg.budget / V;
            p_s = nan(num_filters, num_seeds);
            s_s = nan(num_filters, num_seeds);
            for s = 1:num_seeds
                seed = cfg.seed_base + 5000 + 100 * v + s;
                [sino, ~, info] = simulate_lowdose_sinogram(img, V, I0, cfg.mu_scale, seed);
                for f = 1:num_filters
                    recon = reconstruct_fbp_custom(sino, info.theta, filters{f, 2}, filters{f, 3}, cfg.N);
                    m = compute_image_metrics(recon, img);
                    p_s(f, s) = m.PSNR;
                    s_s(f, s) = m.SSIM;
                end
            end
            for f = 1:num_filters
                psnr_budget(v, f) = mean(p_s(f, :));
                ssim_budget(v, f) = mean(s_s(f, :));
                rows_budget(end + 1, :) = {name, cfg.budget, V, I0, filters{f, 1}, num_seeds, ...
                    mean(p_s(f, :)), std(p_s(f, :), 0), mean(s_s(f, :)), std(s_s(f, :), 0)}; %#ok<AGROW>
            end
        end
        fprintf('  fixed-budget sweep done\n');

        out.(name) = struct('psnr_clean', psnr_clean, 'ssim_clean', ssim_clean, ...
            'psnr_noisy', psnr_noisy, 'ssim_noisy', ssim_noisy, ...
            'streak_object', streak_obj, 'streak_air', streak_air, ...
            'radial', radial, 'radius', r_centres, ...
            'psnr_budget', psnr_budget, 'ssim_budget', ssim_budget);

        lname = lower(name);
        plot_view_quality(fullfile(figures_dir, sprintf('week12_%s_views_vs_quality.png', lname)), ...
            name, cfg, filters, psnr_clean, ssim_clean, psnr_noisy, ssim_noisy);
        plot_streaks(fullfile(figures_dir, sprintf('week12_%s_streak_images.png', lname)), ...
            name, cfg, filters, grid_recon, grid_streak);
        plot_radial(fullfile(figures_dir, sprintf('week12_%s_streak_radial.png', lname)), ...
            name, cfg, filters, radial, r_centres, streak_obj);
        plot_budget(fullfile(figures_dir, sprintf('week12_%s_fixed_budget.png', lname)), ...
            name, cfg, filters, psnr_budget, ssim_budget);
    end

    % ------------------------------------------------------------------
    % Tables
    % ------------------------------------------------------------------
    T_views = cell2table(rows_views, 'VariableNames', { ...
        'Image', 'NumViews', 'PhotonCount', 'Filter', 'NumRealisations', ...
        'PSNR_mean', 'PSNR_std', 'SSIM_mean', 'SSIM_std'});
    T_streak = cell2table(rows_streak, 'VariableNames', { ...
        'Image', 'NumViews', 'Filter', 'StreakStd_object', 'StreakStd_air', ...
        'RFree_theory_px', 'StreakRatio_vs_RamLak'});
    T_budget = cell2table(rows_budget, 'VariableNames', { ...
        'Image', 'TotalPhotonsPerBin', 'NumViews', 'PhotonCountPerView', 'Filter', 'NumRealisations', ...
        'PSNR_mean', 'PSNR_std', 'SSIM_mean', 'SSIM_std'});

    writetable(T_views,  fullfile(tables_dir, 'week12_views_vs_quality.csv'));
    writetable(T_streak, fullfile(tables_dir, 'week12_streak_index.csv'));
    writetable(T_budget, fullfile(tables_dir, 'week12_fixed_budget.csv'));

    out.views_table = T_views;
    out.streak_table = T_streak;
    out.budget_table = T_budget;
    out.config = cfg;
    fprintf('\n[OK] Weeks 11-12 tables written to %s\n', tables_dir);
end

% ======================================================================
% Local functions
% ======================================================================

function dcm_path = find_dicom(repo_root)
% Same search order as run_moduleB and week10_noise_analysis.
    search_dirs = {fullfile(repo_root, 'data'), ...
                   fullfile(repo_root, '..', 'data'), ...
                   fullfile(repo_root, '..', '..', 'data'), ...
                   fullfile(repo_root, '..', 'ModuleA', 'data')};
    dcm_path = '';
    for k = 1:numel(search_dirs)
        if isfolder(search_dirs{k})
            files = dir(fullfile(search_dirs{k}, '**', '*.dcm'));
            if ~isempty(files)
                [~, idx] = sort({files.name});
                files = files(idx);
                mid = round(numel(files) / 2);
                dcm_path = fullfile(files(mid).folder, files(mid).name);
                return;
            end
        end
    end
end

function fig = light_figure(pos)
    fig = figure('Color', 'w', 'Position', pos, 'Visible', 'off');
    if exist('theme', 'file') == 2 || exist('theme', 'builtin') == 5
        try
            theme(fig, 'light');
        catch
        end
    end
end

function style_axes(ax)
    set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [0.6 0.6 0.6]);
    grid(ax, 'on');
    ax.Title.Color = 'k';
    ax.XLabel.Color = 'k';
    ax.YLabel.Color = 'k';
end

function style_legend(lg)
    set(lg, 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.5 0.5 0.5]);
end

function save_figure(fig, tl, fig_path, title_str)
    title(tl, title_str, 'Color', 'k');
    exportgraphics(fig, fig_path, 'Resolution', 200);
    close(fig);
    fprintf('[OK] Saved figure: %s\n', fig_path);
end

function plot_view_quality(fig_path, name, cfg, filters, psnr_clean, ssim_clean, psnr_noisy, ssim_noisy)
    num_filters = size(filters, 1);
    colors = lines(num_filters);
    markers = {'o', 's', '^', 'd', 'v'};
    cases = [{'Noiseless'}, arrayfun(@(d) sprintf('I_0 = %g', d), cfg.noisy_doses, 'UniformOutput', false)];

    fig = light_figure([100, 100, 1500, 820]);
    tl = tiledlayout(fig, 2, numel(cases), 'TileSpacing', 'compact', 'Padding', 'compact');
    for metric = 1:2
        for cc = 1:numel(cases)
            ax = nexttile(tl);
            hold(ax, 'on');
            for f = 1:num_filters
                if cc == 1
                    if metric == 1, y = psnr_clean(:, f); else, y = ssim_clean(:, f); end
                else
                    if metric == 1, y = squeeze(psnr_noisy(cc - 1, :, f)); else, y = squeeze(ssim_noisy(cc - 1, :, f)); end
                end
                plot(ax, cfg.views, y, ['-' markers{f}], 'Color', colors(f, :), ...
                    'LineWidth', 1.3, 'MarkerSize', 5, 'DisplayName', filters{f, 1});
            end
            set(ax, 'XScale', 'log', 'XDir', 'reverse');
            xticks(ax, fliplr(cfg.views));
            style_axes(ax);
            xlabel(ax, 'Number of views');
            if metric == 1, ylabel(ax, 'PSNR (dB)'); else, ylabel(ax, 'SSIM'); end
            title(ax, cases{cc});
            if metric == 1 && cc == 1
                style_legend(legend(ax, 'Location', 'southwest'));
            end
        end
    end
    save_figure(fig, tl, fig_path, sprintf( ...
        'EEE 495 - Module B Weeks 11-12: %s, quality vs number of views (Student project - not for diagnostic use)', name));
end

function plot_streaks(fig_path, name, cfg, filters, grid_recon, grid_streak)
    rl = 1;   % Ram-Lak
    hn = find(strcmp(filters(:, 1), 'Hann'), 1);
    nv = numel(cfg.grid_views);
    lim = max(abs(grid_streak{end, rl}(:)));
    lim = max(lim * 0.5, eps);

    fig = light_figure([100, 100, 300 * nv, 900]);
    tl = tiledlayout(fig, 3, nv, 'TileSpacing', 'compact', 'Padding', 'compact');
    for row = 1:3
        for g = 1:nv
            ax = nexttile(tl);
            switch row
                case 1
                    imagesc(ax, grid_recon{g, rl}, [0 1]);
                    colormap(ax, gray);
                    t = sprintf('Ram-Lak, %d views', cfg.grid_views(g));
                case 2
                    imagesc(ax, grid_streak{g, rl}, [-lim lim]);
                    colormap(ax, gray);
                    t = sprintf('Streaks, Ram-Lak, %d views', cfg.grid_views(g));
                case 3
                    imagesc(ax, grid_streak{g, hn}, [-lim lim]);
                    colormap(ax, gray);
                    t = sprintf('Streaks, Hann, %d views', cfg.grid_views(g));
            end
            axis(ax, 'image', 'off');
            title(ax, t, 'Color', 'k');
        end
    end
    save_figure(fig, tl, fig_path, sprintf(['Module B Week 12: %s, streaks = recon(V) - recon(%d views), noiseless\n' ...
        'Rows 2-3 share one grey scale. Student project - not for diagnostic use'], name, cfg.dense_views));
end

function plot_radial(fig_path, name, cfg, filters, radial, r_centres, streak_obj)
    num_filters = size(filters, 1);
    if exist('turbo', 'file') == 2
        colors = turbo(numel(cfg.views) + 1);   % distinct colour per view count
    else
        colors = jet(numel(cfg.views) + 1);
    end
    colors = colors(1:end - 1, :);
    fig = light_figure([100, 100, 1400, 500]);
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax = nexttile(tl);
    hold(ax, 'on');
    for v = 1:numel(cfg.views)
        V = cfg.views(v);
        plot(ax, r_centres, squeeze(radial(v, 1, :)), '-', 'Color', colors(v, :), ...
            'LineWidth', 1.3, 'DisplayName', sprintf('%d views', V));
        if V / pi <= max(r_centres)
            xline(ax, V / pi, ':', 'Color', colors(v, :), 'HandleVisibility', 'off');
        end
    end
    set(ax, 'YScale', 'log');
    style_axes(ax);
    xlabel(ax, 'Radius from centre (px)');
    ylabel(ax, 'Streak std in annulus');
    title(ax, 'Ram-Lak: streak strength vs radius (dotted: r_{free} = V/\pi)');
    style_legend(legend(ax, 'Location', 'southeast'));

    ax = nexttile(tl);
    hold(ax, 'on');
    fcol = lines(num_filters);
    markers = {'o', 's', '^', 'd', 'v'};
    for f = 1:num_filters
        plot(ax, cfg.views, streak_obj(:, f), ['-' markers{f}], 'Color', fcol(f, :), ...
            'LineWidth', 1.3, 'MarkerSize', 5, 'DisplayName', filters{f, 1});
    end
    set(ax, 'XScale', 'log', 'YScale', 'log', 'XDir', 'reverse');
    xticks(ax, fliplr(cfg.views));
    style_axes(ax);
    xlabel(ax, 'Number of views');
    ylabel(ax, 'Streak std inside object');
    title(ax, 'Streak strength by filter');
    style_legend(legend(ax, 'Location', 'northwest'));

    save_figure(fig, tl, fig_path, sprintf( ...
        'EEE 495 - Module B Week 12: %s, sparse-view streak analysis (Student project - not for diagnostic use)', name));
end

function plot_budget(fig_path, name, cfg, filters, psnr_budget, ssim_budget)
    num_filters = size(filters, 1);
    colors = lines(num_filters);
    markers = {'o', 's', '^', 'd', 'v'};
    labels = arrayfun(@(V) sprintf('%d\n(I_0=%g)', V, cfg.budget / V), fliplr(cfg.views), 'UniformOutput', false);

    fig = light_figure([100, 100, 1400, 500]);
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    data = {psnr_budget, ssim_budget};
    ylabels = {'PSNR (dB)', 'SSIM'};
    for p = 1:2
        ax = nexttile(tl);
        hold(ax, 'on');
        for f = 1:num_filters
            plot(ax, cfg.views, data{p}(:, f), ['-' markers{f}], 'Color', colors(f, :), ...
                'LineWidth', 1.3, 'MarkerSize', 5, 'DisplayName', filters{f, 1});
        end
        set(ax, 'XScale', 'log', 'XDir', 'reverse');
        xticks(ax, fliplr(cfg.views));
        xticklabels(ax, labels);
        style_axes(ax);
        xlabel(ax, 'Number of views (photons per view)');
        ylabel(ax, ylabels{p});
        title(ax, sprintf('Fixed total budget: %g photons per detector bin', cfg.budget));
        if p == 1
            style_legend(legend(ax, 'Location', 'southwest'));
        end
    end
    save_figure(fig, tl, fig_path, sprintf( ...
        'EEE 495 - Module B Week 12: %s, same dose split over different view counts (Student project - not for diagnostic use)', name));
end
