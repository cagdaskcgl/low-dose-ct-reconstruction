function out = week10_noise_analysis(num_seeds)
%WEEK10_NOISE_ANALYSIS Module B, Semester I Week 10: filter behaviour as noise increases.
%
% Repeats the Week 9 dose sweep with many independent Poisson noise
% realisations so every metric is reported as mean, standard deviation and
% 95% confidence interval instead of a single value. For each image
% (Modified Shepp-Logan phantom and, if found, one LIDC-IDRI slice) it:
%
%   1. reconstructs each realisation with every filter (the same noisy
%      sinogram is shared by all filters, so comparisons are paired);
%   2. computes PSNR, SSIM (and CNR on the phantom);
%   3. measures image noise as the standard deviation of
%      (noisy reconstruction - noiseless reconstruction with the same filter)
%      inside a central disk, so blur from the filter does not count as noise;
%   4. compares the measured noise ratio of each filter to Ram-Lak with the
%      theoretical ratio sqrt(sum |H_f|^2 / sum |H_RL|^2);
%   5. fits the log-log slope of noise versus photon count (theory: -0.5);
%   6. finds, by interpolation in log10(I0), the lowest photon count at which
%      each filter still meets the SSIM and PSNR thresholds.
%
% Usage (from the ModuleB folder that contains run_moduleB.m):
%   week10_noise_analysis        % 20 realisations per dose (a few minutes)
%   week10_noise_analysis(3)     % quick check
%
% Outputs: results/tables/week10_*.csv and results/figures/week10_*.png
%
% Settings match Week 9: N = 256, 180 views, mu_scale = 0.02, cutoff 1.0
% (plus Ram-Lak with cutoff 0.6). Student project only; not a medical
% device and not for diagnosis.

    if nargin < 1 || isempty(num_seeds)
        num_seeds = 20;
    end
    validateattributes(num_seeds, {'numeric'}, {'scalar', 'integer', '>=', 2}, mfilename, 'num_seeds', 1);

    % ------------------------------------------------------------------
    % Configuration
    % ------------------------------------------------------------------
    cfg.N = 256;
    cfg.num_angles = 180;
    cfg.mu_scale = 0.02;
    cfg.doses = [1e6, 3e5, 1e5, 5e4, 2e4, 1e4, 5e3, 2e3, 1e3];   % descending
    cfg.seed_base = 10000;
    cfg.ssim_threshold = 0.80;
    cfg.psnr_threshold = struct('Phantom', 24, 'CT', 35);        % dB, per image (project choice; justify in report)
    cfg.noise_roi_radius = 0.25;                                 % fraction of N

    filters = {
        'Ram-Lak',         'ram-lak',     1.0;
        'Shepp-Logan',     'shepp-logan', 1.0;
        'Cosine',          'cosine',      1.0;
        'Hann',            'hann',        1.0;
        'Ram-Lak (c=0.6)', 'ram-lak',     0.6
    };
    num_filters = size(filters, 1);
    num_doses = numel(cfg.doses);

    repo_root = fileparts(mfilename('fullpath'));
    addpath(fullfile(repo_root, 'core'));
    tables_dir = fullfile(repo_root, 'results', 'tables');
    figures_dir = fullfile(repo_root, 'results', 'figures');
    if ~isfolder(tables_dir), mkdir(tables_dir); end
    if ~isfolder(figures_dir), mkdir(figures_dir); end

    % ------------------------------------------------------------------
    % Images
    % ------------------------------------------------------------------
    images = struct('name', {}, 'img', {}, 'source', {});
    P = generate_phantom(cfg.N, 'Modified Shepp-Logan');
    images(end + 1) = struct('name', 'Phantom', 'img', P, 'source', 'Modified Shepp-Logan');

    dcm_path = find_dicom(repo_root);
    if isempty(dcm_path)
        fprintf('[INFO] No DICOM slice found; Week 10 runs on the phantom only.\n');
    else
        ct_img = read_ct_slice(dcm_path, cfg.N);
        [~, f, e] = fileparts(dcm_path);
        images(end + 1) = struct('name', 'CT', 'img', ct_img, 'source', [f e]);
        fprintf('[OK] CT slice: %s\n', dcm_path);
    end

    % Central disk used for the noise measurement.
    [X, Y] = meshgrid(1:cfg.N, 1:cfg.N);
    c = (cfg.N + 1) / 2;
    noise_mask = (X - c).^2 + (Y - c).^2 <= (cfg.noise_roi_radius * cfg.N)^2;

    % Student-t critical value for the 95% confidence interval.
    if exist('tinv', 'file') == 2
        t_crit = tinv(0.975, num_seeds - 1);
    else
        t_crit = 1.96;
        fprintf('[INFO] tinv not available; using 1.96 for the 95%% CI (slightly narrow for few seeds).\n');
    end

    summary_rows = {};
    threshold_rows = {};
    theory_rows = {};
    out = struct();

    for im = 1:numel(images)
        name = images(im).name;
        img = images(im).img;
        fprintf('\n[INFO] Week 10 on %s: %d doses x %d realisations x %d filters\n', ...
            name, num_doses, num_seeds, num_filters);

        % Noiseless reconstructions (reference for the noise-only image).
        [sino_clean, ~, info_clean] = simulate_lowdose_sinogram(img, cfg.num_angles, Inf, cfg.mu_scale);
        theta = info_clean.theta;
        recon_clean = cell(1, num_filters);
        for f = 1:num_filters
            recon_clean{f} = reconstruct_fbp_custom(sino_clean, theta, filters{f, 2}, filters{f, 3}, cfg.N);
        end

        psnr_v = nan(num_doses, num_filters, num_seeds);
        ssim_v = nan(num_doses, num_filters, num_seeds);
        cnr_v  = nan(num_doses, num_filters, num_seeds);
        noise_v = nan(num_doses, num_filters, num_seeds);

        t_start = tic;
        for d = 1:num_doses
            I0 = cfg.doses(d);
            for s = 1:num_seeds
                seed = cfg.seed_base + 100 * d + s;
                [sino, ~, info] = simulate_lowdose_sinogram(img, cfg.num_angles, I0, cfg.mu_scale, seed);
                for f = 1:num_filters
                    recon = reconstruct_fbp_custom(sino, info.theta, filters{f, 2}, filters{f, 3}, cfg.N);
                    m = compute_image_metrics(recon, img);
                    psnr_v(d, f, s) = m.PSNR;
                    ssim_v(d, f, s) = m.SSIM;
                    if strcmp(name, 'Phantom')
                        cnr_v(d, f, s) = m.CNR;   % default CNR ROIs are defined for the phantom
                    end
                    noise_img = recon - recon_clean{f};
                    noise_v(d, f, s) = std(noise_img(noise_mask));
                end
            end
            fprintf('  I0 = %-8g done (%.0f s elapsed)\n', I0, toc(t_start));
        end

        % ---------------- Summary table (mean, std, 95% CI) ----------------
        for d = 1:num_doses
            for f = 1:num_filters
                [pm, ps, pc] = mean_std_ci(psnr_v(d, f, :), t_crit);
                [sm, ss, sc] = mean_std_ci(ssim_v(d, f, :), t_crit);
                [cm, cs, cc] = mean_std_ci(cnr_v(d, f, :), t_crit);
                [nm, ns, nc] = mean_std_ci(noise_v(d, f, :), t_crit);
                summary_rows(end + 1, :) = {name, cfg.doses(d), filters{f, 1}, filters{f, 3}, num_seeds, ...
                    pm, ps, pc, sm, ss, sc, cm, cs, cc, nm, ns, nc}; %#ok<AGROW>
            end
        end

        % ---------------- Threshold doses ----------------
        psnr_thr = cfg.psnr_threshold.(name);
        mean_psnr = mean(psnr_v, 3);
        mean_ssim = mean(ssim_v, 3);
        thr_ssim = nan(1, num_filters);
        thr_psnr = nan(1, num_filters);
        note_ssim = strings(1, num_filters);
        note_psnr = strings(1, num_filters);
        for f = 1:num_filters
            [thr_ssim(f), note_ssim(f)] = threshold_dose(cfg.doses, mean_ssim(:, f), cfg.ssim_threshold);
            [thr_psnr(f), note_psnr(f)] = threshold_dose(cfg.doses, mean_psnr(:, f), psnr_thr);
        end
        for f = 1:num_filters
            threshold_rows(end + 1, :) = {name, filters{f, 1}, ...
                cfg.ssim_threshold, thr_ssim(f), thr_ssim(1) / thr_ssim(f), char(note_ssim(f)), ...
                psnr_thr, thr_psnr(f), thr_psnr(1) / thr_psnr(f), char(note_psnr(f))}; %#ok<AGROW>
        end

        % ---------------- Noise: theory vs measurement ----------------
        num_det = size(sino_clean, 1);
        N_fft = max(64, 2^nextpow2(2 * num_det));   % same length as reconstruct_fbp_custom
        H_rl = design_custom_filter(N_fft, 'ram-lak', 1.0);
        mean_noise = mean(noise_v, 3);
        for f = 1:num_filters
            H_f = design_custom_filter(N_fft, filters{f, 2}, filters{f, 3});
            ratio_theory = sqrt(sum(H_f .^ 2) / sum(H_rl .^ 2));
            ratio_meas_all = mean_noise(:, f) ./ mean_noise(:, 1);
            p = polyfit(log10(cfg.doses(:)), log10(mean_noise(:, f)), 1);
            theory_rows(end + 1, :) = {name, filters{f, 1}, ratio_theory, ...
                mean(ratio_meas_all), min(ratio_meas_all), max(ratio_meas_all), p(1)}; %#ok<AGROW>
        end

        out.(name) = struct('psnr', psnr_v, 'ssim', ssim_v, 'cnr', cnr_v, 'noise', noise_v, ...
            'threshold_ssim', thr_ssim, 'threshold_psnr', thr_psnr, 'source', images(im).source);

        plot_week10(fullfile(figures_dir, sprintf('week10_%s_metrics_vs_dose.png', lower(name))), ...
            name, cfg, filters, psnr_v, ssim_v, noise_v, t_crit, psnr_thr);
    end

    % ------------------------------------------------------------------
    % Write tables
    % ------------------------------------------------------------------
    T_sum = cell2table(summary_rows, 'VariableNames', { ...
        'Image', 'PhotonCount', 'Filter', 'Cutoff', 'NumRealisations', ...
        'PSNR_mean', 'PSNR_std', 'PSNR_ci95', 'SSIM_mean', 'SSIM_std', 'SSIM_ci95', ...
        'CNR_mean', 'CNR_std', 'CNR_ci95', 'NoiseStd_mean', 'NoiseStd_std', 'NoiseStd_ci95'});
    T_thr = cell2table(threshold_rows, 'VariableNames', { ...
        'Image', 'Filter', 'SSIM_threshold', 'MinI0_SSIM', 'DoseReduction_vs_RamLak_SSIM', 'Note_SSIM', ...
        'PSNR_threshold_dB', 'MinI0_PSNR', 'DoseReduction_vs_RamLak_PSNR', 'Note_PSNR'});
    T_th = cell2table(theory_rows, 'VariableNames', { ...
        'Image', 'Filter', 'NoiseRatio_theory', 'NoiseRatio_measured_mean', ...
        'NoiseRatio_measured_min', 'NoiseRatio_measured_max', 'LogLogSlope_noise_vs_I0'});

    writetable(T_sum, fullfile(tables_dir, 'week10_metrics_summary.csv'));
    writetable(T_thr, fullfile(tables_dir, 'week10_threshold_doses.csv'));
    writetable(T_th,  fullfile(tables_dir, 'week10_noise_theory_vs_measured.csv'));

    out.summary = T_sum;
    out.thresholds = T_thr;
    out.noise_theory = T_th;
    out.config = cfg;

    fprintf('\n[OK] Week 10 tables written to %s\n', tables_dir);
    disp(T_thr);
    disp(T_th);
end

% ======================================================================
% Local functions
% ======================================================================

function [m, s, ci] = mean_std_ci(x, t_crit)
    x = x(:);
    x = x(isfinite(x));
    if isempty(x)
        m = NaN; s = NaN; ci = NaN;
        return;
    end
    m = mean(x);
    s = std(x, 0);
    ci = t_crit * s / sqrt(numel(x));
end

function [I_thr, note] = threshold_dose(doses, vals, thr)
% Lowest photon count (doses sorted high to low) at which vals >= thr,
% linearly interpolated in log10(I0). NaN with a note when out of range.
    doses = doses(:);
    vals = vals(:);
    if vals(1) < thr
        I_thr = NaN;
        note = sprintf('below threshold even at I0=%g', doses(1));
        return;
    end
    k = find(vals < thr, 1, 'first');
    if isempty(k)
        I_thr = doses(end);
        note = sprintf('meets threshold at all doses; <= %g', doses(end));
        return;
    end
    % Crossing between doses(k-1) (meets) and doses(k) (fails).
    x1 = log10(doses(k - 1)); y1 = vals(k - 1);
    x2 = log10(doses(k));     y2 = vals(k);
    t = (y1 - thr) / (y1 - y2);
    I_thr = 10 ^ (x1 + t * (x2 - x1));
    note = 'interpolated';
end

function dcm_path = find_dicom(repo_root)
% Same search order as run_moduleB: ModuleB/data, project data one or two
% levels up, then ModuleA/data. Picks the middle file by name.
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

function plot_week10(fig_path, name, cfg, filters, psnr_v, ssim_v, noise_v, t_crit, psnr_thr)
    num_filters = size(filters, 1);
    n = size(psnr_v, 3);
    colors = lines(num_filters);
    markers = {'o', 's', '^', 'd', 'v'};

    fig = figure('Color', 'w', 'Position', [100, 100, 1500, 460], 'Visible', 'off');
    if exist('theme', 'file') == 2 || exist('theme', 'builtin') == 5
        try
            theme(fig, 'light');   % MATLAB R2025a+ dark mode would otherwise give dark axes
        catch
        end
    end
    tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    data = {psnr_v, ssim_v, noise_v};
    ylabels = {'PSNR (dB)', 'SSIM', 'Noise std (inside central disk)'};
    titles = {'PSNR vs dose', 'SSIM vs dose', 'Image noise vs dose (log-log)'};
    thr = {psnr_thr, cfg.ssim_threshold, []};

    for p = 1:3
        ax = nexttile(tl);
        hold(ax, 'on');
        for f = 1:num_filters
            v = data{p}(:, f, :);
            v = reshape(v, numel(cfg.doses), n);
            mu = mean(v, 2);
            ci = t_crit * std(v, 0, 2) / sqrt(n);
            errorbar(ax, cfg.doses, mu, ci, ['-' markers{f}], 'Color', colors(f, :), ...
                'LineWidth', 1.3, 'MarkerSize', 5, 'DisplayName', filters{f, 1});
        end
        set(ax, 'XScale', 'log', 'XDir', 'reverse');
        if p == 3
            set(ax, 'YScale', 'log');
        end
        if ~isempty(thr{p})
            yline(ax, thr{p}, 'k--', 'Threshold', 'HandleVisibility', 'off');
        end
        grid(ax, 'on');
        set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [0.6 0.6 0.6]);
        xlabel(ax, 'Incident photon count I_0 (photons/ray)');
        ylabel(ax, ylabels{p});
        title(ax, titles{p}, 'Color', 'k');
        ax.XLabel.Color = 'k';
        ax.YLabel.Color = 'k';
        if p == 1
            lg = legend(ax, 'Location', 'southwest');
            set(lg, 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.5 0.5 0.5]);
        end
    end
    title(tl, sprintf(['EEE 495 - Module B Week 10: %s, mean \\pm 95%% CI over %d realisations ' ...
        '(Student project - not for diagnostic use)'], name, n), 'Color', 'k');
    exportgraphics(fig, fig_path, 'Resolution', 200);
    close(fig);
    fprintf('[OK] Saved figure: %s\n', fig_path);
end
