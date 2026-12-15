function results = run_moduleB(stage)
%RUN_MODULEB Module B runner (core functions live in core/). EEE 495/496 senior design project.
%
% Project: "Low-Dose Computed Tomography: Tomographic Reconstruction and the
% Dose-Quality Trade-off" (EEE 495 Semester I / EEE 496 Semester II).
%
% Aim: implement a complete CT reconstruction chain, model the effect of
% reduced dose (photon count) and reduced projection count on the measured
% data, and determine quantitatively how far dose can be reduced before image
% quality becomes unacceptable for each reconstruction method.
%
% Current implemented state (as consolidated here): Week 9 of the plan,
% i.e. Semester I Modules A and B.
%   Module A: Shepp-Logan phantom, DICOM CT slice reader, validated
%             parallel-beam forward projection (radon), Beer-Lambert
%             Poisson photon-statistics low-dose model.
%   Module B: library FBP, a from-scratch Ram-Lak / Shepp-Logan / Cosine /
%             Hann filter bank, custom FFT filtering + iradon backprojection,
%             PSNR / SSIM / CNR metrics, edge width / LSF / MTF / overshoot
%             analysis.
%   Experiments: Week 6 baseline, Week 7 custom filter validation,
%                Week 8 noiseless filter comparison, Week 9 multi-dose
%                filter comparison on phantom and a real CT slice.
%
% Not implemented yet in the plan (later weeks): Module C iterative algebraic
% and TV-regularised reconstruction, fan-beam and short-scan geometry, a
% test set of at least thirty slices, computational-cost profiling and the
% final report/defence.
%
% Disclaimer: This work is a student project and is not a medical device;
% it makes no diagnostic claim and may not be used for clinical diagnosis.
%
% Usage:
%   run_moduleB                  Run all implemented stages
%   run_moduleB('week6')         Week 6 baseline only
%   run_moduleB('week7')         Custom ramp filter validation
%   run_moduleB('week8')         Noiseless filter comparison
%   run_moduleB('week9')         Multi-dose comparison (current end point)
%   run_moduleB('filters')       Filter images (incl. unfiltered BP) on the phantom
%   run_moduleB('smoke')         Fast self-check, writes no files
%   results = run_moduleB('all') Return all generated tables and figures
%
% Requirements: Image Processing Toolbox (phantom, radon, iradon, dicominfo,
% dicomread, imresize, ssim). Statistics and Machine Learning Toolbox is
% optional: poissrnd is used when available, otherwise a local sampler is used.
% Tables and figures are written to results/ next to this file.

    if nargin < 1 || isempty(stage)
        stage = 'all';
    end
    if ~(ischar(stage) && isrow(stage)) && ~(isstring(stage) && isscalar(stage))
        error('run_moduleB:InvalidStage', ...
            'stage must be a character vector or string scalar.');
    end
    stage = lower(char(stage));

    repo_root = fileparts(mfilename('fullpath'));
    addpath(fullfile(repo_root, 'core'));
    [tables_dir, figures_dir] = ensure_results_dirs(repo_root);

    results = struct();
    switch stage
        case 'all'
            results.week6 = stage_week6(repo_root, tables_dir, figures_dir);
            results.week7 = stage_week7(repo_root, tables_dir, figures_dir);
            results.week8 = stage_week8(repo_root, tables_dir, figures_dir);
            results.week9 = stage_week9(repo_root, tables_dir, figures_dir);
            results.filters = stage_filter_figures(repo_root, tables_dir, figures_dir);
        case 'week6'
            results.week6 = stage_week6(repo_root, tables_dir, figures_dir);
        case 'week7'
            results.week7 = stage_week7(repo_root, tables_dir, figures_dir);
        case 'week8'
            results.week8 = stage_week8(repo_root, tables_dir, figures_dir);
        case 'week9'
            results.week9 = stage_week9(repo_root, tables_dir, figures_dir);
        case 'filters'
            results.filters = stage_filter_figures(repo_root, tables_dir, figures_dir);
        case 'smoke'
            stage_smoke(repo_root);
        otherwise
            error('run_moduleB:UnknownStage', ...
                'Unknown stage ''%s''. Use all, week6, week7, week8, week9, filters or smoke.', stage);
    end
end

function tbl = stage_week6(repo_root, tables_dir, figures_dir) %#ok<INUSD>
%STAGE_WEEK6 Reproduces the 24-case Week 6 FBP baseline experiment.

    N = 256;
    angles = [18, 45, 90, 180];
    modes = {
        'none',        1.0, 'Unfiltered BP';
        'Ram-Lak',     1.0, 'Ram-Lak (cutoff 1.0)';
        'Shepp-Logan', 1.0, 'Shepp-Logan (cutoff 1.0)';
        'Cosine',      1.0, 'Cosine (cutoff 1.0)';
        'Hann',        1.0, 'Hann (cutoff 1.0)';
        'Ram-Lak',     0.6, 'Ram-Lak (cutoff 0.6)'
    };

    [P, ~] = generate_phantom(N, 'Modified Shepp-Logan');

    num_angles_count = numel(angles);
    num_modes = size(modes, 1);
    total_cases = num_angles_count * num_modes;

    col_angles = zeros(total_cases, 1);
    col_filter = strings(total_cases, 1);
    col_cutoff = zeros(total_cases, 1);
    col_label = strings(total_cases, 1);
    col_mse = zeros(total_cases, 1);
    col_psnr = zeros(total_cases, 1);
    col_ssim = zeros(total_cases, 1);
    col_cnr = zeros(total_cases, 1);
    col_sig_mean = zeros(total_cases, 1);
    col_bg_mean = zeros(total_cases, 1);
    col_sig_var = zeros(total_cases, 1);
    col_bg_var = zeros(total_cases, 1);

    recons_180 = cell(num_modes, 1);
    row_idx = 0;

    for a_idx = 1:num_angles_count
        M = angles(a_idx);
        [sinogram, theta] = forward_project(P, M);

        for m_idx = 1:num_modes
            row_idx = row_idx + 1;
            filter_name = modes{m_idx, 1};
            cutoff = modes{m_idx, 2};
            label = modes{m_idx, 3};

            recon = reconstruct_fbp_library(sinogram, theta, filter_name, cutoff, N);
            metrics = compute_image_metrics(recon, P);

            col_angles(row_idx) = M;
            col_filter(row_idx) = string(filter_name);
            col_cutoff(row_idx) = cutoff;
            col_label(row_idx) = string(label);
            col_mse(row_idx) = metrics.MSE;
            col_psnr(row_idx) = metrics.PSNR;
            col_ssim(row_idx) = metrics.SSIM;
            col_cnr(row_idx) = metrics.CNR;
            col_sig_mean(row_idx) = metrics.SignalMean;
            col_bg_mean(row_idx) = metrics.BgMean;
            col_sig_var(row_idx) = metrics.SignalVar;
            col_bg_var(row_idx) = metrics.BgVar;

            if M == 180
                recons_180{m_idx} = recon;
            end
        end
    end

    tbl = table( ...
        col_angles, col_filter, col_cutoff, col_label, ...
        col_mse, col_psnr, col_ssim, col_cnr, ...
        col_sig_mean, col_bg_mean, col_sig_var, col_bg_var, ...
        'VariableNames', { ...
            'NumAngles', 'Filter', 'Cutoff', 'ModeLabel', ...
            'MSE', 'PSNR', 'SSIM', 'CNR', ...
            'SignalMean', 'BgMean', 'SignalVar', 'BgVar'});

    ref_mask = tbl.NumAngles == 180 & ...
               tbl.Filter == "Ram-Lak" & ...
               abs(tbl.Cutoff - 1.0) < 1e-12;
    assert(nnz(ref_mask) == 1, 'Expected exactly one 180-view Ram-Lak cutoff 1.0 row.');
    ref_row = tbl(ref_mask, :);
    assert(abs(ref_row.MSE - 0.001829) < 1e-4, ...
        'MSE mismatch at 180 views Ram-Lak 1.0: got %.6f, expected ~0.001829', ref_row.MSE);
    assert(abs(ref_row.PSNR - 27.38) < 0.05, ...
        'PSNR mismatch at 180 views Ram-Lak 1.0: got %.4f, expected ~27.38', ref_row.PSNR);
    assert(abs(ref_row.SSIM - 0.8663) < 0.002, ...
        'SSIM mismatch at 180 views Ram-Lak 1.0: got %.4f, expected ~0.8663', ref_row.SSIM);
    assert(abs(ref_row.CNR - 8.72) < 0.05, ...
        'CNR mismatch at 180 views Ram-Lak 1.0: got %.4f, expected ~8.72', ref_row.CNR);
    fprintf('[OK] Week 6 baseline verification passed (24 cases). 180-view Ram-Lak (1.0): MSE=%.6f, PSNR=%.2f dB, SSIM=%.4f, CNR=%.2f\n', ...
        ref_row.MSE, ref_row.PSNR, ref_row.SSIM, ref_row.CNR);

    csv_path = fullfile(tables_dir, 'week6_baseline_metrics.csv');
    writetable(tbl, csv_path);
    fprintf('[OK] Saved metrics table: %s\n', csv_path);

    fig_path = fullfile(figures_dir, 'week6_moduleB_baseline.png');
    fig = figure('Color', 'w', 'Position', [60, 60, 1400, 760], 'Visible', 'off');
    t = tiledlayout(fig, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

    for m_idx = 1:num_modes
        ax = nexttile(t);
        if strcmpi(modes{m_idx, 1}, 'none')
            imagesc(ax, recons_180{m_idx});
            title_str = sprintf('180 Views: %s\n(auto scale)', modes{m_idx, 3});
        else
            imagesc(ax, recons_180{m_idx}, [0, 1]);
            title_str = sprintf('180 Views: %s', modes{m_idx, 3});
        end
        colormap(ax, gray);
        axis(ax, 'image', 'off');
        title(ax, title_str, 'Color', 'k', 'FontSize', 10);
    end

    ax_psnr = nexttile(t);
    hold(ax_psnr, 'on');
    for m_idx = 2:num_modes
        mask = tbl.ModeLabel == string(modes{m_idx, 3});
        plot(ax_psnr, tbl.NumAngles(mask), tbl.PSNR(mask), ...
            '-o', 'LineWidth', 1.4, 'DisplayName', modes{m_idx, 3});
    end
    grid(ax_psnr, 'on');
    ax_psnr.XColor = 'k';
    ax_psnr.YColor = 'k';
    xticks(ax_psnr, angles);
    xlabel(ax_psnr, 'Projection Count', 'Color', 'k');
    ylabel(ax_psnr, 'PSNR (dB)', 'Color', 'k');
    title(ax_psnr, 'PSNR vs. Projection Count', 'Color', 'k', 'FontSize', 10);
    legend(ax_psnr, 'Location', 'southeast', 'FontSize', 7);

    ax_ssim = nexttile(t);
    hold(ax_ssim, 'on');
    for m_idx = 2:num_modes
        mask = tbl.ModeLabel == string(modes{m_idx, 3});
        plot(ax_ssim, tbl.NumAngles(mask), tbl.SSIM(mask), ...
            '-o', 'LineWidth', 1.4, 'DisplayName', modes{m_idx, 3});
    end
    grid(ax_ssim, 'on');
    ax_ssim.XColor = 'k';
    ax_ssim.YColor = 'k';
    xticks(ax_ssim, angles);
    ylim(ax_ssim, [0, 1]);
    xlabel(ax_ssim, 'Projection Count', 'Color', 'k');
    ylabel(ax_ssim, 'SSIM', 'Color', 'k');
    title(ax_ssim, 'SSIM vs. Projection Count', 'Color', 'k', 'FontSize', 10);
    legend(ax_ssim, 'Location', 'southeast', 'FontSize', 7);

    sgtitle(t, 'EEE 495 - Module B: Week 6 FBP Baseline (Student Project - Not for Diagnostic Use)', ...
        'Color', 'k', 'FontSize', 12, 'FontWeight', 'bold');
    exportgraphics(fig, fig_path, 'Resolution', 300, 'BackgroundColor', 'white');
    close(fig);
    fprintf('[OK] Saved figure: %s\n', fig_path);
end

function tbl = stage_week7(repo_root, tables_dir, figures_dir) %#ok<INUSD>
%STAGE_WEEK7 Unit tests and numerical validation of the custom filter bank.

    fprintf('=== Week 7 Custom Ramp Filter Unit Tests & Validation ===\n');

    N_fft_test = 1024;
    filter_list = {'ram-lak', 'shepp-logan', 'cosine', 'hann'};
    matlab_filter_names = {'Ram-Lak', 'Shepp-Logan', 'Cosine', 'Hann'};
    cutoff_list = [1.0, 0.6];

    for f_idx = 1:numel(filter_list)
        fname = filter_list{f_idx};
        for c_idx = 1:numel(cutoff_list)
            c_val = cutoff_list(c_idx);
            [H, freq] = design_custom_filter(N_fft_test, fname, c_val);

            assert(isequal(size(H), [N_fft_test, 1]), ...
                'H must be a %dx1 column vector (%s, cutoff=%.2f).', N_fft_test, fname, c_val);
            assert(isequal(size(freq), [N_fft_test, 1]), ...
                'freq must be a %dx1 column vector (%s, cutoff=%.2f).', N_fft_test, fname, c_val);
            assert(isreal(H) && all(isfinite(H)), ...
                'H must be real and finite (%s, cutoff=%.2f).', fname, c_val);
            assert(all(H >= 0), ...
                'H must be non-negative (%s, cutoff=%.2f).', fname, c_val);

            sym_err = max(abs(H(2:N_fft_test/2) - H(N_fft_test:-1:N_fft_test/2 + 2)));
            assert(sym_err < 1e-13, ...
                'H symmetry check failed for %s (cutoff=%.2f): max err = %.3e', fname, c_val, sym_err);

            assert(H(1) < 1e-3, ...
                'H(DC) expected near 0 for N_fft=%d, got %.3e.', N_fft_test, H(1));
            if c_val < 1.0
                assert(all(H(freq > c_val + 1e-12) == 0), ...
                    'Frequencies above cutoff %.2f were not zeroed for %s.', c_val, fname);
            end
        end
    end

    [H_ram, freq_ram] = design_custom_filter(N_fft_test, 'ram-lak', 1.0);
    assert(abs(H_ram(N_fft_test/2 + 1) - 1.0) < 1e-3, ...
        'Ram-Lak Nyquist value expected near 1.0, got %.6f.', H_ram(N_fft_test/2 + 1));
    ram_ramp_err = max(abs(H_ram - freq_ram));
    assert(ram_ramp_err < 1e-3, ...
        'Ram-Lak frequency response deviated from |w| by %.3e.', ram_ramp_err);

    assert_throws(@() design_custom_filter(63, 'ram-lak', 1.0), 'Odd num_fft should error');
    assert_throws(@() design_custom_filter(0, 'ram-lak', 1.0), 'Zero num_fft should error');
    assert_throws(@() design_custom_filter(64, 'ram-lak', 0.0), 'Cutoff=0 should error');
    assert_throws(@() design_custom_filter(64, 'ram-lak', 1.2), 'Cutoff>1 should error');
    assert_throws(@() design_custom_filter(64, 'invalid-filter', 1.0), 'Invalid filter name should error');

    fprintf('[OK] design_custom_filter unit tests passed (%d filter/cutoff configs + input checks).\n', ...
        numel(filter_list) * numel(cutoff_list));

    N = 256;
    [P, ~] = generate_phantom(N, 'Modified Shepp-Logan');
    angle_list = [45, 90, 180];

    num_rows = numel(angle_list) * numel(filter_list) * numel(cutoff_list);
    col_angles = zeros(num_rows, 1);
    col_filter = strings(num_rows, 1);
    col_cutoff = zeros(num_rows, 1);
    col_max_diff = zeros(num_rows, 1);
    col_rmse_iradon = zeros(num_rows, 1);
    col_rel_l2 = zeros(num_rows, 1);
    col_rmse_phantom = zeros(num_rows, 1);
    col_psnr = zeros(num_rows, 1);
    col_ssim = zeros(num_rows, 1);

    row = 0;
    recon_custom_180 = [];
    recon_iradon_180 = [];

    for a_idx = 1:numel(angle_list)
        num_angles = angle_list(a_idx);
        [sino, theta, ~] = forward_project(P, num_angles);

        for f_idx = 1:numel(filter_list)
            fname = filter_list{f_idx};
            matlab_fname = matlab_filter_names{f_idx};

            for c_idx = 1:numel(cutoff_list)
                c_val = cutoff_list(c_idx);
                row = row + 1;

                [recon_c, ~] = reconstruct_fbp_custom(sino, theta, fname, c_val, N);
                recon_m = iradon(sino, theta, 'linear', matlab_fname, c_val, N);

                diff_img = recon_c - recon_m;
                max_abs_diff = max(abs(diff_img(:)));
                rmse_iradon = sqrt(mean(diff_img(:).^2));
                rel_l2 = norm(diff_img(:)) / max(norm(recon_m(:)), eps);

                err_phantom = recon_c - P;
                mse_phantom = mean(err_phantom(:).^2);
                rmse_phantom = sqrt(mse_phantom);
                psnr_val = 10 * log10(1.0 / max(mse_phantom, eps));
                ssim_val = ssim(recon_c, P);

                assert(max_abs_diff < 1e-10, ...
                    'Mismatch vs iradon for angles=%d, filter=%s, cutoff=%.2f: max_abs_diff=%.3e', ...
                    num_angles, fname, c_val, max_abs_diff);

                col_angles(row) = num_angles;
                col_filter(row) = string(fname);
                col_cutoff(row) = c_val;
                col_max_diff(row) = max_abs_diff;
                col_rmse_iradon(row) = rmse_iradon;
                col_rel_l2(row) = rel_l2;
                col_rmse_phantom(row) = rmse_phantom;
                col_psnr(row) = psnr_val;
                col_ssim(row) = ssim_val;

                if num_angles == 180 && strcmp(fname, 'ram-lak') && c_val == 1.0
                    recon_custom_180 = recon_c;
                    recon_iradon_180 = recon_m;
                end
            end
        end
    end

    [sino_def, theta_def, ~] = forward_project(P, 180);
    [recon_def_c, ~] = reconstruct_fbp_custom(sino_def, theta_def);
    recon_def_m = iradon(sino_def, theta_def, 'linear', 'Ram-Lak', 1.0);
    assert(isequal(size(recon_def_c), size(recon_def_m)), 'Default output_size mismatch.');
    assert(max(abs(recon_def_c(:) - recon_def_m(:))) < 1e-10, 'Default call mismatch vs iradon.');

    fprintf('[OK] All %d reconstruction tests matched MATLAB iradon (max abs diff = %.3e).\n', ...
        num_rows, max(col_max_diff));

    tbl = table(col_angles, col_filter, col_cutoff, ...
        col_max_diff, col_rmse_iradon, col_rel_l2, ...
        col_rmse_phantom, col_psnr, col_ssim, ...
        'VariableNames', {'NumAngles', 'Filter', 'Cutoff', ...
        'MaxAbsDiff_vs_iradon', 'RMSE_vs_iradon', 'RelL2Diff_vs_iradon', ...
        'RMSE_vs_Phantom', 'PSNR_dB_vs_Phantom', 'SSIM_vs_Phantom'});

    csv_path = fullfile(tables_dir, 'week7_custom_ramp_comparison.csv');
    writetable(tbl, csv_path);
    fprintf('[OK] Comparison table saved: %s\n', csv_path);

    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50, 50, 1400, 820]);
    t = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    half_idx = 1:(N_fft_test / 2 + 1);
    colors = lines(numel(filter_list));

    ax1 = nexttile(t);
    hold(ax1, 'on');
    for f_idx = 1:numel(filter_list)
        [H_plot, w_plot] = design_custom_filter(N_fft_test, filter_list{f_idx}, 1.0);
        plot(ax1, w_plot(half_idx), H_plot(half_idx), 'LineWidth', 1.6, ...
            'Color', colors(f_idx, :), 'DisplayName', filter_list{f_idx});
    end
    plot(ax1, w_plot(half_idx), w_plot(half_idx), 'k--', 'LineWidth', 1.0, 'DisplayName', '|w| ideal');
    hold(ax1, 'off');
    grid(ax1, 'on');
    ax1.XColor = 'k'; ax1.YColor = 'k';
    xlabel(ax1, 'Normalized Frequency |w|', 'Color', 'k');
    ylabel(ax1, 'Filter Magnitude H(w)', 'Color', 'k');
    title(ax1, 'Custom Filters (cutoff = 1.0)', 'Color', 'k');
    legend(ax1, 'Location', 'northwest', 'TextColor', 'k');

    ax2 = nexttile(t);
    hold(ax2, 'on');
    for f_idx = 1:numel(filter_list)
        [H_plot, w_plot] = design_custom_filter(N_fft_test, filter_list{f_idx}, 0.6);
        plot(ax2, w_plot(half_idx), H_plot(half_idx), 'LineWidth', 1.6, ...
            'Color', colors(f_idx, :), 'DisplayName', filter_list{f_idx});
    end
    xline(ax2, 0.6, 'k:', 'LineWidth', 1.2, 'DisplayName', 'cutoff = 0.6');
    hold(ax2, 'off');
    grid(ax2, 'on');
    ax2.XColor = 'k'; ax2.YColor = 'k';
    xlabel(ax2, 'Normalized Frequency |w|', 'Color', 'k');
    ylabel(ax2, 'Filter Magnitude H(w)', 'Color', 'k');
    title(ax2, 'Custom Filters (cutoff = 0.6)', 'Color', 'k');
    legend(ax2, 'Location', 'northeast', 'TextColor', 'k');

    ax3 = nexttile(t);
    semilogy(ax3, 1:num_rows, max(col_max_diff, 1e-16), 'o-', 'LineWidth', 1.4, 'MarkerSize', 5);
    hold(ax3, 'on');
    yline(ax3, 1e-10, 'r--', 'LineWidth', 1.1, 'Label', 'Pass threshold (1e-10)');
    hold(ax3, 'off');
    grid(ax3, 'on');
    ax3.XColor = 'k'; ax3.YColor = 'k';
    xlabel(ax3, 'Test Case Index (Angles x Filter x Cutoff)', 'Color', 'k');
    ylabel(ax3, 'Max |Custom - iradon|', 'Color', 'k');
    title(ax3, 'Numerical Equivalence vs. MATLAB iradon', 'Color', 'k');
    xlim(ax3, [1, num_rows]);

    ax4 = nexttile(t);
    imagesc(ax4, P, [0, 1]);
    colormap(ax4, gray); axis(ax4, 'image', 'off');
    title(ax4, 'Modified Shepp-Logan (N = 256)', 'Color', 'k');
    cb4 = colorbar(ax4); cb4.Color = 'k';

    ax5 = nexttile(t);
    imagesc(ax5, recon_custom_180, [0, 1]);
    colormap(ax5, gray); axis(ax5, 'image', 'off');
    title(ax5, 'Custom FBP (180 Angles, Ram-Lak, 1.0)', 'Color', 'k');
    cb5 = colorbar(ax5); cb5.Color = 'k';

    ax6 = nexttile(t);
    abs_err_180 = abs(recon_custom_180 - recon_iradon_180);
    imagesc(ax6, abs_err_180);
    colormap(ax6, hot); axis(ax6, 'image', 'off');
    title(ax6, sprintf('|Custom - iradon| (max = %.2e)', max(abs_err_180(:))), 'Color', 'k');
    cb6 = colorbar(ax6); cb6.Color = 'k';

    sgtitle(t, 'EEE 495 - Module B: Week 7 Custom Ramp Filter Validation (Student Project - Not for Diagnostic Use)', ...
        'Color', 'k', 'FontSize', 12, 'FontWeight', 'bold');

    png_path = fullfile(figures_dir, 'week7_custom_ramp_validation.png');
    exportgraphics(fig, png_path, 'Resolution', 300, 'BackgroundColor', 'white');
    close(fig);
    fprintf('[OK] Validation figure saved: %s\n', png_path);
end

function tbl = stage_week8(repo_root, tables_dir, figures_dir) %#ok<INUSD>
%STAGE_WEEK8 Noiseless filter comparison with resolution and overshoot analysis.

    N = 256;
    angle_list = [45, 90, 180];
    detail_views = 180;

    configs = struct( ...
        'mode',       {'library', 'library', 'library', 'library', 'custom', 'library'}, ...
        'filter',     {'Ram-Lak', 'Shepp-Logan', 'Cosine', 'Hann', 'ram-lak', 'Ram-Lak'}, ...
        'cutoff',     {1.0, 1.0, 1.0, 1.0, 1.0, 0.6}, ...
        'label',      {'Ram-Lak (MATLAB, c=1.0)', 'Shepp-Logan (MATLAB, c=1.0)', ...
                       'Cosine (MATLAB, c=1.0)', 'Hann (MATLAB, c=1.0)', ...
                       'Ram-Lak (Custom, c=1.0)', 'Ram-Lak (MATLAB, c=0.6)'});

    num_angles_cases = numel(angle_list);
    num_configs = numel(configs);
    total_rows = num_angles_cases * num_configs;

    [P, ~] = generate_phantom(N, 'Modified Shepp-Logan');
    fprintf('[OK] Generated %dx%d Modified Shepp-Logan phantom.\n', N, N);

    NumViews = zeros(total_rows, 1);
    Implementation = strings(total_rows, 1);
    FilterName = strings(total_rows, 1);
    Cutoff = zeros(total_rows, 1);
    Label = strings(total_rows, 1);
    MSE = zeros(total_rows, 1);
    PSNR_dB = zeros(total_rows, 1);
    SSIM = zeros(total_rows, 1);
    CNR = zeros(total_rows, 1);
    EdgeWidth10_90_px = zeros(total_rows, 1);
    LSF_FWHM_px = zeros(total_rows, 1);
    MTF50_cyc_per_px = zeros(total_rows, 1);
    Overshoot_pct = zeros(total_rows, 1);
    Undershoot_pct = zeros(total_rows, 1);

    detail_res = cell(num_configs, 1);
    psnr_matrix = zeros(num_angles_cases, num_configs);

    row_idx = 0;
    for a = 1:num_angles_cases
        num_views = angle_list(a);
        [sino, theta, ~] = forward_project(P, num_views);

        for c = 1:num_configs
            row_idx = row_idx + 1;
            cfg = configs(c);

            if strcmp(cfg.mode, 'library')
                recon = reconstruct_fbp_library(sino, theta, cfg.filter, cfg.cutoff, N);
                impl_str = "Library";
            else
                [recon, ~] = reconstruct_fbp_custom(sino, theta, cfg.filter, cfg.cutoff, N);
                impl_str = "Custom";
            end

            metrics = compute_image_metrics(recon, P);
            res = measure_resolution_overshoot(recon, P);

            NumViews(row_idx) = num_views;
            Implementation(row_idx) = impl_str;
            FilterName(row_idx) = string(cfg.filter);
            Cutoff(row_idx) = cfg.cutoff;
            Label(row_idx) = string(cfg.label);
            MSE(row_idx) = metrics.MSE;
            PSNR_dB(row_idx) = metrics.PSNR;
            SSIM(row_idx) = metrics.SSIM;
            CNR(row_idx) = metrics.CNR;
            EdgeWidth10_90_px(row_idx) = res.EdgeWidth10_90_px;
            LSF_FWHM_px(row_idx) = res.LSF_FWHM_px;
            MTF50_cyc_per_px(row_idx) = res.MTF50_cyc_per_px;
            Overshoot_pct(row_idx) = res.Overshoot_pct;
            Undershoot_pct(row_idx) = res.Undershoot_pct;

            psnr_matrix(a, c) = metrics.PSNR;
            if num_views == detail_views
                detail_res{c} = res;
            end
        end
    end

    tbl = table(NumViews, Implementation, FilterName, Cutoff, Label, ...
        MSE, PSNR_dB, SSIM, CNR, EdgeWidth10_90_px, LSF_FWHM_px, ...
        MTF50_cyc_per_px, Overshoot_pct, Undershoot_pct);

    csv_path = fullfile(tables_dir, 'week8_noiseless_filter_comparison.csv');
    writetable(tbl, csv_path);
    fprintf('[OK] Saved Week 8 comparison table: %s\n', csv_path);

    disp('--- Week 8 Noiseless Comparison (180 Views) ---');
    disp(tbl(tbl.NumViews == detail_views, ...
        {'Label', 'PSNR_dB', 'SSIM', 'EdgeWidth10_90_px', 'LSF_FWHM_px', ...
         'MTF50_cyc_per_px', 'Overshoot_pct', 'Undershoot_pct'}));

    colors = [ ...
        0.00, 0.45, 0.74; ...
        0.85, 0.33, 0.10; ...
        0.93, 0.69, 0.13; ...
        0.49, 0.18, 0.56; ...
        0.15, 0.75, 0.75; ...
        0.47, 0.67, 0.19];
    line_styles = {'-', '-', '-', '-', '--', '-.'};
    markers = {'o', 's', '^', 'd', 'p', 'v'};

    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80, 80, 1320, 880]);
    t = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax1 = nexttile(t);
    hold(ax1, 'on');
    ref_res = detail_res{1};
    plot(ax1, ref_res.EdgeCols, ref_res.EdgeProfile_ref, 'k--', 'LineWidth', 1.6, ...
        'DisplayName', 'Reference Phantom');
    for c = 1:num_configs
        r = detail_res{c};
        plot(ax1, r.EdgeCols, r.EdgeProfile_recon, ...
            'Color', colors(c, :), 'LineStyle', line_styles{c}, 'LineWidth', 1.5, ...
            'DisplayName', configs(c).label);
    end
    hold(ax1, 'off');
    grid(ax1, 'on');
    ax1.XColor = 'k'; ax1.YColor = 'k';
    zoom_left = max(1, ref_res.EdgeCols(end) - 24);
    xlim(ax1, [zoom_left, ref_res.EdgeCols(end)]);
    ylim(ax1, [-0.15, 1.20]);
    xlabel(ax1, 'Column Index (pixels)', 'Color', 'k');
    ylabel(ax1, 'Normalized Intensity', 'Color', 'k');
    title(ax1, sprintf('Skull Boundary Edge Profile (%d Views)', detail_views), 'Color', 'k');
    legend(ax1, 'Location', 'northeast', 'FontSize', 8);

    ax2 = nexttile(t);
    hold(ax2, 'on');
    for c = 1:num_configs
        r = detail_res{c};
        plot(ax2, r.FreqAxis, r.MTF, ...
            'Color', colors(c, :), 'LineStyle', line_styles{c}, 'LineWidth', 1.5, ...
            'DisplayName', sprintf('%s (MTF50=%.3f)', configs(c).label, r.MTF50_cyc_per_px));
    end
    yline(ax2, 0.5, ':k', 'MTF = 0.5', 'LabelHorizontalAlignment', 'left', ...
        'HandleVisibility', 'off');
    hold(ax2, 'off');
    grid(ax2, 'on');
    ax2.XColor = 'k'; ax2.YColor = 'k';
    xlim(ax2, [0, 0.5]);
    ylim(ax2, [0, 1.15]);
    xlabel(ax2, 'Spatial Frequency (cycles/pixel)', 'Color', 'k');
    ylabel(ax2, 'Normalized MTF', 'Color', 'k');
    title(ax2, sprintf('Modulation Transfer Function (%d Views)', detail_views), 'Color', 'k');
    legend(ax2, 'Location', 'southwest', 'FontSize', 8);

    ax3 = nexttile(t);
    hold(ax3, 'on');
    fwhm_vals = zeros(num_configs, 1);
    over_vals = zeros(num_configs, 1);
    for c = 1:num_configs
        r = detail_res{c};
        fwhm_vals(c) = r.LSF_FWHM_px;
        over_vals(c) = r.Overshoot_pct;
        scatter(ax3, fwhm_vals(c), over_vals(c), 85, colors(c, :), markers{c}, ...
            'filled', 'LineWidth', 1.2, 'MarkerEdgeColor', 'k', ...
            'DisplayName', configs(c).label);
    end
    hold(ax3, 'off');
    grid(ax3, 'on');
    ax3.XColor = 'k'; ax3.YColor = 'k';
    x_pad = max(0.15, 0.15 * (max(fwhm_vals) - min(fwhm_vals)));
    y_pad = max(0.5, 0.15 * (max(over_vals) - min(over_vals)));
    xlim(ax3, [max(0, min(fwhm_vals) - x_pad), max(fwhm_vals) + x_pad]);
    ylim(ax3, [max(0, min(over_vals) - y_pad) - 0.2, max(over_vals) + y_pad]);
    xlabel(ax3, 'LSF FWHM (pixels, lower = sharper)', 'Color', 'k');
    ylabel(ax3, 'Edge Overshoot (%)', 'Color', 'k');
    title(ax3, sprintf('Resolution vs. Overshoot Trade-Off (%d Views)', detail_views), 'Color', 'k');
    legend(ax3, 'Location', 'northwest', 'FontSize', 8);

    ax4 = nexttile(t);
    hold(ax4, 'on');
    for c = 1:num_configs
        plot(ax4, angle_list, psnr_matrix(:, c), ...
            'Color', colors(c, :), 'LineStyle', line_styles{c}, 'Marker', markers{c}, ...
            'LineWidth', 1.5, 'MarkerSize', 6, 'DisplayName', configs(c).label);
    end
    hold(ax4, 'off');
    grid(ax4, 'on');
    ax4.XColor = 'k'; ax4.YColor = 'k';
    xticks(ax4, angle_list);
    xlabel(ax4, 'Number of Projection Views', 'Color', 'k');
    ylabel(ax4, 'PSNR (dB)', 'Color', 'k');
    title(ax4, 'Noiseless Reconstruction PSNR vs. View Count', 'Color', 'k');
    legend(ax4, 'Location', 'southeast', 'FontSize', 8);

    sgtitle(t, 'EEE 495 - Module B: Week 8 Noiseless Filter Resolution & Overshoot (Student Project - Not for Diagnostic Use)', ...
        'Color', 'k', 'FontSize', 12, 'FontWeight', 'bold');

    fig_path = fullfile(figures_dir, 'week8_resolution_overshoot.png');
    exportgraphics(fig, fig_path, 'Resolution', 300, 'BackgroundColor', 'white');
    close(fig);
    fprintf('[OK] Saved Week 8 resolution/overshoot figure: %s\n', fig_path);
end

function tbl = stage_week9(repo_root, tables_dir, figures_dir)
%STAGE_WEEK9 Current end point: multi-dose filter comparison on phantom and real CT.

    N = 256;
    num_angles = 180;
    mu_scale = 0.02;
    noise_seed = 495;
    photon_levels = [Inf, 1e6, 1e5, 2e4, 5e3, 1e3];
    grid_doses = [Inf, 1e5, 5e3];

    filter_specs = {
        'Ram-Lak (MATLAB)', 'library', 'Ram-Lak',     1.0;
        'Ram-Lak (Custom)', 'custom',  'ram-lak',     1.0;
        'Shepp-Logan',      'custom',  'shepp-logan', 1.0;
        'Cosine',           'custom',  'cosine',      1.0;
        'Hann',             'custom',  'hann',        1.0;
        'Ram-Lak (c=0.6)',  'custom',  'ram-lak',     0.6
    };

    num_doses = numel(photon_levels);
    num_filters = size(filter_specs, 1);
    total_rows = num_doses * num_filters;

    [P, ~] = generate_phantom(N, 'Modified Shepp-Logan');

    dcm_path = pick_dicom_file(repo_root);
    has_ct = ~isempty(dcm_path);
    ct_slice = [];
    ct_meta = struct();
    if has_ct
        [ct_slice, ~, ct_meta] = read_ct_slice(dcm_path, N);
        fprintf('[OK] Loaded LIDC-IDRI CT slice (%dx%d): %s\n', N, N, ct_meta.Filename);
    else
        fprintf('[INFO] No DICOM files found in data/; skipping real CT slice evaluation.\n');
    end

    col_photon = zeros(total_rows, 1);
    col_dose_label = strings(total_rows, 1);
    col_filter_label = strings(total_rows, 1);
    col_backend = strings(total_rows, 1);
    col_cutoff = zeros(total_rows, 1);

    col_p_sino_snr = nan(total_rows, 1);
    col_p_mse = nan(total_rows, 1);
    col_p_psnr = nan(total_rows, 1);
    col_p_ssim = nan(total_rows, 1);
    col_p_cnr = nan(total_rows, 1);
    col_p_overshoot = nan(total_rows, 1);
    col_p_edge_width = nan(total_rows, 1);

    col_ct_sino_snr = nan(total_rows, 1);
    col_ct_mse = nan(total_rows, 1);
    col_ct_psnr = nan(total_rows, 1);
    col_ct_ssim = nan(total_rows, 1);

    phantom_grid_recons = cell(numel(grid_doses), num_filters);

    row_idx = 0;
    for d_idx = 1:num_doses
        I0 = photon_levels(d_idx);
        dose_lbl = format_dose_label(I0);

        rng(noise_seed);
        [sino_p, ~, info_p] = simulate_lowdose_sinogram(P, num_angles, I0, mu_scale, noise_seed);

        if has_ct
            rng(noise_seed);
            [sino_ct, ~, info_ct] = simulate_lowdose_sinogram(ct_slice, num_angles, I0, mu_scale, noise_seed);
        end

        grid_row = find_dose_index(grid_doses, I0);

        for f_idx = 1:num_filters
            row_idx = row_idx + 1;
            f_label = filter_specs{f_idx, 1};
            f_backend = filter_specs{f_idx, 2};
            f_name = filter_specs{f_idx, 3};
            f_cutoff = filter_specs{f_idx, 4};

            recon_p = run_filter_recon(sino_p, info_p.theta, f_backend, f_name, f_cutoff, N);
            m_p = compute_image_metrics(recon_p, P);
            [overshoot_pct, edge_width_px] = extract_resolution_metrics(recon_p, P);

            col_photon(row_idx) = I0;
            col_dose_label(row_idx) = string(dose_lbl);
            col_filter_label(row_idx) = string(f_label);
            col_backend(row_idx) = string(f_backend);
            col_cutoff(row_idx) = f_cutoff;

            col_p_sino_snr(row_idx) = info_p.sinogram_snr_db;
            col_p_mse(row_idx) = m_p.MSE;
            col_p_psnr(row_idx) = m_p.PSNR;
            col_p_ssim(row_idx) = m_p.SSIM;
            col_p_cnr(row_idx) = m_p.CNR;
            col_p_overshoot(row_idx) = overshoot_pct;
            col_p_edge_width(row_idx) = edge_width_px;

            if ~isempty(grid_row)
                phantom_grid_recons{grid_row, f_idx} = recon_p;
            end

            if has_ct
                recon_ct = run_filter_recon(sino_ct, info_ct.theta, f_backend, f_name, f_cutoff, N);
                m_ct = compute_image_metrics(recon_ct, ct_slice);
                col_ct_sino_snr(row_idx) = info_ct.sinogram_snr_db;
                col_ct_mse(row_idx) = m_ct.MSE;
                col_ct_psnr(row_idx) = m_ct.PSNR;
                col_ct_ssim(row_idx) = m_ct.SSIM;
            end
        end
    end

    tbl = table( ...
        col_photon, col_dose_label, col_filter_label, col_backend, col_cutoff, ...
        col_p_sino_snr, col_p_mse, col_p_psnr, col_p_ssim, col_p_cnr, ...
        col_p_overshoot, col_p_edge_width, ...
        col_ct_sino_snr, col_ct_mse, col_ct_psnr, col_ct_ssim, ...
        'VariableNames', { ...
            'PhotonCount', 'DoseLabel', 'Filter', 'Backend', 'Cutoff', ...
            'Phantom_SinogramSNR_dB', 'Phantom_MSE', 'Phantom_PSNR_dB', 'Phantom_SSIM', 'Phantom_CNR', ...
            'Phantom_OvershootPct', 'Phantom_EdgeWidthPx', ...
            'CT_SinogramSNR_dB', 'CT_MSE', 'CT_PSNR_dB', 'CT_SSIM'});

    csv_path = fullfile(tables_dir, 'week9_noise_filter_comparison.csv');
    writetable(tbl, csv_path);
    fprintf('[OK] Saved CSV table: %s\n', csv_path);

    md_path = fullfile(tables_dir, 'week9_noise_filter_summary.md');
    write_markdown_summary(md_path, tbl, has_ct, ct_meta, num_angles, mu_scale, noise_seed);
    fprintf('[OK] Saved Markdown summary: %s\n', md_path);

    psnr_fig_path = fullfile(figures_dir, 'week9_psnr_ssim_vs_dose.png');
    plot_psnr_ssim_vs_dose(psnr_fig_path, tbl, photon_levels, filter_specs, has_ct);
    fprintf('[OK] Saved PSNR/SSIM vs dose figure: %s\n', psnr_fig_path);

    grid_fig_path = fullfile(figures_dir, 'week9_noise_comparison_grid.png');
    plot_noise_comparison_grid(grid_fig_path, phantom_grid_recons, tbl, grid_doses, filter_specs);
    fprintf('[OK] Saved noise comparison grid figure: %s\n', grid_fig_path);
end

function stage_smoke(repo_root)
%STAGE_SMOKE Fast self-check of every core component without writing files.

    fprintf('=== run_moduleB smoke test ===\n');

    N = 128;
    num_angles = 45;
    [P, E] = generate_phantom(N, 'Modified Shepp-Logan');
    assert(isequal(size(P), [N, N]) && all(P(:) >= 0) && all(P(:) <= 1));
    assert(~isempty(E) && isnumeric(E));
    fprintf('[OK] generate_phantom\n');

    [sino, theta, xp] = forward_project(P, num_angles);
    assert(size(sino, 2) == num_angles && numel(theta) == num_angles);
    assert(numel(xp) == size(sino, 1));
    fprintf('[OK] forward_project\n');

    [H, freq] = design_custom_filter(1024, 'ram-lak', 1.0);
    assert(isequal(size(H), [1024, 1]) && abs(H(513) - 1) < 1e-3);
    assert(all(freq >= 0) && all(freq <= 1));
    fprintf('[OK] design_custom_filter\n');

    recon_custom = reconstruct_fbp_custom(sino, theta, 'ram-lak', 1.0, N);
    recon_library = reconstruct_fbp_library(sino, theta, 'Ram-Lak', 1.0, N);
    max_diff = max(abs(recon_custom(:) - recon_library(:)));
    assert(max_diff < 1e-10, 'Custom FBP differs from iradon by %.3e', max_diff);
    fprintf('[OK] reconstruct_fbp_custom vs iradon (max diff %.2e)\n', max_diff);

    [sino_noisy, sino_clean, info] = simulate_lowdose_sinogram(P, num_angles, 1e4, 0.02, 495);
    assert(isequal(size(sino_noisy), size(sino_clean)));
    assert(info.photon_count == 1e4 && isfinite(info.sinogram_snr_db));
    fprintf('[OK] simulate_lowdose_sinogram (SNR %.2f dB)\n', info.sinogram_snr_db);

    m = compute_image_metrics(recon_custom, P);
    assert(isfinite(m.MSE) && isfinite(m.PSNR) && isfinite(m.SSIM));
    res = measure_resolution_overshoot(recon_custom, P);
    assert(isstruct(res) && isfield(res, 'MTF50_cyc_per_px'));
    fprintf('[OK] compute_image_metrics / measure_resolution_overshoot\n');

    dcm_path = pick_dicom_file(repo_root);
    if isempty(dcm_path)
        fprintf('[INFO] No DICOM slice found under data/; read_ct_slice skipped.\n');
    else
        [ct_norm, ct_hu, ct_meta] = read_ct_slice(dcm_path, N);
        assert(isequal(size(ct_norm), [N, N]) && isequal(size(ct_hu), [N, N]));
        assert(strcmp(ct_meta.Filename, dcm_path));
        fprintf('[OK] read_ct_slice (%s)\n', ct_meta.Filename);
    end

    fprintf('[OK] SMOKE TEST PASSED\n');
end

function stats = stage_filter_figures(repo_root, tables_dir, figures_dir) %#ok<INUSD>
%STAGE_FILTER_FIGURES Shows every FBP filter, including unfiltered backprojection, on the phantom.
%
% Writes:
%   results/figures/filter_results_shepp_logan_grid.png
%   results/figures/filter_results_shepp_logan_profiles.png
%   results/tables/filter_results_shepp_logan_metrics.csv

    N = 256;
    num_angles = 180;
    phantom_type = 'Modified Shepp-Logan';

    [P, ~] = generate_phantom(N, phantom_type);
    [sino, theta, ~] = forward_project(P, num_angles);

    configs = {
        'Unfiltered BP',           'library', 'none',        1.0, 'None';
        'Ram-Lak (library)',       'library', 'Ram-Lak',     1.0, 'RL-lib';
        'Ram-Lak (custom)',        'custom',  'ram-lak',     1.0, 'RL-cust';
        'Shepp-Logan (custom)',    'custom',  'shepp-logan', 1.0, 'SL-cust';
        'Cosine (custom)',         'custom',  'cosine',      1.0, 'Cos';
        'Hann (custom)',           'custom',  'hann',        1.0, 'Hann';
        'Ram-Lak c=0.6 (library)', 'library', 'Ram-Lak',     0.6, 'RL-0.6';
        'Shepp-Logan (library)',   'library', 'Shepp-Logan', 1.0, 'SL-lib'
    };
    num_configs = size(configs, 1);

    recons = cell(num_configs, 1);
    psnr_vals = zeros(num_configs, 1);
    ssim_vals = zeros(num_configs, 1);
    cnr_vals = zeros(num_configs, 1);

    for c = 1:num_configs
        recons{c} = run_filter_recon(sino, theta, configs{c, 2}, configs{c, 3}, configs{c, 4}, N);
        m = compute_image_metrics(recons{c}, P);
        psnr_vals(c) = m.PSNR;
        ssim_vals(c) = m.SSIM;
        cnr_vals(c) = m.CNR;
    end

    label = strings(num_configs, 1);
    backend = strings(num_configs, 1);
    filter_name = strings(num_configs, 1);
    cutoff = zeros(num_configs, 1);
    for c = 1:num_configs
        label(c) = string(configs{c, 1});
        backend(c) = string(configs{c, 2});
        filter_name(c) = string(configs{c, 3});
        cutoff(c) = configs{c, 4};
    end
    stats = table(label, backend, filter_name, cutoff, psnr_vals, ssim_vals, cnr_vals, ...
        'VariableNames', {'Label', 'Backend', 'FilterName', 'Cutoff', 'PSNR_dB', 'SSIM', 'CNR'});

    csv_path = fullfile(tables_dir, 'filter_results_shepp_logan_metrics.csv');
    writetable(stats, csv_path);
    fprintf('[OK] Saved filter metrics table: %s\n', csv_path);

    fig = figure('Color', 'w', 'Position', [40, 40, 1650, 1500], 'Visible', 'off');
    t = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax = nexttile(t);
    imagesc(ax, P, [0, 1]);
    colormap(ax, gray); axis(ax, 'image', 'off');
    title(ax, sprintf('Reference\n%s (%dx%d)', phantom_type, N, N), 'Color', 'k', 'FontSize', 9);
    cb = colorbar(ax); cb.Color = 'k';

    for c = 1:num_configs
        ax = nexttile(t);
        if c == 1
            imagesc(ax, recons{c});
            title_text = sprintf('%s (auto scale)\nPSNR %.2f dB | SSIM %.4f', ...
                configs{c, 1}, psnr_vals(c), ssim_vals(c));
        else
            imagesc(ax, recons{c}, [0, 1]);
            title_text = sprintf('%s\nPSNR %.2f dB | SSIM %.4f', ...
                configs{c, 1}, psnr_vals(c), ssim_vals(c));
        end
        colormap(ax, gray); axis(ax, 'image', 'off');
        title(ax, title_text, 'Color', 'k', 'FontSize', 9);
        cb = colorbar(ax); cb.Color = 'k';
    end

    sgtitle(t, sprintf('EEE 495 - Module B: FBP Filters on %s, Including Unfiltered BP (Student Project - Not for Diagnostic Use)', phantom_type), ...
        'Color', 'k', 'FontSize', 12, 'FontWeight', 'bold');
    grid_path = fullfile(figures_dir, 'filter_results_shepp_logan_grid.png');
    exportgraphics(fig, grid_path, 'Resolution', 300, 'BackgroundColor', 'white');
    close(fig);
    fprintf('[OK] Saved filter grid figure: %s\n', grid_path);

    fig2 = figure('Color', 'w', 'Position', [60, 60, 1400, 880], 'Visible', 'off');
    t2 = tiledlayout(fig2, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    axp = nexttile(t2);
    hold(axp, 'on');
    row_idx = round(N / 2);
    plot(axp, 1:N, P(row_idx, :), 'k--', 'LineWidth', 1.8, 'DisplayName', 'Reference');
    colors = lines(num_configs);
    markers = {'o', 's', '^', 'd', 'v', 'p', '>', '<'};
    for c = 1:num_configs
        plot(axp, 1:N, recons{c}(row_idx, :), ...
            'Color', colors(c, :), 'LineStyle', '-', 'Marker', markers{c}, ...
            'MarkerIndices', 1:8:N, 'LineWidth', 1.3, 'DisplayName', configs{c, 5});
    end
    hold(axp, 'off');
    grid(axp, 'on');
    axp.XColor = 'k'; axp.YColor = 'k';
    xlim(axp, [1, round(N / 2) + 20]);
    ylim(axp, [-0.2, 1.2]);
    xlabel(axp, 'Column index (pixels)', 'Color', 'k');
    ylabel(axp, 'Normalized intensity', 'Color', 'k');
    title(axp, 'Centre-row edge profile: filters vs unfiltered BP', 'Color', 'k', 'FontSize', 10);
    legend(axp, 'Location', 'northeast', 'FontSize', 7);

    metric_panels = { ...
        psnr_vals, 'PSNR (dB)', 'PSNR by filter'; ...
        ssim_vals, 'SSIM', 'SSIM by filter'; ...
        cnr_vals, 'CNR', 'CNR by filter'};
    for p = 1:3
        axb = nexttile(t2);
        bar(axb, 1:num_configs, metric_panels{p, 1}, ...
            'FaceColor', [0.35 0.55 0.75], 'EdgeColor', 'k');
        grid(axb, 'on');
        axb.XColor = 'k'; axb.YColor = 'k';
        xticks(axb, 1:num_configs);
        xticklabels(axb, string(configs(:, 5)));
        xtickangle(axb, 35);
        ylabel(axb, metric_panels{p, 2}, 'Color', 'k');
        title(axb, metric_panels{p, 3}, 'Color', 'k', 'FontSize', 10);
    end

    sgtitle(t2, sprintf('EEE 495 - Module B: Filter Quality Metrics on %s (Student Project - Not for Diagnostic Use)', phantom_type), ...
        'Color', 'k', 'FontSize', 12, 'FontWeight', 'bold');
    profile_path = fullfile(figures_dir, 'filter_results_shepp_logan_profiles.png');
    exportgraphics(fig2, profile_path, 'Resolution', 300, 'BackgroundColor', 'white');
    close(fig2);
    fprintf('[OK] Saved filter profile/metrics figure: %s\n', profile_path);
end

function recon = run_filter_recon(sinogram, theta, backend, filter_name, cutoff, output_size)
    if strcmpi(backend, 'library')
        recon = reconstruct_fbp_library(sinogram, theta, filter_name, cutoff, output_size);
    else
        recon = reconstruct_fbp_custom(sinogram, theta, filter_name, cutoff, output_size);
    end
end

function [overshoot_pct, edge_width_px] = extract_resolution_metrics(recon, ref)
    overshoot_pct = NaN;
    edge_width_px = NaN;
    try
        res = measure_resolution_overshoot(recon, ref);
        if isstruct(res)
            overshoot_pct = first_matching_field(res, ...
                {'OvershootPct', 'overshoot_pct', 'OvershootPercent', 'PercentOvershoot', 'MaxOvershootPct', 'Overshoot'});
            edge_width_px = first_matching_field(res, ...
                {'EdgeWidth10_90_px', 'EdgeWidth', 'edge_width', 'EdgeWidthPx', 'EdgeRiseWidth', 'RiseWidth', 'EdgeWidth10_90', 'TransitionWidth'});
        end
    catch
        overshoot_pct = NaN;
        edge_width_px = NaN;
    end
end

function val = first_matching_field(s, candidates)
    val = NaN;
    fnames = fieldnames(s);
    for k = 1:numel(candidates)
        idx = find(strcmpi(fnames, candidates{k}), 1);
        if ~isempty(idx)
            candidate_val = s.(fnames{idx});
            if isnumeric(candidate_val) && isscalar(candidate_val)
                val = double(candidate_val);
                return;
            end
        end
    end
end

function lbl = format_dose_label(I0)
    if isinf(I0)
        lbl = 'Inf (Noiseless)';
    else
        lbl = sprintf('%.0e', I0);
        exp_val = floor(log10(I0));
        mant = I0 / (10^exp_val);
        if abs(mant - round(mant)) < 1e-9
            lbl = sprintf('%de%d', round(mant), exp_val);
        end
    end
end

function idx = find_dose_index(dose_list, I0)
    idx = [];
    for k = 1:numel(dose_list)
        if (isinf(dose_list(k)) && isinf(I0)) || (isfinite(dose_list(k)) && isfinite(I0) && abs(dose_list(k) - I0) < 1e-12)
            idx = k;
            return;
        end
    end
end

function write_markdown_summary(md_path, tbl, has_ct, ct_meta, num_angles, mu_scale, noise_seed)
    fid = fopen(md_path, 'w');
    if fid == -1
        error('run_moduleB:FileOpenError', 'Could not open %s for writing.', md_path);
    end
    cleanup_fid = onCleanup(@() fclose(fid));

    fprintf(fid, '# Week 9 (Module B) — Low-Dose FBP Filter Comparison Summary\n\n');
    fprintf(fid, '> **Disclaimer:** This work is a student project and makes no diagnostic claim.\n\n');
    fprintf(fid, '- **Geometry:** Parallel-beam, %d views in $[0, 180)^\\circ$, $256 \\times 256$ output\n', num_angles);
    fprintf(fid, '- **Noise Model:** Beer-Lambert Poisson stub (`mu_scale = %.3f`, fixed `rng(%d)` per slice/dose)\n\n', mu_scale, noise_seed);

    has_res = any(isfinite(tbl.Phantom_OvershootPct)) || any(isfinite(tbl.Phantom_EdgeWidthPx));

    fprintf(fid, '## 1. Modified Shepp-Logan Phantom (256x256)\n\n');
    if has_res
        fprintf(fid, '| Dose (I0) | Sinogram SNR (dB) | Filter | Cutoff | MSE | PSNR (dB) | SSIM | CNR | Overshoot (%%) | Edge Width (px) |\n');
        fprintf(fid, '|---|---:|---|---:|---:|---:|---:|---:|---:|---:|\n');
    else
        fprintf(fid, '| Dose (I0) | Sinogram SNR (dB) | Filter | Cutoff | MSE | PSNR (dB) | SSIM | CNR |\n');
        fprintf(fid, '|---|---:|---|---:|---:|---:|---:|---:|\n');
    end

    for r = 1:height(tbl)
        if isinf(tbl.Phantom_SinogramSNR_dB(r))
            snr_str = 'Inf';
        else
            snr_str = sprintf('%.2f', tbl.Phantom_SinogramSNR_dB(r));
        end
        if has_res
            fprintf(fid, '| %s | %s | %s | %.1f | %.6f | %.2f | %.4f | %.2f | %.2f | %.2f |\n', ...
                tbl.DoseLabel(r), snr_str, tbl.Filter(r), tbl.Cutoff(r), ...
                tbl.Phantom_MSE(r), tbl.Phantom_PSNR_dB(r), tbl.Phantom_SSIM(r), tbl.Phantom_CNR(r), ...
                tbl.Phantom_OvershootPct(r), tbl.Phantom_EdgeWidthPx(r));
        else
            fprintf(fid, '| %s | %s | %s | %.1f | %.6f | %.2f | %.4f | %.2f |\n', ...
                tbl.DoseLabel(r), snr_str, tbl.Filter(r), tbl.Cutoff(r), ...
                tbl.Phantom_MSE(r), tbl.Phantom_PSNR_dB(r), tbl.Phantom_SSIM(r), tbl.Phantom_CNR(r));
        end
    end

    if has_ct
        fprintf(fid, '\n## 2. Real LIDC-IDRI CT Slice (256x256)\n\n');
        if isfield(ct_meta, 'Filename')
            [~, fname, fext] = fileparts(ct_meta.Filename);
            fprintf(fid, 'Evaluated on slice `%s%s`.\n\n', fname, fext);
        end
        fprintf(fid, '| Dose (I0) | Sinogram SNR (dB) | Filter | Cutoff | MSE | PSNR (dB) | SSIM |\n');
        fprintf(fid, '|---|---:|---|---:|---:|---:|---:|\n');
        for r = 1:height(tbl)
            if isinf(tbl.CT_SinogramSNR_dB(r))
                snr_str = 'Inf';
            else
                snr_str = sprintf('%.2f', tbl.CT_SinogramSNR_dB(r));
            end
            fprintf(fid, '| %s | %s | %s | %.1f | %.6f | %.2f | %.4f |\n', ...
                tbl.DoseLabel(r), snr_str, tbl.Filter(r), tbl.Cutoff(r), ...
                tbl.CT_MSE(r), tbl.CT_PSNR_dB(r), tbl.CT_SSIM(r));
        end
    end
end

function plot_psnr_ssim_vs_dose(fig_path, tbl, photon_levels, filter_specs, has_ct)
    num_doses = numel(photon_levels);
    x_pos = 1:num_doses;
    x_labels = arrayfun(@format_dose_label, photon_levels, 'UniformOutput', false);

    line_styles = {'--', '-', '-', '-', '-', '-.'};
    markers = {'s', 'o', '^', 'd', 'v', 'p'};

    if has_ct
        fig = figure('Color', 'w', 'Position', [80, 80, 1280, 820], 'Visible', 'off');
        t = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    else
        fig = figure('Color', 'w', 'Position', [80, 80, 1280, 440], 'Visible', 'off');
        t = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    end

    ax1 = nexttile(t);
    plot_metric_curves(ax1, tbl, filter_specs, x_pos, x_labels, line_styles, markers, ...
        'Phantom_PSNR_dB', 'PSNR (dB)', 'Phantom: PSNR vs. Photon Count', 'southwest');

    ax2 = nexttile(t);
    plot_metric_curves(ax2, tbl, filter_specs, x_pos, x_labels, line_styles, markers, ...
        'Phantom_SSIM', 'SSIM', 'Phantom: SSIM vs. Photon Count', 'southwest');
    ylim(ax2, [0, 1]);

    if has_ct
        ax3 = nexttile(t);
        plot_metric_curves(ax3, tbl, filter_specs, x_pos, x_labels, line_styles, markers, ...
            'CT_PSNR_dB', 'PSNR (dB)', 'Real CT Slice: PSNR vs. Photon Count', 'southwest');

        ax4 = nexttile(t);
        plot_metric_curves(ax4, tbl, filter_specs, x_pos, x_labels, line_styles, markers, ...
            'CT_SSIM', 'SSIM', 'Real CT Slice: SSIM vs. Photon Count', 'southwest');
        ylim(ax4, [0, 1]);
    end

    sgtitle(t, 'EEE 495 - Module B: Week 9 Low-Dose FBP Performance vs. Photon Count (Student Project - Not for Diagnostic Use)', ...
        'Color', 'k', 'FontSize', 12, 'FontWeight', 'bold');

    exportgraphics(fig, fig_path, 'Resolution', 300, 'BackgroundColor', 'white');
    close(fig);
end

function plot_metric_curves(ax, tbl, filter_specs, x_pos, x_labels, line_styles, markers, col_name, y_lbl, title_str, leg_loc)
    hold(ax, 'on');
    num_filters = size(filter_specs, 1);
    for f_idx = 1:num_filters
        f_label = string(filter_specs{f_idx, 1});
        mask = (tbl.Filter == f_label);
        y_vals = tbl.(col_name)(mask);
        plot(ax, x_pos, y_vals, [line_styles{f_idx} markers{f_idx}], ...
            'LineWidth', 1.4, 'MarkerSize', 5, 'DisplayName', char(f_label));
    end
    grid(ax, 'on');
    ax.XColor = 'k';
    ax.YColor = 'k';
    xticks(ax, x_pos);
    xticklabels(ax, x_labels);
    xlabel(ax, 'Incident Photon Count I_0 (photons/ray)', 'Color', 'k');
    ylabel(ax, y_lbl, 'Color', 'k');
    title(ax, title_str, 'Color', 'k', 'FontSize', 10);
    legend(ax, 'Location', leg_loc, 'FontSize', 7);
end

function plot_noise_comparison_grid(fig_path, grid_recons, tbl, grid_doses, filter_specs)
    num_rows = numel(grid_doses);
    num_cols = size(filter_specs, 1);

    fig = figure('Color', 'w', 'Position', [40, 40, 1650, 860], 'Visible', 'off');
    t = tiledlayout(fig, num_rows, num_cols, 'TileSpacing', 'compact', 'Padding', 'compact');

    for r = 1:num_rows
        I0 = grid_doses(r);
        dose_lbl = format_dose_label(I0);

        for c = 1:num_cols
            f_label = string(filter_specs{c, 1});
            row_mask = (tbl.DoseLabel == string(dose_lbl)) & (tbl.Filter == f_label);
            psnr_val = tbl.Phantom_PSNR_dB(row_mask);
            ssim_val = tbl.Phantom_SSIM(row_mask);

            ax = nexttile(t);
            imagesc(ax, grid_recons{r, c}, [0, 1]);
            colormap(ax, gray);
            axis(ax, 'image', 'off');

            if r == 1
                title(ax, sprintf('%s\nI_0=%s | %.2f dB | SSIM %.3f', ...
                    char(f_label), dose_lbl, psnr_val, ssim_val), ...
                    'Color', 'k', 'FontSize', 8);
            else
                title(ax, sprintf('I_0=%s\n%.2f dB | SSIM %.3f', ...
                    dose_lbl, psnr_val, ssim_val), ...
                    'Color', 'k', 'FontSize', 8);
            end
        end
    end

    sgtitle(t, 'EEE 495 - Module B: Week 9 Low-Dose Reconstruction Grid Across Filters & Photon Counts (Student Project - Not for Diagnostic Use)', ...
        'Color', 'k', 'FontSize', 12, 'FontWeight', 'bold');

    exportgraphics(fig, fig_path, 'Resolution', 300, 'BackgroundColor', 'white');
    close(fig);
end

function assert_throws(fn, msg)
    did_throw = false;
    try
        fn();
    catch
        did_throw = true;
    end
    assert(did_throw, msg);
end

function dcm_path = pick_dicom_file(repo_root)
    % Search ModuleB/data, then the project-level data folder (one or two
    % levels up, so a nested ModuleB/ModuleB layout also works), then ModuleA/data.
    search_dirs = {fullfile(repo_root, 'data'), ...
                   fullfile(repo_root, '..', 'data'), ...
                   fullfile(repo_root, '..', '..', 'data'), ...
                   fullfile(repo_root, '..', 'ModuleA', 'data')};
    dcm_files = [];
    for k = 1:numel(search_dirs)
        if isfolder(search_dirs{k})
            dcm_files = dir(fullfile(search_dirs{k}, '**', '*.dcm'));
            if ~isempty(dcm_files)
                fprintf('[INFO] Using DICOM data from %s\n', search_dirs{k});
                break;
            end
        end
    end
    if isempty(dcm_files)
        dcm_path = '';
        return;
    end
    [~, sort_idx] = sort({dcm_files.name});
    dcm_files = dcm_files(sort_idx);
    mid_idx = round(numel(dcm_files) / 2);
    dcm_path = fullfile(dcm_files(mid_idx).folder, dcm_files(mid_idx).name);
end

function [tables_dir, figures_dir] = ensure_results_dirs(repo_root)
    tables_dir = fullfile(repo_root, 'results', 'tables');
    figures_dir = fullfile(repo_root, 'results', 'figures');
    if ~isfolder(tables_dir)
        mkdir(tables_dir);
    end
    if ~isfolder(figures_dir)
        mkdir(figures_dir);
    end
end
