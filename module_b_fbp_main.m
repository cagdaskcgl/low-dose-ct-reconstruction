%% ========================================================================
%  LOW-DOSE COMPUTED TOMOGRAPHY: RECONSTRUCTION & DOSE-QUALITY PIPELINE
%  Course: EEE 495 Senior Design Project I (Module B Main Script)
%  Disclaimer: This work is not a medical device and may not be used for diagnosis.
% =========================================================================

clear; clc; close all;

%% 1. CONFIGURATION & PARAMETERS
cfg.N = 256;                        % Image grid size (256x256)
cfg.theta = 0:1:179;                % Projection angles (180 views, 1-deg step)
cfg.dose_levels = [1e6, 1e5, 1e4, 1e3]; % Photon counts (I0: High -> Ultra-Low Dose)
cfg.filters = {'ram-lak', 'shepp-logan', 'cosine', 'hann'};
cfg.cutoff = 1.0;                   % Normalized cutoff frequency (0 to 1)
cfg.results_dir = 'results_module_b';

if ~exist(cfg.results_dir, 'dir')
    mkdir(cfg.results_dir);
end

fprintf('[INFO] Starting CT Reconstruction Pipeline (N=%d, Views=%d)...\n', ...
    cfg.N, length(cfg.theta));

%% 2. PHANTOM GENERATION & FORWARD PROJECTION (NOISELESS BASELINE)
if exist('shepp_logan_phantom_custom', 'file') == 2
    P_gt = shepp_logan_phantom_custom(cfg.N);
else
    P_gt = phantom('Modified Shepp-Logan', cfg.N);
end

[sino_clean, ~] = radon(P_gt, cfg.theta);

%% 3. VALIDATE CUSTOM RAM-LAK VS BUILT-IN IRADON (WEEK 7 GATE)
recon_custom_clean = custom_fbp(sino_clean, cfg.theta, cfg.N, 'ram-lak', 1.0);
recon_builtin_clean = iradon(sino_clean, cfg.theta, 'linear', 'Ram-Lak', 1.0, cfg.N);
gate_mse = mean((recon_custom_clean(:) - recon_builtin_clean(:)).^2);
fprintf('[GATE CHECK] Custom Ram-Lak vs Built-in iradon MSE: %.6e\n', gate_mse);

%% 4. DOSE SWEEP & FILTER COMPARISON LOOP
results_table = [];
row_idx = 1;

[X, Y] = meshgrid(1:cfg.N, 1:cfg.N);
roi_signal_mask = ((X - 128).^2 + (Y - 165).^2) <= 10^2;
roi_bg_mask     = ((X - 128).^2 + (Y - 128).^2) <= 15^2;

for d_idx = 1:length(cfg.dose_levels)
    I0 = cfg.dose_levels(d_idx);
    sino_noisy = add_poisson_noise(sino_clean, I0);
    
    for f_idx = 1:length(cfg.filters)
        filt_name = cfg.filters{f_idx};
        
        tic;
        recon_img = custom_fbp(sino_noisy, cfg.theta, cfg.N, filt_name, cfg.cutoff);
        recon_time = toc;
        
        recon_img = max(recon_img, 0);
        
        [psnr_val, ssim_val, cnr_val] = compute_ct_metrics(P_gt, recon_img, ...
            roi_signal_mask, roi_bg_mask);
        
        mat_filename = sprintf('%s/recon_%s_I0_%.0e.mat', cfg.results_dir, filt_name, I0);
        save(mat_filename, 'recon_img', 'I0', 'filt_name', 'psnr_val', 'ssim_val', 'cnr_val');
        
        results_table(row_idx).PhotonCount_I0 = I0;
        results_table(row_idx).Filter = string(filt_name);
        results_table(row_idx).PSNR_dB = round(psnr_val, 3);
        results_table(row_idx).SSIM = round(ssim_val, 4);
        results_table(row_idx).CNR = round(cnr_val, 3);
        results_table(row_idx).Time_sec = round(recon_time, 4);
        row_idx = row_idx + 1;
    end
end

%% 5. EXPORT NUMERICAL RESULTS & DIAGNOSTIC PLOTS
T = struct2table(results_table);
disp(T);
writetable(T, fullfile(cfg.results_dir, 'module_b_metrics.csv'));

plot_filter_comparison(P_gt, cfg.results_dir, 1e4, cfg.filters);
fprintf('[SUCCESS] Pipeline complete. Outputs saved to ./%s/\n', cfg.results_dir);

%% ========================================================================
%  LOCAL FUNCTIONS
%  ========================================================================

function sino_noisy = add_poisson_noise(sino_clean, I0)
    scale_factor = 0.02; 
    attenuation = sino_clean * scale_factor;
    expected_photons = I0 .* exp(-attenuation);
    
    if exist('poissrnd', 'file') == 2
        measured_photons = poissrnd(expected_photons);
    else
        measured_photons = max(1, round(expected_photons + sqrt(expected_photons) .* randn(size(expected_photons))));
    end
    
    measured_photons = max(measured_photons, 1);
    sino_noisy = -log(measured_photons ./ I0) ./ scale_factor;
end

function recon = custom_fbp(sino, theta, N, filter_type, cutoff)
    [num_detectors, num_angles] = size(sino);
    n_fft = 2^nextpow2(2 * num_detectors);
    freqs = linspace(0, 1, n_fft/2 + 1)';
    H = freqs;
    
    w = pi * freqs / cutoff;
    switch lower(filter_type)
        case 'ram-lak'
            % Pure ramp
        case 'shepp-logan'
            sinc_term = sin(w/2) ./ (w/2 + eps);
            sinc_term(1) = 1;
            H = H .* sinc_term;
        case 'cosine'
            H = H .* cos(w/2);
        case 'hann'
            H = H .* 0.5 .* (1 + cos(w));
        otherwise
            error('Unsupported filter type: %s', filter_type);
    end
    
    H(freqs > cutoff) = 0;
    H_full = [H; H(end-1:-1:2)];
    
    sino_padded = zeros(n_fft, num_angles);
    sino_padded(1:num_detectors, :) = sino;
    
    SINO_FFT = fft(sino_padded, [], 1);
    FILTERED_FFT = SINO_FFT .* H_full;
    sino_filtered = real(ifft(FILTERED_FFT, [], 1));
    sino_filtered = sino_filtered(1:num_detectors, :);
    
    recon = iradon(sino_filtered, theta, 'linear', 'none', 1.0, N);
end

function [psnr_val, ssim_val, cnr_val] = compute_ct_metrics(gt, recon, sig_mask, bg_mask)
    peak_val = max(gt(:));
    mse = mean((gt(:) - recon(:)).^2);
    psnr_val = 10 * log10(peak_val^2 / (mse + eps));
    
    if exist('ssim', 'file') == 2
        ssim_val = ssim(recon, gt);
    else
        ssim_val = corr2(gt, recon);
    end
    
    mu_sig = mean(recon(sig_mask));
    mu_bg  = mean(recon(bg_mask));
    std_bg = std(recon(bg_mask));
    cnr_val = abs(mu_sig - mu_bg) / (std_bg + eps);
end

function plot_filter_comparison(P_gt, results_dir, target_I0, filters)
    fig = figure('Color', [0.1 0.1 0.12], 'Position', [100, 100, 1200, 550]);
    tiledlayout(2, 5, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    nexttile(1);
    imagesc(P_gt, [0 1]); colormap gray; axis image off;
    title('Ground Truth', 'Color', 'w', 'FontSize', 10);
    
    nexttile(6);
    mid_row = round(size(P_gt, 1)/2);
    plot(P_gt(mid_row, :), 'w--', 'LineWidth', 1.5); hold on;
    set(gca, 'Color', [0.15 0.15 0.18], 'XColor', 'w', 'YColor', 'w');
    title('Mid-Row Intensity Profile', 'Color', 'w', 'FontSize', 10);
    grid on;
    
    colors = {'#FF5555', '#50FA7B', '#8BE9FD', '#FFB86C'};
    
    for i = 1:length(filters)
        fname = filters{i};
        data = load(sprintf('%s/recon_%s_I0_%.0e.mat', results_dir, fname, target_I0));
        
        nexttile(i + 1);
        imagesc(data.recon_img, [0 1]); colormap gray; axis image off;
        title(sprintf('%s\nPSNR: %.1f dB | SSIM: %.2f', upper(fname), data.psnr_val, data.ssim_val), ...
            'Color', 'w', 'FontSize', 9);
        
        nexttile(i + 6);
        err_map = abs(P_gt - data.recon_img);
        imagesc(err_map, [0 0.25]); colormap(gca, hot); axis image off;
        title(sprintf('Error Map (CNR: %.2f)', data.cnr_val), 'Color', 'w', 'FontSize', 9);
        
        nexttile(6);
        plot(data.recon_img(mid_row, :), 'Color', colors{i}, 'LineWidth', 1.1);
    end
    
    sgtitle(sprintf('Filter Comparison at Low Dose (I_0 = %.0e photons)', target_I0), ...
        'Color', 'w', 'FontSize', 13, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(results_dir, sprintf('comparison_I0_%.0e.png', target_I0)), 'Resolution', 300);
end