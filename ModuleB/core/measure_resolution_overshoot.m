function res = measure_resolution_overshoot(recon, ref)
%MEASURE_RESOLUTION_OVERSHOOT Measures spatial resolution and edge ringing on a 2D CT image.
%
% Extracts the left outer-to-skull rising edge on the centre row, then
% computes 10-90% edge width, 10x-oversampled LSF FWHM, MTF50 and the
% overshoot/undershoot percentages relative to the reference step height.

    validateattributes(recon, {'numeric'}, {'2d', 'real', 'finite', 'nonempty'}, ...
        mfilename, 'recon', 1);
    validateattributes(ref, {'numeric'}, {'2d', 'real', 'finite', 'nonempty', 'size', size(recon)}, ...
        mfilename, 'ref', 2);

    recon = double(recon);
    ref = double(ref);
    [num_rows, num_cols] = size(ref);

    row_idx = round(num_rows / 2);
    ref_row = ref(row_idx, :);
    rec_row = recon(row_idx, :);

    left_limit = max(2, min(num_cols, round(num_cols / 3)));
    dref = diff(ref_row(1:left_limit));
    [~, edge_col] = max(dref);

    pre_start = max(1, edge_col - 15);
    step_low = median(ref_row(pre_start:edge_col));

    look_end = min(left_limit, edge_col + 15);
    ref_after = ref_row((edge_col + 1):look_end);
    [step_high, rel_peak_ref] = max(ref_after);
    step_height = step_high - step_low;
    if step_height <= 0
        error('measure_resolution_overshoot:InvalidEdge', ...
            'No positive rising edge found on row %d of reference image.', row_idx);
    end

    high_mask = ref_after >= (step_low + 0.90 * step_height);
    last_high_rel = find(high_mask, 1, 'last');
    if isempty(last_high_rel)
        last_high_rel = rel_peak_ref;
    end
    skull_peak_col = edge_col + last_high_rel;

    win_end = min(num_cols, skull_peak_col + 8);
    EdgeCols = 1:win_end;
    EdgeProfile_recon = rec_row(EdgeCols);
    EdgeProfile_ref = ref_row(EdgeCols);

    trans_start = max(1, edge_col - 12);
    trans_end = min(num_cols, skull_peak_col + 4);
    edge_window = rec_row(trans_start:trans_end);
    Overshoot_pct = 100 * max(0, max(edge_window) - step_high) / step_height;
    Undershoot_pct = 100 * max(0, step_low - min(edge_window)) / step_height;

    peak_search_start = max(1, edge_col);
    peak_search_end = min(num_cols, skull_peak_col + 2);
    [plateau_val, rel_rec_peak] = max(rec_row(peak_search_start:peak_search_end));
    rec_peak_col = peak_search_start + rel_rec_peak - 1;

    esf_start = max(1, edge_col - 10);
    esf_cols = esf_start:rec_peak_col;
    esf_raw = rec_row(esf_cols);

    base_cols = max(1, edge_col - 15):max(1, edge_col - 4);
    if isempty(base_cols)
        base_val = esf_raw(1);
    else
        base_val = median(rec_row(base_cols));
    end

    esf_span = plateau_val - base_val;
    if esf_span <= 0
        esf_span = step_height;
    end
    esf_norm = (esf_raw - base_val) / esf_span;

    rise_start_idx = 1;
    for k = numel(esf_norm):-1:2
        if esf_norm(k - 1) > esf_norm(k) && esf_norm(k) < 0.10
            rise_start_idx = k;
            break;
        end
    end
    rise_cols = esf_cols(rise_start_idx:end);
    rise_norm = esf_norm(rise_start_idx:end);

    x10 = find_first_crossing(rise_cols, rise_norm, 0.10);
    x90 = find_first_crossing(rise_cols, rise_norm, 0.90);
    if isnan(x10) || isnan(x90) || x90 < x10
        EdgeWidth10_90_px = NaN;
    else
        EdgeWidth10_90_px = x90 - x10;
    end

    oversample = 10;
    dx = 1 / oversample;
    if numel(esf_cols) < 2
        LSF = 0;
        LSF_FWHM_px = NaN;
    else
        x_over = esf_cols(1):dx:esf_cols(end);
        esf_interp = interp1(esf_cols, esf_raw, x_over, 'pchip');
        LSF = diff(esf_interp) / dx;
        x_lsf = x_over(1:end - 1) + dx / 2;

        [lsf_peak, peak_idx] = max(LSF);
        if lsf_peak <= 0 || numel(LSF) < 3
            LSF_FWHM_px = NaN;
        else
            half_max = 0.5 * lsf_peak;
            x_left = x_lsf(1);
            for k = peak_idx:-1:2
                if LSF(k - 1) <= half_max && LSF(k) >= half_max
                    denom = LSF(k) - LSF(k - 1);
                    frac = (half_max - LSF(k - 1)) / max(denom, eps);
                    x_left = x_lsf(k - 1) + frac * (x_lsf(k) - x_lsf(k - 1));
                    break;
                end
            end

            x_right = x_lsf(end);
            for k = peak_idx:(numel(LSF) - 1)
                if LSF(k) >= half_max && LSF(k + 1) <= half_max
                    denom = LSF(k) - LSF(k + 1);
                    frac = (LSF(k) - half_max) / max(denom, eps);
                    x_right = x_lsf(k) + frac * (x_lsf(k + 1) - x_lsf(k));
                    break;
                end
            end
            LSF_FWHM_px = x_right - x_left;
        end
    end

    lsf_sum = sum(LSF);
    if lsf_sum <= 0
        lsf_pos = max(LSF, 0);
        lsf_norm = lsf_pos / max(sum(lsf_pos), eps);
    else
        lsf_norm = LSF / lsf_sum;
    end

    N_fft = max(2048, 2^nextpow2(8 * numel(lsf_norm)));
    mtf_full = abs(fft(lsf_norm, N_fft));
    mtf_full = mtf_full / max(mtf_full(1), eps);
    freq_full = (0:(N_fft - 1)) * (oversample / N_fft);

    keep_mask = freq_full <= (1.0 + 1e-12);
    FreqAxis = freq_full(keep_mask);
    MTF = mtf_full(keep_mask);

    MTF50_cyc_per_px = NaN;
    for k = 1:(numel(MTF) - 1)
        if MTF(k) >= 0.5 && MTF(k + 1) < 0.5
            denom = MTF(k) - MTF(k + 1);
            frac = (MTF(k) - 0.5) / max(denom, eps);
            MTF50_cyc_per_px = FreqAxis(k) + frac * (FreqAxis(k + 1) - FreqAxis(k));
            break;
        end
    end

    res = struct( ...
        'EdgeWidth10_90_px', EdgeWidth10_90_px, ...
        'LSF_FWHM_px', LSF_FWHM_px, ...
        'MTF50_cyc_per_px', MTF50_cyc_per_px, ...
        'Overshoot_pct', Overshoot_pct, ...
        'Undershoot_pct', Undershoot_pct, ...
        'EdgeProfile_recon', EdgeProfile_recon(:).', ...
        'EdgeProfile_ref', EdgeProfile_ref(:).', ...
        'EdgeCols', EdgeCols(:).', ...
        'LSF', LSF(:).', ...
        'FreqAxis', FreqAxis(:).', ...
        'MTF', MTF(:).');
end
