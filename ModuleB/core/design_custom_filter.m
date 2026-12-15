function [H, freq] = design_custom_filter(num_fft, filter_name, cutoff)
%DESIGN_CUSTOM_FILTER Designs a 1D parallel-beam FBP reconstruction filter from scratch.
%
% Team-written band-limited Ram-Lak impulse response (Kak & Slaney /
% Bracewell) in standard FFT order, followed by windowing and cutoff.
    if nargin < 2 || isempty(filter_name)
        filter_name = 'ram-lak';
    end
    if nargin < 3 || isempty(cutoff)
        cutoff = 1.0;
    end

    validateattributes(num_fft, {'numeric'}, ...
        {'scalar', 'integer', 'positive', 'finite', 'real'}, ...
        mfilename, 'num_fft', 1);
    num_fft = double(num_fft);
    if mod(num_fft, 2) ~= 0
        error('design_custom_filter:OddFFTLength', ...
            'num_fft must be an even positive integer (received %g).', num_fft);
    end

    filter_name = validatestring(char(filter_name), ...
        {'ram-lak', 'shepp-logan', 'cosine', 'hann'}, ...
        mfilename, 'filter_name', 2);

    validateattributes(cutoff, {'numeric'}, ...
        {'scalar', 'real', 'finite', '>', 0, '<=', 1}, ...
        mfilename, 'cutoff', 3);
    cutoff = double(cutoff);

    n = -(num_fft / 2):(num_fft / 2 - 1);
    h = zeros(size(n));
    h(n == 0) = 1 / 4;
    is_odd = (mod(n, 2) ~= 0);
    h(is_odd) = -1 ./ (pi * n(is_odd)).^2;

    H_ramp = 2 * real(fft(ifftshift(h(:))));
    freq = [0:(num_fft / 2), (num_fft / 2 - 1):-1:1]' / (num_fft / 2);

    switch filter_name
        case 'ram-lak'
            win = ones(num_fft, 1);
        case 'shepp-logan'
            win = ones(num_fft, 1);
            nz = (freq ~= 0);
            arg = pi * freq(nz) / (2 * cutoff);
            win(nz) = sin(arg) ./ arg;
        case 'cosine'
            win = cos(pi * freq / (2 * cutoff));
        case 'hann'
            win = 0.5 * (1 + cos(pi * freq / cutoff));
    end

    H = H_ramp .* win;
    H(freq > cutoff) = 0;
end
