function R = run_A_to_B(folder,measurement,showPlot)
% Module A W01-12 -> Module B. Run without arguments for a folder picker.
% R=run_A_to_B('example_octave','CT01_v45_I1000.mat');
% R=run_A_to_B('example_octave','phantom_v180_I10000.mat');
% R=run_A_to_B('example_octave','CT_02.mat',false);
% Student project only. Not for diagnosis. No files are changed.
if nargin<1 || isempty(folder)
    folder=uigetdir(pwd,'Module A: run_... veya example_octave klasorunu secin');
    if isequal(folder,0), R=[]; return; end
end
if nargin<2 || isempty(measurement), measurement='CT01_v180_I10000.mat'; end
if nargin<3, showPlot=true; end
measurement=char(measurement);
if strncmp(measurement,'phantom_',8)
    ref='gate.mat';
elseif strncmp(measurement,'CT01_',5)
    ref='CT_01.mat';
elseif strcmp(measurement,'gate.mat') || ~isempty(regexp(measurement,'^CT_[0-9][0-9]\.mat$','once'))
    ref=measurement;
else
    error('Select a Module A phantom, CT01 variant, gate.mat or CT_XX.mat');
end
if ~exist(fullfile(folder,measurement),'file') || ~exist(fullfile(folder,ref),'file')
    error('Choose the output folder containing both %s and %s.',measurement,ref);
end
Q=load(fullfile(folder,measurement),'S'); S=Q.S;
D=load(fullfile(folder,ref),'S','mu');
assert(isequal(size(D.mu),[S.N S.N]) && S.dx>0 && S.dx==D.S.dx,'Image geometry mismatch');
assert(isequal(size(S.p),[numel(S.xp),numel(S.theta)]) && all(isfinite(S.p(:))),'Invalid sinogram');
[ok,idx]=ismember(S.theta,D.S.theta);
assert(all(ok) && isequal(S.xp,D.S.xp) && isequal(S.clean,D.S.clean(:,idx)),'Reference does not match the selected measurement');
% Physical integral -> pixel sum. No additional noise or mu_scale.
P=S.p/S.dx;
filters={'ram-lak','shepp-logan','cosine','hann'};
R.measurement=measurement; R.reference=ref; R.mu=D.mu; R.filters=filters;
R.theta=S.theta; R.I0=S.I0; R.dx=S.dx; R.seed=S.seed;
R.images=zeros(S.N,S.N,4); R.rmse=zeros(1,4);
fprintf('%s | N=%d | views=%d | I0=%g | dx=%g mm\n',measurement,S.N,numel(S.theta),S.I0,S.dx);
for k=1:4
    X=reconstruct_fbp_custom(P,S.theta,filters{k},1,S.N);
    assert(isequal(size(X),size(D.mu)) && all(isfinite(X(:))),'Invalid FBP output');
    R.images(:,:,k)=X;
    R.rmse(k)=sqrt(mean((X(:)-D.mu(:)).^2));
    fprintf('%s RMSE = %.6g mm^-1\n',filters{k},R.rmse(k));
end
if showPlot
    figure('Name','Module A to B | Student project - not for diagnosis');
    lim=[0 max(D.mu(:))];
    subplot(2,3,1); imagesc(D.mu,lim); axis image off; title('A | Reference');
    subplot(2,3,2); imagesc(S.theta,S.s_mm,S.p); axis xy;
    xlabel('Angle (deg)'); ylabel('Detector (mm)'); title(sprintf('A | I_0 = %g',S.I0));
    for k=1:4
        subplot(2,3,k+2); imagesc(R.images(:,:,k),lim); axis image off;
        title(sprintf('B | %s | RMSE %.3g',filters{k},R.rmse(k)));
    end
    colormap gray
end
end

% Module B local functions copied from CT_modules_Consolidated.m
% Git snapshot 944e520d13c18bcaac1026d2f3e72468b23d1bfc. Keep in sync with B.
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

function [recon, filt_sino] = reconstruct_fbp_custom(sinogram, theta, filter_name, cutoff, output_size)
%RECONSTRUCT_FBP_CUSTOM Reconstructs a 2D image using custom FFT-filtered backprojection.
%
% Each projection is filtered with the team's from-scratch filter, then
% backprojected with iradon(...,'none'), which retains the standard
% pi / (2*numel(theta)) scaling.

    if nargin < 3 || isempty(filter_name)
        filter_name = 'ram-lak';
    end
    if nargin < 4 || isempty(cutoff)
        cutoff = 1.0;
    end
    if nargin < 5
        output_size = [];
    end

    validateattributes(sinogram, {'numeric'}, {'2d', 'real', 'finite', 'nonempty'}, ...
        mfilename, 'sinogram', 1);
    validateattributes(theta, {'numeric'}, {'vector', 'real', 'finite', 'nonempty'}, ...
        mfilename, 'theta', 2);

    sinogram = double(sinogram);
    theta = double(theta(:)');

    [num_det, num_angles] = size(sinogram);
    if numel(theta) ~= num_angles
        error('reconstruct_fbp_custom:AngleMismatch', ...
            'Length of theta (%d) must match number of sinogram columns (%d).', ...
            numel(theta), num_angles);
    end

    if ~isempty(output_size)
        validateattributes(output_size, {'numeric'}, ...
            {'scalar', 'integer', 'positive', 'finite', 'real'}, ...
            mfilename, 'output_size', 5);
        output_size = double(output_size);
    end

    N_fft = max(64, 2^nextpow2(2 * num_det));
    [H, ~] = design_custom_filter(N_fft, filter_name, cutoff);

    sino_padded = zeros(N_fft, num_angles);
    sino_padded(1:num_det, :) = sinogram;

    sino_fft = fft(sino_padded, N_fft, 1);
    filt_padded = real(ifft(sino_fft .* H, N_fft, 1));
    filt_sino = filt_padded(1:num_det, :);

    if isempty(output_size)
        recon = iradon(filt_sino, theta, 'linear', 'none');
    else
        recon = iradon(filt_sino, theta, 'linear', 'none', 1.0, output_size);
    end
end
