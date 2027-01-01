% Build the SAR data matrix from per-position FMCW captures.
%
% Reads one .dat capture per antenna position along the synthetic aperture,
% coherently averages the chirps within each capture into a single range
% profile, and assembles them into the sif matrix consumed by
% rma_image_formation.
%
% Adapted from the MIT IAP 2011 radar course (G. L. Charvat) for USRP
% captures; see README.md for what changed.

clear; close all;

%% Configuration ---------------------------------------------------------
data_dir    = fullfile('..', 'data', 'sar');  % one NN.dat per position
n_positions = 20;
delta_x     = 0.04;    % (m) spacing between antenna positions
Rs          = 24.18;   % (m) range to scene centre, from estimate_scene_range.m

%% Radar parameters ------------------------------------------------------
c      = 3E8;
FS     = 48000;        % (Hz) capture sample rate
fstart = 2400E6;
fstop  = 2500E6;
B      = fstop - fstart;
fc     = (fstart + fstop) / 2;

% Chirp period in samples, measured by chirp_focus_diagnostic.m. Held fixed
% rather than re-estimated per position so every range profile lands on the
% same fast-time grid.
chirp_samples = 212;
Tp            = chirp_samples / FS;

%% Load and condition each aperture position -----------------------------
% The Hilbert step below keeps only the upper half of each transform, so a
% chirp_samples-long profile yields half as many range bins.
n_range_bins = chirp_samples - floor(chirp_samples / 2);

fprintf('Processing %d positions, Tp = %.2f ms, %d range bins\n', ...
        n_positions, Tp * 1e3, n_range_bins);
sif = zeros(n_positions, n_range_bins);

for jj = 1:n_positions
    filename = fullfile(data_dir, sprintf('%02d.dat', jj));
    if ~exist(filename, 'file')
        fprintf('  [WARN] %s not found, leaving position %d empty\n', filename, jj);
        continue;
    end

    fid = fopen(filename, 'rb');
    raw = fread(fid, Inf, 'float32');
    fclose(fid);

    % GNU Radio writes interleaved float32; the LFRX daughterboard is
    % real-valued, so only the I stream carries signal.
    segment = raw(1:2:end);
    fprintf('  Position %2d of %d: %d samples\n', jj, n_positions, length(segment));

    % Coherent average over every whole chirp in the capture. Averaging in
    % phase raises the target return while uncorrelated noise averages down.
    n_chirps = floor(length(segment) / chirp_samples);
    profile  = zeros(chirp_samples, 1);
    for kk = 1:n_chirps
        first = (kk - 1) * chirp_samples + 1;
        profile = profile + segment(first:first + chirp_samples - 1);
    end
    profile = profile / n_chirps;
    profile = profile - mean(profile);

    % Hilbert transform: recover the analytic signal so the range FFT
    % resolves positive ranges only, instead of a mirrored spectrum.
    q = ifft(profile);
    sif(jj, :) = fft(q(floor(length(q) / 2) + 1:end));
end

sif(isnan(sif)) = 1E-30;
fprintf('\nsif matrix: %d x %d\n', size(sif, 1), size(sif, 2));

%% Coherent background subtraction ---------------------------------------
% Retained exactly as written in the MIT original: mean(sif,1) is recomputed
% each pass against the partially updated matrix, so this is a running
% subtraction rather than a single-shot one. Changing it changes the image.
for ii = 1:size(sif, 1)
    sif(ii, :) = sif(ii, :) - mean(sif, 1);
end

%% Wavenumber and aperture geometry --------------------------------------
L  = delta_x * size(sif, 1);          % (m) total aperture length
Xa = linspace(-L/2, L/2, size(sif, 1));   % cross-range position per capture

% Range wavenumber across the sweep. kstart/kstop bound the Stolt
% interpolation grid and are just the endpoints of Kr.
Kr     = linspace((4*pi/c)*(fc - B/2), (4*pi/c)*(fc + B/2), size(sif, 2));
kstart = Kr(1);
kstop  = Kr(end);

fprintf('Rs = %.2f m, Kr = %.4f to %.4f\n', Rs, kstart, kstop);

save('sif.mat', 'sif', 'delta_x', 'Rs', 'Kr', 'Xa', 'kstart', 'kstop');
rma_image_formation;
