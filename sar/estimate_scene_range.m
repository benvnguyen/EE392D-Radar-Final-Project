% Estimate Rs, the range from the aperture to the scene centre.
%
% Averages the range profile across every aperture position and reports the
% dominant return. rma_image_formation.m focuses on scatterers at Rs, so a
% wrong value here defocuses the whole image.

clear; close all;

%% Configuration ---------------------------------------------------------
data_dir     = fullfile('..', 'data', 'sar');
search_range = [10, 60];   % (m) window to look for the scene in

%% Radar parameters ------------------------------------------------------
c         = 3E8;
FS        = 48000;
B         = 100E6;
Tp        = 3.40E-3;        % (s) chirp period from chirp_focus_diagnostic.m
N         = round(Tp * FS);
REAL_CORR = 2.0;            % LFRX real-sample correction, see fmcw/radar/config.py

% Chirp alignment search bounds, +/-30% around the nominal period.
period_min = round(N * 0.70);
period_max = round(N * 1.30);
n_ref      = 3 * N;         % reference length for the autocorrelation

%% Average the range profile over every position -------------------------
files = dir(fullfile(data_dir, '*.dat'));
fprintf('Found %d .dat files\n', length(files));

avg_profile = [];
n_used      = 0;

for jj = 1:length(files)
    filename = fullfile(data_dir, files(jj).name);

    fid = fopen(filename, 'rb');
    raw = fread(fid, Inf, 'float32');
    fclose(fid);
    segment = raw(1:2:end);

    if length(segment) < n_ref + period_max
        fprintf('  [WARN] %s too short, skipping\n', files(jj).name);
        continue;
    end

    % The free-running XR-2206 drifts, so recover the actual chirp period
    % per capture by autocorrelating against the opening reference block.
    ref        = segment(1:n_ref);
    xcorr_vals = zeros(period_max, 1);
    for lag = period_min:period_max
        xcorr_vals(lag) = abs(dot(ref, segment(lag+1:lag+n_ref))) / n_ref;
    end
    [~, period] = max(xcorr_vals);

    n_chirps = floor((length(segment) - n_ref) / period);
    profile  = zeros(N, 1);
    for kk = 1:n_chirps
        first = round((kk - 1) * period) + 1;
        if first + N - 1 <= length(segment)
            profile = profile + segment(first:first + N - 1);
        end
    end
    profile = profile / n_chirps;

    q  = ifft(profile);
    rp = abs(fft(q(floor(length(q)/2) + 1:end)));

    if isempty(avg_profile)
        avg_profile = rp;
    else
        n = min(length(avg_profile), length(rp));
        avg_profile = avg_profile(1:n) + rp(1:n);
    end
    n_used = n_used + 1;
    fprintf('  %s: period %d samples, %d chirps\n', files(jj).name, period, n_chirps);
end

avg_profile = avg_profile / n_used;

%% Locate the dominant return --------------------------------------------
beat_freqs = linspace(0, FS/2, length(avg_profile));
ranges     = (beat_freqs * c * Tp * REAL_CORR) / (2 * B);

in_window     = (ranges >= search_range(1)) & (ranges <= search_range(2));
[~, peak]     = max(avg_profile(in_window));
window_ranges = ranges(in_window);
Rs            = window_ranges(peak);

fprintf('\nEstimated Rs = %.2f m (%.1f ft)\n', Rs, Rs / 0.3048);
fprintf('Set this in sar_preprocess.m\n');

%% Plot ------------------------------------------------------------------
figure('Color', 'k', 'Position', [100 100 1000 500]);
ax = axes;
plot(ranges, 20*log10(avg_profile + 1e-12), 'Color', [0.3 0.8 1.0], 'LineWidth', 1.5);
hold on;
xline(Rs, 'y--', 'LineWidth', 2, ...
      'Label', sprintf('Rs = %.1f m', Rs), 'LabelColor', 'y');
set(ax, 'Color', 'k', 'XColor', 'w', 'YColor', 'w', 'GridColor', [0.3 0.3 0.3]);
xlabel('Range (m)', 'Color', 'w', 'FontSize', 12);
ylabel('Power (dB)', 'Color', 'w', 'FontSize', 12);
title('Averaged Range Profile - Dominant Peak Sets Rs', 'Color', 'w', 'FontSize', 13);
xlim([0 80]);
grid on;
