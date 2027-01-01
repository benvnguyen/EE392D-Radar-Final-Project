% Sweep chirp period against signal orientation to find the sharpest focus.
%
% The XR-2206 modulator runs free, so its exact chirp period is not known a
% priori, and the LFRX capture can present the chirp inverted or on the Q
% channel depending on wiring. This grid-searches both and scores each
% combination by peak-to-median SNR at a known target range. Read the best
% Tp off the plot and set it in sar_preprocess.m.

clear; close all;

%% Configuration ---------------------------------------------------------
capture   = fullfile('..', 'data', 'sar', '01.dat');
Rs_target = 15.47;    % (m) measured distance to the calibration target

%% Radar parameters ------------------------------------------------------
c         = 3E8;
FS        = 48000;
B         = 100E6;
REAL_CORR = 2.0;

%% Load ------------------------------------------------------------------
fid = fopen(capture, 'rb');
raw = fread(fid, Inf, 'float32');
fclose(fid);
I_raw = raw(1:2:end);
Q_raw = raw(2:2:end);
fprintf('Loaded %d samples (%.1f s)\n', length(I_raw), length(I_raw) / FS);

% The LFRX writes signal on I; Q is captured for completeness. Sign and
% channel are both tried because either can flip depending on wiring.
signals    = {I_raw, -I_raw, Q_raw, -Q_raw};
sig_labels = {'I channel', 'I inverted', 'Q channel', 'Q inverted'};

Tp_values = [4.00E-3, 3.50E-3, 3.40E-3, 3.33E-3];
Tp_labels = {'4.00ms / 250Hz', '3.50ms / 286Hz', ...
             '3.40ms / 294Hz', '3.33ms / 300Hz'};

%% Grid search -----------------------------------------------------------
figure('Position', [50 50 1600 900], 'Color', 'k');
sgtitle('Range profile: rows = signal orientation, cols = chirp period', ...
        'Color', 'w', 'FontSize', 12);

best = struct('snr', -Inf, 'tp', 0, 'sig', 0);

for ss = 1:length(signals)
    segment = signals{ss};

    for pp = 1:length(Tp_values)
        Tp = Tp_values(pp);
        N  = round(Tp * FS);

        period_min = round(N * 0.70);
        period_max = round(N * 1.30);
        n_ref      = 3 * N;

        if length(segment) < n_ref + period_max
            continue;
        end

        % Recover the true chirp period by autocorrelating against the
        % opening reference block.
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

        q     = ifft(profile);
        rp_db = 20*log10(abs(fft(q(floor(length(q)/2) + 1:end))) + 1e-12);

        n_bins     = length(rp_db);
        beat_freqs = linspace(0, FS/2, n_bins);
        ranges     = (beat_freqs * c * Tp * REAL_CORR) / (2 * B);

        % Score: peak within a few bins of the target, over the profile median.
        [~, target_bin] = min(abs(ranges - Rs_target));
        window = max(1, target_bin-3):min(n_bins, target_bin+3);
        snr    = max(rp_db(window)) - median(rp_db);

        if snr > best.snr
            best = struct('snr', snr, 'tp', pp, 'sig', ss);
        end

        ax = subplot(length(signals), length(Tp_values), ...
                     (ss-1)*length(Tp_values) + pp);
        plot(ranges, rp_db, 'Color', [0.3 0.8 1.0], 'LineWidth', 0.8);
        hold on;
        xline(Rs_target, 'r--', 'LineWidth', 1.5);
        set(ax, 'Color', 'k', 'XColor', 'w', 'YColor', 'w', ...
            'GridColor', [0.3 0.3 0.3]);
        xlabel('Range (m)', 'Color', 'w', 'FontSize', 7);
        if ss == 1, title(Tp_labels{pp}, 'Color', 'w', 'FontSize', 9); end
        if pp == 1
            ylabel(sig_labels{ss}, 'Color', 'y', 'FontSize', 8);
        else
            ylabel('dB', 'Color', 'w', 'FontSize', 7);
        end
        xlim([0 40]);
        grid on;
        text(0.98, 0.95, sprintf('SNR %.1f dB', snr), 'Units', 'normalized', ...
             'HorizontalAlignment', 'right', 'Color', 'y', 'FontSize', 7, ...
             'Parent', ax);
    end
end

fprintf('Best: %s at %s (SNR %.1f dB at %.2f m)\n', ...
        sig_labels{best.sig}, Tp_labels{best.tp}, best.snr, Rs_target);
