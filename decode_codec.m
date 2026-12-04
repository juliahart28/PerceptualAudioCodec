%% RUN_EXPERIMENTS Generates all 18 outputs, metrics table, and masking plot.
clear; clc;

clips    = {'speech', 'harpsichord', 'castanets'};  % Hold out castanets until PAM is locked
modes    = {'baseline', 'improved'};
bitrates = [64, 96, 128];

if ~exist('outputs', 'dir'), mkdir('outputs'); end

fprintf('%-12s %-10s %6s %8s %8s %7s %8s %8s %9s\n', ...
    'Clip', 'PAM', 'Tgt', 'Bytes', 'ActKb/s', 'Ratio', 'SNR(dB)', 'SegSNR', 'Mean+NMR');
fprintf('%s\n', repmat('-', 1, 86));

for c = 1:length(clips)
    wav_in = fullfile('audio_48k', [clips{c} '_48k_mono.wav']);
    [x_ref, fs] = audioread(wav_in);

    for r = 1:length(bitrates)
        kbps = bitrates(r);
        for m = 1:length(modes)
            mode = modes{m};
            tag  = sprintf('%s_%s_%dkbps', clips{c}, mode, kbps);
            bin_file = fullfile('outputs', [tag '.paac']);
            wav_out  = fullfile('outputs', [tag '_decoded.wav']);

            stats = encode_codec(wav_in, bin_file, kbps, mode);
            y_rec = decode_codec(bin_file, wav_out);

            % Rename decoded WAV to include actual bitrate for Deliverable #1
            wav_labeled = fullfile('outputs', sprintf('%s_%s_tgt%d_act%.1fkbps.wav', ...
                          clips{c}, mode, kbps, stats.actual_kbps));
            movefile(wav_out, wav_labeled);

            % Objective alignment & distortion metrics
            err = x_ref - y_rec;
            snr_db = 10 * log10(sum(x_ref.^2) / (sum(err.^2) + 1e-18));
            seg_snr = compute_seg_snr(x_ref, y_rec, 1024);

            fprintf('%-12s %-10s %4d   %8d %8.2f %6.2f:1 %7.2f %8.2f %8.2f\n', ...
                clips{c}, mode, kbps, stats.file_bytes, stats.actual_kbps, ...
                stats.comp_ratio, snr_db, seg_snr, stats.mean_pos_nmr);
        end
    end
end

%% Deliverable #2: Global Masking Curve Comparison Plot (Transient Decay Frame)
plot_masking_comparison(fullfile('audio_48k', 'harpsichord_48k_mono.wav'), ...
                        fullfile('outputs', 'global_masking_comparison.png'));

function seg = compute_seg_snr(x, y, win)
    nframes = floor(length(x) / win);
    vals = [];
    for k = 1:nframes
        idx = (k-1)*win + (1:win);
        px = sum(x(idx).^2);
        if px > 1e-6  % Skip digital silence
            pe = sum((x(idx) - y(idx)).^2) + 1e-18;
            vals(end+1) = max(-10, min(35, 10*log10(px / pe))); %#ok<AGROW>
        end
    end
    seg = mean(vals);
end

function plot_masking_comparison(wav_in, png_out)
    [x, fs] = audioread(wav_in);
    M = 1024; N = 2048;
    bands = get_bark_bands(fs, M);
    x_pad = [zeros(M, 1); double(x(:)); zeros(M, 1)];
    num_frames = floor(length(x_pad) / M) - 1;

    state_imp = [];
    best_diff = -1;
    best_f = 1;
    best_base_info = [];
    best_imp_info  = [];

    for f = 1:num_frames
        idx = (f - 1) * M + 1;
        xf  = x_pad(idx : idx + N - 1);
        [~, ib, ~]         = pam_baseline(xf, bands, []);
        [~, ii, state_imp] = pam_improved(xf, bands, state_imp);

        % Find the frame right after a loud pluck/hit where post-masking lifts most
        diff_score = mean(ii.T_allow_dB - ib.T_allow_dB);
        if diff_score > best_diff && max(ib.P_bin_dB) > 40
            best_diff = diff_score;
            best_f = f;
            best_base_info = ib;
            best_imp_info  = ii;
        end
    end

    frame_time_s = (best_f - 1) * M / fs;

    fig = figure('Position', [100 100 950 520], 'Color', 'w');
    ax  = axes(fig, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', ...
               'XScale', 'log', 'GridColor', [0.75 0.75 0.75], ...
               'MinorGridColor', [0.88 0.88 0.88]);
    hold(ax, 'on');

    pos = bands.bin_freqs > 0;
    plot(ax, bands.bin_freqs(pos), best_base_info.P_bin_dB(pos), 'Color', [0.65 0.65 0.65], ...
        'LineWidth', 0.9, 'DisplayName', 'Input Spectrum (Hann FFT)');
    plot(ax, bands.fc_hz, bands.tq_band_db, 'k--', 'LineWidth', 1.4, ...
        'DisplayName', 'Threshold in Quiet (T_q)');
    plot(ax, bands.fc_hz, best_base_info.T_allow_dB, 'b-o', 'LineWidth', 1.8, ...
        'MarkerSize', 4, 'DisplayName', 'Baseline Global Masking (Simultaneous Only)');
    plot(ax, bands.fc_hz, best_imp_info.T_allow_dB, 'r-s', 'LineWidth', 2.0, ...
        'MarkerSize', 4, 'DisplayName', 'Improved Global Masking (+ Temporal Post-Masking)');

    xlim(ax, [50 22000]); ylim(ax, [-15 95]);
    xticks(ax, [50 100 200 500 1000 2000 5000 10000 20000]);
    xticklabels(ax, {'50', '100', '200', '500', '1k', '2k', '5k', '10k', '20k'});
    grid(ax, 'on');
    ax.XMinorGrid = 'on';

    xlabel(ax, 'Frequency (Hz, log scale)', 'Color', 'k');
    ylabel(ax, 'Level (dB SPL, normalized: 0 dBFS sine = 96 dB SPL)', 'Color', 'k');
    title(ax, sprintf('Global Masking Thresholds — Frame %d (t = %.3f s)', best_f, frame_time_s), 'Color', 'k');
    leg = legend(ax, 'Location', 'southwest');
    set(leg, 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.7 0.7 0.7]);
    exportgraphics(fig, png_out, 'Resolution', 200, 'BackgroundColor', 'white');
    fprintf('\nSaved Deliverable #2 plot: %s (Frame %d, t = %.3f s)\n', ...
            png_out, best_f, frame_time_s);
end
