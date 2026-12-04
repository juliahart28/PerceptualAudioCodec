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