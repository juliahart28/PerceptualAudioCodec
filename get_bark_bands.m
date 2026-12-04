function bands = get_bark_bands(fs, M)
% GET_BARK_BANDS Defines 25 Bark-spaced bands for 1024 MDCT bins at 48 kHz.

    N = 2 * M;
    bin_freqs = ((0:(M-1))' + 0.5) * (fs / N);  % Exact MDCT bin centers (Hz)

    % 25 critical-band edges from 0 Hz to Nyquist (24 kHz)
    edges_hz = [0, 100, 200, 300, 400, 510, 630, 770, 920, 1080, 1270, ...
                1480, 1720, 2000, 2320, 2700, 3150, 3700, 4400, 5300, ...
                6400, 7700, 9500, 12000, 15500, fs / 2];

    B = length(edges_hz) - 1;
    bin_start = zeros(B, 1);
    bin_end   = zeros(B, 1);
    fc_hz     = zeros(B, 1);
    z_bark    = zeros(B, 1);

    for b = 1:B
        if b < B
            idx = find(bin_freqs >= edges_hz(b) & bin_freqs < edges_hz(b+1));
        else
            idx = find(bin_freqs >= edges_hz(b) & bin_freqs <= edges_hz(b+1));
        end
        bin_start(b) = idx(1);
        bin_end(b)   = idx(end);
        fc_hz(b)     = mean(bin_freqs(idx));
        z_bark(b)    = 13 * atan(0.00076 * fc_hz(b)) + ...
                       3.5 * atan((fc_hz(b) / 7500)^2);
    end

    % SPL calibration: 0 dBFS full-scale sine -> 96 dB SPL
    % Full-scale sine windowed with w (sum(w^2)=M) has frame energy = 0.5 * M
    cal_db = 96.0 - 10 * log10(0.5 * M);

    % Terhardt Threshold in Quiet (dB SPL) per bin, taking band minimum
    f_khz = max(bin_freqs / 1000, 0.02);
    tq_bin_db = 3.64 * (f_khz .^ -0.8) ...
              - 6.5 * exp(-0.6 * (f_khz - 3.3).^2) ...
              + 0.001 * (f_khz .^ 4);
    tq_bin_db = min(tq_bin_db, 96.0);

    tq_band_db = zeros(B, 1);
    for b = 1:B
        tq_band_db(b) = min(tq_bin_db(bin_start(b):bin_end(b)));
    end
    tq_band_lin = 10 .^ ((tq_band_db - cal_db) / 10);

    % Schroeder spreading matrix S(i, j): spread from masker j to target band i
    S_mat = zeros(B, B);
    for i = 1:B
        for j = 1:B
            dz = z_bark(i) - z_bark(j);
            sf_db = 15.81 + 7.5 * (dz + 0.474) - 17.5 * sqrt(1 + (dz + 0.474)^2);
            S_mat(i, j) = 10^(sf_db / 10);
        end
    end
    % Renormalize rows so flat broadband energy preserves level before offset
    S_mat = S_mat ./ sum(S_mat, 2);

    % Hann window scaled to match MDCT window energy (sum(w^2) == M)
    n = (0:(N-1))';
    w_hann = 0.5 * (1 - cos(2 * pi * n / (N - 1)));
    w_hann = w_hann * sqrt(M / sum(w_hann.^2));

    bands.fs          = fs;
    bands.M           = M;
    bands.N           = N;
    bands.B           = B;
    bands.bin_freqs   = bin_freqs;
    bands.bin_start   = bin_start;
    bands.bin_end     = bin_end;
    bands.fc_hz       = fc_hz;
    bands.z_bark      = z_bark;
    bands.cal_db      = cal_db;
    bands.tq_bin_db   = tq_bin_db;
    bands.tq_band_db  = tq_band_db;
    bands.tq_band_lin = tq_band_lin;
    bands.S_mat       = S_mat;
    bands.w_hann      = w_hann;
    bands.step_offset = 160;   % AAC step-size exponent offset
    bands.max_q       = 8191;  % AAC max quantized integer
end