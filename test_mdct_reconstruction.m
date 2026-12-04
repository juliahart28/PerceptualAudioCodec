mdct = init_mdct(1024);
test_lengths = [480000, 12345, 500];  % 10s clip, odd length, sub-hop length

for L = test_lengths
    t = (0:L-1)' / 48000;
    x = 0.5 * sin(2*pi*440*t) + 0.3 * sin(2*pi*3125*t) + 0.1 * randn(L, 1);

    [X, orig_len] = mdct_analyze(x, mdct);
    y = mdct_synthesize(X, orig_len, mdct);

    max_err = max(abs(x - y));
    snr_db = 10 * log10(sum(x.^2) / sum((x - y).^2));
    fprintf('L = %6d | Frames = %3d | Max Err = %.2e | SNR = %.1f dB\n', ...
            L, size(X, 2), max_err, snr_db);
end