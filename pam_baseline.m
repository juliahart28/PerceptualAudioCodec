function [T_allow, info, state] = pam_baseline(x_frame, bands, state)
% PAM_BASELINE Simultaneous masking: FFT -> Bark power -> Schroeder spread + Tq.

    N = bands.N;
    M = bands.M;
    B = bands.B;

    % Parseval-matched one-sided power spectrum (same energy units as MDCT)
    Y = fft(x_frame .* bands.w_hann);
    P_bin = (2 / N) * (abs(Y(1:M)).^2);

    % Sum power inside each Bark band
    E_band = zeros(B, 1);
    for b = 1:B
        E_band(b) = sum(P_bin(bands.bin_start(b):bands.bin_end(b)));
    end

    % Spread energy across neighboring Bark bands and apply masking offset
    offset_db = 14.5;  % Standard simultaneous masking offset (dB)
    E_spread  = bands.S_mat * E_band;
    T_simul   = E_spread * 10^(-offset_db / 10);

    % Global masking threshold (linear power sum with Threshold in Quiet)
    T_allow = T_simul + bands.tq_band_lin;

    % Diagnostics in dB SPL for Deliverable #2 plotting
    info.P_bin_dB   = 10 * log10(P_bin + 1e-18) + bands.cal_db;
    info.E_band_dB  = 10 * log10(E_band + 1e-18) + bands.cal_db;
    info.T_simul_dB = 10 * log10(T_simul + 1e-18) + bands.cal_db;
    info.T_allow_dB = 10 * log10(T_allow + 1e-18) + bands.cal_db;
    info.T_simul    = T_simul;
end