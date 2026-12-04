function [T_allow, info, state] = pam_improved(x_frame, bands, state)
% PAM_IMPROVED Adds frame-to-frame temporal post-masking to the baseline PAM.
%   Hop = 21.33 ms: post-masking starts 8 dB below the prior frame's simultaneous
%   masking threshold and decays by 6 dB per subsequent frame (~100-140 ms tail).

    % Run identical simultaneous masking front end
    [~, info, ~] = pam_baseline(x_frame, bands, []);
    T_simul = info.T_simul;

    if isempty(state)
        state.M_prev = zeros(bands.B, 1);
    end

    post_drop_db  = 8.0;   % Initial drop across 1 hop (21.33 ms)
    decay_step_db = 6.0;   % Additional decay per 21.33 ms frame

    T_post = state.M_prev * 10^(-post_drop_db / 10);

    % Power-sum simultaneous masking, post-masking, and Threshold in Quiet
    T_allow = T_simul + T_post + bands.tq_band_lin;

    % Update temporal masker memory for the next frame
    state.M_prev = max(T_simul, state.M_prev * 10^(-decay_step_db / 10));

    % Update plotting diagnostics
    info.T_post_dB  = 10 * log10(T_post + 1e-18) + bands.cal_db;
    info.T_allow_dB = 10 * log10(T_allow + 1e-18) + bands.cal_db;
end