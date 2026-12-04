function [X, orig_len] = mdct_analyze(x, mdct)
% MDCT_ANALYZE Pads arbitrary-length mono audio and computes MDCT frames.
%   X is (M x num_frames).

    x = double(x(:));
    orig_len = length(x);
    M = mdct.M;
    N = mdct.N;

    % Pad start with M zeros, end to multiple of M plus M trailing zeros
    pad_end = mod(M - mod(orig_len, M), M);
    x_pad = [zeros(M, 1); x; zeros(pad_end + M, 1)];

    num_frames = (length(x_pad) / M) - 1;
    X = zeros(M, num_frames);

    for f = 1:num_frames
        idx = (f - 1) * M + 1;
        frame = x_pad(idx : idx + N - 1);
        X(:, f) = mdct.C * (frame .* mdct.w);
    end
end