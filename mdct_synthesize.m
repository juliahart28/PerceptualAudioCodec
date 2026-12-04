function y = mdct_synthesize(X, orig_len, mdct)
% MDCT_SYNTHESIZE Reconstructs audio via IMDCT + overlap-add and trims padding.

    M = mdct.M;
    N = mdct.N;
    num_frames = size(X, 2);

    y_pad = zeros((num_frames + 1) * M, 1);

    for f = 1:num_frames
        idx = (f - 1) * M + 1;
        frame = (mdct.C' * X(:, f)) .* mdct.w;
        y_pad(idx : idx + N - 1) = y_pad(idx : idx + N - 1) + frame;
    end

    % Remove leading M zeros and trailing padding to match exact original length
    y = y_pad(M + 1 : M + orig_len);
end