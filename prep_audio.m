function prep_audio(in_file, out_file)
% PREP_AUDIO Converts input WAV to 48 kHz mono, exact 10.000 s (480000 samples).
    [x, fs] = audioread(in_file);

    % Average channels to mono if stereo
    if size(x, 2) > 1
        x = mean(x, 2);
    end

    % Resample to 48 kHz if needed (EBU SQAM originals are typically 44.1 kHz)
    target_fs = 48000;
    if fs ~= target_fs
        x = resample(x, target_fs, fs);
    end

    % Trim to exact 10 seconds
    target_len = 10 * target_fs;
    x = x(1:min(end, target_len));

    % Prevent clipping while keeping level consistent across models
    peak = max(abs(x));
    if peak > 0.99
        x = 0.99 * x / peak;
    end

    audiowrite(out_file, x, target_fs, 'BitsPerSample', 16);
    fprintf('Saved %s (%d samples, %d Hz)\n', out_file, length(x), target_fs);
end