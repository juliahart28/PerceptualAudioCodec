function stats = encode_codec(wav_in, bin_out, target_kbps, pam_mode)
% ENCODE_CODEC Encodes 48 kHz mono WAV to a self-contained .paac binary file.
%   pam_mode: 'baseline' or 'improved'

    [x, fs] = audioread(wav_in);
    assert(fs == 48000 && size(x, 2) == 1, 'Input must be 48 kHz mono.');

    M = 1024;
    N = 2 * M;
    mdct  = init_mdct(M);
    bands = get_bark_bands(fs, M);

    x = double(x(:));
    orig_len = length(x);
    pad_end  = mod(M - mod(orig_len, M), M);
    x_pad    = [zeros(M, 1); x; zeros(pad_end + M, 1)];
    num_frames = (length(x_pad) / M) - 1;

    % Fixed-bitrate budget with modest bit reservoir
    frame_rate     = fs / M;                        % 46.875 frames/sec
    header_bytes   = 21;
    avg_total_bits = (target_kbps * 1000) / frame_rate;
    avg_frame_bits = avg_total_bits - (header_bytes * 8) / num_frames;
    reservoir      = 0;

    out_dir = fileparts(bin_out);
    if ~isempty(out_dir)
        [ok, mk_msg] = mkdir(out_dir);
        assert(ok, 'Could not create folder %s: %s', out_dir, mk_msg);
    end
    [fid, errmsg] = fopen(bin_out, 'wb');
    assert(fid ~= -1, 'Could not open %s: %s', bin_out, errmsg);

    % Write 21-byte global header
    fwrite(fid, uint8('PAAC'), 'uint8');
    fwrite(fid, uint32(fs), 'uint32');
    fwrite(fid, uint32(orig_len), 'uint32');
    fwrite(fid, uint32(num_frames), 'uint32');
    fwrite(fid, uint16(M), 'uint16');
    fwrite(fid, uint8(bands.B), 'uint8');
    fwrite(fid, uint16(target_kbps), 'uint16');

    pam_state = [];
    nmr_all   = zeros(bands.B, num_frames);
    frame_bytes_log = zeros(1, num_frames);

    for f = 1:num_frames
        idx = (f - 1) * M + 1;
        x_frame = x_pad(idx : idx + N - 1);
        X_frame = mdct.C * (x_frame .* mdct.w);

        if strcmpi(pam_mode, 'improved')
            [T_allow, ~, pam_state] = pam_improved(x_frame, bands, pam_state);
        else
            [T_allow, ~, pam_state] = pam_baseline(x_frame, bands, pam_state);
        end

        % Budget for this frame (subtract 16-bit frame length field)
        budget_total   = avg_frame_bits + min(reservoir, 1.5 * avg_frame_bits);   % <--- CHANGED (was 0.5)
        budget_payload = max(64, floor(budget_total - 16));

        res = quantize_aac_frame(X_frame, T_allow, budget_payload, bands);
        payload_bytes = pack_frame_bytes(res, bands);

        fwrite(fid, uint16(length(payload_bytes)), 'uint16');
        fwrite(fid, payload_bytes, 'uint8');

        actual_frame_bits = 16 + length(payload_bytes) * 8;
        reservoir = max(0, min(30 * avg_frame_bits, ...                           % <--- CHANGED (was 2)
                    reservoir + (avg_frame_bits - actual_frame_bits)));

        nmr_all(:, f)      = res.nmr_db;
        frame_bytes_log(f) = 2 + length(payload_bytes);
    end
    fclose(fid);

    file_info = dir(bin_out);
    dur_sec   = orig_len / fs;

    stats.file_bytes    = file_info.bytes;
    stats.actual_kbps   = (file_info.bytes * 8) / (dur_sec * 1000);
    stats.comp_ratio    = 768.0 / stats.actual_kbps;
    stats.mean_pos_nmr  = mean(max(0, nmr_all(:)));
    stats.nmr_all       = nmr_all;
    stats.frame_bytes   = frame_bytes_log;
end

function bytes = pack_frame_bytes(res, bands)
    buf = zeros(1, res.nbits + 16, 'uint8');
    ptr = 1;

    % 8-bit global_gain
    buf(ptr:ptr+7) = uint8(bitget(uint32(res.global_gain), 8:-1:1));
    ptr = ptr + 8;

    for b = 1:bands.B
        idx = bands.bin_start(b):bands.bin_end(b);
        qb  = res.q(idx);

        if all(qb == 0)
            buf(ptr) = 0;
            ptr = ptr + 1;
        else
            k = res.k_gr(b);
            buf(ptr) = 1; ptr = ptr + 1;
            buf(ptr:ptr+4) = uint8(bitget(uint32(res.sf(b)), 5:-1:1)); ptr = ptr + 5;
            buf(ptr:ptr+3) = uint8(bitget(uint32(k), 4:-1:1));         ptr = ptr + 4;

            for m = 1:length(qb)
                val = qb(m);
                if val == 0
                    buf(ptr) = 0; ptr = ptr + 1;
                else
                    buf(ptr)   = 1;           ptr = ptr + 1;
                    buf(ptr)   = uint8(val < 0); ptr = ptr + 1;
                    v    = abs(val) - 1;
                    quot = floor(v / (2^k));
                    remv = v - quot * (2^k);
                    if quot > 0
                        buf(ptr:ptr+quot-1) = 1;
                        ptr = ptr + quot;
                    end
                    buf(ptr) = 0; ptr = ptr + 1;
                    if k > 0
                        buf(ptr:ptr+k-1) = uint8(bitget(uint32(remv), k:-1:1));
                        ptr = ptr + k;
                    end
                end
            end
        end
    end

    nbits_written = ptr - 1;
    pad = mod(8 - mod(nbits_written, 8), 8);
    bits_padded = [buf(1:nbits_written), zeros(1, pad, 'uint8')];
    bits_mat = reshape(bits_padded, 8, []);
    weights  = [128; 64; 32; 16; 8; 4; 2; 1];
    bytes    = uint8(sum(double(bits_mat) .* weights, 1));
end