function res = quantize_aac_frame(X_frame, T_allow, budget_payload_bits, bands)
% QUANTIZE_AAC_FRAME AAC-style x^(3/4) quantization with inner/outer loops.

    B = bands.B;
    X_work = X_frame;

    % Zero out completely masked bands (E_sig <= T_allow -> 0 bits spent)
    for b = 1:B
        idx = bands.bin_start(b):bands.bin_end(b);
        if sum(X_work(idx).^2) <= T_allow(b)
            X_work(idx) = 0;
        end
    end

    sf = zeros(B, 1);
    [gg_cur, q_cur, k_cur, Xhat_cur, nbits_cur] = ...
        run_inner_loop(X_work, sf, budget_payload_bits, bands);

    [cost_cur, nmr_cur] = eval_perceptual_cost(X_frame, Xhat_cur, T_allow, bands);

    best_sf   = sf;
    best_gg   = gg_cur;
    best_q    = q_cur;
    best_k    = k_cur;
    best_Xhat = Xhat_cur;
    best_bits = nbits_cur;
    best_cost = cost_cur;
    best_nmr  = nmr_cur;

    max_outer = 16;
    for iter = 1:max_outer
        if max(nmr_cur) <= 0
            break;  % All bands masked (transparent)
        end

        candidates = find(nmr_cur > 0 & sf < 31);
        if isempty(candidates)
            break;
        end

        % Boost worst distorting bands (avoid boosting all candidates equally)
        max_nmr  = max(nmr_cur(candidates));
        to_boost = candidates(nmr_cur(candidates) >= max_nmr - 3.0);
        if length(to_boost) == length(candidates) && length(candidates) > 1
            [~, worst_i] = max(nmr_cur(candidates));
            to_boost = candidates(worst_i);
        end

        sf(to_boost) = min(31, sf(to_boost) + 2);

        [gg_cur, q_cur, k_cur, Xhat_cur, nbits_cur] = ...
            run_inner_loop(X_work, sf, budget_payload_bits, bands);
        [cost_cur, nmr_cur] = eval_perceptual_cost(X_frame, Xhat_cur, T_allow, bands);

        if cost_cur < best_cost
            best_cost = cost_cur;
            best_sf   = sf;
            best_gg   = gg_cur;
            best_q    = q_cur;
            best_k    = k_cur;
            best_Xhat = Xhat_cur;
            best_bits = nbits_cur;
            best_nmr  = nmr_cur;
        end
    end

    res.global_gain = best_gg;
    res.sf          = best_sf;
    res.q           = best_q;
    res.k_gr        = best_k;
    res.X_hat       = best_Xhat;
    res.nbits       = best_bits;
    res.nmr_db      = best_nmr;
end

function [best_gg, best_q, best_k, best_Xhat, best_bits] = ...
         run_inner_loop(X_work, sf, budget_bits, bands)
% Binary search for smallest global_gain (finest steps) that fits bit budget
% without clipping any active coefficient above bands.max_q (8191).
    gg_min = 0;
    max_unscaled = (bands.max_q - 0.5)^(4/3);
    for b = 1:bands.B
        idx = bands.bin_start(b):bands.bin_end(b);
        peak = max(abs(X_work(idx)));
        if peak > 0
            req = ceil(sf(b) + bands.step_offset + 4 * log2(peak / max_unscaled));
            if req > gg_min
                gg_min = req;
            end
        end
    end

    lo = min(255, gg_min);
    hi = 255;
    best_gg = 255;

    while lo <= hi
        mid = floor((lo + hi) / 2);
        [nbits, ~, ~, ~] = quant_and_count(X_work, sf, mid, bands);
        if ceil(nbits / 8) * 8 <= budget_bits
            best_gg = mid;
            hi = mid - 1;
        else
            lo = mid + 1;
        end
    end

    [best_bits, best_q, best_k, best_Xhat] = quant_and_count(X_work, sf, best_gg, bands);
end

function [total_bits, q_all, k_all, X_hat] = quant_and_count(X_work, sf, gg, bands)
    M = bands.M;
    B = bands.B;
    q_all = zeros(M, 1);
    X_hat = zeros(M, 1);
    k_all = zeros(B, 1);

    total_bits = 8;  % 8-bit global_gain

    for b = 1:B
        idx = bands.bin_start(b):bands.bin_end(b);
        xb  = X_work(idx);

        delta = 2^(0.25 * (gg - sf(b) - bands.step_offset));
        mag   = min(bands.max_q, floor((abs(xb) / delta).^0.75 + 0.4054));
        qb    = sign(xb) .* mag;

        q_all(idx) = qb;
        X_hat(idx) = sign(qb) .* (mag .^ (4/3)) * delta;

        nz_mag = mag(mag > 0);
        if isempty(nz_mag)
            total_bits = total_bits + 1;  % 1-bit inactive flag
            k_all(b)   = 0;
        else
            vals = nz_mag - 1;  % >= 0
            best_gr = inf;
            best_k  = 0;
            for k = 0:13
                gr_bits = sum(floor(vals / (2^k)) + 1 + k);
                if gr_bits < best_gr
                    best_gr = gr_bits;
                    best_k  = k;
                end
            end
            k_all(b) = best_k;
            % 1(active) + 5(sf) + 4(k) + width(nz map) + nnz(signs) + GR bits
            total_bits = total_bits + 10 + length(idx) + length(nz_mag) + best_gr;
        end
    end
end

function [cost, nmr_db] = eval_perceptual_cost(X_orig, X_hat, T_allow, bands)
    B = bands.B;
    nmr_db = zeros(B, 1);
    for b = 1:B
        idx = bands.bin_start(b):bands.bin_end(b);
        err_energy = sum((X_orig(idx) - X_hat(idx)).^2);
        nmr_db(b)  = 10 * log10((err_energy + 1e-18) / (T_allow(b) + 1e-18));
    end
    pos_nmr = max(0, nmr_db);
    cost = mean(pos_nmr) + 0.25 * max(pos_nmr);
end