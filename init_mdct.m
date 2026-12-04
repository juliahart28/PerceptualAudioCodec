function mdct = init_mdct(M)
% INIT_MDCT Precomputes sine window and orthonormal Type-IV MDCT basis.
%   M = hop size / number of coefficients (1024 for 2048-sample window)

    N = 2 * M;
    n = 0:(N - 1);
    k = (0:(M - 1))';

    % Princen-Bradley sine window: w(n)^2 + w(n+M)^2 = 1
    w = sin((pi / N) * (n(:) + 0.5));

    % Orthonormal MDCT basis (M x 2M)
    C = sqrt(2 / M) * cos((pi / M) * (k + 0.5) .* (n + 0.5 + M / 2));

    mdct.M = M;
    mdct.N = N;
    mdct.w = w;
    mdct.C = C;
end