function [tb, realSpace] = extract_named_tb_from_hk(hk, q1Grid, q2Grid)
%EXTRACT_NAMED_TB_FROM_HK Extract short-range TB parameters by discrete Fourier transform.

mRange = -1:1;
nRange = -1:1;
t = zeros(numel(mRange), numel(nRange), 2, 2);
normalization = numel(q1Grid);

for im = 1:numel(mRange)
    for in = 1:numel(nRange)
        phase = exp(-1i * 2 * pi * (mRange(im) * q1Grid + nRange(in) * q2Grid));
        for alpha = 1:2
            for beta = 1:2
                hkBlock = squeeze(hk(:, :, alpha, beta));
                t(im, in, alpha, beta) = sum(sum(phase .* hkBlock)) / normalization;
            end
        end
    end
end

realSpace = struct();
realSpace.mRange = mRange;
realSpace.nRange = nRange;
realSpace.t = t;
realSpace.tAA = squeeze(t(:, :, 1, 1));
realSpace.tAB = squeeze(t(:, :, 1, 2));
realSpace.tBA = squeeze(t(:, :, 2, 1));
realSpace.tBB = squeeze(t(:, :, 2, 2));

tb = struct();
tb.epsilonA = real(get_hopping(t, mRange, nRange, 1, 1, 0, 0));
tb.epsilonB = real(get_hopping(t, mRange, nRange, 2, 2, 0, 0));
tb.tx = -real(0.5 * ( ...
    get_hopping(t, mRange, nRange, 1, 2, 0, 0) + ...
    get_hopping(t, mRange, nRange, 1, 2, -1, -1)));
tb.ty = -real(0.5 * ( ...
    get_hopping(t, mRange, nRange, 1, 2, -1, 0) + ...
    get_hopping(t, mRange, nRange, 1, 2, 0, -1)));
tb.tAd = -real(0.5 * ( ...
    get_hopping(t, mRange, nRange, 1, 1, 1, 0) + ...
    get_hopping(t, mRange, nRange, 1, 1, 0, 1)));
tb.tBd = -real(0.5 * ( ...
    get_hopping(t, mRange, nRange, 2, 2, 1, 0) + ...
    get_hopping(t, mRange, nRange, 2, 2, 0, 1)));
tb.tA2x = -real(get_hopping(t, mRange, nRange, 1, 1, 1, 1));
tb.tA2y = -real(get_hopping(t, mRange, nRange, 1, 1, 1, -1));
tb.tB2x = -real(get_hopping(t, mRange, nRange, 2, 2, 1, 1));
tb.tB2y = -real(get_hopping(t, mRange, nRange, 2, 2, 1, -1));
tb.Delta = tb.epsilonB - tb.epsilonA;
end

function value = get_hopping(t, mRange, nRange, alpha, beta, m, n)
im = find(mRange == m, 1, 'first');
in = find(nRange == n, 1, 'first');
value = t(im, in, alpha, beta);
end
