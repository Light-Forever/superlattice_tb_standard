function hk = evaluate_named_tb_hamiltonian(tb, q1Grid, q2Grid)
%EVALUATE_NAMED_TB_HAMILTONIAN Bloch Hamiltonian for the two-sublattice TB model.

c1 = cos(2 * pi * q1Grid);
c2 = cos(2 * pi * q2Grid);
cx = cos(2 * pi * (q1Grid + q2Grid));
cy = cos(2 * pi * (q1Grid - q2Grid));

xiA = tb.epsilonA - 2 * tb.tAd * (c1 + c2) - 2 * tb.tA2x * cx - 2 * tb.tA2y * cy;
xiB = tb.epsilonB - 2 * tb.tBd * (c1 + c2) - 2 * tb.tB2x * cx - 2 * tb.tB2y * cy;
gamma = -tb.tx * (1 + exp(-1i * 2 * pi * (q1Grid + q2Grid))) ...
    - tb.ty * (exp(-1i * 2 * pi * q1Grid) + exp(-1i * 2 * pi * q2Grid));

hk = zeros(size(q1Grid, 1), size(q1Grid, 2), 2, 2);
hk(:, :, 1, 1) = xiA;
hk(:, :, 2, 2) = xiB;
hk(:, :, 1, 2) = gamma;
hk(:, :, 2, 1) = conj(gamma);
end
