function bands = evaluate_named_tb_bands(tb, q1Grid, q2Grid)
%EVALUATE_NAMED_TB_BANDS Lowest two bands of the named two-sublattice TB model.

hk = evaluate_named_tb_hamiltonian(tb, q1Grid, q2Grid);

tracePart = 0.5 * (squeeze(hk(:, :, 1, 1)) + squeeze(hk(:, :, 2, 2)));
gapPart = squeeze(hk(:, :, 1, 1)) - squeeze(hk(:, :, 2, 2));
hybrid = squeeze(hk(:, :, 1, 2));
splitPart = sqrt(abs(hybrid).^2 + 0.25 * gapPart.^2);

bands = zeros(size(q1Grid, 1), size(q1Grid, 2), 2);
bands(:, :, 1) = tracePart - splitPart;
bands(:, :, 2) = tracePart + splitPart;
end
