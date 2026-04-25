function pwe = solve_superlattice_pwe_2d(cfg, includeVectors)
%SOLVE_SUPERLATTICE_PWE_2D Solve the lowest two bands of the 2D superlattice.

if nargin < 2
    includeVectors = false;
end

gRange = -cfg.npw:cfg.npw;
[mGrid, nGrid] = ndgrid(gRange, gRange);
Gx = mGrid(:) + nGrid(:);
Gy = mGrid(:) - nGrid(:);

qValues = linspace(-0.5, 0.5, cfg.nk + 1);
qValues(end) = [];
[q1Grid, q2Grid] = ndgrid(qValues, qValues);
kxGrid = q1Grid + q2Grid;
kyGrid = q1Grid - q2Grid;

bandsPwe = zeros(cfg.nk, cfg.nk, 2);
if includeVectors
    eigenvectors = zeros(cfg.nk, cfg.nk, numel(Gx), 2);
else
    eigenvectors = [];
end

for iq1 = 1:cfg.nk
    for iq2 = 1:cfg.nk
        H = build_superlattice_pwe_hamiltonian(cfg.Vx, cfg.Vy, cfg.Vint, cfg.npw, kxGrid(iq1, iq2), kyGrid(iq1, iq2));
        [vectors, values] = eig(full(H), 'vector');
        [values, order] = sort(real(values), 'ascend');
        bandsPwe(iq1, iq2, :) = values(1:2);
        if includeVectors
            eigenvectors(iq1, iq2, :, :) = vectors(:, order(1:2));
        end
    end
end

pwe = struct();
pwe.q1 = q1Grid;
pwe.q2 = q2Grid;
pwe.kx = kxGrid;
pwe.ky = kyGrid;
pwe.Gx = Gx;
pwe.Gy = Gy;
pwe.bandsPwe = bandsPwe;
pwe.eigenvectors = eigenvectors;
end
