function wannier = reconstruct_wannier_from_bloch(coefficients, Gx, Gy, q1Grid, q2Grid, orbitalCount, nGrid)
%RECONSTRUCT_WANNIER_FROM_BLOCH Reconstruct real-space Wannier functions from Bloch coefficients.

if nargin < 7 || isempty(nGrid)
    nGrid = 101;
end

x = linspace(-1.5 * pi, 2.5 * pi, nGrid);
y = linspace(-1.5 * pi, 1.5 * pi, nGrid);
[X, Y] = meshgrid(x, y);

kxGrid = q1Grid + q2Grid;
kyGrid = q1Grid - q2Grid;
psi = zeros([size(X), orbitalCount]);

for iq1 = 1:size(q1Grid, 1)
    for iq2 = 1:size(q1Grid, 2)
        totalKx = kxGrid(iq1, iq2) + Gx(:);
        totalKy = kyGrid(iq1, iq2) + Gy(:);
        for orbitalIndex = 1:orbitalCount
            coeff = squeeze(coefficients(iq1, iq2, :, orbitalIndex));
            psiK = zeros(size(X));
            for ig = 1:numel(Gx)
                psiK = psiK + coeff(ig) * exp(1i * (totalKx(ig) * X + totalKy(ig) * Y));
            end
            psi(:, :, orbitalIndex) = psi(:, :, orbitalIndex) + psiK;
        end
    end
end

psi = psi / numel(q1Grid);
for orbitalIndex = 1:orbitalCount
    normValue = sqrt(trapz(y, trapz(x, abs(psi(:, :, orbitalIndex)).^2, 2)));
    psi(:, :, orbitalIndex) = psi(:, :, orbitalIndex) / normValue;
end

wannier = struct();
wannier.x = x;
wannier.y = y;
wannier.X = X;
wannier.Y = Y;
wannier.psi = psi;
if orbitalCount >= 1
    wannier.psiA = psi(:, :, 1);
end
if orbitalCount >= 2
    wannier.psiB = psi(:, :, 2);
end
end
