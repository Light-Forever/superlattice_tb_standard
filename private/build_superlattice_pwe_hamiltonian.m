function H = build_superlattice_pwe_hamiltonian(Vx, Vy, Vint, npw, kx, ky)
%BUILD_SUPERLATTICE_PWE_HAMILTONIAN Plane-wave Hamiltonian for the 2D superlattice.
%   Units are k_L = 1 and E_R = hbar^2 k_L^2 / (2m) = 1.

gRange = -npw:npw;
nSide = numel(gRange);
gMin = gRange(1);

[mGrid, nGrid] = ndgrid(gRange, gRange);
Gx = mGrid + nGrid;
Gy = mGrid - nGrid;

diagonalTerms = (kx + Gx(:)).^2 + (ky + Gy(:)).^2 - 0.5 * (Vx + Vy);
H = sparse(1:numel(diagonalTerms), 1:numel(diagonalTerms), diagonalTerms, numel(diagonalTerms), numel(diagonalTerms));

for m = gRange
    for n = gRange
        currentIndex = basis_index(m, n, gMin, nSide);
        add_symmetric_coupling(m + 1, n + 1, -Vx / 4);
        add_symmetric_coupling(m + 1, n - 1, -Vy / 4);
        add_symmetric_coupling(m + 1, n, -Vint / 4);
        add_symmetric_coupling(m, n + 1, -Vint / 4);
    end
end

H = (H + H') / 2;

    function add_symmetric_coupling(targetM, targetN, amplitude)
        targetIndex = basis_index(targetM, targetN, gMin, nSide);
        if targetIndex == 0
            return;
        end
        H(currentIndex, targetIndex) = H(currentIndex, targetIndex) + amplitude;
        H(targetIndex, currentIndex) = H(targetIndex, currentIndex) + amplitude;
    end
end

function index = basis_index(m, n, gMin, nSide)
maxIndex = gMin + nSide - 1;
if m < gMin || m > maxIndex || n < gMin || n > maxIndex
    index = 0;
    return;
end

index = (m - gMin + 1) + (n - gMin) * nSide;
end
