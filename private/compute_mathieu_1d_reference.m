function reference = compute_mathieu_1d_reference(V, cfg)
%COMPUTE_MATHIEU_1D_REFERENCE Independent 1D Floquet benchmark using finite differences.
%   Solves the lowest Bloch band of H = -d^2/dx^2 - V cos^2(x) on one cell
%   x in [0, pi) with Bloch boundary conditions.

if nargin < 2 || isempty(cfg)
    cfg = struct();
end
cfg = set_default(cfg, 'nGrid', 1601);
cfg = set_default(cfg, 'nk', 2001);

x = linspace(0, pi, cfg.nGrid + 1).';
x(end) = [];
dx = x(2) - x(1);
potential = -V * cos(x).^2;
kValues = linspace(-1, 1, cfg.nk + 1);
kValues(end) = [];
lowestBand = zeros(size(kValues));

mainDiagonal = (2 / dx^2) + potential;
offDiagonal = -ones(cfg.nGrid - 1, 1) / dx^2;

for ik = 1:numel(kValues)
    phase = exp(1i * pi * kValues(ik));
    H = spdiags(mainDiagonal, 0, cfg.nGrid, cfg.nGrid) ...
        + sparse(1:cfg.nGrid-1, 2:cfg.nGrid, offDiagonal, cfg.nGrid, cfg.nGrid) ...
        + sparse(2:cfg.nGrid, 1:cfg.nGrid-1, offDiagonal, cfg.nGrid, cfg.nGrid);
    H(1, cfg.nGrid) = -conj(phase) / dx^2;
    H(cfg.nGrid, 1) = -phase / dx^2;
    eigenvalues = eig(full((H + H') / 2));
    eigenvalues = sort(real(eigenvalues), 'ascend');
    lowestBand(ik) = eigenvalues(1);
end

coefficients = zeros(1, 5);
for order = 0:4
    coefficients(order + 1) = mean(lowestBand .* exp(-1i * pi * order * kValues));
end

reference = struct();
reference.V = V;
reference.k = kValues;
reference.lowestBand = lowestBand;
reference.coefficients = coefficients;
reference.onsite = real(coefficients(1));
reference.t1 = -real(coefficients(2));
reference.t2 = -real(coefficients(3));
reference.t3 = -real(coefficients(4));
reference.t4 = -real(coefficients(5));
end

function cfg = set_default(cfg, fieldName, defaultValue)
if ~isfield(cfg, fieldName) || isempty(cfg.(fieldName))
    cfg.(fieldName) = defaultValue;
end
end
