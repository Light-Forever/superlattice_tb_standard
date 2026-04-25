function benchmark = compute_exact_1d_tb_coeffs(V, cfg)
%COMPUTE_EXACT_1D_TB_COEFFS Lowest-band 1D TB coefficients from a plane-wave solution.
%   The lattice is V(x) = -V cos^2(x), with period a = pi.

if nargin < 2 || isempty(cfg)
    cfg = struct();
end
cfg = set_default(cfg, 'npw', 24);
cfg = set_default(cfg, 'nk', 2001);

nRange = -cfg.npw:cfg.npw;
kValues = linspace(-1, 1, cfg.nk + 1);
kValues(end) = [];
lowestBand = zeros(size(kValues));

for ik = 1:numel(kValues)
    k = kValues(ik);
    q = k + 2 * nRange;
    H = diag(q.^2 - 0.5 * V);
    coupling = -0.25 * V;
    for in = 1:numel(nRange) - 1
        H(in, in + 1) = coupling;
        H(in + 1, in) = coupling;
    end

    eigenvalues = eig(H);
    eigenvalues = sort(real(eigenvalues), 'ascend');
    lowestBand(ik) = eigenvalues(1);
end

coefficients = zeros(1, 5);
for order = 0:4
    coefficients(order + 1) = mean(lowestBand .* exp(-1i * pi * order * kValues));
end

benchmark = struct();
benchmark.V = V;
benchmark.k = kValues;
benchmark.lowestBand = lowestBand;
benchmark.coefficients = coefficients;
benchmark.onsite = real(coefficients(1));
benchmark.t1 = -real(coefficients(2));
benchmark.t2 = -real(coefficients(3));
benchmark.t3 = -real(coefficients(4));
benchmark.t4 = -real(coefficients(5));
end

function cfg = set_default(cfg, fieldName, defaultValue)
if ~isfield(cfg, fieldName) || isempty(cfg.(fieldName))
    cfg.(fieldName) = defaultValue;
end
end
