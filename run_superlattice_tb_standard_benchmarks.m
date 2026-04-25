function report = run_superlattice_tb_standard_benchmarks(cfg)
%RUN_SUPERLATTICE_TB_STANDARD_BENCHMARKS Validate the standard TB workflow.

if nargin < 1 || isempty(cfg)
    cfg = struct();
end
cfg = apply_defaults(cfg);

thisDir = fileparts(mfilename('fullpath'));
addpath(thisDir);

fprintf('============================================================\n');
fprintf('Standard strict-MV-MLWF benchmark suite\n');
fprintf('============================================================\n');

report = struct();
report.oneDimensional = benchmark_1d_reference();
report.separable = benchmark_separable_limit(cfg);
report.deepLattice = benchmark_deep_lattice(cfg);
report.symmetry = benchmark_square_symmetry(cfg);
report.bandReconstruction = benchmark_band_reconstruction(cfg);
report.matrixElement = benchmark_matrix_element_consistency(cfg);
report.convergence = benchmark_convergence(cfg);
report.longRangeTail = benchmark_long_range_tail(cfg);
report.summary = summarize_report(report);
print_summary(report.summary);
end

function cfg = apply_defaults(cfg)
cfg = set_default(cfg, 'npw', 4);
cfg = set_default(cfg, 'nk', 11);
cfg = set_default(cfg, 'maxIter', 2);
cfg = set_default(cfg, 'siteMaxIter', 12);
cfg = set_default(cfg, 'stepScale', 0.20);
cfg = set_default(cfg, 'spreadTol', 1e-8);
cfg = set_default(cfg, 'wannierGridPoints', 61);
cfg = set_default(cfg, 'tailRange', 2);
cfg = set_default(cfg, 'runHeavyConvergence', true);
end

function cfg = set_default(cfg, name, value)
if ~isfield(cfg, name) || isempty(cfg.(name))
    cfg.(name) = value;
end
end

function item = benchmark_1d_reference()
pwe = compute_exact_1d_tb_coeffs(6.0, struct('npw', 18, 'nk', 301));
ref = compute_mathieu_1d_reference(6.0, struct('nGrid', 901, 'nk', 301));
item = struct();
item.maxBandDifference = max(abs(pwe.lowestBand - ref.lowestBand));
item.t1Difference = pwe.t1 - ref.t1;
item.pass = item.maxBandDifference < 1e-4 && abs(item.t1Difference) < 1e-5;
fprintf('1D PWE/Floquet: max|dE|=%.3e, d(t1)=%.3e\n', item.maxBandDifference, item.t1Difference);
end

function item = benchmark_separable_limit(cfg)
result = calculate_superlattice_tb_parameters(make_cfg(cfg, 6.0, 4.0, 0.0));
xRef = compute_exact_1d_tb_coeffs(6.0, struct('npw', 18, 'nk', 301));
yRef = compute_exact_1d_tb_coeffs(4.0, struct('npw', 18, 'nk', 301));
item = struct();
item.delta = result.tb.Delta;
item.txDifference = result.tb.tx - xRef.t1;
item.tyDifference = result.tb.ty - yRef.t1;
item.pass = abs(item.delta) < 5e-3 && abs(item.txDifference) < 1e-2 && abs(item.tyDifference) < 1e-2;
fprintf('Separable Vint=0: Delta=%.3e, dtx=%.3e, dty=%.3e\n', item.delta, item.txDifference, item.tyDifference);
end

function item = benchmark_deep_lattice(cfg)
result = calculate_superlattice_tb_parameters(make_cfg(cfg, 10.0, 10.0, 0.0));
asymptotic = 4 / sqrt(pi) * 10.0^(3 / 4) * exp(-2 * sqrt(10.0));
item = struct();
item.tx = result.tb.tx;
item.asymptotic = asymptotic;
item.relativeDifference = abs(result.tb.tx - asymptotic) / asymptotic;
item.pass = item.relativeDifference < 0.35;
fprintf('Deep lattice V0=10: tx=%.3e, asymptotic=%.3e, rel=%.3f\n', item.tx, item.asymptotic, item.relativeDifference);
end

function item = benchmark_square_symmetry(cfg)
result = calculate_superlattice_tb_parameters(make_cfg(cfg, 6.0, 6.0, 2.0));
item = struct();
item.txMinusTy = result.tb.tx - result.tb.ty;
item.tA2xMinusTA2y = result.tb.tA2x - result.tb.tA2y;
item.tB2xMinusTB2y = result.tb.tB2x - result.tb.tB2y;
item.pass = abs(item.txMinusTy) < 5e-3 && abs(item.tA2xMinusTA2y) < 5e-3 && abs(item.tB2xMinusTB2y) < 5e-3;
fprintf('Square symmetry: tx-ty=%.3e, tA2x-tA2y=%.3e, tB2x-tB2y=%.3e\n', ...
    item.txMinusTy, item.tA2xMinusTA2y, item.tB2xMinusTB2y);
end

function item = benchmark_band_reconstruction(cfg)
result = calculate_superlattice_tb_parameters(make_cfg(cfg, 6.0, 6.0, 2.0));
item = struct();
item.maxBandError = result.diagnostics.maxBandError;
item.rmsBandError = sqrt(mean(result.bandError(:).^2));
item.pass = item.maxBandError < 2e-2;
fprintf('Band reconstruction: max=%.3e, rms=%.3e\n', item.maxBandError, item.rmsBandError);
end

function item = benchmark_matrix_element_consistency(cfg)
result = calculate_superlattice_tb_parameters(make_cfg(cfg, 6.0, 6.0, 2.0));
tbDirect = named_tb_from_real_space(result.strictMlwf.tailRealSpace);
item = struct();
item.maxDifference = max(abs(tb_to_vector(result.tb) - tb_to_vector(tbDirect)));
item.pass = item.maxDifference < 1e-12;
fprintf('Matrix element consistency: max|tb-Fourier|=%.3e\n', item.maxDifference);
end

function item = benchmark_convergence(cfg)
coarse = calculate_superlattice_tb_parameters(make_cfg(cfg, 6.0, 6.0, 2.0, 3, 9));
if cfg.runHeavyConvergence
    fine = calculate_superlattice_tb_parameters(make_cfg(cfg, 6.0, 6.0, 2.0, 4, 13));
else
    fine = calculate_superlattice_tb_parameters(make_cfg(cfg, 6.0, 6.0, 2.0, 3, 11));
end
item = struct();
item.maxTbDifference = max(abs(tb_to_vector(coarse.tb) - tb_to_vector(fine.tb)));
item.txDifference = coarse.tb.tx - fine.tb.tx;
item.tyDifference = coarse.tb.ty - fine.tb.ty;
item.pass = item.maxTbDifference < 0.15;
fprintf('Convergence coarse/fine: max|dtb|=%.3e, dtx=%.3e, dty=%.3e\n', ...
    item.maxTbDifference, item.txDifference, item.tyDifference);
end

function item = benchmark_long_range_tail(cfg)
result = calculate_superlattice_tb_parameters(make_cfg(cfg, 6.0, 6.0, 2.0));
[keptScale, tailScale] = split_short_and_tail(result.strictMlwf.tailRealSpace);
item = struct();
item.keptScale = keptScale;
item.tailScale = tailScale;
item.tailRatio = tailScale / max(keptScale, eps);
item.pass = item.tailRatio < 0.2;
fprintf('Long-range tail: ratio=%.3e\n', item.tailRatio);
end

function cfgOut = make_cfg(cfg, Vx, Vy, Vint, npw, nk)
if nargin < 5
    npw = cfg.npw;
end
if nargin < 6
    nk = cfg.nk;
end
cfgOut = struct( ...
    'Vx', Vx, 'Vy', Vy, 'Vint', Vint, ...
    'npw', npw, 'nk', nk, ...
    'maxIter', cfg.maxIter, ...
    'siteMaxIter', cfg.siteMaxIter, ...
    'stepScale', cfg.stepScale, ...
    'spreadTol', cfg.spreadTol, ...
    'wannierGridPoints', cfg.wannierGridPoints, ...
    'tailRange', cfg.tailRange);
end

function [keptScale, tailScale] = split_short_and_tail(realSpace)
t = realSpace.t;
mRange = realSpace.mRange;
nRange = realSpace.nRange;
shortMask = false(numel(mRange), numel(nRange));
for im = 1:numel(mRange)
    for in = 1:numel(nRange)
        shortMask(im, in) = abs(mRange(im)) <= 1 && abs(nRange(in)) <= 1;
    end
end
mask = repmat(shortMask, [1, 1, 2, 2]);
keptScale = max(abs(t(mask)));
tailValues = abs(t(~mask));
if isempty(tailValues)
    tailScale = 0;
else
    tailScale = max(tailValues);
end
end

function tb = named_tb_from_real_space(realSpace)
t = realSpace.t;
mRange = realSpace.mRange;
nRange = realSpace.nRange;
tb = struct();
tb.epsilonA = real(get_hopping(t, mRange, nRange, 1, 1, 0, 0));
tb.epsilonB = real(get_hopping(t, mRange, nRange, 2, 2, 0, 0));
tb.tx = -real(0.5 * (get_hopping(t, mRange, nRange, 1, 2, 0, 0) + get_hopping(t, mRange, nRange, 1, 2, -1, -1)));
tb.ty = -real(0.5 * (get_hopping(t, mRange, nRange, 1, 2, -1, 0) + get_hopping(t, mRange, nRange, 1, 2, 0, -1)));
tb.tAd = -real(0.5 * (get_hopping(t, mRange, nRange, 1, 1, 1, 0) + get_hopping(t, mRange, nRange, 1, 1, 0, 1)));
tb.tBd = -real(0.5 * (get_hopping(t, mRange, nRange, 2, 2, 1, 0) + get_hopping(t, mRange, nRange, 2, 2, 0, 1)));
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

function vector = tb_to_vector(tb)
vector = [tb.epsilonA; tb.epsilonB; tb.tx; tb.ty; tb.tAd; tb.tBd; tb.tA2x; tb.tA2y; tb.tB2x; tb.tB2y; tb.Delta];
end

function summary = summarize_report(report)
names = {'oneDimensional', 'separable', 'deepLattice', 'symmetry', ...
    'bandReconstruction', 'matrixElement', 'convergence', 'longRangeTail'};
passes = false(size(names));
for idx = 1:numel(names)
    passes(idx) = report.(names{idx}).pass;
end
summary = struct('names', {names}, 'passes', passes, 'allPassed', all(passes));
end

function print_summary(summary)
fprintf('\nSummary:\n');
for idx = 1:numel(summary.names)
    fprintf('  %-22s %s\n', summary.names{idx}, pass_label(summary.passes(idx)));
end
fprintf('  %-22s %s\n', 'all', pass_label(summary.allPassed));
end

function label = pass_label(value)
if value
    label = 'PASS';
else
    label = 'FAIL';
end
end
