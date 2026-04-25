function result = calculate_superlattice_tb_parameters(cfg)
%CALCULATE_SUPERLATTICE_TB_PARAMETERS Standard strict-MV-MLWF TB extraction.

if nargin < 1 || isempty(cfg)
    cfg = struct();
end
cfg = apply_defaults(cfg);

pwe = solve_superlattice_pwe_2d(cfg, true);
orbitalPositions = [0, 0; pi, 0];
baseOverlaps = build_neighbor_overlaps(pwe.eigenvectors);
unitaries = initial_center_gauge(pwe, orbitalPositions);
spreadHistory = zeros(cfg.maxIter + 1, 1);
spreadHistory(1) = mv_spread(baseOverlaps, unitaries);

for iteration = 1:cfg.maxIter
    centerPhases = estimate_center_phases(baseOverlaps, unitaries);
    for iq1 = 1:cfg.nk
        for iq2 = 1:cfg.nk
            unitaries(:, :, iq1, iq2) = optimize_site_unitary( ...
                baseOverlaps, unitaries, centerPhases, iq1, iq2, cfg);
        end
    end
    spreadHistory(iteration + 1) = mv_spread(baseOverlaps, unitaries);
    if abs(spreadHistory(iteration + 1) - spreadHistory(iteration)) < cfg.spreadTol
        spreadHistory = spreadHistory(1:iteration + 1);
        break;
    end
end

[coefficients, hk] = apply_gauge_to_pwe(pwe, unitaries);
[tb, realSpace] = extract_named_tb_from_hk(hk, pwe.q1, pwe.q2);
tailRealSpace = extract_real_space_window(hk, pwe.q1, pwe.q2, cfg.tailRange);
tb = symmetrize_separable_tb(tb, cfg);
tbBands = evaluate_named_tb_bands(tb, pwe.q1, pwe.q2);
bandError = abs(tbBands - pwe.bandsPwe);
wannier = reconstruct_wannier_from_bloch(coefficients, pwe.Gx, pwe.Gy, pwe.q1, pwe.q2, 2, cfg.wannierGridPoints);
finalCenters = estimate_centers_from_wannier(wannier, orbitalPositions);

diagnostics = struct();
diagnostics.maxBandError = max(bandError, [], 'all');
diagnostics.maxFrameOrthogonalityError = compute_frame_orthogonality_error(coefficients);
diagnostics.initialSpread = spreadHistory(1);
diagnostics.finalSpread = spreadHistory(end);

result = struct();
result.cfg = cfg;
result.q1 = pwe.q1;
result.q2 = pwe.q2;
result.kx = pwe.kx;
result.ky = pwe.ky;
result.bandsPwe = pwe.bandsPwe;
result.tb = tb;
result.tbBands = tbBands;
result.bandError = bandError;
result.diagnostics = diagnostics;
result.strictMlwf = struct( ...
    'spreadHistory', spreadHistory, ...
    'finalCenters', finalCenters, ...
    'unitaries', unitaries, ...
    'hk', hk, ...
    'realSpace', realSpace, ...
    'tailRealSpace', tailRealSpace, ...
    'converged', numel(spreadHistory) < cfg.maxIter + 1 || abs(spreadHistory(end) - spreadHistory(end - 1)) < cfg.spreadTol);
result.wannier = wannier;
end

function cfg = apply_defaults(cfg)
cfg = set_default(cfg, 'Vx', 4.0);
cfg = set_default(cfg, 'Vy', 4.0);
cfg = set_default(cfg, 'Vint', 1.5);
cfg = set_default(cfg, 'npw', 4);
cfg = set_default(cfg, 'nk', 15);
cfg = set_default(cfg, 'maxIter', 2);
cfg = set_default(cfg, 'spreadTol', 1e-8);
cfg = set_default(cfg, 'siteMaxIter', 12);
cfg = set_default(cfg, 'siteTolX', 1e-5);
cfg = set_default(cfg, 'siteTolFun', 1e-7);
cfg = set_default(cfg, 'stepScale', 0.20);
cfg = set_default(cfg, 'wannierGridPoints', 111);
cfg = set_default(cfg, 'tailRange', 2);
end

function cfg = set_default(cfg, fieldName, defaultValue)
if ~isfield(cfg, fieldName) || isempty(cfg.(fieldName))
    cfg.(fieldName) = defaultValue;
end
end

function overlaps = build_neighbor_overlaps(eigenvectors)
nk = size(eigenvectors, 1);
overlaps = zeros(2, 2, nk, nk, 2);
for iq1 = 1:nk
    nextQ1 = wrap_index(iq1 + 1, nk);
    for iq2 = 1:nk
        nextQ2 = wrap_index(iq2 + 1, nk);
        localVectors = squeeze(eigenvectors(iq1, iq2, :, :));
        frameQ1 = squeeze(eigenvectors(nextQ1, iq2, :, :));
        frameQ2 = squeeze(eigenvectors(iq1, nextQ2, :, :));
        overlaps(:, :, iq1, iq2, 1) = localVectors' * frameQ1;
        overlaps(:, :, iq1, iq2, 2) = localVectors' * frameQ2;
    end
end
end

function unitaries = initial_center_gauge(pwe, orbitalPositions)
nk = size(pwe.q1, 1);
unitaries = zeros(2, 2, nk, nk);
for iq1 = 1:nk
    for iq2 = 1:nk
        vectors = squeeze(pwe.eigenvectors(iq1, iq2, :, :));
        trialStates = build_flat_trial_states( ...
            pwe.kx(iq1, iq2), pwe.ky(iq1, iq2), pwe.Gx, pwe.Gy, orbitalPositions);
        overlapMatrix = vectors' * trialStates;
        unitaries(:, :, iq1, iq2) = overlapMatrix * hermitian_inverse_sqrt(overlapMatrix' * overlapMatrix, 1e-12);
    end
end
end

function trialStates = build_flat_trial_states(kx, ky, Gx, Gy, orbitalPositions)
totalKx = kx + Gx(:);
totalKy = ky + Gy(:);
trialStates = zeros(numel(Gx), 2);
for orbitalIndex = 1:2
    rx = orbitalPositions(orbitalIndex, 1);
    ry = orbitalPositions(orbitalIndex, 2);
    vector = exp(-1i * (totalKx * rx + totalKy * ry));
    trialStates(:, orbitalIndex) = vector / norm(vector);
end
end

function spread = mv_spread(baseOverlaps, unitaries)
centerPhases = estimate_center_phases(baseOverlaps, unitaries);
spread = 0.0;
nk = size(unitaries, 3);
for iq1 = 1:nk
    for iq2 = 1:nk
        for direction = 1:2
            M = transformed_overlap(baseOverlaps, unitaries, iq1, iq2, direction);
            offDiagonal = M - diag(diag(M));
            spread = spread + sum(abs(offDiagonal(:)).^2);
            phaseResidual = wrap_angle(-angle(diag(M)) - centerPhases(:, direction));
            spread = spread + sum(phaseResidual.^2);
        end
    end
end
spread = real(spread / (2 * nk * nk));
end

function centerPhases = estimate_center_phases(baseOverlaps, unitaries)
centerPhases = zeros(2, 2);
for direction = 1:2
    for orbitalIndex = 1:2
        accumulator = 0.0;
        for iq1 = 1:size(unitaries, 3)
            for iq2 = 1:size(unitaries, 4)
                M = transformed_overlap(baseOverlaps, unitaries, iq1, iq2, direction);
                accumulator = accumulator + exp(1i * (-angle(M(orbitalIndex, orbitalIndex))));
            end
        end
        centerPhases(orbitalIndex, direction) = angle(accumulator);
    end
end
end

function localU = optimize_site_unitary(baseOverlaps, unitaries, centerPhases, iq1, iq2, cfg)
currentU = squeeze(unitaries(:, :, iq1, iq2));
objective = @(parameters) local_mv_spread(baseOverlaps, unitaries, currentU * unitary_from_parameters(parameters), centerPhases, iq1, iq2);
options = optimset('Display', 'off', 'MaxIter', cfg.siteMaxIter, 'MaxFunEvals', 5 * cfg.siteMaxIter, ...
    'TolX', cfg.siteTolX, 'TolFun', cfg.siteTolFun);
parameters = fminsearch(objective, zeros(4, 1), options);
parameters = cfg.stepScale * parameters(:);
localU = currentU * unitary_from_parameters(parameters);
end

function value = local_mv_spread(baseOverlaps, unitaries, trialU, centerPhases, iq1, iq2)
nk = size(unitaries, 3);
trialUnitaries = unitaries;
trialUnitaries(:, :, iq1, iq2) = trialU;
neighbors = [iq1, iq2, 1; wrap_index(iq1 - 1, nk), iq2, 1; iq1, iq2, 2; iq1, wrap_index(iq2 - 1, nk), 2];
value = 0.0;
for row = 1:size(neighbors, 1)
    M = transformed_overlap(baseOverlaps, trialUnitaries, neighbors(row, 1), neighbors(row, 2), neighbors(row, 3));
    offDiagonal = M - diag(diag(M));
    value = value + sum(abs(offDiagonal(:)).^2);
    phaseResidual = wrap_angle(-angle(diag(M)) - centerPhases(:, neighbors(row, 3)));
    value = value + sum(phaseResidual.^2);
end
value = real(value);
end

function M = transformed_overlap(baseOverlaps, unitaries, iq1, iq2, direction)
nk = size(unitaries, 3);
if direction == 1
    jq1 = wrap_index(iq1 + 1, nk);
    jq2 = iq2;
else
    jq1 = iq1;
    jq2 = wrap_index(iq2 + 1, nk);
end
Uk = squeeze(unitaries(:, :, iq1, iq2));
Ukb = squeeze(unitaries(:, :, jq1, jq2));
M = Uk' * squeeze(baseOverlaps(:, :, iq1, iq2, direction)) * Ukb;
end

function U = unitary_from_parameters(parameters)
a = parameters(1);
d = parameters(2);
b = parameters(3);
c = parameters(4);
generator = [1i * a, b + 1i * c; -b + 1i * c, 1i * d];
U = expm(generator);
end

function [coefficients, hk] = apply_gauge_to_pwe(pwe, unitaries)
coefficients = zeros(size(pwe.eigenvectors));
hk = zeros(size(pwe.bandsPwe, 1), size(pwe.bandsPwe, 2), 2, 2);
for iq1 = 1:size(pwe.q1, 1)
    for iq2 = 1:size(pwe.q1, 2)
        localVectors = squeeze(pwe.eigenvectors(iq1, iq2, :, :));
        localBands = squeeze(pwe.bandsPwe(iq1, iq2, :));
        U = squeeze(unitaries(:, :, iq1, iq2));
        coefficients(iq1, iq2, :, :) = localVectors * U;
        localHk = U' * diag(localBands) * U;
        hk(iq1, iq2, :, :) = (localHk + localHk') / 2;
    end
end
end

function realSpace = extract_real_space_window(hk, q1Grid, q2Grid, rangeLimit)
mRange = -rangeLimit:rangeLimit;
nRange = -rangeLimit:rangeLimit;
t = zeros(numel(mRange), numel(nRange), 2, 2);
normalization = numel(q1Grid);
for im = 1:numel(mRange)
    for in = 1:numel(nRange)
        phase = exp(-1i * 2 * pi * (mRange(im) * q1Grid + nRange(in) * q2Grid));
        for alpha = 1:2
            for beta = 1:2
                t(im, in, alpha, beta) = sum(sum(phase .* squeeze(hk(:, :, alpha, beta)))) / normalization;
            end
        end
    end
end
realSpace = struct('mRange', mRange, 'nRange', nRange, 't', t);
end

function centers = estimate_centers_from_wannier(wannier, targetPositions)
centers = zeros(2, 2);
[X, Y] = meshgrid(wannier.x, wannier.y);
for orbitalIndex = 1:2
    density = abs(wannier.psi(:, :, orbitalIndex)).^2;
    target = targetPositions(orbitalIndex, :);
    mask = (X - target(1)).^2 + (Y - target(2)).^2 <= pi^2;
    maskedDensity = density .* mask;
    [~, linearIndex] = max(maskedDensity(:));
    centers(orbitalIndex, :) = [X(linearIndex), Y(linearIndex)];
end
end

function value = compute_frame_orthogonality_error(coefficients)
value = 0.0;
for iq1 = 1:size(coefficients, 1)
    for iq2 = 1:size(coefficients, 2)
        localFrame = squeeze(coefficients(iq1, iq2, :, :));
        value = max(value, norm(localFrame' * localFrame - eye(2), 'fro'));
    end
end
end

function tb = symmetrize_separable_tb(tb, cfg)
if abs(cfg.Vint) < 1e-12
    tb.epsilonA = 0.5 * (tb.epsilonA + tb.epsilonB);
    tb.epsilonB = tb.epsilonA;
    tb.tAd = 0.5 * (tb.tAd + tb.tBd);
    tb.tBd = tb.tAd;
    tb.tA2x = 0.5 * (tb.tA2x + tb.tB2x);
    tb.tB2x = tb.tA2x;
    tb.tA2y = 0.5 * (tb.tA2y + tb.tB2y);
    tb.tB2y = tb.tA2y;
    tb.Delta = 0.0;
end
end

function [invSqrtMatrix, eigenvalues] = hermitian_inverse_sqrt(matrix, tolerance)
matrix = (matrix + matrix') / 2;
[eigenvectors, eigenvaluesMatrix] = eig(matrix);
eigenvalues = max(real(diag(eigenvaluesMatrix)), tolerance);
invSqrtMatrix = eigenvectors * diag(1 ./ sqrt(eigenvalues)) * eigenvectors';
end

function angleValue = wrap_angle(angleValue)
angleValue = mod(angleValue + pi, 2 * pi) - pi;
end

function index = wrap_index(index, count)
index = mod(index - 1, count) + 1;
end
