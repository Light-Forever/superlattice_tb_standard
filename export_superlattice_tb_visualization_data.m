function [data, result] = export_superlattice_tb_visualization_data(cfg, outputFile)
%EXPORT_SUPERLATTICE_TB_VISUALIZATION_DATA Export a compact JSON file for HTML visualization.

if nargin < 1 || isempty(cfg)
    cfg = struct();
end

thisDir = fileparts(mfilename('fullpath'));
if nargin < 2 || isempty(outputFile)
    outputFile = fullfile(thisDir, 'visualization_data', 'superlattice_tb_default.json');
end

result = calculate_superlattice_tb_parameters(cfg);
data = build_visualization_data(result);
write_json(outputFile, data);

fprintf('Visualization data written to:\n%s\n', outputFile);
end

function data = build_visualization_data(result)
tb = result.tb;
cfg = result.cfg;

data = struct();
data.schema = 'superlattice_tb_visualization_v1';
data.generatedAt = datestr(now, 'yyyy-mm-dd HH:MM:SS');
recoilHz = rb87_1064_recoil_hz();
data.units = struct('energy', 'Er', 'frequency', 'Hz', 'length', '1/k');
data.physical = struct('atom', 'Rb87', 'laserWavelengthNm', 1064, 'recoilHz', recoilHz);
data.cfg = keep_cfg_fields(cfg);
data.tb = tb;
data.tbHz = scale_struct(tb, recoilHz);
data.diagnostics = struct( ...
    'maxBandError', result.diagnostics.maxBandError, ...
    'maxBandErrorHz', result.diagnostics.maxBandError * recoilHz, ...
    'initialSpread', result.diagnostics.initialSpread, ...
    'finalSpread', result.diagnostics.finalSpread, ...
    'finalCenters', result.strictMlwf.finalCenters);
data.potential = build_potential_grid(cfg, 141);
data.lattice = build_lattice_geometry(tb);
data.highSymmetry = build_high_symmetry_bands(cfg, tb, 80, 6);
data.wannier = build_wannier_payload(result.wannier, 61);
end

function recoilHz = rb87_1064_recoil_hz()
hPlanck = 6.62607015e-34;
massRb87 = 1.44316060e-25;
lambdaLaser = 1064e-9;
recoilHz = hPlanck / (2 * massRb87 * lambdaLaser^2);
end

function output = scale_struct(input, factor)
fields = fieldnames(input);
output = struct();
for idx = 1:numel(fields)
    output.(fields{idx}) = input.(fields{idx}) * factor;
end
end

function cfgOut = keep_cfg_fields(cfg)
names = {'Vx', 'Vy', 'Vint', 'npw', 'nk', 'maxIter', 'siteMaxIter', ...
    'stepScale', 'spreadTol', 'wannierGridPoints', 'tailRange'};
cfgOut = struct();
for idx = 1:numel(names)
    name = names{idx};
    if isfield(cfg, name)
        cfgOut.(name) = cfg.(name);
    end
end
end

function potential = build_potential_grid(cfg, nGrid)
x = linspace(-0.5 * pi, 3.5 * pi, nGrid);
y = linspace(-0.5 * pi, 3.5 * pi, nGrid);
[X, Y] = meshgrid(x, y);
V = -(cfg.Vx * cos(X).^2 + cfg.Vy * cos(Y).^2 + cfg.Vint * cos(X) .* cos(Y));

potential = struct();
potential.x = x;
potential.y = y;
potential.values = V;
potential.min = min(V, [], 'all');
potential.max = max(V, [], 'all');
end

function lattice = build_lattice_geometry(tb)
sites = repmat(struct('x', 0, 'y', 0, 'sublattice', 'A'), 0, 1);
count = 0;
for mx = -1:4
    for my = -1:4
        count = count + 1;
        sites(count).x = mx * pi;
        sites(count).y = my * pi;
        if mod(mx + my, 2) == 0
            sites(count).sublattice = 'A';
        else
            sites(count).sublattice = 'B';
        end
    end
end

arrows = [ ...
    make_arrow(0, 0, pi, 0, 't_x', tb.tx, 'AB x'); ...
    make_arrow(0, 0, 0, pi, 't_y', tb.ty, 'AB y'); ...
    make_arrow(0, 0, pi, pi, 't_{Ad}', tb.tAd, 'AA diagonal'); ...
    make_arrow(pi, 0, 0, pi, 't_{Bd}', tb.tBd, 'BB diagonal'); ...
    make_arrow(0, 2 * pi, 2 * pi, 2 * pi, 't_{A2x}', tb.tA2x, 'AA 2x'); ...
    make_arrow(2 * pi, 0, 2 * pi, 2 * pi, 't_{A2y}', tb.tA2y, 'AA 2y'); ...
    make_arrow(pi, 0, 3 * pi, 0, 't_{B2x}', tb.tB2x, 'BB 2x'); ...
    make_arrow(pi, 0, pi, 2 * pi, 't_{B2y}', tb.tB2y, 'BB 2y')];

lattice = struct();
lattice.sites = sites;
lattice.arrows = arrows;
end

function arrow = make_arrow(x1, y1, x2, y2, symbol, value, labelText)
arrow = struct('x1', x1, 'y1', y1, 'x2', x2, 'y2', y2, ...
    'symbol', symbol, 'value', value, 'label', labelText);
end

function highSymmetry = build_high_symmetry_bands(cfg, tb, pointsPerSegment, bandCount)
nodes = [0, 0; 0.5, 0; 0.5, 0.5; 0, 0];
labels = {'\Gamma', 'X', 'M', '\Gamma'};

q1 = [];
q2 = [];
xPath = [];
nodePositions = zeros(1, size(nodes, 1));
distance = 0;

for segment = 1:size(nodes, 1) - 1
    startNode = nodes(segment, :);
    endNode = nodes(segment + 1, :);
    if segment == 1
        tValues = linspace(0, 1, pointsPerSegment);
    else
        tValues = linspace(0, 1, pointsPerSegment + 1);
        tValues = tValues(2:end);
    end
    for idx = 1:numel(tValues)
        t = tValues(idx);
        q = (1 - t) * startNode + t * endNode;
        if isempty(q1)
            step = 0;
        else
            previous = [q1(end), q2(end)];
            step = norm(q - previous);
        end
        distance = distance + step;
        q1(end + 1, 1) = q(1); %#ok<AGROW>
        q2(end + 1, 1) = q(2); %#ok<AGROW>
        xPath(end + 1, 1) = distance; %#ok<AGROW>
    end
    nodePositions(segment + 1) = distance;
end

bandsPwe = zeros(numel(q1), bandCount);
for idx = 1:numel(q1)
    kx = q1(idx) + q2(idx);
    ky = q1(idx) - q2(idx);
    H = build_superlattice_pwe_hamiltonian(cfg.Vx, cfg.Vy, cfg.Vint, cfg.npw, kx, ky);
    values = sort(real(eig(full(H))), 'ascend');
    bandsPwe(idx, :) = values(1:bandCount);
end
bandsTbGrid = evaluate_named_tb_bands(tb, q1, q2);
bandsTb = reshape(bandsTbGrid, [], 2);

highSymmetry = struct();
highSymmetry.labels = labels;
highSymmetry.nodePositions = nodePositions;
highSymmetry.x = xPath;
highSymmetry.q1 = q1;
highSymmetry.q2 = q2;
highSymmetry.bandsPwe = bandsPwe;
highSymmetry.bandsTb = bandsTb;
highSymmetry.maxError = max(abs(bandsTb - bandsPwe(:, 1:2)), [], 'all');
highSymmetry.pweBandCount = bandCount;
end

function payload = build_wannier_payload(wannier, maxGrid)
x = wannier.x;
y = wannier.y;
psiA = wannier.psiA;
psiB = wannier.psiB;

squareLimit = min(max(abs(x)), max(abs(y)));
xKeep = find(x >= -squareLimit & x <= squareLimit);
yKeep = find(y >= -squareLimit & y <= squareLimit);
x = x(xKeep);
y = y(yKeep);
psiA = psiA(yKeep, xKeep);
psiB = psiB(yKeep, xKeep);

stride = max(1, ceil(numel(x) / maxGrid));
indicesX = 1:stride:numel(x);
indicesY = 1:stride:numel(y);

densityA = abs(psiA(indicesY, indicesX)).^2;
densityB = abs(psiB(indicesY, indicesX)).^2;
phaseA = angle(psiA(indicesY, indicesX));
phaseB = angle(psiB(indicesY, indicesX));

payload = struct();
payload.x = x(indicesX);
payload.y = y(indicesY);
payload.densityA = densityA;
payload.densityB = densityB;
payload.phaseA = phaseA;
payload.phaseB = phaseB;
end

function write_json(outputFile, data)
outputDir = fileparts(outputFile);
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

try
    jsonText = jsonencode(data, 'PrettyPrint', true);
catch
    jsonText = jsonencode(data);
end

fileId = fopen(outputFile, 'w', 'n', 'UTF-8');
if fileId < 0
    error('Cannot open output file: %s', outputFile);
end
cleanup = onCleanup(@() fclose(fileId));
fprintf(fileId, '%s', jsonText);
end
