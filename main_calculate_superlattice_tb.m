%% main_calculate_superlattice_tb.m
% Standard strict-MV-MLWF calculation for the 2D checkerboard superlattice.

clear;
clc;
close all;

thisDir = fileparts(mfilename('fullpath'));
addpath(thisDir);

%% Physical parameters, in recoil units Er
Vx = 6.0;
Vy = 6.0;
Vint = 2.0;

lambdaLaser = 1064e-9;      % m
massRb87 = 1.44316060e-25;  % kg
hPlanck = 6.62607015e-34;   % J s

%% Numerical parameters
npw = 4;
nk = 15;
maxIter = 2;
siteMaxIter = 12;
stepScale = 0.20;
spreadTol = 1e-8;
wannierGridPoints = 111;
tailRange = 2;

%% Calculation
cfg = struct( ...
    'Vx', Vx, 'Vy', Vy, 'Vint', Vint, ...
    'npw', npw, 'nk', nk, ...
    'maxIter', maxIter, ...
    'siteMaxIter', siteMaxIter, ...
    'stepScale', stepScale, ...
    'spreadTol', spreadTol, ...
    'wannierGridPoints', wannierGridPoints, ...
    'tailRange', tailRange);

result = calculate_superlattice_tb_parameters(cfg);
recoilHz = hPlanck / (2 * massRb87 * lambdaLaser^2);

fprintf('============================================================\n');
fprintf('Standard strict-MV-MLWF superlattice TB parameters\n');
fprintf('============================================================\n');
fprintf('Vx = %.3f Er, Vy = %.3f Er, Vint = %.3f Er\n', Vx, Vy, Vint);
fprintf('npw = %d, nk = %d, recoil = %.6f Hz\n\n', npw, nk, recoilHz);
print_tb(result.tb, recoilHz);
fprintf('max band error = %.6e Er\n', result.diagnostics.maxBandError);
fprintf('MV spread      = %.6g -> %.6g\n', ...
    result.diagnostics.initialSpread, result.diagnostics.finalSpread);
fprintf('centers        = A(%.4f, %.4f), B(%.4f, %.4f)\n', ...
    result.strictMlwf.finalCenters(1, 1), result.strictMlwf.finalCenters(1, 2), ...
    result.strictMlwf.finalCenters(2, 1), result.strictMlwf.finalCenters(2, 2));

function print_tb(tb, recoilHz)
fields = {'epsilonA', 'epsilonB', 'Delta', 'tx', 'ty', ...
    'tAd', 'tBd', 'tA2x', 'tA2y', 'tB2x', 'tB2y'};
for idx = 1:numel(fields)
    name = fields{idx};
    fprintf('%-8s = %+12.8f Er = %+12.6f Hz\n', name, tb.(name), tb.(name) * recoilHz);
end
fprintf('\n');
end
