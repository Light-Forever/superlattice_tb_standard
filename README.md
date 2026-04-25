# Superlattice TB Standard

This folder contains the current standard workflow for extracting the
two-sublattice tight-binding parameters of the 2D checkerboard superlattice

```text
V(x,y)=-(Vx cos^2(x) + Vy cos^2(y) + Vint cos(x) cos(y)).
```

The standard method is a strict full-`U(2)` Marzari-Vanderbilt MLWF workflow:

1. Solve the continuous Hamiltonian with a plane-wave expansion.
2. Build the isolated two-band subspace.
3. Minimize a discrete MV spread functional over full `U(2)` gauge rotations.
4. Fourier transform the gauge-fixed two-band Hamiltonian to TB matrix elements.
5. Report the named parameters
   `epsilonA`, `epsilonB`, `Delta`, `tx`, `ty`, `tAd`, `tBd`,
   `tA2x`, `tA2y`, `tB2x`, and `tB2y`.

## Files

- `calculate_superlattice_tb_parameters.m` is the standard calculation function.
- `main_calculate_superlattice_tb.m` is the script entry for routine calculations.
- `run_superlattice_tb_standard_benchmarks.m` runs validation benchmarks.
- `private/` contains the required numerical helpers only.

## Example

```matlab
cd('D:/huzhongshu/code/AICoding/BasicParameters/superlattice_tb_standard');
run('main_calculate_superlattice_tb.m');
```

or call the function directly:

```matlab
cfg = struct('Vx',6,'Vy',6,'Vint',2,'npw',4,'nk',15);
result = calculate_superlattice_tb_parameters(cfg);
disp(result.tb);
```

Run benchmarks with:

```matlab
report = run_superlattice_tb_standard_benchmarks();
```
