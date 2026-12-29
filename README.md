# bpmr_gen

Quantum Monte Carlo for arbitrary fermionic Hamiltonians in the permutation matrix representation (PMR).

The program takes a Hamiltonian as a list of products of creation and annihilation operators with real or complex coefficients, and computes its thermal averages and average sign. One executable handles hopping, pairing, density-density, electronic structure and higher-order terms, with or without particle-number conservation. The permutations, the fundamental cycles and the Monte Carlo updates are generated from the input. Imaginary time is not discretized.

The algorithm does not remove the fermionic sign problem. Check the average sign, the warnings and the scatter among independent chains in every calculation.

## Quick start

A C++17 compiler is needed. The Python tools need NumPy.

```bash
make          # builds src/bpmr_gen
make test     # compares four Hamiltonians with exact diagonalization
make inputs   # unpacks the molecular input files
```

One simulation of a three-mode pairing Hamiltonian:

```bash
./src/bpmr_gen --spec examples/pairing_3modes.spec --beta 2 --seed 1 --worm 1 --sub 1 --loop 0
```

Eight independent chains for water in the STO-3G basis, followed by averaging:

```bash
python3 tools/run_chains.py inputs/molecules/water.spec 1.5 -- --molecular 1 --kappa 0.35 --therm 20000 --sweeps 200000
```

Exact thermal averages of a small system, traced over the whole space or sector:

```bash
python3 tools/spec_ed.py examples/pairing_3modes.spec --betas 2 --full --sign
```

## Input file

```
comp F                          one line per fermionic mode
canonical 0                     1 fixes the particle number at that of the initial state
root 0 0 0                      occupations of the initial state
term pair 0.55 0 2 cd 0 cd 1    tag, Re, Im, number of operators, operators with their modes
term pair 0.55 0 2 c 1 c 0      the Hermitian conjugate is listed explicitly
obs N 1 1 n 0                   diagonal observable: name, coefficient, number of operators, operators
```

`cd`, `c` and `n` denote creation, annihilation and number operators, which act from right to left. Terms with the same tag are grouped in the reported off-diagonal energies. A `conserve` line, in the format of `obs`, fixes a further conserved quantity, e.g., the spin projection.

## Main options

| Option | Meaning |
|---|---|
| `--spec`, `--beta`, `--seed` | input file, inverse temperature, random seed |
| `--therm`, `--sweeps`, `--steps` | thermalization sweeps, production sweeps, attempted updates per sweep (0: automatic) |
| `--bins`, `--rawbins 1` | number of bins, print the sums of each bin |
| `--worm 1` | sample open walks alongside closed ones |
| `--mu`, `--kappa` | weight of open walks, `mu * kappa^d` for end points differing in `d` modes |
| `--sub 1` | completion of fundamental cycles |
| `--loop 1` | insertion and removal of closed segments |
| `--molecular 1` | mode for electronic structure Hamiltonians, see below |
| `--insert FILE` | measure an off-diagonal observable on open walks, e.g., `examples/density_matrix_element.op` with `examples/hopping_3modes.spec` |

The averages do not depend on `mu` and `kappa`, but the statistical errors do. For larger systems `mu` should be reduced until the walks close often.

`--molecular 1` is intended for Hamiltonians with many terms which conserve the number of electrons of either spin. It accepts up to 64 modes, ordered with alternating spins, and traces over all determinants with the spin populations of the initial state. Open walks are always sampled in this mode.

Without open walks, the trace may be restricted to the states that the terms of the Hamiltonian connect to the initial state. `tools/spec_ed.py` traces over the same states unless `--full` is given.

## Output

`RESULT` gives each average followed by its estimated error: the energy `E`, the mean expansion order `q`, the off-diagonal energy of each tag (`H_...`), and the diagonal observables. `PHASE` gives the real and imaginary parts of the average sign, each followed by its error. `closed_frac` is the fraction of closed walks. A line starting with `WARNING` indicates that the estimates should not be used without further checks.

## Input files supplied

`inputs/molecules` (compressed; the `.info` files give the geometry, the basis and the nuclear energy, which is excluded):
- `H4`-`H20`, `L4`-`L20`: hydrogen chains in canonical Hartree-Fock orbitals and in orthogonalized atomic orbitals
- `water`, `methane`, `n2`, `ethylene`, `co2`: STO-3G basis
- `o2_triplet`, `n2_1.10`-`n2_2.50` (bond length in angstrom): STO-3G basis
- `water_631g`: 6-31G basis

`inputs/lattice_and_random`:
- `hubbard`, `assisted`: Hubbard triangle, without and with density-assisted and pair hopping
- `assisted_2x3`, `assisted_2x4`: larger clusters of the same model
- `pairing`, `pairing_ring8`-`pairing_ring24`, `pairing_open16`, `pairing_open32`: rings and open chains with complex hopping and pair creation
- `random2`, `random3`: random Hamiltonians with up to two- and three-body terms
- `mixed3`, `mixed_random8`-`mixed_random12`: random Hamiltonians that do not conserve the particle number
- `pip_3x4`-`pip_6x6`: spinless fermions on open two-dimensional clusters with p+ip pair creation, neighbor repulsion and a three-body term. The `.obs` files are for `--insert`: the real part of the result is the pairing amplitude on neighboring sites, and the imaginary part is the one-body density matrix element across the plaquette diagonals

For example, on the 12-mode cluster:

```bash
./src/bpmr_gen --spec inputs/lattice_and_random/pip_3x4.spec --beta 0.5 --seed 1 --therm 200000 --sweeps 2000000 --worm 1 --sub 1 --loop 0 --mu 5e-3 --insert inputs/lattice_and_random/pip_3x4.obs
```

The result is given in the `INSERT_BIN` lines, one per bin: bin, sweeps, number of contributing walks, real and imaginary parts of the numerator, real and imaginary parts of the denominator. The average is the sum of the numerators over all bins divided by the sum of the denominators.

## Origin and license

`src/bpmr_gen.cpp` is derived from the general sampler of [upmr-qmc](https://github.com/itay-hen/upmr-qmc), with which it shares the input format. MIT license, see `LICENSE`.
