# Shastry–Sutherland model: a rational nine-dimer certificate

Certificate SHA-256: `6ca051f822af9b50bf76d5f37aac025604ead830cbbd6fde5fd4e72c80be8c8d`.

The verified certificate proves the following operator inequality on every square-lattice torus of dimensions `2Lx` by `2Ly`, with both half-periods at least 4:

```math
H(63/100)+3N I/8 \succeq 0.
```

The diagonal exchange is one and the square-edge exchange is 63/100 (spin-1/2 convention $\mathbf{S}_i = \boldsymbol{\sigma}_i / 2$, with $N = 4 L_x L_y = 2 N_d$ sites). The product of diagonal singlets has energy exactly `-3N/8`. Positivity at this coupling implies positivity throughout the interval from zero to 63/100 by convexity.

## Verify

Run from this directory with Python 3.11 or later. No packages, network access, precomputed matrices or external solvers are required.

```sh
python3 -B verify.py
```

The checker uses up to four worker processes. A successful run prints eight triangular-factor digests followed by `PASS`, the reduced coupling and the input SHA-256. It performs the arithmetic again on each run. The 48,619-dimensional complement of the singlet product is the expensive part. The standard-library run took about 16 minutes 30 seconds on the test host. The optional integer accelerator took about 25–31 seconds on that host.

Two small independent checks are available:

```sh
python3 -B scratch/lattice.py
python3 -B scratch/check_basis.py
```

The first checks rectangular bond covers and the half-coupling triangle identity. The second derives the primitive operator matrices directly from spin permutations.

## Files

- `certificate.json` gives the nine addresses, rational coupling, common denominator and 419 weighted operator words. The local Gram witness is encoded by the integer recurrence in `Proof.md`, not a dense array of rounded eigenvectors. The eight reference digests in `verify.py` pin the regenerated factors.
- `verify.py` checks the unit cell, exact cancellation of extra terms, vacuum, symmetry decomposition and every integer Gram remainder. It rejects noninteger JSON numbers and uses explicit exceptions, not optimization-dependent assertions.
- `Proof.md` derives the result, including why the rectangular torus need not have a rotation symmetry.
- `log.md` records the discovery procedure and checks. The numerical search never enters the proof.

## Optional integer accelerator

On a little-endian host with a C++17 compiler the following uses the same Python geometry and symmetry reduction, but performs the Gram recurrence by blocked integer matrix updates rather than packed Python integers. The executable is temporary. Compare its factor digests with the standard-library run.

```sh
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
clang++ -O3 -std=c++17 -mcpu=native scratch/gram.cpp -o "$work/gram"
python3 -B scratch/fast.py "$work/gram"
```

## Published background

- B. S. Shastry and B. Sutherland, “Exact ground state of a quantum mechanical antiferromagnet,” Physica B+C 108 (1981), 1069–1070. DOI `10.1016/0378-4363(81)90838-X`.
- U. Löw and E. Müller-Hartmann, “Exact Bounds on the Critical Frustration in the Shastry–Sutherland Model,” Journal of Low Temperature Physics 126 (2002), 1135–1145. DOI `10.1023/A:1013871430856`; Erratum, Journal of Low Temperature Physics 127 (2002), 289–291. DOI `10.1023/A:1017493410294`.
