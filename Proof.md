# A nine-dimer local inequality

Certificate SHA-256: `6ca051f822af9b50bf76d5f37aac025604ead830cbbd6fde5fd4e72c80be8c8d`.

## Statement

Take the square torus of periods `2Lx` and `2Ly`, with both half-periods at least 4, giving $N = 4 L_x L_y = 2 N_d$ spin-1/2 sites ($\mathbf{S}_i = \boldsymbol{\sigma}_i / 2$). Put unit coupling on the orthogonal diagonals specified below and coupling 63/100 on the square edges. The claim is

```math
H(63/100)+3N I/8 \succeq 0.
```

The product of diagonal singlets attains equality. This is an energy bound, not a determination of the transition point.

## Dimer coordinates and arrows

Let a dimer have address `p=(u,v)` in the integer plane. Set `a=(u+v) mod 2`, using axis 0 for the u coordinate and axis 1 for v. In physical site coordinates the ends labeled by signs s are

```math
r_s(p)=(u+v+(1+s)/2, u-v+(1+(2a-1)s)/2),\qquad s=\pm1.
```

The lower left corner of the occupied plaquette is `(u+v,u-v)`. The dimer address periods are `(Lx,Lx)` and `(Ly,-Ly)`. The two parity classes have representatives `(0,0)` and `(1,0)` modulo physical translations by two sites along either axis. The four endpoint residues modulo two are distinct. Draw arrows from p to `q=p+b e_a` for both signs b. Connect each end of p to end `-b` of q. These are unit edges. Taking the lesser endpoint of each edge in lexicographic order, the eight triples (endpoint residues, edge axis) occur once each. `check_cell` verifies both counts on the infinite periodic pattern. Thus there are two outgoing triangles per dimer, with four edges altogether. There are also incoming triangles; no edge is counted twice.

Define the sum and difference of the two spins in plus, minus order by T and D. Use the following operator dictionary, with identity factors suppressed:

```math
n_p=\mathbf S_{p,+}\cdot\mathbf S_{p,-}+3I/4,
\quad t_{pq}=\mathbf T_p\cdot\mathbf T_q,
\quad d_{pq}=-b\mathbf T_p\cdot\mathbf D_q.
```

Only arrows are allowed for d. Since the two edges of an arrow sum to `(t+d)/2`, the shifted Hamiltonian is

```math
\sum_p n_p+\frac{g}{2}\sum_{p\to q}(t_{pq}+d_{pq}).
```

Here n is the triplet projector. Each primitive kills the all-singlet vector: n kills a singlet and the left T in either two-dimer factor does too. Hence any nonempty word and its reverse kill the product. As a normalization check, at half coupling a single shifted triangle is one fourth of the sum of its three transpositions. That sum squares to three times itself for three spin halves, as checked directly in `scratch/lattice.py`.

## Exact averaging identity

Write Q for the positive JSON denominator. An entry `[w,[F1,...,Fk]]` contributes

```math
\frac{w}{2Q}(F_1\cdots F_k+F_k\cdots F_1)
```

to the local operator A. Indices into `points` start at zero. To place A, choose an image z of address zero, swap the two address axes if z is odd, apply independent coordinate signs, then translate by z. Sum over all dimer addresses z and average over the four signs. This is a sum of embedded local operators, not an assumption that a rectangular torus admits a quarter-turn automorphism. Each patch embeds injectively: address differences have absolute coordinates at most two, and no nonzero period combination is that small.

The local dimer Hilbert spaces are placed with endpoint signs transformed along their transverse axes. Indeed an outgoing axis is carried to the outgoing axis at the image, and the incoming axis is the transverse one. A reversal of the target's transverse axis negates both its D and the signed arrow coefficient. Thus n, t and d transform just by moving their indices, with no extra sign. All embeddings preserve positivity.

For a word, anchor at the first index of the first factor. Subtract that address, put its outgoing axis first and take the lexicographic minimum over the four signs. This is `orbit`. Equal keys have identical sums: reanchoring changes the placement origin by a fixed signed offset for each choice of axes. For each new anchor image and each new sign pair there is exactly one inverse placement, obtained by undoing the change of frame and subtracting the resulting offset modulo periods. This argument uses no rotation of a period vector. It also applies to the reversed product in the symmetrization.

The integer coefficient totals by key are Q on the one-site n key and gQ on each of the single outgoing t and d keys, zero elsewhere. The verifier subtracts precisely these three reference entries and tests every balance. Each outgoing key averages the two arrows with equal weights. Consequently the placed sum of A is the shifted Hamiltonian, including its constant term.

## Complete local positivity test

The per-dimer orthonormal order is singlet, triplet plus, triplet zero, triplet minus. The singlet has the up-down component positive. The z component of T has diagonal `(0,1,0,-1)` and its raising operator has amplitude square root of two between neighboring triplet levels. The z component of D exchanges singlet and triplet zero. Its raising operator maps singlet to minus square root of two times triplet plus, and triplet minus to square root of two times singlet. Lowering is transpose. In the dot product the two transverse ladder amplitudes multiply with a factor one half, giving integers. `act` implements these rules. Applying words in both orders yields the integer matrix of `2Q A`.

All factors are rotation scalars. Nine pairs of spin halves have only integer total spins. Every irreducible multiplet contains a zero-magnetization state, and the scalar acts on its multiplicity space identically at each magnetic weight. Equivalently, any negative eigenspace is rotation invariant and must intersect magnetization zero. It suffices to check that sector, of dimension binomial(18,9) = 48620. Its first vector is the all-singlet vector, explicitly tested and removed.

The two address reflections and simultaneous interchange of up and down spins are commuting involutions. A reflection permutes dimer states and contributes a minus sign for each singlet with reversed ends. Spin interchange exchanges the two extreme triplets and negates each singlet. The verifier checks reflection invariance of the weighted word list, using only symmetry of t and commutation of n factors. Spin interchange preserves each scalar. Thus only one matrix row per signed orbit is needed.

For each of the eight characters, project an orbit representative by summing its signed images times the character. Discard a zero projection; otherwise divide by the representative coefficient. Nonzero vectors have entries plus or minus one on their orbit. Within a character their supports are disjoint; distinct characters are orthogonal. For such a vector of support size m, its matrix row against another projected vector equals m times the representative row against that vector by invariance. `split` builds precisely this congruence, checks symmetry, and checks that the dimensions exhaust 48619. No eigenvalue estimate is used.

## Integer Gram construction

For a block B of `2Q A` of order h, let

```math
X=2^{60}B/(16Q),\qquad M=\lfloor X\rfloor-hI.
```

The floor is entrywise. The symmetric difference X minus M has diagonal at least h and off-diagonal magnitudes below one, so is strictly diagonally dominant with positive diagonal. It remains to decompose the integer M.

Build an upper triangular integer R row by row. In row i take the remaining entries of M after subtracting products from all previous rows of R. From the diagonal subtract also the sum of absolute residuals already incurred in column i, obtaining p. With w entries left, reserve `1 + (w isqrt(p)) // 2`, require p larger than the reserve, and take r to be the integer square root of the difference. Set the diagonal of R to r. For each remaining entry v choose `f=(v+r//2)//r` and record the signed residual `v-rf`. This is exact integer division, including for negative v. Check that `p-r*r` exceeds the sum of absolute new residuals. Charge each of them in absolute value to its future column. The resulting `M - RᵀR` therefore has strictly positive diagonal dominance, including both earlier and later off-diagonals.

For clarity, each symmetric diagonally dominant remainder E with nonnegative diagonal is itself a rational weighted sum of squares: for each nonzero upper off-diagonal entry use

```math
|E_{ij}|(x_i+\mathrm{sign}(E_{ij})x_j)^2
```

and put the unused diagonal weight on each coordinate square. This proves the Gram identity with no tolerance. The deterministic recurrence specifies the entire witness without distributing dense triangular arrays.

`gram` packs row tails as signed polynomial coefficients evaluated at base two to the power 64. Each input entry has magnitude below two to the power 61. The sum of squares accumulated in any still-active column is checked below two to the power 62. By Cauchy-Schwarz each accumulated cross product is bounded by the same number. Thus adding the bias two to the power 63 before subtracting the packed products puts every resulting digit strictly between zero and the base. Unpacking cannot borrow or carry across entries. All arithmetic uses unbounded integers. Factor hashes are over little-endian signed 32-bit upper triangles in row order; hashes are not used as a substitute for positivity checks.

The vacuum check and block inequalities prove A positive semidefinite. The averaging identity then proves the statement. At zero coupling positivity follows from the individual n projectors, so convex interpolation also gives the full interval from zero to 63/100.
