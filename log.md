# Discovery and verification log

Certificate SHA-256: `6ca051f822af9b50bf76d5f37aac025604ead830cbbd6fde5fd4e72c80be8c8d`.

## Discovery

1. Checked the dimer cover on rectangular even tori with both side lengths in 4, 6, ..., 16. Checked the exact square identity of the shifted triangle at one half. The unit-cell count in the main verifier does not rely on the finite sample.
2. Explored five-, six-, seven-, eight- and nine-dimer patches. Used the singlet/triplet basis at zero magnetization and the reflection and spin-interchange symmetries available on each patch. The search applied a congruence by the inverse square root of the number of triplets on the nonvacuum subspace. The exact verifier does not need this congruence.
3. Used sparse low-eigenvector searches and small Clarabel semidefinite programs, retaining restrictive projected directions. A proximal penalty limits movement away from the best previous trial. The small projected problems only propose weights. Positive projected matrices would not by themselves establish positivity on the full space.
4. On the three-by-three patch the first stage used on-site costs, arrow couplings, triplet pairs, biquadratics, same-parity pairs and three-dimer terms conditioned on a third triplet. The second stage added symmetric products along consecutive directed arrows, using all combinations of t, d and t squared on the two arrows. A coefficient transfers weight between two placements of the same pattern, averaged over patch symmetries. The 58 first-stage coordinates grew to 85, counting the fixed normalization and the coupling.
5. Rounded to integers in units of one billionth before distributing the symmetry averages. `scratch/rounded.json` records a set of integer coordinates recovered from the exported words and checked by exact regeneration. Multiplying by eight clears the small orbit denominators. Rescaled the exchange sum to the target and shared the remaining cost equally over the nine on-site projectors. The resulting 419 integer weights have common denominator 4538721722400000. No eigensolver output is consulted by the proof.

## Reproduction

For optional discovery only, install NumPy, SciPy and Clarabel. The following regenerates the weights without a numerical optimization:

```sh
work=$(mktemp -d)
python3 -B scratch/export.py 9 4 63000 "$work/replay.json" --replay
cmp certificate.json "$work/replay.json"
```

To search again rather than replay, use an existing writable checkpoint directory. The solver path and the trial weights can vary. A new trial must be independently verified.

```sh
export SS_CHECKPOINT_DIR=$(mktemp -d)
python3 -B scratch/search.py 9 3
python3 -B scratch/search.py 9 4
python3 -B scratch/export.py 9 4 63000 "$SS_CHECKPOINT_DIR/trial.json"
python3 -B verify.py "$SS_CHECKPOINT_DIR/trial.json"
```

## Cross-checks

The individual spin-swap calculation agrees with every matrix element of the three primitives for both arrow directions. A one-unit change to a noncancelled weight failed the balance test. The JSON parser rejected a decimal number. The original direct word expansion and the optimized support-table expansion implement the same word and reverse-word sum.

The historical comparison uses the erratum to Löw and Müller-Hartmann, DOI `10.1023/A:1017493410294`. The present argument does not assume any previously reported lower bound.

## Verification record

The full standard-library run at 63/100 passed in 16 minutes 29.71 seconds using four workers. The signed-orbit block orders in output order are 6194, 6066, 5996, 6123, 6031, 6159, 6089 and 5961. Their sum is 48619. The input is 17422 bytes. The factor hashes printed in this run are recorded in `verify.py`.

The initial run expanded words directly on representative states. The later version caches each support's local action and checks the published digests. Using that version of the assembly with the independent blocked C++ integer recurrence reproduced the full output byte for byte. The recurrence uses integer square roots by binary search and explicitly corrects negative integer division to floor division. All intermediate partial matrix products obey the column-norm bounds in `Proof.md`; no floating-point factorization is involved.

The Python verifier compiles to equal code objects for optimization levels 0, 1 and 2. It contains no true division, floating-point literals or assertion statements. The accelerator was freshly compiled from `scratch/gram.cpp` and run under `-B`, `-BO` and `-BOO`, producing byte-identical stdout matching the full pure-Python verification run with aggregate SHA-256 `6341f2726834d9b7010b0585b15f67b33872c9802dd9de33fb587df904abfe4a` (about 24–27 seconds on the test host). File checksums are recorded in `SHA256SUMS`.
