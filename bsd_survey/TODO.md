# BSD survey: open tasks

State as of 2026-12-17. Paths on antz9 unless stated otherwise.

## Failed rank-2 runs (regulator stage)

151 runs ended with `status: error` (counts from `~/g2db/results_53bits` and
`results_200bits`); 133 of them in the rank-2 regulator. Only the regulator has to be
redone: the L-series and Schottky data in the results can be reused.

### 1. Magma regular-model failures (82 runs): Kummer plus archimedean route

Errors inside Magma's regular-model code, called from `LocalIntersectionData`:

- `RegModel/interface.m:420` assertion `exists(a){a: a in auts | a(gl) eq gl1}` (43)
- `CrvHyp/height.m:1244` assertion `K1 eq Codomain(ip)` (31)
- "Fibre blowups over number fields not yet implemented" (5)
- `height.m:1189`: "Point does not lie in scheme" (3)

Plan: compute the heights away from p without regular models.

- For each divisor pair (P, Q, lambda, mu) of the height matrix:
  `Kummer HeightPairing(P, Q) - archimedean term = sum_q t_q log q` over the finite primes.
- The archimedean term is computed by the non-exported functions `ArchimedeanIntersection` and
  `ArchimedeanNeronSymbol` in `/usr/share/magma/package/Geometry/CrvHyp/height.m`. Expose
  them through a private copy of the package file.
- Recover the t_q by LLL (`lindep`) over the logs of the candidate primes. These are the bad
  primes and the primes dividing resultants and the fibre values. Use about 100 digits. So far
  the denominators have been at most 23.
- The height away from p is then `-sum_{q != p} t_q log_p q`. This replaces
  `LocalIntersectionData` entirely.
- Validate first on the 155 results already checked by `tools/kummer_check_away.sage`, where the
  answer is known, then rerun the regulator of the 82 failures.

Cheaper but partial alternative: retry with other auxiliary fibres or a coordinate change
(some crashes depend on the fibres), then run the Kummer check.

### 2. Generators with common support (29 runs)

"The canonical representatives of the points must have disjoint support", e.g. N177-2,
where P1 has u = (x-1)(x-2) and shares a point with P2. On this error, retry with the
basis (P1, P1+P2) or (P1, P2-P1). The change is unimodular, so the regulator is unchanged.

### 3. Errors in our own code (21 runs)

- "element has no inverse" in the regulator (8): Sage's p-adic division over
  Q_{p^2}((-p)^(1/4)). The comparison step already works around it; do the same in
  the regulator.
- `lift_x_to_Omega gave up ... candidate set grew` (10): our lifting heuristic.
- "not a scalar multiple" in the L-series stage (3, rank 0).

## Height checks still open

- Kummer check timed out (15 min) for N482-2 p241 and N646-2 p17. N482-2 is now -4/5
  to all 5 digits after `recompute_away_heights`, but it is not on the site yet.
- New rank-2 results need `recompute_away_heights.sage` (only those started before
  the fix, 2026-12-17 00:33 CET) and `kummer_check_away.sage --write` before they are
  installed. The 200-bit batch results need the Kummer pass too.

## N638-3 p29: mismatch not explained

The ratio matches no small rational (best -13/59, 3 of 9 digits).

Ruled out:

- **Heights away from p:** Kummer-checked and corrected.
- **Height at p:** fibre-independent to full precision.
- **L-series:** the lower coefficients vanish, and the newform is matched at 5 primes.
- **Arithmetic invariants:** Tamagawa numbers, torsion and index would change the ratio only by a rational factor.

Running:

- tmux `aut638` (`~/g2db/aut638`): automorphic L-invariant from darmonpoints'
  `guess_equation`, at level 22 over Z[1/29] with D = 1, targeting our form with T3 = x^2+3x+1, T5 = x^2,
  T7 = x^2. When `periods_n638.sage` has A0, B0 and T_ell, compute
  `p_adic_l_invariant(A, B, T)` -> L_p = a + bT and compare det(a + bT_3) with the Schottky Lambda.
  If they agree, recompute the L-series leading coefficient with another auxiliary prime and more
  moments.
- tmux `n638_200`: 200-bit run, not expected to settle anything. It needs the Kummer correction before
  its ratio is read.

darmonpoints bug found on the way: `get_homology_kernel` builds `QQ['x'](f)` from the
`hecke_data` that `guess_equation` passes, which are matrices, and this fails in current Sage. The driver
`~/g2db/aut638/aut638.sage` passes characteristic polynomials instead. Fix in darmonpoints.

## Precision-edge "mismatches"

N380-4 p5 (-18), N418-3 p11 and p19 (16/9), N429-2 p11 (1/4) and N582-1 p3 (-4, 12/16
digits) are small rationals once the last 1-4 digits are dropped. `small_rational` asks for
the full precision. Consider reporting these with a looser tolerance (or the stated
precision is 1-2 digits too optimistic).

## Site and repository

- Install the results that finished since the 2026-12-17 11:29 site update, plus the
  11 repaired ones. These include N482-2 and the 638401 p17 200-bit run,
  `~/bsd_g3/bsd_survey/638401_p17x_200bits.json` -> `results_200bits/638401.a.638401.1_p17.json`.
  Then run `CODE_COMMIT=<commit> bash bsd_survey/update_site.sh`.
- `discontinuous_groups.py`: `away_heights_by_prime` (explicit local terms at good primes)
  is unused. Its docstring blames model dependence at 3 for N145-3; that was the dropped
  output line. Remove the function or correct the docstring.
- Magma bug report (`magma_bug_report/`): add the model dependence of
  `LocalIntersectionData` at 2. For N1022-1 the terms at 2 are (3,0,-2) on y^2 = F,
  (9,0,-2) after x -> 1/x and (3,0,0) after x -> x/(x+1). The Kummer heights give (0,0,-2).

## Reduction types

`tools/reduction_types.sage` classifies each genus-2 (curve, p) as type (a), (b) or (c) of
mumford.tex (theta graph, two loops, dumbbell) and writes `data/reduction_types.json`; the
site shows it in the table, on the curve pages and as a filter. Currently 391 (a), 1058 (b),
43 (c), none unclassified. Rerun it when cases are added (about 10 min). Not checked
independently, for example against the Tamagawa numbers (they need the edge lengths).

## Batches running

- tmux `g2run53`: 53 bits, 20 jobs, into `~/g2db/results_53bits`.
- tmux `g2run200`: 200 bits, 10 jobs, into `~/g2db/results_200bits`; ids in `~/g2db/g2db_200_ids.txt`.
