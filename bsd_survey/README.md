# Exceptional-zero p-adic BSD survey for genus-two Jacobians

This directory tests the p-adic BSD formula of `Tests/bsd_new.sage` on every
suitable genus-two curve in the LMFDB and collects the results in a JSON
database (`bsd_results.json`) meant to feed a website.

## The formula

Let `A = Jac(C)` be simple over Q and of GL2-type, so that `A ~ A_f` for a
weight-two newform `f` of level `N` with quadratic coefficient field `F`. Let
`p` be an odd prime with `p || N` and split purely toric reduction
(`a_p(f) = 1`), and let `r` be the (even) Mordell-Weil rank. Each factor
`L_p(f^sigma, s)` vanishes to order `k = r/2 + 1` at `s = 0`, and the test is

    [s^(2k)] L_p(A, s) = L_p(A) * Reg_p(A/Q) * #Sha * prod c_l / #A(Q)_tors^2

where `L_p(A) = det(log_p Q / ord_p Q)` is the L-invariant of the Schottky
period matrix `Q`, `Reg_p` is Schneider's cyclotomic p-adic regulator, and
`L_p(A, s) = prod_sigma L_p(f^sigma, (1+p)^s - 1)`.

`L_p` is computed from modular symbols, whose normalization is not the Néron
one, so the ratio of the two sides is a rational number (the ratio of periods).
A result is

- `match` when the ratio is 1 to the working precision,
- `match_up_to_rational` when it is a rational number of small height
  (recorded in `comparison.ratio_rational`),
- `mismatch` otherwise.

For rank 0 the run also checks, independently of any period normalization, the
exceptional-zero formula `[s^2] L_p(A, s) = L_p(A) * prod_sigma phi_sigma({oo}-{0})`
in the symbol's own normalization (`comparison.exceptional_zero_ratio`, which
should be exactly 1).

## Files

| file | role |
|---|---|
| `fetch_lmfdb.py` | downloads the LMFDB snapshot and selects the test cases |
| `data/lmfdb_g2c_snapshot.json` | raw LMFDB records, the query and the download time |
| `data/candidates.json` | one entry per (curve, p) test case |
| `data/extra_candidates.json` | cases outside the LMFDB (the curve of `Tests/bsd_new.sage`) |
| `../padic_bsd.py` | library functions for one check (model, newform, p-adic L-series, fields, L-invariant, descent to Q_p) |
| `run_case.sage` | runs one case and writes a self-describing JSON record |
| `run_all.sh` | runs all cases in parallel, resumable |
| `collect.py` | merges per-case results into one database per precision run |
| `site/build_site.py` | builds the website in `../docs` from the databases |

## Website

```bash
python3 collect.py results_53bits bsd_results_53bits.json
python3 collect.py results_200bits bsd_results_200bits.json
python3 site/build_site.py bsd_results_53bits.json bsd_results_200bits.json
```

writes a static site to `docs/` (index of all cases, one page per curve, the
method). To publish it, enable GitHub Pages for the repository with source
"Deploy from a branch", branch `main`, folder `/docs`. The site URL used in the
copy-paste commands is set with `--site-url` (default
`https://mmasdeu.github.io/hyperellipticmumford`).

Each result shows a Sage script, with a button to copy it, that reproduces it
using only Sage and the functions of hyperellipticmumford
(`discontinuous_groups.py`, `padic_bsd.py`) and darmonpoints. It makes the same
calls in the same order and with the same seed as `run_case.sage`, so it prints
the published numbers; this was checked on `529.a.529.1_p23` and
`17689.d.866761.1_p7` (53 bits). The scripts name the hyperellipticmumford
commit given by `--code-commit` (default: the current HEAD), which must contain
`padic_bsd.py`. The exact code files of every run are also kept, by SHA-256,
under `docs/code/`.

## How the computation works

1. **Model.** `y^2 + h y = f` becomes `y^2 = F` (`F = f` if `h = 0`, else
   `4f + h^2`, with square factors of the content removed). A quintic `F` is
   made sextic by `x -> a + 1/x`.
2. **Fields.** If the branch points lie in `Q_{p^2}`, the Schottky computation
   uses base `Q_{p^2}` and `Cp = Q_{p^2}(sqrt(-p))`, as in `Tests/bsd_new.sage`.
   Otherwise (all LMFDB cases so far) they lie in `Q_{p^2}(sqrt(-p))`, and the
   fixed points of the Schottky group need one more square root, so the base is
   `Q_{p^2}((-p)^(1/4))`. The library measures precision in units of the base
   uniformizer, so `m = e * digits` with `e` the ramification index.
3. **Modular symbols.** The two-dimensional new subspace of `S_2(Gamma_0(N))^+`
   with `U_p = 1` whose Euler factors match those of `C`.
4. **L-series.** The eigensymbol is written `phi = psi_a + alpha psi_b` with
   rational `psi_a, psi_b`, which are lifted separately (the Eisenstein error
   is killed with the 2x2 matrix of `T_q`). The product over both embeddings is
   the norm form `L_a^2 + Tr(alpha) L_a L_b + N(alpha) L_b^2`, which works
   whether `p` is split or inert in `F`. (Sage cannot lift symbols over
   unramified extensions of `Q_p`.)
5. **L-invariant, regulator, comparison.** `X.Lp(m)` for the L-invariant,
   `regulator_cyclotomic` (Magma) for the regulator in rank 2.

## Reproducing a run

On a machine with Sage 10.6, Magma and a built checkout of `darmonpoints`:

```bash
python3 fetch_lmfdb.py --offline        # rebuild candidates.json from the snapshot
export PYTHONPATH=/path/to/hyperellipticmumford:/path/to/darmonpoints
RESULTS=results_53bits bash run_all.sh 16 24h 53 0   # jobs, timeout, bits, seed
python3 collect.py results_53bits bsd_results.json
```

A single case:

```bash
sage --preparse run_case.sage
sage -python run_case.sage.py cases/<id>.json out.json --bits 53 --seed 0
```

Every result records the parameters, the random seed, the Sage and Magma
versions, the darmonpoints commit, and SHA-256 hashes of
`discontinuous_groups.py`, `padic_bsd.py` and `run_case.sage` (runs made before
`padic_bsd.py` existed record `padic_lseries_rational.py` instead).

## Result record (per case)

- `case`: the input entry (LMFDB label, `p`, `N`, rank, torsion, Tamagawa
  product, analytic Sha, equation, LMFDB URL).
- `parameters`: bits, seed, p-adic digits, ramification index, `m`, moments.
- `model`: the sextic used and how it was obtained.
- `modular_symbols`, `L_series`: the matched space, the lifted coefficients of
  `L_a`, `L_b`, and the leading coefficient in `T`.
- `L_invariant`: the 2x2 matrix and its determinant.
- `regulator`: value, height matrix, generators, index (rank 2).
- `comparison`: both sides, the ratio, its rational reconstruction and, in
  rank 0, the exceptional-zero check.
- `status`, `reason`/`error`, `timings`, `environment`.

p-adic numbers are stored as strings together with their valuation and
precision.
