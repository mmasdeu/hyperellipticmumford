# Tools for the BSD constants of hyperelliptic Jacobians

These scripts compute BSD constants that the survey cannot take from the LMFDB, and check them:

- a Tamagawa number at a prime where Magma's regular model only exists after an unramified extension;
- whether the Weierstrass differentials give the Néron lattice;
- a real regulator for curves where Magma's `HeightPairing` fails;
- the leading terms of the L-function.

They were written for the rank-3 twist of X_0(41) by Q(i) (case `X0-41-tw-4_p41`). Each tool states its input and its limits.

Requirements:
- Magma, tested with V2.27-7;
- Sage, tested with 10.6, for the `.sage` scripts;
- for `real_bsd/real_regulator.sage`, the repository root on the path, since it imports `discontinuous_groups.py`.

## tamagawa/: c_p from the Frobenius action on components

`ComponentGroup(RegularModel(C, p))` is the geometric component group Φ(k̄), and c_p = #Φ(k̄)^Frob. The function `TamagawaViaFrobenius(C, p, n)` in `frobenius_tamagawa.m` works as follows:

1. It builds the regular model over Q(ζ_n), with p unramified.
2. It reads the weighted dual graph, in the internal order used by `PointOnRegularModel`, and checks it against Magma's `IntersectionMatrix` and `ComponentGroup`.
3. It maps points over the completion, and their images under the Frobenius ζ ↦ ζ^p, to components.
4. It keeps the graph automorphisms that are consistent with these observations and returns #Φ^Frob for them.

```
cd tamagawa
magma -b test_elliptic.m         # agrees with Tate's algorithm on 7 elliptic twists (c_2 = 1, 2 or 4)
magma -b example_twist_X0_41.m   # c_2 = 8; 384 graph automorphisms, 1 consistent
```

If `info`values` has more than one element, the points did not reach enough components: increase `Box` or add `XScales`.

## neron/: Néron lattice versus Weierstrass lattice

`adjunction.py` computes the vertical part of div(ω) on a regular model by adjunction. ω = q(x)dx/2y lies in the Néron lattice exactly when that part is effective. Run it without arguments for the twist of X_0(41) at 2: the three differentials span the Weierstrass lattice and lie in the Néron lattice, so the two lattices are equal. The input is the dual graph (from `tamagawa/`) and the components met by the zeros of ω (from `PointOnRegularModel`).

## real_bsd/: real regulator and L-values

```
cd real_bsd
python3 make_patched_height.py                     # builds myheight.m from your Magma installation
sage real_regulator.sage example_twist_X0_41.json  # height matrix, Reg_inf, #Sha/index^2
magma -b N:=656 r:=1 G:="-x^8+4*x^7+8*x^6-10*x^5-20*x^4-8*x^3+15*x^2+20*x+8" l_derivatives.m
```

`make_patched_height.py` copies Magma's `Geometry/CrvHyp/height.m` and makes four edits, each checked to match exactly once:
- the intrinsics are renamed with the prefix `My`;
- no regular model is used at 2;
- a finite μ is kept;
- the parts of the height pairing are returned.

`real_regulator.sage` combines:
- Magma's archimedean and odd local terms, on a model with rational points at infinity (a GL_2(Z) change of x);
- local terms at 2 computed on a model over a number field that is smooth above 2 (the `two_model` of the case).

It checks that every entry is independent of the auxiliary fibre λ. For the twist of X_0(41):
- Reg_inf = 0.131265351032994121…;
- ∏ L'(f^σ, 1) = 8.0965041065513939625… (`l_derivatives.m`);
- #Sha/index² = 1.00000000000000000000000000000.

## recompute_comparison.sage

```
sage recompute_comparison.sage ../data/extra_candidates.json X0-41-tw-4_p41 ../results_*bits/X0-41-tw-4_p41.json
```

This redoes the comparison stored by `run_case.sage` after a BSD constant in the candidates file has changed. It works from the stored leading coefficient and arithmetic side, and keeps a `.bak` of each file.

## Magma pitfalls met along the way

- `LocalIntersectionData` uses only f of a model y² + hy = f. It also fails when the Mumford polynomial v is 0.
- `HeightPairing` catches every internal error and retries with more precision, so it never returns.
- `ToAnalyticJacobian` divides by zero at points at infinity.
- `PointOnRegularModel`'s `component_indices` do not follow the order of `Multiplicities` and `IntersectionMatrix`.
- Homomorphisms on an abelian group must be given on `G.1, ..., G.k`. `Generators(G)` is an unordered set; using it once gave a wrong c_2.
