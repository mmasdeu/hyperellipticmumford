# c_2 and a real BSD check for the twist of X_0(41) by Q(i)

Curve: y^2 = G(x), G = -x^8 + 4x^7 + 8x^6 - 10x^5 - 20x^4 - 8x^3 + 15x^2 + 20x + 8.

## c_2 = 8

- `c2c.m`: Magma's regular model at 2. Magma must extend to Q(zeta_3), with residue field F_4.
  It has 17 components and geometric component group (Z/2)^6. The script prints the
  dual graph and maps points over Q(zeta_3), and their conjugates, to components with
  `PointOnRegularModel`. `component_indices` use the internal `abstract_fibres` order,
  not the `IntersectionMatrix` order.
- `arm5c.m`: the same with local points over Q_2(zeta_3), which reach all four arms.
  Frobenius (complex conjugation on Q(zeta_3)) swaps arms 8-2-{6,7} and 10-3-{9,11}
  (7<->11, 6<->9), fixes the leaves 12 and 14, and swaps the leaves 15<->16.
- `phi2.m` / `phi3.m`: the Frobenius-fixed part of Phi for these permutations, giving
  #Phi(F_2) = 8. Build the homomorphisms on Phi from the ordered generators Phi.1, ..., Phi.k:
  `Generators(Phi)` is an unordered set, and using it gave a wrong value of 4.
- `ell2.m`: the method checked against Tate's algorithm on twists by -1 of elliptic curves
  with good reduction at 2.
- `adj.py`: adjunction on the regular model shows that the Neron lattice at 2 equals the
  Weierstrass lattice x^k dx/2y, so Omega_A (omega_X0-41-tw-4.m) is the Neron period.

## Real BSD check (real_bsd/)

- `bsdreal2.m`: the level-656 newform with field x^3 - 4x - 2, with prod_sigma L'(f^sigma, 1) = 8.0965041065513939625...
- `drv.m`, `drv2.m`: height pairings computed with a private copy of Magma's
  `Geometry/CrvHyp/height.m` (not included here). The copy has four edits:
  1. the intrinsics are renamed with the prefix `My`;
  2. `pot_irreg_primes` excludes 2;
  3. `height_pairing` keeps a finite `mu` instead of resetting it to 0, which avoids a
     division by zero at the points at infinity in the archimedean code;
  4. `height_pairing` also returns `ints_list, si, factor, P, Q, lambda, mu`, and a
     `MyHeightParts` intrinsic exposes them.
  The model used is x -> 1 + 1/t, which has rational points at infinity.
- `fix2.sage`: replaces Magma's (naive) local intersections at 2 by the correct ones, using
  `discontinuous_groups._intersection_at_2` on the X_0(41) model over Q(i), which is smooth
  at 2 after the same substitution. The result is independent of lambda (1 or 3) to about 36 digits.
  Diagonal entries use <P,P> = -<P, -P>.

Result: Reg_inf = 0.131265351032994121..., and
prod L' * #tors^2 / (Omega_A * Reg_inf * c_41) = 8.0000000000000000000000000000 = c_2 #Sha / index^2.
With c_2 = 8: #Sha = [J(Q) : <P_1, P_2, P_3>]^2, so #Sha = 1 if the generators are saturated.
The p-adic computation gives the same number (ratio -32 = 8 * period ratio -4).
