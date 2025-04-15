

def improve(self, theta_prec = None, target_vals = None, test_fixed_points=None):
    """
    Digit by digit improvement as in Kadziela's algorithm.
    TODO: Add stopping condition. Here and/or in theta?
    """
    aggressive = False
    naive = True
    K = self.base_field()
    fixed_points = [o.lift_to_precision(K.precision_cap()) for o in self._fixed_points[-1]]
    genus = ZZ((len(fixed_points)+3)//2) - 1
    pp = K.uniformizer()
    k = self.Cp(pp).valuation()
    kt = k * t
    residues = [o.lift_to_precision(K.precision_cap()) for o in K.residue_system()]
    ascii = "··>"
    passed = False
    if test_fixed_points is not None:
        print('Test points valuations:')
        gens_Gamma = fixed_points_to_gens(test_fixed_points)
        sg = self.sg(gens_Gamma)
        gens_W = [si * sg for si in gens_Gamma if si != sg]
        G = SchottkyGroup(self.Cp, gens_W, balls=None, keep_generators=False, transformation=None, parameters=None, check=False)
        sm = max(self._shifts)
        if theta_prec is None:
            theta_prec = kt + sm
        Th = lambda z, recursive=False : theta(K, gens_Gamma, theta_prec, a=0,b=1,z=z)
        vals = [(Th(self.Cp(x), recursive=False)-r).valuation() for x, r in zip(test_fixed_points, self.roots())]
        print(vals)
        print('..')
    if target_vals is None:
        target_vals = [pr + s + 1 for pr, s in zip(self._fixed_points_prec, self._shifts)]
    print('Target valuations:', target_vals)
    for vec in tqdm(cartesian_product_iterator([residues for _ in fixed_points]), desc=f'prec={t:02}', ascii=ascii):
        new_fixed_points = [o + eps * pp**(pr+1) + i * pp**(pr+2) for o, eps, i, pr in zip(fixed_points, vec, NN, self._fixed_points_prec)]
        gens_Gamma = fixed_points_to_gens(new_fixed_points)
        sg = self.sg(gens_Gamma)
        gens_W = [si * sg for si in gens_Gamma if si != sg]
        G = SchottkyGroup(self.Cp, gens_W, balls=None, keep_generators=False, transformation=None, parameters=None, check=False)
        sm = max(self._shifts)
        if theta_prec is None:
            theta_prec = kt + sm
        Th = lambda z, recursive=False : theta(K, gens_Gamma, theta_prec, a=0,b=1,z=z)
        try:
            vals = [(Th(self.Cp(x), recursive=False)-r).valuation() for x, r in zip(new_fixed_points, self.roots())]
            print(vals, vec)
            test = all(v >= tv for v, tv in zip(vals, target_vals))
        except (PrecisionError, ZeroDivisionError) as e:
            test = False
        if test:
            print([o.add_bigoh(t+5) for o in new_fixed_points])
            passed = True
            good_new_fixed_points = deepcopy(new_fixed_points)
            self.gens_W = deepcopy(gens_W)
            self.balls = G.balls()
            self._transformation = G._transformation
            self.W = G
    assert passed
    return good_new_fixed_points
    raise RuntimeError('Could not lift to precision %s'%t)
