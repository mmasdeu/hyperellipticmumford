import json, sys, os
try:
    from padic_bsd import hyperelliptic_model as sextic_model, newform_space
except ImportError:   # older padic_bsd
    from padic_bsd import sextic_model, newform_space
from sage.modular.pollack_stevens.space import ps_modsym_from_simple_modsym_space

prec = 100
RF = RealField(prec); CF = ComplexField(prec)
cases = json.load(open(sys.argv[1]))
out = {}

def period(coeffs, N, eps, M):
    # 2 pi i int_alpha^{M alpha} f, as in sage's Newform.period, with numerical coefficients
    b, c, d = M[0][1], M[1][0] / N, M[1][1]
    if d < 0:
        b, c, d = -b, -c, -d
    twopi = 2 * RF.pi(); I = CF.gen(); rootN = RF(N).sqrt()
    mu_N = (-twopi / rootN).exp(); mu_dN = (-twopi / d / rootN).exp(); mu_d = (twopi * I / d).exp()
    return sum((coeffs[n - 1] / n) * ((eps - 1) * mu_N ** n + mu_dN ** n * (mu_d ** (n * b) - eps * mu_d ** (n * c)))
               for n in range(1, len(coeffs) + 1))

for c in cases:
    N = ZZ(c["N"]); p = ZZ(c["p"])
    F, _ = sextic_model(*c["eqn"])
    A, _ = newform_space(HyperellipticCurve(F), N, p)
    phi = ps_modsym_from_simple_modsym_space(A)
    K = phi.base_ring()
    w = A.dual_eigenvector('alpha')
    assert w.base_ring() is K
    nterms = int(os.environ.get("NTERMS", 1500))
    qf = A.q_eigenform(nterms + 1, 'alpha')
    coeffs = [K(qf[n]) for n in range(1, nterms + 1)]
    # consistency of the q-expansion with the eigensymbol
    for q in (2, 3, 5, 7):
        if N % q:
            assert phi.Tq_eigenvalue(q) == coeffs[q - 1], (c["id"], q)
    eps = A.atkin_lehner_operator(N).matrix()
    assert eps.is_scalar(), "W_N not scalar"
    eps = ZZ(eps[0, 0])
    Amb = A.ambient_module()
    embs = K.embeddings(RF)
    css = [[sigma(x) for x in coeffs] for sigma in embs]
    res = [[] for _ in embs]
    d = 1
    while min(len(r) for r in res) < 3 and d < 400:
        d += 1
        if gcd(d, N) != 1:
            continue
        a = ZZ(inverse_mod(d, N)) if N > 1 else 1
        b = (a * d - 1) // N          # a d - b N = 1
        M = [[a, b], [N, d]]
        sym = Amb.modular_symbol([Infinity, QQ(a) / N])
        wv = w.dot_product(sym.element())
        if wv == 0:
            continue
        for k, sigma in enumerate(embs):
            P = period(css[k], N, eps, M)
            res[k].append(P.real() / sigma(wv))
    Om = [sum(o) / len(o) for o in res]
    spread = max(max(abs(x / o - 1) for x in os_) for os_, o in zip(res, Om))
    out[c["id"]] = {"Omega_sigma": [str(o) for o in Om], "prod": str(prod(Om)), "spread": float(spread),
                    "eps_N": int(eps), "phi_first": str(phi.values()[0].moment(0))}
    print(c["id"], "prod Omega_sigma =", prod(Om).n(30), "spread", float(spread), "cycles", len(res[0]), flush=True)
    json.dump(out, open(sys.argv[2], "w"), indent=1)
json.dump(out, open(sys.argv[2], "w"), indent=1)
