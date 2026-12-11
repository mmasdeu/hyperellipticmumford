r"""
Check the exceptional-zero p-adic BSD formula for one (genus-two curve, p) case.

    sage run_case.sage <case.json> <output.json> [--bits 200] [--seed 0]

<case.json> is one entry of data/candidates.json (or data/extra_candidates.json).
The output JSON records every input, parameter, intermediate quantity, timing
and the software versions used, so the run can be repeated exactly.

Formula tested (r = Mordell-Weil rank, which is even; k = r/2 + 1):

    [s^(2k)] L_p(A, s) = L_p-invariant * Reg_p * #Sha * prod c_l / #A(Q)_tors^2

with L_p(A, s) = prod_sigma L_p(f^sigma, (1+p)^s - 1) computed from rational
Pollack-Stevens symbols (padic_lseries_rational.py), the L-invariant
det(log Q / ord Q) of the Schottky period matrix, and Schneider's cyclotomic
p-adic regulator. The modular-symbol normalization of L_p is not the Neron one,
so the ratio of the two sides is expected to be a rational number of small
height; it is 1 exactly when the normalizations agree.
"""

import hashlib
import json
import os
import socket
import sys
import time
import traceback
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))

from discontinuous_groups import (
    MumfordCurve_from_polynomial,
    absolute_trace,
    local_cyclotomic_hom,
    regulator_cyclotomic,
)
from padic_lseries_rational import leading_coefficient

# ---------------------------------------------------------------- utilities


def sha256(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def padic_record(z):
    """JSON description of a p-adic number."""
    if z is None:
        return None
    rec = {"str": str(z)}
    try:
        rec["valuation"] = int(z.valuation()) if z != 0 else None
        rec["precision_absolute"] = int(z.precision_absolute())
        rec["precision_relative"] = int(z.precision_relative())
    except Exception:
        pass
    return rec


def to_Qp(z):
    """Descend z to Q_p by repeated trace / degree; return (value, defect).

    defect is the valuation of z minus its descent, which must be large if z
    really lies in Q_p.
    """
    w = absolute_trace(z) / z.parent().absolute_degree()
    p = w.parent().prime()
    w = Qp(p, max(1, w.precision_absolute() - min(0, w.valuation())))(w)
    try:
        defect = (z - z.parent()(w)).valuation()
    except Exception:
        defect = None
    return w, defect


def small_rational(z, p):
    """Rational reconstruction of a Q_p number, if it is of small height."""
    if z.precision_relative() <= 0:
        return None
    try:
        r = QQ(z.rational_reconstruction())
    except (ArithmeticError, ValueError, TypeError):
        return None
    height = max(abs(r.numerator()), abs(r.denominator()))
    # Reconstruction is only meaningful with digits to spare.
    if 2 * RR(height).log(p) + 4 > z.precision_relative():
        return None
    return r


def sextic_model(f_coeffs, h_coeffs):
    """y^2 + h y = f  ->  Y^2 = F with deg F = 6, and the change of variables."""
    R = QQ["x"]
    x = R.gen()
    f = R(f_coeffs)
    h = R(h_coeffs)
    # Completing the square multiplies by 4; skip it when h = 0, and in general
    # strip square factors of the content (y -> q y), since a non-minimal model
    # at q breaks Magma's local intersection computations there.
    F = f if h == 0 else 4 * f + h ** 2
    content = ZZ(gcd(F.coefficients()))
    square_part = prod(q ** (e // 2) for q, e in content.factor()) if content > 1 else 1
    F = R(F / square_part ** 2)
    info = {"F_from_lmfdb": [int(c) for c in F.list()], "substitution": None,
            "content_square_removed": int(square_part)}
    if F.degree() == 5:
        for a in range(0, 50):
            if F(a) != 0:
                break
        # x^6 F(a + 1/x) = sum_i c_i (a x + 1)^i x^(6 - i)
        G = R(sum(c * (a * x + 1) ** i * x ** (6 - i) for i, c in enumerate(F.list())))
        info["substitution"] = f"x -> {a} + 1/x, y -> y/x^3"
        F = G
    if F.degree() != 6:
        raise ValueError(f"unexpected degree {F.degree()}")
    info["F"] = [int(c) for c in F.list()]
    return F, info


def find_eigenspace(C, N, p, primes_bound=100):
    """Sign-plus new subspace of dimension two matching C's Euler factors."""
    newspace = ModularSymbols(N, 2, 1).cuspidal_submodule().new_subspace()
    cands = [S for S in newspace.decomposition()
             if S.dimension() == 2 and S.hecke_matrix(p) == identity_matrix(QQ, 2)]
    disc = C.hyperelliptic_polynomials()[0].discriminant()
    used = []
    for q in prime_range(3, primes_bound):
        if len(cands) <= 1 and len(used) >= 5:
            break
        if N % q == 0 or disc % q == 0:
            continue
        frob = C.change_ring(GF(q)).frobenius_polynomial()
        cands = [S for S in cands if S.abelian_variety().frobenius_polynomial(q) == frob]
        used.append(int(q))
    if len(cands) != 1:
        raise ValueError(f"expected one matching newspace, found {len(cands)}")
    return cands[0], used


def robust_periods(X, m, max_trials=8):
    r"""
    Schottky period matrix, entry by entry from several random base points.

    The periods do not depend on the base point z1 used by
    SchottkyGroup.period_matrix, but the precision Sage attaches to some
    entries does: for an unlucky z1 one entry can come out with one or two
    digits. Take each entry from the trial where it is most precise, stopping
    once every entry has relative precision m, and record how well the trials
    agree with each other.
    """
    trials = []
    best = None
    for _ in range(max_trials):
        z1 = X.W.a_point()
        P = X.periods(m, z1=z1)
        trials.append(P)
        if best is None:
            best = copy(P)
        else:
            for i in range(P.nrows()):
                for j in range(P.ncols()):
                    if P[i, j].precision_absolute() > best[i, j].precision_absolute():
                        best[i, j] = P[i, j]
        if all(o.precision_relative() >= m for o in best.list()):
            break
    agreement = None
    if len(trials) > 1:
        agreement = min(
            (P[i, j] - best[i, j]).valuation()
            for P in trials for i in range(P.nrows()) for j in range(P.ncols()))
    info = {
        "trials": len(trials),
        "trial_relative_precisions": [[int(o.precision_relative()) for o in P.list()] for P in trials],
        "best_relative_precisions": [int(o.precision_relative()) for o in best.list()],
        "min_pairwise_agreement_valuation": None if agreement is None else
            (int(agreement) if agreement in ZZ else str(agreement)),
    }
    return best, info


def L_invariant_matrix(P):
    """log_p(Q) * ord_p(Q)^(-1), as MumfordCurve.Lp does."""
    Plog = P.apply_map(lambda x: x.log(0))
    Pord = P.apply_map(lambda x: x.ordp())
    return Plog * ~Pord


def environment():
    import discontinuous_groups
    import padic_lseries_rational
    env = {
        "hostname": socket.gethostname(),
        "sage_version": version(),
        "python": sys.version.split()[0],
        "files_sha256": {
            "discontinuous_groups.py": sha256(discontinuous_groups.__file__),
            "padic_lseries_rational.py": sha256(padic_lseries_rational.__file__),
            "run_case.sage": sha256(os.path.join(HERE, "run_case.sage")),
        },
    }
    try:
        import darmonpoints
        import darmonpoints.divisors
        env["darmonpoints_divisors_sha256"] = sha256(darmonpoints.divisors.__file__)
        env["darmonpoints_path"] = os.path.dirname(darmonpoints.__file__)
        import subprocess
        try:
            env["darmonpoints_git_commit"] = subprocess.run(
                ["git", "-C", env["darmonpoints_path"], "rev-parse", "HEAD"],
                capture_output=True, text=True, timeout=30).stdout.strip() or None
        except Exception:
            env["darmonpoints_git_commit"] = None
    except Exception as e:
        env["darmonpoints"] = f"unavailable: {e}"
    try:
        env["magma_version"] = ".".join(str(v) for v in magma.version()[0])
    except Exception as e:
        env["magma_version"] = f"unavailable: {e}"
    code_dir = os.environ.get("BSD_SURVEY_CODE_COMMIT")
    if code_dir:
        env["git_commit"] = code_dir
    return env


# -------------------------------------------------------------------- main


def run(case, bits, seed, out):
    res = {
        "id": case["id"],
        "case": case,
        "parameters": {"bits": bits, "seed": seed},
        "started": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "timings": {},
        "status": "running",
    }
    stage = "setup"

    def json_default(o):
        # The preparser turns literals into Sage Integers and RealNumbers.
        try:
            if o in ZZ:
                return int(o)
            return float(o)
        except Exception:
            return str(o)

    def save():
        with open(out + ".tmp", "w") as fh:
            json.dump(res, fh, indent=1, default=json_default)
        os.replace(out + ".tmp", out)

    def timed(name):
        class T:
            def __enter__(self_):
                nonlocal stage
                stage = name
                self_.t = time.time()

            def __exit__(self_, *a):
                res["timings"][name] = round(time.time() - self_.t, 2)
                save()
        return T()

    try:
        res["environment"] = environment()
        set_random_seed(seed)
        magma.eval(f"SetSeed({seed});")

        p = ZZ(case["p"])
        N = ZZ(case["N"])
        rank = ZZ(case["mw_rank"])
        tam = ZZ(case["tamagawa_product"])
        sha = ZZ(case["analytic_sha"])
        tors = ZZ(case["torsion_order"])
        if rank % 2 != 0:
            res["status"] = "skipped"
            res["reason"] = "odd Mordell-Weil rank"
            return
        order = rank // 2 + 1  # vanishing order of each L_p(f^sigma, s)
        digits = ZZ(ceil(bits / RR(p).log(2)))  # p-adic digits for `bits` bits
        M = digits

        with timed("model"):
            F, model = sextic_model(*case["eqn"])
            res["model"] = model
            C = HyperellipticCurve(F)
            L = Qq(p ** 2, 2 * digits + 4, names="t")
            u = L["u"].gen()
            nroots = len(F.change_ring(L).roots(multiplicities=False))
            res["model"]["roots_over_Qp2"] = int(nroots)
            if nroots == 6:
                # Branch points over Q_{p^2}: as in Tests/bsd_new.sage.
                base = L
                Cp = L.extension(u ** 2 + p, names="u")
                e = 1
                field = "base Q_{p^2}, Cp = Q_{p^2}(sqrt(-p))"
            else:
                C2 = L.extension(u ** 2 + p, names="w")
                n2 = len(F.change_ring(C2).roots(multiplicities=False))
                res["model"]["roots_over_Qp2_sqrt_minus_p"] = int(n2)
                if n2 != 6:
                    res["status"] = "skipped"
                    res["reason"] = (f"branch points not all defined over Q_{{p^2}}(sqrt(-p)) "
                                     f"({nroots} over Q_{{p^2}}, {n2} over Q_{{p^2}}(sqrt(-p)))")
                    return
                # The fixed points of the Schottky group need a further square
                # root, so work over Q_{p^2}((-p)^(1/4)). The library measures
                # precision in units of the base uniformizer, hence m = e * digits.
                base = Cp = L.extension(u ** 4 + p, names="v")
                e = 4
                field = "base = Cp = Q_{p^2}((-p)^(1/4))"
            m = e * digits
            FL = F.change_ring(base)
            res["model"]["field"] = field
        res["parameters"].update({"p_adic_digits": int(digits), "ramification_index": int(e),
                                  "m": int(m), "L_series_moments": int(M),
                                  "vanishing_order_per_factor": int(order),
                                  "total_vanishing_order": int(2 * order)})

        with timed("modular_symbols"):
            space, used = find_eigenspace(C, N, p)
            res["modular_symbols"] = {"space": str(space), "frobenius_primes_used": used,
                                      "hecke_polynomial_T2": str(space.hecke_polynomial(2))}

        with timed("L_series"):
            lead_T, ca, cb, phi, info = leading_coefficient(space, p, M, order, N)
            res["L_series"] = info
            res["L_series"]["La_coefficients"] = [padic_record(c) for c in ca]
            res["L_series"]["Lb_coefficients"] = [padic_record(c) for c in cb]
            res["L_series"]["leading_T"] = padic_record(lead_T)
            # Each factor must vanish to order `order`. The norm form makes
            # the product of the lower coefficients vanish when both L_a and
            # L_b do; record whether they do to working precision.
            low_ok = all(c == 0 for c in ca[:order] + cb[:order])
            res["L_series"]["lower_coefficients_vanish"] = bool(low_ok)
            if lead_T == 0:
                res["status"] = "inconclusive"
                res["reason"] = "leading coefficient is zero to working precision"
                return

        with timed("schottky"):
            X = MumfordCurve_from_polynomial(FL, base=base, Cp=Cp, ncpus=1)
            X.initialize_groups(m)
            Pmat, pinfo = robust_periods(X, m)
            Lmat = L_invariant_matrix(Pmat)
            Lambda = Lmat.determinant()
            res["L_invariant"] = {
                "periods": [[padic_record(c) for c in row] for row in Pmat.rows()],
                "period_trials": pinfo,
                "matrix": [[padic_record(c) for c in row] for row in Lmat.rows()],
                "determinant": padic_record(Lambda),
            }

        with timed("regulator"):
            if rank == 0:
                regulator = 1
                res["regulator"] = {"value": "1", "note": "rank 0"}
            else:
                reg, hmat, gens, index = regulator_cyclotomic(C.jacobian(), X, base, m, magma=magma)
                regulator = reg
                res["regulator"] = {
                    "value": padic_record(reg),
                    "height_matrix": [[padic_record(c) for c in row] for row in hmat.rows()],
                    "generators": [str(g) for g in gens],
                    "index": int(index),
                }

        with timed("comparison"):
            # Both sides lie in Q_p: descend Lambda and the regulator first and
            # compare there. (Division in Q_{p^2}((-p)^(1/4)) can fail in Sage
            # with "element has no inverse" for perfectly good units.)
            def defect_record(d):
                return None if d is None else (int(d) if d in ZZ else str(d))
            Lambda_p, dL = to_Qp(Lambda)
            if rank == 0:
                reg_p, dR = Lambda_p.parent()(1), None
            else:
                reg_p, dR = to_Qp(regulator)
            Qpw = Qp(p, max(Lambda_p.parent().precision_cap(), digits + 10))
            lead_p = Qpw(lead_T)
            logg = Qpw(1 + p).log()
            leading_s = lead_p * logg ** (2 * order)
            arithmetic = Qpw(Lambda_p) * Qpw(reg_p) * (QQ(tam) * sha / tors ** 2)
            ratio_p = leading_s / arithmetic
            r = small_rational(ratio_p, p)
            cmp = {
                "leading_s": padic_record(leading_s),
                "arithmetic": padic_record(arithmetic),
                "ratio": padic_record(ratio_p),
                "L_invariant_descent_defect": defect_record(dL),
                "regulator_descent_defect": defect_record(dR),
                "ratio_rational": str(r) if r is not None else None,
            }
            Lambda, K = Qpw(Lambda_p), Qpw
            if rank == 0:
                # Exceptional-zero formula in the symbol's own normalization:
                # [s^2] L_p(A, s) = L-invariant * prod_sigma phi_sigma({oo}-{0}).
                lalg = phi.values()[0].moment(0).norm()
                cmp["phi_value_norm"] = str(lalg)
                if lalg != 0:
                    mtt = leading_s / (Lambda * K(lalg))
                    mtt_p, _ = to_Qp(mtt)
                    cmp["exceptional_zero_ratio"] = padic_record(mtt_p)
                    cmp["exceptional_zero_rational"] = str(small_rational(mtt_p, p))
                    cmp["period_ratio"] = str(QQ(lalg) / (QQ(tam) * sha / tors ** 2))
            res["comparison"] = cmp
            one = ratio_p.parent()(1)
            if ratio_p == one:
                res["status"] = "match"
                res["agreement_digits"] = int(ratio_p.precision_absolute())
            elif r is not None:
                res["status"] = "match_up_to_rational"
                res["agreement_digits"] = int(ratio_p.precision_relative())
            else:
                res["status"] = "mismatch"
                res["agreement_digits"] = int((ratio_p - one).valuation())
    except Exception as e:
        res["status"] = "error"
        res["error_stage"] = stage
        res["error"] = f"{type(e).__name__}: {e}"[:2000]
        res["traceback"] = traceback.format_exc()[-6000:]
    finally:
        res["finished"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
        save()


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("output")
    ap.add_argument("--bits", type=int, default=200)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args(sys.argv[1:])
    with open(args.case) as fh:
        case = json.load(fh)
    run(case, args.bits, args.seed, args.output)
