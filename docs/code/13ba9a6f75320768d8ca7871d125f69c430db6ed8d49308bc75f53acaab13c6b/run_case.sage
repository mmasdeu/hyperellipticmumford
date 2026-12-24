r"""
Check the exceptional-zero p-adic BSD formula for one (genus-two curve, p) case.

    sage run_case.sage <case.json> <output.json> [--bits 200] [--seed 0] [--resume old.json]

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

With --resume old.json (an earlier result of the same case at the same bits, of
positive rank), the modular symbols and the p-adic L-series are taken from it
instead of being recomputed; everything from the Schottky group on is redone.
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
    restart_from_leading_terms,
    height_matrix_cyclotomic,
    local_cyclotomic_hom,
    regulator_cyclotomic,
)
from padic_bsd import (
    L_invariant_matrix,
    descend_to_Qp as to_Qp,
    newform_space as find_eigenspace,
    padic_L_leading_coefficient as leading_coefficient,
    robust_period_matrix as robust_periods,
    schottky_fields,
    sextic_model,
    small_rational,
    hyperelliptic_model,
    padic_L_leading_coefficient_general,
)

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


def environment():
    import discontinuous_groups
    import padic_bsd
    env = {
        "hostname": socket.gethostname(),
        "sage_version": version(),
        "python": sys.version.split()[0],
        "files_sha256": {
            "discontinuous_groups.py": sha256(discontinuous_groups.__file__),
            "padic_bsd.py": sha256(padic_bsd.__file__),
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


def run(case, bits, seed, out, resume=None):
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
        g = ZZ(case.get("genus", 2))  # = dimension of the Jacobian = degree of the coefficient field
        if rank % g != 0:
            res["status"] = "skipped"
            res["reason"] = f"Mordell-Weil rank not divisible by {g}"
            return
        order = rank // g + 1  # vanishing order of each L_p(f^sigma, s)
        digits = ZZ(ceil(bits / RR(p).log(2)))  # p-adic digits for `bits` bits
        M = digits

        with timed("model"):
            F, model = (sextic_model if g == 2 else hyperelliptic_model)(*case["eqn"])
            res["model"] = model
            C = HyperellipticCurve(F)
            try:
                fields = schottky_fields(F, p, digits)
            except NotImplementedError as err:
                res["status"] = "skipped"
                res["reason"] = str(err)
                return
            base, Cp, e = fields["base"], fields["Cp"], fields["e"]
            field = fields["description"]
            res["model"]["roots_over_Qp2"] = int(fields["roots_over_Qp2"])
            if "roots_over_Qp2_sqrt_minus_p" in fields:
                res["model"]["roots_over_Qp2_sqrt_minus_p"] = int(fields["roots_over_Qp2_sqrt_minus_p"])
            m = e * digits
            FL = F.change_ring(base)
            res["model"]["field"] = field
        res["parameters"].update({"genus": int(g), "p_adic_digits": int(digits), "ramification_index": int(e),
                                  "m": int(m), "L_series_moments": int(M),
                                  "vanishing_order_per_factor": int(order),
                                  "total_vanishing_order": int(g * order)})

        if resume is not None:
            # Reuse the modular symbols and the L-series of an earlier run (positive
            # rank only: the rank-0 comparison needs the symbol phi itself).
            old_par = resume.get("parameters", {})
            if (resume.get("id") != case["id"] or rank == 0 or "L_series" not in resume
                    or old_par.get("bits") != bits or old_par.get("p_adic_digits") != int(digits)):
                raise ValueError("--resume needs an earlier result of this case, of positive rank, "
                                 "with its L-series, at the same bits")
            res["modular_symbols"] = resume["modular_symbols"]
            res["L_series"] = resume["L_series"]
            for k in ("modular_symbols", "L_series"):
                if k in resume.get("timings", {}):
                    res["timings"][k] = resume["timings"][k]
            res["resumed_from"] = {"started": resume.get("started"), "finished": resume.get("finished"),
                                   "reused": ["modular_symbols", "L_series"]}
            Wl = Qp(p, 4 * digits + 100)
            lead_T = Wl(sage_eval(resume["L_series"]["leading_T"]["str"], locals={"O": O}))
            phi = None
            if lead_T == 0:
                res["status"] = "inconclusive"
                res["reason"] = "leading coefficient is zero to working precision"
                return
        else:
          with timed("modular_symbols"):
            space, used = find_eigenspace(C, N, p)
            res["modular_symbols"] = {"space": str(space), "frobenius_primes_used": used,
                                      "hecke_polynomial_T2": str(space.hecke_polynomial(2))}

          with timed("L_series"):
            if g == 2:
                lead_T, ca, cb, phi, info = leading_coefficient(space, p, M, order, N)
                coeff_lists = [ca, cb]
                res["L_series"] = info
                res["L_series"]["La_coefficients"] = [padic_record(c) for c in ca]
                res["L_series"]["Lb_coefficients"] = [padic_record(c) for c in cb]
            else:
                lead_T, coeff_lists, phi, info = padic_L_leading_coefficient_general(space, p, M, order, N)
                res["L_series"] = info
                res["L_series"]["L_coefficients"] = [[padic_record(c) for c in cl] for cl in coeff_lists]
            res["L_series"]["leading_T"] = padic_record(lead_T)
            # Each factor must vanish to order `order`; record whether all the
            # rational components do to working precision.
            low_ok = all(c == 0 for cl in coeff_lists for c in cl[:order])
            res["L_series"]["lower_coefficients_vanish"] = bool(low_ok)
            if lead_T == 0:
                res["status"] = "inconclusive"
                res["reason"] = "leading coefficient is zero to working precision"
                return

        with timed("schottky"):
            X = MumfordCurve_from_polynomial(FL, base=base, Cp=Cp, ncpus=1)
            try:
                X.initialize_groups(m)
            except RuntimeError as err:
                # Nested clusters (N845-10 at p = 5): restart from the leading terms of the
                # initial guess (see restart_from_leading_terms).
                if "Not a Schottky group" not in str(err) or g != 2:
                    raise
                X = restart_from_leading_terms(X, m)
                res.setdefault("notes", []).append("Schottky fixed points restarted from leading terms")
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
            elif case.get("generators"):
                # Explicit points (u, v) on Y^2 = F: the classes of D - (deg u/2) D_oo.
                # They are on the original model, unless the case says they are on the
                # model y^2 = F of the run (generators_on_model_F, as import_g2db.sage does).
                if res["model"]["substitution"] is not None and not case.get("generators_on_model_F"):
                    raise NotImplementedError("explicit generators need an even-degree model")
                R = QQ["x"]
                gens = [(R(u), R(v)) for u, v in case["generators"]]
                # Heights away from p: Magma, or, with "two_model" (a model over a number
                # field K smooth at 2), the Magma-free away_heights_explicit.
                two_model = None
                if case.get("two_model"):
                    am = case["two_model"]
                    K = NumberField(R(am["field"]), am.get("name", "a"))
                    S = K["x"]
                    to_K = lambda cs: S([K(sage_eval(str(c), locals={K.variable_name(): K.gen()})) for c in cs])
                    two_model = (K, to_K(am["f0"]), to_K(am["h0"]),
                                 K(sage_eval(str(am["c"]), locals={K.variable_name(): K.gen()})))
                hmat, hinfo = height_matrix_cyclotomic(X, base, m, F, gens, two_model=two_model, magma=magma,
                                                       away_fallback="kummer")
                index = ZZ(case.get("generators_index", 1))
                regulator = hmat.determinant() / index ** 2
                res["regulator"] = {
                    "value": padic_record(regulator),
                    "height_matrix": [[padic_record(c) for c in row] for row in hmat.rows()],
                    "generators": [[str(u), str(v)] for u, v in gens],
                    "index": int(index),
                    "auxiliary_fibres": [[int(s) for s in l] for l in hinfo["auxiliary_fibres"]],
                    "local_heights": {f"{i},{j}": {"at_p": padic_record(d["at_p"]), "away": padic_record(d["away"])}
                                      for (i, j), d in hinfo["entries"].items()},
                    "away_intersection_data": [[str(t) for t in r] for r in hinfo["away_raw"]],
                    "away_method": hinfo["away_method"],
                }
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
            # Orientation: ps_modsym_from_simple_modsym_space gives the symbol
            # whose value on the first Manin generator is w({oo, 0}), which has
            # the sign of L(f, 1). In the Pollack-Stevens convention (symbols
            # evaluated on divisors, {oo} - {0} being the boundary of the path
            # from 0 to oo) the symbol interpolating L(f, 1)/Omega is its
            # negative (compare E.pollack_stevens_modular_symbol() for 11a1:
            # with it, [s] L_p(E, s) = +L-invariant * L(E, 1)/Omega^+). So each
            # of the g factors changes sign: (-1)^g, invisible in genus two.
            orientation = (-1) ** g
            leading_s = orientation * lead_p * logg ** (g * order)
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
                "orientation_sign": int(orientation),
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
    ap.add_argument("--resume", default=None)
    args = ap.parse_args(sys.argv[1:])
    with open(args.case) as fh:
        case = json.load(fh)
    resume = None
    if args.resume:
        with open(args.resume) as fh:
            resume = json.load(fh)
    run(case, args.bits, args.seed, args.output, resume=resume)
