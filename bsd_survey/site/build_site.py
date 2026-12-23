#!/usr/bin/env python3
"""Build the static website (GitHub Pages) from the survey databases.

    python3 build_site.py [--out ../../docs] DB.json [DB.json ...]

Each DB is the output of collect.py for one precision run (e.g. 53 and 200
bits). The site has an index of all test cases and one page per curve with
every computed quantity, plus, for each case and run, a Sage script (shown in
the page, with a copy button) that reproduces it using only Sage,
hyperellipticmumford and darmonpoints, and the raw result record.
"""

import argparse
import html
import json
import shutil
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_URL = "https://github.com/mmasdeu/hyperellipticmumford"
CODE_COMMIT = "HEAD"
PERIODS = {}   # case id -> entry of periods/periods.json["cases"]
NERON = {}     # curve -> entry of periods/periods.json["curves"]
TYPES = {}     # case id -> {"type": "a"|"b"|"c"|None, ...} from data/reduction_types.json
TAM_EXTRA = {}  # curve label -> {prime: c_p} computed later (data/tamagawa_frobenius.json)
TYPE_TEXT = {
    "a": "two projective lines meeting transversally in 3 points (theta graph)",
    "b": "a genus-0 curve with two nodes (two loops on one vertex)",
    "c": "two genus-0 curves with one node each, meeting in a smooth point (dumbbell)",
}
DARMONPOINTS_URL = "https://github.com/mmasdeu/darmonpoints"

STATUS_TEXT = {
    "match": ("ok", "agrees"),
    "match_up_to_rational": ("ok", "agrees up to a rational"),
    "mismatch": ("warn", "partial agreement"),
    "running": ("pending", "in progress"),
    "timeout": ("pending", "timed out"),
    "error": ("bad", "error"),
    "skipped": ("muted", "skipped"),
    "inconclusive": ("warn", "inconclusive"),
    "unreliable": ("muted", "unreliable at 2"),
}


def unreliable_at_2(rec, row=None):
    """True for a rank >= 2 mismatch on a genus-2 curve with bad reduction at 2 whose away
    heights come from Magma's LocalIntersectionData and were not verified against the
    Kummer-surface heights (comparison.kummer_check, bsd_survey/tools/kummer_check_away.sage):
    Magma's local terms at 2 were found to be wrong in some cases. Mismatches whose ratio is a
    small rational once the last two digits are dropped are a precision effect and keep
    their partial-agreement verdict."""
    case = rec.get("case", {})
    method = (rec.get("regulator") or {}).get("away_method")
    if not (rec.get("status") == "mismatch" and case.get("mw_rank", 0) >= 2
            and case.get("N", 1) % 2 == 0 and method in (None, "Magma LocalIntersectionData")
            and "kummer_check" not in (rec.get("comparison") or {})):
        return False
    d, n = (row or {}).get("closest_rational_digits"), (row or {}).get("ratio_precision")
    return d is None or n is None or d < n - 2


e = html.escape


# ----------------------------------------------------------------- helpers

def case_source(case):
    """Where a test curve comes from: "Sutherland" (genus2curves.txt), "LMFDB" or "other"."""
    if str(case.get("source", "")).startswith("genus2curves.txt"):
        return "Sutherland"
    if case.get("lmfdb_url") or "." in str(case.get("label") or ""):
        return "LMFDB"
    return "other"


def reduction_type(case):
    """"a", "b" or "c": the stable-reduction type of the genus-2 curve at p (see about.html); "" if unknown."""
    return (TYPES.get(case["id"]) or {}).get("type") or ""


def type_label(case):
    t = reduction_type(case)
    return f"({t})" if t else "–"


def curve_key(case):
    return case.get("label") or case["id"].rsplit("_p", 1)[0]


def poly_tex(coeffs, var="x"):
    terms = []
    for i in range(len(coeffs) - 1, -1, -1):
        c = coeffs[i]
        if c == 0:
            continue
        sign = "-" if c < 0 else "+"
        a = abs(c)
        mon = "" if i == 0 else (var if i == 1 else f"{var}^{{{i}}}")
        coef = str(a) if (a != 1 or i == 0) else ""
        terms.append((sign, coef + mon))
    if not terms:
        return "0"
    s = ("-" if terms[0][0] == "-" else "") + terms[0][1]
    for sign, t in terms[1:]:
        s += f" {sign} {t}"
    return s


def equation_tex(eqn):
    f, h = eqn
    lhs = "y^2"
    if any(h):
        lhs += " + (" + poly_tex(h) + ")\\,y"
    return f"{lhs} = {poly_tex(f)}"


def padic_html(rec, cls="padic"):
    if rec is None:
        return '<span class="muted">—</span>'
    if isinstance(rec, (int, float, str)):
        return f'<code class="{cls}">{e(str(rec))}</code>'
    s = rec.get("str", "")
    meta = []
    if rec.get("valuation") is not None:
        meta.append(f"val {rec['valuation']}")
    if rec.get("precision_absolute") is not None:
        meta.append(f"abs. prec. {rec['precision_absolute']}")
    m = f' <span class="meta">({", ".join(meta)})</span>' if meta else ""
    return f'<code class="{cls}">{e(s)}</code>{m}'


def matrix_html(rows):
    if not rows:
        return '<span class="muted">—</span>'
    out = ['<table class="matrix">']
    for row in rows:
        out.append("<tr>" + "".join(f"<td>{padic_html(c)}</td>" for c in row) + "</tr>")
    out.append("</table>")
    return "".join(out)


def duration(seconds):
    """12.3 s, 4 min 05 s, or 2 h 05 min 07 s, depending on the length."""
    if round(seconds, 1) < 60:
        return f"{seconds:.1f} s"
    total = int(round(seconds))
    h, rest = divmod(total, 3600)
    m, s = divmod(rest, 60)
    if h == 0:
        return f"{m} min {s:02d} s"
    return f"{h} h {m:02d} min {s:02d} s"


def kv_table(items):
    rows = "".join(f"<tr><th>{k}</th><td>{v}</td></tr>" for k, v in items if v is not None)
    return f'<table class="kv">{rows}</table>'


def badge(status, extra=""):
    cls, text = STATUS_TEXT.get(status, ("muted", status or "—"))
    return f'<span class="badge {cls}">{e(text)}{e(extra)}</span>'


def period_check(cid, rows):
    """Compare the observed ratio with Omega_A / prod_sigma Omega_sigma.

    rows: the summary rows of this case, one per run. Returns a dict with the
    observed rational (from the run with the most digits), the predicted
    period ratio, their relative difference and the number of p-adic digits,
    or None when the periods or a finished result are missing.
    """
    per = PERIODS.get(cid)
    best = None
    for row in rows:
        if row and row.get("closest_rational") is not None:
            if best is None or (row.get("closest_rational_digits") or 0) > (best.get("closest_rational_digits") or 0):
                best = row
    if per is None or best is None:
        return None
    from fractions import Fraction
    obs = Fraction(best["closest_rational"])
    pred = per["period_ratio"]
    rel = abs(pred / float(obs) - 1) if obs != 0 else float("inf")
    return {"observed": obs, "predicted": pred, "rel": rel, "ok": rel < 1e-8,
            "digits": best.get("closest_rational_digits"), "precision": best.get("ratio_precision"),
            "per": per}


def verdict(row):
    """One-line human summary of a result row from the database summary."""
    st = row.get("status")
    if st in ("match", "match_up_to_rational", "mismatch"):
        r = row.get("closest_rational")
        d = row.get("closest_rational_digits")
        n = row.get("ratio_precision")
        if r is not None and d is not None:
            return f"ratio = {r} to {d}/{n} digits"
    if st == "error":
        return (row.get("reason") or "")[:80]
    if st == "skipped":
        return (row.get("reason") or "")[:80]
    return ""


CODE_FILES = {
    "discontinuous_groups.py": "discontinuous_groups.py",
    "padic_bsd.py": "padic_bsd.py",
    "run_case.sage": "bsd_survey/run_case.sage",
}


# ------------------------------------------------- Neron normalization

import sys as _sys
_sys.path.insert(0, str(HERE.parent))
from collect import parse_padic  # noqa: E402
from fractions import Fraction  # noqa: E402

PRIMARY_RUN = "200 bits"


def _vp(q, p):
    """p-adic valuation of a nonzero rational."""
    q = Fraction(q)
    v, a, b = 0, q.numerator, q.denominator
    while a % p == 0:
        a //= p
        v += 1
    while b % p == 0:
        b //= p
        v -= 1
    return v


def format_padic(y, N, p):
    """Sage-style string of the p-adic number y (a rational) modulo p^N."""
    if y == 0 or _vp(y, p) >= N:
        return f"O({p}^{N})"
    v = _vp(y, p)
    u = Fraction(y) / Fraction(p) ** v
    mod = p ** (N - v)
    n = u.numerator * pow(u.denominator, -1, mod) % mod
    terms, k = [], v
    while n:
        d = n % p
        if d:
            pw = "" if k == 0 else (f"{p}" if k == 1 else f"{p}^{k}")
            terms.append(str(d) if k == 0 else (pw if d == 1 else f"{d}*{pw}"))
        n //= p
        k += 1
    return " + ".join(terms + [f"O({p}^{N})"])


def _candidate_extras():
    """Fields of data/*candidates.json added after a case was run (e.g. unknown_factor)."""
    out = {}
    for name in ("candidates.json", "extra_candidates.json", "g2db_candidates.json"):
        path = HERE.parent / "data" / name
        if path.exists():
            data = json.loads(path.read_text())
            for c in (data["candidates"] if isinstance(data, dict) else data):
                out[c["id"]] = c
    return out


CANDIDATE_EXTRAS = _candidate_extras()


def period_tol(per):
    """Tolerance for identifying the period ratio with a rational: ten times the spread of the
    modular-symbol periods over different cycles (their numerical error), at least 1e-14."""
    return max(10 * (per.get("symbol_period_spread") or 0), 1e-14)


def bsd_constants(case):
    """Tamagawa numbers and Sha as shown on the site.

    Returns (tamagawa product of the known c_l, sorted list of primes whose c_l is not
    known, {prime: c} for the c_l computed after the run (data/tamagawa_frobenius.json),
    whether #Sha is known). For LMFDB curves the Tamagawa product and the analytic order
    of Sha come from the LMFDB; for the curves of genus2curves.txt Sha is not computed
    and some c_l may be unknown (tamagawa_numbers[l] is None)."""
    tn = dict(case.get("tamagawa_numbers") or {})
    extra = {q: c for q, c in TAM_EXTRA.get(case.get("label"), {}).items()
             if str(q) in tn and tn[str(q)] is None and c}
    prod = int(case["tamagawa_product"])
    for q, c in extra.items():
        prod *= int(c)
    unknown = sorted(int(q) for q, v in tn.items() if v is None and q not in extra and str(q) not in extra)
    sha_known = "Sha" not in str(case.get("unknown_factor") or CANDIDATE_EXTRAS.get(case["id"], {}).get("unknown_factor") or "")
    return prod, unknown, extra, sha_known


def tamagawa_text(case):
    """Curve-page text: the product of the known c_l, which c_l are unknown, and which were
    computed from the Frobenius action on the components (tools/tamagawa)."""
    prod, unknown, extra, _ = bsd_constants(case)
    tn = case.get("tamagawa_numbers") or {}
    parts = [f"c<sub>{q}</sub> = {extra.get(q, extra.get(str(q), v))}" for q, v in sorted(tn.items(), key=lambda t: int(t[0]))
             if v is not None or q in extra or str(q) in extra]
    txt = f"product of the known c<sub>ℓ</sub>: {prod}"
    if parts:
        txt += " (" + ", ".join(parts) + ")"
    if extra:
        txt += "; " + ", ".join(f"c<sub>{q}</sub>" for q in extra) + " computed from the Frobenius action on the components of the regular model"
    txt += "; not known: " + ", ".join(f"c<sub>{q}</sub>" for q in unknown) if unknown else "; all known"
    return txt


def unknown_symbol_now(symbol, extra):
    """The unknown factor once the c_l in extra are known (e.g. '#Sha c_2 c_3' -> '#Sha c_3')."""
    for q in extra:
        symbol = symbol.replace(f" c_{q}", "").replace(f"c_{q} ", "").replace(f"c_{q}", "")
    return symbol.strip()


def neron_view(cid, rec, row):
    """The comparison in the Neron normalization.

    The computed L_p is in the modular-symbol normalization; multiplying it by
    prod_sigma Omega_sigma / Omega_A = 1/r puts it in the Neron one. Here r is
    the rational period ratio, identified with the observed ratio when they
    agree numerically.
    """
    per = PERIODS.get(cid)
    cmp = rec.get("comparison", {})
    if not per or not row or row.get("closest_rational") is None or not cmp.get("ratio"):
        return None
    p = int(rec["case"]["p"])
    r = Fraction(row["closest_rational"])
    unknown = rec["case"].get("unknown_factor") or CANDIDATE_EXTRAS.get(cid, {}).get("unknown_factor")
    if r != 0 and unknown:
        # The formula predicts r = (period ratio) * (an unknown rational, e.g.
        # c_2 #Sha / index^2): report that rational and how well the computed
        # ratio agrees with r.
        rp = Fraction(per["period_ratio"]).limit_denominator(10 ** 4)
        if abs(per["period_ratio"] / float(rp) - 1) < period_tol(per):
            xr, Nr = parse_padic(cmp["ratio"]["str"], p)
            xl, Nl = parse_padic(cmp["leading_s"]["str"], p)
            vr, vp_ = _vp(r, p), _vp(rp, p)
            y = xr / r
            N = Nr - vr
            k = N if y == 1 else min(_vp(y - 1, p), N)
            _, _, extra, _ = bsd_constants(rec["case"])
            cfac = 1
            for c in extra.values():
                cfac *= int(c)
            return {
                "ok": True, "r": rp, "per": per, "p": p, "unknown": r / rp / cfac,
                "unknown_symbol": unknown_symbol_now(unknown, extra), "computed_c": extra,
                "ratio": format_padic(xr / rp, Nr - vp_, p), "digits": k, "precision": N, "full": k >= N,
                "left": format_padic(xl / rp, Nl - vp_, p),
            }
    if r == 0 or abs(per["period_ratio"] / float(r) - 1) > period_tol(per):
        return {"ok": False, "r_obs": r, "r_pred": per["period_ratio"], "per": per}
    vr = _vp(r, p)
    xr, Nr = parse_padic(cmp["ratio"]["str"], p)
    xl, Nl = parse_padic(cmp["leading_s"]["str"], p)
    y = xr / r
    N = Nr - vr
    k = N if y == 1 else min(_vp(y - 1, p), N)
    return {
        "ok": True, "r": r, "per": per, "p": p,
        "ratio": format_padic(y, N, p), "digits": k, "precision": N, "full": k >= N,
        "left": format_padic(xl / r, Nl - vr, p),
    }


def primary(c):
    """(run name, record, summary row) shown for a case: the 200-bit run when it
    has finished or was stopped, otherwise the 53-bit one."""
    recs, rows = c["recs"], c["rows"]
    if PRIMARY_RUN in recs and recs[PRIMARY_RUN].get("status") != "running":
        return PRIMARY_RUN, recs[PRIMARY_RUN], rows.get(PRIMARY_RUN)
    for run in recs:
        if run != PRIMARY_RUN and recs[run].get("status") not in ("running", None):
            return run, recs[run], rows.get(run)
    run = next(iter(recs))
    return run, recs[run], rows.get(run)


ERROR_KINDS = [
    # (substring of the error text or traceback, short label, explanation)
    ("must have disjoint support", "Magma: common support",
     "Magma's LocalIntersectionData needs generators with disjoint support"),
    ("Fibre blowups over number fields", "Magma: regular model",
     "Magma cannot build the regular model (fibre blowups over number fields not implemented)"),
    ("RegModel/interface.m", "Magma: regular model",
     "assertion failed inside Magma's regular-model code"),
    ("Codomain(ip)", "Magma: regular model",
     "assertion failed in Magma's local intersection data on the regular model"),
    ("does not lie in scheme", "Magma: regular model",
     "a point does not lie on Magma's regular model"),
    ("Error evaluating Magma code", "Magma: other", "error inside Magma"),
    ("lift_x_to_Omega", "lifting",
     "the lifting of points to the Schottky domain gave up (candidate set grew)"),
    ("has no inverse", "p-adic division",
     "Sage cannot invert a unit in the ramified extension"),
    ("not a scalar multiple", "L-series", "the modular symbol is not a scalar multiple of the expected one"),
]


def error_kind(rec):
    """(short label, explanation) for a result with status error."""
    text = (rec.get("error") or "") + (rec.get("traceback") or "")
    for key, label, why in ERROR_KINDS:
        if key in text:
            return label, why
    stage = rec.get("error_stage")
    return (f"other ({stage})" if stage else "other"), (rec.get("error") or "")[:120]


def outcome(cid, rec, row):
    """(badge class, badge text, one-line summary, filter key) for a result."""
    st = rec.get("status")
    if unreliable_at_2(rec, row):
        return ("muted", "unreliable at 2",
                "local heights at 2 from Magma are not trusted (bad reduction at 2); no verdict", "unreliable")
    if st == "mismatch" and row and (row.get("closest_rational_excess_digits") or 0) < 2:
        # The best small rational agrees with the ratio only to about as many digits as a
        # random p-adic number would (excess = digits - 2 log_p(height) < 2): no rational fit.
        return ("bad", "no rational fit",
                f"the ratio is not a small rational (best fit {row.get('closest_rational')} only to "
                f"{row.get('closest_rational_digits')}/{row.get('ratio_precision')} digits)", "mismatch")
    if st in ("match", "match_up_to_rational", "mismatch"):
        nv = neron_view(cid, rec, row)
        if nv is None:
            return "pending", "periods pending", verdict(row) if row else "", "running"
        if not nv["ok"]:
            return "bad", "differs", f"ratio {nv['r_obs']} ≠ Ω_A/∏Ω_σ = {nv['r_pred']:.6g}", "mismatch"
        line = f"ratio = 1 to {nv['digits']}/{nv['precision']} digits"
        if nv.get("unknown") is not None:
            line = (f"ratio = {nv['unknown']} to {nv['digits']}/{nv['precision']} digits "
                    f"(expected: {nv['unknown_symbol']}, not known)")
        if nv["full"]:
            if nv.get("unknown") is not None and nv["unknown"] != 1:
                return "ok", "agrees up to a rational", line, "match"
            return "ok", "agrees", line, "match"
        return "warn", "partial agreement", line, "mismatch"
    if st == "timeout":
        return "muted", "stopped", (rec.get("reason") or "")[:90], "timeout"
    if st == "running":
        return "pending", "in progress", "", "running"
    if st == "error":
        label, why = error_kind(rec)
        return "bad", f"error: {label}", why, "error"
    return "bad", st or "—", (rec.get("reason") or rec.get("error") or "")[:90], st or ""


def publish_code(out):
    """Copy the current code files to out/code/<sha256>/<name> (provenance)."""
    import hashlib
    repo = HERE.parent.parent
    for name, rel in CODE_FILES.items():
        data = (repo / rel).read_bytes()
        h = hashlib.sha256(data).hexdigest()
        d = out / "code" / h
        d.mkdir(parents=True, exist_ok=True)
        (d / name).write_bytes(data)


def code_files_html(out):
    """Table of the archived code files in out/code/<sha256>/<name>."""
    rows = []
    for d in sorted((out / "code").iterdir()):
        if not d.is_dir():
            continue
        for f in sorted(d.iterdir()):
            rows.append((f.name, d.name))
    rows.sort()
    body = "".join(f'<tr><td><a href="code/{e(h)}/{e(n)}">{e(n)}</a></td><td><code>{e(h)}</code></td></tr>'
                   for n, h in rows)
    return f'<table class="list"><thead><tr><th>file</th><th>SHA-256</th></tr></thead><tbody>{body}</tbody></table>'


def neron_ratio_str(cmp, rec, r):
    p = int(rec["case"]["p"])
    x, N = parse_padic(cmp["ratio"]["str"], p)
    return format_padic(x / Fraction(r), N - _vp(Fraction(r), p), p)


def sage_script(rec, run_name, code_commit, period_ratio=None):
    """A self-contained Sage script reproducing one published result.

    It only uses Sage and the functions of hyperellipticmumford
    (discontinuous_groups, padic_bsd) and darmonpoints, and makes the same calls
    in the same order as bsd_survey/run_case.sage, so with the same seed it
    gives the same numbers.
    """
    case = rec["case"]
    params = rec.get("parameters", {})
    env = rec.get("environment", {})
    cmp = rec.get("comparison", {})
    bits, seed = params.get("bits"), params.get("seed", 0)
    dp_commit = env.get("darmonpoints_git_commit") or "main"
    rank = int(case["mw_rank"])
    g = int(case.get("genus", 2))
    f, h = case["eqn"]
    name = case.get("label") or case["id"]
    src = f"LMFDB {case['label']}" if case.get("label") else case.get("source", "")
    L = []
    w = L.append
    w(f"# Exceptional-zero p-adic BSD check for {name} at p = {case['p']} (rank {rank}),")
    w(f"# {bits} bits, random seed {seed}. Run with:  sage this_file.sage")
    w("#")
    w("# Needs SageMath (10.6 was used)" + (" and Magma" if rank and not case.get("two_model") else "") + ", with these on the Python path:")
    w(f"#   hyperellipticmumford  {REPO_URL}  (commit {code_commit[:10]})")
    w(f"#   darmonpoints          {DARMONPOINTS_URL}  (commit {dp_commit[:10]})")
    w("# e.g.")
    w(f"#   git clone {REPO_URL}.git && git -C hyperellipticmumford checkout {code_commit[:10]}")
    w(f"#   git clone {DARMONPOINTS_URL}.git && git -C darmonpoints checkout {dp_commit[:10]}")
    w("#   (cd darmonpoints && sage -pip install -e .)")
    w("#   PYTHONPATH=$PWD/hyperellipticmumford sage this_file.sage")
    w("")
    explicit = bool(case.get("generators"))
    w("from discontinuous_groups import MumfordCurve_from_polynomial"
      + ((", height_matrix_cyclotomic" if explicit else ", regulator_cyclotomic") if rank else ""))
    if g == 2:
        w("from padic_bsd import (sextic_model, schottky_fields, newform_space, padic_L_leading_coefficient,")
        w("                       robust_period_matrix, L_invariant_matrix, descend_to_Qp)")
    else:
        w("from padic_bsd import (hyperelliptic_model, schottky_fields, newform_space,")
        w("                       padic_L_leading_coefficient_general, robust_period_matrix,")
        w("                       L_invariant_matrix, descend_to_Qp)")
    w("")
    w(f"set_random_seed({seed})")
    w(f'magma.eval("SetSeed({seed});")' if rank else "")
    if not rank:
        L.pop()
    w("")
    w(f"# The curve y^2 + h(x) y = f(x) ({src}); coefficients from the constant term up")
    w(f"f = {f}")
    w(f"h = {h}")
    w(f"p, N = {case['p']}, {case['N']}             # p || N, split purely toric reduction")
    w(f"rank, tamagawa, sha, torsion = {rank}, {case['tamagawa_product']}, {case['analytic_sha']}, {case['torsion_order']}")
    w(f"bits = {bits}")
    w("")
    w(f"g = {g}                                      # genus = dimension of J = degree of the Hecke field")
    w("digits = ZZ(ceil(bits / RR(p).log(2)))     # p-adic digits")
    w("")
    w(f"# Model y^2 = F(x) with deg F = {2 * g + 2}, and the p-adic fields of the Schottky uniformization")
    w("F, _ = sextic_model(f, h)" if g == 2 else "F, _ = hyperelliptic_model(f, h)")
    w("C = HyperellipticCurve(F)")
    w("fields = schottky_fields(F, p, digits)")
    w("base, Cp = fields['base'], fields['Cp']")
    w("m = fields['e'] * digits                   # precision in units of the base uniformizer")
    w("")
    w("# Analytic side: leading coefficient of prod_sigma L_p(f^sigma, T), T = (1+p)^s - 1")
    w("space, _ = newform_space(C, N, p)")
    w("# L_p(A, s) = prod_sigma L_p(f^sigma, s) vanishes to order r + g: each factor to order r/g + 1")
    w("lead_T, _, _, phi, _ = padic_L_leading_coefficient(space, p, digits, rank // g + 1, N)" if g == 2 else
      "lead_T, _, phi, _ = padic_L_leading_coefficient_general(space, p, digits, rank // g + 1, N)")
    w("")
    w("# L-invariant det(log Q * (ord Q)^-1) of the Schottky period matrix Q")
    w("X = MumfordCurve_from_polynomial(F.change_ring(base), base=base, Cp=Cp, ncpus=1)")
    w("X.initialize_groups(m)")
    w("Q, _ = robust_period_matrix(X, m)")
    w("Lambda, _ = descend_to_Qp(L_invariant_matrix(Q).determinant())")
    w("")
    if rank and explicit:
        w("# Schneider's cyclotomic p-adic regulator of explicit points (u, v): the classes of")
        w("# D - (deg u/2) D_oo, D the divisor u(x) = 0, y = v(x) on y^2 = F(x). Off the diagonal the")
        w("# local heights pair D_i - C_{s_i} with D_j - C_{s_j} (C_s the fibre over x = s); on it,")
        w("# D_i is paired with its image (u, -v) under the hyperelliptic involution, which")
        w("# represents -P_i: h(P_i, P_i) = -h(P_i, iota P_i).")
        w("R.<x> = QQ[]")
        w(f"gens = [{', '.join(f'(R({u}), R({v}))' for u, v in case['generators'])}]")
        am = case.get("two_model")
        if am:
            w(f"# Heights away from p without Magma: y^2 = F is smooth at the odd primes other than p, and")
            w(f"# over K = Q({am.get('name', 'a')}) the model y0^2 + h0 y0 = f0, y0 = (c y - h0(x))/2, is smooth at 2.")
            w(f"K.<{am.get('name', 'a')}> = NumberField(R({am['field']}))")
            w(f"two_model = (K, K['x']({am['f0']}), K['x']({am['h0']}), K({am['c']}))")
        else:
            w("two_model = None                           # heights away from p by Magma")
        w("H, _ = height_matrix_cyclotomic(X, base, m, F, gens, two_model=two_model, magma=magma)")
        w(f"reg, _ = descend_to_Qp(H.determinant() / {int(case.get('generators_index', 1))}^2)")
    elif rank:
        w("# Schneider's cyclotomic p-adic regulator (heights away from p computed by Magma)")
        w("reg, _ = descend_to_Qp(regulator_cyclotomic(C.jacobian(), X, base, m, magma=magma)[0])")
    else:
        w("reg = 1                                    # rank 0")
    w("")
    w("# Both sides of the formula, in Q_p")
    w("K = Qp(p, max(Lambda.parent().precision_cap(), digits + 10))")
    if g == 2:
        w("left = K(lead_T) * K(1 + p).log()^(rank + g)")
    else:
        w("# (-1)^g: Pollack-Stevens orientation of the symbol (see the Method page; it is 1 in genus two)")
        w("left = (-1)^g * K(lead_T) * K(1 + p).log()^(rank + g)")
    w("right = K(Lambda) * K(reg) * QQ(tamagawa) * sha / torsion^2")
    w("")
    if period_ratio is not None:
        w("# Neron normalization: divide by Omega_A / prod_sigma Omega_sigma, the Neron real period over")
        w("# the periods of the modular symbol (bsd_survey/periods: omega.m and symbol_periods.sage)")
        w(f"r = QQ({str(period_ratio)!r})")
        w("left = left / r")
    w('print("lim L_p(A,s)/s^(r+g) =", left)')
    w('print("L-inv * Reg * #Sha * prod c / #tors^2 =", right)')
    w('print("ratio =", left / right)')
    if not rank:
        w("")
        w("# Exceptional-zero formula in the modular-symbol normalization")
        w("lalg = phi.values()[0].moment(0).norm()     # prod_sigma of phi_sigma on the path from oo to 0")
        w('print("exceptional-zero ratio =", left * ' + ("r" if period_ratio is not None else "1") + ' / (K(Lambda) * lalg))')
    if cmp.get("ratio"):
        w("")
        w("# Published result:")
        w(f"#   ratio = {cmp['ratio']['str']}" if period_ratio is None else
          f"#   ratio = {neron_ratio_str(cmp, rec, period_ratio)}")
        if cmp.get("exceptional_zero_ratio"):
            w(f"#   exceptional-zero ratio = {cmp['exceptional_zero_ratio']['str']}")
    return "\n".join(L) + "\n"


# ----------------------------------------------------------------- pages

CSS = """
:root { --bg:#fbfbfa; --fg:#1d1d1f; --muted:#6b6b70; --line:#e3e3e0; --card:#ffffff;
  --accent:#2a5bd7; --ok:#1f7a3f; --okbg:#e3f4e8; --warn:#8a5a00; --warnbg:#fff1d6;
  --bad:#a1262b; --badbg:#fde4e4; --pend:#4b4f9a; --pendbg:#e8e9fb; --code:#f3f3f0; }
@media (prefers-color-scheme: dark) { :root { --bg:#151517; --fg:#ececee; --muted:#9a9aa2;
  --line:#2e2e33; --card:#1d1d21; --accent:#8fb0ff; --ok:#7fd69a; --okbg:#173322; --warn:#f0c46b;
  --warnbg:#3a2d10; --bad:#ff9a9a; --badbg:#3d1a1b; --pend:#b9bcff; --pendbg:#25264a; --code:#25252a; } }
* { box-sizing: border-box; }
body { margin:0; font: 15px/1.55 system-ui, -apple-system, "Segoe UI", sans-serif; background:var(--bg); color:var(--fg); }
header.site { border-bottom:1px solid var(--line); background:var(--card); }
header.site .wrap { display:flex; align-items:baseline; gap:1.5rem; padding:.9rem 1.2rem; }
header.site a.home { font-weight:650; color:var(--fg); text-decoration:none; }
header.site nav a { color:var(--muted); margin-right:1rem; text-decoration:none; }
.wrap { max-width:1150px; margin:0 auto; padding:0 1.2rem; }
main.wrap { padding-top:1.5rem; padding-bottom:4rem; }
h1 { font-size:1.6rem; margin:.2rem 0 .3rem; } h2 { font-size:1.25rem; margin:2rem 0 .6rem; }
h3 { font-size:1.05rem; margin:1.2rem 0 .4rem; }
a { color:var(--accent); }
.muted, .meta { color:var(--muted); } .meta { font-size:.85em; }
.lead { color:var(--muted); max-width:70ch; }
.card { background:var(--card); border:1px solid var(--line); border-radius:10px; padding:1rem 1.2rem; margin:1rem 0; }
.cards { display:grid; grid-template-columns:repeat(auto-fit,minmax(150px,1fr)); gap:.8rem; margin:1rem 0; }
.stat { background:var(--card); border:1px solid var(--line); border-radius:10px; padding:.7rem 1rem; }
.stat .n { font-size:1.6rem; font-weight:650; } .stat .l { color:var(--muted); font-size:.85rem; }
table { border-collapse:collapse; }
table.list { width:100%; font-size:.92rem; }
table.list th, table.list td { text-align:left; padding:.45rem .6rem; border-bottom:1px solid var(--line); vertical-align:top; }
table.list th { position:sticky; top:0; background:var(--bg); cursor:pointer; user-select:none; white-space:nowrap; }
table.list th.sorted-asc::after { content:" ▲"; font-size:.7em; } table.list th.sorted-desc::after { content:" ▼"; font-size:.7em; }
table.list td.num, table.list th.num { text-align:right; font-variant-numeric:tabular-nums; }
table.kv th { text-align:left; font-weight:500; color:var(--muted); padding:.25rem 1rem .25rem 0; vertical-align:top; white-space:nowrap; }
table.kv td { padding:.25rem 0; }
table.matrix td { padding:.2rem .6rem .2rem 0; vertical-align:top; }
code { font: .86em/1.45 ui-monospace, SFMono-Regular, Menlo, monospace; }
code.padic { background:var(--code); padding:.05rem .3rem; border-radius:4px; word-break:break-all; }
pre { background:var(--code); padding:.8rem 1rem; border-radius:8px; overflow-x:auto; font-size:.85em; }
.badge { display:inline-block; padding:.1rem .55rem; border-radius:999px; font-size:.8rem; font-weight:550; white-space:nowrap; }
.badge.ok { color:var(--ok); background:var(--okbg); } .badge.warn { color:var(--warn); background:var(--warnbg); }
.badge.bad { color:var(--bad); background:var(--badbg); } .badge.pending { color:var(--pend); background:var(--pendbg); }
.badge.muted { color:var(--muted); background:var(--code); }
.filters { display:flex; flex-wrap:wrap; gap:.6rem; align-items:center; margin:1rem 0; }
.filters input, .filters select { font:inherit; padding:.35rem .6rem; border:1px solid var(--line); border-radius:6px; background:var(--card); color:var(--fg); }
.buttons { display:flex; flex-wrap:wrap; gap:.5rem; margin:.7rem 0 .2rem; }
.btn { font:inherit; font-size:.88rem; padding:.35rem .8rem; border-radius:6px; border:1px solid var(--line); background:var(--card); color:var(--fg); cursor:pointer; text-decoration:none; }
.btn:hover { border-color:var(--accent); color:var(--accent); }
.btn.primary { background:var(--accent); border-color:var(--accent); color:#fff; }
.btn.primary:hover { filter:brightness(1.08); color:#fff; }
details { border-top:1px solid var(--line); padding:.5rem 0; }
details summary { cursor:pointer; font-weight:550; }
.runs { display:flex; gap:.4rem; flex-wrap:wrap; }
.formula { overflow-x:auto; }
footer { color:var(--muted); font-size:.85rem; border-top:1px solid var(--line); margin-top:3rem; padding:1rem 0; }
.toast { position:fixed; bottom:1.2rem; right:1.2rem; background:var(--fg); color:var(--bg); padding:.5rem .9rem; border-radius:8px; opacity:0; transition:opacity .2s; }
.toast.show { opacity:1; }
"""

JS = """
function copyText(id) {
  const t = document.getElementById(id).textContent;
  navigator.clipboard.writeText(t).then(() => toast('Copied to clipboard'));
}
function toast(msg) {
  let el = document.querySelector('.toast');
  if (!el) { el = document.createElement('div'); el.className = 'toast'; document.body.appendChild(el); }
  el.textContent = msg; el.classList.add('show'); setTimeout(() => el.classList.remove('show'), 1400);
}
document.addEventListener('DOMContentLoaded', () => {
  const table = document.querySelector('table.list');
  if (!table) return;
  const rows = () => Array.from(table.tBodies[0].rows);
  const q = document.getElementById('q'), rk = document.getElementById('rank'), src = document.getElementById('src'), rtype = document.getElementById('rtype');
  function filter() {
    const s = (q.value || '').toLowerCase();
    rows().forEach(r => {
      const ok = (!s || r.textContent.toLowerCase().includes(s) || r.dataset.source.toLowerCase().includes(s)) &&
                 (!rk.value || r.dataset.rank === rk.value) &&
                 (!src || !src.value || r.dataset.source === src.value) &&
                 (!rtype || !rtype.value || r.dataset.type === rtype.value);
      r.style.display = ok ? '' : 'none';
    });
  }
  [q, rk, src, rtype].forEach(el => el && el.addEventListener('input', filter));
  table.querySelectorAll('th').forEach((th, i) => th.addEventListener('click', () => {
    const asc = !th.classList.contains('sorted-asc');
    table.querySelectorAll('th').forEach(h => h.classList.remove('sorted-asc', 'sorted-desc'));
    th.classList.add(asc ? 'sorted-asc' : 'sorted-desc');
    const key = r => { const c = r.cells[i]; return c.dataset.sort !== undefined ? c.dataset.sort : c.textContent.trim(); };
    const num = rows().every(r => key(r) === '' || !isNaN(parseFloat(key(r))));
    rows().sort((a, b) => {
      let x = key(a), y = key(b);
      if (num) { x = parseFloat(x); y = parseFloat(y); x = isNaN(x) ? Infinity : x; y = isNaN(y) ? Infinity : y; }
      return (x > y ? 1 : x < y ? -1 : 0) * (asc ? 1 : -1);
    }).forEach(r => table.tBodies[0].appendChild(r));
  }));
});
"""

MATHJAX = ('<script>window.MathJax={tex:{inlineMath:[["\\\\(","\\\\)"]]}};</script>'
           '<script defer src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-chtml.js"></script>')

FORMULA = r"""\[
\lim_{s\to 0}\frac{L_p(A,s)}{s^{r+g}} \;=\; \mathcal{L}_p(A)\cdot\operatorname{Reg}_p(A/\mathbb{Q})\cdot
\frac{\#\text{Ш}(A/\mathbb{Q})\cdot\prod_{\ell\mid N}c_\ell}{\#A(\mathbb{Q})_{\mathrm{tors}}^{2}},
\qquad g = \dim A,\ r = \operatorname{rank}A(\mathbb{Q}).
\]"""


def page(title, body, root):
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{e(title)}</title>
<link rel="stylesheet" href="{root}style.css">
{MATHJAX}
<script src="{root}site.js"></script>
</head><body>
<header class="site"><div class="wrap"><a class="home" href="{root}index.html">p-adic BSD for hyperelliptic Jacobians</a>
<nav><a href="{root}index.html">Cases</a><a href="{root}about.html">Method</a>
<a href="{REPO_URL}">Code</a></nav></div></header>
<main class="wrap">
{body}
<footer>Generated {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')} from the survey databases.
Curve data from the <a href="https://www.lmfdb.org">LMFDB</a>.</footer>
</main></body></html>
"""


def index_page(cases, runs, dbs):
    n_cases = len(cases)
    n_curves = len({curve_key(c["case"]) for c in cases.values()})
    outs = {cid: (primary(c), outcome(cid, primary(c)[1], primary(c)[2])) for cid, c in cases.items()}
    n_ok = sum(1 for (_, o) in outs.values() if o[1] in ("agrees", "agrees up to a rational"))
    n_done = sum(1 for (_, o) in outs.values()
                 if o[1] in ("agrees", "agrees up to a rational", "partial agreement", "differs"))
    n_stop = sum(1 for (_, o) in outs.values() if o[1] == "stopped")
    n_g2 = sum(1 for c in cases.values() if c["case"].get("genus", 2) == 2)
    g3 = [c["case"] for c in cases.values() if c["case"].get("genus", 2) == 3]
    n_g3 = len(g3)
    G3_NAMES = {"X0-41_p41": "X<sub>0</sub>(41)", "X0-95w19_p5": "X<sub>0</sub>(95)/w<sub>19</sub>",
                "X0-41-tw-4_p41": "the rank-3 quadratic twist of X<sub>0</sub>(41) by \\(\\mathbb{Q}(i)\\)"}
    g3_list = [G3_NAMES.get(c["id"], e(c.get("label") or c["id"])) for c in sorted(g3, key=lambda c: c["N"])]
    g3_names = ", ".join(g3_list[:-1]) + (" and " if len(g3_list) > 1 else "") + (g3_list[-1] if g3_list else "")
    stats = [
        f'<div class="stat"><div class="n">{n_cases}</div><div class="l">test cases (curve, p)</div></div>',
        f'<div class="stat"><div class="n">{n_curves}</div><div class="l">curves</div></div>',
        f'<div class="stat"><div class="n">{n_ok}/{n_done}</div><div class="l">finished cases where the ratio is 1 '
        f'to the working precision</div></div>',
    ]
    n_unrel = sum(1 for (_, o) in outs.values() if o[3] == "unreliable")
    if n_unrel:
        stats.append(f'<div class="stat"><div class="n">{n_unrel}</div><div class="l">rank-2 cases with bad reduction at 2 '
                     f'and no verdict: Magma\u2019s local heights at 2 are not trusted</div></div>')
    if n_stop:
        stats.append(f'<div class="stat"><div class="n">{n_stop}</div><div class="l">stopped (too slow for large p or in the '
                     f'rank-2 regulator)</div></div>')
    head = ("<tr><th>Curve</th><th class='num'>g</th><th class='num'>N</th><th class='num'>p</th>"
            "<th title='stable reduction type at p, see Method'>Type</th>"
            "<th class='num'>rank</th><th class='num'>tors</th><th class='num'>∏c</th><th class='num'>Ш</th>"
            "<th>Result</th><th class='num' title='the rational number the ratio of the two sides equals, when the "
            "formula predicts an unknown factor (such as #Ш c_2 for curves not in the LMFDB)'>rational</th>"
            "<th class='num'>digits</th></tr>")
    body_rows = []
    for cid, c in sorted(cases.items(), key=lambda kv: (kv[1]["case"].get("genus", 2), kv[1]["case"]["N"], kv[0])):
        case = c["case"]
        key = curve_key(case)
        (run, rec, row), (cls, text, line, fkey) = outs[cid]
        note = "" if run == PRIMARY_RUN else f' <span class="meta">({e(run)} only)</span>'
        nv = neron_view(cid, rec, row) if fkey in ("match", "mismatch") and text != "no rational fit" else None
        # correct digits / available digits: k/N when the ratio is 1 + O(p^k) with precision O(p^N)
        digits = f'{nv["digits"]}/{nv["precision"]}' if nv and nv.get("ok") else ""
        dsort = (nv["digits"] if nv and nv.get("ok") else -1)
        rat = nv.get("unknown") if nv and nv.get("ok") else None
        rat_cell = (f'<td class="num" title="{e("predicted: " + nv["unknown_symbol"])}">{e(str(rat))}</td>'
                    if rat is not None else '<td class="num"></td>')
        tprod, tunk, _, sha_known = bsd_constants(case)
        tam_cell = (f'<td class="num">{tprod}' + "".join(f"·c<sub>{q}</sub>" for q in tunk) + '</td>')
        sha_cell = (f'<td class="num" title="analytic order of Ш (LMFDB)">{case["analytic_sha"]}</td>' if sha_known
                    else '<td class="num" title="Ш not computed (curve not in the LMFDB)">?</td>')
        name = case.get("label") or case.get("source", case["id"]).split(",")[0]
        body_rows.append(
            f'<tr data-rank="{case["mw_rank"]}" data-status="{e(fkey)}" data-source="{case_source(case)}" data-type="{reduction_type(case) or "none"}">'
            f'<td><a href="curves/{e(key)}.html#p{case["p"]}">{e(name)}</a>'
            + (f' <a class="meta" href="{e(case["lmfdb_url"])}" title="LMFDB page of the curve">LMFDB</a>'
               if case.get("lmfdb_url") else "") + '</td>'
            f'<td class="num">{case.get("genus", 2)}</td>'
            f'<td class="num">{case["N"]}</td><td class="num">{case["p"]}</td>'
            f'<td title="{e(TYPE_TEXT.get(reduction_type(case), ""))}">{type_label(case)}</td>'
            f'<td class="num">{case["mw_rank"]}</td><td class="num">{case["torsion_order"]}</td>'
            + tam_cell + sha_cell +
            f'<td data-sort="{e(text)}"><span class="badge {cls}">{e(text)}</span>{note}</td>'
            + rat_cell +
            f'<td class="num" data-sort="{dsort}">{digits}</td></tr>')
    db_links = " · ".join(f'<a href="data/{e(Path(d).name)}">{e(Path(d).name)}</a>' for d in dbs)
    body = f"""
<h1>Exceptional-zero p-adic BSD for hyperelliptic Jacobians</h1>
<p class="lead">Numerical checks of the p-adic Birch–Swinnerton-Dyer formula for Jacobians of hyperelliptic
curves of GL<sub>2</sub>-type, at primes of split purely toric reduction: {n_g2} cases of genus two and {n_g3} of
genus three ({g3_names}). They are computed with Schottky uniformization (the L-invariant and the p-adic heights)
and overconvergent modular symbols (the p-adic L-function), at 200 bits of precision.</p>
<div class="card formula">{FORMULA}
<p class="muted" style="margin:0">Here \\(r\\) is the Mordell–Weil rank, \\(g\\) the genus, and \\(L_p(A,s)\\) is
normalized by the Néron real period \\(\\Omega_A\\): it is computed from modular symbols and rescaled by
\\(\\prod_\\sigma\\Omega_\\sigma/\\Omega_A\\), the periods of the modular symbol over the Néron period. The
<em>digits</em> column gives k/N: the ratio of the two sides is known to N p-adic digits and is 1 to
the first k of them (for example 1 + 3<sup>12</sup> + 3<sup>13</sup> + O(3<sup>16</sup>) gives 12/16).
See <a href="about.html">Method</a>.</p></div>
<div class="cards">{''.join(stats)}</div>
<div class="filters">
<input id="q" type="search" placeholder="Filter by label, p, source…" size="28">
<select id="rank"><option value="">all ranks</option><option value="0">rank 0</option><option value="2">rank 2</option><option value="3">rank 3</option></select>
<select id="src"><option value="">all sources</option><option value="LMFDB">LMFDB</option><option value="Sutherland">Sutherland (genus2curves.txt)</option><option value="other">other</option></select>
<select id="rtype" title="stable reduction type at p"><option value="">all types</option><option value="a">type (a)</option><option value="b">type (b)</option><option value="c">type (c)</option><option value="none">no type (genus 3)</option></select>
</div>
<table class="list"><thead>{head}</thead><tbody>
{''.join(body_rows)}
</tbody></table>
<p class="muted">Results at 200 bits; cases marked “53 bits only” were not run at 200 bits. Full databases:
{db_links}. Click a column header to sort.</p>
"""
    return page("p-adic BSD for hyperelliptic Jacobians", body, "")


def result_block(cid, run, rec, row):
    case = rec["case"]
    params = rec.get("parameters", {})
    cmp = rec.get("comparison", {})
    st = rec.get("status")
    slug = f"{cid}_{run.replace(' ', '')}"
    cls, text, line, _ = outcome(cid, rec, row)
    nv = (neron_view(cid, rec, row) if st in ("match", "match_up_to_rational", "mismatch")
          and text != "no rational fit" else None)
    out = [f'<div class="card" id="{e(slug)}"><h3>{e(run)} <span class="badge {cls}">{e(text)}</span></h3>']
    if text == "no rational fit":
        out.append(f'<p>The ratio of the two sides is <code class="padic">{e(cmp["ratio"]["str"])}</code>. It is not '
                   f'close to any small rational number (the best fit, {e(str(row.get("closest_rational")))}, agrees '
                   f'only to {row.get("closest_rational_digits")} of the {row.get("ratio_precision")} digits, which '
                   'chance alone would give), whereas the formula predicts a small rational.</p>')
    elif nv and nv.get("unknown") is not None:
        out.append(f'<p>With \\(L_p\\) normalized by the Néron period, the ratio of the two sides is '
                   f'<code class="padic">{e(nv["ratio"])}</code>: the rational number {e(str(nv["unknown"]))} to '
                   f'{nv["digits"]} of the {nv["precision"]} p-adic digits available. The formula predicts '
                   f'{e(nv["unknown_symbol"])}, which is not known for this curve'
                   + (" (with " + ", ".join(f"c_{q} = {c}" for q, c in nv.get("computed_c", {}).items())
                      + " computed from the Frobenius action on the components)" if nv.get("computed_c") else "")
                   + '.</p>')
    elif nv and nv.get("ok"):
        out.append(f'<p>With \\(L_p\\) normalized by the Néron period, the ratio of the two sides is '
                   f'<code class="padic">{e(nv["ratio"])}</code>: it is 1 to {nv["digits"]} of the '
                   f'{nv["precision"]} p-adic digits available.</p>')
    elif nv:
        out.append(f'<p>{e(line)}</p>')
    elif st in ("error", "skipped", "timeout", "inconclusive"):
        out.append(f'<p class="muted">{e(rec.get("reason") or rec.get("error") or "")}</p>')
    script = sage_script(rec, run, CODE_COMMIT, nv["r"] if nv and nv.get("ok") else None)
    out.append('<details class="script"><summary>Sage script to reproduce this result</summary>'
               '<div class="buttons">'
               f'<button class="btn primary" onclick="copyText(\'script-{e(slug)}\')">Copy to clipboard</button>'
               f'<a class="btn" href="../results/{e(run.replace(" ", ""))}/{e(cid)}.json">Full result (JSON)</a>'
               '</div>'
               f'<pre id="script-{e(slug)}" class="script">{e(script)}</pre></details>')

    if cmp:
        if nv and nv.get("ok"):
            items = [
                ("left side \\(\\lim L_p(A,s)/s^{r+g}\\)", f'<code class="padic">{e(nv["left"])}</code>'),
                ("right side", padic_html(cmp.get("arithmetic"))),
                ("ratio", f'<code class="padic">{e(nv["ratio"])}</code>'),
            ]
        else:
            items = [("left side (modular-symbol normalization)", padic_html(cmp.get("leading_s"))),
                     ("right side", padic_html(cmp.get("arithmetic"))),
                     ("ratio (modular-symbol normalization)", padic_html(cmp.get("ratio")))]
        if "exceptional_zero_ratio" in cmp:
            items.append(("exceptional-zero check", padic_html(cmp.get("exceptional_zero_ratio"))
                          + ' <span class="meta">(\\([s^g]L^{\\phi}_p = \\mathcal{L}_p\\cdot N(\\phi(\\{\\infty\\}-\\{0\\})))\\), '
                            'independent of periods)</span>'))
        if cmp.get("L_invariant_descent_defect") is not None:
            items.append(("descent to Q_p (val. of defect)",
                          e(f"L-invariant {cmp.get('L_invariant_descent_defect')}, "
                            f"regulator {cmp.get('regulator_descent_defect')}")))
        out.append("<h3>Comparison</h3>" + kv_table(items))
        per = PERIODS.get(cid)
        if per:
            nitems = [
                ("Néron real period Ω_A", f'<code>{e(per["Omega_A"][:22])}</code>'
                 + (f' <span class="meta">({NERON.get(per["curve"], {}).get("components_JR")} component(s) of J(ℝ))</span>'
                    if NERON.get(per["curve"]) else "")),
                ("periods of the modular symbol Ω_σ", "<br>".join(f'<code>{e(x[:22])}</code>' for x in per["Omega_sigma"])),
                ("Ω_A / ∏ Ω_σ", f'<code>{per["period_ratio"]:.15g}</code>'
                 + (f' = {e(str(nv["r"]))}' if nv and nv.get("ok") else "")),
                ("left side in the modular-symbol normalization", padic_html(cmp.get("leading_s"))),
                ("ratio in the modular-symbol normalization", padic_html(cmp.get("ratio"))),
            ]
            out.append("<details><summary>Normalization by periods</summary>" + kv_table(nitems) + "</details>")

    model = rec.get("model", {})
    if model:
        out.append("<details><summary>Model and fields</summary>" + kv_table([
            ("sextic F (y² = F)", f"\\({poly_tex(model.get('F', []))}\\)" if model.get("F") else None),
            ("change of variables", e(str(model.get("substitution"))) if model.get("substitution") else "none"),
            ("square removed from content", e(str(model.get("content_square_removed")))),
            ("branch points over Q_{p²}", e(str(model.get("roots_over_Qp2")))),
            ("fields", e(str(model.get("field")))),
        ]) + "</details>")
    out.append("<details><summary>Parameters</summary>" + kv_table(
        [(e(k), e(str(v))) for k, v in params.items()]) + "</details>")
    ms = rec.get("modular_symbols")
    Ls = rec.get("L_series")
    if ms or Ls:
        items = []
        if ms:
            items += [("space", f"<code>{e(ms.get('space', ''))}</code>"),
                      ("Hecke polynomial of T₂", f"<code>{e(ms.get('hecke_polynomial_T2', ''))}</code>"),
                      ("Frobenius primes used", e(str(ms.get("frobenius_primes_used"))))]
        if Ls:
            items += [("coefficient field", f"<code>{e(Ls.get('coefficient_field', ''))}</code>"),
                      ("Tr α, N α", e(f"{Ls.get('alpha_trace')}, {Ls.get('alpha_norm')}")),
                      ("auxiliary prime q", e(str(Ls.get("aux_prime_q")))),
                      ("working moments", e(str(Ls.get("working_moments")))),
                      ] + ([("coefficients of L_a", "<br>".join(f"T^{i}: {padic_html(c)}" for i, c in enumerate(Ls.get("La_coefficients", [])))),
                            ("coefficients of L_b", "<br>".join(f"T^{i}: {padic_html(c)}" for i, c in enumerate(Ls.get("Lb_coefficients", []))))]
                           if "La_coefficients" in Ls else
                           [(f"coefficients of L_{j}", "<br>".join(f"T^{i}: {padic_html(c)}" for i, c in enumerate(cl)))
                            for j, cl in enumerate(Ls.get("L_coefficients", []))]) + [
                      ("lower coefficients vanish", e(str(Ls.get("lower_coefficients_vanish")))),
                      ("leading coefficient in T", padic_html(Ls.get("leading_T")))]
        out.append("<details><summary>Modular symbols and p-adic L-series</summary>" + kv_table(items) + "</details>")
    Li = rec.get("L_invariant")
    if Li:
        pt = Li.get("period_trials", {})
        out.append("<details><summary>Schottky periods and L-invariant</summary>" + kv_table([
            ("period matrix Q", matrix_html(Li.get("periods"))),
            ("base-point trials", e(f"{pt.get('trials')} (relative precisions {pt.get('trial_relative_precisions')})")),
            ("log Q · (ord Q)⁻¹", matrix_html(Li.get("matrix"))),
            ("L-invariant (determinant)", padic_html(Li.get("determinant"))),
        ]) + "</details>")
    reg = rec.get("regulator")
    if reg:
        items = [("regulator", padic_html(reg.get("value")) if isinstance(reg.get("value"), dict) else e(str(reg.get("value"))))]
        if reg.get("height_matrix"):
            items += [("height matrix", matrix_html(reg.get("height_matrix"))),
                      ("generators (Mumford)", "<br>".join(
                          f"<code>{e(g if isinstance(g, str) else '(' + ', '.join(map(str, g)) + ')')}</code>"
                          for g in reg.get("generators", []))),
                      ("index", e(str(reg.get("index"))))]
            if reg.get("auxiliary_fibres"):
                items.append(("auxiliary fibres x = s", e(str(reg["auxiliary_fibres"]))))
            if reg.get("away_method"):
                items.append(("heights away from p", e(reg["away_method"])))
        out.append("<details><summary>p-adic regulator</summary>" + kv_table(items) + "</details>")
    tm = rec.get("timings", {})
    if tm:
        out.append("<details><summary>Timings</summary>" + kv_table(
            [(e(k), duration(v)) for k, v in tm.items()] + [("total", duration(sum(tm.values())))]) + "</details>")
    env = rec.get("environment", {})
    if env:
        items = [(e(k), f"<code>{e(str(v))}</code>") for k, v in env.items() if k != "files_sha256"]
        items += [(f"sha256 {e(k)}", f"<code>{e(v)}</code>") for k, v in env.get("files_sha256", {}).items()]
        items += [("started", e(str(rec.get("started")))), ("finished", e(str(rec.get("finished"))))]
        out.append("<details><summary>Environment</summary>" + kv_table(items) + "</details>")
    if rec.get("traceback"):
        out.append(f"<details><summary>Traceback</summary><pre>{e(rec['traceback'])}</pre></details>")
    out.append("</div>")
    return "\n".join(out)


def curve_page(key, cases, runs):
    first = next(iter(cases.values()))["case"]
    name = first.get("label") or first.get("source", key).split(",")[0]
    url = first.get("lmfdb_url")
    info = kv_table([
        ("equation", f"\\({equation_tex(first['eqn'])}\\)"),
        ("LMFDB", f'<a href="{e(url)}">{e(name)}</a>' if url else e(first.get("source", "not in the LMFDB"))),
        ("conductor", f"{first['conductor']} = {first['N']}" + ("²" if first.get("genus", 2) == 2 else "³" if first.get("genus") == 3 else f"^{first.get('genus')}")),
        ("genus", str(first.get("genus", 2))),
        ("newform level N", str(first["N"])),
        ("End⁰ over Q", e(str(first.get("end_alg")))),
        ("Mordell–Weil rank", f"{first['mw_rank']}" + (" (proved)" if first.get("mw_rank_proved") else "")),
        ("analytic rank", e(str(first.get("analytic_rank")))),
        ("torsion", e(f"{first['torsion_order']}" + (f"  {first['torsion_subgroup']}" if first.get("torsion_subgroup") else ""))),
        ("Tamagawa numbers", tamagawa_text(first)),
        ("Ш", (f"{first['analytic_sha']} (analytic order, from the LMFDB)" if bsd_constants(first)[3]
               else "not computed (the curve is not in the LMFDB)")),
        ("root number", e(str(first.get("root_number")))),
        ("Sato–Tate group", e(str(first.get("st_group")))),
    ])
    types_at = ", ".join(f"p = {c['case']['p']}: ({reduction_type(c['case'])})"
                         for c in sorted(cases.values(), key=lambda c: c["case"]["p"]) if reduction_type(c["case"]))
    if types_at:
        info = info.replace("</table>", f'<tr><th>stable reduction type</th><td>{types_at}</td></tr></table>', 1)
    sections = []
    for cid, c in sorted(cases.items(), key=lambda kv: kv[1]["case"]["p"]):
        p = c["case"]["p"]
        run, rec, row = primary(c)
        others = [r for r in c["recs"] if r != run]
        note = ""
        if run != PRIMARY_RUN:
            note = f'<p class="muted">Computed at {e(run)} only.</p>'
        links = "".join(f' <a href="../results/{e(r.replace(" ", ""))}/{e(cid)}.json">{e(r)} run (JSON)</a>' for r in others)
        extra = f'<p class="muted">Other runs:{links}</p>' if links else ""
        tnote = ""
        if reduction_type(c["case"]):
            t = reduction_type(c["case"])
            tnote = (f'<p class="muted">Stable reduction at p: <strong>type ({t})</strong>, '
                     f'{e(TYPE_TEXT[t])}.</p>')
        sections.append(f'<h2 id="p{p}">p = {p}</h2>' + tnote + note + result_block(cid, run, rec, row) + extra)
    body = f"""
<p class="muted"><a href="../index.html">← all cases</a></p>
<h1>{e(name)}</h1>
{f'<p><a href="{e(url)}">LMFDB page of {e(name)}</a></p>' if url else ''}
<div class="card">{info}</div>
{''.join(sections)}
"""
    return page(f"{name} — p-adic BSD", body, "../")


ABOUT = r"""
<h1>Method</h1>
<p class="lead">How each test case is selected and computed. The code is in
<code>bsd_survey/</code> of the <a href="{repo}">hyperellipticmumford</a> repository; its README has the details.</p>
<h2>Selection</h2>
<p>Genus-two curves in the LMFDB whose Jacobian \(A\) is simple over \(\mathbb{{Q}}\) and of GL<sub>2</sub>-type, so
that \(A\sim A_f\) for a weight-two newform \(f\) of level \(N\) with quadratic coefficient field \(F\), together with
an odd prime \(p\parallel N\) at which the Euler factor of \(A\) is \((1-T)^2\): split purely toric reduction,
\(a_p(f)=1\), and an exceptional zero for each \(L_p(f^\sigma,s)\). In addition, the genus-three modular curve \(X_0(41)\), whose Jacobian
\(J_0(41)\) is attached to the newform orbit 41.2.a.a with cubic coefficient field, at \(p=41\), and the
genus-three quotient \(X_0(95)/w_{{19}}\), also with cubic coefficient field, at \(p=5\). Among the quotients
\(X_0(N)/W\) with \(N\le 600\), these are the only hyperelliptic genus-three curves whose Jacobian is attached to a
single newform orbit; both have rank 0.</p>
<h2>The formula</h2>
<div class="card formula">{formula}</div>
<ul>
<li>\(L_p(A,s)=\prod_\sigma L_p(f^\sigma,(1+p)^s-1)\), from overconvergent modular symbols (Pollack–Stevens). The
eigensymbol is split as \(\phi=\psi_a+\alpha\psi_b\) with rational \(\psi_a,\psi_b\), lifted separately, and the
product over both embeddings is the norm form \(L_a^2+\operatorname{{Tr}}(\alpha)L_aL_b+N(\alpha)L_b^2\), valid
whether \(p\) splits or is inert in \(F\). For the cubic field of \(X_0(41)\) the same is done with
\(\phi=\sum_i\alpha^i\psi_i\), and the product over the three embeddings is the determinant of
\(\sum_i L_{{\psi_i}}\,M_\alpha^i\), with \(M_\alpha\) the matrix of multiplication by \(\alpha\).</li>
<li>\(\mathcal{{L}}_p(A)=\det(\log_p Q\cdot(\operatorname{{ord}}_p Q)^{{-1}})\) from the Schottky period matrix
\(Q\) of the Mumford uniformization, with \(\log_p p=0\). The fixed points of the Whittaker group are
found by Newton's method on \(\theta(\text{{fixed points}})=\text{{branch points}}\). For \(X_0(41)\) the branch points
form four twins, and so do the fixed points, with the same valuations and depths (the quotient of the
Bruhat–Tits tree by the group is the tree spanned by the branch points); this gives the starting point
\(b_0\approx-r_0/4\), \(a_i\approx-x_i/2\), \(b_i-a_i\approx(x_i-y_i)/4\). The period matrix is
computed from five random base points, and the one agreeing with the others is kept: for an unlucky base point
(close to infinity) darmonpoints' period matrix could be wrong beyond a few digits while reporting full precision.
This was fixed in darmonpoints commit f324ed1, after which the period matrix does not depend on the base point and
one computation suffices.</li>
<li>\(\operatorname{{Reg}}_p\) is Schneider's cyclotomic p-adic regulator: the local term at \(p\) from theta
functions on the Mumford curve, the others from Magma's local intersection data. A point is the class of
\(D-\tfrac{{d}}{{2}}C_s\), with \(D\) the effective divisor \(u(x)=0,\ y=v(x)\) of degree \(d\) and \(C_s\) the
fibre over \(x=s\); a diagonal entry pairs \(D\) with its image \((u,-v)\) under the hyperelliptic involution,
which represents \(-P\): \(h(P,P)=-h(P,\iota P)\). For the rank-3 twist of \(X_0(41)\) by \(\mathbb{{Q}}(i)\)
Magma cannot be used: over \(\mathbb{{Q}}\) its regular model at 2 fails, and its local intersection data ignore
\(h\) in a model \(y^2+hy=f\) (intersections are silently dropped). The heights away from \(p\) are computed
directly instead: at odd primes \(y^2=F\) is smooth and \((D_P\cdot D_Q)_q\) is the length of
\(\mathbb{{Z}}_q[x]/(u_P,u_Q,v_P-v_Q)\); at 2 the intersection is computed over \(\mathbb{{Q}}(i)\) on the model of
\(X_0(41)\), which is smooth there; the fibre terms follow from the projection formula. Both local parts were
checked on principal divisors, and the height matrix does not depend on the auxiliary fibres.</li>
<li>Torsion, Tamagawa product and analytic Ш are taken from the LMFDB. The rank-3 twist of \(X_0(41)\) is not
in the LMFDB. Its torsion is \(\mathbb{{Z}}/2\), \(c_{{41}}=10\) (the curve is isomorphic to \(X_0(41)\) over
\(\mathbb{{Q}}_{{41}}\)) and \(c_2=8\). For \(c_2\), Magma's regular model at 2 (computed over \(\mathbb{{Q}}(\zeta_3)\),
which is unramified at 2) has geometric component group \((\mathbb{{Z}}/2)^6\); Frobenius, read off from points over
\(\mathbb{{Q}}_2(\zeta_3)\) and their conjugates, fixes a subgroup of order 8. The formula then predicts that the
ratio is \(\#\text{{Ш}}/[J(\mathbb{{Q}}):\langle P_1,P_2,P_3\rangle]^2\). The classical BSD formula, with
\(\prod_\sigma L'(f^\sigma,1)\) and the real regulator of the three points, gives this quotient as 1 to 30 digits,
so \(\#\text{{Ш}}=1\) if the points generate \(J(\mathbb{{Q}})\) modulo torsion (which is not proved).
The scripts are in <code>bsd_survey/tools</code>.</li>
</ul>
<h2>Normalization by the Néron period</h2>
<p>Overconvergent modular symbols give the p-adic L-function \(L_p^{{\phi}}(A,s)=\prod_\sigma L_p(\phi_\sigma,s)\) of
Sage's Hecke eigensymbol \(\phi\), which is scaled so that one of its coordinates equals 1 (in rank 0 this is
\(\phi(\{{\infty\}}-\{{0\}})\), in rank 2 an arbitrary coordinate). The p-adic L-function in the formula is normalized by the
Néron real period instead:
\[L_p(A,s)=\frac{{\prod_\sigma\Omega_\sigma}}{{\Omega_A}}\,L_p^{{\phi}}(A,s),\]
where \(\Omega_A\) is the Néron real period of the Jacobian, computed in Magma from the big period matrix of a minimal
model with the differentials \(x^i\,dx/(2y+h)\), times the number of components of \(A(\mathbb{{R}})\), and
\(\Omega_\sigma\) is the period of \(\phi_\sigma\): the real part of
\(2\pi i\int_{{\infty}}^{{\gamma\infty}} f^\sigma(z)\,dz\) divided by \(\phi_\sigma(\{{\infty,\gamma\infty\}})\), the same for
every \(\gamma\in\Gamma_0(N)\). The quotient \(\Omega_A/\prod_\sigma\Omega_\sigma\) is a rational number (for instance
\(\#A(\mathbb{{Q}})_{{\rm tors}}^2/(\prod c_\ell\cdot\#\text{{Ш}})\) in rank 0); each result page shows it, together with the
values before normalization. The scripts are in <code>bsd_survey/periods/</code>.</p>
<p><b>Orientation.</b> Sage's eigensymbol takes the value \(w(\{{\infty,0\}})\) on the first Manin generator,
where \(w\) is the dual eigenvector and \(\{{\infty,0\}}\) the path from \(\infty\) to \(0\), which has the sign of
\(L(f,1)=2\pi i\int_\infty^0 f(z)\,dz\). Pollack–Stevens symbols are evaluated on divisors, and
\(\{{\infty\}}-\{{0\}}\) is the boundary of the path from \(0\) to \(\infty\); so the symbol whose p-adic
L-function interpolates \(L(f^\sigma,1)/\Omega_\sigma\) is \(-\phi_\sigma\), and \(L_p(A,s)\) carries a sign
\((-1)^g\). For elliptic curves this is the familiar \(L_p'(E,0)=\mathcal{{L}}_p(E)\,L(E,1)/\Omega_E^+\) (checked on
11a1 and 17a1 with <code>E.pollack_stevens_modular_symbol()</code>, whose value on the first generator is
\(-L(E,1)/\Omega_E^+\)). The sign is invisible in genus two and matters for \(X_0(41)\).</p>
<p>In rank 0 the exceptional-zero formula \([s^g]L_p(A,s)=\mathcal{{L}}_p(A)\cdot\prod_\sigma\phi_\sigma(\{{\infty,0\}})\)
(in the symbol's normalization) is also checked on its own; it does not involve any period.</p>
<h2>Reduction types</h2>
<p>For a genus-two curve with split degenerate (toric) reduction at \(p\) the stable reduction is one of three
types (see the section on Mumford curves in genus 2 of the paper):</p>
<ul>
<li><strong>(a)</strong>: two projective lines meeting transversally in three points (theta graph);</li>
<li><strong>(b)</strong>: a genus-0 curve with two nodes (two loops on one vertex);</li>
<li><strong>(c)</strong>: two genus-0 curves with one node each, meeting in a smooth point (dumbbell).</li>
</ul>
<p>The type is read off the six branch points \(r_i\) of \(y^2=F(x)\) in a field where they all lie. A <em>twin</em>
is a pair \(\{{r_i,r_j\}}\) cut off from the other four by one edge of the tree of the branch points, i.e. for all
\(k,l\), \(v(r_i-r_j)+v(r_k-r_l)>v(r_i-r_k)+v(r_j-r_l)\) and \(>v(r_i-r_l)+v(r_j-r_k)\) (these sums change by the same
amount under a Möbius transformation, so the test does not depend on the model). Three twins give type (a). Two twins
give (b) if, for representatives \(c_1,c_2\) of the twins and the two other points \(s_1,s_2\), the three sums
\(v(c_1-c_2)+v(s_1-s_2)\), \(v(c_1-s_1)+v(c_2-s_2)\), \(v(c_1-s_2)+v(c_2-s_1)\) are equal (the four groups form a star),
and (c) otherwise (they form a path). The script is <code>tools/reduction_types.sage</code>.</p>
<h2>Reading the results</h2>
<ul>
<li><span class="badge ok">agrees</span>: the ratio of the two sides is 1 to all the p-adic digits available.</li>
<li><span class="badge ok">agrees up to a rational</span>: the formula involves a factor that is not known for the
curve (#Ш, and some Tamagawa numbers c<sub>ℓ</sub>, for curves not in the LMFDB); the ratio of the two sides equals,
to all the digits available, the rational number shown in the <em>rational</em> column, which the formula predicts
to be that factor. In the ∏c column, the product of the known c<sub>ℓ</sub> is followed by the unknown ones (for example
2·c<sub>2</sub>·c<sub>3</sub>), and a “?” in the Ш column means that Ш was not computed.</li>
<li><span class="badge bad">no rational fit</span>: the ratio of the two sides is not close to any small rational
number (the best fit agrees to no more digits than chance would give); the formula fails numerically for this case.</li>
<li><span class="badge warn">partial agreement</span>: the ratio is 1 to fewer digits than the stated precision; the digits column gives k/N, the k correct digits out of the N available.</li>
<li><span class="badge muted">stopped</span>: the computation was stopped: the L-series for the largest primes, or
the p-adic regulator of one rank-2 curve, took more than a day.</li>
</ul>
<p>The results shown are at 200 bits of precision (for example 127 digits at p = 3 and 36 at p = 47); the cases
with p &gt; 200 were computed at 53 bits.</p>
<h2>Reproducing a case</h2>
<p>Each result shows a Sage script that reproduces it, with a button to copy it. The script uses
only Sage and the functions of hyperellipticmumford (<code>discontinuous_groups.py</code> and
<code>padic_bsd.py</code>) and <a href="{dp}">darmonpoints</a>; it names the commits to check out. It makes the
same calls in the same order, with the same random seed, as the survey run, so it prints the published numbers.
It needs SageMath (10.6 was used) and, in positive rank, Magma (except for the twist of \\(X_0(41)\\)). The full record of every run, including all
intermediate p-adic quantities, is linked next to it; its <em>Environment</em> section records the SHA-256 of
each code file used.</p>
<h2>Code files of the published runs</h2>
<p>The exact files used by the runs shown on this site, identified by their SHA-256 hash (runs made before
<code>padic_bsd.py</code> existed used <code>padic_lseries_rational.py</code> instead):</p>
{codefiles}
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dbs", nargs="+", help="collect.py outputs, one per precision run")
    ap.add_argument("--out", default=str(HERE.parent.parent / "docs"))
    ap.add_argument("--site-url", default="https://mmasdeu.github.io/hyperellipticmumford",
                    help="public URL of the site")
    ap.add_argument("--periods", default=str(HERE.parent / "periods" / "periods.json"),
                    help="output of periods/combine.py (optional)")
    ap.add_argument("--code-commit", default=None,
                    help="hyperellipticmumford commit named in the scripts (default: HEAD)")
    args = ap.parse_args()
    out = Path(args.out)
    for sub in ("curves", "results", "data"):
        if (out / sub).exists():
            shutil.rmtree(out / sub)
        (out / sub).mkdir(parents=True)
    global CODE_COMMIT
    tam_path = HERE.parent / "data" / "tamagawa_frobenius.json"
    if tam_path.exists():
        TAM_EXTRA.update(json.loads(tam_path.read_text()))
    types_path = HERE.parent / "data" / "reduction_types.json"
    if types_path.exists():
        TYPES.update(json.loads(types_path.read_text()))
    if Path(args.periods).exists():
        pdata = json.loads(Path(args.periods).read_text())
        PERIODS.update(pdata.get("cases", {}))
        NERON.update(pdata.get("curves", {}))
    import subprocess
    CODE_COMMIT = args.code_commit or subprocess.run(
        ["git", "-C", str(HERE), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    if (out / "reproduce").exists():
        shutil.rmtree(out / "reproduce")
    # code/ keeps, by SHA-256, the exact files of every published run.
    publish_code(out)

    cases = {}
    runs = []
    for db_path in args.dbs:
        db = json.loads(Path(db_path).read_text())
        bits = sorted({p["bits"] for p in db["parameters"]})
        run = " / ".join(f"{b} bits" for b in bits) or Path(db_path).stem
        runs.append(run)
        rows = {r["id"]: r for r in db["summary"]}
        (out / "results" / run.replace(" ", "")).mkdir(parents=True, exist_ok=True)
        for rec in db["results"]:
            cid = rec["id"]
            c = cases.setdefault(cid, {"case": rec["case"], "recs": {}, "rows": {}})
            c["recs"][run] = rec
            c["rows"][run] = rows.get(cid)
            (out / "results" / run.replace(" ", "") / f"{cid}.json").write_text(json.dumps(rec, indent=1))
        shutil.copy(db_path, out / "data" / Path(db_path).name)

    by_curve = defaultdict(dict)
    for cid, c in cases.items():
        by_curve[curve_key(c["case"])][cid] = c

    (out / "style.css").write_text(CSS)
    (out / "site.js").write_text(JS)
    (out / ".nojekyll").write_text("")
    (out / "index.html").write_text(index_page(cases, runs, args.dbs))
    (out / "about.html").write_text(page("Method — p-adic BSD", ABOUT.format(
        repo=REPO_URL, dp=DARMONPOINTS_URL, formula=FORMULA, codefiles=code_files_html(out)), ""))
    for key, cs in by_curve.items():
        html_text = curve_page(key, cs, runs).replace("{SITE}", args.site_url)
        (out / "curves" / f"{key}.html").write_text(html_text)
    print(f"{len(cases)} cases, {len(by_curve)} curve pages, runs: {runs} -> {out}")


if __name__ == "__main__":
    main()
