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
}

e = html.escape


# ----------------------------------------------------------------- helpers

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


def sage_script(rec, run_name, code_commit):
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
    f, h = case["eqn"]
    name = case.get("label") or case["id"]
    src = f"LMFDB {case['label']}" if case.get("label") else case.get("source", "")
    L = []
    w = L.append
    w(f"# Exceptional-zero p-adic BSD check for {name} at p = {case['p']} (rank {rank}),")
    w(f"# {bits} bits, random seed {seed}. Run with:  sage this_file.sage")
    w("#")
    w("# Needs SageMath (10.6 was used)" + (" and Magma" if rank else "") + ", with these on the Python path:")
    w(f"#   hyperellipticmumford  {REPO_URL}  (commit {code_commit[:10]})")
    w(f"#   darmonpoints          {DARMONPOINTS_URL}  (commit {dp_commit[:10]})")
    w("# e.g.")
    w(f"#   git clone {REPO_URL}.git && git -C hyperellipticmumford checkout {code_commit[:10]}")
    w(f"#   git clone {DARMONPOINTS_URL}.git && git -C darmonpoints checkout {dp_commit[:10]}")
    w("#   (cd darmonpoints && sage -pip install -e .)")
    w("#   PYTHONPATH=$PWD/hyperellipticmumford sage this_file.sage")
    w("")
    w("from discontinuous_groups import MumfordCurve_from_polynomial" + (", regulator_cyclotomic" if rank else ""))
    w("from padic_bsd import (sextic_model, schottky_fields, newform_space, padic_L_leading_coefficient,")
    w("                       robust_period_matrix, L_invariant_matrix, descend_to_Qp)")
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
    w("k = rank // 2 + 1                          # each L_p(f^sigma, s) vanishes to order k")
    w("digits = ZZ(ceil(bits / RR(p).log(2)))     # p-adic digits")
    w("")
    w("# Model y^2 = F(x) with deg F = 6, and the p-adic fields of the Schottky uniformization")
    w("F, _ = sextic_model(f, h)")
    w("C = HyperellipticCurve(F)")
    w("fields = schottky_fields(F, p, digits)")
    w("base, Cp = fields['base'], fields['Cp']")
    w("m = fields['e'] * digits                   # precision in units of the base uniformizer")
    w("")
    w("# Analytic side: leading coefficient of prod_sigma L_p(f^sigma, T), T = (1+p)^s - 1")
    w("space, _ = newform_space(C, N, p)")
    w("lead_T, _, _, phi, _ = padic_L_leading_coefficient(space, p, digits, k, N)")
    w("")
    w("# L-invariant det(log Q * (ord Q)^-1) of the Schottky period matrix Q")
    w("X = MumfordCurve_from_polynomial(F.change_ring(base), base=base, Cp=Cp, ncpus=1)")
    w("X.initialize_groups(m)")
    w("Q, _ = robust_period_matrix(X, m)")
    w("Lambda, _ = descend_to_Qp(L_invariant_matrix(Q).determinant())")
    w("")
    if rank:
        w("# Schneider's cyclotomic p-adic regulator (heights away from p computed by Magma)")
        w("reg, _ = descend_to_Qp(regulator_cyclotomic(C.jacobian(), X, base, m, magma=magma)[0])")
    else:
        w("reg = 1                                    # rank 0")
    w("")
    w("# Both sides of the formula, in Q_p")
    w("K = Qp(p, max(Lambda.parent().precision_cap(), digits + 10))")
    w("left = K(lead_T) * K(1 + p).log()^(2*k)")
    w("right = K(Lambda) * K(reg) * QQ(tamagawa) * sha / torsion^2")
    w('print("lim L_p(A,s)/s^(2k) =", left)')
    w('print("L-inv * Reg * #Sha * prod c / #tors^2 =", right)')
    w('print("ratio =", left / right)')
    if not rank:
        w("")
        w("# Exceptional-zero formula in the modular-symbol normalization")
        w("lalg = phi.values()[0].moment(0).norm()     # prod_sigma phi_sigma({oo} - {0})")
        w('print("exceptional-zero ratio =", left / (K(Lambda) * lalg))')
    if cmp.get("ratio"):
        w("")
        w("# Published result:")
        w(f"#   ratio = {cmp['ratio']['str']}")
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
  const q = document.getElementById('q'), rk = document.getElementById('rank'), st = document.getElementById('status');
  function filter() {
    const s = (q.value || '').toLowerCase();
    rows().forEach(r => {
      const ok = (!s || r.textContent.toLowerCase().includes(s)) &&
                 (!rk.value || r.dataset.rank === rk.value) &&
                 (!st.value || r.dataset.status.split(' ').includes(st.value));
      r.style.display = ok ? '' : 'none';
    });
  }
  [q, rk, st].forEach(el => el && el.addEventListener('input', filter));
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
\lim_{s\to 0}\frac{L_p(A,s)}{s^{2k}} \;=\; \mathcal{L}_p(A)\cdot\operatorname{Reg}_p(A/\mathbb{Q})\cdot
\frac{\#\text{Ш}(A/\mathbb{Q})\cdot\prod_{\ell\mid N}c_\ell}{\#A(\mathbb{Q})_{\mathrm{tors}}^{2}},
\qquad k = \tfrac{r}{2}+1.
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
<header class="site"><div class="wrap"><a class="home" href="{root}index.html">p-adic BSD for genus-two Jacobians</a>
<nav><a href="{root}index.html">Cases</a><a href="{root}about.html">Method</a>
<a href="{REPO_URL}">Code</a></nav></div></header>
<main class="wrap">
{body}
<footer>Generated {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')} from the survey databases.
Curve data from the <a href="https://www.lmfdb.org">LMFDB</a>.</footer>
</main></body></html>
"""


def normalized_cell(chk):
    if chk is None:
        return '<td data-sort="z"><span class="muted">pending</span></td>'
    if chk["ok"]:
        return (f'<td data-sort="a">{badge("match", "")}'
                f'<div class="meta">ratio {chk["observed"]} = Ω<sub>A</sub>/∏Ω<sub>σ</sub></div></td>')
    return (f'<td data-sort="m"><span class="badge warn">differs</span>'
            f'<div class="meta">{chk["observed"]} vs {chk["predicted"]:.6g}</div></td>')


def index_page(cases, runs, dbs):
    counts = defaultdict(int)
    for c in cases.values():
        for run in runs:
            row = c["rows"].get(run)
            if row:
                counts[(run, row["status"])] += 1
    stats = []
    stats.append(f'<div class="stat"><div class="n">{len(cases)}</div><div class="l">test cases (curve, p)</div></div>')
    stats.append(f'<div class="stat"><div class="n">{len({curve_key(c["case"]) for c in cases.values()})}</div><div class="l">curves</div></div>')
    for run in runs:
        ok = counts[(run, "match")] + counts[(run, "match_up_to_rational")]
        done = sum(v for (r, s), v in counts.items() if r == run and s not in ("running",))
        stats.append(f'<div class="stat"><div class="n">{ok}/{done}</div><div class="l">agree at {e(run)} (finished runs)</div></div>')

    checks = {cid: period_check(cid, list(c["rows"].values())) for cid, c in cases.items()}
    n_ok = sum(1 for v in checks.values() if v and v["ok"])
    n_chk = sum(1 for v in checks.values() if v)
    stats.append(f'<div class="stat"><div class="n">{n_ok}/{n_chk}</div><div class="l">ratio = Ω<sub>A</sub>/∏Ω<sub>σ</sub> '
                 f'(BSD holds in the Néron normalization)</div></div>')
    head = ("<tr><th>Curve</th><th class='num'>N</th><th class='num'>p</th><th class='num'>rank</th>"
            "<th class='num'>tors</th><th class='num'>∏c</th><th class='num'>Ш</th>"
            + "".join(f"<th>{e(r)}</th>" for r in runs) + "<th>Néron-normalized</th></tr>")
    body_rows = []
    for cid, c in sorted(cases.items(), key=lambda kv: (kv[1]["case"]["N"], kv[0])):
        case = c["case"]
        key = curve_key(case)
        statuses = []
        cells = []
        for run in runs:
            row = c["rows"].get(run)
            if not row:
                cells.append('<td><span class="muted">not yet run</span></td>')
                continue
            statuses.append(row["status"])
            cells.append(f'<td data-sort="{e(row["status"])}">{badge(row["status"])}'
                         f'<div class="meta">{e(verdict(row))}</div></td>')
        name = case.get("label") or case["id"]
        body_rows.append(
            f'<tr data-rank="{case["mw_rank"]}" data-status="{" ".join(statuses)}">'
            f'<td><a href="curves/{e(key)}.html#p{case["p"]}">{e(name)}</a></td>'
            f'<td class="num">{case["N"]}</td><td class="num">{case["p"]}</td>'
            f'<td class="num">{case["mw_rank"]}</td><td class="num">{case["torsion_order"]}</td>'
            f'<td class="num">{case["tamagawa_product"]}</td><td class="num">{case["analytic_sha"]}</td>'
            + "".join(cells) + normalized_cell(checks.get(cid)) + "</tr>")
    db_links = " · ".join(f'<a href="data/{e(Path(d).name)}">{e(Path(d).name)}</a>' for d in dbs)
    body = f"""
<h1>Exceptional-zero p-adic BSD for genus-two Jacobians</h1>
<p class="lead">Numerical checks of the p-adic Birch–Swinnerton-Dyer formula for Jacobians of
genus-two curves of GL<sub>2</sub>-type at primes of split purely toric reduction, computed with
Schottky uniformization (the L-invariant and the p-adic heights) and overconvergent modular symbols
(the p-adic L-function).</p>
<div class="card formula">{FORMULA}
<p class="muted" style="margin:0">Here \\(r\\) is the Mordell–Weil rank. The p-adic L-function is computed in the
modular-symbol normalization, so the two sides differ by the period ratio
\\(\\Omega_A/\\prod_\\sigma\\Omega_\\sigma\\) (Néron real period over the periods of the modular symbol);
the last column checks that the observed ratio is exactly this number, i.e. that the formula holds in the Néron
normalization. For rank 0 the exceptional-zero formula itself is also checked directly.
See <a href="about.html">Method</a>.</p></div>
<div class="cards">{''.join(stats)}</div>
<div class="filters">
<input id="q" type="search" placeholder="Filter by label, p, ratio…" size="28">
<select id="rank"><option value="">all ranks</option><option value="0">rank 0</option><option value="2">rank 2</option></select>
<select id="status"><option value="">any status</option><option value="match">agrees</option>
<option value="match_up_to_rational">agrees up to a rational</option><option value="mismatch">partial agreement</option>
<option value="running">in progress</option><option value="error">error</option></select>
</div>
<table class="list"><thead>{head}</thead><tbody>
{''.join(body_rows)}
</tbody></table>
<p class="muted">Full databases: {db_links}. Click a column header to sort.</p>
"""
    return page("p-adic BSD for genus-two Jacobians", body, "")


def result_block(cid, run, rec, row):
    case = rec["case"]
    params = rec.get("parameters", {})
    cmp = rec.get("comparison", {})
    st = rec.get("status")
    slug = f"{cid}_{run.replace(' ', '')}"
    out = [f'<div class="card" id="{e(slug)}"><h3>{e(run)} {badge(st)}</h3>']
    if row and verdict(row):
        out.append(f'<p>{e(verdict(row))}'
                   + (f' (closest small rational; {row["closest_rational_excess_digits"]} digits beyond chance)'
                      if row.get("closest_rational_excess_digits") is not None else "")
                   + "</p>")
    if st in ("error", "skipped", "timeout", "inconclusive"):
        out.append(f'<p class="muted">{e(rec.get("reason") or rec.get("error") or "")}</p>')
    chk = period_check(cid, [row])
    if chk:
        if chk["ok"]:
            out.append(f'<p>{badge("match", "")} The ratio {e(str(chk["observed"]))} equals the period ratio '
                       f'Ω<sub>A</sub>/∏<sub>σ</sub>Ω<sub>σ</sub> = {chk["predicted"]:.12g} ('
                       + ("equal to double precision" if chk["rel"] < 1e-15 else f'relative difference {chk["rel"]:.1e}')
                       + f'), so in the Néron normalization the two sides agree: ratio 1 to '
                       f'{chk["digits"]} p-adic digits.</p>')
        else:
            out.append(f'<p><span class="badge warn">differs</span> The ratio {e(str(chk["observed"]))} is not the '
                       f'period ratio Ω<sub>A</sub>/∏<sub>σ</sub>Ω<sub>σ</sub> = {chk["predicted"]:.12g}.</p>')
    script = sage_script(rec, run, CODE_COMMIT)
    out.append('<details class="script"><summary>Sage script to reproduce this result</summary>'
               '<div class="buttons">'
               f'<button class="btn primary" onclick="copyText(\'script-{e(slug)}\')">Copy to clipboard</button>'
               f'<a class="btn" href="../results/{e(run.replace(" ", ""))}/{e(cid)}.json">Full result (JSON)</a>'
               '</div>'
               f'<pre id="script-{e(slug)}" class="script">{e(script)}</pre></details>')

    comp_items = [
        ("left side", padic_html(cmp.get("leading_s"))),
        ("right side", padic_html(cmp.get("arithmetic"))),
        ("ratio", padic_html(cmp.get("ratio"))),
        ("closest rational", e(str(row.get("closest_rational"))) if row and row.get("closest_rational") else None),
    ]
    if "exceptional_zero_ratio" in cmp:
        comp_items += [
            ("exceptional-zero ratio", padic_html(cmp.get("exceptional_zero_ratio"))),
            ("N(φ({∞}−{0}))", e(str(cmp.get("phi_value_norm")))),
            ("tors²·N(φ)/(∏c·Ш)", e(str(cmp.get("period_ratio")))),
        ]
    per = PERIODS.get(cid)
    if per and cmp:
        comp_items += [
            ("Néron real period Ω_A", f'<code>{e(per["Omega_A"][:22])}</code>'
             + (f' <span class="meta">({NERON.get(per["curve"], {}).get("components_JR")} component(s) of J(ℝ))</span>'
                if NERON.get(per["curve"]) else "")),
            ("symbol periods Ω_σ", "<br>".join(f'<code>{e(x[:22])}</code>' for x in per["Omega_sigma"])),
            ("Ω_A / ∏ Ω_σ", f'<code>{per["period_ratio"]:.15g}</code>'),
        ]
    if cmp.get("L_invariant_descent_defect") is not None:
        comp_items.append(("descent to Q_p (val. of defect)",
                           e(f"L-invariant {cmp.get('L_invariant_descent_defect')}, "
                             f"regulator {cmp.get('regulator_descent_defect')}")))
    if cmp:
        out.append("<h3>Comparison</h3>" + kv_table(comp_items))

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
                      ("coefficients of L_a", "<br>".join(f"T^{i}: {padic_html(c)}" for i, c in enumerate(Ls.get("La_coefficients", [])))),
                      ("coefficients of L_b", "<br>".join(f"T^{i}: {padic_html(c)}" for i, c in enumerate(Ls.get("Lb_coefficients", [])))),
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
                      ("generators (Mumford)", "<br>".join(f"<code>{e(g)}</code>" for g in reg.get("generators", []))),
                      ("index", e(str(reg.get("index"))))]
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
    name = first.get("label") or key
    url = first.get("lmfdb_url")
    info = kv_table([
        ("equation", f"\\({equation_tex(first['eqn'])}\\)"),
        ("LMFDB", f'<a href="{e(url)}">{e(name)}</a>' if url else e(first.get("source", "not in the LMFDB"))),
        ("conductor", f"{first['conductor']} = {first['N']}²"),
        ("newform level N", str(first["N"])),
        ("End⁰ over Q", e(str(first.get("end_alg")))),
        ("Mordell–Weil rank", f"{first['mw_rank']}" + (" (proved)" if first.get("mw_rank_proved") else "")),
        ("analytic rank", e(str(first.get("analytic_rank")))),
        ("torsion", e(f"{first['torsion_order']}" + (f"  {first['torsion_subgroup']}" if first.get("torsion_subgroup") else ""))),
        ("Tamagawa product", str(first["tamagawa_product"])),
        ("analytic Ш", str(first["analytic_sha"])),
        ("root number", e(str(first.get("root_number")))),
        ("Sato–Tate group", e(str(first.get("st_group")))),
    ])
    sections = []
    for cid, c in sorted(cases.items(), key=lambda kv: kv[1]["case"]["p"]):
        p = c["case"]["p"]
        blocks = [result_block(cid, run, c["recs"][run], c["rows"].get(run))
                  for run in runs if run in c["recs"]]
        sections.append(f'<h2 id="p{p}">p = {p}</h2>' + "\n".join(blocks))
    body = f"""
<p class="muted"><a href="../index.html">← all cases</a></p>
<h1>{e(name)}</h1>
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
\(a_p(f)=1\), and an exceptional zero for each \(L_p(f^\sigma,s)\).</p>
<h2>The formula</h2>
<div class="card formula">{formula}</div>
<ul>
<li>\(L_p(A,s)=\prod_\sigma L_p(f^\sigma,(1+p)^s-1)\), from overconvergent modular symbols (Pollack–Stevens). The
eigensymbol is split as \(\phi=\psi_a+\alpha\psi_b\) with rational \(\psi_a,\psi_b\), lifted separately, and the
product over both embeddings is the norm form \(L_a^2+\operatorname{{Tr}}(\alpha)L_aL_b+N(\alpha)L_b^2\), valid
whether \(p\) splits or is inert in \(F\).</li>
<li>\(\mathcal{{L}}_p(A)=\det(\log_p Q\cdot(\operatorname{{ord}}_p Q)^{{-1}})\) from the Schottky period matrix
\(Q\) of the Mumford uniformization, with \(\log_p p=0\).</li>
<li>\(\operatorname{{Reg}}_p\) is Schneider's cyclotomic p-adic regulator: the local term at \(p\) from theta
functions on the Mumford curve, the others from Magma's local intersection data.</li>
<li>Torsion, Tamagawa product and analytic Ш are taken from the LMFDB.</li>
</ul>
<h2>Reading the results</h2>
<ul>
<li><span class="badge ok">agrees</span>: the ratio of the two sides is 1 to the working precision.</li>
<li><span class="badge ok">agrees up to a rational</span>: the ratio is a rational number of small height. The
modular-symbol normalization of \(L_p\) is not the Néron one, so this is the expected outcome; in rank 0 the ratio
equals the period ratio, and the exceptional-zero formula
\([s^2]L_p(A,s)=\mathcal{{L}}_p(A)\cdot\prod_\sigma\phi_\sigma(\{{\infty\}}-\{{0\}})\) is checked to be exact.</li>
<li><span class="badge warn">partial agreement</span>: the ratio agrees with a small rational to fewer digits than
the stated precision.</li>
</ul>
<h2>Normalization and periods</h2>
<p>The p-adic L-function is built from Sage's Hecke eigensymbol \(\phi\), which is scaled so that one
coordinate equals 1. In rank 0 that coordinate is \(\phi(\{{\infty\}}-\{{0\}})\), so the computed
\(L_p\) is the true one divided by \(L(A,1)/\Omega_A\), and the observed ratio is
\(\#A(\mathbb{{Q}})_{{\rm tors}}^2/(\prod c_\ell\cdot\#\text{{Ш}})\). In rank 2 the scaling coordinate is
arbitrary. In both cases the ratio of the two sides must be
\[\frac{{\Omega_A}}{{\prod_\sigma \Omega_\sigma}},\]
where \(\Omega_A\) is the Néron real period of the Jacobian (computed in Magma from the big period matrix of
the minimal model with the differentials \(dx/(2y+h),\,x\,dx/(2y+h)\), times the number of components of
\(A(\mathbb{{R}})\)) and \(\Omega_\sigma\) is the period of \(\phi_\sigma\): the real part of
\(2\pi i\int_{{\infty}}^{{\gamma\infty}} f^\sigma(z)\,dz\) divided by \(\phi_\sigma(\{{\infty,\gamma\infty\}})\),
which is the same for every \(\gamma\in\Gamma_0(N)\). The column <em>Néron-normalized</em> on the index checks this:
when it agrees, the p-adic BSD formula holds with \(L_p\) normalized by the Néron period. The scripts are
<code>bsd_survey/periods/</code> in the repository.</p>
<h2>Reproducing a case</h2>
<p>Each result shows a Sage script that reproduces it, with a button to copy it. The script uses
only Sage and the functions of hyperellipticmumford (<code>discontinuous_groups.py</code> and
<code>padic_bsd.py</code>) and <a href="{dp}">darmonpoints</a>; it names the commits to check out. It makes the
same calls in the same order, with the same random seed, as the survey run, so it prints the published numbers.
It needs SageMath (10.6 was used) and, in rank 2, Magma. The full record of every run, including all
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
