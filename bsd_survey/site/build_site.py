#!/usr/bin/env python3
"""Build the static website (GitHub Pages) from the survey databases.

    python3 build_site.py [--out ../../docs] DB.json [DB.json ...]

Each DB is the output of collect.py for one precision run (e.g. 53 and 200
bits). The site has an index of all test cases and one page per curve with
every computed quantity, plus, for each case and run, a shell script, the case
input and the raw result to reproduce it.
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


def kv_table(items):
    rows = "".join(f"<tr><th>{k}</th><td>{v}</td></tr>" for k, v in items if v is not None)
    return f'<table class="kv">{rows}</table>'


def badge(status, extra=""):
    cls, text = STATUS_TEXT.get(status, ("muted", status or "—"))
    return f'<span class="badge {cls}">{e(text)}{e(extra)}</span>'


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
    "padic_lseries_rational.py": "bsd_survey/padic_lseries_rational.py",
    "run_case.sage": "bsd_survey/run_case.sage",
}


def publish_code(out):
    """Copy the current code files to out/code/<sha256>/<name>.

    Returns the set of published hashes. A result can be reproduced from the
    site alone when all the hashes it records are published.
    """
    import hashlib
    repo = HERE.parent.parent
    published = set()
    for name, rel in CODE_FILES.items():
        data = (repo / rel).read_bytes()
        h = hashlib.sha256(data).hexdigest()
        d = out / "code" / h
        d.mkdir(parents=True, exist_ok=True)
        (d / name).write_bytes(data)
        published.add(h)
    return published


def reproduce_script(rec, run_name, site_url, published):
    case = rec["case"]
    params = rec.get("parameters", {})
    env = rec.get("environment", {})
    bits, seed = params.get("bits"), params.get("seed", 0)
    commit = (env.get("git_commit") or "").replace("-dirty", "")
    dp_commit = env.get("darmonpoints_git_commit") or ""
    hashes = env.get("files_sha256", {})
    from_site = bool(hashes) and all(h in published for h in hashes.values())
    case_json = json.dumps(case, indent=1)
    lines = [
        "#!/usr/bin/env bash",
        f"# Reproduce the p-adic BSD check for {case['id']} ({run_name}).",
        f"# Original run: {rec.get('started', '?')} on Sage {env.get('sage_version', '?')}, "
        f"Magma {env.get('magma_version', '?')}.",
        "# Requires: SageMath (10.6 was used), Magma, git, curl, and a C compiler for darmonpoints.",
        "set -euo pipefail",
        "WORK=${WORK:-$PWD/bsd_reproduce}",
        'mkdir -p "$WORK" && cd "$WORK"',
        "",
        "# 1. darmonpoints",
        f"[ -d darmonpoints ] || git clone {DARMONPOINTS_URL}.git",
    ]
    if dp_commit:
        lines.append(f"git -C darmonpoints checkout {dp_commit}")
    lines += [
        "(cd darmonpoints && sage -pip install --no-build-isolation -e . >/dev/null)",
        "",
    ]
    if from_site:
        lines += ["# 2. The exact code files of the published run (published on the site by hash)",
                  "mkdir -p hyperellipticmumford/bsd_survey"]
        for name, h in hashes.items():
            rel = CODE_FILES[name]
            lines.append(f"curl -fsSL {site_url}/code/{h}/{name} -o hyperellipticmumford/{rel}")
    else:
        lines += ["# 2. hyperellipticmumford",
                  f"[ -d hyperellipticmumford ] || git clone {REPO_URL}.git"]
        if commit:
            lines.append(f"git -C hyperellipticmumford checkout {commit}")
    lines += [
        'export PYTHONPATH="$WORK/hyperellipticmumford:$WORK/darmonpoints"',
        "",
        "# Check that the code is the one that produced the published result",
        "cd hyperellipticmumford",
    ]
    for name, h in hashes.items():
        path = CODE_FILES.get(name, name)
        lines.append(f'echo "{h}  {path}" | sha256sum -c - || echo "WARNING: {path} differs from the published run"')
    lines += [
        "",
        "# 3. The test case",
        "cd bsd_survey",
        f"cat > case_{case['id']}.json <<'EOF'",
        case_json,
        "EOF",
        "",
        "# 4. Run",
        "sage --preparse run_case.sage",
        f"sage -python run_case.sage.py case_{case['id']}.json result_{case['id']}_{bits}bits.json "
        f"--bits {bits} --seed {seed}",
        f"echo \"Result written to $PWD/result_{case['id']}_{bits}bits.json\"",
        "",
    ]
    return "\n".join(lines)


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

    head = ("<tr><th>Curve</th><th class='num'>N</th><th class='num'>p</th><th class='num'>rank</th>"
            "<th class='num'>tors</th><th class='num'>∏c</th><th class='num'>Ш</th>"
            + "".join(f"<th>{e(r)}</th>" for r in runs) + "</tr>")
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
            + "".join(cells) + "</tr>")
    db_links = " · ".join(f'<a href="data/{e(Path(d).name)}">{e(Path(d).name)}</a>' for d in dbs)
    body = f"""
<h1>Exceptional-zero p-adic BSD for genus-two Jacobians</h1>
<p class="lead">Numerical checks of the p-adic Birch–Swinnerton-Dyer formula for Jacobians of
genus-two curves of GL<sub>2</sub>-type at primes of split purely toric reduction, computed with
Schottky uniformization (the L-invariant and the p-adic heights) and overconvergent modular symbols
(the p-adic L-function).</p>
<div class="card formula">{FORMULA}
<p class="muted" style="margin:0">Here \\(r\\) is the Mordell–Weil rank. The p-adic L-function is computed in the
modular-symbol normalization, so the two sides are expected to differ by a rational number (a ratio of periods);
for rank 0 the exceptional-zero formula itself is also checked directly. See <a href="about.html">Method</a>.</p></div>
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
    cmd = (f"curl -sL {{SITE}}/reproduce/{slug}.sh -o reproduce_{slug}.sh && bash reproduce_{slug}.sh")
    out = [f'<div class="card" id="{e(slug)}"><h3>{e(run)} {badge(st)}</h3>']
    if row and verdict(row):
        out.append(f'<p>{e(verdict(row))}'
                   + (f' (closest small rational; {row["closest_rational_excess_digits"]} digits beyond chance)'
                      if row.get("closest_rational_excess_digits") is not None else "")
                   + "</p>")
    if st in ("error", "skipped", "timeout", "inconclusive"):
        out.append(f'<p class="muted">{e(rec.get("reason") or rec.get("error") or "")}</p>')
    out.append('<div class="buttons">'
               f'<a class="btn primary" href="../reproduce/{e(slug)}.sh" download>Download reproduce script</a>'
               f'<button class="btn" onclick="copyText(\'cmd-{e(slug)}\')">Copy command</button>'
               f'<a class="btn" href="../reproduce/{e(cid)}.case.json" download>Case input (JSON)</a>'
               f'<a class="btn" href="../results/{e(run.replace(" ", ""))}/{e(cid)}.json" download>Full result (JSON)</a>'
               '</div>')
    out.append(f'<pre id="cmd-{e(slug)}" class="cmd">{e(cmd)}</pre>')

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
            ("period ratio", e(str(cmp.get("period_ratio")))),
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
            [(e(k), f"{v:.1f} s") for k, v in tm.items()] + [("total", f"{sum(tm.values()):.1f} s")]) + "</details>")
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
<h2>Reproducing a case</h2>
<p>Each result has a <em>Download reproduce script</em> button. The script installs
<a href="{dp}">darmonpoints</a> at the commit used, downloads the exact code files of the published run (this site
keeps them under <code>code/&lt;sha256&gt;/</code>), checks their SHA-256, writes the case input, and runs
<code>run_case.sage</code> with the same precision and random seed. It needs SageMath (10.6 was used), Magma, git
and curl. The full record of every run, including all intermediate p-adic quantities, is linked next to it.</p>
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dbs", nargs="+", help="collect.py outputs, one per precision run")
    ap.add_argument("--out", default=str(HERE.parent.parent / "docs"))
    ap.add_argument("--site-url", default="https://mmasdeu.github.io/hyperellipticmumford",
                    help="public URL of the site, used in the copy-paste commands")
    args = ap.parse_args()
    out = Path(args.out)
    for sub in ("curves", "reproduce", "results", "data"):
        if (out / sub).exists():
            shutil.rmtree(out / sub)
        (out / sub).mkdir(parents=True)
    # code/ is kept across builds so that older runs stay reproducible.
    published = publish_code(out)
    published |= {d.name for d in (out / "code").iterdir() if d.is_dir()}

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
            (out / "reproduce" / f"{cid}.case.json").write_text(json.dumps(rec["case"], indent=1))
            slug = f"{cid}_{run.replace(' ', '')}"
            (out / "reproduce" / f"{slug}.sh").write_text(
                reproduce_script(rec, run, args.site_url, published))
        shutil.copy(db_path, out / "data" / Path(db_path).name)

    by_curve = defaultdict(dict)
    for cid, c in cases.items():
        by_curve[curve_key(c["case"])][cid] = c

    (out / "style.css").write_text(CSS)
    (out / "site.js").write_text(JS)
    (out / ".nojekyll").write_text("")
    (out / "index.html").write_text(index_page(cases, runs, args.dbs))
    (out / "about.html").write_text(page("Method — p-adic BSD", ABOUT.format(
        repo=REPO_URL, dp=DARMONPOINTS_URL, formula=FORMULA), ""))
    for key, cs in by_curve.items():
        html_text = curve_page(key, cs, runs).replace("{SITE}", args.site_url)
        (out / "curves" / f"{key}.html").write_text(html_text)
    print(f"{len(cases)} cases, {len(by_curve)} curve pages, runs: {runs} -> {out}")


if __name__ == "__main__":
    main()
