r"""
Preprocess a list of genus-two curves of GL_2-type for the survey.

    sage import_g2db.sage <curves.txt> <out_dir> [--jobs 16] [--timeout 900] [--magma magma]

Each line of <curves.txt> is

    disc:cond:hash:[f,h]:rank:[Euler factors at the primes dividing disc, in increasing order]:ST group

(rank is the analytic rank). For every curve this writes <out_dir>/<k>.json with:

- the model y^2 = F used by run_case.sage (padic_bsd.hyperelliptic_model);
- #J(Q)_tors (Magma TorsionSubgroup, on y^2 = F);
- for each bad prime l, the geometric component group of Magma's regular model and the
  Tamagawa number when it follows from it: c_l = #Phi for split toric reduction (Euler
  factor (1 - T)^2), #Phi[2] for non-split toric reduction ((1 + T)^2), and 1 for
  additive reduction with trivial Phi; otherwise c_l is left unknown (None);
- for positive rank, generators of J(Q)/tors (Magma MordellWeilGroupGenus2 on y^2 = F),
  each replaced by its first multiple whose Mumford polynomial u has degree d (no points
  at infinity), and the index of the subgroup they generate.

Curves are processed in parallel, each in its own Magma process with a time limit.
Existing output files are kept, so the script can be resumed.
"""
import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, os.path.dirname(HERE))
from padic_bsd import hyperelliptic_model  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("curves")
ap.add_argument("out")
ap.add_argument("--jobs", type=int, default=16)
ap.add_argument("--timeout", type=int, default=900)
ap.add_argument("--magma", default="magma")
args = ap.parse_args(sys.argv[1:])
os.makedirs(args.out, exist_ok=True)


def factor_int(n):
    return [(int(q), int(e)) for q, e in ZZ(n).factor()]


MAGMA = r"""
SetColumns(0);
_<x> := PolynomialRing(Rationals());
C := HyperellipticCurve(%(f)s, %(h)s);
J := Jacobian(C);
JF := Jacobian(HyperellipticCurve(%(F)s));   // y^2 = F, integral, as TorsionSubgroup needs
try
  printf "TORS;%%o\n", #TorsionSubgroup(JF);
catch e
  printf "TORSFAIL;%%o\n", e`Object;
end try;
for l in %(bad)s do
  try
    M := RegularModel(C, l);
    printf "PHI;%%o;%%o\n", l, Invariants(ComponentGroup(M));
  catch e
    printf "PHIFAIL;%%o\n", l;
  end try;
end for;
if %(rank)o gt 0 then
  try
    A, psi, proved := MordellWeilGroupGenus2(JF);
    tors := [i : i in [1..Ngens(A)] | Order(A.i) gt 0];
    free := [psi(A.i) : i in [1..Ngens(A)] | Order(A.i) eq 0];
    gens := []; idx := 1;
    for P0 in free do
      P := P0; n := 1;
      // no points at infinity and no Weierstrass points in the support (the diagonal
    // heights pair (u, v) with (u, -v), whose supports must be disjoint)
    while Degree(P[1]) ne P[3] or GCD(P[1], %(F)s) ne 1 do P +:= P0; n +:= 1; end while;
      Append(~gens, P); idx *:= n;
    end for;
    printf "MW;%%o;%%o;%%o\n", proved, idx, #free;
    for P in gens do printf "GEN;%%o;%%o;%%o\n", Coefficients(P[1]), Coefficients(P[2]), P[3]; end for;
  catch e
    printf "MWFAIL;%%o\n", e`Object;
  end try;
end if;
quit;
"""


def process(item):
    k, line = item
    path = os.path.join(args.out, f"{k}.json")
    if os.path.exists(path):
        return k, "kept"
    disc, cond, h, eqn, rank, lf, st = line.strip().split(":")
    f_l, h_l = json.loads(eqn)
    cond = ZZ(cond)
    N = ZZ(cond.isqrt())
    bad = [q for q, _ in factor_int(N)]
    lfs = json.loads(lf)
    # one Euler factor per prime dividing the discriminant of the model, in increasing order
    dprimes = [q for q, _ in factor_int(abs(ZZ(disc)))]
    assert len(dprimes) == len(lfs), "Euler factors do not match the primes of the discriminant"
    lmap = dict(zip(dprimes, lfs))
    F, model = hyperelliptic_model(f_l, h_l)
    R = QQ["x"]
    rec = {"k": int(k), "disc": str(disc), "cond": int(cond), "N": int(N), "hash": h, "eqn": [f_l, h_l],
           "rank": int(rank), "st_group": st, "bad_primes": [int(q) for q in bad],
           "bad_lfactors": lfs, "model": model}
    script = MAGMA % dict(f=str(R(f_l)), h=str(R(h_l)), bad=str([int(q) for q in bad]), rank=int(rank),
                          F=str(F))
    with tempfile.NamedTemporaryFile("w", suffix=".m", delete=False) as fh:
        fh.write(script)
        name = fh.name
    t0 = time.time()
    try:
        out = subprocess.run([args.magma, "-b", name], capture_output=True, text=True,
                             timeout=args.timeout, stdin=subprocess.DEVNULL).stdout
        rec["magma_status"] = "ok"
    except subprocess.TimeoutExpired as err:
        out = err.stdout.decode() if isinstance(err.stdout, bytes) else (err.stdout or "")
        rec["magma_status"] = f"timeout after {args.timeout} s"
    os.unlink(name)
    rec["magma_seconds"] = float("%.1f" % (time.time() - t0))
    phi, gens = {}, []
    for ln in out.splitlines():
        parts = ln.split(";")
        if parts[0] == "TORS":
            rec["torsion_order"] = int(parts[1])
        elif parts[0] == "PHI":
            phi[int(parts[1])] = sage_eval(parts[2])
        elif parts[0] == "MW":
            rec["mw_proved"] = parts[1] == "true"
            rec["generators_index"] = int(parts[2])
            rec["mw_rank"] = int(parts[3])
        elif parts[0] == "GEN":
            u, v = sage_eval(parts[1]), sage_eval(parts[2])
            gens.append([[str(QQ(c)) for c in u], [str(QQ(c)) for c in v]])
        elif parts[0] in ("TORSFAIL", "MWFAIL"):
            rec[parts[0].lower()] = parts[1]
    tam = {}
    for q in bad:
        l = lmap[q]
        inv = phi.get(int(q))
        if inv is None:
            c = None
        elif l == [1, -2, 1]:
            c = prod(inv) if inv else 1
        elif l == [1, 2, 1]:
            c = 2 ** len([a for a in inv if a % 2 == 0])
        else:
            c = 1 if not inv else None
        tam[int(q)] = {"phi_geometric": [int(a) for a in inv] if inv is not None else None,
                       "lfactor": l, "c": None if c is None else int(c)}
    rec["tamagawa"] = tam
    if gens:
        rec["generators"] = gens
    json.dump(rec, open(path, "w"), indent=1)
    return k, rec["magma_status"]


lines = [l for l in open(args.curves) if l.strip()]
items = [(int(i) + 1, l) for i, l in enumerate(lines)]
done = 0
with Pool(args.jobs) as pool:
    for k, st in pool.imap_unordered(process, items):
        done += 1
        if done % 25 == 0 or st != "ok":
            print(f"{done}/{len(items)}: curve {k}: {st}", flush=True)
print("finished", flush=True)
