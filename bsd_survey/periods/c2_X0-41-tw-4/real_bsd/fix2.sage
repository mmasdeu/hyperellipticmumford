import sys
sys.path.insert(0, '/home/masdeu/bsd_g3')
from discontinuous_groups import _intersection_at_2
RF = RealField(120)
R.<x> = QQ[]
K.<i> = QuadraticField(-1)
S.<t> = K[]
f0 = S([-2,-5,-4,2,5,2,-2,-1]); h0 = S([0,-1,0,0,-1])
f0t = S((t**8 * f0((t+1)/t)).numerator()) if False else S(sum(c * t**(8-k) * (t+1)**k for k, c in enumerate(f0.list())))
h0t = S(sum(c * t**(4-k) * (t+1)**k for k, c in enumerate(h0.list())))
G = R([8,20,15,-8,-20,-10,8,4,-1])
Gt = R(sum(c * x**(8-k) * (x+1)**k for k, c in enumerate(G.list())))
assert S(Gt) == -(h0t**2 + 4*f0t), "transformed two_model inconsistent"
two = (K, f0t, h0t, i)
pairs = {}; ints = {}
_recs = []
for _l in open(sys.argv[1]).read().replace('\\\n','').splitlines():
    if _l.startswith(('PAIR;','INT;')) or not _recs:
        _recs.append(_l)
    elif _recs[-1].startswith('PAIR;') and _recs[-1].count(';') < 12:
        _recs[-1] += _l
for line in _recs:
    line = line.strip()
    if line.startswith('PAIR;'):
        _, tag, z, si, fac, la, mu, a1, b1, d1, a2, b2, d2 = line.split(';')
        pairs[tag] = dict(z=RF(z), si=RF(si), fac=QQ(fac), la=QQ(la), mu=QQ(mu),
                          P=(R(sage_eval(a1)), R(sage_eval(b1)), ZZ(d1)), Q=(R(sage_eval(a2)), R(sage_eval(b2)), ZZ(d2)))
    elif line.startswith('INT;'):
        _, tag, N, t2, t3 = line.split(';')
        ints.setdefault(tag, []).append((ZZ(N), QQ(sage_eval(t2)), QQ(sage_eval(t3))))
res = {}
for tag, d in pairs.items():
    assert d['mu'] != 0, (tag, d['mu'])
    (uP, vP, dP), (uQ, vQ, dQ) = d['P'], d['Q']
    assert uP.degree() == dP and uQ.degree() == dQ and uP.is_monic() and uQ.is_monic()
    s0 = sum(RF(N).log() * a * b for N, a, b in ints.get(tag, []))
    s0_2 = sum(RF(N).log() * a * b for N, a, b in ints.get(tag, []) if N == 2)
    la, mu = d['la'], d['mu']
    i2 = (_intersection_at_2((uP, vP), (uQ, vQ), two) - QQ(dQ) / 2 * uP(mu).valuation(2)
          - QQ(dP) / 2 * uQ(la).valuation(2) + QQ(dP * dQ) / 2 * (la - mu).valuation(2))
    corr = (s0 - s0_2 + i2 * RF(2).log() + d['si']) / d['fac']
    res[tag] = corr
    print(tag, "magma_naive=%.10f" % d['z'], "naive2=", [ (a*b) for N,a,b in ints.get(tag,[]) if N==2], "i2=", i2, "corrected=%.12f" % corr)
H = matrix(RF, 3, 3)
for (a, b) in [(1,2),(1,3),(2,3)]:
    v1, v3 = res[f"{a}{b}_l1"], res[f"{a}{b}_l3"]
    print(f"<P{a},P{b}> lambda=1: {v1:.12f}  lambda=3: {v3:.12f}  diff {abs(v1-v3):.2e}")
    H[a-1,b-1] = H[b-1,a-1] = v1
for i_ in [1,2,3]:
    if f"d{i_}_l1" not in res:
        continue
    v1, v3 = -res[f"d{i_}_l1"], -res[f"d{i_}_l3"]
    print(f"<P{i_},P{i_}> lambda=1: {v1:.12f}  lambda=3: {v3:.12f}  diff {abs(v1-v3):.2e}")
    H[i_-1,i_-1] = v1
print(H)
Reg = H.det()
print("Reg_inf =", Reg)
Lprod = RF('8.09650410655139396251105720343'); Om = RF('3.084021808815451300925539891203942493320')
X = Lprod * 4 / (Om * 10 * Reg)
print("c_2 * Sha / index^2 =", X)
