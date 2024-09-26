from discontinuous_groups import *

p = 5
prec = 20
x = QQ['x'].gen()
K = Qp(p, prec)
L.<t> = K.extension(x^2-p)
fixed_points = [L(o) for o in [p**3, p*(2 + t)+p^5, p*(2+3*p)+p^6, p*(3 + t)+2*p^5, p*3+p**7+p**8]]
gens_Gamma = fixed_points_to_gens(fixed_points)
sg = gens_Gamma[-1]
gens_W = [si * sg for si in gens_Gamma if si != sg]
G = SchottkyGroup(L, gens_W, keep_generators=False)
DD = Divisors(K)
D0 = DD([(1,0), (-1, 1)])
D = D0 + sg * D0
T = G.theta(prec, D)
rlist = [T(o) for o in fixed_points]

fixed_points = [L(o) for o in [p**3, p*(2+t), p*2, p*(3+t), p*3]]
X = MumfordCurve(rlist, base=L, initial_fixed_points=fixed_points)
X.initialize_groups(5)

# ifp = find_initial_points_highgenus(rlist)


from discontinuous_groups import *

p = 3
m = 15
prec = 60
L.<a> = Qq(p^2,prec)
x = polygen(L)
f = (x^4-7*x^3+11*x^2-7*x+1)*(x^4+x^3-x^2+x+1)
Cp.<t> = L.extension(x^2-p)

X, iso = MumfordCurve_from_polynomial(f, base=Cp)

X.initialize_groups(m)

