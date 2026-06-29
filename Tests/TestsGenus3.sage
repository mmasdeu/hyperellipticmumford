from discontinuous_groups import *

p = 5
prec = 40 # 100 works, too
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

fixed_points_new = [L(o) for o in [p**3, p*(2+t), p*2, p*(3+t), p*3]]
rlist = [125/91, -815/832, -795/461, -655/551, -405/551] # Also works, and the Weierstrass points are rational
X = MumfordCurve(rlist, base=L, val_condition = 2)
X.initialize_groups(prec//2) # Works

####

from discontinuous_groups import *
set_verbose(1)
p = 3
m = 60
prec = 80
L.<a> = Qq(p^2,prec)
x = polygen(L)
f = (x^4-7*x^3+11*x^2-7*x+1)*(x^4+x^3-x^2+x+1)
Cp.<t> = L.extension(x^2-p)
C = HyperellipticCurve(f)
fixed_points = [(a + 2)*t^3, (a + 2)*t, (a + 2)*t , (2*a + 1)*t, (2*a + 1)*t]
X = MumfordCurve_from_polynomial(f, base=Cp, val_condition=1, initialize_W=False)
# X.initialize_W()
X.initialize_groups(m)

# Compute some height pairings
# D1 = P=(0,1)-(1:1:0) 
# D2 = Q=(0,-1)-(1:-1:0)



## TODO: implement X.Div() to initialize a divisor from a point in the original model
# X.Div((0:1:1), (1:1:0)) ?

D1 = X.divisor_from_projective_point((0,1,1)) - X.divisor_from_projective_point((1,1,0))
D2 = X.divisor_from_projective_point((0,-1,1)) - X.divisor_from_projective_point((1,-1,0))

# P = X.iso([Cp(0),Cp(1), Cp(1)])[:2]
# Q = X.iso([Cp(0),Cp(-1), Cp(1)])[:2]
# oo1 = X.iso([Cp(1),Cp(1),Cp(0)])[:2]
# oo2 = X.iso([Cp(1),Cp(-1),Cp(0)])[:2]

# Div = Divisors(Cp.cartesian_product(Cp))

#D1 = Div(P) - Div(oo1)
# D2 = Div(Q) - Div(oo2)

ht = X.local_height(D1, D2, m, local_cyclotomic_hom, apply_iso = False)
