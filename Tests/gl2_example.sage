# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *

p = 3
prec = 100
x = polygen(QQ)
f = -3*x^6 + 26*x^4 + 10*x^3 - 55*x^2 - 18*x + 33
g = f.change_ring(Qp(p,50)).factor()[3][0]

F0 = Qp(3, prec)
M.<w> = F0.extension(g) # deg 2
F.<a> = Qq(9, prec)
L.<u> = F.extension(g)

phi = M.hom([u], codomain=L)
try:
    L.register_coercion(phi)
except AssertionError: pass

X = MumfordCurve_from_polynomial(f.change_ring(M), base=M, Cp = M, ncpus=4)

m = 20
X.initialize_groups(m)
X.change_ring(phi, Cp = L)

C = HyperellipticCurve(f)
J = Jacobian(C)

print("Automated regulator computation")
reg1 = regulator_cyclotomic(J, X, L, m)[0]
# 3^2 + 2*3^3 + 2*3^4 + 2*3^5 + 3^6 + 3^7 + 2*3^8 + 2*3^9 + 2*3^12 + O(3^13)


# Compare against regulator of finite index subgroups
# <P1,P2>_Q has index 36 in J(Q)_Q
P1 = [x^2 - x - 2, -4*x - 1]
P2 = [x^2 + 4*x + 88/21, -9/7*x - 55/7]

Jpt1 = J(P1)
Jpt2 = J(P2)
# ht11 = global_height(X, L, Jpt1, Jpt1, m, local_cyclotomic_hom)
# ht12 = global_height(X, L, Jpt1, Jpt2, m, local_cyclotomic_hom)
# ht22 = global_height(X, L, Jpt2, Jpt2, m, local_cyclotomic_hom)
# reg1 = ht11*ht22-ht12^2

reg11 = regulator_cyclotomic(J, X, L, m, gens=[Jpt1, Jpt2])[0]
print("Compare regulator")
reg1-reg11
reg1/reg-36

Jpt3 = J(P1)
Jpt4 = -2*J(P2)
ht11 = global_height(X, L, Jpt3, Jpt3, m, local_cyclotomic_hom)
ht12 = global_height(X, L, Jpt3, Jpt4, m, local_cyclotomic_hom)
ht22 = global_height(X, L, Jpt4, Jpt4, m, local_cyclotomic_hom)
reg2 = ht11*ht22-ht12^2
print("Compare regulator")
reg2/reg1-4


Jpt5 = 5*J(P1)
Jpt6 = 2*J(P2)
ht11 = global_height(X, L, Jpt5, Jpt5, m, local_cyclotomic_hom)
ht12 = global_height(X, L, Jpt5, Jpt6, m, local_cyclotomic_hom)
ht22 = global_height(X, L, Jpt6, Jpt6, m, local_cyclotomic_hom)
reg3 = ht11*ht22-ht12^2
print("Compare regulator")
reg3/reg1-100

#####
#h1 = X.height((D1 - can_div1), (D1minus - can_div2), m, local_cyclotomic_hom)
#print(h1)
#h2 = X.height((D1 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom)
#print(h2)
#h3 = X.height((D2 - can_div1), (D2minus - can_div2), m, local_cyclotomic_hom)
#print(h3)


# DEBUG
def lift_x_to_Omega(self, x, m, a=0, b=1, **kwargs):
    """
    Lift the x-coordinate to the Omega domain using Hensel lifting.

    Parameters:
    x : The x-coordinate to be lifted.
    m : The target precision.
    a,b : The base points for Theta (default is 0, 1).

    Returns:
    The lifted x-coordinate in the Omega domain.
    """
    record_val = x.valuation()
    record_z = []
    xinfo = kwargs.get('xinfo', str(hash(str(x)))[:10])
    try:
        return self.lift_weierstrass(x, m)
    except ValueError: pass
    # We use Hensel lifting
    ndigits = kwargs.pop('ndigits', 1)
    # Ensure that a and b are 0 and 1 respectively, as the function is designed to work with these specific values.
    if (a,b) != (0,1):
        raise NotImplementedError
    try:
        Th = self.theta01
    except AttributeError:
        self.initialize_theta01(m)
        Th = self.theta01
    val_range, Hx = self._possible_slopes(x, a=a, b=b, **kwargs)
    valuation_range = tuple(kwargs.pop('valuation_range', val_range))
    initial_lift = kwargs.pop('initial_lift', None)
    if initial_lift is None:
        new_initial_lifts = self._initial_lift_Omega(x,a,b, ndigits=ndigits, valuation_range=valuation_range, Hx=Hx, **kwargs)
    else:
        v0 = kwargs.pop('v0', initial_lift.valuation())
        new_initial_lifts = [(v0, initial_lift)]

    I = self.initial_lift_generator(x, a, b, valuation_range=valuation_range, Hx=Hx)
    new_initial_lifts = next(I)
    while len(new_initial_lifts) > 0:
        verbose(f'Lifting with {ndigits = } {record_val = }', level=2)
        initial_lifts = new_initial_lifts
        new_initial_lifts = []
        for v0, initial_lift in tqdm(initial_lifts, desc=f'Lifting ({record_val = }, xinfo = {xinfo})'):
            verbose(f'{initial_lift = }')
            try_lift(Th, x, initial_lift, v0, ndigits)
        ndigits += 1
        # record_val = max([v for v, _, _, _ in record_z], default=-Infinity)       
        # if record_val != -Infinity:
        #     new_initial_lifts = sum((subdivide(self.Cp, *rec[1:]) for rec in record_z if rec[0] == record_val),[]) #new_initial_lifts
        new_initial_lifts = next(I)
    return None

## To find a solution z to f(z) = x, given initial lift z0.
# z2 = z1 - (f(z1) - x) / f'(z1) # Hensel, doubles precision at each step
# z2 = z1 - (f(z1) - x) / f'(z0) # worse, increases precision by 1 at each step
def try_lift(Th, x, initial_lift, v0, ndigits, r=0):
    try:
        should_subdivide = False
        z = initial_lift
        pi = z.parent().uniformizer()
        # Initialize oldval to -Infinity to keep track of the previous valuation in the Hensel lifting process
        newval = -Infinity
        oldval = -Infinity
        while True:
            z = z.lift_to_precision()
            A = Th.evaluate(z)
            num = pi**r * (A - x)
            if A == 1 or A == 0:
                raise ValueError(f'We are not lifting 0 or 1!')
            if num.valuation() < x.valuation():
                raise ValueError('Not good')
            den = pi**r * (Th.evaluate(z) * Th.eval_dlog(z))
            verbose(f'{num = }', level=2)
            verbose(f'{den = }', level=2)
            if num == 0 and z.add_bigoh(m) != 1:
                # verbose(f'Succeeded in lifting!, {x = }, {z = }')
                return z
            # if not num.valuation() > 2*den.valuation():
            #     raise ValueError(f'Does not satisfy condition for Hensel lifting')
            if den.valuation() < -2*m:
                raise ValueError(f'Derivative approaching infinity')
            zold = z
            print(f'{z = }')
            z -= num/den
            oldval = newval
            newval = (z / zold - 1).valuation()
            if newval <= oldval:
                raise ValueError('Will not converge (valuation not increasing fast enough)')
            print(f'{newval = }')
            oldval = newval
    except (ValueError, PrecisionError, AssertionError) as e:
            verbose(str(e))
            raise e


x = 2*u^3 + u^5 + 2*u^8 + u^9 + 2*u^11 + u^12 + 2*u^16 + 2*u^19 + 2*u^20 + 2*u^21 + u^22 + 2*u^24 + u^25 + 2*u^26 + u^27 + u^29 + 2*u^32 + 2*u^34 + u^35 + u^36 + 2*u^38 + 2*u^39 + u^40 + u^41 + 2*u^45 + 2*u^46 + 2*u^47 + u^48 + u^50 + 2*u^53 + u^55 + 2*u^56 + 2*u^57 + u^59 + u^60 + u^61 + 2*u^62 + u^63 + 2*u^65 + u^66 + u^67 + u^68 + 2*u^70 + 2*u^71 + u^74 + u^75 + 2*u^78 + 2*u^79 + u^80 + 2*u^81 + u^82 + u^83 + 2*u^84 + u^86 + 2*u^87 + 2*u^88 + u^91 + 2*u^92 + u^93 + 2*u^95 + u^97 + u^98 + O(u^99)
X.lift_x_to_Omega(x,m,0,1)


X.lift_x_to_Omega(x, m=20, a=0, b=1,initial_lift=2+2*u^3+2*u^5, v0=5)
# result = 2 + 2*u^3 + 2*u^5 + u^7 + 2*a*u^9 + 2*u^10 + 2*a*u^11 + (2*a + 2)*u^12 + u^13 + a*u^14 + 2*u^16 
X.lift_x_to_Omega(x, m=20, a=0, b=1)

z0 = L.random_element().unit_part()
z1 = 2 + 5*u^10
val = 1
epsilon = 0
n = 0
while True:
    n += 1
    if n % 100 == 0:
        print(n, val, epsilon)
        print('z1 =', z1)
    z0 = L.random_element()
    if z0.valuation() < 0:
        z0 = ~z0
    z = z1 + L.uniformizer()**val * z0
    if z.valuation() != 0:
        continue
    x0 = X.F_fc(z, m, 0, 1)
    if (x0 - x).valuation() > x.valuation() + epsilon:
        z1 = z
        # val += 1
        epsilon += 1
        try:
            try_lift(X.theta01, x, z1, 0, 1)
            break
        except (AssertionError, ValueError) as e:
            pass

for r in range(-3,4):
    F = lambda z: u**r * (X.theta01.evaluate(z) - x)
    Fp = lambda z: u**r * (X.theta01.evaluate(z) * X.theta01.eval_dlog(z))

    # z = u^3 + 2*u^5 + 2*u^6 # + u^8 + (a + 1)*u^9 + 2*u^10
    z = 2+2*u^3
    h = -F(z)/Fp(z)
    print(f'{r = }')
    print(h.valuation())
    print(((F(z+h)-F(z)-Fp(z)*h)).valuation() >= 2*h.valuation())
    print((F(z+h) - F(z)).valuation() >= h.valuation())

while True:
    z0 = L.random_element().unit_part()
    z = z0
    # z = 3*u^4 + z0 * u^6
    x0 = X.F_fc(z, m, 0, 1)
    if (x0 - x).valuation() > x.valuation():
        try:
            try_lift(X.theta01, x, z, 0, 1)
            break
        except ValueError as e:
            pass




while True:
    z0 = L.random_element().unit_part()
    z = u^3 + 2 *u^5 + 2 * u^6 +  u^8 + 2*a * u^9
    # z = 3*u^4 + z0 * u^6
    x0 = X.F_fc(z, m, 0, 1)
    if (x0 - x).valuation() > 17:
        print(z)
        print(x0-x)
        break

X.lift_x_to_Omega(x, m=20, a=0, b=1, initial_lift=u^3 + 2*u^5 + 2*u^6 + u^8, v0=8)
X.lift_x_to_Omega(x, m=20, a=0, b=1, initial_lift=u^3 + 2*u^5, v0=5)