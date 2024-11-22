load('init_debug_lifting.sage')

def lift_x_to_Omega(self, x, m, a=0, b=1, **kwargs):
    ans = self.lift_weierstrass(x)
    if ans is not None:
        return ans
    # We use Hensel lifting
    x = x.lift_to_precision()
    ndigits = kwargs.pop('ndigits', 1)
    assert a == 0 and b == 1
    Th = self.theta01
    valuation_range = kwargs.pop('valuation_range', None)
    if valuation_range is None:
        valuation_range = self._possible_slopes(x, a=a, b=b, **kwargs)
    else:
        valuation_range = valuation_range
    initial_lift = kwargs.pop('initial_lift', None)
    if initial_lift is None:
        new_initial_lifts = self._initial_lift_Omega(x,a,b, ndigits=ndigits, valuation_range=valuation_range, **kwargs)
    else:
        new_initial_lifts = [(initial_lift.valuation(), initial_lift)]
    while len(new_initial_lifts) > 0:
        verbose(f'Lifting with {ndigits = }', level=2)
        initial_lifts = new_initial_lifts
        new_initial_lifts = []
        for v0, initial_lift in tqdm(initial_lifts, desc='Lifting'):
            try:
                z = initial_lift
                iterates = []
                oldval = -Infinity
                while True:
                    verbose(f'{z = }', level=1)
                    z = z.lift_to_precision()
                    # Add check: if it does not pass Hensel's lemma condition, get rid of this initial lift
                    # B, A = self.W.theta_derivative_naive(m, a, b, z, s=self.sg(), max_length=3, return_value=True)
                    B, A = Th.eval_derivative(z, return_value=True)
                    if not A.valuation() > 2*B.valuation():
                        raise ValueError(f'Does not satisfy condition for Hensel lifting')
                    # B, A = self.W.theta_derivative_naive(m, a, b, z, s=self.sg(), return_value=True)
                    # B, A = Th.eval_derivative(z, return_value=True)
                    if A == 1 or A == 0:
                        raise ValueError(f'We are not lifting 0 or 1! ({v0 = })')
                    if B.valuation() < -2*m:
                        new_initial_lifts.extend(subdivide(self.Cp, initial_lift, v0, ndigits))
                        raise ValueError(f'Derivative approaching infinity ({v0 = })')
                    num = A.lift_to_precision() - x
                    den = B.lift_to_precision()
                    verbose(f'{num = }', level=2)
                    verbose(f'{den = }', level=2)
                    cc = num.valuation() - m - den.valuation()
                    verbose(f'{cc = }', level=2)
                    if num/den == 0 and z.add_bigoh(m) != 1:
                        return self.W.to_fundamental_domain(z)[0]
                    zold = z
                    z -= num/den
                    if z in iterates:
                        # new_initial_lifts.extend(subdivide(self.Cp, initial_lift, v0, ndigits))
                        raise ValueError(f'Will not converge (repeated iterates) ({v0 = })')
                    newval = (z / zold - 1).valuation()
                    if len(iterates) > 1 and newval <= oldval:
                        print((iterates[0]-initial_lift).valuation(), v0, ndigits)
                        if (iterates[0] - initial_lift).valuation() >= v0 + ndigits: # DEBUG - is this correct?
                            print('Subdividing', initial_lift)
                            new_initial_lifts.extend(subdivide(self.Cp, initial_lift, v0, ndigits))
                        raise ValueError('Will not converge (valuation not increasing fast enough)')
                    oldval = newval
                    iterates.append(z)
            except (ValueError, PrecisionError) as e:
                verbose(str(e))
                pass
        ndigits += 1
    raise RuntimeError('Could not lift')



# Works as of Nov 22
vec = [1, 11, 4, 3, 7, 4]
z = X.W.to_fundamental_domain(sum(ai * t**i for i, ai in enumerate(vec)))[0]
x = X.F_fc(z,m,0,1)
z1 = lift_x_to_Omega(X,x,m)

# DEBUG 15-11 - works as of Nov 22
vec = [2, 0, 6, 0, 2, 10]
z = X.W.to_fundamental_domain(sum(ai * t**(2*i) for i, ai in enumerate(vec)))[0]
x = X.F_fc(z, m, 0, 1)
z1 = lift_x_to_Omega(X,x,m)
assert z1 is not None
print(z1)


# DEBUG Enis
# vec = [1, 3, 6, 3, 8, 11]
# vec = [1, 11, 9, 8, 11, 4]
# vec = [2, 0, 6, 0, 2, 10]
vec = [0, 6, 10, 6, 1, 8]

z = X.W.to_fundamental_domain(sum(ai * t**(2*i) for i, ai in enumerate(vec)))[0]
x = X.F_fc(z, m, 0, 1)
lift_x_to_Omega(X,x,m)

# [2, 0, 6, 0, 2, 10] # A failure!
# [2, 9, 3, 2, 10, 5] # another
# [0, 5, 2, 5, 10, 9] # another one!
# [0, 6, 10, 6, 1, 8] # this one looks like the mysterious bug

fails = []
good_looking_z = []
for i in range(10000):
    vec = [randint(0,10) for _ in range(6)]
    print(vec)
    print(f'{len(fails) = }')
    z = X.W.to_fundamental_domain(sum(ai * t**(2*i) for i, ai in enumerate(vec)))[0]
    x = X.F_fc(z, m, 0, 1)
    val = (x - badx).valuation()
    if val > 2:
        good_looking_z.append(vec, val)
    if len(good_looking_z) > 0:
        print(good_looking_z)
    try:
        z1 = X.W.to_fundamental_domain(lift_x_to_Omega(X,x,m))[0]
        z2 = X.W.to_fundamental_domain(act(X.sg(), z1))[0]
        if max([(z1 - z).valuation(), (z2 - z).valuation()]) < 9:
            print(z - z1)
            print(z - z2)
            fails.append(vec)
    except KeyboardInterrupt:
        fails.append(vec)
        sleep(1)
        continue



# DEBUG
t = Cp.gen()
badx = 2*t^2 + 8*t^4 + t^6 + 2*t^8 + 3*t^10 + 5*t^12 + 8*t^14 + 10*t^16 + 4*t^18 + t^20 + t^22 + 10*t^24 + O(t^26)
lift_x_to_Omega(X, badx,m)
