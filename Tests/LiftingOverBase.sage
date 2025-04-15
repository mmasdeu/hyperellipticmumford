from discontinuous_groups import *
x = QQ['x'].gen()

p = 3
m = 15
prec = 50
x = QQ['x'].gen()
K =  Qp(p,prec)
f = x*(x-1)*(x-2)*(x-p)*(x-(p+1))*(x-(p+2))


## Try to find a counterexample over L
L.<a> = Qq(p**2, prec)
X, iso = MumfordCurve_from_polynomial(f, base=K, Cp = L, ncpus=4)
X.initialize_groups(m)


nfails = 0
for _ in range(1000):
     z0 = L.random_element()
     z0 = z0 - z0.trace() / 2
     z0 = z0.unit_part()
     z = z0

     # except (ArithmeticError, ValueError): continue
     try:
        x = X.F_fc(z, m, 0, 1)
     except PrecisionError:
        print(nfails)
        nfails += 1
        continue
     #print(x)
     try:
          if (x.trace() / 2 - x).valuation() > 1:
               print(f'{z = }')
               print(f'{x = }')
               break
     except (ArithmeticError, ValueError): continue
