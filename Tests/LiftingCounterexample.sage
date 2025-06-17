from discontinuous_groups import *
x = QQ['x'].gen()

KadzielaExampleData = {\
                    1 : {'f' :  x^5 - 326*x^4 + 1052*5^2*x^3 - 5914*5^2*x^2 + 39*5^5*x,\
                         'g1' : Matrix([[-375001*5,938432*5],[2,78116]]),\
                         'g2' : Matrix([[928593*5^3,95939*5^3],[2,839746]])},
                    2 : {'f' :  x^5 - 1126*x^4 + 14519*5^2*x^3 - 1395074*5^2*x^2 + 55224*5^4*x,\
                         'g1' : Matrix([[-481331*5,-322158*5],[2,-453534]]),\
                         'g2' : Matrix([[-480457*5^2,960914*5^2],[2,-292679]])},
                    3 : {'f' :  x^5 - 34876*x^4 + 69609*5^3*x^3 - 567866*5^4*x^2 + 4432*5^7*x,\
                         'g1' : Matrix([[548603*5^2,338894*5^2],[2,43196]]),\
                         'g2' : Matrix([[232706*5^3,-465412*5^3],[2,-208629]])},
                    4 : {'f' :  x^5 - 11250626*x^4 - 163599*5^4*x^3 + 9966639*5^6*x^2 + 8342073*5^16*x,\
                         'g1' : Matrix([[968583*5^3,-652916*5^3],[2,-20879]]),\
                         'g2' : Matrix([[-84456*5^10,168912*5^10],[2,-4]])},
                    5 : {'f' :  x^5 + 1624999*x^4 + 4424271*5^6*x^3 + 18836006*5^10*x^2 - 13455749*5^22*x,\
                         'g1' : Matrix([[-543576*5^5,-378473*5^5],[2,543746]]),\
                         'g2' : Matrix([[-599148*5^12,-754829*5^12],[2,-4]])},
                    6 : {'f' :  x^5 - 209060401*x^4 + 18131925775313*5^4*x^3 - 7291674407447953921259*5^2*x^2 + 291666958165992716034*5^4*x,\
                         'g1' : Matrix([[704404*5,-754828*5],[2,-384234]]),\
                         'g2' : Matrix([[423453*5^2,-846906*5^2],[2,820696]])}}



p = 5
m = 20
prec = 50
x = QQ['x'].gen()
K =  Qp(p,prec)
f = KadzielaExampleData[3]['f']

L.<a> = Qq(p**2, prec)
X = MumfordCurve_from_polynomial(f, base=K, Cp = L, ncpus=4)
X.initialize_groups(m)

## Here is a counterexample
x = L(3 + 3*5 + 4*5^3 + 4*5^4 + 4*5^5 + 3*5^6 + 2*5^7 + 3*5^8 + 5^10 + 5^11 + 4*5^12)
y = X.polynomial()(x).sqrt()
yc = y.polynomial().map_coefficients(lambda x : x.trace() - x)(u)
z1 = X.lift_to_Omega((x,y), m)
sgz1 = X.W.to_fundamental_domain(act(X.sg(), z1))[0]
z2 = X.W.to_fundamental_domain(z1.trace() - z1)[0]
sgz2 = X.W.to_fundamental_domain(act(X.sg(), z2))[0]

assert X.H_fc(z, m) / X.scaling_factor(m).sqrt() == y

# z = X.lift_x_to_Omega((x,y), m) # Not in Qp!


## Try to find a counterexample over L
L.<a> = Qq(p**4, prec)

for _ in range(1000):
     z0 = L.random_element()
     z0 = z0.unit_part()
     z = (3*a^3 + 2*a) + 5 * z0
     if z.add_bigoh(10).minimal_polynomial().degree() < L.degree():
          continue
     # except (ArithmeticError, ValueError): continue
     x = X.F_fc(z, m, 0, 1)
     if (x - 1).valuation() > 1:
          continue
     try:
          if x.add_bigoh(5).minimal_polynomial().degree() <= L.degree() / 2:
               print(f'{z = }')
               print(f'{x = }')
               break
     except (ArithmeticError, ValueError): continue

## It seems that we failed to find a counterexample over L



### The GL2 example
# https://www.lmfdb.org/Genus2Curve/Q/103041/a/927369/1
from discontinuous_groups import *

p = 3
prec = 80
x = polygen(QQ)
f = -3*x^6 + 26*x^4 + 10*x^3 - 55*x^2 - 18*x + 33
g = f.change_ring(Qp(p,50)).factor()[3][0]
F0 = Qp(3,prec)
F1.<a> = Qq(9,prec)
L.<u> = F0.extension(g(x**2)) # deg 4 over Q3
M.<v> = F1.extension(g(x**2)) # deg 8 over Q3

phi = L.hom([v])

M.register_coercion(phi)

X = MumfordCurve_from_polynomial(f.change_ring(L), base=L, Cp = L)#, fixed_points_file='gl2_example_quadraticbase.sobj')

m = 20
X.initialize_groups(m)

## A counterexample
z = a + a*v^4 + 2*v^6 + v^14 + 2*v^16 + 2*v^20 + 2*v^21 + v^22 + 2*v^24 + v^25 + 2*v^26 # Not defined over L, and in the fundom.
x = 2 + 2*v^4 + v^6 + v^8 + 2*v^14 + 2*v^16 + 2*v^18 + O(v^20)

zlift = X.lift_x_to_Omega(x, m) # Not defined over L

## Here is some code to find a counterexample

# This function is just a hack to detect when an element is defined over a TR extension of Qp
# It assumes that x lives in a TR extension of Qp(a), where a is an unramified primitive element.
in_Qp = lambda x, prec : 'a' not in str(x.add_bigoh(prec))

for _ in range(1000):
     z0 = L.random_element()
     z0 = z0.unit_part()
     z =  a+a*v^4+ 2*v^6 + v^14*z0
     # Make sure that z is not defined over Qp
     if in_Qp(z, 5):
           continue
     x = X.F_fc(z, m, 0, 1)
     if (x - 1).valuation() > 5 or x.valuation() > 5:
          continue
     try:
          # check if x is defined over a ramified extension of Qp       
          if in_Qp(x, 18):
               print(f'{z = }')
               print(f'{x = }')
               break
     except (ArithmeticError, ValueError, AttributeError) as e:
          print(e)
          continue

