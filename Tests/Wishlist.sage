
## Second test: points defined over Qp, Weierstrass points
x = [1,0]
y = [0,0]
E = [x,y]
X.lift_to_Omega(m,1,0)
X.lift_to_Omega(m,5,0)
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht1



# Third test: one point not defined over Qp
L = Qq(pp**2, prec, names = 'b')
X = MumfordCurve(L, pol) 
X.initialize_groups(m)# fails
x0 = 3
y0 = L(pol(x0)).sqrt()
x = [x0,y0] 
#
D = [d,e]
E = [x,y]
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
