from discontinuous_groups import *

pp = 5
prec = 30
K = Qp(pp,prec)
m = 12

x = polygen(K)
pol = x*(x-1)*(x+180)*(x-295)*(x-650)




X = MumfordCurve(K, pol)
X.initialize_groups(m)
      

D = [[x0, pol(x0).sqrt()] for x0 in [2,7]]
E = [[x0, pol(x0).sqrt()] for x0 in [12,17]]
ht1 = X.height(D, E, m, local_cyclotomic_hom)
ht2 = X.height(E, D, m, local_cyclotomic_hom)
assert ht1 == ht2



# First test: points defined over Qp, no Weierstrass points
#x0 = 1
#pts = []
#while len(pts) < 4:
#    x0 += 1
#    if x0.mod(p) != 0:
#        try:
#            y0 = K(pol(x0)).sqrt()
#            pts.append([x0,y0])
#        except RuntimeError: continue
