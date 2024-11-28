from discontinuous_groups import *
x = QQ['x'].gen()

# can compute L_p:
candidates = [
[x^6 + 8*x^5 + 16*x^4 + 4*x^2 + 4*x + 4, 437, 23, 23],
[-3*x^6 - 6*x^5 - 3*x^4 + 6*x^3 + 18*x^2 + 12*x + 9, 279, 31, 31],
[-3*x^6 + 6*x^5 - 3*x^4 - 6*x^3 + 18*x^2 - 12*x + 9, 279, 31, 31],
#[x^6 - 10*x^5 + 13*x^4 + 34*x^3 - 6*x^2 - 16*x - 3, 473, 11, 11], #no corresponding mod symbols space
[x^6 + 10*x^5 + 13*x^4 - 34*x^3 - 6*x^2 + 16*x - 3, 473, 11, 11],
[4*x^6 - 12*x^5 + 17*x^4 - 42*x^3 - 19*x^2 - 24*x - 80, 858, 13, 13],
[x^6 + 6*x^5 + 17*x^4 + 54*x^3 + 26*x^2 + 12*x + 1, 1023, 31, 31],
[x^6 + 6*x^5 + 11*x^4 + 12*x^3 + 35*x^2 - 6*x + 17, 517, 47, 47],
[-3*x^6 + 12*x^5 - 2*x^4 + 2*x^3 + 13*x^2 - 6*x + 9, 435, 29, 29],
[-3*x^6 + 6*x^4 + 18*x^3 + 33*x^2 + 18*x + 9, 261, 29, 29],
[-3*x^6 + 6*x^4 - 18*x^3 + 33*x^2 - 18*x + 9, 261, 29, 29],
[x^6 + 2*x^5 + 25*x^4 - 22*x^3 + 14*x^2 + 8*x - 3, 287, 41, 41]]
  

### 11 - 11^2, precision N: 11^6 tries * N
### 11 - 11 but ramified: 11^3 * (2*N)



f, N, p, _ = candidates[3]

C = HyperellipticCurve(f)

prec = 50
L.<a> = Qq(p**2,prec)
Cp.<t> = L.extension(x^4+p)
K.<s> = Qp(p,prec).extension(x^4+p)
phi = K.hom([t], codomain=Cp)
Cp.register_coercion(phi)
K._unset_coercions_used()
K.register_embedding(phi)

f = f.change_ring(K)
X, iso = MumfordCurve_from_polynomial(f, base=K, ncpus = 8)

m = 10
tt = walltime()
X.initialize_groups(m)
print('time = ', walltime(tt))

def compare_zs(X,z,w):
    f = lambda x : X.W.to_fundamental_domain(x)[0]
    print( (f(z) / f(w) - 1).valuation())
    print( (f(act(X.sg(), z)) / f(w) - 1).valuation())
