from discontinuous_groups import *
p = 5
prec = 50
K = Qp(p,prec)
Cp.<g> = K.extension(x^2-p)
x = polygen(QQ)
f = x*(x-1)*(x+5)*(x-125)*(x-195) # Kadziela with modified sign
C = HyperellipticCurve(f)
X = MumfordCurve(f, base=K, Cp = Cp)
m = 20
X.initialize_groups(m)

# jsm, 17-04-2025:  ValueError: Fixed points do not satisfy Kadziela's condition


# A genus 3 example
p = 3
prec = 10
K.<g> = Qq(p**2, prec)
L.<t> = K.extension(x^2-3)
f = x^8 - 6*x^7 + 3*x^6 + 12*x^5 - 23*x^4 + 12*x^3 + 3*x^2 - 6*x + 1 # X0(39)
f.change_ring(L).roots()
p = 11
prec = 10
K = Qp(p,prec)
f = x^8 + 10*x^6 - 8*x^5 + 47*x^4 - 40*x^3 + 82*x^2 - 44*x + 33 # X0(33)
L.<t> = K.extension(f.change_ring(K).factor()[2][0])
# jsm, 17-04-2025: NotImplementedError: Extensions by general polynomials not yet supported.  Please use an unramified or Eisenstein polynomial.
print(len(f.change_ring(L).roots()))
