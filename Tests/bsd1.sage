from sage.modular.pollack_stevens.space import ps_modsym_from_simple_modsym_space
from sage.modular.pollack_stevens.padic_lseries import pAdicLseries
from discontinuous_groups import *
from sage_cluster_pictures.cluster_pictures import *
from darmonpoints.util import our_lindep
from sage.modular.modsym.modsym import ModularSymbols
from sage.arith.misc import next_prime


x = QQ['x'].gen()
N,p,f = [819, 7, 9*x^6 - 18*x^5 + 75*x^4 + 30*x^3 + 165*x^2 + 72*x + 108]
m = 50
prec = 60
K = Qp(p,100)
L.<t> = Qq(p^2,2*m)
Cp.<u> = L.extension(x^2+p)

fL = f.change_ring(L)
#seq = check_pbsd(f, N, p, L, m=m, prec=15, Cp=Cp, bsd_data=None)
X = MumfordCurve_from_polynomial(fL, base=L, Cp=Cp, ncpus =1)
X.initialize_groups(m)



C = HyperellipticCurve(f)
J = Jacobian(C)

#reg = regulator_cyclotomic(J, X, L, m)[0]
reg = K(3*7 + 4*7^2 + 4*7^3 + 3*7^4 + 2*7^5 + 3*7^6 + 2*7^7 + 6*7^8 + 2*7^9 + 5*7^10 + 7^12 + 2*7^13 + 2*7^14 + 4*7^15 + 7^16 + 3*7^20 + 7^21 + 7^22 + 5*7^23 + 7^24 + 7^25 + 4*7^26 + 5*7^27 + 2*7^28 + 6*7^29 + 7^30 + 3*7^31 + 3*7^32 + 5*7^33 + 3*7^34 + 7^35 + 4*7^36 + 3*7^38 + 7^39 + 7^40 + 4*7^41 + 5*7^42 + 3*7^43 + 4*7^44 + 5*7^45 + 2*7^47 + 7^48 + 7^49 + 6*7^54 + 7^55 + 7^56 + 5*7^57 + 7^59 + 4*7^61 + 3*7^62 + 3*7^64 + 6*7^66 + 6*7^67 + 6*7^68 + 7^69 + 6*7^70 + 2*7^71 + 7^72 + 6*7^73 + 5*7^74 + 6*7^75 + 6*7^76 + 4*7^77 + 3*7^78 + 6*7^79 + 3*7^80 + 6*7^82 + 2*7^84 + 2*7^85 + 6*7^86 + 3*7^88 + 4*7^89 + 3*7^90 + 4*7^91 + 7^92 + 6*7^94 + 3*7^95 + 2*7^96 + 6*7^97 + 3*7^98 + 5*7^99 + O(7^100))



## sanity check for regulator
#P1 = (x^2 - 1/4*x - 3/4, 75/16*x + 261/16)
#P2 = (x^2 - 14/3*x + 13, -70/3*x + 119)
#reg5 = regulator_cyclotomic(J, X, L, m, gens = [J(P1), J(P2)], index = 5)[0]
#print((reg5/reg-1).valuation())


tam3 = 16 # computed using RvB's magma code, from Timo Keller's github repo
          # https://github.com/TimoKellerMath/strongBSDgenus2
          # cluster pictures don't work for p=3: not semistable
tam7 = Cluster.from_polynomial(f.change_ring(Qp(7,100))).tamagawa_number()
tam13 = Cluster.from_polynomial(f.change_ring(Qp(13,100))).tamagawa_number()
tam = tam3*tam7*tam13
tors = 4 # computed using magma 
sha = 1 # computed using Timo's code

space = find_eigenspace_curve(C, N)
assert(space.dimension() == 2)
#lval, Ls = Lvaluerank2(space, p, prec)
lval = K(5 + 5*7^2 + 7^3 + 3*7^4 + 3*7^6 + 4*7^7 + 3*7^9 + 7^10 + 4*7^11 + 5*7^13 + 7^14 + 7^16 + 6*7^17 + 6*7^18 + 3*7^19 + 4*7^20 + 7^21 + 3*7^22 + 7^23 + 6*7^24 + 4*7^25 + 2*7^26 + 7^27 + 7^28 + 7^29 + 7^30 + 3*7^31 + 3*7^32 + 7^35 + 7^36 + 6*7^37 + 4*7^38 + 2*7^39 + 7^40 + 2*7^41 + 4*7^42 + 3*7^43 + 3*7^44 + 3*7^45 + O(7^46))

# asserts passed, so the L-series have the correct multiplicity
A, B = X.periods(m)[0]
#Tmatrix = Matrix(ZZ,2,2,[-1,0,0,-1])
Tmatrix = space.hecke_matrix(2)
linv_vector = p_adic_l_invariant(A, B, Tmatrix)
eigenvals = Tmatrix.charpoly().roots(K)
#linv1 = (linv_vector[0]+eigenvals[0][0]*linv_vector[1]).trace()/2
#linv2 = (linv_vector[0]+eigenvals[1][0]*linv_vector[1]).trace()/2
linv1 = K(2*7 + 7^3 + 7^4 + 6*7^5 + 6*7^6 + 3*7^7 + 3*7^8 + 2*7^9 + 4*7^11 + 3*7^12 + 3*7^13 + 6*7^14 + 5*7^15 + 3*7^16 + 7^17 + 5*7^18 + 2*7^19 + 2*7^20 + 2*7^22 + 2*7^24 + 6*7^25 + 6*7^26 + 6*7^27 + 4*7^28 + 3*7^29 + 5*7^30 + 2*7^31 + 7^32 + 4*7^33 + 4*7^35 + 7^36 + 4*7^37 + 4*7^38 + 3*7^39 + 3*7^40 + 5*7^41 + 3*7^42 + 2*7^43 + 7^44 + 4*7^46 + 3*7^47 + 7^48 + 3*7^49 + O(7^50))
linv2 = K(4*7 + 4*7^2 + 5*7^3 + 2*7^4 + 3*7^5 + 6*7^7 + 2*7^8 + 7^9 + 7^10 + 5*7^11 + 7^12 + 3*7^13 + 3*7^14 + 4*7^16 + 2*7^17 + 3*7^18 + 4*7^19 + 7^20 + 6*7^21 + 4*7^22 + 4*7^23 + 7^24 + 3*7^25 + 5*7^26 + 2*7^27 + 2*7^28 + 3*7^29 + 2*7^30 + 7^31 + 4*7^32 + 6*7^34 + 6*7^35 + 2*7^37 + 2*7^38 + 6*7^39 + 5*7^40 + 7^41 + 3*7^42 + 6*7^43 + 2*7^44 + 3*7^46 + 7^47 + 4*7^48 + 6*7^49 + O(7^50))


P = X.periods(m)
linvnum = (P[0][0].log(0)*P[1][1].log(0)) - (P[0][1].log(0)*P[1][0].log(0))
linvdenom = (P[0][0].valuation()*P[1][1].valuation()) - (P[0][1].valuation()*P[1][0].valuation())
linv = linvnum/linvdenom


# Now take some combination of them?
# This might correspond to the normalization of the p-adic L-function, 
# which is based on a normalization of the modular symbols via Shimura
# periods. This also leads to a normalization factor delta+...
# But I don't remember how this went. See my paper with Jen
# and William, and the paper by Timo and Michael Stoll
# For now, simply set delta+ = 1 and linv = linv1
linv = linv1
delta_plus = 1
loggamma = K(1+p).log()
reg_gamma = reg / loggamma
linv_gamma = linv/loggamma^2
transcendental = lval/(reg_gamma*linv_gamma)
rational = delta_plus*tam*sha/tors^2
# Want transcendental = rational

log2 = K(2).log()
logloggamma = loggamma.log(0)
our_lindep([lval.log(), reg.log(0), logloggamma, log2, linv1.log(0), linv2.log(0)])
our_lindep([lval.log(), reg.log(0), logloggamma, log2, linv.log(0)])
#No luck...

