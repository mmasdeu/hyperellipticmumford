from discontinuous_groups import *
from sage.modular.pollack_stevens.space import ps_modsym_from_simple_modsym_space
from sage.modular.pollack_stevens.padic_lseries import pAdicLseries

def find_eigenspace_curve(C, N, target_dimension=2, primes_bound=50):
    r'''
    C = genus 2 curve with simple Jacobian of GL2-type and conductor N^2
    Find a modular symbol space such that Jac(C) is the abelian variety 
    associated to it.

    '''
    modspace  = ModularSymbols(N,2,1);
    cuspspace = modspace.cuspidal_submodule()
    newspace = cuspspace.new_subspace()
    candidates = [S for S in newspace.decomposition() if S.dimension() == target_dimension]
#    print("candidates", candidates)
    disc = C.hyperelliptic_polynomials()[0].discriminant()
    V = None
    p = 2
    while p < primes_bound:
        p = next_prime(p)
        if mod(disc, p) != 0: 
            Cp = C.change_ring(GF(p))
            Cppoly = Cp.frobenius_polynomial()
            candidates = [c for c in candidates if c.abelian_variety().frobenius_polynomial(p) == Cppoly]
#            print('remaining candidates', len(candidates))
    assert len(candidates) == 1
    return candidates[0]


#def find_eigenspace_curve(C, conductor, target_dimension=2):
#    Didn't work for some reason... no idea why.
#    modspace  = ModularSymbols(conductor,2,1);
#    cuspspace = modspace.cuspidal_submodule()
#    newspace = cuspspace.new_subspace()
#    candidates = [
#    print("newspace", newspace)
#    disc = C.hyperelliptic_polynomials()[0].discriminant()
#    V = None
#    p = 2
#    while true:
#        p = next_prime(p)
#        if mod(disc, p) != 0: 
#            print('Cutting out with prime ',p)
#            Cp = C.change_ring(GF(p))
#            poly = Cp.frobenius_polynomial()
#            tr = -poly[3]
#            nm = poly[2]-2*p
#            N1, N2 = Cp.count_points(2)
#            aps = [p+1-N1, p^2+1-N2]
#            new_tr = aps[0]
#            assert new_tr == tr
#            Plam = x**2+tr*x+nm
#            Tp = newspace.hecke_matrix(p)
#            if V is None:
#                V = Plam(Tp).kernel()
#            else:
#                V = V.intersection(Plam(Tp).kernel())
#            print('..dimension=',V.dimension())
#            if V.dimension() <= target_dimension:
#                assert V.dimension() == target_dimension
#                return newspace.submodule(V.basis_matrix() * newspace.free_module().basis_matrix(), check=False)


def Lseries(space, p, prec = 5):
    """
    Compute p-adic L-series of a modular symbol space corresponding to
    a  modular abelian surface 
    """
    phi = ps_modsym_from_simple_modsym_space(space)
    c1,c2 = phi.completions(p,prec+2)
    phi1,psi1 = c1
    phi2,psi2 = c2
    #print('phi',phi)
    #print('c1',c1)
    #phi1p = phi1.p_stabilize_and_lift(p,ap = psi1(ap), M = prec) 
    phi1p = phi1.lift(p,eigensymbol=True, M = prec) 
    L1 = pAdicLseries(phi1p)                                     
    #eps1 = L1.interpolation_factor(psi1(ap))
    #phi2p = phi2.p_stabilize_and_lift(p,ap = psi2(ap), M = prec) 
    phi2p = phi2.lift(p,eigensymbol=True, M = prec) 
    L2  = pAdicLseries(phi2p)  
    #eps2 = L1.interpolation_factor(psi2(ap))
    return [L1,L2]#, [eps1,eps2]

def Lvaluerank2(space, p, prec = 5):
    """
    Compute special value of p-adic L-series of modular symbol space of
    weight 2, corresponding to a modular abelian surface of
    rank 2 and p-adic multiplier.
    """
    #Ls, epss = Lseries(space, p, prec=prec)
    Ls = Lseries(space, p, prec=prec)
    assert Ls[0][0] == 0  
    assert Ls[1][0] == 0  
    assert Ls[0][1] == 0  
    assert Ls[1][1] == 0  
    #return Ls[0][1]*Ls[1][1], epss[0]*epss[1]
    return Ls[0][2]*Ls[1][2], Ls



x = QQ['x'].gen()

# can compute L_p:
candidates = [
[x^6 + 8*x^5 + 16*x^4 + 4*x^2 + 4*x + 4, 437, 23, 23],
[-3*x^6 - 6*x^5 - 3*x^4 + 6*x^3 + 18*x^2 + 12*x + 9, 279, 31, 31],
[-3*x^6 + 6*x^5 - 3*x^4 - 6*x^3 + 18*x^2 - 12*x + 9, 279, 31, 31],
[x^6 - 10*x^5 + 13*x^4 + 34*x^3 - 6*x^2 - 16*x - 3, 473, 11, 11],
[x^6 + 10*x^5 + 13*x^4 - 34*x^3 - 6*x^2 + 16*x - 3, 473, 11, 11],
[4*x^6 - 12*x^5 + 17*x^4 - 42*x^3 - 19*x^2 - 24*x - 80, 858, 13, 13],
[x^6 + 6*x^5 + 17*x^4 + 54*x^3 + 26*x^2 + 12*x + 1, 1023, 31, 31],
[x^6 + 6*x^5 + 11*x^4 + 12*x^3 + 35*x^2 - 6*x + 17, 517, 47, 47],
[-3*x^6 + 12*x^5 - 2*x^4 + 2*x^3 + 13*x^2 - 6*x + 9, 435, 29, 29],
[-3*x^6 + 6*x^4 + 18*x^3 + 33*x^2 + 18*x + 9, 261, 29, 29],
[-3*x^6 + 6*x^4 - 18*x^3 + 33*x^2 - 18*x + 9, 261, 29, 29],
[x^6 + 2*x^5 + 25*x^4 - 22*x^3 + 14*x^2 + 8*x - 3, 287, 41, 41]]
  


#lvals = []
##for t in split_examples_data:
#for t in candidates:
#    C = HyperellipticCurve(t[0])
#    print("trying", t)
#    try:
#        space = find_eigenspace_curve(C, t[1])
#        assert space.dimension() == 2
#        lval = Lvaluerank2(space, t[2])
#        print('lval', lval)
#        #candidates.append(t)
#        lvals.append(lval)
#    except TypeError:
#        print("Error: p needs to split in RM field.")
#    except NotImplementedError: 
#        print("Error: Can't extend by general polynomial.")
#    except ValueError:
#        print("Looks split, but can't lift?")
#        split_but_error.append(t)


# can compute free gens ([infty1-infty2] not among magma gens)
# and p small:

test = [
[-3*x^6 - 6*x^5 - 3*x^4 + 6*x^3 + 18*x^2 + 12*x + 9, 279, 31, 31],
[-3*x^6 + 6*x^5 - 3*x^4 - 6*x^3 + 18*x^2 - 12*x + 9, 279, 31, 31],
[x^6 + 6*x^5 + 17*x^4 + 54*x^3 + 26*x^2 + 12*x + 1, 1023, 31, 31],
[-3*x^6 + 12*x^5 - 2*x^4 + 2*x^3 + 13*x^2 - 6*x + 9, 435, 29, 29],
[-3*x^6 + 6*x^4 + 18*x^3 + 33*x^2 + 18*x + 9, 261, 29, 29],
[-3*x^6 + 6*x^4 - 18*x^3 + 33*x^2 - 18*x + 9, 261, 29, 29],
[x^6 + 2*x^5 + 25*x^4 - 22*x^3 + 14*x^2 + 8*x - 3, 287, 41, 41]]

### 11 - 11^2, precision N: 11^6 tries * N
### 11 - 11 but ramified: 11^3 * (2*N)



f, _, p, _ = candidates[5]

C = HyperellipticCurve(f)

prec = 50
L.<a> = Qq(p**2,prec)
Cp.<t> = L.extension(x^4+p)
K.<s> = Qp(p,prec).extension(x^4+p)
# phi = K.hom([t], codomain=Cp)

f = f.change_ring(K)
X, iso = MumfordCurve_from_polynomial(f, base=K, Cp = K)

m = 20
X.initialize_groups(m)

bas = free_generators(Jacobian(C))
h1 = global_height(X, Cp, bas[0], bas[0], p, m, local_cyclotomic_hom, iso=iso)
h2 = global_height(X, Cp, bas[0], bas[1], p, m, local_cyclotomic_hom, iso=iso)
h3 = global_height(X, Cp, bas[1], bas[1], p, m, local_cyclotomic_hom, iso=iso)
reg = h1*h3-h2^2
A, B = X.periods(m)[0]
Tmatrix = Matrix(ZZ,2,2,[-1,0,0,-1])
linv = p_adic_l_invariant(A, B, Tmatrix)
assert linv[1] == 0
linv = linv[0]


space = find_eigenspace_curve(C, tup[1])
assert space.dimension() == 2
lval = Lvaluerank2(space, p, prec=5)




#t = [x^6 + 8*x^5 + 16*x^4 + 4*x^2 + 4*x + 4, 437, 23, 23]
#C = HyperellipticCurve(t[0])
##space = find_eigenspace_curve(C, t[1])
##assert space.dimension() == 2
##lval, Ls = Lvaluerank2(space, t[2], prec=5)
#J = Jacobian(C)
#gens = free_generators(J)

