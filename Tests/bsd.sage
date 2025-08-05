from discontinuous_groups import *
from sage.modular.pollack_stevens.space import ps_modsym_from_simple_modsym_space
from sage.modular.pollack_stevens.padic_lseries import pAdicLseries

x = QQ['x'].gen()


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

def Lseries(space, p, prec = 5):
    """
    Compute p-adic L-series of a modular symbol space corresponding to
    a  modular abelian surface 
    This assumes that p||N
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
    assert Ls[0][0].valuation() >= prec-3
    assert Ls[0][1].valuation() >= prec-3
    assert Ls[1][0].valuation() >= prec-3
    assert Ls[1][1].valuation() >= prec-3
    return Ls[0][2]*Ls[1][2], Ls

def check_pbsd(f, N, p, L, m=20, prec=5, Cp=None, bsd_data=None):
    fL = f.change_ring(L)
    assert(f.degree() == 6) # do we still need this?
    assert(len(fL.roots()) == fL.degree())
    if Cp is None: 
        Cp = L

    X = MumfordCurve_from_polynomial(fL, base=L, Cp=Cp, ncpus =1)
    X.initialize_groups(m)

    A, B = X.periods(m)[0]
    Tmatrix = Matrix(ZZ,2,2,[-1,0,0,-1])
    linv_vector = p_adic_l_invariant(A, B, Tmatrix)
    assert linv_vector[1] == 0
    linv = linv_vector[0]

    C = HyperellipticCurve(f)
    J = Jacobian(C)

    reg = regulator_cyclotomic(J, X, L, m)[0]
    if bsd_data is None:
        tam = 1
        sha = 1
        tors = 1
    else:
        tam = bsd_data["tam"]
        sha = bsd_data["sha"]
        tors = bsd_data["tors"]

    space = find_eigenspace_curve(C, N)
    assert(space.dimension() == 2)
    lval, Ls = Lvaluerank2(space, p, prec)

    gamma = L(1+p)
    reg_gamma = reg / log(gamma)^2
    linv_gamma = linv/(log(gamma))
    #pbsd_linv = lval*tors^2 / (sha*reg_gamma*tam)
    #quo = pbsd_linv/linv_gamma
    pbsd_linv = lval*tors^2 / (sha*reg*tam)
    quo = pbsd_linv/linv
    # We'd expect quo/log(gamma)^3 to be algebraic, but it's possible that
    # we need a different power of log(gamma)
    return [quo/log(gamma)^3, quo, gamma]


N,p,f = [1023, 11, x^6 + 6*x^5 + 17*x^4 + 54*x^3 + 26*x^2 + 12*x + 1]
m = 50
L.<t> = Qq(p**2,2*m)
Cp.<u> = L.extension(x^2-p)
set_verbose(1)
# quo, gamma = check_pbsd(f, N, p, L, m=m, prec=5, Cp=Cp)
fL = f.change_ring(L)
X = MumfordCurve_from_polynomial(fL, base=L, Cp=Cp, ncpus =1)
X.initialize_groups(m)
C = HyperellipticCurve(f)
J = Jacobian(C)
#reg = regulator_cyclotomic(J, X, L, m)[0]
seq = check_pbsd(f, N, p, L, m=m, prec=12, Cp=Cp, bsd_data=None)
print("this should be a rational number with small height:")
print(seq[2])
# 4 + 2*11 + 9*11^2 + 2*11^3 + 8*11^4 + 11^5 + 9*11^6 + 11^7 + 6*11^8 + O(11^9) # m = 20, up to 11^4 is correct
# 4 + 2*11 + 9*11^2 + 2*11^3 + 8*11^4 + 8*11^5 + 8*11^6 + 7*11^7 + 7*11^8 + 6*11^9 + 6*11^10 + 3*11^11 + 2*11^12 + 9*11^13 + 10*11^14 + O(11^15) # m = 40, up to 11^14 is correct
# 4 + 2*11 + 9*11^2 + 2*11^3 + 8*11^4 + 8*11^5 + 8*11^6 + 7*11^7 + 7*11^8 + 6*11^9 + 6*11^10 + 3*11^11 + 2*11^12 + 9*11^13 + 10*11^14 + 2*11^15 + 2*11^16 + 11^17 + 10*11^18 + O(11^19) # m = 60, should be correct up to 11^24!


#N,p,f = [819, 7, 9*x^6 - 18*x^5 + 75*x^4 + 30*x^3 + 165*x^2 + 72*x + 108]
#m = 40
#L.<t> = Qp(p,2*m)
#Cp.<u> = L.extension(x^2-p)
#seq = check_pbsd(f, N, p, L, m=m, prec=5, Cp=Cp, bsd_data=None)
# TypeError: The element 6*t^4 + t^5 + 6*t^6 + 3*t^7 + 2*t^8 + 4*t^9 + 4*t^10 + 5*t^11 + 4*t^12 + 5*t^13 + t^14 + 4*t^16 + 5*t^17 + 5*t^18 + 6*t^19 + 4*t^20 + 5*t^22 + 6*t^23 + 3*t^24 + 4*t^25 + 4*t^26 + t^28 + 5*t^29 + 5*t^30 + t^31 + 6*t^33 + t^34 + 3*t^35 + 3*t^36 + 3*t^37 + 3*t^38 + 6*t^40 + 2*t^41 + t^42 + 2*t^43 + 5*t^44 + 2*t^45 + 6*t^46 + 6*t^47 + 4*t^49 + 6*t^50 + t^51 + 5*t^53 + 5*t^54 + 6*t^55 + 2*t^56 + t^57 + 6*t^58 + 2*t^59 + 5*t^60 + 2*t^61 + 2*t^65 + 2*t^66 + 3*t^67 + 2*t^68 + 5*t^70 + 5*t^71 + 3*t^72 + 2*t^73 + 2*t^74 + 4*t^76 + 2*t^77 + 6*t^78 + 3*t^79 + 5*t^80 + t^81 + O(t^82) has no square root in 7-adic Field with capped relative precision 80


#N, p, f = [819, 7, -15*x^6 - 72*x^5 - 60*x^4 + 90*x^3 + 120*x^2 - 72*x + 9]
#m = 40
#L.<t> = Qq(p^2,2*m)
#Cp.<u> = L.extension(x^2-p)
#seq = check_pbsd(f, N, p, L, m=m, prec=5, Cp=Cp, bsd_data=None)
# computing fixed points doesn't go past precision 17


#N = 279
#p = 31
#f = -3*x^6 - 6*x^5 - 3*x^4 + 6*x^3 + 18*x^2 + 12*x + 9
#L.<t> = Qp(p,60)
#Cp.<u> = L.extension(x^4+p)
#seq = check_pbsd(f, N, p, Cp, m=20, Cp=Cp, prec=5)
# magma error in RegularModel

#N = 437
#p = 23
#f = x^6 + 8*x^5 + 16*x^4 + 4*x^2 + 4*x + 4
#m = 20
#L.<t> = Qp(p,5*m)
#Cp.<u> = L.extension(x^4+p)
#seq = check_pbsd(f, N, p, Cp, m=m, Cp=Cp, prec=5)
#TypeError: The element 21*u^8 + 4*u^10 + 13*u^12 + 19*u^14 + 19*u^16 + 4*u^18 + 17*u^20 + 7*u^22 + 11*u^24 + 15*u^26 + 16*u^28 + 19*u^30 + 2*u^32 + 11*u^34 + 20*u^36 + 8*u^38 + 21*u^40 + 6*u^42 + 5*u^44 + 9*u^46 + 9*u^48 + 11*u^50 + 18*u^52 + 22*u^54 + 5*u^56 + 6*u^58 + 7*u^62 + 6*u^64 + 20*u^66 + 17*u^68 + 11*u^70 + 16*u^72 + 10*u^74 + u^76 + 6*u^78 + 12*u^80 + 3*u^82 + 10*u^84 + 4*u^86 + 19*u^88 + 2*u^90 + 9*u^92 + u^94 + 12*u^96 + 16*u^98 + 6*u^100 + 9*u^102 + 9*u^104 + u^106 + 21*u^108 + 21*u^110 + 17*u^112 + 20*u^114 + 10*u^116 + 10*u^118 + 14*u^120 + 16*u^122 + 16*u^124 + 17*u^126 + 6*u^128 + 11*u^130 + 18*u^132 + 18*u^134 + 10*u^136 + 14*u^138 + 14*u^140 + 18*u^142 + 9*u^144 + 12*u^146 + 11*u^148 + 18*u^150 + 5*u^152 + 22*u^154 + 18*u^156 + 4*u^158 + 9*u^160 + 18*u^162 + 13*u^164 + 5*u^166 + 8*u^168 + 4*u^170 + 7*u^172 + 20*u^174 + 13*u^176 + 17*u^180 + 17*u^182 + 2*u^184 + 11*u^186 + 4*u^188 + 4*u^190 + u^192 + 5*u^194 + 3*u^196 + 18*u^198 + 10*u^200 + 3*u^202 + 10*u^204 + 14*u^206 + 22*u^208 + 17*u^210 + 22*u^212 + 8*u^214 + 4*u^216 + 6*u^218 + 6*u^220 + 10*u^222 + u^224 + 20*u^226 + 6*u^228 + 20*u^230 + 3*u^232 + 19*u^234 + 4*u^236 + 18*u^238 + 2*u^240 + 6*u^242 + 6*u^244 + 7*u^246 + 21*u^248 + 4*u^250 + 10*u^252 + 8*u^254 + 18*u^256 + 8*u^258 + 15*u^260 + 5*u^262 + 14*u^264 + 4*u^266 + 12*u^268 + 12*u^270 + 19*u^272 + 16*u^274 + 5*u^276 + 15*u^278 + 11*u^280 + 6*u^282 + 18*u^284 + u^286 + 13*u^288 + 16*u^290 + 15*u^294 + 20*u^296 + 19*u^298 + 21*u^300 + 2*u^302 + 11*u^304 + 20*u^306 + 10*u^308 + 10*u^310 + 20*u^312 + 8*u^314 + 19*u^316 + 21*u^318 + u^320 + 21*u^322 + 10*u^324 + 18*u^326 + 4*u^328 + 20*u^330 + 15*u^332 + 15*u^334 + 17*u^336 + 5*u^338 + 3*u^342 + u^344 + 10*u^346 + 10*u^348 + 11*u^352 + 6*u^354 + u^356 + 12*u^358 + 17*u^360 + 14*u^362 + 3*u^364 + 5*u^366 + 22*u^368 + 8*u^370 + 20*u^372 + 4*u^374 + 2*u^376 + 21*u^378 + 9*u^380 + 12*u^382 + 22*u^384 + 20*u^386 + 15*u^388 + 8*u^390 + 20*u^392 + 17*u^394 + 20*u^396 + 10*u^398 + 11*u^400 + O(u^402) has no square root in 23-adic Eisenstein Extension Field in u defined by x^4 + 23

def debugdivisors(X, L, P1, P2, m, local_character, **kwargs):
    r"""
     To compute the global p-adic height, use
     h(P1,P2) = h(n1*P1, n2*P2)/(n1*n2)
      = h_p(D1-E1, D2-E2)/(n1*n2) + \sum_{q\ne p}h_q(D1-E1, D2-E2)/(n1*n2)
     where h_v is the local p-adic height at v, and q runs through all
     finite primes away from p.
    """
    p = L.residue_characteristic()
    assert P1.parent() == P2.parent()
    p = ZZ(p)
    assert p.is_prime()
    J = P1.scheme()
    C = J.curve()
    f, h = C.hyperelliptic_polynomials()
    x = QQ['x'].gen()
    assert h == 0
    assert sum(e for o, e in f.change_ring(L).roots()) == f.degree()
    # For now, require points to split over Qp, rather than L. This is a
    # stronger condition, but it makes it easier to check below, since
    # otherwise we'd have to pass the field L to magma somehow
    #
    # assert L.defining_polynomial().degree() == 1 # TODO: Generalize
    #
    # Compute good representatives
    magma_query = f'''
    _<x> := PolynomialRing(Rationals());
    C := HyperellipticCurve({f});
    g := Genus(C);
    J := Jacobian(C);
    p := {p};
    L := pAdicField(p, {L.precision_cap()});
    P1 := J![{P1[0]}, {P1[1]}];
    P2 := J![{P2[0]}, {P2[1]}];
    Ps := [];
    Psr1 := [];
    Psr2 := [];
    factors := [];
    for P in [P1,P2] do
        n := 0;
        Q := Zero(J);
        repeat
            n +:= 1;
            Q +:= P;
            roots := Roots(ChangeRing(Q[1], L));
            splits := #roots eq 0 select false else &+[rt[2] : rt in roots] eq Degree(Q[1]);
        until &and[Degree(Q[1]) eq g, GCD({f}, Q[1]) eq 1, splits, &and[GCD(Q[1], P[1]) eq 1 : P in Ps]];
        Append(~Ps, Q);
        Append(~Psr1, [r[1] : r in roots]);
        Append(~Psr2, [r[2] : r in roots]);
        Append(~factors, n);
    end for;
    ss := [];
    s := 0;
    repeat
        s +:= 1;
        if &and[Evaluate(P[1], s) ne 0 : P in Ps] and IsSquare(L!Evaluate({f}, s)) then Append(~ss, s);
        end if;
    until #ss eq 2;

    print Ps, "cut", Psr1, "cut", Psr2, "cut", factors, "cut", ss;
    '''
    magma = kwargs.get('magma', None)
    magma = get_magma(magma)

    ans = magma(magma_query).split('cut')
    Ps, Psr1, Psr2, factors, ss = [sage_eval(o, locals={'x': x, 'O' : big_O}) for o in ans]
    # print(f'{Ps = }')
    # print(f'{factors = }')
    # print(f'{ss = }')
    # print('Ps_orig', Ps)
    Ps = [J(o[:2]) for o in Ps]
    # print('Ps_sage', Ps)

    fL = f.change_ring(L)
    D1, D2 = [mumford_rep_to_div(P, L, roots=[(r, e) for r, e in zip(rts, exps)]) for P, rts, exps in zip(Ps, Psr1, Psr2)]
    s1, s2 = ss
    t1, t2 = fL(s1).square_root(), fL(s2).square_root()
    Div = Divisors(L.cartesian_product(L))
    can_div1 = Div((s1,t1)) + Div((s1,-t1))
    can_div2 = Div((s2,t2)) + Div((s2,-t2))
    return D1 - can_div1, D2 - can_div2
