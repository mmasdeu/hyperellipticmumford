from sage.rings.padics.precision_error import PrecisionError
from sage.rings.integer_ring import Z as ZZ
from sage.matrix.constructor import Matrix
from sage.rings.all import NN, QQ, FiniteField
from sage.misc.misc_c import prod
from sage.misc.mrange import cartesian_product_iterator
from sage.structure.sage_object import SageObject
from sage.misc.cachefunc import cached_method, cached_function
from sage.rings.infinity import Infinity
from sage.rings.padics.factory import Qq
from sage.rings.polynomial.polynomial_ring import polygen
from sage.schemes.hyperelliptic_curves.constructor import HyperellipticCurve
from sage.misc.verbose import verbose
from sage.arith.srange import srange
from itertools import chain
import warnings
from sage.rings.big_oh import O as big_oh
from sage.misc.prandom import randint
from sage.misc.persist import save, load
from copy import deepcopy
from itertools import product,chain,groupby,islice,tee,starmap
from tqdm import tqdm

#############################################################################


r'''
TESTS ::

sage: K = Qp(5,20)
sage: rlist = [K(125), K(195), K(5)]
sage: ifplist = find_initial_points(rlist)
sage: x = polygen(QQ)
sage: f = x*(x-1)*prod((x - r) for r in rlist)
sage: X0 = MumfordCurve(f, initial_fixed_points=ifplist[0])
sage: X1 = MumfordCurve(f, initial_fixed_points=ifplist[1])

sage: X0.initialize_groups(8)
sage: X1.initialize_groups(8)
sage: genlist0 = X0.Gamma.generators()
sage: genlist1 = X1.Gamma.generators()

sage: for _, gi in X0.Gamma.all_elements_up_to_length(8):
....:   if matrices_conjugate_to_prec(gi, genlist1[0], 5):
....:       print('!!')
....:       break
!!

'''


r'''
TESTS ::

sage: # A genus 3 example which doesn't work
sage: K = Qp(5, 20)
sage: rlist = [K(5*25), K(5*39), K(-5), K(5*42), K(5 * 2)]
sage: ifplist = find_initial_points_old(rlist)
sage: ifplist # random
[[25, 15, 15, 5, 5]]
sage: x = polygen(QQ)
sage: f = x*(x-1)*prod((x - r) for r in rlist)
sage: X = MumfordCurve(f, initial_fixed_points=ifplist[0])
'''

def frac_trans(z, to_inf, to_zero, to_one):
    return (z - to_zero) / (z - to_inf) * (to_one - to_inf) / (to_one - to_zero)

def our_sqrt(xx,K = None,return_all = False):
    if K is None:
        K = xx.parent()
    else:
        xx = K(xx)
    if xx == 0:
        if return_all:
            return [xx]
        else:
            return xx
    p=K.base_ring().prime()
    prec = K.precision_cap()
    valp = xx.valuation()
    valpi = xx.ordp()
    try:
        eK = K.ramification_index()
    except AttributeError:
        eK = 1
    if valp * eK % 2 != 0:
        if return_all:
            return []
        else:
            raise ValueError('Not a square')
    x = K.uniformizer()**(-valp) * xx
    try:
        z = K.unramified_generator()
    except AttributeError:
        z = K.gen()
    deg = K.residue_class_field().degree()
    found = False
    if p != 2:
        ppow = p if p != 2 else 8
        minval = 1 if p != 2 else 3
        for avec in product(range(ppow),repeat=deg):
            y0 = K(avec[0])
            for a in avec[1:]:
                y0 = y0*z + K(a)
            if (y0**2-x).valuation() >= minval:
                found = True
                break
        if found == False:
            if return_all:
                return []
            else:
                raise ValueError('Not a square: %s'%x)
        y, y1 = 0, y0
        while y != y1:
            y, y1 = y1, (y1+x/y1)/2
    else:
        ppow = 8
        minval = 1
        for avec in product(range(ppow),repeat=deg):
            y0 = K(avec[0])
            for a in avec[1:]:
                y0 = y0*z + K(a)
            if (y0**2-y0 + (1-x)/4).valuation() >= minval:
                found = True
                break
        if found == False:
            if return_all:
                return []
            else:
                raise ValueError('Not a square: %s'%x)
        y, y1 = 0, y0
        while y != y1:
            y, y1 = y1, (y1**2 - (1-x)/4)/(2*y1 - 1) #(y1+x/y1)/2
        y = 2 * y - 1
    ans = K.uniformizer()**(ZZ(valp/2)) * y
    assert ans**2 == xx
    if return_all:
        ans = [ans, -ans]
    return ans

def find_good_model(F, to_inf, to_zero, to_one):
    sc = (to_one - to_inf) / (to_one - to_zero)
    m = Matrix(2,2,[sc, -sc * to_zero, 1, -to_inf])
    aa, bb, cc, dd = m.list()
    dt = m.determinant()
    x, h = F.homogenize().parent().gens()
    tmp = (F.homogenize()(dd*x - bb*h, -cc*x + aa*h)(F.parent().gen(),1))
    Fm = dt**-6 * tmp
    assert Fm.degree() == 5
    e2 = 1 / Fm.leading_coefficient()
    try:
        e = e2.sqrt()
    except (NotImplementedError, ValueError):
        print(e2)
        print(e2.parent())
        print(e2.minimal_polynomial().degree())
    monic_ans = e2 * Fm
    assert monic_ans.leading_coefficient() == 1
    iso = lambda xi, eta : ((aa*xi + bb)/(denom := (cc*xi + dd)), (e * eta) / denom**3)
    return monic_ans, iso

def all_elements_up_to_length(self, N):
    return chain(*[self.enumerate_group_elements(i) for i in range(N+1)])

def matrices_equal_to_prec(a,b,n):
    return all((u-v).valuation() >= n for u, v in zip(a.list(), b.list()))

def matrices_conjugate_to_prec(a,b,n):
    return all((u-v).valuation() >= n for u, v in zip([a.trace(), a.determinant()], [b.trace(), b.determinant()]))

def try_lift(f, fixed_points):
    X = MumfordCurve(f, initial_fixed_points=fixed_points)
    try:
        X.initialize_groups(4)
    except RuntimeError:
        return False
    return True

def fixed_points_to_matrix(K, a, b):
    m = Matrix(K,2,2,[a, b, 1, 1])
    return m**-1 * Matrix(K,2,2,[1,0,-1,0]) * m

# TODO we'll always have infty, 1, 0, ... in the list
# Think how to write this function in this case
# The first matrix is sinf = [-1, 2, 0, 1]
def fixed_point_list_to_generators(K, fplist):
    return [fixed_points_to_matrix(K, a, b) for a, b in zip(fplist[::2], fplist[1::2])]


## TODO: generalize to higher genus (now only works for genus 2)
def find_initial_points(rlist, K=None):
    r0, r1, r2 = rlist
    if K is None:
        K = r0.parent()
    p = K.prime()
    pi = K.uniformizer()
    m1 = r1.valuation()
    m2 = r2.valuation()
    poss_init_pts = []
    if m1 != m2:
        raise NotImplementedError
    else:
        m = m1
        b0 = pi**(m+1)
        verbose(f'{m = }')
        for a1coeff, b1coeff in cartesian_product_iterator([range(1,p),range(1,p)]):
            a1 = a1coeff * pi**m
            b1 = b1coeff * pi**m
            R = (a1-b1) / (a1+b1)
            if  (2*a1*(1+R) + r1).valuation() >= m+1 and (2*b1*(1-R) + r2).valuation() >= m+1:
                # b0 = -1/ZZ(4) * r0 / (1-R**2) # DEBUG: was pi**(m + 1)
                # b0 = pi**(m+1)
                poss_init_pts.append([K(b0),K(a1),K(b1)])
    return poss_init_pts


def igusa_invariants_from_ramification(ramification):
    x = polygen(ramification[0].parent())
    pol = prod([(x-a) for a in ramification])
    return HyperellipticCurve(pol, check_squarefree=False)\
        .absolute_igusa_invariants_kohel()

def act(mtrx,z):
    """
    Compute the action of a 2x2 matrix on an element.

    If the base field is Qp, we first "normalize" mtrx to avoid 
    precision loss.
    """
    br = mtrx.base_ring()

    if br.is_subring(QQ):
        a, b, c, d = mtrx.list()
    else:
        pp = br.prime()
        min_val = min([o.valuation() for o in mtrx.list()])
        new_mtrx = pp**(-min_val) * mtrx
        a, b, c, d = new_mtrx.list()

    if z is Infinity:
        return Infinity if c == 0 else a / c
    try:
        ans = (a*z+b)/d if c == 0 else a/c + (b-a*d/c)/(c*z+d)
    except PrecisionError:
        return Infinity
    except TypeError:
        emb = z.parent().embedding_from_subfield
        a,b,c,d = emb(a), emb(b), emb(c), emb(d)
        try:
            ans = (a*z+b)/d if c == 0 else a/c + (b-a*d/c)/(c*z+d)
        except PrecisionError:
            return Infinity
    return ans


def fixed_points_to_gens(fixed_points):
    """
    g = genus

    CASE 1) fixed_points = [b0, a1,b1 ,..., a{g-1},b{g-1}] s.t.
               0 < |b0| < |a1| ≤ ... ≤ |b{g-1}| < 1.
    The function gives [s0,s1,...,s{g-1},sinf] such that
    1) Each has order 2.
    2) Fixed points of s0 are 0 and b0.
    3) Fixed points of s{i} are a{i} and b{i} for i = 1,2,...,g-1.
    4) sinf = Matrix([[1,-2],[0,-1]]), its fixed points are 1 and ∞.

    CASE 2) fixed_points = [a0,b0 , a1,b1 ,..., a{g},b{g}] s.t. 
    each entry is finite. The function gives [s0,s1,...,s{g}] such that
    1) Each has order 2.
    2) Fixed points of s{i} are a{i} and b{i} for i = 0,1,2,...,g.

    Note: The length of fixed_points in the first (resp. second) case is
    odd (resp. even). This is how we distingush.

    """
    K = fixed_points[0].parent()
    lth = ZZ(len(fixed_points))
    generators = []

    if lth % 2 == 1:
        if not (
            0 < K(fixed_points[0]).abs() <  K(fixed_points[1]).abs() and \
            all( K(fixed_points[i]).abs() <= K(fixed_points[i+1]).abs() for i in range(1, lth-1) ) and \
            K(fixed_points[-1]).abs() < 1):
            warnings.warn('Fixed points do not satisfy Kadziela`s condition')

        b0 = fixed_points[0]
        s0 = Matrix(K,[[b0,0],[2,-b0]])
        generators.append(s0)

        for i in range(1, QQ(lth + 1)/2):
            ai = fixed_points[2*i-1]
            bi = fixed_points[2*i]
            si = Matrix(K,[[ai+bi,-2*ai*bi],[2,-(ai+bi)]])
            generators.append(si)

        sinf = Matrix(K, [[1,-2],[0,-1]])
        generators.append(sinf)

    else:
        for i in range(QQ(lth)/2):
            ai = fixed_points[2*i]
            bi = fixed_points[2*i+1]
            si = Matrix(K,[[ai+bi,-2*ai*bi],[2,-(ai+bi)]])
            generators.append(si)
    return generators

def gens_to_fixed_points(gens):
    ans = []
    for g in gens:
        a, b, c, d = g.list()
        if c == 0:
            ans.extend([b / (d-a), Infinity])
        else:
            D = g.trace()**2 - 4*g.determinant()
            ans.extend([(a-d + o)/(2*c) for o in D.sqrt(all=True)])
    return tuple(ans)

def local_cyclotomic_hom(x):
    try:
        return ((x.norm()).unit_part()).log() / x.parent().degree()
    except AttributeError:
        print(x)
        assert x != 0
        return None

# The code we wrote together
def find_initial_points_old(rlist):
    p = rlist[0].parent().prime()
    genus = (ZZ(len(rlist)) + 1) / 2
    poss_init_pts = []
    for a1list in cartesian_product_iterator([srange(p) for _ in range(genus - 1)]):
        for b1list in cartesian_product_iterator([srange(p) for _ in range(genus - 1)]):
            if all(ai1 + bi1 != 0 for ai1, bi1 in zip(a1list, b1list)):
                alist = [ai1 * p for ai1 in a1list]
                blist = [bi1 * p for bi1 in b1list]
                Rlist = [(ai - bi) / (ai + bi) for ai, bi in zip(alist, blist)]
                Slist = [lambda z : (ai - bi) / (2*z - ai - bi) if 2*z - ai - bi != 0 else 0 for ai, bi in zip(alist, blist)]
                fac_list = [lambda z : ZZ(1) + r * s(z) for r, s in zip(Rlist, Slist)]
                f = lambda z : ZZ(-2) * z * prod(f(z) for f in fac_list)
                ablist = alist + blist
                if all(ri.is_equal_to(f(abi), 2) for ri, abi in zip(rlist[1:], ablist)):
                    poss_init_pts.append([p**2] + ablist)
    return poss_init_pts


def dij(data, i,j):
    r'''
    g = genus

    fixed_points = [a0,b0 , a1,b1 ,..., a{g-1},b{g-1} , a{g},b{g}] s.t.
    1) a0 = 0, a{g} = 1, b{g} = ∞.
    2) 0 < |b0| < |a1| ≤ ... ≤ |b{g-1}| < 1.

    i,j are in {0,1,...,g-1} such that i ≠ j.

    TESTS ::

    sage: pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela
    sage: X = MumfordCurve(pol, base=Qp(5,30))
    sage: X.initialize_groups(5)
    sage: X.dij(0,1)
    1/25
    sage: X.dij(1,0)
    1/5

    sage: pol = x*(x-1)*(x+180)*(x-295)*(x-650)
    sage: X.initialize_groups(5)
    sage: X.dij(0,1)
    1/25
    sage: X.dij(1,0)
    1/5

    '''

    K = data[0].parent()
    lth = ZZ(len(data))

    if not ( 
        0 < K(data[0]).abs() <  K(data[1]).abs() and \
        all( K(data[i]).abs() <= K(data[i+1]).abs() for i in range(1, lth-1) ) and \
        K(data[-1]).abs() < 1 ):
        raise ValueError('Fixed points do not satisfy Kadziela`s condition')

    b0 = data[0]

    if i == 0:
        ci = ri = b0/2
    else:
        ai = data[2*i-1]
        bi = data[2*i]
        ci = (ai+bi)/2
        ri = (ai-bi)/2

    if j == 0:
        cj = b0/2
    else:
        aj = data[2*j-1]
        bj = data[2*j]
        cj = (aj+bj)/2

    return K(ri).abs()/K(ci-cj).abs()

class MumfordCurve(SageObject):
    r'''
    TESTS ::

    sage: # Try a ramified base field
    sage: x = polygen(QQ)
    sage: pol = -3*x^6 + 26*x^4 + 10*x^3 - 55*x^2 - 18*x + 33
    sage: g = pol.change_ring(Qp(3,50)).factor()[3][0]
    sage: K.<a> = Qp(3,50).extension(g)
    sage: L.<b> = Qp(3,50).extension(g(x**2))
    sage: phi = K.hom([b**2])
    sage: good_igusa = HyperellipticCurve(pol).absolute_igusa_invariants_kohel()
    sage: rlist = [o for o, e in pol.change_ring(K).roots()]
    sage: for S0, sigma in cartesian_product_iterator([[S for S in subsets(rlist) if len(S) == 3], SymmetricGroup(3)]):
    ....:        S = sigma(S0)
    ....:        to_inf, to_zero, to_one = S
    ....:        Sc = [r for r in rlist if r not in S]
    ....:        assert(len(Sc) == 3)
    ....:        try:
    ....:            new_r = [frac_trans(o, to_inf, to_zero, to_one) for o in Sc]
    ....:            newpol, iso = find_good_model(pol, to_inf, to_zero, to_one)
    ....:        except(NotImplementedError):
    ....:            print('OOps')
    ....:            continue
    ....:        print('!!!!')
    ....:        assert newpol == x*(x-1)*prod(x - o for o in new_r)
    ....:        ig = HyperellipticCurve(newpol).absolute_igusa_invariants_kohel()
    ....:        # print([(u - v).valuation() for u, v in zip(good_igusa,ig)])
    ....:        try:
    ....:            X = MumfordCurve(newpol, base = K, embedding=phi)
    ....:            break
    ....:        except AssertionError as e:
    ....:            continue
    OOps
    OOps
    !!!!
    '''
    def __init__(self, pol, base = None, initial_fixed_points = None, embedding=None, **kwds):
        if isinstance(pol, list):
            K = base if base is not None else pol[0].parent()
            ans = [K(o) for o in pol]
            x = K['x'].gen()
            pol = x*(x-1)*prod(ans)
        else:
            ans = None
        # TODO: check that pol defines a Mumford Curve
        if base is None:
            K = pol.parent().base_ring()
        else:
            K = base
            pol = K['x'](pol)

        if embedding is None:
            if hasattr(K, 'ramification_degree'):
                assert K.ramification_degree() == 1
            self.Omega = Qq(K.prime()**2, K.precision_cap(), names='b') ## TODO: generalize to K different from Qp
            self.emb = K.hom([self.Omega(K.gen())])
        else:
            if embedding.domain() is not K:
                raise ValueError(f'The domain of the embedding should be K (= {K})')
            def coerce_Omega(x):
                try:
                    return self.emb(x)
                except TypeError:
                    return x
            self.Omega = coerce_Omega
            KK = embedding.codomain()
            KK.embedding_from_subfield = embedding
            self.emb = embedding

        assert pol(0) == pol(1) == 0

        if ans is None:
            badroots = [r for r,_ in pol.roots(K) if r not in [0,1]]
            ans = sorted(badroots, key = lambda x : K(x).abs())

        assert 0 < K(ans[0]).abs() < K(ans[1]).abs(), '1'
        assert all( K(ans[i]).abs() <= K(ans[i+1]).abs() for i in range(1, ZZ(len(ans))-1) ), '2'
        assert K(ans[-1]).abs() < 1, '3'
        self._base_field = K
        self._roots = tuple([K(o) for o in ans])
        self._max_prec = min(K.precision_cap(), min((o.precision_absolute() for o in self._roots)))
        self._polynomial = {(K(0)._cache_key(),K(1)._cache_key()) : (pol, self._max_prec)}
        fixed_points_file = kwds.pop('fixed_points_file', None)
        if fixed_points_file is not None:
            self._fixed_points = deepcopy(load(fixed_points_file))
        else:
            if initial_fixed_points is None:
                if len(self._roots) != 3:
                    raise NotImplementedError("Can't find initial fixed points for genus != 2")
                fixed_points_index = kwds.pop('fixed_points_index',0)
                initial_fixed_points = tuple([K(o) for o in find_initial_points(self._roots)[fixed_points_index]])
            else:
                initial_fixed_points = tuple([K(o) for o in initial_fixed_points])
            fixed_points_prec = 1 + initial_fixed_points[1].valuation()
            verbose(f'{fixed_points_prec = }')
            self._fixed_points = (1 + fixed_points_prec) * [ initial_fixed_points ]

    def save_fixed_points(self, name):
        save(self._fixed_points, name)

    def good_a(self):
        """
        1) LL is the unramified extension of K = Qp of degree 2,
        2) a is the generator of LL

        Then
        1) a is an ordinary points,
        3) ∞ is not in Γa

        """
        return 1 + self.emb.codomain().gen()

    def max_prec(self):
        return self._max_prec

    def base_field(self):
        return self._base_field

    def roots(self):
        return self._roots

    def lift_x(self, x, prec=None, **kwargs):
        r'''
        Lifts x to a point on the curve, to the given precision.
        Is no precision s given, lifts to the maximal precision.
        '''
        if prec is None:
            prec = self.max_prec()
        return (x, self.polynomial(prec, **kwargs)(x).sqrt())

    def _improve(self):
        """
        Digit by digit improvement as in Kadziela's algorithm.
        TODO: Add stopping condition. Here and/or in theta?
        """
        t = len(self._fixed_points) # precision
        verbose(f'Kadziela, prec = {t}')
        K = self.base_field()
        fixed_points = [o.lift_to_precision(K.precision_cap()) for o in self._fixed_points[-1]]
        K = self.base_field()
        pp = K.uniformizer()
        residues = [o.lift_to_precision(K.precision_cap()) for o in K.residue_system()]
        for vec in tqdm(cartesian_product_iterator([residues for _ in fixed_points])):
            new_fixed_points = [o + pp**(t-1) * eps + pp**t * i for o, eps, i in zip(fixed_points, vec, NN)]
            generators = fixed_points_to_gens(new_fixed_points)
            s1 = generators[1]
            Gamma = DiscontinuousGroup(generators, 'Gamma') # DEBUG
            Gamma.emb = K.hom([K.gen()])
            Gamma.Omega = self.base_field()
            try:
                # test = all(Gamma.theta(x, t-1,s=s1).is_equal_to(r, t) for x, r in zip(new_fixed_points, self.roots()))
                test = all(Gamma.theta(x, t-1).is_equal_to(r, t) for x, r in zip(new_fixed_points, self.roots()))
            except PrecisionError:
                test = False
            if test:
                return new_fixed_points
        raise RuntimeError('Could not lift to precision %s'%t)

    # m denotes the target precision, -1 means available one
    def fixed_points(self, m=-1):
        while len(self._fixed_points) < m + 1:
            self._fixed_points.append(self._improve())
        return self._fixed_points[m]

    def dij(self, i,j, m=-1):
        r'''
        g = genus

        fixed_points = [a0,b0 , a1,b1 ,..., a{g-1},b{g-1} , a{g},b{g}] s.t.
        1) a0 = 0, a{g} = 1, b{g} = ∞.
        2) 0 < |b0| < |a1| ≤ ... ≤ |b{g-1}| < 1.

        i,j are in {0,1,...,g-1} such that i ≠ j.

        TESTS ::

        sage: pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela
        sage: X = MumfordCurve(pol, base=Qp(5,30))
        sage: X.initialize_groups(5)
        sage: X.dij(0,1)
        1/25
        sage: X.dij(1,0)
        1/5

        sage: pol = x*(x-1)*(x+180)*(x-295)*(x-650)
        sage: X.initialize_groups(5)
        sage: X.dij(0,1)
        1/25
        sage: X.dij(1,0)
        1/5

        '''
        return dij(self.fixed_points(m), i, j)

    def generators(self, m=-1):
        return fixed_points_to_gens(self.fixed_points(m))

    def initialize_groups(self, m=-1):
        gens = self.generators(m)
        self.Gamma = DiscontinuousGroup(gens, 'Gamma')
        self.Gamma.emb = self.emb
        self.Gamma.Omega = self.Omega
        s1 = gens[1]
        gens_W = [gj * s1 for j, gj in enumerate(gens) if j != 1]
        self.W = DiscontinuousGroup(gens_W, 'W')
        self.W.emb = self.emb
        self.W.Omega = self.Omega

    @cached_method
    def genus(self):
        return ZZ((len(self._fixed_points[0])+3)//2) - 1

    def cocycle(self, g, z, m, a=ZZ(0), b=ZZ(1)): # Answer shouldn't depend on z
        generators = self.generators(m)
        s1 = generators[1]
        F = lambda o : self.W.theta(o, m, a, b, s=s1)
        return F(act(g,z)) / F(z)

    def check_cocycle_invariance(self, z = None, a = 0, b = 1):
        r'''

        TESTS ::

        sage: X = MumfordCurve(x*(x-1)*(x+5)*(x-125)*(x-195), Qp(5, 20))
        sage: X.initialize_groups(10)
        sage: X.check_cocycle_invariance()
        The following should all be "large" valuations:
        [11, 12, 12]

        '''
        gens = self.generators()
        if z is None:
            K = self.base_field()
            z = 7 * self.good_a() - 2
        print('The following should all be "large" valuations:')
        print([(self.cocycle(s, z, 10, a, b) - 1).valuation() for s in gens])

    def F_fc(self, z, m, a, b, **kwargs):
        """
        TO DO: MODIFY the explaination

        g = genus

        fixed_points = [a0,b0,a1,b1,...,a{g},b{g}], where ai,bj do NOT belong to Γ∞.
        a,b in Ω such that 
        1) Γ-orbits of a,b,a0,b0,...,a{g},b{g},∞ are all disjoint,
        2) a and b are close enough.

        The following functions compute F, H and c (Marius' notation) respectively, s.t. 
        1) H^2 = c * prod_{i=0}^{g} (x - F(ai))*(x - F(bi)),
        2) X = Ω/W is parametrized by: Ω → X = Ω/W, z ↦ (F(z),H(z)).

        Modified functions: formulas for the case ∞ is a ramification point

        """
        generators = self.generators(m)
        fixed_points = self.fixed_points(m)
        sz = act(generators[0], z)
        ans = self.W.theta(z, m, a, b, s=generators[0], **kwargs) #self.Gamma.theta(z, m, a, b, **kwargs) # TODO: FIXME!
        if ans is Infinity:
            return ans
        else:
            return ans.add_bigoh(m)

    def u_function(self, z, alpha, m, a, max_length=-1):
        """
        g = genus

        W = <γ1,...,γ{g}>, a is an element of Ω (result is indep't of the choice of a),
        α is an element of W.
        This function computes u_α(z).
        """
        return self.W.theta(z, m, a, act(alpha, a), max_length=max_length) # u_alpha


    def H_fc(self, z, m, a, max_length=-1):
        generators = self.Gamma.generators()
        fixed_points = [0] + self.fixed_points()
        g = self.genus()
        ag = ZZ(1)
        bg = Infinity
        Wgens = self.W.generators()
        u = self.u_function(z, prod(Wgens), m, a, max_length)
        G = self.W.theta(z, m, bg, ag, max_length=max_length)
        for i in range(g):
            ai = fixed_points[2*i]
            bi = fixed_points[2*i+1]
            Gi_first = self.W.theta(z, m, ai, ag, max_length=max_length)
            Gi_second = self.W.theta(z, m, bi, ag, max_length=max_length)
            G *= Gi_first * Gi_second
        return (u * G).add_bigoh(m)

    def c_factor(self, m, a, b, w):
        K = a.parent()
        if not hasattr(K,'prime'):
            K = b.parent()
        assert hasattr(K,'prime')
        z = 7 * self.good_a() - 2 # DEBUG
        num = self.W.theta(z, m, a, b)
        den = self.W.theta(act(w, z), m, a, b)
        return (num/den).add_bigoh(m)

    def polynomial(self, m, a=ZZ(0), b=ZZ(1), **kwargs):
        K = self.Omega
        try:
            pol, prec = self._polynomial[((K(0)+a)._cache_key(),(K(0)+b)._cache_key())]
            if prec < m:
                raise KeyError
        except KeyError:
            fixed_points = [K(0)] + self.fixed_points()
            x = polygen(self.emb.codomain())
            pol = (x-ZZ(1)) * prod((x - self.F_fc(fp, m, a, b, **kwargs)) for fp in fixed_points)
            self._polynomial[((K(0)+a)._cache_key(),(K(0)+b)._cache_key())] = (pol, m)
        return pol

    @cached_method
    def scaling_factor(self, m, a=ZZ(0), b=ZZ(1), z=None, max_length=-1):
        '''
        Returns c such that H^2 = c f(F)
        Note: All H, f and F depend on (a,b).
        '''
        verbose(f'{a = } {b = }')
        if z is None:
            z = 21313551 * self.good_a() - 12343 # DEBUG
        Ffc = self.Omega(self.F_fc(z, m, a, b, max_length=max_length))
        ans = self.H_fc(z, m, 0, max_length=max_length)**2 / self.polynomial(m,a,b).map_coefficients(self.Omega)(Ffc)
        return ans.add_bigoh(m)

    def _initial_lift_Omega(self, x, a=0, b=1, **kwargs):
        m = ZZ(kwargs.pop('m',None))
        max_length = kwargs.get('max_length', -1)
        valuation_range = kwargs.pop('valuation_range',[0])
        pol = self.polynomial(m, a, b, **kwargs).map_coefficients(self.Omega)
        s1 = self.Gamma.generators()[1]
        x = self.Omega(x)
        L = x.parent()
        pi = L.uniformizer()
        print(f'{L = }, {pi = }')
        ans_list = []
        zlist = []
        for i in valuation_range:
            for z00, z01 in cartesian_product_iterator(2*[L.residue_system()]):
                z0 = z00.lift_to_precision(self._max_prec) + pi * z01.lift_to_precision(self._max_prec)
                # print(f'{z0 = }')
                zlist.append(pi**(x.valuation()+i) * z0)
        # zlist = list(set(zlist))
        for z in zlist:
                # z += pi**2 + pi**3 + pi**4 + pi**5 + pi**6 + pi**7
                print(f'Trying with {z = }')
                try:
                    num0 = self.F_fc(z, m, a, b, max_length=max_length)
                    num = num0 - num0.parent()(x)
                    den = self.W.theta_derivative((z,sz), m, a, b, max_length=max_length)
                except (ZeroDivisionError, PrecisionError):
                    continue
                # Check Hensel condition
                # if num.abs() >= num.parent()(z).abs() * den.abs():
                #     continue
                if num.parent()(z).abs() != (z - num/den).abs():
                    continue
                if num.abs() < den.abs()**2: # DEBUG
                    verbose('Found lift: %s'%z)
                    verbose(f' {num0 = } {num0.abs() = }')
                    verbose(f' {num = } {num.abs() = }')
                    verbose(f' {den = } {den.abs()**2 = }')
                    ans_list.append(z)
        if len(ans_list) == 0:
            raise RuntimeError('Could not find initial lift')
        else:
            print('FOUND %s LIFTS'%len(ans_list))
            print('-----------')
            return ans_list

    def lift_to_Omega(self, xy, m, a=0, b=1, **kwargs):
        max_length = kwargs.get('max_length',-1)
        initial_lift = kwargs.pop('initial_lift', None)
        FF = self.emb.codomain().residue_field()
        if FF.degree() > 2:
            raise NotImplementedError
        if FF.degree() == 1:
            FF2 = FiniteField(FF.characteristic()**2, 't')
        else:
            FF2 = FF
        verbose(f'{a = } {b = }')
        verbose(f'{xy = }')
        x, y = self.Omega(xy[0]), self.Omega(xy[1])
        # We use Hensel lifting
        pol = self.polynomial(m, a, b).map_coefficients(self.Omega)
        px = pol(x)
        if px == 0 or x in [ZZ(0), ZZ(1)]: # Lifting of a Weierstrass point
            if x == 0:
                return self.Omega(0)
            elif x == 1:
                return Infinity
            else:
                i = next(i for i, o in enumerate(self._roots) if x == o)
                return self.fixed_points(m)[i].add_bigoh(m)

        if initial_lift is None:
            kwargs['m'] = m
            z = self.Omega(self._initial_lift_Omega(x,a,b,**kwargs)[0])
        else:
            z = self.Omega(initial_lift)

        s1 = self.generators(m)[1]
        while True:
            verbose(f'{z = }')
            num = self.Omega(self.F_fc(z, m, a, b, max_length=max_length, s=s1)) - x
            verbose(f'{num = }')
            if num == ZZ(0):
                break
            den = self.W.theta_derivative(z, m, a, b, max_length=max_length, s=s1)
            verbose(f'{den = }')
            z = z - num/den
        if y is None:
            return z
        if not (y**2 - px).is_equal_to(self.Omega(0), m):
            warnings.warn('(x,y) should be a point on the curve') # DEBUG
            # raise ValueError('(x,y) should be a point on the curve') # DEBUG
        Hz0 = self.H_fc(z, 5, 0, max_length=max_length) # DEBUG the 5
        cc = FF2(FF(self.Omega(self.scaling_factor(m, a, b, max_length=max_length))))
        Hz = FF2(FF(Hz0)) / cc.sqrt()
        y = FF2(FF(self.Omega(y)))
        if Hz == y:
            ans = z
        else:
            assert Hz == -y
            sg = self.Gamma.generators()[-1]
            ans = act(sg,z)
        return ans



    @cached_method
    def periods(self, m, test=None):
        Wgens = self.W.generators()
        g = self.genus()
        if test is not None:
            t1, t2 = test
        else:
            t1, t2 = 3, -2
        a = t1 * self.good_a() + t2
        return [[self.c_factor(m, a, act(wi, a), wj) for wi in Wgens] for wj in Wgens]


    def half_period_matrix(self,m):
        lambdas = self.periods(m)
        # if this doesn't work, need to take the compositum of the fields.
        return Matrix([[l.sqrt() for l in li] for li in lambdas])

    def height_list(self, Dlist, Elist, m, rho, m_periods=None, **kwargs):
        ans = 0
        i = 0
        total = len(Dlist)*len(Elist)
        for D, cD in Dlist:
            for E, cE in Elist:
                i += 1
                verbose(f'{i = } / {total}')
                ans += cD * cE * self.height(D, E, m, rho, m_periods, **kwargs)
        return ans

    def height(self, D, E, m, rho, m_periods=None, **kwargs):
        r'''

        TESTS ::

        sage: pol = x*(x-1)*(x+5)*(x-125)*(x-195)
        sage: X = MumfordCurve(pol, Qp(5, 30))
        sage: m = 10
        sage: X.initialize_groups(m)

        sage: # First test
        sage: D = [X.lift_x(7,m), X.lift_x(12,m)]
        sage: E = [X.lift_x(-3,m), X.lift_x(-18,m)]
        sage: ht1 = X.height(D, E, m, local_cyclotomic_hom)
        sage: ht2 = X.height(E, D, m, local_cyclotomic_hom)
        sage: assert ht1 == ht2
        sage: ht1
        3*5 + 2*5^2 + 4*5^3 + O(5^4)

        sage: # Second test
        sage: E = [(1,0), (0,0)]
        sage: X.lift_to_Omega((-5, 0), m)
        3*5 + 3*5^3 + 2*5^4 + 3*5^5 + 5^6 + 5^7 + 2*5^8 + 5^9 + O(5^10)
        sage: X.height(D, E, m, local_cyclotomic_hom)
        2*5 + 5^2 + 3*5^3 + O(5^4)
        sage: X.height(E, D, m, local_cyclotomic_hom)
        2*5 + 5^2 + 3*5^3 + O(5^4)

        sage: # Third test
        sage: pol = x*(x-1)*(x+5)*(x-125)*(x-195)
        sage: X = MumfordCurve(pol, base=Qq(5**2, 30, names='b'))
        sage: X.initialize_groups(7)
        sage: D = [X.lift_x(7), X.lift_x(10)]
        sage: E = [X.lift_x(4), X.lift_x(-3)]
        sage: X.height(D, E, 7, local_cyclotomic_hom)
        2*5^2 + O(5^3)
        sage: X.height(E, D, 7, local_cyclotomic_hom)
        2*5^2 + O(5^3)

        sage: # Fourth test
        sage: pol = x*(x-1)*(x-5)*(x-125)*(x-195)
        sage: K = Qp(5,30)
        sage: ifps = find_initial_points([K(125),K(195),K(5)])
        sage: X0 = MumfordCurve(pol, Qp(5, 30), initial_fixed_points=ifps[0])
        sage: X1 = MumfordCurve(pol, Qp(5, 30), initial_fixed_points=ifps[1])
        sage: m = 10
        sage: X0.initialize_groups(m)
        sage: X1.initialize_groups(m)
        sage: D0 = [X0.lift_x(7), X0.lift_x(12)]
        sage: E0 = [X0.lift_x(-3), X0.lift_x(-18)]
        sage: X0.height(D0, E0, m, local_cyclotomic_hom)
        3*5 + 2*5^2 + 4*5^3 + O(5^4)

        sage: D1 = [X1.lift_x(7), X1.lift_x(12)]
        sage: E1 = [X1.lift_x(-3), X1.lift_x(-18)]
        sage: X1.height(D1, E1, m, local_cyclotomic_hom)
        3*5 + 2*5^2 + 4*5^3 + O(5^4)

        sage: # First test with base change
        sage: m = 10
        sage: pol = x*(x-1)*(x+5)*(x-125)*(x-195)
        sage: K.<a> = Qp(5,30).extension(x^2 - 5)
        sage: Y = MumfordCurve(pol, base=K, embedding=K.hom([K.gen()]))
        sage: Y.initialize_groups(2*m)
        sage: D = [Y.lift_x(7,2*m), Y.lift_x(12,2*m)]
        sage: E = [Y.lift_x(-3,2*m), Y.lift_x(-18,2*m)]
        sage: ht1 = Y.height(D, E, 2*m, local_cyclotomic_hom)
        sage: ht2 = Y.height(E, D, 2*m, local_cyclotomic_hom)
        sage: assert ht1 == ht2
        sage: ht1
        3*5 + 2*5^2 + 4*5^3 + O(5^4)
        '''
        g = self.genus()
        if m_periods is None:
            m_periods = m
        lambdas = self.periods(m_periods)
        # P = self.half_period_matrix(m_periods)
        mat = Matrix(g, g, lambdas).apply_map(lambda x : rho(x) / 2)
        print(f'{(mat.determinant()).valuation() = }')
        assert (mat.determinant()).valuation() < m  # Lambda-invertible
        K = self.base_field()

        d, e = D
        x, y = E
        d_lift = self.lift_to_Omega(d, m, **kwargs)
        e_lift = self.lift_to_Omega(e, m, **kwargs)
        x_lift = self.lift_to_Omega(x, m, **kwargs)
        y_lift = self.lift_to_Omega(y, m, **kwargs)

        num = self.W.theta(x_lift, m, d_lift, e_lift, base_field=K)
        den = self.W.theta(y_lift, m, d_lift, e_lift, base_field=K)
        first_term = rho(num/den)

        # M = mat**(-1)
        Wgens = self.W.generators()
        mat_adj = mat.adjugate()
        chis = (Matrix([rho(self.c_factor(m, x_lift, y_lift, gen)) for gen in Wgens])*mat_adj).list()
        # print([rho(self.c_factor(m, d_lift, e_lift, Wgens[i])) for i in range(g)])
        # print([chis[i] for i in range(g)])
        second_term = sum([chis[i]*rho(self.c_factor(m, d_lift, e_lift, Wgens[i])) for i in range(g)]) # / mat.determinant()
        print(f'{mat = }')
        print(f'{mat_adj = }')
        print(f'{second_term = }')
        second_term /= mat.determinant()
        print(f'{second_term = }')

        # sanity check: test Werner, Theorem 3.2
        for j in range(g):
            rhs = 2 * rho(self.c_factor(m, x_lift, y_lift, Wgens[j])) * mat.determinant()
            # The factor 2 is not in Werner
            lhs = sum([chis[i]*rho(lambdas[j][i]) for i in range(g)])
            if lhs != rhs:
                print(25 * '*')
                print('Warning! Werner Theorem 3.2 not satisfied...')
                print(f'{lhs = }')
                print(f'{rhs = }')
                print(25 * '*')

        verbose(f'{first_term = }')
        verbose(f'{second_term = }')
        return first_term + second_term


class DiscontinuousGroup(SageObject):
    def __init__(self, generators, typ):
        self._generators = generators
        if typ not in ['Gamma', 'W']:
            raise ValueError('typ should be "Gamma" or "W"')
        self.typ = typ
        if typ == 'Gamma':
            # Check generators are order two
            if not all(((g**2).is_scalar() for g in self._generators)):
                raise ValueError("Matrices don't look of order two. Valuations: %s"%[o.valuation() for o in (g - g[0,0]).list()])
            def enumerate_group_elements(length):
                V = self.generators()
                if length == 0:
                    yield [], V[0].parent()(1)
                elif length == 1:
                    for i, v in enumerate(V):
                        yield [i], v
                else:
                    for wd, g in enumerate_group_elements(length - 1):
                        for i, v in enumerate(V):
                            if i != wd[-1]:
                                yield wd + [i], g * v
        else:
            def enumerate_group_elements(length):
                V = self.generators()
                Vinv = self.inverse_generators()
                if length == 0:
                    yield [], V[0].parent()(1)
                elif length == 1:
                    for i, (v, vinv) in enumerate(zip(V, Vinv)):
                        yield [i + 1], v
                        yield [-i - 1], vinv
                else:
                    for wd, g in enumerate_group_elements(length - 1):
                        for i, (v, vinv) in enumerate(zip(V,Vinv)):
                            if wd[-1] != -(i + 1):
                                yield wd + [i + 1], g * v
                            if wd[-1] != i + 1:
                                yield wd + [-i - 1], g * vinv
        self.enumerate_group_elements = enumerate_group_elements

    def all_elements_up_to_length(self, N):
        return chain(*[self.enumerate_group_elements(i) for i in range(N+1)])

    def generators(self):
        return self._generators

    @cached_method
    def inverse_generators(self):
        return [v**-1 for v in self.generators()]

    def theta(self, z, m, a=ZZ(0), b=ZZ(1), **kwargs):
        r'''
        g = genus

        CASE 1) fixed_points = [b0, a1,b1 ,..., a{g-1},b{g-1}] s.t.
                   0 < |b0| < |a1| ≤ ... ≤ |b{g-1}| < 1.
        The function gives [s0,s1,...,s{g-1},sinf] such that
        1) Each has order 2.
        2) Fixed points of s0 are 0 and b0.
        3) Fixed points of s{i} are a{i} and b{i} for i = 1,2,...,g-1.
        4) sinf = Matrix([[1,-2],[0,-1]]), its fixed points are 1 and ∞.

        CASE 2) fixed_points = [a0,b0 , a1,b1 ,..., a{g},b{g}] s.t. 
        each entry is finite. The function gives [s0,s1,...,s{g}] such that
        1) Each has order 2.
        2) Fixed points of s{i} are a{i} and b{i} for i = 0,1,2,...,g.

        Note: The length of fixed_points in the first (resp. second) case is
        odd (resp. even). This is how we distingush.

        TESTS ::

        sage: pol = x*(x-1)*(x+5)*(x-125)*(x-195) # Modified sign from Kadziela
        sage: X = MumfordCurve(pol, Qp(5, 30))
        sage: X.initialize_groups(15) # long
        sage: s1 = X.generators()[1]
        sage: theta = X.W.theta
        sage: fpoints = X.fixed_points()
        sage: for fp, root in zip(fpoints, X.roots()):
        ....:     assert theta((fp, act(s1, fp)), 14).is_equal_to(root, 14)
        sage: theta((fpoints[0], act(s1, fpoints[0]), 14).is_equal_to(5^3, 14)
        True

        sage: ram1 = [0, 1] + [theta((z, act(s1,z)), 15) for z in fpoints]
        sage: ig1 = igusa_invariants_from_ramification(ram1)
        sage: ig1[0] == 3*5^-8 + 5^-7 + 5^-6 + 2*5^-4 + 3*5^-3 + 5^-2 + 5^-1 + 2 + 2*5 + 2*5^2 + 3*5^3 + 3*5^4 + O(5^5)
        True

        sage: ram2 = [theta((z, act(s1,z)), 15,0,-5) for z in [0, 1] + fpoints]
        sage: ig2 = igusa_invariants_from_ramification(ram2+[1])
        sage: ig1 == ig2
        True

        sage: LL = Qq(5**4, 30, names='a')
        sage: a = LL.gen()
        sage: b = a**2
        sage: ram3 = [theta((z, act(s1, z)), 15, a, b) for z in [0, 1] + fpoints]
        sage: ig3 = igusa_invariants_from_ramification(ram3+[1])
        sage: ig1 == ig3
        True
        '''
        # print('Theta, m = %s'%m)
        max_length = kwargs.get('max_length', -1)
        base_field = kwargs.get('base_field', None)
        try:
            z = self.Omega(z)
        except ValueError:
            try:
                z = z.change_ring(self.Omega(1).parent())
            except ValueError:
                pass
        if z is Infinity:
            if self.Omega is None:
                return 1
            else:
                return self.Omega(1)

        alist = [a]
        blist = [b]
        s = kwargs.get('s', None)
        if s is not None:
            alist.append(act(s, a))
            blist.append(act(s, b))

        K = self.emb.codomain()
        pi = K.uniformizer()
        num = K(1)
        den = K(1)
        can_stop = False
        for i in NN:
            new_num = K(1)
            new_den = K(1)
            if i >= 3 and max_length == -1:
                can_stop = True
            for _, g in self.enumerate_group_elements(i):
                galist = [act(g,a) for a in alist]
                tmp1 = prod(K(1) if  ga is Infinity else z - self.Omega(ga) for ga in galist)
                gblist = [act(g,b) for b in blist]
                tmp2 = prod(K(1) if gb is Infinity else z - self.Omega(gb) for gb in gblist)
                new_num *= tmp1
                new_den *= tmp2
                try:
                    val = (tmp1/tmp2 - K(1)).valuation()
                except (ZeroDivisionError, PrecisionError):
                    return Infinity
                if val < m - tmp1.valuation():
                    can_stop = False
            num *= new_num
            den *= new_den
            if can_stop or i == max_length:
                break
        ans = num / den
        return ans

    def theta_derivative(self, z, m, a, b, **kwargs):
        max_length = kwargs.get('max_length', -1)
        base_field = kwargs.get('base_field', None)
        z = self.Omega(z)
        num = self.Omega(1)
        den = self.Omega(1)
        alist = [a]
        blist = [b]
        s = kwargs.get('s', None)
        if s is not None:
            alist.append(act(s, a))
            blist.append(act(s, b))

        second_term = self.Omega(0)
        old_ans = self.Omega(1)
        val = 0
        for i in NN:
            # verbose(f'{i = }')
            for _, g in self.enumerate_group_elements(i):
                galist = [self.Omega(act(g, a)) for a in alist]
                gblist = [self.Omega(act(g, b)) for b in blist]
                new_num = prod((z - ga for ga in galist), self.Omega(1))
                new_den = prod((z - gb for gb in gblist), self.Omega(1))
                num *= new_num
                den *= new_den
                new_second_term = (ga - gb) / self.Omega(new_num * new_den)
                second_term += new_second_term
            new_ans = (num / den) * second_term
            can_stop = (i > 0 and val >= (new_ans / old_ans -1).valuation())
            if i == max_length or (max_length == -1 and can_stop):
                break
            old_ans = new_ans
            val = (new_ans / old_ans -1).valuation()
        return new_ans.add_bigoh(val+new_ans.valuation())


