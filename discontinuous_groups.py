from sage.rings.padics.precision_error import PrecisionError
from sage.rings.integer_ring import Z as ZZ
from sage.matrix.constructor import Matrix
from sage.combinat.subset import powerset as subsets
from sage.groups.perm_gps.permgroup_named import SymmetricGroup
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
try:
    from tqdm import tqdm
except ModuleNotFoundError:
    tqdm = lambda x,**kwargs : x
from random import choice
from darmonpoints.divisors import *
from darmonpoints.schottky import *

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
sage: genlist0 = X0.generators()
sage: genlist1 = X1.generators()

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
    if to_inf == Infinity:
        A = 1 / (to_one - to_zero)
        B = -A * to_zero
        return A*z + B
    else:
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
        raise NotImplementedError('Polynomial should have a square leading coefficient')
    monic_ans = e2 * Fm
    assert monic_ans.leading_coefficient() == 1
    iso = lambda xieta : ((aa*xieta[0] + bb)/(denom := (cc*xieta[0] + dd)), (e * xieta[1]) / denom**3)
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
    if x == 0:
        raise ValueError('x (=%s) should not be zero'%x)
    try:
        return ((x.norm()).unit_part()).log() / x.parent().degree()
    except AttributeError:
        print(f'{x = }')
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

def minus(D):
    return D.apply_map(lambda x : (x[0], -x[1]))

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
            if K.degree() == 1:
                self.Omega = Qq(K.prime()**2, K.precision_cap(), names='b') ## TODO: generalize to K different from Qp
                self.emb = K.hom([self.Omega(K.gen())])
            elif K.degree() == 2:
                self.Omega = K
                self.emb = K.hom([K.gen()])
            else:
                raise NotImplementedError('Specify embedding')
        else:
            if embedding.domain() is not K:
                raise ValueError(f'The domain of the embedding should be K (= {K})')
            self.emb = embedding
            def coerce_Omega(x):
                try:
                    if x.parent() is self.emb.codomain():
                        return x
                    return self.emb(x)
                except TypeError:
                    return x
                except AttributeError:
                    return self.emb(x)
            self.Omega = coerce_Omega
            KK = embedding.codomain()
            KK.embedding_from_subfield = embedding


        assert pol(0) == pol(1) == 0

        if ans is None:
            badroots = [r for r,_ in pol.roots(K) if r not in [0,1]]
            ans = sorted(badroots, key = lambda x : K(x).abs())

        c1 = 0 < K(ans[0]).abs() < K(ans[1]).abs()
        c2 = all( K(ans[i]).abs() <= K(ans[i+1]).abs() for i in range(1, ZZ(len(ans))-1) )
        c3 = K(ans[-1]).abs() < 1
        if not (c1 and c2 and c3):
            raise ValueError('Polynomial has roots in wrong position')
        self._base_field = K
        self._roots = tuple([K(o) for o in ans])
        self._max_prec = min(K.precision_cap(), min((o.precision_absolute() for o in self._roots)))
        self._polynomial = {(K(0)._cache_key(),K(1)._cache_key()) : (pol, self._max_prec)}
        fixed_points_file = kwds.pop('fixed_points_file', None)
        if fixed_points_file is not None:
            try:
                self._fixed_points, self.gens_W = load(fixed_points_file)
                for i in range(len(self._fixed_points)):
                    self._fixed_points[i] = [K(o) for o in self._fixed_points[i]]
                self.W = SchottkyGroup(K, self.gens_W, keep_generators=False)
                return
            except FileNotFoundError: pass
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
        save((self._fixed_points, self.gens_W), name)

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

    def _improve(self, aggressive=True):
        """
        Digit by digit improvement as in Kadziela's algorithm.
        TODO: Add stopping condition. Here and/or in theta?
        """
        t = len(self._fixed_points) # precision
        verbose(f'Kadziela, prec = {t}')
        K = self.base_field()
        emb = self.emb
        fixed_points = [o.lift_to_precision(K.precision_cap()) for o in self._fixed_points[-1]]
        genus = ZZ((len(fixed_points)+3)//2) - 1
        K = self.base_field()
        pp = K.uniformizer()
        residues = [o.lift_to_precision(K.precision_cap()) for o in K.residue_system()]
        for vec in tqdm(cartesian_product_iterator([residues for _ in fixed_points]), desc=f'prec={t:02}'):
            new_fixed_points = [o + pp**(t-1) * eps + pp**t * i for o, eps, i in zip(fixed_points, vec, NN)]
            generators = fixed_points_to_gens(new_fixed_points)
            sg = generators[-1]
            sg0 = act(sg, 0)
            sg1 = act(sg, 1)
            gens_W = [si * sg for si in generators[:-1]]
            if aggressive:
                balls = self.W.balls
                transf = self.W._transformation
                parameters = None
                gens_W = [wd(gens_W) for wd in transf]
            else:
                balls = None
                transf = None
                parameters = None
                gens_W = gens_W
            self.W = SchottkyGroup(K, gens_W, balls=balls, keep_generators=False, transformation=transf, parameters=parameters, check=False)
            try:
                if t < 7: # DEBUG
                    Th = lambda z : self.W.theta_naive(t,a=0,b=1,z=z,max_length=t) * self.W.theta_naive(t-1, a=sg0, b=sg1, z=z,max_length=t)
                else:
                    try:
                        Th = self.W.theta(t, a=0,b=1,s=sg, improve=True)
                        print('.')
                    except (AssertionError, RuntimeError):
                        Th = lambda z : self.W.theta_naive(t,a=0,b=1,z=z,max_length=t) * self.W.theta_naive(t-1, a=sg0, b=sg1, z=z,max_length=t)
            except PrecisionError:
                continue
            try:
                test = all(Th(x).is_equal_to(r, t) for x, r in zip(new_fixed_points, self.roots()))
            except (PrecisionError,ZeroDivisionError):
                test = False
            if test:
                self.gens_W = deepcopy([si * sg for si in generators[:-1]])
                self.W.emb = K.hom([K.gen()])
                self.W.Omega = self.base_field()
                return new_fixed_points
        raise RuntimeError('Could not lift to precision %s'%t)

    # m denotes the target precision, -1 means available one
    def fixed_points(self, m=-1):
        while len(self._fixed_points) < m + 1:
            try:
                ans = self._improve(aggressive=True)
            except (AttributeError, RuntimeError) as e:
                verbose(e)
                ans = self._improve(aggressive=False)
            self._fixed_points.append(ans)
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
        generators = self.generators(m)

    @cached_method
    def genus(self):
        return ZZ((len(self._fixed_points[0])+3)//2) - 1

    def F_fc(self, z, m, a, b, **kwargs):
        """
        TO DO: MODIFY the explanation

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
        ans = self.W.theta(m, a, b, z=z, s=generators[-1], **kwargs)
        if ans is Infinity:
            return ans
        else:
            return ans.add_bigoh(m)

    def H_fc(self, z, m, **kwargs):
        G = self.W.theta_naive(m, a=Infinity, b=ZZ(1), z=z)
        return G * self.H_fc0(z,m)

    def H_fc0(self, z, m):
        K = self.W.base_ring()
        DK = Divisors(K)
        Wgens = self.gens_W
        u = prod(self.W.u_function(gamma, m, z=z) for gamma in Wgens)
        fixed_points = [K(0)] + self.fixed_points()
        g = self.genus()
        assert len(fixed_points) == 2*g
        ag = ZZ(1)
        G = 1
        for P in fixed_points:
            G *= self.W.theta_naive(m, a=P, b = ag, z=z)
        return (u * G).add_bigoh(m)

    def c_factor(self, m, a, b, w, **kwargs):
        verbose(f'{a = }')
        verbose(f'{b = }')
        a0, wa = self.W.to_fundamental_domain(a)
        b0, wb = self.W.to_fundamental_domain(b)
        ww = self.W.word_problem(w)
        ans = self.W.period(wa,ww, m, **kwargs) / self.W.period(wb,ww, m, **kwargs)
        verbose(f'{ans = }')
        verbose(f'{a0 = }')
        verbose(f'{b0 = }')
        Ua = self.W.u_function(w, prec=m, z=a0,recursive=True,**kwargs)
        Ub = self.W.u_function(w, prec=m, z=b0,recursive=True,**kwargs)
        return ans * Ua / Ub

    def polynomial(self, m, a=ZZ(0), b=ZZ(1), **kwargs):
        K = self.base_field() #Omega
        try:
            pol, prec = self._polynomial[((K(0)+a)._cache_key(),(K(0)+b)._cache_key())]
            if prec < m:
                raise KeyError
        except KeyError:
            fixed_points = [0] + self.fixed_points()
            x = polygen(self.emb.codomain())
            pol = (x-ZZ(1)) * prod((x - K(self.F_fc(fp, m, a, b, **kwargs))) for fp in fixed_points)
            self._polynomial[((K(0)+a)._cache_key(),(K(0)+b)._cache_key())] = (pol, m)
        return pol

    @cached_method
    def scaling_factor(self, m, a=ZZ(0), b=ZZ(1), z=None, max_length=-1, dglist=None):
        '''
        Returns c such that H^2 = c f(F)
        Note: All H, f and F depend on (a,b).
        '''
        verbose(f'{a = } {b = }')
        if z is None:
            z = 123451 * self.good_a() - 12343 # DEBUG
        Ffc = self.Omega(self.F_fc(z, m, a, b, max_length=max_length))
        ans = self.H_fc(z, m)**2 / self.polynomial(m,a,b).change_ring(self.emb)(Ffc)
        return ans.add_bigoh(m)

    def _initial_lift_Omega_slopes(self, x, a=0, b=1, irange=2, **kwargs):
        sg = self.generators()[-1]
        x = self.Omega(x)
        L = x.parent()
        pi = L.uniformizer()
        sa = act(sg,a)
        sb = act(sg,b)
        H = 1
        t = L['x'].gen()
        for i in range(irange):
            for _, g in self.W.enumerate_group_elements(i):
                ga = self.Omega(act(g, a))
                gsa = self.Omega(act(g, sa))
                gb = self.Omega(act(g, b))
                gsb = self.Omega(act(g, sb))
                H *= (t - ga) * (t-gsa) / (t - gb) / (t - gsb)
        Hxnum = (H-x).numerator()
        Hxnum = Hxnum.monic()
        verbose(f'{[o.valuation() for o in Hxnum]}')
        return sorted([ZZ(o) for o in Hxnum.newton_slopes(repetition=False)],key=lambda x:x.abs())

    def _initial_lift_Omega(self, x, a=0, b=1, **kwargs):
        m = ZZ(4)
        max_length = kwargs.get('max_length', -1)
        valuation_range = kwargs.pop('valuation_range', None)
        if valuation_range is None:
            valuation_range = self._initial_lift_Omega_slopes(x, a=a, b=b, **kwargs)
        # valuation_range = kwargs.pop('valuation_range',[0])
        sg = self.generators()[-1]
        x = self.Omega(x)
        L = x.parent()
        pi = L.uniformizer()
        ans_list = []
        initial_lift = kwargs.pop('initial_lift', None)
        if initial_lift is not None:
            zlist = [initial_lift]
        else:
            zlist = []
        # for z00, z01 in cartesian_product_iterator([L.residue_system() for _ in [0,1]]):
        #     z0 = z00.lift_to_precision(self._max_prec) + pi * z01.lift_to_precision(self._max_prec)
        #     zlist.extend([pi**i * z0 for i in valuation_range])
        for i in valuation_range:
            for z00 in L.residue_system():
                z0 = z00.lift_to_precision(self._max_prec)
                zlist.append(pi**i * (z0+pi)) # DEBUG the 5
        return zlist
        for z in tqdm(zlist, desc='Trying possible zs'):
            verbose(f'Trying with {z = }')
            try:
                Th = self.W.theta(m,a,b,s=sg,improve=True)
                A = Th(z)
                B = Th.eval_derivative(z)
                num = A - A.parent()(x)
                den = B
            except (ZeroDivisionError, PrecisionError):
                continue
            ans_list.append(z) # DEBUG
            continue # DEBUG
            # Check Hensel condition
            verbose(f'{num = }, {den = }')
            if num.abs() < den.abs()**2: # DEBUG
                verbose('Found lift: %s'%z)
                verbose(f' {num = } {num.abs() = }')
                verbose(f' {den = } {den.abs()**2 = }')
                ans_list.append(z)
        if len(ans_list) == 0:
            raise RuntimeError('Could not find initial lift')
        else:
            print('FOUND %s LIFTS'%len(ans_list))
            return ans_list

    def _initial_lift_Omega_new(self, x, a=0, b=1, **kwargs):
        m = ZZ(4)
        max_length = kwargs.get('max_length', -1)
        valuation_range = self._initial_kwargs.pop('valuation_range',[0])
        sg = self.generators()[-1]
        x = self.Omega(x)
        L = x.parent()
        pi = L.uniformizer()
        ans_list = []
        sa = act(sg,a)
        sb = act(sg,b)
        H = 1
        Lx = L['x']
        t = Lx.gen()
        for i in range(2):
            for _, g in self.W.enumerate_group_elements(i):
                ga = self.Omega(act(g, a))
                gsa = self.Omega(act(g, sa))
                gb = self.Omega(act(g, b))
                gsb = self.Omega(act(g, sb))
                H *= (t - ga) * (t-gsa) / (t - gb) / (t - gsb)

        ans_list = [L(o) for o, e in (H - x).numerator().roots()]
        if len(ans_list) == 0:
            raise RuntimeError('Could not find initial lift')
        else:
            print('FOUND %s LIFTS'%len(ans_list))
            return ans_list

    @cached_method
    def lift_to_Omega(self, xy, m, a=0, b=1, **kwargs):
        FF = self.emb.codomain().residue_field()
        if FF.degree() > 2:
            raise NotImplementedError
        if FF.degree() == 1:
            FF2 = FiniteField(FF.characteristic()**2, 't')
        else:
            FF2 = FF
        verbose(f'{a = } {b = }')
        verbose(f'{xy = }')
        x, y = xy
        try:
            x = self.emb(x)
        except TypeError:
            pass
        if y is not None:
            try:
                y = self.emb(xy[1])
            except TypeError:
                pass
        pol = self.polynomial(m, a, b).change_ring(self.emb)
        px = pol(x)
        if y is not None:
            y = self.Omega(y)
            if not (y**2 - px).is_equal_to(self.Omega(0), m):
                raise ValueError('(x,y) should be a point on the curve')
        # We use Hensel lifting
        if px == 0 or x in [ZZ(0), ZZ(1)]: # Lifting of a Weierstrass point
            if x == 0:
                return self.Omega(0)
            elif x == 1:
                return Infinity
            else:
                i = next(i for i, o in enumerate(self._roots) if x == o)
                return self.fixed_points(m)[i].add_bigoh(m)

        initial_lift = kwargs.pop('initial_lift', None)
        if initial_lift is None:
            initial_lifts = self._initial_lift_Omega(x,a,b,**kwargs)
        else:
            initial_lifts = [initial_lift]
        for initial_lift in tqdm(initial_lifts, desc='Lifting'):
            numordp = -1000000000
            try:
                sg = self.generators()[-1]
                z = self.Omega(initial_lift)
                iterates = []
                while True:
                    verbose(f'{z = }')
                    Th = self.W.theta(m,a,b,s=sg,improve=True)
                    A = Th(z)
                    B = Th.eval_derivative(z)
                    num = self.Omega(A) - x
                    if num.ordp() < numordp:
                        raise RuntimeError('Will not converge (moving away)')
                    numordp = num.ordp()
                    den = self.Omega(B)
                    verbose(f'{num = }')
                    verbose(f'{den = }')
                    if num == 0 or num.ordp() >= m:
                        break
                    zold = z
                    z -= num/den
                    if z in iterates\
                       or (z / zold - 1).valuation() < 2*len(iterates): # DEBUG the 2
                        raise RuntimeError('Will not converge')
                    iterates.append(z)
                if y is None:
                    return z
                # print('!!!')
                prec_aux = 5
                try:
                    Hz0 = self.H_fc(z, prec_aux, **kwargs) # DEBUG the 5
                    while Hz0 == 0:
                        prec_aux += 1
                        Hz0 = self.H_fc(z, prec_aux, **kwargs)
                except Exception as e:
                    print(e)
                    assert 0
                # print(Hz0)
                scaling_factor = self.scaling_factor(5, a, b, **kwargs)
                # print(scaling_factor)
                while scaling_factor.valuation() < 0:
                    zaux = x.parent().random_element()
                    scaling_factor = self.scaling_factor(5,a,b,z=zaux)
                cc = FF2(FF(self.Omega(scaling_factor))).sqrt()
                # print(cc)
                # print('=========')
                try:
                    Hz_over_y = FF2(FF(Hz0 / self.Omega(y)))
                except ValueError:
                    raise RuntimeError
                if Hz_over_y == cc:
                    ans = z
                else:
                    if Hz_over_y != -cc:
                        raise RuntimeError('One of these should be zero, but it is not...')
                        print('WARNING! One of these should be zero, but it is not...')
                        print(Hz_over_y - cc)
                        print(Hz_over_y + cc)
                        print('---')
                    sg = self.generators()[-1]
                    ans = act(sg,z)
                return ans
            except (RuntimeError, PrecisionError) as e:
                verbose(str(e))
                pass
        print(f'{xy = }')
        raise RuntimeError('Did not converge for any lift')

    @cached_method
    def periods(self, m, test=None, **kwargs):
        Wgens = [self.W.word_problem(o) for o in self.gens_W]
        M = self.W.period_matrix(m,**kwargs)
        n = M.nrows()
        ans = M.parent()(0)
        for i,gi in enumerate(Wgens):
            for j,gj in enumerate(Wgens[i:]):
                a = word_to_abelian(gi, n)
                b = word_to_abelian(gj, n)
                aMb = prod(M[i,j]**(a[i] * b[j]) for i in range(n) for j in range(n))
                ans[i,j+i] = aMb
                ans[j+i,i] = aMb
        return ans

    def half_period_matrix(self,m, **kwargs):
        return self.periods(m,**kwargs).apply_map(lambda o : o.sqrt())

    def height_list(self, D, E, m, rho, m_periods=None, **kwargs):
        iso = kwargs.pop('iso', None)
        if iso is not None:
            D = D.apply_map(iso)
            E = E.apply_map(iso)
        ans = 0
        i = 0
        Dlist = D.as_list_of_differences()
        Elist = E.as_list_of_differences()
        total = len(Dlist)*len(Elist)
        for P1Q1 in Dlist:
            for P2Q2 in Elist:
                i += 1
                verbose(f'{i = } / {total}')
                ans += self.height(P1Q1, P2Q2, m, rho, m_periods, **kwargs)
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
        lambdas = self.periods(m_periods, **kwargs)
        mat = lambdas.apply_map(lambda x : rho(x) / 2)
        print(f'{(mat.determinant()).valuation() = }')
        assert (mat.determinant()).valuation() < m  # Lambda-invertible
        K = self.base_field()

        d, e = D
        x, y = E
        d_lift = self.lift_to_Omega(d, m, **kwargs)
        e_lift = self.lift_to_Omega(e, m, **kwargs)
        x_lift = self.lift_to_Omega(x, m, **kwargs)
        y_lift = self.lift_to_Omega(y, m, **kwargs)

        verbose(f'{d_lift = }')
        verbose(f'{e_lift = }')
        verbose(f'{x_lift = }')
        num = self.W.theta(m, d_lift, e_lift, z=x_lift, **kwargs)
        verbose(f'{num = }')

        verbose(f'{d_lift = }')
        verbose(f'{e_lift = }')
        verbose(f'{y_lift = }')
        den = self.W.theta(m, d_lift, e_lift, z=y_lift, **kwargs)
        verbose(f'{den = }')
        try:
            first_term = rho(num/den)
        except ValueError:
            print(f'Seems that we got an unexpected zero ({m = })')
            raise ValueError('')

        Wgens = self.gens_W
        mat_adj = mat.adjugate()
        chis = (Matrix([rho(self.c_factor(m, x_lift, y_lift, gen, **kwargs)) for gen in Wgens])*mat_adj).list()
        cfactors = []
        for i in range(g):
            cf = self.c_factor(m, d_lift, e_lift, Wgens[i], **kwargs)
            verbose(f'{cf = }')
            cfactors.append(cf)
        second_term = sum([chi * rho(cf) for chi, cf in zip(chis, cfactors)])
        print(f'{mat = }')
        print(f'{mat_adj = }')
        second_term /= mat.determinant()

        # sanity check: test Werner, Theorem 3.2
        for j in range(g):
            rhs = 2 * rho(self.c_factor(m, x_lift, y_lift, Wgens[j], **kwargs)) * mat.determinant()
            # The factor 2 is not in Werner
            lhs = sum([chis[i]*rho(lambdas[j,i]) for i in range(g)])
            if lhs != rhs:
                print(25 * '*')
                print('Warning! Werner Theorem 3.2 not satisfied...')
                print(f'{lhs = }')
                print(f'{rhs = }')
                print(25 * '*')

        print(f'{first_term = }')
        print(f'{second_term = }')
        return first_term + second_term

class DiscontinuousGroup(SageObject):
    def __init__(self, generators, typ):
        self._generators = generators
        if typ not in ['Gamma', 'W']:
            raise ValueError('typ should be "Gamma" or "W"')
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
                V = self._generators
                Vinv = [v**-1 for v in V]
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

    def theta(self, m, a=ZZ(0), b=ZZ(1), z=None, **kwargs):
        if z is None:
            raise ValueError('Need to pass an value to z')
        derivative = kwargs.pop('derivative', False)
        # print(f'{derivative = }')
        max_length = kwargs.get('max_length', -1)
        min_length = kwargs.get('min_length', 5)
        # verbose(f'{min_length = }')
        base_field = kwargs.get('base_field', None)
        # verbose(f'Theta, {m = }, {max_length = }, {derivative = }')
        try:
            z = self.Omega(z)
        except ValueError:
            try:
                z = z.change_ring(self.Omega(1).parent())
            except ValueError:
                pass
        if z is Infinity:
            if self.Omega is None:
                return (1, 0) if derivative else 1
            else:
                return (self.Omega(1), self.Omega(0)) if derivative else self.Omega(1)

        s = kwargs.pop('s', None)
        if s is not None:
            if not derivative:
                A = self.theta(m, a, b, z=z, **kwargs)
                B = self.theta(m, act(s,a), act(s,b), z=z, **kwargs)
                return A * B
            else:
                A, Ap = self.theta(m, a, b, z=z, derivative=True, **kwargs)
                B, Bp = self.theta(m, act(s,a), act(s,b), z=z, derivative=True, **kwargs)
                return (A*B, Ap*B + A * Bp)

        K = self.emb.codomain()
        pi = K.uniformizer()
        num = K(1)
        den = K(1)
        der = K(0)
        old_der = Infinity
        old_theta = K(1)
        second_term = K(0)
        can_stop = False
        for i in NN:
            new_num = K(1)
            new_den = K(1)
            if i >= min_length:
                can_stop = True
            for _, g in self.enumerate_group_elements(i):
                ga = act(g,a)
                gb = act(g,b)
                tmp1 = K(1) if ga is Infinity else z - self.Omega(ga)
                tmp2 = K(1) if gb is Infinity else z - self.Omega(gb)
                new_num *= tmp1
                new_den *= tmp2

            num *= new_num
            den *= new_den
            try:
                val = (num/den / old_theta -1).valuation()
            except (ZeroDivisionError, PrecisionError):
                if num == 0:
                    val = Infinity
                else:
                    val = -Infinity
            # verbose(f'{val = }')
            if True: # not derivative:
                valder = m
            else:
                try:
                    valder = (der-old_der).valuation()
                except (ZeroDivisionError, PrecisionError, TypeError):
                    valder = -Infinity
            if val < m or valder < m:
                can_stop = False
            old_theta = num / den
            old_der = der
            if can_stop or i == max_length:
                break

        ans = num / den
        der *= ans
        if derivative:
            der = self.theta_derivative(m, a, b, z=z,max_length=max_length)
        return (ans, der) if derivative else ans

    def theta_derivative(self, m, a, b, z=None, max_length=-1, base_field=None):
        z = self.Omega(z)
        num = self.Omega(1)
        den = self.Omega(1)

        second_term = self.Omega(0)
        old_ans = self.Omega(1)
        val = 0
        for i in NN:
            verbose(f'{i = }')
            for _, g in self.enumerate_group_elements(i):
                ga = self.Omega(act(g, a))
                gb = self.Omega(act(g, b))
                new_num = z - ga
                new_den = z - gb
                num *= new_num
                den *= new_den
                new_second_term = (ga - gb) / self.Omega(new_num * new_den)
                second_term += new_second_term
            new_ans = (num / den) * second_term
            if i == max_length or (i > 0 and val >= (new_ans / old_ans -1).valuation()):
                break
            old_ans = new_ans
            val = (new_ans / old_ans -1).valuation()
        return new_ans.add_bigoh(val+new_ans.valuation())

    def u_function(self, alpha, m, a, **kwargs):
        """
        g = genus

        W = <γ1,...,γ{g}>, a is an element of Ω (result is indep't of the choice of a),
        α is an element of W.
        This function computes u_α(z).
        """
        return self.theta(m, a, act(alpha, a), **kwargs) # u_alpha

def mumford_rep_to_div(P, L = None):
    if L != None:
        P = (P[0].change_ring(L), P[1].change_ring(L))
    a = P[0]
    rts = a.roots()
    #assert len(rts) == a.degree()  # fails for multiple roots
    assert sum([rt[1] for rt in rts]) == a.degree()
    base_field = rts[0][0].parent()
    Div = Divisors(base_field.cartesian_product(base_field))
    D = Div(0)
    for rt in rts:
        x_coord = rt[0]
        y_coord = P[1](x_coord)
        D += Div((x_coord, y_coord))
    return D

def find_eigenspace(M, data, target_dimension=2):
   V = None
   for p, Plam, Tp in data:
       print('Cutting out with prime ',p)
       if V is None:
           V = Plam(Tp).kernel()
       else:
           V = V.intersection(Plam(Tp).kernel())
       print('..dimension=',V.dimension())
       if V.dimension() <= target_dimension:
           return M.submodule(V.basis_matrix() * M.free_module().basis_matrix(), check=False)
   print('Final dimension is', V.dimension())
   print('Need more primes to reach target dimension?')
   return None


def MumfordCurve_from_polynomial(f, base = None, embedding= None, **kwargs):
    if base is None:
        base = f.parent().base_ring()
    x = f.parent().gen()
    good_igusa = HyperellipticCurve(f).absolute_igusa_invariants_kohel()
    rlist = [o for o, e in f.change_ring(base).roots()]
    if len(rlist) < 5:
        raise NotImplementedError('Base not extended automatically')
    if rlist == 5:
        for j, (S0, sigma) in enumerate(cartesian_product_iterator([[S for S in subsets(rlist) if len(S) == 2], SymmetricGroup(2)])):
            S = sigma(S0)
            to_zero, to_one = S
            Sc = [r for r in rlist if r not in S]
            assert len(Sc) == 3
            try:
                new_r = [frac_trans(o, Infinity, to_zero, to_one) for o in Sc]
                newpol, iso = find_good_model(f, to_inf, to_zero, to_one)
            except(NotImplementedError):
                continue
            assert newpol == x*(x-1)*prod(x - o for o in new_r)
            ig = HyperellipticCurve(newpol).absolute_igusa_invariants_kohel()
            print([(u - v).valuation() for u, v in zip(good_igusa,ig)])
            try:
                X = MumfordCurve(newpol, base = base, embedding = embedding, **kwargs)
                return X, iso
            except (AssertionError, ValueError) as e:
                continue
    else:
        for j, (S0, sigma) in enumerate(cartesian_product_iterator([[S for S in subsets(rlist) if len(S) == 3], SymmetricGroup(3)])):
            S = sigma(S0)
            to_inf, to_zero, to_one = S
            Sc = [r for r in rlist if r not in S]
            assert len(Sc) == 3
            try:
                new_r = [frac_trans(o, to_inf, to_zero, to_one) for o in Sc]
                newpol, iso = find_good_model(f, to_inf, to_zero, to_one)
            except(NotImplementedError):
                continue
            assert newpol == x*(x-1)*prod(x - o for o in new_r)
            ig = HyperellipticCurve(newpol).absolute_igusa_invariants_kohel()
            try:
                X = MumfordCurve(newpol, base = base, embedding = embedding, **kwargs)
                return X, iso
            except (AssertionError, ValueError) as e:
                continue


# computes the p-adic L-invariant
# A = <gamma_1,gamma_1>
# B = <gamma_1,gamma_2>
# D = <gamma_2,gamma_2>
# Tmatrix is the matrix of the T_ell operator with respect to the basis (gamma_1,gamma_2)
# the output is (a,b), where L_p = a + bT
def p_adic_l_invariant(A,B, Tmatrix):
    return p_adic_l_invariant_additive(A.log(0),B.log(0),A.ordp(),B.ordp(),Tmatrix)

def p_adic_l_invariant_additive(logA,logB, alpha, beta, Tmatrix):
    K = logA.parent()
    logA, logB = K(logA), K(logB)
    x,y,z,t = Tmatrix.change_ring(K).list()
    M = Matrix(K,2,2,[alpha,x*alpha+z*beta,beta, y*alpha+t*beta])
    n  = Matrix(K,2,1,[logA, logB])
    return M.solve_right(n).list()
