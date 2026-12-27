from sage.modular.modsym.modsym import ModularSymbols
from sage.arith.misc import next_prime
from sage.rings.padics.precision_error import PrecisionError
from sage.rings.integer_ring import Z as ZZ
from sage.rings.big_oh import O as big_O
from sage.modules.free_module_element import free_module_element as vector
from sage.matrix.constructor import Matrix, matrix
from sage.matrix.matrix_space import MatrixSpace
from sage.combinat.subset import Subsets
from sage.groups.perm_gps.permgroup_named import SymmetricGroup
from sage.rings.all import NN, QQ, Qp
from sage.misc.misc_c import prod
from sage.misc.mrange import cartesian_product_iterator
from sage.structure.sage_object import SageObject
from sage.misc.cachefunc import cached_method, cached_function
from sage.rings.infinity import Infinity
from sage.rings.number_field.number_field import NumberField
from sage.rings.padics.factory import Qq
from sage.rings.polynomial.polynomial_ring import polygen
from sage.schemes.hyperelliptic_curves.constructor import HyperellipticCurve
from sage.misc.verbose import verbose, get_verbose, set_verbose
from sage.misc.persist import save, load
from sage.misc.lazy_attribute import lazy_attribute
from sage.misc.sage_eval import sage_eval
from sage.interfaces.magma_free import magma_free
from sage.libs.pari import pari
from sage.rings.real_mpfr import RealField
import sys
from copy import deepcopy
from time import sleep, time
from sage.misc.timing import walltime
from itertools import product,chain
try:
    from tqdm import tqdm
except ModuleNotFoundError:
    tqdm = lambda x,**kwargs : x

from darmonpoints.divisors import Divisors
from darmonpoints.schottky import SchottkyGroup, PreSchottkyGroup, test_fundamental_domain
from darmonpoints.padicperiods import igusa_clebsch_absolute_from_half_periods
from darmonpoints.theta import act, word_to_abelian, ThetaOC
try:
    from darmonpoints.util import speed_up_padic_inversion
except ImportError:
    speed_up_padic_inversion = lambda K : None

# Maximum depth of the tree used to look for a fundamental domain
SCHOTTKY_MAX_LEVEL = 8

def renormalize_padic(z):
    r'''
    Rebuild an element of a relative Eisenstein extension (such as Q_{p^2}((-p)^(1/4)))
    from its polynomial in the uniformizer.

    Sage sometimes stores such elements with a "unit part" that is not a unit (its
    constant coefficient is divisible by p) and then refuses to invert them ("element
    has no inverse"): e.g. the x-coordinates of the points in N670-1 at p = 5. The
    rebuilt element is equal to z and normalized. Other elements are returned unchanged.

    Only Eisenstein extensions are rebuilt: in an unramified extension such as
    Q_{p^2}, _polynomial_list gives the coefficients in the generator t, not in the
    uniformizer p, and rebuilding a_0 + a_1 t as a_0 + a_1 p would move every point
    with coordinates outside Q_p off the curve (N680-1 at p = 5).
    '''
    try:
        co = z._polynomial_list()
    except (AttributeError, TypeError):
        return z
    if z.is_zero():
        return z
    K = z.parent()
    try:
        e = K.relative_e()
    except AttributeError:
        e = K.absolute_e()
    if e == 1:
        return z
    pi = K.uniformizer()
    # Zero coefficients are skipped: Sage converts a zero O(p^k) of the base into
    # O(pi^k) instead of O(pi^(e k)), which cut the precision of the points of
    # N765-3 at p = 5 from 198 to 51. The precision of z accounts for them.
    w = sum((K(a) * pi ** i for i, a in enumerate(co) if not a.is_zero()), K(0))
    return w.add_bigoh(z.precision_absolute())


def schottky_balls(G, max_level=None):
    r'''
    Return the balls of a fundamental domain for the SchottkyGroup G, exactly
    as G.balls() does, but raise a RuntimeError instead of looping forever when
    the generators of G do not generate a Schottky group (for instance, when
    they come from a bad approximation to the fixed points).

    PreSchottkyGroup.fundamental_domain keeps enlarging the tree without bound
    until it finds a fundamental domain, so here we stop after max_level.
    '''
    try:
        return G._balls
    except AttributeError:
        pass
    if max_level is None:
        max_level = SCHOTTKY_MAX_LEVEL
    gens = G.generators()
    # A Schottky group only contains hyperbolic elements, i.e. the roots of
    # x^2 - tr*x + det have different valuations: 2*v(tr) < v(det)
    for g in gens:
        if 2 * g.trace().valuation() >= g.determinant().valuation():
            raise RuntimeError('Not a Schottky group: some generator is not hyperbolic')
    try:
        P = PreSchottkyGroup(G.base_ring(), gens)
    except (ValueError, PrecisionError) as e:
        raise RuntimeError(f'Not a Schottky group: {e}')
    for level in range(2, max_level + 1):
        verbose(f'Trying {level = }')
        try:
            P.construct_tree(level)
        except (ValueError, PrecisionError) as e:
            raise RuntimeError(f'Not a Schottky group: {e}')
        try:
            good_gens, good_balls, _ = P._fundamental_domain()
            break
        except ValueError as e:
            verbose(str(e))
    else:
        raise RuntimeError(f'Could not find a fundamental domain up to level {max_level}: '
                           'probably not a Schottky group')
    # From here on, this is the same as SchottkyGroup.balls
    if all(len(o.Tietze()) == 1 for o in good_gens):
        balls = {}
        for j0, gg in enumerate(good_gens):
            i = gg.Tietze()[0]
            idx = ZZ(i).sign() * (j0 + 1)
            balls[i] = good_balls[idx]
            balls[-i] = good_balls[-idx]
        G._transformation = list(P.group().gens())
    else:
        if G._keep_generators:
            raise ValueError('Generators are not in good position')
        G._generators = [P.element_to_matrix(g) for g in good_gens]
        G._inverse_generators = tuple([o.adjugate() for o in G._generators])
        balls = good_balls
        G._transformation = good_gens
    G._balls = balls
    return balls

def make_schottky_group(Cp, gens, max_level=None):
    r'''
    Same as SchottkyGroup(Cp, gens, keep_generators=False), but raising a
    RuntimeError (instead of hanging) when gens do not generate a Schottky group.
    '''
    G = SchottkyGroup(Cp, gens, keep_generators=False, check=False)
    balls = schottky_balls(G, max_level)
    test_fundamental_domain(G.generators(), balls)
    return G
from multiprocessing import cpu_count
from socket import gaierror
from concurrent import futures
from warnings import warn
import os, signal, psutil

from sage.modular.pollack_stevens.space import ps_modsym_from_simple_modsym_space
from sage.modular.pollack_stevens.padic_lseries import pAdicLseries




par_data = {}

def get_magma(magma):
    if magma is None:
        from sage.interfaces.magma import magma
        try:
            magma('2+2')
            ver = magma.version()[0]
            if ver[0] < 2 or ver[1] < 25:
                raise TypeError
            magma = magma.eval
        except (TypeError, RuntimeError, gaierror):
            magma = magma_free
    else:
        if hasattr(magma, 'eval'):
            magma = magma.eval
    return magma

def kill_child_processes(parent_pid, sig=signal.SIGTERM):
    try:
        parent = psutil.Process(parent_pid)
    except psutil.NoSuchProcess:
        return
    children = parent.children(recursive=True)
    for process in children:
        try:
            process.send_signal(sig)
        except psutil.NoSuchProcess:
            continue

def timer_wrap(func):
    def wrapper(*args, **kwargs):
        self = args[0]
        start_t = time.time()
        ans = func(*args, **kwargs)
        stop_t = time.time()
        name = func.__name__
        if not hasattr(self, "_timers"):
            setattr(self, "_timers", {})
        if not name in self._timers:
            self._timers[name] = 0
        self._timers[name] += stop_t - start_t
        return ans
    return wrapper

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

def theta(gens, m, a=ZZ(0), b=ZZ(1), z=None, max_length=-1):
    if z is None:
        raise ValueError('Need to pass a value to z')
    if z is Infinity:
        return 1
    verbose(f'Computing theta to precision {m}')
    num = 1
    den = 1
    can_stop = False
    for i in NN:
        if i > 5:
            verbose(f'{i = }')
        new_num = 1
        new_den = 1
        if i > 2 and max_length == -1:
            can_stop = True
        for _, g in enumerate_group_elements_involutions(gens, i):
            ga = act(g,a)
            gb = act(g,b)
            tmp1 = 1 if ga is Infinity else z - ga
            tmp2 = 1 if gb is Infinity else z - gb
            new_num *= tmp1
            new_den *= tmp2
            if can_stop:
                try:
                    val = (tmp1/tmp2 - 1).valuation()
                except TypeError:
                    val = -Infinity
                if val < m:
                    can_stop = False
        num *= new_num
        den *= new_den
        if can_stop or i == max_length:
            break
    return num / den

def subdivide(L, z, v0, ndigits):
    pi = L.uniformizer()
    z = z.lift_to_precision()
    zlist = []
    for zz in L.residue_system():
        z0 = z + zz.lift_to_precision()*pi**(v0+ndigits)
        zlist.append((v0, z0 + pi**(v0 + ndigits + 1))) # DEBUG: should it be v0 or v0 + 1 in the first component??
    return zlist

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

def find_good_model(F, to_inf, to_zero, to_one, base = None):
    if base is None:
        base = F.parent().base_ring()
    deg = F.degree()
    if to_inf == Infinity:
        m = matrix(2,2,[1, -to_zero, 0, to_one - to_zero])
    else:
        sc = (to_one - to_inf) / (to_one - to_zero)
        m = Matrix(2,2,[sc, -sc * to_zero, 1, -to_inf])
    aa, bb, cc, dd = m.list()
    dt = m.determinant()
    x, h = F.homogenize().parent().gens()
    tmp = (F.homogenize()(dd*x - bb*h, -cc*x + aa*h)(F.parent().gen(),1))
    Fm = dt**-deg * tmp
    assert Fm.degree() % 2 == 1
    e2 = 1 / Fm.leading_coefficient()
    monic_ans = e2 * Fm
    assert monic_ans.leading_coefficient() == 1
    try:
        ee = base(base(e2).sqrt())
    except NotImplementedError:
        raise NotImplementedError(f'The element {base(e2)} has no square root in {base}')    
    isodata = (aa, bb, cc, dd, ee, deg)
    return monic_ans, isodata

def enumerate_group_elements_involutions(V, length):
    if length == 0:
        yield [], V[0].parent()(1)
    elif length == 1:
        for i, v in enumerate(V):
            yield [i], v
    else:
        for wd, g in enumerate_group_elements_involutions(V, length - 1):
            for i, v in enumerate(V):
                if i != wd[-1]:
                    yield wd + [i], g * v

def enumerate_group_elements(V, Vinv, length):
    if length == 0:
        yield [], V[0].parent()(1)
    elif length == 1:
        for i, v in enumerate(V, start=1):
            yield [i], v
        for i, v in enumerate(Vinv, start=1):
            yield [-i], v
    else:
        for wd, g in enumerate_group_elements(V, Vinv, length - 1):
            for i, v in enumerate(V, start=1):
                if i != -wd[-1]:
                    yield wd + [i], g * v
            for i, v in enumerate(Vinv, start=1):
                if i != wd[-1]:
                    yield wd + [-i], g * v

def all_elements_up_to_length(V, N):
    Vinv = [V**-1 for V in V]
    return chain(*[enumerate_group_elements(V, Vinv, i) for i in range(N+1)])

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

# TODO we'll always have infty, 1, 0, ... in the list
# Think how to write this function in this case
# The first matrix is sinf = [-1, 2, 0, 1]
def fixed_point_list_to_generators(K, fplist):
    fp2mat = lambda a, b : Matrix(K,2,2,[a, b, 1, 1])**-1 * Matrix(K,2,2,[1,0,-1,0]) * Matrix(K,2,2,[a,b,1,1])
    return [fp2mat(a, b) for a, b in zip(fplist[::2], fplist[1::2])]


def fixed_pts(f, min_prec):
    L = f.base_ring()
    pi = L.uniformiser()
    prec = L.precision_cap()
    residues = [res.lift_to_precision(prec) for res in L.residue_system()]

    badroots = [r for r,_ in f.roots() if r not in [0,1]]
    r0, r1, r2 = sorted(badroots, key = lambda x : -L(x).valuation())
    v0, v1, v2 = [r.valuation() for r in [r0,r1,r2]]

    if v1 == v2:
        vb0 = v0
        va1 = v1
        vb1 = v1 # valuations of fixed points in terms of valuations of roots

        for fc_a1, fc_b1 in cartesian_product_iterator([residues,residues]): # fc: "first (non-zero) coefficient"
            if fc_a1 != 0 and fc_b1 != 0:
                a1_init = fc_a1*pi^va1
                b1_init = fc_b1*pi^vb1
                if a1_init + b1_init != 0:
                    R = (a1_init - b1_init)/(a1_init + b1_init)
                    if (-2*a1_init*(1+R) - r1).valuation() >= v1+1 and (-2*b1_init*(1-R) - r2).valuation() >= v2+1:
                        b0_init = -1/QQ(4)*r0/QQ(1-R^2) % pi^(vb0 + 1) # initial fixed points
                        break

        l = 1
        while min_prec >= vb1 + l:
            for b0_nc, a1_nc, b1_nc in cartesian_product_iterator([residues,residues,residues]): # nc: next coefficient
                b0 = b0_init + b0_nc*pi^(vb0 + l) # starting at vb0 + 1
                a1 = a1_init + a1_nc*pi^(va1 + l) # starting at va1 + 1
                b1 = b1_init + b1_nc*pi^(vb1 + l) # starting at vb1 + 1
                if a1 != b1:
                    gens = fixed_points_to_gens([b0, a1, b1])
                else:
                    gens = fixed_points_to_gens([b0, a1, b1 + pi^(vb1 + l + 1)]) # to avoid division by 0 in theta
                theta_b1 = theta(gens, v1 + l, z=b1)
                if (theta_b1 - r2).valuation() >= v1 + l + 1: # starting at v1 + 2
                    theta_a1 = theta(gens, v1 + l, z=a1)
                    if (theta_a1 - r1).valuation() >= v1 + l + 1: # starting at v1 + 2
                        theta_b0 = theta(gens, v0 + l, z=b0)
                        if (theta_b0 - r0).valuation() >= v0 + l + 1: # starting at v0 + 2
                            b0_init = b0
                            a1_init = a1
                            b1_init = b1
                            l = l + 1
                            break

    else:  # extension of sqrt should be implemented: EASY
        vb0 = v0 - (v1-v2)/2
        va1 = (v1+v2)/2
        vb1 = v2 # valuations of fixed points in terms of valuations of roots

        if (v1-v2) % 2 == 0:
            vb0 = ZZ(vb0)
            va1 = ZZ(va1)

            b1_init = -1/4*r2 % pi^(vb1 + 1)
            a1_init = (-1/4*b1_init*r1).sqrt() % pi^(va1 + 1)
            b0_init = -1/16*(b1_init/a1_init*r0) % pi^(vb0 + 1) # initial fixed points

            l = 1
            while min_prec >= vb1 + l:
                for b0_nc, a1_nc, b1_nc in cartesian_product_iterator([residues,residues,residues]): # nc: next coefficient
                    b0 = b0_init + b0_nc*pi^(vb0 + l) # starting at vb0 + 1
                    a1 = a1_init + a1_nc*pi^(va1 + l) # starting at va1 + 1
                    b1 = b1_init + b1_nc*pi^(vb1 + l) # starting at vb1 + 1
                    gens = fixed_points_to_gens([b0,a1,b1])
                    theta_b1 = theta(gens, v2 + l, z=b1)
                    if (theta_b1 - r2).valuation() >= v2 + l + 1: # starting at v2 + 2
                        theta_a1 = theta(gens, v1 + l, z=a1)
                        if (theta_a1 - r1).valuation() >= v1 + l + 1: # starting at v1 + 2
                            theta_b0 = theta(gens, v0 + l, z=b0)
                            if (theta_b0 - r0).valuation() >= v0 + l + 1: # starting at v0 + 2
                                b0_init = b0
                                a1_init = a1
                                b1_init = b1
                                l = l + 1
                                break
        else:
            raise NotImplementedError
    return [b0,a1,b1]

## TODO: generalize to higher genus (now only works for genus 2)
def find_initial_points(rlist, K=None):
    r0, r1, r2 = rlist
    if K is None:
        K = r0.parent()
    p = K.prime()
    pi = K.uniformizer()
    residues = [o.lift_to_precision() for o in K.residue_system()[1:]]
    m1 = r1.valuation()
    m2 = r2.valuation()
    poss_init_pts = []
    if m1 != m2:
        assert m1 > m2
        b1val = m2
        a1val = ZZ((m1 + m2)/2)
        b0val = ZZ(r0.valuation() - ZZ(m1 - m2) /2)
        assert b0val > a1val > b1val
        b1 = K(-r2) / 4
        a1 = K(-r1 * b1/4).sqrt()
        assert a1.valuation() == a1val
        b0 = -r0 * b1 / a1 / 16
        assert b0.valuation() == b0val
        poss_init_pts = [([b0, a1, b1],[b0.valuation(), a1.valuation(), b1.valuation()])]
    else:
        m = m1
        verbose(f'{m = }')
        v0, v1, v2 = r0.valuation(), r1.valuation(), r2.valuation()
        vb0 = v0
        va1 = v1
        vb1 = v1

        # With a1 = α π^m, b1 = β π^m we have 2 a1 (1+R) = 4 a1^2 / (a1+b1), and
        # similarly for b1, so both conditions below only depend on the residues of
        # α and β (and fail whenever α + β vanishes in the residue field). Filter
        # in the residue field first: doing the p-adic arithmetic for every pair
        # is very slow over large extensions.
        rho1 = (r1 / pi**m).residue()
        rho2 = (r2 / pi**m).residue()
        residues_bar = [o.residue() for o in residues]
        for (a1coeff, b1coeff), (abar, bbar) in zip(cartesian_product_iterator([residues, residues]),
                                                    cartesian_product_iterator([residues_bar, residues_bar])):
            sbar = abar + bbar
            if sbar == 0 or 4 * abar**2 + rho1 * sbar != 0 or 4 * bbar**2 + rho2 * sbar != 0:
                continue
            a1 = a1coeff * pi**m
            b1 = b1coeff * pi**m
            R = (a1-b1) / (a1+b1)
            if  (2*a1*(1+R) + r1).valuation() >= m+1 and (2*b1*(1-R) + r2).valuation() >= m+1:
                b0 = -1/QQ(4)*r0/(1-R**2) # initial fixed points
                poss_init_pts.append(([K(b0),K(a1),K(b1)], [v0, v1, v1]))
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
            raise ValueError("Fixed points do not satisfy Kadziela's condition")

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

def gensW_to_fixed_points(gensW, sg):
    return gens_to_fixed_points([w * sg for w in gensW] + [sg])[1:-2]

def _newton_power_sums(P, n):
    r'''
    Power sums s_0, ..., s_{n-1} of the roots of the monic polynomial P.
    '''
    K = P.base_ring()
    d = P.degree()
    c = P.list()
    e = [c[d - i] for i in range(d + 1)]  # e[i] = coefficient of x^(d-i)
    s = [K(d)]
    for k in range(1, n):
        val = -k * e[k] if k <= d else 0
        for i in range(1, min(k, d + 1)):
            val -= e[i] * s[k - i]
        s.append(K(val))
    return s

def absolute_trace(z):
    r'''
    Trace of z down to Q_p.

    For a relative extension E = K(pi) the trace is computed from the
    coefficients of z in the basis pi^i and the power sums of the roots of the
    defining polynomial. Sage's own trace (and norm) of elements of Eisenstein
    extensions of unramified extensions loses most of the precision.
    '''
    while True:
        E = z.parent()
        try:
            d = E.relative_degree()
        except (AttributeError, NotImplementedError):
            d = E.degree()
        if d == 1:
            return z
        if hasattr(z, 'polynomial') and E.base_ring() is not E and E.base_ring() != E:
            try:
                a = z.polynomial().list()
                if a and a[0].parent() == E.base_ring():
                    s = _newton_power_sums(E.defining_polynomial(), len(a))
                    z = sum(ai * si for ai, si in zip(a, s))
                    continue
            except (AttributeError, NotImplementedError, TypeError):
                pass
        z = z.trace()

def local_cyclotomic_hom(x):
    r'''
    log_p(N(x)) / [K : Q_p] for x in a finite extension K of Q_p, with the
    branch log_p(p) = 0.
    '''
    if x == 0:
        raise ValueError('x (=%s) should not be zero'%x)
    try:
        K = x.parent()
        deg = K.absolute_degree()
        if hasattr(x, 'absolute_norm'):
            nm = x.absolute_norm()
            return (nm.unit_part()).log() / deg
        # Relative extensions: log_p(N(x)) = Tr(log_p(x)) for the Galois
        # equivariant branch log_p(p) = 0, and the trace (unlike Sage's norm)
        # can be computed without loss of precision.
        return absolute_trace(x.log(0)) / deg
    except AttributeError:
        print(f'{x = }')
        return None

def pair_into_twins(rlist):
    r'''
    Check whether the roots r_0, r_1, ..., r_{2g-2} of the normalized model
    x (x - 1) prod (x - r_i) are arranged in twins around 0, and if so
    return them reordered as [r_0, x_1, y_1, ..., x_{g-1}, y_{g-1}].

    The conditions are:
    - 0 < |r_0| < |r_i| < 1 for i > 0 (so {0, r_0} and {1, oo} are twins),
    - the other roots pair up as {x_i, y_i} with |x_i - y_i| < |x_i|, each
      root being strictly closer to its partner than to any other root.

    The pairs are ordered by decreasing valuation. Return None if the roots
    are not arranged like this.
    '''
    rlist = sorted(rlist, key=lambda r : -r.valuation())
    r0, rest = rlist[0], rlist[1:]
    if len(rest) % 2 or any(not (r0.valuation() > r.valuation() > 0) for r in rest):
        return None
    pairs = []
    remaining = list(range(len(rest)))
    while remaining:
        i = remaining.pop(0)
        dists = {j : (rest[i] - rest[j]).valuation() for j in remaining}
        j = max(dists, key=lambda j : dists[j])
        # The partner has to be the closest root, and strictly so
        if dists[j] <= rest[i].valuation() or list(dists.values()).count(dists[j]) > 1:
            return None
        if any((rest[j] - rest[k]).valuation() >= dists[j] for k in remaining if k != j):
            return None
        remaining.remove(j)
        pairs.append((rest[i], rest[j]))
    pairs.sort(key=lambda xy : -xy[0].valuation())
    return [r0] + [r for xy in pairs for r in xy]

def find_initial_points_twins(rlist, K=None):
    r'''
    Leading-order approximation to the fixed points [b_0, a_1, b_1, ...] of
    the generators of the Whittaker group, when the branch points are
    arranged in twins (see pair_into_twins).

    Each involution s_i fixes the geodesic (a_i, b_i) of the Bruhat-Tits tree
    pointwise, and these axes are disjoint. The quotient of the tree by the
    group is the tree spanned by the branch points: the image of the axis of
    s_i is the geodesic joining the two branch points theta(a_i), theta(b_i)
    (with the metric doubled), and the bridges between the axes map
    isometrically. So when the branch points form twins, so do the fixed
    points, with the same valuations and the same depths. On such a
    configuration, only the words of length at most one contribute to the
    leading terms of theta, which gives

        theta(z) ~ -2 z  (z away from the twins),
        theta(b_0) ~ -4 b_0,
        theta(a_i) - theta(b_i) ~ -4 (a_i - b_i).

    Return a list with a single pair (fixed_points, roots), where roots is
    rlist reordered to match fixed_points, or the empty list if the branch
    points are not arranged in twins.
    '''
    roots = pair_into_twins(list(rlist))
    if roots is None:
        return []
    if K is None:
        K = roots[0].parent()
    roots = [K(o) for o in roots]
    fixed_points = [-roots[0] / 4]
    for x, y in zip(roots[1::2], roots[2::2]):
        a = -x / 2
        fixed_points.extend([a, a + (x - y) / 4])
    return [(fixed_points, roots)]

# The code we wrote together
def find_initial_points_highgenus(rlist, K=None, mvec=None, initial_try=0):
    rlist = list(rlist)
    verbose('Entering find_initial_points_highgenus')
    if K is None:
        K = rlist[0].parent()
    pi = K.uniformizer()
    residues = [o.lift_to_precision() for o in K.residue_system() if o != 0]
    genus = ZZ((ZZ(len(rlist)) + 1) / 2)
    if mvec is None:
        mvec = [1 for _ in range(2*genus - 1)]
    m = 0
    poss_init_pts = []
    num_tries = 0
    while len(poss_init_pts) == 0:
        print('m = ',m, 'mvec = ', mvec)
        for a1list in tqdm(cartesian_product_iterator([residues for _ in range(2*genus - 1)])):
            if len(poss_init_pts) > 0:
                break
            num_tries += 1
            if num_tries < initial_try:
                continue
            ablist = [ai1 * pi**(m+mi) + j * pi**(m+mi+1) for j, (ai1, mi) in enumerate(zip(a1list, mvec))]
            # [c0 * pi^3, c1 * pi, c2 * pi, ...]
            try:
                gens = fixed_points_to_gens(ablist)
                # DEBUG: max_length used to be one more, but this seems to work as well (and Enis supports it)
                r2list = (theta(gens, m=z.valuation()+m+1, z=z, max_length=z.valuation()+m) for z in reversed(ablist))
                # print(f'{r2list = }')
                if all(r1.is_equal_to(r2, r1.valuation()+m+1) for r1, r2 in zip(reversed(rlist), r2list)):
                    poss_init_pts.append(ablist)
            except (ValueError, ZeroDivisionError, PrecisionError) as e:
                # print(f'Error occurred: {e}')
                continue
        verbose(f'{num_tries = }')
        m += 1
    verbose(f'Computed {len(poss_init_pts)} initial points')
    return poss_init_pts

# The code we wrote together
def find_initial_points_highgenus_old(rlist, K=None):
    verbose('Entering find_initial_points_highgenus')
    if K is None:
        K = rlist[0].parent()
    pi = K.uniformizer()
    residues = [o.lift_to_precision() for o in K.residue_system()]
    genus = ZZ((ZZ(len(rlist)) + 1) / 2)
    poss_init_pts = []
    num_tries = 0
    m = 1
    while len(poss_init_pts) == 0:
        for a1list in tqdm(cartesian_product_iterator([residues for _ in range(genus - 1)])):
            for b1list in cartesian_product_iterator([residues for _ in range(genus - 1)]):
                if all(ai1 + bi1 != 0 for ai1, bi1 in zip(a1list, b1list)):
                    num_tries += 1
                    alist = [ai1 * pi**m for ai1 in a1list]
                    blist = [bi1 * pi**m for bi1 in b1list]
                    Rlist = [(ai - bi) / (ai + bi) for ai, bi in zip(alist, blist)]
                    Slist = [lambda z : (ai - bi) / (2*z - ai - bi) if 2*z - ai - bi != 0 else 0 for ai, bi in zip(alist, blist)]
                    fac_list = [lambda z : ZZ(1) + r * s(z) for r, s in zip(Rlist, Slist)]
                    f = lambda z : ZZ(-2) * z * prod(f(z) for f in fac_list)
                    ablist = [pi**(m+1)] + alist + blist
                    # print([(ri - f(abi)).valuation() for ri, abi in zip(rlist, ablist)])
                    if all(ri.is_equal_to(f(abi), 2) for ri, abi in zip(rlist, ablist)):
                        poss_init_pts.append(ablist)
        verbose(f'{num_tries = }')
        m += 1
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

def improve_parallel(i0):
    """
    Digit by digit improvement as in Kadziela's algorithm.
    """
    global par_data

    K = par_data['K']
    Cp = par_data['Cp']
    fp = par_data['fp']
    fp_prec = par_data['fp_prec']
    ell = par_data['ell']
    roots = par_data['roots']
    step = par_data['step']
    naive = par_data['naive']
    aggressive = par_data['aggressive']
    transf = par_data['transf']
    balls = par_data['balls']

    if naive:
        aggressive = False
    pp = K.uniformizer()
    k = Cp(pp).valuation()
    # ell = 1 + fp_prec[-1] - Cp(self._fixed_points[-1]).valuation() // k
    rroots = list(reversed(roots))

    fixed_points = [o.lift_to_precision(K.precision_cap()) for o in fp]

    residues = [o.lift_to_precision(K.precision_cap()) for o in K.residue_system()]
    if min(fp_prec) <= 6:
        naive = True

    num_tests = 0
    for vec in (o for i, o in \
                     enumerate(iter(cartesian_product_iterator([residues for _ in fixed_points])))\
                     if i % step == i0):
        num_tests += 1
        new_fixed_points = [o + eps * pp**(t+1) + i * pp**(t+2) for o, eps, t, i in zip(fixed_points, vec, fp_prec, NN)]
        gens_Gamma = fixed_points_to_gens(new_fixed_points)
        sg = gens_Gamma[-1] # Warning: if sg convention changes, this will break!
        gens_W = [si * sg for si in gens_Gamma if si != sg]
        gens = gens_W
        if aggressive:
            keep_generators = True
            verb_level = get_verbose()
            set_verbose(0)
            if transf is not None:
                gens = [wd(gens) for wd in transf]
            set_verbose(verb_level)
        else:
            keep_generators = False
            balls = None

        kt = k * max(fp_prec)
        G = None
        Th = lambda z, recursive=False : theta(gens_Gamma, kt, a=0,b=1,z=z)        
        if not naive:
            G = SchottkyGroup(Cp, gens, balls=balls, keep_generators=keep_generators, transformation=transf, parameters=None, check=False)
            try:
                Bs = schottky_balls(G) # This changes generators for G!
                if not aggressive:
                    test_fundamental_domain(G.generators(), Bs)
                Th = G.theta(kt, a=0, b=1, s=sg, improve=True)                
            except RuntimeError as e:
                if 'fractional' in str(e):
                    raise ValueError('Cp should be enlarged.')
                if aggressive:
                    raise RuntimeError
                else:
                    verbose(f'Naive lifting, {kt = }')
                    G = None

        try:
            # verbose('Evaluating theta...')
            vals = ((Cp(1) * Th(Cp(1) * x, recursive=False)-r).valuation() // k for x, r in zip(reversed(new_fixed_points), rroots))
            minvals = (((Cp(1) * o).valuation() // k + (ell + 1) ) for o in rroots)
            test = all(v >= minv for v, minv in zip(vals, minvals))
            # verbose('..done')
        except (PrecisionError, ZeroDivisionError):
            continue
        if test:
            good_new_fixed_points = deepcopy(new_fixed_points)
            return (num_tests, good_new_fixed_points, gens_W, G)
    return (num_tests,)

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
    sage: for S0, sigma in cartesian_product_iterator([list(Subsets(rlist,3)), SymmetricGroup(3)]):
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
    def __init__(self, pol, base = None, Cp = None, **kwargs):
        initial_fixed_points = kwargs.get('initial_fixed_points', None)
        fixed_points_file = kwargs.pop('fixed_points_file', None)
        if isinstance(pol, list):
            K = base if base is not None else pol[0].parent()
            ans = sorted([K(o) for o in pol], key = lambda x : K(x).abs())
            x = K['x'].gen()
            pol = x*(x-1)*prod(ans)
        else:
            ans = None
        self._theta_G = dict()
        self.isodata = kwargs.get('isodata', None)
        if self.isodata is None:
            self.isodata = (1, 0, 0, 1, 1, 2)

        self.ncpus = kwargs.get('ncpus', cpu_count())
        self.W = None
        self.F = None

        # TODO: check that pol defines a Mumford Curve
        if base is None:
            K = pol.parent().base_ring()
        else:
            K = base
            pol = K['x'](pol)

        if Cp is None:
            self.Cp = K
        else:
            self.Cp = Cp
        speed_up_padic_inversion(K)
        speed_up_padic_inversion(self.Cp)

        # Make sure that 0 and 1 are roots. We don't evaluate p(1) to avoid a silly bug
        assert pol(0) == sum(pol.coefficients()) == 0

        if ans is None:
            badroots = [r for r,_ in pol.roots(K) if r not in [0,1]]
            ans = sorted(badroots, key = lambda x : K(x).abs())

        c1 = 0 < K(ans[0]).abs() < K(ans[1]).abs()
        c2 = all( K(ans[i]).abs() <= K(ans[i+1]).abs() for i in range(1, ZZ(len(ans))-1) )
        c3 = K(ans[-1]).abs() < 1
        if not (c1 and c2 and c3):
            raise ValueError(f'Polynomial has roots in wrong position {c1 = }, {c2 = }, {c3 = }. Valuations = {[o.valuation() for o in ans]}')
        # DEBUG: this is to test Enis' idea
        val_condition = kwargs.get('val_condition', None)
        if val_condition is not None:
            if K(ans[-1]).valuation() != val_condition:
                verbose(f'val_condition not passed, {K(ans[-1]).valuation()}')
                raise ValueError('Does not pass condition on last valuation')
            else:
                verbose(f'val_condition satisfied')
        # END DEBUG
        
        self._base_field = K
        self._roots = tuple([K(o) for o in ans])
        self._max_prec = min(K.precision_cap(), min((o.precision_absolute() for o in self._roots)))
        x = K['x'].gen()
        self._polynomial = prod(x - o for o in ans)
        
        if fixed_points_file is not None:
            try:
                tmp = load(fixed_points_file)
                if len(tmp) == 2:
                    self._fixed_points, _ = tmp
                else:
                    self._fixed_points = tmp
                K1 = self._fixed_points[0].parent()                    
                if not K.has_coerce_map_from(K1):                    
                    raise TypeError(f'Fixed points (defined over {K1}) cannot be coerced to base (={K}).')
                self._fixed_points = [K(o) for o in self._fixed_points]
                self._fixed_points_prec = tuple([o.precision_relative() for o in self._fixed_points])
                gens_Gamma = fixed_points_to_gens(self._fixed_points)
                sg = self.sg(gens_Gamma)
                self.gens_W = [si * sg for si in gens_Gamma if si != sg]
                self.W = make_schottky_group(self.Cp, self.gens_W)
                balls = self.W.balls()
                if any(b.radius not in ZZ for b in balls.values()):
                    self.W = make_schottky_group(self.Cp, self.W.generators()) # DEBUG!
                    _ = self.W.balls()
                return
            except FileNotFoundError: pass
        if initial_fixed_points is None:
            fixed_points_index = kwargs.pop('fixed_points_index',0)
            twins = find_initial_points_twins(self._roots, K) if len(self._roots) > 3 else []
            if len(twins) > 0:
                ifp, roots = twins[fixed_points_index]
                # theta(fixed point i) = root i: use the same order
                self._roots = tuple(roots)
                fixed_points_prec = tuple([o.valuation() for o in ifp])
                initial_fixed_points = tuple([K(o) for o in ifp])
            elif len(self._roots) > 3:
                mvec = tuple(K(o).valuation() for o in ans)
                ifp = find_initial_points_highgenus(self._roots, K, mvec)[fixed_points_index]
                fixed_points_prec = tuple([o.valuation() for o in ifp])
                initial_fixed_points = tuple([K(o) for o in ifp])
            else:
                ifp, fixed_points_prec = find_initial_points(self._roots, K)[fixed_points_index]
                initial_fixed_points = tuple([K(o) for o in ifp])
        else:
            initial_fixed_points = tuple([K(o) for o in initial_fixed_points])
            fixed_points_prec = tuple([o.valuation() for o in initial_fixed_points])
        gens_Gamma = fixed_points_to_gens(initial_fixed_points)
        sg = self.sg(gens_Gamma)
        self.gens_W = [si * sg for si in gens_Gamma if si != sg]
        balls = None
        # self.W = SchottkyGroup(self.Cp, self.gens_W, keep_generators=False)
        initialize_W = kwargs.get('initialize_W', False)
        if initialize_W:
            self.initialize_W(initial_fixed_points)
        verbose(f'{fixed_points_prec = }')
        self._fixed_points_prec = fixed_points_prec
        self._fixed_points = initial_fixed_points
        if fixed_points_file is not None:
            self.save(fixed_points_file)

    def initialize_W(self, initial_fixed_points=None):
        if initial_fixed_points is None:
            initial_fixed_points = self._fixed_points
        gens_Gamma = fixed_points_to_gens(initial_fixed_points)
        sg = self.sg(gens_Gamma)
        self.gens_W = [si * sg for si in gens_Gamma if si != sg]
        self.W = make_schottky_group(self.Cp, self.gens_W)
        balls = self.W.balls()
        if any(b.radius not in ZZ for b in balls.values()):
            self.W = make_schottky_group(self.Cp, self.W.generators()) # DEBUG!
            _ = self.W.balls()


    def divisor_from_projective_point(self, P):
        P = self.iso(P)
        assert P[2] != 0
        P = (P[0] / P[2], P[1] / P[2])
        return Divisors(self.Cp.cartesian_product(self.Cp))(P)
        

    def iso(self, xieta, isodata=None):
        if isodata is None:
            isodata = self.isodata
        if isinstance(xieta, list):
            xieta[:] = [renormalize_padic(t) for t in xieta]
        else:
            xieta = tuple(renormalize_padic(t) for t in xieta)
        if len(xieta) == 2 or (len(xieta) == 3 and xieta[2] != 0):
            if len(xieta) == 3:
                xieta[0] /= xieta[2]
                xieta[1] /= xieta[2]
            a, b, c, d, ee, deg = isodata
            ans = ((a*xieta[0] + b)/(denom := (c*xieta[0] + d)), (ee * xieta[1]) / denom**(deg // 2))
            return ans if len(xieta) == 2 else (ans[0], ans[1], 1)
        else:
            a, b, c, d, ee, deg = isodata
            return ((a*xieta[0] + b*xieta[2]), (ee * xieta[1]), (c*xieta[0] + d*xieta[2]))

    def iso_inv(self, xy, isodata=None):
        if isodata is None:
            isodata = self.isodata
        a, b, c, d, ee, deg = isodata
        x, y = xy
        xi = (d * x - b)/(-c*x + a)
        den = (c * xi + d)**(deg // 2)
        eta = y * den / ee
        assert self.iso((xi, eta), isodata=isodata) == xy
        return (xi, eta) if len(xy) == 2 else (xi, eta, 1)

    def _repr_(self):
        K = self.base_field()
        return f'Mumford Curve defined over {K}'
    
    def change_ring(self, phi, Cp=None):
        if Cp is not None:
            self.Cp = Cp
        try:
            K = phi.codomain()
        except AttributeError:
            K = phi

        self._base_field = K
        self._roots = tuple([phi(o) for o in self._roots])
        x = K['x'].gen()
        self._polynomial = prod(x - o for o in self._roots)
        self._fixed_points = [phi(o) for o in self._fixed_points]
        # self._fixed_points_prec = tuple([o.precision_relative() for o in self._fixed_points])
        # gens_Gamma = fixed_points_to_gens(self._fixed_points)
        # sg = self.sg(gens_Gamma)
        self.gens_W = [o.change_ring(self.Cp) for o in self.gens_W]
        balls = {i : b.change_ring(self.Cp) for i, b in self.balls.items()}
        self.W = SchottkyGroup(self.Cp, self.gens_W, balls=balls, transformation=self.W._transformation, keep_generators=True, check=False)
        self.balls = self.W.balls()
        # self.initialize_groups()
        del self.theta01
        self._theta_G = dict()

    def sg(self, glist=None):
        if glist is None:
            glist = self.generators()
        return glist[-1]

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
        return 3 + self.Cp.gen() + self.Cp.uniformizer()**3

    def max_prec(self):
        return self._max_prec

    def base_field(self):
        return self._base_field

    def roots(self):
        return self._roots

    def lift_x(self, x, prec=None, sign=1):
        r'''
        Lifts x to a point on the curve, to the given precision.
        Is no precision is given, lifts to the maximal precision.
        '''
        if prec is None:
            prec = self.max_prec()
        return (x, sign * self.polynomial()(x).sqrt())

    def _improve_old(self, naive=False, aggressive=True):
        ncpus = self.ncpus
        K = self.base_field()
        Cp = self.Cp
        pp = K.uniformizer()
        k = Cp(pp).valuation()
        fp = self._fixed_points
        fp_prec = self._fixed_points_prec
        ell = 1 + fp_prec[-1] - Cp(self._fixed_points[-1]).valuation() // k
        print(f'{ell}.', end=' ', flush=True)
        ans = None
        global par_data
        par_data = {\
            'K': K,
            'Cp' : Cp,
            'fp' : fp,
            'fp_prec' : fp_prec,
            'ell' : ell,
            'roots' : self.roots(),
            'step' : ncpus,
            'naive' : naive,
            'aggressive' : aggressive }
        par_data['transf'] = None
        par_data['balls'] = None

        if aggressive:
            try:
                par_data['transf'] = self._transformation
                par_data['balls'] = self.balls
            except AttributeError:
                aggressive = False

        with futures.ProcessPoolExecutor(max_workers=ncpus) as executor:
            # Iteration
            t0 = walltime()
            num_tests = 0
            future_dict = {executor.submit(\
                improve_parallel, i0) : i0 for i0 in range(ncpus)}
            for fut in futures.as_completed(future_dict):
                _ = future_dict[fut]
                res = fut.result()
                num_tests += res[0]
                if len(res) > 1:
                    ans = res
                    # Shut down pool
                    executor.shutdown(wait=False)
                    # Kill remaining child processes
                    kill_child_processes(os.getpid())
                    break
        if ans is None:
            raise RuntimeError('Could not lift!')
        # print('Doing nonparallel work...')
        _, good_new_fixed_points, gens_W, G = ans
        assert ans is not None
        t1 = walltime(t0)
        print(f'Finished in {t1:.2f}s after {num_tests} tests ({(walltime(t0) / num_tests):.2f}s/test)')
        self._fixed_points_prec = [o+1 for o in self._fixed_points_prec]
        self.gens_W = deepcopy(gens_W)
        if not naive: # DEBUG, should we do it always?
            Bs = schottky_balls(G) # This changes generators for G!
            test_fundamental_domain(G.generators(), Bs)
            self.balls = Bs
            self._transformation = G._transformation
            self.W = G
        else:
            self.W = None
        return good_new_fixed_points    

    def _improve(self, naive=False, aggressive=False):
        Cp = self.Cp
        K = self.base_field()
        pp = K.uniformizer()
        k = Cp(pp).valuation()
        fplist = self._fixed_points
        fp_prec = self._fixed_points_prec
        ell = 1 + fp_prec[-1] - (Cp(1) * self._fixed_points[-1]).valuation() // k
        print(f'{ell}.', end=' ', flush=True)
        m = k * max(fp_prec)
        roots = self.roots()
        n = len(fplist)
        gens_Gamma = fixed_points_to_gens(fplist)
        sg = gens_Gamma[-1] # Warning: if sg convention changes, this will break!
        gens_W = [si * sg for si in gens_Gamma if si != sg]
        old_fixed_points = vector(K, fplist)
        if aggressive:
            balls = self.balls
        else:
            balls = None
        if not naive:
            if balls is None:
                G = make_schottky_group(Cp, gens_W)
            else:
                G = SchottkyGroup(Cp, gens_W, balls=balls, keep_generators=False, transformation=None, parameters=None, check=True)
            if aggressive and balls is not None:
                assert balls == G.balls(), (balls, G.balls())
            else:
                balls = G.balls()
                if any(b.radius not in ZZ for b in balls.values()):
                    G = make_schottky_group(Cp, G.generators()) # DEBUG!
                    balls = G.balls()
                self.balls = balls
        else:
            G = None
            self.balls = None
        if naive:
            Th = lambda z, recursive=False : theta(gens_Gamma, max(fp_prec), a=0,b=1,z=z)
            self.F = None
        else:
            verbose('Computing theta...')
            Th = G.theta(k * max(fp_prec), a=0, b=1, s=sg, initial_F = self.F, improve=True, m=1, implementation='fixedpoint')
            verbose('done')
            self.F = Th.Fnlist[-1]
        verbose('Evaluating theta...')
        T = vector(Cp, [Th(fplist[i]).lift_to_precision() for i in range(n)])
        verbose('..done')
        J = approximate_jacobian(fplist, T, Cp)
        num = T - vector(Cp, roots)
        num_val = min([o.valuation() for o in num])

        if num_val <= 2 * J.determinant().valuation():
            raise PrecisionError('Hensel condition not satisfied')
        Jinv = (~J).apply_map(lambda x : x.lift_to_precision())
        self._fixed_points_prec = [o+1 for o in self._fixed_points_prec]
        self.W = None
        self.gens_W = gens_W
        ans = list(old_fixed_points - Jinv * num)
        if K != Cp:
            ans = [o.trace() / 2 for o in ans]
        return ans

    def _schottky_group_cached(self, gens_W):
        r'''
        Return the Schottky group generated by gens_W, in good position.

        Computing a fundamental domain is expensive, and once the fixed points
        are known to a precision larger than the radii of the balls it no longer
        changes. So reuse the one from the previous call (applying the same
        change of generators) as long as it passes test_fundamental_domain,
        and only recompute it when it does not.
        '''
        Cp = self.Cp
        cache = getattr(self, '_balls_cache', None)
        if cache is not None:
            words, balls = cache
            gens = gens_W
            for wlist in words:
                gens = [w(gens) for w in wlist]
            try:
                return SchottkyGroup(Cp, gens, balls=balls, keep_generators=True, check=True)
            except (RuntimeError, PrecisionError):
                pass
        G = make_schottky_group(Cp, gens_W)
        balls = G.balls()
        words = [list(G._transformation)]
        if any(b.radius not in ZZ for b in balls.values()):
            G = make_schottky_group(Cp, G.generators()) # DEBUG!
            balls = G.balls()
            words.append(list(G._transformation))
        self._balls_cache = (words, balls)
        return G

    def _theta_at_fixed_points(self, fplist, series_prec, tol, initial_F=None, max_steps=200):
        r'''
        Return the values of theta (for the group determined by fplist) at the
        points of fplist, together with the data needed to warm-start the next
        call. The theta function is improved until it has converged to
        valuation tol (or to the working precision).
        '''
        if not hasattr(ThetaOC, '_get_action_data'):
            raise RuntimeError('This needs a version of darmonpoints whose ThetaOC.improve supports tol')
        gens_Gamma = fixed_points_to_gens(fplist)
        sg = gens_Gamma[-1] # Warning: if sg convention changes, this will break!
        gens_W = [si * sg for si in gens_Gamma if si != sg]
        G = self._schottky_group_cached(gens_W)
        if initial_F is not None:
            # Pass plain lists, so that F can be reused with a different series
            # length. They are only a starting point for the iteration, so lift
            # them: otherwise the precision of the series computed with a shorter
            # length would limit the precision of the result.
            initial_F = {i : [o.lift_to_precision() for o in F._value[:series_prec]]
                         for i, F in initial_F.items()}
        Th = G.theta(series_prec, a=0, b=1, s=sg, initial_F=initial_F, improve=True,
                     m=max_steps, implementation='fixedpoint', tol=tol)
        T = vector(self.Cp, [Th(c) for c in fplist])
        return T, Th.Fnlist[-1]

    def _newton_fixed_points(self, m, **kwargs):
        r'''
        Compute the fixed points to relative precision m (or to the best
        precision that the working precision allows) by solving
        theta(fixed points) = roots with a quasi-Newton method.

        Compared to _improve, this:
        - computes theta with a series length tied to the precision that is
          needed, and not to the current precision of the fixed points (which
          capped the gain of each step to one digit),
        - reuses the fundamental domain from one step to the next,
        - uses a finite-difference Jacobian once the fixed points are accurate
          enough, so that each step gains many digits instead of the ~2 digits
          that the approximate Jacobian gives, and Broyden updates otherwise,
        - keeps track of the actual precision reached, and stops when it
          cannot be improved anymore.

        Optional keyword arguments:
        - series_prec: maximum length of the power series used for theta,
        - fd_step: valuation of the step used for the finite differences,
        - max_iterations: maximum number of Newton steps.
        '''
        Cp = self.Cp
        K = self.base_field()
        k = Cp(K.uniformizer()).valuation()
        n = len(self._fixed_points)
        roots = vector(Cp, self.roots())
        lift = lambda o : o.lift_to_precision()
        maxval = max(K(o).valuation() for o in self._fixed_points)
        # Absolute precision (in Cp) that we aim at
        target = k * (m + maxval)
        Pmax = kwargs.get('series_prec', min(target + 4, (3 * Cp.precision_cap()) // 4))
        fd_step = kwargs.get('fd_step', max(4, Pmax // 3))
        max_iterations = kwargs.get('max_iterations', 100)

        def evaluate(c, need, F):
            P = Pmax if need is Infinity else min(Pmax, need + 4)
            T, F = self._theta_at_fixed_points(c, P, need, initial_F=F)
            verbose(f'theta evaluated with {need = }, {P = }: precision {[o.precision_absolute() for o in T]}')
            return T, F

        def fd_jacobian(c, T, F, need):
            h = K.uniformizer()**ZZ(-((-fd_step) // k))
            cols = []
            for j in range(n):
                cj = list(c)
                cj[j] = cj[j] + h
                Tj, _ = evaluate(cj, need, F)
                cols.append((Tj - T) / Cp(h))
            return matrix(Cp, cols).transpose().apply_map(lift)

        c = [K(o) for o in self._fixed_points]
        need = k * max(self._fixed_points_prec) + 8
        T, F = evaluate(c, need, getattr(self, '_newton_F', None))
        J = approximate_jacobian(c, T, Cp)
        did_fd = False
        history = []
        for _ in range(max_iterations):
            delta = (~J).apply_map(lift) * (T - roots) # Keeps track of the precision of T
            dvals = [o.valuation() for o in delta]
            dv = min(dvals)
            print(f'{dv}.', end=' ', flush=True)
            verbose(f'correction valuations: {dvals}, precisions: {[o.precision_absolute() for o in delta]}')
            cnew = [ci - lift(di) for ci, di in zip(c, delta)]
            if K != Cp:
                cnew = [o.trace() / 2 for o in cnew]
            cnew = [lift(K(o)) for o in cnew]
            stalled = len(history) > 0 and dv <= history[-1]
            if dv >= target or (stalled and did_fd):
                gain = max(dv - history[-1], 0) if history else 0
                precs = [min(o.precision_absolute(), v + gain, ci.precision_absolute())
                         for o, v, ci in zip(delta, dvals, cnew)]
                c = cnew
                break
            history.append(dv)
            if not did_fd and (dv >= fd_step or stalled):
                need = 2 * fd_step + 6
                T, F = evaluate(cnew, need, F)
                J = fd_jacobian(cnew, T, F, need)
                did_fd = True
            else:
                need = Infinity if did_fd else dv + 8
                Tnew, F = evaluate(cnew, need, F)
                # Broyden update (the ultrametric version of the least change secant update)
                s = vector(Cp, cnew) - vector(Cp, c)
                y = Tnew - T
                i0 = min(range(n), key=lambda i : s[i].valuation())
                if s[i0] != 0:
                    u = vector(Cp, n)
                    u[i0] = ~s[i0]
                    J = (J + (y - J * s).column() * u.row()).apply_map(lift)
                T = Tnew
            c = cnew
        else:
            raise RuntimeError(f'Newton iteration did not converge after {max_iterations} steps')
        self._fixed_points = c
        self._fixed_points_prec = tuple(ZZ(o) // k for o in precs)
        gens_Gamma = fixed_points_to_gens(c)
        sg = gens_Gamma[-1] # Warning: if sg convention changes, this will break!
        self.gens_W = [si * sg for si in gens_Gamma if si != sg]
        self.W = None
        self._newton_F = F
        return c

    def fixed_points(self, m=-1, **kwargs):
        r'''
        Return the fixed points, computed to relative precision m.

        By default (method='newton') they are computed with
        _newton_fixed_points. If the requested precision is not attainable with
        the working precision, a warning is issued and the best possible
        approximation is returned. Use method='legacy' for the old iteration.
        '''
        K = self.base_field()
        naive = kwargs.get('naive', False)
        aggressive = kwargs.get('aggressive', False)
        method = kwargs.get('method', 'newton')
        if method not in ('newton', 'legacy'):
            raise ValueError("method must be 'newton' or 'legacy'")
        def current_precision():
            return min(self._fixed_points_prec) - max(o.valuation() for o in self._fixed_points)
        # When the fixed points are not accurate enough, they need not define
        # a Schottky group (so the Newton method cannot be used yet). In that
        # case do naive improvement steps, and retry Newton after each of them.
        max_newton_attempts = kwargs.get('max_newton_attempts', 10)
        newton_attempts = 0
        while method == 'newton' and not naive and current_precision() < m \
           and not getattr(self, '_fixed_points_saturated', False):
            t0 = walltime()
            newton_attempts += 1
            try:
                self._newton_fixed_points(m, **kwargs)
            except (PrecisionError, ZeroDivisionError, RuntimeError) as e:
                if 'fractional' in str(e):
                    raise RuntimeError('Try replacing Cp with a bigger (quadratic ramified) extension')
                if newton_attempts >= max_newton_attempts:
                    print(f'Newton iteration failed ({e}), using the legacy method')
                    method = 'legacy'
                    naive = True
                    break
                print(f'Newton iteration failed ({e}), doing a naive step first')
                try:
                    self._fixed_points = self._improve(naive=True)
                except (PrecisionError, ZeroDivisionError) as e:
                    print('Using old method', str(e))
                    self._fixed_points = self._improve_old(naive=True, aggressive=False)
            else:
                print(f'Finished in {walltime(t0):.2f}s (precision {current_precision()})')
                if current_precision() < m:
                    self._fixed_points_saturated = True
                    warn(f'Could only compute the fixed points to precision {current_precision()} '
                         f'(requested {m}): this is the most that the working precision of '
                         f'{self.Cp} allows. Increase it to get more digits.')
        while (method == 'legacy' or naive) and current_precision() < m:
            aggresive = False
            try:
                ans = self._improve(naive=naive, aggressive=aggressive)
                self._fixed_points = ans
            except RuntimeError as e:
                if 'fractional' in str(e):
                    raise RuntimeError('Try replacing Cp with a bigger (quadratic ramified) extension')
                verbose(f'Error during improvement step: {str(e)}')
                if naive:
                    raise
                # Retrying the same step would fail again: switch to naive
                print(f'Improvement step failed ({e}), switching to naive')
                naive = True
                aggressive = False
                continue
            except (PrecisionError, ZeroDivisionError) as e:
                print('Using old method', str(e))
                ans = self._improve_old(naive=True, aggressive=False)
                self._fixed_points = ans
            except KeyboardInterrupt:
                naive = not naive
                print(f'Switching to {"naive" if naive else "overconvergent"}...')
                sleep(1)
                continue

        if self.W is None:
            self.W = make_schottky_group(self.Cp, self.gens_W)
            balls = self.W.balls()
            if any(b.radius not in ZZ for b in balls.values()):
                self.W = make_schottky_group(self.Cp, self.W.generators()) # DEBUG!
                _ = self.W.balls()
        self.gens_W = self.W.generators()
        self.balls = self.W.balls()
        self._transformation = self.W._transformation
        return self._fixed_points

    @lazy_attribute
    def balls(self):
        return self.W.balls()

    @lazy_attribute
    def _transformation(self):
        Bs = self.balls
        return self.W._transformation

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

    def generators(self, m=-1, **kwargs):
        return fixed_points_to_gens(self.fixed_points(m, **kwargs))

    def initialize_groups(self, m=-1, **kwargs):
        try:
            _ = self.generators(m, **kwargs)
        except AttributeError:
            if m == -1:
                raise ValueError('Set parameter m to a positive value')
        try:
            self.initialize_theta01(m)
        except RuntimeError:
            print('Could not compute theta01, things will not work later. You can try to fix it and call self.initialize_theta01(m) later.')
            return
                   
    def initialize_theta01(self, m):
        sg = self.sg()
        self.theta01 = self.W.theta(m, a=0, b=1, s=sg, improve=True)

    @cached_method
    def genus(self):
        return ZZ((len(self._fixed_points)+3)//2) - 1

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
        z = self.W.to_fundamental_domain(z)[0]
        naive = kwargs.get('naive', False)
        if naive:
            return self.W.theta_naive(m, a, b, z=z, s=self.sg(generators))
        if (a,b) == (0, 1):
            th = self.theta01
        else:
            th = self.W.theta(m, a, b, s=self.sg(generators), **kwargs)
        return th(z)


    def theta_G(self, m):        
        try:
            return self._theta_G[m]
        except KeyError:
            pass
        DK = Divisors(self.Cp)
        fixed_points = [0] + list(o for o in self.fixed_points(m) if o != 1) + [Infinity, 1]
        for i, g in enumerate(self.generators()):
            assert act(g, fixed_points[2*i]) == fixed_points[2*i]
            assert act(g, fixed_points[2*i+1]) == fixed_points[2*i+1]        
        sg = self.sg()
        D = DK([(1, act(sg**(i % 2), o)) for i,o in enumerate(fixed_points)] + [(-len(fixed_points), 1)])
        D = self.W.find_equivalent_divisor(D)
        ThetaG = self.W.theta(m, a=D, improve=True)
        base = self.W.to_fundamental_domain(self.good_a()+7)[0]
        sgb = self.W.to_fundamental_domain(act(sg, base))[0]
        minus_one = ThetaG(DK([(1, sgb), (-1, base)]))
        if minus_one != -1:
            warn(f'Possible precision loss: {1 + minus_one} should be zero')

            
        self._theta_G[m] = ThetaG
        return ThetaG

    def H_fc(self, z, m, **kwargs):
        base = kwargs.get('base', None)
        if base is None:
            base = self.W.to_fundamental_domain(self.good_a()+7)[0]
        DK = Divisors(self.Cp)
        D = DK([(1,z), (-1, base)])
        return self.theta_G(m)(D)

    def polynomial_depleted(self):
        return self._polynomial

    def polynomial(self, m=None, **kwargs):
        pd = self.polynomial_depleted()
        x = pd.parent().gen()
        return  (x-1) * x * pd

    @cached_method
    def scaling_factor(self, m=None, a=ZZ(0), b=ZZ(1), **kwargs):
        '''
        Returns c such that H^2 = c f(F)
        '''
        pol = self.polynomial()
        if m is None:
            m = min(self._fixed_points_prec) - max(o.valuation() for o in self._fixed_points)
        z = kwargs.pop('z', None)
        if z is None:
            # A random z can land where pvalue is indistinguishable from zero,
            # so every draw, including the first, goes through the retry loop.
            ans = None
            while ans is None or ans.precision_relative() < m:
                z = self.W.to_fundamental_domain(self.Cp.random_element())[0]
                pvalue = pol(self.F_fc(z,m,a,b))
                val = pvalue.valuation()
                try:
                    ans = self.H_fc(z,m, **kwargs)**2 / pvalue
                except PrecisionError:
                    continue
        else:
            z = self.W.to_fundamental_domain(z)[0]
            pvalue = pol(self.F_fc(z,m,a,b))
            val = pvalue.valuation()
            verbose(f'Using given z for scaling factor, valuation = {val}', level=2)
            ans = self.H_fc(z,m, **kwargs)**2 / pvalue
        return ans

    def _residual_polynomial(self, Hxnum, v):
        r'''
        Residual polynomial of Hxnum along the Newton slope v: its nonzero roots
        in the residue field are the leading digits of the roots of Hxnum of
        valuation exactly v.
        '''
        L = Hxnum.base_ring()
        pi = L.uniformizer()
        kk = L.residue_field()
        coeffs = [c * pi**(v * i) for i, c in enumerate(Hxnum.list())]
        nonzero = [c for c in coeffs if c != 0]
        if not nonzero:
            return None
        w = min(c.valuation() for c in nonzero)
        reduced = []
        for c in coeffs:
            c = c / pi**w
            reduced.append(c.residue() if c.valuation() >= 0 else kk(0))
        return kk['s'](reduced)

    def _possible_slopes(self, x, a=0, b=1, irange=2, **kwargs):
        sg = self.sg()
        L = x.parent()
        sa = act(sg,a)
        sb = act(sg,b)
        H = 1
        t = L['x'].gen()
        for i in range(irange):
            for _, g in self.W.enumerate_group_elements(i):
                ga = act(g, a)
                gsa = act(g, sa)
                gb = act(g, b)
                gsb = act(g, sb)
                H *= (t - ga) * (t-gsa) / (t - gb) / (t - gsb)
        Hxnum = (H-x).numerator()
        Hxnum = Hxnum.monic()
        # verbose(f'{[o.valuation() for o in Hxnum]}')
        ans = sorted([ZZ(o) for o in Hxnum.newton_slopes(repetition=False)],key=lambda x:-x.abs())
        verbose(ans)
        # The Newton slopes only give the valuations of the roots of Hxnum. Their
        # leading digits are the roots of the residual polynomial, and those are
        # what the initial lift actually needs: the x-coordinate map reduces to a
        # degree 2 map, so for roughly half of the residues of x the leading digit
        # of z lives in the quadratic unramified extension and no amount of
        # guessing digits of the base residue field can ever reach it.
        digits = {}
        ext_only = {}
        lift = {o.residue(): o for o in self.Cp.residue_system()}
        kk = self.Cp.residue_field()
        try:
            kk2 = kk.extension(ZZ(2))
        except (NotImplementedError, ValueError):
            kk2 = None
        for v in ans:
            try:
                Pbar = self._residual_polynomial(Hxnum, v)
            except (PrecisionError, ValueError, ZeroDivisionError) as e:
                verbose(f'Could not compute residual polynomial for {v = }: {e}', level=2)
                continue
            if Pbar is None or Pbar.is_zero():
                continue
            roots = [r for r, _ in Pbar.roots() if not r.is_zero()]
            digits[v] = [lift[r].lift_to_precision() for r in roots]
            if kk2 is not None:
                nroots2 = len([r for r, _ in Pbar.change_ring(kk2).roots() if not r.is_zero()])
                if nroots2 > len(roots):
                    ext_only[v] = nroots2 - len(roots)
        verbose(f'leading digits per slope: { {v: len(d) for v, d in digits.items()} }')
        return ans, Hxnum, digits, ext_only

    def initial_lift_generator(self, x, a, b, valuation_range, Hx):
        valuation_range = sorted(list(set(valuation_range)),key =lambda x : x.abs())
        L = self.Cp
        pi = L.uniformizer()
        while True:
            z0 = L.random_element().unit_part()
            yield [(v, self.W.to_fundamental_domain(pi**v * z0)[0]) for v in valuation_range]


    def _initial_lift_Omega_old(self, x, a=0, b=1, valuation_range=None, Hx=None, **kwargs):
        assert valuation_range is not None
        ndigits = kwargs.pop('ndigits', 1)
        valuation_range = sorted(list(set(valuation_range)),key =lambda x : x.abs())
        L = self.Cp
        pi = L.uniformizer()
        initial_lift = kwargs.pop('initial_lift', None)
        if initial_lift is not None:
            zlist = [(L(initial_lift).valuation(), initial_lift)]
        else:
            zlist = []
        for i in valuation_range:
            for zvec in product(L.residue_system(), repeat=ndigits):
                z0 = sum(a.lift_to_precision()*pi**j for j, a in enumerate(zvec,start=i))
                if L(z0).valuation() == i:
                    zlist.append((i, z0 + pi**(i + ndigits + 2)))
        return zlist

    def _initial_lift_Omega(self, x, a=0, b=1, valuation_range=None, Hx=None, **kwargs):
        assert valuation_range is not None
        ndigits = kwargs.pop('ndigits', 1)
        valuation_range = sorted(list(set(valuation_range)),key =lambda x : x.abs())
        L = self.Cp
        pi = L.uniformizer()
        initial_lift = kwargs.pop('initial_lift', None)
        if initial_lift is not None:
            zlist = [(L(initial_lift).valuation(), initial_lift)]
        else:
            zlist = []
        for i in valuation_range:
            for zvec in product(L.residue_system(), repeat=ndigits):
                z0 = sum(a.lift_to_precision()*pi**j for j, a in enumerate(zvec,start=i))
                try:
                    x1 = self.F_fc(z0, 2*ndigits, a, b,**kwargs)
                except AssertionError:
                    continue
                if L(z0).valuation() == i and ((x1 - x).valuation() >=  x1.valuation()):
                    zlist.append((i, self.W.to_fundamental_domain(z0 + pi**(i + ndigits))[0]))
        return zlist

    def lift_weierstrass(self, x, m, tol=.9):
        x = self.Cp(x)
        pol = self.polynomial(m)
        if x.valuation() >= m:
            return 0
        elif (x-1).valuation() >= m:
            return Infinity
        try:
            i = next(i for i, o in enumerate(self._roots) if (x - self.Cp(o)).valuation() >= tol*m)
            return self.fixed_points()[i]
        except StopIteration:
            raise ValueError('Not a Weierstrass point')

    def try_lift(self, x, initial_lift, m, A=None):
        Th = self.theta01
        try:
            z = self.Cp(initial_lift).lift_to_precision()
            z = self.W.to_fundamental_domain(z)[0]
            oldnum = self.Cp(1)
            if A is None:
                A = Th.evaluate(z)  
            verbose(f'Trying to lift {x = } to {z = }')                
            while True:
                num = A - x
                if num.valuation() <= oldnum.valuation():
                    raise ValueError('Will not converge (valuation not increasing fast enough)')
                verbose(f'{num.valuation() = }', level=2)
                if A == 1 or A == 0:
                    raise ValueError(f'We are not lifting 0 or 1!')
                if num.valuation() < x.valuation():
                    raise ValueError('Not good')
                den = A * Th.eval_dlog(z)
                verbose(f'{num = }', level=1)
                verbose(f'{den = }', level=1)
                if num == 0 and z.add_bigoh(m) != 1:
                    return z
                if den.valuation() < -2*m:
                    raise ValueError(f'Derivative approaching infinity')
                z -= num.lift_to_precision()/den.lift_to_precision()
                z = self.W.to_fundamental_domain(z)[0]
                oldnum = num
                A = Th.evaluate(z)
        except (ValueError, PrecisionError, AssertionError) as e:
                verbose(str(e))
                raise ValueError(str(e))

    def _lift_near_pole(self, x, m, max_steps=60):
        r'''
        A preimage z of x under Theta = theta01, for v(x) < 0, by Newton's method on
        G(z) = 1/Theta(z) - 1/x, starting next to the pole z = 1 of Theta.

        x = oo is a branch point, so z = 1 is a Weierstrass point and the pole is
        double: Theta(z) = c/(z - 1)^2 + O((z - 1)^-1). The start is then
        z = 1 + sqrt(c/x), with c estimated as h^2 Theta(1 + h) for h about the size
        of z - 1; a simple pole (z = 1 + c/x) is tried next. The digit search of
        lift_x_to_Omega cannot do this: every candidate z with v(z - 1) too small
        gives the same v(Theta(z) - x) = v(x), so the tied candidates multiply by the
        size of the residue field each round until the search gives up.
        '''
        Th = self.theta01
        L = self.Cp
        pi = L.uniformizer()
        x = L(x)
        fd = lambda z: self.W.to_fundamental_domain(z)[0]
        errors = []
        for k in (2, 1):
            try:
                h = pi ** ((-x.valuation()) // k)
                c = h ** k * Th.evaluate(fd(1 + h))
                w = c / x
                w = w.sqrt() if k == 2 else w
                z = fd(1 + w.lift_to_precision())
                oldval = None
                for _ in range(max_steps):
                    A = Th.evaluate(z)
                    r = 1 - A / x
                    if r == 0 or r.valuation() >= m:
                        return z
                    val = r.valuation()
                    if oldval is not None and val <= oldval:
                        raise ValueError(f'stopped converging (v = {val})')
                    oldval = val
                    z = fd(z + (r / Th.eval_dlog(z)).lift_to_precision())
                raise ValueError('no convergence')
            except (ValueError, PrecisionError, ZeroDivisionError, ArithmeticError, NotImplementedError) as err:
                errors.append(f'pole of order {k}: {err}')
        raise ValueError('Newton near the pole failed (' + '; '.join(errors) + ')')

    def _isolating_branch_point(self, x):
        r'''
        (r, w) if x is closer to the finite branch point r = Theta(w) (0 or a root of
        the depleted polynomial; w its Weierstrass point in Omega) than any other branch
        point is to r, and None otherwise.
        '''
        L = self.Cp
        x = L(x)
        branch = [(L(0), L(0))] + [(L(r), L(w)) for r, w in zip(self._roots, self.fixed_points())]
        allpts = [r for r, _ in branch] + [L(1)]
        for r, w in branch:
            d = (x - r).valuation()
            sep = max((r - s).valuation() for s in allpts if s != r)
            if d > sep:
                return r, w
        return None

    def _lift_near_branch(self, x, m, r, w, max_steps=60):
        r'''
        A preimage z of x under Theta = theta01 for x close to the branch point
        r = Theta(w), by Newton's method from z = w + sqrt((x - r)/c), where
        Theta(z) - r = c (z - w)^2 + ... near the Weierstrass point w (c estimated as
        (Theta(w + h) - r)/h^2). The digit search of lift_x_to_Omega stalls there
        (N555-2 at p = 5: x at distance v = 12 from a branch point, the others at 8).
        '''
        Th = self.theta01
        L = self.Cp
        pi = L.uniformizer()
        x = L(x)
        fd = lambda z: self.W.to_fundamental_domain(z)[0]
        d = x - r
        errors = []
        # h must be small enough for Theta(w + h) - r = c h^2 (1 + O(h)) to give the
        # leading term of c, and not so small that the difference loses all precision.
        for k in [d.valuation() // 2 + j for j in (2, 4, 6, 0)]:
            try:
                h = pi ** k
                c = (Th.evaluate(fd(w + h)) - r) / h ** 2
                z = fd(w + (d / c).sqrt().lift_to_precision())
                oldval = None
                for _ in range(max_steps):
                    A = Th.evaluate(z)
                    num = A - x
                    if num == 0 or num.valuation() >= m:
                        return z
                    val = num.valuation()
                    if oldval is not None and val <= oldval:
                        raise ValueError(f'stopped converging (v = {val})')
                    oldval = val
                    z = fd(z - (num / (A * Th.eval_dlog(z))).lift_to_precision())
                raise ValueError('no convergence')
            except (ValueError, PrecisionError, ZeroDivisionError, ArithmeticError,
                    NotImplementedError) as err:
                errors.append(f'v(h) = {k}: {err}')
        raise ValueError('; '.join(errors))

    @cached_method
    def lift_x_to_Omega(self, x, m, a=0, b=1, **kwargs):
        """
        Lift the x-coordinate to the Omega domain using Hensel lifting.

        Parameters:
        x : The x-coordinate to be lifted.
        m : The target precision.
        a,b : The base points for Theta (default is 0, 1).

        Returns:
        The lifted x-coordinate in the Omega domain.
        """
        xinfo = kwargs.get('xinfo', str(hash(str(x)))[:10])
        try:
            return self.lift_weierstrass(x, m)
        except ValueError: pass
        # We use Hensel lifting
        # Ensure that a and b are 0 and 1 respectively, as the function is designed to work with these specific values.
        if (a,b) != (0,1):
            raise NotImplementedError
        try:
            Th = self.theta01
        except AttributeError:
            self.initialize_theta01(m)
            Th = self.theta01

        # Valuation of x in Cp (x may live in the base, with a different uniformizer)
        xval = self.Cp(x).valuation()
        if x.valuation() < 0:
            try:
                return self._lift_near_pole(x, m)
            except (ValueError, PrecisionError, ZeroDivisionError) as err:
                verbose(f'Newton near the pole failed for {xinfo = }: {err}; trying the digit search')
        else:
            near = self._isolating_branch_point(x)
            if near is not None:
                try:
                    return self._lift_near_branch(x, m, *near)
                except (ValueError, PrecisionError, ZeroDivisionError, ArithmeticError,
                        NotImplementedError) as err:
                    verbose(f'Newton near a branch point failed for {xinfo = }: {err}; trying the digit search')

        val_range, Hx, leading_digits, ext_only = self._possible_slopes(x, a=a, b=b, **kwargs)
        valuation_range = tuple(kwargs.pop('valuation_range', val_range))

        digits = [o.lift_to_precision(m) for o in self.Cp.residue_system()]
        pi = self.Cp.uniformizer()
        # Start from the leading digits predicted by the residual polynomial rather
        # than from every digit of the residue field. Falling back to all of them
        # only where the residual polynomial is uninformative.
        zlist = [(v, pi**v * d + pi**(v+1))
                 for v in valuation_range
                 for d in (leading_digits.get(v) or digits[1:])]
        n = 0
        # If x is close to a Weierstrass point, we can start with a simple lift
        if x.valuation() < 0:
            verbose('valuation < 0')
            zlist = [(0, 1 + pi * d + pi**2) for d in digits]
            n = 1
        # No special case for x.valuation() > 0: starting from pi*d + pi**2 caps
        # the valuation of z at 2, so points deeper in the disc around 0 could
        # never be reached. The generic start from _possible_slopes handles them.
        elif (x-1).valuation() > 0:
            verbose('x-1 valuation > 0')
            valuation_range = [v for v in valuation_range if v < 0]
            zlist = [(v, pi**v * d + pi**(v+1)) for v in valuation_range for d in digits[1:]]
            n = 0
        # Evaluate candidates with the already-converged theta01 object (correct to
        # precision m), rather than the naive product truncated to a fixed word
        # length: a fixed truncation caps the achievable precision independently of
        # how many digits of z are guessed, so the search below can never tell two
        # candidates apart once that precision ceiling is hit, and previously kept
        # refining digits forever without ever breaking the tie.
        Th_evaluate = lambda z : Th.evaluate(self.W.to_fundamental_domain(z)[0])
        # If digit refinement stops improving the best match for several rounds in a
        # row, the current valuation branch(es) are not converging (e.g. because the
        # initial valuation guess from _possible_slopes was off for this point), and
        # blindly adding more digits only multiplies the candidate set by the size of
        # the residue field each round. Bail out with a clear error instead of
        # growing that set forever. Near a ramification point of the x-coordinate
        # map the match only improves every other digit of z, so a converging
        # branch can stay flat for a few rounds; the limit scales with the
        # ramification index of Cp (6 for the ramified quadratic Cp of bsd_new).
        max_stall_rounds = kwargs.pop('max_stall_rounds', 2 * self.Cp.absolute_e() + 2)
        max_candidates = kwargs.pop('max_candidates', 200000)
        best_rval = None
        stall_count = 0
        # Only the generic start can fall back to every digit: the special starts
        # (x near infinity or near 1) choose their own candidates.
        full_digits = x.valuation() < 0 or (x - 1).valuation() > 0
        while True:
            vlist = []
            for v, z in tqdm(zlist):
                try:
                    vlist.append((v, z, A := Th_evaluate(z), (A - x).valuation()))
                except (AssertionError, PrecisionError):
                    pass
            if not vlist:
                raise ValueError(f'No valid candidates while lifting {xinfo = }')
            rval = max([o[-1] for o in vlist])
            if not full_digits and rval <= xval:
                # No candidate matches even the leading digit of x. The leading digits
                # predicted by _possible_slopes come from a truncated product for Theta
                # and can be wrong (N946-1 at p = 11: right slope, wrong digits); since
                # only the record candidates get refined, a wrong start is never left.
                # Try every digit at every slope once before refining.
                full_digits = True
                verbose(f'Leading digits gave no match for {xinfo = }; trying every digit', level=1)
                zlist = [(v, pi**v * d + pi**(v+1)) for v in valuation_range for d in digits[1:]]
                continue
            vlist = [o for o in vlist if o[-1] == rval] # Get record points
            verbose(f'{len(vlist)} candidates for {xinfo = } with {n = }, {rval = }', level=1)
            it = tqdm(vlist) if len(vlist) > 5 else vlist
            for v, z, A, _ in it:
                try:
                    return self.try_lift(x, z, m, A=A)
                except ValueError as e:
                    verbose(f'Failed to lift: {e}', level=2)
                    pass
            if best_rval is None or rval > best_rval:
                best_rval = rval
                stall_count = 0
            else:
                stall_count += 1
            if stall_count >= max_stall_rounds:
                if any(ext_only.get(v) for v in valuation_range):
                    raise ValueError(
                        f'The preimage of {xinfo = } is not defined over {self.Cp}: '
                        'the leading digit of z is a root of the residual polynomial '
                        'lying in the quadratic unramified extension. The x-coordinate '
                        'map reduces to a degree 2 map, so only about half of the '
                        'residues of x are attained over the base residue field. '
                        'Rebuild the curve over the quadratic unramified extension '
                        '(pass it as Cp).'
                    )
                raise ValueError(
                    f'lift_x_to_Omega stalled while lifting {xinfo = }: the best '
                    f'matching valuation ({best_rval}) stopped improving after '
                    f'{stall_count} extra rounds of digits (target precision {m}). '
                    'The initial valuation guess is likely wrong for this point.'
                )
            n += 1
            zlist = [(v, z + d * pi**(v + n)) for v, z, A, _ in vlist for d in digits]
            if len(zlist) > max_candidates:
                raise ValueError(
                    f'lift_x_to_Omega gave up while lifting {xinfo = }: candidate '
                    f'set grew past {max_candidates} without converging.'
                )

    @cached_method
    def lift_to_Omega(self, xy, m, a=0, b=1, **kwargs):
        verbose(f'Lifting {xy = }')
        x, y = xy
        try:
            ans = self.lift_weierstrass(x, m)
            assert y == 0
            return ans
        except ValueError: pass
        try:
            y1, y2 = self.polynomial()(self.Cp(x)).sqrt(all=True)
        except PrecisionError:
            raise RuntimeError('Looks like it is a Weierstrass point, something failed.')
        m1 =(y1**2 - y**2).valuation()
        if m1 < m:
            warn(f'The point {xy = } might not not a point on the curve: {m1 = } < {m = }')
        m1 = (y - y1).valuation()
        m2 = (y - y2).valuation()
        if  m1 > m2:
            y = y1
        else:
            y = y2
        z = None
        while True:
            try:
                z = self.lift_x_to_Omega(x, m, a, b, **kwargs)
                break
            except KeyboardInterrupt:
                print('Trying to lift x =', x)
                sleep(1)
        if z is None:
            print('x =', x)
            raise RuntimeError('Could not lift x-coordinate')
        z = self.W.to_fundamental_domain(z)[0]
        Hz0 = self.H_fc(z, 10, **kwargs) # DEBUG: harcoded...
        scaling_factor = self.Cp(1) * self.scaling_factor(m, a, b)
        root_sc = scaling_factor.sqrt()
        A = Hz0 / root_sc
        B = y
        ratio = A / B
        verbose(f'{ratio = }')
        ratio = ratio.add_bigoh(5) # DEBUG: sometimes we loose precision...
        sg = self.sg()
        if ratio == 1:
            return z
        elif ratio == -1:
            z = self.W.to_fundamental_domain(act(sg, z))[0]
            return z
        else:
            print(f'x = {xy[0]}')
            print(f'y = {xy[1]}')
            print(f'z1 = {z}')
            print(f'z2 = {act(sg, z)}')
            print(f'sc = {scaling_factor}')
            print(f'{Hz0 = }')
            print(f'{y = }')
            print(f'{ratio = }')
            assert 0

    @cached_method
    def periods(self, m, gens = None, **kwargs):
        if gens is None:
            gens = self.gens_W
        gens = [self.W.word_problem(o) for o in gens]
        M = self.W.period_matrix(m,**kwargs)
        n = M.nrows()
        ans = M.parent()(0)
        for i,gi in enumerate(gens):
            for j,gj in enumerate(gens[i:]):
                a = word_to_abelian(gi, n)
                b = word_to_abelian(gj, n)
                aMb = prod(M[i,j]**(a[i] * b[j]) for i in range(n) for j in range(n))
                ans[i,j+i] = aMb
                ans[j+i,i] = aMb
        return ans

    def half_periods(self, m, **kwargs):
        A, B, _, D = self.periods(m, **kwargs).list()
        q1 = D * B**-1
        q2 = A * B**-1
        q3 = B
        return (o.sqrt() for o in [q1, q2, q3])

    def igusa_clebsch_absolute_from_half_periods(self, m, **kwargs):
        hp = self.half_periods(m,**kwargs)
        return igusa_clebsch_absolute_from_half_periods(*hp,prec=m)

    def check_lambda_invertibility(self, m, rho, **kwargs):
        gens = tuple(kwargs.get('gens', self.W.generators()))
        mat = kwargs.get('mat', None)
        if mat is None:
            P = self.periods(m, gens=gens)
            mat = P.apply_map(lambda x : rho(x))
        try:
            mdet = mat.determinant()
            _ = ~mdet
        except PrecisionError:
            raise ValueError(f'Lambda-invertibility condition fails {mdet =}')

    ### 
    # L : (Cp^x)^2/Lattice  --> (Cp^x)^2 / ZZ^2 --> Cp^2
    #  We want the two-dimensional analogue to log_q() for elliptic curves (sending Tate parameter to 0)
    # log_q(x) =  log(x) - ord(x) (log(q) / ord(q)) if x = p^n x', q=up^r, 0 = log_q(u) + r log_q(p); log_q(p) = - log(u) / r
    # Linv = log() *  ord()^-1
    # L(xx) = log(xx) - Linv  * ord(xx)
    # If xx = (p1, p2), then log(xx) = (log(p1), log(p2)), ord(xx) = (ord(p1), ord(p2))
    # and L(xx) = (log(p1), log(p2)) - Linv * (ord(p1), ord(p2))
    # The choice of branch of log does not affect the output
    # Suppose that P = A ** P' ** B, which means that
    # log(P) = A log(P') B and similar for ord().
    # Then  L_{P'}(v) = (A^-1 * L_P * A) * v
    def abelian_integral(self, D, m, apply_iso=True, base=None, log=True):
        if apply_iso:
            Dl = D.apply_map(lambda x : self.lift_to_Omega(self.iso(x),m))
        else:
            Dl = D.apply_map(lambda x : self.lift_to_Omega(x,m))
        return self.abel_jacobi(Dl, m, log=log, base=base)

    def abel_jacobi(self, Dl, m, log=True, Lp=None, base=None):
        r"""
        base: the Omega-coordinate point subtracted (with multiplicity
        Dl.degree()) to reduce Dl to a degree-0 divisor before evaluating;
        defaults to the point 1. This choice is arbitrary but NOT
        harmless: the trace()/deg step below (projecting the u-function
        values from their native field K down to K's immediate base field,
        e.g. to match a target computed on the arithmetic-group side) can
        catastrophically lose precision via conjugate cancellation
        whenever Dl (hence the u-function values) lands on an "unfriendly"
        residue relative to that base point -- see omega_abelian_integral's
        docstring in darmonsurf.sage for the same phenomenon, confirmed
        there empirically. abel_jacobi used to silently return the
        collapsed low-precision result with no warning; it now raises
        PrecisionError instead (so callers can retry with a different
        base), exactly as omega_abelian_integral already does.
        """
        if base is None:
            base = 1
        if Dl.degree() != 0:
            Dl = Dl - Dl.degree() * Dl.parent()([(1, base)])
        gens = self.W.generators()
        v = vector([self.W.u_function(g, m, z=Dl) for g in gens])
        K = v.parent().base_ring()
        try:
            deg = K.degree()
        except NotImplementedError:
            deg = K.relative_degree()
        vnew = v.apply_map(lambda x : x.trace() / deg)
        if vnew == v:
            v = vnew
        else:
            min_prec = min(x.precision_relative() for x in vnew)
            threshold = max(2, (m // deg) // 2)
            if min_prec < threshold:
                raise PrecisionError(
                    f"abel_jacobi: trace()/{deg} only kept {min_prec} digits "
                    f"of relative precision (need >= {threshold}) -- the "
                    "divisor (relative to the chosen base point) landed on "
                    "an unfriendly valuation residue mod the base-field "
                    "degree. Retry with a different `base` point."
                )
        if log:
            vlog = v.apply_map(lambda x : x.log(0))
            vord = v.apply_map(lambda x : x.ordp())
            if Lp is None:
                Lp = self.Lp(m)
            return vlog - Lp * vord
        else:
            return v


    @cached_method
    def Lp(self, m):
        Pmat = self.periods(m)
        K = Pmat.parent().base_ring()
        try:
            deg = K.degree()
        except NotImplementedError:
            deg = K.relative_degree()
        Pmatnew = Pmat.apply_map(lambda x : x.trace() / deg)
        if Pmatnew == Pmat:
            Pmat = Pmatnew
        Plog = Pmat.apply_map(lambda x : x.log(0))
        Pord = Pmat.apply_map(lambda x : x.ordp())
        return Plog * ~Pord

    def local_height(self, D, E, m, rho, **kwargs):
        r'''

        TESTS ::

        sage: pol = x*(x-1)*(x+5)*(x-125)*(x-195)
        sage: K = Qp(5,30)
        sage: Cp.<t> = K.extension(x^2-5)
        sage: X = MumfordCurve(pol, Qp(5, 30), Cp = Cp)
        sage: m = 18
        sage: X.initialize_groups(m)

        sage: # First test
        sage: Div = Divisors(K.cartesian_product(K))
        sage: D = Div([(1,X.lift_x(7,m)), (-1, X.lift_x(12,m))]) # warning: lifts change depending on precision (because sqrt does)
        sage: E = Div([(1,X.lift_x(-3,m)), (-1, X.lift_x(-18,m))])
        sage: ht1 = X.local_height(D, E, m, local_cyclotomic_hom)
        sage: ht2 = X.local_height(E, D, m, local_cyclotomic_hom)
        sage: assert ht1 == ht2
        sage: ht1
        2*5 + 4*5^2 + 3*5^3 + 2*5^4 + 4*5^5 + 4*5^6 + O(5^7)

        sage: # Second test
        sage: E = Div([(1,(1,0)),(-1, (0,0))])
        sage: X.lift_to_Omega((-5, 0), m)
        3*5 + 3*5^3 + 2*5^4 + 3*5^5 + 5^6 + 5^7 + 2*5^8 + 5^9 + O(5^10)
        sage: X.local_height(D, E, m, local_cyclotomic_hom)
        5 + 3*5^3 + 4*5^5 + 5^6 + 5^8 + O(5^9)
        sage: X.local_height(E, D, m, local_cyclotomic_hom)
        5 + 3*5^3 + 4*5^5 + 5^6 + 5^8 + O(5^9)

        sage: # Third test
        sage: X = MumfordCurve([-5,125,195], base=Qq(5**2, 30, names='b').extension(x^2-5,names='t'))
        sage: X.initialize_groups(7)
        sage: D = [X.lift_x(7), X.lift_x(10)]
        sage: E = [X.lift_x(4), X.lift_x(-3)]
        sage: X.local_height(D, E, 7, local_cyclotomic_hom)
        2*5^2 + O(5^3)
        sage: X.local_height(E, D, 7, local_cyclotomic_hom)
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
        sage: X0.local_height(D0, E0, m, local_cyclotomic_hom)
        3*5 + 2*5^2 + 4*5^3 + O(5^4)

        sage: D1 = [X1.lift_x(7), X1.lift_x(12)]
        sage: E1 = [X1.lift_x(-3), X1.lift_x(-18)]
        sage: X1.local_height(D1, E1, m, local_cyclotomic_hom)
        3*5 + 2*5^2 + 4*5^3 + O(5^4)

        sage: # First test with base change
        sage: m = 10
        sage: pol = x*(x-1)*(x+5)*(x-125)*(x-195)
        sage: K.<a> = Qp(5,30).extension(x^2 - 5)
        sage: Y = MumfordCurve(pol, base=K, embedding=K.hom([K.gen()]))
        sage: Y.initialize_groups(2*m)
        sage: D = [Y.lift_x(7,2*m), Y.lift_x(12,2*m)]
        sage: E = [Y.lift_x(-3,2*m), Y.lift_x(-18,2*m)]
        sage: ht1 = Y.local_height(D, E, 2*m, local_cyclotomic_hom)
        sage: ht2 = Y.local_height(E, D, 2*m, local_cyclotomic_hom)
        sage: assert ht1 == ht2
        sage: ht1
        3*5 + 2*5^2 + 4*5^3 + O(5^4)
        '''
        # Allow for old list format
        if type(D) is list and type(E) is list:
            assert len(D) == 2 and len(E) == 2
            K = D[0][1].parent() # parent of y-coordinate
            Div = Divisors(K.cartesian_product(K))
            D = Div([(1,tuple(D[0])), (-1, tuple(D[1]))])
            E = Div([(1,tuple(E[0])), (-1, tuple(E[1]))])
            return self.local_height(D, E, m, rho, **kwargs)
        apply_iso = kwargs.get('apply_iso', True)
        if apply_iso:
            Div = D.parent()
            new_data = [(n, self.iso(D._ptdict[hP])) for hP, n in D._data.items()]
            D = Div(new_data)
            new_data = [(n, self.iso(E._ptdict[hP])) for hP, n in E._data.items()]
            E = Div(new_data)            
            # D = D.apply_map(lambda x : self.iso(x))
            # E = E.apply_map(lambda x : self.iso(x))
        gens = tuple(kwargs.get('gens', self.W.generators()))
        # The period matrix does not depend on the random base point of
        # SchottkyGroup.period_matrix (with darmonpoints from commit f324ed1 on;
        # before it, an unlucky base point could give a matrix that was wrong
        # beyond a few digits while reporting full precision).
        P = kwargs.pop('period_matrix', None)
        if P is None:
            P = self.periods(m, gens=gens)
        mat = P.apply_map(lambda x : rho(x.lift_to_precision()))
        self.check_lambda_invertibility(m, rho, mat=mat)
        assert D.degree() == 0
        assert E.degree() == 0

        Dl = D.apply_map(lambda xy : self.lift_to_Omega(xy, m, **kwargs).lift_to_precision())
        El = E.apply_map(lambda xy : self.lift_to_Omega(xy, m, **kwargs).lift_to_precision())
        v1 = vector([rho(self.W.u_function(g, m, z=Dl, **kwargs).lift_to_precision()) for g in gens])
        verbose(f'{v1 = }', level=1)
        v2 = vector([rho(self.W.u_function(g, m, z=El, **kwargs).lift_to_precision()) for g in gens])
        verbose(f'{v2 = }', level=1)
        first = rho(self.W.theta(m, z=Dl, a=El, **kwargs).lift_to_precision())
        second = v1 * ~mat * v2
        verbose(f'{first = }', level=1)
        verbose(f'{second = }', level=1)
        ans = first - second
        return ans


def _convert_to_field(K, x):
    r'''
    Convert x into K, going through the base fields of K if the direct
    conversion is not implemented (e.g. Q_p into an Eisenstein extension of
    Q_{p^2}).
    '''
    try:
        return K(x)
    except (NotImplementedError, TypeError):
        B = K.base_ring()
        if B is K:
            raise
        return K(_convert_to_field(B, x))

def mumford_rep_to_div(P, L = None, roots=None):
    if L != None:
        P = (P[0].change_ring(L), P[1].change_ring(L))
    a = P[0]
    # print(f'{a= }')
    if roots is None:
        roots = a.roots()
    assert sum([rt[1] for rt in roots]) == a.degree()
    base_field = roots[0][0].parent() if L is None else L
    Div = Divisors(base_field.cartesian_product(base_field))
    D = Div([])
    for x_coord, e in roots:
        x_coord = _convert_to_field(base_field, x_coord)
        D += e * Div((x_coord, P[1](x_coord)))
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

def MySubsets(v, k):
    w = list(range(len(v)))
    for S in Subsets(w,k):
        yield [v[i] for i in S]

def restart_from_leading_terms(X, m):
    r'''
    A new MumfordCurve for the same branch points as X, whose fixed points start from the
    leading terms (c * pi^v) of the closed-form initial guess, initialized to precision m.

    The closed-form guess of find_initial_points is right to leading order, but its higher
    digits come from relations that only hold to leading order. For nested clusters (N845-10
    at p = 5: branch points of valuations 6, 4, 2) the group they generate fails the
    hyperbolicity test, so Newton's method cannot start and the naive steps do not recover.
    Truncated to the leading terms the generators do form a Schottky group, and the
    iteration converges.
    '''
    K = X.base_field()
    roots = list(X._roots)
    if len(roots) != 3:
        raise NotImplementedError('only for genus two')
    ifp, _ = find_initial_points(roots, K)[0]
    lead = tuple(K(o).add_bigoh(K(o).valuation() + 1).lift_to_precision() for o in ifp)
    x = X._polynomial.parent().gen()
    Y = MumfordCurve(x * (x - 1) * X._polynomial, base=K, Cp=X.Cp, isodata=X.isodata, ncpus=X.ncpus,
                     initial_fixed_points=lead, ans=roots)
    Y.initialize_groups(m)
    return Y


def MumfordCurve_from_polynomial(f, base = None, embedding= None, **kwargs):
    if base is None:
        base = f.parent().base_ring()
    speed_up_padic_inversion(base)
    x = f.parent().gen()
    # good_igusa = HyperellipticCurve(f).absolute_igusa_invariants_kohel()
    rlist = [o for o, e in f.change_ring(base).roots()]
    deg = f.degree()
    if len(rlist) < deg:
        raise NotImplementedError('Base not extended automatically')
    if len(rlist) == 5: # DEBUG this!
        for j, (S0, sigma) in enumerate(cartesian_product_iterator([list(MySubsets(rlist,2)), SymmetricGroup(2)])):
            S = sigma(S0)
            to_inf = Infinity
            to_zero, to_one = S
            try:
                newpol, isodata = find_good_model(f.change_ring(base), to_inf, to_zero, to_one, base=base)
            except NotImplementedError as e:
                print(f'Skipping {sigma} : {e}')
                continue
            try:
                kwargs['isodata'] = isodata
                X = MumfordCurve(newpol, base = base, embedding = embedding, **kwargs)
                return X
            except (AssertionError, ValueError, IndexError) as e:
                continue
    else:
        # assert len(rlist) == 6
        for j, (S0, sigma) in enumerate(cartesian_product_iterator([list(MySubsets(rlist,3)), SymmetricGroup(3)])):
            S = sigma(S0)
            to_inf, to_zero, to_one = S
            try:
                newpol, isodata = find_good_model(f.change_ring(base), to_inf, to_zero, to_one, base=base)
            except NotImplementedError as e:
                print(f'Skipping {sigma} : {e}')
                continue
            try:
                kwargs['isodata'] = isodata
                X = MumfordCurve(newpol, base = base, embedding = embedding, **kwargs)
                return X
            except (AssertionError, ValueError, IndexError) as e:
                continue
    raise RuntimeError('Could not find model')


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

def good_representatives(P1, P2, p, multiple_bound = 20, can_divs_bound = 30, K = None, prec=20):
    # Given points P1,P2 on the Jacobian of a hyperelliptic curve C:y^2=f(x)
    # over Q and a prime p compute
    # - a multiple n1*P1
    # - a multiple n2*P2
    # - a Q-divisor E1 = g/2*((s1, t1) + (s1, -t1))
    # - a Q-divisor E2 = g/2*((s2, t2) + (s2, -t2))
    #
    # such that the effective reduced divisors D_i representing n_i*P_i
    # - have degree g (TODO: Get rid of this)
    # - are in general position (i.e. no Weierstrass points in support)
    # - have disjoint support, not containing (s_i, +-t_i)
    # - have ptwise K-rational support, where K is the splitting field of f over Qp
    #
    # The output is [n1*P1, n2*P2], [n1,n2], [s1,s2].
    #
    # To compute the global p-adic height, use
    # h(P1,P2) = h(n1*P1, n2*P2)/(n1*n2)
    #  = h_p(D1-E1, D2-E2)/(n1*n2) + \sum_{q\ne p}h_q(D1-E1, D2-E2)/(n1*n2)
    #  where h_v is the local p-adic height at v, and q runs through all
    #  finite primes away from p.
    #
    #  Note: It's not a problem if g is odd and E1, E2 aren't really
    #  divisors, because the height pairing is Q-linear.
    assert P1.parent() == P2.parent()
    p = ZZ(p)
    assert p.is_prime()
    J = P1.scheme()
    C = J.curve()
    f, h = C.hyperelliptic_polynomials()
    assert h == 0
    if K is None:
        K = Qp(p, prec)
    assert sum(e for o, e in f.change_ring(K).roots()) == f.degree()
    Ps = []
    factors = []
    g = C.genus()
    def check_poly(g):
        if not g.is_squarefree():
            return False
        try:
            return sum(e for o, e in g.change_ring(K).roots()) == g.degree()
        except PrecisionError:
            return True
    
    for P in [P1, P2]:
        n = 0
        Q = J(0)
        while Q[0].degree() != g or f.gcd(Q[0]) != 1 or\
              not check_poly(Q[0]) or\
                any(Q[0].gcd(R[0]) != 1 for R in Ps):
            n += 1
            if n > multiple_bound:
                raise RuntimeError('Need larger multiple_bound. Or perhaps P is torsion?')
            Q += P
        Ps.append(Q)
        factors.append(n)
    ss = []
    s = 0
    while len(ss) < 2:
        s += 1
        if s > can_divs_bound:
            raise RuntimeError("Need larger can_divs_bound")
        if all(P[0](s) != 0 for P in Ps) and K(f(s)).is_square():
            ss.append(s)
    return Ps, factors, ss

def away_heights_cyclotomic(Ps, ss, p, prec, magma=None):
    r"""
     Given points Ps = (P1,P2) on the Jacobian of a hyperelliptic curve C:y^2=f(x)
     over Q, and integers ss = (s1, s2), and a prime p compute
         \sum_{q\ne p}h_q(D1-E1, D2-E2),
     where
     - D_i is the effective reduced divisor representing P_i
     - E_i is the Q-divisor g/2*((s_i, *) + (s_i, -*))
     - h_q is the local p-adic height at q for the cyclotomic character.
     - q runs through all finite primes away from p
    
     The local p-adic height h_q(D1-E1, D2-E2) is equal to
     (D1-E1, D2-E2)_q*log_p(q), where  (D1-E1, D2-E2)_q is the
     (Q-valued) intersection multiplicity.
  
     Output: \sum_{q\ne p}h_q(D1-E1, D2-E2) and the enumerated sequence
     containing all (D1-E1, D2-E2)_q that are nonzero
    """
    magma = get_magma(magma)
    assert Ps[0].parent() == Ps[1].parent()
    p = ZZ(p)
    assert p.is_prime()
    assert ss[0] != ss[1]
    J = Ps[0].scheme()
    C = J.curve()
    g = C.genus()
    Ps = [list(P) for P in Ps]
    assert all(a[0].degree() == g for a in Ps)
    f, h = C.hyperelliptic_polynomials()
    assert h == 0
    magma_query = f'''
    _<x> := PolynomialRing(Rationals());
    J := Jacobian(HyperellipticCurve({f}));
    ints := [[t[1], t[2]] : t in LocalIntersectionData(J!{Ps[0]}, J!{Ps[1]} : lambda := {ss[0]}, mu := {ss[1]}) | t[1] ne {p} and t[2] ne 0];
    print ints;
    '''
    ints = sage_eval(magma(magma_query))
    K = Qp(p, prec)
    sum_of_away_heights = -sum(K(v)*K(u).log() for u, v in ints)
    return sum_of_away_heights, ints


def _magma_field_and_poly_ring(K):
    r'''
    Magma lines defining K (QQ or an absolute number field) and K[x].
    '''
    if K is QQ:
        return '_<X> := PolynomialRing(Rationals());\nK := Rationals();\n_<x> := PolynomialRing(K);\n'
    a = K.variable_name()
    coeffs = [QQ(c) for c in K.defining_polynomial().list()]
    return (f'_<X> := PolynomialRing(Rationals());\n'
            f'K<{a}> := NumberField(Polynomial(Rationals(), {coeffs}));\n'
            f'_<x> := PolynomialRing(K);\n')


def away_heights_general(F, pairs, p, prec, away_model=None, magma=None):
    r'''
    Local p-adic heights (cyclotomic character) away from p of explicit
    divisors on the curve C : y^2 = F(x) over Q, deg F even (any genus).

    ``pairs`` is a list of (P, Q, lam, mu): P = (u_P, v_P), Q = (u_Q, v_Q) are
    Mumford representations (u monic over Q of even degree d, v^2 = F mod u,
    no root of u a root of F) and lam, mu are rational numbers with
    u_P(lam) u_Q(mu) != 0 and F(lam) F(mu) != 0. For each pair this returns

        sum_{q != p} h_q(D_P - (d_P/2) C_lam, D_Q - (d_Q/2) C_mu),

    where D_P is the effective divisor u_P(x) = 0, y = v_P(x) and C_lam is the
    fibre of x over lam (D_P - (d_P/2) C_lam has the class of
    D_P - (d_P/2) D_oo). These are the divisors Magma's LocalIntersectionData
    pairs; h_q(D, E) = -(D . E)_q log_p(q).

    ``away_model`` = (K, f0, 0, c) computes over the number field K instead,
    on the model y0^2 = f0(x) of C_K with y0 = c y / 2 (so c^2 F = 4 f0), and
    divides by [K : Q].

    Magma's LocalIntersectionData only supports models with h = 0: its
    finite_intersection uses f alone (the ideals u^2 - f(t) that locate the
    primes of intersection, and the local intersection numbers), so with
    h != 0 it silently drops intersections (seen on y0^2 + h0 y0 = f0 for the
    twist of X_0(41): the fibre terms at the primes dividing u_Q(lam) were
    missing). For curves Magma cannot handle, see away_heights_explicit.

    Returns the list of sums (in Q_p) and the raw Magma data.
    '''
    magma = get_magma(magma)
    p = ZZ(p)
    R = QQ['x']
    F = R(F)
    if away_model is None:
        K, f0, h0, c = QQ, F, R(0), QQ(2)
    else:
        K, f0, h0, c = away_model
    S = K['x']
    f0, h0, c = S(f0), S(h0), K(c)
    assert c**2 * F.change_ring(K) == h0**2 + 4 * f0, 'away_model is not a model of y^2 = F'
    if h0 != 0:
        raise NotImplementedError("Magma's LocalIntersectionData ignores h: use a model with h = 0")
    query = _magma_field_and_poly_ring(K)
    query += f'C := HyperellipticCurve({f0}, {h0});\nJ := Jacobian(C);\n'
    for idx, (P, Q, lam, mu) in enumerate(pairs):
        pts = []
        for u, v in (P, Q):
            u, v = R(u), R(v)
            assert u.is_monic() and u.degree() % 2 == 0
            assert (v**2 - F) % u == 0, 'not a point on y^2 = F'
            uK = u.change_ring(K)
            v0 = ((c * v.change_ring(K) - h0) / 2) % uK
            pts.append(f'elt<J | {uK}, {v0}, {u.degree()}>')
        query += (f'S := LocalIntersectionData({pts[0]}, {pts[1]} : lambda := {QQ(lam)}, mu := {QQ(mu)});\n'
                  f'for t in S do printf "%o;%o;%o;%o\\n", {idx}, '
                  + ('t[1]' if K is QQ else 'Norm(t[1])') + ', t[2], t[3]; end for;\n')
    # The output is framed by markers, with a line count, and parsed only in
    # between: after other Magma use in the same session (the Schottky and
    # period steps) the Sage interface was seen to drop the first output line,
    # silently losing a local term (N145-3 at p = 5: 3 log_p(3) in h(P1, P1)).
    query = ('print "<<BEGIN>>";\n_nlines := 0;\n'
             + query.replace('end for;\n', '_nlines +:= 1; end for;\n')
             + 'printf "<<END %o>>\\n", _nlines;\n')
    for attempt in range(3):
        out = magma(query)
        if 'rror' in out:
            raise RuntimeError(f'Magma failed in LocalIntersectionData:\n{out}')
        lines = [l.strip() for l in out.splitlines()]
        if '<<BEGIN>>' not in lines or not any(l.startswith('<<END ') for l in lines):
            continue
        b = lines.index('<<BEGIN>>')
        e = max(i for i, l in enumerate(lines) if l.startswith('<<END '))
        body = [l for l in lines[b + 1:e] if l]
        if len(body) == int(lines[e][6:-2]):
            break
    else:
        raise RuntimeError(f'incomplete output from Magma LocalIntersectionData:\n{out}')
    Kp = Qp(p, prec)
    deg = K.absolute_degree() if K is not QQ else 1
    sums = [Kp(0) for _ in pairs]
    raw = []
    for line in body:
        idx, nrm, a, b = [QQ(sage_eval(o)) for o in line.split(';')]
        raw.append((ZZ(idx), ZZ(nrm), a, b))
        if ZZ(nrm) % p == 0:
            continue
        sums[ZZ(idx)] -= Kp(a * b) * Kp(nrm).log() / deg
    return sums, raw


def _odd_part_log(n, p, Kp):
    r'''
    log_p of the part of the nonzero rational n prime to 2 p.
    '''
    n = QQ(n)
    return sum(e * Kp(q).log() for q, e in n.factor() if q not in (2, p))


def _intersection_odd(P, Q):
    r'''
    #Z[x]/(u_P, u_Q, v_P - v_Q): its q-part has length (D_P . D_Q)_q at every
    odd prime q where y^2 = F is smooth (u monic over Z, v over Z).
    '''
    (uP, vP), (uQ, vQ) = P, Q
    R = ZZ['x']
    uP, vP, uQ, vQ = R(uP), R(vP), R(uQ), R(vQ)
    d = uP.degree()
    x = R.gen()
    rows = []
    for g in (uQ, vP - vQ):
        for k in range(d):
            r = (x**k * g) % uP
            rows.append([r[i] for i in range(d)])
    A = matrix(ZZ, rows)
    if A.rank() < d:
        raise ValueError('the divisors have common support')
    return prod(c for c in A.elementary_divisors() if c != 0)


def _intersection_at_2(P, Q, two_model):
    r'''
    (D_P . D_Q) at 2, normalized so that v(2) = 1: the intersection over the
    prime of K above 2 on the model y0^2 + h0 y0 = f0, y0 = (c y - h0(x))/2,
    divided by e(K/Q) (= the local height at 2 over Q, when the model is smooth
    there). Sum over pairs of geometric points of min(v(dx), v(dy0)).
    '''
    K, f0, h0, c = two_model
    R = QQ['x']
    (uP, vP), (uQ, vQ) = P, Q
    Kx = K['x']
    w = (Kx(R(uP)) * Kx(R(uQ)))
    M = w.splitting_field('w') if w.degree() > 0 else K
    if M.absolute_degree() == K.absolute_degree():
        M = K
    emb = K.embeddings(M)[0] if M is not K else (lambda t: t)
    Mx = M['x']
    h0M = Mx([emb(a) for a in Kx(h0).list()])
    cM = emb(K(c))
    Pr = M.primes_above(2)[0]
    e2 = M.ideal(2).valuation(Pr)
    def points(u, v):
        uM = Mx(R(u)); vM = Mx(R(v))
        pts = []
        for r, mult in uM.roots():
            y = vM(r)
            pts += [(r, (cM * y - h0M(r)) / 2)] * mult
        assert len(pts) == R(u).degree(), 'u does not split'
        return pts
    tot = QQ(0)
    for x1, y1 in points(uP, vP):
        for x2, y2 in points(uQ, vQ):
            dx, dy = x1 - x2, y1 - y2
            if dx == 0 and dy == 0:
                raise ValueError('the divisors have common support')
            vx = Infinity if dx == 0 else dx.valuation(Pr)
            vy = Infinity if dy == 0 else dy.valuation(Pr)
            tot += QQ(min(vx, vy)) / e2
    return tot


def away_heights_explicit(F, pairs, p, prec, two_model):
    r'''
    The same as away_heights_general, without Magma, for a curve y^2 = F(x)
    over Q (deg F even, F integral) such that
    - y^2 = F is smooth at every odd prime other than p, and
    - two_model = (K, f0, h0, c) is a model y0^2 + h0 y0 = f0 of C over the
      number field K, y0 = (c y - h0(x))/2, smooth at the primes above 2 (for
      instance the untwisted curve, when C is a quadratic twist that becomes
      good at 2 over K).
    The points must have u monic over Z and v over Z. At a prime q where the
    model is smooth the local height is -(D . E)_q log_p(q), with (D . E)_q the
    intersection number of the closures; by the projection formula for the
    finite map x, (D_P . C_mu)_q = v_q(u_P(mu)) and (C_lam . C_mu)_q =
    2 v_q(lam - mu), and (D_P . D_Q)_q is computed by _intersection_odd and
    _intersection_at_2.
    '''
    p = ZZ(p)
    R = QQ['x']
    F = R(F)
    assert all(c in ZZ for c in F.list())
    disc = ZZ(F.discriminant())
    bad = [q for q in disc.prime_divisors() if q not in (2, p)]
    if bad:
        raise NotImplementedError(f'y^2 = F has bad reduction at {bad}')
    K, f0, h0, c = two_model
    Kx = K['x']
    assert K(c)**2 * F.change_ring(K) == Kx(h0)**2 + 4 * Kx(f0), 'two_model is not a model of y^2 = F'
    Kp = Qp(p, prec)
    log2 = Kp(2).log()
    sums, raw = [], []
    for P, Q, lam, mu in pairs:
        (uP, vP), (uQ, vQ) = [(R(u), R(v)) for u, v in (P, Q)]
        dP, dQ = ZZ(uP.degree()), ZZ(uQ.degree())
        lam, mu = QQ(lam), QQ(mu)
        nPQ = _intersection_odd((uP, vP), (uQ, vQ))
        odd = (_odd_part_log(nPQ, p, Kp) - dQ / 2 * _odd_part_log(uP(mu), p, Kp)
               - dP / 2 * _odd_part_log(uQ(lam), p, Kp) + dP * dQ / 2 * _odd_part_log(lam - mu, p, Kp))
        i2 = (_intersection_at_2((uP, vP), (uQ, vQ), two_model) - QQ(dQ) / 2 * uP(mu).valuation(2)
              - QQ(dP) / 2 * uQ(lam).valuation(2) + QQ(dP * dQ) / 2 * (lam - mu).valuation(2))
        sums.append(-odd - i2 * log2)
        raw.append((int(nPQ), str(i2)))
    return sums, raw


def _sextic_discriminant(F):
    r'''
    Discriminant of F as a binary form of degree 6 (deg F = 5 or 6).
    '''
    F = QQ['x'](F)
    if F.degree() == 6:
        return F.discriminant()
    assert F.degree() == 5
    return F.leading_coefficient()**2 * F.discriminant()


def _local_intersection_smooth(q, P, Q, good_model):
    r'''
    (D_P . D_Q)_q on the model y0^2 + h0 y0 = f0 over Z, assumed smooth at q,
    for points (u, v) on y^2 = F with F = (4 f0 + h0^2) / c^2, y0 = (c y - h0)/2.

    Sum over pairs of geometric points (over a prime of the splitting field
    above q, normalized so that v(q) = 1) of the intersection of their
    closures: min(v(dx), v(dy0)) in the affine chart, min(v(dx'), v(dy0')) in
    the chart x' = 1/x, y0' = y0 / x^3 at infinity, and 0 when the points
    reduce into different charts.
    '''
    f0, h0, c = good_model
    R = QQ['x']
    f0, h0 = R(f0), R(h0)
    (uP, vP), (uQ, vQ) = [(R(u), R(v)) for u, v in (P, Q)]
    w = uP * uQ
    M = w.splitting_field('w')
    if M.absolute_degree() == 1:
        M = QQ
    Mx = M['x']
    Pr = M.primes_above(q)[0] if M is not QQ else None
    eq = M.ideal(q).valuation(Pr) if M is not QQ else 1
    val = (lambda t: Infinity if t == 0 else (t.valuation(Pr) if M is not QQ else QQ(t).valuation(q)))
    def points(u, v):
        pts = []
        for r, mult in Mx(u).roots():
            y0 = (QQ(c) * Mx(v)(r) - Mx(h0)(r)) / 2
            pts += [(r, y0)] * mult
        assert len(pts) == u.degree(), 'u does not split'
        return pts
    tot = QQ(0)
    for x1, y1 in points(uP, vP):
        for x2, y2 in points(uQ, vQ):
            if x1 == x2 and y1 == y2:
                raise ValueError('the divisors have common support')
            a1, a2 = val(x1) >= 0, val(x2) >= 0
            if a1 and a2:
                t = min(val(x1 - x2), val(y1 - y2))
            elif not a1 and not a2:
                t = min(val(1 / x1 - 1 / x2), val(y1 / x1**3 - y2 / x2**3))
            else:
                t = 0
            tot += QQ(t) / eq
    return tot


def _fibre_intersection_smooth(q, P, mu):
    r'''
    (D_P . C_mu)_q on a model smooth at q, mu a q-integral rational number:
    sum over the geometric points of D_P with q-integral x of v(x - mu).
    '''
    R = QQ['x']
    u = R(P[0])
    tot = QQ(0)
    for g, e in u.factor():
        if g.degree() == 1:
            r = -g[0]
            if r.valuation(q) >= 0:
                tot += e * QQ(r - mu).valuation(q)
            continue
        M = NumberField(g, 'r')
        r = M.gen()
        # a closed point of degree e_P f_P above each prime P: sum of the
        # normalized valuations over its geometric points = f_P v_P(r - mu)
        for Pr in M.primes_above(q):
            if r.valuation(Pr) >= 0:
                tot += e * Pr.residue_class_degree() * QQ((r - mu).valuation(Pr))
    return tot


def away_heights_by_prime(F, pairs, p, prec, good_model, magma=None):
    r'''
    Heights away from p as in away_heights_general, prime by prime:

    - at the primes q != p of good reduction of C, explicitly on good_model =
      (f0, h0, c), a model y0^2 + h0 y0 = f0 of C over Z with
      F = (4 f0 + h0^2) / c^2 (y0 = (c y - h0)/2), smooth at every such q;
    - at the primes of bad reduction, Magma's LocalIntersectionData on y^2 = F.

    Magma's local data at primes where y^2 = F is singular but C has good
    reduction (always 2, and the primes where F is not minimal) was found to
    depend on the model (N145-3 at p = 5: the substitution x -> 1/x changes the
    terms at 2 and 3), which made the regulator wrong.

    The explicit local term at q is
        (D_P . D_Q) - d_Q/2 (D_P . C_mu) - d_P/2 (D_Q . C_lam) + d_P d_Q/2 v_q(lam - mu)
    for integral lam, mu, and the height is minus it times log_p(q).
    Returns the sums and a list of (index, q, local term, source).
    '''
    p = ZZ(p)
    R = QQ['x']
    F = R(F)
    f0, h0, c = good_model
    f0, h0 = R(f0), R(h0)
    assert QQ(c)**2 * F == 4 * f0 + h0**2, 'good_model is not a model of y^2 = F'
    D = ZZ(_sextic_discriminant(4 * f0 + h0**2) / 2**12)
    bad = set(D.prime_divisors())
    _, mraw = away_heights_general(F, pairs, p, prec, magma=magma)
    Kp = Qp(p, prec)
    sums = [Kp(0) for _ in pairs]
    raw = []
    for idx, q, a, b in mraw:
        if q in bad and q != p:
            sums[idx] -= Kp(a * b) * Kp(q).log()
            raw.append((int(idx), int(q), str(a * b), 'magma'))
    for idx, (P, Q, lam, mu) in enumerate(pairs):
        (uP, vP), (uQ, vQ) = [(R(u), R(v)) for u, v in (P, Q)]
        lam, mu = QQ(lam), QQ(mu)
        assert lam in ZZ and mu in ZZ
        dP, dQ = ZZ(uP.degree()), ZZ(uQ.degree())
        # primes where some term can be nonzero
        cand = set()
        for n in [uP.resultant(uQ), uP.reverse().resultant(uQ.reverse()), uP(mu), uQ(lam), lam - mu]:
            n = QQ(n)
            if n != 0:
                cand |= set(n.numerator().prime_divisors())
        for g in (uP, vP, uQ, vQ):
            for t in g.list():
                cand |= set(QQ(t).denominator().prime_divisors())
        cand |= set(ZZ(q) for i, q, a, b in mraw if i == idx)
        for q in sorted(cand):
            if q == p or q in bad:
                continue
            t = (_local_intersection_smooth(q, (uP, vP), (uQ, vQ), (f0, h0, c))
                 - dQ / 2 * _fibre_intersection_smooth(q, (uP, vP), mu)
                 - dP / 2 * _fibre_intersection_smooth(q, (uQ, vQ), lam)
                 + dP * dQ / 2 * (lam - mu).valuation(q))
            if t != 0:
                sums[idx] -= Kp(t) * Kp(q).log()
                raw.append((int(idx), int(q), str(t), 'explicit'))
    return sums, raw


def _patched_lid_path():
    r'''
    Path of mylid.m, the patched copy of Magma's CrvHyp/height.m that provides
    MyArchimedeanPart (bsd_survey/tools/away_kummer/make_patched_lid.py). The
    environment variable MYLID overrides it; otherwise the file is built next to the
    script the first time it is needed, from the local Magma installation.
    '''
    path = os.environ.get('MYLID')
    if path:
        return path
    tools = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bsd_survey', 'tools', 'away_kummer')
    path = os.path.join(tools, 'mylid.m')
    if not os.path.exists(path):
        import subprocess
        subprocess.run([sys.executable if sys.executable else 'python3',
                        os.path.join(tools, 'make_patched_lid.py'), '-o', path], check=True)
    return path


def _away_candidate_primes(P, Q, lam, mu):
    r'''
    Primes q at which some term of the local intersection
    (D_P - (d_P/2) C_lam . D_Q - (d_Q/2) C_mu)_q can be nonzero on a model of
    y^2 = F that is smooth at q.
    '''
    R = QQ['x']
    (uP, vP), (uQ, vQ) = [(R(u), R(v)) for u, v in (P, Q)]
    cand = set()
    # D_P and D_Q meet at q only where x and y agree mod q: in the affine chart q
    # divides Res(u_P, v_P - v_Q) (also when u_P = u_Q, as for (P, iota P)); in the
    # chart at infinity (x' = 1/x, y' = y/x^3) the same with the reversed polynomials.
    xr = R.gen()
    w = vP - vQ
    w_inf = R(xr**3 * w(1 / xr)) if w != 0 else R(0)
    nums = [uP.resultant(uQ), uP.reverse().resultant(uQ.reverse()), uP(mu), uQ(lam), lam - mu]
    for a, b in [(uP, w), (uQ, w), (uP.reverse(), w_inf), (uQ.reverse(), w_inf)]:
        if b != 0 and a.degree() > 0:
            nums.append(a.resultant(b))
    for n in nums:
        n = QQ(n)
        if n != 0:
            cand |= set(n.numerator().prime_divisors()) | set(n.denominator().prime_divisors())
    for g in (uP, vP, uQ, vQ):
        for t in g.list():
            cand |= set(QQ(t).denominator().prime_divisors())
    return cand


def _split_logs(r, primes, digits, max_den=10**4, max_num=10**8):
    r'''
    Rationals n_q (q in primes) with r = sum n_q log q, found by an integer relation
    (pari lindep) and accepted only if the residual is below 10^-(digits - 20) and the
    coefficients are small; None otherwise.
    '''
    RF = r.parent()
    eps = RF(10)**(-(digits - 20))
    if abs(r) < eps:
        return {q: QQ(0) for q in primes}
    rel = pari([r] + [RF(q).log() for q in primes]).lindep()
    c = [ZZ(t) for t in rel]
    if c[0] == 0 or abs(c[0]) > max_den or max(abs(t) for t in c) > max_num:
        return None
    n = {q: QQ(-c[k + 1]) / c[0] for k, q in enumerate(primes)}
    if abs(r - sum(n[q] * RF(q).log() for q in primes)) > eps:
        return None
    return n


def away_heights_kummer(F, pairs, p, prec, magma=None, digits=120):
    r'''
    The same as away_heights_general, without regular models (genus 2): the local
    intersection numbers n_q at the bad primes come from the real canonical height.

    The Neron symbols of D_P - (d_P/2) C_lam and D_Q - (d_Q/2) C_mu over all places
    sum to the canonical height pairing, so

        sum_q n_q log q = -hhat(P, Q) - si,

    with hhat Magma's Kummer-surface height pairing (Mueller-Stoll, no regular
    models) and si the archimedean Neron symbol (MyArchimedeanPart, from the patched
    copy of Magma's height.m, see _patched_lid_path). At the primes q not dividing
    2 disc(F), y^2 = F is smooth and n_q is computed explicitly; the remaining sum,
    over the q | 2 disc(F), is split into its terms n_q log q by an integer relation
    at `digits` digits (_split_logs). Magma's LocalIntersectionData fails at some bad
    primes (assertions in its placement of points on the regular model, and "Fibre
    blowups over number fields not yet implemented"); on the cases where it works,
    the n_q found here agree with it prime by prime.

    Returns the sums (in Q_p) and a list of (index, q, n_q, source).
    '''
    magma = get_magma(magma)
    p = ZZ(p)
    R = QQ['x']
    F = R(F)
    assert F.degree() in (5, 6), 'genus 2 only'
    bad = sorted(set(ZZ(F.discriminant()).prime_divisors()) | {2})

    def elt(u, v):
        u, v = R(u), R(v)
        return f'elt<J | {u}, {v}, {u.degree()}>'
    query = (f'Attach("{_patched_lid_path()}");\n'
             f'_<x> := PolynomialRing(Rationals());\nJ := Jacobian(HyperellipticCurve({F}));\n'
             'print "<<BEGIN>>";\n')
    for P, Q, lam, mu in pairs:
        query += (f'PP := {elt(*P)}; QQ := {elt(*Q)};\n'
                  f'si := MyArchimedeanPart(PP, QQ : lambda := {QQ(lam)}, mu := {QQ(mu)}, Precision := {digits});\n'
                  f'hk := HeightPairing(PP, QQ : Precision := {digits});\n'
                  'printf "%o\\n", -hk - si;\n')
    query += 'print "<<END>>";\n'
    out = magma(query)
    if 'rror' in out:
        raise RuntimeError(f'Magma failed in the Kummer away heights:\n{out[-3000:]}')
    lines = [l.strip() for l in out.splitlines()]
    body = [l for l in lines[lines.index('<<BEGIN>>') + 1:lines.index('<<END>>')] if l]
    assert len(body) == len(pairs), out
    RF = RealField(int(digits * 3.33))
    Kp = Qp(p, prec)
    sums, raw = [], []
    for idx, ((P, Q, lam, mu), t) in enumerate(zip(pairs, body)):
        (uP, vP), (uQ, vQ) = [(R(u), R(v)) for u, v in (P, Q)]
        dP, dQ = ZZ(uP.degree()), ZZ(uQ.degree())
        lam, mu = QQ(lam), QQ(mu)
        terms = {}
        for q in sorted(_away_candidate_primes((uP, vP), (uQ, vQ), lam, mu)):
            if q in bad:
                continue
            n = (_local_intersection_smooth(q, (uP, vP), (uQ, vQ), (F, R(0), 2))
                 - dQ / 2 * _fibre_intersection_smooth(q, (uP, vP), mu)
                 - dP / 2 * _fibre_intersection_smooth(q, (uQ, vQ), lam)
                 + dP * dQ / 2 * (lam - mu).valuation(q))
            if n != 0:
                terms[q] = (QQ(n), 'explicit')
        rest = RF(t) - sum(n * RF(q).log() for q, (n, _) in terms.items())
        split = _split_logs(rest, bad, digits)
        if split is None:
            raise RuntimeError(f'Kummer away heights: {float(rest)} is not a small combination '
                               f'of log q, q in {bad} (pair {idx})')
        for q, n in split.items():
            if n != 0:
                terms[q] = (n, 'kummer')
        s = Kp(0)
        for q, (n, src) in sorted(terms.items()):
            raw.append((idx, int(q), str(n), src))
            if q != p:
                s -= Kp(n) * Kp(q).log()
        sums.append(s)
    return sums, raw


def _divisor_of_mumford(P, L, Div, p):
    r'''
    The effective divisor u(x) = 0, y = v(x) over L, for u splitting over L.
    '''
    u, v = P
    Qpbig = Qp(p, L.precision_cap())
    # Factor over Q first: rational roots are then exact, also when repeated (e.g.
    # u = (x - 1/2)^2), and only irreducible factors are passed to the p-adic root
    # finder, which fails on polynomials with repeated or very close roots.
    roots = []
    for g, mult in QQ['x'](u).factor():
        if g.degree() == 1:
            roots.append((-g[0] / g[1], mult))
            continue
        rg = g.change_ring(Qpbig).roots()
        if sum(e for _, e in rg) != g.degree():
            rg = g.change_ring(L).roots()
            if sum(e for _, e in rg) != g.degree():
                raise NotImplementedError(f'{u} does not split over {L}')
        roots.extend((r, e * mult) for r, e in rg)
    D = Div([])
    for r, e in roots:
        xr = _convert_to_field(L, r)
        D += e * Div((xr, QQ['x'](v).change_ring(L)(xr)))
    return D


def _fibre_divisor(F, lam, L, Div):
    xr = L(lam)
    t = F.change_ring(L)(xr).square_root()
    return Div((xr, t)) + Div((xr, -t))


def auxiliary_fibres(F, gens, p, count, start=2):
    r'''
    count distinct integers s, as small as possible, with F(s) a nonzero square
    in Q_p and u(s) != 0 for every generator (u, v) in gens.
    '''
    ans = []
    Kp = Qp(p, 20)
    s = start
    while len(ans) < count:
        for t in (s, -s):
            if len(ans) < count and F(t) != 0 and all(QQ['x'](P[0])(t) != 0 for P in gens) \
                    and Kp(F(t)).is_square():
                ans.append(t)
        s += 1
    return ans


def height_matrix_cyclotomic(X, L, m, F, gens, rho=None, away_model=None, magma=None, fibres=None, two_model=None,
                             good_model=None, away_fallback=None):
    r'''
    Cyclotomic p-adic height matrix of explicit points on J(C), C : y^2 = F(x)
    over Q with deg F even, in any genus.

    - X is the Mumford curve of F over L (MumfordCurve_from_polynomial).
    - gens is a list of Mumford representations (u, v) of the points: u monic of
      even degree d, splitting over Q_p, v^2 = F mod u; the point is the class of
      D - (d/2) D_oo.
    - away_model: see away_heights_general.
    - fibres: 2 * len(gens) auxiliary x-values (default: auxiliary_fibres).
    - two_model: if given, compute the heights away from p without Magma, by
      away_heights_explicit (y^2 = F smooth at the odd primes other than p,
      two_model smooth at 2).
    - good_model: if given, (f0, h0, c) as in away_heights_by_prime: explicit
      local heights at the primes of good reduction, Magma only at the bad ones.
    - away_fallback: 'kummer' to use away_heights_kummer (genus 2) when Magma's
      LocalIntersectionData fails; info['away_method'] says which method was used.

    Off the diagonal, h(P_i, P_j) pairs D_i - (d_i/2) C_{s_i} with
    D_j - (d_j/2) C_{s_j}. On it, the second divisor is replaced by the image
    of D_i under the hyperelliptic involution, (u, -v), which represents -P_i
    and has support disjoint from D_i: h(P_i, P_i) = -h(P_i, iota P_i).

    Returns the matrix and a dictionary with the local contributions.
    '''
    if rho is None:
        rho = local_cyclotomic_hom
    p = ZZ(L.residue_characteristic())
    R = QQ['x']
    F = R(F)
    gens = [(R(u), R(v)) for u, v in gens]
    rk = len(gens)
    aux = auxiliary_fibres(F, gens, p, 2 * rk) if fibres is None else list(fibres)
    lam, lam2 = aux[:rk], aux[rk:]
    entries = [(i, j) for i in range(rk) for j in range(i, rk)]
    pairs = []
    for i, j in entries:
        if i == j:
            u, v = gens[i]
            pairs.append((gens[i], (u, -v), lam[i], lam2[i]))
        else:
            pairs.append((gens[i], gens[j], lam[i], lam[j]))
    prec = L.precision_cap()
    away_method = None
    if two_model is not None:
        away, raw = away_heights_explicit(F, pairs, p, prec, two_model)
        away_method = 'explicit (two_model)'
    elif good_model is not None:
        away, raw = away_heights_by_prime(F, pairs, p, prec, good_model, magma=magma)
        away_method = 'explicit at good primes, Magma LocalIntersectionData at bad primes'
    else:
        try:
            away, raw = away_heights_general(F, pairs, p, prec, away_model=away_model, magma=magma)
            away_method = 'Magma LocalIntersectionData'
        except RuntimeError as err:
            if away_fallback != 'kummer' or away_model is not None:
                raise
            verbose(f'LocalIntersectionData failed, using the Kummer away heights: {str(err)[-300:]}')
            away, raw = away_heights_kummer(F, pairs, p, prec, magma=magma)
            away_method = 'Kummer (real canonical height, integer relation at the bad primes)'
    Div = Divisors(L.cartesian_product(L))
    H = {}
    info = {'auxiliary_fibres': (lam, lam2), 'away_raw': raw, 'entries': {}, 'away_method': away_method}
    for (i, j), (P, Q, s, t), h_away in zip(entries, pairs, away):
        DP = _divisor_of_mumford(P, L, Div, p) - (P[0].degree() // 2) * _fibre_divisor(F, s, L, Div)
        DQ = _divisor_of_mumford(Q, L, Div, p) - (Q[0].degree() // 2) * _fibre_divisor(F, t, L, Div)
        h_p = X.local_height(DP, DQ, m, rho)
        h = h_p + h_p.parent()(h_away)
        if i == j:
            h = -h
        H[i, j] = H[j, i] = h
        info['entries'][i, j] = {'at_p': h_p, 'away': h_away}
        verbose(f'h({i},{j}) = {h} (at p: {h_p}, away: {h_away})')
    Hmat = matrix(H[0, 0].parent(), rk, rk, [H[i, j] for i in range(rk) for j in range(rk)])
    return Hmat, info


@cached_function
def free_generators_g2(J, magma=None):

    # Compute generators of the Mordell-Weil group of a genus 2 Jacobian
    # over the rationals.
    # Requires magma version >= 2.25.
    magma = get_magma(magma)

    C = J.curve()
    f, h = C.hyperelliptic_polynomials()
    assert h == 0
    x = QQ['x'].gen()
    magma_query = f'''
    _<x> := PolynomialRing(Rationals());
    J := Jacobian(HyperellipticCurve({f}));
    A, psi, proved, finite_index := MordellWeilGroupGenus2(J);
    assert proved;  
    torsion_orders := [Order(A.i) : i in  [1..#Generators(A)] | Order(A.i) gt 0]; 
    torsion_bas := [psi(A.i) : i in [1..#torsion_orders]];
    free_gens := [psi(A.i) : i in [#torsion_bas+1..#Generators(A)]]; 
    gens := [];
    indices := [1 : i in [1..#free_gens]];
    for i in [1..#free_gens] do
        P := free_gens[i];
        while Degree(P[1]) ne P[3] do
            P +:= free_gens[i];
            indices[i] +:= 1;
        end while;
        gens[i] := P;
    end for;
    // assert #free_gens eq 2; // Need rank = 2
    index := &*indices;
    print gens, "cut", index;
    '''
    ans = magma(magma_query)
    ans = ans.split('cut')
    gens, index = [sage_eval(o, locals={'x': x}) for o in ans]

    #if gens[:2] == ">>":
    #    raise AssertionError('Rank should be 2')
    #ans = sage_eval(ans,locals={'x':x})
    assert all(o[0].degree() == o[-1] for o in gens)
    gens = [J(o[:2]) for o in gens]
    return gens, index

def global_height(X, L, P1, P2, m, local_character, **kwargs):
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

    sum_away_heights, ints = away_heights_cyclotomic(Ps, ss, p, m, **kwargs)
    fL = f.change_ring(L)
    D1, D2 = [mumford_rep_to_div(P, L, roots=[(r, e) for r, e in zip(rts, exps)]) for P, rts, exps in zip(Ps, Psr1, Psr2)]
    s1, s2 = ss
    t1, t2 = fL(s1).square_root(), fL(s2).square_root()
    Div = Divisors(L.cartesian_product(L))
    can_div1 = Div((s1,t1)) + Div((s1,-t1))
    can_div2 = Div((s2,t2)) + Div((s2,-t2))
    local_height_p = X.local_height((D1 - can_div1), (D2 - can_div2), m, local_character)
    print(f'{local_height_p = }')
    print(f'{sum_away_heights = }')
    return 1 / ZZ(prod(factors)) * (local_height_p + sum_away_heights)


def regulator_cyclotomic(J, X, L, m, gens=None, index=1, **kwargs):
    """
     Compute the Schneider regulator of the Jacobian J
     If a list of points is given, this computes the regulator of that
     list. Otherwise, when the genus is 2, it finds generators of the Mordell-Weil 
     group mod torsion and computes their regulator. 
     TODO: Check if X and J are compatible
     TODO: Allow other characters. Currently only cyclotomic character
     allowed, because of how local heights away from p are combined.
    """
    if gens is None:
        if J.curve().genus() > 2:
            raise NotImplementedError('If the genus is not 2, need to pass a list of points on the Jacobian')
        gens, index = free_generators_g2(J, **kwargs) # Generators of MW group mod Tors
    rk = len(gens)
    height_matrix = {}
    for i in range(rk):
        for j in range(rk):
   #         htij = global_height(X, L, J(*gens[i]), J(*gens[j]), m, local_cyclotomic_hom, **kwargs)
            htij = global_height(X, L, gens[i], gens[j], m, local_cyclotomic_hom, **kwargs)
            height_matrix[i,j] = htij    
    height_matrix = MatrixSpace(htij.parent(), rk, rk)(height_matrix)
    print(f'{height_matrix = }')
    #assert height_matrix.is_symmetric(), 'Height matrix not symmetric, this is a bug!'
    return height_matrix.determinant()/index**2, height_matrix, gens, index


def Jacobian_Hensel_log(i, j, depleted_fixed_points, derivatives):
    r'''
    fixed_points is the an approximation to the fixed points, including oo, 0, 1.
    The function compute T, the list of approximations to generators for Gamma, and the identity matrix.

    We return the formula

    \sum_{t \in T} \frac{1}{c_i - t_0} (\delta_ij - \frac{\partial t_0}{\partial c_j})
    - \sum_{t \in T} \frac{1}{c_i - t_1} (\delta_ij - \frac{\partial t_1}{\partial c_j})
    
    where depleted_fixed_points = [b_0,a_1, b_1, ..., a_{g-1}, b_{g-1}] (i, j run from 0 to 2g+1)
    and fixed_points = [c_0, c_1, ..., c_{2g+1}] = [0, b_0, a_1, b_1, ..., a_{g-1}, b_{g-1}, 1, oo]
    '''
    ai = depleted_fixed_points[i]
    ans = 0    
    for idx, t0, t1 in derivatives:
        if j in idx:
            der_t0_aj, der_t1_aj = idx[j]
        else:
            der_t0_aj = 0
            der_t1_aj = 0
        ans0 = 1 / (ai - t0) * ((1 if i == j else 0) - der_t0_aj)
        ans1 = 1 / (ai - t1) * ((1 if i == j else 0) - der_t1_aj)
        ans += ans0 - ans1
    return ans

def approximate_jacobian(fplist, T, Cp):
    r'''
    Approximation to the Jacobian of the map sending the fixed points fplist
    to the values T of theta at them. Only the contribution of the words of
    length at most 1 is taken into account (see Jacobian_Hensel_log).
    '''
    K = fplist[0].parent()
    n = len(fplist)
    all_fixed_points = [K(0)] + list(fplist) + [K(1), Infinity]
    derivatives = [(dict(), K(0), K(1))] + \
        [({2*k-1 : (2*b*b / (a+b)**2, (2-4*b+2*b*b) / (2 - a - b)**2),
        2*k : (2*a*a / (a+b)**2, (2-4*a+2*a*a) / (2 - a - b)**2)}, 2*a*b / (a+b), (a+b-2*a*b) / (2 - a - b))
            for k, (a, b) in enumerate(zip(all_fixed_points[:-2:2], all_fixed_points[1:-2:2]))] + \
        [(dict(), K(2), K(1))]
    return matrix(Cp, n, n, [T[i] * Jacobian_Hensel_log(i, j, fplist, derivatives).lift_to_precision() for i in range(n) for j in range(n)])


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
        if disc % p != 0: 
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
    assert Ls[0][0].valuation() >= prec-1
    assert Ls[0][1].valuation() >= prec-2
    assert Ls[1][0].valuation() >= prec-1
    assert Ls[1][1].valuation() >= prec-2
    return Ls[0][2]*Ls[1][2], Ls

