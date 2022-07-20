from sage.rings.padics.precision_error import PrecisionError
from sage.rings.integer_ring import Z as ZZ
from sage.matrix.constructor import Matrix
from sage.rings.all import NN, QQ
from sage.misc.misc_c import prod
from sage.misc.mrange import cartesian_product_iterator
from sage.structure.sage_object import SageObject
from sage.misc.cachefunc import cached_method
from sage.rings.infinity import Infinity
from sage.rings.padics.factory import Qq
from sage.rings.polynomial.polynomial_ring import polygen
from sage.schemes.hyperelliptic_curves.constructor import HyperellipticCurve
from sage.misc.verbose import verbose
#############################################################################

def good_ab(K):
    """
    1) LL is the unramified extension of K = Qp of degree 4,
    2) a is the generator of LL,
    3) b is the square of a.

    Then
    1) a and b are both ordinary points,
    2) a is not in Γb,
    3) ∞ is not in Γa ∪ Γb.

    """
    
    pp = K.prime()
    prec = K.precision_cap()
    LL = Qq(pp**4,prec,names='a')
    a = LL.gen()
    b = a**2
    return a,b

def good_a(K):
    """
    1) LL is the unramified extension of K = Qp of degree 2,
    2) a is the generator of LL

    Then
    1) a is an ordinary points,
    3) ∞ is not in Γa

    """

    pp = K.prime()
    prec = K.precision_cap()
    return Qq(pp**2,prec,names='a').gen()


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

    if z == Infinity:
        if c == 0:
            return Infinity
        else:
            return a/c
    elif c == 0:
        return (a*z+b)/d
    else:
        return a/c + (b-a*d/c)/(c*z+d)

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
            raise ValueError('Fixed points do not satisfy Kadziela`s condition')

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
    return ((x.norm()).unit_part()).log()

class MumfordCurve(SageObject):
    def __init__(self, pol, base = None, initial_fixed_points = None):

        # TODO: check that pol defines a Mumford Curve
        if base is None:
            K = pol.parent().base_ring()
        else:
            K = base
            pol = K['x'](pol)

        assert pol(0) == pol(1) == 0

        badroots = [r for r,_ in pol.roots(K) if r not in [0,1]]
        ans = sorted(badroots, key = lambda x : K(x).abs())

        assert 0 < K(ans[0]).abs() < K(ans[1]).abs(), '1'
        assert all( K(ans[i]).abs() <= K(ans[i+1]).abs() for i in range(1, ZZ(len(ans))-1) ), '2'
        assert K(ans[-1]).abs() < 1, '3'
        self._base_field = K
        self._roots = tuple([K(o) for o in ans])
        self._max_prec = min((o.precision_absolute() for o in self._roots))
        self._polynomial = {(K(0)._cache_key(),K(1)._cache_key()) : (pol, self._max_prec)}
        if initial_fixed_points is None: # Added 24/06
            initial_fixed_points = tuple([K(-1)/4 * self._roots[0]] + [K(-1)/2 * self._roots[i] for i in range(1,len(self._roots))])

        #print(f'init fixed points = {initial_fixed_points}')
        self._fixed_points = 3 * [ initial_fixed_points ]

    def max_prec(self):
        return self._max_prec

    def base_field(self):
        return self._base_field

    def roots(self):
        return self._roots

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
        pp = K.prime()
        residues = [o.lift_to_precision(K.precision_cap()) for o in K.residue_system()]
        for vec in cartesian_product_iterator([residues for _ in fixed_points]):
            new_fixed_points = [o + pp**(t-1) * eps for o, eps in zip(fixed_points, vec)]
            generators = fixed_points_to_gens(new_fixed_points)
            Gamma = DiscontinuousGroup(generators, 'Gamma')
            try:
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

        fixed_points = self.fixed_points(m)
        K = fixed_points[0].parent()
        lth = ZZ(len(fixed_points))

        if not ( 
            0 < K(fixed_points[0]).abs() <  K(fixed_points[1]).abs() and \
            all( K(fixed_points[i]).abs() <= K(fixed_points[i+1]).abs() for i in range(1, lth-1) ) and \
            K(fixed_points[-1]).abs() < 1 ):
            raise ValueError('Fixed points do not satisfy Kadziela`s condition')

        b0 = fixed_points[0]

        if i == 0:
            ci = ri = b0/2
        else:
            ai = fixed_points[2*i-1]
            bi = fixed_points[2*i]
            ci = (ai+bi)/2
            ri = (ai-bi)/2

        if j == 0:
            cj = b0/2
        else:
            aj = fixed_points[2*j-1]
            bj = fixed_points[2*j]
            cj = (aj+bj)/2

        return K(ri).abs()/K(ci-cj).abs()

    def generators(self, m=-1):
        return fixed_points_to_gens(self.fixed_points(m))

    def initialize_groups(self, m=-1):
        gens = self.generators(m)
        self.Gamma = DiscontinuousGroup(gens, 'Gamma')
        sg = gens[-1]
        gens_W = [gens[i] * sg for i in range(self.genus())]
        self.W = DiscontinuousGroup(gens_W, 'W')

    @cached_method
    def genus(self):
        return ZZ((len(self._fixed_points[0])+3)//2) - 1

    def cocycle(self, g, z, m, a=0, b=1): # Answer shouldn't depend on z
        generators = self.generators(m)
        F = lambda o : self.Gamma.theta(o, m, a, b)
        return F(act(g,z)) / F(z)

    def check_cocycle_invariance(self, z = None, a = 0, b = 1):
        r'''

        TESTS ::

        sage: X = MumfordCurve(x*(x-1)*(x+5)*(x-125)*(x-195), Qp(5, 20))
        sage: X.initialize_groups(10)
        sage: X.check_cocycle_invariance()
        [11, 12, 12]

        '''
        gens = self.generators()
        if z is None:
            K = self.base_field()
            z = 7 * good_a(K) - 2
        print([(self.cocycle(s, z, 10, a, b) - 1).valuation() for s in gens])

    def F_fc(self, z, m, a, b, max_length=-1):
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
        return self.Gamma.theta(z, m, a, b, max_length).add_bigoh(m)

    def H_fc(self, z, m, a=None, max_length=-1):
        if a is None:
            a = good_a(self.base_field())
        generators = self.Gamma.generators()
        fixed_points = [0] + self.fixed_points()
        g = self.genus()
        Wgens = self.W.generators()
        ag = 1
        bg = Infinity
        u = self.W.theta(z, m, a, act(prod(Wgens), a), max_length=max_length) # u_W
        G = self.W.theta(z, m, bg, ag, max_length=max_length)
        for i in range(g):
            ai = fixed_points[2*i]
            bi = fixed_points[2*i+1]
            Gi_first = self.W.theta(z, m, ai, ag, max_length=max_length)
            Gi_second = self.W.theta(z, m, bi, ag, max_length=max_length)
            G *= Gi_first * Gi_second
        return (u * G).add_bigoh(m)

    def polynomial(self, m, a=0, b=1):
        K = self.base_field()
        try:
            pol, prec = self._polynomial[((K(0)+a)._cache_key(),(K(0)+b)._cache_key())]
            if prec < m:
                raise KeyError
        except KeyError:
            fixed_points = [K(0), K(1)] + self.fixed_points()
            x = polygen(self.base_field())
            pol = (x-1) * prod((x - self.F_fc(fp, m, a, b)) for fp in fixed_points)
            self._polynomial[((K(0)+a)._cache_key(),(K(0)+b)._cache_key())] = (pol, m)
        return pol

    @cached_method
    def scaling_factor(self, m, a=0, b=1, z=None, max_length=-1):
        '''
        Returns c such that H^2 = c f(F)
        Note: All H, f and F depend on (a,b).
        '''
        if z is None:
            K = self.base_field()
            z = 7 * good_a(K) - 2 # DEBUG
        ans = self.H_fc(z,m,a, max_length=max_length)**2 / self.polynomial(m,a,b)(self.F_fc(z, m, a, b, max_length=max_length))
        return ans.add_bigoh(m)

    def _initial_lift_Omega(self, x, y):
        m = 4
        pol = self.polynomial(m, 0, 1)
        K = self.base_field()
        x = K(0) + x
        y = K(0) + y
        assert (y**2).is_equal_to(pol(x), m)
        p = K.prime()
        L = good_a(K).parent()
        for z0 in L.residue_system():
            z = p**x.valuation() * z0.lift_to_precision(self._max_prec)
            try:
                num = self.F_fc(z, m, 0, 1) - x
                den = self.Gamma.theta_derivative(z, m, 0, 1)
            except PrecisionError: continue
            # Check Hensel condition
            if num.abs() < den.abs()**2:
                verbose('Found lift: %s'%z)
                return z
        raise RuntimeError('Could not find initial lift')

    def lift_to_Omega(self, m, x, y, max_length=-1, check=True):
        # We use Hensel lifting
        pol = self.polynomial(m, 0, 1)
        K = self.base_field()
        p = K.prime()
        z = self._initial_lift_Omega(x,y)
        num = 1
        while True:
            verbose(f'{z = }')
            num = self.F_fc(z, m, 0, 1, max_length=max_length) - x
            verbose(num.valuation())
            if num == 0:
                break
            den = self.Gamma.theta_derivative(z, m, 0, 1, max_length=max_length)
            z = z - num/den
        Hz0 = self.H_fc(z, m, 0, max_length=max_length)
        Hz = Hz0 / self.scaling_factor(m, 0, 1, max_length=max_length).sqrt()
        if (Hz - y).valuation() > (Hz + y).valuation():
            ans = z
        else:
            sg = self.Gamma.generators()[-1]
            ans = act(sg,z)
        if check:
            xval = self.F_fc(ans, m, 0, 1, max_length=max_length)
            yval = self.H_fc(ans, m, 0, max_length=max_length) /\
                self.scaling_factor(m,0,1, max_length=max_length).sqrt()
            if xval != x or yval != y:
                print('Warning, there might be precision loss')
                print(f'{(x - xval).valuation() = }')
                print(f'{(y - yval).valuation() = }')
        return ans



    @cached_method
    def periods(self, m):
        Wgens = self.W.generators()
        g = self.genus()
        a = 3 * good_a(self.base_field()) - 2 # DEBUG
        return [[self.W.c_factor(m, a, act(Wgens[i], a), Wgens[j]) for i in range(g)] for j in range(g)]


    def half_period_matrix(self,m):
        lambdas = self.periods(m)
        g = self.genus()
        mat = Matrix([[l.sqrt() for l in lambdas[i]] for i in range(g)]) 
        # if this doesn't work, need to take the compositum of the fields.
        return mat



    def height(self, D, E, m, rho):
        g = self.genus()
        lambdas = self.periods(m)
        P = self.half_period_matrix(m)
        mat = Matrix([[rho(Pij) for Pij in P[i]] for i in range(g)])
        #print(f'{(mat.determinant()).valuation() = }')
        assert (mat.determinant()).valuation() < m  # Lambda-invertible

        d,e = D
        x,y = E
        d_lift = self.lift_to_Omega(m, d[0], d[1])
        e_lift = self.lift_to_Omega(m, e[0], e[1])
        x_lift = self.lift_to_Omega(m, x[0], x[1])
        y_lift = self.lift_to_Omega(m, y[0], y[1])

        num = self.W.theta(x_lift, m, d_lift, e_lift)
        den = self.W.theta(y_lift, m, d_lift, e_lift)
        first_term = rho(num/den)

        M = mat**(-1)
        Wgens = self.W.generators()
        chis = (Matrix([rho(self.W.c_factor(m, x_lift, y_lift, gen)) for gen in Wgens])*M).list()
        #print([self.W.c_factor(m, d_lift, e_lift, Wgens[i]) for i in range(g)])
        second_term = sum([chis[i]*rho(self.W.c_factor(m, d_lift, e_lift, Wgens[i])) for i in range(g)])

        # sanity check: test Werner, Theorem 3.2
        for j in range(g):
            rhs = 2*rho(self.W.c_factor(m, x_lift, y_lift, Wgens[j]))
            # The factor 2 is not in Werner
            lhs = sum([chis[i]*rho(lambdas[j][i]) for i in range(g)])
            assert lhs == rhs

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

    def generators(self):
        return self._generators

    def theta(self, z, m, a=0, b=1, max_length=-1):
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
        sage: theta = X.Gamma.theta
        sage: fpoints = X.fixed_points()
        sage: for fp, root in zip(fpoints, X.roots()):
        ....:     assert theta(fp, 14).is_equal_to(root, 14)
        sage: theta(fpoints[0], 14).is_equal_to(5^3, 14)
        True

        sage: ram1 = [0, 1] + [theta(z, 15) for z in fpoints]
        sage: ig1 = igusa_invariants_from_ramification(ram1)
        sage: ig1[0] == 3*5^-8 + 5^-7 + 5^-6 + 2*5^-4 + 3*5^-3 + 5^-2 + 5^-1 + 2 + 2*5 + 2*5^2 + 3*5^3 + 3*5^4 + O(5^5)
        True

        sage: ram2 = [theta(z, 15,0,-5) for z in [0, 1] + fpoints]
        sage: ig2 = igusa_invariants_from_ramification(ram2+[1])
        sage: ig1 == ig2
        True

        sage: a,b = good_ab(Qp(5, 30))
        sage: ram3 = [theta(z, 15, a, b) for z in [0, 1] + fpoints]
        sage: ig3 = igusa_invariants_from_ramification(ram3+[1])
        sage: ig1 == ig3
        True



        '''
        # print('Theta, m = %s'%m)
        K = z.parent()
        num = K(1)
        den = K(1)
        can_stop = False
        for i in NN:
            #print(i)
            new_num = K(1)
            new_den = K(1)
            if i >= 3:
                can_stop = True
            for _, g in self.enumerate_group_elements(i):
                try:
                    tmp1 = z - act(g,a)
                except TypeError:
                    tmp1 = K(1) # act(g,a) should be Infinity
                try:
                    tmp2 = z - act(g,b)
                except TypeError:
                    tmp2 = 1 # act(g,b) should be Infinity
                new_num *= tmp1
                new_den *= tmp2
                val = (tmp1/tmp2 - K(1)).valuation()
                if val < m - tmp1.valuation():
                    can_stop = False
            num *= new_num
            den *= new_den
            if can_stop or i == max_length:
                break
        return num / den

    def theta_derivative(self, z, m, a, b, max_length=-1):
        K = z.parent()
        num = K(1)
        den = K(1)

        second_term = K(0)
        old_ans = 1
        val = -Infinity
        for i in NN:
            verbose(f'{i = }')
            for _, g in self.enumerate_group_elements(i):
                ga = act(g, a)
                gb = act(g, b)

                new_num = z - ga
                new_den = z - gb
                num *= new_num
                den *= new_den

                new_second_term = (ga - gb)/(new_num * new_den)
                second_term += new_second_term
            new_ans = (num / den) * second_term
            if i == max_length or val >= (new_ans / old_ans -1).valuation():
                break
            old_ans = new_ans
            val = (new_ans / old_ans -1).valuation()
        return new_ans.add_bigoh(val+new_ans.valuation())

    """
    g = genus

    W = <γ1,...,γ{g}>, a is an element of Ω (result is indep't of the choice of a),
    α is an element of W.
    This function computes u_α(z).
    """
    def u_factor(self, z, m, a, g):
        return self.theta(z, m, a, act(g,a))


    def c_factor(self, m, a, b, w):
        K = a.parent()
        z = 7 * good_a(K) - 2 # DEBUG
        num = self.theta(z, m, a, b)
        den = self.theta(act(w, z), m, a, b)
        return (num/den).add_bigoh(m)
