#########################################################################
#       Copyright (C) 2011 Cameron Franc and Marc Masdeu
#
#  Distributed under the terms of the GNU General Public License (GPL)
#
#                  http://www.gnu.org/licenses/
#########################################################################
from sage.structure.element import ModuleElement
from sage.modules.module import Module
from sage.matrix.constructor import Matrix
from sage.matrix.matrix_space import MatrixSpace
from sage.rings.finite_rings.integer_mod_ring import Zmod
from sage.rings.all import Integer,Zp
from sage.rings.padics.factory import ZpCA, Qp
from sage.rings.power_series_ring import PowerSeriesRing
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.structure.unique_representation import UniqueRepresentation
from sage.rings.rational_field import QQ
from sage.rings.integer_ring import ZZ
from sage.rings.padics.padic_generic import pAdicGeneric
from sage.categories.pushout import pushout
from sage.rings.infinity import Infinity
from sage.structure.richcmp import richcmp
from sage.structure.sage_object import load,save
from sage.structure.unique_representation import CachedRepresentation
from sage.categories.action import Action
from sage.structure.parent import Parent
from sage.modular.pollack_stevens.sigma0 import Sigma0,Sigma0ActionAdjuster
from sage.modules.vector_integer_dense import Vector_integer_dense
from sage.modules.free_module_element import FreeModuleElement_generic_dense
from sage.misc.cachefunc import cached_method
from sage.misc.all import cputime
from sage.misc.verbose import verbose, get_verbose, set_verbose
from sage.misc.misc_c import prod
from .homology import Divisors
from .representations import MatrixAction, Scaling
import operator

class MeromorphicFunctionsElement(ModuleElement):
    def __init__(self, parent, data, check=True):
        ModuleElement.__init__(self,parent)
        if check:
            K = parent.base_ring()
            prec = parent._prec
            p = K.prime()
            Ps = parent._Ps
            phi = parent._divisors_to_pseries
            if data == 0:
                self._value = Ps(1)
            elif isinstance(data.parent(), Divisors):
                self._value = Ps(1)
                for Q, n in data:
                    self._value *= phi(K(Q))**n
            elif isinstance(data.parent(), RationalFunctions):
                self._value = Ps((wp * data).rational_function())
            elif data.parent() == parent._V:
                self._value = parent._V(data)
            elif hasattr(data,'nrows'): # A matrix
                assert 0
            else:
                val = Ps(data)
                val.add_bigoh(prec)
                self._value = val
        else:
            self._value = data
        self._moments = self._value

    def power_series(self):
        K = self.parent().base_ring()
        Ps = self.parent().power_series_ring()
        return Ps(self._value)

    def __call__(self, P):
        return self.evaluate(P)

    def evaluate(self, D):
        K = self.parent().base_ring()
        p = K.prime()
        phi = self.parent()._eval_pseries_map
        poly = self._value.polynomial()
        return poly(phi(P))

    def _cmp_(self, right):
        return (self._value > right._value) - (self._value < right._value)

    def __nonzero__(self):
        return self._value != 1

    def valuation(self, p=None):
        K = self.parent().base_ring()
        return min([Infinity] + [o.valuation(p) for o in (self._value-1).coefficients()])

    def _add_(self, right):
        ans = self._value * right._value
        return self.__class__(self.parent(), ans, check=False)

    def _sub_(self, right):
        ans = self._value / right._value
        return self.__class__(self.parent(), ans, check=False)

    def _neg_(self):
        ans = self._value**-1
        return self.__class__(self.parent(), ans, check=False)

    def _repr_(self):
        return repr(self._value)

    def scale_by(self, k):
        ans = self._value**k
        return self.__class__(self.parent(), ans, check=False)

    def left_act_by_matrix(self, g): # meromorphic functions
        Ps = self._value.parent()
        K = Ps.base_ring()
        # Below we code the action which is compatible with the usual action
        # P |-> (aP+b)/(cP+D)
        zz_ps_vec = self.parent().get_action_data(g)
        poly = self._value.polynomial()
        ans = sum(a * zz_ps_vec[e].change_ring(K) for a, e in zip(poly.coefficients(), poly.exponents()))
        ans.add_bigoh(self.parent()._prec)
        ans /= ans[0]
        return self.__class__(self.parent(),ans,check=False)

class MeromorphicFunctions(Parent, CachedRepresentation):
    r'''
    TESTS:

    '''
    Element = MeromorphicFunctionsElement
    def __init__(self, K, twisting_matrix = None):
        Parent.__init__(self)
        self._base_ring = K
        self._prec = K.precision_cap()
        psprec = self._prec + 1 if additive else self._prec
        self._Ps = PowerSeriesRing(self._base_ring, names='t')
        self._Ps.set_default_prec(psprec)
        t = self._Ps.gen()
        if twisting_matrix is None:
            self._twisting_matrix = Matrix(QQ,2,2,1)
        else:
            self._twisting_matrix = twisting_matrix
        a, b, c, d = self._twisting_matrix.list()
        # Maps Q to 1 - t / ((a*Q+b)/(c*Q+d))
        self._divisors_to_pseries = lambda Q : 1 - (Q.parent()(c) * Q + Q.parent()(d)) * t / (Q.parent()(a) * Q + Q.parent()(b))
        a, b, c, d = (self._twisting_matrix**-1).list()
        self._eval_pseries_map = lambda Q : (Q.parent()(a) * Q + Q.parent()(b)) / (Q.parent()(c) * Q + Q.parent()(d))
        self._unset_coercions_used()
        self.register_action(Scaling(ZZ,self))
        self.register_action(MatrixAction(MatrixSpace(K,2,2),self))

    def acting_matrix(self, g, dim=None):
        try:
            g = g.matrix()
        except AttributeError:
            pass
        return self.get_action_data(g)

    def get_action_data(self, g, K = None):
        verb_level = get_verbose()
        set_verbose(0)
        prec = self._prec
        p = self.base_ring().prime()
        w = self.twisting_matrix()
        a, b, c, d = (w**-1 * g * w).list()
        if K is None:
            Zm = Zmod(p**prec)
            if hasattr(a, 'lift'):
                a_inv = Zm((a**-1).lift())
                a, b, c, d = Zm(a.lift()), Zm(b.lift()), Zm(c.lift()), Zm(d.lift())
                K = Zmod(p**prec)
            else:
                a_inv = a**-1
                try:
                    a = Zm(a)
                    b = Zm(b)
                    c = Zm(c)
                    d = Zm(d)
                    a_inv = Zm(a_inv)
                except (TypeError,ValueError):
                    pass
                K = g.parent().base_ring()
        else:
            Zm = K
            a_inv = a**-1

        Ps = PowerSeriesRing(Zm, names='z', default_prec=prec)
        Ps.set_default_prec(prec) # DEBUG
        z = Ps.gen()
        denom = (a_inv * (-c * a_inv * z + 1)**-1).polynomial().truncate(prec) # 1 / (-c*z + a)
        zz = (d * z - b) * denom # zz = (d * z - b) / (-c * z  + a)

        zz_ps0 = zz.truncate(prec) # Ps(zz).add_bigoh(prec)
        zz_ps = Ps(1).add_bigoh(prec)
        ans = [Ps(1), zz_ps]
        for _ in range(prec - 1):
            zz_ps = (zz_ps0 * zz_ps).add_bigoh(prec)
            ans.append(zz_ps)
        set_verbose(verb_level)
        return ans

    def base_ring(self):
        return self._base_ring

    def power_series_ring(self):
        return self._Ps

    def _element_constructor_(self, data):
        return self.element_class(self, data)

    def _repr_(self):
        return "Meromorphic Multiplicative Functions over %s"%(self._base_ring)
    def twisting_matrix(self):
        return self._twisting_matrix

class RationalFunctionsElement(ModuleElement):
    def __init__(self, parent, data, check=True):
        if check:
            K = parent.base_ring()
            p = K.prime()
            FF = parent._V
            z = FF.gen()
            if data == 0:
                self._value = FF(1)
            elif isinstance(data.parent(), Divisors):
                self._value = FF(1)
                for Q, n in data:
                    self._value *= (1 - z / K(Q))**n
            elif data.parent() == FF:
                self._value = FF(data)
        else:
            self._value = data
        ModuleElement.__init__(self,parent)

    def power_series(self, names = None):
        if names is None:
            names = 'z'
        K = self.parent().base_ring()
        Ps = PowerSeriesRing(K,names)
        Ps.set_default_prec(K.precision_cap())
        ans = Ps(self._value)
        assert all((ans[i].valuation() >= i for i in range(K.precision_cap())))
        return ans

    def rational_function(self):
        return self._value

    def __call__(self, P):
        assert isinstance(D.parent(), Divisors)
        return prod(self._value(P)**ZZ(n) for P, n in D)


    def _cmp_(self, right):
        return (self._value > right._value) - (self._value < right._value)

    def __nonzero__(self):
        return self._value != 1

    def _add_(self, right):
        ans = self._value * right._value
        return self.__class__(self.parent(), ans, check=False)

    def _sub_(self, right):
        ans = self._value / right._value
        return self.__class__(self.parent(), ans, check=False)

    def _neg_(self):
        ans = self._value**-1
        return self.__class__(self.parent(), ans, check=False)

    def _repr_(self):
        return repr(self._value)

    def scale_by(self, k):
        ans = self._value**k
        return self.__class__(self.parent(), ans, check=False)

    def left_act_by_matrix(self, g): # meromorphic functions
        Ps = self._value.parent()
        K = Ps.base_ring()
        # Below we code the action which is compatible with the usual action
        # P |-> (aP+b)/(cP+D)
        z = self._value.parent().gen()
        a, b, c, d = g.list()
        ans = self._value((d * z - b) / (-c * z + a))
        return self.__class__(self.parent(),ans,check=False)

class RationalFunctions(Parent, CachedRepresentation):
    r'''

    '''
    Element = RationalFunctionsElement
    def __init__(self, K):
        Parent.__init__(self)
        self._base_ring = K
        self._V = PolynomialRing(K, names = 'z')
        self._unset_coercions_used()
        self.register_action(Scaling(ZZ,self))
        self.register_action(MatrixAction(MatrixSpace(K,2,2),self))

    def base_ring(self):
        return self._base_ring

    def _element_constructor_(self, data):
        return self.element_class(self, data)

    def _repr_(self):
        return "Field of Rational Functions over %s"%(self._base_ring)
