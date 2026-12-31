"""Quantum factorial elementary symmetric polynomials ``E_q(p, k, xvars, yvars)`` as SymPy atoms.

The quantum deformation adds ``q_i`` terms for adjacent pairs ``x_i, x_{i+1}`` of the *positional*
generators (positions taken from ``x_var``), so the variable set need not be an initial segment.
``expand_func`` evaluates via `elem_sym_positional_poly_q`. Alias: `QFactorialElemSym`.
"""

from functools import cache, partial

from schubmult.symbolic import Expr, Integer, S, sympify_sympy

#from schubmult.rings.poly_lib import elem_sym_poly_q
from schubmult.symbolic.poly.variables import GeneratingSet, NotEnoughGeneratorsError, _generator_prefix

from .elem_sym import ElemSym_base


class E_q(ElemSym_base):
    """Quantum factorial elementary symmetric atom; same canonicalization as `E`, plus ``x_var``/``q_var``
    generating sets fixing the positions of the generators and the ``q`` parameters.
    """

    def __new__(cls, p, k, *args, x_var=None, q_var=None):
        p = int(p)
        k = int(k)
        if not q_var:
            q_var = GeneratingSet("q")
        if not x_var:
            x_var = GeneratingSet("x")
        if hasattr(args[0], "__iter__"):
            return QFactorialElemSym.__xnew_cached__(cls, int(p), int(k), _generator_prefix(args[0], k), _generator_prefix(args[1], k + 1 - p), x_var=x_var, q_var=q_var)
        return QFactorialElemSym.__xnew_cached__(cls, int(p), int(k), tuple(args[: int(k)]), tuple(args[k : 2 * k + 1 - p]), x_var=x_var, q_var=q_var)

    def __hash__(self):
        return hash((self._p, self._k, self._genvars, self._coeffvars, self._x_var, self._q_var))

    def _hashable_content(self):
        return (*super()._hashable_content(), self._x_var, self._q_var)

    @property
    def func(self):
        constructor = partial(type(self), x_var=self._x_var, q_var=self._q_var)
        constructor.__name__ = type(self).__name__
        return constructor

    @property
    def free_symbols(self):
        return {*self._genvars, *self._coeffvars}

    @staticmethod
    @cache
    def __xnew_cached__(_class, p, k, var1, var2, x_var, q_var):
        return QFactorialElemSym.__xnew__(_class, p, k, var1, var2, x_var, q_var)

    @staticmethod
    def __xnew__(_class, p, k, var1, var2, x_var, q_var):
        if p < 0 or p > k or k < 0:
            return S.Zero
        if p == 0:
            return S.One
        var1 = var1[:k]
        var2 = var2[: k + 1 - p]
        for i, v in enumerate(var1):
            if v in var2:
                j = var2.index(v)
                return QFactorialElemSym.__new__(_class, p, k - 1, [*var1[:i], *var1[i + 1 :]], [*var2[:j], *var2[j + 1 :]], x_var=x_var, q_var=q_var)
        if len(var1) < k:
            raise NotEnoughGeneratorsError(f"{k} passed as number of variables but only {len(var1)} given")
        if len(var2) < k + 1 - p:
            raise NotEnoughGeneratorsError(f"{k} passed as number of variables and degree is {p} but only {len(var2)} coefficient variables given. {k + 1 - p} coefficient variables are needed.")
        var1 = tuple(sorted(var1, key=lambda x: sympify_sympy(x).sort_key()))
        var2 = tuple(sorted(var2, key=lambda x: sympify_sympy(x).sort_key()))
        # Function.__new__ caches only positional arguments, omitting the alphabets.
        obj = Expr._resolve().__new__(
            _class,
            Integer(p),
            Integer(k),
            *var1,
            *var2,
        )
        obj._p = p
        obj._k = k
        obj._genvars = var1
        obj._coeffvars = var2
        obj._q_var = q_var
        obj._x_var = x_var
        return obj

    @cache
    def _eval_expand_func(self, *args, **_):  # noqa: ARG002
        return sympify_sympy(elem_sym_positional_poly_q(self._p, self._k, self.genvars, self.coeffvars, x_var=self._x_var, q_var=self._q_var))

    # def pull_out_vars(self, var1, var2, min_degree=1):
    #     if self._p < min_degree:
    #         return self
    #     if var1 in self.genvars and var2 in self.coeffvars:
    #         return self.xreplace({var1: var2}) + QFactorialElemSym(1, 1, [var1], [var2]) * self.divide_out_diff(var1, var2)
    #     return self


def elem_sym_positional_poly_q(p, k, varl1, varl2, x_var=GeneratingSet("x"), q_var=GeneratingSet("q")):
    """Quantum factorial elementary symmetric polynomial of degree ``p`` in the generators ``varl1[:k]``.

    Recursion on the last generator ``x_l``: the classical two terms plus, when ``x_{l-1}`` (resp.
    ``x_{l+1}``) is also among the generators, ``q_{l-1}`` (resp. ``q_l``) times the degree ``p - 2``
    polynomial with that pair removed.
    """
    if p == 0 and k >= 0:
        return S.One
    if p<0 or k < 0 or p > k:
        return S.Zero
    sm = elem_sym_positional_poly_q(p, k - 1, varl1, varl2, x_var, q_var) + elem_sym_positional_poly_q(p - 1, k - 1, varl1, varl2, x_var, q_var) * (varl1[k - 1] - varl2[k - p])
    indexes = {x_var.index(a) for a in varl1[:k]}
    lindex = x_var.index(varl1[k - 1])
    indexes.remove(lindex)
    #print(f"{p=} {k=} {indexes=} {lindex=}")
    if p>=2 and lindex - 1 in indexes:
        indexes2 = set(indexes)
        indexes2.remove(lindex - 1)
        #print(f"{indexes2=}")
        sm += elem_sym_positional_poly_q(p - 2, k - 2, [x_var[i] for i in indexes2], varl2, x_var, q_var) * q_var[lindex - 1]
    if lindex + 1 in indexes:
        indexes3 = set(indexes)
        indexes3.remove(lindex + 1)
        #print(f"{indexes3=}")
        sm += elem_sym_positional_poly_q(p - 2, k - 2, [x_var[i] for i in indexes3], varl2, x_var, q_var) * q_var[lindex]
    return sm


# def elem_sym_poly_q(p, k, varl1, varl2, q_var=_vars.q_var):
#     if p == 0 and k >= 0:
#         return S.One
#     if p < 0 or p > k:
#         return S.Zero
#     return (
#         (varl1[k - 1] - varl2[k - p]) * elem_sym_poly_q(p - 1, k - 1, varl1, varl2, q_var)
#         + elem_sym_poly_q(p, k - 1, varl1, varl2, q_var)
#         + q_var[k - 1] * elem_sym_poly_q(p - 2, k - 2, varl1, varl2, q_var)
#     )

QFactorialElemSym = E_q
