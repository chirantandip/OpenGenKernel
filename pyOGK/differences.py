"""Finite differences of expressions, of any even order.

They are applied to whole expressions, so that inlined names can be evaluated at neighbour points:
  LAPLACIAN(f)        central second differences
  DIV(k GRAD(f))      difference of the fluxes k GRAD(f) through the cell faces (k constant: k LAPLACIAN(f))
  BIHARMONIC(f)       LAPLACIAN(LAPLACIAN(f))
  DIFF(f, x) and DOT(GRAD(f), GRAD(g)): central first differences
"""
import pystencils as ps
import sympy as sp

from .parse import AXES, ParseError

IDX = sp.symbols("idx_0:3", real=True)        # 1/dx, 1/dy, 1/dz
IDX2 = sp.symbols("idx2_0:3", real=True)      # 1/dx^2, ...


class Vec:
    """A whole spatial vector: sum of coef * GRAD(f) terms."""

    def __init__(self, terms):
        self.terms = list(terms)

    def __add__(self, other):
        if not isinstance(other, Vec):
            raise ParseError("cannot add a scalar and a spatial vector")
        return Vec(self.terms + other.terms)

    def __mul__(self, factor):
        if isinstance(factor, Vec):
            raise ParseError("a product of two spatial vectors is written DOT(u, v)")
        return Vec([(factor * k, f) for k, f in self.terms])

    __radd__ = __add__
    __rmul__ = __mul__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + -other

    def __rsub__(self, other):
        return -self + other

    def __truediv__(self, divisor):
        return self * (1 / scalar(divisor, "division"))

    def __rtruediv__(self, other):
        scalar(self, "division")


def scalar(v, what):
    if isinstance(v, Vec):
        raise ParseError(f"{what} needs a scalar, got a spatial vector")
    return sp.sympify(v)


def vector(v, message):
    if not isinstance(v, Vec):
        raise ParseError(message)
    return v


def grad(f):
    return Vec([(sp.Integer(1), scalar(f, "GRAD"))])


def weights(derivative, points):
    """Whole numbers and their divisor, which give a derivative at 0 from the values at the points."""
    exact = sp.finite_diff_weights(derivative, points, 0)[derivative][-1]
    divisor = sp.ilcm(*(w.q for w in exact))
    return [w * divisor for w in exact], divisor


class Differences:
    """Finite differences on a mesh with the given axes. Along any other axis nothing changes, so derivatives are 0."""

    def __init__(self, axes, order):
        self.axes = [AXES[a] for a in axes]
        self.shifted = {}
        self.reach = order // 2
        points = range(-self.reach, self.reach + 1)
        # From a face to the points around it, or from a point to the faces around it.
        halves = [s + sp.Rational(1, 2) for s in range(-self.reach, self.reach)]
        self.first, self.second = weights(1, points), weights(2, points)
        self.at_face, self.across_face = weights(0, halves), weights(1, halves)

    # -- operators of the language
    def diff(self, f, axis):
        if axis not in self.axes:
            return sp.Integer(0)
        numbers, divisor = self.first
        return IDX[axis] * self.combine(numbers, scalar(f, "DIFF"), axis, -self.reach) / divisor

    def div(self, v):
        v = vector(v, "DIV needs a whole vector, such as k * GRAD(f); for components write DIFF(v[k], k)")
        return sum((self.div_grad(k, f) for k, f in v.terms), sp.Integer(0))

    def laplacian(self, f):
        return self.div_grad(sp.Integer(1), scalar(f, "LAPLACIAN"))

    def biharmonic(self, f):
        return self.laplacian(self.laplacian(scalar(f, "BIHARMONIC")))

    def dot(self, u, v):
        message = "DOT needs two whole vectors, such as GRAD(f); for components write u[k] * v[k]"
        u, v = vector(u, message), vector(v, message)
        return sum((self.component(u, d) * self.component(v, d) for d in self.axes), sp.Integer(0))

    # -- what they are made of
    def component(self, v, axis):
        return sum(k * self.diff(f, axis) for k, f in v.terms)

    def div_grad(self, k, f):
        """div(k grad f)"""
        if k.atoms(ps.Field.Access, sp.Dummy):        # shift reports a Dummy
            return sum((IDX2[d] * self.flux_difference(k, f, d) for d in self.axes), sp.Integer(0))
        return sum((IDX2[d] * k * self.second_difference(f, d) for d in self.axes), sp.Integer(0))

    def second_difference(self, f, axis):
        numbers, divisor = self.second
        return self.combine(numbers, f, axis, -self.reach) / divisor

    def flux_difference(self, k, f, axis):
        """Difference of the fluxes k * (slope of f). What leaves a cell enters another, so the total is conserved."""
        numbers, divisor = self.across_face
        slope = self.combine(numbers, f, axis, 1 - self.reach)         # all three at the face between points 0 and 1
        k_there = self.combine(self.at_face[0], k, axis, 1 - self.reach) / self.at_face[1]
        return self.combine(numbers, k_there * slope, axis, -self.reach) / divisor**2

    def combine(self, numbers, expr, axis, start):
        """Weighted sum of expr at the points start, start + 1, ... along the axis."""
        return sum((w * self.shift(expr, axis, s) for s, w in enumerate(numbers, start) if w), sp.Integer(0))

    def shift(self, expr, axis, steps):
        key = (expr, axis, steps)
        if key not in self.shifted:
            if variables := [v.name for v in expr.atoms(sp.Dummy)]:
                raise ParseError(f"DERIVATIVE by {min(variables)}: it is also used in a spatial derivative")
            offset = [0, 0, 0]
            offset[axis] = steps
            self.shifted[key] = expr.xreplace({a: a.get_shifted(*offset) for a in expr.atoms(ps.Field.Access)})
        return self.shifted[key]
