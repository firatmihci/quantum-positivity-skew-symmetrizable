"""Exact arithmetic in Q(v): reduced quotients of polynomials with Fraction coefficients."""
from fractions import Fraction


def _trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return tuple(p)


def _mul(p, q):
    if not p or not q:
        return ()
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i + j] += a * b
    return _trim(out)


def _add(p, q):
    n = max(len(p), len(q))
    return _trim([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)])


def _neg(p):
    return tuple(-a for a in p)


def _divmod(p, q):
    p = list(p)
    out = [Fraction(0)] * max(len(p) - len(q) + 1, 0)
    lq = q[-1]
    while len(p) >= len(q) and p:
        c = p[-1] / lq
        s = len(p) - len(q)
        out[s] = c
        for j, b in enumerate(q):
            p[s + j] -= c * b
        p = list(_trim(p))
    return _trim(out), tuple(p)


def _gcd(p, q):
    while q:
        p, q = q, _divmod(p, q)[1]
    return p


def _strip_v(p):
    k = 0
    while k < len(p) and p[k] == 0:
        k += 1
    return k, p[k:]


class Q:
    __slots__ = ('n', 'd')

    def __init__(self, n, d=(Fraction(1),), reduce=True):
        n, d = _trim(n), _trim(d)
        if not d:
            raise ZeroDivisionError
        if reduce and n:
            # remove common powers of v cheaply, then a full gcd
            kn, n2 = _strip_v(n)
            kd, d2 = _strip_v(d)
            k = min(kn, kd)
            n = n[k:]
            d = d[k:]
            g = _gcd(n, d)
            if len(g) > 1:
                n = _divmod(n, g)[0]
                d = _divmod(d, g)[0]
        if not n:
            d = (Fraction(1),)
        lc = d[-1]
        if lc != 1:
            n = tuple(a / lc for a in n)
            d = tuple(a / lc for a in d)
        self.n, self.d = n, d

    @staticmethod
    def const(c):
        c = Fraction(c)
        return Q((c,) if c else ())

    @staticmethod
    def vpow(k):
        if k >= 0:
            return Q((Fraction(0),) * k + (Fraction(1),), reduce=False)
        return Q((Fraction(1),), (Fraction(0),) * (-k) + (Fraction(1),), reduce=False)

    def __add__(self, o):
        if not isinstance(o, Q):
            o = Q.const(o)
        if not self.n:
            return o
        if not o.n:
            return self
        if self.d == o.d:
            return Q(_add(self.n, o.n), self.d)
        return Q(_add(_mul(self.n, o.d), _mul(o.n, self.d)), _mul(self.d, o.d))

    __radd__ = __add__

    def __neg__(self):
        return Q(_neg(self.n), self.d, reduce=False)

    def __sub__(self, o):
        if not isinstance(o, Q):
            o = Q.const(o)
        return self + (-o)

    def __mul__(self, o):
        if not isinstance(o, Q):
            o = Q.const(o)
        if not self.n or not o.n:
            return Q(())
        return Q(_mul(self.n, o.n), _mul(self.d, o.d))

    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, Q):
            o = Q.const(o)
        if not o.n:
            raise ZeroDivisionError
        return Q(_mul(self.n, o.d), _mul(self.d, o.n))

    def __bool__(self):
        return bool(self.n)

    def __eq__(self, o):
        if not isinstance(o, Q):
            o = Q.const(o)
        return self.n == o.n and self.d == o.d

    def __hash__(self):
        return hash((self.n, self.d))

    def adams(self, l):
        def up(p):
            out = [Fraction(0)] * ((len(p) - 1) * l + 1) if p else []
            for i, a in enumerate(p):
                out[i * l] = a
            return tuple(out)
        return Q(up(self.n), up(self.d))

    def laurent(self):
        """dict exponent -> int if in Z[v,1/v], else None."""
        k, rest = _strip_v(self.d)
        if len(rest) != 1:
            return None
        c = rest[0]
        out = {}
        for i, a in enumerate(self.n):
            if a:
                a = a / c
                if a.denominator != 1:
                    return None
                out[i - k] = int(a)
        return out

    def __repr__(self):
        lp = self.laurent()
        if lp is not None:
            return 'L' + str(dict(sorted(lp.items())))
        return f'Q({self.n}/{self.d})'
