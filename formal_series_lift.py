"""Exact truncated formal-power-series lifts over the integers."""


def _integers(values):
    values = tuple(values)
    if any(type(x) is not int for x in values):
        raise TypeError("expected integer coefficients")
    return values


def _coefficient(a, b, n):
    lo = max(0, n - len(b) + 1)
    hi = min(n + 1, len(a))
    return sum(a[k] * b[n - k] for k in range(lo, hi))


def multiply(a, b, precision):
    """Multiply ascending coefficient sequences modulo X**precision."""
    a, b = _integers(a), _integers(b)
    if type(precision) is not int or precision < 0:
        raise ValueError("precision must be a nonnegative integer")
    return tuple(_coefficient(a, b, n) for n in range(precision))


def _bezout(a, b):
    r, q = abs(a), abs(b)
    s, t, u, v = 1, 0, 0, 1
    while q:
        k, rem = divmod(r, q)
        r, q = q, rem
        s, u = u, s - k * u
        t, v = v, t - k * v
    return r, (-s if a < 0 else s), (-t if b < 0 else t)


def lift_factors(target, a0, b0):
    """Lift coprime constant factors a0*b0 to a factorization of target.

    Returns integers g,h such that g*h equals the given prefix modulo
    X**len(target). Choices are deterministic; factorizations need not be
    unique. This is a truncated identity, not an irreducibility test.
    """
    t = _integers(target)
    if type(a0) is not int or type(b0) is not int:
        raise TypeError("constant factors must be integers")
    if not t or a0 * b0 != t[0]:
        raise ValueError("constant factors do not multiply to the target constant")
    gcd, u, v = _bezout(a0, b0)
    if gcd != 1:
        raise ValueError("constant factors must be coprime")
    # (a0 + v*X*w)(b0 + u*X*w) = a0*b0 + X*(w + u*v*X*w^2).
    w = solve_shifted_quadratic(t[1:], u * v)
    g = (a0,) + tuple(v*x for x in w)
    h = (b0,) + tuple(u*x for x in w)
    if multiply(g, h, len(t)) != t:
        raise ArithmeticError("factor verification failed")
    return g, h


def solve_shifted_quadratic(target, c):
    """Return the unique w with w + c*X*w² equal to the target prefix."""
    t = _integers(target)
    if type(c) is not int:
        raise TypeError("multiplier must be an integer")
    w = []
    for n, x in enumerate(t):
        w.append(x - c * _coefficient(w, w, n - 1))
    square = multiply(w, w, max(0, len(w) - 1))
    if tuple(x + (c * square[i - 1] if i else 0)
             for i, x in enumerate(w)) != t:
        raise ArithmeticError("quadratic verification failed")
    return tuple(w)
