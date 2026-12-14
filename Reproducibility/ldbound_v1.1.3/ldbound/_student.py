"""Two-sided Student critical values for the finite-sample screen.

Keep the working precision through the inverse CDF and the profile. The
binary64 interface is retained for callers that only need a float.
"""
from decimal import Decimal as D, localcontext
from functools import lru_cache

_PI = D('3.1415926535897932384626433832795028841971693993751058209749445923')
_HALF = D('.5')
_ONE = D(1)


def _loggamma_without_constant(z):
    # Recurrence to >=64. Stirling through z^-23. At z>=64 the
    # first omitted term is less than 2e-42. The common constant cancels.
    shift = _ONE
    while z < 64:
        shift *= z
        z += 1
    coeff = ((1,12),(-1,360),(1,1260),(-1,1680),(1,1188),
             (-691,360360),(1,156),(-3617,122400),(43867,244188),
             (-174611,125400),(77683,5796),(-236364091,1506960))
    p = D(0)
    for a, b in reversed(coeff):
        p = p/(z*z) + D(a)/b
    return (z-_HALF)*z.ln()-z+p/z-shift.ln()


def _fraction(a, b, x):
    # Incomplete beta continued fraction, evaluated on the convergent side.
    c = _ONE
    d = _ONE/(_ONE-(a+b)*x/(a+1))
    h = d
    for j in range(1, 4097):
        t = a + 2*j
        f = j*(b-j)*x/((t-1)*t)
        g = -(a+j)*(a+b+j)*x/(t*(t+1))
        update = _ONE
        for term in (f, g):
            d = _ONE/(_ONE+term*d)
            c = _ONE+term/c
            update *= c*d
        h *= update
        if abs(update-1) < D('1e-40'):
            return h
    raise ArithmeticError("Student tail did not converge. Review the fit.")


@lru_cache(maxsize=256)
def critical_decimal(alpha, df):
    """Positive t cutoff for two-sided alpha, joint residual df."""
    with localcontext() as ctx:
        ctx.prec = 62
        alpha = D(str(alpha))
        if not (1 <= df <= 9999999 and df == int(df)
                and D('1e-12') <= alpha < 1):
            raise ValueError("Invalid residual df or two-sided level.")
        n = D(int(df))
        a, b = n/2, _HALF
        log_norm = (_loggamma_without_constant(a+b)
                    - _loggamma_without_constant(a) - _PI.ln()/2)

        def above(t):
            # P(|T|>t)=I_x(a,b). Compute both beta arguments directly,
            # even at large df. Compare to central mass near alpha=1.
            t2 = t*t
            x, y = n/(n+t2), t2/(n+t2)
            front = (log_norm+a*x.ln()+b*y.ln()).exp()
            if x < (a+1)/(a+b+2):
                return front*_fraction(a,b,x) > a*alpha
            return front*_fraction(b,a,y) < b*(1-alpha)

        lo, hi = D(0), _ONE
        while above(hi):
            lo, hi = hi, 2*hi
            if hi > D('1e14'):
                raise ArithmeticError("Student quantile not bracketed.")
        for _ in range(340):
            mid = (lo+hi)/2
            if above(mid):
                lo = mid
            else:
                hi = mid
            if hi-lo < D('1e-34')*hi:
                return (hi+lo)/2
        raise ArithmeticError("Student quantile unresolved. Review the fit.")


def critical(alpha, df):
    return float(critical_decimal(alpha,df))
