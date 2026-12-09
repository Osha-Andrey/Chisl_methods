"""
Чувствительность и оценка числа обусловленности κ_lab (раздел 7 задания).

S(p, Δp) = ( |N(p+Δp) - N(p)| / max(N(p), 1) ) / ( max_i |Δp_i| / max(|p_i|, 1) )

Допустимые возмущения U(p) — «один параметр на ±1»:
  a' = (a ± 1) mod b;  c' = (c ± 1) mod b;  b' = b ± 1 (b' >= 2), a' = a mod b', c' = c mod b'.
"""
import math

from models import count_iter


def perturbations(a: int, b: int, c: int):
    """Список (метка, (a', b', c')) — набор U(p)."""
    res = [
        ("a+1", ((a + 1) % b, b, c)),
        ("a-1", ((a - 1) % b, b, c)),
        ("c+1", (a, b, (c + 1) % b)),
        ("c-1", (a, b, (c - 1) % b)),
    ]
    for sign, bb in (("+", b + 1), ("-", b - 1)):
        if bb >= 2:
            res.append(("b" + sign + "1", (a % bb, bb, c % bb)))
    return res


def rel_param_change(p, q) -> float:
    """max_i |Δp_i| / max(|p_i|, 1)"""
    return max(abs(qi - pi) / max(abs(pi), 1) for pi, qi in zip(p, q))


def sensitivity(p, q, N=count_iter, Np=None, Nq=None) -> float:
    """Регуляризованная чувствительность S(p, q - p). None, если знаменатель = 0."""
    Np = N(*p) if Np is None else Np
    Nq = N(*q) if Nq is None else Nq
    den = rel_param_change(p, q)
    if den == 0:
        return None
    return (abs(Nq - Np) / max(Np, 1)) / den


def strict_sensitivity(p, q, N=count_iter, Np=None, Nq=None) -> float:
    """Строгая относительная чувствительность ‖Δx‖/‖x‖ / (‖Δp‖/‖p‖) без регуляризации.
    При N(p) = 0 и N(q) != 0 получается деление ненулевого числа на ноль -> +inf."""
    Np = N(*p) if Np is None else Np
    Nq = N(*q) if Nq is None else Nq
    den = rel_param_change(p, q)
    dx = abs(Nq - Np)
    if Np == 0:
        return math.inf if dx != 0 else math.nan   # 0/0 — не определено
    return (dx / Np) / den


def kappa_lab(a: int, b: int, c: int, N=count_iter, return_arg=False):
    """κ_lab(p) = max по U(p) от S(p, p'-p). Если N не меняется ни при одном
    возмущении, κ_lab = 0."""
    p = (a, b, c)
    Np = N(*p)
    best, arg = 0.0, None
    for label, q in perturbations(a, b, c):
        s = sensitivity(p, q, N, Np=Np)
        if s is None:          # знаменатель 0 — возмущение пропускаем
            continue
        if s > best:
            best, arg = s, (label, q)
    return (best, arg) if return_arg else best
