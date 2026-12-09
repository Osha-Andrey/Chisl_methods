"""
Методы поиска минимума без производной: равномерная сетка, дихотомия,
золотое сечение, поиск Фибоначчи, метод Брента.

Все методы реализованы вручную, используется только стандартная библиотека.

Общие соглашения (из задания):
  * сначала вычисляются f(a) и f(b), в конце — f(x̂), если оно ещё не известно;
    всё это входит в N_f и в бюджет;
  * повторные значения берутся из кэша и N_f не увеличивают;
  * правило сравнения: f(c) <= f(d) -> [a, d], иначе -> [c, b];
  * основной критерий точности: L_k <= 2 eps, x̂ = (a_k + b_k) / 2.
"""
import math
from dataclasses import dataclass, field

TAU = (math.sqrt(5) - 1) / 2          # 0.6180339887...
CG = 1 - TAU                          # 0.3819660112...

# причины остановки
R_TOL = "точность"
R_BUDGET = "бюджет"
R_ROUND = "округление"
R_GRID = "превышен лимит"
R_ITER = "лимит итераций"


class Oracle:
    """Обёртка над f: кэш значений и счётчик фактических вычислений N_f."""

    def __init__(self, f, budget=None):
        self.f = f
        self.budget = budget
        self.cache = {}
        self.nf = 0

    def __call__(self, x):
        if x in self.cache:
            return self.cache[x]
        if self.budget is not None and self.nf >= self.budget:
            raise RuntimeError("бюджет исчерпан")   # до этого не доходит: шаги проверяются заранее
        v = self.f(x)
        self.cache[x] = v
        self.nf += 1
        return v

    def known(self, x):
        return x in self.cache

    def can(self, new_evals, reserve=1):
        """Можно ли сделать new_evals новых вычислений, оставив reserve на f(x̂)."""
        if self.budget is None:
            return True
        return self.nf + new_evals + reserve <= self.budget


@dataclass
class Result:
    method: str
    x: float
    fx: float
    a: float
    b: float
    iters: int
    nf: int
    reason: str
    history: list = field(default_factory=list)
    extra: dict = field(default_factory=dict)

    @property
    def L(self):
        return self.b - self.a


def _finish(name, oracle, a, b, iters, reason, history, x=None, **extra):
    """Возвращаем середину интервала и f(x̂) (с учётом в N_f, если не было)."""
    if x is None:
        x = (a + b) / 2
    fx = oracle(x)
    return Result(name, x, fx, a, b, iters, oracle.nf, reason, history, extra)


# ---------------------------------------------------------------------------
# Равномерный сеточный поиск
# ---------------------------------------------------------------------------

def grid_search(f, a, b, eps=None, budget=None, max_nodes=10 ** 5):
    """Узлы x_i = a + i h, i = 0..n. Итоговый интервал [x_{i*-1}, x_{i*+1}] ∩ [a, b].
    eps-режим: h <= eps (тогда L <= 2h <= 2 eps). budget-режим: n + 1 = N - 1 узлов."""
    if eps is not None:
        n = math.ceil((b - a) / eps)
    else:
        n = budget - 2                       # узлов n + 1 = 2 конца + (N - 3) внутренних
    if n + 1 > max_nodes:
        return Result("grid", math.nan, math.nan, a, b, 0, 0, R_GRID, [],
                      {"nodes_theory": n + 1})
    oracle = Oracle(f, budget)
    h = (b - a) / n
    xs = [a + i * h for i in range(n)] + [b]
    oracle(a)
    oracle(b)
    vals = [oracle(x) for x in xs]
    i = min(range(len(xs)), key=lambda j: vals[j])   # первый индекс минимума
    lo, hi = xs[max(i - 1, 0)], xs[min(i + 1, n)]
    reason = R_TOL if eps is not None else R_BUDGET
    return _finish("grid", oracle, lo, hi, 1, reason, [], nodes=n + 1)


# ---------------------------------------------------------------------------
# Дихотомия
# ---------------------------------------------------------------------------

def dichotomy(f, a, b, eps=None, budget=None, delta=None, max_iter=10 ** 4):
    if delta is None:
        delta = eps / 2 if eps is not None else 1e-6
    oracle = Oracle(f, budget)
    oracle(a)
    oracle(b)
    hist = [dict(k=0, a=a, b=b)]
    k = 0
    reason = R_ITER
    while True:
        if eps is not None and b - a <= 2 * eps:
            reason = R_TOL
            break
        if k >= max_iter:
            reason = R_ITER
            break
        if not oracle.can(2):
            reason = R_BUDGET
            break
        m = (a + b) / 2
        c, d = m - delta / 2, m + delta / 2
        if not (a < c < d < b):
            reason = R_ROUND
            break
        fc, fd = oracle(c), oracle(d)
        if fc <= fd:
            b = d
        else:
            a = c
        k += 1
        hist.append(dict(k=k, a=a, b=b, c=c, d=d, fc=fc, fd=fd, left=fc <= fd))
    return _finish("dichotomy", oracle, a, b, k, reason, hist, delta=delta)


# ---------------------------------------------------------------------------
# Золотое сечение
# ---------------------------------------------------------------------------

def golden_section(f, a, b, eps=None, budget=None, max_iter=10 ** 4):
    oracle = Oracle(f, budget)
    oracle(a)
    oracle(b)
    c, d = b - TAU * (b - a), a + TAU * (b - a)
    hist = [dict(k=0, a=a, b=b)]
    k = 0
    reason = R_ITER
    while True:
        if eps is not None and b - a <= 2 * eps:
            reason = R_TOL
            break
        if k >= max_iter:
            reason = R_ITER
            break
        need = (not oracle.known(c)) + (not oracle.known(d))
        if not oracle.can(need):
            reason = R_BUDGET
            break
        if not (a < c < d < b):
            reason = R_ROUND
            break
        fc, fd = oracle(c), oracle(d)
        k += 1
        cc, dd = c, d                       # сравниваемые точки (для истории)
        if fc <= fd:
            b, d = d, c                     # старая c становится новой d
            c = b - TAU * (b - a)
        else:
            a, c = c, d                     # старая d становится новой c
            d = a + TAU * (b - a)
        hist.append(dict(k=k, a=a, b=b, c=cc, d=dd, fc=fc, fd=fd, left=fc <= fd))
    return _finish("golden", oracle, a, b, k, reason, hist)


# ---------------------------------------------------------------------------
# Поиск Фибоначчи
# ---------------------------------------------------------------------------

def fib_list(n):
    F = [0, 1, 1]                           # F_1 = F_2 = 1
    while len(F) <= n:
        F.append(F[-1] + F[-2])
    return F


def fibonacci_index(L0, eps, delta):
    """Минимальный M такой, что L0 / F_M + delta <= 2 eps."""
    F = fib_list(3)
    M = 3
    while L0 / F[M] + delta > 2 * eps:
        M += 1
        F = fib_list(M)
    return M


def fibonacci_search(f, a, b, eps=None, budget=None, delta=None):
    """Шаг m (m = M, M-1, ..., 3): L -> L * F_{m-1}/F_m. На шаге m = 3 точки
    совпадают (середина), поэтому вторая точка сдвигается на delta.
    Итог: L = L0 / F_M + delta (без округлений). Внутренних вычислений M - 1."""
    L0 = b - a
    if eps is not None:
        if delta is None:
            delta = eps / 10
        M = fibonacci_index(L0, eps, delta)
        F = fib_list(M)
    else:
        M = budget - 2                      # M - 1 внутренних <= N - 3
        F = fib_list(M)
        if delta is None:
            delta = L0 / F[M] / 100         # сдвиг много меньше итоговой длины L0 / F_M
    oracle = Oracle(f, budget)
    oracle(a)
    oracle(b)
    hist = [dict(k=0, a=a, b=b)]
    k = 0
    reason = R_TOL if eps is not None else R_BUDGET
    kept = None                             # (x, f(x)) — точка, оставшаяся с прошлого шага
    for m in range(M, 2, -1):
        L = b - a
        c = a + F[m - 2] / F[m] * L
        d = a + F[m - 1] / F[m] * L
        if kept is not None:                # подставляем сохранённую точку на её место
            if abs(kept[0] - c) <= abs(kept[0] - d):
                c = kept[0]
            else:
                d = kept[0]
        if m == 3:                          # последний шаг: c = d = середина
            c = kept[0] if kept is not None else (a + b) / 2
            d = c + delta
        need = (not oracle.known(c)) + (not oracle.known(d))
        if not oracle.can(need):
            reason = R_BUDGET
            break
        if not (a < c < d < b):
            reason = R_ROUND
            break
        fc, fd = oracle(c), oracle(d)
        k += 1
        if fc <= fd:
            b = d
            kept = (c, fc)
        else:
            a = c
            kept = (d, fd)
        hist.append(dict(k=k, a=a, b=b, c=c, d=d, fc=fc, fd=fd, left=fc <= fd, m=m,
                         ratio_theory=F[m - 1] / F[m]))
    if eps is not None and b - a > 2 * eps and reason == R_TOL:
        reason = R_ROUND
    return _finish("fibonacci", oracle, a, b, k, reason, hist, M=M, delta=delta)


# ---------------------------------------------------------------------------
# Метод Брента (золотое сечение + параболическая интерполяция)
# ---------------------------------------------------------------------------

def parabola_vertex(x1, f1, x2, f2, x3, f3):
    """Вершина интерполяционной параболы по трём различным точкам.
    p(x) = f1 + D1 (x - x1) + q (x - x1)(x - x2),
    D1 = (f2 - f1)/(x2 - x1), D2 = (f3 - f2)/(x3 - x2), q = (D2 - D1)/(x3 - x1).
    Выделяя полный квадрат: p(x) = q (x - u)^2 + const,
    u = (x1 + x2)/2 - D1/(2 q).  Минимум есть только при q > 0.
    Возвращает (u, q) или (None, q), если вершины-минимума нет."""
    D1 = (f2 - f1) / (x2 - x1)
    D2 = (f3 - f2) / (x3 - x2)
    q = (D2 - D1) / (x3 - x1)
    if not q > 0:
        return None, q
    return (x1 + x2) / 2 - D1 / (2 * q), q


def brent(f, a, b, eps, max_iter=500):
    """Остановка: max(x - a, b - x) <= eps, где x — лучшая найденная точка.
    Так как X* ⊂ [a, b] (для унимодальной f), отсюда E_x <= eps.
    Возвращается x (а не середина): f(x) уже известно, лишнего вычисления нет.

    Условия принятия параболического шага u:
      1) x, w, v попарно различны (иначе многочлен не строится);
      2) q > 0 (парабола выпукла вниз, вершина — минимум);
      3) a + tol <= u <= b - tol (не выходим за интервал и не подходим к концам);
      4) |u - x| < |e|/2, e — шаг позапрошлой итерации (иначе сокращение недостаточно,
         возможны медленные «колебания» — тогда золотое сечение);
      5) если |u - x| < tol, сдвигаем u на tol (защита от совпадения точек).
    Иначе — шаг золотого сечения в большую из частей [a, x] и [x, b]."""
    oracle = Oracle(f)
    oracle(a)
    oracle(b)
    tol = eps / 4                               # минимальное расстояние между точками
    x = w = v = a + CG * (b - a)
    fx = fw = fv = oracle(x)
    d = e = 0.0
    hist = [dict(k=0, a=a, b=b, x=x, step="start")]
    k = 0
    reason = R_ITER
    while k < max_iter:
        if max(x - a, b - x) <= eps:
            reason = R_TOL
            break
        m = (a + b) / 2
        step = "golden"
        u = None
        if abs(e) > tol and len({x, w, v}) == 3:
            pts = sorted([(x, fx), (w, fw), (v, fv)])
            u, q = parabola_vertex(*pts[0], *pts[1], *pts[2])
            if u is not None and a + tol <= u <= b - tol and abs(u - x) < abs(e) / 2:
                step = "parabolic"
                e, d = d, u - x
                if abs(d) < tol:
                    d = math.copysign(tol, d if d != 0 else (m - x))
            else:
                u = None
        if step == "golden":
            e = (a - x) if x >= m else (b - x)
            d = CG * e
            if abs(d) < tol:
                d = math.copysign(tol, d)
        u = x + d
        if not (a < u < b) or u == x:
            reason = R_ROUND
            break
        fu = oracle(u)
        k += 1
        # обновление интервала и точек x (лучшая), w (вторая), v (предыдущая w)
        if fu <= fx:
            if u >= x:
                a = x
            else:
                b = x
            v, fv, w, fw = w, fw, x, fx
            x, fx = u, fu
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v, fv, w, fw = w, fw, u, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu
        hist.append(dict(k=k, a=a, b=b, x=x, u=u, fu=fu, step=step))
    res = _finish("brent", oracle, a, b, k, reason, hist, x=x)
    res.extra["steps"] = [h["step"] for h in hist[1:]]
    return res


METHODS = {
    "grid": grid_search,
    "dichotomy": dichotomy,
    "golden": golden_section,
    "fibonacci": fibonacci_search,
}
