"""
Модель: число решений сравнения a^y ≡ c (mod b), y ∈ {0, ..., b-1}.

Соглашения (раздел 3 задания):
  b >= 2, a, c ∈ {0, ..., b-1}, 0^0 = 1.

Все функции имеют сигнатуру (a: int, b: int, c: int) -> int.
Сторонние библиотеки не используются.
"""


# ---------------------------------------------------------------------------
# Вспомогательное: быстрое (двоичное) возведение в степень по модулю
# ---------------------------------------------------------------------------

def binpow(a: int, y: int, b: int) -> int:
    """a^y mod b двоичным возведением в степень (собственная реализация)."""
    result = 1 % b
    base = a % b
    while y > 0:
        if y & 1:
            result = (result * base) % b
        y >>= 1
        if y:
            base = (base * base) % b
    return result


def binpow_mults(y: int) -> int:
    """Сколько модульных умножений делает binpow при показателе y."""
    if y == 0:
        return 0
    squarings = y.bit_length() - 1      # возведения base в квадрат
    multiplies = bin(y).count("1")      # домножения result на base
    return squarings + multiplies


def naive_pow(a: int, y: int, b: int) -> int:
    """a^y mod b через y последовательных умножений."""
    r = 1 % b
    for _ in range(y):
        r = (r * a) % b
    return r


# ---------------------------------------------------------------------------
# Полная модель: y пробегает весь диапазон 0..b-1
# ---------------------------------------------------------------------------

def count_naive(a: int, b: int, c: int) -> int:
    cnt = 0
    for y in range(b):
        if naive_pow(a, y, b) == c:
            cnt += 1
    return cnt


def count_fastpow(a: int, b: int, c: int) -> int:
    cnt = 0
    for y in range(b):
        if binpow(a, y, b) == c:
            cnt += 1
    return cnt


def count_iter(a: int, b: int, c: int) -> int:
    cnt = 0
    r = 1 % b                 # a^0 = 1 (в т.ч. 0^0 = 1)
    for _ in range(b):
        if r == c:
            cnt += 1
        r = (r * a) % b       # a^(y+1) = a^y * a
    return cnt


def residue_counts(a: int, b: int) -> list:
    """Для фиксированных (a, b) за один проход возвращает cnt[c] = N(a, b, c)
    для всех c сразу. Используется в мини-исследовании, чтобы не пересчитывать."""
    cnt = [0] * b
    r = 1 % b
    for _ in range(b):
        cnt[r] += 1
        r = (r * a) % b
    return cnt


# ---------------------------------------------------------------------------
# Число модульных умножений (для таблицы сложности)
# ---------------------------------------------------------------------------

def mults_naive(ys) -> int:
    return sum(ys)


def mults_fastpow(ys) -> int:
    return sum(binpow_mults(y) for y in ys)


def mults_iter_full(b: int) -> int:
    return b  # одно умножение на каждый y (последнее можно не делать: b-1)


# ---------------------------------------------------------------------------
# Разреженная модель
# ---------------------------------------------------------------------------

K_DEFAULT = 500


def sparse_Y(b: int, k: int = K_DEFAULT) -> list:
    """Y(b) = { floor(i (b-1) / (k-1)) : i = 0..k-1 } как отсортированное множество."""
    ys = sorted({(i * (b - 1)) // (k - 1) for i in range(k)})
    return ys


def count_sp_naive(a: int, b: int, c: int, k: int = K_DEFAULT) -> int:
    return sum(1 for y in sparse_Y(b, k) if naive_pow(a, y, b) == c)


def count_sp_fastpow(a: int, b: int, c: int, k: int = K_DEFAULT) -> int:
    return sum(1 for y in sparse_Y(b, k) if binpow(a, y, b) == c)


def count_sp_iter(a: int, b: int, c: int, k: int = K_DEFAULT) -> int:
    """Полный проход по y = 0..b-1 с пересчётом r = a^y mod b;
    проверяем условие только когда y попадает в Y(b) (указатель по
    отсортированному Y, поэтому проверка принадлежности O(1))."""
    ys = sparse_Y(b, k)
    j = 0
    cnt = 0
    r = 1 % b
    for y in range(b):
        if y == ys[j]:
            if r == c:
                cnt += 1
            j += 1
            if j == len(ys):
                break          # дальше Y(b) пуст, но сам проход всё равно Θ(b)
        r = (r * a) % b
    return cnt
