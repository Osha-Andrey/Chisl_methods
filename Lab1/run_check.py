"""
Раздел 4–5 и 6.1: корректность трёх реализаций и подсчёт модульных умножений.
Результаты: output/check_table.csv, output/complexity.csv
"""
import csv
import random

from models import (count_naive, count_fastpow, count_iter, sparse_Y,
                    mults_naive, mults_fastpow, mults_iter_full)

OUT = "output"

# --- 6.1 Проверочная таблица из задания ------------------------------------
TABLE = [  # (a, b, c, значение из задания)
    (2, 7, 4, 2),
    (2, 7, 3, 0),
    (3, 11, 1, 1),
    (0, 7, 0, 1),
    (0, 7, 1, 1),
]


def residues(a, b):
    r, out = 1 % b, []
    for _ in range(b):
        out.append(r)
        r = r * a % b
    return out


def main():
    rows = []
    print("Проверочная таблица")
    print(f"{'a':>3}{'b':>4}{'c':>4} | {'задание':>7} | naive fastpow iter | решения y")
    for a, b, c, given in TABLE:
        n1, n2, n3 = count_naive(a, b, c), count_fastpow(a, b, c), count_iter(a, b, c)
        sols = [y for y, r in enumerate(residues(a, b)) if r == c]
        print(f"{a:>3}{b:>4}{c:>4} | {given:>7} | {n1:>5} {n2:>7} {n3:>4} | {sols}")
        rows.append([a, b, c, given, n1, n2, n3, n1 == n2 == n3, " ".join(map(str, sols)),
                     " ".join(map(str, residues(a, b)))])
    with open(f"{OUT}/check_table.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["a", "b", "c", "N_задание", "naive", "fastpow", "iter", "совпадают",
                    "решения_y", "a^y mod b, y=0..b-1"])
        w.writerows(rows)

    # --- Случайная сверка трёх реализаций -----------------------------------
    random.seed(1)
    checked = 0
    for _ in range(3000):
        b = random.randint(2, 120)
        a, c = random.randrange(b), random.randrange(b)
        assert count_naive(a, b, c) == count_fastpow(a, b, c) == count_iter(a, b, c), (a, b, c)
        checked += 1
    # и все точки при b <= 25
    for b in range(2, 26):
        for a in range(b):
            for c in range(b):
                assert count_naive(a, b, c) == count_fastpow(a, b, c) == count_iter(a, b, c)
                checked += 1
    print(f"\nСверка: {checked} точек, все три реализации совпали")

    # --- Раздел 5: число модульных умножений --------------------------------
    b, k = 10_000, 500
    full = range(b)
    Y = sparse_Y(b, k)
    comp = [
        ["count_naive", mults_naive(full), mults_naive(Y), "b(b-1)/2", "≈ k·b/2"],
        ["count_fastpow", mults_fastpow(full), mults_fastpow(Y), "≈ 1.5·b·log2 b", "≈ 1.5·k·log2 b"],
        ["count_iter", mults_iter_full(b), mults_iter_full(b), "b", "b (весь диапазон)"],
    ]
    print(f"\nЧисло модульных умножений, b = {b}, k = {k}, |Y| = {len(Y)}")
    for r in comp:
        print(f"{r[0]:<14} full = {r[1]:>11,}   sparse = {r[2]:>10,}")
    with open(f"{OUT}/complexity.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["реализация", "полный диапазон", "разреженный Y", "формула (полн.)", "формула (разр.)"])
        w.writerows(comp)


if __name__ == "__main__":
    main()
