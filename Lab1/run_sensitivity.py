"""
Раздел 7.2: чувствительность и κ_lab на полной модели.
Результаты в output/: perturb_c.csv, perturb_a.csv, perturb_b.csv, kappa_points.csv,
zero_points.csv, study_b50.txt, hist_N_b50.png, share_changed_b50.png
"""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from models import count_iter, residue_counts
from sensitivity import (perturbations, sensitivity, strict_sensitivity, kappa_lab,
                         rel_param_change)

OUT = "output"
N = count_iter


def write_csv(name, header, rows):
    with open(f"{OUT}/{name}", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def task1_and_2():
    """Таблицы N при возмущениях c, a, b для b ∈ {7,11,13,17}, a ∈ {2,3,5}."""
    rows_c, rows_a, rows_b = [], [], []
    for b in (7, 11, 13, 17):
        for a in (2, 3, 5):
            for c in range(b):
                n = N(a, b, c)
                rows_c.append([a, b, c, n, N(a, b, (c + 1) % b)])
                rows_a.append([a, b, c, n, N((a + 1) % b, b, c), N((a - 1) % b, b, c)])
                rows_b.append([a, b, c, n, N(a % (b + 1), b + 1, c % (b + 1)),
                               N(a % (b - 1), b - 1, c % (b - 1))])
    write_csv("perturb_c.csv", ["a", "b", "c", "N", "N(c+1)"], rows_c)
    write_csv("perturb_a.csv", ["a", "b", "c", "N", "N(a+1)", "N(a-1)"], rows_a)
    write_csv("perturb_b.csv", ["a", "b", "c", "N", "N(b+1)", "N(b-1)"], rows_b)

    def stats(rows, cols):
        changed = sum(1 for r in rows if any(r[j] != r[3] for j in cols))
        maxjump = max(max(abs(r[j] - r[3]) for j in cols) for r in rows)
        return changed, len(rows), maxjump

    print("Доля точек, где N меняется, и максимальный скачок |ΔN|:")
    for name, rows, cols in (("c+1", rows_c, [4]), ("a±1", rows_a, [4, 5]), ("b±1", rows_b, [4, 5])):
        ch, tot, mj = stats(rows, cols)
        print(f"  {name}: {ch}/{tot} = {ch / tot:.2f}, max|ΔN| = {mj}")

    # самые большие скачки при c -> c+1
    big = sorted(rows_c, key=lambda r: -abs(r[4] - r[3]))[:8]
    print("Крупнейшие скачки при c -> c+1:", big)
    big_b = sorted(rows_b, key=lambda r: -max(abs(r[4] - r[3]), abs(r[5] - r[3])))[:8]
    print("Крупнейшие скачки при b ± 1:", big_b)
    big_a = sorted(rows_a, key=lambda r: -max(abs(r[4] - r[3]), abs(r[5] - r[3])))[:8]
    print("Крупнейшие скачки при a ± 1:", big_a)
    return rows_c, rows_a, rows_b


POINTS10 = [(2, 7, 4), (2, 7, 1), (3, 11, 1), (0, 7, 0), (2, 7, 3),
            (6, 13, 1), (5, 17, 16), (1, 10, 1), (4, 15, 1), (3, 8, 1)]


def task3():
    rows = []
    for a, b, c in POINTS10:
        k, arg = kappa_lab(a, b, c, return_arg=True)
        n = N(a, b, c)
        detail = []
        for label, q in perturbations(a, b, c):
            s = sensitivity((a, b, c), q)
            detail.append(f"{label}:N={N(*q)},S={s:.3g}")
        rows.append([a, b, c, n, f"{k:.4g}", arg[0] if arg else "-",
                     str(arg[1]) if arg else "-", "; ".join(detail)])
    write_csv("kappa_points.csv", ["a", "b", "c", "N", "kappa_lab", "худшее возмущение", "p'",
                                   "все возмущения"], rows)
    print("\nκ_lab для 10 точек:")
    for r in rows:
        print("  ", r[:7])


def task4():
    """Точки с N = 0, где одно возмущение даёт N > 0."""
    found = []
    candidates = [(2, 7, 3), (2, 7, 5), (3, 8, 2), (4, 15, 2), (2, 9, 0), (5, 12, 7)]
    for a, b, c in candidates:
        p = (a, b, c)
        if N(*p) != 0:
            continue
        for label, q in perturbations(a, b, c):
            nq = N(*q)
            if nq > 0:
                found.append([a, b, c, label, q, 0, nq, f"{rel_param_change(p, q):.4g}",
                              strict_sensitivity(p, q), f"{sensitivity(p, q):.4g}"])
                break
    write_csv("zero_points.csv", ["a", "b", "c", "возмущение", "p'", "N(p)", "N(p')",
                                  "отн. изм. парам.", "S строгая", "S регуляриз."], found)
    print("\nТочки N = 0 -> N > 0:")
    for r in found:
        print("  ", r)


def task5():
    """Мини-исследование при b <= 50 (все a, c ∈ {0..b-1})."""
    BMAX = 50
    # предвычисляем N(a, b, c) для b = 2..51 (b+1 нужно для возмущения)
    table = {}
    for b in range(2, BMAX + 2):
        for a in range(b):
            table[(a, b)] = residue_counts(a, b)

    def Nt(a, b, c):
        return table[(a, b)][c]

    total = zero = ge2 = 0
    hist = {}
    best = (-1, None, None)
    stable_examples = []
    stable_positive = []
    share_by_b = []
    for b in range(2, BMAX + 1):
        changed_b = 0
        for a in range(b):
            for c in range(b):
                n = Nt(a, b, c)
                total += 1
                zero += n == 0
                ge2 += n >= 2
                hist[n] = hist.get(n, 0) + 1
                k, arg = kappa_lab(a, b, c, N=Nt, return_arg=True)
                if k > best[0]:
                    best = (k, (a, b, c), arg)
                pert = perturbations(a, b, c)
                if any(Nt(*q) != n for _, q in pert):
                    changed_b += 1
                elif len(pert) == 6:
                    if n > 0:
                        stable_positive.append((a, b, c, n))
                    elif len(stable_examples) < 5:
                        stable_examples.append((a, b, c, n))
        share_by_b.append((b, changed_b / (b * b)))

    lines = [
        f"Всего точек (a, b, c) при 2 <= b <= {BMAX}: {total}",
        f"N = 0: {zero} ({zero / total:.1%})",
        f"N >= 2: {ge2} ({ge2 / total:.1%})",
        f"max κ_lab = {best[0]:.4g} в точке p = {best[1]}, возмущение {best[2][0]} -> {best[2][1]}, "
        f"N(p) = {Nt(*best[1])}, N(p') = {Nt(*best[2][1])}",
        f"Примеры точек с N = 0, устойчивых при всех шести возмущениях: {stable_examples}",
        f"Все точки с N > 0, устойчивые при всех шести возмущениях: {stable_positive}",
        "Гистограмма N: " + ", ".join(f"{n}: {hist[n]}" for n in sorted(hist)),
    ]
    print("\n" + "\n".join(lines))
    with open(f"{OUT}/study_b50.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    write_csv("share_changed_b50.csv", ["b", "доля точек с ΔN != 0"],
              [[b, f"{s:.4f}"] for b, s in share_by_b])

    # гистограмма (лог-шкала по оси y, т.к. N=0 и N=1 доминируют)
    ns = sorted(hist)
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.bar(ns, [hist[n] for n in ns], color="#4a7bb7")
    ax.set_yscale("log")
    ax.set_xlabel("N(a, b, c)")
    ax.set_ylabel("число точек (лог. шкала)")
    ax.set_title("Распределение N по всем (a, b, c), 2 ≤ b ≤ 50")
    ax.grid(True, axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(f"{OUT}/hist_N_b50.png", dpi=150)

    fig, ax = plt.subplots(figsize=(7, 4.2))
    bs = [b for b, _ in share_by_b]
    ax.plot(bs, [s for _, s in share_by_b], "o-", ms=3, color="#c0504d")
    ax.set_xlabel("b")
    ax.set_ylabel("доля точек с ΔN ≠ 0")
    ax.set_title("Доля точек, где хотя бы одно возмущение ±1 меняет N")
    ax.set_ylim(0, 1.02)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(f"{OUT}/share_changed_b50.png", dpi=150)


if __name__ == "__main__":
    task1_and_2()
    task3()
    task4()
    task5()
