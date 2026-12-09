"""
Раздел 8: разреженная модель N_sp, k = 500.
Результаты в output/: sparse_check.csv, sparse_timing.csv, sparse_timing.png,
sparse_kappa.csv, sparse_b1e12.txt
"""
import csv
import random
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from models import (count_sp_naive, count_sp_fastpow, count_sp_iter, sparse_Y,
                    mults_naive, binpow)
from sensitivity import perturbations, sensitivity

OUT = "output"
K = 500
LIMIT = 60.0          # секунд: дольше — «не выполнять», даём оценку


def write_csv(name, header, rows):
    with open(f"{OUT}/{name}", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def exp1_check():
    rows = []
    random.seed(7)
    bs = [2, 3, 10, 100, 499, 500, 501, 997, 1000, 4096, 10_000, 65_537, 100_000]
    for b in bs:
        pairs = {(2 % b, 1 % b), (3 % b, 1 % b), (0, 0), (0, 1 % b), (b - 1, 1 % b)}
        while len(pairs) < min(b * b, 8 if b <= 10_000 else 5):
            pairs.add((random.randrange(b), random.randrange(b)))
        for a, c in sorted(pairs):
            n1, n2, n3 = count_sp_naive(a, b, c), count_sp_fastpow(a, b, c), count_sp_iter(a, b, c)
            rows.append([a, b, c, len(sparse_Y(b)), n1, n2, n3, n1 == n2 == n3])
    ok = all(r[-1] for r in rows)
    print(f"Эксперимент 1: {len(rows)} точек, b ≤ 1e5, совпадение всех трёх: {ok}")
    write_csv("sparse_check.csv", ["a", "b", "c", "|Y(b)|", "sp_naive", "sp_fastpow", "sp_iter", "совпадают"], rows)


def timed(f, *args):
    t0 = time.perf_counter()
    r = f(*args)
    return time.perf_counter() - t0, r


def exp2_timing():
    a, c = 2, 1
    BS = [10 ** 3, 10 ** 5, 10 ** 7, 10 ** 9, 10 ** 12, 10 ** 15]
    rows, data = [], {"naive": {}, "fastpow": {}, "iter": {}}
    # опорные точки для экстраполяции
    ref_naive = None      # (b, t, умножений)
    ref_iter = None       # (b, t)
    for b in BS:
        row = [f"1e{len(str(b)) - 1}"]
        # --- naive: время ∝ числу умножений = сумма y по Y(b) ≈ k b / 2
        work = mults_naive(sparse_Y(b))
        if ref_naive is None or ref_naive[1] * work / ref_naive[2] < LIMIT:
            t, _ = timed(count_sp_naive, a, b, c)
            ref_naive = (b, t, work)
            data["naive"][b] = (t, False)
            row.append(f"{t:.4g}")
        else:
            est = ref_naive[1] * work / ref_naive[2]
            data["naive"][b] = (est, True)
            row.append(f"не выполнять (оценка ≈ {est:.3g} с)")
        # --- fastpow
        t, _ = timed(count_sp_fastpow, a, b, c)
        data["fastpow"][b] = (t, False)
        row.append(f"{t:.4g}")
        # --- iter: время ∝ b
        if ref_iter is None or ref_iter[1] * b / ref_iter[0] < LIMIT:
            t, _ = timed(count_sp_iter, a, b, c)
            ref_iter = (b, t)
            data["iter"][b] = (t, False)
            row.append(f"{t:.4g}")
        else:
            est = ref_iter[1] * b / ref_iter[0]
            data["iter"][b] = (est, True)
            row.append(f"не выполнять (оценка ≈ {est:.3g} с)")
        rows.append(row)
        print(row)
    write_csv("sparse_timing.csv", ["b", "count_sp_naive", "count_sp_fastpow", "count_sp_iter"], rows)

    fig, ax = plt.subplots(figsize=(7, 4.8))
    styles = {"naive": ("o", "count_sp_naive"), "fastpow": ("s", "count_sp_fastpow"), "iter": ("^", "count_sp_iter")}
    for key, (m, label) in styles.items():
        meas = [(b, t) for b, (t, e) in data[key].items() if not e]
        est = [(b, t) for b, (t, e) in data[key].items() if e]
        line, = ax.loglog(*zip(*meas), marker=m, label=f"{label} (замер)")
        if est:
            ax.loglog([meas[-1][0]] + [b for b, _ in est], [meas[-1][1]] + [t for _, t in est],
                      marker=m, ls="--", mfc="none", color=line.get_color(), label=f"{label} (оценка)")
    ax.axhline(LIMIT, color="gray", lw=0.8, ls=":")
    ax.text(1.2e3, LIMIT * 1.4, "60 с", color="gray", fontsize=8)
    ax.set_xlabel("b")
    ax.set_ylabel("время, с")
    ax.set_title("Разреженная модель, k = 500, a = 2, c = 1")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(f"{OUT}/sparse_timing.png", dpi=150)


def exp3_kappa():
    rows = []
    Nsp = count_sp_fastpow
    for b in (10 ** 6, 10 ** 9, 10 ** 12):
        for a, c in ((2, 1), (3, 1), (7, 1), (3, 9)):
            p = (a, b, c)
            n = Nsp(*p)
            best, arg, det = 0.0, None, []
            for label, q in perturbations(*p):
                nq = Nsp(*q)
                s = sensitivity(p, q, N=Nsp, Np=n, Nq=nq)
                det.append(f"{label}:{nq}")
                if s is not None and s > best:
                    best, arg = s, label
            rows.append([a, f"1e{len(str(b)) - 1}", c, n, f"{best:.4g}", arg or "-", " ".join(det)])
            print(rows[-1])
    write_csv("sparse_kappa.csv", ["a", "b", "c", "N_sp", "kappa_lab", "худшее", "N_sp при возмущениях"], rows)


def exp4_b1e12():
    b, c = 10 ** 12, 1
    Y = sparse_Y(b)
    random.seed(3)
    sample = [random.randrange(2, b - 1) for _ in range(2000)] + list(range(2, 200))
    counts = {}
    exceptions = []
    for a in sample:
        n = sum(1 for y in Y if binpow(a, y, b) == c)
        counts[n] = counts.get(n, 0) + 1
        if n != 1:
            exceptions.append((a, n))
    special = []
    for a in (0, 1, b - 1, 7, 49):
        n = sum(1 for y in Y if binpow(a, y, b) == c)
        special.append((a, n))
    # сколько y из Y чётные (важно для a = b-1 ≡ -1)
    even = sum(1 for y in Y if y % 2 == 0)
    lines = [
        f"b = 1e12, c = 1, |Y| = {len(Y)}, Y[0] = {Y[0]}, Y[1] = {Y[1]}, Y[-1] = {Y[-1]}",
        f"Случайные a (2000 шт.) и a = 2..199: распределение N_sp = {counts}",
        f"Исключения (N_sp != 1) среди них: {exceptions[:20]}",
        f"Особые a: {special}",
        f"Чётных y в Y(b): {even}",
    ]
    print("\n".join(lines))
    with open(f"{OUT}/sparse_b1e12.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    exp1_check()
    exp2_timing()
    exp3_kappa()
    exp4_b1e12()
