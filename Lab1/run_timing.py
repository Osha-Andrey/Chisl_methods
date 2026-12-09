"""
Раздел 6.2: замеры времени на полном диапазоне, a = 2, c = 1.
Результаты: output/timing.csv, output/timing_loglog.png
(matplotlib используется только для графика)
"""
import csv
import math
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from models import count_naive, count_fastpow, count_iter

OUT = "output"
BS = [100, 300, 1000, 3000, 10_000]
A, C = 2, 1
FUNCS = [("count_naive", count_naive), ("count_fastpow", count_fastpow), ("count_iter", count_iter)]


def measure(f, b, min_total=0.3, max_rep=50):
    """Минимум из нескольких повторов (короткие замеры повторяем)."""
    best, total, rep = math.inf, 0.0, 0
    while rep < max_rep and (rep < 1 or total < min_total):
        t0 = time.perf_counter()
        f(A, b, C)
        dt = time.perf_counter() - t0
        best, total, rep = min(best, dt), total + dt, rep + 1
    return best


def slope(xs, ys):
    """Наклон прямой МНК в логарифмических осях."""
    lx, ly = [math.log10(x) for x in xs], [math.log10(y) for y in ys]
    mx, my = sum(lx) / len(lx), sum(ly) / len(ly)
    num = sum((u - mx) * (v - my) for u, v in zip(lx, ly))
    den = sum((u - mx) ** 2 for u in lx)
    return num / den


def main():
    times = {name: [] for name, _ in FUNCS}
    for b in BS:
        for name, f in FUNCS:
            t = measure(f, b)
            times[name].append(t)
            print(f"b = {b:>6}  {name:<14} {t:.6f} s")

    slopes = {n: slope(BS, ts) for n, ts in times.items()}
    # наклон по двум последним точкам (асимптотический режим)
    slopes_tail = {n: slope(BS[-3:], ts[-3:]) for n, ts in times.items()}
    print("\nНаклоны (все точки):", {k: round(v, 3) for k, v in slopes.items()})
    print("Наклоны (b >= 1000):", {k: round(v, 3) for k, v in slopes_tail.items()})

    t_naive, t_iter, t_fast = times["count_naive"][-1], times["count_iter"][-1], times["count_fastpow"][-1]
    print(f"\nb = 1e4: naive / iter = {t_naive / t_iter:.0f},  fastpow / iter = {t_fast / t_iter:.1f}")
    est = t_naive * (10 ** 5 / 10 ** 4) ** 2
    print(f"Экстраполяция naive на b = 1e5: {t_naive:.2f} * 100 = {est:.0f} s ≈ {est / 60:.1f} мин")

    with open(f"{OUT}/timing.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["b"] + [n for n, _ in FUNCS])
        for i, b in enumerate(BS):
            w.writerow([b] + [f"{times[n][i]:.6g}" for n, _ in FUNCS])
        w.writerow(["наклон (МНК)"] + [f"{slopes[n]:.3f}" for n, _ in FUNCS])
        w.writerow(["наклон (b>=1000)"] + [f"{slopes_tail[n]:.3f}" for n, _ in FUNCS])
        w.writerow(["naive/iter при 1e4", f"{t_naive / t_iter:.0f}"])
        w.writerow(["оценка naive при 1e5, c", f"{est:.0f}"])

    fig, ax = plt.subplots(figsize=(7, 4.8))
    markers = {"count_naive": "o", "count_fastpow": "s", "count_iter": "^"}
    for name, _ in FUNCS:
        ax.loglog(BS, times[name], marker=markers[name], label=f"{name} (наклон ≈ {slopes_tail[name]:.2f})")
    # ориентиры наклонов 1 и 2
    x0, x1 = BS[0], BS[-1]
    y0 = times["count_iter"][0] * 0.4
    ax.loglog([x0, x1], [y0, y0 * (x1 / x0)], "k--", lw=0.8, label="наклон 1")
    y0 = times["count_naive"][0] * 2.5
    ax.loglog([x0, x1], [y0, y0 * (x1 / x0) ** 2], "k:", lw=0.8, label="наклон 2")
    ax.set_xlabel("b")
    ax.set_ylabel("время, с")
    ax.set_title("Время вычисления N(2, b, 1) на полном диапазоне")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(f"{OUT}/timing_loglog.png", dpi=150)


if __name__ == "__main__":
    main()
