"""
Задание 1.3 (пример: малое E_f при большом E_x) и задание 3
(изменение интервала неопределённости на f(x) = (x - 0.37)^2, [-2, 2]).
"""
import math

from common import OUT, plt, save, write_csv, NAMES_RU, MARK
from methods import dichotomy, golden_section, fibonacci_search, fib_list, TAU
from functions import f3, C

A, B = -2.0, 2.0


def task1_example():
    rows = []
    for dx in (1e-1, 1e-2, 1e-3):
        x = C + dx
        rows.append([f"{dx:g}", f"{(x - C) ** 2:.3g}", f"{(x - C) ** 4:.3g}", f"{dx:g}"])
    write_csv("task1_ef_vs_ex.csv", ["E_x = |x̂ - c|", "E_f для (x-c)^2", "E_f для (x-c)^4", "E_x"], rows)
    print("Задание 1.3:", rows)


def task3():
    L0 = B - A
    runs = {
        "dichotomy": dichotomy(f3, A, B, eps=None, delta=1e-3, max_iter=30),
        "golden": golden_section(f3, A, B, eps=1e-6),
        "fibonacci": fibonacci_search(f3, A, B, eps=1e-6),
    }
    series = {}
    for name, r in runs.items():
        Ls = [h["b"] - h["a"] for h in r.history]
        rs = [Ls[i + 1] / Ls[i] for i in range(len(Ls) - 1)]
        series[name] = (Ls, rs)
        print(f"{name}: итераций {r.iters}, N_f = {r.nf}, L = {r.L:.3g}, причина: {r.reason}")
        print("   r_k первые:", [round(v, 5) for v in rs[:4]], " последние:", [round(v, 5) for v in rs[-4:]])

    # аналитика
    delta = runs["dichotomy"].extra["delta"]
    M = runs["fibonacci"].extra["M"]
    F = fib_list(M)
    dich_th = [(L0 - delta) / 2 ** k + delta for k in range(len(series["dichotomy"][0]))]
    gold_th = [L0 * TAU ** k for k in range(len(series["golden"][0]))]
    fib_th = [L0 * F[M - k] / F[M] for k in range(M - 2)] + [L0 / F[M] + runs["fibonacci"].extra["delta"]]

    rows = []
    for name, (Ls, rs) in series.items():
        th = {"dichotomy": dich_th, "golden": gold_th, "fibonacci": fib_th}[name]
        for k, Lk in enumerate(Ls):
            rows.append([name, k, f"{Lk:.10g}", f"{th[k]:.10g}" if k < len(th) else "",
                         f"{rs[k]:.6f}" if k < len(rs) else ""])
    write_csv("task3_intervals.csv", ["метод", "k", "L_k", "L_k (теория)", "r_k = L_{k+1}/L_k"], rows)

    # дихотомия при разных delta — зависимость r_k от delta
    dich_d = {}
    for d in (1e-2, 1e-3, 1e-5):
        r = dichotomy(f3, A, B, eps=None, delta=d, max_iter=30)
        Ls = [h["b"] - h["a"] for h in r.history]
        dich_d[d] = [Ls[i + 1] / Ls[i] for i in range(len(Ls) - 1)]

    # --- графики
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for name, (Ls, _) in series.items():
        ax.semilogy(range(len(Ls)), Ls, marker=MARK[name], ms=3, label=NAMES_RU[name])
    ax.semilogy(range(len(dich_th)), dich_th, "k:", lw=0.9, label="дихотомия, теория")
    ax.axhline(2e-6, color="gray", lw=0.7, ls="--")
    ax.text(0.5, 2.6e-6, "2ε = 2·10⁻⁶", fontsize=8, color="gray")
    ax.set_xlabel("номер итерации k")
    ax.set_ylabel("L_k")
    ax.set_title("Длина интервала неопределённости, f₃, δ = 10⁻³ для дихотомии")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    save(fig, "task3_lengths.png")

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for name, (_, rs) in series.items():
        ax.plot(range(len(rs)), rs, marker=MARK[name], ms=3, label=NAMES_RU[name])
    ax.axhline(TAU, color="gray", lw=0.7, ls="--")
    ax.text(0, TAU + 0.01, "τ ≈ 0.618", fontsize=8, color="gray")
    ax.axhline(0.5, color="gray", lw=0.7, ls=":")
    ax.set_xlabel("номер итерации k")
    ax.set_ylabel("r_k = L_{k+1} / L_k")
    ax.set_title("Отношение соседних длин (δ = 10⁻³ для дихотомии)")
    ax.set_ylim(0.45, 1.02)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    save(fig, "task3_ratios.png")

    fig, ax = plt.subplots(figsize=(7, 4.2))
    for d, rs in dich_d.items():
        ax.plot(range(len(rs)), rs, marker="o", ms=3, label=f"δ = {d:g}")
    ax.set_xlabel("номер итерации k")
    ax.set_ylabel("r_k")
    ax.set_title("Дихотомия: r_k → 1, переход тем позже, чем меньше δ")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    save(fig, "task3_dichotomy_delta.png")

    # Фибоначчи: F_{m-1}/F_m -> τ
    F = fib_list(30)
    print("F_{m-1}/F_m:", [(m, round(F[m - 1] / F[m], 6)) for m in (3, 4, 5, 6, 10, 20, 30)])
    print("Фибоначчи: M =", M, ", F_M =", F[M] if M < len(F) else fib_list(M)[M])


if __name__ == "__main__":
    task1_example()
    task3()
