"""
Задание 5: неунимодальная функция g(x) = min((x-1.2)^2, (x+0.8)^2 + 0.15)
на [-2, 2] и [0.5, 2], eps = 1e-4.
"""
from common import plt, save, write_csv, fmt, NAMES_RU, MARK
from methods import METHODS
from functions import g

EPS = 1e-4
XSTAR, FSTAR = 1.2, 0.0          # глобальный минимум на обоих отрезках
X_SWITCH = 0.1625                # точка смены ветки: (x-1.2)^2 = (x+0.8)^2 + 0.15


def plot_g():
    for (lo, hi), name in (((-2.0, 2.0), "task5_g_full.png"), ((0.5, 2.0), "task5_g_right.png")):
        n = 2001
        xs = [lo + (hi - lo) * i / (n - 1) for i in range(n)]
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.plot(xs, [g(x) for x in xs], label="g(x)")
        ax.plot([XSTAR], [FSTAR], "go", label="глобальный минимум x = 1.2")
        if lo < -0.8:
            ax.plot([-0.8], [0.15], "rs", label="локальный минимум x = -0.8, g = 0.15")
            ax.axvline(X_SWITCH, color="gray", ls=":", lw=0.8)
            ax.text(X_SWITCH + 0.05, 0.75, "x = 0.1625\n(излом)", fontsize=8, color="gray")
        ax.set_xlabel("x")
        ax.set_ylabel("g(x)")
        ax.set_title(f"g(x) на [{lo:g}, {hi:g}]")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8, loc="upper left")
        save(fig, name)


def run():
    summary, hist_rows = [], []
    for (lo, hi), tag in (((-2.0, 2.0), "[-2, 2]"), ((0.5, 2.0), "[0.5, 2]")):
        for mname, m in METHODS.items():
            r = m(g, lo, hi, eps=EPS)
            ex = abs(r.x - XSTAR)
            ef = r.fx - FSTAR
            first_excl = "—"
            for h in r.history[1:]:
                if not (h["a"] <= XSTAR <= h["b"]):
                    cmp = "g(c) ≤ g(d)" if h["left"] else "g(c) > g(d)"
                    first_excl = (f"шаг {h['k']}: c = {h['c']:.4f}, d = {h['d']:.4f}, "
                                  f"g(c) = {h['fc']:.4f}, g(d) = {h['fd']:.4f}, {cmp} → "
                                  f"[{h['a']:.4f}, {h['b']:.4f}]")
                    break
            summary.append([tag, NAMES_RU[mname], r.nf, fmt(r.L), fmt(r.x, 8), fmt(ex), fmt(ef), first_excl])
            for h in r.history[:8]:
                hist_rows.append([tag, NAMES_RU[mname], h["k"], f"{h['a']:.5f}", f"{h['b']:.5f}",
                                  f"{h.get('c', float('nan')):.5f}", f"{h.get('d', float('nan')):.5f}",
                                  f"{h.get('fc', float('nan')):.5f}", f"{h.get('fd', float('nan')):.5f}",
                                  "да" if h["a"] <= XSTAR <= h["b"] else "нет"])
    write_csv("task5_summary.csv", ["отрезок", "метод", "N_f", "L", "x̂", "E_x", "E_f", "первое исключение x* = 1.2"],
              summary)
    write_csv("task5_history.csv", ["отрезок", "метод", "k", "a_k", "b_k", "c", "d", "g(c)", "g(d)", "1.2 ∈ [a_k, b_k]"],
              hist_rows)
    for r in summary:
        print(r)


if __name__ == "__main__":
    plot_g()
    run()
