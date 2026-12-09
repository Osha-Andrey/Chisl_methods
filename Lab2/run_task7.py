"""
Задание 7: метод Брента против золотого сечения на f3, f4, f5, eps ∈ {1e-4, 1e-6}.
"""
from common import plt, save, write_csv, fmt
from methods import brent, golden_section, parabola_vertex
from functions import REF, errors

EPS = [1e-4, 1e-6]


def check_vertex():
    """Проверка формулы вершины: для точной параболы вершина находится точно."""
    p = lambda x: 3 * (x - 0.37) ** 2 + 1
    u, q = parabola_vertex(-1.0, p(-1.0), 0.2, p(0.2), 1.5, p(1.5))
    print(f"Вершина параболы 3(x-0.37)^2+1 по трём точкам: u = {u!r}, q = {q!r}")
    return u, q


def main():
    check_vertex()
    rows = []
    runs = {}
    for fname in ("f3", "f4", "f5"):
        f = REF[fname][0]
        for eps in EPS:
            g = golden_section(f, -2.0, 2.0, eps=eps)
            b = brent(f, -2.0, 2.0, eps)
            runs[(fname, eps)] = b
            for r, crit in ((g, "L ≤ 2ε, x̂ — середина"), (b, "max(x−a, b−x) ≤ ε, x̂ — лучшая точка")):
                ex, ef = errors(fname, r.x)
                steps = r.extra.get("steps")
                npar = steps.count("parabolic") if steps else "—"
                ngold = steps.count("golden") if steps else "—"
                rows.append([fname, f"{eps:g}", "Брент" if r.method == "brent" else "золотое сечение",
                             r.nf, r.iters, npar, ngold, fmt(r.L), fmt(r.x, 10), fmt(ex), fmt(ef),
                             r.reason, crit])
                print(rows[-1][:12])
    write_csv("task7_brent_vs_golden.csv",
              ["f", "ε", "метод", "N_f", "итераций", "параб. шагов", "золотых шагов", "L", "x̂", "E_x", "E_f",
               "причина", "критерий"], rows)

    # типы шагов Брента при eps = 1e-6
    for fname in ("f3", "f4", "f5"):
        r = runs[(fname, 1e-6)]
        hs = r.history[1:]
        fig, axs = plt.subplots(1, 2, figsize=(11, 3.8))
        ks = [h["k"] for h in hs]
        Ls = [h["b"] - h["a"] for h in hs]
        colors = ["#2a9d8f" if h["step"] == "parabolic" else "#e76f51" for h in hs]
        axs[0].semilogy(ks, Ls, color="gray", lw=0.8)
        axs[0].scatter(ks, Ls, c=colors, s=22, zorder=3)
        axs[0].set_xlabel("итерация k")
        axs[0].set_ylabel("b_k − a_k")
        axs[0].set_title(f"Брент на {fname}: длина интервала")
        axs[0].grid(True, which="both", alpha=0.3)
        errs = [max(abs(h["x"] - 0.37), 1e-17) for h in hs]
        axs[1].semilogy(ks, errs, color="gray", lw=0.8)
        axs[1].scatter(ks, errs, c=colors, s=22, zorder=3)
        axs[1].set_xlabel("итерация k")
        axs[1].set_ylabel("|x_k − 0.37| (лучшая точка)")
        axs[1].set_title("зелёный — параболический шаг, красный — золотой")
        axs[1].grid(True, which="both", alpha=0.3)
        save(fig, f"task7_brent_steps_{fname}.png")


if __name__ == "__main__":
    main()
