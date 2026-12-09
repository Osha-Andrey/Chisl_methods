"""
Задание 6: масштабирование значений f~(x) = A f(x) + B, A > 0.
Золотое сечение, eps = 1e-6, A ∈ {1e-12, 1, 1e12}, B ∈ {0, 1e16}, функции f3 и f5.
Отдельные сравнения проверяются в mpmath с 80 десятичными знаками.
"""
import mpmath

from common import plt, save, write_csv, fmt
from methods import golden_section
from functions import f3, f5, C

mpmath.mp.dps = 80
EPS = 1e-6
AS = [1e-12, 1.0, 1e12]
BS = [0.0, 1e16]
FUNCS = {"f3": (f3, 2), "f5": (f5, 4)}


def exact_cmp(A, B, p, c, d):
    """Точное сравнение A (c - 0.37)^p + B  и  A (d - 0.37)^p + B для тех же float-точек c, d.
    0.37 берём как то же double-число, что и в коде."""
    mc = mpmath.mpf(A) * (mpmath.mpf(c) - mpmath.mpf(C)) ** p + mpmath.mpf(B)
    md = mpmath.mpf(A) * (mpmath.mpf(d) - mpmath.mpf(C)) ** p + mpmath.mpf(B)
    return mc <= md, mc, md


def main():
    rows, detail = [], []
    seqs = {}
    for fname, (f, p) in FUNCS.items():
        ref = golden_section(f, -2.0, 2.0, eps=EPS)
        ref_seq = [h["left"] for h in ref.history[1:]]
        for A in AS:
            for B in BS:
                ft = (lambda f, A, B: (lambda x: A * f(x) + B))(f, A, B)
                r = golden_section(ft, -2.0, 2.0, eps=EPS)
                seq = [h["left"] for h in r.history[1:]]
                seqs[(fname, A, B)] = r
                ties = sum(1 for h in r.history[1:] if h["fc"] == h["fd"])
                first_diff = next((i for i, (u, v) in enumerate(zip(seq, ref_seq)) if u != v), None)
                # точная проверка первого расхождения с эталоном
                diff_txt = "—"
                if first_diff is not None:
                    h = r.history[first_diff + 1]
                    ok_left, mc, md = exact_cmp(A, B, p, h["c"], h["d"])
                    diff_txt = (f"шаг {first_diff + 1}: float даёт f~(c) = {h['fc']!r}, f~(d) = {h['fd']!r} "
                                f"(→ {'[a,d]' if h['left'] else '[c,b]'}); точно (80 знаков) "
                                f"f~(c) - f~(d) = {mpmath.nstr(mc - md, 6)} → {'[a,d]' if ok_left else '[c,b]'}")
                    detail.append([fname, f"{A:g}", f"{B:g}", diff_txt])
                ex = abs(r.x - C)
                ef = f(r.x)          # ошибка по исходной f (f* = 0)
                ef_scaled = r.fx - (A * 0 + B)
                rows.append([fname, f"{A:g}", f"{B:g}", r.nf, r.iters, fmt(r.L), fmt(r.x, 10), fmt(ex), fmt(ef),
                             fmt(ef_scaled), ties, first_diff + 1 if first_diff is not None else "нет"])
                print(rows[-1])
    write_csv("task6_scaling.csv",
              ["f", "A", "B", "N_f", "итераций", "L", "x̂", "E_x", "E_f по исходной f",
               "f~(x̂) - f~*", "равенств f~(c)=f~(d)", "первое расхождение сравнений"], rows)
    write_csv("task6_first_diff.csv", ["f", "A", "B", "первое изменённое сравнение"], detail)
    for d in detail:
        print(d)

    # интервал неопределённости: эталон и сдвиг B = 1e16
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    for ax, fname in zip(axs, FUNCS):
        for A in AS:
            for B in BS:
                r = seqs[(fname, A, B)]
                mids = [(h["a"] + h["b"]) / 2 for h in r.history]
                ax.plot(range(len(mids)), mids, marker=".", ms=3, label=f"A = {A:g}, B = {B:g}")
        ax.axhline(C, color="k", lw=0.7, ls=":")
        ax.set_xlabel("итерация k")
        ax.set_ylabel("середина интервала (a_k + b_k)/2")
        ax.set_title(f"Золотое сечение для A·{fname} + B")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=7)
    save(fig, "task6_scaling.png")


if __name__ == "__main__":
    main()
