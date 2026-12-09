"""
Задание 4: сравнение функций, точности и бюджета.
Результаты: task4_tolerance.csv, task4_edge.csv, task4_budget.csv, графики task4_*.png
"""
import math

from common import plt, save, write_csv, fmt, NAMES_RU, MARK
from methods import METHODS, TAU, fib_list, fibonacci_index, R_GRID
from functions import REF, errors

A, B = -2.0, 2.0
L0 = B - A
EPS = [1e-2, 1e-4, 1e-6]
BUDGETS = [10, 20, 40]
HEADER = ["функция", "метод", "ε / N", "N_f", "итераций", "L", "x̂", "E_x", "E_f", "причина"]


def theory_nf(method, eps):
    """Оценка N_f по формулам задания 3 (включая f(a), f(b) и f(x̂))."""
    if method == "grid":
        n = math.ceil(L0 / eps)
        return n + 1 + 1                              # узлы + f(x̂) (если x̂ не узел)
    if method == "dichotomy":
        d = eps / 2
        k = math.ceil(math.log2((L0 - d) / (2 * eps - d)))
        return 2 + 2 * k + 1
    if method == "golden":
        k = math.ceil(math.log(2 * eps / L0) / math.log(TAU))
        return 2 + (k + 1) + 1
    if method == "fibonacci":
        M = fibonacci_index(L0, eps, eps / 10)
        return 2 + (M - 1) + 1


def run_row(fname, mname, res, label):
    if res.reason == R_GRID:
        return [fname, NAMES_RU[mname], label, f"({res.extra['nodes_theory']} узлов)", "—", "—", "—", "—", "—",
                res.reason]
    ex, ef = errors(fname, res.x)
    return [fname, NAMES_RU[mname], label, res.nf, res.iters, fmt(res.L), fmt(res.x, 8), fmt(ex), fmt(ef),
            res.reason]


def tolerance():
    rows, data = [], {}
    for fname in ("f1", "f2", "f3", "f4", "f5", "f6"):
        f = REF[fname][0]
        for eps in EPS:
            for mname, m in METHODS.items():
                r = m(f, A, B, eps=eps)
                rows.append(run_row(fname, mname, r, f"{eps:g}"))
                data[(fname, mname, eps)] = r
    write_csv("task4_tolerance.csv", HEADER, rows)

    edge_rows = []
    for fname in ("f0", "edge"):
        f = REF[fname][0]
        for mname, m in METHODS.items():
            r = m(f, A, B, eps=1e-4)
            edge_rows.append(run_row(fname, mname, r, "1e-4"))
    write_csv("task4_edge.csv", HEADER, edge_rows)

    # сравнение с теорией (N_f для f3)
    th = []
    for eps in EPS:
        for mname in METHODS:
            r = data[("f3", mname, eps)]
            th.append([NAMES_RU[mname], f"{eps:g}", theory_nf(mname, eps),
                       r.nf if r.reason != R_GRID else "не считали"])
    write_csv("task4_theory_nf.csv", ["метод", "ε", "N_f теория", "N_f эксперимент (f3)"], th)
    for r in th:
        print(r)
    return data


def budget():
    rows, data = [], {}
    for fname in ("f3", "f6"):
        f = REF[fname][0]
        for N in BUDGETS:
            for mname, m in METHODS.items():
                r = m(f, A, B, budget=N)
                assert r.nf <= N, (fname, mname, N, r.nf)
                rows.append(run_row(fname, mname, r, f"N = {N}"))
                data[(fname, mname, N)] = r
    write_csv("task4_budget.csv", HEADER, rows)
    return data


def plots(tol, bud):
    # N_f от требуемой точности (f3; для сетки при 1e-6 — теоретическое число узлов)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for mname in METHODS:
        xs, ys = [], []
        for eps in EPS:
            r = tol[("f3", mname, eps)]
            if r.reason == R_GRID:
                ax.loglog([eps], [r.extra["nodes_theory"]], MARK[mname], mfc="none", color="C0", ms=8)
                ax.annotate("лимит превышен\n(теор. число узлов)", (eps, r.extra["nodes_theory"]),
                            fontsize=7, xytext=(8, -18), textcoords="offset points")
                continue
            xs.append(eps)
            ys.append(r.nf)
        ax.loglog(xs, ys, marker=MARK[mname], label=NAMES_RU[mname])
    ax.set_xlim(3e-2, 2e-7)
    ax.set_xlabel("требуемая точность ε")
    ax.set_ylabel("N_f")
    ax.set_title("Число вычислений функции от точности (f₃)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    save(fig, "task4_nf_vs_eps.png")

    # итоговая длина и ошибки от затрат (бюджетные запуски + точностные)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.3))
    for fname, ax in zip(("f3", "f6"), axs):
        for mname in METHODS:
            pts = sorted((bud[(fname, mname, N)].nf, bud[(fname, mname, N)].L) for N in BUDGETS)
            ax.semilogy(*zip(*pts), marker=MARK[mname], label=NAMES_RU[mname])
        ax.set_xlabel("N_f (фактически)")
        ax.set_ylabel("итоговая длина L")
        ax.set_title(f"Бюджет N ∈ {{10, 20, 40}}, {fname}")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=8)
    save(fig, "task4_length_vs_nf.png")

    fig, axs = plt.subplots(1, 2, figsize=(11, 4.3))
    for ax, key, title in ((axs[0], 0, "E_x"), (axs[1], 1, "E_f")):
        for mname in METHODS:
            pts = []
            for N in BUDGETS:
                r = bud[("f3", mname, N)]
                pts.append((r.nf, max(errors("f3", r.x)[key], 1e-300)))
            for eps in EPS:
                r = tol[("f3", mname, eps)]
                if r.reason != R_GRID:
                    pts.append((r.nf, max(errors("f3", r.x)[key], 1e-300)))
            pts.sort()
            ax.loglog(*zip(*pts), marker=MARK[mname], ls="-", label=NAMES_RU[mname])
        ax.set_xlabel("N_f")
        ax.set_ylabel(title)
        ax.set_title(f"{title} от затрат, f₃ (бюджетные и точностные запуски)")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=8)
    save(fig, "task4_errors_vs_nf.png")


if __name__ == "__main__":
    tol = tolerance()
    bud = budget()
    plots(tol, bud)
    import csv
    for name in ("task4_tolerance.csv", "task4_edge.csv", "task4_budget.csv"):
        print("\n==", name)
        for row in csv.reader(open("output/" + name, encoding="utf-8")):
            print(" | ".join(row))
