import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = "output"
os.makedirs(OUT, exist_ok=True)

NAMES_RU = {"grid": "сетка", "dichotomy": "дихотомия", "golden": "золотое сечение",
            "fibonacci": "Фибоначчи", "brent": "Брент"}
MARK = {"grid": "o", "dichotomy": "s", "golden": "^", "fibonacci": "D", "brent": "v"}


def write_csv(name, header, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def fmt(v, p=4):
    if v is None:
        return "—"
    if isinstance(v, float):
        if v != v:
            return "—"
        if v == 0:
            return "0"
        return f"{v:.{p}g}"
    return str(v)


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, name), dpi=150)
    plt.close(fig)
