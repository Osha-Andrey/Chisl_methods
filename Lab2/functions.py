"""Тестовые функции и эталонные значения f*, X* (найдены аналитически, см. отчёт)."""
import math

A, B = -2.0, 2.0
C = 0.37
R = 0.4


def f0(x): return 1.0
def f1(x): return x
def f2(x): return -x
def f3(x): return (x - C) ** 2
def f4(x): return abs(x - C)
def f5(x): return (x - C) ** 4
def f6(x): return max(abs(x - C) - R, 0.0) ** 2
def f_edge(x): return (x - 2) ** 2


def g(x): return min((x - 1.2) ** 2, (x + 0.8) ** 2 + 0.15)


# Эталон: f*, функция расстояния до X* (E_x = dist(x̂, X*))
REF = {
    "f0": (f0, 1.0, lambda x: 0.0, "постоянна, X* = [-2, 2]"),
    "f1": (f1, -2.0, lambda x: abs(x + 2), "возрастает, X* = {-2}"),
    "f2": (f2, -2.0, lambda x: abs(x - 2), "убывает, X* = {2}"),
    "f3": (f3, 0.0, lambda x: abs(x - C), "убывает на [-2, c], возрастает на [c, 2]"),
    "f4": (f4, 0.0, lambda x: abs(x - C), "убывает на [-2, c], возрастает на [c, 2]"),
    "f5": (f5, 0.0, lambda x: abs(x - C), "убывает на [-2, c], возрастает на [c, 2]"),
    "f6": (f6, 0.0, lambda x: max(abs(x - C) - R, 0.0), "убывает, константа 0 на [c-r, c+r], возрастает"),
    "edge": (f_edge, 0.0, lambda x: abs(x - 2), "(x-2)^2 убывает на [-2, 2], X* = {2}"),
}


def errors(name, x):
    f, fstar, dist, _ = REF[name]
    return dist(x), f(x) - fstar
