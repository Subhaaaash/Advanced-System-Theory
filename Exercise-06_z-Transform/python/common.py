"""Shared helpers for the Exercise 6 scripts."""
import os
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
os.makedirs(FIG, exist_ok=True)


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, name), dpi=140)
    plt.close(fig)
    print("  wrote figures/" + name)


def check(label, ok):
    print(f"  [{'OK' if ok else 'FAIL'}] {label}")
    assert ok, label


def series_coeffs(expr, w, n):
    """First n power-series coefficients of expr in w = z^{-1}, i.e. the samples x[0..n-1]."""
    import sympy as sp
    ser = sp.series(expr, w, 0, n).removeO()
    ser = sp.expand(ser)
    return [ser.coeff(w, k) for k in range(n)]


def close(a, b, tol=1e-9):
    return all(abs(complex(x) - complex(y)) < tol for x, y in zip(a, b))
