"""Shared helpers for the Exercise 7 scripts."""
import os
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
os.makedirs(FIG, exist_ok=True)

# frequency grid used for every Bode plot: 10^-2 ... 10^2 rad/s, as on the exercise sheet
W = np.logspace(-2, 2, 801)


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, name), dpi=140)
    plt.close(fig)
    print("  wrote figures/" + name)


def check(label, ok):
    print(f"  [{'OK' if ok else 'FAIL'}] {label}")
    assert ok, label


def db(x):
    """Amplitude in decibels, A_dB = 20 log10 |x|."""
    return 20 * np.log10(np.abs(x))


def phase_deg(x):
    """Phase in degrees, unwrapped along the frequency axis (so it can go below -180 deg)."""
    return np.degrees(np.unwrap(np.angle(x)))


def pt1_amp_asym(w, K, T):
    """Straight-line amplitude of K/(Ts+1): flat 20log10 K, then -20 dB/decade after 1/T."""
    return 20 * np.log10(K) - np.where(w * T > 1, 20 * np.log10(w * T), 0.0)


def pt1_phase_asym(w, T):
    """Straight-line phase of 1/(Ts+1) in degrees (slide 26): 0, then -45(log10(wT)+1), then -90."""
    x = np.log10(w * T)
    return np.clip(-45.0 * (x + 1.0), -90.0, 0.0)


def bode_axes(title):
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.5, 6.2), sharex=True)
    ax1.set_title(title)
    ax1.set_ylabel(r"$A_\mathrm{dB}(\omega)$ in dB")
    ax2.set_ylabel(r"$\varphi(\omega)$ in deg")
    ax2.set_xlabel(r"$\omega$ in rad/s")
    for ax in (ax1, ax2):
        ax.set_xscale("log")
        ax.grid(True, which="both", alpha=0.3)
    ax2.set_yticks(np.arange(-180, 181, 45))
    return fig, ax1, ax2
