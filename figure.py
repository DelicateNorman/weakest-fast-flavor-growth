"""Illustrative four positive beams and their reflected partners."""

from independent import beams, rate
import numpy as np
import matplotlib.pyplot as plt


def draw():
    m, v, h = beams()
    p = h * v / m
    r = np.geomspace(0.025, 3000, 2000)
    Y = rate(r, v, p)
    fig, (a, b) = plt.subplots(
        1,
        2,
        figsize=(10, 3.6),
        gridspec_kw={"width_ratios": [0.88, 1.5]},
        layout="constrained",
    )
    green = "#00685E"
    navy = "#345F91"
    a.set_xscale("log")
    a.vlines(v, 0, h, lw=2, color=green)
    a.scatter(v, h, color=green)
    a.set_ylim(0, 0.35)
    a.set_xlim(0.001, 1)
    a.set_xlabel("Direction cosine v")
    a.set_ylabel("Mass per beam")
    a.set_title("Positive hemisphere", color=green, fontweight="bold", loc="left")
    b.semilogx(r, Y, color=navy, lw=2)
    b.axhspan(
        2.459, 2.465, color="#D78522", alpha=0.8, label="Relaxed minimum interval"
    )
    b.axhline(2, color="gray", lw=0.7, ls="--")
    b.set_xlim(r[0], r[-1])
    b.set_ylim(1.75, 2.56)
    b.set_xlabel(r"Wave number / growth rate  $k/\gamma$")
    b.set_ylabel(r"Scaled rate  $\gamma/m$")
    b.set_title("Four competing peaks", color=navy, fontweight="bold", loc="left")
    b.legend(loc="lower left", frameon=False, fontsize=9)
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.2)
    fig.savefig("peaks.png", dpi=220)


if __name__ == "__main__":
    draw()
