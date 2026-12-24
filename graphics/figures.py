"""Draw figures/filter.png from results/. Run main.m first."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
BLUE, ORANGE, GREEN, GREY = "#0B5FA5", "#C4520A", "#1B7F5C", "#6B6B6B"
T0 = 16100.0                    # epoch of the clock bias, s
plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8,
    "legend.frameon": False, "savefig.dpi": 220,
})


def filter_results():
    f = np.genfromtxt(ROOT / "results" / "filter.csv", delimiter=",", names=True)
    o = np.genfromtxt(ROOT / "results" / "orbit.csv", delimiter=",", names=True)
    h = f["t_s"] / 3600
    fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.2), layout="constrained")

    for a, name, factor, unit in ((ax[0, 0], "range_km", 1e5, "cm"), (ax[0, 1], "rate_kms", 1e6, "mm/s")):
        a.plot(h[1:], factor * f["innov_" + name][1:], ".", color=BLUE, ms=2.5)
        for s in (3, -3):
            a.plot(h[1:], s * factor * f["expected_" + name][1:], "--", color=GREY, lw=1.1)
        a.set(ylabel=f"measured minus predicted [{unit}]", ylim=(-55, 55), xlabel="time [h]")
        a.text(h[-1], 3 * factor * f["expected_" + name][-1] + 3, "3 sigma", ha="right", color=GREY, fontsize=8)
    ax[0, 0].set_title("Pseudo-range innovations")
    ax[0, 1].set_title("Pseudo-range-rate innovations")

    a = ax[1, 0]
    drift, bias = np.polyfit(f["t_s"] - T0, 1e6 * f["bias_s"], 1)
    t = np.array([T0, f["t_s"][-1]])
    a.plot(t / 3600, bias + drift * (t - T0), "--", color=GREY, lw=1.1)
    a.plot(h, 1e6 * f["bias_s"], color=BLUE, lw=2)
    a.plot(T0 / 3600, bias, "o", color=ORANGE, ms=6)
    a.annotate(f"{bias:.4f} microseconds at t = 16100 s", (T0 / 3600, bias), (14, -8), textcoords="offset points", fontsize=8)
    a.set(title="Clock bias and its straight-line fit", ylabel="clock bias [microseconds]", xlabel="time [h]", ylim=(-10, 125))

    a = ax[1, 1]
    k = o["t_s"] >= 16080
    a.plot(o["t_s"][k] / 3600, 1e5 * o["sigma_position_km"][k], color=ORANGE, lw=1.8)
    a.plot(h, 1e5 * np.hypot(f["s_x"], f["s_y"]), color=BLUE, lw=1.8)
    a.text(6.75, 17.5, "ground tracking only", color=ORANGE, ha="right", fontsize=8)
    a.text(7.55, 2.2, "with Galileo", color=BLUE, ha="right", fontsize=8)
    a.set(title="Position uncertainty after the last ground pass", ylabel="1 sigma [cm]", xlabel="time [h]", ylim=(0, 26))
    for a in ax.flat:
        a.grid(axis="y", color="#E4E4E4", lw=0.7)
        a.set_axisbelow(True)
    return fig


if __name__ == "__main__":
    (ROOT / "figures").mkdir(exist_ok=True)
    filter_results().savefig(ROOT / "figures" / "filter.png")
