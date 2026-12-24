"""Draw figures/mission.gif and figures/epoch.gif from results/. Run main.m first. Needs ffmpeg."""

import math
import sys
from pathlib import Path

import numpy as np
from stage import *

ROOT = Path(__file__).resolve().parent.parent
FIGURES = ROOT / "figures"
R, GM, A = 6378.0, 3.986004418e5, 29599.8        # Earth and Galileo E11, km and s
STATION = 225.0


def table(name):
    return np.genfromtxt(ROOT / "results" / name, delimiter=",", names=True)


def unit(deg):
    return np.array([math.cos(math.radians(deg)), math.sin(math.radians(deg))])


def galileo(t, epoch=0.0):
    """Angle of E11 in degrees, with its elements referred to `epoch`."""
    return 77.632 + 15.153 + math.degrees(math.sqrt(GM / A**3)) * (t - epoch)


def mission(stills=None):
    """The orbit from the first ground pass to the last Galileo fix, and how well the position is known."""
    W, H = 880, 500
    o, f = table("orbit.csv"), table("filter.csv")
    ground = np.loadtxt(ROOT / "data" / "ground.txt", encoding="utf-8-sig")[:, 0]
    t, path = o["t_s"], np.column_stack([o["x_km"], o["y_km"]])
    altitude = np.hypot(*path.T) - R
    free = o["sigma_position_km"] * 1e3
    fix = np.hypot(f["s_x"], f["s_y"]) * 1e3
    sigma = np.where(t < f["t_s"][0], free, np.interp(t, f["t_s"], fix))

    centre, scale = np.array([270.0, 212.0]), 0.0187
    px = lambda p: centre + scale * np.asarray(p) * [1, -1]
    ch = Chart((588, 118, 268, 272), (0, 7.6), (0.02, 2e4), log=True)

    g = Canvas(W, H)
    turn = int(9280 // 30)
    for i in range(turn):                                      # the orbit, coloured where the air is felt
        g.line([px(path[i]), px(path[i + 1])], ORANGE if altitude[i] < 420 else AXIS, 3 if altitude[i] < 420 else 1.2)
    g.image(earth(round(R * scale)), *(centre - round(R * scale) - 1))
    station(g, *px(R * unit(STATION)), STATION)
    g.text(*(px(6900 * unit(45)) + [16, -8]), "drag at 300 km", 13, SOFT)
    g.text(22, 34, "From ground tracking to navigation with Galileo", 17, INK, bold=True)
    for a, b, name in ((ground[0], 6800, "ground"), (11740, ground[-1], "ground"), (f["t_s"][0], f["t_s"][-1], "Galileo")):
        x0, x1 = ch.x(a / 3600), ch.x(b / 3600)
        col = AQUA if name == "Galileo" else BLUE
        g.rect(x0, ch.box[1], x1 - x0, ch.box[3], col, 0.15)
        g.text((x0 + x1) / 2, ch.box[1] - 7, name, 12, SOFT, 0.5)
    ch.axes(g, [(h, str(h)) for h in range(0, 8, 1)],
            [(0.1, "10 cm"), (1, "1 m"), (10, "10 m"), (100, "100 m"), (1000, "1 km"), (1e4, "10 km")], "", "time [h]")
    g.text(ch.box[0], ch.box[1] - 34, "Position uncertainty, 1 sigma", 13, INK)
    base = g

    chosen = np.arange(0, len(t), 3) if stills is None else np.asarray(stills)
    for i in chosen:
        g = Canvas(W, H, base)
        s, now = px(path[i]), t[i]
        for k in range(30):
            j = i - 2 * k
            if j < 2:
                break
            g.line([px(path[j]), px(path[j - 2])], mix(INK, BACK, k / 30), 3)
        on_ground = np.any(np.abs(ground - now) <= 30)
        on_galileo = now >= f["t_s"][0]
        if on_ground:
            q = px((R + 480) * unit(STATION))
            g.line([q, s], BLUE, 1.8, 0.95, dash=[9, 7], offset=(i * 2) % 16)
            note = "tracked by the ground station"
        elif on_galileo:
            d = A * unit(galileo(now)) - path[i]
            d = d / np.hypot(*d) * [1, -1]
            end = s + (H - 22 - s[1]) / d[1] * d
            g.line([end - 6 * d, s], AQUA, 1.8, 0.95, dash=[9, 7], offset=(i * 2) % 16)
            g.arrow(*(end - 9 * d), *end, AQUA, 1.8, 9)
            g.text(end[0] + 14, end[1] - 2, "to Galileo E11", 13, SOFT)
            note = "ranging to Galileo E11"
        else:
            note = "no measurements"
        v = path[min(i + 1, len(path) - 1)] - path[max(i - 1, 0)]
        spacecraft(g, *s, math.degrees(math.atan2(v[1], v[0])), 45, 0.8, wings=2)
        g.text(22, 56, f"t = {int(now // 3600)} h {int(now % 3600 // 60):02d} min, {note}", 13, SOFT)
        g.clip(ch.box[0], ch.box[1], ch.box[2] + 6, ch.box[3])
        q = ch.points(t[: i + 1] / 3600, sigma[: i + 1])
        g.line(q, INK, 2)
        g.dot(*q[-1], 4, INK, ring=BACK)
        g.unclip()
        v = sigma[i]
        g.text(ch.box[0] + ch.box[2], ch.box[1] - 34, f"{v / 1000:.1f} km" if v >= 1000 else f"{v:.0f} m" if v >= 10 else
               f"{v:.1f} m" if v >= 1 else f"{v * 100:.0f} cm", 13, INK, 1, bold=True)
        yield g.frame()


def epoch(stills=None):
    """The same filter and the same data, with the angle of E11 referred to the right and to the wrong epoch."""
    W, H = 880, 600
    runs = [table("filter.csv"), table("filter_wrong_epoch.csv")]
    title = ["E11 angle referred to t = 0", "E11 angle referred to t = 16100 s"]
    start = [0.0, 16100.0]
    col = [BLUE, ORANGE]
    t = runs[0]["t_s"]
    minutes = (t - t[0]) / 60
    true = np.column_stack([runs[0]["ref_x_km"], runs[0]["ref_y_km"]])
    est = [np.column_stack([r["x_km"], r["y_km"]]) for r in runs]
    off = [np.hypot(*(e - true).T) for e in est]
    innov = [np.abs(r["innov_range_km"]) * 1e3 for r in runs]
    bound = 3e3 * runs[0]["expected_range_km"]
    scale, box = 0.0046, [(12, 76, 422, 298), (446, 76, 422, 298)]
    centre = [np.array([b[0] + 226.0, b[1] + 150.0]) for b in box]
    px = lambda k, p: centre[k] + scale * np.asarray(p) * [1, -1]
    ch = Chart((92, 428, 764, 126), (0, minutes[-1]), (2e-3, 5e7), log=True)

    g = Canvas(W, H)
    g.text(22, 34, "One wrong epoch in a Kalman filter", 17, INK, bold=True)
    small = earth(round(R * scale))
    a = np.linspace(0, 360, 181)
    for k, b in enumerate(box):
        g.rect(*b, "#141c2d", radius=6)
        g.clip(*b)
        g.line([px(k, A * unit(q)) for q in a], "#2b3753", 1.2)
        g.line([px(k, p) for p in true], AXIS, 1.5)
        g.image(small, *(centre[k] - round(R * scale) - 1))
        g.unclip()
        g.rect(b[0] + 14, b[1] + 13, 10, 10, col[k], radius=2)
        g.text(b[0] + 31, b[1] + 23, title[k], 13, INK)
    ch.axes(g, [(m, str(m)) for m in range(0, 101, 20)], [(1e-2, "1 cm"), (10, "10 m"), (1e4, "10 km"), (1e7, "10 000 km")],
            "Pseudo-range innovation: how far each measurement is from the prediction")
    g.text(ch.box[0] + ch.box[2], H - 8, "time since the first Galileo measurement [min]", 12, SOFT, 1)
    g.line(ch.points(minutes[1:], bound[1:]), SOFT, 1.5, dash=[6, 4])
    g.text(ch.box[0] + ch.box[2], float(ch.y(bound[-1])) - 6, "3 sigma", 11, SOFT, 1)
    base = g

    def size(km):
        m = km * 1000
        return f"{m * 100:.0f} cm" if m < 1 else f"{m:.1f} m" if m < 10 else f"{m:.0f} m" if m < 1000 else f"{km:,.0f} km".replace(",", " ")

    chosen = np.arange(1, len(t), 2) if stills is None else np.asarray(stills)
    for i in chosen:
        g = Canvas(W, H, base)
        g.text(22, 56, f"{minutes[i]:.0f} min", 13, SOFT)
        for k, b in enumerate(box):
            g.clip(*b)
            sat, s, e = px(k, A * unit(galileo(t[i]))), px(k, true[i]), px(k, est[k][i])
            if k == 1:
                ghost = px(k, A * unit(galileo(t[i], start[1])))
                g.line([ghost, e], ORANGE, 1.4, 0.9, dash=[4, 5])
                g.circle(*ghost, 6, ORANGE, 2)
                g.text(ghost[0] - 12, ghost[1] + 4, "assumed E11", 12, SOFT, 1)
            g.line([sat, s], AQUA, 1.6, 0.9, dash=[9, 7], offset=(i * 1.5) % 16)
            g.dot(*sat, 6, AQUA)
            g.text(sat[0] - 12, sat[1] + 4, "E11", 12, SOFT, 1)
            g.line([px(k, p) for p in est[k][: i + 1]], col[k], 2.5)
            g.dot(*s, 4, INK, ring="#141c2d")
            if k == 0:
                left, low = s[0] < centre[k][0] - 30, s[1] > centre[k][1] + 35
                g.text(s[0] + (-10 if left else 10), s[1] + (18 if low and not left else 4), "spacecraft", 12, SOFT, 1 if left else 0)
            if k == 1 and off[k][i] > 400:
                g.circle(*e, 5.5, ORANGE, 2.2)
            g.unclip()
            g.text(b[0] + b[2] - 14, b[1] + b[3] - 50, "offset from the", 12, SOFT, 1)
            g.text(b[0] + b[2] - 14, b[1] + b[3] - 35, "ground-tracked orbit", 12, SOFT, 1)
            g.text(b[0] + b[2] - 14, b[1] + b[3] - 13, size(max(off[k][i], 1e-5)), 17, INK, 1, bold=True)
        for k in (1, 0):
            for x, y in ch.points(minutes[1 : i + 1], innov[k][1 : i + 1]):
                if y < ch.box[1] + ch.box[3]:
                    g.dot(x, y, 1.6, col[k])
        yield g.frame()


if __name__ == "__main__":
    FIGURES.mkdir(exist_ok=True)
    chosen = sys.argv[1:] or ["mission", "epoch"]
    if "mission" in chosen:
        write_gif(FIGURES / "mission.gif", mission(), (880, 500), hold=2.5)
    if "epoch" in chosen:
        write_gif(FIGURES / "epoch.gif", epoch(), (880, 600), hold=2.5)
