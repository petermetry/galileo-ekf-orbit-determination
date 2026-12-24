"""Drawing tools for the animations: canvas, text, planets, spacecraft, charts and the GIF writer.

Frames are drawn with cairo and piped to ffmpeg. Everything that does not move is drawn once.
"""

import json
import math
import subprocess
from pathlib import Path

import cairocffi as cairo
import numpy as np

BACK, GRID, AXIS = "#0f1523", "#232d45", "#46536f"
INK, SOFT = "#eef2f8", "#a3aec4"
BLUE, ORANGE, AQUA, SUN = "#338ced", "#e76624", "#00a888", "#f6b73c"
FONT = "Inter"


def rgb(colour):
    return tuple(int(colour[i : i + 2], 16) / 255 for i in (1, 3, 5))


def mix(a, b, share):
    """Colour a with a share of colour b."""
    return "#" + "".join(f"{round(255 * ((1 - share) * p + share * q)):02x}" for p, q in zip(rgb(a), rgb(b)))


class Canvas:
    """A cairo surface with short names for the few shapes used here. Origin top left, pixels."""

    def __init__(self, width, height, base=None):
        self.w, self.h = width, height
        self.surface = cairo.ImageSurface(cairo.FORMAT_RGB24, width, height)
        self.c = cairo.Context(self.surface)
        self.c.set_line_cap(cairo.LINE_CAP_ROUND)
        self.c.set_line_join(cairo.LINE_JOIN_ROUND)
        if base is None:
            self.rect(0, 0, width, height, BACK)
        else:
            self.surface.get_data()[:] = base.surface.get_data()[:]
            self.surface.mark_dirty()

    def ink(self, colour, alpha=1.0):
        self.c.set_source_rgba(*rgb(colour), alpha)

    def rect(self, x, y, w, h, colour, alpha=1.0, radius=0):
        c = self.c
        if radius:
            c.new_sub_path()
            for cx, cy, a in ((x + w - radius, y + radius, -90), (x + w - radius, y + h - radius, 0),
                              (x + radius, y + h - radius, 90), (x + radius, y + radius, 180)):
                c.arc(cx, cy, radius, math.radians(a), math.radians(a + 90))
            c.close_path()
        else:
            c.rectangle(x, y, w, h)
        self.ink(colour, alpha)
        c.fill()

    def polygon(self, points, colour, alpha=1.0):
        self.path(points)
        self.c.close_path()
        self.ink(colour, alpha)
        self.c.fill()

    def path(self, points):
        self.c.new_path()
        for x, y in points:
            self.c.line_to(x, y)

    def line(self, points, colour, width=2.0, alpha=1.0, dash=None, offset=0):
        if len(points) < 2:
            return
        self.path(points)
        self.ink(colour, alpha)
        self.c.set_line_width(width)
        self.c.set_dash(dash or [], offset)
        self.c.stroke()
        self.c.set_dash([])

    def dot(self, x, y, r, colour, alpha=1.0, ring=None):
        self.c.new_path()
        if ring:
            self.c.arc(x, y, r + 2, 0, 2 * math.pi)
            self.ink(ring)
            self.c.fill()
        self.c.arc(x, y, r, 0, 2 * math.pi)
        self.ink(colour, alpha)
        self.c.fill()

    def circle(self, x, y, r, colour, width=1.5, alpha=1.0, dash=None):
        self.c.new_path()
        self.c.arc(x, y, r, 0, 2 * math.pi)
        self.ink(colour, alpha)
        self.c.set_line_width(width)
        self.c.set_dash(dash or [])
        self.c.stroke()
        self.c.set_dash([])

    def arrow(self, x0, y0, x1, y1, colour, width=2.0, head=8, alpha=1.0):
        a = math.atan2(y1 - y0, x1 - x0)
        back = head * 0.8
        self.line([(x0, y0), (x1 - back * math.cos(a), y1 - back * math.sin(a))], colour, width, alpha)
        self.polygon([(x1, y1)] + [(x1 - head * math.cos(a + s), y1 - head * math.sin(a + s)) for s in (0.45, -0.45)],
                     colour, alpha)

    def text(self, x, y, string, size=13, colour=INK, align=0.0, bold=False, angle=0.0, alpha=1.0):
        """Text with its baseline at y. align: 0 left, 0.5 centre, 1 right. angle in degrees."""
        c = self.c
        c.select_font_face(FONT, cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_BOLD if bold else cairo.FONT_WEIGHT_NORMAL)
        c.set_font_size(size)
        width = c.text_extents(string)[4]
        c.save()
        c.translate(x, y)
        c.rotate(-math.radians(angle))
        c.move_to(-align * width, 0)
        self.ink(colour, alpha)
        c.show_text(string)
        c.restore()
        return width

    def image(self, surface, x, y):
        self.c.set_source_surface(surface, x, y)
        self.c.paint()

    def clip(self, x, y, w, h):
        self.c.save()
        self.c.rectangle(x, y, w, h)
        self.c.clip()

    def unclip(self):
        self.c.restore()

    def frame(self):
        self.surface.flush()
        data = np.frombuffer(self.surface.get_data(), np.uint8).reshape(self.h, self.surface.get_stride(), order="C")
        return data[:, : self.w * 4].reshape(self.h, self.w, 4)[:, :, 2::-1]


class Chart:
    """Plot area with its own scale. x and y are functions from data to pixels."""

    def __init__(self, box, xlim, ylim, log=False):
        self.box, self.xlim, self.ylim, self.log = box, xlim, ylim, log

    def x(self, v):
        x0, _, w, _ = self.box
        return x0 + (np.asarray(v, float) - self.xlim[0]) / (self.xlim[1] - self.xlim[0]) * w

    def y(self, v):
        _, y0, _, h = self.box
        f = np.log10 if self.log else (lambda a: a)
        lo, hi = f(self.ylim[0]), f(self.ylim[1])
        v = np.asarray(v, float)
        return y0 + h - (f(np.maximum(v, 1e-300) if self.log else v) - lo) / (hi - lo) * h

    def points(self, x, y):
        return np.column_stack([self.x(x), self.y(y)])

    def axes(self, g, xticks=(), yticks=(), title="", xlabel="", size=12):
        """Grid and labels. Ticks are (value, label) pairs."""
        x0, y0, w, h = self.box
        for v, label in yticks:
            y = round(float(self.y(v))) + 0.5
            g.line([(x0, y), (x0 + w, y)], GRID, 1)
            g.text(x0 - 8, y + size * 0.35, label, size, SOFT, 1)
        g.line([(x0, y0 + h + 0.5), (x0 + w, y0 + h + 0.5)], AXIS, 1)
        for v, label in xticks:
            g.text(float(self.x(v)), y0 + h + size + 6, label, size, SOFT, 0.5)
        if title:
            g.text(x0, y0 - 10, title, size + 1, INK)
        if xlabel:
            g.text(x0 + w, y0 + h + 2 * size + 10, xlabel, size, SOFT, 1)


def earth(radius, lon=12, lat=28):
    """The Earth seen from above (lon, lat), as a surface of 2*radius + 2 pixels. Land: Natural Earth, public domain."""
    n = 2 * radius + 2
    g = Canvas(n, n)
    g.surface = cairo.ImageSurface(cairo.FORMAT_ARGB32, n, n)
    c = g.c = cairo.Context(g.surface)
    c.arc(n / 2, n / 2, radius, 0, 2 * math.pi)
    c.clip()
    g.rect(0, 0, n, n, "#1c4f8c")
    a0, b0 = math.radians(lon), math.radians(lat)
    for ring in json.loads((Path(__file__).parent / "land.json").read_text()):
        a, b = np.radians(np.array(ring)).T
        x = np.cos(b) * np.sin(a - a0)
        y = math.cos(b0) * np.sin(b) - math.sin(b0) * np.cos(b) * np.cos(a - a0)
        z = math.sin(b0) * np.sin(b) + math.cos(b0) * np.cos(b) * np.cos(a - a0)
        if (z > 0).sum() < 2:
            continue
        k = np.where(z < 0, 1.02 / np.maximum(np.hypot(x, y), 1e-9), 1)      # far side: move to the limb
        g.polygon(np.column_stack([n / 2 + radius * x * k, n / 2 - radius * y * k]), "#5f9a6b")
    shade = cairo.RadialGradient(n * 0.40, n * 0.36, radius * 0.2, n / 2, n / 2, radius)
    shade.add_color_stop_rgba(0, 1, 1, 1, 0.10)
    shade.add_color_stop_rgba(0.55, 0, 0, 0, 0.0)
    shade.add_color_stop_rgba(1, 0, 0.02, 0.08, 0.55)
    c.set_source(shade)
    c.paint()
    return g.surface


def station(g, x, y, angle):
    """Ground station with its dish pointing to angle (degrees, counterclockwise)."""
    c = g.c
    c.save()
    c.translate(x, y)
    c.rotate(-math.radians(angle))
    g.line([(0, 0), (7, 0)], INK, 2)
    c.arc(15, 0, 9, math.radians(125), math.radians(235))
    g.ink(INK)
    c.set_line_width(2.5)
    c.stroke()
    c.restore()


def spacecraft(g, x, y, body, wing, size=1.0, wings=1, colour="#dfe5ee"):
    """Small spacecraft: a box with a dish and one or two solar wings. Angles in degrees, counterclockwise."""
    c = g.c
    c.save()
    c.translate(x, y)
    c.scale(size, size)
    c.save()
    c.rotate(-math.radians(wing))
    for side in (1, -1)[:wings]:
        g.line([(side * 6, 0), (side * 13, 0)], "#8d99b0", 2)
        g.rect(min(side * 13, side * 40), -6.5, 27, 13, "#24509c")
        for k in range(1, 4):
            g.line([(side * (13 + 6.75 * k), -6.5), (side * (13 + 6.75 * k), 6.5)], "#6f9be0", 0.8)
        g.line([(side * 13, 0), (side * 40, 0)], "#6f9be0", 0.8)
    c.restore()
    c.rotate(-math.radians(body))
    g.rect(-7.5, -7.5, 15, 15, "#0a0f1a", radius=2.5)
    g.rect(-6.5, -6.5, 13, 13, colour, radius=2)
    g.rect(-6.5, -6.5, 13, 4, "#b98a3c", radius=1.5)
    c.restore()


def write_gif(path, frames, size, fps=20, hold=2.0, colours=200):
    """Encode an iterable of RGB frames. The last frame stays for `hold` seconds."""
    w, h = size
    graph = (f"tpad=stop_mode=clone:stop_duration={hold},split[a][b];"
             f"[a]palettegen=max_colors={colours}:stats_mode=full[p];[b][p]paletteuse=dither=none:diff_mode=rectangle")
    cmd = ["ffmpeg", "-v", "error", "-y", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{w}x{h}", "-r", str(fps),
           "-i", "-", "-filter_complex", graph, "-loop", "0", str(path)]
    p = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    count = 0
    for f in frames:
        p.stdin.write(np.ascontiguousarray(f).tobytes())
        count += 1
    p.stdin.close()
    if p.wait():
        raise RuntimeError("ffmpeg failed")
    print(f"{path}: {count} frames")
