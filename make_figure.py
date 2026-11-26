"""Draw the two-panel vector figure. Optional dependency: reportlab."""

import math
from pathlib import Path

from reportlab.lib.colors import HexColor, white
from reportlab.pdfgen import canvas

from verify import mean_ratio


INK = HexColor("#182E39")
TEAL = HexColor("#12786C")
SEA = HexColor("#D9F0E9")
GREY = HexColor("#EDF1F3")
GRID = HexColor("#C5CFD1")
BLUE = HexColor("#28588D")
SAND = HexColor("#F2CC83")


def label(c, x, y, value, size=10, align="left", bold=False, color=INK):
    c.setFillColor(color)
    c.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    printer = {"left": c.drawString, "center": c.drawCentredString,
               "right": c.drawRightString}[align]
    printer(x, y, value)


def line(c, points, color=INK, width=1, closed=False, fill=None):
    path = c.beginPath()
    path.moveTo(*points[0])
    for point in points[1:]:
        path.lineTo(*point)
    if closed:
        path.close()
    c.setStrokeColor(color)
    c.setLineWidth(width)
    if fill is not None:
        c.setFillColor(fill)
    c.drawPath(path, stroke=width > 0, fill=fill is not None)


def frames(c, x, y, w, h, x_ticks, y_ticks, xlabel, ylabel, xmap, ymap):
    for value, text in x_ticks:
        px = xmap(value)
        line(c, [(px, y), (px, y + h)], GRID, 0.4)
        label(c, px, y - 15, text, 9, "center")
    for value, text in y_ticks:
        py = ymap(value)
        line(c, [(x, py), (x + w, py)], GRID, 0.4)
        label(c, x - 8, py - 3, text, 9, "right")
    line(c, [(x, y + h), (x, y), (x + w, y)], INK, 0.9)
    label(c, x + w / 2, y - 33, xlabel, 10, "center")
    c.saveState()
    c.translate(x - 41, y + h / 2)
    c.rotate(90)
    label(c, 0, 0, ylabel, 10, "center")
    c.restoreState()


def critical_wait(b):
    """Trace the positive-rate envelope for illustration, from the proved supremum."""
    q = b * b
    local = (q - 1 / 6) / 2
    if b == 1:
        return 0.5
    if q <= (1 + math.sqrt(3 / 5)) / 2:
        return local

    def envelope(z):
        if z < 0.05:
            return (local + (10 * q * q - 10 * q + 1) / 240 * z ** 2
                    + (q ** 3 / 720 - q * q / 288 + q / 480 - 1 / 6048) * z ** 4)
        return (math.exp(-(1 - b) * z) * (1 + math.exp(-2 * b * z))
                / (2 * math.expm1(-z) ** 2) - 1 / z ** 2)

    grid = [10 ** (-2 + i / 60) for i in range(301)]
    values = [envelope(z) for z in grid]
    best = max(local, *values)
    for i in range(1, len(grid) - 1):
        if values[i - 1] <= values[i] >= values[i + 1]:
            lo, hi = grid[i - 1], grid[i + 1]
            for _ in range(36):
                a = (2 * lo + hi) / 3
                c = (lo + 2 * hi) / 3
                if envelope(a) < envelope(c):
                    lo = a
                else:
                    hi = c
            best = max(best, envelope((lo + hi) / 2))
    return best


def draw():
    target = Path(__file__).with_name("phase-diagram.pdf")
    c = canvas.Canvas(str(target), pagesize=(858, 323), invariant=1)
    c.setTitle("Brownian escape under Poisson resetting")
    c.setAuthor("Research project on Brownian escape")
    c.setFillColor(white)
    c.rect(0, 0, 858, 323, stroke=0, fill=1)
    y, w, h = 54, 335, 195
    x1, x2 = 67, 490
    label(c, x1, 293, "A   When the optimal reset rate jumps", 15, bold=True)
    label(c, x1, 273, "Midpoint start, one reset site and two absorbing ends.", 10)
    label(c, x2, 293, "B   The cost of waiting after a reset", 15, bold=True)
    label(c, x2, 273, "Midpoint start, reset 0.5% of the length from the wall, a = 5/12.", 10)

    px = lambda u: x1 + w * u / 0.075
    py = lambda v: y + h * (v - 0.26) / 0.255
    boundary, rare = [], []
    for i in range(301):
        u = 0.075 * i / 300
        b = 1 - 2 * u
        boundary.append((px(u), py(critical_wait(b))))
        rare.append((px(u), py((b * b - 1 / 6) / 2)))
    c.setFillColor(GREY)
    c.rect(x1, y, w, h, fill=1, stroke=0)
    line(c, [(x1, y)] + rare + [(x1 + w, y)], width=0, closed=True, fill=SEA)
    line(c, boundary + list(reversed(rare)), width=0, closed=True, fill=SAND)
    frames(c, x1, y, w, h, [(i / 100, str(i)) for i in range(8)],
           [(v, f"{v:.2f}") for v in (0.28, 0.32, 0.36, 0.40, 0.44, 0.48)],
           "Reset distance to the nearer end (% of interval length)", "Dimensionless mean wait a",
           px, py)
    line(c, boundary, TEAL, 2.1)
    c.setDash(3, 3)
    line(c, rare[:117], INK, 1)
    c.setDash()
    label(c, px(0.055), py(0.435), "No reset is optimal", 11, "center", bold=True)
    label(c, px(0.019), py(0.29), "Rare resets help", 11, "center", bold=True, color=TEAL)
    line(c, [(px(0.003), py(0.433)), (px(0.009), py(0.472)), (px(0.012), py(0.472))],
         INK, 0.8)
    label(c, px(0.013), py(0.472) - 3, "A finite rate can beat no reset", 9, bold=True)
    qt = (1 + math.sqrt(3 / 5)) / 2
    bx, by = px((1 - math.sqrt(qt)) / 2), py((qt - 1 / 6) / 2)
    c.setFillColor(TEAL)
    c.circle(bx, by, 2.8, stroke=0, fill=1)
    line(c, [(bx, by), (bx + 14, by + 14), (bx + 23, by + 14)], TEAL, 0.9)
    label(c, bx + 27, by + 11, "Tricritical point (2.902%)", 9, bold=True, color=TEAL)

    px = lambda s: x2 + w * (math.log10(s) + 1) / 4
    py = lambda v: y + h * (v - 0.91) / 0.25
    frames(c, x2, y, w, h, [(s, str(s)) for s in (0.1, 1, 10, 100, 1000)],
           [(v, f"{v:.2f}") for v in (0.92, 0.96, 1, 1.04, 1.08, 1.12, 1.16)],
           "Dimensionless reset rate s (log scale)", "Mean exit time / no-reset mean",
           px, py)
    c.setDash(4, 3)
    line(c, [(px(0.1), py(1)), (px(1000), py(1))], INK, 0.9)
    c.setDash()
    curve = []
    for i in range(401):
        s = 10 ** (-1 + i / 100)
        curve.append((px(s), py(mean_ratio(0, 0.99, s, 5 / 12))))
    line(c, curve, BLUE, 2.2)
    for s, offset_x, offset_y, text in [(1, -25, 32, "+0.48%"), (64, -22, 25, "-6.40%")]:
        x_m, y_m = px(s), py(mean_ratio(0, 0.99, s, 5 / 12))
        c.setFillColor(BLUE)
        c.circle(x_m, y_m, 3.1, stroke=0, fill=1)
        line(c, [(x_m, y_m), (x_m + offset_x, y_m + offset_y - 3)], BLUE, 0.8)
        label(c, x_m + offset_x, y_m + offset_y, text, 10, "center", True, BLUE)
    label(c, px(2.7), py(1) + 5, "No-reset mean", 9)
    c.showPage()
    c.save()
    return target


if __name__ == "__main__":
    print(draw())
