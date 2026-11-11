# Yu et al. (2024) Fig 17a-b, temperatures at A and B: the MPM (solid red) and the experiment (Neaupane et al. 1999,
# dashed blue), each column's centre of its colour's pixels; page 23 at 300 dpi cropped (x 10-95%, y 39-62%), ticks
# read off the crop. Below the legends only (y under 130 displayed px).
import sys, os
from PIL import Image
im = Image.open(sys.argv[1]).convert("RGB")
s = 1.054
red  = lambda p: p[0] > 200 and p[1] < 80 and p[2] < 80
blue = lambda p: p[2] > 200 and p[0] < 120 and p[1] < 120
def trace(x0, x1, y0, y1, ok, cal):
    out = []
    for x in range(int(x0 * s), int(x1 * s)):
        ys = [y for y in range(int(y0 * s), int(y1 * s)) if ok(im.getpixel((x, y)))]
        if ys:
            out.append(cal(x / s, sum(ys) / len(ys) / s))
    return out
for panel, (xa, xb, ya, yb, Ta, Tb) in {"a": (188, 915, 24, 500, 20, -15), "b": (1087, 1813, 33, 500, 20, -10)}.items():
    cal = lambda x, y: ((x - xa) / (xb - xa) * 6e4, Ta + (y - ya) / (yb - ya) * (Tb - Ta))
    for name, ok in (("mpm", red), ("exp", blue)):
        pts = trace(xa + 2, xb - 2, 132, yb - 2, ok, cal)
        with open(f"nag_fig17{panel}_{name}_digitized.csv", "w") as f:
            f.write("t_s,T_C\n")
            for t, T in pts:
                f.write(f"{t:.1f},{T:.3f}\n")
        print(panel, name, len(pts), pts[0], pts[-1])
