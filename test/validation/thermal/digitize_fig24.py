# Yu et al. (2024) Fig 24e-f, the h = 0.05 m curves: (e) the two red curves (A above, B below: per column, the centres of
# the runs of red pixels), (f) the magenta one; page 27 at 300 dpi cropped (x 8-95%, y 39-62%), ticks read off the crop.
import sys, os
from PIL import Image
im = Image.open(sys.argv[1]).convert("RGB")
s = 1.08
def runs(x, y0, y1, ok):
    ys = [y for y in range(int(y0), int(y1)) if ok(im.getpixel((x, y)))]
    out, cur = [], []
    for y in ys:
        if cur and y != cur[-1] + 1:
            out.append(sum(cur) / len(cur)); cur = []
        cur.append(y)
    if cur: out.append(sum(cur) / len(cur))
    return out
red = lambda p: p[0] > 200 and p[1] < 80 and p[2] < 80
mag = lambda p: p[0] > 200 and p[1] < 100 and p[2] > 120
with open(sys.argv[2], "w") as f:
    f.write("month,TA_C,TB_C\n")
    for x in range(int(756 * s), int(1224 * s)):
        r = runs(x, 108 * s, 422 * s, red)
        if len(r) == 2:
            T = [10 - (y / s - 107) / (423 - 107) * 15 for y in r]
            f.write(f"{(x / s - 753) / (1226 - 753) * 60:.3f},{T[0]:.3f},{T[1]:.3f}\n")
with open(sys.argv[3], "w") as f:
    f.write("month,depth_m\n")
    for x in range(int(1343 * s), int(1640 * s)):            # before the legend
        r = runs(x, 108 * s, 422 * s, mag)
        if r:
            f.write(f"{(x / s - 1341) / (1814 - 1341) * 60:.3f},{6 - (r[0] / s - 107) / (423 - 107) * 6:.3f}\n")
