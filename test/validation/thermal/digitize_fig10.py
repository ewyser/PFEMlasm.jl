# Yu et al. (2024) Fig 10, the MPM curves' 0% branch (solid bright blue: in each column, the centre of the lowest run of
# blue pixels, the line's middle), from
# page 19 rendered at 300 dpi and cropped (x 5-95%, y 6-33%); axes calibrated on the tick labels read off the crop.
import sys, os
from PIL import Image
im = Image.open(sys.argv[1]).convert("RGB")
W, H = im.size
s = 1.116                                     # crop pixels per displayed pixel, where the ticks were read
def column_lowest(x0, x1, y0, y1):
    out = []
    for x in range(int(x0), int(x1)):
        ys = [y for y in range(int(y0), int(y1)) if (lambda p: p[0] < 70 and p[1] < 70 and p[2] > 200)(im.getpixel((x, y)))]
        if not ys: continue
        lo = max(ys); hi = lo
        while hi - 1 in ys: hi -= 1
        out.append((x, (lo + hi) / 2))
    return out
# (a): t 0 → 20e4 s at x 273 → 959; T 6 → -4 °C at y 120 → 588 (displayed)
a = column_lowest(275 * s, 958 * s, 118 * s, 640 * s)
with open(sys.argv[2], "w") as f:
    f.write("t_s,Tmin_C\n")
    for x, y in a:
        f.write(f"{(x / s - 273) / (959 - 273) * 2e5:.1f},{6 - (y / s - 120) / (588 - 120) * 10:.4f}\n")
# (b): t 0 → 20e4 s at x 1111 → 1797; V 1.11 → 1.07 m³ at y 177 → 635
b = column_lowest(1113 * s, 1796 * s, 170 * s, 640 * s)
with open(sys.argv[3], "w") as f:
    f.write("t_s,water_m3\n")
    for x, y in b:
        f.write(f"{(x / s - 1111) / (1797 - 1111) * 2e5:.1f},{1.11 - (y / s - 177) / (635 - 177) * 0.04:.5f}\n")
print(len(a), len(b))
