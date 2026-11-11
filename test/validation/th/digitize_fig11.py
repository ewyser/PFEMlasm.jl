# Yu et al. (2024) Fig 11, their MPM curves (solid bright blue) for 3 % and 9 %, from page 19 rendered at 300 dpi and
# cropped (x 5-95 %, y 55-90 %): in each column the runs of bright blue pixels, the top run the 9 % curve and the bottom
# run the 3 % one where there are two; axes calibrated on the tick labels read off the crop (displayed at 2000 px wide).
# python3 digitize_fig11.py nag_fig11.png
import sys, os
from PIL import Image
im = Image.open(sys.argv[1]).convert("RGB")
s = im.size[0] / 2000
blue = lambda p: p[0] < 70 and p[1] < 70 and p[2] > 200
def runs(x, y0, y1):
    ys = [y for y in range(int(y0 * s), int(y1 * s)) if blue(im.getpixel((x, y)))]
    out = []
    for y in ys:
        if out and y - out[-1][-1] <= 2: out[-1].append(y)
        else: out.append([y])
    return [sum(r) / len(r) / s for r in out]
def panel(x0, x1, tx, y0, y1, vy, fname, head):
    top, bot = [], []
    for X in range(int((x0 + 2) * s), int((x1 - 2) * s)):
        r = runs(X, y0 + 2, y1 - 2)
        if len(r) < 2: continue
        t = (X / s - x0) / (x1 - x0) * tx
        top.append((t, vy(r[0]))); bot.append((t, vy(r[-1])))
    with open(fname, "w") as f:
        f.write(head + "\n")
        for (t, a), (_, b) in zip(top, bot): f.write(f"{t:.1f},{a:.6g},{b:.6g}\n")
    return len(top)
# (a): t 0 → 30e4 s at x 262 → 948; T 5 → −1 °C at y 155 → 670
na = panel(262, 948, 3e5, 155, 670, lambda y: 5 - (y - 155) / (670 - 155) * 6, os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "nag_fig11a_digitized.csv"), "t_s,TA_9pct_C,TA_3pct_C")
# (b): t 0 → 30e4 s at x 1119 → 1806; k 5e-4 → 0 at y 155 → 623
nb = panel(1119, 1806, 3e5, 155, 623, lambda y: 5e-4 * (623 - y) / (623 - 155), os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "nag_fig11b_digitized.csv"), "t_s,keq_9pct_ms,keq_3pct_ms")
print(na, nb)
