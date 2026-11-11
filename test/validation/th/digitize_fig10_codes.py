# Yu et al. (2024) Fig 10, the other codes' curves (dashed, Cast3M … Ginette): where they cross given levels, T_min = 1,
# 2 °C (a) and the liquid volume 1.100, 1.105, 1.109 m³ (b), from page 19 at 300 dpi cropped as digitize_fig10.py (axes
# calibrated alike). On each level's row (±2 px), every coloured pixel that is not the MPM's bright blue, not grey, not
# near-white; runs merged, each run a crossing; each crossing assigned to the gradient whose MPM crossing (their solid
# curve, nag_fig10_readings.csv) is nearest in log time (the gaps between gradients are no wider than the codes' spread
# on the volume's rows). The codes are not named: several shades are too close, and the
# palest (ATS, SUTRA, SMOKER) barely differ from white, so some crossings are missed or merged where lines overlap.
# python3 digitize_fig10_codes.py nag_fig10.png  -> nag_fig10_codes.csv (level, gradient, t_s, colour)
import sys, os
from PIL import Image
im = Image.open(sys.argv[1]).convert("RGB")
s = 1.116
mpm = lambda p: p[0] < 90 and p[1] < 90 and p[2] > 180
def coloured(p): return max(p) - min(p) > 15 and sum(p) < 720 and not mpm(p)
def crossings(yd, x0, x1):
    xs = {}
    for dy in range(-2, 3):
        y = int(yd * s) + dy
        for x in range(int(x0 * s), int(x1 * s)):
            p = im.getpixel((x, y))
            if coloured(p): xs.setdefault(x, p)
    runs = []
    for x in sorted(xs):
        if runs and x - runs[-1][-1] <= 3: runs[-1].append(x)
        else: runs.append([x])
    return [((r[0] + r[-1]) / 2 / s, xs[r[len(r) // 2]]) for r in runs]
import math
ref = {}
for line in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "nag_fig10_readings.csv")):
    if line[0] in "#g": continue
    g, *v = line.strip().split(",")
    ref[{"0.09": "9%", "0.03": "3%", "0.00": "0%"}[g]] = list(map(float, v))
col = {1.0: 0, 2.0: 1, 1.100: 2, 1.105: 3, 1.109: 4}
def groups(cr, level):                    # each crossing to the gradient of the nearest MPM crossing, in log time
    gs = {g: [] for g in ("9%", "3%", "0%")}
    for t, p in cr:
        if t <= 0: continue
        g = min(gs, key=lambda g: abs(math.log(t / ref[g][col[level]])))
        gs[g].append((t, p))
    return [gs[g] for g in ("9%", "3%", "0%")]
out = ["level,gradient,t_s,colour"]
# (a): t 0 → 20e4 s at x 273 → 959; T 6 → −4 °C at y 120 → 588
for T in (1.0, 2.0):
    yd = 120 + (6 - T) / 10 * (588 - 120)
    cr = [((x - 273) / (959 - 273) * 2e5, p) for x, p in crossings(yd, 276, 957)]
    gs = groups(cr, T)
    for g, grad in zip(gs, ("9%", "3%", "0%")):
        for t, p in g: out.append(f"Tmin_{T},{grad},{t:.0f},#{p[0]:02x}{p[1]:02x}{p[2]:02x}")
    print("T", T, [(len(g), round(min(t for t, _ in g)), round(max(t for t, _ in g))) for g in gs if g])
# (b): t 0 → 20e4 s at x 1111 → 1797; V 1.11 → 1.07 m³ at y 177 → 635
for V in (1.100, 1.105, 1.109):
    yd = 177 + (1.11 - V) / 0.04 * (635 - 177)
    cr = [((x - 1111) / (1797 - 1111) * 2e5, p) for x, p in crossings(yd, 1114, 1790)]
    gs = groups(cr, V)
    for g, grad in zip(gs, ("9%", "3%", "0%")):
        for t, p in g: out.append(f"V_{V},{grad},{t:.0f},#{p[0]:02x}{p[1]:02x}{p[2]:02x}")
    print("V", V, [(len(g), round(min(t for t, _ in g)), round(max(t for t, _ in g))) for g in gs if g])
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref", "nag_fig10_codes.csv"), "w").write("\n".join(out) + "\n")
