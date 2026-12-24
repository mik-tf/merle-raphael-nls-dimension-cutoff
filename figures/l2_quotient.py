"""Figure 3: certified quotients of the l = 2 trial function, and the sign change of the lowest eigenvalue."""
import glob
import re
from ground import mu_l2
from style import plt, BLUE, ORANGE, GREY

pts = []
for f in glob.glob("../results/cases/fail_d*.txt"):
    for t in open(f):
        m = re.search(r"CERTIFIED d=(\d+) l=2 .*quotient F/M <= (-[0-9.]+)", t)
        if m:
            pts.append((int(m[1]), float(m[2])))
pts.sort()
print(len(pts), pts[0], pts[-1])
D = range(8, 17)
mu = [mu_l2(d) for d in D]
print([round(v, 4) for v in mu])
fig, (a, b) = plt.subplots(1, 2, figsize=(9.2, 3.4))
a.axhline(0, color=GREY, lw=0.8)
a.plot(*zip(*pts), "v", color=BLUE, ms=6)
a.set(xlabel="dimension $d$", ylabel="certified upper bound", ylim=(-1.0, 0.08), xticks=[11, 15, 20, 25, 30])
b.axhline(0, color=GREY, lw=0.8)
b.plot(D, mu, color=ORANGE, lw=1.2)
b.plot(D[:3], mu[:3], "o", color=BLUE, ms=6)
b.plot(D[3:], mu[3:], "o", color=ORANGE, ms=6)
b.text(10.25, 0.32, r"$d\leq 10$: positive", color=BLUE)
b.text(8.0, -2.4, r"$d\geq 11$: negative", color=ORANGE)
b.set(xlabel="dimension $d$", ylabel=r"lowest eigenvalue $\mu$", xticks=list(D))
fig.tight_layout(w_pad=3)
fig.savefig("l2_quotient.png", bbox_inches="tight")
