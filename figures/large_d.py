"""Figure 2: the mean E(d) and the position of the transition."""
import numpy as np
from scipy.integrate import quad
from ground import s_star
from style import plt, BLUE, ORANGE, GREY


def E(d):
    m, k = 1 - 2 / d, d - 2 - 4 / d
    f = lambda s: (k / 2 - 1) * np.log(s) - d * np.log1p(s**m / (2 * m - 1))
    top = f(1.0)
    w = lambda s: np.exp(f(s) - top)
    pts = [1 - 20 / d] if d > 40 else None
    return quad(lambda s: s * w(s), 1e-9, 1, points=pts, limit=400)[0] / quad(w, 1e-9, 1, points=pts, limit=400)[0]


if __name__ == "__main__":
    ds = np.arange(20, 205, 5)
    e = np.array([E(d) for d in ds])
    print("E(60), E(90) =", E(60), E(90))
    dd = np.arange(20, 205, 15)
    ss = [s_star(int(d)) for d in dd]
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.2, 3.4))
    a.plot(ds, e, color=BLUE)
    a.plot([60, 90], [E(60), E(90)], "o", color=ORANGE, ms=7)
    a.annotate("certified at $d=60$", (60, E(60)), (72, E(60) - 0.028), color=ORANGE)
    a.annotate("certified at $d=90$", (90, E(90)), (102, E(90) - 0.024), color=ORANGE)
    a.set(xlabel="dimension $d$", ylabel="$E(d)$")
    b.plot(ds, 1 / (2 * e), color=BLUE)
    b.plot(dd, ss, "s", color=ORANGE, ms=5)
    b.axhline(0.5, color=GREY, lw=0.8, ls=":")
    b.text(105, 0.612, "bound $1/(2E(d))$", color=BLUE)
    b.text(105, 0.474, "computed $s_*$", color=ORANGE)
    b.set(xlabel="dimension $d$", ylabel="$s=r^2/d$", ylim=(0.46, 0.76))
    fig.tight_layout(w_pad=3)
    fig.savefig("large_d.png", bbox_inches="tight")
