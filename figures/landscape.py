"""Introduction figure: the energy landscape for angular momentum 2."""
import numpy as np
from ground import ground
from style import plt, BLUE, ORANGE, GREEN, GREY

fig, ax = plt.subplots(figsize=(7.2, 3.6))
for d, c, ls in [(4, GREEN, "--"), (10, BLUE, "-"), (16, ORANGE, "-.")]:
    x, b, u = ground(d)
    r = np.exp(x)
    C = (d / 2 + 1) ** 2
    W = 1 - (2 / d) * (4 / d + 1) * u * b * r**2 / C
    k = (r > 0.2) & (r < 14)
    ax.plot(r[k] / np.sqrt(d), W[k], color=c, ls=ls, lw=2, label=f"$d={d}$")
    print(d, "min", W.min(), "at r/sqrt d", r[W.argmin()] / np.sqrt(d))
ax.axhline(0, color=GREY, lw=0.9)
ax.set(xlabel=r"distance from the centre, $r/\sqrt{d}$", ylabel="energy landscape", xlim=(0.1, 3))
ax.legend(loc="upper center", bbox_to_anchor=(0.45, 1.0))
fig.tight_layout()
fig.savefig("../intro/figures/landscape.png", bbox_inches="tight")
