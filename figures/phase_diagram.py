"""Figure 1: which argument settles which dimension."""
from style import plt, BLUE, ORANGE, GREY
from matplotlib.patches import Patch

rows = [("all functions", 1.0, [(2, 11, "holds: interval proof", 0), (11, 60, "fails: explicit trial functions", 1),
                                (60, 104, "fails: uniform estimate", 2)], [10, 60]),
        ("radial functions", 0.0, [(2, 13, "", 0), (13, 90, "", 1), (90, 104, "", 2)], [12, 90])]
face = [BLUE, "#e9a06b", ORANGE]
fig, ax = plt.subplots(figsize=(8.6, 2.7))
for name, y, segs, _ in rows:
    for lo, hi, _, k in segs:
        ax.barh(y, hi - lo, left=lo - 0.5, height=0.42, color=face[k], edgecolor="white", linewidth=1.5)
ax.annotate("last: 10", (10, 1.21), (10, 1.42), ha="center", color=BLUE)
ax.annotate("last: 12", (12, 0.21), (12, 0.42), ha="center", color=BLUE)
ax.annotate("from 60 on", (60, 1.21), (59.5, 1.42), ha="left", color=ORANGE)
ax.annotate("from 90 on", (90, 0.21), (89.5, 0.42), ha="left", color=ORANGE)
ax.set_yticks([1, 0], [r[0] for r in rows])
ax.tick_params(axis="y", length=0)
ax.set_xticks([2, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100])
ax.set_xlim(0, 104)
ax.set_ylim(-0.35, 1.75)
ax.set_xlabel("dimension $d$ (the bars continue to the right without end)")
ax.spines["left"].set_visible(False)
fig.legend(handles=[Patch(color=face[0], label="holds, interval proof"),
                    Patch(color=face[1], label="fails, one by one"),
                    Patch(color=face[2], label="fails, uniform estimate")],
           loc="upper center", ncol=3, bbox_to_anchor=(0.53, 1.06))
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig("phase_diagram.png", bbox_inches="tight")
