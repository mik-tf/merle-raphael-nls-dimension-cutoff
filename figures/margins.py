"""Figure 4: distance to zero over enclosure width, for the numbers that decide the positive cases."""
from style import plt, BLUE, ORANGE, GREEN, GREY

d = list(range(2, 13))
L10 = [1.8e8, 1.8e7, 5.8e7, 1.0e7, 6.9e6, 8.5e6, 4.4e6, 7.2e5, 1.7e5, 3.9e4, 1.4e4]
L11 = [2.6e7, 2.5e7, 2.3e7, 1.0e7, 1.1e7, 1.5e7, 1.8e7, 7.1e7, 4.3e6]
L20 = [1.4e6, 1.7e6, 1.5e6, 4.6e5, 3.2e5, 2.1e5, 8.1e4, 5.4e4, 2.8e4, 1.3e4, 1.1e4]
fig, ax = plt.subplots(figsize=(7.4, 3.7))
ax.semilogy(d, L10, "o-", color=BLUE, lw=1.2, label=r"$L_1$, $\ell=0$")
ax.semilogy(d[:9], L11, "s-", color=GREEN, lw=1.2, label=r"$L_1$, $\ell=1$")
ax.semilogy(d, L20, "^-", color=ORANGE, lw=1.2, label=r"$L_2$, $\ell=0$")
ax.axhline(1, color=GREY, lw=1, ls="--")
ax.text(2, 1.6, "below this line the sign would be undecided", color=GREY)
ax.axvline(10.5, color=GREY, lw=0.8, ls=":")
ax.text(10.6, 2e8, "radial only", color=GREY, va="center")
ax.set(xlabel="dimension $d$", ylabel="distance to zero / width", xticks=d, ylim=(0.4, 8e8))
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.16), ncol=3)
fig.tight_layout()
fig.savefig("margins.png", bbox_inches="tight")
