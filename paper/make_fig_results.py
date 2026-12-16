"""Fig. 4 (realised false alarms vs nominal) and Fig. 5 (injection power), from results/*.json."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent; R = HERE.parent / "results"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 9.5, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK})
C = json.load(open(R / "main_coffee.json")); P = json.load(open(R / "main_pt.json"))

A4 = json.load(open(R / "addendum_a4.json")); VN = json.load(open(R / "vine_main.json")) if (R / "vine_main.json").exists() else None
ROWS = [("cusum", "CuSum", ORANGE), ("mosum", "MoSum", ORANGE), ("ewma", "EWMA", ORANGE), ("ccdc", "CCDC-OLS", ORANGE),
        ("iqr", "IQR", ORANGE), ("cusum_norm", "CuSum, normalised", AQUA), ("mosum_norm", "MoSum, normalised", AQUA),
        ("PD", "PD, per date, no budget", AQUA), ("NQ", "NQ, neighbour quantile", AQUA),
        ("K0@0.1", "K0, season end", BLUE), ("K4@0.1", "K4, online (proposed)", BLUE)]


def getc(S):
    def g(k):
        return A4["coffee"][S][k]["FA_w"] if k in ("PD", "NQ") else C["seasons"][S]["methods"][k]["FA_w"]
    return g


panels = [("Coffee 2024", getc("S24"), C["bound"]), ("Coffee 2025", getc("S25"), C["bound"]),
          ("Olive", lambda k: A4["olive"][k]["FA"] if k in ("PD", "NQ") else P["methods"][k]["FA"], P["bound"])]
if VN:
    panels.append(("Vineyard", lambda k: VN["methods"][k]["FA"], VN["bound"]))
fig, axs = plt.subplots(1, len(panels), figsize=(7.4, 3.4), sharey=True)
for ax, (title, get, bound) in zip(axs, panels):
    for j, (k, lab, col) in enumerate(ROWS):
        f = get(k); yj = len(ROWS) - 1 - j
        ax.plot([f["lo"], f["hi"]], [yj, yj], color=col, lw=2, solid_capstyle="round")
        ax.plot(f["est"], yj, "o", color=col, ms=5, mec="white", mew=0.8)
    ax.axvline(0.05, color=ORANGE, ls="--", lw=0.8); ax.axvline(bound, color=BLUE, ls=":", lw=1.0)
    ax.set_xlim(-0.02, 1.04); ax.set_title(title, loc="left", color=INK, fontsize=9.5)
    ax.grid(axis="x", color=GRID, lw=0.5); ax.set_axisbelow(True); ax.set_xticks([0, 0.5, 1])
axs[0].set_yticks(range(len(ROWS))); axs[0].set_yticklabels([r[1] for r in ROWS][::-1])
for ax in axs:
    ax.set_ylim(-0.6, len(ROWS) - 0.4)
fig.legend([plt.Line2D([], [], color=ORANGE, ls="--", lw=0.8), plt.Line2D([], [], color=BLUE, ls=":", lw=1.0)],
           ["nominal level of CuSum and MoSum (5%)", r"pooled bound $\alpha/(1-\hat\pi)$ of the budget rules ($\alpha=0.10$)"],
           loc="lower center", ncol=2, frameon=False, fontsize=8.5)
fig.supxlabel("false-alarm rate on stable plots", y=0.1, x=0.6, fontsize=9.5, color=INK)
fig.tight_layout(rect=(0, 0.12, 1, 1))
fig.savefig(HERE / "figures" / "fig4_false_alarms.pdf"); fig.savefig(HERE / "figures" / "fig4_false_alarms.png", dpi=200)

# Fig. 5: power vs delta (step), coffee and olive
BASE = ("cusum", "mosum", "ewma", "ccdc", "iqr"); NAMES = dict(cusum="CuSum", mosum="MoSum", ewma="EWMA", ccdc="CCDC-OLS", iqr="IQR")
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.7), sharey=True)
for ax, (which, title) in zip(axs, (("coffee", "Coffee (2024 and 2025)"), ("pt", "Olive (2022-2023)"))):
    S = json.load(open(R / f"inject_{which}_summary.json"))["curves"]
    ds = sorted(float(k.split("_")[1]) for k in S if k.startswith("step_"))
    pw = lambda m: [S[f"step_{d}"]["power"][m] for d in ds]
    ends = []
    for m in BASE:
        ax.plot(ds, pw(m), color="#9c9c9c", lw=1, marker="o", ms=3)
        ends.append([pw(m)[-1], NAMES[m]])
    ends = [[v, n_, v] for v, n_ in ends]; ends.sort(); gap = 0.065  # dodge end labels; leader line to the true end point
    for j in range(1, len(ends)):
        ends[j][0] = max(ends[j][0], ends[j - 1][0] + gap)
    for yv, nmv, ytrue in ends:
        ax.plot([ds[-1] + 0.003, ds[-1] + 0.018], [ytrue, yv], color="#bdbdbd", lw=0.6)
        ax.text(ds[-1] + 0.021, yv, nmv, color=INK2, fontsize=8, va="center")
    ax.plot(ds, pw("K0"), color=BLUE, lw=1.5, ls="--", marker="s", ms=3.5, label="K0, season end")
    ax.plot(ds, pw("K4"), color=BLUE, lw=2, marker="o", ms=4, label="K4, online (proposed)")
    ax.set_xlabel(r"injected NDVI drop $\delta$ (step)"); ax.set_title(title, loc="left", color=INK)
    ax.set_xlim(0.03, 0.40); ax.set_ylim(0, 1.02); ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
axs[0].set_ylabel("power at the FA of K4")
h, l = axs[0].get_legend_handles_labels()
fig.legend(h + [plt.Line2D([], [], color="#9c9c9c", marker="o", ms=3)], l + ["two-sided standard monitors, label-tuned threshold"],
           loc="lower center", ncol=3, frameon=False, fontsize=8.5)
fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig(HERE / "figures" / "fig5_power.pdf"); fig.savefig(HERE / "figures" / "fig5_power.png", dpi=200)
print("ok")
