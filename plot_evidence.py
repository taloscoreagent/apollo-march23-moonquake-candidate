"""Draw the publication figure from the frozen five-quake stack results."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "stack" / "results"


def read(name):
    return json.loads((RESULTS / name).read_text())


def main():
    target = read("march23.json")
    controls = read("heldout.json")
    slides = read("hour_slides.json")
    muted = "#50616c"
    teal = "#007874"
    plum = "#803e71"
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.spines.left": False})
    fig, axes = plt.subplots(2, 1, figsize=(8.4, 6.6))
    fig.subplots_adjust(top=.81, hspace=.72, bottom=.11, left=.245, right=.94)
    fig.text(.055,.95,"How closely did March 23 match known A1 moonquakes?",
             weight="bold", fontsize=16, color="#152a30")
    fig.text(.055,.906,"Five catalogued quakes supplied the reference waveform. Higher scores mean closer matches.",
             fontsize=10, color=muted)

    ax = axes[0]
    ax.set_title("March 23 at each station", loc="left", weight="bold", fontsize=12, pad=12)
    for row, (label, color) in enumerate([("s12", teal), ("s14", plum)]):
        entry = target["stations"][label]
        ax.scatter(list(entry["components"].values()), [1-row]*3, facecolors="white",
                   edgecolors=color, linewidths=1.6, s=52, zorder=3)
        ax.scatter(entry["mean"], 1-row, marker="D", color=color, s=44, zorder=4)
    ax.set_yticks([1,0], ["Apollo 12", "Apollo 14"])
    ax.set(xlim=(0,.63), ylim=(-.55,1.6), xlabel="Normalized correlation")
    ax.scatter([],[],facecolors="white",edgecolors=muted, label="Individual channel")
    ax.scatter([],[],marker="D",color=muted,label="Three-channel mean")
    ax.legend(frameon=False, fontsize=8.5, loc="lower left", ncol=2,
              bbox_to_anchor=(0, -.025), handletextpad=.15, borderaxespad=0)
    ax.text(.506,1.34,"0.50 cutoff",fontsize=9, color=muted)

    ax = axes[1]
    ax.set_title("Two-station score in context", loc="left", weight="bold", fontsize=12, pad=12)
    # Vertically stagger each control group to keep closely spaced points visible.
    maxima = np.sort(slides["maxima"])
    ax.scatter(maxima, 2 + ((np.arange(len(maxima)) % 15)-7)*.016,
               s=6, color="#748c99", alpha=.25, linewidths=0)
    ax.scatter(target["network_min"], 1, color=teal, marker="D", s=78, zorder=3)
    ax.text(target["network_min"]+.02,1,"0.334", va="center", color=teal, weight="bold")
    ax.scatter([e["network_min"] for e in controls], [0]*len(controls),
               color="white",edgecolors=plum, linewidths=1.6, s=50)
    ax.set_yticks([2,1,0], ["512 shifted searches", "March 23", "8 known A1 quakes"])
    ax.set(xlim=(0,.9), ylim=(-.65,2.65), xlabel="Lower of the two station means")
    ax.text(.508,2.26,"0.50 cutoff", color=muted,fontsize=9)
    for ax in axes:
        ax.axvline(.5, ls="--",lw=1.1, color=muted)
        ax.tick_params(axis="y",length=0, pad=8)
        ax.grid(axis="x",color="#e4e8ea",linewidth=.7)
        ax.set_axisbelow(True)
    fig.savefig(ROOT/"evidence.png", dpi=175, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
