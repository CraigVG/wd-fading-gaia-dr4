"""Overview timeline of the vetted white-dwarf fading episodes.

Writes figures/overview_timeline_light.png and figures/overview_timeline_dark.png.
Run from the repository root: python scripts/make_overview_figure.py

Episode spans are the sampled spans quoted in README.md, which cites their sources:
provenance/expansion-results.md (Gaia MJD windows, ZTF repeat windows),
provenance/pilot-results.md (WDJ1455), provenance/review1.md and provenance/review2.md
(depths and the current WDJ0558 state). Spans are first-to-last sampled observation of
each episode, not measured continuous durations.
"""
from datetime import date

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Patch

GAIA_DR4 = (date(2014, 7, 25), date(2020, 1, 20))  # Gaia DR4 observing window
TODAY = date(2026, 12, 5)  # latest ATLAS data used

# (object label, start, end, label text, kind) ; kind "episode" or "ongoing"
EPISODES = [
    ("WDJ0558-1449", date(2016, 7, 31), date(2017, 1, 29), "Gaia: up to 0.46 mag", "episode"),   # MJD 57600-57783
    ("WDJ0558-1449", date(2024, 10, 19), TODAY, "ZTF/ATLAS: 0.5 mag in autumn 2025, still faint", "ongoing"),  # from MJD 60600
    ("WDJ0514+4213", date(2017, 1, 1), date(2018, 3, 31), "Gaia: up to 1.55 mag; ATLAS 74-76% flux loss", "episode"),
    ("WDJ0738-2025", date(2018, 8, 25), date(2019, 2, 17), "Gaia: up to 0.52 mag", "episode"),   # MJD 58358-58534
    ("WDJ0738-2025", date(2023, 9, 15), date(2025, 5, 8), "ZTF: 0.24 mag (r)", "episode"),        # MJD 60200-60800
    ("WDJ1455+1753", date(2015, 12, 31), date(2016, 6, 6), "Gaia + ATLAS: 0.31 mag", "episode"),
    ("WDJ0646-7107", date(2016, 12, 2), date(2017, 5, 2), "Gaia + DECam: 1.4 mag", "episode"),
    ("WDJ0954-4540", date(2018, 7, 20), date(2019, 7, 11), "Gaia: up to 0.70 mag", "episode"),
]
ROWS = ["WDJ0558-1449", "WDJ0514+4213", "WDJ0738-2025", "WDJ1455+1753", "WDJ0646-7107", "WDJ0954-4540"]

THEMES = {
    "light": dict(surface="#ffffff", text="#1f1f1f", muted="#6b6b6b", grid="#e6e6e6",
                  band="#f1f1f1", episode="#257de0", ongoing="#f47230"),
    "dark": dict(surface="#191919", text="#ececec", muted="#a3a3a3", grid="#2c2c2c",
                 band="#242424", episode="#338ced", ongoing="#e76624"),
}


def draw(mode: str) -> None:
    t = THEMES[mode]
    fig, ax = plt.subplots(figsize=(11, 4.6), dpi=150)
    fig.patch.set_facecolor(t["surface"])
    ax.set_facecolor(t["surface"])

    ax.axvspan(GAIA_DR4[0], GAIA_DR4[1], color=t["band"], zorder=0, lw=0)
    ax.text(GAIA_DR4[0], len(ROWS) - 0.35, "  Gaia DR4 observing window", color=t["muted"],
            fontsize=9, va="center", ha="left")

    bar_h = 0.42
    for name, start, end, label, kind in EPISODES:
        y = len(ROWS) - 1 - ROWS.index(name)
        x0, x1 = mdates.date2num(start), mdates.date2num(end)
        color = t["ongoing"] if kind == "ongoing" else t["episode"]
        ax.add_patch(FancyBboxPatch((x0, y - bar_h / 2), max(x1 - x0, 20), bar_h,
                                    boxstyle="round,pad=0,rounding_size=12", lw=0,
                                    facecolor=color, zorder=3, mutation_aspect=1 / 300))
        if kind == "ongoing":
            ax.annotate("", xy=(x1 + 120, y), xytext=(x1, y), zorder=3,
                        arrowprops=dict(arrowstyle="-|>", color=color, lw=2))
        if kind == "ongoing":  # end the label before the date line
            ax.text(x1 - 25, y + 0.36, label, color=t["text"], fontsize=8.5, va="center", ha="right")
        else:
            ax.text(x0, y + 0.36, label, color=t["text"], fontsize=8.5, va="center", ha="left")

    ax.axvline(mdates.date2num(TODAY), color=t["muted"], lw=1, ls=(0, (2, 3)), zorder=2)
    ax.text(mdates.date2num(TODAY) - 25, -0.75, "latest data: Dec 5, 2026", color=t["muted"], fontsize=8.5, ha="right")

    ax.set_yticks(range(len(ROWS)))
    ax.set_yticklabels(list(reversed(ROWS)), color=t["text"], fontsize=10)
    ax.set_ylim(-0.95, len(ROWS) - 0.1)
    ax.set_xlim(mdates.date2num(date(2014, 6, 1)), mdates.date2num(date(2027, 6, 1)))
    ax.xaxis.set_major_locator(mdates.YearLocator(1))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.tick_params(axis="x", colors=t["muted"], labelsize=9, length=0)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=t["grid"], lw=0.8, zorder=1)
    for s in ax.spines.values():
        s.set_visible(False)

    ax.set_title("When six white dwarfs faded", loc="left", color=t["text"], fontsize=13,
                 fontweight="bold", pad=22)
    ax.text(0, 1.035, "Sampled span of each fading episode, with peak depth. Bars mark first to last "
            "faint observation, not continuous coverage.", transform=ax.transAxes, color=t["muted"], fontsize=9)
    ax.legend(handles=[Patch(color=t["episode"], label="Fading episode"),
                       Patch(color=t["ongoing"], label="Current low state (ongoing)")],
              loc="lower left", bbox_to_anchor=(0, -0.2), ncol=2, frameon=False,
              labelcolor=t["text"], fontsize=9, handlelength=1.2)

    fig.tight_layout()
    fig.savefig(f"figures/overview_timeline_{mode}.png", facecolor=t["surface"])
    plt.close(fig)


if __name__ == "__main__":
    for m in THEMES:
        draw(m)
