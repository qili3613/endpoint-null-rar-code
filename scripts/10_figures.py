import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rar_endpoint_null.paths import FIGURES as OUT
from rar_endpoint_null.paths import RESULTS

TESTS = ["calibrated_score", "quota_bound", "inverse_normal_combination", "fixed_allocation_stratified",
         "conditional_error", "conditional_error_randomised"]
BLUE = "#0072B2"
VERMILLION = "#D55E00"
GREEN = "#009E73"
PINK = "#CC79A7"
INK = "#222222"
MUTED = "#595959"
RULE = "#BFBFBF"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"], "font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 3, "ytick.major.size": 3,
                     "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                     "text.color": INK, "mathtext.fontset": "custom", "mathtext.it": "sans:italic", "mathtext.rm": "sans",
                     "mathtext.bf": "sans:bold", "mathtext.cal": "sans", "mathtext.sf": "sans"})


def primary_rows():
    out = []
    for r in csv.DictReader((RESULTS / "power_prespecified.csv").open()):
        if r["benefit"] != "0":
            out.append(dict(source="Prespecified", power=np.array([float(r[t + "_pct"]) for t in TESTS]),
                            label=f"{r['id']}, {r['trend']}, {r['timing']}, {r['benefit']}"))
    return out


def benchmark_rows():
    out = []
    for r in csv.DictReader((RESULTS / "power_benchmark.csv").open()):
        if r["benefit"] != "0":
            out.append(dict(source="Benchmark", power=np.array([float(r[t + "_pct"]) for t in TESTS]),
                            label=f"{r['id']}, {r['b_deaths_cohort2']} B deaths in cohort 2, benefit {r['benefit']}"))
    return out


def distinct(rows):
    kept = []
    for r in rows:
        if not any(np.allclose(r["power"][:4], k["power"][:4], atol=1e-4) for k in kept):
            kept.append(r)
    return kept


def figure2():
    rows = distinct(primary_rows() + benchmark_rows())
    rows.sort(key=lambda r: (r["source"] != "Prespecified", r["power"][0]))
    p = np.array([r["power"] for r in rows])
    diff = p - p[:, [0]]
    xs = np.arange(len(rows)) + 1
    prim = np.array([r["source"] == "Prespecified" for r in rows])
    npre = int(prim.sum())
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.6), constrained_layout=True,
                             gridspec_kw={"width_ratios": [1, 1]})
    series = [(1, "Quota-bound test", BLUE, "o"), (2, "Inverse-normal combination test", VERMILLION, "s"),
              (3, "Fixed-allocation stratified test", PINK, "^"), (4, "Conditional error test", GREEN, "D")]
    panels = [(axes[0], series, "A", "Deterministic procedures", (-11.5, 2.6), np.arange(-10, 3, 2)),
              (axes[1], [(5, "Conditional error test with randomised boundary", BLUE, "o")], "B",
               "Conditional error with randomised boundary", (-1.0, 7.0), np.arange(0, 8, 2))]
    for ax, ser, tag, title, ylim, yt in panels:
        ax.axvspan(npre + 0.5, len(rows) + 0.7, color="#F2F2F2", lw=0, zorder=0)
        ax.axhline(0, color=INK, lw=0.8, zorder=1)
        for y in yt:
            if y != 0:
                ax.axhline(y, color="#E6E6E6", lw=0.5, zorder=0)
        for j, name, col, mk in ser:
            ax.scatter(xs[prim], diff[prim, j], s=30 if mk == "^" else 22, color=col, marker=mk, edgecolors="white", linewidths=0.4,
                       zorder=3, label=name)
            ax.scatter(xs[~prim], diff[~prim, j], s=30 if mk == "^" else 22, facecolors="white", edgecolors=col, marker=mk,
                       linewidths=1.0, zorder=3)
        ax.set_xlim(0.3, len(rows) + 0.7)
        ax.set_ylim(*ylim)
        ax.set_yticks(yt)
        ax.set_xticks([1, 5, 10, 15, npre, npre + 5, len(rows)])
        ax.tick_params(axis="x", labelsize=7)
        ax.tick_params(axis="y", labelsize=7)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlabel("Benefit scenario")
        ax.text(npre / 2 + 0.5, ylim[1], "Prespecified", ha="center", va="top", fontsize=7, color=MUTED)
        ax.text((npre + len(rows)) / 2 + 0.6, ylim[1], "Post hoc benchmark", ha="center", va="top", fontsize=7,
                color=MUTED)
        ax.set_title(title, fontsize=8.5, loc="left", pad=6)
        ax.text(-0.13, 1.06, tag, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
    axes[0].set_ylabel("Power minus calibrated score test\n(percentage points)")
    h, l = axes[0].get_legend_handles_labels()
    h += [Line2D([], [], ls="", marker="o", mfc=MUTED, mec="white", ms=5),
          Line2D([], [], ls="", marker="o", mfc="white", mec=MUTED, mew=1.0, ms=5)]
    l += ["Prespecified scenario", "Benchmark scenario"]
    fig.legend(h, l, loc="outside lower center", ncol=3, fontsize=7, frameon=False, handletextpad=0.3,
               columnspacing=1.4)
    for ext in ("pdf", "png", "tiff"):
        kw = {"pil_kwargs": {"compression": "tiff_lzw"}} if ext == "tiff" else {}
        fig.savefig(OUT / f"figure2.{ext}", dpi=300, **kw)
    plt.close(fig)
    with (OUT / "figure2_data.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["order", "source", "label", "calibrated", "quota_bound", "combination", "stratified_fixed_allocation",
                    "conditional_error", "conditional_error_randomised"])
        for i, r in enumerate(rows, 1):
            w.writerow([i, r["source"], r["label"]] + [f"{v:.3f}" for v in r["power"]])
    return len(rows), npre


W, H, GAP = 1.46, 0.56, 0.3133


def tint(col, a):
    r, g, b = matplotlib.colors.to_rgb(col)
    return (1 - a + a * r, 1 - a + a * g, 1 - a + a * b)


def node(ax, x, y, w, title, detail, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, H, boxstyle="round,pad=0,rounding_size=0.05", fc=fc, ec=INK, lw=0.8,
                                zorder=2))
    ax.text(x + w / 2, y + H * 0.73, title, ha="center", va="center", fontsize=8, fontweight="bold", zorder=3)
    ax.text(x + w / 2, y + H * 0.33, detail, ha="center", va="center", fontsize=7, color=MUTED, zorder=3,
            linespacing=1.2)


def link(ax, a, b, col=INK, lw=0.9):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>,head_length=4,head_width=2.4", color=col, lw=lw,
                                 shrinkA=0, shrinkB=0, zorder=1))


def badge(ax, x, y, k, col):
    ax.add_patch(plt.Circle((x, y), 0.095, fc=col, ec="white", lw=1.0, zorder=4))
    ax.text(x, y - 0.004, str(k), ha="center", va="center", fontsize=7, fontweight="bold", color="white", zorder=5)


def figure1():
    fig = plt.figure(figsize=(7.0, 2.05))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 7.0)
    ax.set_ylim(0, 2.05)
    ax.axis("off")
    grey, verm, blue = tint("#9E9E9E", 0.12), tint(VERMILLION, 0.12), tint(BLUE, 0.12)
    xs = [0.10 + k * (W + GAP) for k in range(4)]
    y1, y2 = 1.42, 0.55
    node(ax, xs[0], y1, W, "Cohort 1", "100 participants,\n50 on A, 50 on B", grey)
    node(ax, xs[1], y1, W, "Day-28 deaths", "$e_A$ on A, $e_B$ on B\nin cohort 1", verm)
    node(ax, xs[2], y1, W, "Posterior probability", "$Q$ that A has the\nlower day-28 risk", verm)
    node(ax, xs[3], y1, W, "Quota", "$K$ = 20 to 80 of\n100 places on A", blue)
    node(ax, xs[3], y2, W, "Cohort 2", "$K$ on A, $100-K$ on B,\nrandomised within quota", blue)
    wide = xs[2] + W - xs[0]
    node(ax, xs[0], y2, wide, "Day-90 deaths, primary analysis",
         "$x$ of $d$ deaths on A in cohort 1,\n$y$ of $z$ deaths on A in cohort 2", grey)
    ym = y1 + H / 2
    link(ax, (xs[0] + W, ym), (xs[1], ym))
    link(ax, (xs[1] + W, ym), (xs[2], ym), VERMILLION, 1.3)
    link(ax, (xs[2] + W, ym), (xs[3], ym), VERMILLION, 1.3)
    xc = xs[3] + W / 2
    link(ax, (xc, y1), (xc, y2 + H), BLUE, 1.3)
    link(ax, (xs[3], y2 + H / 2), (xs[0] + wide, y2 + H / 2), BLUE, 1.3)
    x0 = xs[0] + W / 2
    link(ax, (x0, y1), (x0, y2 + H))
    badge(ax, (xs[1] + W + xs[2]) / 2, ym + 0.17, 1, VERMILLION)
    badge(ax, xc + 0.17, (y1 + y2 + H) / 2, 2, BLUE)
    ax.plot([0.10, xs[3] + W], [0.43, 0.43], color="#D9D9D9", lw=0.6)
    badge(ax, 0.20, 0.2, 1, VERMILLION)
    ax.text(0.36, 0.2, "Under the day-90 null hypothesis, treatment can still change day-28 deaths,\n"
            "so frozen replay can recompute a quota that the trial would not have used.",
            ha="left", va="center", fontsize=6.5, linespacing=1.2)
    badge(ax, 3.62, 0.2, 2, BLUE)
    ax.text(3.78, 0.2, "The quota sets how much information cohort 2 contributes, which a\n"
            "stratified test that holds the realised quota fixed ignores.",
            ha="left", va="center", fontsize=6.5, linespacing=1.2)
    for ext in ("pdf", "png", "tiff"):
        kw = {"pil_kwargs": {"compression": "tiff_lzw"}} if ext == "tiff" else {}
        fig.savefig(OUT / f"figure1.{ext}", dpi=300, **kw)
    plt.close(fig)


figure1()
print("figures done", figure2())
