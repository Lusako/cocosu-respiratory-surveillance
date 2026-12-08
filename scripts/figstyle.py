"""Figure drawing functions that reproduce the layout, colours and fonts of the manuscript v9 figures.
Computation lives in the numbered analysis scripts; this module only draws."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib import font_manager

ARI_C, NON_C = "#D55E00", "#0072B2"
VCOL = {"SARS-CoV-2": "#0072B2", "Rhinovirus": "#E69F00", "Influenza A": "#D55E00", "Bocavirus": "#4D4D4D",
        "RSV": "#009E73", "Influenza B": "#CC79A7", "Adenovirus": "#56B4E9", "hMPV": "#7F3C8D",
        "Enterovirus": "#A6761D", "Parainfluenza": "#999999"}
DIV = LinearSegmentedColormap.from_list("div", ["#2166AC", "#6F9FCC", "#B9CEE2", "#F2F0F0", "#E8B6B9", "#CF7077", "#B2182B"])
BLUES = plt.get_cmap("Blues")
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False})
INTER = any("Inter" == f.name for f in font_manager.fontManager.ttflist)


def wil(k, n, z=1.959964):
    p = k / n; dd = 1 + z * z / n; c = (p + z * z / (2 * n)) / dd; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / dd
    return p, c - h, c + h


def _save(fig, path):
    fig.savefig(path, dpi=300); plt.close(fig)


def _axpx(fig, W, H, x0, y0, x1, y1):
    return fig.add_axes([x0 / W, 1 - y1 / H, (x1 - x0) / W, (y1 - y0) / H])


# ------------------------------------------------------------------ Figure 1
def figure1(ag_labels, ari_pct, ag_n, any_virus, M, ylabels, xlabels, path):
    """ari_pct/ag_n: per age group; any_virus: {'ARI': (k,n), 'non-ARI': (k,n)}; M: symptom % matrix (age x symptom)."""
    W, H = 2066, 1871
    fig = plt.figure(figsize=(W / 300, H / 300), dpi=300)
    a = _axpx(fig, W, H, 170, 93, 890, 617)
    a.bar(range(5), ari_pct, color=ARI_C, width=0.72, edgecolor="white", lw=0.8, label="ARI")
    a.bar(range(5), 100 - np.array(ari_pct), bottom=ari_pct, color=NON_C, width=0.72, edgecolor="white", lw=0.8, label="Symptomatic Non-ARI")
    a.set_ylim(0, 100); a.set_xlim(-0.6, 4.6); a.set_xticks(range(5))
    a.set_xticklabels([f"{k}\n{int(v):,}" for k, v in zip(ag_labels, ag_n)], fontsize=6.3)
    a.tick_params(axis="y", labelsize=7.6); a.set_ylabel("Participants (%)", fontsize=8.4); a.set_xlabel("Age group, years (n)", fontsize=8.4)
    h, l = a.get_legend_handles_labels()
    fig.legend(h, l, loc="center left", bbox_to_anchor=(155 / W, 1 - 52 / H), ncol=2, frameon=False, fontsize=6.7, handlelength=0.8, columnspacing=1.2, handletextpad=0.5)
    for x, y, t in ((38, 48, "A."), (1210, 48, "B."), (59, 889, "C.")):
        fig.text(x / W, 1 - y / H, t, fontsize=12.6, fontweight="bold", va="center")
    b = _axpx(fig, W, H, 1228, 93, 1857, 617)
    for i, (g, c) in enumerate((("ARI", ARI_C), ("non-ARI", NON_C))):
        k, n = any_virus[g]; p, lo, hi = wil(k, n)
        b.errorbar(p * 100, i, xerr=[[p * 100 - lo * 100], [hi * 100 - p * 100]], fmt="o", color=c, ms=6, capsize=2.5, lw=1.6)
        b.text(hi * 100 + 1.2, i - 0.03, f"{p*100:.1f}%", fontsize=7.6, va="center")
    b.set_yticks([0, 1]); b.set_yticklabels(["ARI", "Symptomatic\nnon-ARI"], fontsize=8.4); b.set_ylim(1.6, -0.6)
    b.set_xlim(0, 40); b.set_xticks([0, 10, 20, 30, 40]); b.tick_params(axis="x", labelsize=8.4); b.set_xlabel("Any virus detected (%)", fontsize=8.4)
    c = _axpx(fig, W, H, 172, 942, 1829, 1619)
    c.spines[:].set_visible(False)
    im = c.imshow(M, cmap=BLUES, vmin=0, vmax=100, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            c.text(j, i, f"{M[i,j]:.0f}", ha="center", va="center", fontsize=7.4, color="white" if M[i, j] >= 50 else "#222")
    c.set_yticks(range(M.shape[0])); c.set_yticklabels(ylabels, fontsize=8.4); c.tick_params(length=0)
    c.set_xticks(range(M.shape[1])); c.set_xticklabels(xlabels, rotation=35, ha="right", rotation_mode="anchor", fontsize=7.4)
    cb = fig.add_axes([1865 / W, 1 - 1619 / H, 36 / W, (1619 - 942) / H])
    cbar = fig.colorbar(im, cax=cb); cbar.set_label("Reporting symptom (%)", fontsize=7.6); cbar.ax.tick_params(labelsize=7.6); cbar.outline.set_visible(False)
    _save(fig, path)


# ------------------------------------------------------------------ Figure 2
def figure2(viruses, all_counts, N, grp_counts, path):
    """all_counts {v:k}; grp_counts {v:{'ARI':(k,n),'non-ARI':(k,n)}}"""
    W2, H2, s = 2190, 1251, 1.09
    fig = plt.figure(figsize=(W2 / 300, H2 / 300), dpi=300)
    A = fig.add_axes([368 * s / W2, 1 - 1011 * s / H2, (1048 - 368) * s / W2, (1011 - 105) * s / H2])
    B = fig.add_axes([1109 * s / W2, 1 - 1011 * s / H2, (1958 - 1109) * s / W2, (1011 - 105) * s / H2])
    for i, v in enumerate(viruses):
        k = all_counts[v]; p, lo, hi = wil(k, N)
        A.barh(i, p * 100, color=VCOL[v], height=0.65)
        A.errorbar(p * 100, i, xerr=[[p * 100 - lo * 100], [hi * 100 - p * 100]], color="#222", lw=1, capsize=2)
        A.text(hi * 100 + 0.35, i, f"{k:,}", va="center", fontsize=7.1)
        for g, c, off in (("non-ARI", NON_C, -0.2), ("ARI", ARI_C, 0.2)):
            kk, nn = grp_counts[v][g]; p2, l2, h2 = wil(kk, nn)
            B.errorbar(p2 * 100, i + off, xerr=[[p2 * 100 - l2 * 100], [h2 * 100 - p2 * 100]], fmt="o", color=c, ms=3.8, lw=1.4, capsize=0)
        B.axhline(i + 0.5, color="#eee", lw=0.7, zorder=0)
    n = len(viruses)
    A.set_ylim(n - 0.35, -0.65); B.set_ylim(n - 0.35, -0.65)
    A.set_yticks(range(n)); A.set_yticklabels(viruses, fontsize=8.8); A.set_xlim(0, 11.5); A.set_xticks([0, 2, 4, 6, 8, 10])
    A.set_xlabel("Detection (% of all participants)", fontsize=9.2); A.tick_params(axis="x", labelsize=8.8)
    B.set_yticks(range(n)); B.set_yticklabels([]); B.set_xlim(0, 10); B.set_xlabel("Detection within syndromic group (%)", fontsize=9.2); B.tick_params(axis="x", labelsize=8.8)
    B.plot([], [], "o", color=ARI_C, label="ARI"); B.plot([], [], "o", color=NON_C, label="Symptomatic Non-ARI")
    B.legend(frameon=False, loc="lower right", fontsize=8.0)
    fig.text(28 * s / W2, 1 - 45 * s / H2, "A.", fontsize=13.5, fontweight="bold", va="center")
    fig.text(1042 * s / W2, 1 - 45 * s / H2, "B.", fontsize=13.5, fontweight="bold", va="center")
    _save(fig, path)


# ------------------------------------------------------------------ Figure 3
def figure3(panels, path):
    """panels: list of dicts with keys name, qtxt, x, y, lo, hi (fitted curve), px, pk, pn (observed points), kind ('time'|'doy'), shade, xticks."""
    W, H = 2073, 1283
    fig = plt.figure(figsize=(W / 300, H / 300), dpi=300)
    lefts = [.091, .331, .5715, .8115]; wd = .169
    rows = [(.592, .329), (.067, .329)]
    for idx, p in enumerate(panels):
        r, c = divmod(idx, 4)
        ax = fig.add_axes([lefts[c], rows[r][0], wd, rows[r][1]])
        col = VCOL[p["name"]]
        for (x0, x1) in p["shade"]:
            ax.axvspan(x0, x1, color="#f2f2f2", lw=0, zorder=0)
        ax.fill_between(p["x"], p["lo"], p["hi"], color=col, alpha=.25, lw=0)
        ax.plot(p["x"], p["y"], color=col, lw=2.4)
        for x, k, n in zip(p["px"], p["pk"], p["pn"]):
            pp, lo, hi = wil(k, n)
            ax.errorbar(x, 100 * pp, yerr=[[100 * (pp - lo)], [100 * (hi - pp)]], fmt="s", color="#222", ms=3.0, lw=0.8, capsize=0)
        ax.set_xlim(*p["xlim"]); ax.set_ylim(0, None); ax.set_xticks(p["xticks"][0]); ax.set_xticklabels(p["xticks"][1], fontsize=7.6)
        ax.tick_params(axis="y", labelsize=8.4)
        if idx == 0: ax.set_yticks(np.arange(0, 60, 10))
        ax.text(0.0, 1.09, p["name"], transform=ax.transAxes, color=col, fontweight="bold", fontsize=8.6, ha="left")
        if p["qtxt"]:
            ax.text(1.0, 1.04, p["qtxt"], transform=ax.transAxes, ha="right", fontsize=7, color="#444")
        fx = lefts[c] - .046; fy = rows[r][0] + rows[r][1] + .041
        fig.text(fx, fy, "ABCDEFGH"[idx] + ".", fontsize=12, fontweight="bold", va="center")
    fig.text(.017, .5, "Positive (%)", rotation=90, va="center", fontsize=8.4)
    _save(fig, path)


# ------------------------------------------------------------------ Figure 4
def figure4(panels, hist_ages, path):
    W, H = 1974, 1761
    fig = plt.figure(figsize=(W / 300, H / 300), dpi=300)
    lefts = [180 / W, 815 / W, 1450 / W]; wd = 475 / W
    bottoms = [1 - 480 / H, 1 - 1052 / H, 1 - 1624 / H]; ht = 382 / H
    for idx, p in enumerate(panels):
        r, c = divmod(idx, 3); ax = fig.add_axes([lefts[c], bottoms[r], wd, ht]); col = VCOL[p["name"]]
        ax.fill_between(p["x"], p["lo"], p["hi"], color=col, alpha=.22, lw=0)
        ax.plot(p["x"], p["y"], color=col, lw=2.4)
        for x, k, n in zip(p["px"], p["pk"], p["pn"]):
            pp, lo, hi = wil(k, n)
            ax.errorbar(x, 100 * pp, yerr=[[100 * (pp - lo)], [100 * (hi - pp)]], fmt="s", color="#222", ms=3.2, lw=0.9, capsize=0)
        ax.set_xlim(0, 60); ax.set_ylim(0, None); ax.set_xticks([0, 20, 40, 60])
        ax.set_xlabel("Age (years)", fontsize=7.8); ax.set_ylabel("Positive (%)", fontsize=7.8); ax.tick_params(labelsize=8.4)
        ax.text(0.0, 1.09, f"{p['name']} (n={p['n']})", transform=ax.transAxes, color=col, fontweight="bold", fontsize=8.6)
        fig.text(lefts[c] - 142 / W, 1 - (47 + 572 * r) / H, "ABCDEFGH"[idx] + ".", fontsize=12, fontweight="bold", va="center")
    ax = fig.add_axes([lefts[2], bottoms[2], wd, ht])
    ax.hist(hist_ages, bins=np.arange(0, 92, 2), color="#707070")
    ax.set_xlim(0, 88); ax.set_xticks([0, 25, 50, 75]); ax.set_xlabel("Age (years)", fontsize=7.8); ax.set_ylabel("Participants (n)", fontsize=7.8); ax.tick_params(labelsize=8.4)
    ax.text(0.0, 1.09, "Age distribution", transform=ax.transAxes, fontweight="bold", fontsize=8.6)
    fig.text(lefts[2] - 142 / W, 1 - (47 + 572 * 2) / H, "I.", fontsize=12, fontweight="bold", va="center")
    _save(fig, path)


# ------------------------------------------------------------------ Figure 5
def figure5(OR, Q, INTERP, row_labels, col_labels, path):
    W, H = 2312, 1510
    fig = plt.figure(figsize=(W / 300, H / 300), dpi=300)
    ax = _axpx(fig, W, H, 410, 29, 2069, 1277)
    ax.spines[:].set_visible(False)
    L = np.log2(OR); im = ax.imshow(L, cmap=DIV, vmin=-3, vmax=3, aspect="auto")
    for i in range(OR.shape[0]):
        for j in range(OR.shape[1]):
            if not INTERP[i, j]:
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, facecolor="white", edgecolor="#cfcfcf", hatch="////", lw=0))
            elif Q[i, j] < 0.05:
                ax.text(j, i, f"{OR[i,j]:.1f}*", ha="center", va="center", fontsize=7.6, fontweight="bold", color="#111")
    ax.set_xticks(range(OR.shape[1])); ax.set_xticklabels(col_labels, rotation=45, ha="right", rotation_mode="anchor", fontsize=7.0)
    ax.set_yticks(range(OR.shape[0])); ax.set_yticklabels(row_labels, fontsize=6.8); ax.tick_params(length=0)
    cb = fig.add_axes([2102 / W, 1 - 1208 / H, 40 / W, (1208 - 129) / H])
    cbar = fig.colorbar(im, cax=cb); cbar.set_ticks([-3, -2, -1, 0, 1, 2, 3]); cbar.set_ticklabels(["1/8", "1/4", "1/2", "1", "2", "4", "8"])
    cbar.set_label("Adjusted odds ratio", fontsize=7.8); cbar.ax.tick_params(labelsize=7.8); cbar.outline.set_visible(False)
    _save(fig, path)


# ------------------------------------------------------------------ Figure 6
def figure6(viruses, totals, O, E, SIG, path):
    W, H = 1934, 1528
    fig = plt.figure(figsize=(W / 300, H / 300), dpi=300)
    ax = _axpx(fig, W, H, 242, 30, 1685, 1322); ax.spines[:].set_visible(False)
    n = len(viruses); ratio = np.log2((O + .5) / (E + .5))
    for i in range(n):
        for j in range(n):
            if i == j:
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, facecolor=VCOL[viruses[i]], alpha=.9, edgecolor="white", lw=.8))
                ax.text(j, i, f"{totals[i]:,}", ha="center", va="center", fontsize=7.2, fontweight="bold", color="white")
            elif j > i:
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, facecolor=DIV(Normalize(-3, 3)(np.clip(ratio[i, j], -3, 3))), edgecolor="white", lw=.8))
                sig = SIG[i, j]
                ax.text(j, i, f"{int(O[i,j])}" + ("*" if sig else ""), ha="center", va="center", fontsize=7.6, fontweight="bold" if sig else "normal", color="#111")
            else:
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, facecolor="white", edgecolor="#dddddd", lw=.8))
                ax.text(j, i, f"{E[i,j]:.1f}", ha="center", va="center", fontsize=7.4, color="#777")
    ax.set_xlim(-.5, n - .5); ax.set_ylim(n - .5, -.5)
    ax.set_xticks(range(n)); ax.set_xticklabels(viruses, rotation=45, ha="right", rotation_mode="anchor", fontsize=7.4)
    ax.set_yticks(range(n)); ax.set_yticklabels(viruses, fontsize=7.4); ax.tick_params(length=0)
    cb = fig.add_axes([1715 / W, 1 - 1290 / H, 60 / W, (1290 - 63) / H])
    sm = plt.cm.ScalarMappable(norm=Normalize(-3, 3), cmap=DIV)
    cbar = fig.colorbar(sm, cax=cb); cbar.set_ticks([-3, -2, -1, 0, 1, 2, 3]); cbar.set_ticklabels(["1/8", "1/4", "1/2", "1", "2", "4", "8"])
    cbar.set_label("Observed ÷ expected co-detections", fontsize=8); cbar.ax.tick_params(labelsize=8); cbar.outline.set_visible(False)
    _save(fig, path)


# ------------------------------------------------------------------ Figure 7
def figure7(labels, k, n, brackets, chi_txt, trend_txt, path):
    W, H = 1440, 1170
    fam = "Inter" if INTER else "DejaVu Sans"
    with plt.rc_context({"font.family": fam}):
        fig = plt.figure(figsize=(W / 300, H / 300), dpi=300)
        ax = _axpx(fig, W, H, 185, 45, 1395, 978)
        his = []
        for i in range(len(labels)):
            p, lo, hi = wil(k[i], n[i]); his.append(100 * hi)
            ax.bar(i, 100 * p, width=.7, color="#707070")
            ax.errorbar(i, 100 * p, yerr=[[100 * (p - lo)], [100 * (hi - p)]], color="#222", lw=1.4, capsize=3, capthick=1.4)
            ax.text(i, 100 * hi + .12, f"{k[i]}/{n[i]:,}", ha="center", va="bottom", fontsize=7)
        base = max(his) + .65
        for lvl, ((i, j), stars) in enumerate(brackets):
            y = base + .43 * lvl
            ax.plot([i, i, j, j], [y - .13, y, y, y - .13], color="#222", lw=.9)
            ax.text((i + j) / 2, y + .05, stars, ha="center", va="bottom", fontsize=9)
        ax.set_ylim(0, 11.5); ax.set_yticks([0, 2, 4, 6, 8, 10]); ax.set_xlim(-.6, len(labels) - .4)
        ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels, fontsize=11)
        ax.tick_params(axis="y", labelsize=11)
        ax.set_xlabel("Age group (years)", fontsize=11); ax.set_ylabel("Two or more viruses (% of participants)", fontsize=10.3)
        ax.text(.99, .99, f"{chi_txt}\n{trend_txt}", transform=ax.transAxes, ha="right", va="top", fontsize=7)
        _save(fig, path)


# ------------------------------------------------------------------ Figure S1 (monthly)
def figureS1(months, n_month, series, rainy_spans, path):
    """months: list of Timestamps (month starts); n_month: counts; series: [(name, k, n, rolling_pct)] for 8 viruses."""
    import matplotlib.dates as mdates
    W, H = 1983, 2338
    fig = plt.figure(figsize=(W / 300, H / 300), dpi=300)
    x = mdates.date2num([m + __import__("pandas").Timedelta(days=14) for m in months])
    xlim = (mdates.date2num(months[0]) - 80, mdates.date2num(months[-1]) + 110)
    tk = [i for i, m in enumerate(months) if m.month in (1, 4, 7, 10)]
    tl = [f"{months[i].strftime('%b')}\n{months[i].year}" if months[i].month == 1 else months[i].strftime("%b") for i in tk]
    nrow = 1 + len(series); top, bot = 1 - 70 / 2000, 1 - 1890 / 2000
    heights = [0.8] + [1.0] * len(series); gap = 0.012
    unit = (top - bot - gap * nrow) / sum(heights); y = top; axs = []
    for hgt in heights:
        a0 = fig.add_axes([0.098, y - hgt * unit, 0.885, hgt * unit]); axs.append(a0); y -= hgt * unit + gap
    for a0 in axs:
        for s0, s1 in rainy_spans:
            a0.axvspan(mdates.date2num(s0), mdates.date2num(s1), color="#f2f2f2", lw=0, zorder=0)
        a0.set_xlim(*xlim); a0.set_xticks(x[tk]); a0.tick_params(labelbottom=False)
    axs[0].bar(x, n_month, width=25, color="#707070"); axs[0].set_ylabel("Samples\n(n)", fontsize=7.8); axs[0].tick_params(labelsize=8.2)
    for a0, (name, k, n, roll) in zip(axs[1:], series):
        col = VCOL[name]
        for xi, ki, ni in zip(x, k, n):
            if ni < 10: continue                      # months with fewer than 10 samples are omitted
            p, lo, hi = wil(ki, ni); a0.plot([xi, xi], [100 * lo, 100 * hi], color=col, alpha=.4, lw=.9, zorder=2)
            a0.plot(xi, 100 * p, "o", color=col, ms=2.8, zorder=3)
        a0.plot(x, roll, color=col, lw=1.9, zorder=4)
        a0.set_ylim(0, None); a0.set_ylabel("%", fontsize=7.8); a0.tick_params(labelsize=8.2)
        a0.text(0.012, 0.9, name, transform=a0.transAxes, color=col, fontweight="bold", fontsize=8.4, va="top")
        if name == "hMPV": a0.set_ylim(0, 8)
    axs[-1].tick_params(labelbottom=True); axs[-1].set_xticklabels(tl, fontsize=7.4)
    fig.text(.044, top + .004, "A.", fontsize=12, fontweight="bold", va="center")
    fig.text(.044, axs[1].get_position().y1 + .006, "B.", fontsize=12, fontweight="bold", va="center")
    _save(fig, path)


# ------------------------------------------------------------------ Figure S2 (weekly)
def figureS2(weeks, n_week, pct, share, order, rainy_spans, ok, path):
    import matplotlib.dates as mdates
    W, H = 1923, 2029
    fig = plt.figure(figsize=(W / 300, H / 300), dpi=300)
    x = mdates.date2num(weeks); w = 6.2
    xlim = (x[0] - 3, x[-1] + 7)
    def ax_(x0, y0, x1, y1): return fig.add_axes([x0 / 1876, 1 - y1 / 1979, (x1 - x0) / 1876, (y1 - y0) / 1979])
    A = ax_(214, 90, 1846, 372); B = ax_(214, 437, 1846, 1213); C = ax_(214, 1280, 1846, 1843)
    for a0 in (A, B, C):
        if a0 is not C:
            for s0, s1 in rainy_spans: a0.axvspan(mdates.date2num(s0), mdates.date2num(s1), color="#eeeeee", lw=0, zorder=0)
        a0.set_xlim(*xlim)
    A.bar(x, n_week, width=w, color=["#505050" if o else "#bdbdbd" for o in ok], align="edge")
    bottom = np.zeros(len(x)); bottom2 = np.zeros(len(x))
    for v in order:
        B.bar(x, np.nan_to_num(pct[v]), width=w, bottom=bottom, color=VCOL[v], align="edge", label=v, lw=0); bottom += np.nan_to_num(pct[v])
        C.bar(x, np.nan_to_num(share[v]), width=w, bottom=bottom2, color=VCOL[v], align="edge", lw=0); bottom2 += np.nan_to_num(share[v])
    C.set_ylim(0, 100); A.set_ylabel("Participants\nsampled (n)", fontsize=8.4); B.set_ylabel("Virus-positive participants\nin the week (%, stacked)", fontsize=8.4)
    C.set_ylabel("Share of the week's\ndetections (%)", fontsize=8.4)
    import pandas as pd
    tk = [d0 for d0 in pd.date_range("2022-01-01", "2025-02-01", freq="QS-JAN")]
    tk = [d0 for d0 in pd.date_range("2022-01-01", "2025-02-01", freq="3MS")]
    for a0 in (A, B, C):
        a0.set_xticks(mdates.date2num(tk)); a0.tick_params(labelsize=8.2, labelbottom=(a0 is C))
    C.set_xticklabels([f"{d0.strftime('%b')}\n{d0.year}" for d0 in tk], fontsize=8.2)
    A.set_ylim(0, None)
    h, l = B.get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.53, 1.0), ncol=5, frameon=False, fontsize=8.4, handlelength=0.9, columnspacing=1.6)
    for yy, t_ in ((62, "A."), (397, "B."), (1243, "C.")):
        fig.text(52 / 1876, 1 - yy / 1979, t_, fontsize=12, fontweight="bold", va="center")
    _save(fig, path)
