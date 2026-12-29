"""Additional figures, not in the paper: where methods stop working (fig_transfer) and why they fail (fig_failure_modes).
The plotted values are also written to output/tables/transfer_failure_values.json."""
import json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent; D = HERE / "data"; O = HERE / "output" / "paper_figures"; T = HERE / "output" / "tables"
O.mkdir(parents=True, exist_ok=True); T.mkdir(parents=True, exist_ok=True)
LEAD = ["maskgxt", "uflowcsp", "crystalflow", "crystalite", "omatg", "uni3dar", "equicsp", "mattergen", "diffcsp"]
OLD = ["cond-cdvae", "gemsdiff", "tgdmat", "cdvae", "symmcd", "crystalgrw", "crystalformer"]
NAMES = {"tcspv3": "TCSPv3", "maskgxt": "MaskGXT", "crystalflow": "CrystalFlow", "crystalite": "Crystalite", "uflowcsp": "uFlowCSP",
         "omatg": "OMatG", "uni3dar": "Uni-3DAR", "equicsp": "EquiCSP", "mattergen": "MatterGen", "diffcsp": "DiffCSP",
         "crystalgrw": "CrystalGRW", "crystalformer": "CrystalFormer", "cdvae": "CDVAE", "gemsdiff": "GemsDiff", "tgdmat": "TGDMat",
         "symmcd": "SymmCD", "cond-cdvae": "cond-CDVAE"}
C_GEN, C_TEMPLATE = "#E69F00", "#5B6770"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans", "pdf.fonttype": 42})

md = pd.read_csv(HERE.parent / "testsets/T180/metadata.csv").set_index("material_id"); ids = sorted(md.index)
ranks = pd.read_csv(D / "t180_topk_sg_per_case_all.csv"); raw = pd.read_csv(D / "raw_top1_cascade.csv")
t800 = pd.read_csv(D / "t800_first_match_rank.csv").set_index("material_id")
ehull = md.dft_e_above_hull * 1e3                                    # meV per atom
top1_180 = {a: set(ranks[(ranks.algorithm == a) & (ranks.sm_rank == 1)].material_id) for a in LEAD + ["tcspv3"]}
top1_all = {a: top1_180[a] | set(t800.index[t800[a] == 1]) for a in top1_180}
sizes = pd.concat([md.primitive_nsites, t800.primitive_nsites[~t800.index.isin(md.index)]])
values = {}


def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * p, 100 * (c - h), 100 * (c + h)


def panel(ax, letter, x, y): ax.text(x, y, letter, transform=ax.transAxes, fontweight="bold", fontsize=10)
def grid(ax): ax.grid(axis="y", color="#e6e6e6", lw=.6); ax.set_axisbelow(True)


# ---------------------------------------------------------------- fig_transfer
fig = plt.figure(figsize=(7.2, 5.0))
gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], width_ratios=[.72, 1], hspace=.52, wspace=.28)
ax = fig.add_subplot(gs[0, :])
bins = [(1, 4), (5, 8), (9, 12), (13, 16), (17, 20), (21, 24), (25, 28), (29, 32), (33, 40), (41, 52)]
groups = [set(sizes[(sizes >= a) & (sizes <= b)].index) for a, b in bins]; x = np.arange(len(bins))
ax.axvspan(4.5, len(bins) - .4, color="#D55E00", alpha=.09, lw=0); ax.axvline(4.5, color="#D55E00", lw=1, ls="--")
ax.text(4.6, 96, "beyond the 20-atom limit of MP-20", color="#A34700", fontsize=7.5, va="center")
rate = {a: [100 * len(top1_all[a] & s) / len(s) for s in groups] for a in top1_all}
for a in LEAD: ax.plot(x, rate[a], color=C_GEN, lw=.8, alpha=.45, zorder=2)
mean = np.mean([rate[a] for a in LEAD], 0)
ax.plot(x, mean, "-o", color=C_GEN, lw=2.2, ms=4.5, zorder=4, label="Nine leading generators\n(mean; thin lines, each method)")
ax.plot(x, rate["tcspv3"], "--s", color=C_TEMPLATE, lw=1.4, ms=3.5, zorder=3, label="Template baseline")
ax.set_xticks(x); ax.set_xticklabels([f"{a}–{b}\n(n={len(s)})" for (a, b), s in zip(bins, groups)], fontsize=7)
ax.set_xlim(-.4, len(bins) - .6 + .2); ax.set_ylim(0, 100); ax.set_ylabel("Top-1 match rate (%)"); ax.set_xlabel("Atoms in the primitive cell (T180 and T800)")
ax.legend(frameon=False, fontsize=7, loc="center right", bbox_to_anchor=(1.0, .33), handlelength=1.6); grid(ax); panel(ax, "a", -.075, 1.03)
values["size"] = {f"{a}-{b}": dict(n=len(s), lead_mean=round(float(mean[i]), 1), lead_max=round(max(rate[q][i] for q in LEAD), 1), template=round(rate["tcspv3"][i], 1))
                  for i, ((a, b), s) in enumerate(zip(bins, groups))}

mp20 = json.loads((D / "mp20_prototype_counts.json").read_text())
proto = [("yes", {i for i in ids if mp20[i]["n_same_sg"] > 0}), ("no", {i for i in ids if mp20[i]["n_same_sg"] == 0})]
hull = [("on hull", set(ehull[ehull <= 1e-3].index)), ("0–25", set(ehull[(ehull > 1e-3) & (ehull <= 25)].index)),
        ("25–50", set(ehull[(ehull > 25) & (ehull <= 50)].index)), ("50–100", set(ehull[ehull > 50].index))]
for ax, G, xlabel, letter in ((fig.add_subplot(gs[1, 0]), proto, "Same prototype in MP-20 training data (T180)", "b"),
                              (fig.add_subplot(gs[1, 1]), hull, "Reference energy above hull (meV per atom, T180)", "c")):
    for k, (algs, color, key) in enumerate(((LEAD, C_GEN, "gen"), (["tcspv3"], C_TEMPLATE, "tmp"))):
        w = [wilson(sum(len(top1_180[a] & s) for a in algs), len(algs) * len(s)) for _, s in G]; p = np.array(w); xx = np.arange(len(G)) + (k - .5) * .38
        ax.bar(xx, p[:, 0], .36, color=color, alpha=.95 if k == 0 else .75)
        ax.errorbar(xx, p[:, 0], yerr=[p[:, 0] - p[:, 1], p[:, 2] - p[:, 0]], fmt="none", ecolor="#333", lw=.8, capsize=1.6)
        values[letter + key] = {g: round(float(q[0]), 1) for (g, _), q in zip(G, w)}
    ax.set_xticks(range(len(G))); ax.set_xticklabels([f"{g}\n(n={len(s)})" for g, s in G], fontsize=7); ax.set_ylim(0, 100)
    ax.set_xlabel(xlabel, fontsize=7.4); grid(ax); panel(ax, letter, -.2 if letter == "b" else -.13, 1.05)
    if letter == "b": ax.set_ylabel("Top-1 match rate (%)")
for e in ("pdf", "png"): fig.savefig(O / f"fig_transfer.{e}", dpi=300, bbox_inches="tight")

# ---------------------------------------------------------------- fig_failure_modes
MODES = [("F0 matched as generated", ["F0"], "#0072B2"), ("F1–F3 fixed by symmetrizing, rescaling or relaxing", ["F1", "F2", "F3a", "F3b"], "#56B4E9"),
         ("F8 relaxes below the reference", ["F8"], "#009E73"), ("F4–F5 right symmetry, wrong structure", ["F4", "F5"], "#E69F00"),
         ("F6–F7 right crystal system or coordination", ["F6", "F7"], "#CC79A7"), ("F9 wrong local chemistry", ["F9"], "#D55E00"), ("no valid candidate", ["none"], "#c4c4bd")]


def share(buckets, n):
    """Percentage of n targets in each group of modes; targets without a diagnosis go to the last group."""
    b = buckets.fillna("none"); c = [b.isin(g).sum() for _, g, _ in MODES]; c[-1] += n - sum(c); return 100 * np.array(c) / n


def bars(ax, rows, labels):
    for i, c in enumerate(rows):
        left = 0
        for (_, _, color), q in zip(MODES, c):
            ax.barh(i, q, .78, left=left, color=color, lw=0)
            if q >= 7: ax.text(left + q / 2, i, f"{q:.0f}", ha="center", va="center", fontsize=5.8, color="white" if color not in ("#c4c4bd", "#56B4E9", "#E69F00") else "#222")
            left += q
    ax.set_yticks(range(len(rows))); ax.set_yticklabels(labels, fontsize=7); ax.invert_yaxis(); ax.set_xlim(0, 100); ax.tick_params(axis="y", length=0)


of = lambda df, a: df[df.algorithm == a].bucket_primary
fig = plt.figure(figsize=(7.2, 5.9)); gs = fig.add_gridspec(1, 2, width_ratios=[1.08, 1], wspace=.36)
ax = fig.add_subplot(gs[0, 0]); algs = LEAD + OLD + ["tcspv3"]; rows = [share(of(raw, a), 180) for a in algs]
bars(ax, rows, [NAMES[a] for a in algs]); ax.set_xlabel("Share of T180 targets (%)"); panel(ax, "a", -.3, 1.015)
ax.axhline(15.5, color="#888", lw=.6); ax.axhline(8.5, color="#888", lw=.6)
values["comp"] = {a: [round(float(q), 1) for q in c] for a, c in zip(algs, rows)}

right = gs[0, 1].subgridspec(3, 1, height_ratios=[1.35, .85, 1.3], hspace=.95)
search = pd.read_csv(D / "t46_search_top1_cascade.csv"); shared = sorted(set(search.material_id) & set(ids))
r, s = raw[raw.material_id.isin(shared)], search[search.material_id.isin(shared)]
rows = [np.mean([share(of(r, a), len(shared)) for a in LEAD], 0)] + [share(of(s, a), len(shared)) for a in ("uspex", "magus", "xtalopt")]
ax = fig.add_subplot(right[0]); bars(ax, rows, ["Nine leading\ngenerators", "USPEX", "MAGUS", "XtalOpt"])
ax.set_xlabel(f"Share of the {len(shared)} targets in both T46 and T180 (%)", fontsize=7.2); panel(ax, "b", -.32, 1.07)
values["search33"] = [[round(float(q), 1) for q in c] for c in rows]

d = pd.read_csv(D / "t800_sample_top1_cascade.csv"); big = d.stratum != "le20"
rows = [share(d[m].bucket_primary, m.sum()) for m in (~big, big)]
ax = fig.add_subplot(right[1]); bars(ax, rows, ["≤ 20 atoms", "> 20 atoms"]); ax.set_xlabel("Share of outcomes on sampled T800 targets (%)", fontsize=7.2); panel(ax, "c", -.32, 1.12)
values["t800"] = [[round(float(q), 1) for q in c] for c in rows]

ax = fig.add_subplot(right[2]); g = raw[raw.algorithm.isin(LEAD) & raw.bucket_primary.notna()]; g = g[g.bucket_primary != "F0"]; e = g.material_id.map(ehull)
hull = [(-1, 1e-3, "on hull"), (1e-3, 10, "0–10"), (10, 25, "10–25"), (25, 50, "25–50"), (50, 101, "50–100")]; Y = []
for lo, hi, _ in hull:
    q = g[(e > lo) & (e <= hi)]; Y.append((100 * (q.bucket_primary == "F8").mean(), len(q), q.material_id.nunique(), int(((ehull > lo) & (ehull <= hi)).sum())))
ax.set_xlim(-.45, 4.45); ax.plot(range(5), [y[0] for y in Y], "-o", color="#009E73", lw=1.8, ms=4.5)
for i, y in enumerate(Y): ax.text(i, y[0] + 6, f"{y[0]:.0f}%", ha="center", fontsize=6.8)
ax.set_xticks(range(5)); ax.set_xticklabels([f"{b[2]}\n(n={y[3]})" for b, y in zip(hull, Y)], fontsize=6.6); ax.set_ylim(0, 100)
ax.set_ylabel("Failures that relax\nbelow reference (%)", fontsize=7); ax.set_xlabel("Reference energy above hull (meV per atom)", fontsize=7.2); grid(ax); panel(ax, "d", -.32, 1.08)
values["f8hull"] = Y
fig.legend([plt.Rectangle((0, 0), 1, 1, color=c) for _, _, c in MODES], [a for a, _, _ in MODES], loc="lower center", ncol=2, frameon=False, fontsize=6.8, bbox_to_anchor=(.47, -.105), handlelength=1.1)
for ext in ("pdf", "png"): fig.savefig(O / f"fig_failure_modes.{ext}", dpi=300, bbox_inches="tight")
(T / "transfer_failure_values.json").write_text(json.dumps(values, indent=1, default=float))
