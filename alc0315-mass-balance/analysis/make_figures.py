"""Figures for the manuscript, generated from results.json."""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "..", "results.json")))
OUTD = os.path.join(HERE, "..", "..", "figures"); os.makedirs(OUTD, exist_ok=True)
COL = {"R1": "#7F7F7F", "R2": "#0072B2", "R3": "#009E73", "R4": "#E69F00", "R5": "#CC79A7"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.7, "xtick.major.width": 0.7, "ytick.major.width": 0.7, "legend.frameon": False,
                     "figure.dpi": 150, "savefig.bbox": "tight"})
K = ["R1", "R2", "R3", "R4", "R5"]
def save(fig, name): fig.savefig(os.path.join(OUTD, name + ".pdf")); fig.savefig(os.path.join(OUTD, name + ".png"), dpi=200); plt.close(fig)

# ---- Fig 1: step library and routes
fig, ax = plt.subplots(figsize=(7.0, 3.1)); ax.set_xlim(0, 10); ax.set_ylim(0, 6); ax.axis("off")
cols = {"Esterification": 1.3, "Oxidation": 4.2, "Amination": 7.1}
lib = {"Esterification": [("E1", "Steglich\n(DCC/DMAP, CH$_2$Cl$_2$)"), ("E2", "Acid chloride +\nacylation (flow, 2-MeTHF)")],
       "Oxidation": [("O1", "PCC\n(CH$_2$Cl$_2$)"), ("O2", "Anelli, flow\n(2-MeTHF/H$_2$O)"), ("O3", "TEMPO/bleach\n(CH$_2$Cl$_2$)")],
       "Amination": [("A1", "STAB-H\n(CH$_2$Cl$_2$)"), ("A2", "TMATAB-H, flow\n(MeOH/NMP)"), ("A3", "Tripropionyloxy-BH\n+ desilylation")]}
pos = {}
for name, x in cols.items():
    ax.text(x + 0.9, 5.65, name, ha="center", fontsize=9, fontweight="bold")
    n = len(lib[name]); ys = np.linspace(4.7, 1.7, 3) if n == 3 else np.array([4.2, 2.2])
    for (k, lab), y in zip(lib[name], ys):
        ax.add_patch(FancyBboxPatch((x - 0.25, y - 0.38), 2.3, 0.76, boxstyle="round,pad=0.02,rounding_size=0.12", fc="#F2F4F7", ec="#9AA5B1", lw=0.7))
        ax.text(x - 0.17, y, k, fontsize=8, fontweight="bold", va="center"); ax.text(x + 1.1, y, lab, fontsize=6.3, ha="center", va="center")
        pos[k] = (x + 0.9, y)
# R3 row
ax.add_patch(FancyBboxPatch((0.75, 0.15), 8.4, 0.6, boxstyle="round,pad=0.02,rounding_size=0.12", fc="#F2F4F7", ec="#9AA5B1", lw=0.7))
ax.text(0.9, 0.45, "B", fontsize=8, fontweight="bold", va="center")
ax.text(4.95, 0.45, "Alkylation with 1,6-dibromohexane (DMF)  →  double N-alkylation (DMF)", fontsize=6.8, ha="center", va="center")
def path(keys, c, dy):
    xy = [pos[k] for k in keys]
    for (x0, y0), (x1, y1) in zip(xy[:-1], xy[1:]):
        ax.annotate("", xy=(x1 - 1.15, y1 + dy), xytext=(x0 + 1.15, y0 + dy), arrowprops=dict(arrowstyle="-|>", color=c, lw=1.6, shrinkA=1, shrinkB=1))
for keys, k, dy in ((["E1", "O1", "A1"], "R1", 0.20), (["E1", "O3", "A3"], "R2", 0.0), (["E2", "O2", "A2"], "R4", -0.20)):
    path(keys, COL[k], dy)
ax.text(9.55, 4.2, "R1", color=COL["R1"], fontweight="bold", fontsize=8); ax.text(9.55, 3.95, "R2", color=COL["R2"], fontweight="bold", fontsize=8)
ax.text(9.55, 3.7, "R4", color=COL["R4"], fontweight="bold", fontsize=8); ax.text(9.55, 0.45, "R3", color=COL["R3"], fontweight="bold", fontsize=8)
ax.text(5.0, 6.0, "Step library: routes share the intermediates monoester 3 and aldehyde 4", ha="center", fontsize=8, style="italic")
save(fig, "fig1_step_library")

# ---- Fig 2: PMI composition and yield vs PMI
fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 3.0), gridspec_kw={"width_ratios": [1.25, 1]})
haz_col = {"Hazardous": "#B2182B", "Problematic": "#EF8A62", "Recommended": "#67A9CF", "Unclassified": "#FFFFFF"}
for i, k in enumerate(K):
    left = 0
    a.barh(i, R["ref"][k]["reag"], color="#BBBBBB", edgecolor="white", lw=0.5, label="Reagents" if i == 0 else None); left = R["ref"][k]["reag"]
    for cl in ("Hazardous", "Problematic", "Recommended", "Unclassified"):
        v = R["hazard"][k][cl]
        if v > 0:
            a.barh(i, v, left=left, color=haz_col[cl], edgecolor="#666666" if cl == "Unclassified" else "white", hatch="////" if cl == "Unclassified" else None, lw=0.5); left += v
    a.text(left + 5, i, f"{R['ref'][k]['PMI']:.0f}", va="center", fontsize=8, fontweight="bold")
a.set_yticks(range(5)); a.set_yticklabels(K); a.invert_yaxis(); a.set_xlabel("Estimated PMI (kg kg$^{-1}$)"); a.set_xlim(0, 380)
from matplotlib.patches import Patch
a.legend([Patch(color="#BBBBBB"), Patch(color=haz_col["Hazardous"]), Patch(color=haz_col["Problematic"]), Patch(color=haz_col["Recommended"]), Patch(facecolor="white", edgecolor="#666666", hatch="////")], ["Reagents", "Solvent: hazardous", "Solvent: problematic", "Solvent: recommended", "Solvent: not in CHEM21"], fontsize=6.8, loc="lower right")
a.text(-0.2, 1.04, "a", transform=a.transAxes, fontsize=11, fontweight="bold")
for k in K:
    b.scatter(R["ref"][k]["yield_"], R["ref"][k]["PMI"], s=55, color=COL[k], zorder=3); b.text(R["ref"][k]["yield_"] + 1.2, R["ref"][k]["PMI"] * 1.08, k, color=COL[k], fontweight="bold", fontsize=8)
b.set_yscale("log"); b.set_xlabel("Overall yield (%)"); b.set_ylabel("Estimated PMI (kg kg$^{-1}$)"); b.set_xlim(5, 60); b.set_ylim(20, 400)
b.text(-0.28, 1.04, "b", transform=b.transAxes, fontsize=11, fontweight="bold")
fig.tight_layout(); save(fig, "fig2_pmi_composition")

# ---- Fig 3: (a) R5 concentration sweep (the only assumed concentrations left); (b) assumption versus primary source for R1, R2
fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 3.0), gridspec_kw={"width_ratios": [1.15, 1]})
C = R["sweep"]["C"]
for k in K: ax.plot(C, R["sweep"][k], color=COL[k], lw=1.8, label=k)
ax.axvline(0.30, color="#999999", lw=0.8, ls=":"); ax.text(0.31, 1.15e3 * 0.7, "0.30 M\nreference", fontsize=6.5, color="#666666", va="top")
c52 = R["crossings_M"]["R5_R2"]
if c52:
    p52 = R["ref"]["R2"]["PMI"]; ax.scatter([c52], [p52], s=26, facecolor="white", edgecolor="k", zorder=4, lw=1.0)
    ax.annotate(f"R5 = R2\n({c52:.2f} M)", (c52, p52), (0.07, 40), fontsize=6.5, arrowprops=dict(arrowstyle="-", lw=0.6))
ax.set_yscale("log"); ax.set_xscale("log"); ax.set_xlabel("Assumed concentration (M); R5 steps 1-2 only"); ax.set_ylabel("Estimated PMI (kg kg$^{-1}$)")
ax.set_xticks([0.05, 0.1, 0.3, 1.0]); ax.set_xticklabels(["0.05", "0.1", "0.3", "1"]); ax.set_ylim(8, 1500); ax.legend(ncol=5, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, 1.12))
ax.text(-0.25, 1.04, "a", transform=ax.transAxes, fontsize=11, fontweight="bold")
for i, k in enumerate(["R1", "R2"]):
    old, new = R["v2_ref"][k], R["ref"][k]["PMI"]
    bx.plot([old, new], [i, i], color=COL[k], lw=1.6); bx.scatter([old], [i], s=40, facecolor="white", edgecolor=COL[k], zorder=3, lw=1.4); bx.scatter([new], [i], s=40, color=COL[k], zorder=3)
    bx.text(max(old, new) + 12, i, f"{old:.0f} to {new:.0f}", va="center", fontsize=7)
bx.set_yticks([0, 1]); bx.set_yticklabels(["R1", "R2"]); bx.set_ylim(-0.7, 1.7); bx.set_xlim(0, 480); bx.set_xlabel("PMI (kg kg$^{-1}$)")
bx.scatter([], [], s=40, facecolor="white", edgecolor="k", label="0.30 M assumed"); bx.scatter([], [], s=40, color="k", label="primary-source volumes"); bx.legend(fontsize=6.5, loc="lower right")
bx.text(-0.25, 1.04, "b", transform=bx.transAxes, fontsize=11, fontweight="bold")
fig.tight_layout(); save(fig, "fig3_concentration")

# ---- Fig 4: Monte Carlo
fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 3.0), gridspec_kw={"width_ratios": [1.2, 1]})
data = [np.log10(R["mc_samples"][k]) for k in K]
vp = a.violinplot(data, showextrema=False, widths=0.8)
for body, k in zip(vp["bodies"], K): body.set_facecolor(COL[k]); body.set_alpha(0.75); body.set_edgecolor("none")
for i, k in enumerate(K, 1):
    a.plot([i, i], [np.log10(R["mc"]["p5"][k]), np.log10(R["mc"]["p95"][k])], color="k", lw=1.0); a.scatter([i], [np.log10(R["mc"]["median"][k])], color="white", edgecolor="k", s=18, zorder=3)
a.set_xticks(range(1, 6)); a.set_xticklabels(K); a.set_yticks([1, 1.5, 2, 2.5, 3]); a.set_yticklabels(["10", "32", "100", "316", "1000"]); a.set_ylabel("PMI (kg kg$^{-1}$)")
a.text(-0.2, 1.04, "a", transform=a.transAxes, fontsize=11, fontweight="bold")
rm = R["mc"]["rank_matrix"]; bottom = np.zeros(5); shades = ["#1B7837", "#A6DBA0", "#F0F0F0", "#E7D4E8", "#762A83"]
for j, lab in enumerate(["1st", "2nd", "3rd", "4th", "5th"]):
    vals = np.array([rm[k][j] for k in K]) * 100
    b.bar(range(5), vals, bottom=bottom, color=shades[j], edgecolor="white", lw=0.5, label=lab); bottom += vals
b.set_xticks(range(5)); b.set_xticklabels(K); b.set_ylabel("Share of 10,000 runs (%)"); b.legend(ncol=5, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, 1.12))
b.text(-0.25, 1.04, "b", transform=b.transAxes, fontsize=11, fontweight="bold")
fig.tight_layout(); save(fig, "fig4_montecarlo")

# ---- Fig 5: R4 break-even
fig, ax = plt.subplots(figsize=(3.6, 3.0))
cur = np.array(R["R4_curve"]); ax.plot(cur[:, 0], cur[:, 1], color=COL["R4"], lw=2)
ax.axhline(R["ref"]["R3"]["PMI"], color=COL["R3"], lw=1.2, ls="--"); ax.axhline(R["ref"]["R2"]["PMI"], color=COL["R2"], lw=1.2, ls="--")
ax.text(97, R["ref"]["R3"]["PMI"] * 1.07, "R3", color=COL["R3"], ha="right", fontsize=7.5); ax.text(97, R["ref"]["R2"]["PMI"] * 1.04, "R2", color=COL["R2"], ha="right", fontsize=7.5)
ax.scatter([R["ref"]["R4"]["yield_"]], [R["ref"]["R4"]["PMI"]], color=COL["R4"], s=40, zorder=4, edgecolor="k", lw=0.6); ax.text(R["ref"]["R4"]["yield_"] + 2, R["ref"]["R4"]["PMI"] + 6, "R4 as reported", fontsize=7)
be = R["breakeven"]["to_match_R3"]; ax.scatter([be[1]], [be[0]], s=34, facecolor="white", edgecolor="k", zorder=4); ax.annotate(f"matches R3 at {be[1]:.0f}%", (be[1], be[0]), (58, 85), fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.6))
ax.set_xlabel("R4 overall yield (all steps scaled equally, %)"); ax.set_ylabel("R4 estimated PMI (kg kg$^{-1}$)"); ax.set_xlim(15, 100); ax.set_ylim(0, 130)
save(fig, "fig5_breakeven")

# ---- Fig 6: route space
fig, ax = plt.subplots(figsize=(7.0, 4.2))
H = R["hybrids"]; mh = R["mc_hybrid"]
labels = {"E1": "Steglich", "E2": "acid chloride", "O1": "PCC", "O2": "flow Anelli", "O3": "TEMPO/bleach", "A1": "STAB-H", "A2": "flow amination", "A3": "Saadati amination"}
for i, h in enumerate(H):
    key = "+".join(h["combo"]); lo, hi = mh["p5"][key], mh["p95"][key]
    pub = h["published"]; color = COL[pub] if pub else "#D55E00"
    ax.barh(i, h["PMI"], color=color if pub else "#F4B183", edgecolor=color, lw=0.9, hatch=None if pub else "////", height=0.72)
    ax.plot([lo, hi], [i, i], color="k", lw=0.9); ax.plot([lo, lo], [i - 0.18, i + 0.18], color="k", lw=0.9); ax.plot([hi, hi], [i - 0.18, i + 0.18], color="k", lw=0.9)
    name = (pub + " (published)") if pub else " + ".join(labels[c] for c in h["combo"])
    if h["combo"] == ["B1", "B2"]: name = "R3 (published)"
    ax.text(-8, i, name, ha="right", va="center", fontsize=6.6)
ax.set_yticks([]); ax.invert_yaxis(); ax.set_xlim(0, 560); ax.set_xlabel("Estimated PMI (kg kg$^{-1}$); whiskers: 5–95% of 10,000 runs")
ax.spines["left"].set_visible(False)
ax.text(0.98, 0.5, "Solid: published routes\nHatched: recombinations not published", transform=ax.transAxes, ha="right", fontsize=7)
fig.subplots_adjust(left=0.33); save(fig, "fig6_route_space")

# ---- Fig 7: boundary (purification) and solvent recovery
fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 3.0))
pc = R["purif_curves"]
a.axvspan(120, 800, color="#EEEEEE", zorder=0); a.text(150, 11000 * 0.55, "typical flash\nchromatography", fontsize=6.5, color="#666666")
for k in K: a.plot(pc["c"], pc[k], color=COL[k], lw=1.8, label=k)
a.set_yscale("log"); a.set_xlabel("c: kg silica + eluent per kg crude loaded"); a.set_ylabel("Total PMI incl. purification (kg kg$^{-1}$)"); a.set_ylim(20, 12000); a.set_xlim(0, 800)
a.legend(ncol=5, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, 1.12)); a.text(-0.25, 1.04, "a", transform=a.transAxes, fontsize=11, fontweight="bold")
rr = np.array(R["recovery"]["r"]) * 100
for k in K: b.plot(rr, R["recovery"][k], color=COL[k], lw=1.8)
b.set_yscale("log"); b.set_xlabel("Solvent recovery (%)"); b.set_ylabel("PMI (kg kg$^{-1}$)"); b.set_ylim(8, 400)
b.text(-0.25, 1.04, "b", transform=b.transAxes, fontsize=11, fontweight="bold")
fig.tight_layout(); save(fig, "fig7_boundary_recovery")
print("figures written to", OUTD)

# ---- Fig 10: reactor occupancy
fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.9))
ST = R["sty"]; ks = ["R1", "R2", "R3", "R5", "R4"]
occ = [ST[k]["occupancy_Lh_per_kg"] for k in ks]
a.barh(range(5), occ, color=[COL[k] for k in ks]); a.set_xscale("log"); a.set_yticks(range(5)); a.set_yticklabels(ks); a.invert_yaxis()
for i, v in enumerate(occ): a.text(v * 1.15, i, f"{v:,.0f}" if v > 50 else f"{v:.0f}", va="center", fontsize=7)
a.set_xlabel("Reactor occupancy (L h per kg product)"); a.set_xlim(3, 4e4); a.text(-0.3, 1.04, "a", transform=a.transAxes, fontsize=11, fontweight="bold")
vol = [ST[k]["reactor_L_for_1_t_per_yr"] for k in ks]
b.barh(range(5), vol, color=[COL[k] for k in ks]); b.set_xscale("log"); b.set_yticks(range(5)); b.set_yticklabels(ks); b.invert_yaxis()
for i, v in enumerate(vol): b.text(v * 1.15, i, f"{v:,.0f}" if v > 10 else f"{v:.1f}", va="center", fontsize=7)
b.set_xlabel("Reactor volume for 1 t per year, 8000 h (L)"); b.set_xlim(0.5, 5e3); b.text(-0.3, 1.04, "b", transform=b.transAxes, fontsize=11, fontweight="bold")
fig.tight_layout(); save(fig, "fig10_occupancy")
