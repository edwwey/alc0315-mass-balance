"""One-at-a-time (tornado) sensitivity and reaction schemes for the manuscript."""
import os, sys, json, copy
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "src"))
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import metrics as m
OUT = os.path.join(HERE, "..", "..", "figures")
COL = {"R1": "#7F7F7F", "R2": "#0072B2", "R3": "#009E73", "R4": "#E69F00", "R5": "#CC79A7"}
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "savefig.bbox": "tight"})

def yld_key(st): return "yield" if st.get("yield") is not None else "yield_assumed"
def cases(rk):
    base = m.ROUTES[rk]; out = []
    for i, st in enumerate(base["steps"]):
        k = yld_key(st); y = st[k]; stat = st.get("yield_status", "")
        lo, hi = (y * 0.9, min(1.0, y * 1.1))
        out.append((f"Step {i+1} yield", ("yield", i, k), lo, hi, y))
        for j, r in enumerate(st["reagents"]):
            if r["name"] in m.INTERMEDIATES and False: continue
            f = 0.2 if "assumed" in r["status"] else 0.1
            lo2 = max(r["equiv"] * (1 - f), r.get("theoretical_equiv", 0.0) if r["name"] in ("aldehyde_4", "ester_bromide_7") else 0)
            out.append((f"Step {i+1} {r['name'].replace('_',' ')} equiv.", ("eq", i, j), lo2, r["equiv"] * (1 + f), r["equiv"]))
        for j, s in enumerate(st.get("solvents", [])):
            if s["mode"] == "concentration" and str(s.get("status","")).startswith("assumed"):
                out.append((f"Step {i+1} concentration (M)", ("c", i, j), 0.1, 1.0, s["concentration_M"]))
            elif s["mode"] == "volume" and s["solvent"] != "water":
                f_ = 0.5 if str(s.get("status","")).startswith("assumed") else 0.15
                out.append((f"Step {i+1} {s['solvent']} volume", ("v", i, j), s["L_per_mol"] * (1 - f_), s["L_per_mol"] * (1 + f_), s["L_per_mol"]))
    return out
def run(rk, kind, val):
    d = copy.deepcopy(m.ROUTES); st = d[rk]["steps"][kind[1]]
    if kind[0] == "yield": st[kind[2]] = val
    elif kind[0] == "eq": st["reagents"][kind[2]]["equiv"] = val
    elif kind[0] == "c": st["solvents"][kind[2]]["concentration_M"] = val
    elif kind[0] == "v": st["solvents"][kind[2]]["L_per_mol"] = val
    return m.route_mass_balance(rk, route_data=d)["PMI"]
fig, axs = plt.subplots(3, 2, figsize=(7.2, 7.6)); res = {}
axs.flat[5].axis("off")
for ax, rk in zip(axs.flat, ["R1", "R2", "R3", "R4", "R5"]):
    base = m.route_mass_balance(rk)["PMI"]; rows = []
    for lab, kind, lo, hi, _ in cases(rk):
        a, b = run(rk, kind, lo), run(rk, kind, hi); rows.append((lab, a, b, abs(a - b)))
    rows.sort(key=lambda r: -r[3]); res[rk] = [(r[0], r[1], r[2]) for r in rows[:6]]; top = rows[:6][::-1]
    for i, (lab, a, b, _) in enumerate(top):
        ax.barh(i, a - base, left=base, color=COL[rk], alpha=0.55, height=0.6); ax.barh(i, b - base, left=base, color=COL[rk], height=0.6)
    ax.axvline(base, color="k", lw=0.8); ax.set_yticks(range(len(top))); ax.set_yticklabels([r[0] for r in top], fontsize=6.4)
    ax.set_title(f"{rk}: PMI {base:.0f}", fontsize=8.5, color=COL[rk], loc="left", fontweight="bold"); ax.set_xlabel("PMI (kg kg$^{-1}$)")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig8_tornado.pdf")); fig.savefig(os.path.join(OUT, "fig8_tornado.png"), dpi=200)
json.dump(res, open(os.path.join(HERE, "..", "tornado.json"), "w"), indent=1)
for rk in res: print(rk, [(a, round(b), round(c)) for a, b, c in res[rk][:3]])

# ---------------- reaction schemes ----------------
from rdkit import Chem
from rdkit.Chem import Draw
S = dict(acid="CCCCCCCCC(CCCCCC)C(=O)O", mono="CCCCCCCCC(CCCCCC)C(=O)OCCCCCCO", ald="CCCCCCCCC(CCCCCC)C(=O)OCCCCCC=O",
         br="CCCCCCCCC(CCCCCC)C(=O)OCCCCCCBr", amine="NCCCCO", alc="CCCCCCCCC(CCCCCC)C(=O)OCCCCCCN(CCCCO)CCCCCCOC(=O)C(CCCCCC)CCCCCCCC")
def img(k, w=300, h=150): return Draw.MolToImage(Chem.MolFromSmiles(S[k]), size=(w, h))
def row(ax, y, items, color):
    # items: list of ('mol', key) / ('arrow', text_above, text_below)
    x = 0.0; xs = []
    for it in items:
        if it[0] == "mol":
            ax.imshow(img(it[1]), extent=(x, x + 2.3, y - 0.55, y + 0.55), aspect="auto", zorder=1); x += 2.3
        else:
            ax.annotate("", xy=(x + 2.75, y), xytext=(x + 0.15, y), arrowprops=dict(arrowstyle="-|>", lw=1.3, color=color))
            ax.text(x + 1.45, y + 0.1, it[1], ha="center", va="bottom", fontsize=5.0); ax.text(x + 1.45, y - 0.1, it[2], ha="center", va="top", fontsize=5.0, color="#444444"); x += 2.9
fig, ax = plt.subplots(figsize=(8.4, 8.4)); ax.set_xlim(-0.3, 19.6); ax.set_ylim(-0.6, 9.8); ax.axis("off")
Y = {"R1": 8.6, "R2": 6.9, "R3": 5.2, "R4": 3.5, "R5": 1.8}
row(ax, Y["R1"], [("mol", "acid"), ("arrow", "HO(CH$_2$)$_6$OH, DCC, DMAP", "CH$_2$Cl$_2$, ~100%"), ("mol", "mono"), ("arrow", "PCC, CH$_2$Cl$_2$", "88%$^{a}$"), ("mol", "ald"), ("arrow", "4-aminobutanol, STAB-H", "AcOH; 15%"), ("mol", "alc")], COL["R1"])
row(ax, Y["R2"], [("mol", "acid"), ("arrow", "HO(CH$_2$)$_6$OH, DCC, DMAP", "CH$_2$Cl$_2$, ~100%"), ("mol", "mono"), ("arrow", "TEMPO, NaOCl, NaHCO$_3$", "90%"), ("mol", "ald"), ("arrow", "TBDPS amine, NaBH(OCOEt)$_3$", "then HF-py; 35%"), ("mol", "alc")], COL["R2"])
row(ax, Y["R3"], [("mol", "acid"), ("arrow", "Br(CH$_2$)$_6$Br (4 eq), K$_2$CO$_3$", "DMF, 85%"), ("mol", "br"), ("arrow", "4-aminobutanol, K$_2$CO$_3$", "DMF, 56%"), ("mol", "alc")], COL["R3"])
row(ax, Y["R4"], [("mol", "acid"), ("arrow", "SOCl$_2$; HO(CH$_2$)$_6$OH", "2-MeTHF, flow, 91%"), ("mol", "mono"), ("arrow", "TEMPO, NaOCl, KBr", "2-MeTHF/H$_2$O, flow, 70%"), ("mol", "ald"), ("arrow", "4-aminobutanol, TMATAB-H", "MeOH/NMP, flow, 31%"), ("mol", "alc")], COL["R4"])
for k, lab in (("R5", "R5 bisulfite adduct (Atwood)"), ("R1", "R1 batch, original"), ("R2", "R2 batch, improved"), ("R3", "R3 batch, alkylation"), ("R4", "R4 telescoped flow")):
    ax.text(0, Y[k] + 0.75, lab, fontsize=8.5, fontweight="bold", color=COL[k])
row(ax, Y["R5"], [("mol", "acid"), ("arrow", "HO(CH$_2$)$_6$OH, EDC, DMAP", "CH$_2$Cl$_2$, 94%"), ("mol", "mono"), ("arrow", "PIDA, TEMPO; Na$_2$S$_2$O$_5$", "adduct 90%"), ("mol", "ald"), ("arrow", "4-aminobutanol, NaBH(OAc)$_3$", "2-MeTHF; 64%"), ("mol", "alc")], COL["R5"])
ax.text(0, 0.35, "Yield bases: final steps of R1-R3 on the arm intermediate (aldehyde or bromide); R4 on the aldehyde; R5 (64%) on the amine (basis not stated by the authors).\nThe monoester and aldehyde are internal intermediates. R4 step-1 yield is calculated (0.64 over three steps / 0.70); $^{a}$R1 oxidation: 24 g aldehyde from 19.8 g acid over two steps (patent); Wolf lists 73-80%.\nR5: the aldehyde is drawn; it is isolated as its bisulfite adduct.", fontsize=6.2, va="top")
fig.savefig(os.path.join(OUT, "fig9_schemes.pdf")); fig.savefig(os.path.join(OUT, "fig9_schemes.png"), dpi=220)
