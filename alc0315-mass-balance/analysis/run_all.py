"""Runs every analysis reported in the manuscript and writes results.json."""
import sys, os, json, copy, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import metrics as m

KEYS = ["R1", "R2", "R3", "R4", "R5"]
BASE = copy.deepcopy(m.ROUTES)
OUT = {}
MWP = m.MW
# CHEM21 final rankings (Prat et al., Green Chem. 2016, Tables 7-8, read from the author version);
# n-propyl acetate is not in the guide and is kept as "Unclassified".
CLASS = {"CH2Cl2": "Hazardous", "DMF": "Hazardous", "NMP": "Hazardous", "2-MeTHF": "Problematic",
         "THF": "Problematic", "toluene": "Problematic", "heptane": "Problematic", "MeOH": "Recommended",
         "EtOAc": "Recommended", "DMC": "Recommended", "water": "Recommended", "n-PrOAc": "Unclassified",
         "hexane": "Hazardous", "Et2O": "Hazardous", "tBuOMe": "Problematic"}

def mb(k, rd=None, **kw): return m.route_mass_balance(k, route_data=rd, **kw)
V2_REF = {"R1": 263.3, "R2": 116.2, "R1_yield": 11.5, "R2_yield": 29.8}   # v2 values with the 0.30 M assumption, kept for the before/after comparison

# ---------------------------------------------------------------- 1 reference case
ref = {k: mb(k) for k in KEYS}
OUT["ref"] = {k: dict(PMI=r["PMI"], E=r["E_factor"], solv=r["solvent_intensity"], reag=r["reagent_intensity"],
                      yield_=r["overall_yield_percent"], AE=r["AE_star_percent"], RME=r["RME_percent"],
                      n_acid=r["n_acid_mol"], solvent_by=r["solvent_by_type_kg_per_kg"],
                      solv_share=100 * r["solvent_g"] / (r["solvent_g"] + r["reagent_g"])) for k, r in ref.items()}
OUT["R4_variants"] = {"reaction_boundary": ref["R4"]["PMI"], "incl_water": mb("R4", include_water=True)["PMI"]}
rd = copy.deepcopy(BASE)   # gross (upper-bound) R4 solvent volumes
d = BASE["_derived"]
rd["R4"]["steps"][0]["solvents"][0]["L_per_mol"] = d["step1_2MeTHF_L_per_mol_gross"]
rd["R4"]["steps"][2]["solvents"][0]["L_per_mol"] = 1 / 0.2
rd["R4"]["steps"][2]["solvents"][1]["L_per_mol"] = 3 / 0.45
OUT["R4_variants"]["gross_volumes"] = mb("R4", rd)["PMI"]
OUT["R4_variants"]["gross_and_water"] = mb("R4", rd, include_water=True)["PMI"]
OUT["derived"] = d
OUT["v2_ref"] = V2_REF

# ---------------------------------------------------------------- 2 concentration sweep (assumed concentrations only)
cs = [0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5]
OUT["sweep"] = {"C": cs, **{k: [mb(k, concentration_override=c)["PMI"] for c in cs] for k in KEYS}}
def crossing(k1, k2):
    lo, hi = 0.05, 5.0
    f = lambda c: mb(k1, concentration_override=c)["PMI"] - mb(k2, concentration_override=c)["PMI"]
    if f(lo) * f(hi) > 0: return None
    for _ in range(60):
        mid = (lo + hi) / 2
        if f(lo) * f(mid) <= 0: hi = mid
        else: lo = mid
    return (lo + hi) / 2
OUT["crossings_M"] = {"R2_R4": crossing("R2", "R4"), "R2_R3": crossing("R2", "R3"), "R3_R4": crossing("R3", "R4"), "R1_R4": crossing("R1", "R4"), "R1_R3": crossing("R1", "R3"), "R5_R4": crossing("R5", "R4"), "R5_R3": crossing("R5", "R3"), "R5_R2": crossing("R5", "R2")}

# ---------------------------------------------------------------- 3 break-even: scale R4 yields
def r4_scaled(f, target=None):
    rd = copy.deepcopy(BASE)
    for st in rd["R4"]["steps"]:
        st["yield"] = min(1.0, st["yield"] * f)
    r = mb("R4", rd); return r["PMI"], r["overall_yield_percent"]
fmax = 1 / min(s["yield"] for s in BASE["R4"]["steps"])
def solve(target):
    lo, hi = 1.0, 1 / (0.3125 * 0.7 * 0.914)  # generous upper f
    hi = 4.0
    if r4_scaled(hi)[0] > target: return None
    for _ in range(80):
        mid = (lo + hi) / 2
        if r4_scaled(mid)[0] > target: lo = mid
        else: hi = mid
    return r4_scaled(hi)
OUT["breakeven"] = {"R4_at_100": r4_scaled(4.0), "to_match_R3": solve(ref["R3"]["PMI"]), "to_match_R2": solve(ref["R2"]["PMI"]),
                    "R4_ref": r4_scaled(1.0)}
# amination yield alone
def r4_amin(y):
    rd = copy.deepcopy(BASE); rd["R4"]["steps"][2]["yield"] = y; return mb("R4", rd)["PMI"], mb("R4", rd)["overall_yield_percent"]
OUT["breakeven"]["amination_only"] = {"y_ref": 0.3125, "PMI_at_amination_0.6": r4_amin(0.6), "PMI_at_1.0": r4_amin(1.0)}
OUT["R4_curve"] = [(r4_scaled(f)[1], r4_scaled(f)[0]) for f in np.linspace(1, 4, 40)]

# ---------------------------------------------------------------- 4 hazard and recovery
haz = {}
for k in KEYS:
    d_ = {"Hazardous": 0.0, "Problematic": 0.0, "Recommended": 0.0, "Unclassified": 0.0}
    for s, v in ref[k]["solvent_by_type_kg_per_kg"].items(): d_[CLASS[s]] += v
    haz[k] = d_
OUT["hazard"] = haz
rs = [i / 20 for i in range(20)]
OUT["recovery"] = {"r": rs, **{k: [ref[k]["reagent_intensity"] + ref[k]["solvent_intensity"] * (1 - r) for r in rs] for k in KEYS}}
def rec_cross(a, b):
    A, Ba = ref[a], ref[b]
    # reag_a + solv_a*(1-r) = reag_b + solv_b*(1-r)
    dr = Ba["reagent_intensity"] - A["reagent_intensity"]; ds = A["solvent_intensity"] - Ba["solvent_intensity"]
    return None if ds == 0 else 1 - dr / ds
OUT["recovery_cross"] = {"R2_R4": rec_cross("R2", "R4"), "R3_R4": rec_cross("R3", "R4"), "R2_R3": rec_cross("R2", "R3")}
OUT["recovery_at90"] = {k: ref[k]["reagent_intensity"] + 0.1 * ref[k]["solvent_intensity"] for k in KEYS}

# ---------------------------------------------------------------- 5 step library, 19 routes, shared-draw Monte Carlo
LIB = {"E1": BASE["R1"]["steps"][0], "E2": BASE["R4"]["steps"][0],
       "O1": BASE["R1"]["steps"][1], "O2": BASE["R4"]["steps"][1], "O3": BASE["R2"]["steps"][1],
       "A1": BASE["R1"]["steps"][2], "A2": BASE["R4"]["steps"][2], "A3": BASE["R2"]["steps"][2],
       "B1": BASE["R3"]["steps"][0], "B2": BASE["R3"]["steps"][1]}
COMBOS = [c for c in itertools.product(["E1", "E2"], ["O1", "O2", "O3"], ["A1", "A2", "A3"])] + [("B1", "B2")]
PUB = {("E1", "O1", "A1"): "R1", ("E1", "O3", "A3"): "R2", ("E2", "O2", "A2"): "R4", ("B1", "B2"): "R3"}
def route_from(combo, lib): return {"label": "+".join(combo), "steps": [lib[c] for c in combo]}
def run_combo(combo, lib=None, **kw):
    lib = lib or LIB
    return m.route_mass_balance("X", route_data={"X": route_from(combo, lib)}, **kw)
hyb = []
for c in COMBOS:
    r = run_combo(c)
    hyb.append(dict(combo=list(c), published=PUB.get(c), PMI=r["PMI"], yield_=r["overall_yield_percent"], AE=r["AE_star_percent"], RME=r["RME_percent"], solv=r["solvent_intensity"]))
hyb.sort(key=lambda d: d["PMI"]); OUT["hybrids"] = hyb
# check that the published ones reproduce the four routes
OUT["hybrid_check"] = {PUB[c]: run_combo(c)["PMI"] - ref[PUB[c]]["PMI"] for c in PUB}

rng = np.random.default_rng(42)
def perturb(step):
    st = copy.deepcopy(step)
    status = str(st.get("yield_status", ""))
    if st.get("yield") is not None:
        rel = 0.10
        st["yield"] = min(1.0, st["yield"] * rng.uniform(1 - rel, 1 + rel))
    else:
        st["yield_assumed"] = rng.uniform(0.70, 1.00)
    for r in st["reagents"]:
        rel = 0.10 if (r["status"].startswith("reported") or r["status"].startswith("calculated")) else 0.20
        e = r["equiv"] * rng.uniform(1 - rel, 1 + rel)
        if "theoretical_equiv" in r: e = max(e, r["theoretical_equiv"])
        r["equiv"] = e
    for s in st["solvents"]:
        assumed = str(s.get("status", "")).startswith("assumed")
        if s["mode"] == "concentration":
            if assumed: s["concentration_M"] = float(np.exp(rng.uniform(np.log(0.1), np.log(1.0))))
            else: s["concentration_M"] *= rng.uniform(0.90, 1.10)
        else: s["L_per_mol"] *= rng.uniform(0.5, 1.5) if assumed else rng.uniform(0.85, 1.15)
    return st
N = 10000
pm = {c: np.empty(N) for c in COMBOS}
r5 = np.empty(N)
for i in range(N):
    lib = {k: perturb(v) for k, v in LIB.items()}
    for c in COMBOS:
        pm[c][i] = run_combo(c, lib)["PMI"]
    r5[i] = m.route_mass_balance("X", route_data={"X": {"steps": [perturb(st) for st in BASE["R5"]["steps"]]}})["PMI"]
pub_keys = {v: k for k, v in PUB.items()}
A4 = np.vstack([pm[pub_keys[k]] for k in KEYS[:4]] + [r5])
first = A4.argmin(0)
mc = {"N": N, "p_first": {k: float((first == i).mean()) for i, k in enumerate(KEYS)},
      "median": {k: float(np.median(A4[i])) for i, k in enumerate(KEYS)},
      "p5": {k: float(np.percentile(A4[i], 5)) for i, k in enumerate(KEYS)},
      "p95": {k: float(np.percentile(A4[i], 95)) for i, k in enumerate(KEYS)},
      "p_R3_lt_R4": float((A4[2] < A4[3]).mean()), "p_R4_lt_R2": float((A4[3] < A4[1]).mean()),
      "p_R3_lt_R2": float((A4[2] < A4[1]).mean()), "p_R3_lt_R5": float((A4[2] < A4[4]).mean()), "p_R4_lt_R5": float((A4[3] < A4[4]).mean()), "p_R5_lt_R2": float((A4[4] < A4[1]).mean()), "p_R4_lt_R1": float((A4[3] < A4[0]).mean()),
      "p_R2_lt_R1": float((A4[1] < A4[0]).mean()),
      "rank_matrix": {k: [float((np.argsort(np.argsort(A4, axis=0), axis=0)[i] == j).mean()) for j in range(5)] for i, k in enumerate(KEYS)}}
OUT["mc"] = mc
allM = np.vstack([pm[c] for c in COMBOS]); best = allM.argmin(0)
OUT["mc_hybrid"] = {"p_lowest": {"+".join(c): float((best == j).mean()) for j, c in enumerate(COMBOS)},
                    "p_unpublished_lowest": float(sum((best == j).mean() for j, c in enumerate(COMBOS) if c not in PUB)),
                    "median": {"+".join(c): float(np.median(pm[c])) for c in COMBOS},
                    "p5": {"+".join(c): float(np.percentile(pm[c], 5)) for c in COMBOS},
                    "p95": {"+".join(c): float(np.percentile(pm[c], 95)) for c in COMBOS}}
OUT["mc_samples"] = {k: A4[i][:2000].tolist() for i, k in enumerate(KEYS)}

# ---------------------------------------------------------------- 6 purification boundary (exploratory)
COLS = {"R1": [1, 2], "R2": [1, 2], "R3": [0, 1], "R4": [2], "R5": [2]}   # step indices followed by a column
MWI = {"monoester_3": MWP["monoester_3"], "aldehyde_4": MWP["aldehyde_4"], "ester_bromide_7": MWP["ester_bromide_7"], "ALC-0315": MWP["ALC-0315"]}
def loads(k):
    r = ref[k]; lo = hi = 0.0
    for i in COLS[k]:
        st = r["steps"][i]; iso = st["n_out_mol"] * MWI[st["produces"]] / MWP["ALC-0315"]
        lo += iso; hi += iso / st["yield_used"]
    return lo, hi
L = {k: loads(k) for k in KEYS}
OUT["crude_loads"] = L
OUT["purif_crossover"] = {}
for b, i in (("lower", 0), ("upper", 1)):
    for ch in ("R2", "R3"):
        a, bb = ref["R4"]["PMI"], ref[ch]["PMI"]
        dl = L[ch][i] - L["R4"][i]
        OUT["purif_crossover"][f"{b}_R4_vs_{ch}"] = (a - bb) / dl if dl > 0 else None
cgrid = [0, 25, 50, 75, 100, 150, 200, 300, 400, 600, 800]
OUT["purif_curves"] = {"c": cgrid, **{k: [ref[k]["PMI"] + c * L[k][1] for c in cgrid] for k in KEYS}}
OUT["purif_share_c300"] = {k: 300 * L[k][1] / (ref[k]["PMI"] + 300 * L[k][1]) for k in KEYS}

# ---------------------------------------------------------------- 7 scenarios on the data conventions and primary-source details
sc = {}
def pm_of(k, rd=None, **kw): return mb(k, rd, **kw)["PMI"]
# (a) yield basis: R1, R2 final steps read as amine-based instead of arm-based
rd = copy.deepcopy(BASE)
for k in ("R1", "R2"): rd[k]["steps"][2].pop("yield_basis"); 
sc["amine_basis_R1_R2"] = {k: pm_of(k, rd) for k in ("R1", "R2")}
# (b) R5 with the 64 % read as adduct (arm) basis
rd = copy.deepcopy(BASE); st = rd["R5"]["steps"][2]; st["yield_basis"] = "arm"; st["arm_reagent"] = "bisulfite_adduct_4"
r_ = mb("R5", rd); sc["R5_arm_basis"] = dict(PMI=r_["PMI"], yield_=r_["overall_yield_percent"], n_acid=r_["n_acid_mol"])
# (c) R3 with the extraction solvent reported by Boldyrev (3 x 100 mL EtOAc per step, at the 10 / 3.2 mmol scale; step 2 assumed identical)
rd = copy.deepcopy(BASE)
rd["R3"]["steps"][0]["solvents"].append(dict(solvent="EtOAc", mode="volume", L_per_mol=0.300 / 0.00998, status="reported work-up"))
rd["R3"]["steps"][1]["solvents"].append(dict(solvent="EtOAc", mode="volume", L_per_mol=0.300 / 0.00321, status="work-up volume assumed equal to step 1"))
sc["R3_with_extraction"] = dict(PMI=pm_of("R3", rd), step1_only=None)
rd1 = copy.deepcopy(BASE); rd1["R3"]["steps"][0]["solvents"].append(dict(solvent="EtOAc", mode="volume", L_per_mol=0.300 / 0.00998, status="reported work-up"))
sc["R3_with_extraction"]["step1_only"] = pm_of("R3", rd1)
# (d) R3 with the 52 % recovered dibromohexane credited
rd = copy.deepcopy(BASE); rd["R3"]["steps"][0]["reagents"][0]["equiv"] = 4.0 * (1 - 0.52)
sc["R3_dibromohexane_recovered"] = pm_of("R3", rd)
# (e) R5 sensitivity to the assumed V-based solvent volumes
for lab, f in (("zero", 0.0), ("half", 0.5), ("double", 2.0)):
    rd = copy.deepcopy(BASE)
    for sv in rd["R5"]["steps"][1]["solvents"]:
        if sv["solvent"] in ("n-PrOAc", "DMC"): sv["L_per_mol"] *= f
    sc["R5_workup_solvent_x_" + lab] = pm_of("R5", rd)
# (f) R4 with water counted and the NaOH quench
sc["R4_incl_water"] = pm_of("R4", include_water=True)

# (g) organic work-up solvents now reported for R1 (patent), R2 (Saadati SI) and R3 (Boldyrev); aqueous washes, column eluents
#     of unreported volume, silica and recrystallisation solvents are excluded
def add_wk(k, adds):
    rd = copy.deepcopy(BASE)
    for i, sv, mL, mmol in adds:
        rd[k]["steps"][i]["solvents"].append(dict(solvent=sv, mode="volume", L_per_mol=mL / mmol, status="reported work-up"))
    return mb(k, rd)["PMI"]
acid_mmol = 19.8 / MWP["2-hexyldecanoic_acid"] * 1000
r6 = BASE["_derived"]["R2_SI"]["r6"]; n6 = BASE["_derived"]["R2_SI"]["n6"] * 1000
am2 = 0.402 / MWP["silyl_protected_aminobutanol"] * 1000
wk_r1 = add_wk("R1", [(0, "hexane", 500.0, acid_mmol), (1, "Et2O", 600.0, acid_mmol)])
wk_r2_si = add_wk("R2", [(1, "CH2Cl2", 90.0, 3.0 / MWP["monoester_3"] * 1000),
                          (2, "CH2Cl2", 5.0, am2), (2, "tBuOMe", 2.0 / n6 * r6, 1.0), (2, "Et2O", 10.0 / n6 * r6, 1.0)])
wk_r2_all = add_wk("R2", [(0, "hexane", 500.0, acid_mmol), (1, "CH2Cl2", 90.0, 3.0 / MWP["monoester_3"] * 1000),
                           (2, "CH2Cl2", 5.0, am2), (2, "tBuOMe", 2.0 / n6 * r6, 1.0), (2, "Et2O", 10.0 / n6 * r6, 1.0)])
sc["reported_workup"] = dict(R1=wk_r1, R2_SI_steps=wk_r2_si, R2_with_patent_esterification_workup=wk_r2_all, R3=sc["R3_with_extraction"]["PMI"],
                             note="organic extraction and precipitation solvents only; R4 and R5 not reported on this basis")
# (h) R2 with the protected amine and the reductant made in-house, as described in the Saadati SI
st3 = ref["R2"]["steps"][2]; n_am = st3["n_limiting_mol"]; rho_d = m.DENSITY["CH2Cl2"]
n_aa = n_am / 0.92                                              # 4-aminobutanol for the TBDPS protection (92 %)
prot = n_aa * (MWP["4-aminobutanol"] + 1.1 * 274.86 + 2.2 * 68.08 + 1000 * (0.009 / 0.0224) * rho_d) - n_am * MWP["silyl_protected_aminobutanol"]
n_red = st3["reagent_masses_g"]["sodium_tripropionyloxyborohydride"] / MWP["sodium_tripropionyloxyborohydride"]
n_bh4 = n_red / 0.55                                            # NaBH4 for the reductant (55 %)
red = n_bh4 * (37.83 + 3.0 * 74.08 + 1000 * (0.080 / 0.0789) * rho_d) - n_red * MWP["sodium_tripropionyloxyborohydride"]
pg = MWP["ALC-0315"]
sc["R2_inhouse_reagents"] = dict(base=ref["R2"]["PMI"], with_protected_amine=ref["R2"]["PMI"] + prot / pg, with_reductant=ref["R2"]["PMI"] + red / pg,
                                 with_both=ref["R2"]["PMI"] + (prot + red) / pg)
OUT["scenarios"] = sc

# ---------------------------------------------------------------- 8 reaction-engineering layer: reactor occupancy and space-time yield
P_MW = MWP["ALC-0315"] / 1000.0          # kg per mol
TIMES_H = {"R1": [72, 2, 2], "R2": [72, 2, 19], "R3": [72, 72], "R5": [16, 10, 16]}      # reported batch times (R2 amination 3 h + HF deprotection overnight, assumed 16 h; R5 oxidation 3-16 h, adduct 0.5 h)
TIMES_RANGE = {"R5": ([16, 3.5, 16], [16, 16.5, 16])}
def solvent_volume_L(step):
    return sum(v / m.DENSITY[sname] for sname, v in step["solvent_masses_g"].items()) / 1000.0
sty = {}
for k in ("R1", "R2", "R3", "R5"):
    steps = ref[k]["steps"]; vols = [solvent_volume_L(s_) for s_ in steps]
    occ = sum(v * t for v, t in zip(vols, TIMES_H[k])) / P_MW
    sty[k] = dict(vol_L_per_mol=vols, time_h=TIMES_H[k], occupancy_Lh_per_kg=occ, STY_g_per_L_h=1000.0 / occ,
                  max_step_volume_L_per_mol_product=max(vols))
    if k in TIMES_RANGE:
        sty[k]["occupancy_range"] = [sum(v * t for v, t in zip(vols, tt)) / P_MW for tt in TIMES_RANGE[k]]
FLOW = dict(reactors_mL={"activation": 20, "acylation": 10, "quench": 10, "oxidation": 11, "amination": 4}, residence_min={"activation": 20, "acylation": 4, "quench": 1.25, "oxidation": 2.3, "amination": 16})
V_tot = sum(FLOW["reactors_mL"].values()) / 1000.0
rate_g_h = 5.4                              # reported throughput (7 mmol/h)
sty["R4"] = dict(total_reactor_L=V_tot, throughput_g_h=rate_g_h, occupancy_Lh_per_kg=V_tot / (rate_g_h / 1000.0), STY_g_per_L_h=rate_g_h / V_tot,
                 STY_amination_coil_g_per_L_h=rate_g_h / 0.004, total_residence_min=sum(FLOW["residence_min"].values()))
HOURS = 8000.0
for k, d_ in sty.items():
    d_["reactor_L_for_1_t_per_yr"] = d_["occupancy_Lh_per_kg"] * 1000.0 / HOURS
sty["R4"]["parallel_trains_for_1_t_per_yr"] = 1e6 / HOURS / rate_g_h
sty["R4"]["parallel_trains_for_100_kg_per_yr"] = 1e5 / HOURS / rate_g_h
OUT["sty"] = sty

# purification crossovers involving R5
L5 = L["R5"]
OUT["purif_crossover_R5"] = {}
for b, i in (("lower", 0), ("upper", 1)):
    for ch in ("R3", "R4", "R2"):
        dl = L[ch][i] - L5[i]; dp = ref["R5"]["PMI"] - ref[ch]["PMI"]
        OUT["purif_crossover_R5"][f"{b}_R5_vs_{ch}"] = (dp / dl if (dl > 0 and dp > 0) else None)
OUT["purif_c300_total"] = {k: [ref[k]["PMI"] + 300 * L[k][0], ref[k]["PMI"] + 300 * L[k][1]] for k in KEYS}

# ---------------------------------------------------------------- 9 industrial batch cycle scenario and uniform work-up allowance
ind = {}
for cyc in (8, 10, 12):
    for ff in (1.0, 0.6):
        row = {}
        for k in ("R1", "R2", "R3", "R5"):
            vols = [solvent_volume_L(s_) for s_ in ref[k]["steps"]]
            row[k] = sum(v / ff * cyc for v in vols) / P_MW
        ind[f"cycle{cyc}_fill{ff}"] = row
OUT["industrial_batch"] = dict(occupancy=ind, flow=sty["R4"]["occupancy_Lh_per_kg"])
def step_vol_per_mol(st):
    tot = 0.0
    for sv in st.get("solvents", []):
        if sv["solvent"] == "water": continue
        tot += (sv.get("fraction", 1.0) / sv["concentration_M"]) if sv["mode"] == "concentration" else sv["L_per_mol"]
    return tot
SKIP = {"R4": [0, 1], "R5": [1]}     # telescoped steps and R5 solvent-swap step already carry their work-up solvents or have none
wk = {}
for w in (0, 1, 3, 5, 10, 15):
    rd = copy.deepcopy(BASE); row = {}
    for k in KEYS:
        for i, st in enumerate(rd[k]["steps"]):
            if i in SKIP.get(k, []): continue
            st["solvents"].append(dict(solvent="EtOAc", mode="volume", L_per_mol=w * step_vol_per_mol(st), status="assumed work-up allowance"))
        row[k] = mb(k, rd)["PMI"]
    wk[str(w)] = row
OUT["workup_sweep"] = wk
json.dump(OUT, open(os.path.join(HERE, "..", "results.json"), "w"), indent=1, default=float)
print("done")
