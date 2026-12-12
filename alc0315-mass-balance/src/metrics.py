"""
ALC-0315 route comparison: mass-balance and green-metric engine (v2).

Conventions (see Methods of the manuscript)
-------------------------------------------
* Basis: 1 mol ALC-0315 (766.44 g/mol). Backward pass from the product.
* Yield basis. ALC-0315 carries two identical C16 ester arms, introduced through
  an "arm intermediate" (aldehyde 4 in the reductive-amination routes, bromide 7
  in the alkylation routes). Final-step yields in the sources (15 %, 35 %, 56 %,
  and the R4 value derived from the reported 20 % overall yield) are based on that arm
  intermediate (Wolf et al. 2024, Scheme 1 footnotes). A step with
  "yield_basis": "arm" therefore consumes  2 n_product / Y  mol of arm intermediate
  and  n_arm / equiv_arm  mol of the amine (the limiting reagent of that step).
* Inputs. Only materials that cross the process boundary are counted. Intermediates
  made earlier in the same route (monoester 3, aldehyde 4, bromide 7) are internal
  flows and are NOT counted as inputs, so they do not appear in PMI or RME.
* Overall yield = product of the step yields as defined above = moles of ALC-0315
  per (half) mole of the C16 acid arm precursor. The code also returns n_acid.
* Solvent. Each step lists solvents either as a concentration (mol limiting reagent
  per litre solvent; 'assumed' unless stated) or as a volume per mole of limiting
  reagent computed from reported flow rates ('volume' mode). Water is excluded from
  PMI by default (include_water=True adds it).
"""
import copy
import json
import os

_HERE = os.path.dirname(os.path.abspath(__file__))
_DATA = os.path.join(_HERE, "..", "data")


def load(data_dir=_DATA):
    with open(os.path.join(data_dir, "constants.json")) as f:
        const = json.load(f)
    with open(os.path.join(data_dir, "routes.json")) as f:
        routes = json.load(f)
    return const, routes


CONST, ROUTES = load()
MW = {k: v["mw"] for k, v in CONST["molecular_weights"].items()}
DENSITY = {k: v["density"] for k, v in CONST["solvent_density_g_per_mL"].items()}
STANDARD_C = 0.30
INTERMEDIATES = {"monoester_3", "aldehyde_4", "ester_bromide_7", "acid_chloride_6", "bisulfite_adduct_4"}

# Reagents that are catalysts, bases, reducing agents or additives and are not part of the
# carbon skeleton: excluded from the simplified AE* and from RME (as defined in the paper).
CATALYSTS_BASES = {
    "DMAP", "K2CO3", "TEMPO", "NaHCO3", "KBr", "DCC", "Na2CO3", "DMF",
    "acetic_acid", "STAB-H", "sodium_tripropionyloxyborohydride", "TMATAB-H",
    "HF_pyridine_70wt", "pyridine", "EDC_HCl", "Et3N", "NaOH",
}


def _yield(step):
    return step["yield"] if step.get("yield") is not None else step["yield_assumed"]


def step_atom_economy(step, product_mw):
    denom = step.get("limiting_reagent_theoretical_equiv", 1.0) * MW[step["limiting_reagent"]]
    for r in step["reagents"]:
        if r["name"] in CATALYSTS_BASES:
            continue
        mw = r.get("ae_mw", MW.get(r["name"]))
        if mw is None:
            continue
        denom += r.get("theoretical_equiv", 1.0) * mw
    return product_mw / denom * 100.0


def route_mass_balance(route_key, basis_mol_product=1.0, concentration_override=None,
                       include_water=False, route_data=None, volume_scale=1.0):
    """Mass balance for one route. route_data lets callers pass a modified copy."""
    route = (route_data or ROUTES)[route_key]
    steps = route["steps"]
    n = len(steps)

    # ---- backward pass -------------------------------------------------------------
    n_out = [None] * n          # mol of this step's product required
    n_lim = [None] * n          # mol of this step's limiting reagent required
    n_out[-1] = basis_mol_product
    for i in range(n - 1, -1, -1):
        st, y = steps[i], _yield(steps[i])
        if st.get("yield_basis") == "arm":
            arm = next(r for r in st["reagents"] if r["name"] == st["arm_reagent"])
            n_arm = arm.get("theoretical_equiv", 2.0) * n_out[i] / y
            n_lim[i] = n_arm / arm["equiv"]
            if i > 0:
                n_out[i - 1] = n_arm
        else:
            n_lim[i] = n_out[i] / y
            if i > 0:
                prev = steps[i - 1]["produces"]
                if prev == st["limiting_reagent"]:
                    n_out[i - 1] = n_lim[i]
                else:
                    r = next(r for r in st["reagents"] if r["name"] == prev)
                    n_out[i - 1] = n_lim[i] * r["equiv"]

    # ---- forward pass --------------------------------------------------------------
    total_reag = total_solv = total_rme = 0.0
    solv_by = {}
    detail = []
    produced = set()
    for i, st in enumerate(steps):
        nl = n_lim[i]
        masses = {}
        if st["limiting_reagent"] not in produced and st["limiting_reagent"] not in INTERMEDIATES:
            masses[st["limiting_reagent"]] = nl * MW[st["limiting_reagent"]]
        for r in st["reagents"]:
            if r["name"] in produced or r["name"] in INTERMEDIATES:
                continue
            masses[r["name"]] = nl * r["equiv"] * MW[r["name"]]
        step_solv = {}
        for s in st.get("solvents", []):
            if s["solvent"] == "water" and not include_water:
                continue
            if s["mode"] == "concentration":
                c = concentration_override if (concentration_override is not None and s.get("status") == "assumed") else s["concentration_M"]
                vol_L = nl / c * s.get("fraction", 1.0)
            else:
                vol_L = nl * s["L_per_mol"] * volume_scale
            step_solv[s["solvent"]] = step_solv.get(s["solvent"], 0.0) + vol_L * 1000.0 * DENSITY[s["solvent"]]
        produced.add(st["produces"])
        sm = sum(step_solv.values())
        rm = sum(masses.values())
        rme_m = sum(m for k, m in masses.items() if k not in CATALYSTS_BASES)
        total_reag += rm; total_solv += sm; total_rme += rme_m
        for k, v in step_solv.items():
            solv_by[k] = solv_by.get(k, 0.0) + v
        detail.append(dict(step=st["name"], n_limiting_mol=nl, n_out_mol=n_out[i], produces=st["produces"], reagent_masses_g=masses,
                           solvent_masses_g=step_solv, yield_used=_yield(st)))

    prod_g = basis_mol_product * MW["ALC-0315"]
    ae = 1.0
    for st in steps:
        ae *= step_atom_economy(st, MW[st["produces"]]) / 100.0
    y_all = 1.0
    for st in steps:
        y_all *= _yield(st)
    return dict(route=route_key, steps=detail,
                reagent_g=total_reag, solvent_g=total_solv, product_g=prod_g,
                PMI=(total_reag + total_solv) / prod_g, E_factor=(total_reag + total_solv) / prod_g - 1,
                solvent_intensity=total_solv / prod_g, reagent_intensity=total_reag / prod_g,
                RME_percent=prod_g / total_rme * 100.0, AE_star_percent=ae * 100.0,
                overall_yield_percent=y_all * 100.0, n_acid_mol=n_lim[0],
                solvent_by_type_kg_per_kg=solv_by and {k: v / prod_g for k, v in solv_by.items()})


def pmi_sensitivity(route_key, concentrations, **kw):
    return [(c, route_mass_balance(route_key, concentration_override=c, **kw)["PMI"]) for c in concentrations]
