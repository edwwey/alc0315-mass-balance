"""Builds data/routes.json (v3) with explicit provenance for every value.

R4 is reconstructed from the flow rates and concentrations printed in the Experimental
section of Wolf et al., React. Chem. Eng. 2024, 9, 959 (stream data below).
v3: R1 amounts and volumes are read from the Acuitas patent WO2018081480 (Examples 73 and 77,
compound III-3 = ALC-0315) and R2 amounts and volumes from the Saadati et al. supporting
information (Chem. Eur. J. 2022, e202200906); the 0.30 M assumption for R1 and R2 is retired.
R3 follows Boldyrev; R5 follows the Atwood main text (its ESI was not available).
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
C = json.load(open(os.path.join(HERE, "constants.json")))
MW = {k: v["mw"] for k, v in C["molecular_weights"].items()}
RHO = {k: v["density"] for k, v in C["solute_density_g_per_mL"].items()}
RHO_SOCL2 = C["SOCl2_density_g_per_mL"]

# ---------------- Wolf et al. 2024 stream data (per minute of operation) -----------------
acid_mM = 1.374 * 0.901                     # mmol/min, 1.374 M x 0.901 mL/min (stream A, 2-MeTHF)
socl2_mM = 0.099 * RHO_SOCL2 / MW["SOCl2"] * 1000      # neat SOCl2 0.099 mL/min
diol_mM = 2.50 * 1.5                        # 2.50 M x 1.5 mL/min (stream B, 2-MeTHF)
y_acyl_ox_3steps = 0.64                     # reported: 64 % over three steps (acid -> aldehyde)
y_ox = 0.70                                 # reported: Anelli oxidation 70 %
y_12 = y_acyl_ox_3steps / y_ox              # calculated: activation + acylation = 0.914
mono_mM = acid_mM * y_12                    # monoester entering oxidation
tempo_mM = 0.50 * 0.16                      # 0.50 M x 0.16 mL/min
naocl_mM = 2.0 * 1.33                       # NaOCl.5H2O 2 M x 1.33 mL/min
na2co3_mM = 0.3 * 1.33
kbr_mM = 0.25 * 1.6
nahco3_mM = 0.7 * 1.6
aq_mL = 1.33 + 1.6                          # aqueous reaction streams (water)
# amination stoichiometry (Wolf Scheme 5): aldehyde 3 equiv (0.55 M), 4-aminobutanol 1 equiv (0.2 M, MeOH),
# TMATAB-H 3 equiv (0.45 M, NMP)
y_arm_amination = 0.20 / y_acyl_ox_3steps   # calculated from reported 20 % overall: 0.3125 (aldehyde basis)

# solvent volumes net of solute volume (central) -- solute densities assumed (constants.json)
acid_L_per_mol = (0.901 / acid_mM) - MW["2-hexyldecanoic_acid"] / RHO["2-hexyldecanoic_acid"] / 1000.0
diol_L_per_mol = (1.5 / diol_mM) * (diol_mM / acid_mM) - (diol_mM / acid_mM) * MW["1,6-hexanediol"] / RHO["1,6-hexanediol"] / 1000.0
step1_2MeTHF_L_per_mol_acid = acid_L_per_mol + diol_L_per_mol        # net
step1_2MeTHF_gross = 0.901 / acid_mM + 1.5 / acid_mM                  # all stream volume (upper bound)
ox_2MeTHF = 0.16 / mono_mM                                            # TEMPO solution volume per mol monoester
ox_water = aq_mL / mono_mM
meoh = 1 / 0.2 - MW["4-aminobutanol"] / RHO["4-aminobutanol"] / 1000.0
nmp = 3 / 0.45 - 3 * MW["TMATAB-H"] / RHO["TMATAB-H"] / 1000.0

derived = dict(acid_mmol_min=acid_mM, socl2_equiv=socl2_mM / acid_mM, diol_equiv=diol_mM / acid_mM,
               y_activation_acylation=y_12, mono_mmol_min=mono_mM, tempo_equiv=tempo_mM / mono_mM,
               naocl_equiv=naocl_mM / mono_mM, na2co3_equiv=na2co3_mM / mono_mM, kbr_equiv=kbr_mM / mono_mM,
               nahco3_equiv=nahco3_mM / mono_mM, naoh_equiv=5.5 * 1.0 / acid_mM, y_amination_arm=y_arm_amination,
               step1_2MeTHF_L_per_mol_net=step1_2MeTHF_L_per_mol_acid, step1_2MeTHF_L_per_mol_gross=step1_2MeTHF_gross,
               ox_2MeTHF=ox_2MeTHF, ox_water=ox_water, meoh_L_per_mol_amine=meoh, nmp_L_per_mol_amine=nmp)
# throughput check: scale amination to consume the whole aldehyde stream (0.55 M x 1.38 mL/min)
ald_mM = 0.55 * 1.38
amine_mM = ald_mM / 3
prod_mmol_h = amine_mM * (y_arm_amination * 3 / 2) * 60
derived["throughput_check_mmol_per_h"] = prod_mmol_h
derived["aldehyde_mmol_min_measured"] = ald_mM

# ---------------- v3: primary-source amounts (masses and volumes as printed; mol by MW) -----------------
# R1: WO2018081480, Example 73 (esterification, PCC oxidation) and Example 77 (compound III-3 = ALC-0315)
acid_p = 19.8 / MW["2-hexyldecanoic_acid"]            # mol
r1 = dict(diol=27.6 / MW["1,6-hexanediol"] / acid_p, dcc=18.2 / MW["DCC"] / acid_p, dmap=11.3 / MW["DMAP"] / acid_p,
          c_est=acid_p / 0.475,                       # 475 mL CH2Cl2
          pcc=15.0 / MW["PCC"] / acid_p,              # per acid, esterification taken as quantitative (30 g crude)
          c_ox=acid_p / 0.200,                        # 200 mL CH2Cl2
          y_ox=24.0 / MW["aldehyde_4"] / acid_p)      # acid -> aldehyde, isolated after chromatography
ald_p, am_p = 2.4 / MW["aldehyde_4"], 0.23 / MW["4-aminobutanol"]
r1.update(ald_eq=ald_p / am_p, stab=1.3 / MW["STAB-H"] / am_p, acoh=0.33 / MW["acetic_acid"] / am_p, c_am=am_p / 0.020,
          y_arm=2 * (0.4 / MW["ALC-0315"]) / ald_p)    # 0.4 g product from 2.4 g aldehyde
# R2: Saadati SI
alc = 3.0 / MW["monoester_3"]                          # 8.41 mmol
r2 = dict(c_ox=alc / 0.017, tempo=263e-3 / MW["TEMPO"] / alc, y_ox=0.90,    # 17 mL CH2Cl2; 2.7 g crude aldehyde (90 %)
          nahco3=10 * 0.096 / MW["NaHCO3"] / alc,       # 10 mL saturated solution, solubility 9.6 g/100 mL assumed
          naocl=20 * 0.7e-3 / alc)                      # 20 mL commercial bleach, 0.7 M assumed
am2 = 0.402 / MW["silyl_protected_aminobutanol"]       # TBDPS amine, 1.23 mmol
MW6 = 1004.70
r2.update(ald_eq=(1.00 / MW["aldehyde_4"]) / am2, red=0.937 / MW["sodium_tripropionyloxyborohydride"] / am2,
          acoh=(0.017 * 1.049) / MW["acetic_acid"] / am2,          # 1 drop = 17 uL (SI, compound 10)
          c_am=am2 / 0.0044,                            # 1.5 + 2 + 0.9 mL CH2Cl2
          r6=(0.600 / MW6) / am2,                       # amine-basis yield of the amination (49 % reported)
          n6=1.47 / MW6)
r2["hf"] = 4.0 * r2["r6"]; r2["pyr"] = (0.14 * 0.982 / MW["pyridine"]) / r2["n6"] * r2["r6"]
r2["c_thf"] = 1.0 / (r2["r6"] / (r2["n6"] / 0.002))    # 2 mL THF for n6 mol of compound 6, expressed per mol amine
r2["y_desil"] = (0.920 / MW["ALC-0315"]) / r2["n6"]    # 82 %
r2["y_arm"] = 2 * r2["y_desil"] * r2["r6"] / r2["ald_eq"]   # 35 % reported by Wolf on the aldehyde basis
derived.update(R1_patent=r1, R2_SI=r2)

def R(name, equiv, status, **kw):
    d = dict(name=name, equiv=equiv, status=status); d.update(kw); return d

conc = lambda s, c=0.30: dict(solvent=s, mode="concentration", concentration_M=c, status="assumed")
vol = lambda s, L, note="": dict(solvent=s, mode="volume", L_per_mol=L, status="calculated from reported flow rates and concentrations", note=note)

PAT = "calculated from reported masses and volumes (WO2018081480, Example 73)"
steglich = dict(name="Steglich esterification", limiting_reagent="2-hexyldecanoic_acid",
    reagents=[R("1,6-hexanediol", round(r1["diol"], 3), PAT), R("DCC", round(r1["dcc"], 3), PAT), R("DMAP", round(r1["dmap"], 3), PAT)],
    solvents=[dict(solvent="CH2Cl2", mode="concentration", concentration_M=round(r1["c_est"], 4),
                   status="calculated from reported amounts (19.8 g acid in 475 mL; patent Example 73)")],
    yield_=1.0, yield_status="reported (crude, quantitative: 30 g crude from 19.8 g acid)", produces="monoester_3")

routes = {
 "R1": dict(label="Original reductive amination (batch)", source="Acuitas patent WO2018081480, Examples 73 and 77 (amounts, volumes and masses read from the patent)", steps=[
   steglich,
   dict(name="PCC oxidation", limiting_reagent="monoester_3", reagents=[R("PCC", round(r1["pcc"], 3), "calculated from reported amounts (15 g PCC per 19.8 g acid; esterification taken as quantitative)")],
        solvents=[dict(solvent="CH2Cl2", mode="concentration", concentration_M=round(r1["c_ox"], 4), status="calculated from reported amounts (200 mL; patent Example 73)")],
        yield_=round(r1["y_ox"], 4), yield_status="calculated from reported masses (24 g aldehyde from 19.8 g acid over the two steps, isolated after chromatography; Wolf Scheme 1 lists 73-80 % for the oxidation)", produces="aldehyde_4"),
   dict(name="Double reductive amination", limiting_reagent="4-aminobutanol",
        reagents=[R("aldehyde_4", round(r1["ald_eq"], 3), "calculated from reported masses (2.4 g aldehyde, 0.23 g amine; patent Example 77)", theoretical_equiv=2.0),
                  R("STAB-H", round(r1["stab"], 3), "calculated from reported masses (1.3 g)"), R("acetic_acid", round(r1["acoh"], 3), "calculated from reported masses (0.33 g)")],
        solvents=[dict(solvent="CH2Cl2", mode="concentration", concentration_M=round(r1["c_am"], 4), status="calculated from reported amounts (2.58 mmol amine in 20 mL)")],
        yield_=round(r1["y_arm"], 4), yield_status="calculated from the reported mass (0.4 g product from 2.4 g aldehyde; Wolf Scheme 1 lists 15 %), aldehyde (arm) basis; amine basis would be 20 %",
        yield_basis="arm", arm_reagent="aldehyde_4", produces="ALC-0315")]),
 "R2": dict(label="Improved reductive amination (batch)", source="Saadati 2022, supporting information (amounts and volumes); esterification as patent Example 73", steps=[
   steglich,
   dict(name="TEMPO / bleach oxidation", limiting_reagent="monoester_3",
        reagents=[R("TEMPO", round(r2["tempo"], 3), "calculated from reported masses (263 mg per 3.0 g alcohol)"),
                  R("NaOCl_bleach", round(r2["naocl"], 2), "assumed (20 mL commercial bleach reported; strength not reported, 0.7 M assumed)"),
                  R("NaHCO3", round(r2["nahco3"], 2), "assumed (10 mL saturated solution reported; solubility 9.6 g per 100 mL assumed)")],
        solvents=[dict(solvent="CH2Cl2", mode="concentration", concentration_M=round(r2["c_ox"], 4), status="calculated from reported amounts (3.0 g alcohol in 17 mL)")],
        yield_=r2["y_ox"], yield_status="reported (2.7 g crude aldehyde, 90 %)", produces="aldehyde_4"),
   dict(name="Reductive amination + desilylation", limiting_reagent="silyl_protected_aminobutanol",
        reagents=[R("aldehyde_4", round(r2["ald_eq"], 3), "calculated from reported masses (1.00 g aldehyde, 402 mg TBDPS amine)", theoretical_equiv=2.0),
                  R("sodium_tripropionyloxyborohydride", round(r2["red"], 3), "calculated from reported masses (937 mg)"),
                  R("acetic_acid", round(r2["acoh"], 3), "assumed ('1 drop'; 17 uL per drop from the same SI)"),
                  R("HF_pyridine_70wt", round(r2["hf"], 3), "calculated (4 equiv HF per compound 6, 70 wt % complex, scaled to the amine by the 49 % amination yield)"),
                  R("pyridine", round(r2["pyr"], 3), "calculated from reported volume (0.14 mL per 1.46 mmol compound 6, scaled to the amine)")],
        solvents=[dict(solvent="CH2Cl2", mode="concentration", concentration_M=round(r2["c_am"], 4), status="calculated from reported amounts (1.23 mmol amine; 1.5 + 2 + 0.9 mL)"),
                  dict(solvent="THF", mode="concentration", concentration_M=round(r2["c_thf"], 4), status="calculated from reported amounts (2 mL THF per 1.46 mmol compound 6, expressed per mol amine)")],
        yield_=round(r2["y_arm"], 4), yield_status="calculated from the SI (49 % on the amine = 42 % on the aldehyde, times 82 % desilylation = 35 %, aldehyde basis; matches Wolf Scheme 1)",
        yield_basis="arm", arm_reagent="aldehyde_4", produces="ALC-0315")]),
 "R3": dict(label="Batch alkylation with 1,6-dibromohexane", source="Boldyrev 2023 experimental section (amounts and volumes read from the open-access full text)", steps=[
   dict(name="Mono-alkylation of the acid with dibromohexane", limiting_reagent="2-hexyldecanoic_acid",
        reagents=[R("1,6-dibromohexane", 4.0, "reported (9.74 g, 39.9 mmol per 9.98 mmol acid)"), R("K2CO3", 1.486, "calculated from reported mass (2.05 g)")],
        solvents=[dict(solvent="DMF", mode="concentration", concentration_M=0.499, status="calculated from reported amounts (9.98 mmol acid in 20 mL DMF)")],
        yield_=0.85, yield_status="reported (3.58 g, 85 %, acid basis)", produces="ester_bromide_7"),
   dict(name="Double N-alkylation", limiting_reagent="4-aminobutanol",
        reagents=[R("ester_bromide_7", 2.227, "calculated from reported amounts (7.15 mmol bromide, 3.21 mmol amine)", theoretical_equiv=2.0), R("K2CO3", 2.254, "calculated from reported mass (1 g)")],
        solvents=[dict(solvent="DMF", mode="concentration", concentration_M=0.1605, status="calculated from reported amounts (3.21 mmol amine in 20 mL DMF)")],
        yield_=0.5615, yield_status="calculated from reported isolated mass (1.54 g) on the bromide basis; the paper itself reports 62 % on the amine", yield_basis="arm", arm_reagent="ester_bromide_7", produces="ALC-0315")]),
 "R4": dict(label="Telescoped continuous flow (Wolf et al.)", source="Wolf 2024, Experimental and Scheme 5", steps=[
   dict(name="Acid activation + acylation (flow)", limiting_reagent="2-hexyldecanoic_acid",
        reagents=[R("SOCl2", round(derived["socl2_equiv"], 3), "calculated from reported flow rates"),
                  R("DMF", 0.05, "reported"), R("1,6-hexanediol", round(derived["diol_equiv"], 3), "calculated from reported flow rates"),
                  R("NaOH", round(derived["naoh_equiv"], 3), "calculated from reported flow rate (1 M, 5.5 mL/min quench)")],
        solvents=[vol("2-MeTHF", step1_2MeTHF_L_per_mol_acid, "net of solute volume; solute densities assumed"),
                  vol("water", 5.5 / acid_mM, "aqueous NaOH quench; excluded from PMI unless include_water")],
        yield_=round(y_12, 4), yield_status="calculated (0.64 over three steps / 0.70 oxidation)", produces="monoester_3"),
   dict(name="Anelli oxidation (flow, biphasic)", limiting_reagent="monoester_3",
        reagents=[R("TEMPO", round(derived["tempo_equiv"], 4), "calculated from reported flow rates"),
                  R("NaOCl_pentahydrate", round(derived["naocl_equiv"], 3), "calculated from reported flow rates", ae_mw=74.44),
                  R("Na2CO3", round(derived["na2co3_equiv"], 3), "calculated from reported flow rates"),
                  R("KBr", round(derived["kbr_equiv"], 3), "calculated from reported flow rates"),
                  R("NaHCO3", round(derived["nahco3_equiv"], 3), "calculated from reported flow rates")],
        solvents=[vol("2-MeTHF", ox_2MeTHF, "TEMPO solution; carried organic phase already counted in step 1"),
                  vol("water", ox_water, "aqueous reaction streams; excluded from PMI unless include_water")],
        yield_=0.70, yield_status="reported", produces="aldehyde_4"),
   dict(name="Reductive amination (flow)", limiting_reagent="4-aminobutanol",
        reagents=[R("aldehyde_4", 3.0, "reported", theoretical_equiv=2.0), R("TMATAB-H", 3.0, "reported")],
        solvents=[vol("MeOH", meoh, "amine stream 0.2 M"), vol("NMP", nmp, "reductant stream 0.45 M, net of solute volume")],
        yield_=round(y_arm_amination, 4), yield_status="calculated (0.20 overall / 0.64; aldehyde basis; matches the reported 31 % on aldehyde)",
        yield_basis="arm", arm_reagent="aldehyde_4", produces="ALC-0315")]),
 "R5": dict(label="Bisulfite-adduct route (Atwood et al.)", source="Atwood 2024, open-access main text; ESI not available for this version", steps=[
   dict(name="EDC/DMAP esterification", limiting_reagent="2-hexyldecanoic_acid",
        reagents=[R("1,6-hexanediol", 1.0, "reported"), R("EDC_HCl", 1.7, "reported"), R("DMAP", 1.2, "reported")],
        solvents=[conc("CH2Cl2")], yield_=0.94, yield_status="reported (94 %)", produces="monoester_3"),
   dict(name="PIDA/TEMPO oxidation and bisulfite adduct formation", limiting_reagent="monoester_3",
        reagents=[R("PIDA", 1.1, "reported"), R("TEMPO", 0.10, "reported"), R("Na2S2O5", 0.6, "reported (Atwood Scheme 1, footnote n: 0.6 equiv)")],
        solvents=[dict(solvent="heptane", mode="concentration", concentration_M=0.30, fraction=10/11, status="assumed", note="10:1 heptane:CH2Cl2, concentration not given"),
                  dict(solvent="CH2Cl2", mode="concentration", concentration_M=0.30, fraction=1/11, status="assumed"),
                  dict(solvent="n-PrOAc", mode="volume", L_per_mol=20 * MW["aldehyde_4"] / 1000.0, status="assumed", note="10 V + 10 V recharge taken per g aldehyde"),
                  dict(solvent="DMC", mode="volume", L_per_mol=7 * 0.90 * MW["bisulfite_adduct_4"] / 1000.0, status="assumed", note="5 V trituration + 2 V wash taken per g adduct")],
        yield_=0.90, yield_status="reported (90 % from alcohol-ester 9, adduct isolated by filtration)", produces="bisulfite_adduct_4"),
   dict(name="Reductive amination from the adduct", limiting_reagent="4-aminobutanol",
        reagents=[R("bisulfite_adduct_4", 2.3, "reported", theoretical_equiv=2.0), R("Et3N", 2.4, "reported"), R("STAB-H", 4.3, "reported (NaBH(OAc)3)")],
        solvents=[dict(solvent="2-MeTHF", mode="volume", L_per_mol=10 * 2.3 * MW["bisulfite_adduct_4"] / 1000.0, status="calculated from reported 10 V (taken as mL per g adduct)")],
        yield_=0.64, yield_status="reported (64 %); basis not stated, amine taken as limiting", produces="ALC-0315")]),
}
for r in routes.values():
    for st in r["steps"]:
        if "yield_" in st: st["yield"] = st.pop("yield_")
import copy
routes = copy.deepcopy(routes)
json.dump(dict(_derived=derived, **routes), open(os.path.join(HERE, "routes.json"), "w"), indent=1)
print(json.dumps(derived, indent=1))
