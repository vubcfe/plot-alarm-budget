"""generated/numbers.tex and generated/tab_*.tex from results/*.json and the series files. Every number in the paper
comes from here."""
import datetime as dt, json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; R = HERE.parent / "results"; G = HERE / "generated"; G.mkdir(exist_ok=True)
C = json.load(open(R / "main_coffee.json")); P = json.load(open(R / "main_pt.json")); PIL = json.load(open(R / "pilot.json"))
IC = json.load(open(R / "inject_coffee_summary.json"))
IP = json.load(open(R / "inject_pt_summary.json")) if (R / "inject_pt_summary.json").exists() else None  # draft builds only
D = json.load(open(R / "diagnostics.json"))
mac = {}


def f2(x):
    return f"{x:.2f}"


def f3(x):
    return f"{x:.3f}"


def pct(x):
    v = 100 * x  # one decimal near 0% and 100% so that rounding never hides a miss
    return f"{v:.1f}\\%" if (v >= 99.5 and v < 100) or (0 < v < 0.5) else f"{v:.0f}\\%"


def ci(d, k="est"):
    return f"{d[k]:.3f} [{d['lo']:.3f}, {d['hi']:.3f}]".replace("-", "$-$")


# ---------------- coffee descriptives
z = np.load(R / "series.npz"); dates = [dt.date.fromisoformat(s) for s in z["dates"]]; yr = np.array([d.year for d in dates])
obs = z["clear"] >= 0.5
cy = np.concatenate([obs[:, yr == y].sum(1) for y in (2023, 2024, 2025)])
mac.update(coffeeAreaMin=f"{z['area_ha'].min():.2f}", coffeeAreaMax=f"{z['area_ha'].max():.1f}", coffeeAreaMed=f2(np.median(z["area_ha"])),
           coffeeClearMed=f"{int(np.median(cy))}", coffeeClearMin=f"{int(cy.min())}", coffeePi=f3(C["pi_hat"]), coffeeBound=f3(C["bound"]))
# ---------------- PT descriptives
zp = np.load(R / "pt_series.npz"); valid = np.load(R / "main_pt_scores.npz")["valid"]
cyp = np.concatenate([np.isfinite(zp["ndvi"][:, 24 * k:24 * (k + 1)]).sum(1) for k in range(3)])
mac.update(ptCells=f"{int(zp['cell'].max()) + 1}", ptKept=f"{int(zp['kept'].sum()):,}".replace(",", "\\,"),
           ptChanged=f"{int(zp['changed'].sum())}", ptValid=f"{int(valid.sum()):,}".replace(",", "\\,"),
           ptKeptValid=f"{P['n_V']:,}".replace(",", "\\,"), ptChangedValid=f"{P['n_E']}", ptPi=f"{P['pi_hat']:.4f}",
           ptBound=f3(P["bound"]), ptAreaMed=f2(np.median(zp["area"]) / 1e4), ptClearMed=f"{int(np.median(cyp))}")

KEYS = {"cusum": "CuSum", "mosum": "MoSum", "ewma": "EWMA", "ccdc": "CCDC-OLS", "iqr": "IQR"}
S24, S25 = C["seasons"]["S24"]["methods"], C["seasons"]["S25"]["methods"]
# K1 needs the previous season: computed in the pilot (same code and data) for 2025 only
S25 = dict(S25); S25["K1@0.1"] = PIL["seasons"]["S25"]["methods"]["K1@0.1"]
base_fa = [S24[k]["FA_w"]["est"] for k in KEYS] + [S25[k]["FA_w"]["est"] for k in KEYS] + [P["methods"][k]["FA"]["est"] for k in KEYS]
nom_fa = [S24[k]["FA_w"]["est"] for k in ("cusum", "mosum")] + [S25[k]["FA_w"]["est"] for k in ("cusum", "mosum")] + [P["methods"][k]["FA"]["est"] for k in ("cusum", "mosum")]
mac["diagRange"] = f"{pct(min(base_fa))}--{pct(max(base_fa))}"
mac["cusumMosumRange"] = f"{pct(min(nom_fa))}--{pct(max(nom_fa))}"
tr = [C["seasons"][S]["methods"][k]["FA_w"]["est"] for S in ("S24", "S25") for k in ("cusum_trendTrue", "mosum_trendTrue")]
mac["cofTrendRange"] = f"{pct(min(tr))}--{pct(max(tr))}"
r2s = sorted([D["coffee_S24"]["R2_site_median_q"][1], D["coffee_S25"]["R2_site_median_q"][1]]); mac["diagRtwo"] = f"{r2s[0]:.2f}--{r2s[1]:.2f}"
mac["diagAcf"] = f"{min(D['coffee_S24']['lag1_acf_e_q'][1], D['coffee_S25']['lag1_acf_e_q'][1]):.2f}--{max(D['coffee_S24']['lag1_acf_e_q'][1], D['coffee_S25']['lag1_acf_e_q'][1]):.2f}"
mac["diagShift"] = f"{min(D['coffee_S24']['mean_e_q'][0], D['coffee_S25']['mean_e_q'][0]):.2f} to {max(D['coffee_S24']['mean_e_q'][2], D['coffee_S25']['mean_e_q'][2]):.2f}".replace("-", "$-$")

# ---------------- coffee table
rows = [("cusum", "CuSum (nominal 0.05)"), ("mosum", "MoSum (nominal 0.05)"), ("ewma", "EWMA"), ("ccdc", "CCDC-OLS"), ("iqr", "IQR"),
        ("cusum_drop", "CuSum, drops only"), ("mosum_drop", "MoSum, drops only"),
        ("cusum_norm", "CuSum, normalised"), ("mosum_norm", "MoSum, normalised"),
        ("cusum_trendTrue", "CuSum, with trend"), ("mosum_trendTrue", "MoSum, with trend"), ("ccdc_trendTrue", "CCDC, with trend"),
        ("K2@0.1", "K2, monthly Bonferroni"), ("K1@0.1", "K1, previous-season threshold"),
        ("K0@0.1", "K0, season end"), ("K4b@0.1", "K4b, online, $M\\ge5$"), ("K4@0.1", "\\textbf{K4, online (proposed)}")]
pooled = PIL["pooled_recall"]
L = ["\\begin{tabular}{@{}lccccc@{}}", "\\toprule",
     " & \\multicolumn{2}{c}{FA on verified stable plots} & \\multicolumn{3}{c}{Verified changes} \\\\",
     "\\cmidrule(lr){2-3}\\cmidrule(lr){4-6}",
     "Monitor & 2024 & 2025 & 2024 (18) & 2025 (6) & median alarm day \\\\", "\\midrule"]
for k, lab in rows:
    a = S24.get(k); b = S25.get(k)
    fa24 = ci(a["FA_w"]) if a else "--"; fa25 = ci(b["FA_w"]) if b else "--"
    h24 = f"{a['hits']}" if a else "--"; h25 = f"{b['hits']}" if b else "--"
    md = [x for x in ((a or {}).get("median_detect_doy"), (b or {}).get("median_detect_doy")) if x is not None]
    L.append(f"{lab} & {fa24} & {fa25} & {h24} & {h25} & {'/'.join(str(x) for x in md) if md else '--'} \\\\")
    if k == "ccdc_trendTrue":
        L.append("\\midrule")
L += ["\\bottomrule", "\\end{tabular}"]
(G / "tab_coffee.tex").write_text("\n".join(L) + "\n")
k4p = pooled["K4@0.1"]; k0p = pooled["K0@0.1"]; ccp = pooled["ccdc"]
mac.update(coffeeKfourRec=f"{k4p['hits']}/{k4p['n']}", coffeeKfourRecWords=f"{k4p['hits']} of {k4p['n']}", coffeeKfourRecCI=f"[{k4p['ci'][0]:.2f}, {k4p['ci'][1]:.2f}]",
           coffeeKzeroRec=f"{k0p['hits']}/{k0p['n']}", coffeeCcdcRec=f"{ccp['hits']}/{ccp['n']}",
           coffeeKfourDayA=str(S24["K4@0.1"]["median_detect_doy"]), coffeeKfourDayB=str(S25["K4@0.1"]["median_detect_doy"]))
for s, M in (("A", S24), ("B", S25)):
    for k, nm in (("K4@0.1", "Kfour"), ("K0@0.1", "Kzero"), ("cusum", "Cusum"), ("mosum", "Mosum"), ("ccdc", "Ccdc"),
                  ("cusum_norm", "CusumNorm"), ("mosum_norm", "MosumNorm"), ("K1@0.1", "Kone"), ("K2@0.1", "Ktwo"), ("ewma", "Ewma"), ("iqr", "Iqr"),
                  ("cusum_drop", "CusumDrop"), ("mosum_drop", "MosumDrop"), ("cusum_trendTrue", "CusumTrend"), ("mosum_trendTrue", "MosumTrend"),
                  ("K4b@0.1", "Kfourb")):
        if k in M:
            mac[f"cof{s}{nm}FA"] = ci(M[k]["FA_w"])
            mac[f"cof{s}{nm}FAest"] = f3(M[k]["FA_w"]["est"])
            if "hits" in M[k]:
                mac[f"cof{s}{nm}Hits"] = f"{M[k]['hits']}/{M[k]['events']}"
    mac[f"cof{s}CcdcScr"] = M["ccdc"]["FA_w"]["screened"]; mac[f"cof{s}KfourScr"] = M["K4@0.1"]["FA_w"]["screened"]
# pilot criteria
mac["pilotPone"] = "met" if PIL["criteria"]["P1"] else "not met"
mac["pilotPtwo"] = "met" if PIL["criteria"]["P2"] else "not met"
mac["pilotPthree"] = "met" if PIL["criteria"]["P3"] else "not met"

# ---------------- PT table
PM = P["methods"]; orc = P["oracle_at_K4"]
rowsP = [("cusum", "CuSum (nominal 0.05)"), ("mosum", "MoSum (nominal 0.05)"), ("ewma", "EWMA"), ("ccdc", "CCDC-OLS"), ("iqr", "IQR"),
         ("cusum_drop", "CuSum, drops only"), ("mosum_drop", "MoSum, drops only"),
         ("cusum_norm", "CuSum, normalised"), ("mosum_norm", "MoSum, normalised"),
         ("cusum_trendTrue", "CuSum, with trend"), ("mosum_trendTrue", "MoSum, with trend"), ("ccdc_trendTrue", "CCDC, with trend"),
         ("K2@0.1", "K2, monthly Bonferroni"), ("K0@0.1", "K0, season end"), ("K4b@0.1", "K4b, online, $M\\ge5$"), ("K4@0.1", "\\textbf{K4, online (proposed)}")]
A3p = json.load(open(R / "addendum_a3.json"))["olive_real"]
zsc = np.load(R / "main_pt_scores.npz"); Echg = zsc["valid"] & zp["changed"].astype(bool)
L = ["\\begin{tabular}{@{}lccccc@{}}", "\\toprule", " & & & & \\multicolumn{2}{c}{Oracle threshold at the FA of K4} \\\\", "\\cmidrule(lr){5-6}",
     "Monitor & FA on kept parcels & Recall of declared changes & Alarms on changes & FA & Recall \\\\", "\\midrule"]
for k, lab in rowsP:
    m = PM[k]; o = orc.get(k)
    al = zsc[f"alarm_{k}"].astype(bool) & zsc["valid"]
    L.append(f"{lab} & {ci(m['FA'])} & {ci(m['recall'])} & {int((al & Echg).sum())}/{int(al.sum())} & {f3(o['FA']['est']) if o else '--'} & {ci(o['recall']) if o else '--'} \\\\")
    if k == "ccdc_trendTrue":
        L.append("\\midrule")
L += ["\\bottomrule", "\\end{tabular}"]
(G / "tab_pt.tex").write_text("\n".join(L) + "\n")
for k, nm in (("K4@0.1", "Kfour"), ("K0@0.1", "Kzero"), ("cusum", "Cusum"), ("mosum", "Mosum"), ("ccdc", "Ccdc"), ("ewma", "Ewma"), ("iqr", "Iqr"),
              ("cusum_norm", "CusumNorm"), ("mosum_norm", "MosumNorm"), ("K4@0.05", "KfourFive")):
    mac[f"pt{nm}FA"] = ci(PM[k]["FA"]); mac[f"pt{nm}Rec"] = ci(PM[k]["recall"])
    mac[f"pt{nm}FAest"] = f3(PM[k]["FA"]["est"]); mac[f"pt{nm}RecEst"] = f3(PM[k]["recall"]["est"])
best = P["criteria"]["H3_best_oracle"]
mac.update(ptBestOracle=KEYS[best], ptBestOracleRec=ci(orc[best]["recall"]), ptHthreeDiff=ci(P["criteria"]["H3_diff"]),
           ptHthree="met" if P["criteria"]["H3"] else "not met", ptHone="met" if P["criteria"]["H1"] else "not met",
           ptHtwo="met" if (P["criteria"]["H2_pt"] and len(C["H2_coffee_seasons_pass"]) >= 1) else "not met", ptHfive="met" if P["criteria"]["H5"] else "not met",
           coffeeHtwoSeasons=str(len(C["H2_coffee_seasons_pass"])))
mac["ptKfourDate"] = str(PM["K4@0.1"]["median_detect_date"])
T = P["H5_terciles"]; cuts = P["tercile_cuts_m2"]
mac.update(ptTerSmall=ci(T["0"]), ptTerMid=ci(T["1"]), ptTerLarge=ci(T["2"]), ptTerDiff=ci(P["H5_small_minus_large"]),
           ptTerCutA=f2(cuts[0] / 1e4), ptTerCutB=f2(cuts[1] / 1e4))
mac["ptBHlisted"] = str(P["BH"]["0.1"]["listed"]) + " and " + str(P["BH"]["0.2"]["listed"])
mac["ptRuntime"] = f"{P['runtime_s'] / 60:.0f}"; mac["ptRuntimeSec"] = f"{P['runtime_s']:.0f}"
mac["ptDiagRtwo"] = f"{D['olive']['R2_site_median_q'][1]:.2f}"; mac["ptDiagAcf"] = f"{D['olive']['lag1_acf_e_q'][1]:.2f}"
# budget actually spent: sum over cells of floor(alpha n_s) against the alarms raised
cell_v = zp["cell"][valid]; nb = np.bincount(cell_v); mac["ptBudget"] = f"{int(np.floor(0.1 * nb).sum()):,}".replace(",", "\\,")
mac["ptKfourAlarms"] = f"{PM['K4@0.1']['n_alarms']:,}".replace(",", "\\,"); mac["ptKzeroAlarms"] = f"{PM['K0@0.1']['n_alarms']:,}".replace(",", "\\,")


# ---------------- PT extra
rng_ = lambda ks: f"{pct(min(PM[k]['FA']['est'] for k in ks))}--{pct(max(PM[k]['FA']['est'] for k in ks))}"
mac.update(ptBaseRange=rng_(list(KEYS)), ptNormRange=rng_(["cusum_norm", "mosum_norm"]), ptTrendRange=rng_(["cusum_trendTrue", "mosum_trendTrue"]),
           ptDropRange=rng_(["cusum_drop", "mosum_drop"]),
           ptBaseRecRange=f"{pct(min(PM[k]['recall']['est'] for k in KEYS))}--{pct(max(PM[k]['recall']['est'] for k in KEYS))}",
           ptKzeroDate=str(PM["K0@0.1"]["median_detect_date"]), ptKfourHits=f"{PM['K4@0.1']['recall']['k']}/{PM['K4@0.1']['recall']['n']}")
cr = P["recall_by_crop"]
for key, nm in (("ALMOND", "Almond"), ("VINEYARD", "Vine"), ("TEMPORARY MEADOWS", "Meadow")):
    if key in cr:
        mac[f"ptCrop{nm}"] = f"{cr[key]['K4@0.1']}/{cr[key]['n']}"
orcU = {k: v["upper"]["recall"]["est"] for k, v in orc.items()}
mac["ptOracleUpperBest"] = f3(max(orcU.values())); _bu = max(orcU, key=orcU.get); mac["ptOracleUpperBestName"] = KEYS[_bu]; mac["ptOracleUpperBestFA"] = f3(orc[_bu]["upper"]["FA"]["est"])

# ---------------- injection
for nm, I in (("cof", IC), ("pt", IP)):
    if I is None:  # draft build before the olive injection has finished
        for k in ("InjKfour", "InjKzero", "InjBest", "InjBestPow", "InjDiff", "InjFA", "Hfour", "InjDelay", "InjNomBest", "InjRampKfour", "InjRampBest"):
            mac[f"{nm}{k}"] = "\\textbf{??}"
        continue
    c15 = I["curves"]["step_0.15"]; h4 = I["H4"]
    mac[f"{nm}InjKfour"] = f2(c15["power"]["K4"]); mac[f"{nm}InjKzero"] = f2(c15["power"]["K0"])
    mac[f"{nm}InjBest"] = KEYS[h4["best_oracle"]]; mac[f"{nm}InjBestPow"] = f2(c15["power"][h4["best_oracle"]])
    mac[f"{nm}InjDiff"] = ci(h4["diff"]); mac[f"{nm}InjFA"] = f3(c15["FA_K4_mean"]); mac[f"{nm}Hfour"] = "met" if h4["pass"] else "not met"
    mac[f"{nm}InjDelay"] = str(c15["delay_median_days"]["K4"])
    mac[f"{nm}InjKzeroFA"] = f3(c15["FA_K0_mean"])
    mac[f"{nm}InjNomBest"] = f2(max(c15["power_nominal"].values()))
    r15 = I["curves"]["ramp_0.15"]; mac[f"{nm}InjRampKfour"] = f2(r15["power"]["K4"]); mac[f"{nm}InjRampBest"] = f2(max(r15["power"][m] for m in KEYS))
    mac[f"{nm}InjUpperBest"] = f2(max(c15["power_oracle_upper"].values()))
    rr = I["rate10_step_0.15"]; mac[f"{nm}InjRateKfour"] = f2(rr["power"]["K4"]); mac[f"{nm}InjRateBest"] = f2(max(rr["power"][m] for m in KEYS))
    dl = [c15["delay_median_days"][m] for m in KEYS]; mac[f"{nm}InjDelayRange"] = f"{min(dl)}--{max(dl)}"
L = ["\\begin{tabular}{@{}lccc@{}}", "\\toprule", "Season & $R^2$ with site median & lag-one autocorrelation of $e_i$ & seasonal mean of $e_i$ \\\\", "\\midrule"]
for k, lab in (("coffee_S24", "Coffee 2024"), ("coffee_S25", "Coffee 2025"), ("olive", "Olive 2022--2023")):
    if k in D:
        q = D[k]; L.append(f"{lab} & {', '.join(f'{x:.2f}' for x in q['R2_site_median_q'])} & {', '.join(f'{x:.2f}' for x in q['lag1_acf_e_q'])} & {', '.join(f'{x:.2f}'.replace('-', '$-$') for x in q['mean_e_q'])} \\\\")
L += ["\\bottomrule", "\\end{tabular}"]
(G / "tab_diag.tex").write_text("\n".join(L) + "\n")
mac["Hfour"] = ("met" if (IC["H4"]["pass"] and IP["H4"]["pass"]) else "not met") if IP else "PENDING"
if IP:  # wording of the injection claim follows the confidence intervals of both crops
    lo = min(IC["H4"]["diff"]["lo"], IP["H4"]["diff"]["lo"])
    mac["coverInjClaim"] = "more often than" if lo > 0 else ("within a margin of 0.10 as often as" if IC["H4"]["pass"] and IP["H4"]["pass"] else "less often than")
else:
    mac["coverInjClaim"] = "\\textbf{??}"
# alarm rate among all 898 never-flagged coffee plots (all 100 random ones were verified stable)
pp = np.load(R / "pilot_plots.npz"); never = (z["sample"] == "") | (z["sample"] == "control")
for s_, S in (("A", "S24"), ("B", "S25")):
    for k, nm in (("K4@0.1", "Kfour"), ("K0@0.1", "Kzero")):
        a = pp[f"{S}__{k}"]; mac[f"cof{s_}{nm}Never"] = f3(a[never].mean())
mac["coffeeNever"] = str(int(never.sum()))
mac["cofBKzeroCtrl"] = S25["K0@0.1"]["FA_w"]["control"].replace("/", " of ")
mac["cofBKoneAlarms"] = str(PIL["seasons"]["S25"]["methods"]["K1@0.1"]["n_alarms_all"])
sites = z["site"]; mac["cofBudget"] = str(sum(int(np.floor(0.1 * (sites == u).sum())) for u in np.unique(sites)))
mac["cofKfourAlarmsA"] = str(int(pp["S24__K4@0.1"].sum())); mac["cofKfourAlarmsB"] = str(int(pp["S25__K4@0.1"].sum()))
# ---------------- addendum A1 (exploratory, post hoc)
A1 = json.load(open(R / "addendum_a1.json"))
ob = A1["olive_site_bounds"]; cb = A1["coffee_S24_site_bounds"]
mac.update(ptSiteBoundMin=f3(ob["min"]), ptSiteBoundMax=f3(ob["max"]), ptSiteAbove=str(ob["n_above_pooled"]),
           cofSiteBoundMin=f3(cb["min"]), cofSiteBoundMax=f3(cb["max"]), cofSitePiMax=f2(max(cb["pi_site"].values())),
           cofPiUpper=f3(A1["coffee_pi_upper"]["pi_upper"]), cofBoundUpper=f3(A1["coffee_pi_upper"]["bound_upper"]),
           cofStratUpper=f3(A1["coffee_pi_upper"]["stratum_upper"]),
           ptKtwoDead=f"{A1['olive_K2']['sites_cannot_alarm']} of {A1['olive_K2']['n_sites']}", cofKtwoDead=str(A1["coffee_S24_K2"]["sites_cannot_alarm"]),
           ptCellFAmax=f3(A1["olive_cell_FA_K4"]["max"]), ptCellFAmed=f3(A1["olive_cell_FA_K4"]["median"]), ptNearN=str(A1["olive_equal_treatment"]["cuts"]["n_near"]),
           ptHistCutA=f"{A1['olive_equal_treatment']['cuts']['history_slots'][0]:.0f}", ptHistCutB=f"{A1['olive_equal_treatment']['cuts']['history_slots'][1]:.0f}",
           tiesTotal=str(A1["olive_ties"]["tied_candidates"] + A1["coffee_S24_ties"]["tied_candidates"] + A1["coffee_S25_ties"]["tied_candidates"]))
orf = lambda d: f"{d['OR']:.2f} [{d['lo']:.2f}, {d['hi']:.2f}]"
for meth, mn in (("K4@0.1", "Kfour"), ("cusum_norm", "CusumNorm")):
    E_ = A1["olive_equal_treatment"][meth]
    mac[f"ptEq{mn}Area"] = orf(E_["area_small_vs_large"]); mac[f"ptEq{mn}Hist"] = orf(E_["history_few_vs_many"]); mac[f"ptEq{mn}Near"] = orf(E_["near_change_vs_other"])
    mac[f"ptEq{mn}NearRates"] = f"{pct(E_['near_change_vs_other']['rate1'])} and {pct(E_['near_change_vs_other']['rate0'])}"
L = ["\\begin{tabular}{@{}lcccc@{}}", "\\toprule", "Contrast (within cells) & \\multicolumn{2}{c}{K4 at $\\alpha=0.10$} & \\multicolumn{2}{c}{CuSum, normalised} \\\\",
     "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}", " & alarm rates & MH odds ratio [95\\% CI] & alarm rates & MH odds ratio [95\\% CI] \\\\", "\\midrule"]
labs = (("area_small_vs_large", "smallest vs largest area tercile"), ("history_few_vs_many", "fewest vs most clear history dates"),
        ("near_change_vs_other", "within 10 m of a declared change vs other"))
for k, lab in labs:
    a = A1["olive_equal_treatment"]["K4@0.1"][k]; b = A1["olive_equal_treatment"]["cusum_norm"][k]
    L.append(f"{lab} & {a['rate1']:.3f} / {a['rate0']:.3f} & {orf(a)} & {b['rate1']:.3f} / {b['rate0']:.3f} & {orf(b)} \\\\")
L += ["\\bottomrule", "\\end{tabular}"]
(G / "tab_a1.tex").write_text("\n".join(L) + "\n")
T3 = {S: C["seasons"][S]["methods"]["K4@0.1_terciles"] for S in ("S24", "S25")}
mac["cofTerA"] = ", ".join(T3["S24"][k]["FA_unweighted"] for k in ("0", "1", "2")); mac["cofTerB"] = ", ".join(T3["S25"][k]["FA_unweighted"] for k in ("0", "1", "2"))
# ---------------- addendum A3 (exploratory, post hoc)
A3 = json.load(open(R / "addendum_a3.json"))
tm = A3["coffee_loss_timing"]
mac["cofLateA"] = str(tm["S24"]["events_below_m015_late_history"]); mac["cofEarlyA"] = str(tm["S24"]["events_below_m015_early_season"])
rev = z["review"]; decided_ns = ~np.isin(rev, ["", "unclear", "not_reviewed", "stable_coffee"])
for s_, S in (("A", "S24"), ("B", "S25")):
    Ev = np.isin(rev, ["lost_from_2024", "temporary_2024"]) if S == "S24" else (rev == "lost_from_2025")
    a = pp[f"{S}__K4@0.1"].astype(bool)
    mac[f"cofKfourOnEv{s_}"] = str(int((a & Ev).sum())); mac[f"cofKfourOnOther{s_}"] = str(int((a & decided_ns & ~Ev).sum()))
csb = A3["coffee_site_bounds"]
mac.update(cofSiteBoundMin=f3(csb["min"]), cofSiteBoundMax=f3(csb["max"]), cofSiteBoundMaxUp=f3(csb["max_upper"]))
am = csb["sites"][csb["argmax"]]; mac["cofSitePiMax"] = f2(am["nc_decided"] / am["n"]); mac["cofSitePiMaxWords"] = f"{am['nc_decided']} of its {am['n']}"
# ablations, precision, fitted counts, site size, design simulation (A3; exploratory, post hoc)
inj = A3["injection"]; ore = A3["olive_real"]
mac["abMosumDropCof"] = f2(inj["coffee_step_0.15"]["power"]["mosum_drop_oracle"])
mac["abDropBestPt"] = f2(max(inj["pt_step_0.15"]["power"][f"{m}_drop_oracle"] for m in ("cusum", "mosum", "ewma")))
mac["abDropBestCof"] = f2(max(inj["coffee_step_0.15"]["power"][f"{m}_drop_oracle"] for m in ("cusum", "mosum", "ewma")))
mac["abMOracleCof"] = f2(inj["coffee_step_0.15"]["power"]["M_oracle"]); mac["abMOraclePt"] = f2(inj["pt_step_0.15"]["power"]["M_oracle"])
costs = [inj[f"{w}_{sh}_0.15"]["power"]["M_oracle"] - inj[f"{w}_{sh}_0.15"]["power"]["K4"] for w in ("coffee", "pt") for sh in ("step", "ramp")]
mac["abCostRange"] = f"{100 * min(costs):.0f}--{100 * max(costs):.0f}"
mac["abMOracleRealPt"] = f3(ore["M_oracle"]["recall"]["est"]); mac["abMosumDropRealPt"] = f3(ore["mosum_drop_oracle"]["recall"]["est"])
cr_ = A3["coffee_real"]
mac["abCusumDropRealCof"] = f"{cr_['S24']['cusum_drop_oracle']['hits'] + cr_['S25']['cusum_drop_oracle']['hits']}/24"
mac["abMOracleRealCof"] = f"{cr_['S24']['M_oracle']['hits'] + cr_['S25']['M_oracle']['hits']}/24"
mac["ptOracleBoundMosum"] = f3(P["oracle_at_bound"]["mosum"]["recall"]["est"]); mac["ptOracleBoundMosumFA"] = f3(P["oracle_at_bound"]["mosum"]["FA"]["est"])
mac["ptKfourOnChanges"] = str(ore["K4@0.1"]["on_changes"]); mac["ptKfourPrec"] = f"{100 * ore['K4@0.1']['precision']:.1f}\\%"
mac["ptKzeroOnChanges"] = str(ore["K0@0.1"]["on_changes"])
fo = A3["fitted"]["olive"]; fa_, fb_ = A3["fitted"]["coffee_S24"], A3["fitted"]["coffee_S25"]
mac["fitSummary"] = (f"all coffee plots except {fa_['n_valid'] - fa_['ewma']} (EWMA, 2024), {fb_['n_valid'] - fb_['cusum']} (CuSum and MoSum, 2025) and {fb_['n_valid'] - fb_['ewma']} (EWMA, 2025), "
                     f"and all but {fo['n_valid'] - fo['cusum']} (CuSum, MoSum), {fo['n_valid'] - fo['ewma']} (EWMA), {fo['n_valid'] - fo['iqr']} (IQR) and "
                     f"{fo['n_valid'] - fo['ccdc']} (CCDC) of the " + f"{fo['n_valid']:,}".replace(",", "\\,") + " olive parcels; unfitted plots are never alarmed")
sz = A3["site_size_2560"]
mac.update(szFA=f3(sz["FA"]["est"]), szRec=f3(sz["recall_all_changed"]["k"] / sz["recall_all_changed"]["n"]), szPow=f2(sz["power_step_0.15"]),
           szN=str(sz["n_subcells"]), szNB=str(sz["n_subcells_with_budget"]))
DS = json.load(open(R / "design_sim.json"))
mac["dsZsixFA"] = f"{DS['iid']['Z_h6_linear_FA']:.3f} and {DS['ar1_shock_heavy']['Z_h6_linear_FA']:.3f}"
mac["dsZsixRec"] = f"{DS['iid']['Z_h6_linear_recall']:.2f} and {DS['ar1_shock_heavy']['Z_h6_linear_recall']:.2f}"
mac["dsGreedyRec"] = f2(DS["ar1_shock_heavy"]["Z_h6_greedy_recall"])
L = ["\\begin{tabular}{@{}lcccc@{}}", "\\toprule", " & \\multicolumn{2}{c}{FA / recall, i.i.d. noise} & \\multicolumn{2}{c}{FA / recall, AR(1), heavy tails, site shock} \\\\",
     "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}", "Candidate rule & greedy & linear & greedy & linear \\\\", "\\midrule"]
for k, lab in (("M_h5", "$M_i\\ge5$ (K4b)"), ("Z_h4", "$Z_i\\ge4$"), ("Z_h6", "$Z_i\\ge6$ (K4)"), ("Z_h8", "$Z_i\\ge8$")):
    cells = []
    for case in ("iid", "ar1_shock_heavy"):
        for sch in ("greedy", "linear"):
            cells.append(f"{DS[case][f'{k}_{sch}_FA']:.3f} / {DS[case][f'{k}_{sch}_recall']:.2f}")
    L.append(f"{lab} & " + " & ".join(cells) + " \\\\")
L.append(f"K0 (season end) & \\multicolumn{{2}}{{c}}{{{DS['iid']['K0_FA']:.3f} / {DS['iid']['K0_recall']:.2f}}} & \\multicolumn{{2}}{{c}}{{{DS['ar1_shock_heavy']['K0_FA']:.3f} / {DS['ar1_shock_heavy']['K0_recall']:.2f}}} \\\\")
L += ["\\bottomrule", "\\end{tabular}"]
(G / "tab_sim.tex").write_text("\n".join(L) + "\n")
# ablation table (post hoc): real coffee losses, real olive changes and injected drops
L = ["\\begin{tabular}{@{}lcccccc@{}}", "\\toprule",
     " & Coffee, real & Olive, real & \\multicolumn{2}{c}{Coffee, injected 0.15} & \\multicolumn{2}{c}{Olive, injected 0.15} \\\\",
     "\\cmidrule(lr){2-2}\\cmidrule(lr){3-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}",
     "Monitor at the FA of K4 & losses (of 24) & recall [95\\% CI] & step & ramp & step & ramp \\\\", "\\midrule"]
cofhits = lambda k: f"{cr_['S24'][k]['hits'] + cr_['S25'][k]['hits']}"
rowsA = [("K4@0.1", "K4", "\\textbf{K4, budget (no labels)}"), ("Z_oracle", "Z_oracle", "season maximum of $Z_i$, label-tuned"),
         ("M_oracle", "M_oracle", "season maximum of $M_i$, label-tuned"),
         ("cusum_drop_oracle", "cusum_drop_oracle", "CuSum, drops only, label-tuned"), ("mosum_drop_oracle", "mosum_drop_oracle", "MoSum, drops only, label-tuned"),
         ("ewma_drop_oracle", "ewma_drop_oracle", "EWMA, drops only, label-tuned")]
for kr, ki, lab in rowsA:
    rec = ci(PM["K4@0.1"]["recall"]) if kr == "K4@0.1" else ci(ore[kr]["recall"])
    cof = str(k4p["hits"]) if kr == "K4@0.1" else cofhits(kr)
    vals = [f2(inj[f"{w}_{sh}_0.15"]["power"][ki]) for w in ("coffee", "pt") for sh in ("step", "ramp")]
    L.append(f"{lab} & {cof} & {rec} & " + " & ".join(vals) + " \\\\")
bestc = max(KEYS, key=lambda m: IC["curves"]["step_0.15"]["power"][m]); bestp = max(KEYS, key=lambda m: IP["curves"]["step_0.15"]["power"][m])
L.append(f"best two-sided standard monitor, label-tuned & -- & {ci(orc[best]['recall'])} & {f2(IC['curves']['step_0.15']['power'][bestc])} & {f2(max(IC['curves']['ramp_0.15']['power'][m] for m in KEYS))} & {f2(IP['curves']['step_0.15']['power'][bestp])} & {f2(max(IP['curves']['ramp_0.15']['power'][m] for m in KEYS))} \\\\")
L += ["\\bottomrule", "\\end{tabular}"]
mac["abZOracleCof"] = f2(inj["coffee_step_0.15"]["power"]["Z_oracle"]); mac["abZOraclePt"] = f2(inj["pt_step_0.15"]["power"]["Z_oracle"])
mac["abZOracleRealPt"] = f3(ore["Z_oracle"]["recall"]["est"])
mac["abMosumDropRealCof"] = f"{cofhits('mosum_drop_oracle')}/24"; mac["abCusumDropRealCofWords"] = f"{cofhits('cusum_drop_oracle')} against {k4p['hits']} of {k4p['n']}"; mac["abZOracleRealCof"] = f"{cofhits('Z_oracle')}/24"
mac["abMosumDropRampCof"] = f2(inj["coffee_ramp_0.15"]["power"]["mosum_drop_oracle"]); mac["cofInjRampKfourB"] = f2(inj["coffee_ramp_0.15"]["power"]["K4"])
_lt = tm["S24"]["events_below_m015_late_history"] + tm["S25"]["events_below_m015_late_history"]
_ea = tm["S24"]["events_below_m015_early_season"] + tm["S25"]["events_below_m015_early_season"]
mac["cofLateAll"] = str(_lt); mac["cofEarlyAll"] = str(_ea)
(G / "tab_ablation.tex").write_text("\n".join(L) + "\n")
mac["ptMaxShare"] = f3(A1["olive_site_bounds"]["pooled_max_share"])
_d = dt.date.fromisoformat(str(PM["K4@0.1"]["median_detect_date"])); mac["ptKfourDateLong"] = f"{_d.day} {_d.strftime('%B')} {_d.year}"
_pr = [ore[f"oracle_{m}"]["precision"] for m in KEYS]; mac["ptOraclePrecRange"] = f"{100 * min(_pr):.1f}--{100 * max(_pr):.1f}\\%"
# percentages for the abstract
P1 = lambda x: f"{100 * x:.0f}\\%"
mac.update(absCofKfourA=f"{100 * S24['K4@0.1']['FA_w']['est']:.1f}\\%", absCofKfourB=f"{100 * S25['K4@0.1']['FA_w']['est']:.1f}\\%",
           absPtKfour=f"{100 * PM['K4@0.1']['FA']['est']:.1f}\\%", absPtKfourRec=P1(PM["K4@0.1"]["recall"]["est"]), absPtBestRec=P1(orc[best]["recall"]["est"]),
           absCofInj=P1(IC["curves"]["step_0.15"]["power"]["K4"]), absPtInj=P1(IP["curves"]["step_0.15"]["power"]["K4"]),
           absCofInjBest=P1(IC["curves"]["step_0.15"]["power"][IC["H4"]["best_oracle"]]), absPtInjBest=P1(IP["curves"]["step_0.15"]["power"][IP["H4"]["best_oracle"]]),
           absCofM=P1(inj["coffee_step_0.15"]["power"]["M_oracle"]), absPtM=P1(inj["pt_step_0.15"]["power"]["M_oracle"]),
           absCofDrop=P1(max(inj["coffee_step_0.15"]["power"][f"{m}_drop_oracle"] for m in ("cusum", "mosum", "ewma"))),
           absPtDrop=P1(max(inj["pt_step_0.15"]["power"][f"{m}_drop_oracle"] for m in ("cusum", "mosum", "ewma"))))
# further preregistered exploratory results (alpha = 0.05 rules, K2, EWMA drops only) and per-site coffee FA
S24f, S25f = C["seasons"]["S24"]["methods"], C["seasons"]["S25"]["methods"]
VNx = json.load(open(R / "vine_main.json"))["methods"] if (R / "vine_main.json").exists() else {}
L = ["\\begin{tabular}{@{}lcccccc@{}}", "\\toprule", "Rule & Coffee 2024: FA, losses & Coffee 2025: FA, losses & Olive: FA & Olive: recall & Vineyard: FA & Vineyard: recall \\\\", "\\midrule"]
for k, lab in (("K4@0.05", "K4, $\\alpha=0.05$"), ("K0@0.05", "K0, $\\alpha=0.05$"), ("K4b@0.05", "K4b, $\\alpha=0.05$"), ("K2@0.05", "K2, $\\alpha=0.05$"),
               ("K2@0.1", "K2, $\\alpha=0.10$"), ("K4b@0.1", "K4b, $\\alpha=0.10$"), ("ewma_drop", "EWMA, drops only"),
               ("cusum_drop", "CuSum, drops only"), ("mosum_drop", "MoSum, drops only"), ("cusum_trendTrue", "CuSum, with trend"), ("mosum_trendTrue", "MoSum, with trend")):
    a, b, o = S24f.get(k), S25f.get(k), PM.get(k)
    ca = f"{f3(a['FA_w']['est'])}, {a['hits']}/{a['events']}" if a else "--"; cb_ = f"{f3(b['FA_w']['est'])}, {b['hits']}/{b['events']}" if b else "--"
    v_ = VNx.get(k)
    L.append(f"{lab} & {ca} & {cb_} & {ci(o['FA']) if o else '--'} & {ci(o['recall']) if o else '--'} & {f3(v_['FA']['est']) if v_ else '--'} & {f3(v_['recall']['est']) if v_ else '--'} \\\\")
L += ["\\bottomrule", "\\end{tabular}"]
(G / "tab_explo.tex").write_text("\n".join(L) + "\n")
Vc = z["review"] == "stable_coffee"; Wc = np.where(z["sample"] == "control", 898 / 100, 1.0)
sfa = []
for S in ("S24", "S25"):
    a = pp[f"{S}__K4@0.1"].astype(bool)
    for u in np.unique(z["site"]):
        m = Vc & (z["site"] == u)
        if m.sum() >= 5:
            sfa.append((Wc[m] * a[m]).sum() / Wc[m].sum())
mac["cofSiteFARange"] = f"{min(sfa):.3f}--{max(sfa):.3f}"
# ---------------- vineyard replication (PREREGISTRATION_V2) and A4 rules
VN = json.load(open(R / "vine_main.json")) if (R / "vine_main.json").exists() else None
A4 = json.load(open(R / "addendum_a4.json")) if (R / "addendum_a4.json").exists() else None
if VN:
    VM = VN["methods"]; VO = VN["oracle_at_K4"]; VC = VN["criteria"]
    base_fa += [VM[k]["FA"]["est"] for k in KEYS]; nom_fa += [VM[k]["FA"]["est"] for k in ("cusum", "mosum")]   # all three data sets
    mac["diagRange"] = f"{pct(min(base_fa))}--{pct(max(base_fa))}"; mac["cusumMosumRange"] = f"{pct(min(nom_fa))}--{pct(max(nom_fa))}"
    zv = np.load(R / "vine_series.npz"); vv = np.load(R / "vine_scores.npz")["valid"]
    cyv = np.concatenate([np.isfinite(zv["ndvi"][:, 24 * k:24 * (k + 1)]).sum(1) for k in range(3)])
    th = lambda n: f"{n:,}".replace(",", "\\,")
    mac.update(vnCells=str(VN["n_cells"]), vnKept=th(int(zv["kept"].sum())), vnChanged=str(int(zv["changed"].sum())), vnValid=th(VN["n_valid"]),
               vnKeptValid=th(VN["n_V"]), vnChangedValid=str(VN["n_E"]), vnPi=f"{VN['pi_hat']:.4f}", vnBound=f3(VN["bound"]),
               vnAreaMed=f2(np.median(zv["area"]) / 1e4), vnClearMed=f"{int(np.median(cyv))}", vnMaxShare=f3(VN["max_share"]),
               vnSiteBoundMin=f3(VN["site_bounds"]["min"]), vnSiteBoundMax=f3(VN["site_bounds"]["max"]))
    ok = lambda b: "met" if b in (True, "True") else "not met"
    mac.update(vnVone=ok(VC["V1"]), vnVtwo=ok(VC["V2"]), vnVthree=ok(VC["V3"]), vnVfour=ok(VC["V4"]), vnVfive=ok(VC.get("V5", False)), vnVsix=ok(VC["V6"]))
    for k, nm in (("cusum", "Cusum"), ("mosum", "Mosum"), ("PD", "PD"), ("NQ", "NQ"), ("K4@0.1", "Kfour"), ("K0@0.1", "Kzero"), ("K4_Mondrian", "Mond"),
                  ("cusum_norm", "CusumNorm"), ("mosum_norm", "MosumNorm")):
        mac[f"vn{nm}FA"] = ci(VM[k]["FA"]); mac[f"vn{nm}FAest"] = f3(VM[k]["FA"]["est"]); mac[f"vn{nm}RecEst"] = f3(VM[k]["recall"]["est"])
        mac[f"vn{nm}FAlo"] = f3(VM[k]["FA_97.5"]["lo"])
    mac["vnKfourRec"] = ci(VM["K4@0.1"]["recall"]); mac["vnKfourHits"] = f"{VM['K4@0.1']['recall']['k']}/{VM['K4@0.1']['recall']['n']}"
    mac["vnKfourOnChanges"] = str(VM["K4@0.1"]["on_changes"]); mac["vnKfourAlarms"] = th(VM["K4@0.1"]["alarms"])
    vb = VC["V4_best_oracle"]; mac["vnBestOracle"] = KEYS[vb]; mac["vnBestOracleRec"] = ci(VO[vb]["recall"]); mac["vnVfourDiff"] = f"{VC['V4_diff']['est']:.3f} [{VC['V4_diff']['lo']:.4f}, {VC['V4_diff']['hi']:.3f}]".replace("-", "$-$")  # four decimals: the lower limit is close to the margin
    mac["vnMOracleRec"] = f3(VO["M"]["recall"]["est"]); mac["vnZOracleRec"] = f3(VO["Z"]["recall"]["est"])
    mac["vnDropBestRec"] = f3(max(VO[f"{m}_drop"]["recall"]["est"] for m in ("cusum", "mosum", "ewma")))
    mac["vnMH"] = f"{VC['V6_MH']['OR']:.2f} [{VC['V6_MH']['lo']:.2f}, {VC['V6_MH']['hi']:.2f}]"
    vcr = VN["recall_by_crop"]
    for key, nm in (("ALMOND", "Almond"), ("TEMPORARY MEADOWS", "Meadow"), ("OLIVE VALLEY", "Olive")):
        if key in vcr:
            mac[f"vnCrop{nm}"] = f"{vcr[key]['K4@0.1']}/{vcr[key]['n']}"
    fk = [k for k in vcr if k.startswith("FALLOWING")]
    if fk:
        mac["vnCropFallow"] = f"{vcr[fk[0]]['K4@0.1']}/{vcr[fk[0]]['n']}"
    mt = VN["mondrian_terciles"]; mac["vnMondTer"] = ", ".join(f3(mt[t]["est"]) for t in ("0", "1", "2"))
    kt = VN["K4_terciles"]; mac["vnKfourTer"] = ", ".join(f3(kt[t]["est"]) for t in ("0", "1", "2"))
    if "injection" in VN:
        js, jr = VN["injection"]["step"], VN["injection"]["ramp"]
        mac.update(vnInjKfour=f2(js["power"]["K4"]), vnInjBest=KEYS[js["best_oracle"]], vnInjBestPow=f2(js["power"][f"oracle_{js['best_oracle']}"]),
                   vnVfiveDiff=ci(js["diff_vs_best"]), vnInjFA=f3(js["FA_K4_mean"]), vnInjM=f2(js["power"]["M_oracle"]), vnInjZ=f2(js["power"]["Z_oracle"]),
                   vnInjDropBest=f2(max(js["power"][f"oracle_{m}_drop"] for m in ("cusum", "mosum", "ewma"))),
                   vnInjPD=f2(js["power"]["PD"]), vnInjNQ=f2(js["power"]["NQ"]), vnInjMond=f2(js["power"]["K4_Mondrian"]),
                   vnInjRampKfour=f2(jr["power"]["K4"]), vnInjRampBest=f2(max(jr["power"][f"oracle_{m}"] for m in KEYS)))
    # vineyard table
    L = ["\\begin{tabular}{@{}lccccc@{}}", "\\toprule", " & & & & \\multicolumn{2}{c}{Label-tuned threshold at the FA of K4} \\\\", "\\cmidrule(lr){5-6}",
         "Monitor & FA on kept parcels & Recall of declared changes & Alarms on changes & FA & Recall \\\\", "\\midrule"]
    for k, lab, ok_ in (("cusum", "CuSum (nominal 0.05)", "cusum"), ("mosum", "MoSum (nominal 0.05)", "mosum"), ("ewma", "EWMA", "ewma"), ("ccdc", "CCDC-OLS", "ccdc"),
                        ("iqr", "IQR", "iqr"), ("cusum_norm", "CuSum, normalised", None), ("mosum_norm", "MoSum, normalised", None),
                        ("PD", "PD, per-date conformal, no budget", None), ("NQ", "NQ, neighbour quantile", None),
                        ("K0@0.1", "K0, season end", None), ("K4_Mondrian", "K4-Mondrian", None), ("K4@0.1", "\\textbf{K4, online (proposed)}", None)):
        m = VM[k]; o = VO.get(ok_) if ok_ else None
        L.append(f"{lab} & {ci(m['FA'])} & {ci(m['recall'])} & {m['on_changes']}/{m['alarms']} & {f3(o['FA']['est']) if o else '--'} & {ci(o['recall']) if o else '--'} \\\\")
    for ok_, lab in (("M", "season maximum of $M_i$, label-tuned"), ("Z", "season maximum of $Z_i$, label-tuned")):
        o = VO[ok_]
        L.append(f"{lab} & -- & -- & -- & {f3(o['FA']['est'])} & {ci(o['recall'])} \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    (G / "tab_vine.tex").write_text("\n".join(L) + "\n")
if A4:
    ac, ao, ai = A4["coffee"], A4["olive"], A4["injection_step_0.15"]
    for k, nm in (("PD", "PD"), ("NQ", "NQ"), ("K4_Mondrian", "Mond")):
        mac[f"aFour{nm}CofA"] = f3(ac["S24"][k]["FA_w"]["est"]); mac[f"aFour{nm}CofB"] = f3(ac["S25"][k]["FA_w"]["est"])
        mac[f"aFour{nm}Pt"] = f3(ao[k]["FA"]["est"]); mac[f"aFour{nm}PtRec"] = f3(ao[k]["recall"]["est"])
        mac[f"aFour{nm}InjCof"] = f2(ai["coffee"][k]["power"]); mac[f"aFour{nm}InjPt"] = f2(ai["olive"][k]["power"])
    mt = ao["K4_Mondrian"]["terciles"]; mac["aFourMondTerPt"] = ", ".join(f3(mt[t]["est"]) for t in ("0", "1", "2"))
    # label-free rules across data sets: false alarms, real changes and injected drops
    L = ["\\begin{tabular}{@{}lcccccccccc@{}}", "\\toprule",
         " & \\multicolumn{4}{c}{False-alarm rate on stable plots} & \\multicolumn{3}{c}{Real changes detected} & \\multicolumn{3}{c}{Power, injected 0.15 step} \\\\",
         "\\cmidrule(lr){2-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}",
         "Label-free rule & Coffee 2024 & Coffee 2025 & Olive & Vineyard & Coffee (of 24) & Olive & Vineyard & Coffee & Olive & Vineyard \\\\", "\\midrule"]
    for k, kv, lab in (("PD", "PD", "PD, per-date conformal, no budget"), ("NQ", "NQ", "NQ, neighbour quantile"),
                       ("K4_Mondrian", "K4_Mondrian", "K4-Mondrian (budget per area tercile)"), ("K4", "K4@0.1", "\\textbf{K4 (budget per site)}")):
        vfa = f3(VN["methods"][kv]["FA"]["est"]) if VN else "--"; vrc = f3(VN["methods"][kv]["recall"]["est"]) if VN else "--"
        vpw = f2(VN["injection"]["step"]["power"]["K4" if k == "K4" else k]) if VN and "injection" in VN else "--"
        hits = ac["S24"][k]["hits"] + ac["S25"][k]["hits"]
        L.append(f"{lab} & {f3(ac['S24'][k]['FA_w']['est'])} & {f3(ac['S25'][k]['FA_w']['est'])} & {f3(ao[k]['FA']['est'])} & {vfa} & "
                 f"{hits} & {f3(ao[k]['recall']['est'])} & {vrc} & {f2(ai['coffee'][k]['power'])} & {f2(ai['olive'][k]['power'])} & {vpw} \\\\")
    L += ["\\bottomrule", "\\end{tabular}"]
    mac["aFourNQCofHits"] = str(ac["S24"]["NQ"]["hits"] + ac["S25"]["NQ"]["hits"])
    mac["aFourNQPtRecEst"] = f3(ao["NQ"]["recall"]["est"])
    (G / "tab_labelfree.tex").write_text("\n".join(L) + "\n")
# abstract ranges over the three data sets
if VN and A4 and "injection" in VN:
    k4fa = [S24["K4@0.1"]["FA_w"]["est"], S25["K4@0.1"]["FA_w"]["est"], PM["K4@0.1"]["FA"]["est"], VN["methods"]["K4@0.1"]["FA"]["est"]]
    mac["absKfourRange"] = f"{100 * min(k4fa):.1f}\\%--{100 * max(k4fa):.1f}\\%"
    lf = [A4["coffee"][S][k]["FA_w"]["est"] for S in ("S24", "S25") for k in ("PD", "NQ")] + [A4["olive"][k]["FA"]["est"] for k in ("PD", "NQ")] + [VN["methods"][k]["FA"]["est"] for k in ("PD", "NQ")]
    mac["absLFmax"] = f"{100 * max(lf):.0f}\\%"
    ij = [IC["curves"]["step_0.15"]["power"]["K4"], IP["curves"]["step_0.15"]["power"]["K4"], VN["injection"]["step"]["power"]["K4"]]
    ib = [IC["curves"]["step_0.15"]["power"][IC["H4"]["best_oracle"]], IP["curves"]["step_0.15"]["power"][IP["H4"]["best_oracle"]],
          VN["injection"]["step"]["power"][f"oracle_{VN['injection']['step']['best_oracle']}"]]
    mac["absInjRange"] = f"{100 * min(ij):.0f}\\%--{100 * max(ij):.0f}\\%"; mac["absInjBestRange"] = f"{100 * min(ib):.0f}\\%--{100 * max(ib):.0f}\\%"
    rc = [PM["K4@0.1"]["recall"]["est"], VN["methods"]["K4@0.1"]["recall"]["est"]]
    mac["absDeclRec"] = f"{100 * min(rc):.0f}\\%" if round(100 * min(rc)) == round(100 * max(rc)) else f"{100 * min(rc):.0f}\\%--{100 * max(rc):.0f}\\%"
    dd = [P["criteria"]["H3_diff"]["est"], VN["criteria"]["V4_diff"]["est"]]
    mac["absDeclGap"] = f"{-100 * max(dd):.0f}" if round(100 * min(dd)) == round(100 * max(dd)) else f"{-100 * max(dd):.0f}--{-100 * min(dd):.0f}"
# ---------------- synthetic self-test and addendum A2 (exploratory)
ST = json.load(open(R / "selftest.json"))
rngf = lambda xs: f"{pct(min(xs))}--{pct(max(xs))}"
mac["stTrueWN"] = rngf([ST["A_iid"]["cusum_trendTrue"], ST["A_iid"]["mosum_trendTrue"]])
mac["stFalseWN"] = rngf([ST["A_iid"]["cusum_trendFalse"], ST["A_iid"]["mosum_trendFalse"]])
mac["stFalseAR"] = rngf([ST["B_ar1_shock"]["cusum_trendFalse"], ST["B_ar1_shock"]["mosum_trendFalse"]])
mac["stKzero"] = f"{ST['A_iid']['K0@0.1']:.3f} and {ST['B_ar1_shock']['K0@0.1']:.3f}"
A2 = json.load(open(R / "addendum_a2.json"))
lo_norm = [A2[S][k]["lo975"] for S in ("S24", "S25") for k in ("cusum_norm", "mosum_norm")]
mac["aTwoKzeroB"] = ci(A2["S25"]["K0@0.1"])
mac["aTwoNormLoMin"] = f3(min(lo_norm))
mac["aTwoKfourA"] = ci(A2["S24"]["K4@0.1"]); mac["aTwoKfourB"] = ci(A2["S25"]["K4@0.1"])
lo_nom = [A2[S][k]["lo"] for S in ("S24", "S25") for k in ("cusum", "mosum")]
mac["aTwoNomLoMin"] = f3(min(lo_nom))
(G / "numbers.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in mac.items()))
print(len(mac), "macros")
