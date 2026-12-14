rm = REFERENCE_MATERIAL
t_y = (rm["measured_mid_date"] - rm["reference_date"]).days / 365.25
A_ref = {"K-40": rm["K40"], "Cs-137": (rm["Cs137"][0] * 2**(-t_y / 30.08), rm["Cs137"][1] * 2**(-t_y / 30.08)),
         "Th-232": rm["Th232"], "Ra-226": rm["Ra226"], "Am-241": rm["Am241"],
         "Pb-210": (rm["Ra226"][0] + (rm["Pb210"][0] - rm["Ra226"][0]) * 2**(-t_y / 22.2), rm["Pb210"][1])}
print(f"IAEA-385 on {rm['measured_mid_date']} ({t_y:.2f} y after the reference date): "
      + ", ".join(f"{k} {v[0]:.2f} +- {v[1]:.2f}" for k, v in A_ref.items()) + " Bq/kg")
ens = G.load_ensdf()
I = lambda nuc, E: float(ens.loc[(ens.source_name == nuc) & np.isclose(ens.E_keV, E, atol=1e-3), "I_pct"].iloc[0]) / 100
get = lambda k, line: net[(net.spectrum == k) & (net.line == line)].iloc[0]
ref_name = rm["name"]
K = get(ref_name, "K-40 1460.8")

print("\nefficiency relative to 1460.8 keV, from IAEA-385 (upper limits at 2 standard deviations where not detected)")
rows = []
for nuc, line, E, act in [("Cs-137", "Cs-137 661.7", 661.657, "Cs-137"), ("Pb-212", "Pb-212 238.6", 238.632, "Th-232"),
                          ("Tl-208", "Tl-208 583.2", 583.187, "Th-232"), ("Am-241", "Am-241 59.5", 59.5409, "Am-241"),
                          ("Pb-210", "Pb-210 46.5", 46.539, "Pb-210")]:
    Iy = I(nuc, E) * (0.3594 if nuc == "Tl-208" else 1.0)          # Tl-208 is fed in 35.94 % of Th-232 chain decays
    expect_per_eff = K.net_cpd * (A_ref[act][0] * Iy) / (A_ref["K-40"][0] * I("K-40", 1460.820))
    x = get(ref_name, line)
    if x.z > 3:
        r_, sr_ = G.ratio(x.net_cpd, x.s_net_cpd, expect_per_eff, expect_per_eff * np.sqrt((K.s_net_cpd / K.net_cpd)**2
                          + (A_ref[act][1] / A_ref[act][0])**2 + (A_ref["K-40"][1] / A_ref["K-40"][0])**2))   # with the K-40 certificate uncertainty
        rows.append(dict(line=line, measured_cpd=x.net_cpd, s_cpd=x.s_net_cpd, efficiency_ratio=f"{r_:.2f} +- {sr_:.2f}"))
    else:
        rows.append(dict(line=line, measured_cpd=x.net_cpd, s_cpd=x.s_net_cpd,
                         efficiency_ratio=f"< {(max(x.net_cpd, 0) + 2 * x.s_net_cpd) / expect_per_eff:.2f}"))
table(pd.DataFrame(rows), 1)

print("\nactivity ratios of the sediments, calibrated with IAEA-385 in the same geometry (no masses needed)")
rows = []
for k in [k for k in specs if roles[k] == "sample"]:
    row = {"sample": k}
    for line, act in [("Cs-137 661.7", "Cs-137"), ("Pb-212 238.6", "Th-232"), ("Tl-208 583.2", "Th-232"),
                      ("Pb-214 351.9", "Ra-226"), ("Bi-214 609.3", "Ra-226")]:
        xs, ks, xr, kr = get(k, line), get(k, "K-40 1460.8"), get(ref_name, line), K
        # same background run subtracted in the sample and in IAEA-385: its error enters once (as in the counting-time notebook)
        q = (xs.net_cpd / ks.net_cpd) / (xr.net_cpd / kr.net_cpd)
        var_log = ((xs.s_gross_cpd / xs.net_cpd)**2 + (ks.s_gross_cpd / ks.net_cpd)**2
                   + (xr.s_gross_cpd / xr.net_cpd)**2 + (kr.s_gross_cpd / kr.net_cpd)**2
                   + (xs.s_bkg_cpd * (1 / xr.net_cpd - 1 / xs.net_cpd))**2
                   + (ks.s_bkg_cpd * (1 / ks.net_cpd - 1 / kr.net_cpd))**2
                   + (A_ref[act][1] / A_ref[act][0])**2 + (A_ref["K-40"][1] / A_ref["K-40"][0])**2)
        val = q * A_ref[act][0] / A_ref["K-40"][0]
        s_val = val * np.sqrt(var_log)
        row[f"{act}/K-40 from {line.split()[0]} {line.split()[1]}"] = f"{val:.4f} +- {s_val:.4f}"
    rows.append(row)
with pd.option_context("display.width", 250):
    print(pd.DataFrame(rows).set_index("sample").T.to_string())
print(f"\nfor comparison IAEA-385 itself: Cs-137/K-40 = {A_ref['Cs-137'][0] / A_ref['K-40'][0]:.4f}, "
      f"Th-232/K-40 = {A_ref['Th-232'][0] / A_ref['K-40'][0]:.4f}, Ra-226/K-40 = {A_ref['Ra-226'][0] / A_ref['K-40'][0]:.4f}")
