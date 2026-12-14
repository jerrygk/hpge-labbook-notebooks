def net_table(names):
    rows = []
    b = gross[BACKGROUND]
    for k in names:
        g = gross[k]
        for line in ORDER:
            R, sR, z = G.net_rate(g.rate[line], g.s_rate[line], b.rate[line], b.s_rate[line])
            rows.append(dict(spectrum=k, line=line, gross_cpd=86400 * g.rate[line], s_gross_cpd=86400 * g.s_rate[line],
                             bkg_cpd=86400 * b.rate[line], s_bkg_cpd=86400 * b.s_rate[line],
                             net_cpd=86400 * R, s_net_cpd=86400 * sR, z=z))
    return pd.DataFrame(rows)


net = net_table([NEW_RUN, TWIN, "Norway 1", REFERENCE])
wide = net[net.spectrum.isin([NEW_RUN, TWIN])].pivot(index="line", columns="spectrum",
                                                     values=["net_cpd", "s_net_cpd", "z"]).reindex(ORDER)
print("net rates (counts per day of live time), their errors and significance z")
print(wide.round(1).to_string())

rm = REFERENCE_MATERIAL
t_y = (rm["measured_mid_date"] - rm["reference_date"]).days / 365.25
A_ref = {"K-40": rm["K40"], "Cs-137": (rm["Cs137"][0] * 2**(-t_y / 30.08), rm["Cs137"][1] * 2**(-t_y / 30.08)),
         "Th-232": rm["Th232"], "Ra-226": rm["Ra226"]}
get = lambda k, line: net[(net.spectrum == k) & (net.line == line)].iloc[0]
RATIO_LINES = [("Cs-137 661.7", "Cs-137"), ("Pb-212 238.6", "Th-232"), ("Tl-208 583.2", "Th-232"),
               ("Ac-228 911.2", "Th-232"), ("Pb-214 351.9", "Ra-226"), ("Bi-214 609.3", "Ra-226")]


def activity_ratio(k, line, act):
    # (A_X/A_K)_sample = (R_X/R_K)_sample / (R_X/R_K)_IAEA-385 * (A_X/A_K)_certificate
    # The same background run is subtracted in the sample and in IAEA-385, so its error enters once, through the
    # derivative of ln q with respect to each background rate, d ln q / d B_X = -1/X_s + 1/X_r, d ln q / d B_K = 1/K_s - 1/K_r.
    xs, ks, xr, kr = get(k, line), get(k, "K-40 1460.8"), get(REFERENCE, line), get(REFERENCE, "K-40 1460.8")
    q = (xs.net_cpd / ks.net_cpd) / (xr.net_cpd / kr.net_cpd)
    var_log = ((xs.s_gross_cpd / xs.net_cpd)**2 + (ks.s_gross_cpd / ks.net_cpd)**2
               + (xr.s_gross_cpd / xr.net_cpd)**2 + (kr.s_gross_cpd / kr.net_cpd)**2
               + (xs.s_bkg_cpd * (1 / xr.net_cpd - 1 / xs.net_cpd))**2
               + (ks.s_bkg_cpd * (1 / ks.net_cpd - 1 / kr.net_cpd))**2
               + (A_ref[act][1] / A_ref[act][0])**2 + (A_ref["K-40"][1] / A_ref["K-40"][0])**2)
    value = q * A_ref[act][0] / A_ref["K-40"][0]
    return value, value * np.sqrt(var_log)


rows = []
for line, act in RATIO_LINES:
    row = {"ratio": f"{act}/K-40 from {line}"}
    for k in (NEW_RUN, TWIN, "Norway 1"):
        v, sv = activity_ratio(k, line, act)
        row[k], row[f"s {k}"] = v, sv
    row[f"z (new - {TWIN})"] = (row[NEW_RUN] - row[TWIN]) / np.hypot(row[f"s {NEW_RUN}"], row[f"s {TWIN}"])
    rows.append(row)
act_ratios = pd.DataFrame(rows)
print("\nactivity ratios (Bq per Bq of K-40), calibrated with IAEA-385 in the same geometry, no masses needed")
table(act_ratios, 4)
print("(the z column ignores that both runs share the background and IAEA-385 runs, so it is conservative)")
print(f"for comparison IAEA-385 itself: Cs-137/K-40 = {A_ref['Cs-137'][0] / A_ref['K-40'][0]:.4f}, "
      f"Th-232/K-40 = {A_ref['Th-232'][0] / A_ref['K-40'][0]:.4f}, Ra-226/K-40 = {A_ref['Ra-226'][0] / A_ref['K-40'][0]:.4f}")
