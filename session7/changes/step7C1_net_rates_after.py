SAMPLE_LINES = [("Pb-210", 46.539, []), ("Am-241", 59.5409, []), ("Th-234", 63.29, []), ("Th-234 doublet", 92.59, []),
                ("Ra-226 + U-235", 186.0, []), ("Pb-212", 238.632, [241.995]), ("Pb-214", 295.224, [300.087]),
                ("Pb-214", 351.932, []), ("Tl-208", 583.187, []), ("Bi-214", 609.321, []), ("Cs-137", 661.657, []),
                ("Ac-228", 911.204, []), ("Ac-228", 968.971, [964.766]), ("Bi-214", 1120.294, []), ("K-40", 1460.820, []),
                ("Bi-214", 1764.491, []), ("Tl-208", 2614.511, []), ("Cs-134", 795.864, []), ("Co-60", 1332.492, [])]
gross = {}
for k, s in specs.items():
    rows = []
    for name, E, nb in SAMPLE_LINES:
        p, fit = G.fit_line_at(s, cals[k], E, sigma_keV, TAU, neighbours=nb)
        rows.append(dict(line=f"{name} {E:.1f}", rate=p["rate"], s_rate=p["s_rate"], area=p["A"], s_area=p["sA"],
                         E_fit=p["E_fit"], pval=p["pval"]))
    gross[k] = pd.DataFrame(rows).set_index("line")
net_rows = []
b = gross[BACKGROUND]
for k in specs:
    if k == BACKGROUND:
        continue
    g = gross[k]
    for line in g.index:
        R, sR, z = G.net_rate(g.loc[line, "rate"], g.loc[line, "s_rate"], b.loc[line, "rate"], b.loc[line, "s_rate"])
        net_rows.append(dict(spectrum=k, line=line, gross_cpd=86400 * g.loc[line, "rate"], s_gross_cpd=86400 * g.loc[line, "s_rate"],
                             bkg_cpd=86400 * b.loc[line, "rate"], s_bkg_cpd=86400 * b.loc[line, "s_rate"],
                             net_cpd=86400 * R, s_net_cpd=86400 * sR, z=z,
                             bkg_share_pct=100 * b.loc[line, "rate"] / g.loc[line, "rate"]
                             if g.loc[line, "rate"] > 2 * g.loc[line, "s_rate"] else np.nan))
net = pd.DataFrame(net_rows)
wide = net.pivot(index="line", columns="spectrum", values=["net_cpd", "s_net_cpd", "z", "bkg_share_pct"])
order = [f"{n} {E:.1f}" for n, E, _ in SAMPLE_LINES]
wide = wide.reindex(order)
print("net rates (counts per day of live time), their errors, significance z and the background share of the gross rate (%)")
print(wide.round(1).to_string())

def shared_bkg_ratio(a_, b_):
    # (G_a - B)/(G_b - B) with ONE background rate B subtracted from both: d ln q / d B = -1/N_a + 1/N_b,
    # so the background error enters once, with this weight, instead of twice as if the runs were independent.
    q = a_.net_cpd / b_.net_cpd
    var = (a_.s_gross_cpd / a_.net_cpd)**2 + (b_.s_gross_cpd / b_.net_cpd)**2 + (a_.s_bkg_cpd * (1 / b_.net_cpd - 1 / a_.net_cpd))**2
    return q, abs(q) * np.sqrt(var)


ratios = []
for line in order:
    n1 = net[(net.spectrum == "Norway 1") & (net.line == line)].iloc[0]
    n2 = net[(net.spectrum == "Norway 2") & (net.line == line)].iloc[0]
    ia_ = net[(net.spectrum == "IAEA-385") & (net.line == line)].iloc[0]
    if n1.z > 3 and n2.z > 3:
        r21 = shared_bkg_ratio(n2, n1)
        r1i = shared_bkg_ratio(n1, ia_) if ia_.z > 3 else (np.nan, np.nan)
        r2i = shared_bkg_ratio(n2, ia_) if ia_.z > 3 else (np.nan, np.nan)
        ratios.append(dict(line=line, N2_over_N1=r21[0], err=r21[1], N1_over_IAEA=r1i[0], err1=r1i[1],
                           N2_over_IAEA=r2i[0], err2=r2i[1]))
print("\nratios of net rates (same detector and geometry, so these are ratios of activity x mass)")
table(pd.DataFrame(ratios), 3)

# Ratios of two lines in the same sample do not depend on the sample mass, so they compare the
# composition of the samples even though the masses are not known.
pairs_mass_free = [("Cs-137 661.7", "K-40 1460.8"), ("Cs-137 661.7", "Pb-212 238.6"), ("Pb-214 351.9", "Pb-212 238.6"),
                   ("K-40 1460.8", "Pb-212 238.6")]
rows = []
for k in [k for k in specs if k != BACKGROUND]:
    row = {"spectrum": k}
    for a, b_ in pairs_mass_free:
        na = net[(net.spectrum == k) & (net.line == a)].iloc[0]
        nb_ = net[(net.spectrum == k) & (net.line == b_)].iloc[0]
        r_, sr_ = G.ratio(na.net_cpd, na.s_net_cpd, nb_.net_cpd, nb_.s_net_cpd)
        row[f"{a.split()[0]} / {b_.split()[0]}"] = f"{r_:.3f} +- {sr_:.3f}"
    rows.append(row)
print("\nmass-independent ratios of net rates within each sample")
print(pd.DataFrame(rows).to_string(index=False))
