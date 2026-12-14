rows = []
for name, E, nb in LINES:
    if name == "annihilation":
        continue                                                    # Doppler broadened, fitted with a free width
    row = lines_tab[lines_tab.E == E].iloc[0]
    for k, tag in ((D1, "1"), (D2, "2")):
        A, sA = row[f"cpd{tag}"] * spec[k].live / 86400, row[f"s_cpd{tag}"] * spec[k].live / 86400
        centre = float(cal[k].channel(E))
        sg = float(sigma_model[k](E)) / float(cal[k].gain(centre))
        lo_, hi_ = int(np.round(centre - 2.5 * sg)), int(np.round(centre + 2.5 * sg))
        N = spec[k].counts[lo_:hi_ + 1].sum()
        beta = TAU[k] * sg                                             # the tailed peak, whose top sits at the line energy
        mu_ = centre - G.emg_mode(0.0, sg, beta)
        frac = float(G.emg_cdf(hi_ + 0.5, mu_, sg, beta) - G.emg_cdf(lo_ - 0.5, mu_, sg, beta))
        B = max(N - frac * max(A, 0.0), 0.0)                           # continuum counts under the peak window
        rows.append({"line": f"{name} {E:.1f}", "detector": k, "A": A, "B": B, "sqrt(A+B)": np.sqrt(max(A, 0) + B),
                     "sqrt(A+2B)": np.sqrt(max(A, 0) + 2 * B), "fitted error": sA,
                     "predicted relative error (%)": 100 * np.sqrt(max(A, 0) + 2 * B) / A if A > 0 else np.nan,
                     "fitted relative error (%)": 100 * sA / A if A > 0 else np.nan})
pred = pd.DataFrame(rows)
pred["inside the two bounds"] = (pred["fitted error"] >= pred["sqrt(A+B)"]) & (pred["fitted error"] <= pred["sqrt(A+2B)"])   # strict, no tolerance
pred["miss (%)"] = np.where(pred["inside the two bounds"], 0.0,
                            100 * np.where(pred["fitted error"] < pred["sqrt(A+B)"], pred["fitted error"] / pred["sqrt(A+B)"] - 1,
                                           pred["fitted error"] / pred["sqrt(A+2B)"] - 1))
for k in (D1, D2):
    print(f"\n{k}, lines ordered from the worst predicted relative error to the best")
    table(pred[pred.detector == k].drop(columns="detector").sort_values("predicted relative error (%)", ascending=False), 2)
rank = pred.dropna()
print(f"\nrank correlation between predicted and fitted relative errors: {stats.spearmanr(rank['predicted relative error (%)'], rank['fitted relative error (%)'])[0]:.3f}; "
      f"{int(pred['inside the two bounds'].sum())} of {len(pred)} fitted errors lie strictly between sqrt(A+B) and sqrt(A+2B); "
      f"the others miss by {pred.loc[~pred['inside the two bounds'], 'miss (%)'].abs().min():.1f} to {pred.loc[~pred['inside the two bounds'], 'miss (%)'].abs().max():.1f} %")

pull = lambda a, sa, b, sb: (a - b) / np.hypot(sa, sb)
fano = resol.set_index("detector")
k40_row = k40.set_index("detector")
rows = [{"quantity": "Fano factor, DSPEC against Lynx", "x1": fano.loc[D1, "fano"], "s1": fano.loc[D1, "s_fano"], "x2": fano.loc[D2, "fano"], "s2": fano.loc[D2, "s_fano"]},
        {"quantity": "K-40 FWHM (keV), DSPEC against Lynx background", "x1": k40_row.loc[D1, "FWHM_keV"], "s1": k40_row.loc[D1, "sFWHM_keV"],
         "x2": k40_row.loc[D2, "FWHM_keV"], "s2": k40_row.loc[D2, "sFWHM_keV"]},
        {"quantity": "K-40 area, Lynx background: InterSpec against Table 1", "x1": ib.area_interspec, "s1": ib.s_area_interspec, "x2": ours, "s2": s_ours}]
pulls = pd.DataFrame(rows)
pulls["Z"] = [pull(r.x1, r.s1, r.x2, r.s2) for r in pulls.itertuples()]
print()
table(pulls, 3)
