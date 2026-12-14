LIMIT_LINES = ["Pb-210 46.5", "Am-241 59.5", "Th-234 63.3", "Th-234 doublet 92.6", "Cs-134 795.9", "Co-60 1332.5",
               "Bi-214 1764.5", "Tl-208 2614.5"]


def currie(k, line):
    # Currie decision threshold and detection limit for one line in spectrum k
    g, cal, s = gross[k].loc[line], cals[k], specs[k]
    x_e = float(cal.channel(g.E))
    fw = G.fwhm_model(g.E, *WT) / float(cal.gain(x_e))                 # FWHM in channels
    sig = g.sigma_ch
    beta = TAU * sig
    mode_minus_mu = G.emg_mode(0.0, sig, beta)                         # where the peak top sits relative to mu
    lo, hi = -1.25 * fw - mode_minus_mu, 1.25 * fw - mode_minus_mu     # ROI around the mode, relative to mu
    f = float(G.emg_cdf(hi, 0.0, sig, beta) - G.emg_cdf(lo, 0.0, sig, beta))
    B = max(g.cont_per_ch, 0.0) * 2.5 * fw
    L_C, L_D = 2.33 * np.sqrt(B), 2.71 + 4.65 * np.sqrt(B)
    return dict(B=B, f=f, L_C=L_C, L_D=L_D, LD_cpd=86400 * L_D / (f * s.live), b_per_day=86400 * B / s.live)


rows = []
for line in LIMIT_LINES:
    co, cn = currie(TWIN, line), currie(NEW_RUN, line)
    pred = (2.71 + 4.65 * np.sqrt(co["b_per_day"] * T_NEW / 86400)) / (T_NEW / 86400) / \
           ((2.71 + 4.65 * np.sqrt(co["b_per_day"] * T_OLD / 86400)) / (T_OLD / 86400))
    rows.append(dict(line=line, B_old=co["B"], B_new=cn["B"], f=cn["f"], LD_old_cpd=co["LD_cpd"], LD_new_cpd=cn["LD_cpd"],
                     ratio=cn["LD_cpd"] / co["LD_cpd"], ratio_pred_same_b=pred,
                     net_old_cpd=get(TWIN, line).net_cpd, net_new_cpd=get(NEW_RUN, line).net_cpd))
limits = pd.DataFrame(rows)
table(limits, 2)

fig, axes = plt.subplots(1, 2, figsize=(13, 4))
ax = axes[0]
x = np.arange(len(limits))
ax.bar(x - 0.2, limits.LD_old_cpd, 0.4, color="tab:blue", label=f"{TWIN} ({T_OLD / 86400:.2f} d)")
ax.bar(x + 0.2, limits.LD_new_cpd, 0.4, color="tab:red", label=f"{NEW_RUN} ({T_NEW / 86400:.2f} d)")
ax.set(xticks=x, ylabel="detection limit (counts per day)", title="Currie detection limit of the gross line rate")
ax.set_xticklabels(limits.line, rotation=40, ha="right", fontsize=8)
ax.legend(fontsize=8)
ax = axes[1]
tt = np.geomspace(0.1, 40, 200)
for line, col in (("Am-241 59.5", "tab:purple"), ("Cs-134 795.9", "tab:green"), ("Co-60 1332.5", "tab:brown")):
    bd = currie(TWIN, line)["b_per_day"]
    f = currie(TWIN, line)["f"]
    ax.loglog(tt, (2.71 + 4.65 * np.sqrt(bd * tt)) / (f * tt), color=col, label=line)
    ax.plot([T_OLD / 86400, T_NEW / 86400], [currie(TWIN, line)["LD_cpd"], currie(NEW_RUN, line)["LD_cpd"]], "o", color=col)
ax.loglog(tt, 30 / np.sqrt(tt), "k:", lw=0.8, label=r"slope $t^{-1/2}$")
ax.loglog(tt, 30 / tt, "k--", lw=0.8, label=r"slope $t^{-1}$")
for T in (T_NEW, T_OLD):
    ax.axvline(T / 86400, color="0.6", lw=0.6)
ax.set(xlabel="live time (days)", ylabel="detection limit (counts per day)",
       title="how the limit falls with counting time (dots: the two runs)")
ax.legend(fontsize=7)
fig.tight_layout(); save(fig, "detection_limits"); plt.show()
