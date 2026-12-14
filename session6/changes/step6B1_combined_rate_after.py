NET = pd.read_csv(S5_RESULTS / "s5_net_rates.csv")
T_LIVE = {"Norway 1": 2.750, "Norway 2": 3.974, "session 5": 1.956, "bkg": 2.936}   # live times in days
PLINES = {"Cs": "Cs-137 661.7", "K": "K-40 1460.8"}


def proj_rate(spectrum, line):
    q = NET[(NET.spectrum == spectrum) & (NET.line == PLINES[line])].iloc[0]
    return q.gross_cpd, q.s_gross_cpd, q.bkg_cpd, q.s_bkg_cpd


def proj_z(add_n1, add_bkg, combine_norway2, shared_background, n=200_000, seed=1):
    # Z of the Cs/K net-rate-ratio difference after add_n1 more days on Norway 1 and add_bkg more on the background
    rng = np.random.default_rng(seed)
    drawn = {}
    for line in PLINES:
        g1, s1, b, sb = proj_rate("Norway 1", line)
        g2, s2, _, _ = proj_rate("Norway 2", line)
        if combine_norway2:                                   # both counts of the Norway 2 pot, weighted by live time
            g2b, s2b, _, _ = proj_rate("session 5", line)
            w = np.array([T_LIVE["Norway 2"], T_LIVE["session 5"]]) / (T_LIVE["Norway 2"] + T_LIVE["session 5"])
            g2 = float(w @ [g2, g2b])
            s2 = float(np.hypot(*(w * [s2, s2b])))            # variance of a weighted sum, w1^2 s1^2 + w2^2 s2^2
        s1 = s1 * np.sqrt(T_LIVE["Norway 1"] / (T_LIVE["Norway 1"] + add_n1))
        sb = sb * np.sqrt(T_LIVE["bkg"] / (T_LIVE["bkg"] + add_bkg))
        b1 = rng.normal(b, sb, n)
        b2 = b1 if shared_background else rng.normal(b, sb, n)
        drawn[line] = (rng.normal(g1, s1, n) - b1, rng.normal(g2, s2, n) - b2)
    r1, r2 = drawn["Cs"][0] / drawn["K"][0], drawn["Cs"][1] / drawn["K"][1]
    d = r1 - r2
    return dict(r1=float(np.median(r1)), s_r1=float(np.std(r1)), r2=float(np.median(r2)), s_r2=float(np.std(r2)),
                Z=float(d.mean() / d.std()))


ADD_N1, ADD_BKG = 2.75, 3.5      # planned slots on the shared basement detector (16 November 2026)
proj = []
for label, a1, ab, comb in (("now, Norway 2 one run (Norway 1 2.75 d, Norway 2 3.97 d, background 2.94 d)", 0, 0, False),
                            ("now, Norway 2 both runs (Norway 2 5.93 d)", 0, 0, True),
                            ("after the Norway 1 slot (Norway 1 5.50 d)", ADD_N1, 0, True),
                            ("after the background slot too (background 6.44 d)", ADD_N1, ADD_BKG, True)):
    for shared in (False, True):
        proj.append(dict(case=label, add_n1=a1, add_bkg=ab, background="shared" if shared else "independent",
                         **proj_z(a1, ab, comb, shared)))
proj = pd.DataFrame(proj)
proj.to_csv(RES / "ir_projection.csv", index=False)
table(proj, 3)
curve = pd.DataFrame([dict(add_n1=a, add_bkg=ab, shared=sh, Z=proj_z(a, ab, True, sh, n=60_000)["Z"])
                      for sh in (False, True) for ab in (0, ADD_BKG) for a in np.arange(0, 7.01, 0.25)])
curve.to_csv(RES / "ir_projection_curve.csv", index=False)
print("error factor of Norway 1 after its slot:", round(np.sqrt(2.750 / (2.750 + ADD_N1)), 3),
      " of the background:", round(np.sqrt(2.936 / (2.936 + ADD_BKG)), 3))
