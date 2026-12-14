"""Quick checks for hpge_analysis.py. Run with:  python3 code/test_hpge_analysis.py
(also works with pytest). Each test prints one line; any failure raises AssertionError."""
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import hpge_analysis as H

RAW = H.ROOT / "data" / "raw"


def test_readers_agree_on_session1():
    chn, txt = RAW / "BkgRun5_Long.Chn", RAW / "BkgRun5_Long_txt.Txt"
    if not chn.exists():
        print("skip: session 2 data not found")
        return
    s = H.read_chn(chn)
    assert np.array_equal(s.counts, H.read_maestro_txt(txt))
    assert len(s.counts) == 16384 and s.counts.sum() == 2134012
    assert abs(s.live - 335457.22) < 0.01 and abs(s.real - 335852.34) < 0.01


def test_fit_recovers_noise_free_peak():
    x = np.arange(200, dtype=float)
    truth = np.array([50.0, -0.1, 4.0, 0.03, 0.0, 1.0, 20000.0, 101.3])
    y = H.roi_model(truth, x, 1, x.mean())                   # expected counts, no noise
    fit = H.fit_roi(y, [100], 3.6, step=None)
    p = H.peak(fit)
    assert abs(p["mu"] - 101.3) < 1e-3 and abs(p["A"] / 20000 - 1) < 1e-3 and abs(p["sigma"] - 4.0) < 1e-3
    assert abs(fit["theta"][3] - 0.03) < 1e-3


def test_calibration_exact_on_linear_data():
    mu = np.array([1000.0, 3000, 7000, 13000])
    E = 0.3 + 0.1971 * mu
    cal = H.calibrate(mu, np.full(4, 0.05), E, np.zeros(4))
    assert np.allclose(cal.a, [0.3, 0.1971], atol=1e-9) and cal.chi2 < 1e-12 and cal.scale == 1.0
    assert np.isclose(cal.channel(cal.energy(5000.0)), 5000.0)
    C0, C1 = cal.interspec
    assert np.isclose(C0 + C1 * 5000, cal.energy(5000 - 0.5))      # InterSpec lower edge of channel 5000


def test_calp_round_trip():
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "x.CALp"
        H.write_calp(p, 0.18849, 0.19710345)
        text = p.read_text().splitlines()
        assert text[0] == "#PeakEasy CALp File Ver:  4.00" and text[-1] == "#END"
        v = H.read_calp(p)
        assert np.isclose(v["Offset (keV)"], 0.18849, rtol=1e-9) and np.isclose(v["Gain (keV / Chan)"], 0.19710345, rtol=1e-9)


def test_pretty_names():
    assert H.pretty("214Bi") == "Bi-214" and H.pretty("234mPa") == "Pa-234m" and H.pretty("40K") == "K-40"


def test_primordial_numbers():
    t = H.primordial_table().set_index("nuclide")
    # 1 ppm U -> 12.35 Bq/kg U-238 and 1 % K -> about 317 Bq/kg K-40
    assert abs(t.loc["U-238", "crust_Bq_kg"] / 2.7 - 12.35) < 0.05
    assert abs(t.loc["K-40", "Bq_per_g_element"] * 10 - 317) < 5      # 1 % K = 10 g per kg


def test_half_life_and_interspec_csv():
    assert np.isclose(H.half_life_years("30.08 y"), 30.08) and np.isclose(H.half_life_years("53.22 d"), 53.22 / 365.25)
    with tempfile.TemporaryDirectory() as d:          # header copied from the strings InterSpec writes
        p = Path(d) / "peaks.csv"
        p.write_text("Centroid,  Net_Area,   Net_Area,      Peak, FWHM,   FWHM,Reduced, ROI_Total,ROI, File,         ,     ,     , Nuclide, Photopeak_Energy\n"
                     "     keV,    Counts,Uncertainty,       CPS,  keV,Percent,Chi_Sqr,    Counts,ID#, Name, LiveTime, Date, Time,        ,              keV\n"
                     "1460.83,23150,158,0.069,2.09,0.143,1.1,30000,0,BkgRun5_Long.Chn,335457.2,03-Sep-2026,16:40:10,K40,1460.82\n")
        df = H.read_interspec_csv(p)
        assert np.isclose(df.E_interspec[0], 1460.83) and np.isclose(df.s_area_interspec[0], 158) and df.nuclide[0] == "K40"


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print(f"ok  {name}")
