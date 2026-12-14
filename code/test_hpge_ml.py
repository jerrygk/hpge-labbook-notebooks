"""Quick checks for hpge_ml.py. Needs the environment of requirements-ml.txt:
    python3 code/test_hpge_ml.py"""
import json
import os
import sys
from pathlib import Path

os.environ["TF_CPP_MIN_LOG_LEVEL"] = "2"
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import hpge_analysis as H
import hpge_ml as ML

RAW = H.ROOT / "data" / "raw"
S2_RESULTS = H.ROOT / "session2" / "results"
EDGES = ML.make_edges(2.0, 3072.0)


def _session1():
    rec = json.loads((S2_RESULTS / "s2_energy_calibration.json").read_text())
    return H.read_chn(RAW / "BkgRun5_Long.Chn"), H.load_calibration(S2_RESULTS / "s2_energy_calibration.json"), rec


def test_rebinning_conserves_counts():
    cal = H.Calibration(a=np.array([1.0, 0.5]), C=np.eye(2), chi2=0.0, ndf=1)    # all channels inside 0-3072 keV
    counts = np.random.default_rng(0).poisson(10, 4000)               # spans 0-2000 keV, inside the grid
    assert np.isclose(ML.rebin_channels(counts, cal, EDGES).sum(), counts.sum())


def test_gauss_bins_unit_area():
    assert np.isclose(ML.gauss_bins(EDGES, 1460.8, 0.9).sum(), 1.0)


def test_thinning_is_poisson_scaling():
    rng = np.random.default_rng(1)
    big = rng.poisson(200.0, 20000)
    thin = ML.thin(big, 0.25, rng)
    assert abs(thin.mean() / 50.0 - 1) < 0.01 and abs(thin.var() / thin.mean() - 1) < 0.05   # Poisson: variance = mean


def test_seeds_and_environment_on_session1():
    if not (S2_RESULTS / "s2_energy_calibration.json").exists():
        print("skip: session 2 results not found")
        return
    spec, cal, rec = _session1()
    sigma = ML.sigma_keV_from_record(rec)
    H_mc, fine_edges, meta, _ = ML.load_mc_library()
    seeds_a = ML.seeds_mc(H_mc, meta, ML.smearing_matrix(fine_edges, EDGES, sigma))
    seeds_b = ML.seeds_gadras(meta, ML.load_gadras_efficiency(), EDGES, sigma)
    for s in list(seeds_a.values()) + list(seeds_b.values()):
        assert s.min() >= 0 and s.sum() > 0
    k40 = int(1460.82 // 2.0)
    assert np.argmax(seeds_b["K40"]) == k40 and np.argmax(seeds_a["K40"]) == k40
    real = ML.rebin_channels(spec.counts, cal, EDGES)
    env, cont, nuis, peaks = ML.environment_from_inventory(real, __import__("pandas").read_csv(S2_RESULTS / "s2_background_peaks.csv"), EDGES, sigma)
    assert 0.85 < cont.sum() / real.sum() < 0.97                       # continuum dominates a background spectrum
    assert ML.line_significance(spec.counts, cal, 1460.82, sigma(1460.82)) > 80


def test_mixture_prior():
    W = ML.random_mixtures({k: np.ones(5) for k in ML.CLASS_NAMES}, 5000, np.random.default_rng(2))
    assert np.allclose(W.sum(axis=1), 1.0) and (W > 0).any(axis=1).all()
    assert abs((W[:, 0] > 0).mean() - 0.8) < 0.03 and abs((W[:, -1] > 0).mean() - 0.5) < 0.03


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print(f"ok  {name}")
