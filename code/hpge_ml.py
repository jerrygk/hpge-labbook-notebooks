"""Machine-learning helpers for the PHAS0051 HPGe experiment.

Needs Python 3.12 with PyRIID and TensorFlow (requirements-ml.txt). The classical methods live in
hpge_analysis.py; this module only adds what the ML notebook needs:

1. an energy grid and rebinning of calibrated channel spectra onto it,
2. two detector responses that turn gamma lines into "seed" templates
   (A: our own photon-transport Monte Carlo, B: a GADRAS-format generic HPGe efficiency),
3. the known background ("environment") built from the classical peak inventory,
4. physics-informed random mixtures and PyRIID synthesis of noisy training spectra,
5. small utilities shared with the classical comparison (binomial thinning, a targeted
   matched-filter line test).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import special

import hpge_analysis as H
from riid import SampleSet, SpectraState, SpectraType
from riid.data.synthetic.static import StaticSynthesizer

MC_LIBRARY = H.ROOT / "data" / "reference" / "mc_response_library.npz"
GADRAS_DRF = H.ROOT / "data" / "reference" / "GenericGadrasDetectors" / "HPGe 40%"
TL208_BRANCH = 0.3594                 # fraction of Th-232 chain decays that pass through Tl-208 (ENSDF)

# source classes and the nuclides (ENSDF notation, as in the MC library) whose lines they contain.
# Within a class the nuclides are in secular equilibrium, so each line is weighted by its emission
# probability per decay of the class parent.
SOURCE_CLASSES = {
    "K40": ["40K"],
    "Ra226chain": ["226Ra", "214Pb", "214Bi"],
    "Th232chain": ["228Ac", "228Th", "224Ra", "212Pb", "212Bi", "208Tl"],
    "U238upper": ["234Th"],
    "Pb210": ["210Pb"],
    "U235": ["235U"],
    "Cs137": ["137Cs"],
    "Am241": ["241Am"],
}
CLASS_NAMES = list(SOURCE_CLASSES)
CATEGORY = {k: ("Anthropogenic" if k in ("Cs137", "Am241") else "NORM") for k in CLASS_NAMES}


# ---------------------------------------------------------------- 1. energy grid
def make_edges(bin_keV=2.0, e_max=3072.0) -> np.ndarray:
    return np.arange(0.0, e_max + bin_keV, bin_keV)


def rebin_channels(counts, cal: H.Calibration, edges) -> np.ndarray:
    """Move calibrated channel counts onto an energy grid, sharing each channel's counts
    between output bins in proportion to the overlap (counts assumed uniform within a channel)."""
    ch_edges = cal.energy(np.arange(len(counts) + 1) - 0.5)
    cum = np.concatenate([[0.0], np.cumsum(np.asarray(counts, float))])
    return np.diff(np.interp(edges, ch_edges, cum, left=0.0, right=cum[-1]))


def gauss_bins(edges, E, sigma) -> np.ndarray:
    """Unit-area Gaussian of centre E and width sigma integrated over each bin."""
    return 0.5 * (special.erf((edges[1:] - E) / (np.sqrt(2) * sigma)) - special.erf((edges[:-1] - E) / (np.sqrt(2) * sigma)))


def sigma_keV_from_record(rec: dict):
    """Gaussian sigma(E) in keV from the resolution model stored in a session calibration JSON."""
    r = rec["resolution"]
    return lambda E: H.fwhm3(E, r["w0"], r["w1"], r["w2"]) / H.FWHM_PER_SIGMA


# ---------------------------------------------------------------- 2. detector responses and seeds
def load_mc_library(path=MC_LIBRARY):
    """Own photon-transport MC (1 Theory/scripts/hpge_mc.py): deposited-energy spectra per emitted
    photon for each gamma line, unsmeared, 0.5 keV bins, for a cylindrical sample on the end cap."""
    d = np.load(path, allow_pickle=True)
    return d["H"].astype(float), d["edges"], json.loads(str(d["meta"])), json.loads(str(d["geometry"]))


def smearing_matrix(fine_edges, edges, sigma_fn, window=8) -> np.ndarray:
    """Matrix S with S[i, j] = probability that a deposit in fine bin i is recorded in output bin j."""
    fine_c = 0.5 * (fine_edges[1:] + fine_edges[:-1])
    bin_w = edges[1] - edges[0]
    S = np.zeros((len(fine_c), len(edges) - 1))
    for i, e in enumerate(fine_c):
        if e < 5:
            continue
        j0 = int(e // bin_w)
        lo, hi = max(j0 - window, 0), min(j0 + window + 1, len(edges) - 1)
        S[i, lo:hi] = gauss_bins(edges[lo:hi + 1], e, sigma_fn(e))
    return S


def line_weight(m):
    return m["I"] * (TL208_BRANCH if m["nuclide"] == "208Tl" else 1.0)


def seeds_mc(H_mc, meta, S, classes=SOURCE_CLASSES) -> dict:
    """Response A: full MC response (photopeak + Compton continuum + escapes), smeared."""
    out = {}
    for cls, nucs in classes.items():
        dep = sum(line_weight(m) * H_mc[k] for k, m in enumerate(meta) if m["nuclide"] in nucs)
        out[cls] = dep @ S
    return out


def load_gadras_efficiency(drf_dir=GADRAS_DRF) -> pd.DataFrame:
    """Efficiency.csv of a GADRAS-format detector response function (row 2 holds units)."""
    g = pd.read_csv(Path(drf_dir) / "Efficiency.csv", skiprows=[1])
    g.columns = [c.strip() for c in g.columns]
    return g


def seeds_gadras(meta, eff: pd.DataFrame, edges, sigma_fn, classes=SOURCE_CLASSES) -> dict:
    """Response B: photopeaks only, weighted by the GADRAS photopeak efficiency ('Peak' column, %)."""
    eff_fn = lambda E: np.interp(E, eff.Energy.values, eff.Peak.values / 100.0)
    out = {}
    for cls, nucs in classes.items():
        out[cls] = sum(line_weight(m) * eff_fn(m["E"]) * gauss_bins(edges, m["E"], sigma_fn(m["E"]))
                       for m in meta if m["nuclide"] in nucs)
    return out


# ---------------------------------------------------------------- 3. the known background
def environment_from_inventory(real, inventory: pd.DataFrame, edges, sigma_fn, smooth_bins=5):
    """Known background = measured spectrum minus every fitted photopeak, lightly smoothed,
    plus back the peaks that are not isotope signals (annihilation and X-rays)."""
    peaks = np.zeros(len(edges) - 1)
    nuisance = np.zeros(len(edges) - 1)
    for r in inventory.itertuples():
        s = sigma_fn(r.E_keV) * (r.width_ratio if np.isfinite(r.width_ratio) else 1.0)
        g = r.area * gauss_bins(edges, r.E_keV, s)
        peaks += g
        if r.origin == "X-ray" or r.source == "annihilation":
            nuisance += g
    continuum = np.clip(np.convolve(real - peaks, np.ones(smooth_bins) / smooth_bins, mode="same"), 0, None)
    return continuum + nuisance, continuum, nuisance, peaks


# ---------------------------------------------------------------- 4. PyRIID sample sets and synthesis
def make_sampleset(spectra, weights, names, ecal, spectra_type, state=SpectraState.Counts,
                   live_time=1.0) -> SampleSet:
    """SampleSet with one row per spectrum and source proportions `weights` (n x len(names))."""
    spectra = np.atleast_2d(np.asarray(spectra, float))
    ss = SampleSet()
    ss.spectra_state = state
    ss.spectra_type = spectra_type
    ss.spectra = pd.DataFrame(spectra)
    cols = pd.MultiIndex.from_tuples([(CATEGORY.get(k, "Background"), k, k) for k in names],
                                     names=SampleSet.SOURCES_MULTI_INDEX_NAMES)
    ss.sources = pd.DataFrame(np.atleast_2d(weights), columns=cols)
    info = {c: np.nan for c in SampleSet.DEFAULT_INFO_COLUMNS}
    info.update(description="", snr=0.0, **dict(zip(SampleSet.ECAL_INFO_COLUMNS, ecal)))
    ss.info = pd.DataFrame([info] * len(spectra))
    ss.info["live_time"] = live_time
    ss.info["real_time"] = live_time
    ss.info["total_counts"] = spectra.sum(axis=1)
    ss.set_dead_time_proportions()
    return ss


def random_mixtures(seeds: dict, n, rng, p_present=None, main=("K40", "Ra226chain", "Th232chain"),
                    minor_share=(1e-3, 0.3)):
    """Physics-informed prior: each main NORM source is present with probability 0.8 (gamma-distributed
    weight), each minor source with probability 0.5 and a log-uniform share; at least one source."""
    names = list(seeds)
    p_present = p_present or {k: (0.8 if k in main else 0.5) for k in names}
    W = np.zeros((n, len(names)))
    for j, k in enumerate(names):
        on = rng.random(n) < p_present[k]
        if k in main:
            W[on, j] = rng.gamma(1.0, size=on.sum())
        else:
            W[on, j] = 10 ** rng.uniform(np.log10(minor_share[0]), np.log10(minor_share[1]), size=on.sum())
    empty = W.sum(axis=1) == 0
    W[empty, rng.integers(0, len(names), empty.sum())] = 1.0
    return W / W.sum(axis=1, keepdims=True)


def synthesize(seeds: dict, env, bg_cps, n, samples_per_mixture, rng, ecal,
               live_range=(30, 4e5), snr_range=(0.3, 300)):
    """Noisy gross spectra = Poisson(source mixture + known background) via PyRIID's StaticSynthesizer.
    Returns (counts n_samples x n_bins, live times, source shares of the gross counts, mixture weights)."""
    names = list(seeds)
    X = np.array([seeds[k] / seeds[k].sum() for k in names])
    W = random_mixtures(seeds, n, rng)
    mix = make_sampleset(W @ X, W, names, ecal, SpectraType.Foreground, state=SpectraState.L1Normalized)
    env_ss = make_sampleset([env / env.sum()], [[1.0]], ["Environment"], ecal, SpectraType.Background,
                            state=SpectraState.L1Normalized)
    syn = StaticSynthesizer(samples_per_seed=samples_per_mixture, live_time_function="log10",
                            live_time_function_args=live_range, snr_function="log10", snr_function_args=snr_range,
                            bg_cps=bg_cps, return_fg=False, return_gross=True, rng=rng)
    _, gross = syn.generate(mix, env_ss, verbose=False, skip_health_check=True)
    shares = gross.sources.T.groupby("Isotope", sort=False).sum().T.reindex(columns=names, fill_value=0.0)
    return gross.spectra.values, gross.info.live_time.values, shares


# ---------------------------------------------------------------- 5. utilities for the comparison
def thin(counts, p, rng):
    """Binomial thinning: each recorded count is kept with probability p. If the original counts are
    Poisson with mean m, the thinned counts are Poisson with mean p*m, i.e. a statistically exact
    shorter measurement with live time p * t_live."""
    return rng.binomial(np.asarray(counts, np.int64), p) if p < 1 else np.asarray(counts, np.int64).copy()


def line_significance(counts, cal: H.Calibration, E, sigma_keV, search=3):
    """Targeted matched-filter test at a known line: zero-sum Mexican-hat filter of the expected width,
    output divided by its Poisson standard deviation, maximised over +-search channels."""
    i0 = int(round(float(cal.channel(E))))
    s = sigma_keV / cal.a[1]
    j = np.arange(-int(4 * s), int(4 * s) + 1)
    k = (1 - j**2 / s**2) * np.exp(-j**2 / (2 * s**2))
    k -= k.mean()
    y = np.asarray(counts, float)
    return max(float(k @ y[i - j] / np.sqrt(max(k**2 @ y[i - j], 1.0))) for i in range(i0 - search, i0 + search + 1))
