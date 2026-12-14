# Reference data shared by all sessions

These tables hold nuclear and geochemical constants, not measurements. The notebooks read them through `code/hpge_analysis.py` and `code/gamma_spec.py`, which means that a correction made here reaches every analysis.

## `gamma_lines_ENSDF.csv`

This file holds 152 gamma lines from the nuclides expected in natural, anthropogenic and cosmogenic backgrounds. The values come from the ENSDF evaluations through NuDat 3 (National Nuclear Data Center, Brookhaven National Laboratory), and the file was saved on 12 October 2026.

| Column | Meaning |
|---|---|
| `nuclide` | Nuclide in ENSDF style, e.g. `214Bi` or `234mPa` |
| `chain` | Decay series or origin (`U-238`, `Th-232`, `U-235`, `primordial`, `anthropogenic`, `cosmogenic`, …) |
| `E_keV` | Gamma energy in keV |
| `dE` | Uncertainty in units of the last quoted digit of `E_keV` (see the caution below) |
| `I_pct`, `dI` | Emission probability per decay of that nuclide in %, and its uncertainty in last-digit units |
| `T_half` | Half-life of the emitting nuclide, as text |
| `source` | Nuclear Data Sheets evaluation used by ENSDF |

The energies were stored as floating-point numbers, and trailing zeros were therefore dropped (for example 1460.820 is stored as `1460.82`). The number of decimals hence cannot be used to convert `dE` reliably. Where an energy uncertainty matters, as for the calibration lines, the notebook types the value in explicitly from the evaluation.

## `primordial_nuclides.csv`

This table holds the inputs for the analysis of why these isotopes are seen (Session 1 Part A, Section 13).

| Column | Meaning and source |
|---|---|
| `half_life_y`, `isotopic_abundance` | ENSDF half-lives and natural isotopic abundances, as distributed in InterSpec's `sandia.decay.xml` (Sandia National Laboratories) |
| `ucc_ppm` | Concentration of the element in the upper continental crust (ppm by mass), from R. L. Rudnick and S. Gao, *Composition of the Continental Crust*, Treatise on Geochemistry **3**, 1–64 (2003). K is 2.32 % by mass, from 2.80 % K₂O. The U-235 row uses the uranium concentration. |
| `soil_median_Bq_kg` | Median activity concentration in soil worldwide, from the UNSCEAR 2000 Report, Annex B |
| `main_gamma_keV`, `gamma_yield` | Strongest useful gamma line and its emission probability per decay of the parent. For the chains the yield includes the branching to the emitting daughter (for example Tl-208 2614.5 keV is 0.3594 × 0.9975 per Th-232 decay). |

## `xcom_Z13.csv`, `xcom_Z32.csv`, `xcom_Z82.csv`

These are photon mass attenuation coefficients (cm²/g) for aluminium, germanium and lead from NIST XCOM. The columns hold coherent scattering, incoherent (Compton) scattering, photoelectric absorption, pair production in the nuclear and electron fields, and the totals. An energy that appears twice marks an absorption edge, where the first row lies just below the edge.

## `alpha_emitters_ENSDF.csv`

This table lists the alpha emitters of the U-238, Th-232 and U-235 series and Am-241, with half-life (s), alpha branching (%) and Q-value (keV) from ENSDF. It is used for the Geiger–Nuttall analysis of Session 1 Part A.

## `non_nuclear_features.csv`

These are peaks that are not single nuclear gamma lines. They comprise annihilation radiation, the escape peaks of the 2614.5 keV line (2614.511 − 510.999 and 2614.511 − 1021.998 keV), lead and bismuth K X-rays (unresolved groups, whose energies are therefore only nominal), and neutron-induced features from the germanium crystal itself.

## Tables downloaded on 24 and 25 November 2026

| File | Contents | Source |
|---|---|---|
| `nist_mu_concrete_ordinary.csv` | mass attenuation coefficients μ/ρ and μ_en/ρ (cm²/g) of "Concrete, Ordinary", a silicate mixture used as a stand-in for dry sediment | J. H. Hubbell and S. M. Seltzer, *Tables of X-Ray Mass Attenuation Coefficients and Mass Energy-Absorption Coefficients*, NIST Standard Reference Database 126, https://physics.nist.gov/PhysRefData/XrayMassCoef/ComTab/concrete.html |
| `nist_mu_water.csv` | the same table for water | same database, https://physics.nist.gov/PhysRefData/XrayMassCoef/ComTab/water.html |
| `bi214_lines_above_2614_IAEA_LiveChart.csv` | every Bi-214 γ line above 2614.5 keV, with energy, intensity per 100 decays and uncertainties (ENSDF) | IAEA Nuclear Data Section, LiveChart of Nuclides API, https://nds.iaea.org/relnsd/v1/data?fields=decay_rads&nuclides=214bi&rad_types=g |
| `bi214_gamma_lines_IAEA_LiveChart.csv` | every Bi-214 γ line, with energy, intensity per 100 decays and uncertainties (ENSDF evaluation by S. Zhu and E. A. McCutchan, *Nucl. Data Sheets* **175**, 1 (2021), cut-off 1 May 2021). It gives the uncertainties of the 609.3, 1120.3 and 1764.5 keV lines in the efficiency fit | same API as the row above |

At an absorption edge, the NIST tables list the energy twice. Only the row above the edge is kept.

## Detector responses for Session 1 Part C

`mc_response_library.npz` holds the deposited-energy spectra of 69 gamma lines, computed with our own photon transport Monte Carlo (photoelectric absorption, Compton scattering and pair production in a germanium crystal). The source is a sample of radius 2.0 cm, height 0.6 cm and density 1.2 g/cm³ on the end cap, with 150 000 photons per line. The array `H` gives the spectrum per emitted photon in bins of 0.5 keV, unsmeared, `edges` the bin edges, `meta` the nuclide, energy and intensity of each line, and `geometry` the values above.

`GenericGadrasDetectors/HPGe 40%/Efficiency.csv` is the efficiency table of the generic 40 % HPGe detector response that is distributed with InterSpec (Sandia National Laboratories, https://github.com/sandialabs/InterSpec), which is licensed under the GNU Lesser General Public License, version 2.1. The file is unchanged, and it is used only for the second detector response of Session 1 Part C.
