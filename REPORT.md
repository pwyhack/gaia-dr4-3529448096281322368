# Technical Audit: Gaia DR4 3529448096281322368

**Date:** 2026-12-03 (Gaia DR4 release + 1 day)  
**Primary identifiers:** Gaia DR4 `3529448096281322368` · PSO `J191.9315-12.1249` · AllWISE `J124743.54-120729.3`  
**Coordinates (ICRS J2000):** RA `191.931446°` (`12h 47m 43.55s`), Dec `-12.124912°` (`-12° 07′ 29.7″`), $l = 301.50^\circ$, $b = +50.74^\circ$

## 1. Discovery & search pipeline

All **5,938,714** orbital rows in Gaia DR4 `NssTwoBodyOrbit` and `NssTwoBodyOrbitSupp` (3,520 Parquet files) were joined against `NssMasses`, `NssMassesSupp` (4,318,527 sources), `NssVimFl` (3,775 VIM sources), and ESA's `bh_two_body_orbit` table (126 confirmed/candidate/refuted BHs) using our multi-threaded Rust scanner (`rust/src/scanner.rs`, runtime ~1.06 s on 14 threads).

Candidates were filtered across four channels (`AstroSpectroSB1`, `Orbital` without `nss_masses`, `Orbital` with `nss_masses`, and high-$f(M)$ `SB1`) and enriched with Gaia DR4 `gaia_source` extinction, $T_{\rm eff}$, $\log g$, variability, and crowding flags (`rust/src/enrich.rs`). Unlike red-giant searches where an optically thick edge-on disk around a B/A star can mimic a dark companion, we ranked candidates by **exclusion of both a single main-sequence companion and an equal-mass main-sequence inner binary**, prioritizing high-latitude, non-variable dwarf primaries and verifying raw per-CCD epoch astrometry with blind periodograms, leave-one-transit-out jackknifes, and 100-trial bootstraps (`rust/src/epoch.rs`).

`Gaia DR4 3529448096281322368` emerged as the cleanest, highest-confidence compact-object candidate not present in ESA's DR4 black hole table or Gaia DR3 NSS.

## 2. Primary star & 12-band SED

The visible star is a clean, isolated, high-latitude ($b = +50.74^\circ$) **M0V red dwarf**. The nearest Gaia DR4 source within 30″ is 27.83″ away ($G = 19.28$), and Legacy Survey DR10 imaging confirms a single unresolved point source with no nearby galaxy or blend.

| Survey / Band | Magnitude | Notes |
|---|---|---|
| Pan-STARRS DR2 $g$ | `19.403` | 67 detections, 0.12″ offset |
| Pan-STARRS DR2 $r$ | `18.236` | $g - r = 1.167$ (M0V) |
| Pan-STARRS DR2 $i$ | `17.507` | $r - i = 0.729$ (M0V) |
| Pan-STARRS DR2 $z$ | `17.164` | $i - z = 0.343$ |
| Pan-STARRS DR2 $y$ | `16.982` | |
| Gaia DR4 $BP$ | `19.068` | |
| Gaia DR4 $G$ | `18.114` | `phot_variable_flag = NON_VARIABLE` |
| Gaia DR4 $RP$ | `17.110` | $(BP - RP)_0 = 1.844$ ($A_G = 0.217$, $E(BP-RP)=0.114$) |
| 2MASS $J$ | `15.837` | |
| 2MASS $H$ | `14.960` | |
| 2MASS $K_s$ | `14.909` | $J - K_s = 0.928$ (M0V) |
| AllWISE $W1$ | `14.914 ± 0.034` | |
| AllWISE $W2$ | `14.926 ± 0.073` | $W1 - W2 = -0.012 ± 0.080$ (zero dust excess) |

At the orbital parallax $\varpi = 1.170 \pm 0.124\text{ mas}$ ($d = 854\text{ pc}$; or $819\text{ pc}$ with a $-0.0505\text{ mas}$ zero-point correction), the star has $M_G = +8.24\text{ to }+8.33$, placing it directly on the M0V main sequence ($T_{\rm eff} = 3788\text{ K}$, $\log g = 4.76$, $[\text{M/H}] = -0.30$, $M_1 = 0.46\text{–}0.52\,M_\odot$). (Note: Gaia `distance_gspphot = 713 pc` was computed using the biased single-star parallax `1.383 mas` prior to orbital modeling.)

## 3. Astrometric verification (independent refit of 66 raw transits)

All Gaia `all_source_astrometry` quality indicators are clean: `quality_flag = 0`, `spurious_class = 0`, `unreliable_astrometry = false`, `blended = 0`, `blended_transits = 0`, `matched_multi_peak_transits = 0`, `ipd_frac_multi_peak = 0`, `duplicated_source = false`, `tuwe = 0.887`, `gof = -0.053`, `astrometric_jitter = 0.0`.

Running our Rust vetter (`dr4-bh-engine ast-vet`) on the 66 usable Gaia DR4 transits (560/581 good AL CCDs, 31 visibility periods, ~3 full orbital cycles):

- **5-parameter single-star baseline:** $\chi^2 = 645.1$ (61 dof), RMS = `1.154 mas` (median formal transit error `0.385 mas`), biased parallax `1.383 mas`.
- **Blind 8,000-frequency circular periodogram (15–2,800 d):**
  - Peak #1: **$P = 669.93\text{ d}$**, $\chi^2 = 69.1$ ($\Delta\chi^2 = +576.1$).
  - Peak #2: $P = 108.00\text{ d}$, $\chi^2 = 245.9$ ($\Delta\chi^2 = +399.2$) — ruled out by $\Delta\chi^2 = 177$.
- **Eccentric Keplerian refit** ($P = 677.74\text{ d}$, $e = 0.384$, $T_0 = \text{JD}_{\rm Gaia}\,2686.2$):
  - $\chi^2 = 48.8$ for 57 dof (**reduced $\chi^2 = 0.86$**), RMS drops from `1.154` to **`0.357 mas`** (at the formal noise floor).
  - $\varpi = 1.179 \pm 0.108\text{ mas}$, $a_0 = 2.196\text{ mas}$, $i = 46.4^\circ$ (matching DR4's $\varpi = 1.170 \pm 0.124\text{ mas}$, $a_0 = 2.273 \pm 0.152\text{ mas}$, $i = 47.3^\circ \pm 5.2^\circ$).
- **Leave-one-transit-out jackknife:** Minimum $\Delta\chi^2 = 486.2$ (out of 596.3), proving the signal is distributed smoothly across all 66 transits and not driven by any outlier.
- **Bootstrap stability (100 random transit resamples):** The 678-day orbit beats all competing periods in **100 / 100 trials**.

## 4. Dynamical mass & companion nature

Using 10,000 full-covariance Cholesky draws from our transit-level fit with $M_1 = 0.48 \pm 0.04\,M_\odot$:

| Case | $M_2$ (16th / 50th / 84th) | 90% CI | $P(M_2 > 1.4\,M_\odot)$ | $P(M_2 > 2.0\,M_\odot)$ | $P(M_2 > 2.3\,M_\odot)$ |
|---|---|---|---|---|---|
| Raw orbital parallax | `2.10 / 2.66 / 3.43 M☉` | `1.83–4.17 M☉` | `99.9%` | `88.8%` | `72.7%` |
| Zero-point corrected (`-0.0505 mas`) | `1.93 / 2.42 / 3.08 M☉` | `1.69–3.70 M☉` | `99.4%` | `79.8%` | `58.4%` |
| Gaia DR4 `nss_masses` | `2.08 / 2.63 / 3.40 M☉` | — | — | — | — |

**What the companion cannot be:**
- **Single main-sequence star** ($M_2 \approx 2.4\text{–}2.7\,M_\odot$, $M_G \approx +0.6\text{ to }+0.9$): would be **+7.5 magnitudes (1,000×) brighter** than the entire system.
- **Equal-mass main-sequence inner binary** (two $1.2\text{–}1.35\,M_\odot$ F-type stars, combined $M_G \approx +2.8$): would be **+5.4 magnitudes (150×) brighter** than the entire system.
- **Disk-obscured B/A star (W Serpentis / Algol impostor):** Ruled out by the wide detached orbit ($a \approx 2.2\text{ AU} \approx 1,000\,R_1$), non-edge-on inclination ($i = 47^\circ$), constant optical brightness, and clean photospheric mid-IR color ($W1 - W2 = -0.012$).
- **Single white dwarf:** Excluded at $>99.4\%$ confidence ($M_{\rm WD} \le 1.4\,M_\odot$).

**What remains viable:**
1. **Lower mass-gap black hole ($2.3\text{–}3.4\,M_\odot$):** Favored by the median posterior ($2.42\text{–}2.66\,M_\odot$, $P > 2.3\,M_\odot$ is 58–73%).
2. **Record-heavy neutron star ($1.9\text{–}2.3\,M_\odot$):** Completely viable within $1\sigma$ if the true parallax lies near the upper end ($\sim 1.25\text{–}1.35\text{ mas}$).
3. **Ultra-rare super-Chandrasekhar double-white-dwarf inner binary** (two $\sim 1.2\,M_\odot$ ONeMg white dwarfs in a tight inner orbit): photometrically faint enough to hide, though binaries totaling $\ge 2.4\,M_\odot$ are exceedingly rare.

## 5. Archival X-ray & novelty check

- **HEASARC X-ray catalogs:** 0 matches within 36″ in ROSAT `2RXS`, `XMM-SSC`, and `Swift 2SXPS` (expected for a wide, detached 2.2 AU system).
- **Prior catalogs:** Absent from ESA's DR4 `bh_two_body_orbit` (126 entries), absent from Gaia DR3 `nss_two_body_orbit`, and 0 literature/web hits for `3529448096281322368` or `PSO J191.9315-12.1249`.

## 6. Recommended follow-up

Because the companion mass uncertainty is dominated by the ~10.6% fractional parallax error ($M_2 \propto \varpi^{-3}$), **radial-velocity spectroscopy immediately breaks the parallax degeneracy**:
- Predicted RV semi-amplitude: **$K_1 \approx 25\text{ km/s}$** (~50 km/s peak-to-peak over the 677.7-day period).
- At $G = 18.11$ ($i = 17.51$, $z = 17.16$, $J = 15.84$), 3–5 medium-resolution red/NIR spectra (e.g. VLT/X-shooter, Keck/ESI, Magellan/MagE, or Gemini/GMOS) spaced across the orbit will measure $K_1$ to ~1 km/s, fixing $f_{\rm true} = f_{\rm spec}/\sin^3 i$ independently of $\varpi$ and definitively separating a $<2.1\,M_\odot$ neutron star from a $>2.4\,M_\odot$ mass-gap black hole.
- Deep radio timing (MeerKAT / GBT) can also test whether the companion is a recycled millisecond pulsar.

## 7. Runner-up candidates from the same DR4 sweep

Four additional non-ESA candidates also scored 98–100/100 in our blind astrometric bootstrap test and are catalogued in `data/runner_ups.csv`:
- **`Gaia DR4 3053213193274861952`**: K dwarf ($M_G = +5.33$), $P = 2161\text{ d}$, $M_2 = 2.45\text{–}3.04\,M_\odot$, 98/100 bootstrap (caveat: period exceeds Gaia baseline, $b = +0.3^\circ$).
- **`Gaia DR4 4483329000943305344`**: Non-variable F7 dwarf ($M_G = +3.98$), $P = 733.6\text{ d}$, $M_2 = 2.22\text{–}2.77\,M_\odot$, 100/100 bootstrap.
- **`Gaia DR4 1319279645410447744`**: High-latitude ($b = +45.6^\circ$) non-variable K0 dwarf ($M_G = +5.78$), $P = 1715.7\text{ d}$, $M_2 = 1.88\text{–}2.18\,M_\odot$ (likely massive neutron star), 99/100 bootstrap.
- **`Gaia DR4 5877674603043651200`**: Non-variable `AstroSpectroSB1` giant ($P = 851.8\text{ d}$, 41 RVs, 121 transits, 100/100 bootstrap; already in DR3 as SB1, $M_2 = 2.2\text{–}3.5\,M_\odot$ depending on giant mass).
