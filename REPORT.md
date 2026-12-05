# Technical Audit: Gaia DR4 3529448096281322368

**Date:** 2026-12-03 (Gaia DR4 release + 1 day)  
**Primary identifiers:** Gaia DR4 `3529448096281322368` · PSO `J191.9315-12.1249` · AllWISE `J124743.54-120729.3`  
**Coordinates (ICRS J2000):** RA `191.931446°` (`12h 47m 43.55s`), Dec `-12.124912°` (`-12° 07′ 29.7″`), $l = 301.50^\circ$, $b = +50.74^\circ$

## 1. Discovery & search pipeline

All **5,938,714** orbital rows in Gaia DR4 `NssTwoBodyOrbit` and `NssTwoBodyOrbitSupp` (3,520 Parquet files) were joined against `NssMasses`, `NssMassesSupp` (4,318,527 sources), `NssVimFl` (3,775 VIM sources), and ESA's `bh_two_body_orbit` table (126 confirmed/candidate/refuted BHs) using our multi-threaded Rust scanner (`rust/src/scanner.rs`, runtime ~0.5–1.0 s on 14 threads).

Candidates were filtered across four channels (`AstroSpectroSB1`, `Orbital` without `nss_masses`, `Orbital` with `nss_masses`, and high-$f(M)$ `SB1`) and enriched with Gaia DR4 `gaia_source` extinction, $T_{\rm eff}$, $\log g$, variability, and crowding flags (`rust/src/enrich.rs`). Unlike red-giant searches where an optically thick edge-on disk around a B/A star can mimic a dark companion, we ranked candidates by **exclusion of both a single main-sequence companion and an equal-mass main-sequence inner binary**, prioritizing high-latitude, non-variable dwarf primaries and verifying raw per-CCD epoch astrometry with blind periodograms, leave-one-transit-out jackknifes, and 100-trial bootstraps (`rust/src/epoch.rs`).

`Gaia DR4 3529448096281322368` emerged as the cleanest, highest-confidence uncatalogued compact-object candidate not present in ESA's DR4 black hole table or Gaia DR3 NSS.

## 2. Primary star, 13-band SED & UV/blue limits

The visible star is a clean, isolated, high-latitude ($b = +50.74^\circ$) **M0–M0.5V red dwarf**. The nearest Gaia DR4 source within 30″ is 27.83″ away ($G = 19.28$). Both SDSS DR18 (`type = 6`, star) and Pan-STARRS DR2 (`PSF − Kron = −0.07 to −0.11 mag` across $g, r, i, z$) confirm an unresolved point source, and Legacy Survey DR10 imaging shows no nearby galaxy or blend (`classprob_dsc_combmod_star = 1.0`).

| Survey / Band | Magnitude / Limit | Notes |
|---|---|---|
| GALEX `FUV` (107 s) | `> 20.5 AB` | 0 detections within 36″ |
| GALEX `NUV` (433 s) | `> 21.5 AB` | 0 detections within 36″ ($M_{\rm NUV} > +11.5$) |
| SDSS DR18 $u$ | `22.898` | `type = 6` (star), `u − g = +3.31` ($M_u \approx +13.15$, zero blue/UV excess) |
| Pan-STARRS DR2 $g$ | `19.403` | 67 detections (`SDSS g = 19.587`), `std = 0.040` |
| Pan-STARRS DR2 $r$ | `18.236` | `SDSS r = 18.213`, `std = 0.034` |
| Pan-STARRS DR2 $i$ | `17.507` | `SDSS i = 17.499`, `std = 0.018` |
| Pan-STARRS DR2 $z$ | `17.164` | `SDSS z = 17.055`, `std = 0.015` |
| Pan-STARRS DR2 $y$ | `16.982` | |
| Gaia DR4 $BP$ | `19.068` | 64 obs (`S/N = 46.6`) |
| Gaia DR4 $G$ | `18.114` | 599 obs (`S/N = 1100.8`), `phot_variable_flag = NON_VARIABLE`, `score = 5.8×10⁻⁵` |
| Gaia DR4 $RP$ | `17.110` | 56 obs (`S/N = 154.7`), `BP − RP = 1.958` |
| 2MASS $J$ | `15.837` | |
| 2MASS $H$ | `14.960` | |
| 2MASS $K_s$ | `14.909` | $J - K_s = 0.928$ |
| AllWISE $W1$ | `14.914 ± 0.034` | |
| AllWISE $W2$ | `14.926 ± 0.073` | $W1 - W2 = -0.012 ± 0.080$ (zero dust excess) |

**True dust column vs Gaia GSP-Phot:** IRSA's Schlafly & Finkbeiner (2011) Galactic dust map gives **`E(B − V) = 0.0372 ± 0.0011 mag`** (`SFD = 0.0433 mag`) along this high-latitude sightline — less than half of Gaia GSP-Phot's `A_G = 0.217` (which was paired with the biased single-star parallax `1.383 mas` and `distance_gspphot = 713 pc`). Using `E(B − V) = 0.0372`, the dereddened color is `(BP − RP)_0 = 1.915` (M0.5V, $G_0 = 18.027$, $K_{s,0} = 14.896$), consistent with Gaia XP's spectroscopic estimate ($T_{\rm eff} = 3788\text{ K}$, $\log g = 4.76$, $[\text{M/H}] = -0.30$).

## 3. Time-domain stability (7.24-year ZTF + Gaia photometry)

Public **ZTF** photometry (`data/ztf_3529448096281322368.csv`) spans **7.24 years** (`MJD 58203–60847`, March 2018 – June 2025) with **567 clean (`catflags = 0`) observations**:

- **`zg` ($N = 201$, 7.24 yr):** median `19.417`, `1.48×MAD = 0.084 mag` (formal median error `0.090 mag`), linear drift **`+0.0004 mag/yr`**.
- **`zr` ($N = 296$, 7.19 yr):** median `18.118`, `1.48×MAD = 0.041 mag` (formal median error `0.041 mag`), linear drift **`+0.0009 mag/yr`**.
- **`zi` ($N = 70$, 3.48 yr):** median `17.354`, `1.48×MAD = 0.027 mag` (formal median error `0.026 mag`), linear drift **`+0.0008 mag/yr`**.

A 40,000-frequency periodogram (`0.1–1000 d`) on `zr` finds no significant periodic eclipses, spot rotation, or ellipsoidal modulation, and the sinusoidal semi-amplitude at the orbital period `677.74 d` and half-period `338.87 d` is **`< 0.005 mag`**. Combined with Gaia's `phot_variable_score = 5.8×10⁻⁵`, this definitively rules out eclipsing or drifting disk-binary impostors.

## 4. Astrometric verification (independent refit of 66 raw transits)

All Gaia `all_source_astrometry` quality indicators are clean: `quality_flag = 0`, `spurious_class = 0`, `unreliable_astrometry = false`, `blended = 0`, `blended_transits = 0`, `matched_multi_peak_transits = 0`, `ipd_frac_multi_peak = 0`, `duplicated_source = false`, `tuwe = 0.887`, `gof = -0.053`, `astrometric_jitter = 0.0`.

Running our Rust vetter (`dr4-bh-engine ast-vet`) on the 66 usable Gaia DR4 transits (560/581 good AL CCDs, ~3 full orbital cycles):

- **5-parameter single-star baseline:** $\chi^2 = 645.1$ (61 dof), RMS = `1.154 mas` (median formal transit error `0.385 mas`), biased parallax `1.383 mas`.
- **Blind 8,000-frequency circular periodogram (15–2,800 d):**
  - Peak #1: **$P = 669.93\text{ d}$**, $\chi^2 = 69.1$ ($\Delta\chi^2 = +576.1$).
  - Peak #2: $P = 108.00\text{ d}$, $\chi^2 = 245.9$ ($\Delta\chi^2 = +399.2$) — ruled out by $\Delta\chi^2 = 177$.
- **Eccentric Keplerian refit** ($P = 677.74\text{ d}$, $e = 0.384$, $T_0 = \text{JD}_{\rm Gaia}\,2686.2$):
  - $\chi^2 = 48.8$ for 57 dof (**reduced $\chi^2 = 0.86$**), RMS drops from `1.154` to **`0.357 mas`** (at the formal noise floor).
  - $\varpi = 1.179 \pm 0.108\text{ mas}$, $a_0 = 2.196\text{ mas}$, $i = 46.4^\circ$ (matching DR4's $\varpi = 1.170 \pm 0.124\text{ mas}$, $a_0 = 2.273 \pm 0.152\text{ mas}$, $i = 47.3^\circ \pm 5.2^\circ$).
- **Leave-one-transit-out jackknife:** Minimum $\Delta\chi^2 = 486.2$ (out of 596.3), proving the signal is distributed smoothly across all 66 transits.
- **Bootstrap stability (100 random transit resamples):** The 678-day orbit beats all competing periods in **100 / 100 trials**.
- **Gaia scan-angle diagnostic (`gaiadr4.spurious_signal`):** Gaia's own scan-angle artifact check independently detects the circular astrometric signal at `astro_circ_freq = 0.001489 d⁻¹` ($P = 671.6\text{ d}$, $\log_{10}\text{FAP} = -20.26$) with **zero scan-angle spurious signal** (`astro_scanangle_ampl35_over_error = 0.72`, well below 1σ).

## 5. Galactic kinematics (high-velocity / supernova-kick signature)

Gaia DR4 measures a large proper motion: `pmra = -3.810 ± 0.068 mas/yr`, `pmdec = -26.124 ± 0.053 mas/yr` (`pm = 26.40 mas/yr`).

- At $d = 819\text{–}854\text{ pc}$ ($z = +634\text{ to }+662\text{ pc}$ above the Galactic plane), the tangential speed is **`v_tan = 102.5–106.9 km/s`**.
- Scanning all possible unknown systemic radial velocities (`RV ∈ [-250, +250] km/s`), the **minimum possible 3D peculiar velocity** relative to the Local Standard of Rest is **`v_pec_min = 93.6–98.0 km/s`** (attained near `RV = -3 km/s`, where `(U, V, W)_LSR = (+41, -60, -60) km/s`). Even at $d = 750\text{ pc}$, `v_pec_min = 85.1 km/s`.

Paired with the eccentric orbit ($e = 0.384$) and large height above the disk ($z \approx +650\text{ pc}$), this is a textbook **thick-disk / natal supernova-kick** signature consistent with a core-collapse remnant (neutron star or low-mass black hole).

## 6. Dynamical mass, photometric-parallax cross-check & companion nature

Using 10,000 full-covariance draws from the Gaia orbit, and also testing the impact of combining Gaia's zero-point-corrected orbital parallax (`1.221 ± 0.124 mas`) with an empirical M0.5V photometric distance prior at true `E(B − V) = 0.0372`:

| Case | Parallax $\varpi$ | $M_2$ (16th / 50th / 84th) | $P(M_2 > 1.4\,M_\odot)$ | $P(M_2 > 2.0\,M_\odot)$ | $P(M_2 > 2.3\,M_\odot)$ |
|---|---|---|---|---|---|
| Gaia raw orbital parallax (10k full-cov MC) | `1.170 ± 0.124 mas` | `2.10 / 2.66 / 3.43 M☉` | `99.9%` | `88.8%` | `72.7%` |
| Gaia zp-corrected (`-0.0505 mas`, 10k full-cov MC) | `1.221 ± 0.124 mas` | `1.93 / 2.42 / 3.08 M☉` | `99.4%` | `79.8%` | `58.4%` |
| Gaia DR4 `nss_masses` | `1.170 ± 0.124 mas` | `2.08 / 2.63 / 3.40 M☉` | — | — | — |
| Joint Gaia zp + Solar `[Fe/H] = 0.0` phot prior | `1.240 ± 0.073 mas` | `2.14 / 2.60 / 3.19 M☉` | `99.9%` | `91.3%` | `73.7%` |
| Joint Gaia zp + Marginal `[Fe/H] = -0.2 ± 0.2` | `1.272 ± 0.086 mas` | `1.97 / 2.43 / 3.02 M☉` | `99.6%` | `81.9%` | `59.6%` |
| Joint Gaia zp + Thick-disk `[Fe/H] = -0.3` prior | `1.317 ± 0.078 mas` | `1.83 / 2.22 / 2.72 M☉` | `99.2%` | `70.1%` | `43.2%` |

**What the companion cannot be:**
- **Single main-sequence star** ($M_2 \approx 2.2\text{–}2.7\,M_\odot$, $M_G \approx +0.6\text{ to }+1.1$): would be **+7.5 mag (1,000×) brighter** than the entire system.
- **Equal-mass main-sequence inner binary** (two $1.1\text{–}1.35\,M_\odot$ stars, combined $M_G \approx +2.8\text{–}3.2$): would be **+5.0–5.4 mag (100–150×) brighter** than the entire system.
- **Disk-obscured B/A star (W Serpentis / Algol impostor):** Ruled out by the detached orbit ($a \approx 2.2\text{ AU} \approx 1,000\,R_1$), inclination ($i = 47^\circ$), flat 7.2-year ZTF light curve, and zero mid-IR dust (`W1 - W2 = -0.012`).
- **Single white dwarf:** Excluded at `> 99.2%` confidence in every parallax/metallicity model ($M_{\rm WD} \le 1.4\,M_\odot$).
- **Hot or warm white-dwarf binary / CV / sdB:** Excluded by SDSS `u = 22.898` ($M_u \approx +13.15$) and GALEX non-detections (`433 s NUV`, `107 s FUV`). Any hidden double-WD inner binary would have to consist of two ultra-massive, ancient/cold ($T_{\rm eff} \lesssim 8,500\text{ K}$) ONeMg white dwarfs.

**What remains viable:**
1. **Lower mass-gap black hole ($2.3\text{–}3.4\,M_\odot$):** Favored by Gaia's orbital parallax alone (`58–73%` above `2.3 M☉`) and by a solar-metallicity photometric prior (`74%`).
2. **Record-heavy neutron star ($1.8\text{–}2.3\,M_\odot$):** Equally viable if the primary is a thick-disk `[Fe/H] ≈ -0.3` M0.5V subdwarf (`~43%` BH vs `~56%` heavy NS), which is consistent with the `≥ 94 km/s` peculiar velocity.

## 7. Multi-wavelength archival non-detections & novelty check

- **Why ESA's DR4 BH search missed it (`arXiv:2612.04279v1` §2.1):** In *Gaia Data Release 4: Dormant black holes discovered in binaries* (Gaia Collaboration, Mazeh, Panuzzo, Holl, El-Badry et al., 2 Dec 2026), ESA's astrometric search selected candidates starting with an astrometric mass-function threshold of **$f_{M,a} > 2.0\,M_\odot$** (using the zero-point-corrected parallax). With $a_0 = 2.273\text{ mas}$, $\varpi_{\rm corr} = 1.221\text{ mas}$, and $P = 677.74\text{ d}$, this system has **$f_{M,a} = 1.87\,M_\odot$** — missing ESA's threshold by just `0.13 M☉`, even though including the $M_1 \approx 0.5\,M_\odot$ M-dwarf primary lifts $M_2$ to **$2.42\text{–}2.66\,M_\odot$**.
- **Exhaustive Gaia catalog cross-check:** **0 matches** across all special DR4 compact-object and supplementary tables (`gaiadr4.bh_two_body_orbit` all 126 entries, `vari_compact_companion`, `vari_microlensing`, `nss_two_body_orbit_supp`, `nss_orbital_alternative_validation_criteria_*`, `rv_combined_orbital_solutions`, `rvs_two_body_orbit`, `science_alerts`) and **0 matches** in `gaiadr3.nss_two_body_orbit` (same DR3 source ID `3529448096281322368`). **0 mentions** in `arXiv:2612.04279v1` and 0 literature hits.
- **X-ray (HEASARC Xamin):** **0 matches** at the target in **eROSITA eRASS1** (covers $l = 301.5^\circ$, ~10× deeper than ROSAT; nearest unrelated source is `53.3″` away $\implies L_X \lesssim 4\times 10^{30}\text{ erg/s}$ at 820 pc), Chandra `CSC`, ROSAT `2RXS`, and Swift `2SXPS` within 3′.
- **Radio / Gamma-ray / Pulsars:** **0 matches** in `NVSS` and `FIRST` (within 3′), and **0 matches** in `Fermi 4FGL` and the `ATNF Pulsar Catalog` (within 12′).
- **Public Spectroscopy:** **0 archival spectra** in `DESI DR1` or `SDSS DR18` (and no Gaia DR4 RVS at $G = 18.1$).

## 8. Recommended follow-up & 2027–2028 ephemeris

Because the companion mass uncertainty is driven by the ~10.6% fractional parallax error ($M_2 \propto \varpi^{-3}$) and primary `[Fe/H]`, **spectroscopy breaks both degeneracies at once**:
- Predicted RV semi-amplitude: **$K_1 \approx 24\text{–}26\text{ km/s}$** (~50 km/s peak-to-peak over 677.7 days).
- At $G = 18.11$ ($i = 17.51$, $z = 17.16$, $J = 15.84$), 3–5 medium-resolution red/NIR spectra (VLT/X-shooter, Keck/ESI, Magellan/MagE, or Gemini/GMOS) spaced across the orbit will measure $K_1$ to ~1 km/s (fixing $f_{\rm true} = f_{\rm spec}/\sin^3 i$ independently of $\varpi$), measure the true systemic velocity $\gamma$ (pinning down the 3D kick velocity), and measure $[\text{Fe/H}]$ — decisively separating a heavy neutron star from a net-new lower mass-gap black hole.
- Deep radio timing (MeerKAT / GBT) can also test whether the unseen compact object is a recycled millisecond pulsar.

**Observing ephemeris (Gaia DR4 `Orbital` elements):**
- $T_0 = \text{JD}\,2457883.73 \pm 23.17\text{ d}$ (`t_periastron = -53.15 ± 23.17 d` relative to `J2017.5 = JD 2457936.875`)
- $P = 677.74 \pm 5.75\text{ d}$, $e = 0.384 \pm 0.101$, $i = 47.3^\circ \pm 5.2^\circ$, $\omega = 1.1^\circ \pm 13.7^\circ$ (mod $180^\circ$)
- **Cycle 5:** periastron (steepest velocity gradient / one RV extremum) **`2026-08-19` (±37 d)**; apastron (opposite RV extremum) **`2027-07-24` (±37 d)**.
- **Cycle 6:** periastron **`2028-06-27` (±42 d)**.
- **Prime ground-based observing window:** **January–July 2027** (Virgo/Corvus opposition in early April 2027 captures the full orbital swing toward the July 2027 apastron).

## 9. Runner-up candidates from the same DR4 sweep

Four additional non-ESA candidates also scored 98–100/100 in our blind astrometric bootstrap test and are catalogued in `data/runner_ups.csv`:
- **`Gaia DR4 3053213193274861952`**: K dwarf ($M_G = +5.33$), $P = 2161\text{ d}$, $M_2 = 2.45\text{–}3.04\,M_\odot$, 98/100 bootstrap (period exceeds Gaia baseline, $b = +0.3^\circ$).
- **`Gaia DR4 4483329000943305344`**: Non-variable F7 dwarf ($M_G = +3.98$), $P = 733.6\text{ d}$, $M_2 = 2.22\text{–}2.77\,M_\odot$, 100/100 bootstrap.
- **`Gaia DR4 1319279645410447744`**: High-latitude ($b = +45.6^\circ$) non-variable K0 dwarf ($M_G = +5.78$), $P = 1715.7\text{ d}$, $M_2 = 1.88\text{–}2.18\,M_\odot$ (likely massive neutron star), 99/100 bootstrap.
- **`Gaia DR4 5877674603043651200`**: Non-variable `AstroSpectroSB1` giant ($P = 851.8\text{ d}$, 41 RVs, 121 transits, 100/100 bootstrap; already in DR3 as SB1, $M_2 = 2.2\text{–}3.5\,M_\odot$).
