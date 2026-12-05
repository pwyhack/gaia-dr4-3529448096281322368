# Gaia DR4 3529448096281322368

**Live evidence page:** [pwy.ai/gaia-dr4-3529448096281322368](https://pwy.ai/gaia-dr4-3529448096281322368)

An uncatalogued **677.7-day detached astrometric binary** discovered in Gaia DR4 (released 2 Dec 2026) using a custom multi-threaded Rust scanner (`rust/`) that swept all **5,938,714** DR4 main and supplementary two-body orbits in ~1 second.

A high-latitude, high-velocity **M0–M0.5V red dwarf** ($M_1 \approx 0.48\text{–}0.54\,M_\odot$, $G = 18.11$, $b = +50.7^\circ$, $v_{\rm tan} \approx 103\text{–}107\text{ km/s}$, $v_{\rm pec,min} \ge 94\text{ km/s}$) orbits an unseen dark compact companion of **$M_2 = 2.63^{+0.77}_{-0.55}\,M_\odot$** (Gaia DR4 `nss_masses`; our independent 10,000-draw full-covariance refit of the 66 raw transits gives $2.66^{+0.77}_{-0.56}\,M_\odot$ raw, $2.42^{+0.66}_{-0.49}\,M_\odot$ with a $-0.0505\text{ mas}$ parallax zero-point shift, and $2.22\text{–}2.60\,M_\odot$ when combined with an empirical M0.5V photometric-parallax prior). It is **not** in ESA's Gaia DR4 black hole catalog (`bh_two_body_orbit` or `arXiv:2612.04279v1`, which began at $f_{M,a} > 2.0\,M_\odot$ vs. $f_{M,a} = 1.87\,M_\odot$ here), **not** in `vari_compact_companion` or `vari_microlensing`, **not** in Gaia DR3 NSS, and has no prior literature references.

> **Status:** Unconfirmed compact-object candidate straddling the heavy neutron star / lower mass-gap black hole boundary ($P(M_2 > 1.4\,M_\odot) > 99.2\%$, $P(M_2 > 2.3\,M_\odot) = 43\text{–}74\%$ depending on metallicity prior). A normal main-sequence companion is ruled out by +7.5 mag, an equal-mass MS inner binary by +5.4 mag, warm white dwarfs/CVs by GALEX UV + SDSS `u = 22.90`, and dusty/eclipsing disks by a flat 7.24-year ZTF light curve (567 epochs) and `W1 − W2 = −0.012`. No public spectrum exists (DESI DR1 / SDSS DR18 = 0); spectroscopic RV follow-up ($K_1 \approx 25\text{ km/s}$ predicted) is needed to separate a heavy NS from a lower mass-gap BH.

<p>
  <img src="figures/legacy_dr10_close.jpg" width="340" alt="Legacy Survey DR10 2-arcmin cutout centered on Gaia DR4 3529448096281322368">
  <img src="figures/legacy_dr10_wide.jpg" width="340" alt="Legacy Survey DR10 8-arcmin field around Gaia DR4 3529448096281322368">
</p>

*Legacy Survey DR10 color images centered on Gaia DR4 3529448096281322368 (left: 2′ across; right: 8′ across). The target is the isolated orange red dwarf at center; the nearest Gaia DR4 source is 27.8″ away.*

## Key numbers

| Parameter | Value | Source |
|---|---|---|
| Gaia DR4 `source_id` | `3529448096281322368` | Gaia DR4 |
| Coordinates (J2000) | `12h 47m 43.55s, -12° 07′ 29.7″` (`191.93145°, -12.12491°`) | Gaia DR4 |
| Galactic position & dust | `l = 301.50°, b = +50.74°`, `E(B−V)_SandF = 0.0372 ± 0.0011` | Gaia DR4 / IRSA |
| Primary star | M0–M0.5V dwarf ($G = 18.11$, $(BP-RP)_0 = 1.92$, `u = 22.90`, $T_{\rm eff} = 3788\text{ K}$) | Gaia DR4 + SDSS + PS1 + 2MASS + AllWISE |
| Kinematics | `pm = 26.40 mas/yr` $\implies v_{\rm tan} = 103\text{–}107\text{ km/s}$, `v_pec_min ≥ 94 km/s`, `z ≈ +650 pc` | Gaia DR4 |
| Orbital period $P$ & $e$ | `677.74 ± 5.75 d` (~3 cycles), `e = 0.384 ± 0.101`, `i = 47.3° ± 5.2°` | Gaia DR4 `Orbital` |
| Photocenter orbit & $\varpi$ | `a0 = 2.273 ± 0.152 mas`, $\varpi = 1.170 ± 0.124\text{ mas}$ (zp-corr: `1.221 mas`) | Gaia DR4 / `ast-vet` |
| Companion mass $M_2$ | `2.63 (+0.77/−0.55) M☉` (`nss_masses`); `2.22–2.66 M☉` across MC & phot priors | `nss_masses` / MC |
| Blind astrometry test | #1 peak `669.9 d` ($\Delta\chi^2 = +576.1$); jackknife min `486.2`; **100 / 100** bootstrap | `rust/src/epoch.rs` |
| ESA cut & scan-angle | $f_{M,a} = 1.87\,M_\odot$ (vs ESA `> 2.0`); `spurious_signal` $P = 671.6\text{ d}$ ($\log_{10}\text{FAP} = -20.26$, scan-angle `0.72σ`) | `arXiv:2612.04279v1` / Gaia DR4 |
| 7.24-yr ZTF light curve | 567 epochs (`zg`/`zr`/`zi`), drift `< 0.001 mag/yr`, orbital amp `< 0.005 mag` | IRSA ZTF |
| UV / Mid-IR / X-ray / Radio | GALEX `0` dets (433 s NUV); `W1−W2 = −0.012`; eRASS1/CSC/2RXS/Swift/NVSS/FIRST/4FGL/ATNF = `0` | MAST / AllWISE / HEASARC |
| Predicted RV semi-amplitude | `K1 ≈ 25 km/s` (~50 km/s peak-to-peak); 0 spectra in DESI DR1 / SDSS DR18 | Keplerian orbit |

## Repository layout

- `site/index.html` — self-contained monochrome observing-log webpage with embedded sky images and 5 interactive SVG charts.
- `REPORT.md` — full technical audit, 13-band SED, ZTF light curve, Galactic kinematics, mass posteriors, and follow-up plan.
- `rust/` — high-performance Rust (`rayon` + `parquet` + `arrow` + `tokio`) downloader, 5.94M-orbit multi-stream scanner, TAP enricher, and blind astrometric periodogram/bootstrap vetter.
- `data/ast_3529448096281322368.csv` — raw per-CCD Gaia DR4 epoch astrometry (66 usable transits).
- `data/ztf_3529448096281322368.csv` — 7.24-year ZTF multi-band light curve (567 clean epochs).
- `data/audit_results.json` — full-covariance 10,000-draw Monte Carlo posteriors and periodogram data.
- `data/esa_bh.csv` — ESA Gaia DR4 `bh_two_body_orbit` exclusion list (126 sources).
- `data/runner_ups.csv` — additional verified 98–100/100 bootstrap compact-object candidates found in the same sweep.
- `figures/` — Legacy Survey DR10 color sky cutouts.

## Reproducing with the Rust engine

```bash
cd rust
cargo build --release

# 1. Download all Gaia DR4 NSS main + supplementary + mass + VIM parquet tables (~2.95 GB, ~50 s)
./target/release/dr4-bh-engine download --data-dir ../dr4_data --concurrency 32

# 2. Scan all 5,938,714 orbits across all CPU cores (~0.5–1.0 s)
./target/release/dr4-bh-engine scan --data-dir ../dr4_data --esa-bh-csv ../data/esa_bh.csv --out-dir ../out

# 3. Enrich with GaiaSource CMD + single-star & inner-binary darkness bounds
./target/release/dr4-bh-engine enrich --input ../out/all_streams.csv --output ../out/enriched.csv

# 4. Run blind 8,000-frequency astrometric periodogram, jackknife, and 100-trial bootstrap
./target/release/dr4-bh-engine ast-vet \
  --ast-csv ../data/ast_3529448096281322368.csv \
  --period 677.74 --ecc 0.384 --m1 0.48 --plx-bias=-0.0505
```

Gaia DR4 data © ESA/Gaia/DPAC (CC BY-SA 3.0 IGO). Legacy Survey DR10 images © DESI Legacy Imaging Surveys. ZTF data © Caltech/IPAC.
