# Gaia DR4 3529448096281322368

An uncatalogued **677.7-day detached astrometric binary** discovered in Gaia DR4 (released 2 Dec 2026) using a custom multi-threaded Rust scanner (`rust/`) that swept all **5,938,714** DR4 main and supplementary two-body orbits in ~1 second.

A high-latitude, non-variable **M0V red dwarf** ($M_1 \approx 0.46\text{–}0.52\,M_\odot$, $G = 18.11$, $b = +50.7^\circ$, $d \approx 820\text{–}855\text{ pc}$) orbits an unseen compact companion of **$M_2 = 2.63^{+0.77}_{-0.55}\,M_\odot$** (Gaia DR4 `nss_masses`; our independent 10,000-draw full-covariance refit of the 66 raw transits gives $2.66^{+0.77}_{-0.56}\,M_\odot$ raw and $2.42^{+0.66}_{-0.49}\,M_\odot$ with a $-0.0505\text{ mas}$ parallax zero-point shift). It is **not** in ESA's Gaia DR4 black hole catalog (`bh_two_body_orbit`), **not** in Gaia DR3 NSS, and has no prior literature references.

> **Status:** Unconfirmed compact-object candidate straddling the heavy neutron star / lower mass-gap black hole boundary ($P(M_2 > 1.4\,M_\odot) > 99.4\%$, $P(M_2 > 2.3\,M_\odot) = 58\text{–}73\%$). Unlike luminous-giant candidates, a normal main-sequence companion or equal-mass main-sequence inner binary is ruled out by 5.4–7.5 magnitudes, and the 12-band Pan-STARRS + Gaia + 2MASS + AllWISE SED shows zero dust or blue excess. Spectroscopic RV follow-up ($K_1 \approx 25\text{ km/s}$ predicted) is needed to lock down $M_2$ independently of the ~10% parallax error.

<p>
  <img src="figures/legacy_dr10_close.jpg" width="340" alt="Legacy Survey DR10 2-arcmin cutout centered on Gaia DR4 3529448096281322368">
  <img src="figures/legacy_dr10_wide.jpg" width="340" alt="Legacy Survey DR10 8-arcmin field around Gaia DR4 3529448096281322368">
</p>

*Legacy Survey DR10 color images centered on Gaia DR4 3529448096281322368 (left: 2′ across; right: 8′ across). The target is the isolated orange M0V dwarf at center; the nearest Gaia DR4 source is 27.8″ away.*

## Key numbers

| Parameter | Value | Source |
|---|---|---|
| Gaia DR4 `source_id` | `3529448096281322368` | Gaia DR4 |
| Coordinates (J2000) | `12h 47m 43.55s, -12° 07′ 29.7″` (`191.93145°, -12.12491°`) | Gaia DR4 |
| Galactic latitude $b$ | `+50.74°` ($A_G = 0.217\text{ mag}$) | Gaia DR4 |
| Primary star | M0V dwarf ($G = 18.11$, $M_G = +8.24$, $T_{\rm eff} = 3788\text{ K}$, $\log g = 4.76$, $[\text{M/H}] = -0.30$) | Gaia DR4 + PS1 + 2MASS + AllWISE |
| Orbital period $P$ | `677.74 ± 5.75 d` (~3 full cycles observed) | Gaia DR4 `Orbital` |
| Eccentricity $e$ | `0.384 ± 0.101` | Gaia DR4 `Orbital` |
| Inclination $i$ | `47.3° ± 5.2°` (independent refit: `46.4°`) | Gaia DR4 / `ast-vet` |
| Photocenter semimajor axis $a_0$ | `2.273 ± 0.152 mas` (independent refit: `2.196 mas`) | Gaia DR4 / `ast-vet` |
| Parallax $\varpi$ | `1.170 ± 0.124 mas` (zp-corr: `1.221 mas`, $d \approx 820\text{–}855\text{ pc}$) | Gaia DR4 |
| Companion mass $M_2$ | `2.63 (+0.77 / -0.55) M☉` (independent MC: `2.42–2.66 M☉`) | `nss_masses` / 10k MC |
| Blind periodogram | #1 peak `669.9 d` ($\Delta\chi^2 = +576.1$); beats #2 peak by $\Delta\chi^2 = 177$ | `rust/src/epoch.rs` |
| Jackknife / Bootstrap | Min leave-1-out $\Delta\chi^2 = 486.2$; **100 / 100** bootstrap trials recover $P$ | `rust/src/epoch.rs` |
| Mid-IR / X-ray | `W1 - W2 = -0.012 ± 0.080` (zero dust); 0 matches in 2RXS / XMM / Swift 2SXPS | AllWISE / HEASARC |
| Predicted RV semi-amplitude $K_1$ | `~25 km/s` (~50 km/s peak-to-peak) | Keplerian orbit |

## Repository layout

- `site/index.html` — self-contained research note with embedded sky images and interactive SVG charts.
- `REPORT.md` — full technical audit, SED comparison, mass posteriors, and follow-up plan.
- `rust/` — high-performance Rust (`rayon` + `parquet` + `arrow` + `tokio`) downloader, 5.94M-orbit multi-stream scanner, TAP enricher, and blind astrometric periodogram/bootstrap vetter.
- `data/ast_3529448096281322368.csv` — raw per-CCD Gaia DR4 epoch astrometry (66 usable transits).
- `data/audit_results.json` — full-covariance 10,000-draw Monte Carlo posteriors and periodogram data.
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

Gaia DR4 data © ESA/Gaia/DPAC (CC BY-SA 3.0 IGO). Legacy Survey DR10 images © DESI Legacy Imaging Surveys.
