use crate::cdn::{build_client, tap_query_csv};
use crate::math::{
    beta_equal_binary_ms, beta_single_ms, mg_equal_binary_ms, mg_main_sequence, solve_m2,
};
use anyhow::Result;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::path::Path;

#[allow(dead_code)]
#[derive(Debug, Deserialize)]
pub struct ScanRow {
    pub stream: String,
    pub table: String,
    pub source_id: i64,
    pub solution_type: String,
    pub flags: i64,
    pub gof: f64,
    pub significance: f64,
    pub n_good_al: f64,
    pub parallax: f64,
    pub parallax_error: f64,
    pub plx_snr: f64,
    pub period: f64,
    pub eccentricity: f64,
    pub inclination_deg: f64,
    pub sini: f64,
    pub a0_mas: f64,
    pub a0_err: f64,
    pub k1_kms: f64,
    pub k1_err: f64,
    pub rv_n_good: f64,
    pub f_astro: f64,
    pub f_spec: f64,
    pub f_true: f64,
    pub plx_orb: f64,
    pub plx_ratio: f64,
    pub plx_ratio_err: f64,
    pub has_nss_mass: bool,
    pub m1_cat: f64,
    pub m2_cat: f64,
    pub m2_dark_08: f64,
    pub m2_dark_cat: f64,
    pub m2_true_08: f64,
    pub m2_true_cat: f64,
    pub in_vim: bool,
    pub largest_phase_gap: f64,
    pub bootstrap_prob: f64,
}

#[allow(dead_code)]
#[derive(Debug, Default, Clone)]
pub struct GaiaSourceInfo {
    pub ra: f64,
    pub dec: f64,
    pub l: f64,
    pub b: f64,
    pub g_mag: f64,
    pub bp_rp: f64,
    pub teff: f64,
    pub logg: f64,
    pub ag: f64,
    pub e_bp_rp: f64,
    pub ruwe: f64,
    pub ipd_multi: f64,
    pub vbroad: f64,
    pub var_flag: String,
    pub frac_sb2: f64,
}

#[derive(Debug, Serialize)]
pub struct EnrichedRow {
    pub stream: String,
    pub table: String,
    pub source_id: i64,
    pub solution_type: String,
    pub ra: f64,
    pub dec: f64,
    pub gal_b: f64,
    pub period: f64,
    pub eccentricity: f64,
    pub inclination_deg: f64,
    pub significance: f64,
    pub gof: f64,
    pub parallax: f64,
    pub plx_snr: f64,
    pub f_astro: f64,
    pub f_spec: f64,
    pub f_true: f64,
    pub plx_ratio: f64,
    pub plx_ratio_err: f64,
    pub g_mag: f64,
    pub bp_rp: f64,
    pub mg_abs: f64,
    pub bprp0: f64,
    pub teff: f64,
    pub logg: f64,
    pub ag: f64,
    pub ruwe: f64,
    pub ipd_multi: f64,
    pub var_flag: String,
    pub frac_sb2: f64,
    pub m1_used: f64,
    pub m2_est: f64,
    pub mg_1ms: f64,
    pub mg_2ms: f64,
    pub beta_1ms: f64,
    pub beta_2ms: f64,
    pub beta_max_2sig: f64,
    pub delta_mg_1ms: f64, // M_G(obs) - M_G(1 MS star of M2): > 0 means MS star alone is BRIGHTER than entire system!
    pub delta_mg_2ms: f64, // M_G(obs) - M_G(2 MS stars of M2/2): > 0 means even an inner binary is BRIGHTER than entire system!
    pub score: f64,
    pub verdict: String,
}

fn parse_opt_f64(s: Option<&str>) -> f64 {
    s.and_then(|v| v.trim().parse::<f64>().ok())
        .unwrap_or(f64::NAN)
}

/// Fetch GaiaSource rows in batches from Gaia DR4 TAP.
pub async fn fetch_gaia_source_tap(sids: &[i64]) -> Result<HashMap<i64, GaiaSourceInfo>> {
    let client = build_client()?;
    let mut map = HashMap::new();
    let batch_size = 300;
    for (bi, chunk) in sids.chunks(batch_size).enumerate() {
        let id_list = chunk
            .iter()
            .map(|id| id.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let adql = format!(
            "SELECT source_id, ra, dec, l, b, phot_g_mean_mag, bp_rp, \
             teff, logg, ag, ebpminrp, \
             ruwe, ipd_frac_multi_peak, vbroad, phot_variable_flag, fraction_double_lined \
             FROM gaiadr4.gaia_source WHERE source_id IN ({id_list})"
        );
        // Fallback column names if DR4 TAP uses slightly different names
        let csv_text = match tap_query_csv(&client, &adql).await {
            Ok(t) => t,
            Err(e) => {
                eprintln!("[tap] batch {bi} first query failed ({e}), trying simplified DR4 columns...");
                let adql2 = format!(
                    "SELECT source_id, ra, dec, l, b, phot_g_mean_mag, bp_rp, \
                     ruwe, ipd_frac_multi_peak, phot_variable_flag \
                     FROM gaiadr4.gaia_source WHERE source_id IN ({id_list})"
                );
                tap_query_csv(&client, &adql2).await?
            }
        };
        let mut rdr = csv::Reader::from_reader(csv_text.as_bytes());
        let headers = rdr.headers()?.clone();
        let hidx = |name: &str| headers.iter().position(|h| h == name);
        let i_sid = hidx("source_id");
        let i_ra = hidx("ra");
        let i_dec = hidx("dec");
        let i_l = hidx("l");
        let i_b = hidx("b");
        let i_g = hidx("phot_g_mean_mag");
        let i_bprp = hidx("bp_rp");
        let i_teff = hidx("teff_gspphot").or_else(|| hidx("teff"));
        let i_logg = hidx("logg_gspphot").or_else(|| hidx("logg"));
        let i_ag = hidx("ag_gspphot").or_else(|| hidx("ag"));
        let i_ebv = hidx("ebpminrp_gspphot").or_else(|| hidx("ebpminrp"));
        let i_ruwe = hidx("ruwe");
        let i_ipd = hidx("ipd_frac_multi_peak");
        let i_vb = hidx("vbroad");
        let i_var = hidx("phot_variable_flag");
        let i_sb2 = hidx("fraction_double_lined");

        for rec in rdr.records().flatten() {
            let Some(sid) = i_sid.and_then(|i| rec.get(i)).and_then(|s| s.parse::<i64>().ok())
            else {
                continue;
            };
            let info = GaiaSourceInfo {
                ra: parse_opt_f64(i_ra.and_then(|i| rec.get(i))),
                dec: parse_opt_f64(i_dec.and_then(|i| rec.get(i))),
                l: parse_opt_f64(i_l.and_then(|i| rec.get(i))),
                b: parse_opt_f64(i_b.and_then(|i| rec.get(i))),
                g_mag: parse_opt_f64(i_g.and_then(|i| rec.get(i))),
                bp_rp: parse_opt_f64(i_bprp.and_then(|i| rec.get(i))),
                teff: parse_opt_f64(i_teff.and_then(|i| rec.get(i))),
                logg: parse_opt_f64(i_logg.and_then(|i| rec.get(i))),
                ag: parse_opt_f64(i_ag.and_then(|i| rec.get(i))),
                e_bp_rp: parse_opt_f64(i_ebv.and_then(|i| rec.get(i))),
                ruwe: parse_opt_f64(i_ruwe.and_then(|i| rec.get(i))),
                ipd_multi: parse_opt_f64(i_ipd.and_then(|i| rec.get(i))),
                vbroad: parse_opt_f64(i_vb.and_then(|i| rec.get(i))),
                var_flag: i_var
                    .and_then(|i| rec.get(i))
                    .unwrap_or("")
                    .trim()
                    .to_string(),
                frac_sb2: parse_opt_f64(i_sb2.and_then(|i| rec.get(i))),
            };
            map.insert(sid, info);
        }
        eprintln!(
            "[enrich] fetched batch {}/{} ({} total matched)",
            bi + 1,
            (sids.len() + batch_size - 1) / batch_size,
            map.len()
        );
    }
    Ok(map)
}

pub async fn run_enrich(in_csv: &Path, out_csv: &Path, max_rows: usize) -> Result<()> {
    let mut rdr = csv::Reader::from_path(in_csv)?;
    let mut rows: Vec<ScanRow> = Vec::new();
    for rec in rdr.deserialize() {
        if let Ok(r) = rec {
            rows.push(r);
        }
    }
    eprintln!("[enrich] loaded {} rows from {:?}", rows.len(), in_csv);

    // Prioritize top unique source_ids (up to max_rows)
    let mut unique_sids = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for r in &rows {
        if seen.insert(r.source_id) {
            unique_sids.push(r.source_id);
            if unique_sids.len() >= max_rows {
                break;
            }
        }
    }
    eprintln!("[enrich] querying GaiaSource via TAP for {} unique sources...", unique_sids.len());
    let gs_map = fetch_gaia_source_tap(&unique_sids).await?;

    let mut out = Vec::new();
    for r in &rows {
        let Some(gs) = gs_map.get(&r.source_id) else {
            continue;
        };
        let ag = if gs.ag.is_finite() { gs.ag } else { 0.0 };
        let ebv = if gs.e_bp_rp.is_finite() { gs.e_bp_rp } else { 0.0 };
        let mg_abs = if gs.g_mag.is_finite() && r.parallax > 0.0 {
            gs.g_mag + 5.0 * (r.parallax / 100.0).log10() - ag
        } else {
            f64::NAN
        };
        let bprp0 = gs.bp_rp - ebv;

        // Estimate conservative primary mass M1 from catalog or CMD
        let m1_used = if r.m1_cat.is_finite() && r.m1_cat >= 0.4 {
            r.m1_cat
        } else if mg_abs.is_finite() && mg_abs > 10.0 {
            0.6 // white dwarf!
        } else if mg_abs.is_finite() && mg_abs > 5.5 {
            0.7 // K/M dwarf
        } else {
            0.8 // conservative evolved / solar-type floor
        };

        let f_use = if r.f_true.is_finite() && r.f_true > 0.0 {
            r.f_true
        } else if r.f_astro.is_finite() && r.f_astro > 0.0 {
            r.f_astro
        } else {
            r.f_spec
        };
        let m2_est = solve_m2(f_use, m1_used);
        let b_frac = m2_est / (m1_used + m2_est);

        let mg_1ms = mg_main_sequence(m2_est);
        let mg_2ms = mg_equal_binary_ms(m2_est);
        let beta_1ms = beta_single_ms(mg_abs, m2_est);
        let beta_2ms = beta_equal_binary_ms(mg_abs, m2_est);

        // FIXED SIGN: 2-sigma upper limit on companion flux fraction uses plx_ratio - 2 * err
        let beta_max_2sig = if r.plx_ratio.is_finite() && r.plx_ratio_err.is_finite() {
            (b_frac * (1.0 - (r.plx_ratio - 2.0 * r.plx_ratio_err))).clamp(0.0, 1.0)
        } else {
            f64::NAN
        };

        let delta_mg_1ms = mg_abs - mg_1ms;
        let delta_mg_2ms = mg_abs - mg_2ms;

        // Classify and score!
        // Best dormant BH candidates:
        //  1) NON_VARIABLE (avoids W Ser / Algol / LPV impostors!)
        //  2) Low ipd_frac_multi_peak (<= 2)
        //  3) EXCLUDES BOTH 1 MS star AND 2 equal-mass MS stars (delta_mg_2ms > 0.5 OR beta_2ms > beta_max_2sig + 0.10)
        //  4) High M2 (>= 2.5 Msun, ideally >= 3.0 Msun) and clean parallax (plx_snr >= 12)
        let is_nonvar = gs.var_flag == "NON_VARIABLE" || gs.var_flag.is_empty();
        let ipd_ok = !gs.ipd_multi.is_finite() || gs.ipd_multi <= 2.0;

        let (verdict, mut score) = if delta_mg_2ms.is_finite() && delta_mg_2ms > 0.8 && m2_est >= 2.5
        {
            ("GOLD_DARK_EXCLUDES_TRIPLE".to_string(), 100.0 + delta_mg_2ms * 10.0 + m2_est * 5.0)
        } else if beta_max_2sig.is_finite()
            && beta_2ms > beta_max_2sig + 0.08
            && m2_est >= 2.5
        {
            (
                "GOLD_ASTROSPEC_EXCLUDES_TRIPLE".to_string(),
                95.0 + (beta_2ms - beta_max_2sig) * 40.0 + m2_est * 5.0,
            )
        } else if (delta_mg_1ms.is_finite() && delta_mg_1ms > 1.0 && m2_est >= 2.5)
            || (beta_max_2sig.is_finite() && beta_1ms > beta_max_2sig + 0.12 && m2_est >= 2.5)
        {
            (
                "SILVER_EXCLUDES_SINGLE_MS".to_string(),
                60.0 + delta_mg_1ms.max(0.0) * 5.0 + m2_est * 4.0,
            )
        } else {
            ("LUMINOUS_OR_AMBIGUOUS".to_string(), 0.0)
        };

        if is_nonvar {
            score += 20.0;
        } else {
            score -= 15.0;
        }
        if !ipd_ok {
            score -= 30.0;
        }
        if gs.frac_sb2.is_finite() && gs.frac_sb2 > 0.05 {
            score -= 40.0;
        }
        // Also penalize huge extinction (ag > 3.5) or missing ag near the galactic plane (|b| < 5)
        if gs.ag.is_finite() && gs.ag > 3.5 {
            score -= 25.0;
        }
        if !gs.ag.is_finite() && gs.b.abs() < 6.0 {
            score -= 20.0;
        }
        // Bonus for nearby clean parallaxes (plx >= 0.4 mas) and non-giant/dwarf primaries (mg_abs > 1.0)
        if r.parallax >= 0.4 {
            score += 15.0;
        }
        if mg_abs.is_finite() && mg_abs > 1.0 {
            score += 20.0;
        }

        out.push(EnrichedRow {
            stream: r.stream.clone(),
            table: r.table.clone(),
            source_id: r.source_id,
            solution_type: r.solution_type.clone(),
            ra: gs.ra,
            dec: gs.dec,
            gal_b: gs.b,
            period: r.period,
            eccentricity: r.eccentricity,
            inclination_deg: r.inclination_deg,
            significance: r.significance,
            gof: r.gof,
            parallax: r.parallax,
            plx_snr: r.plx_snr,
            f_astro: r.f_astro,
            f_spec: r.f_spec,
            f_true: r.f_true,
            plx_ratio: r.plx_ratio,
            plx_ratio_err: r.plx_ratio_err,
            g_mag: gs.g_mag,
            bp_rp: gs.bp_rp,
            mg_abs,
            bprp0,
            teff: gs.teff,
            logg: gs.logg,
            ag,
            ruwe: gs.ruwe,
            ipd_multi: gs.ipd_multi,
            var_flag: gs.var_flag.clone(),
            frac_sb2: gs.frac_sb2,
            m1_used,
            m2_est,
            mg_1ms,
            mg_2ms,
            beta_1ms,
            beta_2ms,
            beta_max_2sig,
            delta_mg_1ms,
            delta_mg_2ms,
            score,
            verdict,
        });
    }

    out.sort_by(|a, b| b.score.partial_cmp(&a.score).unwrap_or(std::cmp::Ordering::Equal));
    let mut wtr = csv::Writer::from_path(out_csv)?;
    for r in &out {
        wtr.serialize(r)?;
    }
    wtr.flush()?;

    eprintln!("\n=== TOP 30 ENRICHED CANDIDATES (sorted by dormant-BH score) ===");
    eprintln!(
        "{:>20} {:>16} {:>12} {:>7} {:>5} {:>5} {:>5} {:>6} {:>6} {:>6} {:>5} {:>5} {:>6} {:>6} {:>28}",
        "source_id", "stream", "var", "P(d)", "sig", "plx", "M1", "M2", "MG", "Teff", "b1MS", "b2MS", "dMG1", "dMG2", "verdict"
    );
    for r in out.iter().take(30) {
        eprintln!(
            "{:>20} {:>16} {:>12} {:>7.1} {:>5.1} {:>5.2} {:>5.2} {:>6.2} {:>6.2} {:>6.0} {:>5.2} {:>5.2} {:>+6.2} {:>+6.2} {:>28}",
            r.source_id,
            r.stream,
            r.var_flag,
            r.period,
            r.significance,
            r.parallax,
            r.m1_used,
            r.m2_est,
            r.mg_abs,
            r.teff,
            r.beta_1ms,
            r.beta_2ms,
            r.delta_mg_1ms,
            r.delta_mg_2ms,
            r.verdict
        );
    }
    Ok(())
}
