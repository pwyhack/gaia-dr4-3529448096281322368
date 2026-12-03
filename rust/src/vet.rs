use crate::cdn::build_client;
use crate::math::{solve_wls, thiele_innes_to_campbell};
use anyhow::Result;
use reqwest::Client;
use serde::{Deserialize, Serialize};
use std::path::Path;

const SIMBAD_URLS: &[&str] = &[
    "https://simbad.harvard.edu/simbad/sim-tap/sync",
    "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
];
const VIZIER_TAP_URL: &str = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync";

#[derive(Debug, Serialize, Deserialize, Default)]
pub struct MultiWavelengthReport {
    pub source_id: i64,
    pub ra: f64,
    pub dec: f64,
    pub simbad_id: String,
    pub simbad_otype: String,
    pub simbad_sptype: String,
    pub simbad_nbref: String,
    pub j_mag: f64,
    pub h_mag: f64,
    pub k_mag: f64,
    pub w1_mag: f64,
    pub w2_mag: f64,
    pub w3_mag: f64,
    pub w4_mag: f64,
    pub w1_w2: f64,
    pub w2_w3: f64,
    pub galex_nuv: f64,
    pub galex_fuv: f64,
    pub xray_match: String,
    pub flags_summary: String,
}

async fn post_tap_csv(client: &Client, url: &str, adql: &str) -> Result<String> {
    let resp = client
        .post(url)
        .form(&[
            ("REQUEST", "doQuery"),
            ("LANG", "ADQL"),
            ("FORMAT", "csv"),
            ("QUERY", adql),
        ])
        .timeout(std::time::Duration::from_secs(12))
        .send()
        .await?;
    let status = resp.status();
    let txt = resp.text().await?;
    if !status.is_success() || txt.trim_start().starts_with('<') {
        anyhow::bail!("TAP {url} error ({status}): {}", &txt[..txt.len().min(200)]);
    }
    Ok(txt)
}

fn parse_first_row_map(csv_txt: &str) -> Option<std::collections::HashMap<String, String>> {
    let mut rdr = csv::Reader::from_reader(csv_txt.as_bytes());
    let headers = rdr.headers().ok()?.clone();
    let rec = rdr.records().next()?.ok()?;
    let mut map = std::collections::HashMap::new();
    for (h, v) in headers.iter().zip(rec.iter()) {
        map.insert(h.to_string(), v.trim().to_string());
    }
    Some(map)
}

fn f64_from(map: &std::collections::HashMap<String, String>, key: &str) -> f64 {
    map.get(key)
        .and_then(|v| v.parse::<f64>().ok())
        .unwrap_or(f64::NAN)
}

pub async fn query_multiwavelength(
    client: &Client,
    source_id: i64,
    ra: f64,
    dec: f64,
) -> MultiWavelengthReport {
    let mut rep = MultiWavelengthReport {
        source_id,
        ra,
        dec,
        j_mag: f64::NAN,
        h_mag: f64::NAN,
        k_mag: f64::NAN,
        w1_mag: f64::NAN,
        w2_mag: f64::NAN,
        w3_mag: f64::NAN,
        w4_mag: f64::NAN,
        w1_w2: f64::NAN,
        w2_w3: f64::NAN,
        galex_nuv: f64::NAN,
        galex_fuv: f64::NAN,
        ..Default::default()
    };

    // 1. SIMBAD cone search (5 arcsec)
    let sim_q = format!(
        "SELECT TOP 1 main_id, otype_txt, sp_type, nbref, \
         DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6}, {dec:.6}))*3600 AS sep \
         FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6}, {dec:.6}, 0.0014))=1 \
         ORDER BY sep ASC"
    );
    for url in SIMBAD_URLS {
        if let Ok(txt) = post_tap_csv(client, url, &sim_q).await {
            if let Some(m) = parse_first_row_map(&txt) {
                rep.simbad_id = m.get("main_id").cloned().unwrap_or_default();
                rep.simbad_otype = m.get("otype_txt").cloned().unwrap_or_default();
                rep.simbad_sptype = m.get("sp_type").cloned().unwrap_or_default();
                rep.simbad_nbref = m.get("nbref").cloned().unwrap_or_default();
            }
            break;
        }
    }

    // 2. VizieR AllWISE (3 arcsec) — also includes 2MASS J, H, K!
    let wise_q = format!(
        "SELECT TOP 1 Jmag, Hmag, Kmag, W1mag, W2mag, W3mag, W4mag \
         FROM \"II/328/allwise\" \
         WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {ra:.6}, {dec:.6}, 0.0012))"
    );
    if let Ok(txt) = post_tap_csv(client, VIZIER_TAP_URL, &wise_q).await {
        if let Some(m) = parse_first_row_map(&txt) {
            rep.j_mag = f64_from(&m, "Jmag");
            rep.h_mag = f64_from(&m, "Hmag");
            rep.k_mag = f64_from(&m, "Kmag");
            rep.w1_mag = f64_from(&m, "W1mag");
            rep.w2_mag = f64_from(&m, "W2mag");
            rep.w3_mag = f64_from(&m, "W3mag");
            rep.w4_mag = f64_from(&m, "W4mag");
            rep.w1_w2 = rep.w1_mag - rep.w2_mag;
            rep.w2_w3 = rep.w2_mag - rep.w3_mag;
        }
    }

    // 3. VizieR GALEX AIS (5 arcsec)
    let galex_q = format!(
        "SELECT TOP 1 FUVmag, NUVmag \
         FROM \"II/335/galex_ais\" \
         WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {ra:.6}, {dec:.6}, 0.0015))"
    );
    if let Ok(txt) = post_tap_csv(client, VIZIER_TAP_URL, &galex_q).await {
        if let Some(m) = parse_first_row_map(&txt) {
            rep.galex_fuv = f64_from(&m, "FUVmag");
            rep.galex_nuv = f64_from(&m, "NUVmag");
        }
    }

    // 4. VizieR X-ray check: eRASS1 (J/A+A/682/A34/erass1-m, 12 arcsec) and 2RXS (J/A+A/588/A103/cat2rxs, 20 arcsec)
    let mut xhits = Vec::new();
    let erass_q = format!(
        "SELECT TOP 1 IAUName, MLFlux1 \
         FROM \"J/A+A/682/A34/erass1-m\" \
         WHERE 1=CONTAINS(POINT('ICRS', RA_ICRS, DE_ICRS), CIRCLE('ICRS', {ra:.6}, {dec:.6}, 0.0035))"
    );
    if let Ok(txt) = post_tap_csv(client, VIZIER_TAP_URL, &erass_q).await {
        if let Some(m) = parse_first_row_map(&txt) {
            if let Some(name) = m.get("IAUName") {
                xhits.push(format!("eRASS1:{name}"));
            }
        }
    }
    let rxs_q = format!(
        "SELECT TOP 1 2RXS, CRate \
         FROM \"J/A+A/588/A103/cat2rxs\" \
         WHERE 1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {ra:.6}, {dec:.6}, 0.0055))"
    );
    if let Ok(txt) = post_tap_csv(client, VIZIER_TAP_URL, &rxs_q).await {
        if let Some(m) = parse_first_row_map(&txt) {
            if let Some(name) = m.get("2RXS") {
                xhits.push(format!("2RXS:{name}"));
            }
        }
    }
    rep.xray_match = if xhits.is_empty() {
        "none".to_string()
    } else {
        xhits.join(";")
    };

    // Flag dusty disk (W1-W2 > 0.25 or W2-W3 > 0.6) or UV excess
    let mut fl = Vec::new();
    if rep.w1_w2.is_finite() && rep.w1_w2 > 0.25 {
        fl.push("IR_EXCESS_W1W2");
    }
    if rep.w2_w3.is_finite() && rep.w2_w3 > 0.7 {
        fl.push("IR_EXCESS_W2W3");
    }
    if rep.galex_fuv.is_finite() {
        fl.push("GALEX_FUV");
    }
    if rep.xray_match != "none" {
        fl.push("XRAY_DETECTED");
    }
    if !rep.simbad_otype.is_empty() {
        fl.push("IN_SIMBAD");
    }
    rep.flags_summary = if fl.is_empty() {
        "CLEAN".to_string()
    } else {
        fl.join("|")
    };
    rep
}

/// Run blind circular astrometric periodogram over transit-level (t_day, psi_rad, al_mas, err_mas, pf).
/// Returns (chi2_single, best_period, best_chi2, a0_mas, inc_deg, plx_mas).
#[allow(dead_code)]
pub fn blind_astrometric_periodogram(
    transits: &[(f64, f64, f64, f64, f64)],
    p_min: f64,
    p_max: f64,
    n_grid: usize,
) -> Option<(f64, f64, f64, f64, f64, f64)> {
    use rayon::prelude::*;
    let tref = 2739.375;
    let y: Vec<f64> = transits.iter().map(|r| r.2).collect();
    let sig: Vec<f64> = transits.iter().map(|r| r.3.hypot(0.045)).collect();
    let x5: Vec<Vec<f64>> = transits
        .iter()
        .map(|&(t, psi, _, _, pf)| {
            let dt = (t - tref) / 365.25;
            let (s, c) = psi.sin_cos();
            vec![s, c, pf, s * dt, c * dt]
        })
        .collect();
    let (_, _, chi2_single, _) = solve_wls(&x5, &y, &sig)?;

    let f_min = 1.0 / p_max;
    let f_max = 1.0 / p_min;
    let best = (0..n_grid)
        .into_par_iter()
        .filter_map(|i| {
            let freq = f_min + (i as f64) * (f_max - f_min) / (n_grid as f64);
            let per = 1.0 / freq;
            let x9: Vec<Vec<f64>> = transits
                .iter()
                .map(|&(t, psi, _, _, pf)| {
                    let dt = (t - tref) / 365.25;
                    let (s, c) = psi.sin_cos();
                    let ang = 2.0 * std::f64::consts::PI * (t - tref) / per;
                    let (sa, ca) = ang.sin_cos();
                    vec![s, c, pf, s * dt, c * dt, s * ca, c * ca, s * sa, c * sa]
                })
                .collect();
            let (p, _, chi2, _) = solve_wls(&x9, &y, &sig)?;
            Some((chi2, per, p))
        })
        .min_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal))?;

    let (best_chi2, best_p, params) = best;
    let (a0, _, _, inc) = thiele_innes_to_campbell(params[6], params[5], params[8], params[7])?;
    Some((chi2_single, best_p, best_chi2, a0, inc, params[2]))
}

pub async fn run_vet_multiwavelength(in_csv: &Path, out_csv: &Path, top_n: usize) -> Result<()> {
    let client = build_client()?;
    let mut rdr = csv::Reader::from_path(in_csv)?;
    let headers = rdr.headers()?.clone();
    let i_sid = headers.iter().position(|h| h == "source_id").unwrap();
    let i_ra = headers.iter().position(|h| h == "ra").unwrap();
    let i_dec = headers.iter().position(|h| h == "dec").unwrap();

    let mut targets = Vec::new();
    for rec in rdr.records().take(top_n).flatten() {
        if let (Ok(sid), Ok(ra), Ok(dec)) = (
            rec[i_sid].parse::<i64>(),
            rec[i_ra].parse::<f64>(),
            rec[i_dec].parse::<f64>(),
        ) {
            if ra.is_finite() && dec.is_finite() {
                targets.push((sid, ra, dec));
            }
        }
    }

    eprintln!(
        "[vet] querying SIMBAD + AllWISE + 2MASS + GALEX + eRASS1/2RXS for top {} targets (8 concurrent)...",
        targets.len()
    );
    use futures::stream::{self, StreamExt};
    let reps: Vec<MultiWavelengthReport> = stream::iter(targets.into_iter())
        .map(|(sid, ra, dec)| {
            let client = client.clone();
            async move { query_multiwavelength(&client, sid, ra, dec).await }
        })
        .buffered(8)
        .collect()
        .await;

    let mut wtr = csv::Writer::from_path(out_csv)?;
    for (idx, rep) in reps.iter().enumerate() {
        eprintln!(
            "  [{:2}/{}] {:>20} SIMBAD={:<18} ({:<8} sp={:<6} ref={:<3}) W1-W2={:+5.2} W2-W3={:+5.2} NUV={:5.1} X={:<10} {}",
            idx + 1,
            reps.len(),
            rep.source_id,
            rep.simbad_id,
            rep.simbad_otype,
            rep.simbad_sptype,
            rep.simbad_nbref,
            rep.w1_w2,
            rep.w2_w3,
            rep.galex_nuv,
            rep.xray_match,
            rep.flags_summary
        );
        wtr.serialize(rep)?;
    }
    wtr.flush()?;
    Ok(())
}
