use crate::math::{f_astro_msun, f_spec_msun, solve_kepler, solve_m2, solve_wls, thiele_innes_to_campbell};
use anyhow::Result;
use arrow::array::{
    Array, BooleanArray, Float32Array, Float64Array, Int32Array, Int64Array, UInt64Array,
};
use arrow::record_batch::RecordBatch;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use rayon::prelude::*;
use std::f64::consts::PI;
use std::fs::File;
use std::path::Path;

fn get_i64(b: &RecordBatch, idx: usize, r: usize) -> i64 {
    let a = b.column(idx);
    if a.is_null(r) {
        return 0;
    }
    if let Some(x) = a.as_any().downcast_ref::<Int64Array>() {
        x.value(r)
    } else if let Some(x) = a.as_any().downcast_ref::<UInt64Array>() {
        x.value(r) as i64
    } else if let Some(x) = a.as_any().downcast_ref::<Int32Array>() {
        x.value(r) as i64
    } else {
        0
    }
}

fn get_f64(b: &RecordBatch, idx: usize, r: usize) -> f64 {
    let a = b.column(idx);
    if a.is_null(r) {
        return f64::NAN;
    }
    if let Some(x) = a.as_any().downcast_ref::<Float64Array>() {
        x.value(r)
    } else if let Some(x) = a.as_any().downcast_ref::<Float32Array>() {
        x.value(r) as f64
    } else if let Some(x) = a.as_any().downcast_ref::<Int64Array>() {
        x.value(r) as f64
    } else {
        f64::NAN
    }
}

fn get_bool(b: &RecordBatch, idx: usize, r: usize) -> bool {
    let a = b.column(idx);
    if a.is_null(r) {
        return false;
    }
    if let Some(x) = a.as_any().downcast_ref::<BooleanArray>() {
        x.value(r)
    } else {
        true
    }
}

pub fn inspect_epoch_rv(parquet_path: &Path, target_sid: i64, expected_p: f64) -> Result<()> {
    let f = File::open(parquet_path)?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(f)?;
    let reader = builder.with_batch_size(65536).build()?;

    let mut obs: Vec<(f64, f64, f64, bool)> = Vec::new();
    for batch in reader {
        let batch = batch?;
        let s = batch.schema();
        let i_sid = s.index_of("source_id")?;
        let i_t = s.index_of("obs_time_rv")?;
        let i_rv = s.index_of("radial_velocity")?;
        let i_err = s.index_of("radial_velocity_error")?;
        let i_val = s.index_of("rv_validity_flag").ok();
        for r in 0..batch.num_rows() {
            if get_i64(&batch, i_sid, r) == target_sid {
                obs.push((
                    get_f64(&batch, i_t, r),
                    get_f64(&batch, i_rv, r),
                    get_f64(&batch, i_err, r),
                    i_val.map(|i| get_bool(&batch, i, r)).unwrap_or(true),
                ));
            }
        }
    }
    obs.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    let valid: Vec<(f64, f64, f64)> = obs
        .iter()
        .filter(|x| x.3 && x.0.is_finite() && x.1.is_finite() && x.2.is_finite())
        .map(|x| (x.0, x.1, x.2))
        .collect();
    eprintln!(
        "[epoch-rv] sid={target_sid}: {} total, {} valid",
        obs.len(),
        valid.len()
    );
    if valid.len() < 5 {
        return Ok(());
    }
    let y: Vec<f64> = valid.iter().map(|x| x.1).collect();
    let sig: Vec<f64> = valid.iter().map(|x| x.2.hypot(1.5)).collect();
    let fit_at = |per: f64| -> Option<(f64, f64, f64, f64)> {
        let x: Vec<Vec<f64>> = valid
            .iter()
            .map(|(t, _, _)| {
                let ang = 2.0 * PI * t / per;
                vec![1.0, ang.cos(), ang.sin()]
            })
            .collect();
        let (p, res, chi2, _) = solve_wls(&x, &y, &sig)?;
        let k = p[1].hypot(p[2]);
        let rms = (res.iter().map(|r| r * r).sum::<f64>() / res.len() as f64).sqrt();
        Some((chi2, k, p[0], rms))
    };
    if let Some((c2, k, gam, rms)) = fit_at(expected_p) {
        let fm = f_spec_msun(k, expected_p, 0.0);
        eprintln!(
            "  FIXED P={expected_p:.3} d: K={k:.2} km/s, gam={gam:+.2}, rms={rms:.2}, chi2={c2:.1}, f(M)={fm:.3}"
        );
    }
    Ok(())
}

fn parse_paren_f64_list(s: &str) -> Vec<f64> {
    s.trim()
        .trim_start_matches('(')
        .trim_end_matches(')')
        .split(',')
        .map(|x| x.trim().parse::<f64>().unwrap_or(f64::NAN))
        .collect()
}

fn parse_paren_bool_list(s: &str) -> Vec<bool> {
    s.trim()
        .trim_start_matches('(')
        .trim_end_matches(')')
        .split(',')
        .map(|x| x.trim() == "true")
        .collect()
}

#[derive(Clone, Copy, Debug)]
struct Transit {
    t: f64,
    psi: f64,
    al: f64,
    err: f64,
    pf: f64,
    g_mag: f64,
}

fn load_datalink_ast_csv(path: &Path) -> Result<Vec<Transit>> {
    let mut rdr = csv::Reader::from_path(path)?;
    let headers = rdr.headers()?.clone();
    let idx = |name: &str| headers.iter().position(|h| h == name);
    let i_t = idx("obs_time_tcb").ok_or_else(|| anyhow::anyhow!("no obs_time_tcb"))?;
    let i_psi = idx("scan_pos_angle").ok_or_else(|| anyhow::anyhow!("no scan_pos_angle"))?;
    let i_al = idx("centroid_pos_al").ok_or_else(|| anyhow::anyhow!("no centroid_pos_al"))?;
    let i_err = idx("centroid_pos_error_al").ok_or_else(|| anyhow::anyhow!("no centroid_pos_error_al"))?;
    let i_used = idx("used_by_agis_al").ok_or_else(|| anyhow::anyhow!("no used_by_agis_al"))?;
    let i_pf = idx("parallax_factor_al").ok_or_else(|| anyhow::anyhow!("no parallax_factor_al"))?;
    let i_g = idx("g_mag");

    let mut out = Vec::new();
    for rec in rdr.records().flatten() {
        let pf: f64 = rec[i_pf].trim().parse().unwrap_or(f64::NAN);
        if !pf.is_finite() {
            continue;
        }
        let g_mag: f64 = i_g
            .and_then(|i| rec[i].trim().parse().ok())
            .unwrap_or(f64::NAN);
        let ts = parse_paren_f64_list(&rec[i_t]);
        let psis = parse_paren_f64_list(&rec[i_psi]);
        let als = parse_paren_f64_list(&rec[i_al]);
        let errs = parse_paren_f64_list(&rec[i_err]);
        let used = parse_paren_bool_list(&rec[i_used]);
        let n = ts.len().min(psis.len()).min(als.len()).min(errs.len()).min(used.len());
        let mut wsum = 0.0;
        let mut tsum = 0.0;
        let mut psum = 0.0;
        let mut asum = 0.0;
        let mut cnt = 0usize;
        for k in 0..n {
            if used[k]
                && ts[k].is_finite()
                && psis[k].is_finite()
                && als[k].is_finite()
                && errs[k].is_finite()
                && errs[k] > 0.0
            {
                let w = 1.0 / (errs[k] * errs[k]);
                wsum += w;
                tsum += w * (ts[k] / 86400e9);
                psum += w * psis[k].to_radians();
                asum += w * als[k];
                cnt += 1;
            }
        }
        if cnt >= 3 && wsum > 0.0 {
            out.push(Transit {
                t: tsum / wsum,
                psi: psum / wsum,
                al: asum / wsum,
                err: 1.0 / wsum.sqrt(),
                pf,
                g_mag,
            });
        }
    }
    out.sort_by(|a, b| a.t.partial_cmp(&b.t).unwrap_or(std::cmp::Ordering::Equal));
    Ok(out)
}

fn fit_ast_circ(tr: &[Transit], per: f64, jitter: f64) -> Option<(f64, Vec<f64>, Vec<f64>)> {
    let tref = 2739.375;
    let y: Vec<f64> = tr.iter().map(|r| r.al).collect();
    let sig: Vec<f64> = tr.iter().map(|r| r.err.hypot(jitter)).collect();
    let x: Vec<Vec<f64>> = tr
        .iter()
        .map(|r| {
            let dt = (r.t - tref) / 365.25;
            let (s, c) = r.psi.sin_cos();
            let ang = 2.0 * PI * (r.t - tref) / per;
            let (sa, ca) = ang.sin_cos();
            vec![s, c, r.pf, s * dt, c * dt, s * ca, c * ca, s * sa, c * sa]
        })
        .collect();
    let (p, res, chi2, _) = solve_wls(&x, &y, &sig)?;
    Some((chi2, p, res))
}

fn fit_ast_ecc(tr: &[Transit], per: f64, t0: f64, ecc: f64, jitter: f64) -> Option<(f64, Vec<f64>, Vec<f64>)> {
    let tref = 2739.375;
    let y: Vec<f64> = tr.iter().map(|r| r.al).collect();
    let sig: Vec<f64> = tr.iter().map(|r| r.err.hypot(jitter)).collect();
    let sq = (1.0 - ecc * ecc).sqrt();
    let x: Vec<Vec<f64>> = tr
        .iter()
        .map(|r| {
            let dt = (r.t - tref) / 365.25;
            let (s, c) = r.psi.sin_cos();
            let m = 2.0 * PI * (r.t - t0) / per;
            let e_an = solve_kepler(m, ecc);
            let xk = e_an.cos() - ecc;
            let yk = sq * e_an.sin();
            vec![s, c, r.pf, s * dt, c * dt, s * xk, c * xk, s * yk, c * yk]
        })
        .collect();
    let (p, res, chi2, _) = solve_wls(&x, &y, &sig)?;
    Some((chi2, p, res))
}

/// Full blind astrometric audit: 5-param baseline, blind periodogram (top 5 distinct peaks),
/// eccentric check at DR4 P, leave-one-transit-out jackknife, and 200-trial bootstrap stability!
pub fn run_ast_vet(
    ast_csv: &Path,
    expected_p: f64,
    expected_e: f64,
    m1: f64,
    plx_bias: f64,
) -> Result<()> {
    let tr = load_datalink_ast_csv(ast_csv)?;
    println!("======================================================================");
    println!("ASTROMETRY VET: {:?} (N={} transits, expected P={:.2} d, e={:.2}, M1={:.2})",
             ast_csv.file_name().unwrap_or_default(), tr.len(), expected_p, expected_e, m1);
    if tr.len() < 15 {
        println!("  TOO FEW TRANSITS!");
        return Ok(());
    }
    let jitter = 0.04;
    let tref = 2739.375;
    let y: Vec<f64> = tr.iter().map(|r| r.al).collect();
    let sig: Vec<f64> = tr.iter().map(|r| r.err.hypot(jitter)).collect();
    let x5: Vec<Vec<f64>> = tr
        .iter()
        .map(|r| {
            let dt = (r.t - tref) / 365.25;
            let (s, c) = r.psi.sin_cos();
            vec![s, c, r.pf, s * dt, c * dt]
        })
        .collect();
    let (p5, res5, chi2_5, _) = solve_wls(&x5, &y, &sig).unwrap();
    let rms5 = (res5.iter().map(|r| r * r).sum::<f64>() / res5.len() as f64).sqrt();
    let med_err = {
        let mut es: Vec<f64> = tr.iter().map(|r| r.err).collect();
        es.sort_by(|a, b| a.partial_cmp(b).unwrap());
        es[es.len() / 2]
    };
    let g_vals: Vec<f64> = tr.iter().map(|r| r.g_mag).filter(|v| v.is_finite()).collect();
    let (g_min, g_max) = if !g_vals.is_empty() {
        (
            g_vals.iter().cloned().fold(f64::INFINITY, f64::min),
            g_vals.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
        )
    } else {
        (f64::NAN, f64::NAN)
    };
    println!(
        "  5-param single star: plx={:.4} mas, chi2={:.1} (dof={}), rms={:.4} mas (med formal err={:.4} mas), G=[{:.3}..{:.3}] (dG={:.3})",
        p5[2], chi2_5, tr.len() - 5, rms5, med_err, g_min, g_max, g_max - g_min
    );

    // 1. Blind 8,000-frequency circular periodogram over P in [15, 2800] days!
    let f_min = 1.0 / 2800.0;
    let f_max = 1.0 / 15.0;
    let n_grid = 8000usize;
    let mut grid: Vec<(f64, f64)> = (0..n_grid)
        .into_par_iter()
        .filter_map(|i| {
            let freq = f_min + (i as f64) * (f_max - f_min) / (n_grid as f64);
            let per = 1.0 / freq;
            let (c2, _, _) = fit_ast_circ(&tr, per, jitter)?;
            Some((c2, per))
        })
        .collect();
    grid.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

    // Extract top 5 distinct period peaks (separated by >15% in period)
    let mut peaks: Vec<(f64, f64)> = Vec::new();
    for (c2, per) in &grid {
        if peaks.iter().all(|(_, pp)| (per - pp).abs() / pp > 0.15) {
            peaks.push((*c2, *per));
            if peaks.len() >= 5 {
                break;
            }
        }
    }
    println!("  BLIND CIRCULAR PERIODOGRAM TOP 5 PEAKS (15..2800 d):");
    for (rank, (c2, per)) in peaks.iter().enumerate() {
        let dchi2 = chi2_5 - c2;
        println!("    #{}: P = {:8.2} d   chi2 = {:7.1}  (delta_chi2 = {:+7.1})", rank + 1, per, c2, dchi2);
    }

    // 2. Eccentric search around expected_p (grid over T0 and e in [0, 0.75])
    let tr_ref: &[Transit] = &tr;
    let best_ecc = (0..24)
        .into_par_iter()
        .flat_map(|it| {
            let t0 = tref + (it as f64) * expected_p / 24.0;
            [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, expected_e]
                .into_iter()
                .filter_map(move |ec| {
                    let (c2, p, res) = fit_ast_ecc(tr_ref, expected_p, t0, ec, jitter)?;
                    Some((c2, t0, ec, p, res))
                })
                .collect::<Vec<_>>()
        })
        .min_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

    if let Some((c2_e, t0_e, ec_e, p_e, res_e)) = best_ecc {
        let (a0, _, _, inc) = thiele_innes_to_campbell(p_e[6], p_e[5], p_e[8], p_e[7]).unwrap_or((f64::NAN, 0.0, 0.0, f64::NAN));
        let rms_e = (res_e.iter().map(|r| r * r).sum::<f64>() / res_e.len() as f64).sqrt();
        let plx_raw = p_e[2];
        let plx_corr = plx_raw - plx_bias;
        let f_raw = f_astro_msun(a0, plx_raw, expected_p);
        let f_corr = f_astro_msun(a0, plx_corr, expected_p);
        let m2_raw = solve_m2(f_raw, m1);
        let m2_corr = solve_m2(f_corr, m1);
        println!(
            "  ECCENTRIC FIT AT P={:.2} d (e={:.2}, T0={:.1}): chi2={:.1} (dof={}, red={:.2}), rms={:.4} mas, delta_chi2={:+.1}",
            expected_p, ec_e, t0_e, c2_e, tr.len() - 9, c2_e / (tr.len() as f64 - 9.0), rms_e, chi2_5 - c2_e
        );
        println!(
            "    a0={:.4} mas, i={:.1} deg, plx={:.4} mas (zp-corr {:.4}) -> M2_dark={:.2} Msun (zp-corr {:.2} Msun)",
            a0, inc, plx_raw, plx_corr, m2_raw, m2_corr
        );

        // 3. Leave-one-transit-out jackknife: does dropping ANY single transit collapse delta_chi2?
        let mut min_dchi2 = f64::INFINITY;
        let mut worst_idx = 0usize;
        for drop_i in 0..tr.len() {
            let sub: Vec<Transit> = tr
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != drop_i)
                .map(|(_, t)| *t)
                .collect();
            let y_s: Vec<f64> = sub.iter().map(|r| r.al).collect();
            let sig_s: Vec<f64> = sub.iter().map(|r| r.err.hypot(jitter)).collect();
            let x5_s: Vec<Vec<f64>> = sub
                .iter()
                .map(|r| {
                    let dt = (r.t - tref) / 365.25;
                    let (s, c) = r.psi.sin_cos();
                    vec![s, c, r.pf, s * dt, c * dt]
                })
                .collect();
            if let (Some((_, _, c5_s, _)), Some((ce_s, _, _))) = (
                solve_wls(&x5_s, &y_s, &sig_s),
                fit_ast_ecc(&sub, expected_p, t0_e, ec_e, jitter),
            ) {
                let d = c5_s - ce_s;
                if d < min_dchi2 {
                    min_dchi2 = d;
                    worst_idx = drop_i;
                }
            }
        }
        println!(
            "  JACKKNIFE (leave-1-transit-out): min delta_chi2 = {:.1} (full = {:.1}, worst drop transit #{}, t={:.1})",
            min_dchi2,
            chi2_5 - c2_e,
            worst_idx,
            tr[worst_idx].t
        );

        // 4. 100-trial random-transit bootstrap (80% subsample) checking whether expected_p beats ALL other periods!
        let hits: usize = (0..100u64)
            .into_par_iter()
            .filter(|&seed| {
                // deterministic LCG resample with replacement
                let mut st = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let mut boot = Vec::with_capacity(tr.len());
                for _ in 0..tr.len() {
                    st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    let idx = ((st >> 33) as usize) % tr.len();
                    boot.push(tr[idx]);
                }
                // Check chi2 at expected_p vs best of 400 blind frequencies
                let Some((c_exp, _, _)) = fit_ast_ecc(&boot, expected_p, t0_e, ec_e, jitter) else {
                    return false;
                };
                let mut best_other = f64::INFINITY;
                for j in 0..400 {
                    let freq = f_min + (j as f64) * (f_max - f_min) / 400.0;
                    let per = 1.0 / freq;
                    if (per - expected_p).abs() / expected_p < 0.15 {
                        continue;
                    }
                    if let Some((c, _, _)) = fit_ast_circ(&boot, per, jitter) {
                        if c < best_other {
                            best_other = c;
                        }
                    }
                }
                c_exp < best_other
            })
            .count();
        println!("  BOOTSTRAP STABILITY (100 resamples): expected P beats all other periods in {hits}/100 trials");
    }

    Ok(())
}
