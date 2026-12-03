use crate::math::{a1_sini_au, f_astro_msun, f_spec_msun, solve_m2, thiele_innes_to_campbell};
use anyhow::Result;
use arrow::array::{
    Array, Float32Array, Float64Array, Int32Array, Int64Array, LargeStringArray, StringArray,
    UInt32Array, UInt64Array,
};
use arrow::record_batch::RecordBatch;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::arrow::ProjectionMask;
use rayon::prelude::*;
use serde::Serialize;
use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct MassInfo {
    pub m1: f64,
    pub m1_lo: f64,
    pub m1_hi: f64,
    pub m2: f64,
    pub m2_lo: f64,
    pub m2_hi: f64,
    pub flag: String,
    pub m1_ref: String,
}

#[derive(Clone, Debug, Serialize)]
pub struct CandidateRow {
    pub stream: &'static str,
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

fn collect_parquet_files(dir: &Path) -> Vec<PathBuf> {
    let mut out = Vec::new();
    fn walk(p: &Path, out: &mut Vec<PathBuf>) {
        if let Ok(entries) = fs::read_dir(p) {
            for e in entries.flatten() {
                let path = e.path();
                if path.is_dir() {
                    walk(&path, out);
                } else if path.extension().and_then(|s| s.to_str()) == Some("parquet") {
                    out.push(path);
                }
            }
        }
    }
    walk(dir, &mut out);
    out.sort();
    out
}

fn get_f64(batch: &RecordBatch, col_idx: Option<usize>, row: usize) -> f64 {
    let Some(idx) = col_idx else { return f64::NAN };
    let arr = batch.column(idx);
    if arr.is_null(row) {
        return f64::NAN;
    }
    if let Some(a) = arr.as_any().downcast_ref::<Float64Array>() {
        a.value(row)
    } else if let Some(a) = arr.as_any().downcast_ref::<Float32Array>() {
        a.value(row) as f64
    } else if let Some(a) = arr.as_any().downcast_ref::<Int64Array>() {
        a.value(row) as f64
    } else if let Some(a) = arr.as_any().downcast_ref::<Int32Array>() {
        a.value(row) as f64
    } else if let Some(a) = arr.as_any().downcast_ref::<UInt64Array>() {
        a.value(row) as f64
    } else if let Some(a) = arr.as_any().downcast_ref::<UInt32Array>() {
        a.value(row) as f64
    } else {
        f64::NAN
    }
}

fn get_i64(batch: &RecordBatch, col_idx: Option<usize>, row: usize) -> i64 {
    let Some(idx) = col_idx else { return 0 };
    let arr = batch.column(idx);
    if arr.is_null(row) {
        return 0;
    }
    if let Some(a) = arr.as_any().downcast_ref::<Int64Array>() {
        a.value(row)
    } else if let Some(a) = arr.as_any().downcast_ref::<UInt64Array>() {
        a.value(row) as i64
    } else if let Some(a) = arr.as_any().downcast_ref::<Int32Array>() {
        a.value(row) as i64
    } else if let Some(a) = arr.as_any().downcast_ref::<UInt32Array>() {
        a.value(row) as i64
    } else {
        0
    }
}

fn get_str<'a>(batch: &'a RecordBatch, col_idx: Option<usize>, row: usize) -> &'a str {
    let Some(idx) = col_idx else { return "" };
    let arr = batch.column(idx);
    if arr.is_null(row) {
        return "";
    }
    if let Some(a) = arr.as_any().downcast_ref::<StringArray>() {
        a.value(row)
    } else if let Some(a) = arr.as_any().downcast_ref::<LargeStringArray>() {
        a.value(row)
    } else {
        ""
    }
}

/// Load ESA DR4 black hole source_ids from CSV (if present).
pub fn load_esa_bh_ids(path: &Path) -> HashSet<i64> {
    let mut set = HashSet::new();
    if let Ok(mut rdr) = csv::Reader::from_path(path) {
        let headers = rdr.headers().ok().cloned();
        let sid_col = headers
            .as_ref()
            .and_then(|h| h.iter().position(|c| c == "source_id"));
        if let Some(idx) = sid_col {
            for rec in rdr.records().flatten() {
                if let Some(v) = rec.get(idx) {
                    if let Ok(id) = v.trim().parse::<i64>() {
                        set.insert(id);
                    }
                }
            }
        }
    }
    set
}

/// Load all source_ids from NssVimFl parquet files.
pub fn load_vim_ids(data_dir: &Path) -> HashSet<i64> {
    let files = collect_parquet_files(&data_dir.join("Non-single_stars/NssVimFl"));
    let sets: Vec<Vec<i64>> = files
        .par_iter()
        .map(|path| {
            let mut ids = Vec::new();
            let Ok(f) = File::open(path) else { return ids };
            let Ok(builder) = ParquetRecordBatchReaderBuilder::try_new(f) else {
                return ids;
            };
            let schema = builder.parquet_schema().clone();
            let col_indices: Vec<usize> = schema
                .columns()
                .iter()
                .enumerate()
                .filter(|(_, c)| c.name() == "source_id")
                .map(|(i, _)| i)
                .collect();
            if col_indices.is_empty() {
                return ids;
            }
            let mask = ProjectionMask::leaves(&schema, col_indices);
            let Ok(reader) = builder.with_projection(mask).with_batch_size(65536).build() else {
                return ids;
            };
            for batch in reader.flatten() {
                for r in 0..batch.num_rows() {
                    ids.push(get_i64(&batch, Some(0), r));
                }
            }
            ids
        })
        .collect();
    sets.into_iter().flatten().collect()
}

/// Load NssMasses and NssMassesSupp into HashMap<source_id, MassInfo> (keeping lowest m1 per source).
pub fn load_masses(data_dir: &Path) -> HashMap<i64, MassInfo> {
    let mut files = collect_parquet_files(&data_dir.join("Non-single_stars/NssMasses"));
    files.extend(collect_parquet_files(
        &data_dir.join("Non-single_stars/NssMassesSupp"),
    ));
    let wanted = [
        "source_id",
        "m1",
        "m1_lower",
        "m1_upper",
        "m2",
        "m2_lower",
        "m2_upper",
        "flag",
        "m1_ref",
    ];
    let chunks: Vec<Vec<(i64, MassInfo)>> = files
        .par_iter()
        .map(|path| {
            let mut out = Vec::new();
            let Ok(f) = File::open(path) else { return out };
            let Ok(builder) = ParquetRecordBatchReaderBuilder::try_new(f) else {
                return out;
            };
            let pq_schema = builder.parquet_schema().clone();
            let indices: Vec<usize> = pq_schema
                .columns()
                .iter()
                .enumerate()
                .filter(|(_, c)| wanted.contains(&c.name()))
                .map(|(i, _)| i)
                .collect();
            let mask = ProjectionMask::leaves(&pq_schema, indices);
            let Ok(reader) = builder.with_projection(mask).with_batch_size(65536).build() else {
                return out;
            };
            for batch in reader.flatten() {
                let s = batch.schema();
                let idx = |name: &str| s.index_of(name).ok();
                let i_sid = idx("source_id");
                let i_m1 = idx("m1");
                let i_m1l = idx("m1_lower");
                let i_m1u = idx("m1_upper");
                let i_m2 = idx("m2");
                let i_m2l = idx("m2_lower");
                let i_m2u = idx("m2_upper");
                let i_fl = idx("flag");
                let i_ref = idx("m1_ref");
                for r in 0..batch.num_rows() {
                    let sid = get_i64(&batch, i_sid, r);
                    let m1 = get_f64(&batch, i_m1, r);
                    let info = MassInfo {
                        m1,
                        m1_lo: get_f64(&batch, i_m1l, r),
                        m1_hi: get_f64(&batch, i_m1u, r),
                        m2: get_f64(&batch, i_m2, r),
                        m2_lo: get_f64(&batch, i_m2l, r),
                        m2_hi: get_f64(&batch, i_m2u, r),
                        flag: get_str(&batch, i_fl, r).to_string(),
                        m1_ref: get_str(&batch, i_ref, r).to_string(),
                    };
                    out.push((sid, info));
                }
            }
            out
        })
        .collect();

    let mut map: HashMap<i64, MassInfo> = HashMap::with_capacity(2_000_000);
    for chunk in chunks {
        for (sid, info) in chunk {
            map.entry(sid)
                .and_modify(|cur| {
                    if info.m1.is_finite() && (!cur.m1.is_finite() || info.m1 < cur.m1) {
                        *cur = info.clone();
                    }
                })
                .or_insert(info);
        }
    }
    map
}

pub fn run_scan(data_dir: &Path, esa_bh_csv: &Path, out_dir: &Path) -> Result<()> {
    let t0 = Instant::now();
    fs::create_dir_all(out_dir)?;

    let known_bh = load_esa_bh_ids(esa_bh_csv);
    eprintln!("[scan] loaded {} ESA BH/candidate IDs to exclude", known_bh.len());

    let vim_ids = load_vim_ids(data_dir);
    eprintln!("[scan] loaded {} NssVimFl IDs ({:.2}s)", vim_ids.len(), t0.elapsed().as_secs_f64());

    let t1 = Instant::now();
    let masses = load_masses(data_dir);
    eprintln!(
        "[scan] loaded {} unique NssMasses sources in {:.2}s",
        masses.len(),
        t1.elapsed().as_secs_f64()
    );

    let mut orbit_files: Vec<(String, PathBuf)> = Vec::new();
    for table in ["NssTwoBodyOrbit", "NssTwoBodyOrbitSupp"] {
        for p in collect_parquet_files(&data_dir.join("Non-single_stars").join(table)) {
            orbit_files.push((table.to_string(), p));
        }
    }
    eprintln!("[scan] scanning {} orbit parquet files across {} threads...", orbit_files.len(), rayon::current_num_threads());

    let wanted = [
        "source_id",
        "solution_type",
        "flags",
        "gof",
        "significance",
        "astrometric_n_good_obs_al",
        "parallax",
        "parallax_error",
        "period",
        "eccentricity",
        "inclination",
        "semi_major_axis",
        "semi_major_axis_error",
        "a_thiele_innes",
        "b_thiele_innes",
        "f_thiele_innes",
        "g_thiele_innes",
        "rv_n_good_obs_primary",
        "semi_amplitude_primary",
        "semi_amplitude_primary_error",
        "largest_gap_in_phase",
        "bootstrap_probability",
    ];

    let t2 = Instant::now();
    let results: Vec<(usize, Vec<CandidateRow>)> = orbit_files
        .par_iter()
        .map(|(table, path)| {
            let mut local_rows = 0usize;
            let mut hits = Vec::new();
            let Ok(f) = File::open(path) else {
                return (0, hits);
            };
            let Ok(builder) = ParquetRecordBatchReaderBuilder::try_new(f) else {
                return (0, hits);
            };
            let pq_schema = builder.parquet_schema().clone();
            let indices: Vec<usize> = pq_schema
                .columns()
                .iter()
                .enumerate()
                .filter(|(_, c)| wanted.contains(&c.name()))
                .map(|(i, _)| i)
                .collect();
            let mask = ProjectionMask::leaves(&pq_schema, indices);
            let Ok(reader) = builder.with_projection(mask).with_batch_size(65536).build() else {
                return (0, hits);
            };

            for batch in reader.flatten() {
                let s = batch.schema();
                let idx = |name: &str| s.index_of(name).ok();
                let i_sid = idx("source_id");
                let i_st = idx("solution_type");
                let i_fl = idx("flags");
                let i_gof = idx("gof");
                let i_sig = idx("significance");
                let i_nal = idx("astrometric_n_good_obs_al");
                let i_plx = idx("parallax");
                let i_plxe = idx("parallax_error");
                let i_per = idx("period");
                let i_ecc = idx("eccentricity");
                let i_inc = idx("inclination");
                let i_sma = idx("semi_major_axis");
                let i_smae = idx("semi_major_axis_error");
                let i_a = idx("a_thiele_innes");
                let i_b = idx("b_thiele_innes");
                let i_f = idx("f_thiele_innes");
                let i_g = idx("g_thiele_innes");
                let i_rvn = idx("rv_n_good_obs_primary");
                let i_k1 = idx("semi_amplitude_primary");
                let i_k1e = idx("semi_amplitude_primary_error");
                let i_gap = idx("largest_gap_in_phase");
                let i_boot = idx("bootstrap_probability");

                let n = batch.num_rows();
                local_rows += n;

                for r in 0..n {
                    let sid = get_i64(&batch, i_sid, r);
                    if known_bh.contains(&sid) {
                        continue;
                    }
                    let st = get_str(&batch, i_st, r);
                    let per = get_f64(&batch, i_per, r);
                    if !(per.is_finite() && per > 0.5) {
                        continue;
                    }
                    let ecc = get_f64(&batch, i_ecc, r);
                    let gof = get_f64(&batch, i_gof, r);
                    let sig = get_f64(&batch, i_sig, r);
                    let plx = get_f64(&batch, i_plx, r);
                    let plxe = get_f64(&batch, i_plxe, r);
                    let plx_snr = if plx.is_finite() && plxe > 0.0 {
                        plx / plxe
                    } else {
                        f64::NAN
                    };
                    let n_al = get_f64(&batch, i_nal, r);
                    let k1 = get_f64(&batch, i_k1, r);
                    let k1e = get_f64(&batch, i_k1e, r);
                    let rv_n = get_f64(&batch, i_rvn, r);
                    let gap = get_f64(&batch, i_gap, r);
                    let boot = get_f64(&batch, i_boot, r);

                    // Astrometric elements: prefer Thiele-Innes if present, else semi_major_axis + inclination
                    let (a0, sini, inc_deg) = if let Some((a0_ti, _, sini_ti, inc_ti)) =
                        thiele_innes_to_campbell(
                            get_f64(&batch, i_a, r),
                            get_f64(&batch, i_b, r),
                            get_f64(&batch, i_f, r),
                            get_f64(&batch, i_g, r),
                        ) {
                        (a0_ti, sini_ti, inc_ti)
                    } else {
                        let a0_c = get_f64(&batch, i_sma, r);
                        let inc_c = get_f64(&batch, i_inc, r);
                        let sini_c = if inc_c.is_finite() {
                            inc_c.to_radians().sin().abs()
                        } else {
                            f64::NAN
                        };
                        (a0_c, sini_c, inc_c)
                    };
                    let a0_err = get_f64(&batch, i_smae, r);

                    let f_astro = f_astro_msun(a0, plx, per);
                    let f_spec = if k1.is_finite() && k1 > 0.0 {
                        f_spec_msun(k1, per, ecc)
                    } else {
                        f64::NAN
                    };
                    let f_true = if f_spec.is_finite() && sini.is_finite() && sini > 0.15 {
                        f_spec / sini.powi(3)
                    } else {
                        f64::NAN
                    };
                    let (plx_orb, plx_ratio, plx_ratio_err) =
                        if a0.is_finite() && k1.is_finite() && k1 > 0.0 && sini > 0.15 && plx > 0.0
                        {
                            let a1 = a1_sini_au(k1, per, ecc) / sini;
                            let po = a0 / a1;
                            let pr = po / plx;
                            let re_a0 = if a0_err.is_finite() { a0_err / a0 } else { 0.05 };
                            let re_plx = if plxe.is_finite() { plxe / plx } else { 0.05 };
                            let re_k = if k1e.is_finite() { k1e / k1 } else { 0.05 };
                            let pre = pr * (re_a0 * re_a0 + re_plx * re_plx + re_k * re_k).sqrt();
                            (po, pr, pre)
                        } else {
                            (f64::NAN, f64::NAN, f64::NAN)
                        };

                    let minfo = masses.get(&sid);
                    let has_mass = minfo.map(|m| m.m1.is_finite()).unwrap_or(false);
                    let m1_cat = minfo.map(|m| m.m1).unwrap_or(f64::NAN);
                    let m2_cat = minfo.map(|m| m.m2).unwrap_or(f64::NAN);

                    let in_vim = vim_ids.contains(&sid);
                    if in_vim {
                        continue;
                    }

                    // Stream classification (deep sweep down to sig >= 7, matching Gaia-BH4 = 7.6)
                    let stream_opt: Option<&'static str> = if st == "AstroSpectroSB1" {
                        if sig >= 7.0
                            && gof < 4.5
                            && plx_snr >= 8.0
                            && plx_ratio >= 0.85
                            && plx_ratio <= 1.25
                            && f_true >= 0.70
                        {
                            Some("A_astrospectro")
                        } else {
                            None
                        }
                    } else if matches!(
                        st,
                        "Orbital" | "OrbitalAlternative" | "OrbitalPoorlyConstrained"
                    ) {
                        if sig >= 7.0 && gof < 4.5 && plx_snr >= 8.0 && plx >= 0.25 && f_astro >= 0.80 {
                            if !has_mass {
                                Some("B_orbital_nomass")
                            } else {
                                let m2_dk = solve_m2(f_astro, m1_cat);
                                if m2_dk >= 2.3 && m2_dk > m1_cat * 1.15 {
                                    Some("C_orbital_mass")
                                } else {
                                    None
                                }
                            }
                        } else {
                            None
                        }
                    } else if matches!(st, "SB1" | "SB1ScanAngleK1" | "SB1ScanAngleK12") {
                        let gap_ok = !gap.is_finite() || gap < 0.35;
                        if f_spec >= 2.0 && rv_n >= 15.0 && gap_ok {
                            Some("D_sb1")
                        } else {
                            None
                        }
                    } else {
                        None
                    };

                    if let Some(stream) = stream_opt {
                        let m2_dark_08 = solve_m2(f_astro, 0.8);
                        let m2_dark_cat = if has_mass {
                            solve_m2(f_astro, m1_cat)
                        } else {
                            f64::NAN
                        };
                        let m2_true_08 = solve_m2(f_true, 0.8);
                        let m2_true_cat = if has_mass {
                            solve_m2(f_true, m1_cat)
                        } else {
                            f64::NAN
                        };
                        hits.push(CandidateRow {
                            stream,
                            table: table.clone(),
                            source_id: sid,
                            solution_type: st.to_string(),
                            flags: get_i64(&batch, i_fl, r),
                            gof,
                            significance: sig,
                            n_good_al: n_al,
                            parallax: plx,
                            parallax_error: plxe,
                            plx_snr,
                            period: per,
                            eccentricity: ecc,
                            inclination_deg: inc_deg,
                            sini,
                            a0_mas: a0,
                            a0_err,
                            k1_kms: k1,
                            k1_err: k1e,
                            rv_n_good: rv_n,
                            f_astro,
                            f_spec,
                            f_true,
                            plx_orb,
                            plx_ratio,
                            plx_ratio_err,
                            has_nss_mass: has_mass,
                            m1_cat,
                            m2_cat,
                            m2_dark_08,
                            m2_dark_cat,
                            m2_true_08,
                            m2_true_cat,
                            in_vim,
                            largest_phase_gap: gap,
                            bootstrap_prob: boot,
                        });
                    }
                }
            }
            (local_rows, hits)
        })
        .collect();

    let total_rows: usize = results.iter().map(|(n, _)| *n).sum();
    let mut all_hits: Vec<CandidateRow> = results.into_iter().flat_map(|(_, h)| h).collect();
    eprintln!(
        "[scan] scanned {} orbit rows in {:.2}s -> {} total hits across 4 streams",
        total_rows,
        t2.elapsed().as_secs_f64(),
        all_hits.len()
    );

    // Write combined + per-stream CSVs sorted by primary mass metric
    all_hits.sort_by(|a, b| {
        let sa = a.f_true.max(a.f_astro).max(a.f_spec);
        let sb = b.f_true.max(b.f_astro).max(b.f_spec);
        sb.partial_cmp(&sa).unwrap_or(std::cmp::Ordering::Equal)
    });

    for (stream_name, filename) in [
        ("A_astrospectro", "stream_a_astrospectro.csv"),
        ("B_orbital_nomass", "stream_b_orbital_nomass.csv"),
        ("C_orbital_mass", "stream_c_orbital_mass.csv"),
        ("D_sb1", "stream_d_sb1.csv"),
    ] {
        let sub: Vec<&CandidateRow> = all_hits.iter().filter(|r| r.stream == stream_name).collect();
        let mut wtr = csv::Writer::from_path(out_dir.join(filename))?;
        for r in &sub {
            wtr.serialize(r)?;
        }
        wtr.flush()?;
        eprintln!("  {filename:30}: {} rows", sub.len());
    }

    let mut wtr_all = csv::Writer::from_path(out_dir.join("all_streams.csv"))?;
    for r in &all_hits {
        wtr_all.serialize(r)?;
    }
    wtr_all.flush()?;

    Ok(())
}
