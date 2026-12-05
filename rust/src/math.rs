use std::f64::consts::PI;

pub const DAY_SEC: f64 = 86400.0;
pub const AU_KM: f64 = 1.495978707e8;
pub const YEAR_DAY: f64 = 365.25;
/// Spectroscopic mass function constant: 1 / (2*pi*G*Msun) in Msun / ((km/s)^3 * day)
pub const F_SPEC_CONST: f64 = 1.036149e-7;

/// Convert Thiele-Innes constants (A, B, F, G) in mas to (a0_mas, cosi, sini, inc_deg).
pub fn thiele_innes_to_campbell(a: f64, b: f64, f: f64, g: f64) -> Option<(f64, f64, f64, f64)> {
    if !(a.is_finite() && b.is_finite() && f.is_finite() && g.is_finite()) {
        return None;
    }
    let u = 0.5 * (a * a + b * b + f * f + g * g);
    let v = a * g - b * f;
    let disc = (u * u - v * v).max(0.0);
    let a0 = (u + disc.sqrt()).sqrt();
    if a0 <= 0.0 || !a0.is_finite() {
        return None;
    }
    let cosi = (v / (a0 * a0)).clamp(-1.0, 1.0);
    let sini = (1.0 - cosi * cosi).max(0.0).sqrt();
    let inc_deg = cosi.acos().to_degrees();
    Some((a0, cosi, sini, inc_deg))
}

/// Solve M2^3 / (M1 + M2)^2 = f for M2 > 0 via Newton-Raphson + bisection fallback.
pub fn solve_m2(f: f64, m1: f64) -> f64 {
    if !(f.is_finite() && m1.is_finite() && f > 0.0 && m1 >= 0.0) {
        return f64::NAN;
    }
    if m1 == 0.0 {
        return f;
    }
    let mut lo = f;
    let mut hi = (f + 2.0 * m1).max(10.0);
    while hi * hi * hi / ((m1 + hi) * (m1 + hi)) < f {
        hi *= 2.0;
        if hi > 1e6 {
            return f64::NAN;
        }
    }
    // Bisection is rock-solid and takes ~50 iterations (~100 ns)
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        let val = mid * mid * mid / ((m1 + mid) * (m1 + mid));
        if val < f {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Spectroscopic semi-major axis a1 * sin(i) in AU.
pub fn a1_sini_au(k_kms: f64, period_d: f64, ecc: f64) -> f64 {
    let e = if ecc.is_finite() { ecc.clamp(0.0, 0.9999) } else { 0.0 };
    k_kms * DAY_SEC * period_d * (1.0 - e * e).sqrt() / (2.0 * PI) / AU_KM
}

/// Spectroscopic mass function f(M) = M2^3 sin^3(i) / (M1 + M2)^2 in Msun.
pub fn f_spec_msun(k_kms: f64, period_d: f64, ecc: f64) -> f64 {
    let e = if ecc.is_finite() { ecc.clamp(0.0, 0.9999) } else { 0.0 };
    F_SPEC_CONST * (1.0 - e * e).powf(1.5) * k_kms.powi(3) * period_d
}

/// Astrometric mass function (dark-companion limit): f_astro = (a0 / plx)^3 / P_yr^2.
pub fn f_astro_msun(a0_mas: f64, plx_mas: f64, period_d: f64) -> f64 {
    if !(a0_mas > 0.0 && plx_mas > 0.0 && period_d > 0.0) {
        return f64::NAN;
    }
    let py = period_d / YEAR_DAY;
    (a0_mas / plx_mas).powi(3) / (py * py)
}

/// Approximate Main-Sequence absolute Gaia G magnitude M_G(M) from Pecaut & Mamajek (2013) + Gaia DR3.
pub fn mg_main_sequence(mass: f64) -> f64 {
    const TABLE: &[(f64, f64)] = &[
        (0.15, 13.5),
        (0.30, 11.2),
        (0.50, 9.2),
        (0.60, 7.6),
        (0.80, 5.95),
        (1.00, 4.65),
        (1.20, 3.85),
        (1.40, 3.25),
        (1.50, 2.90),
        (1.60, 2.50),
        (1.80, 1.90),
        (2.00, 1.45),
        (2.50, 0.80),
        (3.00, 0.25),
        (3.50, -0.20),
        (4.00, -0.60),
        (5.00, -1.25),
        (7.00, -2.05),
        (10.0, -2.85),
        (15.0, -3.65),
        (20.0, -4.15),
        (30.0, -4.80),
    ];
    if !mass.is_finite() || mass <= TABLE[0].0 {
        return TABLE[0].1;
    }
    if mass >= TABLE[TABLE.len() - 1].0 {
        return TABLE[TABLE.len() - 1].1;
    }
    for w in TABLE.windows(2) {
        let (m0, g0) = w[0];
        let (m1, g1) = w[1];
        if mass >= m0 && mass <= m1 {
            return g0 + (g1 - g0) * (mass - m0) / (m1 - m0);
        }
    }
    TABLE[TABLE.len() - 1].1
}

/// Flux fraction beta = F_comp / (F_obs + F_comp) if companion is a single MS star of mass m2,
/// compared against an observed star of absolute magnitude mg_obs.
pub fn beta_single_ms(mg_obs: f64, m2: f64) -> f64 {
    if !(mg_obs.is_finite() && m2.is_finite()) {
        return f64::NAN;
    }
    let mg2 = mg_main_sequence(m2);
    let ratio = 10f64.powf(-0.4 * (mg2 - mg_obs));
    ratio / (1.0 + ratio)
}

/// Flux fraction if companion is an equal-mass inner binary of two MS stars of mass m2/2 each.
pub fn beta_equal_binary_ms(mg_obs: f64, m2: f64) -> f64 {
    if !(mg_obs.is_finite() && m2.is_finite()) {
        return f64::NAN;
    }
    let mg_half = mg_main_sequence(0.5 * m2);
    let ratio = 2.0 * 10f64.powf(-0.4 * (mg_half - mg_obs));
    ratio / (1.0 + ratio)
}

/// Combined absolute magnitude of two equal-mass MS stars of mass m2/2 each.
pub fn mg_equal_binary_ms(m2: f64) -> f64 {
    mg_main_sequence(0.5 * m2) - 0.752575 // -2.5 * log10(2)
}

/// Encode Gaia source_id into the Gaia DR4 CDN HEALPix region code (base digit 0..B + 12 base-4 digits).
#[allow(dead_code)]
pub fn source_id_healpix_code(source_id: i64) -> String {
    let hp = (source_id as u64) >> 35;
    let base = (hp / 16_777_216) as usize; // 4^12 = 16,777,216
    let mut rem = hp % 16_777_216;
    let base_char = b"0123456789AB"[base.min(11)] as char;
    let mut digits = ['0'; 12];
    for i in (0..12).rev() {
        digits[i] = char::from_digit((rem % 4) as u32, 10).unwrap();
        rem /= 4;
    }
    let mut s = String::with_capacity(13);
    s.push(base_char);
    for d in digits {
        s.push(d);
    }
    s
}

/// Solve weighted linear least squares min || (X p - y) / sig ||^2 using Gaussian elimination.
/// Returns (params, residuals, chi2, inv_normal_matrix).
pub fn solve_wls(x: &[Vec<f64>], y: &[f64], sig: &[f64]) -> Option<(Vec<f64>, Vec<f64>, f64, Vec<Vec<f64>>)> {
    let n = x.len();
    if n == 0 {
        return None;
    }
    let k = x[0].len();
    let mut m = vec![vec![0.0; k]; k];
    let mut b = vec![0.0; k];
    for i in 0..n {
        let w = 1.0 / (sig[i] * sig[i]);
        let row = &x[i];
        let yi = y[i];
        for r in 0..k {
            let wr = w * row[r];
            b[r] += wr * yi;
            for c in r..k {
                m[r][c] += wr * row[c];
            }
        }
    }
    for r in 0..k {
        for c in 0..r {
            m[r][c] = m[c][r];
        }
    }
    // Gauss-Jordan with partial pivoting
    let mut aug = vec![vec![0.0; 2 * k]; k];
    for r in 0..k {
        for c in 0..k {
            aug[r][c] = m[r][c];
        }
        aug[r][k + r] = 1.0;
    }
    for i in 0..k {
        let mut piv_row = i;
        let mut max_v = aug[i][i].abs();
        for r in (i + 1)..k {
            if aug[r][i].abs() > max_v {
                max_v = aug[r][i].abs();
                piv_row = r;
            }
        }
        if max_v < 1e-15 {
            return None;
        }
        if piv_row != i {
            aug.swap(i, piv_row);
        }
        let piv = aug[i][i];
        for c in 0..(2 * k) {
            aug[i][c] /= piv;
        }
        for r in 0..k {
            if r != i {
                let f = aug[r][i];
                for c in 0..(2 * k) {
                    aug[r][c] -= f * aug[i][c];
                }
            }
        }
    }
    let inv: Vec<Vec<f64>> = aug.into_iter().map(|row| row[k..].to_vec()).collect();
    let mut p = vec![0.0; k];
    for r in 0..k {
        let mut s = 0.0;
        for c in 0..k {
            s += inv[r][c] * b[c];
        }
        p[r] = s;
    }
    let mut res = Vec::with_capacity(n);
    let mut chi2 = 0.0;
    for i in 0..n {
        let mut pred = 0.0;
        for c in 0..k {
            pred += x[i][c] * p[c];
        }
        let ri = y[i] - pred;
        res.push(ri);
        chi2 += (ri / sig[i]).powi(2);
    }
    Some((p, res, chi2, inv))
}

/// Solve Kepler's equation E - e sin(E) = M.
pub fn solve_kepler(m_anom: f64, ecc: f64) -> f64 {
    let mut e = m_anom;
    for _ in 0..40 {
        let d = (e - ecc * e.sin() - m_anom) / (1.0 - ecc * e.cos());
        e -= d;
        if d.abs() < 1e-12 {
            break;
        }
    }
    e
}
