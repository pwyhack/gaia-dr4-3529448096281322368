use anyhow::{Context, Result};
use futures::stream::{self, StreamExt};
use regex::Regex;
use reqwest::Client;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use tokio::fs;
use tokio::io::AsyncWriteExt;

pub const S3_LIST_URL: &str = "https://gaia-dr4.eu-1.cdn77-storage.com/";
pub const CDN_BASE_URL: &str = "https://cdn.gea.esac.esa.int/";
pub const GAIA_TAP_URL: &str = "https://gea.esac.esa.int/tap-server/tap/sync";

pub fn build_client() -> Result<Client> {
    Ok(Client::builder()
        .user_agent("dr4-bh-engine/0.1")
        .pool_max_idle_per_host(64)
        .timeout(std::time::Duration::from_secs(300))
        .build()?)
}

/// List all object keys and sizes under an S3 prefix on the Gaia DR4 CDN.
pub async fn list_prefix(client: &Client, prefix: &str) -> Result<Vec<(String, u64)>> {
    let re = Regex::new(r"<Key>([^<]*)</Key>.*?<Size>(\d+)</Size>")?;
    let mut out = Vec::new();
    let mut marker = String::new();
    loop {
        let resp = client
            .get(S3_LIST_URL)
            .query(&[("prefix", prefix), ("marker", marker.as_str())])
            .send()
            .await
            .with_context(|| format!("S3 list failed for {prefix}"))?
            .error_for_status()?
            .text()
            .await?;

        let mut last_key = String::new();
        for cap in re.captures_iter(&resp) {
            let key = cap[1].to_string();
            let size: u64 = cap[2].parse().unwrap_or(0);
            last_key = key.clone();
            out.push((key, size));
        }
        if !resp.contains("<IsTruncated>true</IsTruncated>") || last_key.is_empty() {
            break;
        }
        marker = last_key;
    }
    Ok(out)
}

/// Download all `.parquet` files matching `prefixes` into `data_dir` with `concurrency` parallel workers.
pub async fn download_prefixes(
    client: &Client,
    prefixes: &[String],
    data_dir: &Path,
    concurrency: usize,
) -> Result<Vec<PathBuf>> {
    let mut all_keys = Vec::new();
    for p in prefixes {
        let items = list_prefix(client, p).await?;
        let parquet_items: Vec<(String, u64)> = items
            .into_iter()
            .filter(|(k, _)| k.ends_with(".parquet"))
            .collect();
        let total_gb: f64 = parquet_items.iter().map(|(_, s)| *s as f64).sum::<f64>() / 1e9;
        eprintln!(
            "[list] {} -> {} parquet files ({:.2} GB)",
            p,
            parquet_items.len(),
            total_gb
        );
        all_keys.extend(parquet_items);
    }

    let total = all_keys.len();
    let done = Arc::new(AtomicUsize::new(0));
    let skipped = Arc::new(AtomicUsize::new(0));
    let failed = Arc::new(AtomicUsize::new(0));
    let data_dir = data_dir.to_path_buf();

    let paths: Vec<PathBuf> = stream::iter(all_keys)
        .map(|(key, expected_size)| {
            let client = client.clone();
            let data_dir = data_dir.clone();
            let done = Arc::clone(&done);
            let skipped = Arc::clone(&skipped);
            let failed = Arc::clone(&failed);
            async move {
                let rel = key.strip_prefix("Gaia/gdr4/").unwrap_or(&key);
                let out_path = data_dir.join(rel);
                if let Ok(meta) = fs::metadata(&out_path).await {
                    if meta.len() == expected_size && expected_size > 0 {
                        let d = done.fetch_add(1, Ordering::Relaxed) + 1;
                        skipped.fetch_add(1, Ordering::Relaxed);
                        if d % 50 == 0 || d == total {
                            eprintln!("[dl] {d}/{total} (cached)");
                        }
                        return Some(out_path);
                    }
                }
                if let Some(parent) = out_path.parent() {
                    let _ = fs::create_dir_all(parent).await;
                }
                let tmp_path = out_path.with_extension("parquet.tmp");
                let url = format!("{CDN_BASE_URL}{key}");
                let mut ok = false;
                for attempt in 1..=5 {
                    match client.get(&url).send().await {
                        Ok(resp) if resp.status().is_success() => {
                            if let Ok(bytes) = resp.bytes().await {
                                if let Ok(mut f) = fs::File::create(&tmp_path).await {
                                    if f.write_all(&bytes).await.is_ok()
                                        && f.flush().await.is_ok()
                                        && fs::rename(&tmp_path, &out_path).await.is_ok()
                                    {
                                        ok = true;
                                        break;
                                    }
                                }
                            }
                        }
                        Ok(resp) => {
                            eprintln!("[warn] HTTP {} for {} (try {attempt})", resp.status(), key);
                        }
                        Err(e) => {
                            eprintln!("[warn] err for {} (try {attempt}): {e}", key);
                        }
                    }
                    tokio::time::sleep(std::time::Duration::from_millis(500 * attempt)).await;
                }
                let d = done.fetch_add(1, Ordering::Relaxed) + 1;
                if !ok {
                    failed.fetch_add(1, Ordering::Relaxed);
                    eprintln!("[FAIL] {key}");
                    return None;
                }
                if d % 25 == 0 || d == total {
                    eprintln!("[dl] {d}/{total} completed");
                }
                Some(out_path)
            }
        })
        .buffer_unordered(concurrency)
        .filter_map(|x| async move { x })
        .collect()
        .await;

    eprintln!(
        "[dl] finished: {} ok ({} cached), {} failed",
        paths.len(),
        skipped.load(Ordering::Relaxed),
        failed.load(Ordering::Relaxed)
    );
    Ok(paths)
}

/// Run an ADQL query against Gaia DR4 TAP sync endpoint and return raw CSV text.
pub async fn tap_query_csv(client: &Client, adql: &str) -> Result<String> {
    let resp = client
        .post(GAIA_TAP_URL)
        .form(&[
            ("REQUEST", "doQuery"),
            ("LANG", "ADQL"),
            ("FORMAT", "csv"),
            ("QUERY", adql),
        ])
        .send()
        .await
        .context("TAP HTTP request failed")?;
    let status = resp.status();
    let text = resp.text().await?;
    if !status.is_success() || text.trim_start().starts_with('<') {
        anyhow::bail!(
            "TAP error ({status}): {}",
            &text[..text.len().min(600)]
        );
    }
    Ok(text)
}
