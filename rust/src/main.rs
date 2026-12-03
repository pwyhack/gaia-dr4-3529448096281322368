mod cdn;
mod enrich;
mod epoch;
mod math;
mod scanner;
mod vet;

use anyhow::Result;
use clap::{Parser, Subcommand};
use std::path::PathBuf;

#[derive(Parser)]
#[command(name = "dr4-bh-engine", about = "High-performance Rust Gaia DR4 dark-companion hunter")]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Download Gaia DR4 Non-single_stars Parquet tables in parallel from ESA CDN
    Download {
        #[arg(long, default_value = "/Users/p/bh-search/data")]
        data_dir: PathBuf,
        #[arg(long, default_value_t = 32)]
        concurrency: usize,
        #[arg(long)]
        prefixes: Vec<String>,
    },
    /// Scan all downloaded NSS orbit/mass/VIM tables across all CPU cores
    Scan {
        #[arg(long, default_value = "/Users/p/bh-search/data")]
        data_dir: PathBuf,
        #[arg(long, default_value = "/Users/p/v349-cas-bh/data/candidates/esa_bh.csv")]
        esa_bh_csv: PathBuf,
        #[arg(long, default_value = "/Users/p/bh-search/out")]
        out_dir: PathBuf,
    },
    /// Enrich candidate CSV with Gaia DR4 GaiaSource photometry/CMD and single+binary MS exclusion tests
    Enrich {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        output: PathBuf,
        #[arg(long, default_value_t = 1500)]
        max_rows: usize,
    },
    /// Query SIMBAD + AllWISE + 2MASS + GALEX + eRASS1/2RXS for top enriched candidates
    Vet {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        output: PathBuf,
        #[arg(long, default_value_t = 30)]
        top_n: usize,
    },
    /// Inspect raw epoch RVs for a single source_id from a RvsEpochParametersSingle parquet file
    EpochRv {
        #[arg(long)]
        parquet: PathBuf,
        #[arg(long)]
        source_id: i64,
        #[arg(long)]
        period: f64,
    },
    /// Run blind periodogram, eccentric fit, jackknife, and 100-trial bootstrap on DataLink EPOCH_ASTROMETRY CSV
    AstVet {
        #[arg(long)]
        ast_csv: PathBuf,
        #[arg(long)]
        period: f64,
        #[arg(long)]
        ecc: f64,
        #[arg(long)]
        m1: f64,
        #[arg(long, default_value_t = -0.055)]
        plx_bias: f64,
    },
}

#[tokio::main]
async fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Commands::Download {
            data_dir,
            concurrency,
            prefixes,
        } => {
            let client = cdn::build_client()?;
            let list = if prefixes.is_empty() {
                vec![
                    "Gaia/gdr4/Non-single_stars/NssTwoBodyOrbit/".to_string(),
                    "Gaia/gdr4/Non-single_stars/NssTwoBodyOrbitSupp/".to_string(),
                    "Gaia/gdr4/Non-single_stars/NssMasses/".to_string(),
                    "Gaia/gdr4/Non-single_stars/NssMassesSupp/".to_string(),
                    "Gaia/gdr4/Non-single_stars/NssVimFl/".to_string(),
                ]
            } else {
                prefixes
            };
            cdn::download_prefixes(&client, &list, &data_dir, concurrency).await?;
        }
        Commands::Scan {
            data_dir,
            esa_bh_csv,
            out_dir,
        } => {
            scanner::run_scan(&data_dir, &esa_bh_csv, &out_dir)?;
        }
        Commands::Enrich {
            input,
            output,
            max_rows,
        } => {
            enrich::run_enrich(&input, &output, max_rows).await?;
        }
        Commands::Vet {
            input,
            output,
            top_n,
        } => {
            vet::run_vet_multiwavelength(&input, &output, top_n).await?;
        }
        Commands::EpochRv {
            parquet,
            source_id,
            period,
        } => {
            epoch::inspect_epoch_rv(&parquet, source_id, period)?;
        }
        Commands::AstVet {
            ast_csv,
            period,
            ecc,
            m1,
            plx_bias,
        } => {
            epoch::run_ast_vet(&ast_csv, period, ecc, m1, plx_bias)?;
        }
    }
    Ok(())
}
