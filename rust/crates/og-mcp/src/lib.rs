//! `og mcp`: a local, read-only MCP server over a person's runs and
//! report, on stdio only. It never starts a run, never writes in the
//! genome folder and never opens a network port. `docs/mcp.md` is the
//! user's page; `docs/design/mcp.md` says why it is built this way.
//!
//! Experimental: its tools and their answers may change in any minor
//! release.

pub mod audit;
pub mod config;
pub mod policy;
pub mod root;
pub mod server;
pub mod tools;

use config::{Mode, Refusal, Share};
use rmcp::ServiceExt;
use std::io::{IsTerminal, Write};
use std::process::ExitCode;
use tools::Env;

/// The version a client sees: there is no release number in the binary
/// yet, so the tree hash stands in.
pub fn version(tree_hash: &str) -> String {
    format!("0.0.0+tree.{}", tree_hash.get(..12).unwrap_or(tree_hash))
}

/// The session's settings, files and lists, or why it cannot start.
pub fn env(settings: config::Settings, tree_hash: &str) -> Result<Env, Refusal> {
    let lists = match &settings.assets {
        Some(a) => policy::Lists::load(a),
        None => Err("no assets folder found; pass --assets DIR".to_owned()),
    };
    let lists = match lists {
        Ok(l) => Some(l),
        Err(e) if settings.share >= Share::Findings => {
            return Err(Refusal(format!(
                "og mcp: the gene lists that decide what stays closed cannot be read ({e}); the findings level does not start without them"
            )));
        }
        Err(_) => None,
    };
    let steps = og_runlog::steps::default_path()
        .and_then(|p| og_runlog::steps::read_steps(&p).ok())
        .map(|all| all.into_iter().map(|s| (s.step, s.label)).collect())
        .unwrap_or_default();
    let root = root::Root::open(&settings.genome_dir).map_err(|e| {
        Refusal(format!(
            "og mcp: the genome folder {}: {e}",
            settings.genome_dir.display()
        ))
    })?;
    Ok(Env {
        settings,
        root,
        lists,
        steps,
        version: version(tree_hash),
    })
}

/// `og mcp ARGS`: serves until the client closes stdin.
pub fn run(args: &[String], tree_hash: &str) -> ExitCode {
    let refuse = |Refusal(m): Refusal| {
        eprintln!("{m}");
        ExitCode::from(2)
    };
    let settings = match config::parse(args) {
        Ok(Mode::Serve(s)) => s,
        Ok(Mode::PrintConfig(client, rest, genome)) => {
            let og = std::env::current_exe()
                .and_then(std::fs::canonicalize)
                .map_or_else(|_| "og".to_owned(), |p| p.display().to_string());
            print!("{}", config::client_block(&client, &og, &rest));
            // Folder names are the person's own; they go to a terminal only,
            // never into a file or a pipe.
            if let Some(g) = genome
                && std::io::stderr().is_terminal()
                && let Ok(rd) = std::fs::read_dir(&g)
            {
                let mut names: Vec<String> = rd
                    .flatten()
                    .filter(|e| {
                        e.path().join("summary.json").is_file() || e.path().join("logs").is_dir()
                    })
                    .filter_map(|e| e.file_name().into_string().ok())
                    .collect();
                names.sort();
                if !names.is_empty() {
                    let _ = writeln!(
                        std::io::stderr(),
                        "Sample folders in {}: {}. Add one with --sample ALIAS=FOLDER.",
                        g.display(),
                        names.join(", ")
                    );
                }
            }
            return ExitCode::SUCCESS;
        }
        Err(r) => return refuse(r),
    };
    let env = match env(settings, tree_hash) {
        Ok(e) => e,
        Err(r) => return refuse(r),
    };
    let rt = match tokio::runtime::Builder::new_current_thread()
        .enable_time()
        .build()
    {
        Ok(rt) => rt,
        Err(e) => {
            eprintln!("og mcp: {e}");
            return ExitCode::FAILURE;
        }
    };
    let served = rt.block_on(async {
        let service = server::Server::new(env)
            .serve(rmcp::transport::stdio())
            .await
            .map_err(|e| e.to_string())?;
        service.waiting().await.map_err(|e| e.to_string())?;
        Ok::<(), String>(())
    });
    // A pending read on stdin cannot be cancelled; do not wait for it.
    rt.shutdown_background();
    match served {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("og mcp: {e}");
            ExitCode::FAILURE
        }
    }
}
