//! The settings of one `og mcp` process: its flags, its config file, and
//! the checks made before any session starts. They are read once and stay
//! fixed for the life of the process.

use serde::Deserialize;
use std::collections::{BTreeMap, BTreeSet};
use std::os::unix::fs::{DirBuilderExt, PermissionsExt};
use std::path::{Path, PathBuf};

pub const USAGE: &str = "usage: og mcp [--genome-dir DIR] [--config FILE] [--state-dir DIR] [--assets DIR]
              [--share status|findings] [--acknowledge-disclosure] [--sample [ALIAS=]FOLDER]...
       og mcp --print-config claude-code|claude-desktop|codex|cursor|vscode|gemini [the same options]";

/// What a client may learn. Each level adds to the one before it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Share {
    /// Where runs and reports stand; no finding.
    Status,
    /// What the report says, through the visibility rule.
    Findings,
}

impl Share {
    pub fn name(self) -> &'static str {
        match self {
            Share::Status => "status",
            Share::Findings => "findings",
        }
    }
}

/// A kind of result the operator may open for one sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kind {
    /// Results to act on ("Take to a doctor").
    Act,
    /// Results in sensitive genes: APOE, the ACMG cancer and heart genes,
    /// prion, repeats, and the APOE polygenic score.
    Sensitive,
}

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Act => "act",
            Kind::Sensitive => "sensitive",
        }
    }
}

/// The settings a session runs with.
#[derive(Debug, Clone)]
pub struct Settings {
    pub genome_dir: PathBuf,
    pub state_dir: PathBuf,
    /// The folder with `acmg_sf.tsv` and `ownhealth/sensitive_genes.tsv`.
    pub assets: Option<PathBuf>,
    pub share: Share,
    /// alias -> folder under `genome_dir`.
    pub samples: BTreeMap<String, String>,
    /// alias -> the kinds the operator opened.
    pub open: BTreeMap<String, BTreeSet<Kind>>,
}

/// What the command line asks for.
#[derive(Debug)]
pub enum Mode {
    Serve(Settings),
    /// Print a client's config block: the client, then the arguments `og`
    /// needs after its own path.
    PrintConfig(String, Vec<String>, Option<PathBuf>),
}

/// Why `og mcp` will not start: a message for the terminal, exit code 2.
#[derive(Debug)]
pub struct Refusal(pub String);

#[derive(Default)]
struct Flags {
    genome_dir: Option<PathBuf>,
    config: Option<PathBuf>,
    state_dir: Option<PathBuf>,
    assets: Option<PathBuf>,
    share: Option<String>,
    acknowledge: bool,
    samples: Vec<String>,
    print_config: Option<String>,
}

#[derive(Deserialize, Default)]
#[serde(deny_unknown_fields)]
struct File {
    genome_dir: Option<PathBuf>,
    state_dir: Option<PathBuf>,
    assets: Option<PathBuf>,
    share: Option<String>,
    acknowledge_disclosure: Option<bool>,
    samples: Option<BTreeMap<String, String>>,
    open: Option<BTreeMap<String, Vec<String>>>,
}

pub const CLIENTS: &[&str] = &[
    "claude-code",
    "claude-desktop",
    "codex",
    "cursor",
    "vscode",
    "gemini",
];

/// The message a higher level without the acknowledgement exits with.
pub const DISCLOSURE: &str = "og mcp: --share findings sends what this person's report says to the MCP client, and from there to the client's model provider. It may be kept in chat history. A genome cannot be changed once it leaks. Start again with --acknowledge-disclosure (or \"acknowledge_disclosure\": true in the config file) if that is what this person wants.";

fn refuse(msg: impl Into<String>) -> Refusal {
    Refusal(msg.into())
}

fn parse_flags(args: &[String]) -> Result<Flags, Refusal> {
    let mut f = Flags::default();
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut value = || {
            it.next()
                .cloned()
                .ok_or_else(|| refuse(format!("og mcp: {a} needs a value")))
        };
        match a.as_str() {
            "--genome-dir" => f.genome_dir = Some(value()?.into()),
            "--config" => f.config = Some(value()?.into()),
            "--state-dir" => f.state_dir = Some(value()?.into()),
            "--assets" => f.assets = Some(value()?.into()),
            "--share" => f.share = Some(value()?),
            "--sample" => f.samples.push(value()?),
            "--print-config" => f.print_config = Some(value()?),
            "--acknowledge-disclosure" => f.acknowledge = true,
            other => return Err(refuse(format!("og mcp: unexpected argument: {other}"))),
        }
    }
    Ok(f)
}

fn absolute(p: &Path) -> Result<PathBuf, Refusal> {
    std::path::absolute(p).map_err(|e| refuse(format!("og mcp: {}: {e}", p.display())))
}

/// Where `p` will resolve once it is made: its deepest existing folder,
/// resolved, with the rest of `p` added. `None` when the rest holds `..`,
/// which cannot be resolved before the folder exists.
fn resolved_ahead(p: &Path) -> Option<PathBuf> {
    let mut base = p;
    let mut rest = Vec::new();
    loop {
        if let Ok(mut out) = std::fs::canonicalize(base) {
            out.extend(rest.iter().rev());
            return Some(out);
        }
        rest.push(base.file_name()?);
        base = base.parent()?;
    }
}

/// The config file, refused when anyone but its owner may write it: whoever
/// can edit it can change what the server shares.
fn read_file(path: &Path) -> Result<File, Refusal> {
    let meta = std::fs::metadata(path)
        .map_err(|e| refuse(format!("og mcp: the config file {}: {e}", path.display())))?;
    if !meta.is_file() {
        return Err(refuse(format!(
            "og mcp: the config file {} is not a file",
            path.display()
        )));
    }
    if meta.permissions().mode() & 0o022 != 0 {
        return Err(refuse(format!(
            "og mcp: others may write the config file {}; it decides what is shared, so only its owner may (chmod go-w)",
            path.display()
        )));
    }
    let text = std::fs::read_to_string(path)
        .map_err(|e| refuse(format!("og mcp: the config file {}: {e}", path.display())))?;
    serde_json::from_str(&text)
        .map_err(|e| refuse(format!("og mcp: the config file {}: {e}", path.display())))
}

fn share_of(s: &str) -> Result<Share, Refusal> {
    match s {
        "status" => Ok(Share::Status),
        "findings" => Ok(Share::Findings),
        "lookup" => Err(refuse(
            "og mcp: the lookup level is not in this version; use status or findings",
        )),
        other => Err(refuse(format!(
            "og mcp: --share must be status or findings, not {other:?}"
        ))),
    }
}

/// The default state folder: `$XDG_STATE_HOME/owngenome/mcp`, else
/// `~/.local/state/owngenome/mcp`.
fn default_state_dir() -> Option<PathBuf> {
    let env = |k: &str| {
        std::env::var_os(k)
            .filter(|v| !v.is_empty())
            .map(PathBuf::from)
    };
    env("XDG_STATE_HOME")
        .filter(|p| p.is_absolute())
        .map(|p| p.join("owngenome").join("mcp"))
        .or_else(|| env("HOME").map(|h| h.join(".local/state/owngenome/mcp")))
}

/// The assets folder of the checkout the binary sits in: the first folder
/// above it that holds `assets/acmg_sf.tsv` (`bin/.og/og-*` and
/// `rust/target/*/og` both sit inside a checkout), as `og run` finds
/// `assets/steps.tsv`.
fn default_assets() -> Option<PathBuf> {
    let exe = std::env::current_exe().ok()?;
    exe.ancestors()
        .skip(1)
        .map(|d| d.join("assets"))
        .find(|a| a.join("acmg_sf.tsv").is_file())
}

/// An alias as the client sees it: lower-case letters and digits, then
/// also '_' or '-', at most 32 characters. It is safe in JSON, in an error
/// and in the audit log, and it need not be the folder's real name.
pub fn valid_alias(a: &str) -> bool {
    let b = a.as_bytes();
    !b.is_empty()
        && b.len() <= 32
        && (b[0].is_ascii_lowercase() || b[0].is_ascii_digit())
        && b.iter()
            .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || *c == b'_' || *c == b'-')
}

fn add_sample(
    samples: &mut BTreeMap<String, String>,
    alias: &str,
    folder: &str,
    from: &str,
) -> Result<(), Refusal> {
    if !valid_alias(alias) {
        return Err(refuse(format!(
            "og mcp: {from}: the alias {alias:?} must be lower-case letters, digits, '_' or '-', at most 32 characters; give one with ALIAS=FOLDER"
        )));
    }
    if !og_live::family::valid_name(folder) {
        return Err(refuse(format!(
            "og mcp: {from}: {folder:?} is not a folder name: a letter or digit, then letters, digits, '.', '_' or '-'"
        )));
    }
    match samples.get(alias) {
        Some(f) if f != folder => Err(refuse(format!(
            "og mcp: {from}: the alias {alias} is given twice, for two folders"
        ))),
        _ => {
            samples.insert(alias.to_owned(), folder.to_owned());
            Ok(())
        }
    }
}

/// Parses the command line and, for a session, checks every setting.
pub fn parse(args: &[String]) -> Result<Mode, Refusal> {
    let flags = parse_flags(args)?;
    let file = match &flags.config {
        Some(p) => read_file(p)?,
        None => File::default(),
    };
    if let Some(client) = &flags.print_config {
        if !CLIENTS.contains(&client.as_str()) {
            return Err(refuse(format!(
                "og mcp: --print-config takes one of {}",
                CLIENTS.join(", ")
            )));
        }
        let mut out = Vec::new();
        let mut add = |k: &str, v: &Path| -> Result<(), Refusal> {
            out.push(k.to_owned());
            out.push(absolute(v)?.display().to_string());
            Ok(())
        };
        if let Some(p) = &flags.config {
            add("--config", p)?;
        }
        if let Some(p) = &flags.genome_dir {
            add("--genome-dir", p)?;
        }
        if let Some(p) = &flags.state_dir {
            add("--state-dir", p)?;
        }
        if let Some(p) = &flags.assets {
            add("--assets", p)?;
        }
        if let Some(s) = &flags.share {
            share_of(s)?;
            out.extend(["--share".to_owned(), s.clone()]);
        }
        if flags.acknowledge {
            out.push("--acknowledge-disclosure".to_owned());
        }
        for s in &flags.samples {
            out.extend(["--sample".to_owned(), s.clone()]);
        }
        let genome = flags
            .genome_dir
            .clone()
            .or(file.genome_dir.clone())
            .or_else(|| std::env::var_os("GENOME_DIR").map(PathBuf::from));
        return Ok(Mode::PrintConfig(client.clone(), out, genome));
    }
    let genome_dir = flags
        .genome_dir
        .clone()
        .or(file.genome_dir.clone())
        .or_else(|| {
            std::env::var_os("GENOME_DIR")
                .filter(|v| !v.is_empty())
                .map(PathBuf::from)
        })
        .ok_or_else(|| {
            refuse("og mcp: no genome folder: pass --genome-dir DIR, set genome_dir in the config file, or set GENOME_DIR")
        })?;
    let genome_dir = std::fs::canonicalize(&genome_dir)
        .ok()
        .filter(|p| p.is_dir())
        .ok_or_else(|| {
            refuse(format!(
                "og mcp: the genome folder {} is not a folder",
                genome_dir.display()
            ))
        })?;
    let share = match flags.share.as_deref().or(file.share.as_deref()) {
        Some(s) => share_of(s)?,
        None => Share::Status,
    };
    let acknowledged = flags.acknowledge || file.acknowledge_disclosure == Some(true);
    if share > Share::Status && !acknowledged {
        return Err(refuse(DISCLOSURE));
    }
    let mut samples = BTreeMap::new();
    for (alias, folder) in file.samples.clone().unwrap_or_default() {
        add_sample(&mut samples, &alias, &folder, "the config file's samples")?;
    }
    for given in &flags.samples {
        let (alias, folder) = given.split_once('=').unwrap_or((given, given));
        add_sample(&mut samples, alias, folder, "--sample")?;
    }
    let mut open = BTreeMap::new();
    for (alias, kinds) in file.open.clone().unwrap_or_default() {
        if !samples.contains_key(&alias) {
            return Err(refuse(format!(
                "og mcp: the config file opens results for {alias:?}, which is not in samples"
            )));
        }
        let mut set = BTreeSet::new();
        for k in kinds {
            set.insert(match k.as_str() {
                "act" => Kind::Act,
                "sensitive" => Kind::Sensitive,
                other => {
                    return Err(refuse(format!(
                        "og mcp: the config file's open: {other:?} is not act or sensitive"
                    )));
                }
            });
        }
        open.insert(alias, set);
    }
    let state_dir = flags
        .state_dir
        .clone()
        .or(file.state_dir.clone())
        .or_else(default_state_dir)
        .ok_or_else(|| refuse("og mcp: no state folder: pass --state-dir DIR"))?;
    let state_dir = absolute(&state_dir)?;
    // Checked before anything is made, so a refused folder is never left
    // in the genome folder, and again once it exists.
    let inside = |p: &Path| {
        refuse(format!(
            "og mcp: the state folder {} is inside the genome folder; the server never writes there, so put it elsewhere",
            p.display()
        ))
    };
    match resolved_ahead(&state_dir) {
        Some(p) if !p.starts_with(&genome_dir) => {}
        Some(_) => return Err(inside(&state_dir)),
        None => {
            return Err(refuse(format!(
                "og mcp: the state folder {} has '..' after a folder that does not exist yet; give it without '..'",
                state_dir.display()
            )));
        }
    }
    std::fs::DirBuilder::new()
        .recursive(true)
        .mode(0o700)
        .create(&state_dir)
        .map_err(|e| {
            refuse(format!(
                "og mcp: the state folder {}: {e}",
                state_dir.display()
            ))
        })?;
    let state_dir = std::fs::canonicalize(&state_dir).map_err(|e| {
        refuse(format!(
            "og mcp: the state folder {}: {e}",
            state_dir.display()
        ))
    })?;
    if state_dir.starts_with(&genome_dir) {
        return Err(inside(&state_dir));
    }
    let assets = flags
        .assets
        .clone()
        .or(file.assets.clone())
        .map(|p| absolute(&p))
        .transpose()?
        .or_else(default_assets);
    Ok(Mode::Serve(Settings {
        genome_dir,
        state_dir,
        assets,
        share,
        samples,
        open,
    }))
}

/// Shell words, each quoted only when it needs it.
fn shell(words: &[String]) -> String {
    words
        .iter()
        .map(|w| shlex::try_quote(w).map_or_else(|_| w.clone(), |q| q.into_owned()))
        .collect::<Vec<_>>()
        .join(" ")
}

/// The config block of `client` for the server `og` started with `args`.
pub fn client_block(client: &str, og: &str, args: &[String]) -> String {
    let mut all = vec!["mcp".to_owned()];
    all.extend(args.iter().cloned());
    let json_args = serde_json::to_string(&all).unwrap_or_default();
    let json_og = serde_json::to_string(og).unwrap_or_default();
    match client {
        "claude-code" => format!(
            "claude mcp add --transport stdio --scope user owngenome -- {}\n",
            shell(&[&[og.to_owned()], &all[..]].concat())
        ),
        "codex" => format!(
            "codex mcp add owngenome -- {}\n",
            shell(&[&[og.to_owned()], &all[..]].concat())
        ),
        "vscode" => format!(
            "{{\n  \"servers\": {{\n    \"owngenome\": {{\n      \"type\": \"stdio\",\n      \"command\": {json_og},\n      \"args\": {json_args}\n    }}\n  }}\n}}\n"
        ),
        _ => format!(
            "{{\n  \"mcpServers\": {{\n    \"owngenome\": {{\n      \"command\": {json_og},\n      \"args\": {json_args}\n    }}\n  }}\n}}\n"
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(a: &[&str]) -> Vec<String> {
        a.iter().map(|s| (*s).to_owned()).collect()
    }

    fn scratch(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("og-mcp-config-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(d.join("genomes/S1")).unwrap();
        d
    }

    fn refusal(r: Result<Mode, Refusal>) -> String {
        match r {
            Err(Refusal(m)) => m,
            Ok(m) => panic!("started: {m:?}"),
        }
    }

    #[test]
    fn the_default_level_is_status() {
        let d = scratch("default");
        let g = d.join("genomes");
        let Mode::Serve(s) = parse(&args(&[
            "--genome-dir",
            g.to_str().unwrap(),
            "--state-dir",
            d.join("state").to_str().unwrap(),
            "--sample",
            "me=S1",
        ]))
        .unwrap() else {
            panic!("not serve")
        };
        assert_eq!(s.share, Share::Status);
        assert_eq!(s.samples["me"], "S1");
        let mode = std::fs::metadata(d.join("state"))
            .unwrap()
            .permissions()
            .mode();
        assert_eq!(mode & 0o777, 0o700);
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn findings_without_the_acknowledgement_is_refused() {
        let d = scratch("ack");
        let g = d.join("genomes");
        let state = d.join("state");
        let base = [
            "--genome-dir",
            g.to_str().unwrap(),
            "--state-dir",
            state.to_str().unwrap(),
            "--share",
            "findings",
        ];
        assert_eq!(refusal(parse(&args(&base))), DISCLOSURE);
        let mut ok = base.to_vec();
        ok.push("--acknowledge-disclosure");
        assert!(matches!(parse(&args(&ok)), Ok(Mode::Serve(_))));
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn lookup_is_not_in_this_version() {
        let d = scratch("lookup");
        let g = d.join("genomes");
        let m = refusal(parse(&args(&[
            "--genome-dir",
            g.to_str().unwrap(),
            "--share",
            "lookup",
            "--acknowledge-disclosure",
        ])));
        assert!(m.contains("lookup level is not in this version"), "{m}");
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn a_config_others_can_write_is_refused() {
        let d = scratch("perm");
        let c = d.join("og-mcp.json");
        std::fs::write(&c, "{\"share\": \"status\"}").unwrap();
        std::fs::set_permissions(&c, std::fs::Permissions::from_mode(0o666)).unwrap();
        let m = refusal(parse(&args(&["--config", c.to_str().unwrap()])));
        assert!(m.contains("others may write the config file"), "{m}");
        std::fs::set_permissions(&c, std::fs::Permissions::from_mode(0o600)).unwrap();
        std::fs::write(&c, "{\"shared\": \"status\"}").unwrap();
        let m = refusal(parse(&args(&["--config", c.to_str().unwrap()])));
        assert!(m.contains("unknown field"), "{m}");
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn a_state_folder_inside_the_genome_folder_is_refused() {
        let d = scratch("inside");
        let g = d.join("genomes");
        let m = refusal(parse(&args(&[
            "--genome-dir",
            g.to_str().unwrap(),
            "--state-dir",
            g.join("S1/mcp").to_str().unwrap(),
        ])));
        assert!(m.contains("is inside the genome folder"), "{m}");
        // Refused before it is made: the server never writes there.
        assert!(!g.join("S1/mcp").exists());
        // The same through a link outside that points into the genome folder.
        std::os::unix::fs::symlink(g.join("S1"), d.join("link")).unwrap();
        let m = refusal(parse(&args(&[
            "--genome-dir",
            g.to_str().unwrap(),
            "--state-dir",
            d.join("link/a/b").to_str().unwrap(),
        ])));
        assert!(m.contains("is inside the genome folder"), "{m}");
        assert!(!g.join("S1/a").exists());
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn config_aliases_and_open_kinds() {
        let d = scratch("alias");
        let c = d.join("og-mcp.json");
        let body = serde_json::json!({
            "genome_dir": d.join("genomes"),
            "state_dir": d.join("state"),
            "samples": {"me": "S1"},
            "open": {"me": ["act"]}
        });
        std::fs::write(&c, body.to_string()).unwrap();
        std::fs::set_permissions(&c, std::fs::Permissions::from_mode(0o600)).unwrap();
        let Mode::Serve(s) = parse(&args(&["--config", c.to_str().unwrap()])).unwrap() else {
            panic!("not serve")
        };
        assert_eq!(s.samples["me"], "S1");
        assert!(s.open["me"].contains(&Kind::Act));
        assert!(!s.open["me"].contains(&Kind::Sensitive));
        let g = d.join("genomes");
        let bad = serde_json::json!({"genome_dir": g, "samples": {"me": "../S1"}});
        std::fs::write(&c, bad.to_string()).unwrap();
        let m = refusal(parse(&args(&["--config", c.to_str().unwrap()])));
        assert!(m.contains("is not a folder name"), "{m}");
        for alias in ["Me", "a b", "x\ny", "", &"a".repeat(33)] {
            let bad = serde_json::json!({"genome_dir": g, "samples": {alias: "S1"}});
            std::fs::write(&c, bad.to_string()).unwrap();
            let m = refusal(parse(&args(&["--config", c.to_str().unwrap()])));
            assert!(m.contains("must be lower-case"), "{alias:?}: {m}");
        }
        let m = refusal(parse(&args(&[
            "--genome-dir",
            g.to_str().unwrap(),
            "--sample",
            "S1",
        ])));
        assert!(m.contains("ALIAS=FOLDER"), "{m}");
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn client_blocks() {
        let a = args(&["--config", "/abs/og mcp.json"]);
        assert_eq!(
            client_block("claude-code", "/abs/og", &a),
            "claude mcp add --transport stdio --scope user owngenome -- /abs/og mcp --config '/abs/og mcp.json'\n"
        );
        assert!(
            client_block("codex", "/abs/og", &a)
                .starts_with("codex mcp add owngenome -- /abs/og mcp")
        );
        let desktop: serde_json::Value =
            serde_json::from_str(&client_block("claude-desktop", "/abs/og", &a)).unwrap();
        assert_eq!(desktop["mcpServers"]["owngenome"]["command"], "/abs/og");
        assert_eq!(
            desktop["mcpServers"]["owngenome"]["args"],
            serde_json::json!(["mcp", "--config", "/abs/og mcp.json"])
        );
        let code: serde_json::Value =
            serde_json::from_str(&client_block("vscode", "/abs/og", &a)).unwrap();
        assert_eq!(code["servers"]["owngenome"]["type"], "stdio");
    }
}
