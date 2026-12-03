use super::*;
use crate::{versions, versions_env};
use og_setup::fetch::{Ctx, Sources, TABLE};
use std::collections::{BTreeMap, HashSet};

type Inventory = IndexMap<String, Vec<String>>;

static URL: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r#"https?://[^[:space:]"'`<>()]+"#).expect("a valid URL pattern"));
static BARE_PIN: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"^\$[A-Z][A-Z0-9_]*$").expect("a valid pin pattern"));
static PERCENT_ESCAPE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"%[[:xdigit:]]{2}").expect("a valid percent escape pattern"));

pub(super) fn scan(root: &Path) -> Result<Inventory> {
    scan_with_pins(root, "")
}

fn scan_with_pins(root: &Path, supplemental: &str) -> Result<Inventory> {
    if !fs::metadata(root)
        .map_err(|e| format!("could not open {}: {e}", root.display()))?
        .is_dir()
    {
        return Err(format!("{} is not a directory", root.display()));
    }
    let pins_text = optional_text(&root.join("versions.env"))?.unwrap_or_default();
    let mut pins = versions_env::parse(&pins_text)?;
    let mut pins_text = pins_text;
    for pin in versions_env::parse(supplemental)? {
        if !pins.iter().any(|existing| existing.name == pin.name) {
            pins_text.push_str(&format!("\n{}=\"{}\"\n", pin.name, pin.value));
            pins.push(pin);
        }
    }
    let values = pins.into_iter().map(|p| (p.name, p.value)).collect();
    let mut links = IndexMap::new();
    for (dir, extension) in [("scripts", ".sh"), ("docs", ".md")] {
        let mut files = Vec::new();
        let directory = root.join(dir);
        if optional_metadata(&directory)?.is_some() {
            discover(&directory, extension, &root.join("scripts/ci"), &mut files)?;
        }
        // The prefix is common to all files, so these bytes sort the relative paths in C order.
        files.sort_unstable_by(|a, b| {
            a.as_os_str()
                .as_encoded_bytes()
                .cmp(b.as_os_str().as_encoded_bytes())
        });
        for file in files {
            let relative = file
                .strip_prefix(root)
                .map_err(|e| format!("could not name {}: {e}", file.display()))?;
            if matches!(
                relative.to_str(),
                Some("scripts/setup.sh" | "scripts/validate-setup.sh")
            ) {
                continue;
            }
            gather(
                &read(&file)?,
                relative,
                extension == ".md",
                &values,
                &mut links,
            );
        }
    }
    if let Some(table) = optional_text(&root.join(TABLE))? {
        let ctx = Ctx::from_inputs(root, Box::new(|key| std::env::var(key).ok()), &pins_text);
        table_urls(&table, &ctx, &mut links)?;
    }
    Ok(links)
}

fn optional_metadata(path: &Path) -> Result<Option<fs::Metadata>> {
    match fs::symlink_metadata(path) {
        Ok(meta) => Ok(Some(meta)),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(format!("could not inspect {}: {e}", path.display())),
    }
}

fn optional_text(path: &Path) -> Result<Option<String>> {
    optional_metadata(path)?.map(|_| read(path)).transpose()
}

fn discover(dir: &Path, extension: &str, excluded: &Path, files: &mut Vec<PathBuf>) -> Result<()> {
    let failed = |e| format!("could not enumerate {}: {e}", dir.display());
    for entry in fs::read_dir(dir).map_err(failed)? {
        let entry = entry.map_err(failed)?;
        let file_type = entry.file_type().map_err(failed)?;
        let path = entry.path();
        if file_type.is_dir() && path != excluded {
            discover(&path, extension, excluded, files)?;
        } else if file_type.is_file()
            && entry
                .file_name()
                .as_encoded_bytes()
                .ends_with(extension.as_bytes())
        {
            files.push(path);
        }
    }
    Ok(())
}

fn record(links: &mut Inventory, url: String, location: String) {
    let locations = links.entry(url).or_default();
    if !locations.contains(&location) {
        locations.push(location);
    }
}

fn gather(
    text: &str,
    path: &Path,
    fenced: bool,
    pins: &BTreeMap<String, String>,
    links: &mut Inventory,
) {
    let mut inside = false;
    for (line, text) in text.lines().enumerate() {
        let start = text.trim_start();
        if fenced {
            if start.starts_with("```") || start.starts_with("~~~") {
                inside = !inside;
                continue;
            }
            if !inside {
                continue;
            }
        } else if start.starts_with('#') {
            continue;
        }
        for found in URL.find_iter(text) {
            let url = versions::expand(found.as_str(), pins);
            record(links, url, format!("{}:{}", path.display(), line + 1));
        }
    }
}

fn table_urls(text: &str, ctx: &Ctx, links: &mut Inventory) -> Result<()> {
    for row in Sources::parse(text)?.rows.into_values() {
        let loc = format!("{TABLE}:{}", row.line);
        for (field, raw) in [("url", row.url.as_str()), ("value", row.value.as_str())] {
            if (field == "url" && matches!(raw, "" | "-"))
                || (field == "value" && !(is_http(raw) || raw.starts_with('$')))
            {
                continue;
            }
            let raw = if BARE_PIN.is_match(raw) {
                format!("${{{}}}", &raw[1..])
            } else {
                raw.to_owned()
            };
            for part in row
                .parts
                .iter()
                .map(|part| Some(part.as_str()))
                .chain(row.parts.is_empty().then_some(None))
            {
                let url = ctx
                    .expand(&raw, part)
                    .map_err(|e| format!("{loc}: cannot resolve {field} for {}: {e}", row.id))?;
                if is_http(&url) {
                    if url.contains(char::is_whitespace) {
                        return Err(format!("{loc}: {field} for {} contains whitespace", row.id));
                    }
                    record(links, url, loc.clone());
                } else if field == "url" && url != "-" {
                    return Err(format!("{loc}: {field} for {} is not an HTTP URL", row.id));
                }
            }
        }
    }
    Ok(())
}

pub(super) fn base(root: &Path, base: &str) -> Result<HashSet<String>> {
    let context = format!("could not read the tree of {base}");
    let scratch = Scratch::new()?;
    let archive = scratch.0.join("base.tar");
    let tree = scratch.0.join("tree");
    fs::create_dir(&tree).map_err(|e| format!("{context}: {e}"))?;
    let output = command_output(
        Command::new("git").arg("-C").arg(root).args([
            "rev-parse",
            "--verify",
            "--end-of-options",
            &format!("{base}^{{tree}}"),
        ]),
        &context,
    )?;
    let hash = std::str::from_utf8(&output.stdout)
        .map_err(|e| format!("{context}: {e}"))?
        .trim_end();
    if !matches!(hash.len(), 40 | 64) || !hash.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err(format!("{context}: git returned an invalid tree ID"));
    }
    command_output(
        Command::new("git")
            .arg("-C")
            .arg(root)
            .args(["archive", "--output"])
            .arg(&archive)
            .arg(hash),
        &context,
    )?;
    command_output(
        Command::new("tar")
            .arg("-xf")
            .arg(&archive)
            .arg("-C")
            .arg(&tree),
        &context,
    )?;
    // Old trees kept these source pins in the setup scripts. Use the current
    // pins to expand only the missing names when comparing those trees.
    let migration_pins: String = optional_text(&root.join("versions.env"))?
        .unwrap_or_default()
        .lines()
        .filter(|line| {
            [
                "GENCODE_RELEASE=",
                "HLA_DB_RELEASE=",
                "PARASCOPY_DATA_RECORD=",
            ]
            .iter()
            .any(|key| line.starts_with(key))
        })
        .map(|line| format!("{line}\n"))
        .collect();
    let links = scan_with_pins(&tree, &migration_pins)
        .map_err(|e| format!("could not scan sources in {base}: {e}"))?;
    Ok(links.into_keys().collect())
}

fn is_http(url: &str) -> bool {
    url.starts_with("http://") || url.starts_with("https://")
}

pub(super) fn authority(url: &str) -> Option<&str> {
    if !is_http(url) {
        return None;
    }
    let (_, rest) = url.split_once("://")?;
    let authority = &rest[..crate::site_check::url_authority_end(rest)];
    (!authority.is_empty()).then_some(authority)
}

pub(super) fn unresolved(url: &str, locations: &[String]) -> bool {
    let unescaped = PERCENT_ESCAPE.replace_all(url, "");
    if unescaped.contains(['%', '{', '}']) {
        return true;
    }
    if unescaped.contains(['$', '*']) && !locations.iter().any(|loc| loc.starts_with(TABLE)) {
        return true;
    }
    let host = url
        .split_once("://")
        .map_or(url, |(_, rest)| rest)
        .split('/')
        .next()
        .unwrap_or("");
    !host.contains('.')
        || host.ends_with(".invalid")
        || host.ends_with(".example")
        || host == "example.com"
        || host.ends_with(".example.com")
        || host == "localhost"
        || host.starts_with("localhost:")
        || host.starts_with("127.0.0.1")
}
