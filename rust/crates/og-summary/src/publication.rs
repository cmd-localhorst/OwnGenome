//! The atomic report and progress publication for the current run.

use indexmap::IndexMap;
use pycompat::json::{Dump, Value, dumps, loads};
use std::fs::{self, File, OpenOptions};
use std::io::{self, Write};
use std::path::Path;

pub const SNAPSHOT: &str = "logs/run_snapshot.json";

type Fields = IndexMap<String, Value>;

pub struct Publication(Fields);

impl Publication {
    pub fn read(dir: &Path) -> io::Result<Option<Self>> {
        let text = match fs::read_to_string(dir.join(SNAPSHOT)) {
            Ok(text) => text,
            Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(e),
        };
        match loads(&text) {
            Ok(Value::Object(fields)) if matches!(fields.get("run_id"), Some(Value::Str(id)) if !id.is_empty()) => {
                Ok(Some(Self(fields)))
            }
            _ => Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid run snapshot",
            )),
        }
    }

    pub fn run_id(&self) -> &str {
        self.text("run_id").unwrap_or_default()
    }

    pub fn text(&self, key: &str) -> Option<&str> {
        match self.value(key) {
            Some(Value::Str(text)) => Some(text),
            _ => None,
        }
    }

    pub fn value(&self, key: &str) -> Option<&Value> {
        self.0.get(key)
    }

    fn stage(self, dir: &Path) -> io::Result<og_io::AtomicFile> {
        let mut file = og_io::AtomicFile::create(dir.join(SNAPSHOT))?;
        let bytes = dumps(&Value::Object(self.0), &Dump::default()).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "cannot encode run snapshot")
        })?;
        file.write_all(bytes.as_bytes())?;
        Ok(file)
    }
}

fn lock(dir: &Path) -> io::Result<File> {
    fs::create_dir_all(dir.join("logs"))?;
    let file = OpenOptions::new()
        .create(true)
        .truncate(false)
        .read(true)
        .write(true)
        .open(dir.join("logs/.publication.lock"))?;
    file.lock()?;
    Ok(file)
}

fn write(path: &Path, bytes: &[u8]) -> io::Result<()> {
    let mut file = og_io::AtomicFile::create(path)?;
    file.write_all(bytes)?;
    file.commit()
}

/// Start a new run before any of its progress can become visible.
pub fn start(dir: &Path, id: &str) -> io::Result<()> {
    let _lock = lock(dir)?;
    let epoch = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs();
    Publication(Fields::from([
        ("run_id".into(), Value::Str(id.into())),
        (
            "progress".into(),
            Value::Str(format!("meta\tstarted_epoch\t{epoch}\n")),
        ),
    ]))
    .stage(dir)?
    .commit()
}

enum Change {
    Progress(String),
    Finish {
        at: String,
        export_status: bool,
    },
    Text(String),
    Report {
        fields: Fields,
        exports: Vec<(String, String)>,
    },
}

fn change(dir: &Path, id: &str, change: Change) -> io::Result<bool> {
    let _lock = lock(dir)?;
    let Some(mut saved) = Publication::read(dir)?.filter(|p| p.run_id() == id) else {
        return Ok(false);
    };
    let exports = match change {
        Change::Progress(text) => {
            saved.0.insert("progress".into(), Value::Str(text.clone()));
            vec![("logs/run_status.tsv".to_owned(), text)]
        }
        Change::Finish { at, export_status } => {
            let progress = format!(
                "{}meta\tfinished_utc\t{at}\n",
                saved.text("progress").unwrap_or_default()
            );
            saved
                .0
                .insert("progress".into(), Value::Str(progress.clone()));
            if export_status {
                vec![("logs/run_status.tsv".to_owned(), progress)]
            } else {
                Vec::new()
            }
        }
        Change::Text(text) => {
            let name = dir.file_name().and_then(|x| x.to_str()).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "missing sample directory name")
            })?;
            write(&dir.join(format!("{name}_report.txt")), text.as_bytes())?;
            return Ok(true);
        }
        Change::Report { fields, exports } => {
            for key in ["summary", "search", "charts", "html"] {
                saved.0.shift_remove(key);
            }
            saved.0.extend(fields);
            exports
        }
    };
    let staged = saved.stage(dir)?;
    for (name, text) in exports {
        write(&dir.join(name), text.as_bytes())?;
    }
    staged.commit()?;
    Ok(true)
}

pub fn progress(dir: &Path, id: &str, text: String) -> io::Result<bool> {
    change(dir, id, Change::Progress(text))
}

/// The renderer's work directory is private to this attempt. Once all
/// outputs exist, commit their content together and refresh the report
/// exports used by command-line consumers.
pub fn report(dir: &Path, id: &str, stage: &Path) -> io::Result<bool> {
    let sample = dir.file_name().and_then(|s| s.to_str()).ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "missing sample directory name")
    })?;
    let mut fields = Fields::new();
    let mut exports = Vec::new();
    for (key, name) in [
        ("summary", "summary.json".to_owned()),
        ("search", format!("{sample}_search_index.json")),
        ("charts", format!("{sample}_charts.json")),
        ("html", format!("{sample}_report.html")),
        ("", format!("{sample}_report.txt")),
    ] {
        let path = stage.join(&name);
        let text = match fs::read_to_string(&path) {
            Ok(text) => text,
            Err(e) if e.kind() == io::ErrorKind::NotFound && key != "summary" => continue,
            Err(e) => return Err(e),
        };
        if !key.is_empty() {
            let v = match key {
                "html" => Value::Str(text.clone()),
                "summary" => crate::callability::load_summary(&text)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.to_string()))?,
                _ => loads(&text)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.to_string()))?,
            };
            if key == "summary"
                && !matches!(&v, Value::Object(o) if o.get("run_id") == Some(&Value::Str(id.into())) && o.contains_key("sections"))
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "summary belongs to a different run",
                ));
            }
            fields.insert(key.into(), v);
        }
        exports.push((name, text));
    }
    change(dir, id, Change::Report { fields, exports })
}

const USAGE: &str = "usage: og report publish start RUN_DIR RUN_ID | progress RUN_DIR RUN_ID TSV | report RUN_DIR RUN_ID STAGING_DIR | text RUN_DIR RUN_ID STAGING_DIR | finish RUN_DIR RUN_ID UTC [--snapshot-only] | id RUN_DIR\n";

pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if args.iter().any(|a| matches!(a.as_str(), "--help" | "-h")) {
        let _ = write!(out, "{USAGE}");
        return 0;
    }
    if let [op, dir] = args
        && op == "id"
    {
        return match Publication::read(Path::new(dir)) {
            Ok(Some(saved)) => {
                let _ = writeln!(out, "{}", saved.run_id());
                0
            }
            Ok(None) => 0,
            Err(e) => {
                let _ = writeln!(err, "og report publish: {e}");
                1
            }
        };
    }
    let result = match args {
        [op, dir, id, at, rest @ ..]
            if op == "finish" && (rest.is_empty() || rest == ["--snapshot-only"]) =>
        {
            change(
                Path::new(dir),
                id,
                Change::Finish {
                    at: at.clone(),
                    export_status: rest.is_empty(),
                },
            )
        }
        [op, dir, id, source] if op == "text" => {
            let path = Path::new(dir);
            let name = path
                .file_name()
                .and_then(|x| x.to_str())
                .unwrap_or_default();
            fs::read_to_string(Path::new(source).join(format!("{name}_report.txt")))
                .and_then(|text| change(path, id, Change::Text(text)))
        }
        [op, dir, id] if op == "start" && !id.trim().is_empty() => {
            start(Path::new(dir), id).map(|()| true)
        }
        [op, dir, id, source] if op == "progress" => {
            fs::read_to_string(source).and_then(|data| progress(Path::new(dir), id, data))
        }
        [op, dir, id, source] if op == "report" => report(Path::new(dir), id, Path::new(source)),
        _ => {
            let _ = write!(err, "{USAGE}");
            return 2;
        }
    };
    match result {
        Ok(true) => 0,
        Ok(false) => {
            let _ = writeln!(
                err,
                "og report publish: skipped an earlier run's publication"
            );
            0
        }
        Err(e) => {
            let _ = writeln!(err, "og report publish: {e}");
            1
        }
    }
}
