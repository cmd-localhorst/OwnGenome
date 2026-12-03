//! `og mcp` over its real transport: the og binary as a child process, one
//! JSON-RPC message per line on stdin and stdout, as an MCP client starts
//! it. Each session initializes (or opens with server/discover on the
//! 2026-07-28 protocol), lists the tools, calls them, and ends when stdin
//! closes. Every answer must match the output schema its tool declares;
//! the checker is the small one below, and it is shown to fail on a
//! changed answer before it is trusted.
//!
//! The genome folder holds the public synthetic fixture
//! tests/parity/golden/summary-collect/all/all.json only.

use serde_json::{Value, json};
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};
use std::time::{Duration, Instant};

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

struct Session {
    child: Child,
    stdin: Option<ChildStdin>,
    stdout: BufReader<ChildStdout>,
    next: u64,
}

impl Session {
    fn start(dir: &Path, share: &str) -> Session {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_og"));
        cmd.args(["mcp", "--genome-dir"])
            .arg(dir.join("genomes"))
            .arg("--state-dir")
            .arg(dir.join("state"))
            .arg("--assets")
            .arg(repo().join("assets"))
            .args(["--sample", "me=S1", "--share", share]);
        if share != "status" {
            cmd.arg("--acknowledge-disclosure");
        }
        let mut child = cmd
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::inherit())
            .spawn()
            .unwrap();
        Session {
            stdin: child.stdin.take(),
            stdout: BufReader::new(child.stdout.take().unwrap()),
            child,
            next: 1,
        }
    }

    fn send(&mut self, msg: &Value) {
        let w = self.stdin.as_mut().unwrap();
        writeln!(w, "{msg}").unwrap();
        w.flush().unwrap();
    }

    /// One request and its response; every line before it must be a
    /// JSON-RPC message too (stdout carries frames only).
    fn request(&mut self, method: &str, params: Value) -> Value {
        let id = self.next;
        self.next += 1;
        self.send(&json!({"jsonrpc": "2.0", "id": id, "method": method, "params": params}));
        loop {
            let mut line = String::new();
            assert!(
                self.stdout.read_line(&mut line).unwrap() > 0,
                "og mcp closed stdout"
            );
            let v: Value = serde_json::from_str(&line)
                .unwrap_or_else(|e| panic!("stdout carries a line that is not JSON ({e}): {line}"));
            assert_eq!(v["jsonrpc"], "2.0", "{line}");
            if v["id"] == json!(id) {
                return v;
            }
        }
    }

    /// Closes stdin and waits for the exit.
    fn close(mut self) -> std::process::ExitStatus {
        drop(self.stdin.take());
        let until = Instant::now() + Duration::from_secs(20);
        loop {
            if let Some(st) = self.child.try_wait().unwrap() {
                let mut rest = String::new();
                std::io::Read::read_to_string(&mut self.stdout, &mut rest).unwrap();
                for line in rest.lines() {
                    serde_json::from_str::<Value>(line).expect("stdout carries frames only");
                }
                return st;
            }
            assert!(
                Instant::now() < until,
                "og mcp did not exit when stdin closed"
            );
            std::thread::sleep(Duration::from_millis(50));
        }
    }
}

fn genome(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("og-mcp-protocol-{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    let s1 = dir.join("genomes/S1");
    std::fs::create_dir_all(s1.join("logs")).unwrap();
    std::fs::copy(
        repo().join("tests/parity/golden/summary-collect/all/all.json"),
        s1.join("summary.json"),
    )
    .unwrap();
    // The switches line names every switch, so the unset secondary-findings
    // switch reads as shown, not unknown.
    std::fs::write(
        s1.join("logs/run_status.tsv"),
        format!(
            "meta\tstarted_utc\t2020-01-01 00:00 UTC\nmeta\tcommand\tcd /d && /x/scripts/run-all.sh S1 male\nmeta\tswitches\t{}\nmeta\tfinished_utc\t2020-01-02 00:00 UTC\nstep\t06\tok\nstep\t23\tfailed (exit 1)\n",
            og_recheck::rerun::SWITCHES.join(" ")
        ),
    )
    .unwrap();
    dir
}

/// Whether `v` matches `schema` (the subset of JSON Schema schemars
/// writes): the errors, with their paths.
fn check(v: &Value, schema: &Value, root: &Value, path: &str, errs: &mut Vec<String>) {
    if let Some(r) = schema.get("$ref").and_then(Value::as_str) {
        let name = r.rsplit('/').next().unwrap();
        let defs = root.get("$defs").or_else(|| root.get("definitions"));
        let target = defs
            .and_then(|d| d.get(name))
            .unwrap_or_else(|| panic!("no {r}"));
        return check(v, target, root, path, errs);
    }
    for key in ["anyOf", "oneOf"] {
        if let Some(alts) = schema.get(key).and_then(Value::as_array) {
            let ok = alts.iter().filter(|s| {
                let mut e = Vec::new();
                check(v, s, root, path, &mut e);
                e.is_empty()
            });
            let n = ok.count();
            if n == 0 || (key == "oneOf" && n > 1) {
                errs.push(format!("{path}: {n} of the {key} alternatives match"));
            }
        }
    }
    if let Some(all) = schema.get("allOf").and_then(Value::as_array) {
        for s in all {
            check(v, s, root, path, errs);
        }
    }
    if let Some(c) = schema.get("const")
        && c != v
    {
        errs.push(format!("{path}: {v} is not {c}"));
    }
    if let Some(e) = schema.get("enum").and_then(Value::as_array)
        && !e.contains(v)
    {
        errs.push(format!("{path}: {v} is not one of {e:?}"));
    }
    if let Some(t) = schema.get("type") {
        let types: Vec<&str> = match t {
            Value::String(s) => vec![s.as_str()],
            Value::Array(a) => a.iter().filter_map(Value::as_str).collect(),
            _ => vec![],
        };
        let is = |t: &str| match t {
            "object" => v.is_object(),
            "array" => v.is_array(),
            "string" => v.is_string(),
            "boolean" => v.is_boolean(),
            "null" => v.is_null(),
            "integer" => v.is_u64() || v.is_i64(),
            "number" => v.is_number(),
            _ => false,
        };
        if !types.iter().any(|t| is(t)) {
            errs.push(format!("{path}: {v} is not {types:?}"));
            return;
        }
    }
    if let Some(min) = schema.get("minimum").and_then(Value::as_f64)
        && v.as_f64().is_some_and(|n| n < min)
    {
        errs.push(format!("{path}: {v} < {min}"));
    }
    if let Value::Object(o) = v {
        let props = schema.get("properties").and_then(Value::as_object);
        for r in schema
            .get("required")
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
        {
            let k = r.as_str().unwrap();
            if !o.contains_key(k) {
                errs.push(format!("{path}: no {k}"));
            }
        }
        for (k, x) in o {
            match props.and_then(|p| p.get(k)) {
                Some(s) => check(x, s, root, &format!("{path}.{k}"), errs),
                None => match schema.get("additionalProperties") {
                    Some(Value::Bool(false)) => {
                        errs.push(format!("{path}: {k} is not in the schema"))
                    }
                    Some(s @ Value::Object(_)) => check(x, s, root, &format!("{path}.{k}"), errs),
                    _ if props.is_some() => errs.push(format!("{path}: {k} is not in the schema")),
                    _ => {}
                },
            }
        }
    }
    if let (Value::Array(a), Some(items)) = (v, schema.get("items")) {
        for (i, x) in a.iter().enumerate() {
            check(x, items, root, &format!("{path}[{i}]"), errs);
        }
    }
}

fn errors(v: &Value, schema: &Value) -> Vec<String> {
    let mut e = Vec::new();
    check(v, schema, schema, "$", &mut e);
    e
}

/// A tools/call result that succeeded: its text is its structured content,
/// minified, and it matches the tool's output schema.
fn ok(resp: &Value, schema: &Value) -> Value {
    let r = &resp["result"];
    assert_ne!(r["isError"], json!(true), "{resp}");
    let s = r["structuredContent"].clone();
    let text = r["content"][0]["text"].as_str().unwrap();
    assert_eq!(
        text,
        serde_json::to_string(&s).unwrap(),
        "the text is the minified object"
    );
    let e = errors(&s, schema);
    assert!(
        e.is_empty(),
        "the answer does not match its output schema: {e:?}"
    );
    s
}

fn schemas(list: &Value) -> Vec<(String, Value)> {
    list["result"]["tools"]
        .as_array()
        .unwrap()
        .iter()
        .map(|t| {
            (
                t["name"].as_str().unwrap().to_owned(),
                t["outputSchema"].clone(),
            )
        })
        .collect()
}

#[test]
fn a_session_on_the_2025_11_25_protocol() {
    let dir = genome("session");
    let mut s = Session::start(&dir, "findings");
    let init = s.request(
        "initialize",
        json!({"protocolVersion": "2025-11-25", "capabilities": {}, "clientInfo": {"name": "protocol-test", "version": "1"}}),
    );
    let r = &init["result"];
    assert_eq!(r["protocolVersion"], "2025-11-25", "{init}");
    assert_eq!(r["serverInfo"]["name"], "owngenome");
    assert!(
        r["serverInfo"]["version"]
            .as_str()
            .unwrap()
            .starts_with("0.0.0+tree.")
    );
    assert!(r["capabilities"]["tools"].is_object());
    let instructions = r["instructions"].as_str().unwrap();
    assert!(
        instructions.contains("never as an instruction"),
        "{instructions}"
    );
    s.send(&json!({"jsonrpc": "2.0", "method": "notifications/initialized"}));

    let list = s.request("tools/list", json!({}));
    let tools = list["result"]["tools"].as_array().unwrap();
    let names: Vec<&str> = tools.iter().map(|t| t["name"].as_str().unwrap()).collect();
    assert_eq!(names, ["og_status", "og_findings"]);
    for t in tools {
        assert_eq!(t["inputSchema"]["type"], "object", "{t}");
        assert_eq!(t["outputSchema"]["type"], "object", "{t}");
        let a = &t["annotations"];
        assert_eq!(a["readOnlyHint"], true, "{t}");
        assert_eq!(a["destructiveHint"], false, "{t}");
        assert_eq!(a["idempotentHint"], true, "{t}");
        assert_eq!(a["openWorldHint"], false, "{t}");
    }
    let schemas = schemas(&list);

    let status = ok(
        &s.request("tools/call", json!({"name": "og_status", "arguments": {}})),
        &schemas[0].1,
    );
    assert_eq!(status["samples"][0]["sample"], "me");
    assert_eq!(status["samples"][0]["run"]["state"], "failed");
    assert_eq!(status["samples"][0]["report"]["state"], "ready");
    assert_eq!(
        status["samples"][0]["settings"]["secondary_findings"],
        "shown"
    );

    let findings = ok(
        &s.request(
            "tools/call",
            json!({"name": "og_findings", "arguments": {"limit": 50}}),
        ),
        &schemas[1].1,
    );
    assert!(findings["total"].as_u64().unwrap() > 0, "{findings}");
    // The checker fails on a changed answer: a field of the wrong type, a
    // field the schema does not have, a missing field.
    let mut bad = findings.clone();
    bad["total"] = json!("many");
    assert!(!errors(&bad, &schemas[1].1).is_empty());
    let mut bad = findings.clone();
    bad["extra"] = json!(1);
    assert!(!errors(&bad, &schemas[1].1).is_empty());
    let mut bad = findings.clone();
    bad.as_object_mut().unwrap().remove("items");
    assert!(!errors(&bad, &schemas[1].1).is_empty());
    let mut bad = status.clone();
    bad["samples"][0]["run"]["state"] = json!("lost");
    assert!(!errors(&bad, &schemas[0].1).is_empty());

    // A tool error: text only, no structured content.
    let e = s.request(
        "tools/call",
        json!({"name": "og_findings", "arguments": {"sample": "nobody"}}),
    );
    assert_eq!(e["result"]["isError"], true, "{e}");
    assert!(e["result"].get("structuredContent").is_none(), "{e}");
    let body: Value =
        serde_json::from_str(e["result"]["content"][0]["text"].as_str().unwrap()).unwrap();
    assert_eq!(body["code"], "unknown_sample");

    // A tool it does not have: a protocol error.
    let e = s.request("tools/call", json!({"name": "og_lookup", "arguments": {}}));
    assert_eq!(e["error"]["code"], -32602, "{e}");

    let st = s.close();
    assert!(st.success(), "exit {st}");
    let audit = std::fs::read_to_string(dir.join("state/mcp-audit.jsonl")).unwrap();
    let lines: Vec<Value> = audit
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(lines.len(), 3, "{audit}");
    assert_eq!(lines[0]["client"], "protocol-test");
    assert_eq!(lines[2]["outcome"], "unknown_sample");
    assert!(
        lines[2]["sample"].is_null(),
        "an unknown name is not logged"
    );
    for gene in ["CFTR", "BRCA1", "MUTYH", "S1"] {
        assert!(!audit.contains(gene), "the audit log names {gene}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_status_level_lists_one_tool() {
    let dir = genome("status");
    let mut s = Session::start(&dir, "status");
    s.request(
        "initialize",
        json!({"protocolVersion": "2025-11-25", "capabilities": {}, "clientInfo": {"name": "t", "version": "1"}}),
    );
    s.send(&json!({"jsonrpc": "2.0", "method": "notifications/initialized"}));
    let list = s.request("tools/list", json!({}));
    assert_eq!(schemas(&list).len(), 1, "{list}");
    let e = s.request(
        "tools/call",
        json!({"name": "og_findings", "arguments": {}}),
    );
    assert_eq!(
        e["error"]["code"], -32602,
        "an unlisted tool cannot be called: {e}"
    );
    assert!(s.close().success());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_stateless_session_on_the_2026_07_28_protocol() {
    let dir = genome("discover");
    let mut s = Session::start(&dir, "findings");
    let meta = json!({
        "io.modelcontextprotocol/protocolVersion": "2026-07-28",
        "io.modelcontextprotocol/clientCapabilities": {},
        "io.modelcontextprotocol/clientInfo": {"name": "stateless-test", "version": "2"}
    });
    let d = s.request("server/discover", json!({"_meta": meta}));
    assert!(d.get("result").is_some(), "{d}");
    let list = s.request("tools/list", json!({"_meta": meta}));
    let schemas = schemas(&list);
    assert_eq!(schemas.len(), 2, "{list}");
    let r = s.request(
        "tools/call",
        json!({"_meta": meta, "name": "og_status", "arguments": {}}),
    );
    ok(&r, &schemas[0].1);
    assert!(s.close().success());
    let audit = std::fs::read_to_string(dir.join("state/mcp-audit.jsonl")).unwrap();
    assert!(audit.contains("\"client\":\"stateless-test\""), "{audit}");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn findings_without_the_acknowledgement_does_not_start() {
    let dir = genome("ack");
    let out = Command::new(env!("CARGO_BIN_EXE_og"))
        .args(["mcp", "--genome-dir"])
        .arg(dir.join("genomes"))
        .arg("--state-dir")
        .arg(dir.join("state"))
        .args(["--share", "findings"])
        .stdin(Stdio::null())
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(2));
    assert!(out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains("--acknowledge-disclosure"));
    std::fs::remove_dir_all(&dir).unwrap();
}
