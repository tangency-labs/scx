// Written for solidcorex. Apache-2.0.
//! The capture files, independent of the pin so the differential suite
//! can exercise the same read, merge and publication as the wrappers.

use flate2::{Compression, read::MultiGzDecoder, write::GzEncoder};
use serde_json::{Value, json};
use std::collections::BTreeSet;
use std::fs::{self, File};
use std::io::{self, Read, Write};
use std::path::Path;
use std::sync::Mutex;

pub(super) struct Case {
    pub area: &'static str,
    pub source: &'static str,
    pub op: &'static str,
    pub params: Value,
    pub records: Vec<Value>,
}

/// Serialises read-merge-write across tests in one process.
static WRITE: Mutex<()> = Mutex::new(());

/// Only a call that cannot be represented goes in the skip log. A failure
/// to record either outcome must fail the test requesting the capture.
#[allow(clippy::panic)]
pub(super) fn capture(
    dir: Option<&Path>,
    test: impl FnOnce() -> String,
    op: &str,
    prepare: impl FnOnce() -> Result<Case, String>,
) {
    let Some(dir) = dir else { return };
    let test = test();
    let prepared = prepare();
    let result = {
        let _guard = WRITE
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        match prepared {
            Ok(case) => write_case(dir, &test, case),
            Err(reason) => skip(dir, &test, op, &reason),
        }
    };
    if let Err(error) = result {
        panic!("incomplete pin capture for {test} ({op}): {error}");
    }
}

fn at<T>(path: &Path, result: io::Result<T>) -> Result<T, String> {
    result.map_err(|e| format!("{}: {e}", path.display()))
}

/// A missing directory entry is the only fresh start. An unreadable
/// file or a dangling link still occupies the name.
fn existing(path: &Path) -> io::Result<Option<File>> {
    match fs::symlink_metadata(path) {
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(e),
        Ok(m) if m.is_file() => File::open(path).map(Some),
        Ok(_) => Err(io::Error::other("expected a regular file")),
    }
}

/// A stopped writer can leave a temporary file. Create a fresh sibling
/// exclusively and close it before the rename, including on Windows.
fn publish(path: &Path, write: impl FnOnce(&mut File) -> io::Result<()>) -> io::Result<()> {
    let mut index = 0_u64;
    let (temp, mut file) = loop {
        let temp = path.with_extension(format!("{}-{index}.tmp", std::process::id()));
        match File::create_new(&temp) {
            Ok(file) => break (temp, file),
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => index += 1,
            Err(e) => return Err(e),
        }
    };
    let result = write(&mut file).and_then(|()| file.sync_all());
    drop(file);
    let result = result.and_then(|()| fs::rename(&temp, path));
    if result.is_err() {
        let _ = fs::remove_file(temp);
    }
    result
}

fn skip(dir: &Path, test: &str, op: &str, reason: &str) -> Result<(), String> {
    at(dir, fs::create_dir_all(dir))?;
    let path = dir.join("skipped.tsv");
    at(
        &path,
        publish(&path, |out| {
            if let Some(mut log) = existing(&path)? {
                io::copy(&mut log, out)?;
            }
            writeln!(out, "{test}\t{op}\t{reason}")
        }),
    )
}

/// Old captures may have left a truncated gzip at its final name. Read
/// through the trailer and check the actual input before sharing a body.
fn body(path: &Path, records: &[u8]) -> io::Result<()> {
    if let Some(file) = existing(path)? {
        let mut bytes = Vec::new();
        MultiGzDecoder::new(file)
            .take(records.len() as u64 + 1)
            .read_to_end(&mut bytes)?;
        if bytes != records {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "different body records",
            ));
        }
        return Ok(());
    }
    publish(path, |out| {
        let mut gz = GzEncoder::new(out, Compression::best());
        gz.write_all(records)?;
        gz.finish()?;
        Ok(())
    })
}

/// Keep the old case's other fields. Decode both provenance lists in
/// full so a bad entry cannot disappear when a new test runs.
fn merge(path: &Path, mut case: Value, test: &str, source: &str) -> io::Result<Value> {
    let mut tests = BTreeSet::new();
    let mut sources: Vec<String> = Vec::new();
    if let Some(file) = existing(path)? {
        let mut old: Value = serde_json::from_reader(io::BufReader::new(file))?;
        for key in ["case", "area", "records", "bodies", "calls"] {
            if old[key] != case[key] {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("different or missing {key}"),
                ));
            }
        }
        tests = serde_json::from_value(old["from_pin_test"].take()).map_err(|e| {
            io::Error::new(io::ErrorKind::InvalidData, format!("from_pin_test: {e}"))
        })?;
        sources = serde_json::from_value(old["sources"].take())
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("sources: {e}")))?;
        case = old;
    }
    if !sources.iter().any(|s| s == source) {
        sources.push(source.to_owned());
    }
    case["sources"] = json!(sources);
    tests.insert(test.to_owned());
    case["from_pin_test"] = json!(tests);
    Ok(case)
}

/// FNV-1a, 64 bits: a hash stable across runs and builds, for the case and body file names.
fn fnv(s: &str) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in s.bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}

fn write_case(dir: &Path, test: &str, case: Case) -> Result<(), String> {
    let Case {
        area,
        source,
        op,
        params,
        records,
    } = case;
    let dir = dir.join(area);
    let names: Vec<String> = (0..records.len()).map(|i| format!("b{i}")).collect();
    let bodies: serde_json::Map<String, Value> = names.iter().cloned().zip(records).collect();
    let rec_text = Value::Object(bodies).to_string();
    let rh = fnv(&rec_text);
    let out = format!("b{}", names.len());
    let call = json!({ "inputs": names, "op": op, "outputs": [out], "params": params });
    let ch = fnv(&format!("{call} {rh:016x}"));
    let name = format!("pt-{ch:016x}");
    let body_file = format!("bodies/{rh:016x}.bodies.json.gz");
    let case = json!({
        "area": "pin_tests",
        "case": name,
        "what": "the input and op call of a pin test of solidcore-ops, captured as the test ran (scx-pin-capture)",
        "bodies": names
            .iter()
            .map(|n| (n.clone(), json!({ "keeping_splines": false, "trusted": true })))
            .collect::<serde_json::Map<String, Value>>(),
        "calls": [call],
        "records": body_file,
        "expected": {},
    });

    let cp = dir.join(format!("{name}.json"));
    let case = at(&cp, merge(&cp, case, test, source))?;
    let bodies_dir = dir.join("bodies");
    at(&bodies_dir, fs::create_dir_all(&bodies_dir))?;
    let bp = dir.join(body_file);
    at(&bp, body(&bp, rec_text.as_bytes()))?;
    at(
        &cp,
        publish(&cp, |out| {
            serde_json::to_writer_pretty(&mut *out, &case)?;
            out.write_all(b"\n")
        }),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::panic::{UnwindSafe, catch_unwind};
    use std::path::PathBuf;

    fn scratch(name: &str, run: impl FnOnce(&Path)) {
        let dir = std::env::temp_dir().join(format!("scx-capture-{}-{name}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        run(&dir);
        fs::remove_dir_all(dir).unwrap();
    }

    fn boolean(dir: &Path, test: &str) {
        capture(
            Some(dir),
            || test.to_owned(),
            "boolean",
            || {
                Ok(Case {
                    area: "booleans",
                    source: "current pin",
                    op: "boolean",
                    params: json!({"op": "union"}),
                    records: vec![json!({"id": 1}), json!({"id": 2})],
                })
            },
        );
    }

    fn files(dir: &Path) -> (PathBuf, PathBuf) {
        let area = dir.join("booleans");
        let cases: Vec<_> = fs::read_dir(&area)
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .filter(|p| p.extension().is_some_and(|s| s == "json"))
            .collect();
        assert_eq!(cases.len(), 1);
        let case: Value = serde_json::from_slice(&fs::read(&cases[0]).unwrap()).unwrap();
        (
            cases[0].clone(),
            area.join(case["records"].as_str().unwrap()),
        )
    }

    // Exercise the same failure a requesting test sees, including its
    // diagnostic, with no change to the process-wide environment.
    fn fails_at(path: &Path, run: impl FnOnce() + UnwindSafe) {
        let error = catch_unwind(run).unwrap_err();
        let message = error.downcast_ref::<String>().unwrap();
        let (_, cause) = message
            .split_once(&format!("{}: ", path.display()))
            .unwrap();
        assert!(
            message.contains("incomplete pin capture") && !cause.is_empty(),
            "{message}"
        );
    }

    #[test]
    fn repeat_capture_shares_the_body_and_keeps_each_test_once() {
        scratch("repeat", |dir| {
            boolean(dir, "second");
            let (case, body) = files(dir);
            let bytes = fs::read(&body).unwrap();
            let decoded: Value = serde_json::from_reader(MultiGzDecoder::new(&bytes[..])).unwrap();
            assert_eq!(decoded, json!({"b0": {"id": 1}, "b1": {"id": 2}}));
            let mut first: Value = serde_json::from_slice(&fs::read(&case).unwrap()).unwrap();
            assert_eq!(first["from_pin_test"], json!(["second"]));
            assert_eq!(first["sources"], json!(["current pin"]));
            first["sources"] = json!(["previous pin"]);
            first["expected"] = json!({"retained": true});
            fs::write(&case, first.to_string()).unwrap();
            boolean(dir, "first");
            boolean(dir, "second");
            assert_eq!(files(dir), (case.clone(), body.clone()));
            assert_eq!(fs::read(body).unwrap(), bytes);
            first["from_pin_test"] = json!(["first", "second"]);
            first["sources"] = json!(["previous pin", "current pin"]);
            assert_eq!(
                serde_json::from_slice::<Value>(&fs::read(case).unwrap()).unwrap(),
                first
            );
        });
    }

    #[test]
    fn blocked_body_directory_never_publishes_a_case() {
        scratch("blocked", |dir| {
            let area = dir.join("booleans");
            fs::create_dir(&area).unwrap();
            let bodies = area.join("bodies");
            fs::write(&bodies, "occupied").unwrap();
            fails_at(&bodies, || boolean(dir, "blocked"));
            assert_eq!(fs::read_dir(area).unwrap().count(), 1);
            assert_eq!(fs::read_to_string(bodies).unwrap(), "occupied");
        });
    }

    #[test]
    fn unreadable_cases_and_malformed_test_lists_survive() {
        scratch("case", |dir| {
            boolean(dir, "first");
            let (case, body) = files(dir);
            let original = fs::read(&body).unwrap();
            let mut bad: Value = serde_json::from_slice(&fs::read(&case).unwrap()).unwrap();
            let mut missing = bad.clone();
            missing.as_object_mut().unwrap().remove("from_pin_test");
            bad["from_pin_test"] = json!(["first", 7]);
            let mixed = bad.to_string();
            bad["from_pin_test"] = json!(["first"]);
            bad["sources"] = json!([null]);
            for text in ["{".to_owned(), mixed, missing.to_string(), bad.to_string()] {
                fs::write(&case, &text).unwrap();
                fails_at(&case, || boolean(dir, "second"));
                assert_eq!(fs::read_to_string(&case).unwrap(), text);
            }
            fs::remove_file(&case).unwrap();
            fs::create_dir(&case).unwrap();
            fails_at(&case, || boolean(dir, "third"));
            assert!(case.is_dir());
            assert_eq!(fs::read(body).unwrap(), original);
        });
    }

    #[test]
    fn a_truncated_or_wrong_body_cannot_gain_another_test() {
        scratch("body", |dir| {
            boolean(dir, "first");
            let (case, body) = files(dir);
            let original = fs::read(&case).unwrap();
            let mut truncated = fs::read(&body).unwrap();
            truncated.truncate(truncated.len() - 1);
            let mut other = GzEncoder::new(Vec::new(), Compression::fast());
            other.write_all(b"{}").unwrap();
            for bytes in [truncated, other.finish().unwrap()] {
                fs::write(&body, &bytes).unwrap();
                fails_at(&body, || boolean(dir, "second"));
                assert_eq!(fs::read(&body).unwrap(), bytes);
                assert_eq!(fs::read(&case).unwrap(), original);
            }
        });
    }

    #[test]
    fn an_interrupted_write_leaves_the_last_complete_file_or_no_file() {
        scratch("interrupted", |dir| {
            let body = dir.join("input.bodies.json.gz");
            let case = dir.join("case.json");
            let previous = br#"{"from_pin_test":["previous"]}"#;
            fs::write(&case, previous).unwrap();
            for path in [&body, &case] {
                let error = publish(path, |out| {
                    out.write_all(b"partial")?;
                    Err(io::Error::other("interrupted"))
                })
                .unwrap_err();
                assert_eq!(error.to_string(), "interrupted");
            }
            assert!(!body.exists());
            assert_eq!(fs::read(case).unwrap(), previous);
            assert_eq!(fs::read_dir(dir).unwrap().count(), 1);
            publish(&body, |out| out.write_all(b"complete")).unwrap();
            assert_eq!(fs::read(body).unwrap(), b"complete");
        });
    }

    #[test]
    fn a_failed_rename_leaves_the_destination_and_removes_the_temporary_file() {
        scratch("rename", |dir| {
            let occupied = dir.join("case.json");
            fs::create_dir(&occupied).unwrap();
            let result = publish(&occupied, |out| out.write_all(b"{}"));
            assert!(result.is_err());
            assert!(occupied.is_dir());
            assert_eq!(fs::read_dir(dir).unwrap().count(), 1);
        });
    }

    #[test]
    fn disabled_capture_does_no_work_and_an_unsupported_call_must_be_logged() {
        capture(None, || unreachable!(), "blend", || unreachable!());
        scratch("skip", |dir| {
            let skip = || {
                capture(
                    Some(dir),
                    || "test".into(),
                    "blend",
                    || Err("corners open".into()),
                )
            };
            let log = dir.join("skipped.tsv");
            fs::write(&log, "previous\tblend\tsetbacks\n").unwrap();
            skip();
            assert_eq!(
                fs::read_to_string(&log).unwrap(),
                "previous\tblend\tsetbacks\ntest\tblend\tcorners open\n"
            );
            fs::remove_file(&log).unwrap();
            fs::create_dir(&log).unwrap();
            fails_at(&log, skip);
        });
    }
}
