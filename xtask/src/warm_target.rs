// Written for solidcorex. Apache-2.0.
//! Let cargo reuse a `target/` directory that a CI disk carries from main (TB5, 12-04).
//!
//! `cargo xtask warm-target prepare --target DIR [--writer]` and `... seal --target DIR`.
//!
//! A fresh checkout gives every file the checkout's time, and cargo rebuilds a crate whose source
//! is newer than what it built, so every workspace crate would build again whatever the disk holds.
//! `prepare` keeps, in `DIR/.warm-index`, `git ls-files -s` of the tree the disk was built from (mode,
//! blob id and path of every tracked file). It sets every tracked file and directory to an old time
//! and then every file whose blob differs from that index, or that the index lacks, to now. Cargo then
//! rebuilds exactly the crates whose files changed (an `include_str!` file, a build script's input and
//! a source alike: cargo's own file lists decide which crate reads which), and what depends on them.
//! A deleted or renamed file gives its nearest directory that still exists the new time.
//!
//! Anything wrong with the disk is a clean build, never a failure: no index, an index that does not
//! read, a different toolchain or profile (`DIR/.warm-env`), a disk over 85% full for the writer. The
//! directory is then emptied (all but the first case) and nothing is touched.
//!
//! Cargo keeps a crate's artefacts apart by the crate's version, so the disk still holds those of older
//! versions, built from older files, while the index speaks for the last version only. `DIR/.warm-version`
//! keeps that version: a tree of another one has every file marked and builds every crate again.
//!
//! Only main writes the disk. A writer (`--writer`) cannot know before the build whether it finishes:
//! it writes the new index at once and lists the files it marked in `DIR/.warm-pending`; `seal`, run
//! only when the build passed, clears the list. Files still pending are marked again by the next run,
//! so a crate a failed build left half done is rebuilt whatever its file looks like then.

// File times are what this tool sets: the wall clock is its input, not a nondeterminism.
#![allow(clippy::disallowed_types)]

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, SystemTime};

const INDEX: &str = ".warm-index";
const PENDING: &str = ".warm-pending";
const ENV: &str = ".warm-env";
const VERSION: &str = ".warm-version";
/// 2001-09-09: older than any artefact a runner can have built.
const OLD: u64 = 1_000_000_000;
/// The share of the disk a writer may fill before it starts again from nothing.
const FULL: f64 = 0.85;

/// `cargo xtask warm-target ...`.
pub fn run(root: &Path, args: &[String]) -> Result<String, String> {
    let usage = || {
        "usage: cargo xtask warm-target <prepare --target DIR [--writer] | seal --target DIR>"
            .to_string()
    };
    let (cmd, rest) = args.split_first().ok_or_else(usage)?;
    let mut target = None;
    let mut writer = false;
    let mut it = rest.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--target" => target = it.next().map(PathBuf::from),
            "--writer" => writer = true,
            _ => return Err(usage()),
        }
    }
    let target = target.ok_or_else(usage)?;
    match cmd.as_str() {
        "prepare" => prepare(root, &target, writer),
        "seal" => {
            fs::write(target.join(PENDING), "").map_err(|e| format!("warm-target: seal: {e}"))?;
            Ok("warm-target: sealed".to_string())
        }
        _ => Err(usage()),
    }
}

/// `{path: "mode blob"}` from `git ls-files -s -z` output.
fn entries(raw: &str) -> BTreeMap<String, String> {
    let mut out = BTreeMap::new();
    for rec in raw.split('\0').filter(|r| !r.is_empty()) {
        if let Some((meta, path)) = rec.split_once('\t') {
            let mut w = meta.split(' ');
            if let (Some(mode), Some(blob)) = (w.next(), w.next()) {
                out.insert(path.to_string(), format!("{mode} {blob}"));
            }
        }
    }
    out
}

/// The index text as written: one `mode blob<TAB>path` line a file.
fn write_index(e: &BTreeMap<String, String>) -> String {
    let mut s = String::new();
    for (p, v) in e {
        let _ = writeln!(s, "{v}\t{p}");
    }
    s
}

/// The index text read back, or `None` when it does not read (empty, or a line of another shape).
fn read_index(text: &str) -> Option<BTreeMap<String, String>> {
    let mut out = BTreeMap::new();
    for l in text.lines() {
        let (v, p) = l.split_once('\t')?;
        if v.split(' ').count() != 2 {
            return None;
        }
        out.insert(p.to_string(), v.to_string());
    }
    (!out.is_empty()).then_some(out)
}

/// What the build depends on besides the files: the toolchain and every profile or flag variable.
fn env_stamp(root: &Path) -> String {
    let mut s = String::new();
    for (prog, arg) in [("rustc", "-vV"), ("cargo", "--version")] {
        let out = Command::new(prog).arg(arg).current_dir(root).output();
        s.push_str(&out.map_or(String::new(), |o| {
            String::from_utf8_lossy(&o.stdout).into_owned()
        }));
    }
    let mut vars: Vec<String> = std::env::vars()
        .filter(|(k, _)| {
            k.starts_with("CARGO_PROFILE_") || k == "RUSTFLAGS" || k == "CARGO_ENCODED_RUSTFLAGS"
        })
        .map(|(k, v)| format!("{k}={v}"))
        .collect();
    vars.sort();
    s.push_str(&vars.join("\n"));
    s
}

/// The version every crate of the workspace has (or the one package's), empty when there is none.
fn version_of(manifest: &str) -> String {
    let mut inside = false;
    for l in manifest.lines().map(str::trim) {
        if l.starts_with('[') {
            inside = l == "[workspace.package]" || l == "[package]";
        } else if let Some(v) = l.strip_prefix("version").filter(|_| inside) {
            let v = v.trim_start().strip_prefix('=').unwrap_or("").trim();
            if let Some(v) = v.strip_prefix('"').and_then(|v| v.split('"').next()) {
                return v.to_string();
            }
        }
    }
    String::new()
}

/// The files to mark changed and the paths gone, given the tree now and the tree the disk was built
/// from (and the files a failed writer left pending).
fn plan(
    now: &BTreeMap<String, String>,
    old: &BTreeMap<String, String>,
    pending: &BTreeSet<String>,
) -> (BTreeSet<String>, BTreeSet<String>) {
    let mut changed: BTreeSet<String> = now
        .iter()
        .filter(|(p, e)| old.get(*p) != Some(*e))
        .map(|(p, _)| p.clone())
        .collect();
    changed.extend(pending.iter().filter(|p| now.contains_key(*p)).cloned());
    let gone = old
        .keys()
        .chain(pending.iter())
        .filter(|p| !now.contains_key(*p))
        .cloned()
        .collect();
    (changed, gone)
}

fn set_time(path: &Path, t: SystemTime) {
    // A symbolic link is left as it is: cargo reads what it points at, which is tracked itself.
    if fs::symlink_metadata(path).is_ok_and(|m| !m.file_type().is_symlink())
        && let Ok(f) = fs::File::open(path)
    {
        let _ = f.set_modified(t);
    }
}

/// The old time, a second a file.
fn long_ago() -> SystemTime {
    SystemTime::UNIX_EPOCH + Duration::from_secs(OLD)
}

/// The disk's use, 0 to 1, from `df`; 0 when it cannot be read.
fn used_share(dir: &Path) -> f64 {
    let Ok(out) = Command::new("df").args(["-Pk"]).arg(dir).output() else {
        return 0.0;
    };
    let text = String::from_utf8_lossy(&out.stdout).into_owned();
    let cols: Vec<&str> = text
        .lines()
        .nth(1)
        .unwrap_or("")
        .split_whitespace()
        .collect();
    match (cols.get(2), cols.get(1)) {
        (Some(used), Some(total)) => match (used.parse::<f64>(), total.parse::<f64>()) {
            (Ok(u), Ok(t)) if t > 0.0 => u / t,
            _ => 0.0,
        },
        _ => 0.0,
    }
}

fn empty_dir(dir: &Path) {
    for e in fs::read_dir(dir).into_iter().flatten().flatten() {
        let p = e.path();
        if e.file_name() == "lost+found" {
            continue;
        }
        let _ = if p.is_dir() {
            fs::remove_dir_all(&p)
        } else {
            fs::remove_file(&p)
        };
    }
}

fn git_out(root: &Path, args: &[&str]) -> Result<String, String> {
    let out = Command::new("git")
        .args(args)
        .current_dir(root)
        .output()
        .map_err(|e| format!("git: {e}"))?;
    if !out.status.success() {
        return Err(format!(
            "git {}: {}",
            args.join(" "),
            String::from_utf8_lossy(&out.stderr)
        ));
    }
    Ok(String::from_utf8_lossy(&out.stdout).into_owned())
}

fn prepare(root: &Path, target: &Path, writer: bool) -> Result<String, String> {
    fs::create_dir_all(target).map_err(|e| format!("warm-target: {}: {e}", target.display()))?;
    let stamp = env_stamp(root);
    let mut why = None;
    if fs::read_to_string(target.join(ENV)).is_ok_and(|s| s != stamp) {
        why = Some("a different toolchain or profile");
    } else if writer && used_share(target) > FULL {
        why = Some("a disk over 85% full");
    }
    if let Some(w) = why {
        empty_dir(target);
        println!("warm-target: {w}: the disk is emptied for a clean build");
    }
    let version = version_of(&fs::read_to_string(root.join("Cargo.toml")).unwrap_or_default());
    let raw = git_out(root, &["ls-files", "-s", "-z"])?;
    let now = entries(&raw);
    let old = fs::read_to_string(target.join(INDEX))
        .ok()
        .and_then(|t| read_index(&t));
    let pending: BTreeSet<String> = fs::read_to_string(target.join(PENDING))
        .unwrap_or_default()
        .lines()
        .filter(|l| !l.is_empty())
        .map(str::to_string)
        .collect();
    let Some(old) = old else {
        if target.join(INDEX).exists() {
            empty_dir(target);
        }
        if writer {
            fs::write(target.join(INDEX), write_index(&now))
                .map_err(|e| format!("warm-target: {e}"))?;
            fs::write(target.join(ENV), &stamp).map_err(|e| format!("warm-target: {e}"))?;
            fs::write(target.join(VERSION), &version).map_err(|e| format!("warm-target: {e}"))?;
            fs::write(
                target.join(PENDING),
                now.keys().fold(String::new(), |s, p| s + p + "\n"),
            )
            .map_err(|e| format!("warm-target: {e}"))?;
        }
        return Ok("warm-target: no usable index: clean build".to_string());
    };
    let (mut changed, gone) = plan(&now, &old, &pending);
    if !fs::read_to_string(target.join(VERSION)).is_ok_and(|v| v == version) {
        println!("warm-target: the disk is of another version: every crate builds again");
        changed.extend(now.keys().cloned());
    }
    let mut dirs = BTreeSet::new();
    for p in now.keys() {
        set_time(&root.join(p), long_ago());
        let mut d = Path::new(p).parent();
        while let Some(x) = d.filter(|x| !x.as_os_str().is_empty()) {
            if !dirs.insert(x.to_path_buf()) {
                break;
            }
            d = x.parent();
        }
    }
    for d in &dirs {
        set_time(&root.join(d), long_ago());
    }
    set_time(root, long_ago());
    // build scripts that stamp the commit watch the git log, which a new checkout always rewrites
    if let Ok(g) = git_out(root, &["rev-parse", "--git-dir"]) {
        set_time(&root.join(g.trim()).join("logs").join("HEAD"), long_ago());
    }
    // to the nanosecond: an artefact built a moment ago must still be older than the file
    let t = SystemTime::now();
    for p in &changed {
        set_time(&root.join(p), t);
    }
    for p in &gone {
        let mut d = Path::new(p).parent();
        while let Some(x) = d.filter(|x| !root.join(x).is_dir()) {
            d = x.parent();
        }
        set_time(&root.join(d.unwrap_or_else(|| Path::new(""))), t);
    }
    if writer {
        let mut marked = changed.clone();
        marked.extend(gone.iter().cloned());
        fs::write(
            target.join(PENDING),
            marked.iter().fold(String::new(), |s, p| s + p + "\n"),
        )
        .map_err(|e| format!("warm-target: {e}"))?;
        fs::write(target.join(INDEX), write_index(&now))
            .map_err(|e| format!("warm-target: {e}"))?;
        fs::write(target.join(ENV), &stamp).map_err(|e| format!("warm-target: {e}"))?;
        fs::write(target.join(VERSION), &version).map_err(|e| format!("warm-target: {e}"))?;
    }
    for p in changed.iter().take(30) {
        println!("  changed: {p}");
    }
    for p in gone.iter().take(30) {
        println!("  gone: {p}");
    }
    Ok(format!(
        "warm-target: {} file(s) changed and {} gone since the tree on the disk",
        changed.len(),
        gone.len()
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn s(v: &[(&str, &str)]) -> BTreeMap<String, String> {
        v.iter()
            .map(|(p, e)| ((*p).to_string(), (*e).to_string()))
            .collect()
    }

    #[test]
    fn a_changed_added_or_gone_file_is_marked_and_a_failed_writers_files_again() {
        let old = s(&[("a", "100644 1"), ("b", "100644 2"), ("c", "100644 3")]);
        let now = s(&[("a", "100644 1"), ("b", "100755 2"), ("d", "100644 4")]);
        let (changed, gone) = plan(&now, &old, &BTreeSet::new());
        assert_eq!(changed.iter().cloned().collect::<Vec<_>>(), ["b", "d"]);
        assert_eq!(gone.iter().cloned().collect::<Vec<_>>(), ["c"]);
        let pending = BTreeSet::from(["a".to_string(), "z".to_string()]);
        let (changed, gone) = plan(&now, &old, &pending);
        assert!(changed.contains("a"));
        assert!(gone.contains("z"));
    }

    #[test]
    fn an_index_that_does_not_read_is_none() {
        let e = s(&[("a b", "100644 1")]);
        assert_eq!(read_index(&write_index(&e)), Some(e));
        assert_eq!(read_index(""), None);
        assert_eq!(read_index("garbage"), None);
        assert_eq!(read_index("100644\tx"), None);
    }

    #[test]
    fn the_version_is_the_workspaces_or_the_packages() {
        let ws = "[workspace]\nmembers = []\n[workspace.package]\nedition = \"2024\"\nversion = \"0.6.0\"\n";
        assert_eq!(version_of(ws), "0.6.0");
        assert_eq!(
            version_of("[package]\nname = \"a\"\nversion=\"1.2.3\" # x\n"),
            "1.2.3"
        );
        assert_eq!(version_of("[dependencies]\nversion = \"9\"\n"), "");
    }

    /// The whole cycle on a small crate with real git and cargo: what the disk holds is reused, and
    /// an `include_str!` file, a build script's input and a deleted file each count as changed.
    #[test]
    fn a_small_crate_is_rebuilt_exactly_when_a_file_it_reads_changed() {
        let dir = std::env::temp_dir().join(format!("xtask-warm-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        let target = dir.join("target");
        let w = |p: &str, text: &str| {
            let f = dir.join(p);
            fs::create_dir_all(f.parent().unwrap()).unwrap();
            fs::write(f, text).unwrap();
        };
        fs::create_dir_all(&dir).unwrap();
        w(
            "Cargo.toml",
            "[package]\nname = \"wt\"\nversion = \"0.1.0\"\nedition = \"2021\"\nbuild = \"build.rs\"\n[workspace]\n",
        );
        w(
            "build.rs",
            "fn main() {\n    println!(\"cargo:rerun-if-changed=input.txt\");\n    let t = std::fs::read_to_string(\"input.txt\").unwrap();\n    println!(\"cargo:rustc-env=BAKED={}\", t.trim());\n}\n",
        );
        w(
            "src/lib.rs",
            "pub fn data() -> &'static str {\n    include_str!(\"../data.txt\")\n}\npub const BAKED: &str = env!(\"BAKED\");\n",
        );
        w(
            "tests/fresh.rs",
            "#[test]\nfn reads_what_is_on_disk() {\n    assert_eq!(wt::data().trim(), std::fs::read_to_string(\"data.txt\").unwrap().trim());\n    assert_eq!(wt::BAKED, std::fs::read_to_string(\"input.txt\").unwrap().trim());\n}\n",
        );
        w("tests/gone.rs", "#[test]\nfn goes() {}\n");
        w("data.txt", "one\n");
        w("input.txt", "alpha\n");
        let git = |args: &[&str]| {
            let st = Command::new("git")
                .args(args)
                .current_dir(&dir)
                .status()
                .unwrap();
            assert!(st.success(), "git {args:?}");
        };
        git(&["init", "-q"]);
        git(&["config", "user.email", "t@example.com"]);
        git(&["config", "user.name", "t"]);
        git(&["add", "-A"]);
        git(&["commit", "-qm", "one"]);
        let cargo = |what: &[&str]| -> String {
            let out = Command::new(std::env::var("CARGO").unwrap_or_else(|_| "cargo".into()))
                .args(what)
                .env("CARGO_TARGET_DIR", &target)
                .env("CARGO_INCREMENTAL", "0")
                .env("CARGO_TERM_COLOR", "never")
                .env_remove("RUSTC_WRAPPER")
                .current_dir(&dir)
                .output()
                .unwrap();
            let text = String::from_utf8_lossy(&out.stderr).into_owned()
                + &String::from_utf8_lossy(&out.stdout);
            assert!(out.status.success(), "cargo {what:?}: {text}");
            text
        };
        // a fresh checkout gives every tracked file the time of the checkout
        let checkout = || {
            let t = SystemTime::now() + Duration::from_secs(5);
            for p in git_out(&dir, &["ls-files"]).unwrap().lines() {
                set_time(&dir.join(p), t);
            }
        };
        let prep = |writer: bool| prepare(&dir, &target, writer).unwrap();

        // run 1: no index, a clean build, the writer records the tree and seals it
        prep(true);
        assert!(cargo(&["test", "--no-run"]).contains("Compiling wt"));
        run(
            &dir,
            &[
                "seal".into(),
                "--target".into(),
                target.to_string_lossy().into(),
            ],
        )
        .unwrap();
        // run 2: nothing changed, everything reused
        checkout();
        prep(false);
        let text = cargo(&["test", "--no-run"]);
        assert!(
            !text.contains("Compiling"),
            "an unchanged tree rebuilt: {text}"
        );
        // run 3: the `include_str!` file changed
        w("data.txt", "two\n");
        git(&["commit", "-qam", "data"]);
        checkout();
        let msg = prep(false);
        assert!(msg.contains("1 file(s) changed"), "{msg}");
        assert!(cargo(&["test"]).contains("test result: ok"));
        // run 4: the build script's input changed
        w("input.txt", "beta\n");
        git(&["commit", "-qam", "input"]);
        checkout();
        prep(false);
        assert!(cargo(&["test"]).contains("test result: ok"));
        // run 5: a deleted test file is reported and its directory marked, and its test is gone
        fs::remove_file(dir.join("tests/gone.rs")).unwrap();
        git(&["commit", "-qam", "gone"]);
        checkout();
        let msg = prep(false);
        assert!(msg.contains("1 gone"), "{msg}");
        let tests = fs::metadata(dir.join("tests")).unwrap().modified().unwrap();
        assert!(tests > SystemTime::UNIX_EPOCH + Duration::from_secs(OLD + 1000));
        assert!(!cargo(&["test"]).contains("goes"));
        // a branch of an older version whose file equals main's: the disk still holds that version built
        // from the file before, and it must not be taken for fresh
        let manifest = fs::read_to_string(dir.join("Cargo.toml")).unwrap();
        w("data.txt", "three\n");
        w("Cargo.toml", &manifest.replace("0.1.0", "0.2.0"));
        git(&["commit", "-qam", "release"]);
        checkout();
        prep(true);
        assert!(cargo(&["test"]).contains("test result: ok"));
        run(
            &dir,
            &[
                "seal".into(),
                "--target".into(),
                target.to_string_lossy().into(),
            ],
        )
        .unwrap();
        w("Cargo.toml", &manifest);
        git(&["commit", "-qam", "older version, same data"]);
        checkout();
        prep(false);
        assert!(cargo(&["test"]).contains("test result: ok"));
        // a different toolchain or profile, or an index that does not read: a clean build, no failure
        fs::write(target.join(ENV), "another toolchain").unwrap();
        checkout();
        assert!(prep(false).contains("no usable index"));
        assert!(!target.join("debug").exists());
        assert!(cargo(&["test"]).contains("test result: ok"));
        fs::write(target.join(INDEX), "garbage").unwrap();
        checkout();
        assert!(prep(false).contains("no usable index"));
        assert!(cargo(&["test"]).contains("test result: ok"));
        let _ = fs::remove_dir_all(&dir);
    }
}
