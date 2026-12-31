// Written for solidcorex. Apache-2.0.
//! What the manifests of the crates that may go to crates.io say, kept by a program because
//! there are many of them: `cargo xtask publish-manifests` writes it, and `lint` fails where a
//! manifest says something else (a new dependency without its version, a new crate).
//!
//! - `[workspace.package]` says `publish = false`, and so does every crate under `crates/` that
//!   [`PUBLISHED`] does not name.
//! - Each named crate says `publish = ["crates-io"]` and holds copies of the root's `LICENSE` and
//!   `NOTICE`, so that its package has them.
//! - Each has the workspace's version. All of them are published together, and each requires the
//!   others at exactly that version.
//! - A development dependency has no version: cargo leaves it out of the package. The packages
//!   leave out `tests/`, `examples/` and `benches/` ([`INCLUDE`]). The unit tests under
//!   `src/` are in them, but many need the test kit: all tests run in this repository.
//! - Only scx's own libraries are published: nothing that serves tests, benchmarks, the case lab or
//!   the comparison with the pinned solidcore, and no published crate depends on such a one.
//!
//! The text of a manifest is checked against what the program writes, and then what cargo makes of
//! every workspace member ([`external::Package::publishing`]), so no spelling gets past.
//!
//! `cargo xtask release VERSION` prepares a release commit: the version, the manifests and every
//! lock file. It commits and publishes nothing. When it fails, it leaves every file as it was.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::io::ErrorKind;
use std::path::{Path, PathBuf};
use std::process::Command;

use super::{Role, external, layer_roles, read, strip_comment};

/// The crates released together, at the workspace's version: what SolidCraft builds with, and
/// everything that needs. Not `scx-import-sc`: it reads solidcore's saved bodies, which is
/// SolidCraft's concern, and moves there. Nor `scx-epoch`: a released version names its sources by
/// itself, and SolidCraft keys its cache by its lock file.
const PUBLISHED: [&str; 49] = [
    "scx-base",
    "scx-fmath",
    "scx-cadir-model",
    "scx-num",
    "scx-profile",
    "scx-nurbs",
    "scx-p21",
    "scx-algo",
    "scx-interchange",
    "scx-nurbs-surface",
    "scx-curve",
    "scx-surface",
    "scx-tess-model",
    "scx-forms-model",
    "scx-planar",
    "scx-sketch",
    "scx-teeth",
    "scx-dxf",
    "scx-forms",
    "scx-ssi",
    "scx-brep",
    "scx-record",
    "scx-mass",
    "scx-tess",
    "scx-bodyq",
    "scx-forms-clearance",
    "scx-check",
    "scx-stitch",
    "scx-boolean",
    "scx-hlr",
    "scx-make",
    "scx-deform",
    "scx-repair",
    "scx-local",
    "scx-mesh",
    "scx-taper",
    "scx-blend",
    "scx-offset",
    "scx-step",
    "scx-iges",
    "scx-frames",
    "scx-sheetmetal",
    "scx-cadir",
    "scx-prismatic",
    "scx-threads",
    "scx-surfacing",
    "scx-paths",
    "scx-weld",
    "scx-drawing",
];

/// The files of the root each package holds a copy of.
const LICENCES: [&str; 2] = ["LICENSE", "NOTICE"];

const PUBLISH: &str = "publish = [\"crates-io\"]";
const REPOSITORY: &str = "repository = \"https://github.com/tangency-labs/scx\"";
const INCLUDE: &str = "include = [\"/src\", \"/README.md\", \"/LICENSE\", \"/NOTICE\"]";

/// The value of `key = "..."` in `table`.
fn string_in(manifest: &str, table: &str, key: &str) -> Option<String> {
    let mut here = false;
    for line in manifest.lines().map(|l| strip_comment(l).trim()) {
        if line.starts_with('[') {
            here = line == table;
        } else if here
            && let Some((k, v)) = line.split_once('=')
            && k.trim() == key
        {
            return Some(v.trim().trim_matches('"').to_owned());
        }
    }
    None
}

/// The workspace's version.
fn version(root: &Path) -> Result<String, String> {
    string_in(
        &read(&root.join("Cargo.toml"))?,
        "[workspace.package]",
        "version",
    )
    .ok_or_else(|| "Cargo.toml: `[workspace.package]` has no version".to_owned())
}

/// Each published crate at `version`.
fn all_at(version: &str) -> BTreeMap<String, String> {
    PUBLISHED
        .map(|name| (name.to_owned(), version.to_owned()))
        .into()
}

/// The line of a dependency on the workspace crate `name`, at exactly `version`, right after its
/// path in place of any it had, or at none.
fn dependency_line(line: &str, name: &str, version: Option<&str>) -> Result<String, String> {
    let odd = || format!("not `{name} = {{ path = \"../{name}\" ... }}`: {line}");
    let path = format!("path = \"../{name}\"");
    let (before, after) = line.split_once(&path).ok_or_else(odd)?;
    let after = match after.strip_prefix(", version = \"") {
        Some(rest) => rest.split_once('"').ok_or_else(odd)?.1,
        None => after,
    };
    if strip_comment(before).contains("version") || strip_comment(after).contains("version =") {
        return Err(odd());
    }
    let version = version.map_or_else(String::new, |v| format!(", version = \"={v}\""));
    Ok(format!("{before}{path}{version}{after}"))
}

/// `text`, the manifest of a published crate, as it has to be.
fn rewritten(text: &str, versions: &BTreeMap<String, String>) -> Result<String, String> {
    let mut table = String::new();
    let mut out = String::new();
    let mut said = false;
    for line in text.lines() {
        let bare = strip_comment(line).trim();
        if bare.starts_with('[') {
            bare.clone_into(&mut table);
            if bare.contains("dependencies.scx-") {
                return Err(format!("write {bare} as a line of its dependency table"));
            }
        }
        let key = bare.split_once('=').map_or("", |(k, _)| k.trim());
        if table == "[package]" {
            match key {
                "publish" | "publish.workspace" => {
                    said = true;
                    let _ = writeln!(out, "{PUBLISH}\n{REPOSITORY}\n{INCLUDE}");
                    continue;
                }
                "repository" | "include" | "exclude" => continue,
                "version" => return Err("it must take the workspace's version".to_owned()),
                _ => {}
            }
        }
        if table.ends_with("dependencies]") && key.starts_with("scx-") {
            let version = if table.contains("dev-dependencies") {
                None
            } else {
                Some(versions.get(key).ok_or_else(|| {
                    format!("it depends on {key}, which is not published (xtask/src/publish.rs)")
                })?)
            };
            out.push_str(&dependency_line(line, key, version.map(String::as_str))?);
            out.push('\n');
            continue;
        }
        out.push_str(line);
        out.push('\n');
    }
    if !said {
        return Err("`[package]` does not say `publish`".to_owned());
    }
    Ok(out)
}

/// What a manifest says of `publish` in `table`, without spaces.
fn says(manifest: &str, table: &str) -> Vec<String> {
    let mut here = false;
    let mut out = Vec::new();
    for line in manifest.lines().map(|l| strip_comment(l).trim()) {
        if line.starts_with('[') {
            here = line == table;
        } else if here && line.starts_with("publish") {
            out.push(line.split_whitespace().collect());
        }
    }
    out
}

/// `lint`'s check: see the notes at the top.
pub(crate) fn check(root: &Path) -> Result<String, String> {
    let mut bad = String::new();
    if says(&read(&root.join("Cargo.toml"))?, "[workspace.package]") != ["publish=false"] {
        bad.push_str("Cargo.toml: `[workspace.package]` does not say `publish = false`\n");
    }
    let versions = all_at(&version(root)?);
    let packages = external::packages(root)?;
    for package in &packages {
        for e in package.publishing(&versions) {
            let _ = writeln!(bad, "{}: {e}", package.name());
        }
    }
    let members: Vec<_> = packages.iter().map(|p| PathBuf::from(p.dir())).collect();
    bad.push_str(&not_private(root, &members)?);
    let mut found = 0_usize;
    let dirs = fs::read_dir(root.join("crates")).map_err(|e| format!("crates: {e}"))?;
    for dir in dirs {
        let dir = dir.map_err(|e| format!("crates: {e}"))?.path();
        let manifest = dir.join("Cargo.toml");
        if !manifest.is_file() {
            continue;
        }
        let name = dir
            .file_name()
            .map_or_default(|n| n.to_string_lossy().into_owned());
        let text = read(&manifest)?;
        if !PUBLISHED.contains(&name.as_str()) {
            continue;
        }
        found += 1;
        match rewritten(&text, &versions) {
            Ok(right) if right == text => {}
            Ok(_) => {
                let _ = writeln!(
                    bad,
                    "crates/{name}/Cargo.toml: run `cargo xtask publish-manifests`"
                );
            }
            Err(e) => {
                let _ = writeln!(bad, "crates/{name}/Cargo.toml: {e}");
            }
        }
        for file in LICENCES {
            if read(&dir.join(file))? != read(&root.join(file))? {
                let _ = writeln!(bad, "crates/{name}/{file} is not the root's");
            }
        }
    }
    if found != PUBLISHED.len() {
        let _ = writeln!(
            bad,
            "xtask/src/publish.rs names a crate that is not in crates/"
        );
    }
    // Only scx's own libraries: nothing for tests, benchmarks, the case lab or the pin.
    let layers = layer_roles(root)?;
    for name in PUBLISHED {
        let role = layers.roles.iter().find(|(n, _)| *n == name).map(|r| r.1);
        if !matches!(role, Some(Role::Library(_))) {
            let _ = writeln!(
                bad,
                "{name} is not a library in layers.txt: it can't be published"
            );
        }
    }
    if bad.is_empty() {
        Ok(format!("published crates: {found} as they should be"))
    } else {
        Err(format!("published crates:\n{bad}"))
    }
}

/// A file and what it has to hold.
type Edit = (PathBuf, Vec<u8>);

/// What differs in the manifests and the licence copies from what they have to be at `version`.
fn edits(root: &Path, version: &str) -> Result<Vec<Edit>, String> {
    let versions = all_at(version);
    let mut out = Vec::new();
    for name in PUBLISHED {
        let dir = root.join("crates").join(name);
        let manifest = dir.join("Cargo.toml");
        let right = rewritten(&read(&manifest)?, &versions)
            .map_err(|e| format!("crates/{name}/Cargo.toml: {e}"))?;
        out.push((manifest, right.into_bytes()));
        for file in LICENCES {
            out.push((dir.join(file), read(&root.join(file))?.into_bytes()));
        }
    }
    let mut changed = Vec::new();
    for (path, right) in out {
        if present(&path)?.as_ref() != Some(&right) {
            changed.push((path, right));
        }
    }
    Ok(changed)
}

/// What `file` holds; `None` where there is no such file.
fn present(file: &Path) -> Result<Option<Vec<u8>>, String> {
    match fs::read(file) {
        Ok(bytes) => Ok(Some(bytes)),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(None),
        Err(e) => Err(format!("{}: {e}", file.display())),
    }
}

/// Writes `edits` and says how many of them are manifests.
fn put(edits: &[Edit]) -> Result<String, String> {
    for (path, right) in edits {
        fs::write(path, right).map_err(|e| format!("{}: {e}", path.display()))?;
    }
    let manifests = edits.iter().filter(|(p, _)| p.ends_with("Cargo.toml"));
    Ok(format!(
        "publish-manifests: {} manifests changed",
        manifests.count()
    ))
}

/// Runs `change`. When it fails, each of `files` is put back as it was before, with whatever was
/// edited in it by hand, and one that was not there is removed again.
fn or_put_back(
    files: &[PathBuf],
    change: impl FnOnce() -> Result<String, String>,
) -> Result<String, String> {
    let mut before = Vec::new();
    for file in files {
        before.push((file, present(file)?));
    }
    change().map_err(|mut why| {
        for (file, was) in before {
            if present(file).is_ok_and(|now| now == was) {
                continue;
            }
            let back = match was {
                Some(bytes) => fs::write(file, bytes),
                None => fs::remove_file(file),
            };
            if let Err(e) = back {
                let _ = write!(why, "\n{} could not be put back: {e}", file.display());
            }
        }
        why
    })
}

/// `publish-manifests`: writes the manifests and the licence copies.
pub(crate) fn write(root: &Path) -> Result<String, String> {
    let edits = edits(root, &version(root)?)?;
    let files: Vec<_> = edits.iter().map(|(p, _)| p.clone()).collect();
    or_put_back(&files, || put(&edits))
}

/// The text of a lock file with the entry of each crate in `targets` at the version given there.
/// Nothing else changes: an entry with a source is not this checkout's crate.
fn relocked(lock: &str, targets: &BTreeMap<String, String>) -> String {
    let entry = |entry: &str| {
        let value = |key: &str| {
            entry.lines().find_map(|l| {
                l.strip_prefix(key)?
                    .strip_prefix(" = \"")?
                    .strip_suffix('"')
            })
        };
        match (value("name").and_then(|n| targets.get(n)), value("version")) {
            (Some(to), Some(from)) if value("source").is_none() => entry.replacen(
                &format!("\nversion = \"{from}\""),
                &format!("\nversion = \"{to}\""),
                1,
            ),
            _ => entry.to_owned(),
        }
    };
    let entries: Vec<String> = lock.split("\n\n").map(entry).collect();
    entries.join("\n\n")
}

/// `text` with the version in `table` set to `to`.
fn with_version(text: &str, table: &str, to: &str) -> Result<String, String> {
    let mut here = false;
    let mut set = false;
    let mut out = String::new();
    for line in text.lines() {
        let bare = strip_comment(line).trim();
        if bare.starts_with('[') {
            here = bare == table;
        }
        if here
            && !set
            && bare
                .split_once('=')
                .is_some_and(|(k, _)| k.trim() == "version")
        {
            let _ = writeln!(out, "version = \"{to}\"");
            set = true;
        } else {
            let _ = writeln!(out, "{line}");
        }
    }
    if set {
        Ok(out)
    } else {
        Err(format!("`{table}` has no version"))
    }
}

/// The files called `name` under `crates/` and `prototypes/`, at any depth. Build directories,
/// hidden ones and links are left out.
fn below(root: &Path, name: &str) -> Result<Vec<PathBuf>, String> {
    let mut out = Vec::new();
    let mut open = vec![root.join("crates"), root.join("prototypes")];
    while let Some(dir) = open.pop() {
        let odd = |e: std::io::Error| format!("{}: {e}", dir.display());
        for entry in fs::read_dir(&dir).map_err(odd)? {
            let entry = entry.map_err(odd)?;
            let this = entry.file_name();
            // `file_type` does not follow a link
            let kind = entry.file_type().map_err(odd)?;
            if kind.is_file() && this == name {
                out.push(entry.path());
            } else if kind.is_dir() && this != "target" && !this.to_string_lossy().starts_with('.')
            {
                open.push(entry.path());
            }
        }
    }
    out.sort();
    Ok(out)
}

/// What is wrong with the manifests that are not of `members`, the directories of the workspace's
/// packages as cargo gives them: workspaces of their own, which cargo does not list. None of them
/// may be published.
fn not_private(root: &Path, members: &[PathBuf]) -> Result<String, String> {
    let real = |p: &Path| fs::canonicalize(p).map_err(|e| format!("{}: {e}", p.display()));
    let members: Vec<_> = members.iter().map(|m| real(m)).collect::<Result<_, _>>()?;
    let mut bad = String::new();
    for manifest in below(root, "Cargo.toml")? {
        let dir = real(manifest.parent().unwrap_or(root))?;
        if !members.contains(&dir) && says(&read(&manifest)?, "[package]") != ["publish=false"] {
            let _ = writeln!(
                bad,
                "{}: does not say `publish = false`",
                manifest.display()
            );
        }
    }
    Ok(bad)
}

/// Every lock file of the repository. Those below the root's are of workspaces of their own, which
/// take this one's crates by path.
fn locks(root: &Path) -> Result<Vec<PathBuf>, String> {
    let mut out = vec![root.join("Cargo.lock")];
    out.extend(below(root, "Cargo.lock")?);
    Ok(out)
}

/// Whether cargo takes the lock file beside `manifest` as it is.
fn locked(manifest: &Path) -> Result<(), String> {
    let out = Command::new("cargo")
        .args(["metadata", "--locked", "--format-version", "1"])
        .arg("--manifest-path")
        .arg(manifest)
        .output()
        .map_err(|e| format!("cargo: {e}"))?;
    if out.status.success() {
        Ok(())
    } else {
        Err(String::from_utf8_lossy(&out.stderr).into_owned())
    }
}

/// The three numbers of a version like `0.2.0`.
fn numbers(version: &str) -> Result<[u32; 3], String> {
    let number = |n: &str| {
        let plain = n.bytes().all(|b| b.is_ascii_digit()) && (n == "0" || !n.starts_with('0'));
        n.parse().ok().filter(|_| plain)
    };
    let all: Option<Vec<u32>> = version.split('.').map(number).collect();
    all.and_then(|v| v.try_into().ok())
        .ok_or_else(|| format!("{version} is not a version like 0.2.0"))
}

/// `release VERSION`: see the notes at the top.
pub(crate) fn release(root: &Path, args: &[String]) -> Result<String, String> {
    let [version] = args else {
        return Err("usage: cargo xtask release <version>".to_owned());
    };
    let (path, table) = (root.join("Cargo.toml"), "[workspace.package]");
    let text = read(&path)?;
    let old = string_in(&text, table, "version").ok_or("Cargo.toml: no version")?;
    // The same version again is for the first release, whose version the workspace has already.
    if numbers(version)? < numbers(&old)? {
        return Err(format!("{version} is below the present version, {old}"));
    }
    // What a manifest can be refused for is found here, before anything is written.
    let edits = edits(root, version)?;
    let text = with_version(&text, table, version)?;
    let locks = locks(root)?;
    let mut files = locks.clone();
    files.push(path.clone());
    files.extend(edits.iter().map(|(p, _)| p.clone()));
    or_put_back(&files, || {
        // Nothing is printed in here: a print that fails panics, and then nothing is put back.
        let manifests = put(&edits)?;
        put(&[(path, text.into_bytes())])?;
        Ok(format!("{manifests}\n{}", relock(root, version, &locks)?))
    })
}

/// The rest of `release`, once the manifests are written: the lock files, and whether cargo takes
/// them.
fn relock(root: &Path, version: &str, locks: &[PathBuf]) -> Result<String, String> {
    // Each member and its version now. Their entries move in every lock file, also in those that
    // cargo can't check here.
    let targets: BTreeMap<_, _> = external::packages(root)?
        .iter()
        .map(|p| (p.name().to_owned(), p.version().to_owned()))
        .collect();
    let pinned = root.join(".scx-pin").exists();
    let mut unchecked = String::new();
    for lock in locks {
        let text = relocked(&read(lock)?, &targets);
        fs::write(lock, text).map_err(|e| format!("{}: {e}", lock.display()))?;
    }
    for lock in locks {
        let manifest = lock.with_file_name("Cargo.toml");
        // What links the pin can't be read without it. The root only names the link, to keep it out.
        let own = lock.parent() != Some(root);
        if own && !pinned && read(&manifest)?.contains(".scx-pin") {
            let _ = writeln!(unchecked, "  {}", lock.display());
            continue;
        }
        locked(&manifest).map_err(|e| format!("{}: {e}", lock.display()))?;
    }
    if unchecked.is_empty() {
        Ok(format!(
            "release {version}: ready. Commit this, and publish that commit once it is on main."
        ))
    } else {
        Ok(format!(
            "release {version}: written, but NOT VERIFIED for these lock files, which need the pin \
             (`cargo xtask link-pin`, then this again):\n{unchecked}"
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn versions() -> BTreeMap<String, String> {
        [("scx-num", "0.2.0"), ("scx-cadir-model", "0.2.0")]
            .map(|(n, r)| (n.to_owned(), r.to_owned()))
            .into()
    }

    #[test]
    fn a_manifest_is_rewritten_once() {
        let text = "[package]\nname = \"scx-algo\"\nversion.workspace = true\npublish.workspace = true\n\n\
            [dependencies]\n# why\nscx-num = { path = \"../scx-num\", features = [\"x\"] }\n\
            scx-cadir-model = { path = \"../scx-cadir-model\", version = \"0.0.9\" } # note\n\n\
            [dev-dependencies]\nscx-testkit = { path = \"../scx-testkit\" }\n\
            scx-num = { path = \"../scx-num\", version = \"=0.1.0\" }\n";
        let once = rewritten(text, &versions()).unwrap();
        assert_eq!(
            once,
            format!(
                "[package]\nname = \"scx-algo\"\nversion.workspace = true\n{PUBLISH}\n{REPOSITORY}\n{INCLUDE}\n\n\
                [dependencies]\n# why\nscx-num = {{ path = \"../scx-num\", version = \"=0.2.0\", features = [\"x\"] }}\n\
                scx-cadir-model = {{ path = \"../scx-cadir-model\", version = \"=0.2.0\" }} # note\n\n\
                [dev-dependencies]\nscx-testkit = {{ path = \"../scx-testkit\" }}\n\
                scx-num = {{ path = \"../scx-num\" }}\n"
            )
        );
        assert_eq!(rewritten(&once, &versions()).unwrap(), once);
    }

    #[test]
    fn a_lock_moves_each_member_to_its_own_version() {
        let entry = |n: &str, v: &str, rest: &str| {
            format!("[[package]]\nname = \"{n}\"\nversion = \"{v}\"\n{rest}")
        };
        let registry = "source = \"registry+https://github.com/rust-lang/crates.io-index\"\n";
        // The lock of a workspace of its own, `scx-lab`, beside this one.
        let lock = |kernel: &str, model: &str| {
            [
                "# made by cargo\nversion = 4\n".to_owned(),
                entry("other", "0.1.0", registry),
                entry("scx-cadir-model", model, ""),
                entry("scx-lab", "0.1.0", "dependencies = [\n \"scx-num\",\n]\n"),
                entry("scx-num", "0.0.9", registry),
                entry("scx-num", kernel, ""),
            ]
            .join("\n")
        };
        let targets = [("scx-num", "0.1.3"), ("scx-cadir-model", "0.2.0")]
            .map(|(n, v)| (n.to_owned(), v.to_owned()))
            .into();
        let right = lock("0.1.3", "0.2.0");
        // from wherever each of them was, and only once
        assert_eq!(relocked(&lock("0.1.0", "0.1.0"), &targets), right);
        assert_eq!(relocked(&lock("0.1.3", "0.1.1"), &targets), right);
        assert_eq!(relocked(&right, &targets), right);
    }

    #[test]
    fn a_version_is_set_in_its_table() {
        let text = "[package]\nversion = \"0.1.0\" # why\n[dependencies]\nversion = \"1\"\n";
        assert_eq!(
            with_version(text, "[package]", "0.1.1").unwrap(),
            "[package]\nversion = \"0.1.1\"\n[dependencies]\nversion = \"1\"\n"
        );
        assert!(with_version(text, "[workspace.package]", "0.1.1").is_err());
    }

    #[test]
    fn a_workspace_of_its_own_is_private_at_any_depth() {
        let root = std::env::temp_dir().join(format!("xtask-apart-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        let member = root.join("crates/scx-num");
        let nested = root.join("crates/scx-pin-record/capture");
        for dir in [
            &member,
            &nested,
            &nested.join("target"),
            &root.join("prototypes"),
        ] {
            fs::create_dir_all(dir).unwrap();
        }
        let write = |dir: &Path, publish: &str, header: &str| {
            let text = format!("[package]\nname = \"x\"\n{publish}\n{header}\n");
            fs::write(dir.join("Cargo.toml"), text).unwrap();
        };
        write(&member, "publish = [\"crates-io\"]", "");
        write(nested.parent().unwrap(), "publish = false", "[workspace]");
        write(&nested.join("target"), "", "[workspace]");
        let members = [member];
        // cargo takes the header with spaces too
        for header in ["[workspace]", "[ workspace ]", ""] {
            for (publish, right) in [
                ("publish = false", true),
                ("publish = true", false),
                ("", false),
            ] {
                write(&nested, publish, header);
                let bad = not_private(&root, &members).unwrap();
                assert_eq!(bad.is_empty(), right, "{header} {publish}: {bad}");
            }
        }
        write(&nested, "publish = false", "[ workspace ]");
        for dir in [&root, &nested, &nested.join("target")] {
            fs::write(dir.join("Cargo.lock"), "").unwrap();
        }
        assert_eq!(
            locks(&root).unwrap(),
            [root.join("Cargo.lock"), nested.join("Cargo.lock")]
        );
        fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn versions_are_three_plain_numbers_in_order() {
        assert_eq!(numbers("0.10.2"), Ok([0, 10, 2]));
        assert!(numbers("0.10.0") > numbers("0.9.9"));
        for bad in ["0.1", "0.1.0.0", "0.1.x", "0.+1.0", "0.01.0", "", "0..1"] {
            assert!(numbers(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn what_cannot_be_published_is_refused() {
        let head = "[package]\nname = \"scx-algo\"\npublish.workspace = true\n";
        let unpublished = format!("{head}[dependencies]\nscx-qif = {{ path = \"../scx-qif\" }}\n");
        let e = rewritten(&unpublished, &versions()).unwrap_err();
        assert!(e.contains("scx-qif, which is not published"), "{e}");
        let odd = format!(
            "{head}[dependencies]\nscx-num = {{ version = \"1\", path = \"../scx-num\" }}\n"
        );
        assert!(rewritten(&odd, &versions()).is_err());
        assert!(rewritten("[package]\n", &versions()).is_err());
        let table = format!("{head}[dependencies.scx-num]\npath = \"../scx-num\"\n");
        assert!(rewritten(&table, &versions()).is_err());
        let own = format!("{head}version = \"0.3.0\"\n");
        assert!(rewritten(&own, &versions()).is_err());
    }

    #[test]
    fn what_a_manifest_says_of_being_published_is_read_from_its_table() {
        let of = |text: &str| says(text, "[package]");
        assert_eq!(
            of("[package]\npublish = false # never\n"),
            ["publish=false"]
        );
        assert_eq!(
            of("[package]\npublish.workspace = true\n[lints]\npublish = false\n"),
            ["publish.workspace=true"]
        );
        assert_eq!(
            of("[package]\npublish = [\"crates-io\"]\n"),
            ["publish=[\"crates-io\"]"]
        );
        assert!(of("[package]\n# publish = false\n").is_empty());
    }

    /// A small workspace with every published crate at 0.2.0, and `scx-fuzz`, a workspace of its
    /// own that takes `scx-num` by path.
    fn small(name: &str) -> PathBuf {
        let root = std::env::temp_dir().join(format!("xtask-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        let package = |name: &str, more: &str| {
            let dir = root.join("crates").join(name);
            fs::create_dir_all(dir.join("src")).unwrap();
            fs::write(dir.join("src/lib.rs"), "").unwrap();
            fs::write(
                dir.join("Cargo.toml"),
                format!("[package]\nname = \"{name}\"\n{more}"),
            )
            .unwrap();
        };
        let mut members = String::new();
        for name in PUBLISHED {
            let needs = match name {
                "scx-num" => "",
                "scx-drawing" => {
                    "scx-num = { path = \"../scx-num\" }\nscx-planar = { path = \"../scx-planar\" }\n"
                }
                _ => "scx-num = { path = \"../scx-num\" }\n",
            };
            let more =
                format!("version.workspace = true\npublish = false\n\n[dependencies]\n{needs}");
            package(name, &more);
            let _ = write!(members, "\"crates/{name}\", ");
        }
        package(
            "scx-fuzz",
            "version = \"0.0.0\"\npublish = false\n\n[workspace]\n\n[dependencies]\n\
             scx-num = { path = \"../scx-num\" }\n",
        );
        fs::create_dir_all(root.join("prototypes")).unwrap();
        fs::write(
            root.join("Cargo.toml"),
            format!(
                "[workspace]\nresolver = \"3\"\nmembers = [{members}]\nexclude = [\"crates/scx-fuzz\"]\n\n\
                 [workspace.package]\nversion = \"0.2.0\"\npublish = false\n"
            ),
        )
        .unwrap();
        for file in LICENCES {
            fs::write(root.join(file), file).unwrap();
        }
        write_manifests(&root);
        for dir in [root.clone(), root.join("crates/scx-fuzz")] {
            let made = Command::new("cargo")
                .args(["generate-lockfile", "--offline"])
                .current_dir(dir)
                .status();
            assert!(made.unwrap().success());
        }
        root
    }

    fn write_manifests(root: &Path) {
        assert_eq!(
            write(root).unwrap(),
            "publish-manifests: 49 manifests changed"
        );
    }

    /// Every file of the small workspace.
    fn files(root: &Path) -> BTreeMap<PathBuf, Vec<u8>> {
        let mut out = BTreeMap::new();
        let mut open = vec![root.to_path_buf()];
        while let Some(dir) = open.pop() {
            for entry in fs::read_dir(dir).unwrap() {
                let path = entry.unwrap().path();
                if path.is_dir() {
                    open.push(path);
                } else {
                    out.insert(path.clone(), fs::read(path).unwrap());
                }
            }
        }
        out
    }

    fn replace(file: &Path, from: &str, to: &str) {
        let text = read(file).unwrap();
        assert_eq!(text.matches(from).count(), 1, "{from}");
        fs::write(file, text.replace(from, to)).unwrap();
    }

    /// `release VERSION` is refused for `why` and leaves every file as it is, and cargo still takes
    /// both workspaces.
    fn refused(root: &Path, version: &str, why: &str) {
        let before = files(root);
        let e = release(root, &[version.to_owned()]).unwrap_err();
        assert!(e.contains(why), "{e}");
        assert!(!e.contains("could not be put back"), "{e}");
        let after = files(root);
        let changed: Vec<_> = before
            .keys()
            .chain(after.keys())
            .filter(|p| before.get(*p) != after.get(*p))
            .collect();
        assert!(changed.is_empty(), "{changed:?}");
        locked(&root.join("Cargo.toml")).unwrap();
        locked(&root.join("crates/scx-fuzz/Cargo.toml")).unwrap();
    }

    #[test]
    fn a_refused_release_leaves_the_checkout_as_it_was() {
        let root = small("refused");
        // The last manifest, spelled in an order it is not written in: found before any is written.
        let drawing = root.join("crates/scx-drawing/Cargo.toml");
        let (right, odd) = (
            "path = \"../scx-planar\", version = \"=0.2.0\"",
            "version = \"=0.2.0\", path = \"../scx-planar\"",
        );
        replace(&drawing, right, odd);
        refused(&root, "0.3.0", "scx-drawing");
        replace(&drawing, odd, right);
        // A workspace of its own that wants one version: only cargo finds it, after all is written.
        let fuzz = root.join("crates/scx-fuzz/Cargo.toml");
        replace(
            &fuzz,
            "path = \"../scx-num\"",
            "path = \"../scx-num\", version = \"=0.2.0\"",
        );
        // what was edited by hand stays so, and a licence copy that was missing is missing again
        fs::write(root.join("crates/scx-num/LICENSE"), "edited").unwrap();
        fs::remove_file(root.join("crates/scx-num/NOTICE")).unwrap();
        refused(&root, "0.3.0", "scx-fuzz");
        fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn a_release_moves_every_manifest_and_lock() {
        let root = small("moved");
        let to = |v: &str| release(&root, &[v.to_owned()]).unwrap();
        assert!(to("0.3.0").contains("ready"));
        let moved = files(&root);
        for lock in locks(&root).unwrap() {
            assert!(!read(&lock).unwrap().contains("0.2.0"), "{lock:?}");
        }
        assert!(to("0.3.0").contains("ready"));
        assert!(
            files(&root) == moved,
            "the same version again changes a file"
        );
        // What needs the pin is written and named, and that is no failure.
        let fuzz = root.join("crates/scx-fuzz/Cargo.toml");
        replace(&fuzz, "[workspace]", "[workspace] # ../../.scx-pin");
        assert!(to("0.3.1").contains("NOT VERIFIED"));
        assert!(
            read(&root.join("crates/scx-fuzz/Cargo.lock"))
                .unwrap()
                .contains("0.3.1")
        );
        fs::remove_dir_all(&root).unwrap();
    }
}
