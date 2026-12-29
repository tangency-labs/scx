// Written for solidcorex. Apache-2.0.
//! The outside-crate guard of `cargo xtask layers` (PF8565): `layers.txt` `[external]` binds
//! each crate from outside the workspace to the libraries approved to use it, and to one
//! dependency kind, version requirement and set of features; `[external-locked]` names every
//! outside crate, at its locked version, that the libraries' normal and build dependencies
//! pull in. What a review answers before a line is added: docs/01-architecture.md §1.6.
//!
//! The manifests are read by cargo itself (`cargo metadata --no-deps`, which needs neither the
//! network nor any crate's source), so an inherited, renamed or target-specific dependency
//! arrives here as the crate it is. The crates pulled in are read from `Cargo.lock` as it stands,
//! in the one layout cargo writes: a line, version or reference this does not know is an error,
//! never skipped. A direct dependency's locked version is held to its requirement here; that the
//! lock is current in every other way is `cargo metadata --locked`'s to say (CI's lint job).
//!
//! What is reviewed is this workspace's resolution. It holds what any member turns on, for every
//! platform, so a crate that only a test tool's features add to a library's dependency is asked for
//! too. It binds no application that links the libraries: that one has its own lock, and may turn
//! on more features of the same crates.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::Path;
use std::process::Command;

use super::json::{self, Value};
use super::{Kind, Layers, Manifest, PINNED, Role, read};

/// How cargo writes crates.io as a dependency's source, in metadata and in `Cargo.lock`.
const CRATES_IO: &str = "registry+https://github.com/rust-lang/crates.io-index";

/// The fields of an `[external]` line, as its errors quote them.
const FORM: &str = "`NAME: version REQ; normal|dev|build; default features|no default features; \
                    features A, B|no features; used by CRATE, CRATE`";

/// One `[external]` line: an outside crate and the one use of it that was reviewed.
#[derive(Debug, PartialEq, Eq)]
pub struct Approved {
    pub name: String,
    /// The version requirement, as [`requirement`] writes it.
    req: String,
    pub kind: Kind,
    default_features: bool,
    features: BTreeSet<String>,
    pub users: Vec<String>,
}

impl Approved {
    pub fn parse(line: &str) -> Result<Approved, String> {
        let bad = || format!("layers.txt [external]: `{line}` is not {FORM}");
        let (name, rest) = line.split_once(':').ok_or_else(bad)?;
        let fields: Vec<&str> = rest.split(';').map(str::trim).collect();
        let [version, kind, defaults, features, users] = fields.as_slice() else {
            return Err(bad());
        };
        let list =
            |s: &str| -> Vec<String> { s.split(',').map(|x| x.trim().to_string()).collect() };
        let approved = Approved {
            name: name.trim().to_string(),
            req: requirement(version.strip_prefix("version ").ok_or_else(bad)?),
            kind: match *kind {
                "normal" => Kind::Normal,
                "dev" => Kind::Dev,
                "build" => Kind::Build,
                _ => return Err(bad()),
            },
            default_features: match *defaults {
                "default features" => true,
                "no default features" => false,
                _ => return Err(bad()),
            },
            features: match *features {
                "no features" => BTreeSet::new(),
                f => list(f.strip_prefix("features ").ok_or_else(bad)?)
                    .into_iter()
                    .collect(),
            },
            users: list(users.strip_prefix("used by ").ok_or_else(bad)?),
        };
        let blank = |s: &String| s.is_empty() || s.contains(char::is_whitespace);
        if blank(&approved.name)
            || !is_readable(&approved.req)
            || approved.features.iter().any(blank)
            || approved.users.iter().any(blank)
        {
            return Err(bad());
        }
        Ok(approved)
    }

    fn is_for(&self, dep: &str, user: &str) -> bool {
        self.name == dep && self.users.iter().any(|u| u == user)
    }
}

/// Whether some `[external]` line lets `user` name `dep`, in whatever form ([`check`] holds the
/// use to the line's form).
pub fn approves(external: &[Approved], dep: &str, user: &str) -> bool {
    external.iter().any(|a| a.is_for(dep, user))
}

/// An `[external-locked]` line, `NAME VERSION`.
pub fn parse_locked(line: &str) -> Result<(String, String), String> {
    match line.split_whitespace().collect::<Vec<_>>().as_slice() {
        [name, version] => Ok(((*name).to_string(), (*version).to_string())),
        _ => Err(format!(
            "layers.txt [external-locked]: `{line}` is not `NAME VERSION`"
        )),
    }
}

/// A plain version, `1.2.3` or the start of one, as numbers.
fn numbers(version: &str) -> Option<Vec<u64>> {
    let parts: Option<Vec<u64>> = version.split('.').map(|n| n.parse().ok()).collect();
    parts.filter(|p| p.len() <= 3)
}

/// The two forms of requirement an approval may have, `^1.2` (written `1.2`) and `=1.2.3`: the
/// ones [`meets`] can hold the lock to.
fn is_readable(req: &str) -> bool {
    match (req.strip_prefix('^'), req.strip_prefix('=')) {
        (Some(v), _) => numbers(v).is_some(),
        (_, Some(v)) => numbers(v).is_some_and(|n| n.len() == 3),
        _ => false,
    }
}

/// Whether the locked `version` meets `req`; no for a requirement or version it cannot read.
fn meets(version: &str, req: &str) -> bool {
    let version = version.split('+').next().unwrap_or_default();
    if let Some(exact) = req.strip_prefix('=') {
        return is_readable(req) && exact == version;
    }
    let (Some(have), Some(want)) = (numbers(version), req.strip_prefix('^').and_then(numbers))
    else {
        return false;
    };
    // The first number that is not 0, or the last one given, and all before it stay as they are.
    let fixed = want.iter().position(|n| *n != 0).unwrap_or(want.len() - 1) + 1;
    have.len() == 3 && have.iter().take(fixed).eq(want.iter().take(fixed)) && have >= want
}

/// A version requirement as cargo's metadata writes it: a bare `1.2` is `^1.2`.
fn requirement(req: &str) -> String {
    req.split(',')
        .map(|part| {
            let part: String = part.split_whitespace().collect();
            if part.starts_with(|c: char| c.is_ascii_digit()) && !part.contains('*') {
                format!("^{part}")
            } else {
                part
            }
        })
        .collect::<Vec<_>>()
        .join(", ")
}

/// Where cargo takes a dependency from.
#[derive(Debug, PartialEq, Eq)]
enum Source {
    CratesIo,
    /// A directory.
    Path(String),
    /// A git repository or another registry, as cargo writes it.
    Other(String),
}

#[derive(Debug)]
struct Dep {
    /// The crate's own name, whatever the manifest calls it.
    name: String,
    /// What the manifest calls it: the name its `[features]` use.
    key: String,
    kind: Kind,
    req: String,
    default_features: bool,
    features: BTreeSet<String>,
    source: Source,
}

/// A workspace member as cargo reads its manifest.
#[derive(Debug)]
pub struct Package {
    name: String,
    version: String,
    /// The directory of its manifest.
    dir: String,
    deps: Vec<Dep>,
    /// What its own `[features]` turn on, every entry of every feature.
    turns_on: Vec<String>,
    publish: Option<String>,
}

impl Package {
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The directory of its manifest.
    pub fn dir(&self) -> &str {
        &self.dir
    }

    pub fn version(&self) -> &str {
        &self.version
    }

    /// What is wrong with it as cargo would publish it. `published` holds each crate that may be
    /// published and its version. One of them goes to crates.io alone, and requires the others at
    /// exactly their versions, by their own names; any other member goes nowhere.
    pub fn publishing(&self, published: &BTreeMap<String, String>) -> Vec<String> {
        let mut bad = Vec::new();
        let Some(version) = published.get(&self.name) else {
            if self.publish.as_deref() != Some("false") {
                bad.push(
                    "cargo would publish it, and xtask/src/publish.rs does not name it".into(),
                );
            }
            return bad;
        };
        if self.publish.as_deref() != Some("[\"crates-io\"]") {
            bad.push("it is not published to crates.io alone".into());
        }
        if self.version != *version {
            bad.push(format!("its version is {}, not {version}", self.version));
        }
        if !Path::new(&self.dir).ends_with(Path::new("crates").join(&self.name)) {
            bad.push(format!(
                "it is at {}, not at crates/{}",
                self.dir, self.name
            ));
        }
        for d in &self.deps {
            let here = matches!(d.source, Source::Path(_)) || published.contains_key(&d.name);
            if d.kind == Kind::Dev || !here {
                continue;
            }
            match published.get(&d.name) {
                None => bad.push(format!("it depends on {}, which is not published", d.name)),
                Some(v) if d.req != format!("={v}") || d.key != d.name => bad.push(format!(
                    "it takes {} as `{}` at `{}`, not by its name at `={v}`",
                    d.name, d.key, d.req
                )),
                Some(_) => {}
            }
        }
        bad
    }

    /// What the layer order is checked on.
    pub fn manifest(&self) -> Manifest {
        Manifest {
            name: Some(self.name.clone()),
            deps: self.deps.iter().map(|d| (d.name.clone(), d.kind)).collect(),
            publish: self.publish.clone(),
        }
    }
}

/// The members of the workspace at `root`, read by cargo without network or crate sources.
pub fn packages(root: &Path) -> Result<Vec<Package>, String> {
    let cargo = std::env::var("CARGO").unwrap_or_else(|_| "cargo".to_string());
    let args = [
        "metadata",
        "--no-deps",
        "--offline",
        "--format-version",
        "1",
    ];
    let out = Command::new(cargo)
        .args(args)
        .current_dir(root)
        .output()
        .map_err(|e| format!("cargo metadata: {e}"))?;
    if !out.status.success() {
        return Err(format!(
            "cargo metadata: {}",
            String::from_utf8_lossy(&out.stderr).trim()
        ));
    }
    parse_metadata(&String::from_utf8_lossy(&out.stdout))
}

fn text(v: &Value, key: &str) -> Result<String, String> {
    match v.get(key) {
        Some(Value::Str(s)) => Ok(s.clone()),
        _ => Err(format!("cargo metadata: no text `{key}`")),
    }
}

fn array<'a>(v: &'a Value, key: &str) -> Result<&'a [Value], String> {
    match v.get(key) {
        Some(Value::Arr(a)) => Ok(a),
        _ => Err(format!("cargo metadata: no list `{key}`")),
    }
}

fn strings<C: FromIterator<String>>(v: &Value, key: &str) -> Result<C, String> {
    let texts = array(v, key)?.iter().map(|v| match v {
        Value::Str(s) => Ok(s.clone()),
        _ => Err(format!("cargo metadata: `{key}` holds more than texts")),
    });
    texts.collect()
}

fn parse_metadata(json: &str) -> Result<Vec<Package>, String> {
    let meta = json::parse(json)?;
    let mut out = Vec::new();
    for p in array(&meta, "packages")? {
        let manifest = text(p, "manifest_path")?;
        let mut deps = Vec::new();
        for d in array(p, "dependencies")? {
            let name = text(d, "name")?;
            deps.push(Dep {
                key: text(d, "rename").unwrap_or_else(|_| name.clone()),
                name,
                kind: match d.get("kind") {
                    Some(Value::Null) => Kind::Normal,
                    Some(Value::Str(k)) if k == "dev" => Kind::Dev,
                    Some(Value::Str(k)) if k == "build" => Kind::Build,
                    k => return Err(format!("cargo metadata: dependency kind {k:?}")),
                },
                req: requirement(&text(d, "req")?),
                default_features: match d.get("uses_default_features") {
                    Some(Value::Bool(b)) => *b,
                    _ => return Err("cargo metadata: no `uses_default_features`".to_string()),
                },
                features: strings(d, "features")?,
                source: match (text(d, "source"), text(d, "path")) {
                    (Ok(s), _) if s == CRATES_IO => Source::CratesIo,
                    (Ok(s), _) => Source::Other(s),
                    (Err(_), Ok(path)) => Source::Path(path),
                    (Err(e), Err(_)) => return Err(e),
                },
            });
        }
        let Some(table @ Value::Obj(features)) = p.get("features") else {
            return Err("cargo metadata: no `features`".to_string());
        };
        let mut turns_on: Vec<String> = Vec::new();
        for (feature, _) in features {
            turns_on.extend(strings::<Vec<String>>(table, feature)?);
        }
        out.push(Package {
            name: text(p, "name")?,
            version: text(p, "version")?,
            dir: Path::new(&manifest)
                .parent()
                .map_or_default(|d| d.to_string_lossy().into_owned()),
            deps,
            turns_on,
            publish: match p.get("publish") {
                Some(Value::Arr(a)) if a.is_empty() => Some("false".to_string()),
                Some(v @ Value::Arr(_)) => Some(v.write()),
                _ => None,
            },
        });
    }
    Ok(out)
}

/// A `[[package]]` of `Cargo.lock`.
#[derive(Debug, Default)]
struct Locked {
    name: String,
    version: String,
    /// `None` for a crate taken from a directory.
    source: Option<String>,
    /// The packages it depends on, by their place in the lock.
    deps: Vec<usize>,
}

/// `Cargo.lock` in the one layout cargo writes (version 4: a key or a dependency to a line).
/// Anything else is an error, and so is a dependency that does not name exactly one package, so
/// no crate is lost between the file and the check.
fn parse_lock(lock: &str) -> Result<Vec<Locked>, String> {
    let mut out: Vec<Locked> = Vec::new();
    // Each package's dependencies as written: `NAME`, `NAME VERSION` or `NAME VERSION (SOURCE)`,
    // as much as it takes to tell the lock's packages apart.
    let mut written: Vec<Vec<String>> = Vec::new();
    let mut keys: Vec<&str> = Vec::new();
    let mut is_version_4 = false;
    let mut in_deps = false;
    for (i, line) in lock.lines().enumerate() {
        let unknown = || {
            format!(
                "Cargo.lock line {}: `{line}` is not as cargo writes a version 4 lock",
                i + 1
            )
        };
        let quoted = |v: &str| -> Result<String, String> {
            v.strip_prefix('"')
                .and_then(|v| v.strip_suffix('"'))
                .filter(|v| !v.is_empty() && !v.contains(['"', '\\']))
                .map(str::to_string)
                .ok_or_else(unknown)
        };
        if in_deps {
            if line == "]" {
                in_deps = false;
                continue;
            }
            let dep = line.strip_prefix(' ').and_then(|l| l.strip_suffix(','));
            let list = written.last_mut().ok_or_else(unknown)?;
            list.push(quoted(dep.ok_or_else(unknown)?)?);
            continue;
        }
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if line == "[[package]]" {
            out.push(Locked::default());
            written.push(Vec::new());
            keys.clear();
            continue;
        }
        let (key, value) = line.split_once(" = ").ok_or_else(unknown)?;
        if keys.contains(&key) {
            return Err(unknown());
        }
        keys.push(key);
        match (out.last_mut(), key) {
            (None, "version") if value == "4" => is_version_4 = true,
            (Some(p), "name") => p.name = quoted(value)?,
            (Some(p), "version") => p.version = quoted(value)?,
            (Some(p), "source") => p.source = Some(quoted(value)?),
            (Some(_), "checksum") => {}
            (Some(_), "dependencies") if value == "[" => in_deps = true,
            _ => return Err(unknown()),
        }
    }
    if !is_version_4 || in_deps {
        return Err("Cargo.lock is not a whole version 4 lock".to_string());
    }
    for (i, p) in out.iter().enumerate() {
        if p.name.is_empty() || p.version.is_empty() {
            return Err("Cargo.lock has a package without a name or version".to_string());
        }
        // Two directories with one crate name are never told apart: only one can be the member.
        let same = |q: &Locked| {
            q.name == p.name
                && q.source == p.source
                && (q.version == p.version || p.source.is_none())
        };
        if out.iter().take(i).any(same) {
            return Err(format!("Cargo.lock has {} {} twice", p.name, p.version));
        }
    }
    let mut resolved = Vec::new();
    for (p, deps) in out.iter().zip(&written) {
        let found: Result<Vec<usize>, String> = deps.iter().map(|d| meant(&out, p, d)).collect();
        resolved.push(found?);
    }
    for (p, deps) in out.iter_mut().zip(resolved) {
        p.deps = deps;
    }
    Ok(out)
}

/// The place in the lock of the one package that the dependency `dep` of `user` names.
fn meant(lock: &[Locked], user: &Locked, dep: &str) -> Result<usize, String> {
    let mut parts = dep.splitn(3, ' ');
    let (name, version, source) = (parts.next(), parts.next(), parts.next());
    let found: Vec<usize> = lock
        .iter()
        .enumerate()
        .filter(|(_, p)| {
            name == Some(&p.name)
                && version.is_none_or(|v| v == p.version)
                && source.is_none_or(|s| p.source.as_ref().is_some_and(|q| s == format!("({q})")))
        })
        .map(|(i, _)| i)
        .collect();
    match found.as_slice() {
        [one] => Ok(*one),
        _ => Err(format!(
            "Cargo.lock: the dependency `{dep}` of {} {} names {} packages, not one",
            user.name,
            user.version,
            found.len()
        )),
    }
}

fn word(kind: Kind) -> &'static str {
    match kind {
        Kind::Normal => "normal",
        Kind::Dev => "dev",
        Kind::Build => "build",
    }
}

fn features_word(default_features: bool, features: &BTreeSet<String>) -> String {
    let list: Vec<&str> = features.iter().map(String::as_str).collect();
    let defaults = if default_features { "" } else { "no " };
    if list.is_empty() {
        format!("{defaults}default features; no features")
    } else {
        format!("{defaults}default features; features {}", list.join(", "))
    }
}

/// Every use of an outside crate that `layers.txt` does not approve, one per line (empty when
/// there is none). Which crate may name which is `check_layers`' part; this one holds each use to
/// the approved form and source, the list to the uses, and the lock file to the list.
pub fn check(root: &Path, layers: &Layers, packages: &[Package]) -> Result<String, String> {
    let lock = parse_lock(&read(&root.join("Cargo.lock"))?)?;
    let mut errors = check_uses(layers, packages);
    errors.push_str(&check_lock(layers, packages, &lock));
    Ok(errors)
}

fn check_uses(layers: &Layers, packages: &[Package]) -> String {
    let mut errors = String::new();
    let member = |name: &str| packages.iter().find(|p| p.name == name);
    for p in packages {
        let user = &p.name;
        for d in &p.deps {
            let dep = &d.name;
            // A crate is what its source says it is: a member's name from anywhere else is not
            // the member, and an outside crate is reviewed as crates.io has it.
            let from = match &d.source {
                Source::CratesIo => "crates.io",
                Source::Path(s) | Source::Other(s) => s,
            };
            if let Some(m) = member(dep) {
                if d.source != Source::Path(m.dir.clone()) {
                    let _ = writeln!(
                        errors,
                        "{user} takes {dep} from {from}, not from this workspace"
                    );
                }
                continue;
            }
            if PINNED.contains(&dep.as_str()) {
                continue;
            }
            if d.source != Source::CratesIo {
                let _ = writeln!(
                    errors,
                    "{user} takes {dep} from {from} (an outside crate comes from crates.io only)"
                );
            }
            let mut lines = layers.external.iter().filter(|a| a.is_for(dep, user));
            // Without a line for this crate `check_layers` has the answer.
            let Some(first) = lines.clone().next() else {
                continue;
            };
            let Some(a) = lines.find(|a| a.kind == d.kind) else {
                let _ = writeln!(
                    errors,
                    "{user} may not have {dep} as a {} dependency (layers.txt [external] \
                     approves it as a {} dependency)",
                    word(d.kind),
                    word(first.kind)
                );
                continue;
            };
            if d.req != a.req {
                let _ = writeln!(
                    errors,
                    "{user} asks for {dep} {} (layers.txt [external] approves version {})",
                    d.req, a.req
                );
            }
            if (d.default_features, &d.features) != (a.default_features, &a.features) {
                let _ = writeln!(
                    errors,
                    "{user} uses {dep} with {} (layers.txt [external] approves {})",
                    features_word(d.default_features, &d.features),
                    features_word(a.default_features, &a.features)
                );
            }
            // The crate's own features can turn on more of it: `gz = ["flate2/zlib-rs"]`.
            for on in &p.turns_on {
                let Some((key, feature)) = on.split_once('/') else {
                    continue;
                };
                if key.trim_end_matches('?') == d.key
                    && !a.features.contains(feature)
                    && !(feature == "default" && a.default_features)
                {
                    let _ = writeln!(
                        errors,
                        "{user}'s [features] turn on {on} (layers.txt [external] approves {})",
                        features_word(a.default_features, &a.features)
                    );
                }
            }
        }
    }
    for (i, a) in layers.external.iter().enumerate() {
        for user in &a.users {
            let role = layers.roles.iter().find(|(n, _)| n == user).map(|r| r.1);
            if !matches!(role, Some(Role::Library(_) | Role::Testkit)) {
                let _ = writeln!(
                    errors,
                    "layers.txt [external] lets {user} use {}: {user} is not a library or test kit",
                    a.name
                );
            } else if !member(user)
                .is_some_and(|p| p.deps.iter().any(|d| d.name == a.name && d.kind == a.kind))
            {
                let _ = writeln!(
                    errors,
                    "layers.txt [external] lets {user} use {} as a {} dependency, which it does \
                     not: a use is approved with the change that brings it",
                    a.name,
                    word(a.kind)
                );
            }
            let earlier = layers.external.iter().take(i);
            let twice = a.users.iter().filter(|u| *u == user).count() > 1;
            if twice
                || earlier
                    .into_iter()
                    .any(|b| b.kind == a.kind && b.is_for(&a.name, user))
            {
                let _ = writeln!(
                    errors,
                    "layers.txt [external] approves {} for {user} twice",
                    a.name
                );
            }
        }
    }
    errors
}

fn check_lock(layers: &Layers, packages: &[Package], lock: &[Locked]) -> String {
    let mut errors = String::new();
    let member = |name: &str| packages.iter().find(|p| p.name == name);
    // `[patch]` and `[replace]` change a source without touching a dependency line; only the
    // lock shows it.
    for p in lock {
        let known = match &p.source {
            Some(s) => s == CRATES_IO,
            None => member(&p.name).is_some(),
        };
        if !known {
            let _ = writeln!(
                errors,
                "Cargo.lock takes {} {} from {} (an outside crate comes from crates.io only)",
                p.name,
                p.version,
                p.source.as_deref().unwrap_or("a directory")
            );
        }
    }
    // What ships with a member: its normal and build dependencies, in and outside the workspace.
    let shipped = |p: &Package, inside: bool| -> Vec<String> {
        let deps = p.deps.iter().filter(|d| d.kind != Kind::Dev);
        let set: BTreeSet<&String> = deps
            .map(|d| &d.name)
            .filter(|n| member(n).is_some() == inside)
            .collect();
        set.into_iter().cloned().collect()
    };
    // Every outside crate the libraries pull in, and a library that brings it.
    let mut pulled: Vec<(&Locked, &str)> = Vec::new();
    for (name, role) in &layers.roles {
        let (Role::Library(_), Some(p)) = (role, member(name)) else {
            continue;
        };
        let own = shipped(p, false);
        let entry = lock.iter().find(|l| l.source.is_none() && l.name == *name);
        let at = |i: &usize| lock.get(*i);
        let listed: Vec<&Locked> =
            entry.map_or_else(Vec::new, |l| l.deps.iter().filter_map(at).collect());
        let mut open: Vec<&Locked> = Vec::new();
        let outside = p.deps.iter().filter(|d| d.kind != Kind::Dev);
        for d in outside.filter(|d| member(&d.name).is_none()) {
            let before = open.len();
            let is_it = |l: &&&Locked| l.name == d.name && meets(&l.version, &d.req);
            open.extend(listed.iter().filter(is_it));
            if open.len() == before {
                let _ = writeln!(
                    errors,
                    "Cargo.lock has no {} {} for {name}: it is out of date",
                    d.name, d.req
                );
            }
        }
        while let Some(l) = open.pop() {
            if !pulled.iter().any(|(q, _)| std::ptr::eq(*q, l)) {
                pulled.push((l, name));
                open.extend(l.deps.iter().filter_map(at));
            }
        }
        // Through another member, only what this library was itself approved for and names: one
        // that names no outside crate builds without any.
        let mut seen: Vec<String> = shipped(p, true);
        let mut next = 0;
        while let Some(via) = seen.get(next).cloned() {
            next += 1;
            let Some(m) = member(&via) else { continue };
            for dep in shipped(m, false).iter().filter(|d| !own.contains(d)) {
                let _ = writeln!(
                    errors,
                    "{name} may not depend on {via}, directly or through another crate: it brings \
                     {dep}, which {name} does not use itself"
                );
            }
            for more in shipped(m, true) {
                if !seen.contains(&more) {
                    seen.push(more);
                }
            }
        }
    }
    for (l, by) in &pulled {
        if !layers
            .locked
            .iter()
            .any(|(n, v)| *n == l.name && *v == l.version)
        {
            let _ = writeln!(
                errors,
                "{by} pulls in {} {}, which layers.txt [external-locked] does not list: review \
                 it first (docs/01-architecture.md §1.6)",
                l.name, l.version
            );
        }
    }
    for (i, (n, v)) in layers.locked.iter().enumerate() {
        if !pulled.iter().any(|(l, _)| l.name == *n && l.version == *v) {
            let _ = writeln!(
                errors,
                "layers.txt [external-locked] lists {n} {v}, which no library pulls in"
            );
        }
        if layers.locked.iter().take(i).any(|(m, w)| m == n && w == v) {
            let _ = writeln!(errors, "layers.txt [external-locked] lists {n} {v} twice");
        }
    }
    errors
}

#[cfg(test)]
mod tests {
    use super::super::{check_layers, parse_layers};
    use super::*;
    use std::fs;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicUsize, Ordering};

    /// The formats decision D140 is about, beside `scx-step`, as they would be approved.
    const LAYERS: &str = "scx-p21\nscx-step\nscx-prc\nscx-qif\nscx-3mf\nscx-top\n\
        [difftest]\nscx-difftest\n[difftest-external]\nflate2\n[external]\n\
        flate2: version 1.1; normal; no default features; features rust_backend; used by scx-prc, scx-3mf\n\
        quick-xml: version 0.41; normal; default features; no features; used by scx-qif, scx-3mf\n\
        [external-locked]\nadler2 2.0.1\nflate2 1.1.10\nmemchr 2.7.4\nminiz_oxide 0.8.9\nquick-xml 0.41.0\n";

    const FLATE2: &str =
        "flate2 = { version = \"1.1\", default-features = false, features = [\"rust_backend\"] }\n";
    const XML: &str = "quick-xml = \"0.41\"\n";

    /// A workspace on disk: each member's manifest after its `[package]`, and the lock's packages
    /// as (name and version, source, dependencies).
    #[derive(Clone)]
    struct Fixture {
        root: String,
        members: Vec<(&'static str, String)>,
        lock: Vec<(&'static str, Option<&'static str>, Vec<&'static str>)>,
        /// Texts of the lock file and what stands there instead.
        rewrite: Vec<(&'static str, &'static str)>,
    }

    impl Fixture {
        fn new() -> Fixture {
            let io = Some(CRATES_IO);
            Fixture {
                root: String::new(),
                rewrite: Vec::new(),
                members: vec![
                    ("scx-p21", String::new()),
                    (
                        "scx-step",
                        "[dependencies]\nscx-p21 = { path = \"../scx-p21\" }\n".to_string(),
                    ),
                    ("scx-prc", format!("[dependencies]\n{FLATE2}")),
                    ("scx-qif", format!("[dependencies]\n{XML}")),
                    ("scx-3mf", format!("[dependencies]\n{FLATE2}{XML}")),
                    ("scx-top", String::new()),
                    (
                        "scx-difftest",
                        "[dev-dependencies]\nflate2 = \"1.1\"\n".to_string(),
                    ),
                ],
                lock: vec![
                    ("adler2 2.0.1", io, vec![]),
                    ("flate2 1.1.10", io, vec!["miniz_oxide"]),
                    ("memchr 2.7.4", io, vec![]),
                    ("miniz_oxide 0.8.9", io, vec!["adler2"]),
                    ("quick-xml 0.41.0", io, vec!["memchr"]),
                    ("scx-p21 0.1.0", None, vec![]),
                    ("scx-step 0.1.0", None, vec!["scx-p21"]),
                    ("scx-prc 0.1.0", None, vec!["flate2"]),
                    ("scx-qif 0.1.0", None, vec!["quick-xml"]),
                    ("scx-3mf 0.1.0", None, vec!["flate2", "quick-xml"]),
                    ("scx-top 0.1.0", None, vec![]),
                    ("scx-difftest 0.1.0", None, vec!["flate2"]),
                ],
            }
        }

        /// This workspace with `member`'s dependencies written as `deps`, and locked as `locked`.
        fn with(mut self, member: &'static str, deps: &str, locked: &[&'static str]) -> Fixture {
            for (n, d) in &mut self.members {
                if *n == member {
                    *d = deps.to_string();
                }
            }
            for (n, _, d) in &mut self.lock {
                if n.strip_suffix(" 0.1.0") == Some(member) {
                    *d = locked.to_vec();
                }
            }
            self
        }

        /// What the layer order and the guard say of it under `layers`, read by cargo.
        fn errors(&self, layers: &str) -> String {
            static NEXT: AtomicUsize = AtomicUsize::new(0);
            let dir: PathBuf = std::env::temp_dir().join(format!(
                "xtask-external-{}-{}",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            let _ = fs::remove_dir_all(&dir);
            let names: Vec<String> = self
                .members
                .iter()
                .map(|(n, _)| format!("\"{n}\""))
                .collect();
            let mut lock = "version = 4\n".to_string();
            for (package, source, deps) in &self.lock {
                let (name, version) = package.split_once(' ').unwrap();
                let _ = write!(
                    lock,
                    "\n[[package]]\nname = \"{name}\"\nversion = \"{version}\"\n"
                );
                if let Some(s) = source {
                    let _ = writeln!(lock, "source = \"{s}\"");
                }
                if deps.is_empty() {
                    continue;
                }
                let _ = writeln!(lock, "dependencies = [");
                for d in deps {
                    let _ = writeln!(lock, " \"{d}\",");
                }
                let _ = writeln!(lock, "]");
            }
            for (from, to) in &self.rewrite {
                assert_eq!(lock.matches(from).count(), 1, "{from}");
                lock = lock.replace(from, to);
            }
            fs::create_dir_all(dir.join(".cargo")).unwrap();
            fs::write(
                dir.join(".cargo/config.toml"),
                "[registries.mirror]\nindex = \"https://example.com/index\"\n",
            )
            .unwrap();
            fs::write(dir.join("Cargo.lock"), lock).unwrap();
            fs::write(
                dir.join("Cargo.toml"),
                format!(
                    "[workspace]\nresolver = \"2\"\nmembers = [{}]\n{}",
                    names.join(", "),
                    self.root
                ),
            )
            .unwrap();
            for (name, deps) in &self.members {
                let at = dir.join(name);
                fs::create_dir_all(at.join("src")).unwrap();
                fs::write(at.join("src/lib.rs"), "").unwrap();
                fs::write(
                    at.join("Cargo.toml"),
                    format!("[package]\nname = \"{name}\"\nversion = \"0.1.0\"\n{deps}"),
                )
                .unwrap();
            }
            let layers = parse_layers(layers).unwrap();
            let packages = packages(&dir).unwrap();
            let manifests: Vec<Manifest> = packages.iter().map(Package::manifest).collect();
            let mut errors = check_layers(&layers, &manifests);
            errors.push_str(&check(&dir, &layers, &packages).unwrap_or_else(|e| e));
            fs::remove_dir_all(&dir).unwrap();
            errors
        }
    }

    /// What cargo would publish is judged by what cargo reads, however the manifest spells it.
    #[test]
    fn what_cargo_would_publish_is_held_to_the_list() {
        let judged = |package: &str, deps: &str| {
            let json = format!(
                "{{\"packages\":[{{\"manifest_path\":\"/w/crates/scx-top/Cargo.toml\",\
                 \"features\":{{}},\"dependencies\":[{deps}],{package}}}]}}"
            );
            let published = [("scx-top", "0.2.0"), ("scx-low", "0.2.0")]
                .map(|(n, v)| (n.to_owned(), v.to_owned()))
                .into();
            parse_metadata(&json).unwrap()[0]
                .publishing(&published)
                .join("; ")
        };
        let dep = |name: &str, req: &str, kind: &str, rename: &str| {
            format!(
                "{{\"name\":\"{name}\",\"req\":\"{req}\",\"kind\":{kind},\"rename\":{rename},\
                 \"uses_default_features\":true,\"features\":[],\"source\":null,\
                 \"path\":\"/w/crates/{name}\"}}"
            )
        };
        let top = "\"name\":\"scx-top\",\"version\":\"0.2.0\",\"publish\":[\"crates-io\"]";
        assert_eq!(judged(top, &dep("scx-low", "=0.2.0", "null", "null")), "");
        assert_eq!(judged(top, &dep("scx-kit", "*", "\"dev\"", "null")), "");
        for (d, want) in [
            (dep("scx-low", "^0.2.0", "null", "null"), "at `^0.2.0`"),
            (dep("scx-low", "*", "\"build\"", "null"), "at `*`"),
            (dep("scx-low", "=0.2.0", "null", "\"low\""), "as `low`"),
            (
                dep("scx-kit", "=0.2.0", "null", "null"),
                "scx-kit, which is not published",
            ),
        ] {
            let said = judged(top, &d);
            assert!(said.contains(want), "{want}: {said}");
        }
        // cargo writes null where a manifest says nothing: free to go anywhere
        for publish in ["null", "[\"crates-io\"]"] {
            let tool = format!("\"name\":\"xtask\",\"version\":\"0.2.0\",\"publish\":{publish}");
            assert!(judged(&tool, "").contains("does not name it"));
            let elsewhere = top.replace("[\"crates-io\"]", "null");
            assert!(judged(&elsewhere, "").contains("crates.io alone"));
        }
        assert_eq!(
            judged(
                "\"name\":\"xtask\",\"version\":\"0.2.0\",\"publish\":[]",
                ""
            ),
            ""
        );
        assert!(judged(&top.replace("0.2.0", "0.3.0"), "").contains("its version is 0.3.0"));
        assert!(judged(&top.replace("scx-top", "scx-low"), "").contains("not at crates/scx-low"));
    }

    /// Decision D140: flate2 and quick-xml may serve the PRC, QIF and 3MF crates, and no other;
    /// the difftest crate's own flate2 stays under its own section's rule.
    #[test]
    fn the_format_crates_may_use_what_scx_step_may_not() {
        assert_eq!(Fixture::new().errors(LAYERS), "");
        for (line, dep) in [(FLATE2, "flate2"), (XML, "quick-xml")] {
            for table in ["dependencies", "dev-dependencies", "build-dependencies"] {
                let e = Fixture::new()
                    .with("scx-step", &format!("[{table}]\n{line}"), &[dep])
                    .errors(LAYERS);
                let want = format!(
                    "scx-step may not depend on {dep} (layers.txt [external] approves it for other"
                );
                assert!(e.contains(&want), "{table}: {e}");
            }
        }
    }

    /// Each way a use can leave its approved form, one at a time, on the PRC crate.
    #[test]
    fn a_use_is_held_to_its_approved_form() {
        let cases = [
            (
                "[dependencies]\nzip = \"2\"\n",
                "scx-prc may not depend on zip (an external crate",
            ),
            (
                "[build-dependencies]\nflate2 = { version = \"1.1\", default-features = false, features = [\"rust_backend\"] }\n",
                "may not have flate2 as a build dependency (layers.txt [external] approves it as a normal",
            ),
            (
                "[dependencies]\nflate2 = { version = \"1\", default-features = false, features = [\"rust_backend\"] }\n",
                "asks for flate2 ^1 (layers.txt [external] approves version ^1.1)",
            ),
            (
                "[dependencies]\nflate2 = { version = \"1.1\", features = [\"rust_backend\"] }\n",
                "uses flate2 with default features; features rust_backend",
            ),
            (
                "[dependencies]\nflate2 = { version = \"1.1\", default-features = false, features = [\"zlib-rs\"] }\n",
                "uses flate2 with no default features; features zlib-rs",
            ),
            (
                "[dependencies]\nflate2 = { version = \"1.1\", default-features = false, features = [\"rust_backend\"] }\n[features]\nfast = [\"flate2/zlib-rs\"]\n",
                "[features] turn on flate2/zlib-rs",
            ),
            // The other names and places of a dependency.
            (
                "[dependencies]\nscx-p21 = { package = \"zip\", version = \"2\" }\n",
                "scx-prc may not depend on zip (an external crate",
            ),
            (
                "[target.'cfg(windows)'.dependencies]\nzip = \"2\"\n",
                "scx-prc may not depend on zip (an external crate",
            ),
            // The other sources.
            (
                "[dependencies]\nflate2 = { git = \"https://example.com/flate2\", default-features = false, features = [\"rust_backend\"] }\n",
                "takes flate2 from git+https://example.com/flate2",
            ),
            (
                "[dependencies]\nflate2 = { version = \"1.1\", registry = \"mirror\", default-features = false, features = [\"rust_backend\"] }\n",
                "takes flate2 from registry+https://example.com/index",
            ),
            (
                "[dependencies]\nscx-p21 = \"0.1\"\n",
                "scx-prc takes scx-p21 from crates.io, not from this workspace",
            ),
        ];
        for (deps, want) in cases {
            let e = Fixture::new()
                .with("scx-prc", deps, &["flate2"])
                .errors(LAYERS);
            assert!(e.contains(want), "{deps}\n{e}");
        }
    }

    /// `[workspace.dependencies]` is read through to the crate, renamed or not.
    #[test]
    fn an_inherited_use_is_the_crate_it_names() {
        let inherits = "[dependencies]\ndeflate.workspace = true\n";
        let mut f = Fixture::new().with("scx-prc", inherits, &["flate2"]);
        f.root = "[workspace.dependencies]\ndeflate = { package = \"flate2\", version = \"1.1\", default-features = false, features = [\"rust_backend\"] }\n".to_string();
        assert_eq!(f.errors(LAYERS), "");
        // Under the inherited name its features are still its features.
        let more = format!("{inherits}[features]\nfast = [\"deflate/zlib-rs\"]\n");
        let e = f.clone().with("scx-prc", &more, &["flate2"]).errors(LAYERS);
        assert!(e.contains("[features] turn on deflate/zlib-rs"), "{e}");
        f.root = f.root.replace("flate2", "zip");
        let e = f.errors(LAYERS);
        assert!(e.contains("scx-prc may not depend on zip"), "{e}");
    }

    /// A path to a crate outside the workspace is no approved source, whatever its name.
    #[test]
    fn a_directory_is_not_an_approved_source() {
        let away = std::env::temp_dir().join(format!("xtask-external-away-{}", std::process::id()));
        fs::create_dir_all(away.join("src")).unwrap();
        fs::write(away.join("src/lib.rs"), "").unwrap();
        fs::write(
            away.join("Cargo.toml"),
            "[package]\nname = \"flate2\"\nversion = \"1.1.10\"\n[features]\nrust_backend = []\n[workspace]\n",
        )
        .unwrap();
        let deps = format!(
            "[dependencies]\nflate2 = {{ version = \"1.1\", path = '{}', default-features = false, features = [\"rust_backend\"] }}\n",
            away.display()
        );
        let e = Fixture::new()
            .with("scx-prc", &deps, &["flate2"])
            .errors(LAYERS);
        fs::remove_dir_all(&away).unwrap();
        assert!(e.contains("scx-prc takes flate2 from "), "{e}");
        assert!(e.contains("comes from crates.io only"), "{e}");
    }

    /// What the libraries pull in is on the list at its locked version, and nothing else is.
    #[test]
    fn every_crate_pulled_in_is_reviewed() {
        let without = LAYERS.replace("adler2 2.0.1\n", "");
        let e = Fixture::new().errors(&without);
        assert!(e.contains("pulls in adler2 2.0.1, which layers.txt"), "{e}");
        let e = Fixture::new().errors(&LAYERS.replace("memchr 2.7.4", "memchr 2.7.3"));
        assert!(e.contains("scx-qif pulls in memchr 2.7.4, which"), "{e}");
        assert!(e.contains("lists memchr 2.7.3, which no library"), "{e}");
        let e = Fixture::new().errors(&format!("{LAYERS}cc 1.2.0\n"));
        assert!(
            e.contains("lists cc 1.2.0, which no library pulls in"),
            "{e}"
        );
        // Two versions of one crate: the lock's entry says which is meant.
        let mut f = Fixture::new();
        for (name, _, deps) in &mut f.lock {
            if *name == "quick-xml 0.41.0" {
                *deps = vec!["memchr 2.7.4"];
            }
        }
        f.lock.push(("memchr 1.0.0", Some(CRATES_IO), vec![]));
        assert_eq!(f.errors(LAYERS), "");
        // A test tool's own crates are not asked for.
        f.lock.push(("zlib-rs 0.5.0", Some(CRATES_IO), vec![]));
        let f = f.with(
            "scx-difftest",
            "[dev-dependencies]\nflate2 = \"1.1\"\n",
            &["flate2", "zlib-rs"],
        );
        assert_eq!(f.errors(LAYERS), "");
    }

    /// The lock shows a `[patch]`, and a dependency it does not hold yet.
    #[test]
    fn the_lock_is_from_crates_io_and_current() {
        for (source, want) in [
            (
                Some("git+https://example.com/adler2#0"),
                "takes adler2 2.0.1 from git+https://example.com/adler2#0",
            ),
            (None, "takes adler2 2.0.1 from a directory"),
        ] {
            let mut f = Fixture::new();
            for (name, s, _) in &mut f.lock {
                if *name == "adler2 2.0.1" {
                    *s = source;
                }
            }
            let e = f.errors(LAYERS);
            assert!(e.contains(want), "{e}");
        }
        let e = Fixture::new()
            .with("scx-prc", &format!("[dependencies]\n{FLATE2}"), &[])
            .errors(LAYERS);
        assert!(
            e.contains("Cargo.lock has no flate2 ^1.1 for scx-prc"),
            "{e}"
        );
    }

    /// A lock this cannot read in full is refused, so no crate it holds goes unseen. In each case
    /// adler2, pulled in by `miniz_oxide`, is missing from the reviewed list.
    #[test]
    fn a_lock_is_read_in_full_or_refused() {
        let unlisted = LAYERS.replace("adler2 2.0.1\n", "");
        let adler2 = "\n[[package]]\nname = \"adler2\"\nversion = \"2.0.1\"\nsource = \"registry+https://github.com/rust-lang/crates.io-index\"\n";
        let list = "dependencies = [\n \"adler2\",\n]";
        let cases = [
            // The list on one line, and spread as cargo does not.
            (
                list,
                "dependencies = [\"adler2\"]",
                "line 25: `dependencies = [\"adler2\"]` is not as",
            ),
            (
                list,
                "dependencies = [\n  \"adler2\"\n]",
                "line 26: `  \"adler2\"` is not as",
            ),
            (
                list,
                "dependencies=[\n \"adler2\",\n]",
                "line 25: `dependencies=[` is not as",
            ),
            // The package gone, the reference to it left.
            (
                adler2,
                "",
                "dependency `adler2` of miniz_oxide 0.8.9 names 0 packages, not one",
            ),
            (
                " \"adler2\",",
                " \"adler2 2.0.2\",",
                "names 0 packages, not one",
            ),
            (
                " \"adler2\",",
                " \"adler2 2.0.1 (git+https://example.com/a)\",",
                "names 0 packages",
            ),
            // Other versions of the file, and parts of it this does not know.
            (
                "version = 4",
                "version = 5",
                "line 1: `version = 5` is not as",
            ),
            ("version = 4\n", "", "is not a whole version 4 lock"),
            (
                "version = 4",
                "version = 4\n[metadata]",
                "line 2: `[metadata]` is not as",
            ),
            (
                "name = \"adler2\"",
                "name = \"adler2\"\nname = \"cc\"",
                "`name = \"cc\"` is not as",
            ),
            (
                "name = \"adler2\"\n",
                "",
                "a package without a name or version",
            ),
        ];
        for (from, to, want) in cases {
            let mut f = Fixture::new();
            f.rewrite.push((from, to));
            let e = f.errors(&unlisted);
            assert!(e.contains(want), "{to}\n{e}");
        }
        // A name for two packages, one package twice, and what tells them apart.
        let io = Some(CRATES_IO);
        let mut f = Fixture::new();
        f.lock.push(("adler2 1.0.0", io, vec![]));
        let e = f.errors(&unlisted);
        assert!(e.contains("names 2 packages, not one"), "{e}");
        f.rewrite.push((" \"adler2\",", " \"adler2 2.0.1\","));
        assert_eq!(f.errors(LAYERS), "");
        f.lock
            .push(("adler2 2.0.1", Some("git+https://example.com/a#0"), vec![]));
        let e = f.errors(&unlisted);
        assert!(
            e.contains("`adler2 2.0.1` of miniz_oxide 0.8.9 names 2"),
            "{e}"
        );
        f.rewrite = vec![(
            " \"adler2\",",
            " \"adler2 2.0.1 (registry+https://github.com/rust-lang/crates.io-index)\",",
        )];
        let e = f.errors(&unlisted);
        assert!(e.contains("pulls in adler2 2.0.1, which layers.txt"), "{e}");
        let mut f = Fixture::new();
        f.lock.push(("adler2 2.0.1", io, vec![]));
        assert!(
            f.errors(LAYERS)
                .contains("Cargo.lock has adler2 2.0.1 twice")
        );
    }

    /// A lock from before the manifest's requirement moved is out of date.
    #[test]
    fn the_locked_version_meets_the_requirement() {
        let mut f = Fixture::new();
        for (name, ..) in &mut f.lock {
            if *name == "flate2 1.1.10" {
                *name = "flate2 1.0.35";
            }
        }
        let e = f.errors(&LAYERS.replace("flate2 1.1.10", "flate2 1.0.35"));
        assert!(
            e.contains("Cargo.lock has no flate2 ^1.1 for scx-prc"),
            "{e}"
        );
        for (version, req) in [
            ("1.1.10", "^1.1"),
            ("1.9.0+zstd.1", "^1.1.2"),
            ("0.41.3", "^0.41"),
            ("0.0.3", "^0.0.3"),
            ("0.7.0", "^0"),
            ("1.2.3", "=1.2.3"),
        ] {
            assert!(meets(version, req), "{version} {req}");
        }
        for (version, req) in [
            ("2.0.0", "^1.1"),
            ("1.0.9", "^1.1"),
            ("0.42.0", "^0.41"),
            ("0.0.4", "^0.0.3"),
            ("1.2.4", "=1.2.3"),
            ("1.2.0-rc.1", "^1.1"),
            ("1.2.0", ">=1"),
            ("1.2.0", "=1.2"),
        ] {
            assert!(!meets(version, req), "{version} {req}");
        }
    }

    /// A library that names no outside crate reaches none through another library either.
    #[test]
    fn a_library_reaches_only_what_it_names() {
        let on = |other: &str| format!("[dependencies]\n{other} = {{ path = \"../{other}\" }}\n");
        let e = Fixture::new()
            .with("scx-top", &on("scx-prc"), &["scx-prc"])
            .errors(LAYERS);
        assert!(
            e.contains("scx-top may not depend on scx-prc, directly or through another crate: it brings flate2"),
            "{e}"
        );
        // Through a crate between, and only for the one it does not name itself.
        let e = Fixture::new()
            .with("scx-qif", &(on("scx-prc") + XML), &["quick-xml", "scx-prc"])
            .with("scx-top", &on("scx-qif"), &["scx-qif"])
            .errors(LAYERS);
        assert!(e.contains("scx-qif may not depend on scx-prc,"), "{e}");
        assert!(e.contains("scx-top may not depend on scx-prc,"), "{e}");
        assert!(e.contains("scx-top may not depend on scx-qif,"), "{e}");
        let e = Fixture::new()
            .with(
                "scx-3mf",
                &(on("scx-prc") + FLATE2 + XML),
                &["flate2", "quick-xml", "scx-prc"],
            )
            .errors(LAYERS);
        assert_eq!(e, "", "it names flate2 itself");
        // A dev-dependency ships with nothing.
        let dev = "[dev-dependencies]\nscx-prc = { path = \"../scx-prc\" }\n";
        let f = Fixture::new().with("scx-top", dev, &["scx-prc"]);
        assert_eq!(f.errors(LAYERS), "");
    }

    /// The list holds what is used today, so nothing is approved ahead of its first use.
    #[test]
    fn an_approval_nobody_uses_is_refused() {
        let f = Fixture::new().with("scx-qif", "", &[]);
        let e = f.errors(LAYERS);
        assert!(
            e.contains("lets scx-qif use quick-xml as a normal dependency, which it does not"),
            "{e}"
        );
        let with = |line: &str| LAYERS.replace("[external]\n", &format!("[external]\n{line}\n"));
        let form = "version 1.1; normal; no default features; features rust_backend; used by";
        let e = Fixture::new().errors(&with(&format!("flate2: {form} scx-prc")));
        assert!(e.contains("approves flate2 for scx-prc twice"), "{e}");
        let e = Fixture::new().errors(&with(&format!("flate2: {form} scx-difftest")));
        assert!(
            e.contains("scx-difftest is not a library or test kit"),
            "{e}"
        );
    }

    #[test]
    fn a_line_says_all_of_it() {
        let whole = "x: version 1.2; build; default features; features b, a; used by c, d";
        let a = Approved::parse(whole).unwrap();
        assert_eq!((a.name.as_str(), a.req.as_str()), ("x", "^1.2"));
        assert_eq!((a.kind, a.default_features), (Kind::Build, true));
        assert_eq!(a.features.iter().collect::<Vec<_>>(), ["a", "b"]);
        assert_eq!(a.users, ["c", "d"]);
        for (from, to) in [
            ("x: ", ""),
            ("version ", ""),
            ("1.2", ">=1.2, <3"),
            ("1.2", "*"),
            ("build", "any"),
            ("default features; ", ""),
            ("features b, a", "all features"),
            ("b, a", "b,, a"),
            ("used by c, d", "used by "),
            ("c, d", "c d"),
        ] {
            let line = whole.replacen(from, to, 1);
            assert!(Approved::parse(&line).is_err(), "{line}");
        }
        assert_eq!(requirement("1.2"), "^1.2");
        assert_eq!(requirement("=1.2.3"), "=1.2.3");
        assert_eq!(requirement("1.*"), "1.*");
        assert!(parse_locked("memchr").is_err());
    }
}
