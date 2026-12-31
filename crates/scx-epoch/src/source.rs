// Written for solidcorex. Apache-2.0.
//! The source the results epoch is the digest of, shared by the build script (which works the
//! epoch out) and the crate's tests (which work it out again from the disk).
//!
//! The pin keys SolidCraft's model cache the same way: `crates/io/build.rs`
//! (`SOLIDCRAFT_EVALUATION_SOURCE`) hashes the source a design's model is computed from, the
//! vendored kernel among it, a Rust file without its comments (`rust_code`, pin #23132). This
//! is that digest for scx's own crates, from the files on the disk only (no git).

use std::path::{Path, PathBuf};

/// The workspace crates whose source can change a body scx gives a client: every member under
/// `crates/` but the test ones and the field prototypes ([`OUTSIDE`]). A test fails when a member is in neither list.
pub const KERNEL_CRATES: &[&str] = &[
    "scx-algo",
    "scx-base",
    "scx-blend",
    "scx-bodyq",
    "scx-boolean",
    "scx-brep",
    "scx-cadir",
    "scx-cadir-model",
    "scx-check",
    "scx-curve",
    "scx-deform",
    "scx-drawing",
    "scx-dxf",
    "scx-epoch",
    "scx-fabrication",
    "scx-fates",
    "scx-fmath",
    "scx-forms",
    "scx-forms-clearance",
    "scx-forms-model",
    "scx-frames",
    "scx-gears",
    "scx-gears-scx",
    "scx-hlr",
    "scx-iges",
    "scx-import-sc",
    "scx-interchange",
    "scx-local",
    "scx-make",
    "scx-mass",
    "scx-mesh",
    "scx-num",
    "scx-nurbs",
    "scx-nurbs-surface",
    "scx-offset",
    "scx-p21",
    "scx-paths",
    "scx-planar",
    "scx-plastic",
    "scx-prismatic",
    "scx-profile",
    "scx-qif",
    "scx-record",
    "scx-repair",
    "scx-rig",
    "scx-sheetmetal",
    "scx-sketch",
    "scx-ssi",
    "scx-step",
    "scx-stitch",
    "scx-surface",
    "scx-surfacing",
    "scx-taper",
    "scx-teeth",
    "scx-tess",
    "scx-tess-model",
    "scx-threads",
    "scx-weld",
];

/// The workspace members no client body is computed with: the test oracles, the differential
/// tests, the workspace's own tooling and the implicit-field prototypes (PR #174), which query
/// finished bodies but build none and which `layers.txt` lists after every kernel crate, so no
/// kernel crate can depend on them. A change to them leaves clients' cached bodies valid.
pub const OUTSIDE: &[&str] = &[
    "scx-testkit",
    "scx-difftest",
    "xtask",
    "scx-field",
    "scx-field-eval",
    "scx-field-mesh",
    "scx-field-gpu",
    "scx-spatial-gpu",
    "scx-hybrid",
];

/// The workspace files every crate is built with: the locked dependency versions, the
/// workspace settings (profiles, lints), the build flags (rustflags can change floats) and the
/// toolchain.
pub const FILES: &[&str] = &[
    "Cargo.lock",
    "Cargo.toml",
    ".cargo/config.toml",
    "rust-toolchain.toml",
];

/// What the build script watches: each of [`FILES`], and each kernel crate's manifest, its
/// `src/` and its build script where it has one. Every path exists: cargo reruns a build
/// script on every build while a watched path is missing.
#[must_use]
pub fn watched(root: &Path) -> Vec<PathBuf> {
    let mut out: Vec<PathBuf> = FILES.iter().map(|f| root.join(f)).collect();
    for c in KERNEL_CRATES {
        let dir = root.join("crates").join(c);
        out.push(dir.join("Cargo.toml"));
        out.push(dir.join("src"));
        // Only a build script that is there: cargo reruns a build script on every build
        // while a path it watches is missing, and most kernel crates have none.
        let build = dir.join("build.rs");
        if build.is_file() {
            out.push(build);
        }
    }
    out
}

/// Every file the epoch is the digest of, as (its path from the workspace root with `/`
/// between parts, its bytes), sorted by path: [`FILES`], and per kernel crate its manifest,
/// every file under `src/` and its build script where it has one. Tests, benches and examples
/// are not built into a client's bodies and are left out.
///
/// # Errors
///
/// The file or directory that is missing or cannot be read. A missing one is never skipped.
pub fn collect(root: &Path) -> Result<Vec<(String, Vec<u8>)>, String> {
    let read =
        |rel: &str| std::fs::read(root.join(rel)).map_err(|e| format!("cannot read {rel}: {e}"));
    let mut out = Vec::new();
    for f in FILES {
        out.push(((*f).to_owned(), read(f)?));
    }
    for c in KERNEL_CRATES {
        let manifest = format!("crates/{c}/Cargo.toml");
        out.push((manifest.clone(), read(&manifest)?));
        let build = format!("crates/{c}/build.rs");
        if root.join(&build).is_file() {
            out.push((build.clone(), read(&build)?));
        }
        walk(root, &format!("crates/{c}/src"), &mut out)?;
    }
    out.sort_by(|a, b| a.0.cmp(&b.0));
    Ok(out)
}

/// Every file under the directory `rel`, recursively.
fn walk(root: &Path, rel: &str, out: &mut Vec<(String, Vec<u8>)>) -> Result<(), String> {
    let entries =
        std::fs::read_dir(root.join(rel)).map_err(|e| format!("cannot read {rel}/: {e}"))?;
    for e in entries {
        let e = e.map_err(|e| format!("cannot read {rel}/: {e}"))?;
        let name = e.file_name();
        let name = name
            .to_str()
            .ok_or_else(|| format!("a file name under {rel}/ is not UTF-8"))?;
        let path = format!("{rel}/{name}");
        let kind = e
            .file_type()
            .map_err(|e| format!("cannot read {path}: {e}"))?;
        if kind.is_dir() {
            walk(root, &path, out)?;
        } else {
            let bytes = std::fs::read(e.path()).map_err(|e| format!("cannot read {path}: {e}"))?;
            out.push((path, bytes));
        }
    }
    Ok(())
}

/// What the digest hashes, given `files` sorted by path: per file, its path, a zero byte, the
/// length of what it adds as eight little-endian bytes, then what it adds ([`hashed`]).
#[must_use]
pub fn stream(files: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut out = Vec::new();
    for (path, bytes) in files {
        let add = hashed(path, bytes);
        out.extend_from_slice(path.as_bytes());
        out.push(0);
        out.extend_from_slice(&(add.len() as u64).to_le_bytes());
        out.extend_from_slice(&add);
    }
    out
}

/// The epoch: [`stream`] hashed twice by `scx_base::hash` (`SplitMix64` mixing, the same bits
/// on every target), from the seeds 1 and 2, as 32 lowercase hex digits. The epoch guards a
/// cache against our own source changing, not against an adversary, so a fixed 128-bit hash
/// is enough (the workspace's libraries take no outside crates, `layers.txt`).
#[must_use]
pub fn digest(files: &[(String, Vec<u8>)]) -> String {
    use std::hash::Hasher as _;
    let bytes = stream(files);
    let lane = |seed: u64| {
        let mut h = scx_base::hash::FixedHasher::default();
        h.write_u64(seed);
        h.write(&bytes);
        h.finish()
    };
    format!("{:016x}{:016x}", lane(1), lane(2))
}

/// What a file adds to the digest: a Rust file that is UTF-8 as [`rust_code`] gives it, any
/// other byte for byte.
#[must_use]
pub fn hashed(path: &str, bytes: &[u8]) -> Vec<u8> {
    match std::str::from_utf8(bytes) {
        // rustc compiles `.rs` files only, so the extension is matched as it is spelled
        Ok(text) if path.rsplit('.').next() == Some("rs") => rust_code(text).into_bytes(),
        _ => bytes.to_vec(),
    }
}

/// The length in bytes of the UTF-8 character that starts with `lead`.
fn utf8_len(lead: u8) -> usize {
    match lead {
        0..0x80 => 1,
        0x80..0xE0 => 2,
        0xE0..0xF0 => 3,
        _ => 4,
    }
}

/// Where a raw string literal (`r"…"`, `r#"…"#`, `br"…"`, `cr"…"`) that starts at `at` ends, or
/// `None` when none starts there (`r#type`, a raw identifier, is not one).
fn raw_string_end(b: &[u8], at: usize) -> Option<usize> {
    let mut j = at;
    if matches!(b.get(j), Some(b'b' | b'c')) {
        j += 1;
    }
    if b.get(j) != Some(&b'r') {
        return None;
    }
    j += 1;
    let hashes = b.get(j..)?.iter().take_while(|&&c| c == b'#').count();
    j += hashes;
    if b.get(j) != Some(&b'"') {
        return None;
    }
    j += 1;
    while let Some(&c) = b.get(j) {
        let closes = b
            .get(j + 1..)
            .is_some_and(|rest| rest.iter().take(hashes).filter(|&&h| h == b'#').count() == hashes);
        if c == b'"' && closes {
            return Some((j + 1 + hashes).min(b.len()));
        }
        j += 1;
    }
    Some(b.len())
}

/// Where a character literal (`'a'`, `'\n'`, `'\u{2014}'`) that starts at `at` ends, or `None`
/// when the quote starts a lifetime or a label (`'a`, `'outer:`).
fn char_end(b: &[u8], at: usize) -> Option<usize> {
    let next = *b.get(at + 1)?;
    if next == b'\\' {
        // an escape: the closing quote comes within the longest one, `\u{10FFFF}`
        let start = at + 3;
        return b
            .get(start..)
            .and_then(|rest| rest.iter().take(10).position(|&c| c == b'\''))
            .map(|p| start + p + 1);
    }
    let close = at + 1 + utf8_len(next);
    (b.get(close) == Some(&b'\'')).then_some(close + 1)
}

/// Rust source as the digest sees it (the pin's `rust_code`, #23132): comments removed (`//`,
/// nested `/* */`, and the doc comments), and each run of spacing outside a literal, a removed
/// comment included, folded to one space. String, raw string, byte and character literals are
/// kept as they are, so a `//` inside a string is code. Two files that differ only in their
/// comments or spacing give the same text; a change to anything else changes it.
#[must_use]
pub fn rust_code(src: &str) -> String {
    let b = src.as_bytes();
    let mut out: Vec<u8> = Vec::with_capacity(b.len());
    let mut space = false;
    let keep = |out: &mut Vec<u8>, space: &mut bool, bytes: &[u8]| {
        if std::mem::take(space) && !out.is_empty() {
            out.push(b' ');
        }
        out.extend_from_slice(bytes);
    };
    let at = |i: usize| b.get(i).copied();
    let mut i = 0;
    while let Some(c) = at(i) {
        let after = at(i + 1);
        let word_before = i
            .checked_sub(1)
            .and_then(at)
            .is_some_and(|p| p.is_ascii_alphanumeric() || p == b'_' || p >= 0x80);
        if c.is_ascii_whitespace() {
            space = true;
            i += 1;
        } else if c == b'/' && after == Some(b'/') {
            i = b
                .get(i..)
                .and_then(|rest| rest.iter().position(|&c| c == b'\n'))
                .map_or(b.len(), |p| i + p);
            space = true;
        } else if c == b'/' && after == Some(b'*') {
            let mut depth = 0usize;
            while let Some(d) = at(i) {
                if d == b'/' && at(i + 1) == Some(b'*') {
                    depth += 1;
                    i += 2;
                } else if d == b'*' && at(i + 1) == Some(b'/') {
                    depth = depth.saturating_sub(1);
                    i += 2;
                    if depth == 0 {
                        break;
                    }
                } else {
                    i += 1;
                }
            }
            space = true;
        } else if let Some(end) = (!word_before).then(|| raw_string_end(b, i)).flatten() {
            keep(&mut out, &mut space, b.get(i..end).unwrap_or_default());
            i = end;
        } else if c == b'"' {
            let start = i;
            i += 1;
            while let Some(d) = at(i) {
                match d {
                    b'\\' => i += 2,
                    b'"' => {
                        i += 1;
                        break;
                    }
                    _ => i += 1,
                }
            }
            i = i.min(b.len());
            keep(&mut out, &mut space, b.get(start..i).unwrap_or_default());
        } else if let Some(end) = (c == b'\'').then(|| char_end(b, i)).flatten() {
            keep(&mut out, &mut space, b.get(i..end).unwrap_or_default());
            i = end;
        } else {
            let end = (i + utf8_len(c)).min(b.len());
            keep(&mut out, &mut space, b.get(i..end).unwrap_or_default());
            i = end;
        }
    }
    // every cut above falls on an ASCII byte, so the text stays UTF-8; the source itself if not
    String::from_utf8(out).unwrap_or_else(|_| src.to_owned())
}
