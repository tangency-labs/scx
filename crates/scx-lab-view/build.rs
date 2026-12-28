// Written for solidcorex. Apache-2.0.
//! Bundles the lab's published case scripts into the viewer: the cases named in
//! `crates/scx-lab/cases/published.txt` (the list the lab server publishes and compares), in
//! its order. A case file not named there is never built in. Each named file must be a
//! regular file (never a link) of at most 1 MiB, its name plain and at most 64 long, at most
//! 256 cases (as `server.rs`, `CASES_MOST`). With `SCX_LAB_PREVIEWS` naming a folder, each case's preview picture there
//! and its test points' (PF6131: `NAME.KEY.qoi`, drawn by `lab-preview` at publish) is built in.
//! So is the headline of each docs/12 entry a bundled point's `pin_wrong` line names (PF7275).

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::path::PathBuf;
use std::{env, fs};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let here = PathBuf::from(env::var("CARGO_MANIFEST_DIR")?);
    let dir = here.join("../scx-lab/cases");
    let list = dir.join("published.txt");
    println!("cargo::rerun-if-changed={}", list.display());
    let mut cases: Vec<(String, PathBuf)> = Vec::new();
    for line in fs::read_to_string(&list)?.lines() {
        let name = line.trim();
        if name.is_empty() || name.starts_with('#') {
            continue;
        }
        let plain =
            name.len() <= 64 && name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_');
        if !plain || cases.iter().any(|(n, _)| n == name) {
            return Err(format!("published.txt: {name:?} is not a plain name, once").into());
        }
        let path = dir.join(format!("{name}.rhai"));
        let meta = fs::symlink_metadata(&path)?;
        if !meta.file_type().is_file() || meta.len() > 1 << 20 {
            return Err(format!("{name}.rhai: not a regular file of at most 1 MiB").into());
        }
        println!("cargo::rerun-if-changed={}", path.display());
        cases.push((name.to_string(), fs::canonicalize(&path)?));
    }
    if cases.is_empty() || cases.len() > 256 {
        return Err("published.txt: from 1 to 256 cases".into());
    }
    // each case's test points (PF5896), where it has a file: NAME.points beside the script
    let mut points: Vec<(String, PathBuf)> = Vec::new();
    for (name, _) in &cases {
        let path = dir.join(format!("{name}.points"));
        println!("cargo::rerun-if-changed={}", path.display());
        if let Ok(meta) = fs::symlink_metadata(&path) {
            if !meta.file_type().is_file() || meta.len() > 1 << 18 {
                return Err(format!("{name}.points: not a regular file of at most 256 KiB").into());
            }
            points.push((name.clone(), fs::canonicalize(&path)?));
        }
    }
    let mut out =
        String::from("/// The bundled cases: name and script, as published.txt lists them.\n");
    out.push_str("pub const CASES: &[(&str, &str)] = &[\n");
    for (name, path) in &cases {
        writeln!(
            out,
            "    ({name:?}, include_str!({:?})),",
            path.display().to_string()
        )?;
    }
    out.push_str("];\n");
    out.push_str(
        "/// The bundled test points files: case name and text, for the cases that have one.\n",
    );
    out.push_str("pub const POINTS: &[(&str, &str)] = &[\n");
    for (name, path) in &points {
        writeln!(
            out,
            "    ({name:?}, include_str!({:?})),",
            path.display().to_string()
        )?;
    }
    out.push_str("];\n");
    // why a pin's body is wrong (PF7275): the headline of the docs/12 entry each names
    let bugs = here.join("../../docs/12-solidcore-bugs.md");
    println!("cargo::rerun-if-changed={}", bugs.display());
    let bugs = fs::read_to_string(&bugs)?;
    let mut slugs = BTreeSet::new();
    for (_, path) in &points {
        for line in fs::read_to_string(path)?.lines() {
            let rest = line.trim_start().strip_prefix("pin_wrong ");
            slugs.extend(rest.and_then(|r| r.split(' ').next()).map(str::to_string));
        }
    }
    out.push_str(
        "/// The docs/12 entries the bundled points' `pin_wrong` lines name: slug and headline.\n",
    );
    out.push_str("pub const PIN_BUGS: &[(&str, &str)] = &[\n");
    for slug in &slugs {
        let headline = bugs
            .split_once(&format!("\n### `{slug}`\n"))
            .and_then(|(_, entry)| entry.lines().find(|l| !l.trim().is_empty()))
            .and_then(|l| l.trim().strip_prefix("**")?.split_once("**"))
            .map(|(headline, _)| headline)
            .ok_or_else(|| format!("docs/12 has no entry {slug} with a headline"))?;
        writeln!(out, "    ({slug:?}, {headline:?}),")?;
    }
    out.push_str("];\n");
    // the preview pictures (PF6131), where the build is given a folder of them
    // (`SCX_LAB_PREVIEWS`, set by the publish after `lab-preview` drew them): each NAME.KEY.qoi
    // of a bundled case, KEY its script's mark (the case's picture) or a test point's key (16
    // hex digits; a picture of another script or point is never asked for), a regular file of
    // at most 256 KiB
    println!("cargo::rerun-if-env-changed=SCX_LAB_PREVIEWS");
    out.push_str("/// The bundled cases' preview pictures (QOI, [`crate::thumb::encode`]): case name, key and file.\n");
    out.push_str("pub const PREVIEWS: &[(&str, &str, &[u8])] = &[\n");
    if let Some(folder) = env::var_os("SCX_LAB_PREVIEWS").filter(|f| !f.is_empty()) {
        let folder = PathBuf::from(folder);
        println!("cargo::rerun-if-changed={}", folder.display());
        let mut files: Vec<(String, String, PathBuf)> = Vec::new();
        for entry in fs::read_dir(&folder)? {
            let path = entry?.path();
            let Some(file) = path.file_name().and_then(|f| f.to_str()) else {
                continue;
            };
            let Some((name, key)) = file
                .strip_suffix(".qoi")
                .and_then(|stem| stem.split_once('.'))
            else {
                continue;
            };
            let key_ok = key.len() == 16 && key.bytes().all(|b| b.is_ascii_hexdigit());
            let meta = fs::symlink_metadata(&path)?;
            if key_ok
                && cases.iter().any(|(n, _)| n == name)
                && meta.file_type().is_file()
                && meta.len() <= 1 << 18
            {
                files.push((name.to_string(), key.to_string(), fs::canonicalize(&path)?));
            }
        }
        files.sort();
        for (name, key, path) in &files {
            println!("cargo::rerun-if-changed={}", path.display());
            writeln!(
                out,
                "    ({name:?}, {key:?}, include_bytes!({:?})),",
                path.display().to_string()
            )?;
        }
    }
    out.push_str("];\n");
    fs::write(PathBuf::from(env::var("OUT_DIR")?).join("cases.rs"), out)?;
    Ok(())
}
