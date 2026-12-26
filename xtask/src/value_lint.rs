// Written for solidcorex. Apache-2.0.
//! `cargo xtask lint` rules for value types (docs/07 §11, PF1592).
//!
//! - No serde: no crate but the difftest and bench crates (`[difftest]`, `[bench]` in
//!   `layers.txt`: scx-difftest, scx-pin-record, scx-bench) depends on a `serde*` crate or has
//!   a feature named for serde, and no list of outside crates a library or tool may use names
//!   one. Wire and file formats are the app's; scx's own persisted form is scx-record.
//! - No `Display` on value types: scx-num's points, vectors, unit vectors, frames and
//!   transform, and every scx-profile type but its error, implement `Debug` only. How a value
//!   is shown is the app's choice; errors keep `Display`.
//!
//! The scans are textual, as `display_lint`'s.

use std::fmt::Write as _;
use std::path::Path;

use super::{
    Role, layer_roles, manifest_deps, own_workspaces, read, rust_files, workspace_members,
};

/// The value types of each crate that may not implement `Display`, by the crate's directory.
pub const VALUE_TYPES: &[(&str, &[&str])] = &[
    (
        "crates/scx-num",
        &[
            "Vec2",
            "Vec3",
            "Point2",
            "Point3",
            "UnitVec2",
            "UnitVec3",
            "Frame",
            "Frame2",
            "Transform",
        ],
    ),
    (
        "crates/scx-profile",
        &["Seg2", "Loop2", "Region2", "Bezier", "SketchPlane"],
    ),
];

/// Whether a crate named `name` is a serde crate.
fn is_serde(name: &str) -> bool {
    name == "serde" || name.starts_with("serde_") || name.starts_with("serde-")
}

/// The serde dependencies (any table) and serde features of the manifest `text`.
pub fn serde_in(text: &str) -> Vec<String> {
    let mut out: Vec<String> = manifest_deps(text)
        .deps
        .into_iter()
        .filter(|(d, _)| is_serde(d))
        .map(|(d, _)| format!("depends on {d}"))
        .collect();
    let mut in_features = false;
    for raw in text.lines() {
        let line = raw.split('#').next().unwrap_or("").trim();
        if let Some(h) = line.strip_prefix('[').and_then(|l| l.strip_suffix(']')) {
            in_features = h.trim() == "features";
            continue;
        }
        if in_features
            && let Some((key, _)) = line.split_once('=')
            && key.contains("serde")
        {
            out.push(format!("has feature {}", key.trim()));
        }
    }
    out
}

/// The 1-based lines of `text` that implement `Display` for one of `types`, each with the type.
pub fn display_on(text: &str, types: &[&str]) -> Vec<(usize, String)> {
    let mut out = Vec::new();
    for (n, raw) in text.lines().enumerate() {
        let head = raw.split("//").next().unwrap_or("").trim_start();
        if !head.starts_with("impl") {
            continue;
        }
        let Some(at) = head.find("Display for ") else {
            continue;
        };
        let before = head.get(..at).unwrap_or("").trim_end();
        if !before.ends_with(['>', ':', 'l']) {
            continue;
        }
        let target = head.get(at + "Display for ".len()..).unwrap_or("");
        // `crate::vector2d::Vec2<T> {` is `Vec2`
        let path = target
            .split(|c: char| c == '<' || c == '{' || c.is_whitespace())
            .next()
            .unwrap_or("");
        let name = path.rsplit("::").next().unwrap_or(path);
        if types.contains(&name) {
            out.push((n + 1, name.to_string()));
        }
    }
    out
}

/// Both rules over the workspace at `root`.
pub fn check(root: &Path) -> Result<String, String> {
    let layers = layer_roles(root)?;
    let mut bad = String::new();
    let mut crates = 0;
    for member in workspace_members(root)?
        .iter()
        .chain(&own_workspaces(root)?)
    {
        let text = read(&root.join(member).join("Cargo.toml"))?;
        let Some(name) = manifest_deps(&text).name else {
            continue;
        };
        let role = layers
            .roles
            .iter()
            .find(|(m, _)| *m == name)
            .map(|(_, r)| *r);
        if matches!(
            role,
            Some(Role::Difftest | Role::Bench | Role::Lab | Role::LabPin)
        ) {
            continue;
        }
        crates += 1;
        for what in serde_in(&text) {
            let _ = writeln!(
                bad,
                "{name} {what} (no serde outside the difftest and bench crates)"
            );
        }
    }
    let direct = layers.external.iter().map(|a| &a.name);
    let pulled = layers.locked.iter().map(|(n, _)| n);
    for (list, names) in [
        ("external", direct.collect::<Vec<_>>()),
        ("external-locked", pulled.collect()),
        ("tool-external", layers.tool_external.iter().collect()),
    ] {
        for n in names.into_iter().filter(|n| is_serde(n)) {
            let _ = writeln!(
                bad,
                "layers.txt [{list}] lists {n} (no serde in a library or tool)"
            );
        }
    }
    let mut files_seen = 0;
    for (dir, types) in VALUE_TYPES {
        let src = root.join(dir).join("src");
        let mut files = Vec::new();
        rust_files(&src, &mut files)?;
        for f in &files {
            files_seen += 1;
            let shown = f.strip_prefix(root).unwrap_or(f).display().to_string();
            for (line, ty) in display_on(&read(f)?, types) {
                let _ = writeln!(
                    bad,
                    "{shown}:{line}: Display on the value type {ty} (Debug only)"
                );
            }
        }
    }
    if bad.is_empty() {
        Ok(format!(
            "values: {crates} crates without serde, {files_seen} files without Display on a value type"
        ))
    } else {
        Err(format!("values (docs/07 §11):\n{bad}"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn serde_dependencies_and_features_are_found() {
        let text = "[package]\nname = \"x\"\n[dependencies]\nserde = { version = \"1\" }\n\
                    scx-num = { path = \"../scx-num\" }\n[dev-dependencies]\nserde_json = \"1\"\n\
                    [features]\ndefault = []\nserde = [\"dep:serde\"]\n";
        let found = serde_in(text);
        assert!(found.contains(&"depends on serde".to_string()), "{found:?}");
        assert!(
            found.contains(&"depends on serde_json".to_string()),
            "{found:?}"
        );
        assert!(
            found.contains(&"has feature serde".to_string()),
            "{found:?}"
        );
        assert_eq!(found.len(), 3, "{found:?}");
        assert!(serde_in("[package]\nname = \"y\"\n[dependencies]\nscx-num = \"1\"\n").is_empty());
    }

    #[test]
    fn display_on_a_value_type_is_found() {
        let types = &["Vec2", "Seg2"];
        let text = "impl fmt::Display for Vec2 {\n}\nimpl<T: fmt::Display> core::fmt::Display for \
                    crate::vector2d::Vec2<T> {\n}\nimpl fmt::Display for ProfileError {\n}\n\
                    // impl Display for Seg2\nimpl Debug for Seg2 {}\n";
        assert_eq!(
            display_on(text, types),
            vec![(1, "Vec2".to_string()), (3, "Vec2".to_string())]
        );
    }
}
