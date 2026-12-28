// Written for solidcorex. Apache-2.0.
//! `cargo xtask lint` rule `base imports`: keep switched crates from importing
//! `scx-base` items through the temporary `scx-num` re-exports (issue #874).
//!
//! While `ErrorKind` and `chain` (and later `budget`) remain re-exported from `scx-num`,
//! each crate that finishes switching adds its crate name to [`SWITCHED_ERROR`] below.
//! Any re-introduced reference to the old `scx_num::error` path in a switched crate fails
//! `cargo xtask lint`. Once every crate has switched, the re-exports and this check go.

use std::fmt::Write as _;
use std::path::Path;

use syn::spanned::Spanned as _;
use syn::visit::{self, Visit};

use super::{read, rust_files};

/// Crates already switched from `scx_num::error::{ErrorKind, chain}` to
/// `scx_base::error::{ErrorKind, chain}`.
pub const SWITCHED_ERROR: &[&str] = &[];

/// Source subdirectories scanned inside each switched crate (skips any local `target/`).
const SOURCE_DIRS: &[&str] = &["src", "tests", "benches", "examples"];

struct OldErrorVisitor {
    hits: Vec<(usize, String)>,
}

impl OldErrorVisitor {
    fn walk_use(&mut self, tree: &syn::UseTree, prefix: &mut Vec<String>) {
        match tree {
            syn::UseTree::Path(p) => {
                prefix.push(p.ident.to_string());
                self.walk_use(&p.tree, prefix);
                prefix.pop();
            }
            syn::UseTree::Name(n) => {
                let name = n.ident.to_string();
                if prefix.as_slice() == ["scx_num", "error"]
                    && (name == "ErrorKind" || name == "chain")
                {
                    self.hits.push((
                        n.ident.span().start().line,
                        format!("scx_num::error::{name}"),
                    ));
                }
            }
            syn::UseTree::Rename(r) => {
                let name = r.ident.to_string();
                if prefix.as_slice() == ["scx_num", "error"]
                    && (name == "ErrorKind" || name == "chain")
                {
                    self.hits.push((
                        r.ident.span().start().line,
                        format!("scx_num::error::{name}"),
                    ));
                }
            }
            syn::UseTree::Glob(g) => {
                if prefix.as_slice() == ["scx_num", "error"] {
                    self.hits
                        .push((g.star_token.span().start().line, "scx_num::error::*".into()));
                }
            }
            syn::UseTree::Group(g) => {
                for item in &g.items {
                    self.walk_use(item, prefix);
                }
            }
        }
    }
}

impl<'ast> Visit<'ast> for OldErrorVisitor {
    fn visit_item_use(&mut self, node: &'ast syn::ItemUse) {
        let mut prefix = Vec::new();
        self.walk_use(&node.tree, &mut prefix);
    }

    fn visit_path(&mut self, path: &'ast syn::Path) {
        let mut segs = path.segments.iter();
        if let (Some(a), Some(b), Some(c)) = (segs.next(), segs.next(), segs.next()) {
            let item = c.ident.to_string();
            if a.ident == "scx_num"
                && b.ident == "error"
                && (item == "ErrorKind" || item == "chain")
            {
                self.hits.push((
                    c.ident.span().start().line,
                    format!("scx_num::error::{item}"),
                ));
            }
        }
        visit::visit_path(self, path);
    }
}

/// The 1-based lines in `source` that still reference `scx_num::error::{ErrorKind, chain}`
/// or `scx_num::error::*`.
pub fn old_error_paths(source: &str) -> Result<Vec<(usize, String)>, String> {
    let file = syn::parse_file(source).map_err(|e| format!("parse error: {e}"))?;
    let mut visitor = OldErrorVisitor { hits: Vec::new() };
    visitor.visit_file(&file);
    visitor.hits.sort_by_key(|(line, _)| *line);
    Ok(visitor.hits)
}

/// Checks every crate in [`SWITCHED_ERROR`] under `root`.
pub fn check(root: &Path) -> Result<String, String> {
    let mut bad = String::new();
    let mut files_seen = 0;
    for &krate in SWITCHED_ERROR {
        let dir = root.join("crates").join(krate);
        if !dir.is_dir() {
            let _ = writeln!(bad, "SWITCHED_ERROR lists missing crate directory: {krate}");
            continue;
        }
        let mut files = Vec::new();
        for sub in SOURCE_DIRS {
            let sub_dir = dir.join(sub);
            if sub_dir.is_dir() {
                rust_files(&sub_dir, &mut files)?;
            }
        }
        for f in &files {
            files_seen += 1;
            let shown = f.strip_prefix(root).unwrap_or(f).display().to_string();
            let hits = old_error_paths(&read(f)?).map_err(|e| format!("{shown}: {e}"))?;
            for (line, path) in hits {
                let _ = writeln!(
                    bad,
                    "{shown}:{line}: switched crate `{krate}` still uses `{path}` (use `scx_base::error`)"
                );
            }
        }
    }
    if bad.is_empty() {
        Ok(format!(
            "base imports: {} switched crates, {files_seen} files checked",
            SWITCHED_ERROR.len()
        ))
    } else {
        Err(format!("base imports (issue #874):\n{bad}"))
    }
}

#[cfg(test)]
mod tests {
    use super::old_error_paths;

    #[test]
    fn finds_old_error_imports_and_inline_paths() {
        let src = r#"
// scx_num::error::ErrorKind in a comment is ignored.
use scx_base::error::{ErrorKind, chain};
use scx_num::error::{Invalid, Limit, NumError, NumFailure};
use scx_num::error::ErrorKind as OldKind;
use scx_num::error::{NumError as E, chain};
use scx_num::{error::{ErrorKind as K, NumFailure as F}, math::Vec3};
use scx_num::error::*;

fn f(e: &dyn std::error::Error) -> scx_num::error::ErrorKind {
    let _ = scx_num::error::chain(e);
    scx_num::error::ErrorKind::Refused
}
"#;
        let hits = old_error_paths(src).expect("valid rust");
        assert_eq!(
            hits,
            vec![
                (5, "scx_num::error::ErrorKind".to_string()),
                (6, "scx_num::error::chain".to_string()),
                (7, "scx_num::error::ErrorKind".to_string()),
                (8, "scx_num::error::*".to_string()),
                (10, "scx_num::error::ErrorKind".to_string()),
                (11, "scx_num::error::chain".to_string()),
                (12, "scx_num::error::ErrorKind".to_string()),
            ]
        );
    }

    #[test]
    fn allows_scx_base_and_remaining_scx_num_error_items() {
        let src = r#"
use scx_base::error::{ErrorKind, chain};
use scx_num::error::{Invalid, Limit, NumError, NumFailure, Result};

fn g(e: &NumError) -> ErrorKind {
    let _ = chain(e);
    e.kind()
}
"#;
        assert!(old_error_paths(src).expect("valid rust").is_empty());
    }
}
