// Written for solidcorex. Apache-2.0.
//! `cargo xtask lint` rule `base imports`: keep switched crates from importing
//! `scx-base` items through the temporary `scx-num` re-exports (issue #874).
//!
//! While `ErrorKind` and `chain` (and later `budget`) remain re-exported from `scx-num`,
//! each crate that finishes switching adds its crate name to [`SWITCHED_ERROR`] below.
//! Any re-introduced reference to the old `scx_num::error` path in a switched crate fails
//! `cargo xtask lint`. Once every crate has switched, the re-exports and this check go.

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::path::Path;

use proc_macro2::{TokenStream, TokenTree};
use syn::ext::IdentExt as _;
use syn::spanned::Spanned as _;
use syn::visit::{self, Visit};

use super::{read, rust_files};

/// Crates already switched from `scx_num::error::{ErrorKind, chain}` to
/// `scx_base::error::{ErrorKind, chain}`.
pub const SWITCHED_ERROR: &[&str] = &[];

/// Source subdirectories scanned inside each switched crate (skips any local `target/`).
const SOURCE_DIRS: &[&str] = &["src", "tests", "benches", "examples"];

fn ident_str(id: &syn::Ident) -> String {
    id.unraw().to_string()
}

fn is_moved_error_item(name: &str) -> bool {
    name == "ErrorKind" || name == "chain"
}

fn is_colon(tt: Option<&TokenTree>) -> bool {
    matches!(tt, Some(TokenTree::Punct(p)) if p.as_char() == ':')
}

fn ident_of(tt: Option<&TokenTree>) -> Option<(String, usize)> {
    match tt {
        Some(TokenTree::Ident(id)) => Some((ident_str(id), id.span().start().line)),
        _ => None,
    }
}

/// Pass 1: inspect every `use` tree, recording direct forbidden imports and any local
/// module alias bound to `scx_num::error` (`use scx_num::error;` or `use scx_num::error as err;`).
struct UseCollector {
    hits: Vec<(usize, String)>,
    error_aliases: BTreeSet<String>,
}

impl UseCollector {
    fn walk_use(&mut self, tree: &syn::UseTree, prefix: &mut Vec<String>) {
        match tree {
            syn::UseTree::Path(p) => {
                prefix.push(ident_str(&p.ident));
                self.walk_use(&p.tree, prefix);
                prefix.pop();
            }
            syn::UseTree::Name(n) => {
                let name = ident_str(&n.ident);
                if prefix.as_slice() == ["scx_num", "error"] && is_moved_error_item(&name) {
                    self.hits.push((
                        n.ident.span().start().line,
                        format!("scx_num::error::{name}"),
                    ));
                } else if prefix.as_slice() == ["scx_num"] && name == "error" {
                    self.error_aliases.insert(name);
                }
            }
            syn::UseTree::Rename(r) => {
                let name = ident_str(&r.ident);
                if prefix.as_slice() == ["scx_num", "error"] && is_moved_error_item(&name) {
                    self.hits.push((
                        r.ident.span().start().line,
                        format!("scx_num::error::{name}"),
                    ));
                } else if prefix.as_slice() == ["scx_num"] && name == "error" {
                    self.error_aliases.insert(ident_str(&r.rename));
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

impl<'ast> Visit<'ast> for UseCollector {
    fn visit_item_use(&mut self, node: &'ast syn::ItemUse) {
        let mut prefix = Vec::new();
        self.walk_use(&node.tree, &mut prefix);
    }
}

/// Pass 2: inspect `syn::Path` nodes and macro token streams for `scx_num::error::{ErrorKind, chain}`
/// as well as `<alias>::{ErrorKind, chain}` for any imported `scx_num::error` module alias.
struct PathAndMacroVisitor<'a> {
    error_aliases: &'a BTreeSet<String>,
    hits: Vec<(usize, String)>,
}

impl PathAndMacroVisitor<'_> {
    fn scan_tokens(&mut self, stream: TokenStream) {
        let tokens: Vec<TokenTree> = stream.into_iter().collect();
        for (i, tt) in tokens.iter().enumerate() {
            if let TokenTree::Group(g) = tt {
                self.scan_tokens(g.stream());
                continue;
            }
            let Some((first, _)) = ident_of(Some(tt)) else {
                continue;
            };
            // Match `scx_num::error::ErrorKind` or `scx_num::error::chain`.
            if first == "scx_num"
                && is_colon(tokens.get(i + 1))
                && is_colon(tokens.get(i + 2))
                && let Some((second, _)) = ident_of(tokens.get(i + 3))
                && second == "error"
                && is_colon(tokens.get(i + 4))
                && is_colon(tokens.get(i + 5))
                && let Some((third, line)) = ident_of(tokens.get(i + 6))
                && is_moved_error_item(&third)
            {
                self.hits.push((line, format!("scx_num::error::{third}")));
                continue;
            }
            // Match `<alias>::ErrorKind` or `<alias>::chain` when not preceded by `::`
            // (so `scx_base::error::ErrorKind` is never mistaken for `error::ErrorKind`).
            let preceded_by_colon = i >= 1 && is_colon(tokens.get(i - 1));
            if !preceded_by_colon
                && self.error_aliases.contains(&first)
                && is_colon(tokens.get(i + 1))
                && is_colon(tokens.get(i + 2))
                && let Some((second, line)) = ident_of(tokens.get(i + 3))
                && is_moved_error_item(&second)
            {
                self.hits.push((line, format!("{first}::{second}")));
            }
        }
    }
}

impl<'ast> Visit<'ast> for PathAndMacroVisitor<'_> {
    fn visit_path(&mut self, path: &'ast syn::Path) {
        let mut segs = path.segments.iter();
        if let (Some(a), Some(b)) = (segs.next(), segs.next()) {
            let sa = ident_str(&a.ident);
            let sb = ident_str(&b.ident);
            if sa == "scx_num"
                && sb == "error"
                && let Some(c) = segs.next()
            {
                let sc = ident_str(&c.ident);
                if is_moved_error_item(&sc) {
                    self.hits
                        .push((c.ident.span().start().line, format!("scx_num::error::{sc}")));
                }
            } else if path.leading_colon.is_none()
                && self.error_aliases.contains(&sa)
                && is_moved_error_item(&sb)
            {
                self.hits
                    .push((b.ident.span().start().line, format!("{sa}::{sb}")));
            }
        }
        visit::visit_path(self, path);
    }

    fn visit_macro(&mut self, mac: &'ast syn::Macro) {
        self.scan_tokens(mac.tokens.clone());
        visit::visit_macro(self, mac);
    }
}

/// The 1-based lines in `source` that still reference `scx_num::error::{ErrorKind, chain}`
/// or `scx_num::error::*` (directly, via a module alias, or inside macro arguments).
pub fn old_error_paths(source: &str) -> Result<Vec<(usize, String)>, String> {
    let file = syn::parse_file(source).map_err(|e| format!("parse error: {e}"))?;

    let mut uses = UseCollector {
        hits: Vec::new(),
        error_aliases: BTreeSet::new(),
    };
    uses.visit_file(&file);

    let mut visitor = PathAndMacroVisitor {
        error_aliases: &uses.error_aliases,
        hits: uses.hits,
    };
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
        let src = r"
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
";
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
    fn finds_raw_identifiers_module_aliases_and_macro_paths() {
        let src = r#"
use scx_num::error::r#ErrorKind;
use scx_num::r#error::r#chain as raw_chain;
use scx_num::error;
use scx_num::error as err;

fn f(e: &dyn std::error::Error) -> error::Result<()> {
    let _ = scx_num::error::r#ErrorKind::Refused;
    let _ = error::ErrorKind::Defect;
    let _ = err::chain(e);
    assert_eq!(scx_num::error::ErrorKind::Refused, scx_base::error::ErrorKind::Refused);
    println!("scx_num::error::ErrorKind {}", err::chain(e));
    Ok(())
}
"#;
        let hits = old_error_paths(src).expect("valid rust");
        assert_eq!(
            hits,
            vec![
                (2, "scx_num::error::ErrorKind".to_string()),
                (3, "scx_num::error::chain".to_string()),
                (8, "scx_num::error::ErrorKind".to_string()),
                (9, "error::ErrorKind".to_string()),
                (10, "err::chain".to_string()),
                (11, "scx_num::error::ErrorKind".to_string()),
                (12, "err::chain".to_string()),
            ]
        );
    }

    #[test]
    fn allows_scx_base_and_remaining_scx_num_error_items() {
        let src = r"
use scx_base::error::{ErrorKind, chain};
use scx_num::error::{Invalid, Limit, NumError, NumFailure, Result};

fn g(e: &NumError) -> ErrorKind {
    let _ = chain(e);
    e.kind()
}
";
        assert!(old_error_paths(src).expect("valid rust").is_empty());
    }
}
