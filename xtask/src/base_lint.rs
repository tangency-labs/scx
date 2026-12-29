// Written for solidcorex. Apache-2.0.
//! `cargo xtask lint` rule `base imports`: keep switched crates from importing
//! `scx-base` items through the temporary `scx-num` re-exports (issue #874).
//!
//! While `ErrorKind`, `chain` and the module `budget` remain re-exported from `scx-num`, each
//! crate that finishes switching adds its crate name to [`SWITCHED`] below: a crate switches
//! all of them in one go. Any re-introduced reference to an old path in a switched crate fails
//! `cargo xtask lint`. Once every crate has switched, the re-exports and this check go.
//!
//! It finds the paths written out from `scx_num` in the directories of [`SOURCE_DIRS`]. It
//! resolves no names: one reached through `use scx_num as n;` or `use scx_num::*;` gets by.

use std::fmt::Write as _;
use std::path::Path;

use proc_macro2::{Delimiter, TokenStream, TokenTree};
use syn::ext::IdentExt as _;

use super::{read, rust_files};

/// Crates already switched from `scx_num::error::{ErrorKind, chain}` and `scx_num::budget` to
/// `scx_base::error::{ErrorKind, chain}` and `scx_base::budget`.
pub const SWITCHED: &[&str] = &[];

/// Source subdirectories scanned inside each switched crate (skips any local `target/`).
const SOURCE_DIRS: &[&str] = &["src", "tests", "benches", "examples"];

/// Whether `tokens[i]` and the one after it are both colons.
fn colons(tokens: &[TokenTree], i: usize) -> bool {
    let colon = |i| matches!(tokens.get(i), Some(TokenTree::Punct(p)) if p.as_char() == ':');
    colon(i) && colon(i + 1)
}

/// Adds the forbidden paths of `tokens` to `hits`. `within` is the path a brace group of a
/// `use` tree continues (`scx_num::error::{...}`), empty everywhere else.
fn walk(tokens: TokenStream, within: &[String], hits: &mut Vec<(usize, String)>) {
    let tokens: Vec<TokenTree> = tokens.into_iter().collect();
    let mut path = within.to_vec();
    for (i, token) in tokens.iter().enumerate() {
        let follows = i >= 2 && colons(&tokens, i - 2);
        let part = match token {
            TokenTree::Ident(id) => id.unraw().to_string(),
            TokenTree::Punct(p) if p.as_char() == '*' && (follows || !within.is_empty()) => {
                "*".into()
            }
            TokenTree::Group(g) => {
                let tree = follows && g.delimiter() == Delimiter::Brace;
                walk(g.stream(), if tree { &path } else { &[] }, hits);
                continue;
            }
            TokenTree::Punct(p) if p.as_char() == ':' => continue,
            _ => {
                path = within.to_vec();
                continue;
            }
        };
        if part == "scx_num" {
            // The crate, whatever stands before it: a leading `::` follows a `use`, a `return`
            // or a field's colon as it would follow a segment.
            path.clear();
        } else if !follows {
            path = within.to_vec();
        }
        path.push(part);
        let names: Vec<&str> = path.iter().map(String::as_str).collect();
        let old = match names.as_slice() {
            // The module itself, which `use` alone names: every use through it would go unseen.
            ["scx_num", "error"] => !colons(&tokens, i + 1),
            ["scx_num", "error", item] => matches!(*item, "ErrorKind" | "chain" | "self" | "*"),
            // Moved whole: named once, whatever is taken from it.
            ["scx_num", "budget"] => true,
            _ => false,
        };
        if old {
            hits.push((token.span().start().line, path.join("::")));
        }
    }
}

/// The 1-based lines in `source` that name `ErrorKind` or `chain` under `scx_num::error`, take
/// everything from that module, or import the module itself, and those that name
/// `scx_num::budget`, in macro arguments as well.
///
/// Read token by token, not as syntax, so a macro's arguments are read as all else is. No scope is
/// followed: with the module's own import refused, there is no local name to resolve.
pub fn old_paths(source: &str) -> Result<Vec<(usize, String)>, String> {
    let tokens = source
        .parse::<TokenStream>()
        .map_err(|e| format!("parse error: {e}"))?;
    let mut hits = Vec::new();
    walk(tokens, &[], &mut hits);
    Ok(hits)
}

/// Checks every crate in [`SWITCHED`] under `root`.
pub fn check(root: &Path) -> Result<String, String> {
    let mut bad = String::new();
    let mut files_seen = 0;
    for &krate in SWITCHED {
        let dir = root.join("crates").join(krate);
        if !dir.is_dir() {
            let _ = writeln!(bad, "SWITCHED lists missing crate directory: {krate}");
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
            let hits = old_paths(&read(f)?).map_err(|e| format!("{shown}: {e}"))?;
            for (line, path) in hits {
                let _ = writeln!(
                    bad,
                    "{shown}:{line}: switched crate `{krate}` still uses `{path}` (it is in `scx_base`)"
                );
            }
        }
    }
    if bad.is_empty() {
        Ok(format!(
            "base imports: {} switched crates, {files_seen} files checked",
            SWITCHED.len()
        ))
    } else {
        Err(format!("base imports (issue #874):\n{bad}"))
    }
}

#[cfg(test)]
mod tests {
    use super::old_paths;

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
        let hits = old_paths(src).expect("valid rust");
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
    fn finds_raw_identifiers_module_imports_and_macro_paths() {
        let src = r#"
use scx_num::error::r#ErrorKind;
use scx_num::r#error::r#chain as raw_chain;
use scx_num::error;
use scx_num::error as err;
use scx_num::error::{self as e, NumError};
use scx_num::{error, math::Vec3};
fn f(e: &dyn std::error::Error) {
    let _ = ::scx_num::error::r#ErrorKind::Refused;
    assert_eq!(scx_num::error::ErrorKind::Refused, scx_base::error::ErrorKind::Refused);
    println!("scx_num::error::ErrorKind {}", scx_num::error::chain(e));
    made! { use scx_num::error::*; }
    made! { use scx_num::error::{NumError, ErrorKind}; }
    made!(Case { kind: scx_num::error::ErrorKind::Refused });
}
"#;
        let hits = old_paths(src).expect("valid rust");
        let kind = "scx_num::error::ErrorKind";
        let want = [
            (2, kind),
            (3, "scx_num::error::chain"),
            (4, "scx_num::error"),
            (5, "scx_num::error"),
            (6, "scx_num::error::self"),
            (7, "scx_num::error"),
            (9, kind),
            (10, kind),
            (11, "scx_num::error::chain"),
            (12, "scx_num::error::*"),
            (13, kind),
            (14, kind),
        ];
        assert_eq!(hits, want.map(|(line, path)| (line, path.to_string())));
    }

    /// A leading `::` starts a path, whatever word or colon stands before it.
    #[test]
    fn finds_paths_from_the_absolute_root() {
        let kind = "scx_num::error::ErrorKind";
        for (source, want) in [
            ("use ::scx_num::error::ErrorKind;", kind),
            (
                "use ::scx_num::error::{chain, NumError};",
                "scx_num::error::chain",
            ),
            ("use ::scx_num::error;", "scx_num::error"),
            ("use ::{scx_num::error::ErrorKind};", kind),
            ("fn f(k: ::scx_num::error::ErrorKind) {}", kind),
            (
                "fn f() -> K { return ::scx_num::error::ErrorKind::Refused; }",
                kind,
            ),
            ("made!(return ::scx_num::error::ErrorKind::Refused);", kind),
        ] {
            let hits = old_paths(source).expect("valid rust");
            assert_eq!(hits, [(1, want.to_string())], "{source}");
        }
        for source in [
            "use ::scx_num::error::NumError;",
            "use ::scx_num::error::{Limit, NumError};",
            "use ::{scx_num::error::NumError};",
            "fn f(k: ::scx_num::error::NumError) {}",
            "fn f() -> K { return ::scx_num::error::NumError::failed(a, b); }",
            "use ::scx_base::error::{ErrorKind, chain};",
            "fn f(k: ::scx_base::error::ErrorKind) {}",
        ] {
            let hits = old_paths(source).expect("valid rust");
            assert!(hits.is_empty(), "{source}: {hits:?}");
        }
    }

    /// Every way to the budget's old module is found, once each.
    #[test]
    fn finds_the_old_budget_module() {
        let src = r"
use scx_num::budget::{Budget, Stop};
use scx_num::budget;
use scx_num::budget as work;
use ::scx_num::r#budget::*;
use scx_num::{budget::{Budget as B, Stop}, error::{NumError, chain}, math::Vec3};
fn f(b: &mut scx_num::budget::Budget) {
    made!(scx_num::budget::Stop::new());
}
";
        let hits = old_paths(src).expect("valid rust");
        let budget = "scx_num::budget";
        let want = [
            (2, budget),
            (3, budget),
            (4, budget),
            (5, budget),
            (6, budget),
            (6, "scx_num::error::chain"),
            (7, budget),
            (8, budget),
        ];
        assert_eq!(hits, want.map(|(line, path)| (line, path.to_string())));
        let src = r"
use scx_base::budget::{self, Budget, Stop};
use scx_num::{interval, units::Length};
// scx_num::budget in a comment is ignored.
fn f(budget: &mut Budget) -> bool {
    budget.charge(1).is_ok() && budget::Stop::new().is_set()
}
";
        assert!(old_paths(src).expect("valid rust").is_empty());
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

mod own {
    use scx_base::error;
    use scx_num::{math::*, units};

    fn h(n: f64) -> scx_num::error::Result<f64> {
        let _ = error::ErrorKind::Refused;
        Ok(2.0 * n * units::Length::ZERO.mm())
    }
}
";
        assert!(old_paths(src).expect("valid rust").is_empty());
    }
}
