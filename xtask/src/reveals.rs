// Written for solidcorex. Apache-2.0.
//! The ratchet on reading an `Accuracy`'s number.
//!
//! Kernel code decides through `Accuracy`'s named methods (`covers`, `exceeds`, `short_of`,
//! `finer_than`, `settled`) and combines through its operators (`max`, `+`, `scaled`), so
//! every decision that depends on an accuracy says what it decides. Two kinds of call still
//! let a number out, and this census counts both per library crate in non-test code
//! (`#[cfg(test)]`, `#[test]` drop out wherever they stand; `tests/` is not read):
//!
//! - `reveal_length(..)`: the bound itself;
//! - `lowest(x)` and `highest(x)`: the ends of the range a measured value may stand for.
//!   Matched by name: a method call with one argument, or a path ending
//!   `Accuracy::lowest` / `Accuracy::highest`.
//!
//! Calls inside macros count where the tokens read `reveal_length` or `.lowest(..)` /
//! `.highest(..)`. [`RATCHET`] holds the counts, which may only go down: `cargo xtask lint`
//! fails where a crate is above it, and `cargo xtask accuracy-ratchet` lowers it.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use proc_macro2::{TokenStream, TokenTree};
use syn::ext::IdentExt as _;
use syn::visit::{self, Visit};

use crate::pin_ledger::{child_dir, is_test, path_attr};
use crate::{Role, layer_roles, read};

const RATCHET: &str = "xtask/accuracy-reveals.txt";

/// One crate's counts.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct Count {
    reveals: usize,
    ranges: usize,
}

struct Walk {
    dir: PathBuf,
    file: PathBuf,
    count: Count,
    errors: Vec<String>,
}

impl Walk {
    fn module(&mut self, file: PathBuf) {
        let ast = match read(&file)
            .and_then(|t| syn::parse_file(&t).map_err(|e| format!("{}: {e}", file.display())))
        {
            Ok(a) => a,
            Err(e) => return self.errors.push(e),
        };
        if is_test(&ast.attrs) {
            return;
        }
        let dir = std::mem::replace(&mut self.dir, child_dir(&file));
        let file = std::mem::replace(&mut self.file, file);
        self.visit_file(&ast);
        self.dir = dir;
        self.file = file;
    }

    fn tokens(&mut self, ts: TokenStream) {
        let ts: Vec<TokenTree> = ts.into_iter().collect();
        for (i, t) in ts.iter().enumerate() {
            match t {
                TokenTree::Group(g) => self.tokens(g.stream()),
                TokenTree::Ident(id) if id == "reveal_length" => self.count.reveals += 1,
                TokenTree::Ident(id) if id == "lowest" || id == "highest" => {
                    let dot = i > 0
                        && matches!(ts.get(i - 1), Some(TokenTree::Punct(p)) if p.as_char() == '.');
                    let args = matches!(ts.get(i + 1), Some(TokenTree::Group(g))
                        if g.delimiter() == proc_macro2::Delimiter::Parenthesis
                            && !g.stream().is_empty());
                    if dot && args {
                        self.count.ranges += 1;
                    }
                }
                _ => {}
            }
        }
    }
}

fn item_test(i: &syn::Item) -> bool {
    match i {
        syn::Item::Fn(x) => is_test(&x.attrs),
        syn::Item::Impl(x) => is_test(&x.attrs),
        syn::Item::Mod(x) => is_test(&x.attrs),
        syn::Item::Const(x) => is_test(&x.attrs),
        syn::Item::Static(x) => is_test(&x.attrs),
        syn::Item::Trait(x) => is_test(&x.attrs),
        syn::Item::Macro(x) => is_test(&x.attrs),
        _ => false,
    }
}

impl<'a> Visit<'a> for Walk {
    fn visit_item(&mut self, i: &'a syn::Item) {
        if !item_test(i) {
            visit::visit_item(self, i);
        }
    }

    fn visit_item_mod(&mut self, m: &'a syn::ItemMod) {
        let name = m.ident.unraw().to_string();
        let at = path_attr(&m.attrs);
        if let Some((_, items)) = &m.content {
            let dir = self.dir.join(at.unwrap_or(name));
            let dir = std::mem::replace(&mut self.dir, dir);
            for i in items {
                self.visit_item(i);
            }
            self.dir = dir;
            return;
        }
        let target = if let Some(at) = at {
            self.file.parent().unwrap_or(&self.dir).join(at)
        } else {
            let flat = self.dir.join(format!("{name}.rs"));
            if flat.exists() {
                flat
            } else {
                self.dir.join(&name).join("mod.rs")
            }
        };
        self.module(target);
    }

    fn visit_impl_item_fn(&mut self, f: &'a syn::ImplItemFn) {
        if !is_test(&f.attrs) {
            visit::visit_impl_item_fn(self, f);
        }
    }

    fn visit_expr_method_call(&mut self, m: &'a syn::ExprMethodCall) {
        if m.method == "reveal_length" {
            self.count.reveals += 1;
        } else if (m.method == "lowest" || m.method == "highest") && m.args.len() == 1 {
            self.count.ranges += 1;
        }
        visit::visit_expr_method_call(self, m);
    }

    fn visit_expr_path(&mut self, e: &'a syn::ExprPath) {
        let segs: Vec<String> = e
            .path
            .segments
            .iter()
            .map(|s| s.ident.to_string())
            .collect();
        match segs.as_slice() {
            [.., f] if f == "reveal_length" => self.count.reveals += 1,
            [.., t, f] if t == "Accuracy" && (f == "lowest" || f == "highest") => {
                self.count.ranges += 1;
            }
            _ => {}
        }
        visit::visit_expr_path(self, e);
    }

    fn visit_macro(&mut self, m: &'a syn::Macro) {
        self.tokens(m.tokens.clone());
    }
}

/// Each library crate's counts.
fn census(root: &Path) -> Result<BTreeMap<String, Count>, String> {
    let mut out = BTreeMap::new();
    let mut errors = Vec::new();
    let libs = layer_roles(root)?
        .roles
        .into_iter()
        .filter(|(_, r)| matches!(r, Role::Library(_)))
        .map(|(c, _)| c);
    for krate in libs {
        let mut w = Walk {
            dir: PathBuf::new(),
            file: PathBuf::new(),
            count: Count::default(),
            errors: Vec::new(),
        };
        w.module(root.join("crates").join(&krate).join("src/lib.rs"));
        errors.extend(w.errors);
        out.insert(krate, w.count);
    }
    if errors.is_empty() {
        Ok(out)
    } else {
        Err(format!("accuracy-reveals:\n  {}", errors.join("\n  ")))
    }
}

/// The ratchet file's counts (a crate it does not list holds 0 and 0).
fn ratchet(text: &str) -> Result<BTreeMap<String, Count>, String> {
    let mut out = BTreeMap::new();
    for line in text.lines() {
        let line = line.split('#').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        let w: Vec<&str> = line.split_whitespace().collect();
        let [krate, reveals, ranges] = w.as_slice() else {
            return Err(format!("{RATCHET}: not `crate reveals ranges`: {line}"));
        };
        let n = |v: &str| {
            v.parse::<usize>()
                .map_err(|e| format!("{RATCHET}: {line}: {e}"))
        };
        out.insert(
            (*krate).to_string(),
            Count {
                reveals: n(reveals)?,
                ranges: n(ranges)?,
            },
        );
    }
    Ok(out)
}

fn ratchet_text(census: &BTreeMap<String, Count>) -> String {
    let mut out = String::from(
        "# Written for solidcorex. The ratchet on reading an Accuracy's number (`cargo xtask lint`;\n\
         # xtask reveals.rs): per library crate, its non-test calls of `Accuracy::reveal_length`\n\
         # and of `lowest` / `highest` (a range's ends). The counts may only go down:\n\
         # `cargo xtask accuracy-ratchet` lowers them.\n\
         # crate reveals ranges\n",
    );
    for (k, c) in census.iter().filter(|(_, c)| **c != Count::default()) {
        let _ = writeln!(out, "{k} {} {}", c.reveals, c.ranges);
    }
    out
}

/// The crates above the ratchet `held`, and whether any is below it.
fn over(census: &BTreeMap<String, Count>, held: &BTreeMap<String, Count>) -> (Vec<String>, bool) {
    let mut out = Vec::new();
    let mut below = false;
    for (k, c) in census {
        let h = held.get(k).copied().unwrap_or_default();
        if c.reveals > h.reveals {
            out.push(format!(
                "{k}: {} calls of `reveal_length` (ratchet {}): decide through `covers`, \
                 `exceeds`, `short_of`, `finer_than` or `settled`, combine through `max`, `+` \
                 or `scaled`",
                c.reveals, h.reveals
            ));
        }
        if c.ranges > h.ranges {
            out.push(format!(
                "{k}: {} calls of `lowest` / `highest` (ratchet {}): compare the accuracies \
                 instead where you can",
                c.ranges, h.ranges
            ));
        }
        below |= c.reveals < h.reveals || c.ranges < h.ranges;
    }
    (out, below)
}

fn totals(census: &BTreeMap<String, Count>) -> String {
    let (r, g) = census
        .values()
        .fold((0, 0), |(r, g), c| (r + c.reveals, g + c.ranges));
    format!("{r} reveals, {g} range ends")
}

/// The part of `cargo xtask lint`: no crate reads more numbers than its ratchet allows.
pub(crate) fn check(root: &Path) -> Result<String, String> {
    let found = census(root)?;
    let held = ratchet(&read(&root.join(RATCHET))?)?;
    let (over, below) = over(&found, &held);
    if !over.is_empty() {
        return Err(format!("accuracy-reveals:\n  {}", over.join("\n  ")));
    }
    let lower = if below {
        "; below the ratchet: run `cargo xtask accuracy-ratchet` to lower it"
    } else {
        ""
    };
    Ok(format!("accuracy-reveals: {}{lower}", totals(&found)))
}

/// `cargo xtask accuracy-ratchet`: lowers the ratchet to the census where it is lower;
/// refuses where it is higher (the same check as the lint).
pub(crate) fn run(root: &Path) -> Result<String, String> {
    let found = census(root)?;
    let path = root.join(RATCHET);
    let held = ratchet(&read(&path)?)?;
    let (over, _) = over(&found, &held);
    if !over.is_empty() {
        return Err(format!("accuracy-reveals:\n  {}", over.join("\n  ")));
    }
    fs::write(&path, ratchet_text(&found)).map_err(|e| format!("{RATCHET}: {e}"))?;
    Ok(format!("accuracy-ratchet: {}", totals(&found)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    fn counted(text: &str) -> Count {
        let mut w = Walk {
            dir: PathBuf::new(),
            file: PathBuf::new(),
            count: Count::default(),
            errors: Vec::new(),
        };
        w.visit_file(&syn::parse_file(text).unwrap());
        w.count
    }

    #[test]
    fn calls_count_outside_tests_and_in_macros() {
        let c = counted(
            "fn a(x: Accuracy) -> f64 { x.reveal_length().mm() }
             fn b(v: Option<Accuracy>) { v.map(Accuracy::reveal_length); }
             fn c(x: Accuracy, d: Length) -> Length { x.lowest(d) + Accuracy::highest(x, d) }
             fn d(e: &Repair) -> EdgeId { e.lowest() }
             fn e(x: Accuracy) { debug_assert!(x.reveal_length().mm() >= 0.0, \"{}\", x.lowest(L)); }
             #[cfg(test)] mod t { fn f(x: Accuracy) { x.reveal_length(); } }
             #[test] fn g() { A.reveal_length(); }
             impl S { #[cfg(test)] fn h() { A.reveal_length(); } }",
        );
        assert_eq!(
            c,
            Count {
                reveals: 3,
                ranges: 3
            }
        );
    }

    #[test]
    fn the_ratchet_only_goes_down() {
        let held = ratchet("# c\nscx-a 3 1\n\nscx-b 0 2 # note\n").unwrap();
        let mut now = held.clone();
        assert_eq!(over(&now, &held), (vec![], false));
        now.insert(
            "scx-a".into(),
            Count {
                reveals: 2,
                ranges: 1,
            },
        );
        assert_eq!(over(&now, &held), (vec![], true));
        now.insert(
            "scx-c".into(),
            Count {
                reveals: 1,
                ranges: 0,
            },
        );
        assert_eq!(over(&now, &held).0.len(), 1);
        assert!(ratchet("scx-a 3\n").is_err());
        assert_eq!(ratchet(&ratchet_text(&held)).unwrap(), held);
    }
}
