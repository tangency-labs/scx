// Written for solidcorex. Apache-2.0.
//! The ledger of the Sampled tier (04 §1, 12-01; research 80 `UK1`, 88 `PF845`): what a later
//! builder needs to come back and prove each `Owed` kind. All of it is read from the code.
//!
//! `cargo xtask sampled-ledger [--check]` writes it into `docs/05-status.md` between
//! `<!-- sampled-ledger:begin -->` and `<!-- sampled-ledger:end -->`, one entry a kind:
//!
//! - the **proof** owed: the text after `Owed: ` in the kind's doc (`scx-num`'s
//!   `cert/owed/<Name>.md`, the kind declared in the table `cert/owed.rs`);
//! - the **pin method** the port follows (`Owed::pin_method`), with its file and line from
//!   the pin function ledger (`docs/research/88-data/pin_fn_ledger.tsv`);
//! - the **sites**: every expression of a library crate that names the kind, however it is
//!   written (`owed: Owed::X`, `Some(Owed::X)`, `built(Owed::X)`, a retry's
//!   `cx.scratch.owe(Owed::X, ..)`), with its function;
//! - the **cases**: the count-file lines (`crates/scx-difftest/tests/diff/*_count.txt`) holding
//!   `built sampled` and `owed=X`;
//! - for a kind with no site, why it stays: the text after `Unused: ` in the variant's doc.
//!
//! The sites are found in the parsed modules of each library, followed from its `lib.rs`, so
//! test code (`#[cfg(test)]`, `#[test]`) drops out wherever it stands. Patterns, the operands
//! of `==` and `!=`, and the arguments of `matches!` and the assert macros read a kind and do
//! not give it. `cert.rs` and the record's name mappings (`scx-record`'s `body.rs`) are left
//! out. A use that would hide a site from the scan (importing a kind, renaming `Owed`, or
//! choosing a kind by `Owed::ALL` or `Owed::from_name`) is an error.
//!
//! **What it cannot see.** Sampled code that names no kind; which of a kind's sites a case
//! went through; a module a macro declares; and an expression that only compares by a method
//! (`kinds.contains(&Owed::X)`) is listed as a site.
//!
//! [`check`] is the part of `cargo xtask lint`: every kind has a proof, an exact pin method,
//! and a site or a reason to have none, and no case owes a kind without a site. `--check`
//! compares the written block instead; no gate runs it (docs may lag, 04's docs-drift rule).
//!
//! **The typed boundary** (scx-num `cert::Owing`; the sampled-boundary spec). A site written
//! through the typed forms gives its kind as the first argument of `Owing::sampled(..)` or
//! `sampled(..)`, inside the closure of `Owing::of(..)`, or as a debt paid with `owe_at(..)`
//! (`Debts`). Any other site but a retry's tag is an old one, and the census counts it per
//! crate, with every `Option<Owed>` written as a field's type or a function's return type;
//! [`RATCHET`] holds the counts, which may only go down (`cargo xtask owed-ratchet` lowers
//! them). The lints:
//!
//! - L1: no answer of a function returning `Owing` is dropped by `let _ =` or `drop(..)`
//!   (`Owing::abandon` names the choice); the compiler's `let_underscore_must_use` covers the
//!   rest.
//! - L2/L3: the ratchet.
//! - P2: a function marked `#[proof_owed(Owed::X)]` (scx-marks) builds no proof and no exact
//!   answer (`Proved`, `Owing::exact`, `Owing::of`) and gives `X` through `Owing::sampled` or
//!   `sampled(..)`. Its sites of `X` are listed **always** sampled; a site inside `Owing::of`
//!   is listed **conditional**.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use proc_macro2::{TokenStream, TokenTree};
use syn::ext::IdentExt as _;
use syn::spanned::Spanned as _;
use syn::visit::{self, Visit};

use crate::pin_ledger::{child_dir, is_test, path_attr};
use crate::{Role, layer_roles, read};

const BEGIN: &str = "<!-- sampled-ledger:begin -->";
const END: &str = "<!-- sampled-ledger:end -->";
/// The table of kinds, one line each, and the directory of their docs (`<Name>.md`).
const TABLE: &str = "crates/scx-num/src/cert/owed.rs";
const DOCS: &str = "crates/scx-num/src/cert/owed";
/// Files that name every kind without giving one: the definition and the wire mappings.
const NOT_SITES: &[&str] = &[
    "scx-num/src/cert.rs",
    "scx-num/src/cert/owing.rs",
    "scx-record/src/body.rs",
];
/// The retry tags, which the census leaves out: a retry is noted in the scratch by its own
/// rule (`Scratch::owe`, each retry declared at its site), not paid as a sampled answer.
const RETRIES: &[&str] = &["PinRetry", "ScxRetry"];
/// The census of old-form sites and `Option<Owed>` types per crate, which may only go down.
const RATCHET: &str = "xtask/owed-ratchet.txt";
const PIN_FNS: &str = "docs/research/88-data/pin_fn_ledger.tsv";
/// The pin method of a kind the pin has no twin for (`ScxRetry`: a retry scx added itself);
/// its sites name what they fall back to instead.
const NO_PIN: &str = "none";

/// One kind as the table declares it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct Kind {
    name: String,
    /// The text after `Owed: ` in its doc, on one line.
    proof: String,
    /// The text after `Unused: `, on one line; empty where the doc has none.
    unused: String,
    /// Its arm of `pin_method`.
    pin: String,
}

/// `doc` on one line, its links to code shown as the code alone.
fn plain(doc: &str) -> String {
    doc.split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .replace("[`", "`")
        .replace("`]", "`")
}

/// The kinds the table `text` (`cert/owed.rs`) declares, in order, each doc read by `doc`
/// from its name (`cert/owed/<Name>.md`).
fn kinds(text: &str, doc: impl Fn(&str) -> Result<String, String>) -> Result<Vec<Kind>, String> {
    let ast = syn::parse_file(text).map_err(|e| format!("{TABLE}: {e}"))?;
    let table = ast
        .items
        .iter()
        .find_map(|i| match i {
            syn::Item::Macro(m) if m.mac.path.is_ident("owed_kinds") => Some(&m.mac),
            _ => None,
        })
        .ok_or_else(|| format!("{TABLE}: no owed_kinds! table"))?;
    let mut out = Vec::new();
    let mut entry: Vec<TokenTree> = Vec::new();
    for t in table.tokens.clone() {
        if !matches!(&t, TokenTree::Punct(p) if p.as_char() == ';') {
            entry.push(t);
            continue;
        }
        let (Some(TokenTree::Ident(name)), Some(TokenTree::Literal(pin))) =
            (entry.first(), entry.last())
        else {
            return Err(format!(
                "{TABLE}: an entry is not `Name = code, \"word\", \"pin\";`"
            ));
        };
        let name = name.to_string();
        let pin = syn::parse_str::<syn::LitStr>(&pin.to_string())
            .map_err(|e| format!("{TABLE}: {name}'s pin method: {e}"))?
            .value();
        let doc = plain(&doc(&name)?);
        let (head, unused) = doc.split_once("Unused: ").unwrap_or((&doc, ""));
        let proof = head.split_once("Owed: ").map_or("", |(_, p)| p);
        out.push(Kind {
            proof: proof.trim().to_string(),
            unused: unused.trim().to_string(),
            pin,
            name,
        });
        entry.clear();
    }
    Ok(out)
}

/// Each function of the pin by key: its file under `solidcore/crates/` and its line.
fn pin_fns(root: &Path) -> Result<BTreeMap<String, String>, String> {
    Ok(read(&root.join(PIN_FNS))?
        .lines()
        .skip(1)
        .filter_map(|l| {
            let mut c = l.split('\t');
            let (key, krate, file, line) = (c.next()?, c.next()?, c.next()?, c.next()?);
            Some((key.to_string(), format!("{krate}/src/{file}:{line}")))
        })
        .collect())
}

/// Whether `pin` names a function of the application beside the pin:
/// `crates/<crate>/src/<file>.rs::<fn>`.
fn app_fn(pin: &str) -> bool {
    pin.strip_prefix("crates/")
        .and_then(|p| p.split_once("/src/"))
        .and_then(|(krate, rest)| Some((krate, rest.split_once(".rs::")?)))
        .is_some_and(|(krate, (file, name))| {
            !krate.is_empty()
                && !file.is_empty()
                && !name.is_empty()
                && name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_')
        })
}

/// The sites of one library crate.
struct Scan {
    /// The `crates` directory.
    crates: PathBuf,
    /// The file being read and the directory its module's children live in.
    file: PathBuf,
    dir: PathBuf,
    /// The functions and constants around the node, outermost first.
    within: Vec<String>,
    /// The `#[proof_owed]` mark of each function around the node, as `within`.
    marks: Vec<Mark>,
    /// The typed forms around the node, outermost first.
    forms: Vec<Form>,
    sites: BTreeMap<String, Vec<String>>,
    errors: Vec<String>,
    /// Old-form sites ([`Form`] none) and `Option<Owed>` types in this crate.
    census: Census,
    /// The functions returning an `Owing`, by name.
    owing_fns: BTreeSet<String>,
    /// Each answer dropped by `let _ =` or `drop(..)`: where, and the function that gave it.
    drops: Vec<(String, String)>,
}

/// A typed form a kind is given through.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Form {
    /// The first argument of `Owing::sampled(..)` or `sampled(..)`.
    Sampled,
    /// Inside `Owing::of(..)`.
    Of,
    /// A debt paid: `owe_at(..)`.
    Pay,
}

/// A function's `#[proof_owed]` mark.
#[derive(Debug, Clone, Default)]
struct Mark {
    /// The kind it names; `None` for an unmarked function or a constant.
    kind: Option<String>,
    /// Whether it gave that kind through `Owing::sampled` or `sampled(..)`.
    gave: bool,
}

/// One crate's old-form sites and `Option<Owed>` types.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct Census {
    old_sites: usize,
    option_owed: usize,
}

impl Scan {
    fn rel(&self) -> String {
        self.file
            .strip_prefix(&self.crates)
            .unwrap_or(&self.file)
            .to_string_lossy()
            .replace('\\', "/")
    }

    fn module(&mut self, file: PathBuf) -> Result<(), String> {
        let text = read(&file)?;
        let ast = syn::parse_file(&text).map_err(|e| format!("{}: {e}", file.display()))?;
        if ast.attrs.iter().any(|a| is_test(std::slice::from_ref(a))) {
            return Ok(());
        }
        let dir = child_dir(&file);
        let file = std::mem::replace(&mut self.file, file);
        let dir = std::mem::replace(&mut self.dir, dir);
        if !NOT_SITES.contains(&self.rel().as_str()) {
            self.visit_file(&ast);
        }
        self.file = file;
        self.dir = dir;
        Ok(())
    }

    fn named(&mut self, line: usize, name: &str) {
        let at = format!("{}:{line}", self.rel());
        if name == "ALL" || name == "from_name" {
            self.errors.push(format!(
                "{at}: Owed::{name} in library code hides which kind is given; name the kind"
            ));
        } else if name.starts_with(char::is_uppercase) {
            let within = self.within.last().map_or("", String::as_str);
            let mark = self.marks.last_mut();
            let always = mark.is_some_and(|m| {
                let named = m.kind.as_deref() == Some(name);
                m.gave |= named && self.forms.last() == Some(&Form::Sampled);
                named
            });
            let tag = if always {
                ", always"
            } else if self.forms.contains(&Form::Of) {
                ", conditional"
            } else {
                ""
            };
            // a retry's tag has its own rule (an RD row, `Owed::PinRetry`/`ScxRetry` noted in
            // the scratch), not the boundary's
            if self.forms.is_empty() && !RETRIES.contains(&name) {
                self.census.old_sites += 1;
            }
            // No line: the block changes only when a site does, not when code above it moves.
            let site = format!("{} ({within}{tag})", self.rel());
            self.sites.entry(name.to_string()).or_default().push(site);
        }
    }

    /// Visits `args` inside `form` where there is one.
    fn args<'a>(&mut self, form: Option<Form>, args: impl IntoIterator<Item = &'a syn::Expr>) {
        if let Some(f) = form {
            self.forms.push(f);
        }
        for a in args {
            self.visit_expr(a);
        }
        if form.is_some() {
            self.forms.pop();
        }
    }

    /// An answer dropped by `let _ =` or `drop(..)`: an error where it is built right there,
    /// else noted with the function that gave it, which is an error if that one returns an
    /// `Owing` ([`sites`] decides once every crate is read).
    fn dropped(&mut self, e: &syn::Expr, line: usize) {
        let at = format!("{}:{line}", self.rel());
        match e {
            syn::Expr::Try(t) => self.dropped(&t.expr, line),
            syn::Expr::Paren(p) => self.dropped(&p.expr, line),
            syn::Expr::Call(c) => {
                if let syn::Expr::Path(p) = &*c.func {
                    let segs: Vec<String> = p
                        .path
                        .segments
                        .iter()
                        .map(|s| s.ident.to_string())
                        .collect();
                    if segs.iter().any(|s| s == "Owing") || typed_sampled(&segs, &c.args) {
                        self.errors.push(format!(
                            "{at}: L1: a sampled answer is dropped; pay it, carry it, or \
                             `abandon()` a candidate not chosen"
                        ));
                    } else if let Some(name) = segs.last() {
                        self.drops.push((at, name.clone()));
                    }
                }
            }
            syn::Expr::MethodCall(m) => self.drops.push((at, m.method.to_string())),
            _ => {}
        }
    }

    /// Enters a function: its name and its `#[proof_owed]` mark, then P2 on the way out.
    fn function(
        &mut self,
        sig: &syn::Signature,
        attrs: &[syn::Attribute],
        f: impl FnOnce(&mut Self),
    ) {
        let name = sig.ident.to_string();
        if let syn::ReturnType::Type(_, ty) = &sig.output
            && names(ty, "Owing")
        {
            self.owing_fns.insert(name.clone());
        }
        let kind = attrs.iter().find_map(proof_owed);
        self.marks.push(Mark {
            kind: kind.clone(),
            gave: false,
        });
        self.inside(name.clone(), f);
        let mark = self.marks.pop().unwrap_or_default();
        if let Some(k) = kind
            && !mark.gave
        {
            let at = format!("{}:{}", self.rel(), sig.ident.span().start().line);
            self.errors.push(format!(
                "{at}: P2: {name} is #[proof_owed(Owed::{k})] and gives no \
                 `Owing::sampled(Owed::{k}, ..)`"
            ));
        }
    }

    /// `Owed::X` in a macro's tokens, which syn does not parse.
    fn tokens(&mut self, ts: TokenStream) {
        let ts: Vec<TokenTree> = ts.into_iter().collect();
        for (i, t) in ts.iter().enumerate() {
            match t {
                TokenTree::Group(g) => self.tokens(g.stream()),
                TokenTree::Ident(id) if id == "Owed" => {
                    if let Some(
                        [
                            TokenTree::Punct(a),
                            TokenTree::Punct(b),
                            TokenTree::Ident(kind),
                        ],
                    ) = ts.get(i + 1..i + 4)
                        && a.as_char() == ':'
                        && b.as_char() == ':'
                    {
                        self.named(kind.span().start().line, &kind.to_string());
                    }
                }
                _ => {}
            }
        }
    }

    /// Reports an import that would let a kind be named without `Owed::`.
    fn import(&mut self, tree: &syn::UseTree, line: usize) {
        let what = match tree {
            syn::UseTree::Path(p) if p.ident == "Owed" => "imports from Owed",
            syn::UseTree::Rename(r) if r.ident == "Owed" => "renames Owed",
            syn::UseTree::Path(p) => return self.import(&p.tree, line),
            syn::UseTree::Group(g) => {
                for t in &g.items {
                    self.import(t, line);
                }
                return;
            }
            _ => return,
        };
        let at = format!("{}:{line}", self.rel());
        self.errors
            .push(format!("{at}: {what}, so its kinds' sites are not found"));
    }

    fn inside(&mut self, name: String, f: impl FnOnce(&mut Self)) {
        self.within.push(name);
        f(self);
        self.within.pop();
    }

    fn constant(&mut self, name: String, f: impl FnOnce(&mut Self)) {
        self.marks.push(Mark::default());
        self.inside(name, f);
        self.marks.pop();
    }
}

/// The kind a `#[proof_owed(Owed::X)]` attribute names.
fn proof_owed(a: &syn::Attribute) -> Option<String> {
    if a.path().segments.last()?.ident != "proof_owed" {
        return None;
    }
    let syn::Meta::List(l) = &a.meta else {
        return None;
    };
    let t = l.tokens.to_string().replace(' ', "");
    t.strip_prefix("Owed::").map(str::to_string)
}

/// Whether `ty` names `ident` anywhere (`Result<Option<Owing<T>>, E>` names `Owing`).
fn names(ty: &syn::Type, ident: &str) -> bool {
    struct Find<'s>(&'s str, bool);
    impl<'a> Visit<'a> for Find<'_> {
        fn visit_path_segment(&mut self, s: &'a syn::PathSegment) {
            self.1 |= s.ident == self.0;
            visit::visit_path_segment(self, s);
        }
    }
    let mut f = Find(ident, false);
    f.visit_type(ty);
    f.1
}

/// How many `Option<Owed>` `ty` holds.
fn option_owed(ty: &syn::Type) -> usize {
    struct Count(usize);
    impl<'a> Visit<'a> for Count {
        fn visit_path_segment(&mut self, s: &'a syn::PathSegment) {
            if s.ident == "Option"
                && let syn::PathArguments::AngleBracketed(a) = &s.arguments
                && a.args.iter().any(|g| {
                    matches!(g, syn::GenericArgument::Type(syn::Type::Path(p))
                        if p.path.segments.last().is_some_and(|l| l.ident == "Owed"))
                })
            {
                self.0 += 1;
            }
            visit::visit_path_segment(self, s);
        }
    }
    let mut c = Count(0);
    c.visit_type(ty);
    c.0
}

/// Whether a call of `segs` with `args` is `Owing::sampled(Owed::X, ..)` or
/// `sampled(Owed::X, ..)`: the typed form, its first argument a kind.
fn typed_sampled<'a>(segs: &[String], args: impl IntoIterator<Item = &'a syn::Expr>) -> bool {
    segs.last().is_some_and(|l| l == "sampled")
        && args.into_iter().next().is_some_and(|a| {
            matches!(a, syn::Expr::Path(p)
                if p.path.segments.iter().rev().nth(1).is_some_and(|s| s.ident == "Owed"))
        })
}

fn item_attrs(i: &syn::Item) -> &[syn::Attribute] {
    match i {
        syn::Item::Const(x) => &x.attrs,
        syn::Item::Fn(x) => &x.attrs,
        syn::Item::Impl(x) => &x.attrs,
        syn::Item::Macro(x) => &x.attrs,
        syn::Item::Mod(x) => &x.attrs,
        syn::Item::Static(x) => &x.attrs,
        syn::Item::Trait(x) => &x.attrs,
        syn::Item::Use(x) => &x.attrs,
        _ => &[],
    }
}

impl<'a> Visit<'a> for Scan {
    fn visit_item(&mut self, i: &'a syn::Item) {
        if !is_test(item_attrs(i)) {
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
        if let Err(e) = self.module(target) {
            self.errors.push(e);
        }
    }

    fn visit_item_fn(&mut self, f: &'a syn::ItemFn) {
        self.function(&f.sig, &f.attrs, |s| visit::visit_item_fn(s, f));
    }

    fn visit_item_const(&mut self, c: &'a syn::ItemConst) {
        self.constant(c.ident.to_string(), |s| visit::visit_item_const(s, c));
    }

    fn visit_item_static(&mut self, c: &'a syn::ItemStatic) {
        self.constant(c.ident.to_string(), |s| visit::visit_item_static(s, c));
    }

    fn visit_impl_item_fn(&mut self, f: &'a syn::ImplItemFn) {
        if !is_test(&f.attrs) {
            self.function(&f.sig, &f.attrs, |s| {
                visit::visit_impl_item_fn(s, f);
            });
        }
    }

    fn visit_impl_item_const(&mut self, c: &'a syn::ImplItemConst) {
        self.constant(c.ident.to_string(), |s| visit::visit_impl_item_const(s, c));
    }

    fn visit_trait_item_fn(&mut self, f: &'a syn::TraitItemFn) {
        self.function(&f.sig, &f.attrs, |s| {
            visit::visit_trait_item_fn(s, f);
        });
    }

    fn visit_field(&mut self, f: &'a syn::Field) {
        self.census.option_owed += option_owed(&f.ty);
        visit::visit_field(self, f);
    }

    fn visit_signature(&mut self, s: &'a syn::Signature) {
        if let syn::ReturnType::Type(_, ty) = &s.output {
            self.census.option_owed += option_owed(ty);
        }
        visit::visit_signature(self, s);
    }

    fn visit_expr_call(&mut self, c: &'a syn::ExprCall) {
        let segs: Vec<String> = match &*c.func {
            syn::Expr::Path(p) => p
                .path
                .segments
                .iter()
                .map(|s| s.ident.to_string())
                .collect(),
            _ => Vec::new(),
        };
        if segs == ["drop"]
            && let Some(a) = c.args.first()
        {
            self.dropped(a, c.func.span().start().line);
        }
        let form = match segs.as_slice() {
            [.., o, f] if o == "Owing" && f == "of" => Some(Form::Of),
            [.., f] if f == "owe_at" => Some(Form::Pay),
            _ if typed_sampled(&segs, &c.args) => Some(Form::Sampled),
            _ => None,
        };
        self.visit_expr(&c.func);
        self.args(form, &c.args);
    }

    fn visit_expr_method_call(&mut self, m: &'a syn::ExprMethodCall) {
        self.visit_expr(&m.receiver);
        let form = (m.method == "owe_at").then_some(Form::Pay);
        self.args(form, &m.args);
    }

    fn visit_item_use(&mut self, u: &'a syn::ItemUse) {
        self.import(&u.tree, u.span().start().line);
    }

    fn visit_pat(&mut self, _: &'a syn::Pat) {}

    /// A kind bound to a name and nothing more (`let _retry = Owed::PinRetry;`) reaches no
    /// record, so no result carries it: an error, not a site. A tag reaches a result through
    /// `cx.scratch.owe(..)`, a `Basis::Sampled`, or a flag returned to a caller that notes it.
    fn visit_local(&mut self, l: &'a syn::Local) {
        if let (syn::Pat::Wild(w), Some(init)) = (&l.pat, &l.init) {
            self.dropped(&init.expr, w.span().start().line);
        }
        if let Some(init) = &l.init
            && let syn::Expr::Path(e) = &*init.expr
            && let Some(of) = e.path.segments.iter().rev().nth(1)
            && of.ident == "Owed"
        {
            let line = e
                .path
                .segments
                .last()
                .map_or(0, |k| k.ident.span().start().line);
            self.errors.push(format!(
                "{}:{line}: a kind bound to a name reaches no result; note it with \
                 `cx.scratch.owe(..)`, record it, or return it to a caller that does",
                self.rel()
            ));
            return;
        }
        visit::visit_local(self, l);
    }

    fn visit_expr_binary(&mut self, b: &'a syn::ExprBinary) {
        if !matches!(b.op, syn::BinOp::Eq(_) | syn::BinOp::Ne(_)) {
            visit::visit_expr_binary(self, b);
        }
    }

    fn visit_expr_path(&mut self, e: &'a syn::ExprPath) {
        if self.marks.last().is_some_and(|m| m.kind.is_some()) {
            let segs: Vec<String> = e
                .path
                .segments
                .iter()
                .map(|s| s.ident.to_string())
                .collect();
            let builds = segs.iter().any(|s| s == "Proved")
                || matches!(segs.as_slice(), [.., o, f] if o == "Owing" && (f == "exact" || f == "of"));
            if builds {
                let within = self.within.last().map_or("", String::as_str);
                let at = format!("{}:{}", self.rel(), e.span().start().line);
                self.errors.push(format!(
                    "{at}: P2: {within} is #[proof_owed] and builds a proof or an exact answer \
                     (`{}`)",
                    segs.join("::")
                ));
            }
        }
        let mut last = e.path.segments.iter().rev();
        if let (Some(kind), Some(of)) = (last.next(), last.next())
            && of.ident == "Owed"
        {
            self.named(kind.ident.span().start().line, &kind.ident.to_string());
        }
    }

    fn visit_macro(&mut self, m: &'a syn::Macro) {
        let name = m.path.segments.last().map(|s| s.ident.to_string());
        let name = name.unwrap_or_default();
        if name != "matches" && !name.starts_with("assert") && !name.starts_with("debug_assert") {
            self.tokens(m.tokens.clone());
        }
    }
}

/// Every site in the crate whose sources are `crates/<krate>/src`, by kind, and every use
/// that hides one.
fn scan(crates: &Path, krate: &str) -> Result<Scan, String> {
    let mut s = Scan::new(crates.to_path_buf(), PathBuf::new());
    s.module(crates.join(krate).join("src/lib.rs"))?;
    Ok(s)
}

impl Scan {
    fn new(crates: PathBuf, file: PathBuf) -> Self {
        Self {
            crates,
            file,
            dir: PathBuf::new(),
            within: Vec::new(),
            marks: Vec::new(),
            forms: Vec::new(),
            sites: BTreeMap::new(),
            errors: Vec::new(),
            census: Census::default(),
            owing_fns: BTreeSet::new(),
            drops: Vec::new(),
        }
    }
}

/// Every site of every library crate, by kind: `crate/src/path.rs (function)`, one entry
/// an expression (a function giving a kind twice is listed twice), and each crate's census.
fn sites(root: &Path) -> Result<Found, String> {
    let mut out: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut census = BTreeMap::new();
    let mut owing_fns = BTreeSet::new();
    let mut drops = Vec::new();
    let mut errors = Vec::new();
    let mut libs: Vec<String> = layer_roles(root)?
        .roles
        .into_iter()
        .filter(|(_, r)| matches!(r, Role::Library(_)))
        .map(|(c, _)| c)
        .collect();
    libs.sort();
    for krate in libs {
        let s = scan(&root.join("crates"), &krate)?;
        for (k, v) in s.sites {
            out.entry(k).or_default().extend(v);
        }
        errors.extend(s.errors);
        census.insert(krate, s.census);
        owing_fns.extend(s.owing_fns);
        drops.extend(s.drops);
    }
    for (at, name) in drops {
        if owing_fns.contains(&name) {
            errors.push(format!(
                "{at}: L1: the sampled answer of {name} (an `Owing`) is dropped; pay it, carry \
                 it, or `abandon()` a candidate not chosen"
            ));
        }
    }
    if errors.is_empty() {
        Ok(Found { sites: out, census })
    } else {
        Err(format!("sampled-ledger:\n  {}", errors.join("\n  ")))
    }
}

/// What the scan of every library found.
struct Found {
    sites: BTreeMap<String, Vec<String>>,
    census: BTreeMap<String, Census>,
}

/// The ratchet file's counts, by crate (a crate it does not list holds 0 and 0).
fn ratchet(text: &str) -> Result<BTreeMap<String, Census>, String> {
    let mut out = BTreeMap::new();
    for line in text.lines() {
        let line = line.split('#').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        let w: Vec<&str> = line.split_whitespace().collect();
        let [krate, old, opt] = w.as_slice() else {
            return Err(format!(
                "{RATCHET}: not `crate old-sites option-owed`: {line}"
            ));
        };
        let n = |v: &str| {
            v.parse::<usize>()
                .map_err(|e| format!("{RATCHET}: {line}: {e}"))
        };
        out.insert(
            (*krate).to_string(),
            Census {
                old_sites: n(old)?,
                option_owed: n(opt)?,
            },
        );
    }
    Ok(out)
}

/// The ratchet file for `census`.
fn ratchet_text(census: &BTreeMap<String, Census>) -> String {
    let mut out = String::from(
        "# Written for solidcorex. The sampled boundary's ratchet (`cargo xtask lint`; xtask ledger.rs):\n\
         # per library crate, its sites that name an `Owed` kind outside the typed forms\n\
         # (`Owing::sampled`, `sampled(..)`, `Owing::of`, `owe_at`) and its `Option<Owed>` fields\n\
         # and return types. The counts may only go down: `cargo xtask owed-ratchet` lowers them.\n\
         # crate old-sites option-owed\n",
    );
    for (k, c) in census.iter().filter(|(_, c)| **c != Census::default()) {
        let _ = writeln!(out, "{k} {} {}", c.old_sites, c.option_owed);
    }
    out
}

/// The crates whose census is above the ratchet `held`, and whether any is below it.
fn over(census: &BTreeMap<String, Census>, held: &BTreeMap<String, Census>) -> (Vec<String>, bool) {
    let mut out = Vec::new();
    let mut below = false;
    for (k, c) in census {
        let h = held.get(k).copied().unwrap_or_default();
        if c.old_sites > h.old_sites {
            out.push(format!(
                "{k}: L2: {} sites name an Owed kind outside the typed forms (ratchet {}): give a \
                 new one through `Owing::sampled`, `sampled(..)`, `Owing::of` or `owe_at`",
                c.old_sites, h.old_sites
            ));
        }
        if c.option_owed > h.option_owed {
            out.push(format!(
                "{k}: L3: {} `Option<Owed>` fields or return types (ratchet {}): carry the answer \
                 as an `Owing<T>`",
                c.option_owed, h.option_owed
            ));
        }
        below |= c.old_sites < h.old_sites || c.option_owed < h.option_owed;
    }
    (out, below)
}

/// `cargo xtask owed-ratchet`: lowers the ratchet to the census where it is lower; refuses
/// where it is higher (the same check as the lint).
pub(crate) fn run_ratchet(root: &Path) -> Result<String, String> {
    let found = sites(root)?;
    let path = root.join(RATCHET);
    let held = ratchet(&read(&path)?)?;
    let (over, _) = over(&found.census, &held);
    if !over.is_empty() {
        return Err(format!("owed-ratchet:\n  {}", over.join("\n  ")));
    }
    fs::write(&path, ratchet_text(&found.census)).map_err(|e| format!("{RATCHET}: {e}"))?;
    Ok(format!("owed-ratchet: {}", census_line(&found.census)))
}

fn census_line(census: &BTreeMap<String, Census>) -> String {
    let (o, p) = census
        .values()
        .fold((0, 0), |(o, p), c| (o + c.old_sites, p + c.option_owed));
    format!("{o} old-form sites, {p} Option<Owed> types")
}

/// Every case, by kind: `count file: key`.
fn cases(root: &Path) -> Result<BTreeMap<String, Vec<String>>, String> {
    let dir = root.join("crates/scx-difftest/tests/diff");
    let mut files: Vec<PathBuf> = fs::read_dir(&dir)
        .map_err(|e| format!("{}: {e}", dir.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.ends_with("_count.txt"))
        })
        .collect();
    files.sort();
    let mut out: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for f in files {
        let name = f
            .file_stem()
            .and_then(|n| n.to_str())
            .unwrap_or("")
            .to_string();
        let text = fs::read_to_string(&f).map_err(|e| format!("{name}: {e}"))?;
        for line in text.lines() {
            if !line.contains(" built sampled ") {
                continue;
            }
            let key = line.split(' ').next().unwrap_or("");
            let kind = line
                .split(' ')
                .find_map(|w| w.strip_prefix("owed="))
                .ok_or_else(|| format!("{name}: `built sampled` without owed=: {line}"))?;
            out.entry(kind.to_string())
                .or_default()
                .push(format!("{name}: {key}"));
        }
    }
    Ok(out)
}

/// What the code says of the Sampled tier.
struct Ledger {
    kinds: Vec<Kind>,
    sites: BTreeMap<String, Vec<String>>,
    census: BTreeMap<String, Census>,
    cases: BTreeMap<String, Vec<String>>,
    pin_fns: BTreeMap<String, String>,
}

impl Ledger {
    fn of(root: &Path) -> Result<Self, String> {
        let found = sites(root)?;
        Ok(Self {
            kinds: kinds(&read(&root.join(TABLE))?, |name| {
                read(&root.join(DOCS).join(format!("{name}.md")))
            })?,
            sites: found.sites,
            census: found.census,
            cases: cases(root)?,
            pin_fns: pin_fns(root)?,
        })
    }

    /// What is missing for a later builder to prove each kind.
    fn faults(&self) -> Vec<String> {
        let mut out = Vec::new();
        for k in &self.kinds {
            let n = &k.name;
            if k.proof.is_empty() {
                out.push(format!("{n}: its doc has no `Owed: ` sentence"));
            }
            if k.pin != NO_PIN && !self.pin_fns.contains_key(&k.pin) && !app_fn(&k.pin) {
                out.push(format!(
                    "{n}: pin_method `{}` is neither a key of {PIN_FNS}, \
                     `crates/<crate>/src/<file>.rs::<fn>` nor `{NO_PIN}`",
                    k.pin
                ));
            }
            match (self.sites.contains_key(n), k.unused.is_empty()) {
                (false, true) => out.push(format!(
                    "{n}: no library code gives it, and its doc has no `Unused: ` reason"
                )),
                (true, false) => out.push(format!(
                    "{n}: its doc says `Unused: `, but library code gives it"
                )),
                _ => {}
            }
        }
        let declared: BTreeSet<&String> = self.kinds.iter().map(|k| &k.name).collect();
        for k in self.sites.keys().filter(|k| !declared.contains(k)) {
            out.push(format!("{k}: a site names it and Owed does not declare it"));
        }
        for k in self.cases.keys().filter(|k| !self.sites.contains_key(*k)) {
            out.push(format!("{k}: count rows owe it, and no site gives it"));
        }
        out
    }

    fn sound(self) -> Result<Self, String> {
        let faults = self.faults();
        if faults.is_empty() {
            Ok(self)
        } else {
            Err(format!("sampled-ledger:\n  {}", faults.join("\n  ")))
        }
    }

    fn counts(&self) -> String {
        let total = |m: &BTreeMap<String, Vec<String>>| m.values().map(Vec::len).sum::<usize>();
        let tagged = |tag: &str| {
            self.sites
                .values()
                .flatten()
                .filter(|s| s.ends_with(&format!(", {tag})")))
                .count()
        };
        format!(
            "{} kinds ({} unused), {} sites ({} always, {} conditional), {} cases",
            self.kinds.len(),
            self.kinds.iter().filter(|k| !k.unused.is_empty()).count(),
            total(&self.sites),
            tagged("always"),
            tagged("conditional"),
            total(&self.cases)
        )
    }

    /// The block between the markers, markers included.
    fn render(&self) -> String {
        let mut b = format!(
            "{BEGIN}\n<!-- Generated by `cargo xtask sampled-ledger`; edit outside the markers. -->\n\n{}.\n",
            self.counts()
        );
        for k in &self.kinds {
            let _ = write!(b, "\n### `{}`\n\n- Proof owed: {}\n", k.name, k.proof);
            let _ = match self.pin_fns.get(&k.pin) {
                Some(at) => writeln!(b, "- Pin method: `{}` (`{at}`)", k.pin),
                None if k.pin == NO_PIN => writeln!(b, "- Pin method: none (no pin twin)"),
                None => writeln!(b, "- Pin method: `{}` (application code)", k.pin),
            };
            if !k.unused.is_empty() {
                let _ = writeln!(b, "- Unused: {}", k.unused);
                continue;
            }
            let list = |m: &BTreeMap<String, Vec<String>>, tick: &str| {
                m.get(&k.name).map_or_else(
                    || "none".to_string(),
                    |v| {
                        format!(
                            "{}: {tick}{}{tick}",
                            v.len(),
                            v.join(&format!("{tick}, {tick}"))
                        )
                    },
                )
            };
            let _ = writeln!(b, "- Sites: {}", list(&self.sites, "`"));
            let _ = writeln!(b, "- Cases: {}", list(&self.cases, ""));
        }
        b.push_str(END);
        b
    }
}

/// Replace the text between `BEGIN` and `END` (inclusive) with `block`.
fn splice(text: &str, block: &str) -> Option<String> {
    let a = text.find(BEGIN)?;
    let e = text.get(a..)?.find(END)? + a + END.len();
    Some(format!("{}{block}{}", text.get(..a)?, text.get(e..)?))
}

/// The part of `cargo xtask lint`: the code's record of the tier is complete. It does not
/// read `docs/05-status.md`.
pub(crate) fn check(root: &Path) -> Result<String, String> {
    let l = Ledger::of(root)?.sound()?;
    let held = ratchet(&read(&root.join(RATCHET))?)?;
    let (over, below) = over(&l.census, &held);
    if !over.is_empty() {
        return Err(format!("owed-ratchet:\n  {}", over.join("\n  ")));
    }
    let lower = if below {
        "; below the ratchet: run `cargo xtask owed-ratchet` to lower it"
    } else {
        ""
    };
    Ok(format!(
        "sampled-ledger: {}; {}{lower}",
        l.counts(),
        census_line(&l.census)
    ))
}

pub(crate) fn run(root: &Path, args: &[String]) -> Result<String, String> {
    let compare = match args {
        [] => false,
        [a] if a == "--check" => true,
        _ => return Err("usage: cargo xtask sampled-ledger [--check]".to_string()),
    };
    let l = Ledger::of(root)?.sound()?;
    let path = root.join("docs/05-status.md");
    let text = read(&path)?;
    let new = splice(&text, &l.render()).ok_or("05-status.md: no sampled-ledger markers")?;
    if compare && new != text {
        return Err("sampled-ledger: 05's block is stale; run `cargo xtask sampled-ledger`".into());
    }
    if new != text {
        fs::write(&path, new).map_err(|e| format!("05-status.md: {e}"))?;
    }
    Ok(format!("sampled-ledger: {}", l.counts()))
}

#[cfg(test)]
mod tests {
    use super::*;

    const DECLARED: &str = r#"
        owed_kinds! {
            A = 0, "a", "k::f";
            B = 3, "b", "k::f";
            C = 1, "c", "blend";
        }
    "#;

    fn declared_doc(name: &str) -> &'static str {
        match name {
            "A" => "A rib. Owed: a bound, as\n[`Owed::B`] owes.\n",
            "B" => "Owed: a curve. Unused: never given.\n",
            _ => "Says nothing.\n",
        }
    }

    fn scanned(text: &str) -> Scan {
        let mut s = Scan::new(PathBuf::new(), PathBuf::from("x/src/lib.rs"));
        s.visit_file(&syn::parse_file(text).expect("parses"));
        s
    }

    #[test]
    fn a_site_is_found_however_it_is_written_and_a_read_is_not_one() {
        let s = scanned(
            r"
            const BASIS: Basis = Basis::Sampled { owed: Owed::A };
            #[cfg(test)]
            mod tests { fn t() { give(Owed::T) } }
            fn after(o: Owed) {
                let m = March { owed: Some(scx_num::cert::Owed::B) };
                built(Owed::C);
                on.then_some(Owed::D);
                let v = vec![Owed::E];
                cx.scratch.owe(Owed::F, Some(at));
                if o == Owed::R || matches!(o, Owed::R) { }
                match o { Owed::R => {} _ => {} }
            }
            impl S { #[cfg(test)] fn t() { give(Owed::T) } }
            ",
        );
        let found: Vec<(&str, &str)> = s
            .sites
            .iter()
            .flat_map(|(k, v)| v.iter().map(move |at| (k.as_str(), at.as_str())))
            .collect();
        assert_eq!(
            found,
            [
                ("A", "x/src/lib.rs (BASIS)"),
                ("B", "x/src/lib.rs (after)"),
                ("C", "x/src/lib.rs (after)"),
                ("D", "x/src/lib.rs (after)"),
                ("E", "x/src/lib.rs (after)"),
                ("F", "x/src/lib.rs (after)"),
            ]
        );
        assert!(s.errors.is_empty());
    }

    #[test]
    fn the_census_counts_old_forms_and_tags_marked_sites() {
        let s = scanned(
            r"
            struct Run { owed: Option<Owed>, at: Vec<(Option<Owed>, u8)> }
            fn old() -> Option<Owed> { Some(Owed::A) }
            fn retry(cx: &mut Cx) { cx.scratch.owe(Owed::PinRetry, None); }
            #[proof_owed(Owed::B)]
            fn marked() -> Owing<u8> { Owing::sampled(Owed::B, 1) }
            fn either(p: bool) -> Owing<u8> { Owing::of(|| (1, (!p).then_some(Owed::C))) }
            fn paid(cx: &mut Cx, e: Entity) { cx.scratch.owe_at(Owed::D, Located::Entity(e)); }
            fn block() -> Owing<u8> { sampled(Owed::E, || 2) }
            ",
        );
        assert!(s.errors.is_empty(), "{:?}", s.errors);
        let at = |k: &str| s.sites.get(k).cloned().unwrap_or_default();
        assert_eq!(at("A"), ["x/src/lib.rs (old)"]);
        assert_eq!(at("B"), ["x/src/lib.rs (marked, always)"]);
        assert_eq!(at("C"), ["x/src/lib.rs (either, conditional)"]);
        assert_eq!(at("D"), ["x/src/lib.rs (paid)"]);
        assert_eq!(at("E"), ["x/src/lib.rs (block)"]);
        // A and nothing else: the retry has its own rule
        assert_eq!(
            s.census,
            Census {
                old_sites: 1,
                option_owed: 3
            }
        );
        assert_eq!(
            s.owing_fns,
            ["block", "either", "marked"]
                .map(str::to_string)
                .into_iter()
                .collect()
        );
    }

    #[test]
    fn a_proof_owed_function_builds_no_proof_and_gives_its_kind() {
        for (text, n) in [
            (
                "#[proof_owed(Owed::B)] fn f() -> Owing<u8> { Owing::sampled(Owed::B, 1) }",
                0,
            ),
            (
                "#[proof_owed(Owed::B)] fn f() -> Owing<u8> { sampled(Owed::B, || 1) }",
                0,
            ),
            (
                "#[proof_owed(Owed::B)] fn f() -> Owing<u8> { Owing::exact(1) }",
                2,
            ),
            (
                "#[proof_owed(Owed::B)] fn f() -> Owing<u8> { Owing::sampled(Owed::C, 1) }",
                1,
            ),
            (
                "#[proof_owed(Owed::B)] fn f(p: bool) -> Owing<u8> { \
                 if p { return Proved::by(m).into_owing(); } Owing::sampled(Owed::B, 1) }",
                1,
            ),
            (
                "impl S { #[proof_owed(Owed::B)] fn f(&self) -> u8 { give(Owed::B) } }",
                1,
            ),
        ] {
            let s = scanned(text);
            assert_eq!(s.errors.len(), n, "{text}: {:?}", s.errors);
            assert!(s.errors.iter().all(|e| e.contains("P2")), "{text}");
        }
    }

    #[test]
    fn a_dropped_sampled_answer_is_an_error() {
        for text in [
            "fn f() { let _ = Owing::sampled(Owed::A, 1); }",
            "fn f() { drop(sampled(Owed::A, || 1)); }",
            "fn f() { let _ = Owing::exact(1); }",
        ] {
            let s = scanned(text);
            assert_eq!(s.errors.len(), 1, "{text}");
            assert!(s.errors.iter().all(|e| e.contains("L1")), "{text}");
        }
        // a call's answer is judged once every crate's Owing functions are known
        let s = scanned("fn f() { let _ = meet(1)?; drop(x.stations()); let _ = other(); }");
        assert!(s.errors.is_empty());
        assert_eq!(
            s.drops.iter().map(|(_, n)| n.as_str()).collect::<Vec<_>>(),
            ["meet", "stations", "other"]
        );
    }

    #[test]
    fn the_ratchet_only_goes_down() {
        let held = ratchet("# c\nscx-a 3 1\n\nscx-b 0 2 # note\n").expect("parses");
        let c = |old_sites, option_owed| Census {
            old_sites,
            option_owed,
        };
        assert_eq!(held.get("scx-a"), Some(&c(3, 1)));
        assert!(ratchet("scx-a 3\n").is_err());
        let now: BTreeMap<String, Census> = [
            ("scx-a".to_string(), c(3, 1)),
            ("scx-b".to_string(), c(0, 2)),
        ]
        .into();
        assert_eq!(over(&now, &held), (Vec::new(), false));
        let lower: BTreeMap<String, Census> = [("scx-a".to_string(), c(2, 1))].into();
        assert_eq!(over(&lower, &held), (Vec::new(), true));
        let new: BTreeMap<String, Census> = [
            ("scx-a".to_string(), c(4, 1)),
            ("scx-c".to_string(), c(0, 1)),
        ]
        .into();
        let (errors, _) = over(&new, &held);
        assert_eq!(errors.len(), 2, "{errors:?}");
        assert_eq!(ratchet(&ratchet_text(&held)).expect("parses"), held);
    }

    #[test]
    fn a_use_that_hides_a_site_is_an_error() {
        for text in [
            "use scx_num::cert::Owed::A;",
            "use scx_num::cert::{Basis, Owed::*};",
            "use scx_num::cert::Owed as Proof;",
            "fn f() { let o = Owed::ALL; }",
            "fn f() { let o = Owed::from_name(n); }",
            "fn f() { let _retry = Owed::PinRetry; }",
            "fn f() { let _retry = scx_num::cert::Owed::PinRetry; }",
        ] {
            assert_eq!(scanned(text).errors.len(), 1, "{text}");
        }
        assert!(
            scanned("use scx_num::cert::{Basis, Owed};")
                .errors
                .is_empty()
        );
    }

    #[test]
    fn a_kind_missing_what_a_prover_needs_is_a_fault() {
        let declared = kinds(DECLARED, |n| Ok(declared_doc(n).to_string())).expect("parses");
        assert_eq!(declared[0].proof, "a bound, as `Owed::B` owes.");
        assert_eq!(declared[1].proof, "a curve.");
        assert_eq!(declared[1].unused, "never given.");
        let at = |k: &str| (k.to_string(), vec!["x/src/lib.rs (f)".to_string()]);
        let mut l = Ledger {
            kinds: declared,
            sites: [at("A")].into(),
            census: BTreeMap::new(),
            cases: BTreeMap::new(),
            pin_fns: [("k::f".to_string(), "k/src/f.rs:9".to_string())].into(),
        };
        // C: no proof, a vague method, no site.
        let faults = l.faults();
        assert_eq!(faults.len(), 3, "{faults:?}");
        assert!(faults.iter().all(|f| f.starts_with("C: ")));
        l.kinds.pop();
        assert!(l.faults().is_empty());
        let b = l.render();
        assert!(b.contains("- Pin method: `k::f` (`k/src/f.rs:9`)"));
        assert!(b.contains("- Sites: 1: `x/src/lib.rs (f)`"));
        assert!(b.contains("- Unused: never given."));
        let doc = format!("a\n{BEGIN}\nold\n{END}\nb\n");
        assert_eq!(splice(&doc, &b), Some(format!("a\n{b}\nb\n")));
        // B given after all, and a case no site gives.
        l.sites.extend([at("B")]);
        l.cases.extend([at("Z")]);
        assert_eq!(l.faults().len(), 2);
    }

    #[test]
    fn a_kind_with_no_pin_twin_names_none_as_its_method() {
        let text = r#"owed_kinds! { R = 9, "r", "none"; V = 8, "v", "nothing"; }"#;
        let doc = |_: &str| Ok("A retry. Owed: a decider. Unused: no site yet.\n".to_string());
        let l = Ledger {
            kinds: kinds(text, doc).expect("parses"),
            sites: BTreeMap::new(),
            census: BTreeMap::new(),
            cases: BTreeMap::new(),
            pin_fns: BTreeMap::new(),
        };
        let faults = l.faults();
        assert_eq!(faults.len(), 1, "{faults:?}");
        assert!(faults[0].starts_with("V: pin_method"));
        assert!(l.render().contains("- Pin method: none (no pin twin)"));
    }

    #[test]
    fn an_application_function_is_named_by_its_file() {
        assert!(app_fn("crates/sketch/src/profiles.rs::chord_crossing"));
        assert!(!app_fn("crates/sketch/src/profiles.rs"));
        assert!(!app_fn("sketch::profiles::chord_crossing"));
    }
}
