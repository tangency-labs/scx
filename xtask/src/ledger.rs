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
//! **Deferred proofs** (research 99, fast mode) are not the Sampled tier: a site that gives a
//! kind inside `Basis::Deferred { .. }` or as the argument of a `defer(..)` call (`cx.defer`)
//! skips a proof scx has, at the caller's choice. Those sites are listed in a second section,
//! after the Sampled kinds, and leave the Sampled counts alone. A kind is given one way only:
//! one with both Sampled and Deferred sites is a fault.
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
const NOT_SITES: &[&str] = &["scx-num/src/cert.rs", "scx-record/src/body.rs"];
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
    sites: BTreeMap<String, Vec<String>>,
    /// Sites inside a `Basis::Deferred { .. }` or a `defer(..)` call.
    deferred: BTreeMap<String, Vec<String>>,
    /// How many such nodes the visit is inside.
    deferring: usize,
    errors: Vec<String>,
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
            // No line: the block changes only when a site does, not when code above it moves.
            let site = format!("{} ({within})", self.rel());
            let to = if self.deferring > 0 {
                &mut self.deferred
            } else {
                &mut self.sites
            };
            to.entry(name.to_string()).or_default().push(site);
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

    fn deferring(&mut self, f: impl FnOnce(&mut Self)) {
        self.deferring += 1;
        f(self);
        self.deferring -= 1;
    }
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
        self.inside(f.sig.ident.to_string(), |s| visit::visit_item_fn(s, f));
    }

    fn visit_item_const(&mut self, c: &'a syn::ItemConst) {
        self.inside(c.ident.to_string(), |s| visit::visit_item_const(s, c));
    }

    fn visit_item_static(&mut self, c: &'a syn::ItemStatic) {
        self.inside(c.ident.to_string(), |s| visit::visit_item_static(s, c));
    }

    fn visit_impl_item_fn(&mut self, f: &'a syn::ImplItemFn) {
        if !is_test(&f.attrs) {
            self.inside(f.sig.ident.to_string(), |s| {
                visit::visit_impl_item_fn(s, f);
            });
        }
    }

    fn visit_impl_item_const(&mut self, c: &'a syn::ImplItemConst) {
        self.inside(c.ident.to_string(), |s| visit::visit_impl_item_const(s, c));
    }

    fn visit_trait_item_fn(&mut self, f: &'a syn::TraitItemFn) {
        self.inside(f.sig.ident.to_string(), |s| {
            visit::visit_trait_item_fn(s, f);
        });
    }

    fn visit_item_use(&mut self, u: &'a syn::ItemUse) {
        self.import(&u.tree, u.span().start().line);
    }

    fn visit_pat(&mut self, _: &'a syn::Pat) {}

    /// A kind bound to a name and nothing more (`let _retry = Owed::PinRetry;`) reaches no
    /// record, so no result carries it: an error, not a site. A tag reaches a result through
    /// `cx.scratch.owe(..)`, a `Basis::Sampled`, or a flag returned to a caller that notes it.
    fn visit_local(&mut self, l: &'a syn::Local) {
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

    /// `Basis::Deferred { owed: Owed::X }`: a deferred site. Its `owed` must name the kind
    /// there: one passed in from elsewhere would be counted as a Sampled site.
    fn visit_expr_struct(&mut self, e: &'a syn::ExprStruct) {
        // another type's `Deferred` variant (`NetProof::Deferred`, which carries a basis) is no
        // site of its own
        let segs: Vec<_> = e.path.segments.iter().map(|s| &s.ident).collect();
        let basis = match segs.as_slice() {
            [.., b, d] => *d == "Deferred" && *b == "Basis",
            [d] => *d == "Deferred",
            [] => false,
        };
        if !basis {
            visit::visit_expr_struct(self, e);
            return;
        }
        // `Cx::defer` itself builds the basis from its argument; its callers are the sites.
        let in_defer = self.within.last().is_some_and(|f| f == "defer");
        let named = e.fields.iter().all(|f| match &f.expr {
            syn::Expr::Path(p) => p
                .path
                .segments
                .iter()
                .rev()
                .nth(1)
                .is_some_and(|s| s.ident == "Owed"),
            _ => false,
        });
        if !named && !in_defer {
            let line = e.path.span().start().line;
            self.errors.push(format!(
                "{}:{line}: Basis::Deferred names no kind; write `owed: Owed::X` at the site",
                self.rel()
            ));
        }
        self.deferring(|s| visit::visit_expr_struct(s, e));
    }

    /// `cx.defer(Owed::X)` or `cx.defer_at(Owed::X, at)` (a receiver named `cx`, or a field
    /// `.cx`): a deferred site.
    fn visit_expr_method_call(&mut self, m: &'a syn::ExprMethodCall) {
        let on_cx = match &*m.receiver {
            syn::Expr::Path(p) => p.path.is_ident("cx"),
            syn::Expr::Field(f) => matches!(&f.member, syn::Member::Named(n) if n == "cx"),
            _ => false,
        };
        if (m.method == "defer" || m.method == "defer_at") && on_cx {
            self.visit_expr(&m.receiver);
            self.deferring(|s| {
                for a in &m.args {
                    s.visit_expr(a);
                }
            });
        } else {
            visit::visit_expr_method_call(self, m);
        }
    }

    fn visit_expr_binary(&mut self, b: &'a syn::ExprBinary) {
        if !matches!(b.op, syn::BinOp::Eq(_) | syn::BinOp::Ne(_)) {
            visit::visit_expr_binary(self, b);
        }
    }

    fn visit_expr_path(&mut self, e: &'a syn::ExprPath) {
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
    let mut s = Scan {
        crates: crates.to_path_buf(),
        file: PathBuf::new(),
        dir: PathBuf::new(),
        within: Vec::new(),
        sites: BTreeMap::new(),
        deferred: BTreeMap::new(),
        deferring: 0,
        errors: Vec::new(),
    };
    s.module(crates.join(krate).join("src/lib.rs"))?;
    Ok(s)
}

/// Every site of every library crate, by kind: the Sampled ones and the deferred ones.
type Sites = (BTreeMap<String, Vec<String>>, BTreeMap<String, Vec<String>>);

/// Every site of every library crate, by kind: `crate/src/path.rs (function)`, one entry
/// an expression (a function giving a kind twice is listed twice); Sampled, then deferred.
fn sites(root: &Path) -> Result<Sites, String> {
    let mut out: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut deferred: BTreeMap<String, Vec<String>> = BTreeMap::new();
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
        for (k, v) in s.deferred {
            deferred.entry(k).or_default().extend(v);
        }
        errors.extend(s.errors);
    }
    if errors.is_empty() {
        Ok((out, deferred))
    } else {
        Err(format!("sampled-ledger:\n  {}", errors.join("\n  ")))
    }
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
    /// The deferred sites (research 99), by kind.
    deferred: BTreeMap<String, Vec<String>>,
    cases: BTreeMap<String, Vec<String>>,
    pin_fns: BTreeMap<String, String>,
}

impl Ledger {
    fn of(root: &Path) -> Result<Self, String> {
        let (sites, deferred) = sites(root)?;
        Ok(Self {
            kinds: kinds(&read(&root.join(TABLE))?, |name| {
                read(&root.join(DOCS).join(format!("{name}.md")))
            })?,
            sites,
            deferred,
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
            if self.sites.contains_key(n) && self.deferred.contains_key(n) {
                out.push(format!(
                    "{n}: given both Sampled and Deferred; a kind is one or the other"
                ));
            }
            let given = self.sites.contains_key(n) || self.deferred.contains_key(n);
            match (given, k.unused.is_empty()) {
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
        for k in self
            .sites
            .keys()
            .chain(self.deferred.keys())
            .filter(|k| !declared.contains(k))
        {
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

    /// The kinds of the Sampled tier: every kind but those given only as Deferred.
    fn sampled_kinds(&self) -> impl Iterator<Item = &Kind> {
        self.kinds
            .iter()
            .filter(|k| !self.deferred.contains_key(&k.name))
    }

    fn counts(&self) -> String {
        let total = |m: &BTreeMap<String, Vec<String>>| m.values().map(Vec::len).sum::<usize>();
        let mut out = format!(
            "{} kinds ({} unused), {} sites, {} cases",
            self.sampled_kinds().count(),
            self.sampled_kinds()
                .filter(|k| !k.unused.is_empty())
                .count(),
            total(&self.sites),
            total(&self.cases)
        );
        if !self.deferred.is_empty() {
            let _ = write!(
                out,
                "; deferred: {} kinds, {} sites",
                self.deferred.len(),
                total(&self.deferred)
            );
        }
        out
    }

    /// The block between the markers, markers included.
    fn render(&self) -> String {
        let mut b = format!(
            "{BEGIN}\n<!-- Generated by `cargo xtask sampled-ledger`; edit outside the markers. -->\n\n{}.\n",
            self.counts()
        );
        for k in self.sampled_kinds() {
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
        if !self.deferred.is_empty() {
            b.push_str(
                "\n## Deferred proofs (research 99)\n\nProofs a caller under `Proofs::Defer` skips; \
                 not parity debt, and not counted above.\n",
            );
        }
        for k in self
            .kinds
            .iter()
            .filter(|k| self.deferred.contains_key(&k.name))
        {
            let _ = write!(b, "\n### `{}`\n\n- Proof deferred: {}\n", k.name, k.proof);
            let sites = self.deferred.get(&k.name).map_or(&[][..], Vec::as_slice);
            let _ = writeln!(b, "- Sites: {}: `{}`", sites.len(), sites.join("`, `"));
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
    Ok(format!("sampled-ledger: {}", l.counts()))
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
        let mut s = Scan {
            crates: PathBuf::new(),
            file: PathBuf::from("x/src/lib.rs"),
            dir: PathBuf::new(),
            within: Vec::new(),
            sites: BTreeMap::new(),
            deferred: BTreeMap::new(),
            deferring: 0,
            errors: Vec::new(),
        };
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
            deferred: BTreeMap::new(),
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
            deferred: BTreeMap::new(),
            cases: BTreeMap::new(),
            pin_fns: BTreeMap::new(),
        };
        let faults = l.faults();
        assert_eq!(faults.len(), 1, "{faults:?}");
        assert!(faults[0].starts_with("V: pin_method"));
        assert!(l.render().contains("- Pin method: none (no pin twin)"));
    }

    /// Research 99: a kind given as `Basis::Deferred` or through `defer(..)` is listed in its
    /// own section and leaves the Sampled counts alone; given both ways it is a fault.
    #[test]
    fn a_deferred_site_is_listed_apart_from_the_sampled_tier() {
        let s = scanned(
            r"
            fn f(cx: &mut Cx) {
                let a = Basis::Deferred { owed: Owed::A };
                let b = cx.defer(Owed::B);
                let c = Basis::Sampled { owed: Owed::C };
                cx.scratch.owe(Owed::C, None);
            }
            ",
        );
        let keys = |m: &BTreeMap<String, Vec<String>>| m.keys().cloned().collect::<Vec<_>>();
        assert_eq!(keys(&s.deferred), ["A", "B"]);
        assert_eq!(keys(&s.sites), ["C"]);
        let text = r#"owed_kinds! { A = 0, "a", "k::f"; B = 1, "b", "k::f"; C = 2, "c", "k::f"; }"#;
        let doc = |_: &str| Ok("A step. Owed: a bound.\n".to_string());
        let mut l = Ledger {
            kinds: kinds(text, doc).expect("parses"),
            sites: s.sites,
            deferred: s.deferred,
            cases: BTreeMap::new(),
            pin_fns: [("k::f".to_string(), "k/src/f.rs:9".to_string())].into(),
        };
        assert!(l.faults().is_empty(), "{:?}", l.faults());
        assert_eq!(
            l.counts(),
            "1 kinds (0 unused), 2 sites, 0 cases; deferred: 2 kinds, 2 sites"
        );
        let b = l.render();
        let (sampled, deferred) = b.split_once("## Deferred proofs").expect("a section");
        assert!(sampled.contains("### `C`") && !sampled.contains("### `A`"));
        assert!(deferred.contains("### `A`") && deferred.contains("### `B`"));
        assert!(deferred.contains("- Sites: 1: `x/src/lib.rs (f)`"));
        l.sites
            .insert("A".to_string(), vec!["x/src/lib.rs (g)".to_string()]);
        let faults = l.faults();
        assert_eq!(faults.len(), 1, "{faults:?}");
        assert!(faults[0].starts_with("A: given both"));
        // A kind passed in from elsewhere hides the site; another type's `defer` is no site.
        let passed = scanned("fn d(o: Owed) -> Basis { Basis::Deferred { owed: o } }");
        assert_eq!(passed.errors.len(), 1);
        let other = scanned("fn f() { queue.defer(Owed::A); }");
        assert!(other.deferred.is_empty() && other.sites.contains_key("A"));
        // another type's `Deferred` variant (a net's proof carrying a basis) is no site
        let net = scanned(
            "fn p(b: Basis) -> NetProof { NetProof::Deferred { estimate: 1.0, basis: b } }",
        );
        assert!(net.errors.is_empty() && net.deferred.is_empty() && net.sites.is_empty());
    }

    #[test]
    fn an_application_function_is_named_by_its_file() {
        assert!(app_fn("crates/sketch/src/profiles.rs::chord_crossing"));
        assert!(!app_fn("crates/sketch/src/profiles.rs"));
        assert!(!app_fn("sketch::profiles::chord_crossing"));
    }
}
