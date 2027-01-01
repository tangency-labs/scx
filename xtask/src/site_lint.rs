// Written for solidcorex. Apache-2.0.
//! The sample-site lints of `cargo xtask lint` (research 105 §4, row PF3301): syn scans of
//! library code, beside the sampled ledger (`ledger.rs`), that hold every named site to its one
//! visible branch point. Test code (`#[cfg(test)]`, `#[test]`) drops out wherever it stands, as
//! in the ledger; scx-num's `cert` (where the forks and predicates live) is not scanned.
//!
//! - **L1, one fork per site.** A `BoundSite::X` / `DecisionSite::X` path is the site argument
//!   of exactly one `fork_bound(_when)` / `fork_decision(_when)` call in library code, or of a
//!   `Proofs::accepts` call (or a `Sampled { site: .. }` pattern) whose function the kind's doc
//!   names on its `Accepts:` line. A fork's site is a literal path, never a variable, and no
//!   `use` imports a site's variants. A site kind with no fork says `Unused:` or is one of the
//!   landed bound kinds not converted yet ([`UNCONVERTED`], row PF3479). The forwarding
//!   wrappers of scx-brep's `op.rs` (`Cx::fork_*`) pass their caller's site on.
//! - **L3, mode tests by predicate stay in `cert` and `op`.** No `samples()` call on a
//!   `Proofs`, `Cx` or `Settings` (a receiver named `proofs`, `cx` or `settings`, such a field,
//!   or a binding of that type) outside scx-num `cert` and scx-brep `op.rs`, but for the readers
//!   named in [`MODE_READERS`]. (`defers()` joins the rule after PF3479.)
//! - **L4.** `Basis::Decided { .. }` is built only in scx-brep `op.rs` (a fork's note) and
//!   scx-record (reading a body).
//! - **L5.** No `match` arm of a library `match` over `Basis` variants is a wildcard (`_` or a
//!   bare binding without a guard): a new basis (as `Decided` was) must be decided at each one.
//! - **L6.** A forked site's doc names a `Twin: <crate>::<path>::<test>` test that exists: a
//!   `#[test]` function of that name in that crate.
//! - **L7.** A fork's sampled arm (its last argument) is a closure whose body is one call of a
//!   function of a `sampled` module, so no sampled code hides inside the closure.
//! - **L8.** Every function of a module named `sampled` takes `&Licence<'_>` (or is a method of
//!   `Sampled<'_>`), so no sampled helper can be called from a Prove arm; the older debt
//!   modules of that name are listed in [`DEBT_MODULES`].
//! - **L9.** No `Proofs::Sample` or `Proofs::Defer` expression in library code outside scx-num
//!   `cert` and scx-brep `op.rs` (where `Settings` lives): a site never hard-codes its mode.
//! - **Dropped values.** Each library crate's root denies `clippy::let_underscore_must_use`
//!   outside its unit tests ([`DENY_DROP`]), so a `Decision` or `Stamp` is not dropped by
//!   `let _ =`.
//!
//! L2 was struck from research 105 revision 2 (its revision 1 rule became L1's literal-path
//! clause).
//!
//! **What it cannot see.** Types: the receiver of `samples()` is judged by its name or a
//! binding's written type, so a `Proofs` reached through an untyped `let` is not seen; and a
//! `match` over `Basis` is one whose arms name `Basis::` variants.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use syn::ext::IdentExt as _;
use syn::spanned::Spanned as _;
use syn::visit::{self, Visit};

use crate::ledger::{DOCS, TABLE, kinds};
use crate::pin_ledger::{child_dir, is_test, mod_file};
use crate::read;
use crate::syntax::parse;

/// The fork methods whose first argument is a site and last the sampled arm.
const FORKS: &[&str] = &[
    "fork_bound",
    "fork_bound_when",
    "fork_decision",
    "fork_decision_when",
];

/// Bound kinds landed before the forks, still given through `cx.defer` / `Basis::Deferred`
/// until row PF3479 converts each to one `fork_bound` (research 105 §7.2).
pub(crate) const UNCONVERTED: &[&str] = &["BlendNet", "PcurveEdgeGap", "OffsetFit"];

/// Readers of the mode that are not forks, by file and function, each with its reason (L3).
pub(crate) const MODE_READERS: &[(&str, &str, &str)] = &[
    (
        "scx-check/src/findings.rs",
        "checked",
        "the edge/face gap's Sample arm (Owed::EdgeFaceGap), a DecisionSite fork by row PF3592; the unsettled face pairs owed under Sample (Owed::CrossPairs, row PF4322: CrossPairs's one fork is check_feature's, Defer kept as it was)",
    ),
    (
        "scx-surface/src/gap.rs",
        "pcurve_gap_under",
        "PcurveEdgeGap's fork gated to Sample only, Defer kept as it was (row PF3744's brief)",
    ),
    (
        "scx-surface/src/fit_pcurve.rs",
        "spline_pcurve",
        "PcurveEdgeGap's fit-search Sample arm: no span proved, a span taken on its samples as the pin's test_span_accuracy, the fit stating the pin's sampled raise 2 s (row PF4445); its one fork is pcurve_gap_under's",
    ),
    (
        "scx-blend/src/cone_wall.rs",
        "rails_off",
        "the gap of a sampled net's rails from their continued walls, read at stations under Sample only: the rails' own debt covers it, and Defer encloses it as Prove does (row PF9155)",
    ),
    (
        "scx-blend/src/crease.rs",
        "shallower_second",
        "which of two crossing rim rounds is cut first: no decision is sampled by it, the two orders make one body, and where proofs run each order refuses some sizes the other builds, so Prove and Defer keep plan order (row PF12013)",
    ),
    (
        "scx-local/src/replace.rs",
        "stands",
        "whether the reading that cut a seam, once it owes a debt, also answers for the loops' check of that seam: nothing is sampled here, the result carries the reading's own debt, and Prove and Defer read the loops as before (row PF12950)",
    ),
];

/// Modules named `sampled` that hold debt (A) code, no site's arm, by file (L8): their
/// functions run under every mode, as `pending` kinds' code does (research 105 §2.3).
pub(crate) const DEBT_MODULES: &[(&str, &str)] = &[
    (
        "scx-hlr/src/outline/sampled.rs",
        "the pin's sampled outline stretches (OutlineSampled), every edge of a freeform face until row PF4691 forks it",
    ),
    (
        "scx-ssi/src/general/sampled.rs",
        "the pin's sampled span test (TracedSpan, TangentContact)",
    ),
    (
        "scx-surface/src/gap/sampled.rs",
        "the pin's sampled edge/face gap, EdgeFaceGap's Sample arm until row PF3592 forks it",
    ),
    (
        "scx-tess/src/sampled.rs",
        "the sampled display mesh (SampledDisplayMesh), its own opt-in type",
    ),
];

/// What a scan of library code finds.
#[derive(Default)]
pub(super) struct Found {
    /// Fork calls by site kind: where.
    forks: BTreeMap<String, Vec<String>>,
    /// Acceptance points by site kind: the function each stands in, and where.
    accepts: BTreeMap<String, Vec<(String, String)>>,
    errors: Vec<String>,
}

/// One library crate's walk.
struct Scan<'f> {
    parsed: &'f mut dyn FnMut(&Path, &syn::File),
    crates: PathBuf,
    file: PathBuf,
    dir: PathBuf,
    /// The modules around the node, innermost last (`sampled` checks L8).
    mods: Vec<String>,
    /// The functions around the node: name and the parameters bound to a mode holder.
    fns: Vec<(String, Vec<String>)>,
    found: &'f mut Found,
}

/// Whether `ty`, its references stripped, is a path ending in one of `names`.
fn type_is(ty: &syn::Type, names: &[&str]) -> bool {
    match ty {
        syn::Type::Reference(r) => type_is(&r.elem, names),
        syn::Type::Paren(p) => type_is(&p.elem, names),
        syn::Type::Path(p) => p
            .path
            .segments
            .last()
            .is_some_and(|s| names.iter().any(|n| s.ident == n)),
        _ => false,
    }
}

/// The last two segments of `p`: (`of`, `name`).
fn tail(p: &syn::Path) -> Option<(String, String)> {
    let mut it = p.segments.iter().rev();
    let name = it.next()?.ident.to_string();
    let of = it.next()?.ident.to_string();
    Some((of, name))
}

/// The site kind a literal `BoundSite::X` / `DecisionSite::X` path names.
fn site_of(e: &syn::Expr) -> Option<String> {
    match e {
        syn::Expr::Path(p) => match tail(&p.path)? {
            (of, name) if of == "BoundSite" || of == "DecisionSite" => Some(name),
            _ => None,
        },
        syn::Expr::Reference(r) => site_of(&r.expr),
        _ => None,
    }
}

const MODE_HOLDERS: &[&str] = &["Proofs", "Cx", "Settings"];
const MODE_NAMES: &[&str] = &["proofs", "cx", "settings"];

impl Scan<'_> {
    fn rel(&self) -> String {
        self.file
            .strip_prefix(&self.crates)
            .unwrap_or(&self.file)
            .to_string_lossy()
            .replace('\\', "/")
    }

    fn at(&self, s: proc_macro2::Span) -> String {
        format!("{}:{}", self.rel(), s.start().line)
    }

    fn within(&self) -> String {
        self.fns.last().map_or_else(String::new, |f| f.0.clone())
    }

    /// Where the forks, the predicates and `Settings` live: not linted by L1, L3, L4 or L9.
    fn in_op(&self) -> bool {
        self.rel() == "scx-brep/src/op.rs"
    }

    fn err(&mut self, s: proc_macro2::Span, what: &str) {
        let at = self.at(s);
        self.found.errors.push(format!("{at}: {what}"));
    }

    fn module(&mut self, file: PathBuf) {
        let ast = match parse(&file) {
            Ok(a) => a,
            Err(e) => return self.found.errors.push(e),
        };
        if is_test(&ast.attrs) {
            (self.parsed)(&file, &ast);
            return;
        }
        let dir = child_dir(&file);
        let file = std::mem::replace(&mut self.file, file);
        let dir = std::mem::replace(&mut self.dir, dir);
        if !self.rel().starts_with("scx-num/src/cert") {
            self.visit_file(&ast);
        }
        // Children first, so the ledger can use their findings in this module.
        (self.parsed)(&self.file, &ast);
        self.file = file;
        self.dir = dir;
    }

    /// L8: `sig` takes a licence, or is a method of the `Sampled` handle.
    fn licensed(&mut self, sig: &syn::Signature, on_sampled: bool) {
        if self.mods.last().is_none_or(|m| m != "sampled") || on_sampled {
            return;
        }
        let rel = self.rel();
        if DEBT_MODULES.iter().any(|(f, _)| *f == rel) {
            return;
        }
        let takes = sig.inputs.iter().any(|a| match a {
            syn::FnArg::Typed(t) => type_is(&t.ty, &["Licence"]),
            syn::FnArg::Receiver(_) => false,
        });
        if !takes {
            self.err(
                sig.ident.span(),
                &format!(
                    "L8: `{}` in a `sampled` module takes no `&Licence<'_>`, so a Prove arm could \
                     call it (research 105 §3.1)",
                    sig.ident
                ),
            );
        }
    }

    fn in_fn(&mut self, sig: &syn::Signature, f: impl FnOnce(&mut Self)) {
        let held = sig
            .inputs
            .iter()
            .filter_map(|a| match a {
                syn::FnArg::Typed(t) if type_is(&t.ty, MODE_HOLDERS) => match &*t.pat {
                    syn::Pat::Ident(i) => Some(i.ident.to_string()),
                    _ => None,
                },
                _ => None,
            })
            .collect();
        self.fns.push((sig.ident.to_string(), held));
        f(self);
        self.fns.pop();
    }

    /// L3's receiver rule: `e` is a `Proofs`, `Cx` or `Settings` by its name or binding.
    fn holds_mode(&self, e: &syn::Expr) -> bool {
        match e {
            syn::Expr::Path(p) => {
                p.path.segments.first().is_some_and(|s| s.ident == "Proofs")
                    || p.path.get_ident().is_some_and(|i| {
                        MODE_NAMES.iter().any(|n| i == n)
                            || self.fns.last().is_some_and(|f| f.1.iter().any(|b| i == b))
                    })
            }
            syn::Expr::Field(f) => {
                matches!(&f.member, syn::Member::Named(n) if MODE_NAMES.iter().any(|m| n == m))
            }
            syn::Expr::Reference(r) => self.holds_mode(&r.expr),
            syn::Expr::Paren(p) => self.holds_mode(&p.expr),
            syn::Expr::Unary(u) => self.holds_mode(&u.expr),
            syn::Expr::MethodCall(m) => {
                MODE_NAMES.iter().any(|n| m.method == n) && m.args.is_empty()
            }
            _ => false,
        }
    }

    fn fork(&mut self, m: &syn::ExprMethodCall) {
        let method = m.method.to_string();
        let Some(first) = m.args.first() else {
            return;
        };
        match site_of(first) {
            Some(site) => {
                let at = self.at(m.method.span());
                self.found.forks.entry(site).or_default().push(at);
            }
            None => self.err(
                first.span(),
                &format!(
                    "L1: `{method}`'s site is not a literal `BoundSite::X` / `DecisionSite::X` \
                     path, so the site's one fork cannot be counted"
                ),
            ),
        }
        // L7: the sampled arm is one call of a `sampled` module's function
        let one_call = match m.args.last() {
            Some(syn::Expr::Closure(c)) => match &*c.body {
                syn::Expr::Call(call) => matches!(&*call.func, syn::Expr::Path(p)
                    if p.path.segments.iter().rev().skip(1).any(|s| s.ident == "sampled")),
                _ => false,
            },
            _ => false,
        };
        if !one_call {
            self.err(
                m.method.span(),
                &format!(
                    "L7: `{method}`'s sampled arm is not a closure whose body is one call of a \
                     `sampled::` function (research 105 §4)"
                ),
            );
        }
        // the site argument is consumed; the rest is ordinary code
        self.visit_expr(&m.receiver);
        for a in m.args.iter().skip(1) {
            self.visit_expr(a);
        }
    }
}

/// Whether arm pattern `p` names a `Basis` variant, and whether it catches everything.
fn basis_arm(p: &syn::Pat) -> (bool, bool) {
    let names = |path: &syn::Path| tail(path).is_some_and(|(of, _)| of == "Basis");
    match p {
        syn::Pat::Path(x) => (names(&x.path), false),
        syn::Pat::Struct(x) => (names(&x.path), false),
        syn::Pat::TupleStruct(x) => (names(&x.path), false),
        syn::Pat::Or(o) => (o.cases.iter().any(|c| basis_arm(c).0), false),
        syn::Pat::Paren(x) => basis_arm(&x.pat),
        syn::Pat::Ident(i) => match &i.subpat {
            Some((_, sub)) => basis_arm(sub),
            None => (false, true),
        },
        syn::Pat::Wild(_) => (false, true),
        _ => (false, false),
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

/// Whether the impl's self type is the `Sampled` handle.
fn on_sampled(i: &syn::ItemImpl) -> bool {
    type_is(&i.self_ty, &["Sampled"])
}

impl<'a> Visit<'a> for Scan<'_> {
    fn visit_item(&mut self, i: &'a syn::Item) {
        if !is_test(item_attrs(i)) {
            visit::visit_item(self, i);
        }
    }

    fn visit_item_mod(&mut self, m: &'a syn::ItemMod) {
        let name = m.ident.unraw().to_string();
        self.mods.push(name.clone());
        if let Some((_, items)) = &m.content {
            let dir = self.dir.join(&name);
            let dir = std::mem::replace(&mut self.dir, dir);
            for i in items {
                self.visit_item(i);
            }
            self.dir = dir;
        } else {
            let target = mod_file(&self.file, &self.dir, m);
            self.module(target);
        }
        self.mods.pop();
    }

    fn visit_item_fn(&mut self, f: &'a syn::ItemFn) {
        self.licensed(&f.sig, false);
        self.in_fn(&f.sig, |s| visit::visit_item_fn(s, f));
    }

    fn visit_item_impl(&mut self, i: &'a syn::ItemImpl) {
        let handle = on_sampled(i);
        for item in &i.items {
            if let syn::ImplItem::Fn(f) = item
                && !is_test(&f.attrs)
            {
                self.licensed(&f.sig, handle);
                self.in_fn(&f.sig, |s| visit::visit_impl_item_fn(s, f));
            } else {
                self.visit_impl_item(item);
            }
        }
    }

    fn visit_trait_item_fn(&mut self, f: &'a syn::TraitItemFn) {
        self.in_fn(&f.sig, |s| visit::visit_trait_item_fn(s, f));
    }

    fn visit_item_use(&mut self, u: &'a syn::ItemUse) {
        fn names_site(t: &syn::UseTree) -> bool {
            match t {
                syn::UseTree::Path(p) if p.ident == "BoundSite" || p.ident == "DecisionSite" => {
                    true
                }
                syn::UseTree::Rename(r) => r.ident == "BoundSite" || r.ident == "DecisionSite",
                syn::UseTree::Path(p) => names_site(&p.tree),
                syn::UseTree::Group(g) => g.items.iter().any(names_site),
                _ => false,
            }
        }
        if names_site(&u.tree) {
            self.err(
                u.span(),
                "L1: imports a site's variants or renames its enum, so its fork is not found by \
                 its literal path",
            );
        }
    }

    fn visit_expr_method_call(&mut self, m: &'a syn::ExprMethodCall) {
        let method = m.method.to_string();
        if FORKS.contains(&method.as_str()) && !self.in_op() {
            return self.fork(m);
        }
        if method == "accepts"
            && let Some(site) = m.args.first().and_then(site_of)
        {
            let at = self.at(m.method.span());
            let within = self.within();
            self.found
                .accepts
                .entry(site)
                .or_default()
                .push((within, at));
            self.visit_expr(&m.receiver);
            for a in m.args.iter().skip(1) {
                self.visit_expr(a);
            }
            return;
        }
        if method == "samples" && m.args.is_empty() && !self.in_op() && self.holds_mode(&m.receiver)
        {
            let (rel, within) = (self.rel(), self.within());
            if !MODE_READERS
                .iter()
                .any(|(f, n, _)| *f == rel && *n == within)
            {
                self.err(
                    m.method.span(),
                    "L3: the mode asked by `samples()` outside scx-num `cert` and scx-brep `op`; \
                     a site's arm is chosen by its fork (research 105 §2.2)",
                );
            }
        }
        visit::visit_expr_method_call(self, m);
    }

    fn visit_expr_path(&mut self, e: &'a syn::ExprPath) {
        if let Some((of, name)) = tail(&e.path) {
            if (of == "BoundSite" || of == "DecisionSite") && !self.in_op() {
                self.err(
                    e.span(),
                    &format!(
                        "L1: `{of}::{name}` outside its fork's site argument or an `accepts` \
                         point; a site has one branch point"
                    ),
                );
            }
            if of == "Proofs" && (name == "Sample" || name == "Defer") && !self.in_op() {
                self.err(
                    e.span(),
                    &format!(
                        "L9: `Proofs::{name}` hard-codes the mode in library code; the mode comes \
                         from the request's `Settings` (research 105 §2.2, R5)"
                    ),
                );
            }
        }
        visit::visit_expr_path(self, e);
    }

    fn visit_pat(&mut self, p: &'a syn::Pat) {
        // `Sampled { site: DecisionSite::X, .. }`: an acceptance point of the site (§3.2.2)
        struct Sites(Vec<String>);
        impl<'a> Visit<'a> for Sites {
            fn visit_path(&mut self, p: &'a syn::Path) {
                if let Some((of, name)) = tail(p)
                    && (of == "BoundSite" || of == "DecisionSite")
                {
                    self.0.push(name);
                }
                visit::visit_path(self, p);
            }
        }
        let mut s = Sites(Vec::new());
        s.visit_pat(p);
        for site in s.0 {
            let (at, within) = (self.at(p.span()), self.within());
            self.found
                .accepts
                .entry(site)
                .or_default()
                .push((within, at));
        }
    }

    fn visit_expr_struct(&mut self, e: &'a syn::ExprStruct) {
        let rel = self.rel();
        if tail(&e.path).is_some_and(|(of, name)| of == "Basis" && name == "Decided")
            && !self.in_op()
            && !rel.starts_with("scx-record/")
        {
            self.err(
                e.span(),
                "L4: `Basis::Decided` built outside scx-brep `op` and scx-record; a decision's \
                 mark is written by its fork (research 105 §3.2.1)",
            );
        }
        visit::visit_expr_struct(self, e);
    }

    fn visit_expr_match(&mut self, m: &'a syn::ExprMatch) {
        let arms: Vec<(bool, bool)> = m
            .arms
            .iter()
            .map(|a| {
                let (basis, all) = basis_arm(&a.pat);
                (basis, all && a.guard.is_none())
            })
            .collect();
        if arms.iter().any(|a| a.0) && arms.iter().any(|a| a.1) {
            self.err(
                m.match_token.span(),
                "L5: a `match` over `Basis` with a wildcard arm; name every basis, so a new one \
                 (as `Decided` was) is decided here",
            );
        }
        visit::visit_expr_match(self, m);
    }
}

/// Whether crate `krate` has a `#[test]` function named `name`.
fn test_exists(crates: &Path, krate: &str, name: &str) -> bool {
    struct Tests<'n>(&'n str, bool);
    impl<'a> Visit<'a> for Tests<'_> {
        fn visit_item_fn(&mut self, f: &'a syn::ItemFn) {
            if f.sig.ident == self.0 && f.attrs.iter().any(|a| a.path().is_ident("test")) {
                self.1 = true;
            }
            visit::visit_item_fn(self, f);
        }
    }
    let mut t = Tests(name, false);
    let mut stack = vec![crates.join(krate)];
    while let Some(d) = stack.pop() {
        let Ok(entries) = fs::read_dir(&d) else {
            continue;
        };
        for p in entries.filter_map(|e| e.ok().map(|e| e.path())) {
            if p.is_dir() {
                if p.file_name().is_none_or(|n| n != "target") {
                    stack.push(p);
                }
            } else if p.extension().is_some_and(|x| x == "rs")
                && let Ok(text) = fs::read_to_string(&p)
                && text.contains(name)
                && let Ok(ast) = syn::parse_file(&text)
            {
                t.visit_file(&ast);
                if t.1 {
                    return true;
                }
            }
        }
    }
    false
}

/// The text after `key` on its line of `doc`, if any.
fn doc_line<'d>(doc: &'d str, key: &str) -> Option<&'d str> {
    doc.lines()
        .find_map(|l| l.trim_start().strip_prefix(key))
        .map(str::trim)
}

/// The faults of the scan `found` against the site kinds' classes and docs (L1, L6).
fn faults(
    found: &Found,
    sites: &BTreeMap<String, (String, String)>,
    exists: impl Fn(&str, &str) -> bool,
) -> Vec<String> {
    let mut out = Vec::new();
    for (name, (unused, doc)) in sites {
        let forks = found.forks.get(name).map_or(&[][..], Vec::as_slice);
        if forks.len() > 1 {
            out.push(format!(
                "L1: {name} has {} forks ({}); a site has one branch point",
                forks.len(),
                forks.join(", ")
            ));
        }
        if forks.is_empty() && unused.is_empty() && !UNCONVERTED.contains(&name.as_str()) {
            out.push(format!(
                "L1: site {name} has no fork, and its doc has no `Unused: ` reason"
            ));
        }
        let named = doc_line(doc, "Accepts:").unwrap_or("");
        for (within, at) in found.accepts.get(name).map_or(&[][..], Vec::as_slice) {
            if within.is_empty() || !named.contains(within.as_str()) {
                out.push(format!(
                    "{at}: L1: an acceptance point of {name} in `{within}` its doc's `Accepts:` \
                     line does not name"
                ));
            }
        }
        if !forks.is_empty() {
            match doc_line(doc, "Twin:")
                .map(|t| t.trim_end_matches('.'))
                .and_then(|t| t.split_once("::").map(|(k, p)| (k, p.rsplit("::").next())))
            {
                Some((krate, Some(test))) if exists(krate, test) => {}
                Some((krate, test)) => out.push(format!(
                    "L6: {name}'s `Twin:` test `{krate}::..::{}` is no #[test] of that crate",
                    test.unwrap_or("")
                )),
                None => out.push(format!(
                    "L6: forked site {name} names no `Twin: <crate>::<path>::<test>`"
                )),
            }
        }
    }
    for name in found.forks.keys().chain(found.accepts.keys()) {
        if !sites.contains_key(name) {
            out.push(format!(
                "L1: {name} is forked or accepted, and is no site kind"
            ));
        }
    }
    out
}

/// The part of `cargo xtask lint`.
/// The line each library crate's root carries (research 105 §3.3): a `let _ =` of a
/// `#[must_use]` value (a marked `Decision`, a `Stamp`) does not pass clippy in library code;
/// its own unit tests are exempt, as all test code is from the site lints.
const DENY_DROP: &str = "#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]";

pub(super) fn scan(
    crates: &Path,
    krate: &str,
    parsed: &mut dyn FnMut(&Path, &syn::File),
) -> Result<Found, String> {
    let mut found = Found::default();
    let mut s = Scan {
        parsed,
        crates: crates.to_path_buf(),
        file: PathBuf::new(),
        dir: PathBuf::new(),
        mods: Vec::new(),
        fns: Vec::new(),
        found: &mut found,
    };
    let lib = crates.join(krate).join("src/lib.rs");
    s.module(lib.clone());
    if !read(&lib)?.lines().any(|l| l.trim() == DENY_DROP) {
        found.errors.push(format!(
            "{krate}/src/lib.rs: library code denies a dropped must-use value: add `{DENY_DROP}`"
        ));
    }
    Ok(found)
}

pub(super) fn check(root: &Path, scans: Result<Vec<Found>, String>) -> Result<String, String> {
    let docs = root.join(DOCS);
    let doc = |name: &str| read(&docs.join(format!("{name}.md")));
    let sites: BTreeMap<String, (String, String)> = kinds(&read(&root.join(TABLE))?, doc)?
        .into_iter()
        .filter(|k| !k.pending())
        .map(|k| Ok((k.name.clone(), (k.unused.clone(), doc(&k.name)?))))
        .collect::<Result<_, String>>()?;
    let crates = root.join("crates");
    let mut found = Found::default();
    for s in scans? {
        for (k, v) in s.forks {
            found.forks.entry(k).or_default().extend(v);
        }
        for (k, v) in s.accepts {
            found.accepts.entry(k).or_default().extend(v);
        }
        found.errors.extend(s.errors);
    }
    let mut errors = std::mem::take(&mut found.errors);
    errors.extend(faults(&found, &sites, |k, t| test_exists(&crates, k, t)));
    let used: BTreeSet<&String> = found.forks.keys().collect();
    if errors.is_empty() {
        Ok(format!(
            "site-lint: {} sites, {} forked, {} acceptance points",
            sites.len(),
            used.len(),
            found.accepts.values().map(Vec::len).sum::<usize>()
        ))
    } else {
        Err(format!("site-lint:\n  {}", errors.join("\n  ")))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn scanned(rel: &str, text: &str) -> Found {
        let mut found = Found::default();
        let mut s = Scan {
            parsed: &mut |_, _| {},
            crates: PathBuf::new(),
            file: PathBuf::from(rel),
            dir: PathBuf::new(),
            mods: Vec::new(),
            fns: Vec::new(),
            found: &mut found,
        };
        s.visit_file(&syn::parse_file(text).expect("parses"));
        found
    }

    fn errors(text: &str) -> Vec<String> {
        scanned("x/src/lib.rs", text).errors
    }

    const FORK: &str = "fn f(proofs: Proofs) { proofs.fork_bound(BoundSite::S, &mut c, i, \
                        |c, i| prove(c, i), |c, lic, i| sampled::arm(lic, c, i)) }";

    #[test]
    fn a_fork_with_a_literal_site_and_a_sampled_call_is_counted_and_clean() {
        let f = scanned("x/src/lib.rs", FORK);
        assert!(f.errors.is_empty(), "{:?}", f.errors);
        assert_eq!(f.forks.get("S").map(Vec::len), Some(1));
    }

    #[test]
    fn l1_a_site_named_outside_its_fork_or_by_a_variable_is_an_error() {
        for text in [
            "fn f(p: Proofs, s: BoundSite) { p.fork_bound(s, &mut c, i, |c, i| a(c, i), \
             |c, l, i| sampled::b(l, c, i)) }",
            "fn f() -> BoundSite { BoundSite::S }",
            "use scx_num::cert::DecisionSite::*;",
            "use scx_num::cert::BoundSite as B;",
        ] {
            assert!(
                errors(text).iter().any(|e| e.contains("L1")),
                "{text}: {:?}",
                errors(text)
            );
        }
        assert!(errors("use scx_num::cert::{BoundSite, DecisionSite};").is_empty());
    }

    #[test]
    fn l1_counts_forks_and_accepts_against_the_docs() {
        let mut f = scanned("x/src/lib.rs", &format!("{FORK} {FORK}"));
        f.accepts
            .entry("S".into())
            .or_default()
            .push(("reader".into(), "x:1".into()));
        let sites = BTreeMap::from([
            (
                "S".to_string(),
                (String::new(), "Twin: x::t::twin.\n".to_string()),
            ),
            ("T".to_string(), (String::new(), String::new())),
            ("U".to_string(), ("never yet".to_string(), String::new())),
        ]);
        let out = faults(&f, &sites, |k, t| k == "x" && t == "twin");
        assert!(out.iter().any(|e| e.contains("S has 2 forks")), "{out:?}");
        assert!(
            out.iter().any(|e| e.contains("site T has no fork")),
            "{out:?}"
        );
        assert!(out.iter().any(|e| e.contains("`reader`")), "{out:?}");
        assert!(!out.iter().any(|e| e.contains(" U")), "{out:?}");
        assert!(!out.iter().any(|e| e.contains("L6")), "{out:?}");
        let ok = BTreeMap::from([(
            "S".to_string(),
            (
                String::new(),
                "Accepts: x::m::reader\nTwin: x::t::twin\n".to_string(),
            ),
        )]);
        let mut one = scanned("x/src/lib.rs", FORK);
        one.accepts = f.accepts.clone();
        assert!(faults(&one, &ok, |_, t| t == "twin").is_empty());
    }

    #[test]
    fn l6_a_forked_site_needs_a_twin_that_exists() {
        let f = scanned("x/src/lib.rs", FORK);
        for doc in ["", "Twin: x::t::gone\n"] {
            let sites = BTreeMap::from([("S".to_string(), (String::new(), doc.to_string()))]);
            let out = faults(&f, &sites, |_, t| t == "twin");
            assert!(out.iter().any(|e| e.contains("L6")), "{doc}: {out:?}");
        }
    }

    #[test]
    fn l3_samples_on_a_mode_holder_outside_cert_and_op_is_an_error() {
        for text in [
            "fn f(proofs: Proofs) -> bool { proofs.samples() }",
            "fn f(cx: &mut Cx<'_>) -> bool { cx.samples() }",
            "fn f(p: Proofs) -> bool { p.samples() }",
            "fn f(s: &S) -> bool { s.settings.proofs.samples() }",
            "impl R { fn f(&self) -> bool { self.cx.samples() } }",
        ] {
            assert!(errors(text).iter().any(|e| e.contains("L3")), "{text}");
        }
        for text in [
            "fn f(how: How) -> bool { how.samples() }",
            "fn f(c: Curve) -> bool { c.samples() }",
            "fn f(p: Proofs) -> bool { p.defers() }",
            "#[cfg(test)] mod tests { fn t(p: Proofs) -> bool { p.samples() } }",
        ] {
            assert!(errors(text).is_empty(), "{text}");
        }
        assert!(
            scanned(
                "scx-brep/src/op.rs",
                "fn f(p: Proofs) -> bool { p.samples() }"
            )
            .errors
            .is_empty()
        );
        let (file, within, _) = MODE_READERS[0];
        assert!(
            scanned(
                file,
                &format!("fn {within}(cx: &Cx) -> bool {{ cx.samples() }}")
            )
            .errors
            .is_empty()
        );
    }

    #[test]
    fn l4_decided_is_built_only_by_op_and_the_record() {
        let text = "fn f(owed: Owed) -> Basis { Basis::Decided { owed } }";
        assert!(errors(text).iter().any(|e| e.contains("L4")));
        assert!(scanned("scx-brep/src/op.rs", text).errors.is_empty());
        assert!(scanned("scx-record/src/body.rs", text).errors.is_empty());
        assert!(errors("fn f(b: Basis) -> bool { matches!(b, Basis::Decided { .. }) }").is_empty());
    }

    #[test]
    fn l5_a_basis_match_with_a_wildcard_is_an_error() {
        for text in [
            "fn f(b: Basis) -> u8 { match b { Basis::Sampled { .. } => 1, _ => 0 } }",
            "fn f(b: Basis) -> u8 { match b { Basis::Measured => 1, other => 0 } }",
            "fn f(b: Basis) -> u8 { match b { x @ (Basis::Deferred { .. } | Basis::Decided { .. }) => 1, _ => 0 } }",
        ] {
            assert!(errors(text).iter().any(|e| e.contains("L5")), "{text}");
        }
        for text in [
            "fn f(b: Basis) -> u8 { match b { Basis::Measured => 1, Basis::Stated | Basis::Unproven => 0 } }",
            "fn f(b: Basis) -> u8 { match b { Basis::Measured => 1, x if x.owes().is_some() => 2, Basis::Stated => 0 } }",
            "fn f(p: Proofs) -> u8 { match p { Proofs::Prove => 1, _ => 0 } }",
        ] {
            assert!(errors(text).is_empty(), "{text}");
        }
    }

    #[test]
    fn l7_sampled_code_inside_the_closure_is_an_error() {
        for arm in [
            "|c, lic, i| { let x = work(i); lic.unproved(x) }",
            "|c, lic, i| helper(lic, c, i)",
            "sampled_arm",
        ] {
            let text = format!(
                "fn f(p: Proofs) {{ p.fork_decision(DecisionSite::S, &mut c, i, |c, i| a(c, i), {arm}) }}"
            );
            assert!(errors(&text).iter().any(|e| e.contains("L7")), "{arm}");
        }
    }

    #[test]
    fn l8_every_sampled_function_takes_the_licence() {
        let bad = "mod sampled { pub(super) fn helper(x: f64) -> f64 { x } }";
        assert!(errors(bad).iter().any(|e| e.contains("L8")));
        for good in [
            "mod sampled { pub(super) fn arm(lic: &Licence<'_>, x: f64) -> Unproved<f64> { lic.unproved(x) } }",
            "mod sampled { impl Sampled<'_> { fn step(&self) {} } }",
            "mod other { fn helper(x: f64) -> f64 { x } }",
            "mod sampled { #[cfg(test)] mod tests { fn t() {} } }",
        ] {
            assert!(errors(good).is_empty(), "{good}");
        }
        let (debt, _) = DEBT_MODULES[0];
        let mut found = Found::default();
        let mut s = Scan {
            parsed: &mut |_, _| {},
            crates: PathBuf::new(),
            file: PathBuf::from(debt),
            dir: PathBuf::new(),
            mods: vec!["sampled".into()],
            fns: Vec::new(),
            found: &mut found,
        };
        s.visit_file(&syn::parse_file("fn helper(x: f64) -> f64 { x }").expect("parses"));
        assert!(found.errors.is_empty());
    }

    #[test]
    fn l9_a_hard_coded_mode_is_an_error() {
        for text in [
            "fn f(s: Settings) -> Settings { s.with_proofs(Proofs::Sample) }",
            "fn f() -> Proofs { scx_num::Proofs::Defer }",
        ] {
            assert!(errors(text).iter().any(|e| e.contains("L9")), "{text}");
        }
        for text in [
            "fn f() -> Proofs { Proofs::Prove }",
            "#[cfg(test)] mod tests { fn t() -> Proofs { Proofs::Sample } }",
        ] {
            assert!(errors(text).is_empty(), "{text}");
        }
        assert!(
            scanned("scx-brep/src/op.rs", "fn f() -> Proofs { Proofs::Sample }")
                .errors
                .is_empty()
        );
    }
}
