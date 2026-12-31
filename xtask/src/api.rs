// Written for solidcorex. Apache-2.0.
//! `cargo xtask api [--check | --snippets]`: the public API reference in `docs/api/`.
//!
//! Each library crate is parsed with `syn` from its `lib.rs` down its module tree (inline and
//! file modules, `#[path]`, `#[cfg(test)]` skipped). An item counts when a path of `pub`
//! modules and `pub use` re-exports reaches it from the crate root; `pub(crate)`,
//! `pub(super)`, `pub(in ...)` and `#[doc(hidden)]` items, and `pub` items in a private module
//! that nothing re-exports, do not. The public inherent methods of a listed type, and the
//! items of a listed trait, are listed under it.
//!
//! - With no flag it rewrites, in `docs/api/<crate>.md`, the text between `<!-- api:begin -->`
//!   and `<!-- api:end -->`, and in `docs/11-api.md` the index between
//!   `<!-- api-index:begin -->` and `<!-- api-index:end -->`. Everything outside the markers is
//!   hand-written and kept. A crate with no file gets one with the markers.
//! - `--check` writes nothing and fails when any of those blocks differs from what it would
//!   write, or a relative link in those files resolves to nothing. Neither CI nor `cargo xtask lint` runs
//!   it: the docs are regenerated from time to time and may lag the code. Source links name the
//!   file, not the line, so a regeneration changes only what the public surface did.
//! - `--snippets` compiles and runs every ```` ```rust ```` block of those files as its own
//!   program, against the library crates by path, in `target/api-snippets/`.

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use proc_macro2::{LineColumn, TokenStream};
use quote::ToTokens;
use syn::spanned::Spanned;

use super::{Kind as DepKind, Role, layer_roles, manifest_deps, read};

const BEGIN: &str = "<!-- api:begin -->";
const END: &str = "<!-- api:end -->";
const INDEX_BEGIN: &str = "<!-- api-index:begin -->";
const INDEX_END: &str = "<!-- api-index:end -->";

/// What an item is.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum ItemKind {
    Fn,
    Struct,
    Enum,
    Union,
    Type,
    Trait,
    Const,
    Static,
    Macro,
}

/// One named item of a module, or one associated item of a type or trait.
#[derive(Clone, Debug)]
struct Item {
    name: String,
    kind: ItemKind,
    public: bool,
    sig: String,
    doc: String,
    /// The source file, relative to the repository root.
    file: String,
    line: usize,
    /// A `#[cfg(..)]` other than `test`, as written.
    cfg: Option<String>,
}

/// A `use` binding: `path` brought in as `name`, or every public name of `path` (`glob`).
#[derive(Clone, Debug)]
struct Use {
    public: bool,
    path: Vec<String>,
    name: Option<String>,
    file: String,
}

#[derive(Debug, Default)]
struct Module {
    parent: Option<usize>,
    items: Vec<Item>,
    uses: Vec<Use>,
    /// Child modules: name, `pub`, index.
    children: Vec<(String, bool, usize)>,
    /// Inherent impls: the self type's path, then its public associated items.
    impls: Vec<(Vec<String>, Vec<Item>)>,
    /// Self types of `impl Error for T`.
    error_impls: Vec<Vec<String>>,
    file: String,
    doc: String,
}

struct Crate {
    /// `scx-brep`.
    name: String,
    /// `scx_brep`.
    ident: String,
    modules: Vec<Module>,
}

/// What a path names.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Target {
    /// Crate, module, item index in that module.
    Item(usize, usize, usize),
    /// Crate, module.
    Module(usize, usize),
    /// A path outside the workspace, as written.
    External(String),
}

/// The source text between two positions, whitespace collapsed.
fn slice(lines: &[Vec<char>], start: LineColumn, end: LineColumn) -> String {
    let (l0, c0) = (start.line, start.column);
    let (l1, c1) = (end.line, end.column);
    let mut out = String::new();
    for l in l0..=l1 {
        let Some(line) = lines.get(l.saturating_sub(1)) else {
            break;
        };
        let from = if l == l0 { c0 } else { 0 };
        let to = if l == l1 {
            c1.min(line.len())
        } else {
            line.len()
        };
        if from < to {
            out.extend(line.get(from..to).unwrap_or(&[]));
        }
        out.push(' ');
    }
    let mut collapsed = String::new();
    for w in out.split_whitespace() {
        if !collapsed.is_empty() {
            collapsed.push(' ');
        }
        collapsed.push_str(w);
    }
    collapsed
        .replace("( ", "(")
        .replace(" )", ")")
        .replace(",)", ")")
        .replace("< ", "<")
        .replace(",>", ">")
        .replace(" >", ">")
        .replace("[ ", "[")
        .replace(" ]", "]")
}

fn first_last(tokens: TokenStream) -> Option<(LineColumn, LineColumn)> {
    let mut first = None;
    let mut last = None;
    for t in tokens {
        if first.is_none() {
            first = Some(t.span().start());
        }
        last = Some(t.span().end());
    }
    Some((first?, last?))
}

fn is_public(vis: &syn::Visibility) -> bool {
    matches!(vis, syn::Visibility::Public(_))
}

fn doc_of(attrs: &[syn::Attribute]) -> String {
    let mut lines = Vec::new();
    for a in attrs {
        if !a.path().is_ident("doc") {
            continue;
        }
        if let syn::Meta::NameValue(nv) = &a.meta
            && let syn::Expr::Lit(syn::ExprLit {
                lit: syn::Lit::Str(s),
                ..
            }) = &nv.value
        {
            let v = s.value();
            lines.push(v.strip_prefix(' ').unwrap_or(&v).to_string());
        }
    }
    lines.join("\n")
}

/// `#[cfg(test)]` (skip), another cfg (kept, as written), or none.
fn cfg_of(attrs: &[syn::Attribute]) -> Result<Option<String>, ()> {
    let mut out = None;
    for a in attrs {
        if a.path().is_ident("cfg")
            && let syn::Meta::List(l) = &a.meta
        {
            let t = l.tokens.to_string();
            if t == "test" || t == "doctest" {
                return Err(());
            }
            out = Some(t);
        }
    }
    Ok(out)
}

fn hidden(attrs: &[syn::Attribute]) -> bool {
    attrs.iter().any(|a| {
        a.path().is_ident("doc")
            && matches!(&a.meta, syn::Meta::List(l) if l.tokens.to_string() == "hidden")
    })
}

fn path_of(p: &syn::Path) -> Vec<String> {
    p.segments.iter().map(|s| s.ident.to_string()).collect()
}

fn type_path(ty: &syn::Type) -> Option<Vec<String>> {
    match ty {
        syn::Type::Path(p) if p.qself.is_none() => Some(path_of(&p.path)),
        _ => None,
    }
}

fn flatten_use(
    tree: &syn::UseTree,
    prefix: &mut Vec<String>,
    out: &mut Vec<(Vec<String>, Option<String>)>,
) {
    match tree {
        syn::UseTree::Path(p) => {
            prefix.push(p.ident.to_string());
            flatten_use(&p.tree, prefix, out);
            prefix.pop();
        }
        syn::UseTree::Name(n) => {
            let name = n.ident.to_string();
            if name == "self" {
                let bind = prefix.last().cloned();
                out.push((prefix.clone(), bind));
            } else {
                let mut p = prefix.clone();
                p.push(name.clone());
                out.push((p, Some(name)));
            }
        }
        syn::UseTree::Rename(r) => {
            let mut p = prefix.clone();
            let name = r.ident.to_string();
            if name != "self" {
                p.push(name);
            }
            out.push((p, Some(r.rename.to_string())));
        }
        syn::UseTree::Glob(_) => out.push((prefix.clone(), None)),
        syn::UseTree::Group(g) => {
            for t in &g.items {
                flatten_use(t, prefix, out);
            }
        }
    }
}

struct Parser<'a> {
    root: &'a Path,
    modules: Vec<Module>,
    /// The crate's `macro_rules!` macros that define a named item: its kind and visibility.
    macros: BTreeMap<String, (ItemKind, MacroVis)>,
}

/// The visibility of the item a macro defines.
#[derive(Clone, Copy, Debug)]
enum MacroVis {
    /// Written `pub` in the macro.
    Public,
    /// Taken from the call (`$vis`).
    Call,
    /// Anything else.
    Private,
}

/// The first item a `macro_rules!` body defines from a metavariable (`pub struct $name`), if any.
fn macro_defines(body: &TokenStream) -> Option<(ItemKind, MacroVis)> {
    fn flatten(t: TokenStream, out: &mut Vec<proc_macro2::TokenTree>) {
        for tt in t {
            if let proc_macro2::TokenTree::Group(g) = &tt {
                flatten(g.stream(), out);
            } else {
                out.push(tt);
            }
        }
    }
    let mut toks = Vec::new();
    flatten(body.clone(), &mut toks);
    let word = |i: usize| match toks.get(i) {
        Some(proc_macro2::TokenTree::Ident(id)) => Some(id.to_string()),
        _ => None,
    };
    let dollar = |i: usize| matches!(toks.get(i), Some(proc_macro2::TokenTree::Punct(p)) if p.as_char() == '$');
    for i in 1..toks.len() {
        let kind = match word(i).as_deref() {
            Some("struct") => ItemKind::Struct,
            Some("enum") => ItemKind::Enum,
            Some("union") => ItemKind::Union,
            Some("trait") => ItemKind::Trait,
            _ => continue,
        };
        if !dollar(i + 1) {
            continue;
        }
        let vis = if word(i - 1).as_deref() == Some("pub") {
            MacroVis::Public
        } else if i >= 2 && dollar(i - 2) {
            MacroVis::Call
        } else {
            MacroVis::Private
        };
        return Some((kind, vis));
    }
    None
}

/// The leading doc attributes, visibility and item name of a macro call (`id!(/// A face. FaceId, ..)`).
fn macro_call(tokens: TokenStream) -> Option<(Vec<syn::Attribute>, syn::Visibility, syn::Ident)> {
    use syn::parse::Parser as _;
    let parse = |input: syn::parse::ParseStream| {
        let attrs = input.call(syn::Attribute::parse_outer)?;
        let vis: syn::Visibility = input.parse()?;
        while input.peek(syn::Token![struct])
            || input.peek(syn::Token![enum])
            || input.peek(syn::Token![union])
            || input.peek(syn::Token![trait])
        {
            let _: proc_macro2::TokenTree = input.parse()?;
        }
        let name: syn::Ident = input.parse()?;
        let _: TokenStream = input.parse()?;
        Ok((attrs, vis, name))
    };
    parse.parse2(tokens).ok()
}

/// Where a file module's children live: beside `lib.rs` / `mod.rs`, else in a directory named
/// after the file.
fn child_dir(file: &Path) -> PathBuf {
    let stem = file.file_stem().and_then(|s| s.to_str()).unwrap_or("");
    let dir = file.parent().map_or_else(PathBuf::new, Path::to_path_buf);
    if stem == "lib" || stem == "mod" || stem == "main" {
        dir
    } else {
        dir.join(stem)
    }
}

impl Parser<'_> {
    fn rel(&self, p: &Path) -> String {
        p.strip_prefix(self.root)
            .unwrap_or(p)
            .to_string_lossy()
            .replace('\\', "/")
    }

    fn file_module(&mut self, file: &Path, parent: Option<usize>) -> Result<usize, String> {
        let text = read(file)?;
        let ast = syn::parse_file(&text).map_err(|e| format!("{}: {e}", file.display()))?;
        let lines: Vec<Vec<char>> = text.lines().map(|l| l.chars().collect()).collect();
        let idx = self.modules.len();
        self.modules.push(Module {
            parent,
            file: self.rel(file),
            doc: doc_of(&ast.attrs),
            ..Module::default()
        });
        self.items(idx, &ast.items, &lines, file, &child_dir(file))?;
        Ok(idx)
    }

    fn item(
        &self,
        name: String,
        kind: ItemKind,
        public: bool,
        attrs: &[syn::Attribute],
        sig: String,
        line: usize,
        file: &Path,
    ) -> Option<Item> {
        let cfg = cfg_of(attrs).ok()?;
        if hidden(attrs) {
            return None;
        }
        Some(Item {
            name,
            kind,
            public,
            sig,
            doc: doc_of(attrs),
            file: self.rel(file),
            line,
            cfg,
        })
    }

    #[allow(clippy::too_many_lines)]
    fn items(
        &mut self,
        idx: usize,
        items: &[syn::Item],
        lines: &[Vec<char>],
        file: &Path,
        dir: &Path,
    ) -> Result<(), String> {
        for it in items {
            let span = |t: TokenStream| first_last(t);
            let sig_of = |start: LineColumn, end: LineColumn| {
                let s = slice(lines, start, end);
                s.strip_prefix("pub ").map(str::to_string).unwrap_or(s)
            };
            let found: Option<Item> = match it {
                syn::Item::Fn(f) => {
                    let mut sig = f.sig.clone();
                    sig.generics.where_clause = None;
                    let start = f.vis.span().start();
                    let (s, e) = span(sig.to_token_stream()).ok_or("empty fn")?;
                    let start = if is_public(&f.vis) { start } else { s };
                    self.item(
                        f.sig.ident.to_string(),
                        ItemKind::Fn,
                        is_public(&f.vis),
                        &f.attrs,
                        sig_of(start, e),
                        start.line,
                        file,
                    )
                }
                syn::Item::Struct(s) => {
                    let end = head_end(&s.ident, &s.generics);
                    let start = s.vis.span().start();
                    self.item(
                        s.ident.to_string(),
                        ItemKind::Struct,
                        is_public(&s.vis),
                        &s.attrs,
                        sig_of(start, end),
                        start.line,
                        file,
                    )
                }
                syn::Item::Enum(s) => {
                    let end = head_end(&s.ident, &s.generics);
                    let start = s.vis.span().start();
                    self.item(
                        s.ident.to_string(),
                        ItemKind::Enum,
                        is_public(&s.vis),
                        &s.attrs,
                        sig_of(start, end),
                        start.line,
                        file,
                    )
                }
                syn::Item::Union(s) => {
                    let end = head_end(&s.ident, &s.generics);
                    let start = s.vis.span().start();
                    self.item(
                        s.ident.to_string(),
                        ItemKind::Union,
                        is_public(&s.vis),
                        &s.attrs,
                        sig_of(start, end),
                        start.line,
                        file,
                    )
                }
                syn::Item::Trait(t) => {
                    let mut end = head_end(&t.ident, &t.generics);
                    if let Some((_, e)) = span(t.supertraits.to_token_stream()) {
                        end = e;
                    }
                    let start = t.vis.span().start();
                    let found = self.item(
                        t.ident.to_string(),
                        ItemKind::Trait,
                        is_public(&t.vis),
                        &t.attrs,
                        sig_of(start, end),
                        start.line,
                        file,
                    );
                    if found.is_some() {
                        let mut assoc = Vec::new();
                        for ti in &t.items {
                            if let Some(a) = self.trait_item(ti, lines, file) {
                                assoc.push(a);
                            }
                        }
                        self.modules
                            .get_mut(idx)
                            .ok_or("module")?
                            .impls
                            .push((vec![t.ident.to_string()], assoc));
                    }
                    found
                }
                syn::Item::Type(t) => {
                    let start = t.vis.span().start();
                    let (_, e) = span(t.ty.to_token_stream()).ok_or("empty type")?;
                    self.item(
                        t.ident.to_string(),
                        ItemKind::Type,
                        is_public(&t.vis),
                        &t.attrs,
                        sig_of(start, e),
                        start.line,
                        file,
                    )
                }
                syn::Item::Const(c) => {
                    let start = c.vis.span().start();
                    let (_, e) = span(c.ty.to_token_stream()).ok_or("empty const")?;
                    if c.ident == "_" {
                        None
                    } else {
                        self.item(
                            c.ident.to_string(),
                            ItemKind::Const,
                            is_public(&c.vis),
                            &c.attrs,
                            sig_of(start, e),
                            start.line,
                            file,
                        )
                    }
                }
                syn::Item::Static(c) => {
                    let start = c.vis.span().start();
                    let (_, e) = span(c.ty.to_token_stream()).ok_or("empty static")?;
                    self.item(
                        c.ident.to_string(),
                        ItemKind::Static,
                        is_public(&c.vis),
                        &c.attrs,
                        sig_of(start, e),
                        start.line,
                        file,
                    )
                }
                syn::Item::Macro(m) => {
                    let exported = m.attrs.iter().any(|a| a.path().is_ident("macro_export"));
                    if let Some(id) = &m.ident
                        && let Some(def) = macro_defines(&m.mac.tokens)
                    {
                        self.macros.insert(id.to_string(), def);
                    }
                    let called = m.mac.path.get_ident().map(ToString::to_string);
                    let defined = called.as_ref().and_then(|c| self.macros.get(c)).copied();
                    match (&m.ident, exported) {
                        (None, _) if defined.is_some() && cfg_of(&m.attrs).is_ok() => {
                            let (kind, mvis) = defined.ok_or("macro")?;
                            macro_call(m.mac.tokens.clone()).and_then(|(attrs, vis, name)| {
                                let public = match mvis {
                                    MacroVis::Public => true,
                                    MacroVis::Call => is_public(&vis),
                                    MacroVis::Private => false,
                                };
                                let word = match kind {
                                    ItemKind::Enum => "enum",
                                    ItemKind::Union => "union",
                                    ItemKind::Trait => "trait",
                                    _ => "struct",
                                };
                                let line = name.span().start().line;
                                let mac = called.clone().unwrap_or_default();
                                self.item(
                                    name.to_string(),
                                    kind,
                                    public,
                                    &attrs,
                                    format!("{word} {name} (made by `{mac}!`)"),
                                    line,
                                    file,
                                )
                            })
                        }
                        (Some(id), true) => {
                            let line = m.mac.path.span().start().line;
                            self.item(
                                id.to_string(),
                                ItemKind::Macro,
                                true,
                                &m.attrs,
                                format!("macro_rules! {id}"),
                                line,
                                file,
                            )
                        }
                        _ => None,
                    }
                }
                syn::Item::Use(u) => {
                    if cfg_of(&u.attrs).is_ok() {
                        let mut flat = Vec::new();
                        flatten_use(&u.tree, &mut Vec::new(), &mut flat);
                        for (path, name) in flat {
                            let entry = Use {
                                public: is_public(&u.vis) && !hidden(&u.attrs),
                                path,
                                name,
                                file: self.rel(file),
                            };
                            self.modules.get_mut(idx).ok_or("module")?.uses.push(entry);
                        }
                    }
                    None
                }
                syn::Item::Mod(m) => {
                    if cfg_of(&m.attrs).is_err() {
                        continue;
                    }
                    let name = m.ident.to_string();
                    let child = if let Some((_, content)) = &m.content {
                        let c = self.modules.len();
                        self.modules.push(Module {
                            parent: Some(idx),
                            file: self.rel(file),
                            doc: doc_of(&m.attrs),
                            ..Module::default()
                        });
                        self.items(c, content, lines, file, &dir.join(&name))?;
                        c
                    } else {
                        let explicit = m.attrs.iter().find_map(|a| {
                            if !a.path().is_ident("path") {
                                return None;
                            }
                            match &a.meta {
                                syn::Meta::NameValue(syn::MetaNameValue {
                                    value:
                                        syn::Expr::Lit(syn::ExprLit {
                                            lit: syn::Lit::Str(s),
                                            ..
                                        }),
                                    ..
                                }) => Some(s.value()),
                                _ => None,
                            }
                        });
                        let path = if let Some(p) = explicit {
                            file.parent().unwrap_or(dir).join(p)
                        } else {
                            let flat = dir.join(format!("{name}.rs"));
                            if flat.is_file() {
                                flat
                            } else {
                                dir.join(&name).join("mod.rs")
                            }
                        };
                        let c = self.file_module(&path, Some(idx))?;
                        let outer = doc_of(&m.attrs);
                        if let Some(md) = self.modules.get_mut(c)
                            && !outer.is_empty()
                        {
                            md.doc = outer;
                        }
                        c
                    };
                    self.modules.get_mut(idx).ok_or("module")?.children.push((
                        name,
                        is_public(&m.vis) && !hidden(&m.attrs),
                        child,
                    ));
                    None
                }
                syn::Item::Impl(im) => {
                    if cfg_of(&im.attrs).is_err() {
                        continue;
                    }
                    let Some(self_path) = type_path(&im.self_ty) else {
                        continue;
                    };
                    if let Some((_, trait_path, _)) = &im.trait_ {
                        let tp = path_of(trait_path);
                        let is_error = tp.last().is_some_and(|l| l == "Error")
                            && (tp.len() == 1 || tp.iter().any(|s| s == "error"));
                        if is_error {
                            self.modules
                                .get_mut(idx)
                                .ok_or("module")?
                                .error_impls
                                .push(self_path);
                        }
                        continue;
                    }
                    let mut assoc = Vec::new();
                    for ii in &im.items {
                        if let Some(a) = self.impl_item(ii, lines, file) {
                            assoc.push(a);
                        }
                    }
                    self.modules
                        .get_mut(idx)
                        .ok_or("module")?
                        .impls
                        .push((self_path, assoc));
                    None
                }
                _ => None,
            };
            // A `#[macro_export]` macro lives at the crate root, wherever it is written.
            let home = if found
                .as_ref()
                .is_some_and(|f| matches!(f.kind, ItemKind::Macro))
            {
                0
            } else {
                idx
            };
            if let Some(f) = found {
                self.modules.get_mut(home).ok_or("module")?.items.push(f);
            }
        }
        Ok(())
    }

    fn impl_item(&self, ii: &syn::ImplItem, lines: &[Vec<char>], file: &Path) -> Option<Item> {
        match ii {
            syn::ImplItem::Fn(f) if is_public(&f.vis) => {
                let mut sig = f.sig.clone();
                sig.generics.where_clause = None;
                let (_, e) = first_last(sig.to_token_stream())?;
                let start = f.vis.span().start();
                let s = slice(lines, start, e);
                let s = s.strip_prefix("pub ").map(str::to_string).unwrap_or(s);
                self.item(
                    f.sig.ident.to_string(),
                    ItemKind::Fn,
                    true,
                    &f.attrs,
                    s,
                    start.line,
                    file,
                )
            }
            syn::ImplItem::Const(c) if is_public(&c.vis) => {
                let (_, e) = first_last(c.ty.to_token_stream())?;
                let start = c.vis.span().start();
                let s = slice(lines, start, e);
                let s = s.strip_prefix("pub ").map(str::to_string).unwrap_or(s);
                self.item(
                    c.ident.to_string(),
                    ItemKind::Const,
                    true,
                    &c.attrs,
                    s,
                    start.line,
                    file,
                )
            }
            _ => None,
        }
    }

    fn trait_item(&self, ti: &syn::TraitItem, lines: &[Vec<char>], file: &Path) -> Option<Item> {
        match ti {
            syn::TraitItem::Fn(f) => {
                let mut sig = f.sig.clone();
                sig.generics.where_clause = None;
                let (s, e) = first_last(sig.to_token_stream())?;
                self.item(
                    f.sig.ident.to_string(),
                    ItemKind::Fn,
                    true,
                    &f.attrs,
                    slice(lines, s, e),
                    s.line,
                    file,
                )
            }
            syn::TraitItem::Const(c) => {
                let (s, _) = first_last(c.const_token.to_token_stream())?;
                let (_, e) = first_last(c.ty.to_token_stream())?;
                self.item(
                    c.ident.to_string(),
                    ItemKind::Const,
                    true,
                    &c.attrs,
                    slice(lines, s, e),
                    s.line,
                    file,
                )
            }
            syn::TraitItem::Type(t) => {
                let (s, _) = first_last(t.type_token.to_token_stream())?;
                let e = t.ident.span().end();
                self.item(
                    t.ident.to_string(),
                    ItemKind::Type,
                    true,
                    &t.attrs,
                    slice(lines, s, e),
                    s.line,
                    file,
                )
            }
            _ => None,
        }
    }
}

/// The end of `name<generics>` in a struct, enum, union or trait head.
fn head_end(ident: &syn::Ident, generics: &syn::Generics) -> LineColumn {
    match &generics.gt_token {
        Some(gt) => gt.span.end(),
        None => ident.span().end(),
    }
}

// ---- resolution --------------------------------------------------------------------

struct World {
    crates: Vec<Crate>,
    /// The names being looked up, to cut cycles through glob imports.
    #[allow(
        clippy::disallowed_types,
        reason = "xtask runs on one thread; this is only a cycle guard"
    )]
    stack: std::cell::RefCell<Vec<(usize, usize, String)>>,
}

impl World {
    fn crate_by_ident(&self, ident: &str) -> Option<usize> {
        self.crates.iter().position(|c| c.ident == ident)
    }

    fn module(&self, c: usize, m: usize) -> Option<&Module> {
        self.crates.get(c)?.modules.get(m)
    }

    /// Everything `name` names inside module `(c, m)`, `public_only` for a view from outside.
    fn name_in(
        &self,
        c: usize,
        m: usize,
        name: &str,
        public_only: bool,
        depth: usize,
    ) -> Vec<Target> {
        let mut out = Vec::new();
        if depth > 24 {
            return out;
        }
        let Some(md) = self.module(c, m) else {
            return out;
        };
        let key = (c, m, name.to_string());
        if self.stack.borrow().contains(&key) {
            return out;
        }
        self.stack.borrow_mut().push(key);
        for (i, it) in md.items.iter().enumerate() {
            if it.name == name && (it.public || !public_only) {
                out.push(Target::Item(c, m, i));
            }
        }
        for (n, public, child) in &md.children {
            if n == name && (*public || !public_only) {
                out.push(Target::Module(c, *child));
            }
        }
        for u in &md.uses {
            if public_only && !u.public {
                continue;
            }
            match &u.name {
                Some(n) if n == name => out.extend(self.resolve(c, m, &u.path, depth + 1)),
                None => {
                    for t in self.resolve(c, m, &u.path, depth + 1) {
                        if let Target::Module(c2, m2) = t {
                            out.extend(self.name_in(c2, m2, name, true, depth + 1));
                        }
                    }
                }
                _ => {}
            }
        }
        self.stack.borrow_mut().pop();
        out.sort();
        out.dedup();
        out
    }

    fn resolve(&self, c: usize, m: usize, path: &[String], depth: usize) -> Vec<Target> {
        let Some((first, rest)) = path.split_first() else {
            return vec![Target::Module(c, m)];
        };
        let mut cur: Vec<Target> = match first.as_str() {
            "crate" => vec![Target::Module(c, 0)],
            "self" => vec![Target::Module(c, m)],
            "super" => match self.module(c, m).and_then(|md| md.parent) {
                Some(p) => vec![Target::Module(c, p)],
                None => return Vec::new(),
            },
            name => {
                // A name already being looked up here (`pub use m::{.., m}`) names nothing new.
                if self
                    .stack
                    .borrow()
                    .iter()
                    .any(|(c0, m0, n)| (*c0, *m0) == (c, m) && n == name)
                {
                    return Vec::new();
                }
                let local = self.name_in(c, m, name, false, depth + 1);
                if !local.is_empty() {
                    local
                } else if let Some(c2) = self.crate_by_ident(name) {
                    vec![Target::Module(c2, 0)]
                } else {
                    return vec![Target::External(path.join("::"))];
                }
            }
        };
        for seg in rest {
            let mut next = Vec::new();
            for t in &cur {
                match t {
                    Target::Module(c2, m2) => {
                        let public_only = *c2 != c;
                        if seg == "super" {
                            if let Some(p) = self.module(*c2, *m2).and_then(|md| md.parent) {
                                next.push(Target::Module(*c2, p));
                            }
                        } else {
                            next.extend(self.name_in(*c2, *m2, seg, public_only, depth + 1));
                        }
                    }
                    Target::External(p) => next.push(Target::External(format!("{p}::{seg}"))),
                    Target::Item(..) => {}
                }
            }
            cur = next;
        }
        cur
    }

    /// Module `(c, m)`'s public names, as seen from outside it: (name, targets, the `pub use`
    /// that brought it, if any).
    fn exports(
        &self,
        c: usize,
        m: usize,
        depth: usize,
        seen: &mut BTreeSet<(usize, usize)>,
    ) -> Vec<(String, Target, Option<Use>)> {
        let mut out = Vec::new();
        if depth > 24 || !seen.insert((c, m)) {
            return out;
        }
        let Some(md) = self.module(c, m) else {
            return out;
        };
        for (i, it) in md.items.iter().enumerate() {
            if it.public {
                out.push((it.name.clone(), Target::Item(c, m, i), None));
            }
        }
        for (n, public, child) in &md.children {
            if *public {
                out.push((n.clone(), Target::Module(c, *child), None));
            }
        }
        for u in md.uses.iter().filter(|u| u.public) {
            let targets = self.resolve(c, m, &u.path, depth + 1);
            match &u.name {
                Some(n) => {
                    for t in targets {
                        out.push((n.clone(), t, Some(u.clone())));
                    }
                }
                None => {
                    for t in targets {
                        match t {
                            Target::Module(c2, m2) => {
                                for (n, t2, _) in self.exports(c2, m2, depth + 1, seen) {
                                    out.push((n, t2, Some(u.clone())));
                                }
                            }
                            Target::External(p) => {
                                out.push(("*".to_string(), Target::External(p), Some(u.clone())));
                            }
                            Target::Item(..) => {}
                        }
                    }
                }
            }
        }
        seen.remove(&(c, m));
        out
    }
}

/// One crate's public surface.
#[derive(Default)]
struct Surface {
    /// Item (module, index) to its shortest public path.
    items: BTreeMap<(usize, usize), String>,
    /// Public module paths, with the module.
    modules: Vec<(String, usize)>,
    /// Re-exports: public path, what it names, the `use` line.
    reexports: Vec<(String, Target, Use)>,
}

fn surface(world: &World, c: usize) -> Surface {
    let mut s = Surface::default();
    let Some(cr) = world.crates.get(c) else {
        return s;
    };
    let mut queue = VecDeque::new();
    let mut visited = BTreeSet::new();
    queue.push_back((0usize, cr.ident.clone()));
    visited.insert(0usize);
    while let Some((m, prefix)) = queue.pop_front() {
        let mut exports = world.exports(c, m, 0, &mut BTreeSet::new());
        exports.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        exports.dedup_by(|a, b| a.0 == b.0 && a.1 == b.1);
        for (name, target, via) in exports {
            let path = format!("{prefix}::{name}");
            let is_def = via.is_none();
            match &target {
                Target::Item(c2, m2, i) if *c2 == c => {
                    s.items.entry((*m2, *i)).or_insert_with(|| path.clone());
                }
                Target::Module(c2, m2) if *c2 == c && visited.insert(*m2) => {
                    s.modules.push((path.clone(), *m2));
                    queue.push_back((*m2, path.clone()));
                }
                _ => {}
            }
            if let (false, Some(u)) = (is_def, via) {
                let local_module = matches!(target, Target::Module(c2, _) if c2 == c);
                if !local_module {
                    s.reexports.push((path, target, u));
                }
            }
        }
    }
    s.reexports.sort_by(|a, b| a.0.cmp(&b.0));
    s.reexports.dedup_by(|a, b| a.0 == b.0 && a.1 == b.1);
    s
}

// ---- rendering ---------------------------------------------------------------------

/// The first sentence of the first paragraph, intra-doc links reduced to their text.
fn summary(doc: &str) -> String {
    let para: Vec<&str> = doc
        .lines()
        .map(str::trim)
        .take_while(|l| !l.is_empty())
        .collect();
    let mut p = para.join(" ");
    if p.starts_with('#') || p.starts_with("```") {
        p.clear();
    }
    if p.chars().count() > 200 {
        let mut cut = None;
        for (i, _) in p.match_indices(". ") {
            if i >= 30 {
                cut = Some(i + 1);
                break;
            }
        }
        if let Some(c) = cut {
            p.truncate(c);
        }
    }
    cell(&delink(&p))
}

/// `[`X`]` and `[text](target)` / `[text][ref]` reduced to `` `X` `` and `text` (web links kept).
fn delink(s: &str) -> String {
    let chars: Vec<char> = s.chars().collect();
    let mut out = String::new();
    let mut i = 0;
    while let Some(&ch) = chars.get(i) {
        if ch == '[' {
            let mut depth = 0;
            let mut j = i;
            let mut close = None;
            while let Some(&cj) = chars.get(j) {
                if cj == '[' {
                    depth += 1;
                } else if cj == ']' {
                    depth -= 1;
                    if depth == 0 {
                        close = Some(j);
                        break;
                    }
                }
                j += 1;
            }
            if let Some(j) = close {
                let inner: String = chars.get(i + 1..j).unwrap_or(&[]).iter().collect();
                match chars.get(j + 1) {
                    Some('(') => {
                        let end = (j + 1..chars.len()).find(|&k| chars.get(k) == Some(&')'));
                        if let Some(e) = end {
                            let target: String =
                                chars.get(j + 2..e).unwrap_or(&[]).iter().collect();
                            if target.starts_with("http") {
                                let _ = write!(out, "[{inner}]({target})");
                            } else {
                                out.push_str(&inner);
                            }
                            i = e + 1;
                            continue;
                        }
                    }
                    Some('[') => {
                        let end = (j + 1..chars.len()).find(|&k| chars.get(k) == Some(&']'));
                        if let Some(e) = end {
                            out.push_str(&inner);
                            i = e + 1;
                            continue;
                        }
                    }
                    _ => {
                        if inner.starts_with('`') && inner.ends_with('`') {
                            out.push_str(&inner);
                            i = j + 1;
                            continue;
                        }
                    }
                }
            }
        }
        out.push(ch);
        i += 1;
    }
    out
}

/// Text safe in a table cell: `|` escaped, and `<`, `>` outside code spans as entities.
fn cell(s: &str) -> String {
    let mut out = String::new();
    let mut code = false;
    for ch in s.chars() {
        match ch {
            '`' => {
                code = !code;
                out.push(ch);
            }
            '|' => out.push_str("\\|"),
            '<' if !code => out.push_str("&lt;"),
            '>' if !code => out.push_str("&gt;"),
            _ => out.push(ch),
        }
    }
    out
}

/// A signature as an inline code span.
fn code(s: &str) -> String {
    let s = s.replace('|', "\\|");
    if s.contains('`') {
        format!("`` {s} ``")
    } else {
        format!("`{s}`")
    }
}

fn source(it: &Item) -> String {
    let short = it.file.rsplit('/').next().unwrap_or(&it.file);
    format!("[{short}](../../{})", it.file)
}

fn row(path: &str, it: &Item) -> String {
    let mut desc = summary(&it.doc);
    if desc.is_empty() {
        desc = "—".to_string();
    }
    if let Some(c) = &it.cfg {
        let _ = write!(desc, " (`cfg({c})`)");
    }
    format!(
        "| `{path}` | {} | {} | {desc} |\n",
        code(&it.sig),
        source(it)
    )
}

const HEAD: &str = "| Item | Signature | Source | Description |\n|---|---|---|---|\n";

struct Rendered {
    block: String,
    count: usize,
    purpose: String,
}

fn crate_purpose(cr: &Crate) -> String {
    cr.modules
        .first()
        .map_or_else(String::new, |m| summary(&m.doc))
}

#[allow(clippy::too_many_lines)]
fn render(world: &World, c: usize, layer: usize, deps: &[String]) -> Rendered {
    let Some(cr) = world.crates.get(c) else {
        return Rendered {
            block: String::new(),
            count: 0,
            purpose: String::new(),
        };
    };
    let s = surface(world, c);
    // Error types: `impl Error for T`, or a name ending in Error or Cause.
    let mut error_items = BTreeSet::new();
    let mut methods: BTreeMap<(usize, usize), Vec<&Item>> = BTreeMap::new();
    for (mi, md) in cr.modules.iter().enumerate() {
        for p in &md.error_impls {
            for t in world.resolve(c, mi, p, 0) {
                if let Target::Item(c2, m2, i) = t
                    && c2 == c
                {
                    error_items.insert((m2, i));
                }
            }
        }
        for (p, assoc) in &md.impls {
            for t in world.resolve(c, mi, p, 0) {
                if let Target::Item(c2, m2, i) = t
                    && c2 == c
                    && s.items.contains_key(&(m2, i))
                {
                    methods.entry((m2, i)).or_default().extend(assoc.iter());
                }
            }
        }
    }
    let mut fns = String::new();
    let mut types = String::new();
    let mut traits = String::new();
    let mut errors = String::new();
    let mut consts = String::new();
    let mut count = 0;
    let mut documented = 0;
    let mut rows: Vec<(&String, (usize, usize), &Item)> = s
        .items
        .iter()
        .filter_map(|(k, p)| Some((p, *k, cr.modules.get(k.0)?.items.get(k.1)?)))
        .collect();
    rows.sort_by(|a, b| a.0.cmp(b.0));
    for (path, key, it) in rows {
        count += 1;
        documented += usize::from(!it.doc.is_empty());
        let mut text = row(path, it);
        let mut assoc: Vec<&Item> = methods.get(&key).cloned().unwrap_or_default();
        assoc.sort_by(|a, b| (&a.file, a.line).cmp(&(&b.file, b.line)));
        let tail = path.rsplit("::").next().unwrap_or(path);
        for a in assoc {
            count += 1;
            documented += usize::from(!a.doc.is_empty());
            text.push_str(&row(&format!("{tail}::{}", a.name), a));
        }
        let is_error = error_items.contains(&key)
            || (matches!(it.kind, ItemKind::Struct | ItemKind::Enum)
                && (it.name.ends_with("Error") || it.name.ends_with("Cause")));
        let target = match it.kind {
            ItemKind::Fn => &mut fns,
            ItemKind::Trait => &mut traits,
            ItemKind::Const | ItemKind::Static | ItemKind::Macro => &mut consts,
            _ if is_error => &mut errors,
            _ => &mut types,
        };
        target.push_str(&text);
    }
    let mut b = String::new();
    let _ = writeln!(b, "{BEGIN}");
    let _ = writeln!(
        b,
        "<!-- Generated by `cargo xtask api`; edit outside the markers. -->\n"
    );
    let purpose = crate_purpose(cr);
    let _ = writeln!(b, "**Purpose:** {purpose}\n");
    let dep_text = if deps.is_empty() {
        "std only".to_string()
    } else {
        deps.iter()
            .map(|d| format!("[`{d}`]({d}.md)"))
            .collect::<Vec<_>>()
            .join(", ")
    };
    let _ = writeln!(
        b,
        "**Layer:** {} · **Path:** `{}` · **Depends on:** {dep_text} · **Public items:** {count} ({documented} with a doc comment)\n",
        layer_label(&cr.name, layer),
        cr.ident
    );
    for (title, body) in [
        ("Entry-point functions", &fns),
        ("Types", &types),
        ("Traits", &traits),
        ("Errors", &errors),
        ("Constants, statics and macros", &consts),
    ] {
        if body.is_empty() {
            continue;
        }
        let _ = writeln!(b, "### {title}\n\n{HEAD}{body}");
    }
    if !s.modules.is_empty() {
        let _ = writeln!(
            b,
            "### Public modules\n\n| Module | Source | Description |\n|---|---|---|"
        );
        let mut mods = s.modules.clone();
        mods.sort();
        for (p, m) in mods {
            if let Some(md) = cr.modules.get(m) {
                let short = md.file.rsplit('/').next().unwrap_or(&md.file);
                let d = summary(&md.doc);
                let d = if d.is_empty() { "—".to_string() } else { d };
                let _ = writeln!(b, "| `{p}` | [{short}](../../{}) | {d} |", md.file);
            }
        }
        b.push('\n');
    }
    if !s.reexports.is_empty() {
        let _ = writeln!(
            b,
            "### Re-exports\n\nNames a `pub use` makes public at a path other than where they are defined.\n\n| Public path | Defined at | Source | `use` line |\n|---|---|---|---|"
        );
        for (p, t, u) in &s.reexports {
            let short = u.file.rsplit('/').next().unwrap_or(&u.file);
            let at = format!("[{short}](../../{})", u.file);
            let (defined, src) = match t {
                Target::Item(c2, m2, i) => {
                    let it = world
                        .crates
                        .get(*c2)
                        .and_then(|k| k.modules.get(*m2))
                        .and_then(|md| md.items.get(*i));
                    let name = world
                        .crates
                        .get(*c2)
                        .map_or_else(String::new, |k| k.name.clone());
                    match it {
                        Some(it) if *c2 == c => (format!("`{}`", it.name), source(it)),
                        Some(it) => (format!("[`{name}`]({name}.md) `{}`", it.name), source(it)),
                        None => (String::new(), String::new()),
                    }
                }
                Target::Module(c2, m2) => {
                    let name = world
                        .crates
                        .get(*c2)
                        .map_or_else(String::new, |k| k.name.clone());
                    let md = world.module(*c2, *m2);
                    let src = md.map_or_else(String::new, |md| {
                        let short = md.file.rsplit('/').next().unwrap_or(&md.file);
                        format!("[{short}](../../{})", md.file)
                    });
                    (format!("module of [`{name}`]({name}.md)"), src)
                }
                Target::External(e) => (format!("`{e}` (outside the workspace)"), "—".to_string()),
            };
            let _ = writeln!(b, "| `{p}` | {defined} | {src} | {at} |");
        }
        b.push('\n');
    }
    let _ = write!(b, "{END}");
    Rendered {
        block: b,
        count,
        purpose,
    }
}

/// Replace the text between `begin` and `end` (inclusive) with `block`.
fn splice(text: &str, begin: &str, end: &str, block: &str) -> Option<String> {
    let a = text.find(begin)?;
    let e = text.get(a..)?.find(end)? + a + end.len();
    Some(format!("{}{block}{}", text.get(..a)?, text.get(e..)?))
}

fn parse_world(root: &Path, libs: &[String]) -> Result<World, String> {
    let mut crates = Vec::new();
    for name in libs {
        let mut p = Parser {
            root,
            modules: Vec::new(),
            macros: BTreeMap::new(),
        };
        p.file_module(
            &root.join("crates").join(name).join("src").join("lib.rs"),
            None,
        )?;
        crates.push(Crate {
            name: name.clone(),
            ident: name.replace('-', "_"),
            modules: p.modules,
        });
    }
    #[allow(
        clippy::disallowed_types,
        reason = "xtask runs on one thread; this is only a cycle guard"
    )]
    let stack = std::cell::RefCell::new(Vec::new());
    Ok(World { crates, stack })
}

/// The crates below layer 0 (issues 874 and 2335): shared helpers and the elementary functions, in
/// no layer of their own.
const BASE_LAYER: [&str; 2] = ["scx-base", "scx-fmath"];

/// How the pages name `krate`'s layer.
fn layer_label(krate: &str, layer: usize) -> String {
    if BASE_LAYER.contains(&krate) {
        "base".to_string()
    } else {
        layer.to_string()
    }
}

/// Layer = the longest path of normal and build dependencies from `scx-num`. The base layer
/// does not count, so `scx-num` stays 0 when it uses it.
fn layers_of(libs: &[String], deps: &BTreeMap<String, Vec<String>>) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    for l in libs {
        let mut layer = 0;
        for d in deps.get(l).into_iter().flatten() {
            if BASE_LAYER.contains(&d.as_str()) {
                continue;
            }
            if let Some(x) = out.get(d) {
                layer = layer.max(x + 1);
            }
        }
        out.insert(l.clone(), layer);
    }
    out
}

pub(crate) fn run(root: &Path, args: &[String]) -> Result<String, String> {
    let mode = match args {
        [] => "write",
        [a] if a == "--check" => "check",
        [a] if a == "--snippets" => return snippets(root),
        _ => return Err("usage: cargo xtask api [--check | --snippets]".to_string()),
    };
    let layers = layer_roles(root)?;
    let libs: Vec<String> = layers
        .roles
        .iter()
        .filter(|(_, r)| matches!(r, Role::Library(_)))
        .map(|(n, _)| n.clone())
        .collect();
    let mut deps = BTreeMap::new();
    for l in &libs {
        let man = manifest_deps(&read(&root.join("crates").join(l).join("Cargo.toml"))?);
        let mut ds: Vec<String> = man
            .deps
            .into_iter()
            .filter(|(d, k)| *k != DepKind::Dev && libs.contains(d))
            .map(|(d, _)| d)
            .collect();
        ds.sort();
        ds.dedup();
        deps.insert(l.clone(), ds);
    }
    let layer = layers_of(&libs, &deps);
    let world = parse_world(root, &libs)?;
    let api = root.join("docs").join("api");
    let mut stale = Vec::new();
    let mut total = 0;
    let mut index = format!(
        "{INDEX_BEGIN}\n<!-- Generated by `cargo xtask api`; edit outside the markers. -->\n\n| Crate | Layer | Purpose | Public items |\n|---|---:|---|---:|\n"
    );
    let mut order: Vec<usize> = (0..world.crates.len()).collect();
    order.sort_by_key(|&c| {
        world
            .crates
            .get(c)
            .map(|k| (layer.get(&k.name).copied().unwrap_or(0), k.name.clone()))
    });
    let mut rendered = BTreeMap::new();
    for c in 0..world.crates.len() {
        let Some(cr) = world.crates.get(c) else {
            continue;
        };
        let l = layer.get(&cr.name).copied().unwrap_or(0);
        let r = render(
            &world,
            c,
            l,
            deps.get(&cr.name).map_or(&[][..], Vec::as_slice),
        );
        rendered.insert(c, r);
    }
    for c in order {
        let (Some(cr), Some(r)) = (world.crates.get(c), rendered.get(&c)) else {
            continue;
        };
        let l = layer_label(&cr.name, layer.get(&cr.name).copied().unwrap_or(0));
        total += r.count;
        let _ = writeln!(
            index,
            "| [`{}`](api/{}.md) | {l} | {} | {} |",
            cr.name, cr.name, r.purpose, r.count
        );
        let file = api.join(format!("{}.md", cr.name));
        let old = fs::read_to_string(&file).ok();
        let new = match &old {
            Some(t) => splice(t, BEGIN, END, &r.block)
                .ok_or_else(|| format!("{}: no {BEGIN} ... {END} block", file.display()))?,
            None => format!("# `{}`\n\n{}\n", cr.name, r.block),
        };
        if old.as_deref() != Some(new.as_str()) {
            stale.push(file.clone());
            if mode == "write" {
                fs::create_dir_all(&api).map_err(|e| format!("{}: {e}", api.display()))?;
                fs::write(&file, &new).map_err(|e| format!("{}: {e}", file.display()))?;
            }
        }
    }
    let _ = write!(index, "{INDEX_END}");
    let overview = root.join("docs").join("11-api.md");
    let old = read(&overview)?;
    let new = splice(&old, INDEX_BEGIN, INDEX_END, &index).ok_or_else(|| {
        format!(
            "{}: no {INDEX_BEGIN} ... {INDEX_END} block",
            overview.display()
        )
    })?;
    if new != old {
        stale.push(overview.clone());
        if mode == "write" {
            fs::write(&overview, &new).map_err(|e| format!("{}: {e}", overview.display()))?;
        }
    }
    let broken = if mode == "check" {
        broken_links(root)?
    } else {
        Vec::new()
    };
    let shown: Vec<String> = stale
        .iter()
        .map(|p| p.strip_prefix(root).unwrap_or(p).display().to_string())
        .collect();
    if !broken.is_empty() {
        return Err(format!(
            "api: links that resolve to nothing:\n  {}",
            broken.join("\n  ")
        ));
    }
    match (mode, shown.is_empty()) {
        ("check", false) => Err(format!(
            "api: the public API reference is stale; run `cargo xtask api` to regenerate it:\n  {}",
            shown.join("\n  ")
        )),
        ("check", true) => Ok(format!(
            "api: {} crates, {total} items, up to date",
            world.crates.len()
        )),
        _ => Ok(format!(
            "api: {} crates, {total} items, {} files rewritten",
            world.crates.len(),
            shown.len()
        )),
    }
}

/// Every relative link of `docs/11-api.md` and `docs/api/*.md` whose file is missing, or whose
/// `#Ln` names a line past the file's end.
fn broken_links(root: &Path) -> Result<Vec<String>, String> {
    let mut files = vec![root.join("docs").join("11-api.md")];
    let api = root.join("docs").join("api");
    if let Ok(rd) = fs::read_dir(&api) {
        files.extend(
            rd.filter_map(|e| e.ok().map(|e| e.path()))
                .filter(|p| p.extension().is_some_and(|x| x == "md")),
        );
    }
    files.sort();
    let mut lines_of: BTreeMap<PathBuf, usize> = BTreeMap::new();
    let mut out = Vec::new();
    for f in &files {
        let text = read(f)?;
        let dir = f.parent().unwrap_or(root);
        for (at, _) in text.match_indices("](") {
            let rest = text.get(at + 2..).unwrap_or("");
            let Some(close) = rest.find(')') else {
                continue;
            };
            let target = rest.get(..close).unwrap_or("");
            if target.is_empty()
                || target.contains("://")
                || target.starts_with('#')
                || target.starts_with("mailto:")
            {
                continue;
            }
            let (file, anchor) = target.split_once('#').unwrap_or((target, ""));
            let path = dir.join(file);
            let shown = f.strip_prefix(root).unwrap_or(f).display();
            if !path.exists() {
                out.push(format!("{shown}: {target}"));
                continue;
            }
            if !anchor.is_empty()
                && path
                    .extension()
                    .is_some_and(|e| e.eq_ignore_ascii_case("md"))
            {
                let slugs: Vec<String> = read(&path)?
                    .lines()
                    .filter(|l| l.starts_with('#'))
                    .map(slug)
                    .collect();
                if !slugs.iter().any(|s| s == anchor) {
                    out.push(format!("{shown}: {target} (no such heading)"));
                }
            } else if let Some(n) = anchor
                .strip_prefix('L')
                .and_then(|n| n.parse::<usize>().ok())
            {
                let count = if let Some(c) = lines_of.get(&path) {
                    *c
                } else {
                    let c = read(&path)?.lines().count();
                    lines_of.insert(path.clone(), c);
                    c
                };
                if n == 0 || n > count {
                    out.push(format!("{shown}: {target} (the file has {count} lines)"));
                }
            }
        }
    }
    Ok(out)
}

/// A heading's anchor as GitHub makes it: lower case, punctuation dropped, spaces to hyphens.
fn slug(heading: &str) -> String {
    heading
        .trim_start_matches('#')
        .trim()
        .chars()
        .filter_map(|c| match c {
            ' ' => Some('-'),
            c if c.is_alphanumeric() || c == '-' || c == '_' => Some(c.to_ascii_lowercase()),
            _ => None,
        })
        .collect()
}

// ---- snippets ----------------------------------------------------------------------

/// Every ```` ```rust ```` block of the API docs, compiled and run as its own program.
fn snippets(root: &Path) -> Result<String, String> {
    let mut files = vec![root.join("docs").join("11-api.md")];
    let api = root.join("docs").join("api");
    let mut listed: Vec<PathBuf> = fs::read_dir(&api)
        .map_err(|e| format!("{}: {e}", api.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "md"))
        .collect();
    listed.sort();
    files.extend(listed);
    let dir = root.join("target").join("api-snippets");
    let bin = dir.join("src").join("bin");
    let _ = fs::remove_dir_all(&bin);
    fs::create_dir_all(&bin).map_err(|e| format!("{}: {e}", bin.display()))?;
    let mut crates = BTreeSet::new();
    let mut names = Vec::new();
    for f in &files {
        let text = read(f)?;
        let stem = f
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("doc")
            .replace('-', "_");
        let mut n = 0;
        let mut body: Option<String> = None;
        for line in text.lines() {
            match (&mut body, line.trim_end()) {
                (None, "```rust") => body = Some(String::new()),
                (Some(b), "```") => {
                    n += 1;
                    for w in b.split(|ch: char| !(ch.is_alphanumeric() || ch == '_')) {
                        if w.starts_with("scx_") {
                            crates.insert(w.replace('_', "-"));
                        }
                    }
                    let src = if b.contains("fn main") {
                        b.clone()
                    } else {
                        format!("fn main() {{\n{b}}}\n")
                    };
                    let name = format!("{stem}_{n}");
                    fs::write(bin.join(format!("{name}.rs")), src)
                        .map_err(|e| format!("{name}: {e}"))?;
                    names.push(name);
                    body = None;
                }
                (Some(b), l) => {
                    b.push_str(l);
                    b.push('\n');
                }
                (None, _) => {}
            }
        }
    }
    let mut manifest = String::from(
        "[package]\nname = \"api-snippets\"\nversion = \"0.0.0\"\nedition = \"2024\"\npublish = false\n\n[workspace]\n\n[dependencies]\n",
    );
    for c in &crates {
        let _ = writeln!(manifest, "{c} = {{ path = \"../../crates/{c}\" }}");
    }
    fs::write(dir.join("Cargo.toml"), manifest).map_err(|e| format!("{}: {e}", dir.display()))?;
    let cargo = std::env::var("CARGO").unwrap_or_else(|_| "cargo".to_string());
    for name in &names {
        let status = Command::new(&cargo)
            .args(["run", "-q", "--bin", name])
            .current_dir(&dir)
            .status()
            .map_err(|e| format!("cargo: {e}"))?;
        if !status.success() {
            return Err(format!(
                "api snippet {name} failed (target/api-snippets/src/bin/{name}.rs)"
            ));
        }
    }
    Ok(format!("api snippets: {} compiled and ran", names.len()))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A hidden module's items are left out; one that a visible path reaches too is listed there.
    #[test]
    fn a_hidden_module_is_not_part_of_the_reference() {
        let root = std::env::temp_dir().join(format!("scx-api-hidden-{}", std::process::id()));
        let src = root.join("crates/scx-a/src");
        fs::create_dir_all(&src).unwrap();
        fs::write(
            src.join("lib.rs"),
            "//! A crate.\nmod inner { /// One.\n pub fn one() {} /// Two.\n pub fn two() {} }\n\
             pub use inner::two;\n\
             #[doc(hidden)]\npub mod internal { pub use crate::inner::{one, two};\n /// Three.\n pub fn three() {} }\n",
        )
        .unwrap();
        let world = parse_world(&root, &["scx-a".to_owned()]).unwrap();
        let page = render(&world, 0, 0, &[]);
        fs::remove_dir_all(&root).unwrap();
        assert_eq!(page.count, 1, "{}", page.block);
        assert!(page.block.contains("scx_a::two"), "{}", page.block);
        assert!(!page.block.contains("internal"), "{}", page.block);
    }
}
