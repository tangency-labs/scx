// Written for solidcorex. Apache-2.0.
//! `cargo xtask lint` rule `located`: a refusal that names a place carries it as data (PF5415).
//!
//! An app marks a failure on the model from the error's structure, never from its text
//! (SolidCraft's failure marker). So every error type (`impl Error for T`) of a crate that
//! depends on scx-brep, whose fields name a point (`Point3`), a vertex, edge, face, shell or
//! region (their ids, or `Entity`), or another type of the crate that does (or a located type of
//! another crate, or `SsiError`), implements `scx_brep::Located`; so does one whose `Display`
//! prints coordinates (`Point3 { .. }` taken apart, or an `at ({}, {}, {})` literal).
//!
//! `xtask/located-allow.txt` lists the types still owed (`crate Type`); it only shrinks: an
//! entry that is now located, no longer names a place or is gone fails too. The scan parses
//! each `src` file (not tests); type names are resolved within the crate, then through a
//! `use scx_x::..::Name` or a `scx_x::..::Name` path.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// Field types that are a place in themselves.
const PLACES: &[&str] = &["EdgeId", "FaceId", "VertexId", "ShellId", "RegionId"];

/// Errors of crates below scx-brep that name a point, which a located wrapper reads.
const LOWER: &[&str] = &["SsiError"];

type Key = (String, String);

/// Resolve field paths later. The syntax and its spans stay on the parsing worker.
type Mention = (Vec<String>, bool);
/// Field paths, imports (name -> crate), whether `Entity` there is scx-brep's, and the file.
type Held = (Vec<Mention>, BTreeMap<String, String>, bool, PathBuf);

#[derive(Default)]
pub(super) struct Scan {
    /// Each type's definitions (a crate may define one name in two modules), by (crate, name).
    types: BTreeMap<Key, Vec<Held>>,
    located: BTreeSet<Key>,
    errors: BTreeMap<Key, PathBuf>,
    /// Types whose `Display` prints coordinates.
    prints: BTreeSet<Key>,
}

fn last_ident(p: &syn::Path) -> Option<String> {
    p.segments.last().map(|s| s.ident.to_string())
}

fn self_name(ty: &syn::Type) -> Option<String> {
    match ty {
        syn::Type::Path(p) => last_ident(&p.path),
        _ => None,
    }
}

/// `use scx_x::..::Name` imports of a file: name -> crate dir name.
fn imports(tree: &syn::UseTree, krate: Option<&str>, out: &mut BTreeMap<String, String>) {
    match tree {
        syn::UseTree::Path(p) => {
            let id = p.ident.to_string();
            let k = krate
                .map(str::to_string)
                .or_else(|| id.starts_with("scx_").then(|| id.replace('_', "-")));
            imports(&p.tree, k.as_deref(), out);
        }
        syn::UseTree::Name(n) => {
            if let Some(k) = krate {
                out.insert(n.ident.to_string(), k.to_string());
            }
        }
        syn::UseTree::Rename(r) => {
            if let Some(k) = krate {
                out.insert(r.rename.to_string(), k.to_string());
            }
        }
        syn::UseTree::Group(g) => {
            for t in &g.items {
                imports(t, krate, out);
            }
        }
        syn::UseTree::Glob(_) => {}
    }
}

/// Is the attribute list `#[cfg(test)]`?
fn is_test(attrs: &[syn::Attribute]) -> bool {
    attrs.iter().any(|a| {
        a.path().is_ident("cfg")
            && matches!(&a.meta, syn::Meta::List(l) if l.tokens.to_string() == "test")
    })
}

/// A string literal holding `at ({..}, {..}, {..})`: a point's coordinates (a direction or
/// motion, `about (..)`, is not a place).
fn prints_coordinates(lit: &str) -> bool {
    lit.match_indices("at ({").any(|(i, _)| {
        let rest = &lit[i + 4..];
        rest.find(')')
            .is_some_and(|end| rest[..end].matches("}, {").count() == 2)
    })
}

fn display_prints(item: &syn::ItemImpl) -> bool {
    let text = quote::ToTokens::to_token_stream(item).to_string();
    // `Point3 { x , y , z }` in a pattern
    if text.contains("Point3 {") {
        return true;
    }
    let mut lits = Vec::new();
    collect_lits(quote::ToTokens::to_token_stream(item), &mut lits);
    lits.iter().any(|l| prints_coordinates(l))
}

fn collect_lits(ts: proc_macro2::TokenStream, out: &mut Vec<String>) {
    for t in ts {
        match t {
            proc_macro2::TokenTree::Group(g) => collect_lits(g.stream(), out),
            proc_macro2::TokenTree::Literal(l) => out.push(l.to_string()),
            _ => {}
        }
    }
}

fn scan_items(
    krate: &str,
    file: &Path,
    items: &[syn::Item],
    uses: &BTreeMap<String, String>,
    brep_entity: bool,
    scan: &mut Scan,
) {
    for item in items {
        match item {
            syn::Item::Mod(m) if !is_test(&m.attrs) => {
                if let Some((_, inner)) = &m.content {
                    scan_items(krate, file, inner, uses, brep_entity, scan);
                }
            }
            syn::Item::Enum(e) if !is_test(&e.attrs) => {
                let mut tys = Vec::new();
                for field in e.variants.iter().flat_map(|v| &v.fields) {
                    mentions(&field.ty, &mut tys);
                }
                scan.types
                    .entry((krate.to_string(), e.ident.to_string()))
                    .or_default()
                    .push((tys, uses.clone(), brep_entity, file.to_path_buf()));
            }
            syn::Item::Struct(s) if !is_test(&s.attrs) => {
                let mut tys = Vec::new();
                for field in &s.fields {
                    mentions(&field.ty, &mut tys);
                }
                scan.types
                    .entry((krate.to_string(), s.ident.to_string()))
                    .or_default()
                    .push((tys, uses.clone(), brep_entity, file.to_path_buf()));
            }
            syn::Item::Impl(i) if !is_test(&i.attrs) => {
                let (Some((_, tr, _)), Some(name)) = (&i.trait_, self_name(&i.self_ty)) else {
                    continue;
                };
                let key = (krate.to_string(), name);
                let segs: Vec<String> = tr.segments.iter().map(|s| s.ident.to_string()).collect();
                match segs.last().map(String::as_str) {
                    Some("Located") => {
                        scan.located.insert(key);
                    }
                    Some("Error") if segs.len() == 1 || segs.iter().any(|s| s == "error") => {
                        scan.errors.insert(key, file.to_path_buf());
                    }
                    Some("Display") if display_prints(i) => {
                        scan.prints.insert(key);
                    }
                    _ => {}
                }
            }
            _ => {}
        }
    }
}

/// The (crate, name) keys and the bare names a field type mentions.
fn mentions(ty: &syn::Type, out: &mut Vec<(Vec<String>, bool)>) {
    match ty {
        syn::Type::Path(p) => {
            let segs: Vec<String> = p
                .path
                .segments
                .iter()
                .map(|s| s.ident.to_string())
                .collect();
            let generic = p
                .path
                .segments
                .last()
                .is_some_and(|s| !s.arguments.is_empty());
            for s in &p.path.segments {
                if let syn::PathArguments::AngleBracketed(a) = &s.arguments {
                    for g in &a.args {
                        if let syn::GenericArgument::Type(t) = g {
                            mentions(t, out);
                        }
                    }
                }
            }
            out.push((segs, generic));
        }
        syn::Type::Reference(r) => mentions(&r.elem, out),
        syn::Type::Array(a) => mentions(&a.elem, out),
        syn::Type::Slice(s) => mentions(&s.elem, out),
        syn::Type::Tuple(t) => t.elems.iter().for_each(|e| mentions(e, out)),
        syn::Type::Paren(p) => mentions(&p.elem, out),
        _ => {}
    }
}

impl Scan {
    /// The definitions a path in a field of `held` (of crate `krate`) names: of the crate a
    /// `scx_x::` path or a `use scx_x::..` import says, else of `krate`, that file's first.
    fn resolve(&self, krate: &str, held: &Held, segs: &[String]) -> Option<(Key, Vec<&Held>)> {
        let name = segs.last()?.clone();
        let other = segs
            .iter()
            .find(|s| s.starts_with("scx_"))
            .map(|s| s.replace('_', "-"))
            .or_else(|| {
                (segs.len() == 1)
                    .then(|| held.1.get(&name).cloned())
                    .flatten()
            });
        let key = (other.clone().unwrap_or_else(|| krate.to_string()), name);
        let defs = self.types.get(&key)?;
        let here: Vec<&Held> = defs
            .iter()
            .filter(|d| other.is_none() && d.3 == held.3)
            .collect();
        let defs = if here.is_empty() {
            defs.iter().collect()
        } else {
            here
        };
        Some((key, defs))
    }

    /// The way the type names a place, in itself or through a type it holds: the chain of held
    /// types down to it. A name with two definitions the field could mean names a place only if
    /// both do.
    fn place(&self, key: &Key, held: &Held, seen: &mut BTreeSet<(Key, PathBuf)>) -> Option<String> {
        if self.located.contains(key) {
            return Some(format!("{} (located)", key.1));
        }
        if self.prints.contains(key) {
            return Some(format!("{} (Display prints a point)", key.1));
        }
        if !seen.insert((key.clone(), held.3.clone())) {
            return None;
        }
        held.0.iter().find_map(|(segs, generic)| {
            let last = segs.last().map_or("", String::as_str);
            // a crate's own type of the same name (scx-mesh's `VertexId`) is not the model's
            if let Some((k, defs)) = self.resolve(&key.0, held, segs) {
                let whys: Option<Vec<String>> =
                    defs.iter().map(|d| self.place(&k, d, seen)).collect();
                return whys?
                    .into_iter()
                    .next()
                    .map(|why| format!("{} > {why}", key.1));
            }
            let place = PLACES.contains(&last)
                || LOWER.contains(&last)
                || (last == "Point3" && !generic)
                || (last == "Entity" && (held.2 || segs.iter().any(|s| s == "scx_brep")));
            place.then(|| format!("{} > {last}", key.1))
        })
    }

    /// The way any definition of `key` names a place.
    fn names(&self, key: &Key) -> Option<String> {
        self.types
            .get(key)?
            .iter()
            .find_map(|d| self.place(key, d, &mut BTreeSet::new()))
    }
}

/// Crates that depend on scx-brep, and scx-brep itself.
pub(super) fn scoped_crates(root: &Path) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    for e in std::fs::read_dir(root.join("crates")).map_err(|e| e.to_string())? {
        let dir = e.map_err(|e| e.to_string())?.path();
        let Ok(manifest) = super::read(&dir.join("Cargo.toml")) else {
            continue;
        };
        let name = dir
            .file_name()
            .unwrap_or_default()
            .to_string_lossy()
            .to_string();
        let normal = manifest
            .split("\n[")
            .filter(|s| s.starts_with("dependencies]"))
            .any(|s| s.lines().any(|l| l.trim_start().starts_with("scx-brep")));
        if name == "scx-brep" || normal {
            out.push(name);
        }
    }
    out.sort();
    Ok(out)
}

/// Only the sorted source paths selected by this lint are eligible, including any
/// files outside the module tree. Keep file order for duplicate definitions.
pub(super) struct Files(BTreeMap<PathBuf, Option<Scan>>);

impl Files {
    pub(super) fn new(root: &Path, krate: &str) -> Result<Self, String> {
        let mut files = Vec::new();
        super::rust_files(&root.join("crates").join(krate).join("src"), &mut files)?;
        Ok(Self(
            files
                .into_iter()
                .filter(|f| {
                    let s = f.to_string_lossy();
                    !s.contains("/tests/") && !s.ends_with("/tests.rs")
                })
                .map(|p| (p, None))
                .collect(),
        ))
    }

    pub(super) fn record(&mut self, root: &Path, krate: &str, file: &Path, ast: &syn::File) {
        if let std::collections::btree_map::Entry::Occupied(mut entry) =
            self.0.entry(file.to_owned())
            && entry.key().as_os_str() == file.as_os_str()
        {
            *entry.get_mut() = Some(scan_file(root, krate, file, ast));
        }
    }

    pub(super) fn scan(self, root: &Path, krate: &str) -> Result<Scan, String> {
        let mut scan = Scan::default();
        for (file, found) in self.0 {
            let part = match found {
                Some(part) => part,
                None => scan_file(root, krate, &file, &crate::syntax::parse(&file)?),
            };
            scan.extend(part);
        }
        Ok(scan)
    }
}

impl Scan {
    fn extend(&mut self, other: Self) {
        for (k, v) in other.types {
            self.types.entry(k).or_default().extend(v);
        }
        self.errors.extend(other.errors);
        self.located.extend(other.located);
        self.prints.extend(other.prints);
    }
}

fn scan_file(root: &Path, krate: &str, f: &Path, parsed: &syn::File) -> Scan {
    let mut scan = Scan::default();
    let mut uses = BTreeMap::new();
    for item in &parsed.items {
        if let syn::Item::Use(u) = item {
            imports(&u.tree, None, &mut uses);
        }
    }
    let brep_entity = krate == "scx-brep" || uses.get("Entity").is_some_and(|k| k == "scx-brep");
    let shown = f.strip_prefix(root).unwrap_or(f);
    scan_items(krate, shown, &parsed.items, &uses, brep_entity, &mut scan);
    scan
}

/// The owed list: `crate Type` lines, `#` comments.
fn allow_list(root: &Path) -> Result<BTreeSet<Key>, String> {
    let text = super::read(&root.join("xtask/located-allow.txt"))?;
    Ok(text
        .lines()
        .map(|l| l.split('#').next().unwrap_or("").trim())
        .filter(|l| !l.is_empty())
        .filter_map(|l| {
            let mut w = l.split_whitespace();
            Some((w.next()?.to_string(), w.next()?.to_string()))
        })
        .collect())
}

pub fn check(root: &Path) -> Result<String, String> {
    let scans = scoped_crates(root)?
        .into_iter()
        .map(|krate| Files::new(root, &krate)?.scan(root, &krate))
        .collect::<Result<_, _>>()?;
    report(root, scans)
}

pub(super) fn report(root: &Path, scans: Vec<Scan>) -> Result<String, String> {
    let mut scan = Scan::default();
    for s in scans {
        scan.extend(s);
    }
    let allowed = allow_list(root)?;
    let mut bad = String::new();
    let mut needing = BTreeSet::new();
    for (key, file) in &scan.errors {
        if let Some(why) = scan.names(key) {
            needing.insert(key.clone());
            if !scan.located.contains(key) && !allowed.contains(key) {
                let _ = writeln!(
                    bad,
                    "{}: {} names a place ({why}) but does not implement scx_brep::Located",
                    file.display(),
                    key.1
                );
            }
        }
    }
    for key in &allowed {
        if scan.located.contains(key) || !needing.contains(key) {
            let _ = writeln!(
                bad,
                "xtask/located-allow.txt: {} {} is located or names no place now: remove it (the list only shrinks)",
                key.0, key.1
            );
        }
    }
    if bad.is_empty() {
        Ok(format!(
            "located: {} error types name a place, {} owed",
            needing.len(),
            allowed.len()
        ))
    } else {
        Err(format!(
            "located: a refusal names a place only in its text (PF5415: carry it as data, impl scx_brep::Located):\n{bad}"
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shared_files_retain_sorted_order_and_include_unreferenced_sources() {
        let root = std::env::temp_dir().join(format!("xtask-located-{}", std::process::id()));
        let src = root.join("crates/x/src");
        std::fs::create_dir_all(&src).unwrap();
        let later = src.join("z.rs");
        let earlier = src.join("a.rs");
        let err = "impl std::error::Error for E {}";
        std::fs::write(&earlier, err).unwrap();
        std::fs::write(&later, err).unwrap();
        let tests = src.join("tests.rs");
        std::fs::write(&tests, "impl std::error::Error for TestOnly {}").unwrap();
        let mut files = Files::new(&root, "x").unwrap();
        files.record(&root, "x", &later, &syn::parse_file(err).unwrap());
        let scan = files.scan(&root, "x").unwrap();
        assert_eq!(
            scan.errors[&("x".into(), "E".into())],
            Path::new("crates/x/src/z.rs")
        );
        // Keep the original string-based selection even on hosts using backslashes.
        let path = tests.to_string_lossy();
        assert_eq!(
            scan.errors.contains_key(&("x".into(), "TestOnly".into())),
            !path.contains("/tests/") && !path.ends_with("/tests.rs")
        );
        std::fs::write(&earlier, "broken! {").unwrap();
        let bad = Files::new(&root, "x").unwrap().scan(&root, "x");
        assert!(bad.is_err_and(|e| e.contains("a.rs:")));
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn coordinates_in_a_literal() {
        assert!(prints_coordinates(
            "\"the corner at ({x}, {y}, {z}) does not close\""
        ));
        assert!(!prints_coordinates("\"edges ({a}, {b})\""));
        assert!(!prints_coordinates("\"the turn about ({}, {}, {})\""));
        assert!(!prints_coordinates("\"chain {chain}'s faces\""));
    }

    #[test]
    fn a_field_names_a_place_through_a_held_type() {
        let mut scan = Scan::default();
        let file: syn::File = syn::parse_str(
            "pub struct Site { pub face: FaceId }
             pub enum E { A { site: Site }, B(f64) }
             pub enum F { A(usize) }
             pub struct G { pub at: Point3<Ivl> }",
        )
        .unwrap();
        scan_items(
            "c",
            Path::new("f.rs"),
            &file.items,
            &BTreeMap::new(),
            false,
            &mut scan,
        );
        let k = |n: &str| ("c".to_string(), n.to_string());
        assert!(scan.names(&k("E")).is_some());
        assert!(scan.names(&k("F")).is_none());
        assert!(scan.names(&k("G")).is_none());
    }

    #[test]
    fn a_name_means_the_type_of_its_own_file_first() {
        let mut scan = Scan::default();
        for (file, text) in [
            ("a.rs", "pub enum End { Mitre { at: Point3 } }"),
            (
                "b.rs",
                "pub enum End { Start } pub enum E { A { end: End } }",
            ),
        ] {
            let parsed: syn::File = syn::parse_str(text).unwrap();
            let file = Path::new(file);
            scan_items("c", file, &parsed.items, &BTreeMap::new(), false, &mut scan);
        }
        assert!(scan.names(&("c".to_string(), "E".to_string())).is_none());
    }
}
