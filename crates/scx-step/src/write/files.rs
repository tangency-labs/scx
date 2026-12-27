// Written for solidcorex (issue #430).
//! An assembly as several files: a structure file with the products and their placements, and a
//! file for each part that has bodies. The structure file names the others as the CAx-IF
//! recommended practices for external references (3.1, sections 5.2, 6.1 and 6.4) say;
//! [`crate::external`] reads the names back and [`crate::external::join`] joins the files.
//!
//! The files are returned as text. Nothing here writes to a disk.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_p21::exchange::{Instance, Param};
use scx_p21::{P21Error, Writer};

use super::composite::Composite;

use super::drawn::{DrawnCause, Piece};
use super::ids::{Share, share};
use super::mesh::Mesh;
use super::nets::{self, Given};
use super::pmi::first;
use super::{
    Element, IdPlace, Ids, Need, Omitted, OnUnwritable, Part, Plan, WriteError, WriteOptions,
    Written, plan_with, product_name, r, reached, refs, s, write_with,
};
use crate::external::join::walked;
use crate::external::{ExternalFile, Location, device};
use crate::pmi::Pmi;

/// The practices followed, as their section 3 asks a file to say.
pub(super) const PRACTICE: &str =
    "CAx-IF Rec.Pracs.---External (Element) References---3.1---2014-01-20";

/// The names of the files [`write_files`] gives. A part's is a path from the folder the structure
/// file is in, as the structure file states it, its steps separated by `/`. No two may be one
/// file, nor one the folder of another, on a system that takes upper and lower case alike and
/// drops the dots and spaces a name ends with.
///
/// Two spellings of one accented letter (`é` as one character, or as `e` and an accent) are two
/// names here, though some macOS file systems take them for one: a caller that writes to such a
/// system brings the names it gives into one spelling first.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FileNames {
    /// The structure file's, with a folder if it is to have one.
    pub structure: String,
    /// The file of each part, by its index in the list of parts. A part without bodies has no
    /// file, and its name is not used.
    pub parts: Vec<String>,
}

impl FileNames {
    /// Names after the parts': letters, digits, `-`, `_`, `.` and spaces are kept, everything
    /// else is `_`, and a name another file has (upper and lower case alike) is numbered. The
    /// extension is `.stp`.
    #[must_use]
    pub fn of_parts(structure: &str, parts: &[Part<'_>]) -> Self {
        // A structure name that is no file's keeps nothing from the parts: `write_files`
        // refuses it.
        let mut taken = Taken::default();
        let mut folder = "";
        if is_file(structure) {
            taken.insert("", structure);
            folder = split(structure).0;
        }
        // The next number of each name, so that many parts of one name are not counted anew.
        let mut next: BTreeMap<String, usize> = BTreeMap::new();
        let parts = parts
            .iter()
            .map(|p| {
                let stem = stem(&product_name(p));
                let n = next.entry(folded(&stem)).or_insert(1);
                let mut named = |n: usize| {
                    let name = if n == 1 {
                        format!("{stem}.stp")
                    } else {
                        format!("{stem}-{n}.stp")
                    };
                    (taken.insert(folder, &name), name)
                };
                // Each name refused is a file already named, so one more try than there can be
                // of those finds one; a name still refused then is left for `write_files`.
                let mut name = String::new();
                for _ in 0..=parts.len() + 1 {
                    let free;
                    (free, name) = named(*n);
                    *n = n.saturating_add(1);
                    if free {
                        break;
                    }
                }
                name
            })
            .collect();
        Self {
            structure: structure.to_owned(),
            parts,
        }
    }
}

/// `name` as every name that is the same but for upper and lower case gives it: each letter in
/// its lower case, that in its upper case and that in its lower case again, since a letter may
/// have several lower cases (the two small sigmas) or upper cases (`ß` has `ẞ` and `SS`). It
/// may take two names for one that a system keeps apart (`ß` and `ss`): a number too many, where
/// a file too few would be a part lost.
fn folded(name: &str) -> String {
    name.chars()
        .flat_map(char::to_lowercase)
        .flat_map(char::to_uppercase)
        .flat_map(char::to_lowercase)
        .collect()
}

/// The files named so far, each from one folder, so that two names of one file are found.
#[derive(Default)]
struct Taken {
    files: BTreeSet<String>,
    folders: BTreeSet<String>,
}

impl Taken {
    /// Takes the name `name`, from the folder `folder`; `false` where it is a file already
    /// named, the folder of one, or in a folder that is one.
    fn insert(&mut self, folder: &str, name: &str) -> bool {
        let whole = folded(
            &walked(folder, name)
                .split('/')
                .map(|step| step.trim_end_matches(['.', ' ']))
                .collect::<Vec<_>>()
                .join("/"),
        );
        let folders = || {
            whole
                .match_indices('/')
                .filter_map(|(at, _)| whole.get(..at))
        };
        if self.files.contains(&whole)
            || self.folders.contains(&whole)
            || folders().any(|f| self.files.contains(f))
        {
            return false;
        }
        self.folders.extend(folders().map(str::to_owned));
        self.files.insert(whole)
    }
}

/// The most characters of a part's name its file's name keeps, and the most bytes: with a
/// number and the extension the name stays below the 255 bytes file systems take.
const STEM: usize = 100;
const STEM_BYTES: usize = 200;

/// `name` as the start of a file's name that every common file system takes.
fn stem(name: &str) -> String {
    let kept: String = name
        .chars()
        .take(STEM)
        .map(|c| match c {
            '-' | '_' | '.' | ' ' => c,
            c if c.is_alphanumeric() => c,
            _ => '_',
        })
        .scan(0, |bytes, c| {
            *bytes += c.len_utf8();
            (*bytes <= STEM_BYTES).then_some(c)
        })
        .collect();
    let kept = kept.trim_matches([' ', '.']);
    if kept.is_empty() || device(kept) {
        format!("_{kept}")
    } else {
        kept.to_owned()
    }
}

/// The file of one part.
#[derive(Clone, Debug)]
pub struct PartFile {
    /// The part's index in the list of parts.
    pub part: usize,
    /// The file's name.
    pub name: String,
    /// The file: the part alone, in its own frame, as [`write()`](super::write()) writes it. The
    /// part is index 0 of its lists.
    pub written: Written,
}

/// An assembly written as several files.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Files {
    /// The structure file: every part and every placement, and no body.
    pub structure: Written,
    /// The files it names, one per part with bodies the root reaches, in the parts' order.
    pub parts: Vec<PartFile>,
}

/// What [`write_files`] takes and leaves out ([`plan_files`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct FilesPlan {
    /// The structure file's.
    pub structure: Plan,
    /// Each part's file's, in the order of [`Files::parts`].
    pub parts: Vec<PartPlan>,
}

/// What the file of one part takes and leaves out.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct PartPlan {
    /// The part's index in the list of parts.
    pub part: usize,
    /// The plan of its file, where the part is index 0, as in [`PartFile::written`].
    pub plan: Plan,
}

/// Writes the part tree under `root` as a structure file and one file per part with bodies,
/// named by `names`. What a part has on its bodies (names, colours, layers, materials, PMI, drawn
/// PMI, validation properties) is in its own file, and `opts` holds for every file; the
/// `FILE_NAME` record's name is each file's own. So is the edition where `opts` names none
/// ([`EditionChoice`](super::EditionChoice)): the lowest that holds what is in that file. What is
/// left out is in [`Written::omitted`] of the file it would be in; [`plan_files`] gives it before.
/// So are the saved views of a part that has bodies and components as well, in the part's file:
/// the components are not in it. A saved view of an assembly is in the structure file and maps the
/// assembly's own shape, whose components stand there by their placements alone: read by itself,
/// that file shows of such a view only what it has geometry of, the meshes of parts without a file.
///
/// A placement style ([`WriteOptions::occurrence_styles`]) needs its path and its body or face
/// in one file. Here the path is in the structure file and the target in a part file. The
/// structure file reports [`Omitted::OccurrenceStyle`] with [`super::StyleFault::Target`] for
/// such a request, or [`OnUnwritable::Refuse`] refuses the export. Use [`write()`](super::write())
/// to keep both.
///
/// A persistent identifier ([`WriteOptions::ids`]) goes into each file that has everything it
/// stands on: a body's, a face's, an edge's or a PMI record's into its part's, a use of a part's
/// into the structure file, and a product's or a version's into both, as both files hold it. The
/// relationships go into the structure file. That one also lists the identifiers no file can
/// have: one on items of several files, and those of a UUID given twice, wherever they stand.
/// An identifier is said by its place among all handed in, in every file.
///
/// So is a mesh ([`WriteOptions::meshes`]). It is in the file of its part, or in the structure file
/// where the part has none, and each file has the limits of [`write()`] for its own meshes.
/// A net of unused records ([`WriteOptions::nets`]) goes into one file: that of the part all its
/// anchors are of, else the structure file. That one lists a net on items of several files, which
/// none can have.
///
/// # Errors
///
/// As [`write()`](super::write()), a body's or a PMI record's fault naming the part in `parts`;
/// and [`WriteError::FileName`]. Nothing is given unless every file writes.
pub fn write_files(
    parts: &[Part<'_>],
    root: usize,
    names: &FileNames,
    opts: &WriteOptions,
    cx: &mut Cx<'_>,
) -> Result<Files, WriteError> {
    let split = Split::new(parts, root, names, opts)?;
    let mut files = Vec::with_capacity(split.external.len());
    for (&part, &name) in &split.external {
        let (alone, own) = split.alone(part, name);
        let held = split.held(Some(part));
        let mut written = write_with(
            &alone,
            0,
            &BTreeMap::new(),
            &Composite::default(),
            &own,
            split.nets(part),
            &first,
            cx,
        )
        .map_err(|e| held.of_part(e, part))?;
        held.place_all(&mut written);
        written.omitted.extend(split.left_views(part));
        files.push(PartFile {
            part,
            name: name.to_owned(),
            written,
        });
    }
    let (bare, own) = split.structure();
    let held = split.held(None);
    let mut structure = write_with(
        &bare,
        root,
        &split.external,
        &Composite::default(),
        &own,
        &split.shared_nets,
        &first,
        cx,
    )
    .map_err(|e| held.in_place(e))?;
    held.place_all(&mut structure);
    Ok(Files {
        structure,
        parts: files,
    })
}

/// What [`write_files`] with the same input and options takes and leaves out, and no file: for a
/// caller to show before anything is saved.
///
/// # Errors
///
/// As [`write_files`].
pub fn plan_files(
    parts: &[Part<'_>],
    root: usize,
    names: &FileNames,
    opts: &WriteOptions,
    cx: &mut Cx<'_>,
) -> Result<FilesPlan, WriteError> {
    let split = Split::new(parts, root, names, opts)?;
    let mut plans = Vec::with_capacity(split.external.len());
    for (&part, &name) in &split.external {
        let (alone, own) = split.alone(part, name);
        let held = split.held(Some(part));
        let mut plan = plan_with(
            &alone,
            0,
            &BTreeMap::new(),
            &Composite::default(),
            &own,
            split.nets(part),
            cx,
        )
        .map_err(|e| held.of_part(e, part))?;
        held.place(&mut plan.needing, &mut plan.omitted);
        plan.omitted.extend(split.left_views(part));
        plans.push(PartPlan { part, plan });
    }
    let (bare, own) = split.structure();
    let held = split.held(None);
    let mut structure = plan_with(
        &bare,
        root,
        &split.external,
        &Composite::default(),
        &own,
        &split.shared_nets,
        cx,
    )
    .map_err(|e| held.in_place(e))?;
    held.place(&mut structure.needing, &mut structure.omitted);
    Ok(FilesPlan {
        structure,
        parts: plans,
    })
}

/// An assembly as the files [`write_files`] gives.
struct Split<'a, 'b> {
    parts: &'b [Part<'a>],
    names: &'b FileNames,
    /// The options common to the structure and part files, with the lists below held separately.
    opts: WriteOptions,
    /// Only the structure file has paths. Borrow them until writing that file.
    occurrence_styles: &'b [super::OccurrenceStyle],
    /// The meshes of all files.
    meshes: &'b [Mesh],
    /// Those of each part's file, by their indices in `meshes`; at `None` those of the structure
    /// file: of a part with no file, or of no part.
    drawn: BTreeMap<Option<usize>, Vec<usize>>,
    /// The parts with a file, and its name.
    external: BTreeMap<usize, &'b str>,
    /// How many views of those with components are left out: their files lack the components.
    views: BTreeMap<usize, usize>,
    /// The identifiers of the structure file.
    shared: Share,
    /// Those of the parts' files.
    ids: BTreeMap<usize, Share>,
    /// The nets of the structure file.
    shared_nets: Given<'b>,
    /// Those of the parts' files.
    nets: BTreeMap<usize, Given<'b>>,
    no_nets: Given<'b>,
}

impl<'a, 'b> Split<'a, 'b> {
    fn new(
        parts: &'b [Part<'a>],
        root: usize,
        names: &'b FileNames,
        opts: &'b WriteOptions,
    ) -> Result<Self, WriteError> {
        if root >= parts.len() {
            return Err(WriteError::Nothing);
        }
        let reach = reached(parts, root)?;
        let mut taken = Taken::default();
        let mut plain = |from: &str, name: &str| is_file(name) && taken.insert(from, name);
        if !plain("", &names.structure) {
            return Err(WriteError::FileName { part: None });
        }
        let from = split(&names.structure).0;
        let mut external = BTreeMap::new();
        for (pi, p) in parts.iter().enumerate() {
            let faces = p.bodies.iter().any(|b| b.body.faces().len() > 0);
            if !faces || reach.get(pi) != Some(&true) {
                continue;
            }
            let name = names.parts.get(pi).map_or("", String::as_str);
            if !plain(from, name) {
                return Err(WriteError::FileName { part: Some(pi) });
            }
            external.insert(pi, name);
        }
        if external.is_empty() {
            return Err(WriteError::Nothing);
        }
        // A part with bodies and components has its components in the structure file alone.
        let mut views = BTreeMap::new();
        for d in &opts.drawn {
            let assembly = parts.get(d.part).is_some_and(|p| !p.children.is_empty());
            if !assembly || !external.contains_key(&d.part) || d.views.is_empty() {
                continue;
            }
            if opts.unwritable == OnUnwritable::Refuse {
                return Err(WriteError::Drawn {
                    part: d.part,
                    piece: Piece::View(0),
                    cause: DrawnCause::Components,
                });
            }
            views.insert(d.part, d.views.len());
        }
        let own = external.keys().copied().collect();
        let (shared, ids) = share(&opts.ids, &own);
        let mut drawn = BTreeMap::<_, Vec<usize>>::new();
        for (k, m) in opts.meshes.iter().enumerate() {
            let file = Some(m.part).filter(|pi| external.contains_key(pi));
            drawn.entry(file).or_default().push(k);
        }
        let of_mesh = |mesh: usize| Some(opts.meshes.get(mesh)?.part);
        let (shared_nets, nets) = nets::share(&opts.nets, &own, &drawn, of_mesh);
        Ok(Self {
            parts,
            names,
            // Not a clone of all: the meshes can be most of what there is.
            opts: WriteOptions {
                file_name: opts.file_name.clone(),
                description: opts.description.clone(),
                edition: opts.edition,
                uncertainty: opts.uncertainty,
                validation: opts.validation,
                unwritable: opts.unwritable,
                item_validation: opts.item_validation,
                face_names: opts.face_names.clone(),
                occurrence_styles: Vec::new(),
                meshes: Vec::new(),
                ids: Ids::default(),
                drawn: opts.drawn.clone(),
                nets: Vec::new(),
            },
            occurrence_styles: &opts.occurrence_styles,
            meshes: &opts.meshes,
            drawn,
            external,
            views,
            shared,
            ids,
            shared_nets,
            nets,
            no_nets: Given::default(),
        })
    }

    /// What the file of the part `file` has, or the structure file at `None`.
    fn held(&self, file: Option<usize>) -> Held<'_> {
        Held {
            ids: match file {
                Some(pi) => self.ids.get(&pi),
                None => Some(&self.shared),
            },
            meshes: self.drawn.get(&file).map_or(&[], Vec::as_slice),
        }
    }

    /// The nets of the file of the part `pi`.
    fn nets(&self, pi: usize) -> &Given<'b> {
        self.nets.get(&pi).unwrap_or(&self.no_nets)
    }

    /// The options of the file `name`, which has `held`.
    fn options(&self, name: &str, held: &Held<'_>) -> WriteOptions {
        let ids = held.ids.map_or_else(Ids::default, |s| s.ids.clone());
        let meshes = held.meshes.iter().filter_map(|&k| self.meshes.get(k));
        let own = self.opts.clone().named(name).identifying(ids);
        own.with_meshes(meshes.cloned())
    }

    /// The part `pi` alone, as its file `name` has it, and that file's options.
    fn alone(&self, pi: usize, name: &str) -> (Vec<Part<'a>>, WriteOptions) {
        let alone = self.parts.get(pi).map(|p| Part {
            children: Vec::new(),
            ..p.clone()
        });
        let mut own = self.options(name, &self.held(Some(pi)));
        own.face_names.retain(|n| n.part == pi);
        for n in &mut own.face_names {
            n.part = 0;
        }
        for m in &mut own.meshes {
            m.part = 0;
        }
        own.drawn.retain(|d| d.part == pi);
        for d in &mut own.drawn {
            d.part = 0;
            if self.views.contains_key(&pi) {
                d.views.clear();
            }
        }
        (alone.into_iter().collect(), own)
    }

    /// The views the file of part `pi` leaves out for the components it does not have.
    fn left_views(&self, pi: usize) -> impl Iterator<Item = (usize, Omitted)> + use<> {
        let views = self.views.get(&pi).copied().unwrap_or(0);
        (0..views).map(|k| {
            let (piece, cause) = (Piece::View(k), DrawnCause::Components);
            (0, Omitted::Drawn { piece, cause })
        })
    }

    /// The parts as the structure file has them, and its options.
    fn structure(&self) -> (Vec<Part<'a>>, WriteOptions) {
        // A part with no file keeps what it has, so that a fault in it is refused as `write` does.
        let bare = self.parts.iter().enumerate().map(|(pi, p)| {
            if self.external.contains_key(&pi) {
                Part {
                    bodies: Vec::new(),
                    pmi: Pmi::default(),
                    attributes: Vec::new(),
                    ..p.clone()
                }
            } else {
                p.clone()
            }
        });
        let mut own = self.options(&self.names.structure, &self.held(None));
        own.occurrence_styles
            .extend_from_slice(self.occurrence_styles);
        own.face_names.clear();
        // An assembly's is in the structure file, as the views of the whole are.
        own.drawn.retain(|d| !self.external.contains_key(&d.part));
        (bare.collect(), own)
    }
}

/// What one file has of the identifiers and the meshes, to say each by its place among all that
/// were handed in.
struct Held<'s> {
    ids: Option<&'s Share>,
    /// The place of each mesh.
    meshes: &'s [usize],
}

impl Held<'_> {
    fn id(&self, at: IdPlace) -> IdPlace {
        self.ids.map_or(at, |ids| ids.place(at))
    }

    fn mesh(&self, k: usize) -> usize {
        self.meshes.get(k).copied().unwrap_or(k)
    }

    /// Puts all that is said of the file in place.
    fn place_all(&self, w: &mut Written) {
        self.place(&mut w.needing, &mut w.omitted);
        for (k, _) in &mut w.meshes {
            *k = self.mesh(*k);
        }
    }

    fn place(&self, needing: &mut [Need], omitted: &mut [(usize, Omitted)]) {
        for n in needing {
            if let Element::Id { at } = &mut n.element {
                *at = self.id(*at);
            }
        }
        for (_, o) in omitted {
            match o {
                Omitted::Id { at, .. } => *at = self.id(*at),
                Omitted::Mesh { mesh, .. }
                | Omitted::MeshValue {
                    mesh: Some(mesh), ..
                } => *mesh = self.mesh(*mesh),
                _ => {}
            }
        }
    }

    /// The fault `e` of the file.
    fn in_place(&self, e: WriteError) -> WriteError {
        match e {
            WriteError::Id { at, cause } => WriteError::Id {
                at: self.id(at),
                cause,
            },
            WriteError::Mesh { mesh, cause } => WriteError::Mesh {
                mesh: self.mesh(mesh),
                cause,
            },
            e => e,
        }
    }

    /// The fault `e` of the file of part `pi`, written alone.
    fn of_part(&self, e: WriteError, pi: usize) -> WriteError {
        match self.in_place(e) {
            WriteError::Id { at, cause } => WriteError::Id {
                at,
                cause: cause.of_part(pi),
            },
            WriteError::Body { body, cause, .. } => WriteError::Body {
                part: pi,
                body,
                cause,
            },
            WriteError::Pmi { record, cause, .. } => WriteError::Pmi {
                part: pi,
                record,
                cause,
            },
            WriteError::Attribute {
                at, name, cause, ..
            } => WriteError::Attribute {
                part: pi,
                at,
                name,
                cause,
            },
            WriteError::Drawn { piece, cause, .. } => WriteError::Drawn {
                part: pi,
                piece,
                cause,
            },
            WriteError::DrawnPart { .. } => WriteError::DrawnPart { part: pi },
            WriteError::Standard { standard, .. } => WriteError::Standard { part: pi, standard },
            e => e,
        }
    }
}

/// Whether `path` names a file, below the folder it counts from.
fn is_file(path: &str) -> bool {
    let (folder, name) = split(path);
    let at = ExternalFile {
        document: 0,
        id: String::new(),
        version: String::new(),
        name: name.to_owned(),
        folder: folder.to_owned(),
        kind: String::new(),
        format: String::new(),
        defines_shape: true,
    };
    matches!(at.location(), Location::Below(_))
}

/// The folder of `path`, with its last separator, and the rest.
fn split(path: &str) -> (&str, &str) {
    path.rfind(['/', '\\'])
        .and_then(|at| path.split_at_checked(at + 1))
        .unwrap_or(("", path))
}

/// States that the definition `d`, whose shape is `shape`, is defined by the file `path`.
pub(super) fn reference(
    w: &mut Writer,
    path: &str,
    d: u64,
    shape: u64,
    ctx: u64,
) -> Result<(), P21Error> {
    let (folder, name) = split(path);
    let mut add = |name: &str, p: Vec<Param>| w.add_distinct(Instance::simple(name, p));
    let kind = add("DOCUMENT_TYPE", vec![s("geometry")])?;
    // The id repeats the name for readers that look only there (section 5.2.3.1).
    let file = add(
        "DOCUMENT_FILE",
        vec![s(name), s(""), Param::Unset, r(kind), s(""), Param::Unset],
    )?;
    add("DOCUMENT_REPRESENTATION_TYPE", vec![s("digital"), r(file)])?;
    let given = add(
        "APPLIED_DOCUMENT_REFERENCE",
        vec![r(file), s(""), refs(&[d])],
    )?;
    let role = add("OBJECT_ROLE", vec![s("mandatory"), Param::Unset])?;
    add("ROLE_ASSOCIATION", vec![r(role), r(given)])?;
    let role = add(
        "IDENTIFICATION_ROLE",
        vec![s("external document id and location"), Param::Unset],
    )?;
    let source = add(
        "EXTERNAL_SOURCE",
        vec![Param::typed("IDENTIFIER", s(folder))],
    )?;
    add(
        "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT",
        vec![s(name), r(role), r(source), refs(&[file])],
    )?;
    let property = add(
        "PROPERTY_DEFINITION",
        vec![s("external definition"), Param::Unset, r(file)],
    )?;
    add(
        "PROPERTY_DEFINITION_REPRESENTATION",
        vec![r(property), r(shape)],
    )?;
    let property = add(
        "PROPERTY_DEFINITION",
        vec![s("document property"), Param::Unset, r(file)],
    )?;
    let format = add(
        "DESCRIPTIVE_REPRESENTATION_ITEM",
        vec![s("data format"), s("STEP AP242")],
    )?;
    let format = add(
        "REPRESENTATION",
        vec![s("document format"), refs(&[format]), r(ctx)],
    )?;
    add(
        "PROPERTY_DEFINITION_REPRESENTATION",
        vec![r(property), r(format)],
    )?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::folded;

    /// No letter leads out of its key: its upper case, its lower case and the key itself all
    /// have the same one.
    #[test]
    fn every_case_of_every_letter_has_one_key() {
        for c in '\0'..=char::MAX {
            let key = folded(&c.to_string());
            let cases = [
                c.to_uppercase().collect::<String>(),
                c.to_lowercase().collect(),
                key.clone(),
            ];
            for case in cases {
                assert_eq!(folded(&case), key, "{c:?} as {case:?}");
            }
        }
    }
}
