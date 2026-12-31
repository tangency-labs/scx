// Written for solidcorex.
//! What a file holds and the import does not take, so that it says what it left behind: one
//! [`ImportWarning::Unused`] a kind of content, with the number of its records and the first
//! one's entity id.
//!
//! The readers take entities by kind, so a record is told by its kind (`kinds.rs`):
//!
//! - a kind the import does not take stands in a named group ([`GROUPS`]): the drawn
//!   annotations and the saved views (a caller reads them with [`crate::callouts`] and
//!   [`crate::views`]), the free curves, the requirements;
//! - a kind a reader takes, or that only serves other records (a point, a unit, a style, a
//!   link), is not reported ([`KNOWN`], [`HELPERS`]);
//! - any other kind, which AP242 does not have, is reported by its own entity name.
//!
//! Some things the kind does not say are looked up. The `GENERAL_PROPERTY` some systems give a
//! PMI note, named as it, is no attribute: the PMI read takes the note or lists it. A body is
//! unused where the read neither
//! took nor skipped it (its representation belongs to no product). So is a tessellated item
//! that is no mesh of the read and no part of one, and a name given to a shape, unless it marks
//! an alternative of a part that has another. The line a tolerance's affected plane is given by,
//! whose shape the PMI read has, is not listed. A curve or surface a shape
//! representation lists by itself is a free one, also where PMI names it: the PMI read gives
//! its entity id. Such a curve or a set of curves is read where it is of a part's shape
//! ([`crate::curves`]) and unused elsewhere; such a surface is not read. One that a body of the
//! read is made of is used. What
//! a constructive geometry representation lists is read as construction geometry
//! ([`ProductTree::construction`](crate::ProductTree::construction)), and what it is made of
//! with it, also where a bound of that list left it out, which is said there. A document is
//! used where the PMI read takes a part's dimensioning standard from it, or where it
//! is a part's file, or the managed document that gave it, in
//! [`Part::external_files`](crate::Part). A number format or a type qualifier is used where it
//! qualifies a value of a dimension; that of a tolerance's value is not read. A shape aspect on a
//! component of an assembly is used, with the way it gives, where a dimension that is read ends on
//! it. A laminate table
//! that is read, its layers, and what they
//! are given by are used ([`composite::read`](crate::composite::read()) takes it or says so); a
//! table only listed there is not.
//!
//! **A record is counted once, as the outermost thing it belongs to** among those counted here, of
//! whatever group. A
//! callout holds its annotations and they their curves: that is one callout, not a callout,
//! three annotations and three curve sets ([`Kinds::held`]). A record that only says something
//! about others ([`POINTERS`], [`ABOUT`]), as a quality report, a requirement or a name does, holds
//! records of its own group alone.
//!
//! A `GENERAL_PROPERTY` is reported only where [`crate::attributes`] does not come to it: that
//! reader goes by the associations, and lists itself what it leaves out of those. An identifier
//! given to documents alone is not reported ([`IDENTIFIERS`]): it goes with them.
//!
//! What is not told: a property without a `GENERAL_PROPERTY` that [`crate::attributes`] takes for
//! none (it has no name or no value, or its name is another reader's; one that is on nothing an
//! attribute is on is in what that reader left out), a point a shape representation lists (a
//! centroid for validation is given so), a placement among construction geometry (every such list has its
//! origin's), a plain `PRODUCT_DEFINITION_RELATIONSHIP` (a usage of several types names it too),
//! and the links whose two ends are told or read by themselves.
pub(crate) mod editions;
mod kinds;
pub(crate) mod subjects;

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use scx_base::hash::FixedState;
use scx_p21::product::{body_kind, representation_params};
use scx_p21::{Exchange, Instance, Param, Record};

use crate::attributes;
use crate::external;
use crate::pmi::{
    NOTE_PROPERTY, dimension_qualifiers, is_note, placed_ends, plane_lines, standard_documents,
};
use crate::report::ImportWarning;
use crate::tessellated;
pub(crate) use kinds::PLY_RULES;
use kinds::{ABOUT, GROUPS, HELPERS, KNOWN, POINTERS};

/// The most groups an import names; past it, [`ImportWarning::UnusedInAll`] gives the totals.
pub const MAX_UNUSED: usize = 100;

/// The curves of [`KNOWN`] (ISO 10303-42 `curve` and its subtypes) and the edges they are the
/// shape of, which a shape representation may list by themselves.
pub(crate) const CURVES: [&str; 40] = [
    "BEZIER_CURVE",
    "BOUNDARY_CURVE",
    "BOUNDED_CURVE",
    "BOUNDED_PCURVE",
    "BOUNDED_SURFACE_CURVE",
    "B_SPLINE_CURVE",
    "B_SPLINE_CURVE_WITH_KNOTS",
    "CIRCLE",
    "COMPOSITE_CURVE",
    "COMPOSITE_CURVE_ON_SURFACE",
    "CONIC",
    "CURVE",
    "CURVE_REPLICA",
    "EDGE",
    "EDGE_CURVE",
    "EDGE_LOOP",
    "ELLIPSE",
    "HYPERBOLA",
    "INTERSECTION_CURVE",
    "LINE",
    "LOCALLY_REFINED_SPLINE_CURVE",
    "OFFSET_CURVE_2D",
    "OFFSET_CURVE_3D",
    "OPEN_PATH",
    "ORIENTED_EDGE",
    "ORIENTED_PATH",
    "OUTER_BOUNDARY_CURVE",
    "PARABOLA",
    "PATH",
    "PCURVE",
    "POLYLINE",
    "QUASI_UNIFORM_CURVE",
    "RATIONAL_B_SPLINE_CURVE",
    "RATIONAL_LOCALLY_REFINED_SPLINE_CURVE",
    "SEAM_CURVE",
    "SEAM_EDGE",
    "SUBEDGE",
    "SURFACE_CURVE",
    "TRIMMED_CURVE",
    "UNIFORM_CURVE",
];

/// The surfaces of [`KNOWN`] (ISO 10303-42 `surface` and its subtypes) and the faces and shells
/// they are the shape of, which a shape representation may list by themselves.
pub(crate) const SURFACES: [&str; 33] = [
    "ADVANCED_FACE",
    "BEZIER_SURFACE",
    "BOUNDED_SURFACE",
    "B_SPLINE_SURFACE",
    "B_SPLINE_SURFACE_WITH_KNOTS",
    "CLOSED_SHELL",
    "CONICAL_SURFACE",
    "CURVE_BOUNDED_SURFACE",
    "CYLINDRICAL_SURFACE",
    "DEGENERATE_TOROIDAL_SURFACE",
    "ELEMENTARY_SURFACE",
    "FACE",
    "FACE_SURFACE",
    "LOCALLY_REFINED_SPLINE_SURFACE",
    "OFFSET_SURFACE",
    "OPEN_SHELL",
    "ORIENTED_CLOSED_SHELL",
    "ORIENTED_FACE",
    "ORIENTED_OPEN_SHELL",
    "PLANE",
    "QUASI_UNIFORM_SURFACE",
    "RATIONAL_B_SPLINE_SURFACE",
    "RATIONAL_LOCALLY_REFINED_SPLINE_SURFACE",
    "RECTANGULAR_COMPOSITE_SURFACE",
    "RECTANGULAR_TRIMMED_SURFACE",
    "SPHERICAL_SURFACE",
    "SURFACE",
    "SURFACE_OF_LINEAR_EXTRUSION",
    "SURFACE_OF_REVOLUTION",
    "SURFACE_REPLICA",
    "SWEPT_SURFACE",
    "TOROIDAL_SURFACE",
    "UNIFORM_SURFACE",
];

/// The one shape representation of [`KNOWN`] that lists curves and does not end as the others.
const WIREFRAME_2D: &str = "GEOMETRICALLY_BOUNDED_2D_WIREFRAME_REPRESENTATION";

/// The other kinds of [`KNOWN`] that geometry and topology are made of (ISO 10303-42) and that
/// refer to more of it, those that place it, the solids by construction, which stand in the trees
/// of others too, and the frames of views and symbols: what holds
/// one holds what stands in it, as with [`CURVES`] and [`SURFACES`]. None leads out of the
/// geometry. A point and a direction refer to nothing.
pub(crate) const THROUGH: [&str; 47] = [
    "AXIS1_PLACEMENT",
    "AXIS2_PLACEMENT_2D",
    "AXIS2_PLACEMENT_3D",
    "BLOCK",
    "CARTESIAN_TRANSFORMATION_OPERATOR",
    "CARTESIAN_TRANSFORMATION_OPERATOR_2D",
    "CARTESIAN_TRANSFORMATION_OPERATOR_3D",
    "CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM",
    "COMPOSITE_CURVE_SEGMENT",
    "CONNECTED_EDGE_SET",
    "CONNECTED_FACE_SET",
    "CSG_SOLID",
    "DEFINITIONAL_REPRESENTATION",
    "DEGENERATE_PCURVE",
    "EVALUATED_DEGENERATE_PCURVE",
    "EXTRUDED_AREA_SOLID",
    "EXTRUDED_FACE_SOLID",
    "FACE_BOUND",
    "FACE_OUTER_BOUND",
    "LOOP",
    "MAPPED_ITEM",
    "PLACEMENT",
    "PLANAR_BOX",
    "POINT_ON_CURVE",
    "POINT_ON_SURFACE",
    "POINT_REPLICA",
    "POLY_LOOP",
    "REPARAMETRISED_COMPOSITE_CURVE_SEGMENT",
    "REPRESENTATION_MAP",
    "REVOLVED_AREA_SOLID",
    "REVOLVED_FACE_SOLID",
    "RIGHT_ANGULAR_WEDGE",
    "RIGHT_CIRCULAR_CONE",
    "RIGHT_CIRCULAR_CYLINDER",
    "SOLID_REPLICA",
    "SPHERE",
    "SURFACE_PATCH",
    "SWEPT_DISK_SOLID",
    "SYMBOL_REPRESENTATION_MAP",
    "SYMBOL_TARGET",
    "TORUS",
    "VECTOR",
    "VERTEX",
    "VERTEX_LOOP",
    "VERTEX_POINT",
    "VERTEX_SHELL",
    "VIEW_VOLUME",
];

/// The nodes of a solid's tree that are made of other solids, whichever kind these are.
const OPERATIONS: [&str; 2] = ["BOOLEAN_RESULT", "SOLID_REPLICA"];

/// The kinds that give a record an identifier, their last attribute the records that have it. The
/// readers take a document's from them, its file and version; one of anything else, as the number
/// a customer has for a part, is not read.
const IDENTIFIERS: [&str; 3] = [
    "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT",
    "APPLIED_IDENTIFICATION_ASSIGNMENT",
    "SAME_AS_EXTERNAL_ITEM_ASSIGNMENT",
];

/// The group of an unused record: a named one, or its kind's own name.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum Group<'a> {
    /// Bodies no product's representation lists.
    Bodies,
    /// What a constructive geometry representation lists.
    Construction,
    /// [`GROUPS`]' entry of this index.
    Table(usize),
    /// A kind neither table names.
    Kind(&'a str),
}

impl<'a> Group<'a> {
    pub(crate) fn name(self) -> &'a str {
        match self {
            Self::Bodies => "bodies",
            Self::Construction => "construction geometry",
            Self::Table(i) => GROUPS.get(i).map_or("", |(name, _)| name),
            Self::Kind(name) => name,
        }
    }
}

/// What a read took of a file, by entity id.
#[derive(Debug, Default)]
pub(crate) struct Taken {
    /// The bodies it took or skipped.
    pub bodies: BTreeSet<u64>,
    /// The documents it gave as a part's external files, or found those by.
    pub files: Vec<u64>,
    /// Its meshes with all they have, and the marks of the alternative shapes.
    pub meshes: BTreeSet<u64>,
    /// What the composite read takes or names of the laminate tables (`Parted::taken`).
    pub layers: BTreeSet<u64>,
    /// The construction geometry it gives, and the sets of curves it reads whole.
    pub listed: BTreeSet<u64>,
    /// The mapped items that construction geometry comes by. What else they place is not used by
    /// that.
    pub mapped: BTreeSet<u64>,
    /// Placement records delivered to the caller in the full import's presentation.
    pub looks: BTreeSet<u64>,
}

/// The warnings of what `ex` holds unused beside `taken`: the named groups in the tables' order,
/// then the other kinds by their first record; at most [`MAX_UNUSED`], and the totals where there
/// are more.
pub(crate) fn warnings(ex: &Exchange, taken: &Taken) -> Vec<ImportWarning> {
    let mut kinds = Kinds::new(ex, taken);
    let used = kinds.used();
    let unused = kinds.unused(&used);
    let held = kinds.held(&unused, &used);
    // Each group's number of records and the first of them.
    let mut groups: BTreeMap<Group<'_>, (usize, u64)> = BTreeMap::new();
    for (id, group) in unused {
        if !held.contains_key(&id) {
            groups.entry(group).or_insert((0, id)).0 += 1;
        }
    }
    let records = groups.values().map(|(count, _)| count).sum();
    let mut groups: Vec<_> = groups.into_iter().collect();
    // The named groups stand first, in order; the other kinds follow by their first record.
    groups.sort_by_key(|(group, (_, first))| match group {
        Group::Kind(_) => (1, *first),
        _ => (0, 0),
    });
    let all = groups.len();
    let mut out: Vec<ImportWarning> = groups
        .into_iter()
        .take(MAX_UNUSED)
        .map(|(group, (count, first))| ImportWarning::Unused {
            what: group.name().to_owned(),
            count,
            first,
        })
        .collect();
    if all > MAX_UNUSED {
        out.push(ImportWarning::UnusedInAll {
            groups: all,
            records,
        });
    }
    out
}

/// What the kinds of a record say of it to those that refer to it.
#[derive(Clone, Copy, Debug)]
struct Traits {
    /// The group of [`GROUPS`] it stands in ([`Kinds::of_table`]).
    group: Option<usize>,
    /// [`Kinds::holds`].
    holds: bool,
    /// Whether a tessellated item that refers to it holds it, rather than names it.
    in_mesh: bool,
    /// Whether it is a document.
    document: bool,
}

/// The index in [`GROUPS`] of the group `name`.
fn named(name: &str) -> Option<usize> {
    GROUPS.iter().position(|(group, _)| *group == name)
}

/// What tells whether a record of a file is used.
pub(crate) struct Kinds<'a> {
    ex: &'a Exchange,
    taken: &'a Taken,
    /// Every kind the tables name: `None` a known one.
    table: HashMap<&'static str, Option<usize>, FixedState>,
    /// The group of [`GROUPS`] of the solids by construction that no reader takes, by index.
    constructed: Option<usize>,
    /// The groups of [`GROUPS`] that are [`POINTERS`], by index.
    pointers: BTreeSet<usize>,
    /// [`ABOUT`].
    about: HashSet<&'static str, FixedState>,
    /// [`CURVES`], [`SURFACES`] and [`THROUGH`]: asked of every reference a walk meets.
    geometry: HashSet<&'static str, FixedState>,
    /// The records whose place says what they are.
    placed: BTreeMap<u64, Group<'a>>,
    /// The shape and construction representations that are only there for a `REPRESENTATION_MAP`
    /// to place: what holds the mapped item holds what they list.
    mapped: BTreeSet<u64>,
    /// The documents that are read, for a standard by the PMI read or as a part's external file,
    /// the qualifiers of a dimension's values, its ends on components of an assembly with the ways
    /// to them, the general properties that the attribute reader
    /// takes ([`attributes::taken`]), and the identifiers of documents ([`IDENTIFIERS`]).
    read: BTreeSet<u64>,
    /// The general properties of notes.
    of_notes: BTreeSet<u64>,
    /// The [`Traits`] of the records a reference was followed to, by entity id. A record many
    /// others refer to has its names, of any length and number, read once.
    traits: HashMap<u64, Traits, FixedState>,
    /// How often [`Self::traits`] had to read the names.
    #[cfg(test)]
    classified: usize,
    /// How often [`Self::place`] had to read those of an item a representation lists.
    #[cfg(test)]
    scanned: usize,
}

impl<'a> Kinds<'a> {
    pub(crate) fn new(ex: &'a Exchange, taken: &'a Taken) -> Self {
        let mut table = HashMap::with_hasher(FixedState);
        table.extend(KNOWN.iter().chain(HELPERS).map(|k| (*k, None)));
        let mut pointers = BTreeSet::new();
        for (i, (name, kinds)) in GROUPS.iter().enumerate() {
            table.extend(kinds.iter().map(|k| (*k, Some(i))));
            if POINTERS.contains(name) {
                pointers.insert(i);
            }
        }
        let mut about = HashSet::with_hasher(FixedState);
        about.extend(ABOUT.iter().copied());
        let mut geometry = HashSet::with_hasher(FixedState);
        geometry.extend(CURVES.iter().chain(&SURFACES).chain(&THROUGH).copied());
        let mut kinds = Self {
            ex,
            taken,
            table,
            constructed: named("constructed solids"),
            pointers,
            about,
            geometry,
            placed: BTreeMap::new(),
            mapped: BTreeSet::new(),
            read: dimension_qualifiers(ex),
            of_notes: BTreeSet::new(),
            traits: HashMap::with_hasher(FixedState),
            #[cfg(test)]
            classified: 0,
            #[cfg(test)]
            scanned: 0,
        };
        kinds.read.extend(standard_documents(ex));
        kinds.read.extend(placed_ends(ex));
        kinds.read.extend(&taken.files);
        kinds.read.extend(&taken.looks);
        kinds.place();
        for line in plane_lines(ex) {
            kinds.placed.remove(&line);
        }
        kinds
    }

    /// Fills [`Self::placed`], [`Self::mapped`], [`Self::of_notes`] and [`Self::read`], in one pass
    /// over the file and, where it has general properties, another over their links.
    fn place(&mut self) {
        let (curves, surfaces) = (named("curves"), named("surfaces"));
        // The representations a product's shape or another representation has as well.
        let mut own = BTreeSet::new();
        // What a listed item is, by its id and whether the list is one of construction geometry:
        // an item many lists have has its names, of any length and number, read once for each.
        let mut listed: HashMap<(u64, bool), Option<Group<'a>>, FixedState> =
            HashMap::with_hasher(FixedState);
        let mut properties = false;
        let ex = self.ex;
        for (id, e) in ex.instances() {
            // Only a face takes a local patch. Keep reporting free patches,
            // even those outside a representation, unless used by a body.
            if let Some(group) = surfaces
                && crate::geom::refined::is_local(e)
            {
                self.placed.entry(id).or_insert(Group::Table(group));
            }
            properties |= e.has("GENERAL_PROPERTY");
            if let Some(p) = e.record("GENERAL_PROPERTY_ASSOCIATION") {
                let at = |k: usize| p.get(k).and_then(Param::as_ref_id);
                let note = at(3).and_then(|n| self.ex.get(n)).is_some_and(is_note);
                self.of_notes.extend(at(2).filter(|_| note));
            }
            if self.names_documents(e) {
                self.read.insert(id);
            }
            if let Some(map) = e.record("REPRESENTATION_MAP") {
                self.mapped.extend(map.get(1).and_then(Param::as_ref_id));
            }
            let links = |r: &&Record| {
                r.name.ends_with("DEFINITION_REPRESENTATION")
                    || r.name.contains("REPRESENTATION_RELATIONSHIP")
            };
            let links = e.records().iter().filter(links);
            own.extend(links.flat_map(|r| &r.params).filter_map(Param::as_ref_id));
            if !lists_shape(e) {
                continue;
            }
            let construction = e.has("CONSTRUCTIVE_GEOMETRY_REPRESENTATION");
            let items = representation_params(e)
                .and_then(|p| p.get(1))
                .and_then(Param::as_list)
                .unwrap_or(&[]);
            for id in items.iter().filter_map(Param::as_ref_id) {
                let group = *listed.entry((id, construction)).or_insert_with(|| {
                    #[cfg(test)]
                    {
                        self.scanned += 1;
                    }
                    let item = ex.get(id)?;
                    let is = |kinds: &[&str]| kinds.iter().any(|k| item.has(k));
                    if construction {
                        return is_construction(item).then_some(Group::Construction);
                    }
                    let curve = curves.filter(|_| is(&CURVES));
                    let group = curve.or_else(|| surfaces.filter(|_| is(&SURFACES)));
                    group.map(Group::Table)
                });
                match group {
                    Some(Group::Construction) => {
                        self.placed.insert(id, Group::Construction);
                    }
                    Some(group) => {
                        self.placed.entry(id).or_insert(group);
                    }
                    None => {}
                }
            }
        }
        let shape = |id: &u64| self.ex.get(*id).is_some_and(lists_shape);
        self.mapped.retain(|id| !own.contains(id) && shape(id));
        if properties {
            self.read.extend(attributes::taken(self.ex));
        }
    }

    /// Whether `e` gives an identifier to documents and to nothing else.
    fn names_documents(&mut self, e: &Instance) -> bool {
        let Some(own) = IDENTIFIERS.iter().find_map(|k| e.record(k)) else {
            return false;
        };
        let items = own.last().and_then(Param::as_list).unwrap_or(&[]);
        let document = |p: &Param| {
            let item = p.as_ref_id().and_then(|id| self.traits(id));
            item.is_some_and(|t| t.document)
        };
        !items.is_empty() && items.iter().all(document)
    }

    /// Every unused record with its group, in id order. `used` is what the bodies are made of
    /// ([`Self::used`]).
    pub(crate) fn unused(&self, used: &HashSet<u64, FixedState>) -> Vec<(u64, Group<'a>)> {
        let mut unused = Vec::new();
        for (id, e) in self.ex.in_id_order().iter() {
            let taken = [&self.taken.meshes, &self.taken.listed, &self.taken.mapped];
            if taken.iter().any(|t| t.contains(&id)) {
                continue;
            }
            // Left out before the outermost are looked for: a record that is not reported must
            // not hide one that is. Construction geometry a body is made of too is not read as
            // construction geometry.
            if let Some(group) = self.group(id, e)
                && (group == Group::Construction || !used.contains(&id))
            {
                unused.push((id, group));
            }
        }
        unused
    }

    /// The group `#id` is unused in, by itself: `None` where a reader takes it, or it only
    /// serves others.
    fn group(&self, id: u64, e: &'a Instance) -> Option<Group<'a>> {
        if let Some(kind) = e.records().iter().find_map(|r| body_kind(&r.name)) {
            // A solid by construction that is no part's is an operand of one no reader takes, or
            // stands as those do. One in the tree of a solid taken is used ([`Self::used`]).
            let constructed = self.constructed.filter(|_| kind.is_constructed());
            let group = constructed.map_or(Group::Bodies, Group::Table);
            return (!self.taken.bodies.contains(&id)).then_some(group);
        }
        if self.taken.layers.contains(&id) {
            return None;
        }
        if let Some(placed) = self.placed.get(&id) {
            return Some(*placed);
        }
        let name = |p: &'a [Param]| p.get(1).and_then(Param::as_str);
        if e.record("GENERAL_PROPERTY")
            .and_then(name)
            .is_some_and(|n| n.trim().eq_ignore_ascii_case(NOTE_PROPERTY))
            && self.of_notes.contains(&id)
        {
            return None;
        }
        let mut other = None;
        for r in e.records() {
            match self.table.get(r.name.as_str()) {
                Some(Some(_)) if self.read.contains(&id) => return None,
                Some(Some(i)) => return Some(Group::Table(*i)),
                Some(None) => {}
                None => other = other.or(Some(Group::Kind(&r.name))),
            }
        }
        // The readers of units name one they cannot read, with what they take in its place.
        other.filter(|_| !e.has("NAMED_UNIT"))
    }

    /// Whether what holds `e` holds what `e` refers to: a kind no reader takes, geometry, or a
    /// record that only places or joins others. The walk ends at every other known kind: past a
    /// shape aspect or a product stands the rest of the file.
    fn holds(&self, e: &Instance) -> bool {
        e.records().iter().any(|r| {
            let name = r.name.as_str();
            self.geometry.contains(name) || self.table.get(name).is_none_or(Option::is_some)
        })
    }

    /// The [`Traits`] of `#id`, worked out at the first reference to it.
    fn traits(&mut self, id: u64) -> Option<Traits> {
        if let Some(known) = self.traits.get(&id) {
            return Some(*known);
        }
        let traits = self.classify(self.ex.get(id)?);
        #[cfg(test)]
        {
            self.classified += 1;
        }
        self.traits.insert(id, traits);
        Some(traits)
    }

    /// The [`Traits`] of `e`, by reading its names.
    fn classify(&self, e: &Instance) -> Traits {
        let in_mesh = |r: &Record| {
            tessellated::is_name(&r.name)
                || r.name == "COORDINATES_LIST"
                || r.name.contains("PLACEMENT")
        };
        Traits {
            group: self.of_table(e.records()),
            holds: self.holds(e),
            in_mesh: e.records().iter().any(in_mesh),
            document: external::document(e).is_some(),
        }
    }

    /// The one group whose records an instance of `records` holds, where it only says something
    /// about others.
    fn only_own(&self, records: &[Record]) -> Option<usize> {
        let about = |r: &Record| self.about.contains(r.name.as_str());
        self.of_table(records)
            .filter(|g| self.pointers.contains(g) || records.iter().any(about))
    }

    /// The group of [`GROUPS`] that the kinds of `records` stand in, the first where they stand in
    /// several.
    fn of_table(&self, records: &[Record]) -> Option<usize> {
        let group = |r: &Record| self.table.get(r.name.as_str()).copied().flatten();
        records.iter().find_map(group)
    }

    /// The records that belong to a record of `unused`, by the references from it down.
    ///
    /// An unknown kind holds nothing by itself: what it refers to may be what it only points
    /// at. A record of [`POINTERS`] or [`ABOUT`], as an `ID_ATTRIBUTE`, which names the record it
    /// refers to, holds only what is of its own group. Of records that refer to one another in a
    /// ring, the first stays outside, unless something outside the ring holds it. A body belongs to
    /// nothing: it is reported wherever it stands.
    ///
    /// What a body is made of (`used`) belongs to the body. Only construction geometry holds
    /// through it, as a face listed so holds its plane; a set that names a body's face does not
    /// hold the plane of it that is listed as construction geometry.
    pub(crate) fn held(
        &mut self,
        unused: &[(u64, Group<'a>)],
        used: &HashSet<u64, FixedState>,
    ) -> HashMap<u64, bool, FixedState> {
        let holders = unused.iter().filter(|(_, g)| !matches!(g, Group::Kind(_)));
        // In file order, the holders no earlier one reaches: the first of a ring, and any that
        // only a later one holds. Then those from the last to the first: no earlier one reaches
        // a later, so what is still outside is what no other holds.
        let starts = holders.map(|(id, group)| (*id, *group == Group::Construction));
        let (_, outside) = self.walk(starts, used);
        self.walk(outside.into_iter().rev(), used).0
    }

    /// What the construction geometry listed is made of, the trees of the solids taken with the
    /// bodies they are done on and, where the file lists geometry by itself that may be among it,
    /// the other bodies taken.
    pub(crate) fn used(&mut self) -> HashSet<u64, FixedState> {
        let among = !self.placed.is_empty();
        let (ex, taken) = (self.ex, self.taken);
        // A tree and a copy are made of solids, which would be said to be unused.
        let of_solids = |e: &Instance| e.has("CSG_SOLID") || e.has("SOLID_REPLICA");
        let tree = |id: &u64| ex.get(*id).is_some_and(of_solids);
        let bodies = taken.bodies.iter().filter(|id| among || tree(id));
        let mut used = self.made_of(bodies.chain(&taken.listed).copied());
        // A solid by faces is a body wherever it stands ([`Self::held`]), but what a tree is done on
        // or what is copied is the tree's or the copy's, read or skipped, and so is what that is
        // made of.
        let nodes = used.iter().chain(&taken.bodies).filter_map(|id| {
            let e = ex.get(*id)?;
            OPERATIONS.into_iter().find_map(|k| e.record(k))
        });
        let by_faces = |id: &u64| {
            let mut names = ex.get(*id).into_iter().flat_map(Instance::records);
            let kind = names.find_map(|r| body_kind(&r.name));
            kind.is_some_and(|k| !k.is_constructed())
        };
        let operands = nodes.flatten().filter_map(Param::as_ref_id);
        let operands: BTreeSet<u64> = operands.filter(by_faces).collect();
        used.extend(self.made_of(operands.iter().copied()));
        used.extend(operands);
        used
    }

    /// What `items` are made of.
    pub(crate) fn made_of(&mut self, items: impl Iterator<Item = u64>) -> HashSet<u64, FixedState> {
        let none = HashSet::with_hasher(FixedState);
        let (held, _) = self.walk(items.map(|id| (id, true)), &none);
        held.into_keys().collect()
    }

    /// From each of `starts` in turn, down what it holds: the records held, and the starts that
    /// no earlier one holds. A start goes through the records of `used` where its flag says so,
    /// and else stops at them, but for those listed as construction geometry. The flag of a
    /// record held is that of the starts that hold it, `true` where they differ: a record is
    /// gone down from twice at most.
    fn walk(
        &mut self,
        starts: impl Iterator<Item = (u64, bool)>,
        used: &HashSet<u64, FixedState>,
    ) -> (HashMap<u64, bool, FixedState>, Vec<(u64, bool)>) {
        let mut held: HashMap<u64, bool, FixedState> = HashMap::with_hasher(FixedState);
        let mut outside = HashSet::with_hasher(FixedState);
        let mut order = Vec::new();
        let mut open = Vec::new();
        for (start, through) in starts {
            if held.contains_key(&start) || !outside.insert(start) {
                continue;
            }
            order.push((start, through));
            open.push(start);
            while let Some(id) = open.pop() {
                let records = self.ex.get(id).map_or(&[][..], Instance::records);
                // A tessellated item holds tessellated items, its coordinates and its placement;
                // the exact shape it names is the one it stands for (`geometric_link`).
                let mesh = records.iter().any(|r| tessellated::is_name(&r.name));
                let own = self.only_own(records);
                for r in records.iter().flat_map(|r| &r.params).flat_map(refs) {
                    let stops = !through
                        && used.contains(&r)
                        && self.placed.get(&r) != Some(&Group::Construction);
                    let done = held.get(&r).is_some_and(|before| *before || !through);
                    if stops || done || outside.contains(&r) {
                        continue;
                    }
                    let Some(t) = self.traits(r) else {
                        continue;
                    };
                    if own.is_none_or(|g| t.group == Some(g))
                        && (!mesh || t.in_mesh)
                        && (t.holds || self.placed.contains_key(&r) || self.mapped.contains(&r))
                    {
                        held.insert(r, through);
                        open.push(r);
                    }
                }
            }
        }
        (held, order)
    }
}

/// Whether `e` is a representation that lists shapes or construction geometry.
fn lists_shape(e: &Instance) -> bool {
    e.records().iter().any(|r| {
        r.name.ends_with("SHAPE_REPRESENTATION")
            || r.name == "CONSTRUCTIVE_GEOMETRY_REPRESENTATION"
            || r.name == WIREFRAME_2D
    })
}

/// Whether an item of a constructive geometry representation is construction geometry: not a
/// body, a tessellated item or a placement, which have groups and readers of their own.
fn is_construction(item: &Instance) -> bool {
    !item.records().iter().any(|r| {
        body_kind(&r.name).is_some()
            || tessellated::is_name(&r.name)
            || r.name.contains("PLACEMENT")
    })
}

/// The entity ids a parameter refers to, at any depth.
pub(crate) fn refs(p: &Param) -> impl Iterator<Item = u64> {
    let mut first = Some(p);
    let mut open = Vec::new();
    core::iter::from_fn(move || {
        while let Some(p) = first.take().or_else(|| open.pop()) {
            match p {
                Param::Ref(id) => return Some(*id),
                Param::List(l) => open.extend(l.iter().rev()),
                Param::Typed { value, .. } => open.push(&**value),
                _ => {}
            }
        }
        None
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An item that many representations list has its names read once for each kind of list,
    /// construction geometry or a shape, and construction geometry goes before a free curve.
    #[test]
    fn an_item_of_many_lists_is_looked_at_once() {
        let long = format!("ODD_{}", "X".repeat(5000));
        let types: Vec<_> = (0..64).map(|k| format!("ODD_TYPE_{k}('')")).collect();
        let types = types.concat();
        let mut text = format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA((''));\nENDSEC;\nDATA;\n\
             #1={long}('');\n#2=({types});\n#3=LINE('',$,$);\n#4=LINE('',$,$);\n\
             #5=PLANE('',$);\n#6=AXIS2_PLACEMENT_3D('',$,$,$);\n"
        );
        for k in 0..200 {
            let (a, b) = (100 + k, 1000 + k);
            text.extend([
                format!("#{a}=SHAPE_REPRESENTATION('',(#1,#2,#3,#4,#5,#6),$);\n"),
                format!("#{b}=CONSTRUCTIVE_GEOMETRY_REPRESENTATION('',(#1,#2,#3,#6),$);\n"),
            ]);
        }
        text += "ENDSEC;\nEND-ISO-10303-21;\n";
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let taken = Taken::default();
        let kinds = Kinds::new(&ex, &taken);
        let table = |group: &str| Group::Table(named(group).unwrap());
        let placed: Vec<_> = kinds.placed.iter().map(|(id, g)| (*id, *g)).collect();
        let construction = [1, 2, 3].map(|id| (id, Group::Construction));
        let free = [(4, table("curves")), (5, table("surfaces"))];
        assert_eq!(placed, [&construction[..], &free[..]].concat());
        assert_eq!(kinds.scanned, 6 + 4);
    }

    /// A record that many others refer to has its names read once, whatever stands there: an
    /// unknown kind of a long name, a record of many types, a document. It is still reported.
    #[test]
    fn a_shared_record_is_classified_once() {
        const SHARING: u64 = 200;
        let long = format!("ODD_{}", "X".repeat(5000));
        let types: Vec<_> = (0..64).map(|k| format!("ODD_TYPE_{k}('')")).collect();
        let types = types.concat();
        let mut text = format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA((''));\nENDSEC;\nDATA;\n\
             #1={long}('');\n#2=({types});\n#3=DOCUMENT_FILE('','','',$,'',$);\n\
             #4=EFFECTIVITY('');\n"
        );
        for k in 0..SHARING {
            let (a, b, c) = (100 + k, 1000 + k, 2000 + k);
            text.extend([
                format!("#{a}=APPLIED_EFFECTIVITY_ASSIGNMENT(#4,(#1,#2,#1));\n"),
                format!("#{b}=APPLIED_GROUP_ASSIGNMENT($,(#1,#2,#3));\n"),
                format!("#{c}=APPLIED_IDENTIFICATION_ASSIGNMENT('',$,(#3,#2));\n"),
            ]);
        }
        text += "ENDSEC;\nEND-ISO-10303-21;\n";
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let taken = Taken::default();
        let mut kinds = Kinds::new(&ex, &taken);
        let used = kinds.used();
        let unused = kinds.unused(&used);
        let held = kinds.held(&unused, &used);
        // The effectivity is of the assignments' own group; the others are of none of theirs.
        assert_eq!(held.keys().copied().collect::<Vec<_>>(), [4]);
        assert_eq!(kinds.classified, 4);
        let said = warnings(&ex, &taken);
        let kind = |name: &str| ImportWarning::Unused {
            what: name.to_owned(),
            count: 1,
            first: if name == long { 1 } else { 2 },
        };
        assert!(said.contains(&kind(&long)) && said.contains(&kind("ODD_TYPE_0")));
    }

    /// Every known kind whose name ends as a curve's or a surface's is one of [`CURVES`] or
    /// [`SURFACES`], but for the points, the style and the curve on a surface that end so too.
    #[test]
    fn the_curves_and_surfaces_are_all_there() {
        for kinds in [&CURVES[..], &SURFACES, &THROUGH] {
            assert!(kinds.is_sorted());
            assert!(kinds.iter().all(|k| KNOWN.contains(k)));
        }
        let named = |end: &str, kinds: &[&str]| -> Vec<&str> {
            let of = KNOWN.iter().filter(|k| k.ends_with(end));
            of.filter(|k| !kinds.contains(k)).copied().collect()
        };
        assert_eq!(
            named("CURVE", &CURVES),
            [
                "DEGENERATE_PCURVE",
                "EVALUATED_DEGENERATE_PCURVE",
                "POINT_ON_CURVE",
                "SURFACE_STYLE_SEGMENTATION_CURVE",
            ]
        );
        assert_eq!(
            named("SURFACE", &SURFACES),
            ["COMPOSITE_CURVE_ON_SURFACE", "POINT_ON_SURFACE"]
        );
        // Of the rest, only what refers to nothing is left out.
        let all = [&CURVES[..], &SURFACES, &THROUGH].concat();
        let ends = "EDGE FACE LOOP SHELL VERTEX PLACEMENT VECTOR OPERATOR REPLICA PCURVE";
        for end in ends.split(' ') {
            assert_eq!(named(end, &all), [""; 0], "{end}");
        }
        assert_eq!(named("POINT", &all), ["CARTESIAN_POINT", "POINT"]);
        // Dimensions along a path, which is a shape aspect.
        assert_eq!(
            named("PATH", &all),
            [
                "DIMENSIONAL_LOCATION_WITH_PATH",
                "DIMENSIONAL_SIZE_WITH_PATH"
            ]
        );
    }
}
