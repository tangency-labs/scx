// Written for solidcorex. Apache-2.0.
//! The curves and points a part's shape lists beside its bodies or without any: the sets of the
//! wireframe representations (ISO 10303-42 and the AP203, AP214 and AP242 `..._WIREFRAME_...`
//! representations) and of any other shape representation.
//!
//! The read lists each set with its part and its placement ([`PlacedCurves`]), and with the
//! units it is read in ([`ImportedCurves`]). [`import`](crate::import) makes each set once
//! ([`CurveSet`]): every curve as the bounded pieces it is, every point, with its name and
//! colour, in the set's own frame. What of a set is not made is in [`CurveSet::left_out`].
//!
//! To write free curves, give each part its own [`crate::write::CurveSet`]s. Writing
//! bodies alone does not carry the free curves of an import with them.
//!
//! A set of construction geometry is an item of that
//! ([`ProductTree::construction`](crate::ProductTree::construction)) and not listed here. A
//! curve a representation lists by itself is a set of that curve; an edge or a loop listed so is
//! not read, and the report names it.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::Arc;

use scx_base::hash::FixedState;
use scx_brep::op::Cx;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_p21::error::{Counted, EntityCause, Limit};
use scx_p21::part42::geom::Curve as FileCurve;
use scx_p21::part42::read::Reader;
use scx_p21::product::{ItemKind, ProductStructure};
use scx_p21::{Exchange, P21Error, Param};

use crate::geom::Recognize;
pub use crate::geom::bounded::CurvePiece;
use crate::geom::bounded::{self, Drawn, Feet, Refined, Written};
use crate::geom::refined::Locals;
use crate::presentation::{Style, curve_styles};
use crate::products::World;
use crate::skeleton::{boolean, get, reference, refs, refs_while, wrong};
use crate::solids::ENTRIES;
use crate::units::{Resolved, Uncertainty};
use crate::unused::CURVES;
use crate::{BuildError, ImportWarning, Note};

pub(crate) mod directrix;

/// The most sets listed, of all parts together: parts may share a representation. Past it the
/// rest are left out ([`ImportWarning::CurveSetsLeftOut`]).
pub const MAX_CURVE_SETS: usize = 100_000;

/// The most curves, points and pieces of curves followed in all sets together: sets may share
/// what they hold. A spline or polyline counts once more for each 4 of its control points each
/// time it is made, as many short curves may lie on one long one, and a long name likewise. Past
/// it the rest are left out ([`ImportWarning::CurvesLeftOut`]).
pub const MAX_CURVES: usize = 1_000_000;

/// How deep a composite curve's segments are followed into composite curves.
const MAX_DEPTH: usize = 16;

/// What a composite curve past [`MAX_DEPTH`] is refused as needing.
const DEEP: &str = "a curve of fewer composite curves in one another";

/// How far (mm) an end of a curve may be from it where the file states no greater uncertainty.
const NEAR: f64 = 1e-3;

/// What a set of curves is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum CurveSetKind {
    /// `GEOMETRIC_CURVE_SET`: curves and points.
    CurveSet,
    /// `GEOMETRIC_SET`: the same, and surfaces, which are not read.
    Set,
    /// `EDGE_BASED_WIREFRAME_MODEL`: the edges of a wireframe.
    Edges,
    /// `SHELL_BASED_WIREFRAME_MODEL`: loops of edges, and lone vertices.
    Shells,
    /// A curve listed by itself, in no set: the set is the curve.
    Curve,
}

/// The kinds of [`CURVES`] that are topology, or of a surface's or a drawing's parameters: they
/// are no curves of a part by themselves.
const NOT_LISTED: [&str; 12] = [
    "BOUNDED_PCURVE",
    "EDGE",
    "EDGE_CURVE",
    "EDGE_LOOP",
    "OFFSET_CURVE_2D",
    "OPEN_PATH",
    "ORIENTED_EDGE",
    "ORIENTED_PATH",
    "PATH",
    "PCURVE",
    "SEAM_EDGE",
    "SUBEDGE",
];

impl CurveSetKind {
    /// The kind of the entity type `name`, if it is a set of curves or a curve.
    pub(crate) fn of(name: &str) -> Option<Self> {
        match name {
            "GEOMETRIC_CURVE_SET" => Some(Self::CurveSet),
            "GEOMETRIC_SET" => Some(Self::Set),
            "EDGE_BASED_WIREFRAME_MODEL" => Some(Self::Edges),
            "SHELL_BASED_WIREFRAME_MODEL" => Some(Self::Shells),
            _ => (CURVES.contains(&name) && !NOT_LISTED.contains(&name)).then_some(Self::Curve),
        }
    }

    /// The kind of an item of a representation, if it is a set of curves or a curve.
    pub(crate) fn of_item(kind: &ItemKind) -> Option<Self> {
        match kind {
            ItemKind::Other(name) => Self::of(name),
            _ => None,
        }
    }
}

/// Whether a representation of `ps` that is no construction geometry lists a set of curves.
pub(crate) fn any(ps: &ProductStructure) -> bool {
    let reps = ps.representations.iter().enumerate();
    reps.filter(|(r, _)| ps.construction.binary_search(r).is_err())
        .any(|(_, r)| {
            r.items
                .iter()
                .any(|i| CurveSetKind::of_item(&i.kind).is_some())
        })
}

/// A use of a set of curves in a part.
#[derive(Clone, Debug, PartialEq)]
pub struct PlacedCurves {
    /// The set (entity id): one of [`Imported::curves`](crate::Imported::curves), or skipped.
    pub entity: u64,
    /// The part (index into [`ProductTree::parts`](crate::ProductTree::parts)); `None` where
    /// the file gives its representation to no part.
    pub part: Option<usize>,
    /// The representation that lists it here (entity id).
    pub representation: u64,
    /// Whether a shape the file marks an alternative of the part's lists it
    /// ([`PartShape::alternative`](crate::products::PartShape::alternative)). A set the main shape
    /// lists too is here twice.
    pub alternative: bool,
    /// The mapped items it is reached through, outermost first (entity ids).
    pub mapped_by: Vec<u64>,
    /// Where it is in the part's own frame;
    /// [`ProductTree::curves_of`](crate::ProductTree::curves_of) gives it in the world.
    pub placement: World,
}

/// A set of curves of the file: what [`CurveSet`] is made from.
#[derive(Clone, Debug, PartialEq)]
pub struct ImportedCurves {
    /// The set (entity id).
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// What it is.
    pub kind: CurveSetKind,
    /// The representation whose units it is read in: the first that lists it, one whose units
    /// read before the others.
    pub representation: u64,
    /// The units and uncertainty of that representation's context.
    pub context: Resolved,
    /// Whether that context is of two dimensions: a drawing in the plane, which lies at z = 0.
    pub plane: bool,
}

/// The curves and points of a set, in millimetres in the set's own frame.
#[derive(Clone, Debug, PartialEq)]
pub struct CurveSet {
    /// The set (entity id).
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// What it is.
    pub kind: CurveSetKind,
    /// The colour the file gives the set, if it gives one.
    pub style: Option<Style>,
    /// Its curves, in the file's order, each once.
    pub curves: Vec<FreeCurve>,
    /// Its points, in the file's order, each once.
    pub points: Vec<FreePoint>,
    /// What of it was not made, each with its reason.
    pub left_out: Vec<(u64, BuildError)>,
    /// What reading its curves lost: [`Note::CurveRefinementLost`] for each with a locally refined
    /// curve in it.
    pub notes: Vec<Note>,
}

/// A curve of a set.
#[derive(Clone, Debug, PartialEq)]
pub struct FreeCurve {
    /// The curve, or the edge or loop it is the curve of (entity id).
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// Its colour: its own, else the set's.
    pub style: Option<Style>,
    /// Its pieces, in the order the curve runs: one for most curves, more for a composite curve
    /// and for a piece of a closed spline that passes the spline's start. Whether the segments of
    /// a composite curve meet is as the file has it: a gap is not looked for.
    pub pieces: Arc<[CurvePiece]>,
}

/// A point of a set.
#[derive(Clone, Debug, PartialEq)]
pub struct FreePoint {
    /// The point, or the vertex it is the point of (entity id).
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// Its colour: its own, else the set's.
    pub style: Option<Style>,
    /// Where it is.
    pub point: Point3,
}

/// Whether everything in the set `id` is of a kind that is read: a `GEOMETRIC_SET` may hold
/// surfaces.
pub(crate) fn is_all_read(ex: &Exchange, id: u64) -> bool {
    let kind = ex.get(id).and_then(|e| CurveSetKind::of(e.name()));
    kind != Some(CurveSetKind::Set)
        || ex
            .get(id)
            .and_then(|e| refs(id, e.params(), 1).ok())
            .is_some_and(|items| items.iter().all(|i| is_curve(ex, *i) || is_point(ex, *i)))
}

/// The name of the item `id`: of a complex instance, the one its `REPRESENTATION_ITEM` gives.
pub(crate) fn name(ex: &Exchange, id: u64) -> String {
    let e = ex.get(id);
    let p = e.map(|e| {
        e.record("REPRESENTATION_ITEM")
            .unwrap_or_else(|| e.params())
    });
    let name = p.and_then(<[Param]>::first).and_then(Param::as_str);
    name.unwrap_or_default().to_owned()
}

fn is_curve(ex: &Exchange, id: u64) -> bool {
    ex.get(id).is_some_and(|e| CURVES.iter().any(|c| e.has(c)))
}

fn is_point(ex: &Exchange, id: u64) -> bool {
    ex.get(id).is_some_and(|e| e.name() == "CARTESIAN_POINT")
}

/// The letters of a name that count as one curve.
pub(crate) const LETTERS: usize = 256;

/// What a curve of `points` control points counts beside itself: all of them are made anew for
/// each curve that lies on it.
pub(crate) const fn weight(points: usize) -> usize {
    points / 4
}

/// Why something is not made: a fault of its own, or the end of all of them.
enum Fault {
    Of(BuildError),
    /// [`MAX_DEPTH`] is met on the way here: the same curve may be made on another way.
    Deep(BuildError),
    /// [`MAX_CURVES`] is met.
    Full,
}

impl From<BuildError> for Fault {
    fn from(e: BuildError) -> Self {
        Self::Of(e)
    }
}

impl From<P21Error> for Fault {
    fn from(e: P21Error) -> Self {
        Self::Of(BuildError::Malformed(Box::new(e)))
    }
}

type Made<T> = Result<T, Fault>;

/// Makes the sets `sets` of `ex`, each once. One the caller's stop ends is left out whole.
pub(crate) fn make(
    ex: &Exchange,
    sets: &[ImportedCurves],
    cx: &mut Cx<'_>,
) -> (Vec<CurveSet>, Option<ImportWarning>) {
    if sets.is_empty() {
        return (Vec::new(), None);
    }
    let mut work = Work {
        ex,
        styles: curve_styles(ex),
        readers: BTreeMap::new(),
        followed: 0,
        budget: None,
        priced: false,
    };
    let mut out = Vec::with_capacity(sets.len());
    for set in sets {
        match work.set(set, cx) {
            (made, false) => out.push(made),
            (made, true) => {
                out.push(made);
                return (
                    out,
                    Some(ImportWarning::CurvesLeftOut { limit: MAX_CURVES }),
                );
            }
        }
    }
    (out, None)
}

/// What the curves of a context are read by: the bits of its units and of its uncertainty, and
/// whether it is of the plane.
type Key = ([u64; 3], bool);

/// The pieces of each curve and edge made in one context's units.
type Pieces = BTreeMap<u64, Result<Shared, BuildError>>;

/// The pieces of one curve, and what of each the file writes: made once, however often it is used.
#[derive(Clone)]
struct Shared {
    pieces: Arc<[CurvePiece]>,
    written: Arc<[Written]>,
}

impl From<Vec<Drawn>> for Shared {
    fn from(of: Vec<Drawn>) -> Self {
        let (pieces, written): (Vec<_>, Vec<_>) =
            of.into_iter().map(|d| (d.piece, d.written)).unzip();
        Self {
            pieces: pieces.into(),
            written: written.into(),
        }
    }
}

impl Shared {
    fn each(&self) -> impl DoubleEndedIterator<Item = Drawn> {
        let written = self.written.iter().copied();
        let of = self.pieces.iter().cloned().zip(written);
        of.map(|(piece, written)| Drawn { piece, written })
    }
}

/// The reader of one context.
struct Source<'a> {
    ex: &'a Exchange,
    reader: Reader<'a>,
    /// What the reader was given of the locally refined curves; `None` where they are not read.
    locals: Option<Locals>,
    plane: bool,
    /// Whether the lengths of the file are in another unit, so that each is rounded to millimetres.
    scaled: bool,
}

impl<'a> Source<'a> {
    /// That of the curves in space of `context`.
    fn of_space(ex: &'a Exchange, context: &Resolved) -> Self {
        Self {
            ex,
            reader: Reader::new(ex, context.units),
            locals: Some(Locals::default()),
            plane: false,
            scaled: context.units.len != 1.0,
        }
    }

    fn point(&self, id: u64) -> Result<[f64; 3], P21Error> {
        if self.plane {
            self.reader.plane_point(id)
        } else {
            self.reader.point(id)
        }
    }

    /// The curve `id`, and the locally refined one it is made of, which may be moved by no more than
    /// `near`.
    fn curve(
        &mut self,
        id: u64,
        near: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Arc<FileCurve>, Option<Refined>), BuildError> {
        let Some(locals) = &mut self.locals else {
            let read = if self.plane {
                self.reader.plane_curve(id)
            } else {
                self.reader.curve(id)
            };
            return Ok((read?, None));
        };
        let accuracy = Accuracy::new(Length::from_mm(near)).unwrap_or(Accuracy::ZERO);
        let mut rec = Recognize {
            accuracy,
            hull: None,
            budget,
            stop,
        };
        let (read, given) = locals.on_edge(self.ex, &mut self.reader, id, id, &mut rec)?;
        Ok((read, given.curve()))
    }
}

/// Ends what is made once `stop` is set.
fn go_on(stop: &Stop) -> Made<()> {
    stop.check().map_err(|_| BuildError::Cancelled.into())
}

struct Work<'a> {
    ex: &'a Exchange,
    styles: BTreeMap<u64, Style>,
    readers: BTreeMap<Key, (Source<'a>, Pieces)>,
    followed: usize,
    /// What the ends of all the curves are found on. `None`: each on the limit of the settings.
    budget: Option<Budget>,
    /// Whether what is followed is charged to the budget as well.
    priced: bool,
}

/// One thing a set holds.
enum Held {
    /// A curve.
    Curve(u64),
    /// An `EDGE_CURVE` or a `SUBEDGE`.
    Edge(u64),
    /// A `POLY_LOOP`.
    Polygon(u64),
    /// A point: the point or the vertex, and the point.
    Point(u64, u64),
    /// Something that is not read.
    Other(u64, P21Error),
}

impl<'a> Work<'a> {
    /// That of the curves of a build, all on what is left of its `budget`.
    fn on(ex: &'a Exchange, budget: Budget) -> Self {
        Self {
            ex,
            styles: BTreeMap::new(),
            readers: BTreeMap::new(),
            followed: 0,
            budget: Some(budget),
            priced: false,
        }
    }

    /// The error of a build that `fault` ends at the curve `#id`.
    fn ended(&self, id: u64, fault: Fault) -> BuildError {
        match fault {
            Fault::Of(why) | Fault::Deep(why) => why,
            Fault::Full => {
                let limit = Limit::TooManyItems {
                    id,
                    what: Counted::Curves,
                    count: self.followed,
                    limit: MAX_CURVES,
                };
                P21Error::Exhausted(limit).into()
            }
        }
    }

    /// Counts `n` more things followed.
    fn follow(&mut self, n: usize) -> Made<()> {
        self.followed = self.followed.saturating_add(n);
        if self.followed > MAX_CURVES {
            return Err(Fault::Full);
        }
        if let Some(budget) = self.budget.as_mut().filter(|_| self.priced) {
            let units = u64::try_from(n.div_ceil(ENTRIES)).unwrap_or(u64::MAX);
            budget.charge(units).map_err(BuildError::Exhausted)?;
        }
        Ok(())
    }

    /// The references of the list at `index` of `#id`.
    fn list(&mut self, id: u64, name: &'static str, index: usize) -> Made<Vec<u64>> {
        self.list_while(id, name, index, || Ok(()))
    }

    /// [`list`](Self::list), which ends with what `each` gives where that is an error ([`refs_while`]).
    fn list_while(
        &mut self,
        id: u64,
        name: &'static str,
        index: usize,
        each: impl FnMut() -> Made<()>,
    ) -> Made<Vec<u64>> {
        let e = get(self.ex, id)?;
        let p = e.record(name).ok_or_else(|| wrong(e, id, name))?;
        // Before it is read: one that fails at its end is gone through each time it is named.
        let len = p.get(index).and_then(Param::as_list).map_or(0, <[_]>::len);
        self.follow(len)?;
        refs_while(id, p, index, each)
    }

    /// The set `set`, and whether [`MAX_CURVES`] ended it.
    fn set(&mut self, set: &ImportedCurves, cx: &mut Cx<'_>) -> (CurveSet, bool) {
        let mut out = CurveSet {
            entity: set.entity,
            name: set.name.clone(),
            kind: set.kind,
            style: self.styles.get(&set.entity).cloned(),
            curves: Vec::new(),
            points: Vec::new(),
            left_out: Vec::new(),
            notes: Vec::new(),
        };
        if cx.stop.is_set() {
            out.left_out.push((set.entity, BuildError::Cancelled));
            return (out, false);
        }
        let (units, near) = (set.context.units, near(&set.context));
        let key = ([units.len, units.ang, near].map(f64::to_bits), set.plane);
        let (mut reader, mut pieces) = self.readers.remove(&key).unwrap_or_else(|| {
            let source = Source {
                ex: self.ex,
                reader: Reader::new(self.ex, units),
                locals: (!set.plane).then(Locals::default),
                plane: set.plane,
                scaled: units.len != 1.0,
            };
            (source, Pieces::new())
        });
        let mut full = false;
        let mut held = Vec::new();
        match self.held(set, &mut held) {
            Ok(()) => {}
            Err(Fault::Full) => full = true,
            Err(Fault::Of(e) | Fault::Deep(e)) => out.left_out.push((set.entity, e)),
        }
        let mut seen = BTreeSet::new();
        for h in held {
            let id = match h {
                Held::Curve(id)
                | Held::Edge(id)
                | Held::Polygon(id)
                | Held::Point(id, _)
                | Held::Other(id, _) => id,
            };
            if !seen.insert(id) {
                continue;
            }
            let name = name(self.ex, id);
            if let Err(Fault::Full) = self.follow(name.len() / LETTERS) {
                full = true;
                break;
            }
            let style = self.styles.get(&id).or(out.style.as_ref()).cloned();
            let made = match h {
                Held::Other(_, why) => Err(Fault::from(why)),
                Held::Point(_, at) => reader.point(at).map_err(Fault::from).map(|p| {
                    let [x, y, z] = p;
                    out.points.push(FreePoint {
                        entity: id,
                        name,
                        style,
                        point: Point3::new(x, y, z),
                    });
                }),
                _ => self
                    .pieces(id, &mut reader, &mut pieces, near, 0, cx)
                    .map(|of| {
                        out.notes.extend(Refined::notes(id, of.written.iter()));
                        out.curves.push(FreeCurve {
                            entity: id,
                            name,
                            style,
                            pieces: of.pieces,
                        });
                    }),
            };
            match made {
                Ok(()) => {}
                Err(Fault::Of(why) | Fault::Deep(why)) => out.left_out.push((id, why)),
                Err(Fault::Full) => {
                    full = true;
                    break;
                }
            }
        }
        self.readers.insert(key, (reader, pieces));
        if cx.stop.is_set() {
            // Not a part of a set: what was made before the stop would pass for all of it.
            out.curves.clear();
            out.points.clear();
            out.notes.clear();
            out.left_out = vec![(set.entity, BuildError::Cancelled)];
        }
        (out, full)
    }

    /// Lists what `set` holds in `held`.
    fn held(&mut self, set: &ImportedCurves, held: &mut Vec<Held>) -> Made<()> {
        let (id, ex) = (set.entity, self.ex);
        match set.kind {
            CurveSetKind::CurveSet | CurveSetKind::Set => {
                let name = match set.kind {
                    CurveSetKind::Set => "GEOMETRIC_SET",
                    _ => "GEOMETRIC_CURVE_SET",
                };
                for item in self.list(id, name, 1)? {
                    held.push(if is_point(ex, item) {
                        Held::Point(item, item)
                    } else if is_curve(ex, item) {
                        Held::Curve(item)
                    } else {
                        other(ex, item, "a curve or a CARTESIAN_POINT")
                    });
                }
            }
            CurveSetKind::Curve => {
                // It is in no list that counts it.
                self.follow(1)?;
                held.push(Held::Curve(id));
            }
            CurveSetKind::Edges => {
                for edges in self.list(id, "EDGE_BASED_WIREFRAME_MODEL", 1)? {
                    match self.list(edges, "CONNECTED_EDGE_SET", 1) {
                        Ok(edges) => held.extend(edges.into_iter().map(|e| edge(ex, e))),
                        Err(Fault::Of(BuildError::Malformed(e))) => {
                            held.push(Held::Other(edges, *e));
                        }
                        Err(e) => return Err(e),
                    }
                }
            }
            CurveSetKind::Shells => {
                for shell in self.list(id, "SHELL_BASED_WIREFRAME_MODEL", 1)? {
                    match self.shell(shell, held) {
                        Err(Fault::Of(BuildError::Malformed(e))) => {
                            held.push(Held::Other(shell, *e));
                        }
                        done => done?,
                    }
                }
            }
        }
        Ok(())
    }

    /// Lists what a `WIRE_SHELL` or a `VERTEX_SHELL` holds.
    fn shell(&mut self, id: u64, held: &mut Vec<Held>) -> Made<()> {
        let ex = self.ex;
        let e = get(ex, id)?;
        let loops = match e.record("VERTEX_SHELL") {
            Some(p) => vec![reference(id, p, 1)?],
            None => self.list(id, "WIRE_SHELL", 1)?,
        };
        for l in loops {
            let of = get(ex, l)?;
            if of.has("POLY_LOOP") {
                held.push(Held::Polygon(l));
            } else if let Some(p) = of.record("VERTEX_LOOP") {
                let vertex = reference(l, p, 1)?;
                held.push(Held::Point(vertex, vertex_point(ex, vertex)?));
            } else {
                let edges = self.list(l, "EDGE_LOOP", 1)?;
                held.extend(edges.into_iter().map(|e| edge(ex, e)));
            }
        }
        Ok(())
    }

    /// The pieces of the curve, edge or `POLY_LOOP` `id`, made once. One that is too deep here
    /// is tried again elsewhere, and what that follows counts again.
    fn pieces(
        &mut self,
        id: u64,
        reader: &mut Source<'a>,
        made: &mut Pieces,
        near: f64,
        depth: usize,
        cx: &mut Cx<'_>,
    ) -> Made<Shared> {
        if let Some(known) = made.get(&id) {
            return known.clone().map_err(Fault::Of);
        }
        let new = self
            .new_pieces(id, reader, made, near, depth, cx)
            .map(Shared::from);
        match &new {
            Ok(pieces) => {
                made.insert(id, Ok(pieces.clone()));
            }
            Err(Fault::Of(why)) => {
                made.insert(id, Err(why.clone()));
            }
            Err(Fault::Deep(_) | Fault::Full) => {}
        }
        new
    }

    fn new_pieces(
        &mut self,
        id: u64,
        reader: &mut Source<'a>,
        made: &mut Pieces,
        near: f64,
        depth: usize,
        cx: &mut Cx<'_>,
    ) -> Made<Vec<Drawn>> {
        go_on(cx.stop)?;
        let e = get(self.ex, id)?;
        if let Some(name) = COMPOSITE.into_iter().find(|n| e.has(n)) {
            if depth >= MAX_DEPTH {
                let why = wrong(e, id, DEEP);
                return Err(Fault::Deep(BuildError::Malformed(Box::new(why))));
            }
            let mut out = Vec::new();
            for segment in self.list_while(id, name, 1, || go_on(cx.stop))? {
                go_on(cx.stop)?;
                let (same, parent) = parent_of(self.ex, segment)?;
                let parent = self.pieces(parent, reader, made, near, depth + 1, cx)?;
                self.run(&parent, same, &mut out)?;
            }
            return Ok(out);
        }
        let (mut own, stop, scaled) = (cx.budget(), cx.stop, reader.scaled);
        let mut refined = None;
        let pieces = if let Some(p) = e.record("EDGE_CURVE") {
            let curve = reference(id, p, 3)?;
            let up = boolean(id, p, 4)?;
            let ends = [
                self.vertex(reader, id, p, 1)?,
                self.vertex(reader, id, p, 2)?,
            ];
            let (curve, of) = self.curve(reader, curve, near, &mut own, stop)?;
            refined = of;
            bounded::edge(
                &curve,
                ends,
                up,
                &mut self.feet(&mut own, near, scaled, stop),
            )
        } else if let Some(p) = e.record("SUBEDGE") {
            // (name, start, end, parent edge): the part of the parent between two vertices.
            let parent = reference(id, p, 3)?;
            let of = get(self.ex, parent)?;
            let q = of
                .record("EDGE_CURVE")
                .ok_or_else(|| wrong(of, parent, "EDGE_CURVE"))?;
            let curve = reference(parent, q, 3)?;
            let up = boolean(parent, q, 4)?;
            let ends = [
                self.vertex(reader, id, p, 1)?,
                self.vertex(reader, id, p, 2)?,
            ];
            let (curve, of) = self.curve(reader, curve, near, &mut own, stop)?;
            refined = of;
            bounded::edge(
                &curve,
                ends,
                up,
                &mut self.feet(&mut own, near, scaled, stop),
            )
        } else if e.has("POLY_LOOP") {
            let mut points = self
                .list_while(id, "POLY_LOOP", 1, || go_on(cx.stop))?
                .into_iter()
                .map(|p| go_on(cx.stop).and_then(|()| Ok(reader.point(p)?)))
                .collect::<Made<Vec<_>>>()?;
            points.extend(points.first().copied());
            bounded::pieces(
                &FileCurve::Polyline(points),
                &mut self.feet(&mut own, near, scaled, stop),
            )
        } else {
            let (curve, of) = self.curve(reader, id, near, &mut own, stop)?;
            refined = of;
            bounded::pieces(&curve, &mut self.feet(&mut own, near, scaled, stop))
        };
        let mut pieces = pieces.map_err(|why| {
            Fault::Of(if bounded::stopped(&why) {
                BuildError::Cancelled
            } else {
                why.at(id)
            })
        })?;
        if let Some(of) = refined {
            for d in &mut pieces {
                d.written.refined = Some(of);
                // Its points are computed from the file's: they are those only where nothing is rounded.
                d.written.curve &= of.moved == 0.0;
            }
        }
        Ok(pieces)
    }

    /// The curve `id` as the file has it, counted for what drawing it takes.
    fn curve(
        &mut self,
        reader: &mut Source<'a>,
        id: u64,
        near: f64,
        own: &mut Budget,
        stop: &Stop,
    ) -> Made<(Arc<FileCurve>, Option<Refined>)> {
        let budget = self.budget.as_mut().unwrap_or(own);
        let (curve, refined) = reader.curve(id, near, budget, stop)?;
        self.follow(weight(bounded::drawn_with(&curve)))?;
        Ok((curve, refined))
    }

    /// Adds the pieces `of` a curve to `out`, run as they are or, not `up`, the other way, and counts them first.
    fn run(&mut self, of: &Shared, up: bool, out: &mut Vec<Drawn>) -> Made<()> {
        let pieces = &of.pieces;
        self.follow(pieces.len())?;
        if up {
            out.extend(of.each());
        } else {
            // Turning a spline makes it anew.
            self.follow(pieces.iter().map(|p| weight(bounded::made_of(p))).sum())?;
            out.extend(of.each().rev().map(|d| d.turned()));
        }
        Ok(())
    }

    /// What the ends of a curve are found on: all that is left of the budget once the curve is
    /// followed, itself and no copy, so that what is spent is spent however the search ends.
    /// `own` where there is none.
    fn feet<'b>(
        &'b mut self,
        own: &'b mut Budget,
        near: f64,
        scaled: bool,
        stop: &'b Stop,
    ) -> Feet<'b> {
        Feet {
            near,
            scaled,
            budget: self.budget.as_mut().unwrap_or(own),
            stop,
            #[cfg(test)]
            looked_at: 0,
        }
    }

    /// The point of the vertex at `index` of the edge `id`.
    fn vertex(&self, reader: &Source<'a>, id: u64, p: &[Param], index: usize) -> Made<Point3> {
        let at = vertex_point(self.ex, reference(id, p, index)?)?;
        let [x, y, z] = reader.point(at)?;
        Ok(Point3::new(x, y, z))
    }
}

/// The composite curves of ISO 10303-42, whose segments are their second attribute.
const COMPOSITE: [&str; 4] = [
    "COMPOSITE_CURVE",
    "COMPOSITE_CURVE_ON_SURFACE",
    "BOUNDARY_CURVE",
    "OUTER_BOUNDARY_CURVE",
];

/// Their segments: (transition, same sense, parent curve).
const SEGMENTS: [&str; 2] = [
    "COMPOSITE_CURVE_SEGMENT",
    "REPARAMETRISED_COMPOSITE_CURVE_SEGMENT",
];

/// Whether the segment `id` of a composite curve runs as its parent curve, and that (entity id).
fn parent_of(ex: &Exchange, id: u64) -> Result<(bool, u64), P21Error> {
    let s = get(ex, id)?;
    let p = SEGMENTS.into_iter().find_map(|n| s.record(n));
    let p = p.ok_or_else(|| wrong(s, id, "COMPOSITE_CURVE_SEGMENT"))?;
    Ok((boolean(id, p, 1)?, reference(id, p, 2)?))
}

/// How far (mm) an end of a curve read in `context` may be from it.
pub(crate) fn near(context: &Resolved) -> f64 {
    match context.uncertainty {
        Uncertainty::Stated(u) => u.max(NEAR),
        Uncertainty::Absent => NEAR,
    }
}

/// How far (mm) a point of a solid read in `context` may be moved to make it one: as far as the file
/// says its points may be off, though no less than the document's `zone`, and [`NEAR`] where it says
/// nothing. A gap that is wider than the file allows is meant.
pub(crate) fn allowed(context: &Resolved, zone: f64) -> f64 {
    match context.uncertainty {
        Uncertainty::Stated(u) => u.max(zone),
        Uncertainty::Absent => NEAR,
    }
}

/// Whether every composite curve that the curves `ids` are made of is there, and none is made of
/// itself. Each is gone through once. `counted` is asked before each curve is looked at, and with how
/// many segments a composite one has before they are read.
///
/// # Errors
///
/// The first fault, at the record that has it, within those it is reached through:
/// [`EntityCause::Cycle`] for a curve made of itself, and that of `counted`.
pub(crate) fn check(
    ex: &Exchange,
    ids: &[u64],
    counted: &mut dyn FnMut(u64, Option<usize>) -> Result<(), P21Error>,
) -> Result<(), P21Error> {
    fn walk(
        ex: &Exchange,
        id: u64,
        path: &mut Vec<u64>,
        done: &mut BTreeSet<u64>,
        counted: &mut dyn FnMut(u64, Option<usize>) -> Result<(), P21Error>,
    ) -> Result<(), P21Error> {
        counted(id, None)?;
        if path.contains(&id) {
            return Err(P21Error::entity(id, EntityCause::Cycle));
        }
        if done.contains(&id) {
            return Ok(());
        }
        let e = get(ex, id)?;
        if let Some(p) = COMPOSITE.into_iter().find_map(|n| e.record(n)) {
            if path.len() >= MAX_DEPTH {
                return Err(wrong(e, id, DEEP));
            }
            let segments = p.get(1).and_then(Param::as_list).map_or(0, <[_]>::len);
            counted(id, Some(segments))?;
            path.push(id);
            for segment in refs_while(id, p, 1, || counted(id, None))? {
                parent_of(ex, segment)
                    .and_then(|(_, parent)| walk(ex, parent, path, done, counted))
                    .map_err(|e| e.within(id))?;
            }
            path.pop();
        }
        done.insert(id);
        Ok(())
    }
    let (mut path, mut done) = (Vec::new(), BTreeSet::new());
    ids.iter()
        .try_for_each(|&id| walk(ex, id, &mut path, &mut done, counted))
}

/// A curve, an edge or a `POLY_LOOP` that bounds an area.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Bound {
    /// The entity id.
    pub entity: u64,
    /// Whether it is run the way it is written.
    pub up: bool,
}

/// The pieces of `bounds`, one after another, read in the units of `context`: each made as a free
/// curve of a set is, but all on what is left of `budget`. At most [`MAX_CURVES`] in all; what is
/// counted for that is charged to `budget` too where it is `priced`, a unit for [`ENTRIES`].
///
/// # Errors
///
/// The first that is not made, with its reason.
pub(crate) fn pieces(
    ex: &Exchange,
    context: &Resolved,
    bounds: &[Bound],
    priced: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Vec<Drawn>, BuildError> {
    let mut work = Work::on(ex, *budget);
    work.priced = priced;
    let made = bounding(&mut work, context, bounds, cx);
    // What was done is done, whether they are all made or not.
    *budget = work.budget.unwrap_or(*budget);
    made
}

fn bounding(
    work: &mut Work<'_>,
    context: &Resolved,
    bounds: &[Bound],
    cx: &mut Cx<'_>,
) -> Result<Vec<Drawn>, BuildError> {
    let mut source = Source::of_space(work.ex, context);
    let (near, mut made, mut out) = (near(context), Pieces::new(), Vec::new());
    for &Bound { entity: id, up } in bounds {
        let done = work
            .follow(1)
            .and_then(|()| work.pieces(id, &mut source, &mut made, near, 0, cx))
            .and_then(|of| work.run(&of, up, &mut out));
        done.map_err(|fault| work.ended(id, fault))?;
    }
    Ok(out)
}

/// The ranges of `piece` between each two of its knots, where a region's segments end: a polyline is a
/// piece of many lines, and can come back to one point as often as those do. None is made before it is
/// asked for: many pieces may be of one long polyline.
pub(crate) fn between_knots(piece: &CurvePiece) -> impl Iterator<Item = Extent1d> + '_ {
    let (start, end) = (piece.range.min(), piece.range.max());
    let knots = match &piece.curve {
        Curve::Nurbs(n) => Some(n.knot_vector().breakpoints_from(start)),
        _ => None,
    };
    let inner = knots.into_iter().flatten().map(|(u, _)| u);
    let inner = inner.skip_while(move |&u| u <= start);
    let mut from = start;
    let ends = inner.take_while(move |&u| u < end).chain([end]);
    ends.filter_map(move |to| Extent1d::new(std::mem::replace(&mut from, to), to))
}

/// The most loops that pieces with those `ends` can make, in whatever order they stand and whichever
/// way each runs, where ends within `zone` (mm) of one another meet: how many of them close one with
/// those before. Loops that share no piece are no more than that, those through one point too.
///
/// Ends a few zones apart may be told to meet, which gives no fewer loops.
///
/// # Errors
///
/// [`BuildError::Cancelled`] where `stop` is set.
pub(crate) fn loops(
    ends: impl Iterator<Item = [Point3; 2]>,
    zone: f64,
    stop: &Stop,
) -> Result<usize, BuildError> {
    /// The first cell that is joined with `at`.
    fn first(joined: &mut [usize], mut at: usize) -> usize {
        while let Some(&next) = joined.get(at)
            && next != at
        {
            let after = joined.get(next).copied().unwrap_or(next);
            if let Some(cell) = joined.get_mut(at) {
                *cell = after;
            }
            at = next;
        }
        at
    }
    /// Joins the cells `a` and `b`: whether they were apart.
    fn join(joined: &mut [usize], a: usize, b: usize) -> bool {
        let (a, b) = (first(joined, a), first(joined, b));
        if let Some(cell) = joined.get_mut(a.max(b)) {
            *cell = a.min(b);
        }
        a != b
    }
    // Space in cells of a few zones. An end is in one, and joins that with those less than a zone
    // from it: the cell of any end it meets is among them.
    let size = 4.0 * zone;
    // Without the sign of zero.
    let cell = |c: f64| ((c / size).floor() + 0.0).to_bits();
    let mut cells: HashMap<[u64; 3], usize, FixedState> = HashMap::with_hasher(FixedState);
    let mut joined = Vec::new();
    let mut place = |p: Point3, joined: &mut Vec<usize>| {
        let mut at = |c: [u64; 3]| {
            let new = joined.len();
            let at = *cells.entry(c).or_insert(new);
            if at == new {
                joined.push(new);
            }
            at
        };
        let own = at([p.x, p.y, p.z].map(cell));
        let near = [p.x, p.y, p.z].map(|c| [cell(c - zone), cell(c + zone)]);
        let [x, y, z] = near;
        let mut others = BTreeSet::new();
        for x in x {
            for y in y {
                others.extend(z.map(|z| at([x, y, z])));
            }
        }
        for other in others {
            join(joined, own, other);
        }
        own
    };
    let mut placed = Vec::new();
    for ends in ends {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        placed.push(ends.map(|end| place(end, &mut joined)));
    }
    let closes = placed.iter().filter(|[a, b]| !join(&mut joined, *a, *b));
    Ok(closes.count())
}

/// The point (entity id) of a `VERTEX_POINT`.
fn vertex_point(ex: &Exchange, id: u64) -> Result<u64, P21Error> {
    let e = get(ex, id)?;
    let p = e
        .record("VERTEX_POINT")
        .ok_or_else(|| wrong(e, id, "VERTEX_POINT"))?;
    reference(id, p, 1)
}

/// An edge of a wireframe, an `ORIENTED_EDGE` as the edge it turns.
fn edge(ex: &Exchange, id: u64) -> Held {
    let turned = ex.get(id).and_then(|e| {
        e.record("ORIENTED_EDGE")
            .or_else(|| e.record("SEAM_EDGE"))
            .and_then(|p| p.get(3)?.as_ref_id())
    });
    let id = turned.unwrap_or(id);
    let is = |e: &scx_p21::Instance| e.has("EDGE_CURVE") || e.has("SUBEDGE");
    if ex.get(id).is_some_and(is) {
        Held::Edge(id)
    } else {
        other(ex, id, "an edge with a curve")
    }
}

/// Something that is not `expected`.
fn other(ex: &Exchange, id: u64, expected: &'static str) -> Held {
    Held::Other(
        id,
        get(ex, id).map_or_else(|e| e, |e| wrong(e, id, expected)),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::skeleton::REFS_AT_ONCE;

    /// The build goes through a list of segments again to make them, a part at a time: what ends it part
    /// way is said, and not what is wrong with the last entry.
    #[test]
    fn a_list_ends_part_way() {
        let list = vec!["#2"; 10 * REFS_AT_ONCE].join(",");
        let text = format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');
FILE_NAME('','2026-01-01T00:00:00',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;\nDATA;\n#1=COMPOSITE_CURVE('',({list},$),.F.);\n#2=DIRECTION('',(0.,0.,1.));
ENDSEC;\nEND-ISO-10303-21;\n"
        );
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let read = |at: usize| {
            let (styles, readers, budget) = (BTreeMap::new(), BTreeMap::new(), None);
            let mut work = Work {
                ex: &ex,
                styles,
                readers,
                followed: 0,
                budget,
                priced: false,
            };
            let mut asked = 0;
            let made = work.list_while(1, "COMPOSITE_CURVE", 1, || {
                asked += 1;
                if asked > at {
                    return Err(BuildError::Cancelled.into());
                }
                Ok(())
            });
            let Err(Fault::Of(why)) = made else {
                panic!("the last entry is none");
            };
            (why, asked)
        };
        let (why, asked) = read(usize::MAX);
        assert!(matches!(why, BuildError::Malformed(_)), "{why:?}");
        assert_eq!(asked, 11);
        for at in [0, 5, 10] {
            assert_eq!(read(at), (BuildError::Cancelled, at + 1));
        }
    }

    /// The ends of a curve are found on what is left once it is followed, not on what was there
    /// before: with nothing left the first search ends at its first unit.
    #[test]
    fn the_ends_are_found_on_what_following_left() {
        // Followed for a quarter of its points, 64 for a unit.
        const N: usize = 25_600;
        const FOLLOWED: u64 = 100;
        let points: Vec<String> = (0..N)
            .map(|i| format!("#{}=CARTESIAN_POINT('',({i}.,{}.,0.));\n", 100 + i, i % 7))
            .collect();
        let list: Vec<String> = (0..N).map(|i| format!("#{}", 100 + i)).collect();
        let inner: Vec<String> = (0..=N - 3).map(|i| format!("{i}.")).collect();
        let mut times = vec!["1"; N - 2];
        (times[0], times[N - 3]) = ("4", "4");
        let last = 100 + N - 1;
        let text = format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');
FILE_NAME('','2026-01-01T00:00:00',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;\nDATA;\n#1=B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.);
#2=VERTEX_POINT('',#100);\n#3=VERTEX_POINT('',#{last});\n#4=EDGE_CURVE('',#2,#3,#1,.T.);
#5=SUBEDGE('',#2,#3,#4);\n#6=TRIMMED_CURVE('',#1,(#100),(#{last}),.T.,.CARTESIAN.);\n{}ENDSEC;
END-ISO-10303-21;\n",
            list.join(","),
            times.join(","),
            inner.join(","),
            points.concat(),
        );
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let units = scx_p21::units::Units::default();
        let context = crate::units::resolve(&ex, None, Some(units)).unwrap();
        let doc = scx_brep::Document::default();
        for id in [4, 5, 6] {
            let made = |priced: bool, limit: u64| {
                let mut work = Work::on(&ex, Budget::new(limit));
                work.priced = priced;
                let mut source = Source::of_space(&ex, &context);
                let mut own = scx_brep::op::PlainCx::new();
                let (cx, near) = (&mut own.cx(&doc), near(&context));
                let made = work.pieces(id, &mut source, &mut Pieces::new(), near, 0, cx);
                let spent = matches!(made, Err(Fault::Of(BuildError::Exhausted(_))));
                (made.is_ok(), spent, work.budget.unwrap().used())
            };
            let (done, _, ends) = made(false, u64::MAX);
            assert!(done && ends > 10, "#{id}: {ends}");
            assert_eq!(made(true, u64::MAX), (true, false, FOLLOWED + ends));
            assert_eq!(made(true, FOLLOWED + ends), (true, false, FOLLOWED + ends));
            for left in [0, 1, 5, ends - 1] {
                let (done, _, alone) = made(false, left);
                assert!(
                    !done && alone > left && alone <= ends,
                    "#{id} on {left}: {alone}"
                );
                let (done, _, used) = made(true, FOLLOWED + left);
                assert_eq!((done, used), (false, FOLLOWED + alone), "#{id} on {left}");
            }
            let (_, spent, used) = made(true, FOLLOWED - 1);
            assert!(spent, "#{id}");
            assert_eq!(used, FOLLOWED);
        }
    }
}
