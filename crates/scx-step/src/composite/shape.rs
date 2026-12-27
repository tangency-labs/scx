// Written for solidcorex. Apache-2.0.
//! The shapes of plies, cores and laminate tables (the practice's sections 3.1.1 and 3.1.2.3
//! to 3.1.2.6), each with its geometry as the file gives it.

#[cfg(test)]
mod tests;

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_p21::error::EntityCause;
use scx_p21::exchange::{Exchange, Instance, Param};
use scx_p21::part42::geom::{Curve, P3, Placement, Surface};
use scx_p21::part42::read::Reader;
use scx_p21::product::body_kind;
use scx_p21::units::Units;
use scx_p21::{DataSection, P21Error};

use super::graph::{LONG, aspect as aspect_of, items, plain, representation, text};
use super::orientation::item_name;
use super::unit::{NoValue, angle, length, sizes};
use super::{Unread, UnreadKind};
use crate::skeleton::{self, wrong};
use crate::solids;
use crate::units::{self, Resolved};
use crate::{ImportedBody, ReadOptions};

/// How deep composite curves are followed through the composite curves they are joined from.
const MAX_JOINED: usize = 16;

/// What a shape shows, by the name of its `SHAPE_ASPECT`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum ShapeKind {
    /// The ply as laid (`laid ply shape`).
    Laid,
    /// The ply cut flat (`flat pattern ply shape`).
    FlatPattern,
    /// The ply projected on a surface (`... projected surface ply shape`).
    OnSurface,
    /// The ply projected on a plane (`... projected view ply shape`).
    OnView,
    /// The surface a ply lies on (`basis surface`, `face surface`).
    BasisSurface,
    /// A ply's outer edge (`outer edge`, `outer bound`, `defining boundary`).
    OuterEdge,
    /// A ply's holes (`cutouts`, `inner bounds`).
    Cutouts,
    /// The surface a table's first layer lies on (`base surface`).
    BaseSurface,
    /// The surface over a table's last layer (`resulting surface`).
    ResultingSurface,
    /// Any other: [`Shape::name`] has its name. A whole shape with no aspect is one.
    Other,
}

/// One shape of a ply, a core or a table.
#[derive(Clone, Debug, PartialEq)]
pub struct Shape {
    /// The `SHAPE_ASPECT` (entity id); `None` for the whole shape of the product definition.
    pub aspect: Option<u64>,
    /// The aspect's name, or the representation's where there is no aspect.
    pub name: String,
    /// The aspect's description: of a surface ply shape, which surface it is on.
    pub description: String,
    /// What the name says it is.
    pub kind: ShapeKind,
    /// The name says it is a manufacturing shape, not the nominal one.
    pub manufacturing: bool,
    /// Its representation (entity id).
    pub representation: u64,
    /// Every representation its items are from: its own, then those related to it.
    pub representations: Vec<u64>,
    /// Its solids and sheets, planned as [`read`](crate::read) plans a part's: build them with
    /// [`build_body`](crate::build_body). They are [`ImportedBody::UNNUMBERED`]; the import has
    /// the same ones, with their numbers, in [`Imported::layers`](crate::Imported::layers).
    pub bodies: Vec<Arc<ImportedBody>>,
    /// Its surfaces outside those bodies, each with its entity id.
    pub surfaces: Vec<(u64, Arc<Surface>)>,
    /// Its curves outside those bodies.
    pub curves: Vec<Arc<Outline>>,
    /// Its points (mm).
    pub points: Vec<P3>,
    /// Its placements (mm): the frame of a flat pattern among them.
    pub placements: Vec<Placement>,
    /// Its directions, as written.
    pub directions: Vec<P3>,
    /// The length it states (mm): the offset of a surface ply shape, the height of a core's
    /// bevelled sheet. `None` also where it states several that differ
    /// ([`UnreadKind::Length`]).
    pub length: Option<f64>,
    /// The angle it states (radians): the bevel of a core's sheet. Of several that differ,
    /// none ([`UnreadKind::Angle`]).
    pub angle: Option<f64>,
    /// Every body it lists is in [`bodies`](Self::bodies): none was one that does not read, and
    /// no limit ended the list.
    pub whole: bool,
    /// It states a length that is none, or several that differ, which [`length`](Self::length)
    /// cannot tell from none.
    pub(super) length_rejected: bool,
}

/// The surface a table's first layer lies on.
#[derive(Clone, Debug, PartialEq)]
pub struct BaseSurface {
    /// The surface (entity id).
    pub entity: u64,
    /// The surface.
    pub surface: Arc<Surface>,
    /// The side the material is on, as a direction in the part (as written, not normalised).
    pub side: Option<P3>,
}

/// A curve, or a composite curve as the curves it is joined from.
#[derive(Clone, Debug, PartialEq)]
pub struct Outline {
    /// The curve (entity id).
    pub entity: u64,
    /// Its segments, in order; one for a curve that is not a composite.
    pub segments: Vec<Segment>,
}

/// One curve of an [`Outline`].
#[derive(Clone, Debug, PartialEq)]
pub struct Segment {
    /// The curve, in millimetres.
    pub curve: Arc<Curve>,
    /// Whether the outline runs along it in its own sense.
    pub same_sense: bool,
}

type Context = Option<u64>;
/// The sizes of the units of a context, a key.
type Sizes = [u64; 2];

fn sizes_of(units: Units) -> Sizes {
    [units.len, units.ang].map(f64::to_bits)
}

/// The most long text (bytes, of names over [`LONG`]) that is copied in one read: any number of
/// shapes, angles and plies can have one name.
const MAX_TEXT: usize = 100_000_000;
type Result<T> = core::result::Result<T, P21Error>;

/// Reads geometry in the units of each representation's context, each entity once.
pub(super) struct Geometry<'a> {
    ex: &'a Exchange,
    /// The file's geometry with every complex instance as the simple one ([`normalised`]).
    normal: &'a Exchange,
    opts: &'a ReadOptions,
    /// Only what is taken is asked for ([`super::read::taken`]): no geometry is read.
    pub dry: bool,
    /// How many segments of composite curves within others may still be followed.
    joined: Links,
    /// What a shape or curve stands on is read in the units of each context that lists it. The
    /// first time is the file's own size; `again` is what may still be read in a further one.
    met: BTreeSet<u64>,
    met_in: BTreeSet<(Context, u64)>,
    again: Links,
    /// How many bodies shapes may still list beside one for each item: a surface model can be
    /// many, and many shapes can list it.
    pieces: Links,
    /// The shells that a plan of a body has.
    planned: BTreeSet<u64>,
    /// What each entity met refers to, and how much it holds ([`refer`]).
    refers: BTreeMap<u64, (usize, Vec<u64>)>,
    contexts: BTreeMap<Context, Option<Resolved>>,
    /// One for each size of the units, so that a surface read in contexts of one size is one.
    readers: BTreeMap<Sizes, Reader<'a>>,
    /// How much long text may still be copied, and what lost a name to that.
    text: Links,
    pub unnamed: BTreeSet<u64>,
    outlines: BTreeMap<(Context, u64), Result<Arc<Outline>>>,
    bodies: BTreeMap<(Context, u64), Result<Vec<Arc<ImportedBody>>>>,
}

impl<'a> Geometry<'a> {
    /// As [`new`](Self::new), but no geometry is read ([`Self::dry`]).
    pub fn dry(ex: &'a Exchange, normal: &'a Exchange, opts: &'a ReadOptions) -> Self {
        Self {
            dry: true,
            ..Self::new(ex, normal, opts)
        }
    }

    pub fn new(ex: &'a Exchange, normal: &'a Exchange, opts: &'a ReadOptions) -> Self {
        Self {
            ex,
            normal,
            opts,
            dry: false,
            joined: Links(super::MAX_LINKS),
            met: BTreeSet::new(),
            met_in: BTreeSet::new(),
            again: Links(super::MAX_LINKS),
            pieces: Links(super::MAX_LINKS),
            planned: BTreeSet::new(),
            refers: BTreeMap::new(),
            contexts: BTreeMap::new(),
            readers: BTreeMap::new(),
            text: Links(MAX_TEXT),
            unnamed: BTreeSet::new(),
            outlines: BTreeMap::new(),
            bodies: BTreeMap::new(),
        }
    }

    /// The reader in `context`'s units, or the fault of a context that does not say them.
    fn reader(&mut self, context: Context) -> Result<&mut Reader<'a>> {
        let (ex, normal) = (self.ex, self.normal);
        let Some(units) = self.resolved(context).map(|r| r.units) else {
            let id = context.unwrap_or_default();
            return Err(match ex.get(id) {
                Some(e) => wrong(e, id, "a context with a length and a plane angle unit"),
                None => skeleton::fail(id, EntityCause::Missing),
            });
        };
        let readers = self.readers.entry(sizes_of(units));
        Ok(readers.or_insert_with(|| Reader::new(normal, units)))
    }

    /// `text` for the name of what entity `#id` is read as: empty, and `#id` one of
    /// [`Self::unnamed`], where more long text than [`MAX_TEXT`] would be copied.
    pub fn copied(&mut self, id: u64, text: &str) -> String {
        if self.dry {
            return String::new();
        }
        if text.len() > LONG && !self.text.take(text.len()) {
            self.unnamed.insert(id);
            return String::new();
        }
        text.to_owned()
    }

    fn resolved(&mut self, context: Context) -> Option<Resolved> {
        let (ex, assume) = (self.ex, self.opts.assume_units);
        let of = self.contexts.entry(context);
        *of.or_insert_with(|| resolved(ex, context, assume))
    }

    /// Takes from the limit what `#id` stands on that is read in another context already, or is
    /// the fault that it does not reach. A context without units is refused before.
    fn charge(&mut self, context: Context, id: u64) -> Result<()> {
        self.reader(context)?;
        let mut here = Vec::new();
        let mut next = vec![id];
        while let Some(at) = next.pop() {
            if !self.met_in.insert((context, at)) {
                continue;
            }
            here.push(at);
            let Some(e) = self.ex.get(at) else { continue };
            let (size, to) = self.refers.entry(at).or_insert_with(|| {
                let mut to = Vec::new();
                (refer(e, &mut to), to)
            });
            if self.met.insert(at) || self.again.take(*size) {
                next.extend_from_slice(to);
            } else {
                // It is not read here, so it is asked for again.
                for at in here {
                    self.met_in.remove(&(context, at));
                }
                return Err(too_many(id, super::MAX_LINKS));
            }
        }
        Ok(())
    }

    fn get(&self, id: u64) -> Result<&'a Instance> {
        skeleton::get(self.ex, id)
    }

    /// The representation `#id` and its attributes.
    fn representation(&self, id: u64) -> Result<(&'a Instance, &'a [Param])> {
        let e = self.get(id)?;
        let p = representation(e).ok_or_else(|| wrong(e, id, "a representation"))?;
        Ok((e, p))
    }

    pub fn placement(&mut self, context: Context, id: u64) -> Result<Placement> {
        self.reader(context)?.placement(id)
    }

    fn surface(&mut self, context: Context, id: u64) -> Result<Arc<Surface>> {
        self.charge(context, id)?;
        self.reader(context)?.surface(id)
    }

    pub fn outline(&mut self, context: Context, id: u64) -> Result<Arc<Outline>> {
        if let Some(o) = self.outlines.get(&(context, id)) {
            return o.clone();
        }
        let o = self
            .charge(context, id)
            .and_then(|()| self.read_outline(context, id))
            .map(Arc::new);
        self.outlines.insert((context, id), o.clone());
        o
    }

    fn read_outline(&mut self, context: Context, id: u64) -> Result<Outline> {
        let mut segments = Vec::new();
        self.join(context, id, true, 0, &mut segments)?;
        Ok(Outline {
            entity: id,
            segments,
        })
    }

    /// Adds the curves `#id` is joined from to `to`, or itself where it is no composite curve:
    /// backwards, each against its sense, where not `forward`.
    fn join(
        &mut self,
        context: Context,
        id: u64,
        forward: bool,
        depth: usize,
        to: &mut Vec<Segment>,
    ) -> Result<()> {
        let e = self.get(id)?;
        let Some(p) = COMPOSITES.iter().find_map(|n| e.record(n)) else {
            to.push(Segment {
                curve: self.reader(context)?.curve(id)?,
                same_sense: forward,
            });
            return Ok(());
        };
        if depth >= MAX_JOINED {
            return Err(too_many(id, MAX_JOINED));
        }
        if depth > 0 && self.joined.0 == 0 {
            return Err(too_many(id, super::MAX_LINKS));
        }
        let index = usize::from(!e.is_complex());
        let expected = "a list of entity references";
        let bad = || skeleton::fail(id, EntityCause::BadParam { index, expected });
        // Not copied: many wrappers can share one long list.
        let listed = p.get(index).and_then(Param::as_list).ok_or_else(bad)?;
        for i in 0..listed.len() {
            // The segments of the file once are its own size; those met again are not.
            if depth > 0 && !self.joined.one() {
                return Err(too_many(id, super::MAX_LINKS));
            }
            let at = if forward { i } else { listed.len() - 1 - i };
            let s = listed.get(at).and_then(Param::as_ref_id).ok_or_else(bad)?;
            let e = self.get(s)?;
            let p = e
                .record("COMPOSITE_CURVE_SEGMENT")
                .or_else(|| e.record("REPARAMETRISED_COMPOSITE_CURVE_SEGMENT"))
                .ok_or_else(|| wrong(e, s, "COMPOSITE_CURVE_SEGMENT"))?;
            let sense = skeleton::boolean(s, p, 1)? == forward;
            self.join(context, skeleton::reference(s, p, 2)?, sense, depth + 1, to)?;
        }
        Ok(())
    }

    fn body(&mut self, rep: u64, context: Context, id: u64) -> Result<Vec<Arc<ImportedBody>>> {
        if !self.bodies.contains_key(&(context, id)) {
            let b = self
                .charge(context, id)
                .and_then(|()| self.read_body(rep, context, id));
            self.bodies.insert((context, id), b);
        }
        match self.bodies.get(&(context, id)) {
            Some(Ok(b)) if !self.pieces.take(b.len().saturating_sub(1)) => {
                Err(too_many(id, super::MAX_LINKS))
            }
            Some(b) => b.clone(),
            None => Ok(Vec::new()),
        }
    }

    /// Takes from the limit the faces of each shell body `e` (`#id`) lists that a plan has
    /// already: a plan has all the faces of its shells, however many bodies share them. The
    /// first plan of a shell is the file's own size.
    fn charge_plan(&mut self, id: u64, e: &Instance) -> Result<()> {
        let ex = self.ex;
        let listed = e.params().iter().skip(1).flat_map(|p| match p {
            Param::List(l) => l.as_slice(),
            p => core::slice::from_ref(p),
        });
        for shell in listed.filter_map(Param::as_ref_id) {
            let inner = |e: &Instance| {
                let turned = ["ORIENTED_CLOSED_SHELL", "ORIENTED_OPEN_SHELL"];
                turned.iter().find_map(|n| e.record(n)?.get(2)?.as_ref_id())
            };
            let shell = ex.get(shell).and_then(inner).unwrap_or(shell);
            let faces = ex.get(shell).and_then(|e| {
                let p = e.record("CLOSED_SHELL").or_else(|| e.record("OPEN_SHELL"));
                p?.get(1)?.as_list()
            });
            let size = faces.map_or(0, <[Param]>::len) + 1;
            if !self.planned.insert(shell) && !self.again.take(size) {
                return Err(too_many(id, super::MAX_LINKS));
            }
        }
        Ok(())
    }

    fn read_body(&mut self, rep: u64, context: Context, id: u64) -> Result<Vec<Arc<ImportedBody>>> {
        let e = self.get(id)?;
        let kind = body_kind(e.name()).ok_or_else(|| wrong(e, id, "a body"))?;
        self.reader(context)?;
        let resolved = self
            .resolved(context)
            .ok_or_else(|| wrong(e, id, "a body with units"))?;
        self.charge_plan(id, e)?;
        let plan = if kind.is_constructed() {
            solids::plan(self.ex, id, &resolved)?
        } else {
            skeleton::body(self.ex, id, kind, self.opts.closed_models)?
        };
        let name = text(e.params(), 0);
        let pieces = skeleton::pieces(plan);
        let proved_to = self.opts.proved_to;
        let mut out = Vec::with_capacity(pieces.len());
        for (kind, shells) in pieces {
            out.push(Arc::new(ImportedBody {
                entity: id,
                number: ImportedBody::UNNUMBERED,
                name: self.copied(id, name),
                kind,
                representation: Some(rep),
                context: resolved,
                shells,
                proved_to,
            }));
        }
        Ok(out)
    }

    /// The shape representation `rep` gives, of the aspect `aspect`, with the items of `more`
    /// (representations of the same shape). Every item is counted against `links`; past it the
    /// shape ends there, and `unread` says so of its representation.
    pub fn shape(
        &mut self,
        aspect: Option<u64>,
        rep: u64,
        more: &[u64],
        links: &mut Links,
        unread: &mut Unsaid,
    ) -> Option<Shape> {
        let p = match self.representation(rep) {
            Ok((_, p)) => p,
            Err(why) => {
                unread.say(rep, UnreadKind::of(why));
                return None;
            }
        };
        let of = aspect.and_then(|a| aspect_of(self.ex, self.ex.get(a)?));
        let name = of.map_or_else(|| text(p, 0), |a| text(a, 0));
        let (kind, manufacturing) = if of.is_some() {
            shape_kind(name)
        } else {
            (ShapeKind::Other, false)
        };
        let about = of.map_or("", |a| text(a, 1));
        let mut shape = Shape {
            aspect,
            name: self.copied(rep, name),
            description: self.copied(rep, about),
            kind,
            manufacturing,
            representation: rep,
            representations: core::iter::once(rep).chain(more.iter().copied()).collect(),
            bodies: Vec::new(),
            surfaces: Vec::new(),
            curves: Vec::new(),
            points: Vec::new(),
            placements: Vec::new(),
            directions: Vec::new(),
            length: None,
            angle: None,
            whole: true,
            length_rejected: false,
        };
        let mut stated = Measures::default();
        if self.items(rep, more, &mut shape, &mut stated, links, unread) {
            shape.length = Measures::one(&stated.lengths, rep, UnreadKind::Length, unread);
            shape.angle = Measures::one(&stated.angles, rep, UnreadKind::Angle, unread);
            shape.length_rejected = shape.length.is_none() && !stated.lengths.is_empty();
        } else {
            shape.whole = false;
            shape.length_rejected = true;
        }
        Some(shape)
    }

    /// Adds the items of `rep` and `more` to `shape`, their measures to `stated`; false where
    /// the limit ends them.
    fn items(
        &mut self,
        rep: u64,
        more: &[u64],
        shape: &mut Shape,
        stated: &mut Measures,
        links: &mut Links,
        unread: &mut Unsaid,
    ) -> bool {
        for &rep in core::iter::once(&rep).chain(more) {
            let (e, p) = match self.representation(rep) {
                Ok(of) => {
                    unread.takes(rep);
                    of
                }
                Err(why) => {
                    unread.say(rep, UnreadKind::of(why));
                    shape.whole = false;
                    continue;
                }
            };
            let context = p.get(2).and_then(Param::as_ref_id);
            let mut met = BTreeSet::new();
            for item in items(e) {
                if !links.one() {
                    unread.say(rep, UnreadKind::TooMany);
                    return false;
                }
                if !met.insert(item) {
                    continue;
                }
                let set = self.ex.get(item).and_then(|e| {
                    e.record("GEOMETRIC_SET")
                        .or_else(|| e.record("GEOMETRIC_CURVE_SET"))
                        .filter(|p| !p.is_empty())
                        .and_then(|p| p.last()?.as_list())
                });
                let Some(set) = set else {
                    self.item(rep, context, item, (shape, stated), unread);
                    continue;
                };
                unread.takes(item);
                for element in set.iter().filter_map(Param::as_ref_id) {
                    if !links.one() {
                        unread.say(rep, UnreadKind::TooMany);
                        return false;
                    }
                    self.item(rep, context, element, (shape, stated), unread);
                }
            }
        }
        true
    }

    fn item(
        &mut self,
        rep: u64,
        context: Context,
        id: u64,
        to: (&mut Shape, &mut Measures),
        unread: &mut Unsaid,
    ) {
        let (shape, stated) = to;
        if let Err(what) = self.add(rep, context, id, (shape, stated)) {
            // What is none of these may be a body, or hold one.
            let none = |e: &Instance| {
                is_geometry(e)
                    || e.has("MEASURE_REPRESENTATION_ITEM")
                    || e.has("DESCRIPTIVE_REPRESENTATION_ITEM")
            };
            shape.whole &= self.ex.get(id).is_some_and(none);
            unread.say(id, what);
        } else {
            unread.takes(id);
        }
    }

    /// Adds item `#id` to `to`, or says why not.
    fn add(
        &mut self,
        rep: u64,
        context: Context,
        id: u64,
        (to, stated): (&mut Shape, &mut Measures),
    ) -> core::result::Result<(), UnreadKind> {
        let bad = UnreadKind::of;
        let e = self.get(id).map_err(bad)?;
        if self.dry && (body_kind(e.name()).is_some() || is_geometry(e)) {
            return Ok(());
        }
        // What two representations of one shape list in units of one size is one item of it.
        let units = if self.dry {
            None
        } else {
            self.resolved(context).map(|r| sizes_of(r.units))
        };
        if !stated.met.insert((units, id)) {
            return Ok(());
        }
        if body_kind(e.name()).is_some() {
            to.bodies.extend(self.body(rep, context, id).map_err(bad)?);
        } else if e.has("AXIS2_PLACEMENT_3D") {
            to.placements
                .push(self.placement(context, id).map_err(bad)?);
        } else if e.has("CARTESIAN_POINT") {
            to.points.push(
                self.reader(context)
                    .and_then(|r| r.point(id))
                    .map_err(bad)?,
            );
        } else if e.has("DIRECTION") {
            to.directions.push(
                self.reader(context)
                    .and_then(|r| r.direction(id))
                    .map_err(bad)?,
            );
        } else if is_surface(e) {
            to.surfaces
                .push((id, self.surface(context, id).map_err(bad)?));
        } else if is_curve(e) {
            // Also one that carries a measure: the offset of the basis it is too.
            to.curves.push(self.outline(context, id).map_err(bad)?);
        } else if e.has("MEASURE_REPRESENTATION_ITEM") {
            let (length, angle) = (length(self.ex, e), angle(self.ex, e));
            let none = matches!(length, Some(Err(_))) || matches!(angle, Some(Err(_)));
            stated.lengths.extend(length);
            stated.angles.extend(angle);
            if none {
                return Err(UnreadKind::Unit);
            }
        } else {
            return Err(UnreadKind::Item(e.name().to_owned()));
        }
        Ok(())
    }
}

/// The measures a shape states, and the items met, each with the sizes of its units.
#[derive(Default)]
struct Measures {
    met: BTreeSet<(Option<Sizes>, u64)>,
    lengths: Vec<core::result::Result<f64, NoValue>>,
    angles: Vec<core::result::Result<f64, NoValue>>,
}

impl Measures {
    /// The one value of `all`, those of representation `rep`: none where one has none, which is
    /// said already, or where they differ, which `what` says.
    fn one(
        all: &[core::result::Result<f64, NoValue>],
        rep: u64,
        what: UnreadKind,
        unread: &mut Unsaid,
    ) -> Option<f64> {
        let first = all.first()?.ok()?;
        if all.contains(&Err(NoValue)) {
            return None;
        }
        if all.iter().any(|v| *v != Ok(first)) {
            unread.say(rep, what);
            return None;
        }
        Some(first)
    }
}

/// The units and uncertainty of `context`, in the sizes its units state. [`units::resolve`]
/// takes a unit of no stated size for its base and one whose factor it does not read for
/// missing, which the caller's assumption then fills: here the first is no unit, and the second
/// is the file's own.
fn resolved(ex: &Exchange, context: Context, assume: Option<Units>) -> Option<Resolved> {
    let [length, angle] = match context {
        Some(c) => sizes(ex, c).ok()?,
        None => [None; 2],
    };
    let own = Units {
        len: length.or_else(|| assume.map(|a| a.len)).unwrap_or(f64::NAN),
        ang: angle.or_else(|| assume.map(|a| a.ang)).unwrap_or(f64::NAN),
    };
    if !units::assumable(own) {
        return None;
    }
    let mut r = units::resolve(ex, context, Some(own)).ok()?;
    r.units = own;
    r.assumed.length = length.is_none();
    r.assumed.angle = angle.is_none();
    Some(r)
}

/// How many links one read may still follow ([`super::MAX_LINKS`]).
pub(super) struct Links(pub usize);

impl Links {
    /// Takes one; false where none is left.
    pub fn one(&mut self) -> bool {
        self.take(1)
    }

    /// Takes `n`; false where fewer are left, and then none are.
    pub fn take(&mut self, n: usize) -> bool {
        let left = self.0 >= n;
        self.0 = self.0.saturating_sub(n);
        left
    }
}

/// What was not read, each entity said once for each kind.
#[derive(Default)]
pub(super) struct Unsaid {
    pub unread: Vec<Unread>,
    said: BTreeSet<(u64, &'static str)>,
    /// What was taken or said (entity ids); `None` where nobody asks.
    pub taken: Option<BTreeSet<u64>>,
    /// The values that are in the result, where it is asked for.
    pub consumed: BTreeSet<Consumed>,
}

/// A value of the result, as the file states it: the property (entity id), its representation and
/// the item of that. A property is of one ply or shape; a representation and an item may be of
/// many properties, of a part too.
pub(crate) type Consumed = (u64, u64, u64);

impl Unsaid {
    /// Nothing yet; what is taken is kept where it is `asked` for.
    pub fn new(asked: bool) -> Self {
        Self {
            taken: asked.then(BTreeSet::new),
            ..Self::default()
        }
    }

    pub fn takes(&mut self, entity: u64) {
        if let Some(taken) = &mut self.taken {
            taken.insert(entity);
        }
    }

    /// The value `of` is in the result.
    pub fn consumes(&mut self, of: Consumed) {
        if self.taken.is_some() {
            self.consumed.insert(of);
        }
    }

    pub fn say(&mut self, entity: u64, what: UnreadKind) {
        self.takes(entity);
        if self.said.insert((entity, what.name())) {
            self.unread.push(Unread { entity, what });
        }
    }
}

/// The composite curves whose segments are read.
const COMPOSITES: [&str; 4] = [
    "COMPOSITE_CURVE",
    "COMPOSITE_CURVE_ON_SURFACE",
    "BOUNDARY_CURVE",
    "OUTER_BOUNDARY_CURVE",
];

fn is_surface(e: &Instance) -> bool {
    e.records().iter().any(|r| {
        let n = r.name.as_str();
        n == "PLANE"
            || (n.ends_with("SURFACE") && !COMPOSITES.contains(&n))
            || n.starts_with("SURFACE_OF")
            || n == "SURFACE_REPLICA"
            || n.starts_with("B_SPLINE_SURFACE")
    })
}

fn is_curve(e: &Instance) -> bool {
    e.records().iter().any(|r| {
        let n = r.name.as_str();
        n.contains("CURVE")
            || matches!(
                n,
                "LINE" | "CIRCLE" | "ELLIPSE" | "HYPERBOLA" | "PARABOLA" | "POLYLINE"
            )
    })
}

/// The kind an aspect's name says, and whether it is a manufacturing shape.
fn shape_kind(name: &str) -> (ShapeKind, bool) {
    let name = plain(name);
    let (name, manufacturing) = match name.strip_prefix("manufacturing ") {
        Some(rest) => (rest, true),
        None => (name.as_str(), false),
    };
    let kind = match name {
        "laid ply shape" => ShapeKind::Laid,
        "flat pattern ply shape" => ShapeKind::FlatPattern,
        "basis surface" | "face surface" => ShapeKind::BasisSurface,
        "outer edge" | "outer bound" | "defining boundary" => ShapeKind::OuterEdge,
        "cutouts" | "cutout" | "inner bounds" | "innerbounds" => ShapeKind::Cutouts,
        "base surface" => ShapeKind::BaseSurface,
        "resulting surface" => ShapeKind::ResultingSurface,
        n if n.ends_with("surface ply shape") => ShapeKind::OnSurface,
        n if n.ends_with("view ply shape") => ShapeKind::OnView,
        _ => ShapeKind::Other,
    };
    (kind, manufacturing)
}

/// The entities the geometry reader takes as simple instances only, each with the supertypes
/// whose attributes come before its own; a B-spline is read as a complex instance too. The tests
/// hold this against what the reader takes.
pub(crate) const CARRIERS: [(&str, &[&str]); 33] = [
    ("CARTESIAN_POINT", &[]),
    ("DIRECTION", &[]),
    ("VECTOR", &[]),
    ("AXIS1_PLACEMENT", &["PLACEMENT"]),
    ("AXIS2_PLACEMENT_2D", &["PLACEMENT"]),
    ("AXIS2_PLACEMENT_3D", &["PLACEMENT"]),
    ("CIRCLE", &["CONIC"]),
    ("ELLIPSE", &["CONIC"]),
    ("HYPERBOLA", &["CONIC"]),
    ("PARABOLA", &["CONIC"]),
    ("LINE", &[]),
    ("POLYLINE", &[]),
    ("TRIMMED_CURVE", &[]),
    // The subtypes first: they add no attribute to the supertype's.
    ("SEAM_CURVE", &["SURFACE_CURVE"]),
    ("INTERSECTION_CURVE", &["SURFACE_CURVE"]),
    ("BOUNDED_SURFACE_CURVE", &["SURFACE_CURVE"]),
    ("SURFACE_CURVE", &[]),
    ("PCURVE", &[]),
    ("OFFSET_CURVE_3D", &[]),
    ("CURVE_REPLICA", &[]),
    ("PLANE", &["ELEMENTARY_SURFACE"]),
    ("CYLINDRICAL_SURFACE", &["ELEMENTARY_SURFACE"]),
    ("CONICAL_SURFACE", &["ELEMENTARY_SURFACE"]),
    ("SPHERICAL_SURFACE", &["ELEMENTARY_SURFACE"]),
    (
        "DEGENERATE_TOROIDAL_SURFACE",
        &["ELEMENTARY_SURFACE", "TOROIDAL_SURFACE"],
    ),
    ("TOROIDAL_SURFACE", &["ELEMENTARY_SURFACE"]),
    ("SURFACE_OF_REVOLUTION", &["SWEPT_SURFACE"]),
    ("SURFACE_OF_LINEAR_EXTRUSION", &["SWEPT_SURFACE"]),
    ("OFFSET_SURFACE", &[]),
    ("RECTANGULAR_TRIMMED_SURFACE", &[]),
    ("SURFACE_REPLICA", &[]),
    // What a replica is moved by has a name and a description of its own.
    (
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D_NON_UNIFORM",
        &[
            "FUNCTIONALLY_DEFINED_TRANSFORMATION",
            "CARTESIAN_TRANSFORMATION_OPERATOR",
            "CARTESIAN_TRANSFORMATION_OPERATOR_3D",
        ],
    ),
    (
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D",
        &[
            "FUNCTIONALLY_DEFINED_TRANSFORMATION",
            "CARTESIAN_TRANSFORMATION_OPERATOR",
        ],
    ),
];

/// The representation of a curve in a surface's parameters.
const PARAMETRIC: &str = "DEFINITIONAL_REPRESENTATION";

/// The geometric entity a complex instance is, as a simple instance: its own attributes after
/// those it inherits. `None` for one that is read as it is, or is none of these.
fn simple(e: &Instance) -> Option<Instance> {
    if !e.is_complex() {
        return is_basis(e).then(|| Instance::simple("AXIS2_PLACEMENT_3D", e.params().to_vec()));
    }
    if e.has(PARAMETRIC) {
        // No item: its name is the representation's.
        let own = e.record("REPRESENTATION")?;
        return Some(Instance::simple(PARAMETRIC, own.to_vec()));
    }
    let (kind, inherits) = CARRIERS.iter().find(|c| e.has(c.0))?;
    let mut params = vec![Param::Str(item_name(e).to_owned())];
    for from in *inherits {
        params.extend_from_slice(e.record(from)?);
    }
    params.extend_from_slice(e.record(kind)?);
    Some(Instance::simple(*kind, params))
}

/// The geometry the representations of `ex` list, bodies apart, and all it stands on, each
/// complex instance as the simple one the geometry reader takes: a file may write any of it as
/// either, at any depth.
pub(super) fn normalised(ex: &Exchange) -> Exchange {
    let all: BTreeSet<u64> = ex
        .in_id_order()
        .iter()
        .flat_map(|(_, e)| items(e))
        .collect();
    let mut next: Vec<u64> = all.into_iter().collect();
    next.retain(|i| ex.get(*i).is_some_and(is_geometry));
    let mut instances = BTreeMap::new();
    while let Some(id) = next.pop() {
        if instances.contains_key(&id) {
            continue;
        }
        let Some(e) = ex.get(id) else { continue };
        refer(e, &mut next);
        instances.insert(id, simple(e).unwrap_or_else(|| e.clone()));
    }
    let mut copy = Exchange::default();
    let (section, _) = DataSection::new(None, instances.into_iter().collect());
    copy.sections.push(section);
    copy
}

/// Whether `e` is a basis by a placement as a simple instance, with the placement's attributes.
/// The schema has it as a complex one alone.
fn is_basis(e: &Instance) -> bool {
    !e.is_complex() && matches!(e.name(), "CARTESIAN_11" | "POLAR_11")
}

fn is_geometry(e: &Instance) -> bool {
    body_kind(e.name()).is_none()
        && (is_surface(e)
            || is_basis(e)
            || is_curve(e)
            || [
                "AXIS2_PLACEMENT_3D",
                "CARTESIAN_POINT",
                "DIRECTION",
                "GEOMETRIC_SET",
            ]
            .iter()
            .any(|n| e.has(n)))
}

fn too_many(id: u64, limit: usize) -> P21Error {
    scx_p21::Limit::TooDeep { id, limit }.into()
}

/// Adds every entity `e` refers to to `to`, and gives how much `e` holds: itself and its values.
fn refer(e: &Instance, to: &mut Vec<u64>) -> usize {
    let mut params: Vec<&Param> = e.records().iter().flat_map(|r| &r.params).collect();
    let mut size = 1;
    while let Some(p) = params.pop() {
        size += 1;
        match p {
            Param::Ref(id) => to.push(*id),
            Param::List(l) => params.extend(l),
            Param::Typed { value, .. } => params.push(value),
            _ => {}
        }
    }
    size
}
