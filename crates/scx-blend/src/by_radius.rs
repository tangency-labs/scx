// Written for solidcorex. Apache-2.0.
//! A chamfer by a radius asked as the equal distances it stands back (row `PF11637`), and a round by
//! its width asked as the radius it is (row `PF12367`).
//!
//! [`Size::Radius`] with [`Section::Chord`] is the chord across the feet of the ball
//! ([`crate::size`]). Where both faces' sections square to the edge are straight lines and meet at
//! one angle `a` all along it (two planes; planes, cylinders and cones about one axis, at a rim),
//! the feet stand `d = r / tan(a/2)` back along both, at every station: it is the chamfer of the
//! equal distance `d`, the same solid. The asks are read so here, before any route is chosen, and
//! every route takes that chamfer as the one it knows: the routes of ends, corners and overflows
//! ask for a round or for a chamfer of distances, and a ball's chord is neither. An edge whose
//! angle changes, or beside a face that curves across it, keeps the ball: there no one distance is
//! the chamfer asked.
//!
//! **A round by its width.** [`Size::ChordWidth`] with [`Section::Circle`] is the arc of the ball
//! whose feet stand `w` apart. Where the faces meet at one angle `a` all along the edge that ball has
//! one radius, `r = w / (2 cos(a/2))`, and the round is the round of that radius: the same solid. The
//! corners take it as the round they know, which had no closed form for a width: so where blended
//! edges meet at a corner ([`Reader::at_corners`]), each width that ends there, and those that run on
//! from it, is read as its radius by the same proof, each edge by its own angle. Edges at unlike angles
//! are then rounds of unlike radii, and their corner is the one those have. Where the angle changes
//! along the edge no one radius is the round asked, and it stays a width. So does one that meets no
//! corner, which needs no radius: where a wall leaves it no room the width typed is what it keeps, and
//! not the ball (row `PF7858`). At a corner no width is kept so: a round that has not the width asked
//! on the faces it was asked between is refused ([`crate::width_held`]).
//!
//! **How one angle is told.** From the two surfaces, never from samples ([`moves`]): two planes; or
//! a plane, a cylinder and a cone about nearly one axis. The angle read at one place of the edge is
//! no further from the angle at any other than twice what the axes lean and stand apart there, and
//! what a net leans from the form it is read as ([`leans_from_quadric`], proved over the whole
//! face). The distances of the ball at the two ends of that range differ by what the feet can move,
//! with what the nets lie off their forms; where that is not under [`ONE_DISTANCE`] of the
//! resolution (1e-8 mm) the ball is kept, at any angle, size and radius of the rim.
//!
//! **A foot that rolls on.** `d` along a face is the ball's foot only while the foot is on that
//! face. Over a smooth edge the ball rolls on, onto the next face, and touches that one somewhere
//! else than `d` along the two; an equal distance goes on along them. Over a sharp edge both are the
//! one plane, cut where the face ends. So an edge is read as a distance only where every edge of
//! either face nearer than `d`, beside it and not past its ends, is proved sharp all along what of it
//! is so near ([`Reader::rolls_on`]): by enclosures of both faces' normals, off running straight on by
//! more than the angle of a smooth joint. An edge smooth on a stretch, however short, keeps the ball,
//! and so does one in doubt. Where it is not proved, Sample reads the edge at three places and takes
//! one sharp at each of them for sharp; the blend owes
//! [`Owed::FeetOnRim`](scx_num::cert::Owed::FeetOnRim) for it.
//!
//! **The request as given.** An edge asked twice at two sizes, or an ask of no edge, is the plan's to
//! refuse, in the terms given: such a request is not read at all ([`one_size_each`]).
//!
//! **Work.** All of it is on the blend's own budget, paid before it is done and the stop asked each
//! time: each ask, edge and use, a face's region ([`Face::read_region_within`]), the
//! poles of a curve before it is put in a frame, the knot spans and patches of each enclosure, the
//! numbers of two nets that may be one ([`Reader::one_surface`]) and the uses a joint's two are looked
//! for among. What a joint's faces say is read only of one that comes near.
//!
//! **Where the ball is kept** the chamfer is refused in some places the round builds: at corners
//! beside a curved wall (row `PF11720`), where it runs out over a neighbour face or takes one up
//! (row `PF11721`), where the ball hardly moves or fills a cusp (row `PF11722`), at mitres of two
//! (row `PF11723`), and where its one face would crease (row `PF11724`, `crate::room`).
//!
//! Edges that meet are read together, all of them or none, so that a corner or a chain has one
//! kind of size.
//!
//! What the blend answers is put back in the terms asked: each face names the ask given, and a
//! refusal names radii ([`Read::refused`]).

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, Entity, Face, FaceId, VertexId};
use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Mark, Proofs};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface, SurfaceError, leans_from_quadric, recognize};

use crate::chain::{curve_of, read_units, rolls_on};
use crate::edge_reach::{Framed, PIECES, knots_met, parts, poles, spans_met};
use crate::geom::GeomError;
use crate::insert::{InsertError, asks_as_given};
use crate::keep_features::stored;
use crate::refusal_names::Name;
use crate::wedge::Sides;
use crate::{BlendAsk, Blended, Chamfer, PlanError, RollWhy, Size, TraceError};
use scx_brep::op::{Cx, settle};

mod sampled;

/// What the feet may move by, as a share of the resolution, for one distance to be the chamfer
/// asked; and how near two distances of one ask are to be built as one.
const ONE_DISTANCE: f64 = 1e-3;

/// The asks read as equal distances, and what puts the answer back (module docs).
pub(crate) struct Read {
    /// The asks to build.
    pub(crate) asks: Vec<BlendAsk>,
    /// Each one's index in the asks given.
    given: Vec<usize>,
    /// The size asked and the one built of each edge read so (of a lead-in the circle and the ball).
    sizes: BTreeMap<EdgeId, [f64; 2]>,
    /// The kind of each edge asked in one read here.
    kinds: BTreeMap<EdgeId, Kind>,
    /// The edges asked and not read so, their sizes in the measure they were asked in.
    others: BTreeSet<EdgeId>,
    /// Those of `sizes` with an edge beside them taken for sharp by three readings.
    sampled: BTreeSet<EdgeId>,
    /// The mark of that reading; `None` where it may not be made.
    mark: Option<Mark>,
}

/// What the size named for an edge is measured in.
enum Said {
    /// The size it was read as, beside the one asked.
    Read(Kind, [f64; 2]),
    /// As it was asked.
    Own,
    /// An edge of no ask, beside asks of more than one measure.
    Unknown,
}

/// A size read here in another measure, mm.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Asked {
    /// A chamfer by the radius of its ball, built as its equal distance.
    Chamfer(f64),
    /// A round by the width between its feet, built as the radius of its ball.
    Width(f64),
}

/// The two kinds of [`Asked`], told apart where they meet at a corner. A refusal names the size of a
/// lead-in read from the circle it touches as it names a chamfer's.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Kind {
    Chamfer,
    Width,
}

impl Asked {
    /// The size `ask` is read from; `None` for one built as it was asked.
    fn of(ask: &BlendAsk) -> Option<Self> {
        let sound = |l: Length| (l.mm().is_finite() && l.mm() > 0.0).then(|| l.mm());
        match (&ask.size, ask.section) {
            (Size::Radius(r), Section::Chord) => sound(*r).map(Self::Chamfer),
            (Size::ChordWidth(w), Section::Circle) => sound(*w).map(Self::Width),
            _ => None,
        }
    }

    const fn kind(self) -> Kind {
        match self {
            Self::Chamfer(_) => Kind::Chamfer,
            Self::Width(_) => Kind::Width,
        }
    }

    /// The size asked, mm.
    const fn mm(self) -> f64 {
        match self {
            Self::Chamfer(x) | Self::Width(x) => x,
        }
    }

    /// It as the blend takes it.
    const fn size(self) -> Size {
        match self {
            Self::Chamfer(r) => Size::Radius(Length::from_mm(r)),
            Self::Width(w) => Size::ChordWidth(Length::from_mm(w)),
        }
    }

    /// The size `built` it is built as.
    const fn read(self, built: f64) -> Size {
        let built = Length::from_mm(built);
        match self {
            Self::Chamfer(_) => Size::Chamfer(Chamfer::Equal(built)),
            Self::Width(_) => Size::Radius(built),
        }
    }
}

/// A face read as what it is over its whole region.
struct Side {
    /// The plane, cylinder or cone.
    form: Surface,
    /// How far the face's own surface lies off `form` at most, mm.
    off: f64,
    /// The net it is read from, over the face's box; `None` for a face that is its form.
    net: Option<(Surface, Extent2d)>,
    /// The least angle its normals are proved to stay within of `form`'s, radians.
    lean: f64,
}

/// The ball that touches two faces beside an edge, the same all along it ([`Reader::straight`]).
struct Ball {
    /// How far back from the edge it touches them, mm.
    back: f64,
    /// How far its centre stands off them, mm.
    off: f64,
    /// The forms the two are read as.
    on: [Surface; 2],
}

/// What the edges of one request are read with.
struct Reader<'a> {
    body: &'a Brep,
    /// Half the resolution's zone, what the kernel builds to, mm.
    zone: f64,
    /// Each face read, once; `None` for one that is no plane, cylinder or cone.
    sides: BTreeMap<FaceId, Option<Side>>,
    /// Whether an edge not proved sharp may be read at places ([`sampled`]).
    sample: Option<Mark>,
    /// The edges read as a distance on such readings.
    on_samples: BTreeSet<EdgeId>,
    /// Whether two faces, the lower id first, lie on nets of the same numbers, stored apart.
    alike: BTreeMap<[FaceId; 2], bool>,
    /// The units of a walk over a face's uses.
    walks: BTreeMap<FaceId, u64>,
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The units after which the stop is set, for a test.
    #[cfg(test)]
    halt: u64,
}

/// Numbers read for one unit of work.
const READ: usize = 16;

/// The units of reading `n` numbers.
const fn units(n: usize) -> u64 {
    n.div_ceil(READ) as u64
}

/// The knot spans of an edge enclosed between two looks at the stop.
const SPANS: usize = 32;

/// The most patches of a net one enclosure of its normals reads; a piece of an edge that needs more is
/// halved.
const PATCHES: usize = 64;

/// The directions of a net.
const AXES: [ParamAxis; 2] = [ParamAxis::U, ParamAxis::V];

/// The most numbers of each of two nets compared on one payment.
const AT_ONCE: usize = 512;

/// `asks` with each chamfer by a radius that is one of equal distances read as that, and each round
/// by its width that is one of one radius as that; `None` where none is and no width is at a corner.
///
/// perf: PF11637, PF12367: for a chamfer by a radius, or a round by its width at a corner, only (a
/// width elsewhere: the ends of the edges asked and their directions there), two normals an edge, the edges of its two faces
/// enclosed against it and the normals along those near it, and one recognition for each NURBS face
/// beside one. A request without one costs nothing.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn read(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Read>, InsertError> {
    if asks.iter().all(|a| Asked::of(a).is_none()) {
        return Ok(None);
    }
    Reader::new(body, budget, cx).asks(asks)
}

/// The first edge of `runs` beside whose faces a ball of its size doesn't touch straight sections at
/// one angle all along (two planes; planes, cylinders and cones about one axis, at a rim), or where
/// that is not proved. Each is an edge, the faces the round runs on there and its size.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn first_bent(
    body: &Brep,
    runs: impl IntoIterator<Item = (EdgeId, [FaceId; 2], Size)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, InsertError> {
    let mut reader = Reader::on(body, budget, stop);
    for (edge, faces, size) in runs {
        reader.pay(1)?;
        if reader
            .straight(edge, faces, (&size, Section::Chord))?
            .is_none()
        {
            return Ok(Some(edge));
        }
    }
    Ok(None)
}

/// `asks` with a chamfer's edge that an equal ask names already left out of the later one, and an ask
/// left with none left out with it, each with its index: one pick, as the blend reads it. `None` for a
/// request the blend refuses as it was given: an ask of no edge, or an edge asked at two sizes. Read
/// apart, the sizes of such an edge would be one, whichever came last.
fn one_size_each(
    asks: &[BlendAsk],
    pay: &mut impl FnMut(u64) -> Result<(), InsertError>,
) -> Result<Option<Vec<(usize, BlendAsk)>>, InsertError> {
    let mut first: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut out = Vec::with_capacity(asks.len());
    for (i, ask) in asks.iter().enumerate() {
        pay(1)?;
        if ask.edges.is_empty() {
            return Ok(None);
        }
        let ball = Asked::of(ask).is_some();
        let mut edges = Vec::with_capacity(ask.edges.len());
        for &e in &ask.edges {
            pay(1)?;
            let before = match first.entry(e) {
                Entry::Vacant(new) => {
                    new.insert(i);
                    edges.push(e);
                    continue;
                }
                Entry::Occupied(known) => asks.get(*known.get()),
            };
            let Some(before) = before else {
                return Ok(None);
            };
            match ask.size.numbers_against(&before.size) {
                0 => {}
                n => pay(units(2 * n))?,
            }
            if before.section != ask.section || !ask.size.is(&before.size) {
                return Ok(None);
            }
            // equal asks of another kind are the blend's own to join: a law is read along its chain
            if !ball {
                edges.push(e);
            }
        }
        if !edges.is_empty() {
            let (size, section) = (ask.size.clone(), ask.section);
            out.push((
                i,
                BlendAsk {
                    edges,
                    size,
                    section,
                },
            ));
        }
    }
    Ok(Some(out))
}

impl<'a> Reader<'a> {
    fn new(body: &'a Brep, budget: &'a mut Budget, cx: &Cx<'a>) -> Self {
        Self {
            zone: cx.doc.resolution().approx().mm(),
            sample: may_read(cx.settings.proofs),
            ..Self::on(body, budget, cx.stop)
        }
    }

    /// One that takes no reading on samples, at the body's own resolution.
    fn on(body: &'a Brep, budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            body,
            zone: body.resolution().approx().mm(),
            sides: BTreeMap::new(),
            sample: None,
            on_samples: BTreeSet::new(),
            alike: BTreeMap::new(),
            walks: BTreeMap::new(),
            budget,
            stop,
            #[cfg(test)]
            halt: u64::MAX,
        }
    }

    /// Takes `n` units, before what they pay for.
    fn pay(&mut self, n: u64) -> Result<(), InsertError> {
        #[cfg(test)]
        if self.budget.used() >= self.halt {
            self.stop.set();
        }
        self.stop.check().map_err(|_| InsertError::Stopped)?;
        Ok(self.budget.charge(n)?)
    }

    /// [`read`].
    fn asks(mut self, asks: &[BlendAsk]) -> Result<Option<Read>, InsertError> {
        let reader = &mut self;
        let body = reader.body;
        let Some(asks) = one_size_each(asks, &mut |n| reader.pay(n))? else {
            return Ok(None);
        };
        let mut sizes: BTreeMap<EdgeId, [f64; 2]> = BTreeMap::new();
        let mut others = BTreeSet::new();
        let mut left = Vec::new();
        let mut kinds: BTreeMap<EdgeId, Kind> = BTreeMap::new();
        let corners = reader.at_corners(&asks)?;
        for (_, ask) in &asks {
            reader.pay(1)?;
            let asked = Asked::of(ask);
            for &e in &ask.edges {
                reader.pay(1)?;
                let read = asked.filter(|a| a.kind() == Kind::Chamfer || corners.contains(&e));
                let Some(asked) = read else {
                    others.insert(e);
                    continue;
                };
                kinds.insert(e, asked.kind());
                if let Some(built) = reader.built_as(e, asked)? {
                    sizes.insert(e, [asked.mm(), built]);
                } else {
                    others.insert(e);
                    left.push(e);
                }
            }
        }
        // an edge that keeps the size asked keeps it for every one of its kind it meets, and theirs
        let mut at: BTreeMap<(VertexId, Option<Kind>), Vec<EdgeId>> = BTreeMap::new();
        for &e in sizes.keys() {
            reader.pay(1)?;
            for v in ends(body, e) {
                at.entry((v, kinds.get(&e).copied())).or_default().push(e);
            }
        }
        while let Some(e) = left.pop() {
            reader.pay(1)?;
            for v in ends(body, e) {
                let met = at.remove(&(v, kinds.get(&e).copied()));
                for met in met.into_iter().flatten() {
                    reader.pay(1)?;
                    if sizes.remove(&met).is_some() {
                        others.insert(met);
                        left.push(met);
                    }
                }
            }
        }
        if sizes.is_empty() && corners.is_empty() {
            return Ok(None);
        }
        let near = ONE_DISTANCE * reader.zone;
        let mut sampled = core::mem::take(&mut reader.on_samples);
        sampled.retain(|e| sizes.contains_key(e));
        let mut out = Read {
            asks: Vec::with_capacity(asks.len()),
            given: Vec::with_capacity(asks.len()),
            sizes,
            kinds,
            others,
            sampled,
            mark: reader.sample,
        };
        for (i, ask) in asks {
            reader.pay(1 + ask.edges.len() as u64)?;
            let Some(asked) = Asked::of(&ask) else {
                out.push(i, ask);
                continue;
            };
            for (d, edges) in by_size(&ask.edges, &out.sizes, near) {
                let size = d.map_or_else(|| ask.size.clone(), |d| asked.read(d));
                let section = ask.section;
                out.push(
                    i,
                    BlendAsk {
                        edges,
                        size,
                        section,
                    },
                );
            }
        }
        Ok(Some(out))
    }
}

impl Reader<'_> {
    /// The edges of `asks` rounded by a width that end where blended edges meet at a corner (three or
    /// more, or two that do not run on into each other, as a chain is told), and those rounded by a
    /// width that hang together with them.
    fn at_corners(&mut self, asks: &[(usize, BlendAsk)]) -> Result<BTreeSet<EdgeId>, InsertError> {
        let body = self.body;
        let mut found = BTreeSet::new();
        let mut widths: BTreeMap<EdgeId, Length> = BTreeMap::new();
        for (_, ask) in asks {
            self.pay(1)?;
            if let Some(Asked::Width(w)) = Asked::of(ask) {
                self.pay(ask.edges.len() as u64)?;
                widths.extend(ask.edges.iter().map(|&e| (e, Length::from_mm(w))));
            }
        }
        if widths.is_empty() {
            return Ok(found);
        }
        let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        for (_, ask) in asks {
            for &e in &ask.edges {
                self.pay(1)?;
                for v in ends(body, e) {
                    at.entry(v).or_default().push(e);
                }
            }
        }
        let mut open = Vec::new();
        for (&v, met) in &at {
            self.pay(met.len() as u64)?;
            let corner = match *met.as_slice() {
                [a, b] => {
                    let Some(&w) = widths.get(&a).or_else(|| widths.get(&b)) else {
                        continue;
                    };
                    for e in [a, b] {
                        let curve = curve_of(body, e).map(|(curve, _)| read_units(curve));
                        self.pay(curve.unwrap_or(1))?;
                    }
                    // an edge with no curve or no direction runs on into none
                    !rolls_on(body, a, b, v, Some(w)).unwrap_or(false)
                }
                ref more => more.len() > 2,
            };
            if corner {
                open.extend(met.iter().filter(|e| widths.contains_key(e)));
            }
        }
        while let Some(e) = open.pop() {
            self.pay(1)?;
            if !found.insert(e) {
                continue;
            }
            for v in ends(body, e) {
                let met = at.remove(&v).unwrap_or_default();
                self.pay(met.len() as u64)?;
                open.extend(met.iter().filter(|e| widths.contains_key(e)));
            }
        }
        Ok(found)
    }
}

/// `edges` parted by their distances in `sizes` (`None`: the ball), those within `near` of the least
/// of a part as one, at the first's; the parts and the edges of each in the order given.
fn by_size(
    edges: &[EdgeId],
    sizes: &BTreeMap<EdgeId, [f64; 2]>,
    near: f64,
) -> Vec<(Option<f64>, Vec<EdgeId>)> {
    let own: Vec<Option<f64>> = (edges.iter()).map(|e| sizes.get(e).map(|s| s[1])).collect();
    let mut order: Vec<(f64, usize)> = (own.iter().enumerate())
        .map(|(i, d)| (d.unwrap_or(0.0), i))
        .collect();
    order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    // the part of each edge: a run of the sorted distances
    let mut parts: Vec<Vec<usize>> = Vec::new();
    let mut least = f64::NEG_INFINITY;
    for (d, i) in order {
        match parts.last_mut() {
            Some(part) if d - least <= near => part.push(i),
            _ => {
                least = d;
                parts.push(vec![i]);
            }
        }
    }
    for part in &mut parts {
        part.sort_unstable();
    }
    parts.sort_by_key(|p| p.first().copied());
    parts
        .into_iter()
        .map(|p| {
            let d = p.first().and_then(|&i| own.get(i).copied().flatten());
            (d, p.iter().filter_map(|&i| edges.get(i).copied()).collect())
        })
        .collect()
}

/// The ends of `e`.
fn ends(body: &Brep, e: EdgeId) -> BTreeSet<VertexId> {
    body.edge(e)
        .into_iter()
        .flat_map(scx_brep::Edge::ends)
        .collect()
}

/// The error of a surface's reading, where it ends the call.
fn halted(e: SurfaceError) -> Result<(), InsertError> {
    match e {
        SurfaceError::Exhausted(e) => Err(InsertError::Exhausted(e)),
        SurfaceError::Stopped => Err(InsertError::Stopped),
        _ => Ok(()),
    }
}

/// The axis of `s`: a point of it where it has one place, and its direction.
fn axis(s: &Surface) -> Option<(Option<Point3>, Vec3)> {
    match s {
        Surface::Plane(p) => Some((None, p.frame().z().as_vec())),
        Surface::Cylinder(c) => Some((Some(c.frame().origin()), c.frame().z().as_vec())),
        Surface::Cone(c) => Some((Some(c.frame().origin()), c.frame().z().as_vec())),
        _ => None,
    }
}

/// How far, at most, the angle between `s` and `t` is off the one read at `p` anywhere along the edge
/// they meet in, radians, with how far their sections may turn out of one plane; `None` for two that
/// have no one angle. Two planes have one. Of a plane and a surface about an axis, or two about
/// axes: each one's normal stands at one angle to its own axis, so the angle between them differs
/// from that of two about one axis by the lean of the axes and the turn round the rim one's
/// place makes, at `p` and at the other place.
fn swing(s: &Surface, t: &Surface, p: Point3) -> Option<[f64; 2]> {
    let ((at, u), (on, v)) = (axis(s)?, axis(t)?);
    if at.is_none() && on.is_none() {
        return Some([0.0; 2]);
    }
    let lean = fmath::atan2(u.cross(v).length(), u.dot(v).abs());
    // each axis's distance at the rim to the other, and the rim's radius about it
    let (mut apart, mut around) = (0.0_f64, f64::INFINITY);
    for (own, along, other) in [(at, u, on.zip(Some(v))), (on, v, at.zip(Some(u)))] {
        let Some(own) = own else { continue };
        let foot = own + along * (p - own).dot(along);
        around = around.min((p - foot).length());
        if let Some((q, w)) = other {
            apart = apart.max((foot - q).cross(w).length());
        }
    }
    // a rim leaning about its axis: the other places stand up to twice its radius times the lean
    // off the height of `p`
    let apart = apart + 2.0 * around * lean * lean;
    let turn = if at.is_some() && on.is_some() {
        fmath::asin((apart / around).min(1.0))
    } else {
        0.0
    };
    let most = 2.0 * (lean + turn);
    (around > 0.0 && most.is_finite()).then_some([most, (lean + turn) * (lean + turn) / around])
}

/// How far the feet of the ball of radius `r` can move along the faces, mm, where the angle between
/// them is within `most` of `angle`; `None` where it can close or open flat.
fn moves(r: f64, angle: f64, most: f64) -> Option<f64> {
    // the angle's own rounding with it
    let most = most + 1e-15;
    let (lo, hi) = (0.5 * (angle - most), 0.5 * (angle + most));
    // the difference of the two cotangents, with no digits lost
    let least = fmath::sin(lo) * fmath::sin(hi);
    (lo > 0.0 && hi < core::f64::consts::FRAC_PI_2)
        .then(|| r * fmath::sin(most) / least * (1.0 + 1e-12))
}

/// Whether an edge not proved sharp may be told so by three readings of it, at the decision site
/// [`Owed::FeetOnRim`](scx_num::cert::Owed::FeetOnRim): under [`Proofs::Sample`] alone. Prove keeps the ball there.
fn may_read(proofs: Proofs) -> Option<Mark> {
    let mut mark = None;
    let read = proofs
        .fork_decision(
            DecisionSite::FeetOnRim,
            &mut (),
            (),
            |(), ()| Ok(false),
            |(), lic, ()| sampled::may_read(lic),
        )
        .unwrap_or_else(|never: core::convert::Infallible| match never {})
        // the blend notes it on each face it rests on ([`Read::made`])
        .settle_with(|m| mark = Some(m));
    mark.filter(|_| read)
}

/// Pays for the region of `f`, a net, and reads it, for the reads of its box that look at no budget; of a
/// closed one also for its uses once more for each side of the box, which [`crate::flat::cover`] may read.
pub(crate) fn region(f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    f.read_region_within(budget, stop).map_err(|e| match e {
        CurveError::Exhausted(e) => InsertError::Exhausted(e),
        _ => InsertError::Stopped,
    })?;
    let closed = |n: &NurbsSurface<3>| AXES.iter().any(|&axis| n.period(axis).is_some());
    if f.surface().net().is_some_and(closed) {
        for u in f.loops().flat_map(scx_brep::Loop::uses) {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1 + units(4 * stored(u.record())))?;
        }
    }
    Ok(())
}

impl Reader<'_> {
    /// Reads `face`, once.
    fn side(&mut self, face: FaceId) -> Result<Option<&mut Side>, InsertError> {
        if let Entry::Vacant(slot) = self.sides.entry(face) {
            let exact = |s: &Surface| Side {
                form: s.clone(),
                off: 0.0,
                net: None,
                lean: 0.0,
            };
            let side = match self.body.face(face).map(|f| (f, f.surface())) {
                Some((_, s @ (Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)))) => {
                    Some(exact(s))
                }
                Some((f, s @ Surface::Nurbs(_))) => {
                    let near = Accuracy::new(Length::from_mm(ONE_DISTANCE * self.zone));
                    region(f, self.budget, self.stop)?;
                    match crate::flat::cover(f).zip(near) {
                        Some((over, near)) => {
                            match recognize(s, &over, near, self.budget, self.stop) {
                                Ok(Some(r)) if r.owed.is_empty() && axis(&r.surface).is_some() => {
                                    Some(Side {
                                        form: r.surface,
                                        off: r.deviation.mm(),
                                        net: Some((s.clone(), over)),
                                        lean: f64::INFINITY,
                                    })
                                }
                                Ok(_) => None,
                                Err(e) => {
                                    halted(e)?;
                                    None
                                }
                            }
                        }
                        None => None,
                    }
                }
                _ => None,
            };
            slot.insert(side);
        }
        Ok(self.sides.get_mut(&face).and_then(Option::as_mut))
    }

    /// The form of `face`, and how far its own surface lies off it.
    fn form(&mut self, face: FaceId) -> Result<Option<(Surface, f64)>, InsertError> {
        Ok(self.side(face)?.map(|s| (s.form.clone(), s.off)))
    }

    /// The angle the normals of `face` are proved to stay within of its form's, where that is no more
    /// than `most`; `None` where it is not proved.
    fn lean(&mut self, face: FaceId, most: f64) -> Result<Option<f64>, InsertError> {
        let Some(side) = self.side(face)? else {
            return Ok(None);
        };
        if side.lean <= most {
            return Ok(Some(side.lean));
        }
        let (Some((net, over)), form, off) = (side.net.clone(), side.form.clone(), side.off) else {
            return Ok(None);
        };
        let off = Length::from_mm(off);
        let held = match leans_from_quadric(&net, &form, &over, off, most, self.budget, self.stop) {
            Ok(held) => held,
            Err(e) => {
                halted(e)?;
                false
            }
        };
        if !held {
            return Ok(None);
        }
        if let Some(side) = self.side(face)? {
            side.lean = most;
        }
        Ok(Some(most))
    }

    /// The one size `asked` is built as along `e`: the distance back from `e` at which the ball
    /// of a radius touches both its faces, or the radius of the ball whose feet stand a width
    /// apart. `None` where that is not one all along the edge, along straight sections, or the
    /// feet are not on those faces (module docs).
    fn built_as(&mut self, e: EdgeId, asked: Asked) -> Result<Option<f64>, InsertError> {
        let body = self.body;
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        // a third says enough of an edge of many
        let faces: Vec<FaceId> = edge.fins().take(3).map(|f| f.face).collect();
        let [f, g] = faces[..] else {
            return Ok(None);
        };
        if f == g {
            return Ok(None);
        }
        let section = match asked {
            Asked::Chamfer(_) => Section::Chord,
            Asked::Width(_) => Section::Circle,
        };
        let Some(ball) = self.straight(e, [f, g], (&asked.size(), section))? else {
            return Ok(None);
        };
        let (d, [s, t]) = (ball.back, ball.on);
        let closed = ends(body, e).len() < 2;
        let Some(beside) = Beside::new(curve, interval, &s, &t, closed, self)? else {
            return Ok(None);
        };
        let mut on_samples = false;
        for own in [f, g] {
            match self.rolls_on(own, e, &beside, d)? {
                Foot::RollsOn => return Ok(None),
                Foot::TakenToStay => on_samples = true,
                Foot::Stays => {}
            }
        }
        if on_samples {
            self.on_samples.insert(e);
        }
        Ok(Some(match asked {
            Asked::Chamfer(_) => d,
            Asked::Width(_) => ball.off,
        }))
    }

    /// How far back from `e` the ball of `size` touches the surfaces of `f` and `g`, and how far its
    /// centre stands off them, where their sections square to the edge are proved straight and at one angle all along it, with the forms
    /// they are read as; wherever the faces end.
    fn straight(
        &mut self,
        e: EdgeId,
        [f, g]: [FaceId; 2],
        (size, section): (&Size, Section),
    ) -> Result<Option<Ball>, InsertError> {
        let body = self.body;
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape)
        else {
            return Ok(None);
        };
        let Some((s, s_off)) = self.form(f)? else {
            return Ok(None);
        };
        let Some((t, t_off)) = self.form(g)? else {
            return Ok(None);
        };
        let p = curve.point(interval.mid());
        let Some([most, bend]) = swing(&s, &t, p) else {
            return Ok(None);
        };
        let normals = (
            crate::cliff::outward_on(body, f, &s, p),
            crate::cliff::outward_on(body, g, &t, p),
        );
        let (Some(n), Some(m)) = normals else {
            return Ok(None);
        };
        // the angle between the faces, in the part at an outer edge and in the open at an inner one
        let wedge = core::f64::consts::PI - fmath::atan2(n.cross(m).length(), n.dot(m));
        let Ok(at) = size.at_wedge(e, [f, g], wedge, section) else {
            return Ok(None);
        };
        let near = ONE_DISTANCE * self.zone;
        // faces that go on into each other, or fold onto each other, leave no distance
        let Some(d) = Some(at.setbacks[0]).filter(|d| d.is_finite() && *d > near) else {
            return Ok(None);
        };
        // the ball whose feet are asked about; those of a width move by no more than its own
        // ball's do (`|1/sin x - 1/sin y| <= |cot x - cot y|` up to a right angle, and half the
        // width is under the radius), so its two solids part by no more than twice that
        let r = match (size, section) {
            (Size::Radius(r), _) => r.mm(),
            (Size::ChordWidth(_), Section::Circle) => 2.0 * at.offsets[0],
            _ => d * fmath::tan(0.5 * wedge),
        };
        let planes = matches!((&s, &t), (Surface::Plane(_), Surface::Plane(_)));
        if !(planes && s_off + t_off <= 0.0 && self.exact([f, g])) {
            // the nets off their forms, and the sections off straight lines
            let off = (s_off + t_off) / fmath::sin(wedge).abs() + bend * d * d;
            let half = fmath::sin(0.5 * wedge);
            let left = near - off - moves(r, wedge, most).unwrap_or(f64::INFINITY);
            // half of what is left, shared by the two
            let share = left * half * half / (4.0 * r);
            if !(left > 0.0 && share > 0.0) {
                return Ok(None);
            }
            let Some(a) = self.lean(f, share)? else {
                return Ok(None);
            };
            let Some(b) = self.lean(g, share)? else {
                return Ok(None);
            };
            if !moves(r, wedge, most + a + b).is_some_and(|x| x + off <= near) {
                return Ok(None);
            }
        }
        Ok(Some(Ball {
            back: d,
            off: at.offsets[0],
            on: [s, t],
        }))
    }

    /// Whether both of `faces` are their own forms.
    fn exact(&self, faces: [FaceId; 2]) -> bool {
        faces.iter().all(|f| {
            (self.sides.get(f)).is_some_and(|s| s.as_ref().is_some_and(|s| s.net.is_none()))
        })
    }

    /// What the ball's foot on `face`, `d` back from `e`, does at the edges of the face that come
    /// nearer than `d` beside `e`. A face beyond on the same surface is the face going on, and its edges
    /// are asked with it. In doubt it rolls on: the ball is kept, which is right wherever its foot is.
    fn rolls_on(
        &mut self,
        face: FaceId,
        e: EdgeId,
        beside: &Beside,
        d: f64,
    ) -> Result<Foot, InsertError> {
        let body = self.body;
        let reach = d - ONE_DISTANCE * self.zone;
        let (mut seen, mut faces) = (BTreeSet::from([face]), vec![face]);
        let mut asked = BTreeSet::from([e]);
        let mut foot = Foot::Stays;
        while let Some(own) = faces.pop() {
            let Some(of) = body.face(own) else {
                return Ok(Foot::RollsOn);
            };
            for u in of.loops().flat_map(scx_brep::Loop::uses) {
                self.pay(1)?;
                let x = u.record().edge;
                let Some(edge) = body.edge(x) else {
                    return Ok(Foot::RollsOn);
                };
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                let mut across = edge.fins().take(3).map(|f| f.face).filter(|f| *f != own);
                let Some(next) = across.next() else {
                    continue;
                };
                if !asked.insert(x) {
                    continue;
                }
                // its place first: nothing else is read of one that is away
                if !self.open(curve, interval, beside, reach, None)? {
                    continue;
                }
                // of an edge the face goes on past only its place is asked
                let goes_on = self.one_surface(own, next)?;
                if !goes_on {
                    // a joint of more is not told sharp
                    if edge.fins().len() != 2 {
                        return Ok(Foot::RollsOn);
                    }
                    // the two uses are looked for among those of their faces
                    let walks = self.walk(own)? + self.walk(next)?;
                    self.pay(walks)?;
                    let sides = Sides::of(body, x).ok();
                    if !self.open(curve, interval, beside, reach, sides.as_ref())? {
                        continue;
                    }
                }
                if goes_on {
                    if seen.insert(next) {
                        faces.push(next);
                    }
                    continue;
                }
                if self.sample.is_none() {
                    return Ok(Foot::RollsOn);
                }
                for share in [0.5, 0.1, 0.9] {
                    let t = interval.min() + share * interval.length();
                    self.pay(1)?;
                    match crate::chain::smooth_at(body, x, t, self.budget, self.stop) {
                        Ok(false) => {}
                        Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                        Err(TraceError::Stopped) => return Err(InsertError::Stopped),
                        // one that can't be read is not told sharp
                        Ok(true) | Err(_) => return Ok(Foot::RollsOn),
                    }
                }
                foot = Foot::TakenToStay;
            }
        }
        Ok(foot)
    }

    /// Whether the faces `f` and `g` lie on one surface as it is stored. The numbers of two nets stored
    /// apart are read once for the two faces, each payment before they are, up to the first that
    /// differs. `f` is one [`Self::side`] reads, or goes on from one: no procedural face.
    fn one_surface(&mut self, f: FaceId, g: FaceId) -> Result<bool, InsertError> {
        let body = self.body;
        let (Some(s), Some(t)) = (body.face(f), body.face(g)) else {
            return Ok(false);
        };
        let (a, b) = match (s.surface(), t.surface()) {
            (Surface::Nurbs(a), Surface::Nurbs(b)) => (a, b),
            (Surface::Procedural(_), _) => return Ok(false),
            (s, t) => return Ok(s == t),
        };
        if Arc::ptr_eq(a, b) {
            return Ok(true);
        }
        let pair = [f.min(g), f.max(g)];
        if let Some(&known) = self.alike.get(&pair) {
            return Ok(known);
        }
        let alike = self.same_net(a, b)?;
        self.alike.insert(pair, alike);
        Ok(alike)
    }

    /// `a == b`, each part of their numbers paid for before it is read.
    fn same_net(&mut self, a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> Result<bool, InsertError> {
        if AXES
            .iter()
            .any(|&x| a.degree(x) != b.degree(x) || a.period(x) != b.period(x))
            || a.weights().is_some() != b.weights().is_some()
        {
            return Ok(false);
        }
        for i in 0..5 {
            let (x, y) = (list(a, i), list(b, i));
            if x.len() != y.len() {
                return Ok(false);
            }
            for (x, y) in x.chunks(AT_ONCE).zip(y.chunks(AT_ONCE)) {
                self.pay(units(2 * x.len()))?;
                if x != y {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The units of a walk over the uses of `face`, its loops counted once.
    fn walk(&mut self, face: FaceId) -> Result<u64, InsertError> {
        if let Some(&known) = self.walks.get(&face) {
            return Ok(known);
        }
        let mut uses = 0;
        for l in self.body.face(face).into_iter().flat_map(Face::loops) {
            self.pay(1)?;
            uses += l.uses().len();
        }
        let walk = units(uses);
        self.walks.insert(face, walk);
        Ok(walk)
    }

    /// Whether some of an edge, `curve` over `interval`, may stand nearer than `reach` beside the
    /// chamfer's ([`Beside::clear`]) without being proved sharp there from `sides`, its faces' normals
    /// along it (`None`: not asked). Each piece of it is proved away or sharp, or halved; one the middle of
    /// which is neither ends the search, and so does one no wider than the zone or the last of [`PIECES`].
    fn open(
        &mut self,
        curve: &Curve,
        interval: &Extent1d,
        beside: &Beside,
        reach: f64,
        sides: Option<&Sides<'_>>,
    ) -> Result<bool, InsertError> {
        let zone = self.zone;
        self.pay(1 + units(poles(curve)))?;
        let Some(edge) = Framed::of(curve, *interval, beside.frame()) else {
            return Ok(true);
        };
        let mut left = parts(curve, [interval.min(), interval.max()], SPANS);
        left.reverse();
        let mut read = 0;
        while let Some([a, b]) = left.pop() {
            read += 1;
            self.pay(spans_met(edge.curve(), a, b))?;
            let spans = [Vec3::X, Vec3::Y, Vec3::Z].map(|n| edge.along([a, b], n));
            if beside.clear(&edge, [a, b], spans, reach, zone) || self.sharp(sides, [a, b])? {
                continue;
            }
            let m = 0.5 * (a + b);
            let wide = spans.iter().fold(0.0, |w: f64, s| w.max(s[1] - s[0]));
            if wide <= zone || !(a < m && m < b) || read >= PIECES {
                return Ok(true);
            }
            self.pay(spans_met(edge.curve(), m, m))?;
            let spans = [Vec3::X, Vec3::Y, Vec3::Z].map(|n| edge.along([m, m], n));
            if !beside.clear(&edge, [m, m], spans, reach, zone) && !self.sharp(sides, [m, m])? {
                return Ok(true);
            }
            left.push([m, b]);
            left.push([a, m]);
        }
        Ok(false)
    }

    /// Whether the faces of `sides` are proved to fold by more than the angle of a smooth joint
    /// ([`PARALLEL_ANGLE_RAD`]) all along `[a, b]` of their edge. The poles of a pcurve on a procedural
    /// face, read once, the spans of the pcurves and the patches of the nets are paid for before their
    /// normals are enclosed.
    fn sharp(&mut self, sides: Option<&Sides<'_>>, [a, b]: [f64; 2]) -> Result<bool, InsertError> {
        let Some(sides) = sides else {
            return Ok(false);
        };
        let faces = sides.faces();
        sides.read_hulls(|n| self.pay(units(n)))?;
        for (_, p) in faces {
            self.pay(match p {
                Curve2::Nurbs(n) => knots_met(n.knots(), a, b) as u64,
                Curve2::OnChart(on) => spans_met(on.curve(), a, b),
                _ => 1,
            })?;
        }
        for (s, p) in faces {
            let uv = p.enclose_over(a, b);
            let over = |x: Ivl| Extent1d::new(x.lo, x.hi);
            let over = over(uv.x).zip(over(uv.y));
            let patches = over.and_then(|(u, v)| patches(s, Extent2d::from_intervals(u, v)));
            let Some(patches) = patches else {
                return Ok(false);
            };
            self.pay(patches as u64)?;
        }
        match sides.sharp_over(a, b, PARALLEL_ANGLE_RAD, self.budget) {
            Ok(sharp) => Ok(sharp),
            Err(TraceError::Exhausted(e)) => Err(InsertError::Exhausted(e)),
            Err(TraceError::Stopped) => Err(InsertError::Stopped),
            Err(_) => Ok(false),
        }
    }
}

/// The numbers of `n` in five lists: its knots along u and v, points, weights and weighted points.
fn list(n: &NurbsSurface<3>, which: usize) -> &[f64] {
    match which {
        0 => n.knot_vector(ParamAxis::U).knots(),
        1 => n.knot_vector(ParamAxis::V).knots(),
        2 => n.points().points().as_flattened(),
        3 => n.weights().map_or(&[], |w| w.points()),
        _ => n
            .weighted_points()
            .map_or(&[], |w| w.points().as_flattened()),
    }
}

/// How many pieces the normals of `s` over `uv` are enclosed from, told by a search; `None` for more than
/// [`PATCHES`]. An offset's are its base's, each read for its shape too, that it does not fold there.
fn patches(s: &Surface, uv: Extent2d) -> Option<usize> {
    let offset = match s {
        Surface::Procedural(p) => match p.definition() {
            Definition::Offset(o) => Some(o),
            _ => None,
        },
        _ => None,
    };
    let Some(o) = offset else {
        return s.normal_pieces(uv, PATCHES);
    };
    let (lo, hi) = (uv.min(), uv.max());
    let on = |flip: bool, a: f64, b: f64| if flip { (-b, -a) } else { (a, b) };
    let [fu, fv] = o.flip();
    let ((u0, u1), (v0, v1)) = (on(fu, lo.x, hi.x), on(fv, lo.y, hi.y));
    let base = patches(o.base(), Extent2d::from_bounds(u0, v0, u1, v1)?)?;
    Some(2 * base).filter(|&n| n <= PATCHES)
}

/// What the ball's foot does on a face, a distance back from the edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Foot {
    /// No edge it could roll on over comes so near: proved.
    Stays,
    /// None does by three readings of an edge that is not proved sharp.
    TakenToStay,
    /// One may.
    RollsOn,
}

/// Where a place stands against an edge of two planes, or a rim: in the plane square to the edge
/// there, and along it.
enum Beside {
    /// A straight edge along the frame's `z`, from its origin, this long.
    Line { frame: Frame, long: f64 },
    /// A rim about the frame's `z`: its radius, and half the angle it runs through about `x`
    /// (`None` all round, and where that angle is not proved). Its height is 0.
    Rim {
        frame: Frame,
        radius: f64,
        half: Option<f64>,
    },
}

impl Beside {
    /// `curve` over `interval`, where `s` and `t` meet; `closed` where it ends where it starts.
    fn new(
        curve: &Curve,
        interval: &Extent1d,
        s: &Surface,
        t: &Surface,
        closed: bool,
        reader: &mut Reader<'_>,
    ) -> Result<Option<Self>, InsertError> {
        let round = [s, t].into_iter().find_map(|s| {
            let (at, along) = axis(s)?;
            Some((at?, along))
        });
        let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
        let Some((at, along)) = round else {
            let long = (b - a).length();
            return Ok(Frame::toward_first(a, b - a, &[Vec3::X, Vec3::Y])
                .map(|frame| Self::Line { frame, long }));
        };
        let p = curve.point(interval.mid());
        let foot = at + along * (p - at).dot(along);
        let radius = (p - foot).length();
        let turned = if closed {
            None
        } else {
            let Some(frame) = Frame::new(foot, along, a - foot) else {
                return Ok(None);
            };
            turned(curve, interval, &frame, reader)?.map(|[lo, hi]| {
                let (s, c) = fmath::sin_cos(0.5 * (lo + hi));
                let middle = frame.x().as_vec() * c + frame.y().as_vec() * s;
                (middle, 0.5 * (hi - lo))
            })
        };
        let (middle, half) = turned.map_or((p - foot, None), |(m, half)| (m, Some(half)));
        Ok(Frame::new(foot, along, middle).map(|frame| Self::Rim {
            frame,
            radius,
            half,
        }))
    }

    /// The frame it is told in.
    const fn frame(&self) -> &Frame {
        let (Self::Line { frame, .. } | Self::Rim { frame, .. }) = self;
        frame
    }

    /// Whether the whole of a piece is `reach` away or more, or past the ends.
    /// By enclosures: a place too many is near, never one missed. At the ends themselves there is no
    /// foot past them.
    fn clear(
        &self,
        edge: &Framed,
        at: [f64; 2],
        [x, y, z]: [[f64; 2]; 3],
        reach: f64,
        zone: f64,
    ) -> bool {
        let mid = Vec3::new(0.5 * (x[0] + x[1]), 0.5 * (y[0] + y[1]), 0.0);
        let out = mid.length();
        // the spans toward the piece's middle and square to that: what bounds its distance from the
        // frame's axis closest
        let toward = if out > 0.0 {
            mid * (1.0 / out)
        } else {
            Vec3::X
        };
        let ahead = edge.along(at, toward);
        let aside = edge.along(at, Vec3::new(-toward.y, toward.x, 0.0));
        let aside = aside[0].abs().max(aside[1].abs());
        let least = ahead[0].max(0.0);
        match self {
            Self::Line { long, .. } => least >= reach || z[1] <= zone || z[0] >= long - zone,
            Self::Rim { radius, half, .. } => {
                let most = length(ahead[1].abs().max(ahead[0].abs()), aside);
                let across = (least - radius).max(radius - most).max(0.0);
                let up = z[0].max(-z[1]).max(0.0);
                if length(across, up) >= reach {
                    return true;
                }
                let Some(half) = half else {
                    return false;
                };
                let wide = 0.5 * length(x[1] - x[0], y[1] - y[0]);
                let middle = [0.5 * (x[0] + x[1]), 0.5 * (y[0] + y[1])];
                let from = length(middle[0], middle[1]);
                if from <= wide {
                    return false;
                }
                let turned = fmath::atan2(middle[1], middle[0]).abs();
                turned - fmath::asin(wide / from) >= half - zone / radius
            }
        }
    }
}

/// The length of (`a`, `b`).
fn length(a: f64, b: f64) -> f64 {
    (a * a + b * b).sqrt()
}

/// The most pieces the angle of an open rim is followed in.
const TURNS: usize = 256;

/// The range of the angle `curve` runs through over `interval` about the `z` of `frame`, from its `x`,
/// where the curve starts. Each step is a piece proved to stay within a quarter turn of one direction
/// either way, so that the angle between its ends is the one it turns by, however fast the parameter
/// runs; the ends of the steps are the range's, within a quarter turn, and those of a circle's own arc
/// exactly. `None` where the pieces do not come so short: then nothing of the rim is told past its ends.
fn turned(
    curve: &Curve,
    interval: &Extent1d,
    frame: &Frame,
    reader: &mut Reader<'_>,
) -> Result<Option<[f64; 2]>, InsertError> {
    reader.pay(1 + units(poles(curve)))?;
    let Some(edge) = Framed::of(curve, *interval, frame) else {
        return Ok(None);
    };
    let place = |t: f64| {
        let p = edge.curve().point(t);
        Vec3::new(p.x, p.y, 0.0)
    };
    let mut left = parts(curve, [interval.min(), interval.max()], SPANS);
    left.reverse();
    let (mut swept, mut range, mut read) = (0.0, [0.0_f64; 2], 0);
    while let Some([a, b]) = left.pop() {
        read += 1;
        reader.pay(spans_met(curve, a, b))?;
        let m = 0.5 * (a + b);
        let one_way =
            (place(m).normalized()).is_some_and(|n| edge.along([a, b], n.as_vec())[0] > 0.0);
        if one_way {
            let (p, q) = (place(a), place(b));
            swept += fmath::atan2(p.x * q.y - p.y * q.x, p.dot(q));
            range = [range[0].min(swept), range[1].max(swept)];
            continue;
        }
        if read >= TURNS || !(a < m && m < b) {
            return Ok(None);
        }
        left.push([m, b]);
        left.push([a, m]);
    }
    Ok(Some(range))
}

/// Whether two radii with their distances are one size, by their rounding.
fn alike(a: [f64; 2], b: [f64; 2]) -> bool {
    a.iter()
        .zip(b)
        .all(|(x, y)| (x - y).abs() <= 1e-9 * y.abs())
}

impl Read {
    /// One more ask to build, `given`'s.
    fn push(&mut self, given: usize, ask: BlendAsk) {
        self.asks.push(ask);
        self.given.push(given);
    }

    /// `asks`, each the ask given at its place, whose edges in `sizes` were asked at the first of
    /// their two sizes and are built at the second ([`crate::touching`]).
    pub(crate) fn in_ratio(
        asks: Vec<BlendAsk>,
        sizes: BTreeMap<EdgeId, [f64; 2]>,
        others: BTreeSet<EdgeId>,
    ) -> Self {
        Self {
            given: (0..asks.len()).collect(),
            asks,
            kinds: sizes.keys().map(|&e| (e, Kind::Chamfer)).collect(),
            sizes,
            others,
            sampled: BTreeSet::new(),
            mark: None,
        }
    }

    /// Whether a width at a corner was asked.
    pub(crate) fn has_widths(&self) -> bool {
        self.kinds.values().any(|k| *k == Kind::Width)
    }

    /// The edges at a corner asked by a width, built as a radius or as asked, and that width, mm.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(crate) fn widths(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BTreeMap<EdgeId, f64>, InsertError> {
        let mut out = BTreeMap::new();
        for ask in &self.asks {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1 + ask.edges.len() as u64)?;
            for &e in &ask.edges {
                if self.kinds.get(&e) != Some(&Kind::Width) {
                    continue;
                }
                let own = Asked::of(ask).map(Asked::mm);
                let read = self.sizes.get(&e).map(|s| s[0]);
                out.extend(read.or(own).map(|w| (e, w)));
            }
        }
        Ok(out)
    }

    /// `made` with each face's ask the index in the asks given, and the debt of the edges read as a
    /// distance on samples on their faces.
    pub(crate) fn made(&self, mut made: Blended, cx: &mut Cx<'_>) -> Blended {
        for m in &mut made.made {
            m.ask = self.given.get(m.ask).copied().unwrap_or(m.ask);
        }
        let Some(sampled) = self.mark.filter(|_| !self.sampled.is_empty()) else {
            return made;
        };
        let mark = cx.scratch.owed_mark();
        let on = |m: &&crate::MadeFace| self.sampled.contains(&m.edge());
        let faces = (made.made.iter().filter(on)).map(crate::MadeFace::face);
        let faces: BTreeSet<FaceId> = faces.collect();
        for &face in &faces {
            cx.settle_mark(sampled, Some(Entity::Face(face)));
        }
        if faces.is_empty() {
            cx.settle_mark(sampled, None);
        }
        let warned = settle(&mut made.done.body, cx.scratch, mark);
        let warnings = &mut made.done.report.warnings;
        warnings.extend(warned);
        warnings.sort();
        warnings.dedup();
        made
    }

    /// What a size named for `edge` is measured in. An edge of no ask (one joined or cut on the
    /// way) is one of the asks', and is told where they are all of one kind, asked and built at one
    /// size.
    fn said(&self, edge: EdgeId) -> Said {
        if let Some((s, kind)) = self.sizes.get(&edge).zip(self.kinds.get(&edge)) {
            return Said::Read(*kind, *s);
        }
        if self.others.contains(&edge) {
            return Said::Own;
        }
        let mut kinds = self.kinds.values();
        let mut all = self.sizes.values();
        match (kinds.next(), all.next()) {
            (Some(&kind), Some(&first))
                if self.others.is_empty()
                    && kinds.all(|k| *k == kind)
                    && all.all(|s| alike(*s, first)) =>
            {
                Said::Read(kind, first)
            }
            _ => Said::Unknown,
        }
    }

    /// `size`, named for `edge` as an ask's size, in the measure asked; 0 (no size named) where it
    /// can't be told.
    fn asked(&self, edge: EdgeId, size: f64) -> f64 {
        match self.said(edge) {
            Said::Read(_, [asked, built]) => size * asked / built,
            Said::Own => size,
            Said::Unknown => 0.0,
        }
    }

    /// `size`, which a refusal names for `edge` as the radius of a round and the distance of a
    /// chamfer, in radii: a round's as it is.
    fn radius(&self, edge: EdgeId, size: f64) -> f64 {
        match self.said(edge) {
            Said::Read(Kind::Width, _) => size,
            _ => self.asked(edge, size),
        }
    }

    /// `e` as the refusal of the asks given: each ask its index there, and each size it names in the
    /// measure it is named in for them, an ask's own or a radius.
    pub(crate) fn refused(&self, e: InsertError) -> InsertError {
        let mut e = asks_as_given(e, &self.given);
        self.radii(&mut e);
        e
    }

    /// [`Read::refused`] of a plan of asks each at its place.
    pub(crate) fn plan_refused(&self, mut e: PlanError) -> PlanError {
        self.plan_radii(&mut e);
        e
    }

    /// [`Read::refused`] of a trace on its own.
    pub(crate) fn trace_refused(&self, mut e: TraceError) -> TraceError {
        self.trace_radii(&mut e);
        e
    }

    /// The sizes `e` names, as the asks given name them.
    fn radii(&self, e: &mut InsertError) {
        e.names(&mut |name| match name {
            Name::TooLarge(edge, fits, site) => {
                *fits = self.asked(edge, *fits);
                if let Some(site) = site {
                    site.from = site.from.map(|s| self.asked(edge, s)).filter(|&s| s > 0.0);
                }
            }
            Name::TooSmall(edge, fits) => *fits = self.asked(edge, *fits),
            Name::Beside(edge, fits) => *fits = Length::from_mm(self.asked(edge, fits.mm())),
            Name::Plan(e) => self.plan_radii(e),
            Name::Roll(RollWhy::StripBelowResolution {
                edge,
                fits: Some(fits),
                ..
            }) => *fits = self.asked(*edge, *fits),
            Name::Geom(cause) => match cause {
                GeomError::Grazes { edge, fits, .. }
                | GeomError::PastSideEdge { edge, fits, .. }
                | GeomError::OverflowsSideEdge { edge, fits, .. }
                | GeomError::PassesOverEndFace { edge, fits, .. } => {
                    *fits = self.radius(*edge, *fits);
                }
                GeomError::EndsCross {
                    edge, size, fits, ..
                } => self.in_proportion(*edge, size, fits),
                GeomError::RollOn { cause } => self.trace_radii(cause),
                _ => {}
            },
            Name::Carried(carried) | Name::Alone(carried) => self.radii(carried),
            // a round's radius is one already where it breaks through
            Name::Crossing(_)
            | Name::Edge(_)
            | Name::Corner(_)
            | Name::Fill(_)
            | Name::Turn(_)
            | Name::Over(_)
            | Name::Roll(_)
            | Name::Boss(_) => {}
        });
    }

    /// The sizes a plan's refusal names, as the asks given name them.
    fn plan_radii(&self, e: &mut PlanError) {
        match e {
            PlanError::IntoThePart { edge, fits, .. } => *fits = self.asked(*edge, *fits),
            PlanError::Trace { cause, .. } | PlanError::Read { cause, .. } => {
                self.trace_radii(cause);
            }
            _ => {}
        }
    }

    /// `size`, the asked one of `edge` in whatever measure the refusal has it (a distance, or the
    /// offset of its ball), and `fits` beside it, as radii: the radius asked, and `fits` in
    /// proportion.
    fn in_proportion(&self, edge: EdgeId, size: &mut f64, fits: &mut f64) {
        match self.said(edge) {
            Said::Read(Kind::Chamfer, [r, _]) if *size > 0.0 => {
                *fits *= r / *size;
                *size = r;
            }
            Said::Read(..) | Said::Own => {}
            Said::Unknown => *fits = 0.0,
        }
    }

    /// The sizes a trace's refusal names, as radii.
    fn trace_radii(&self, cause: &mut TraceError) {
        match cause {
            TraceError::TooTight {
                edge,
                offset,
                fits,
                below,
                ..
            } => {
                let before = *offset;
                self.in_proportion(*edge, offset, fits);
                if let Some(b) = below
                    && before > 0.0
                {
                    *b *= *offset / before;
                }
            }
            TraceError::BallFolds { edge, radius, fits } => {
                self.in_proportion(*edge, radius, fits.as_mut().unwrap_or(&mut 0.0));
            }
            TraceError::RailBelowResolution {
                edge,
                fits,
                point_size,
                ..
            } => {
                *fits = self.radius(*edge, *fits);
                *point_size = self.radius(*edge, *point_size);
            }
            TraceError::RailPastAxis { edge, fits }
            | TraceError::OffsetCollapses { edge, fits, .. } => {
                *fits = self.radius(*edge, *fits);
            }
            TraceError::RollsPastEnd { edge, fits, .. } => {
                *fits = fits.map(|f| self.radius(*edge, f)).filter(|&f| f > 0.0);
            }
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests;
