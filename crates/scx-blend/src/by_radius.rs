// Written for solidcorex. Apache-2.0.
//! A chamfer by a radius asked as the equal distances it stands back (row `PF11637`).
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
//! **A round by the width of its chord** (scx issue 2698) is read likewise, as the radius it has:
//! [`Size::ChordWidth`] with [`Section::Circle`] at one angle `a` is the ball of radius
//! `w / (2 cos(a/2))`, the same solid. The routes of corners and setbacks know that ball, and
//! none for a ball whose radius follows the angle. The ball it is stands on the same two conditions:
//! the angle is one all along, and no foot rolls on over a smooth edge, where the next face's angle
//! would give another radius. Edges that meet are read so only where all of them get one radius
//! ([`Reader::one_ball`]): a corner of edges at two angles keeps the width. A width is read so only
//! where the blend as asked is refused at a corner because its size is no radius
//! ([`crate::insert::as_said`]): every route that takes a width keeps it. What is built from the
//! radius stands only where no far edge comes in: a round that keeps its width and one that keeps its
//! radius end on such an edge at two sizes.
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

use crate::edge_reach::{Framed, PIECES, knots_met, parts, poles, spans_met};
use crate::geom::GeomError;
use crate::insert::{InsertError, asks_as_given};
use crate::keep_features::stored;
use crate::wedge::Sides;
use crate::{BlendAsk, Blended, Chamfer, PlanError, RollWhy, Size, TraceError};
use scx_brep::op::{Cx, settle};

mod sampled;

/// What the feet may move by, as a share of the resolution, for one distance to be the chamfer
/// asked; and how near two distances of one ask are to be built as one.
const ONE_DISTANCE: f64 = 1e-3;

/// The asks read as equal distances or as radii, and what puts the answer back (module docs).
pub(crate) struct Read {
    /// The asks to build.
    pub(crate) asks: Vec<BlendAsk>,
    /// Each one's index in the asks given.
    given: Vec<usize>,
    /// The size asked and the one built of each edge read so: a radius and a distance, or a width and
    /// a radius.
    sizes: BTreeMap<EdgeId, [f64; 2]>,
    /// The edges asked and not read so, their sizes in the measure they were asked in.
    others: BTreeSet<EdgeId>,
    /// Those of `sizes` with an edge beside them taken for sharp by three readings.
    sampled: BTreeSet<EdgeId>,
    /// The mark of that reading; `None` where it may not be made.
    mark: Option<Mark>,
}

/// What the size named for an edge is measured in.
enum Said {
    /// Another measure than the one asked: the size asked, and the one built.
    Other([f64; 2]),
    /// As it was asked.
    Own,
    /// An edge of no ask, beside asks of more than one measure.
    Unknown,
}

/// The two asks read in another measure (module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// A chamfer by a radius, read as an equal distance.
    Chamfer,
    /// A round by the width of its chord, read as a radius.
    Width,
}

impl Kind {
    /// The size and section asked for `x`.
    const fn asked(self, x: f64) -> (Size, Section) {
        let x = Length::from_mm(x);
        match self {
            Self::Chamfer => (Size::Radius(x), Section::Chord),
            Self::Width => (Size::ChordWidth(x), Section::Circle),
        }
    }

    /// The size built for `x`.
    const fn built(self, x: f64) -> Size {
        let x = Length::from_mm(x);
        match self {
            Self::Chamfer => Size::Chamfer(Chamfer::Equal(x)),
            Self::Width => Size::Radius(x),
        }
    }
}

/// Which of the two `ask` is, a width where `widths` are read, and its size; `None` for any other.
fn other_measure(ask: &BlendAsk, widths: bool) -> Option<(Kind, f64)> {
    let (kind, x) = match (&ask.size, ask.section) {
        (Size::Radius(r), Section::Chord) => (Kind::Chamfer, r.mm()),
        (Size::ChordWidth(w), Section::Circle) if widths => (Kind::Width, w.mm()),
        _ => return None,
    };
    (x.is_finite() && x > 0.0).then_some((kind, x))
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

/// What the edges of one request are read with.
struct Reader<'a> {
    body: &'a Brep,
    /// Whether rounds by a width are read too.
    widths: bool,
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

/// `asks` with each chamfer by a radius that is one of equal distances read as that, and each round by a
/// width that has one radius as that, where `widths` are read; `None` where none is.
///
/// perf: PF11637: for a chamfer by a radius or a round by a width only, two normals an edge, the edges of its two faces
/// enclosed against it and the normals along those near it, and one recognition for each NURBS face
/// beside one. A request without one costs nothing.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn read(
    body: &Brep,
    asks: &[BlendAsk],
    widths: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Read>, InsertError> {
    if asks.iter().all(|a| other_measure(a, widths).is_none()) {
        return Ok(None);
    }
    let mut reader = Reader::new(body, budget, cx);
    reader.widths = widths;
    reader.asks(asks)
}

/// Whether `e` refuses a corner of rounds because a size there is no one radius.
pub(crate) const fn no_radius(e: &InsertError) -> bool {
    matches!(
        e,
        InsertError::ViaSetback {
            why: crate::SetbackWhy::SizeNotRadius,
            ..
        }
    )
}

/// Whether a far edge had a say in `made`: a ball that rests on one, or a pick not honoured as asked.
pub(crate) fn met_a_far_edge(made: &Blended) -> bool {
    use scx_brep::op::WarningKind::PickNotHonoured;
    (made.made.iter()).any(|m| matches!(m.blend, crate::MadeBlend::OnEdge(_)))
        || (made.done.report.warnings.iter()).any(|w| matches!(w.kind, PickNotHonoured { .. }))
}

/// `asks` with a chamfer's edge that an equal ask names already left out of the later one, and an ask
/// left with none left out with it, each with its index: one pick, as the blend reads it. `None` for a
/// request the blend refuses as it was given: an ask of no edge, or an edge asked at two sizes. Read
/// apart, the sizes of such an edge would be one, whichever came last.
fn one_size_each(
    asks: &[BlendAsk],
    widths: bool,
    pay: &mut impl FnMut(u64) -> Result<(), InsertError>,
) -> Result<Option<Vec<(usize, BlendAsk)>>, InsertError> {
    let mut first: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut out = Vec::with_capacity(asks.len());
    for (i, ask) in asks.iter().enumerate() {
        pay(1)?;
        if ask.edges.is_empty() {
            return Ok(None);
        }
        let ball = other_measure(ask, widths).is_some();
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
            body,
            widths: false,
            zone: cx.doc.resolution().approx().mm(),
            sides: BTreeMap::new(),
            sample: may_read(cx.settings.proofs),
            on_samples: BTreeSet::new(),
            alike: BTreeMap::new(),
            walks: BTreeMap::new(),
            budget,
            stop: cx.stop,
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
        let Some(asks) = one_size_each(asks, reader.widths, &mut |n| reader.pay(n))? else {
            return Ok(None);
        };
        let mut sizes: BTreeMap<EdgeId, [f64; 2]> = BTreeMap::new();
        let mut others = BTreeSet::new();
        let (mut left, mut widths) = (Vec::new(), Vec::new());
        for (_, ask) in &asks {
            reader.pay(1)?;
            let asked = other_measure(ask, reader.widths);
            for &e in &ask.edges {
                reader.pay(1)?;
                let d = match asked {
                    Some((kind, x)) => reader.built(e, kind, x)?.map(|d| [x, d]),
                    None => None,
                };
                if let Some(s) = d {
                    sizes.insert(e, s);
                } else {
                    others.insert(e);
                    if asked.is_some() {
                        left.push(e);
                    }
                }
                if d.is_some() && matches!(asked, Some((Kind::Width, _))) {
                    widths.push(e);
                }
            }
        }
        // an edge that keeps the ball keeps it for every edge read here that it meets, and theirs
        let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        for &e in sizes.keys() {
            reader.pay(1)?;
            for v in ends(body, e) {
                at.entry(v).or_default().push(e);
            }
        }
        for e in widths {
            if !reader.one_ball(e, &sizes, &at)? {
                sizes.remove(&e);
                others.insert(e);
                left.push(e);
            }
        }
        while let Some(e) = left.pop() {
            reader.pay(1)?;
            for v in ends(body, e) {
                for met in at.remove(&v).into_iter().flatten() {
                    reader.pay(1)?;
                    if sizes.remove(&met).is_some() {
                        others.insert(met);
                        left.push(met);
                    }
                }
            }
        }
        if sizes.is_empty() {
            return Ok(None);
        }
        let near = ONE_DISTANCE * reader.zone;
        let mut sampled = core::mem::take(&mut reader.on_samples);
        sampled.retain(|e| sizes.contains_key(e));
        let widths = reader.widths;
        let mut out = Read {
            asks: Vec::with_capacity(asks.len()),
            given: Vec::with_capacity(asks.len()),
            sizes,
            others,
            sampled,
            mark: reader.sample,
        };
        for (i, ask) in asks {
            reader.pay(1 + ask.edges.len() as u64)?;
            let Some((kind, _)) = other_measure(&ask, widths) else {
                out.push(i, ask);
                continue;
            };
            for (d, edges) in by_size(&ask.edges, &out.sizes, near) {
                let size = d.map_or_else(|| ask.size.clone(), |d| kind.built(d));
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
fn region(f: Face<'_>, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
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

    /// Whether every other edge read here that `e`, a round by a width, meets has its radius.
    fn one_ball(
        &mut self,
        e: EdgeId,
        sizes: &BTreeMap<EdgeId, [f64; 2]>,
        at: &BTreeMap<VertexId, Vec<EdgeId>>,
    ) -> Result<bool, InsertError> {
        let near = ONE_DISTANCE * self.zone;
        let Some(&[_, r]) = sizes.get(&e) else {
            return Ok(true);
        };
        for v in ends(self.body, e) {
            for met in at.get(&v).into_iter().flatten() {
                self.pay(1)?;
                if sizes.get(met).is_some_and(|&[_, q]| (q - r).abs() > near) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// The size to build `e` with for the `asked` one of `kind`: how far back from it the ball touches
    /// both its faces, or the ball's radius. Where that is one distance along straight sections all
    /// along the edge, and on those faces (module docs).
    fn built(&mut self, e: EdgeId, kind: Kind, asked: f64) -> Result<Option<f64>, InsertError> {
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
        let (size, section) = kind.asked(asked);
        let Ok(at) = size.at_wedge(e, [f, g], wedge, section) else {
            return Ok(None);
        };
        let r = at.offsets[0];
        let near = ONE_DISTANCE * self.zone;
        // faces that go on into each other, or fold onto each other, leave no distance
        let Some(d) = Some(at.setbacks[0]).filter(|d| d.is_finite() && *d > near) else {
            return Ok(None);
        };
        let planes = matches!((&s, &t), (Surface::Plane(_), Surface::Plane(_)));
        if !(planes && s_off + t_off <= 0.0 && self.exact([f, g])) {
            // the nets off their forms, and the sections off straight lines
            let off = (s_off + t_off) / fmath::sin(wedge).abs() + bend * d * d;
            let half = fmath::sin(0.5 * wedge);
            // the feet of one ball, and the radius of one width
            let moves = |most: f64| {
                let feet = moves(r, wedge, most)?;
                let hi = 0.5 * (wedge + most);
                Some(match kind {
                    Kind::Chamfer => feet,
                    Kind::Width => feet.max(r * most * fmath::tan(hi)),
                })
            };
            let left = near - off - moves(most).unwrap_or(f64::INFINITY);
            // half of what is left, shared by the two
            let share = match kind {
                Kind::Chamfer => left * half * half / (4.0 * r),
                Kind::Width => left * half * half * fmath::cos(0.5 * wedge) / (4.0 * r),
            };
            if !(left > 0.0 && share > 0.0) {
                return Ok(None);
            }
            let Some(a) = self.lean(f, share)? else {
                return Ok(None);
            };
            let Some(b) = self.lean(g, share)? else {
                return Ok(None);
            };
            if !moves(most + a + b).is_some_and(|x| x + off <= near) {
                return Ok(None);
            }
        }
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
        Ok(Some(match kind {
            Kind::Chamfer => d,
            Kind::Width => r,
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
    /// way) is one of the asks', and is told where they all have one radius and one distance.
    fn said(&self, edge: EdgeId) -> Said {
        if let Some(s) = self.sizes.get(&edge) {
            return Said::Other(*s);
        }
        if self.others.contains(&edge) {
            return Said::Own;
        }
        let mut all = self.sizes.values();
        match all.next() {
            Some(&first) if self.others.is_empty() && all.all(|s| alike(*s, first)) => {
                Said::Other(first)
            }
            _ => Said::Unknown,
        }
    }

    /// `size`, named for `edge`, in the measure asked; 0 (no size named) where it can't be told.
    fn radius(&self, edge: EdgeId, size: f64) -> f64 {
        match self.said(edge) {
            Said::Other([r, d]) => size * r / d,
            Said::Own => size,
            Said::Unknown => 0.0,
        }
    }

    /// `e` as the refusal of the asks given: each ask its index there, and each size it names for
    /// an edge read in another measure in the one asked.
    pub(crate) fn refused(&self, e: InsertError) -> InsertError {
        let mut e = asks_as_given(e, &self.given);
        self.radii(&mut e);
        e
    }

    /// The sizes `e` names, as radii.
    fn radii(&self, e: &mut InsertError) {
        match e {
            InsertError::TooLarge { edge, fits, .. }
            | InsertError::TooSmall { edge, fits, .. }
            | InsertError::Plan(PlanError::IntoThePart { edge, fits, .. }) => {
                *fits = self.radius(*edge, *fits);
            }
            InsertError::Unrolled {
                why:
                    RollWhy::StripBelowResolution {
                        edge,
                        fits: Some(fits),
                        ..
                    },
                ..
            } => *fits = self.radius(*edge, *fits),
            InsertError::Plan(PlanError::Trace { cause, .. } | PlanError::Read { cause, .. }) => {
                self.trace_radii(cause);
            }
            InsertError::Geom { cause, .. } => match cause {
                GeomError::PastSideEdge { edge, fits, .. }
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
            InsertError::EndFaces { cause, .. } => self.radii(cause),
            InsertError::RailsCross { rolled, .. }
            | InsertError::MixedRounds { rolled, .. }
            | InsertError::MixedOfFourEdges { rolled, .. } => {
                if let Some(rolled) = rolled {
                    self.radii(rolled);
                }
            }
            _ => {}
        }
    }

    /// `size`, the asked one of `edge` in whatever measure the refusal has it (a distance, or the
    /// offset of its ball), and `fits` beside it, in the measure asked: the size asked, and `fits` in
    /// proportion.
    fn in_proportion(&self, edge: EdgeId, size: &mut f64, fits: &mut f64) {
        match self.said(edge) {
            Said::Other([r, _]) if *size > 0.0 => {
                *fits *= r / *size;
                *size = r;
            }
            Said::Other(_) | Said::Own => {}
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
            TraceError::BallFolds {
                edge,
                radius,
                fits: Some(fits),
            } => self.in_proportion(*edge, radius, fits),
            TraceError::RailBelowResolution {
                edge,
                fits,
                point_size,
                ..
            } => {
                *fits = self.radius(*edge, *fits);
                *point_size = self.radius(*edge, *point_size);
            }
            TraceError::RailPastAxis { edge, fits } => *fits = self.radius(*edge, *fits),
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests;
