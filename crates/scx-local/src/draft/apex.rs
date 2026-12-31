// Written for solidcorex. Apache-2.0.
//! At the limiting draft of a round-ended prism the far cap meets each cone
//! in a point. There is no intersection curve to trace. Identify the vertices
//! on that rim before writing the new rulings. The remaining straight sides
//! of the cap bound a smaller polygon, coincide along a ridge, or disappear.
//!
//! The route is chosen from the body and the draft before anything is built, and asks two
//! lengths, each against the resolution. A cap that is left, a pole at or past it, goes only where
//! it is narrower than the resolution by more than its reading may be off: one exactly that wide
//! stays (D190). Poles short of the cap leave none, and may be up to the resolution short of it
//! along the pull. Beyond either the ordinary replacement decides. Within them the asked angle and
//! the closing one cannot be told apart, and the walls take the closing angle: the sliver between
//! is recorded and named by a [`WarningKind::FeatureRemoved`] warning on each cone. Only where both
//! lengths are nothing but rounding ([`NIL`]) is the asked angle kept, and nothing said.
//!
//! All of it is read from the body's own fixed rim. Where on the neutral plane its origin lies
//! says nothing of the draft, a coordinate square to the pull nothing of a height, and one along
//! it nothing of where an axis stands: the poles that become one tip are held to each apart.
//! No arc speaks for the others: the lengths are the worst over all. And the walls are read in the
//! order of the body, not of the picks: a sum or a difference taken in another order rounds to
//! another number, and at the limit that would decide.
//! And only walls whose stored axes are one line get one tip, however large the coordinates.

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::{join, root};
use scx_brep::op::{Cx, Done, Removal, Removed, Report, Warning, WarningKind};
use scx_brep::{Brep, Draft, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::{Curve, CurveError, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::predicates::cross_is_zero;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{DraftAngle, Drafted, Move, Pull, made_each, stated_each};
use crate::error::{LocalDefect, LocalError};

/// The part of a zone a rim or a gap at the cap is under where it is rounding alone.
const NIL: f64 = 1e-3;

/// What the roundings of a coordinate's making come to, of its size.
const GRAIN: f64 = 64.0 * f64::EPSILON;

/// What a stored number's own rounding and one step taken with it come to, of its size.
const STEP: f64 = 4.0 * f64::EPSILON;

/// The part of a zone the poles that become one tip may lie apart, however large the coordinates.
/// Two axes further apart are two.
const ONE: f64 = 1.0 / 16.0;

/// What the recognition reads, a unit a use or a wall, on the caller's budget.
pub(super) struct Reading<'a> {
    pub(super) budget: &'a mut Budget,
    pub(super) stop: &'a Stop,
}

impl Reading<'_> {
    fn pay(&mut self, units: usize) -> Result<(), LocalError> {
        self.stop.check().map_err(|_| LocalError::Stopped)?;
        let units = u64::try_from(units).unwrap_or(u64::MAX);
        Ok(self.budget.charge(units).map_err(CurveError::Exhausted)?)
    }

    /// A poll inside a walk already paid for: `None` once stopped. The flag stays set, so the
    /// next `pay` says so.
    fn on(&self) -> Option<()> {
        self.stop.check().ok()
    }
}

/// The draft that closes `body`'s cap, or `None` where none does: the one asked, or the one
/// within the resolution of it (module docs).
// perf: a draft with a cone among its walls reads their edges once, and one within the
// resolution of closing once more, with its walls made again. The unit a use is paid for in
// `rims` covers the few sums made on its arc after; the first use is prepaid at listing.
pub(super) fn closing(
    body: &Brep,
    with: &[(FaceId, Surface)],
    d: &Pull,
    read: &mut Reading<'_>,
) -> Result<Option<Closing>, LocalError> {
    if !with.iter().any(|(_, s)| matches!(s, Surface::Cone(_)))
        || d.dir.cross(d.normal).length() > 1e-12
    {
        return Ok(None);
    }
    // All that follows reads the walls in this order (module docs): no pick comes first. Each is
    // paid for before it is listed, with its first use, which `rims` then reads.
    let mut walls = BTreeMap::new();
    for (f, s) in with {
        read.pay(1)?;
        walls.insert(*f, matches!(s, Surface::Cone(_)));
    }
    let zone = body.resolution().zone().mm();
    let Some(rims) = rims(body, &walls, d, read)? else {
        return Ok(None);
    };
    // The walls it closes hold the pull before (`walls`), so the asked angle is their lean,
    // whatever it is measured from.
    let asked = d.angle.radians();
    let slope = fmath::tan(asked.abs());
    let ends = rims.ends(slope, asked.abs());
    // A top as wide as the resolution at any arc, or not told from one that is, is the ordinary
    // replacement's, whatever that makes of it: a residual that rounds to nothing is told too.
    // So is a pole further short of the cap, which leaves no top at all.
    if 2.0 * ends.widest >= zone || ends.short > zone {
        return Ok(None);
    }
    let rounding = GRAIN * rims.radius[1] + slope * rims.along;
    let exact = ends.off <= rounding.min(NIL * zone) && ends.short.max(ends.past) <= NIL * zone;
    // One angle for all the walls, by the middle of the arcs' radii and heights.
    let [radius, height] = [rims.radius, rims.height].map(|[lo, hi]| lo + (hi - lo) / 2.0);
    let angle = if exact {
        asked
    } else {
        fmath::atan2(radius, height).copysign(asked)
    };
    // About the fixed rim itself, so nothing of the neutral plane's origin is in the walls.
    let near = Pull {
        angle: DraftAngle::FromPull(angle),
        origin: rims.foot,
        ..*d
    };
    read.pay(walls.len())?;
    let faces: Vec<FaceId> = walls.into_keys().collect();
    let (stated, not) = stated_each(body, &faces, &near, read.budget, read.stop)?;
    if !not.is_empty() {
        return Ok(None);
    }
    let (with, moves, _, _) = made_each(
        body,
        stated,
        &near,
        &BTreeMap::new(),
        (&mut *read.budget, read.stop),
    )?;
    let shape = arranged(body, &with, &near, &rims, read)?;
    Ok(shape.map(|shape| Closing {
        shape,
        with,
        moves,
        angle,
        sliver: (!exact).then(|| rims.sliver(rims.film(&ends, fmath::tan(angle.abs())))),
    }))
}

/// The rims of the walls asked, read before any new surface is placed.
struct Rims {
    /// The vertex of the fixed rim whose id is least.
    foot: Point3,
    /// The closing arcs, each its radius and the height of its centre over `foot` along the pull.
    arcs: Vec<[f64; 2]>,
    /// The least and the greatest of those radii and of those heights.
    radius: [f64; 2],
    height: [f64; 2],
    /// How far the ends of the fixed rim are from one height.
    feet: f64,
    /// What rounding leaves of a length along the pull here, and of one across it, mm.
    along: f64,
    across: f64,
    /// The length of the fixed rim, an upper bound.
    base: Ivl,
}

/// What the walls leave at the cap at the angle asked: the worst over all the closing arcs, so no
/// arc speaks for another, and none for having been read first.
#[derive(Debug)]
struct Ends {
    /// The greatest radius left at an arc, by as much more as it may be off: negative where every
    /// pole is past the reach of that.
    widest: f64,
    /// The greatest radius left or passed, as read.
    off: f64,
    /// The furthest a pole is short of the cap along the pull, and past it.
    short: f64,
    past: f64,
}

impl Rims {
    fn ends(&self, slope: f64, angle: f64) -> Ends {
        let mut ends = Ends {
            widest: f64::NEG_INFINITY,
            off: 0.0,
            short: 0.0,
            past: 0.0,
        };
        for &[radius, height] in &self.arcs {
            let left = radius - slope * height;
            let doubt = self.doubt([radius, height], slope, angle);
            ends.widest = ends.widest.max(left + doubt);
            ends.off = ends.off.max(left.abs());
            let short = height - radius / slope;
            ends.short = ends.short.max(short);
            ends.past = ends.past.max(-short);
        }
        ends
    }

    /// How far the radius left at an arc, `radius - slope * height`, may be off: the two lengths
    /// as stored and the slope of the angle each to [`STEP`], and the foot of the fixed rim that
    /// is not the arc's own. Not the wide [`GRAIN`], by which no far cap could be told narrow.
    fn doubt(&self, [radius, height]: [f64; 2], slope: f64, angle: f64) -> f64 {
        let stored = self.along * (STEP / GRAIN) + self.feet;
        let turn = (1.0 + slope * slope) * angle * height;
        STEP * (radius + turn) + slope * stored
    }

    /// The most the walls as asked and as closed at `slope` may part at an arc: what the asked one
    /// leaves there or passes, and what the closed one does, whose slope is that of all.
    fn film(&self, ends: &Ends, slope: f64) -> f64 {
        let angle = fmath::atan(slope);
        let closed = self.ends(slope, angle);
        let doubt = |[r, h]: &[f64; 2]| self.doubt([*r, *h], slope, angle);
        let doubt = self.arcs.iter().map(doubt).fold(0.0, f64::max);
        ends.off + closed.off + 2.0 * doubt
    }

    /// The film between the walls as asked and as closed: nowhere thicker than `film`, since
    /// both turn about the fixed rim, and no section of either is longer round than that rim.
    fn sliver(&self, film: f64) -> Removed {
        let [r, h] = [self.radius, self.height].map(|x| Ivl::from(x[1]));
        let area = (self.base * (r * r + h * h).sqrt()).hi;
        Removed {
            how: Removal::Collapsed,
            area,
            bound: (Ivl::from(area) * Ivl::from(film)).hi,
            owed: None,
        }
    }
}

/// The least and the greatest of `a` and `x`.
fn range(a: Option<[f64; 2]>, x: f64) -> [f64; 2] {
    a.map_or([x; 2], |[lo, hi]| [lo.min(x), hi.max(x)])
}

/// The size of `p` along unit `n`, each coordinate at its own share: one square to `n` has none.
fn seen(p: Point3, n: Vec3) -> f64 {
    (p.x * n.x).abs() + (p.y * n.y).abs() + (p.z * n.z).abs()
}

/// The size of `p` square to unit `n`, each coordinate at its own share: one along `n` has none.
fn aside(p: Point3, n: Vec3) -> f64 {
    let share = |c: f64| (1.0 - c * c).max(0.0).sqrt();
    (p.x * share(n.x)).abs() + (p.y * share(n.y)).abs() + (p.z * share(n.z)).abs()
}

/// Read from `walls`, each with whether it becomes a cone, in the body's order. The first use of
/// each is paid for already, the others here.
/// `None` where the walls' arcs away from the fixed rim are not of one radius at one height, any
/// two to a zone, or the fixed rim is not on the neutral plane.
fn rims(
    body: &Brep,
    walls: &BTreeMap<FaceId, bool>,
    d: &Pull,
    read: &mut Reading<'_>,
) -> Result<Option<Rims>, LocalError> {
    let zone = body.resolution().zone().mm();
    let mut top: Vec<(f64, Point3)> = Vec::new();
    let mut foot: Option<(VertexId, Point3)> = None;
    let (mut from, mut feet) = (None, None);
    let (mut along, mut across) = (0.0_f64, 0.0_f64);
    let mut base = Ivl::from(0.0);
    let mut low = 0.0_f64;
    for (&id, &round) in walls {
        for (i, u) in body.face(id).ok_or_else(defect)?.uses().enumerate() {
            read.pay(usize::from(i > 0))?;
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Ok(None);
            };
            let ends = [e.start(), e.end()].map(scx_brep::Vertex::point);
            let h = ends.map(|p| (p - d.origin).dot(d.normal).abs());
            for p in ends {
                along = along.max(seen(p, d.dir));
                across = across.max(aside(p, d.dir));
            }
            if h[0] <= zone && h[1] <= zone {
                low = low.max(h[0]).max(h[1]);
                let from = *from.get_or_insert(ends[0]);
                for v in [e.start(), e.end()] {
                    if foot.is_none_or(|(id, _)| v.id() < id) {
                        foot = Some((v.id(), v.point()));
                    }
                    feet = Some(range(feet, (v.point() - from).dot(d.dir)));
                }
                base = base
                    + match curve {
                        Curve::Circle(c) => {
                            let Some(period) = c.domain().period() else {
                                return Ok(None);
                            };
                            let turn = (Ivl::from(interval.max()) - Ivl::from(interval.min()))
                                / Ivl::from(period);
                            // the double is below the number
                            let tau = Ivl::new(TAU, TAU.next_up());
                            turn * tau * Ivl::from(c.radius().mm())
                        }
                        _ => Ivl::from((ends[1] - ends[0]).length()),
                    };
                continue;
            }
            if let (Curve::Circle(c), true) = (curve, round) {
                top.push((c.radius().mm(), c.frame().origin()));
            }
        }
    }
    let (Some((_, foot)), Some(feet)) = (foot, feet) else {
        return Ok(None);
    };
    let height = |o: Point3| (o - foot).dot(d.dir).abs();
    let arcs: Vec<_> = top.into_iter().map(|(r, o)| [r, height(o)]).collect();
    let mut all = None;
    for &[r, h] in &arcs {
        let (radius, height) = all.map_or((None, None), |(r, h)| (Some(r), Some(h)));
        all = Some((range(radius, r), range(height, h)));
    }
    let Some((radius, height)) = all else {
        return Ok(None);
    };
    if [radius, height].iter().any(|[lo, hi]| hi - lo > zone) {
        return Ok(None);
    }
    let size = radius[1].max(height[1]);
    let (along, across) = (GRAIN * (along + size), GRAIN * (across + size));
    // The fixed rim keeps its curves, so it has to be the walls' line on the neutral plane, as
    // far as an origin away from the body tells where that is.
    let off = along + 8.0 * f64::EPSILON * seen(d.origin, d.normal);
    Ok((low <= off.min(zone)).then_some(Rims {
        foot,
        arcs,
        radius,
        height,
        feet: feet[1] - feet[0],
        along,
        across,
        base,
    }))
}

/// Walls that meet at their cap, on the surfaces they take.
pub(super) struct Closing {
    shape: Shape,
    pub(super) with: Vec<(FaceId, Surface)>,
    pub(super) moves: Vec<(FaceId, Move)>,
    pub(super) angle: f64,
    sliver: Option<Removed>,
}

/// Each closing arc keeps one endpoint at the pole. A ridge keeps one edge.
struct Shape {
    cap: FaceId,
    hole: Option<usize>,
    arcs: BTreeSet<EdgeId>,
    tips: BTreeMap<VertexId, (VertexId, Point3)>,
    ridge: Option<(EdgeId, EdgeId, bool)>,
    lines: BTreeSet<EdgeId>,
}

/// Only a whole loop of a plane cap, opposite the fixed rim. Every corner
/// must belong to a closing arc, so no unrelated plane intersection moves.
/// What the walls sweep over on the way is the caller's to look for.
fn arranged(
    body: &Brep,
    with: &[(FaceId, Surface)],
    d: &Pull,
    rims: &Rims,
    read: &mut Reading<'_>,
) -> Result<Option<Shape>, LocalError> {
    // The walls' uses, and at most as many again of the cap's rim and of the walls' corners.
    let mut uses = 0;
    for (id, _) in with {
        read.pay(1)?;
        uses += body.face(*id).ok_or_else(defect)?.uses().count();
    }
    read.pay(uses.saturating_mul(2))?;
    let found = walls(body, with, d, rims, read);
    read.pay(0)?;
    let Some(found) = found else {
        return Ok(None);
    };
    // The cap may have any number of other loops.
    let Some(face) = body.face(found.cap) else {
        return Ok(None);
    };
    let mut ring = None;
    for l in face.loops() {
        read.pay(1)?;
        for u in l.uses() {
            read.pay(1)?;
            if found.arcs.contains(&u.edge().id()) {
                ring = Some(l.index());
                break;
            }
        }
        if ring.is_some() {
            break;
        }
    }
    let shape = ring.and_then(|ring| found.closed(body, with, ring, read));
    read.pay(0)?;
    Ok(shape)
}

/// The stored axis of a wall before its draft: a point of it and its direction.
#[derive(Clone, Copy)]
struct Axis {
    o: Point3,
    z: Vec3,
}

/// An arc that closes: its ends, its cone's pole and its wall's axis.
type Closed = ([VertexId; 2], Point3, Axis);

impl Axis {
    /// Whether the two are one line by their stored numbers: one direction, either way round,
    /// and a separation that is exactly along it. Two that are merely as close as roundings of
    /// one centre could have left them are two: nothing in the body says that they were one.
    /// Along `z` this is `x` and `y` equal, wherever on the axis each centre stands.
    ///
    /// The cross product is decided from the stored numbers with all their residuals, so it is
    /// shown to be zero, not only not told from it: how far along a leaning axis a centre stands
    /// neither joins two axes nor parts one.
    fn is_one_with(&self, other: &Self) -> bool {
        (other.z == self.z || other.z == -self.z)
            && (other.o == self.o || cross_is_zero(self.o, other.o, self.z))
    }
}

/// What the walls have at the cap.
struct Found {
    cap: FaceId,
    arcs: BTreeSet<EdgeId>,
    tips: BTreeMap<VertexId, (VertexId, Point3)>,
    lines: BTreeSet<EdgeId>,
    top: Vec<EdgeId>,
}

/// The walls one by one: each from the fixed rim to one cap, the pole of each cone on it.
fn walls(
    body: &Brep,
    with: &[(FaceId, Surface)],
    d: &Pull,
    rims: &Rims,
    read: &Reading<'_>,
) -> Option<Found> {
    let zone = body.resolution().zone().mm();
    let height = |p: Point3| (p - d.origin).dot(d.dir);
    // How far a pole made here may stand off its arc's centre, along the pull and across it.
    let along = (NIL * zone + 2.0 * rims.along).min(zone);
    let across = (NIL * zone + 2.0 * rims.across).min(zone);
    let mut cap = None;
    let mut arcs = BTreeSet::new();
    let mut closed: Vec<Closed> = Vec::new();
    let mut lines = BTreeSet::new();
    let mut top = Vec::new();
    let mut base = None;
    let selected: BTreeSet<_> = with.iter().map(|w| w.0).collect();
    for (id, surface) in with {
        let wall = body.face(*id)?;
        if wall.loops().len() != 1 {
            return None;
        }
        let pole = match (wall.surface(), surface) {
            (Surface::Cylinder(w), Surface::Cone(c)) => {
                let axis = Axis {
                    o: w.frame().origin(),
                    z: w.frame().z().as_vec(),
                };
                Some((c.pole().point, axis))
            }
            (Surface::Plane(_), Surface::Plane(_)) => None,
            _ => return None,
        };
        let mut has_base = false;
        let mut has_top = false;
        for u in wall.uses() {
            read.on()?;
            let e = u.edge();
            let EdgeShape::Curve { curve, .. } = e.shape() else {
                return None;
            };
            let a = e.start().point();
            let b = e.end().point();
            let [lo, hi] = [a, b].map(|p| height(p).abs() <= zone);
            if lo != hi {
                if !matches!(curve, Curve::Line(_))
                    || (a - b).cross(d.dir).length() > zone
                    || !e.fins().all(|f| selected.contains(&f.face))
                {
                    return None;
                }
                lines.insert(e.id());
                continue;
            }
            let other = e.fins().find(|f| f.face != *id)?.face;
            let Surface::Plane(p) = body.face(other)?.surface() else {
                return None;
            };
            if p.frame().z().as_vec().cross(d.dir).length() > 1e-12 {
                return None;
            }
            if lo {
                if !matches!(
                    (curve, pole),
                    (Curve::Circle(_), Some(_)) | (Curve::Line(_), None)
                ) {
                    return None;
                }
                if base.replace(other).is_some_and(|old| old != other) {
                    return None;
                }
                has_base = true;
                continue;
            }
            if cap.replace(other).is_some_and(|old| old != other) {
                return None;
            }
            has_top = true;
            match (curve, pole) {
                (Curve::Circle(c), Some((point, axis))) => {
                    let off = point - c.frame().origin();
                    let up = off.dot(d.dir);
                    if up.abs() > along || (off - d.dir * up).length() > across {
                        return None;
                    }
                    closed.push((e.ends(), point, axis));
                    arcs.insert(e.id());
                }
                (Curve::Line(_), None) => {
                    top.push(e.id());
                    lines.insert(e.id());
                }
                _ => return None,
            }
        }
        if !has_base || !has_top {
            return None;
        }
    }
    Some(Found {
        cap: cap?,
        arcs,
        tips: tips(
            &closed,
            d.dir,
            [along, across].map(|w| w.min(ONE * zone)),
            read,
        )?,
        lines,
        top,
    })
}

/// The one tip of each run of arcs that share an end, whichever walls they are on: the end first
/// met in the body's order, at its arc's pole. `None` where the poles of the run are further than
/// `within` from one another, along the pull `dir` or across it (the diagonal of their box), or
/// where its wall's stored axis is not that one's ([`Axis::is_one_with`]): the arcs are about two
/// axes.
fn tips(
    arcs: &[Closed],
    dir: Vec3,
    within: [f64; 2],
    read: &Reading<'_>,
) -> Option<BTreeMap<VertexId, (VertexId, Point3)>> {
    let mut at = BTreeMap::new();
    let mut first = Vec::new();
    let mut sets = Vec::new();
    for (ends, pole, axis) in arcs {
        read.on()?;
        let [a, b] = ends.map(|v| {
            *at.entry(v).or_insert_with(|| {
                first.push((v, *pole, *axis));
                sets.push(sets.len());
                sets.len() - 1
            })
        });
        join(&mut sets, a, b);
    }
    let mut out = BTreeMap::new();
    let mut axes = BTreeMap::new();
    for (&v, &i) in &at {
        read.on()?;
        let &(keep, pole, axis) = first.get(root(&mut sets, i))?;
        out.insert(v, (keep, pole));
        axes.insert(v, axis);
    }
    // Along the pull, and each coordinate of what is across it: least and greatest in each run.
    let mut spread: BTreeMap<VertexId, [Option<[f64; 2]>; 4]> = BTreeMap::new();
    for (ends, pole, axis) in arcs {
        read.on()?;
        let &(keep, tip) = out.get(&ends[0])?;
        if !axes.get(&ends[0])?.is_one_with(axis) {
            return None;
        }
        let off = *pole - tip;
        let up = off.dot(dir);
        let side = off - dir * up;
        let run = spread.entry(keep).or_default();
        for (at, x) in run.iter_mut().zip([up, side.x, side.y, side.z]) {
            *at = Some(range(*at, x));
        }
    }
    for run in spread.into_values() {
        read.on()?;
        let [up, x, y, z] = run.map(|at| at.map_or(0.0, |[lo, hi]| hi - lo));
        if up > within[0] || Vec3::new(x, y, z).length() > within[1] {
            return None;
        }
    }
    Some(out)
}

impl Found {
    /// The shape left where loop `ring` of the cap is all the walls' own.
    fn closed(
        self,
        body: &Brep,
        with: &[(FaceId, Surface)],
        ring: usize,
        read: &Reading<'_>,
    ) -> Option<Shape> {
        let zone = body.resolution().zone().mm();
        let Self {
            cap,
            arcs,
            tips,
            mut lines,
            top,
        } = self;
        let face = body.face(cap)?;
        let ring = face.loops().find(|l| l.index() == ring)?;
        if ring.uses().len() != arcs.len() + top.len()
            || !ring
                .uses()
                .all(|u| read.on().is_some() && tips.contains_key(&u.start().id()))
            || (ring.index() == 0 && face.loops().len() != 1)
            || (ring.index() != 0 && !top.is_empty())
        {
            return None;
        }
        for (id, surface) in with {
            if let Surface::Plane(p) = surface {
                for u in body.face(*id)?.uses() {
                    read.on()?;
                    let point = tips
                        .get(&u.start().id())
                        .map_or_else(|| u.start().point(), |v| v.1);
                    if (point - p.frame().origin()).dot(*p.frame().z()).abs() > zone {
                        return None;
                    }
                }
            }
        }
        let ends = |e| {
            let [a, b] = body.edge(e)?.ends();
            Some([tips.get(&a)?.0, tips.get(&b)?.0])
        };
        // Every straight side must retain a positive length and direction.
        // The ruled strip then cannot turn inside out before the limiting cap.
        for &e in &top {
            read.on()?;
            let edge = body.edge(e)?;
            let [a, b] = ends(e)?;
            let old = edge.end().point() - edge.start().point();
            let new = tips.get(&b)?.1 - tips.get(&a)?.1;
            if old.dot(new) <= zone * old.length() || old.cross(new).length() > zone * old.length()
            {
                return None;
            }
        }
        let ridge = match top.as_slice() {
            [one, two] => {
                let [a, b] = ends(*one)?;
                let other = ends(*two)?;
                if a == b || (other != [a, b] && other != [b, a]) {
                    return None;
                }
                lines.remove(two);
                Some((*one, *two, other == [b, a]))
            }
            [_] => return None,
            _ => None,
        };
        Some(Shape {
            cap,
            hole: (ring.index() != 0).then_some(ring.index()),
            arcs,
            tips,
            ridge,
            lines,
        })
    }
}

fn defect() -> LocalError {
    LocalDefect::Boundary.into()
}

impl Closing {
    /// The cap a closed hole's tip stands on, inside it.
    pub(super) fn met(&self) -> Option<FaceId> {
        self.shape.hole.map(|_| self.shape.cap)
    }

    pub(super) fn build(&self, body: &Brep, cx: &mut Cx<'_>) -> Result<Done<Drafted>, LocalError> {
        let mut draft = body.edit();
        let warnings = self.sliver.map_or_else(Vec::new, |sliver| {
            draft.note_removed(sliver);
            let closed = |s: &Surface| matches!(s, Surface::Cone(_));
            let how = sliver.how;
            self.with
                .iter()
                .filter(|w| closed(&w.1))
                .map(|w| Warning {
                    entity: Entity::Face(w.0),
                    kind: WarningKind::FeatureRemoved { how },
                })
                .collect()
        });
        let mut budget = cx.budget();
        self.shape
            .write(body, &self.with, &mut draft, &mut budget, cx)?;
        let (made, changes) = draft
            .finish(cx.doc)
            .map_err(|u| LocalDefect::Finish(u.cause))?;
        Ok(Done::new(
            made,
            changes,
            Report::new(warnings, Vec::new(), Vec::new(), budget.used()),
        ))
    }
}

impl Shape {
    fn write(
        &self,
        body: &Brep,
        with: &[(FaceId, Surface)],
        draft: &mut Draft,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), LocalError> {
        let unit = Extent1d::new(0.0, 1.0).ok_or_else(defect)?;
        for (&v, &(keep, p)) in &self.tips {
            if v == keep {
                draft.vertex_mut(v).ok_or_else(defect)?.point = p;
            }
        }
        for &e in &self.lines {
            let edge = body.edge(e).ok_or_else(defect)?;
            let [(a, p), (b, q)] = [edge.start(), edge.end()].map(|v| {
                self.tips
                    .get(&v.id())
                    .copied()
                    .unwrap_or_else(|| (v.id(), v.point()))
            });
            let geom = draft.edge_mut(e).ok_or_else(defect)?;
            geom.ends = [a, b];
            geom.shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(p, q - p)?),
                interval: unit,
            };
        }
        let mut dropped = self.arcs.clone();
        let cap = body.face(self.cap).ok_or_else(defect)?;
        for (id, surface) in with
            .iter()
            .map(|(f, s)| (*f, s))
            .chain([(self.cap, cap.surface())])
        {
            cx.stop.check().map_err(|_| LocalError::Stopped)?;
            if id == self.cap
                && let Some(index) = self.hole
            {
                // All other loops keep their pcurves, even a non-analytic outer trim.
                draft
                    .edit_face(id, |f| {
                        f.loops.remove(index);
                    })
                    .ok_or_else(defect)?;
                continue;
            }
            let mut rings = Vec::new();
            for ring in body.face(id).ok_or_else(defect)?.loops() {
                let mut uses = Vec::new();
                let mut collapsed = false;
                for u in ring.uses() {
                    let e = u.edge().id();
                    if self.arcs.contains(&e) {
                        if id != self.cap && !collapsed {
                            let tip = self.tips.get(&u.start().id()).ok_or_else(defect)?.0;
                            let geom = draft.edge_mut(e).ok_or_else(defect)?;
                            geom.shape = EdgeShape::Collapsed;
                            geom.ends = [tip, tip];
                            dropped.remove(&e);
                            uses.push((e, Sense::Forward));
                            collapsed = true;
                        }
                        continue;
                    }
                    if let Some((one, two, reverse)) = self.ridge {
                        if id == self.cap {
                            continue;
                        }
                        if e == two {
                            uses.push((
                                one,
                                if reverse {
                                    u.sense().reversed()
                                } else {
                                    u.sense()
                                },
                            ));
                            continue;
                        }
                    }
                    uses.push((e, u.sense()));
                }
                if !uses.is_empty() {
                    rings.push(uses);
                }
            }
            if rings.is_empty() {
                draft.remove_face(id).ok_or_else(defect)?;
            } else {
                let loops = draft
                    .exact_loops(surface, &rings, cx.doc)
                    .map_err(LocalDefect::Pcurves)?;
                draft
                    .edit_face(id, |f| {
                        f.surface = surface.clone();
                        f.loops = loops;
                    })
                    .ok_or_else(defect)?;
            }
        }
        for e in dropped {
            draft.remove_edge(e).ok_or_else(defect)?;
        }
        // Two sides are the one ridge, and the ends of an arc the one tip: merged, not removed,
        // so whatever names either finds it.
        if let Some((one, two, _)) = self.ridge {
            draft.merge_edge(two, one).ok_or_else(defect)?;
        }
        let tips = self.tips.iter().map(|(&v, &(keep, _))| (v, keep));
        let merges: Vec<_> = tips.filter(|(v, keep)| v != keep).collect();
        crate::merge::pairs(draft, &merges, budget, cx.stop)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    /// A post of radius 5 and height 10, its wall in `n` pieces.
    fn post(n: u32) -> Brep {
        let doc = Document::default();
        let on = |k: u32| {
            let (s, c) = fmath::sin_cos(TAU * f64::from(k % n) / f64::from(n));
            Point2::new(5.0 * c, 5.0 * s)
        };
        let arc = |k| Segment::arc(Point2::new(0.0, 0.0), on(k), on(k + 1), Sense::Forward);
        let region = Region::new((0..n).map(arc).collect(), vec![], doc.resolution()).unwrap();
        let mm = Length::from_mm;
        let span = scx_make::Span::new(mm(0.0), mm(10.0));
        scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// Whether the round walls of `body` close at `slope` up from `foot`.
    fn closes(body: &Brep, foot: Point3, slope: f64) -> bool {
        asked_from(body, foot, slope, u64::MAX, false)
            .0
            .unwrap()
            .is_some()
    }

    /// Whether the walls of `body` close at `slope` on a grant of `limit` units, and what the
    /// reading spent.
    fn asked(
        body: &Brep,
        slope: f64,
        limit: u64,
        halted: bool,
    ) -> (Result<Option<usize>, LocalError>, u64) {
        asked_from(body, Point3::ORIGIN, slope, limit, halted)
    }

    /// [`asked`] about the plane of `foot`.
    fn asked_from(
        body: &Brep,
        foot: Point3,
        slope: f64,
        limit: u64,
        halted: bool,
    ) -> (Result<Option<usize>, LocalError>, u64) {
        let pull = Pull {
            normal: Vec3::Z,
            origin: foot,
            dir: Vec3::Z,
            angle: DraftAngle::FromPull(fmath::atan(slope)),
            tol: body.resolution().xsect().mm(),
        };
        let wall = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        let walls: Vec<_> = body.faces().filter(wall).map(scx_brep::Face::id).collect();
        let (mut free, go) = (Budget::unlimited(), Stop::new());
        let (stated, not) = stated_each(body, &walls, &pull, &mut free, &go).unwrap();
        assert!(not.is_empty());
        let with = made_each(body, stated, &pull, &BTreeMap::new(), (&mut free, &go))
            .unwrap()
            .0;
        let (mut budget, stop) = (Budget::new(limit), Stop::new());
        if halted {
            stop.set();
        }
        let mut read = Reading {
            budget: &mut budget,
            stop: &stop,
        };
        let got = closing(body, &with, &pull, &mut read);
        let tips = |c: Closing| {
            c.shape
                .tips
                .values()
                .map(|t| t.0)
                .collect::<BTreeSet<_>>()
                .len()
        };
        (got.map(|c| c.map(tips)), budget.used())
    }

    /// A top exactly as wide as the resolution is not taken for a point, on whichever side of it
    /// the rounding of the two lengths leaves it (D190). One narrower by 1e-9 mm is.
    #[test]
    fn a_top_as_wide_as_the_resolution_is_left() {
        let doc = Document::default();
        let half = doc.resolution().zone().mm() / 2.0;
        let mm = Length::from_mm;
        let mut small = 0;
        for z in [0.0, 0.1, -1234.567, 1e5 + 0.3] {
            for (r, h) in [
                (5.0, 10.0),
                (5.0, 100.0),
                (3.3, 7.7),
                (0.7, 0.9),
                (12.1, 4.3),
            ] {
                let foot = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
                let body = scx_make::cylinder(&foot, mm(r), mm(h), &mut PlainCx::new().cx(&doc))
                    .unwrap()
                    .body;
                let ask = |left: f64| {
                    let slope = (r - left) / h;
                    // what the plain comparison would have read
                    let top = body.vertices().map(|v| v.point().z).fold(z, f64::max);
                    let read = 2.0 * (r - fmath::tan(fmath::atan(slope)) * (top - z));
                    (closes(&body, foot.origin(), slope), read)
                };
                let (closed, read) = ask(half);
                assert!(!closed, "{z} {r} {h}");
                small += usize::from(read < 2.0 * half);
                assert!(!ask(half + 1e-9).0, "{z} {r} {h}");
                for left in [half - 1e-9, 1e-6, 0.0, -1e-7] {
                    assert!(ask(left).0, "{z} {r} {h} {left}");
                }
            }
        }
        assert!(small > 0);
    }

    /// Residuals that round to nothing are no proof of a point: these lengths leave 6.1e-6, more
    /// than half the resolution, and both read as zero (t2 1362B).
    #[test]
    fn a_residual_that_rounds_to_nothing_is_still_held_to_its_doubt() {
        let zone = Document::default().resolution().zone().mm();
        let (h, r) = (68_719_476_738.0, 72_155_450_574.900_01_f64);
        let angle = fmath::atan(1.05);
        let slope = fmath::tan(angle);
        let lone = |r: f64, h: f64| Rims {
            foot: Point3::ORIGIN,
            arcs: vec![[r, h]],
            radius: [r; 2],
            height: [h; 2],
            feet: 0.0,
            along: GRAIN * (h + r.max(h)),
            across: GRAIN * r.max(h),
            base: Ivl::from(TAU * r),
        };
        let far = lone(r, h).ends(slope, angle);
        assert_eq!((far.off, far.short, far.past), (0.0, 0.0, 0.0));
        assert!(2.0 * far.widest >= zone, "{far:?}");
        let near = lone(10.5, 10.0).ends(slope, angle);
        assert!(near.off < 1e-14 && 2.0 * near.widest < 1e-12, "{near:?}");
    }

    /// Two stored axes are one line only where their numbers say so: a separation of one step of
    /// a coordinate is one, and where along an axis its centre stands says nothing (t2 1359D, 1359S).
    #[test]
    fn axes_a_step_apart_are_two() {
        let axis = |x: f64, y: f64, h: f64, z: Vec3| Axis {
            o: Point3::new(x, y, h),
            z,
        };
        let one = |a: Axis, b: Axis| {
            let got = a.is_one_with(&b);
            assert_eq!(b.is_one_with(&a), got);
            got
        };
        let (n22, n24, n29) = (4_194_304.0, 16_777_216.0, 536_870_912.0);
        for far in [0.0, n22, n24, n29, 2.0 * n29] {
            for gap in [0.0, 1e-7, 4e-7, 5e-7, 1e-6_f64] {
                let [x, y] = [far - gap / 2.0, far + gap / 2.0];
                for h in [0.0, 10.0, n29] {
                    for z in [Vec3::Z, -Vec3::Z] {
                        let got = one(axis(x, 0.0, 0.0, Vec3::Z), axis(y, 0.0, h, z));
                        assert_eq!(got, x == y, "{far} {gap} {h}");
                        let [p, q] = [-gap / 2.0, gap / 2.0];
                        let got = one(axis(p, far, 0.0, Vec3::Z), axis(q, far, h, z));
                        assert_eq!(got, gap == 0.0, "{far} {gap} {h}");
                    }
                }
            }
        }
        // a leaning axis: itself, a step beside itself, and a centre far along it, both where the
        // stored numbers are exactly on it and where they were rounded off it
        let lean = Vec3::new(0.6, 0.0, 0.8);
        let at = |k: f64| axis(1.0 + 0.6 * k, 2.0, 3.0 + 0.8 * k, lean);
        let own = at(0.0);
        assert!(one(own, own) && one(own, Axis { o: own.o, z: -lean }));
        assert!(!one(own, axis(1.0, 2.0_f64.next_up(), 3.0, lean)));
        assert!(one(own, at(n29)) && !one(own, at(1.0 / 3.0)));
        // one step of X beside the axis, at its origin and 2^23 along it, where an interval of
        // the cross product holds zero (t2 1359S)
        let step = 1.0 / f64::from(1_u32 << 30);
        for k in [0.0, 2.0 * n22] {
            for z in [lean, -lean] {
                let first = axis(0.0, 0.0, 0.0, lean);
                assert!(one(first, axis(0.6 * k, 0.0, 0.8 * k, z)));
                assert!(!one(first, axis(0.6 * k + step, 0.0, 0.8 * k, z)));
            }
        }
        let turned = Vec3::new(0.6_f64.next_up(), 0.0, 0.8);
        assert!(!one(
            own,
            Axis {
                o: own.o,
                z: turned
            }
        ));
    }

    /// The walls are paid for as they are listed, before any is read: also where the first of them
    /// ends the reading, and where only the last asked is a cone. With no cone there is no list.
    #[test]
    fn the_list_of_the_walls_is_paid_as_it_is_made() {
        let doc = Document::default();
        let read = |body: &Brep, with: &[(FaceId, Surface)], limit: u64, halted: bool| {
            let pull = Pull {
                normal: Vec3::Z,
                origin: Point3::ORIGIN,
                dir: Vec3::Z,
                angle: DraftAngle::FromPull(fmath::atan(0.5)),
                tol: doc.resolution().xsect().mm(),
            };
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            if halted {
                stop.set();
            }
            let mut read = Reading {
                budget: &mut budget,
                stop: &stop,
            };
            let got = closing(body, with, &pull, &mut read).map(|c| c.is_some());
            (got, budget.used())
        };
        let spent = |got: Result<bool, LocalError>| {
            matches!(
                got,
                Err(LocalError::Defect(LocalDefect::Curve(
                    CurveError::Exhausted(_)
                )))
            )
        };
        let walls = |body: &Brep| -> Vec<(FaceId, Surface)> {
            let all = body.faces().map(|f| (f.id(), f.surface().clone()));
            all.filter(|w| !matches!(w.1, Surface::Plane(_))).collect()
        };
        let (n, units) = (64, 64_u64);
        let post = post(n);
        let round = walls(&post);
        let picked: Vec<_> = round.iter().map(|w| w.0).collect();
        let cone = crate::draft::draft_faces(
            &post,
            &picked,
            &scx_surface::Plane::new(Frame::WORLD),
            scx_num::vector3d::UnitVec3::Z,
            DraftAngle::FromPull(fmath::atan(0.5)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        // the walls of a pointed post end at a collapsed edge: the first wall read declines
        let mut pointed = walls(&cone);
        assert_eq!((round.len(), pointed.len()), (64, 64));
        // one cone among the walls, asked last
        let mut late = round.clone();
        late[63].1 = pointed[0].1.clone();
        for turned in [false, true] {
            if turned {
                pointed.reverse();
            }
            let (got, used) = read(&cone, &pointed, u64::MAX, false);
            assert!(!got.unwrap());
            assert!((units..units + 4).contains(&used), "{used}");
            assert!(read(&cone, &pointed, used, false).0.is_ok());
            assert!(spent(read(&cone, &pointed, used - 1, false).0));
        }
        for (body, with) in [(&cone, &pointed), (&post, &late)] {
            for short in [0, 10, units - 1] {
                let (got, used) = read(body, with, short, false);
                // one unit more than granted: the first wall not paid for ends it
                assert!(spent(got) && used == short + 1, "{short} {used}");
            }
            let (got, used) = read(body, with, u64::MAX, true);
            assert!(matches!(got, Err(LocalError::Stopped)) && used == 0);
        }
        let (got, used) = read(&post, &round, 0, false);
        assert!(!got.unwrap() && used == 0);
    }

    /// A rim in many pieces closes at one tip, for work that grows as the pieces do, charged
    /// where it closes and where it does not. A unit short is an exhausted budget, and a stop
    /// is a stop.
    #[test]
    fn a_rim_in_many_pieces_is_read_at_a_charge() {
        let mut spent = Vec::new();
        for n in [16, 64] {
            let body = post(n);
            let (got, used) = asked(&body, 0.5, u64::MAX, false);
            assert_eq!(got.unwrap(), Some(1));
            let (open, less) = asked(&body, 0.4, u64::MAX, false);
            assert_eq!(open.unwrap(), None);
            assert!(less >= 4 * u64::from(n) && less < used);
            for (slope, all) in [(0.5, used), (0.4, less)] {
                assert!(asked(&body, slope, all, false).0.is_ok());
                let (short, _) = asked(&body, slope, all - 1, false);
                let short = short.unwrap_err();
                assert!(
                    matches!(
                        short,
                        LocalError::Defect(LocalDefect::Curve(CurveError::Exhausted(_)))
                    ),
                    "{short:?}"
                );
                let (halted, _) = asked(&body, slope, all, true);
                assert!(matches!(halted, Err(LocalError::Stopped)));
            }
            spent.push(used);
        }
        assert!(
            matches!(spent.as_slice(), [a, b] if *b <= 4 * a),
            "{spent:?}"
        );
    }
}
