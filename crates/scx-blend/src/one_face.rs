// Written for solidcorex. Apache-2.0.
//! A sharp edge with one face on both its sides, the face parted in two for the blend and made
//! one again after (rows `PF9583`, `PF9605`).
//!
//! A wall drawn as one curve whose ends meet at an angle (a teardrop's outline extruded, a
//! closed profile with one corner turned about an axis) is one face that comes round to
//! itself: the edge where it closes has a fin of that face on each side. The blend names what
//! lies beside an edge by its face: which rail lies on it, which face a rail runs on to, which
//! of two rounds ends beside it. Of such an edge one name is both sides, and each of those
//! answers takes one side's normal, rail or neighbour for the other's.
//!
//! **Here** ([`part`]), decided before any blend, from the body alone: the face is cut along a
//! parameter line of its surface between the two sides ([`cut`]), so each side of the edge is a
//! face of its own, on its own piece of the surface (the parameters kept). The blend then runs
//! once, on that body, as on a part whose wall was drawn as two curves, and [`whole`] takes the
//! line out again: the pieces go back on the one surface, are merged across it, and the edges it
//! cut in two are one again. An asked edge that closes on itself is blended on its own two parts
//! of its curve: an end continued past the crease would run round the whole. Nothing is moved:
//! the edge and the face's own closing stay where they are, and a cut line is no feature of the
//! solid (rows `PF2374`, `PF2375`, ruled 12-08).
//!
//! **Which edges.** An edge of exactly two fins on one face, sharp by the reading every asked
//! edge has ([`decide_sides`], each side read on its own end of the surface), that is asked, or
//! that ends where an asked edge does and turns by more than the blend's reach shows within the
//! zone ([`crate::join_gap::behind`]). A closed surface's own smooth seam is none, and is left to
//! its own routes; a cylinder, cone, sphere or torus closes on itself in no other way. The pin
//! takes a wall's seam as the side edge of a closed rim's corner
//! (`SmFilletNx1ClosedCorner::MakeCornerTopology`) and refuses the round of the edge itself
//! (`CalcFilletIntSideFace`).
//!
//! **Where the line lies.** On the side of the wall away from the edge: at the parameter, clear
//! of the wall's vertices, whose point is farthest from the edge's middle. Two contacts of a
//! ball rolling on the two sides meet nowhere before the ball has no more room, so for a round
//! that fits each stays on its own side of the far point of a wall that opens and closes once.
//! Which places are tried first is by samples; that a line parts the face is proved
//! ([`crossings`]): every trim of every loop is walked by enclosures, the line meets the outer
//! loop at two places and no other loop, and each trim keeps to one side of it from there on.
//! Each crossing is kept as the stretch of the trim it is proved to be in, and all of that is held
//! to the place the edge is cut at, in space ([`lands`]). A line not proved is not taken, and with
//! none left the face is not parted.
//!
//! **Taken out again.** Line by line, the last one first, each read through what the blend and
//! the lines taken out before it did ([`undo`]). A line of which a part is left refuses the
//! blend ([`OneFaceError::Remains`]): the body would have an edge nobody drew. A face is parted
//! once ([`OneFaceError::Again`]).
//!
//! **Unequal chamfers.** A chamfer that measures its first distance along the parted face
//! measures it along the piece beside each edge; on the parted edge itself, where the face is
//! on both sides, along the side whose fin runs with the edge.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Face, FaceId, FaceRecord,
    LoopRecord, Origin, Refusal, SplitError, Use, UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Definition, Generator, Procedural, Revolution, Surface};

use crate::chain::{Reading, TANGENCY_TOL, curve_of, decide_sides};
use crate::corner::{BlendOptions, EdgeTurn, SetBack};
use crate::plan::BlendAsk;
use crate::{Blended, Chamfer, InsertError, MadeFace, Size};

/// Why a face on both sides of an asked edge was not parted for the blend, or not made one
/// again after it ([`InsertError::OneFace`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum OneFaceError {
    /// The face's surface is neither a net nor a turned one, or no line of it between the edge's
    /// two sides is proved to cross the face from boundary to boundary once, clear of every
    /// other trim.
    NoLine,
    /// The face was parted already for another sharp edge it is on both sides of.
    Again,
    /// An edge the line crosses was not cut there.
    Cut(SplitError),
    /// The two pieces were not merged again.
    Merge(Refusal),
    /// A part of the line between the two pieces is left on the blended body, or a piece on a
    /// surface that is not the face's.
    Remains,
}

impl OneFaceError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoLine | Self::Again | Self::Merge(_) | Self::Remains => ErrorKind::Unsupported,
            Self::Cut(e) => e.kind(),
        }
    }
}

impl core::fmt::Display for OneFaceError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NoLine => write!(f, "no line of its surface parts the edge's two sides"),
            Self::Cut(e) => write!(
                f,
                "an edge the line between the edge's two sides crosses is not cut: {e}"
            ),
            Self::Again => write!(f, "it is parted for another such edge already"),
            Self::Merge(e) => write!(f, "its two pieces are not merged again: {e}"),
            Self::Remains => write!(f, "the line that parted it is not all gone after the blend"),
        }
    }
}

impl scx_brep::Located for OneFaceError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoLine | Self::Again | Self::Cut(_) | Self::Merge(_) | Self::Remains => {
                Vec::new()
            }
        }
    }
}

/// One face parted: its surface, the pieces with the surface each was put on, and the edge
/// between them, each named on the body every line is cut on.
#[derive(Clone)]
struct Line {
    face: FaceId,
    surface: Surface,
    pieces: [(FaceId, Surface); 2],
    /// The edge between them, and its curve.
    edge: EdgeId,
    curve: Curve,
    /// The vertices the line made on the face's boundary, each on an edge it cut in two.
    ends: Vec<VertexId>,
    /// The asked edges cut in two, each with its curve and the part of it the edge was put on.
    curves: Vec<(EdgeId, Curve, Curve)>,
}

/// The body with each such face parted (module docs), and what the blend on it needs.
pub(crate) struct Parted {
    /// The body.
    pub body: Brep,
    /// What parting it changed.
    changes: Changes,
    /// The asks on it.
    pub asks: Vec<BlendAsk>,
    /// The place of each of `asks` among the asks given.
    places: Vec<usize>,
    /// The options on it.
    pub opts: BlendOptions,
    lines: Vec<Line>,
    /// Each piece of a cut edge and the edge it is of.
    of: BTreeMap<EdgeId, EdgeId>,
}

impl Parted {
    /// Changes recorded when parting faces, used to map normalized entity IDs back to caller IDs.
    #[must_use]
    pub(crate) const fn changes(&self) -> &Changes {
        &self.changes
    }
}

/// How many samples between the two sides the line is placed by.
const PLACES: u32 = 64;

/// The allowance the reading is charged to, and the caller's stop, asked at each charge.
struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Meter<'_> {
    fn spend(&mut self, units: u64) -> Result<(), InsertError> {
        self.stop.check().map_err(|_| InsertError::Stopped)?;
        self.budget.charge(units).map_err(InsertError::Exhausted)
    }
}

/// Why [`cut`] did not part a face.
enum Uncut {
    /// The face stays whole, and the blend may still answer for it.
    Whole(FaceId, OneFaceError),
    /// The operation ends.
    Ends(InsertError),
}

impl From<InsertError> for Uncut {
    fn from(e: InsertError) -> Self {
        Self::Ends(e)
    }
}

/// [`Parted`] of `body` for `asks`; `None` where no asked edge is one, or ends at one, of the
/// module docs. A face that only stands beside an asked edge's end and does not part is left as
/// it is: the blend answers for it as before. The work is charged to `budget`: a unit for each
/// place read, for each stretch of a trim enclosed, and for each place a crossing is narrowed by.
///
/// # Errors
///
/// [`InsertError::OneFace`] where the face on both sides of an asked edge is not parted;
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
// perf: PF9583: the edges at each asked edge's ends read once for one of two fins on one face,
// and each such read for its two normals, again after each face parted; where one is a crease,
// one line of the face placed by 49 points and each tried proved against all its trims, one
// draft, and a merge and a join after the blend
pub(crate) fn part(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Parted>, InsertError> {
    let mut meter = Meter {
        budget,
        stop: cx.stop,
    };
    let mut out: Option<Parted> = None;
    let mut left: BTreeSet<EdgeId> = BTreeSet::new();
    loop {
        let found = {
            let (on, asks) = out
                .as_ref()
                .map_or((body, asks), |p| (&p.body, p.asks.as_slice()));
            creased(on, asks, &left, &mut meter)?
        };
        let Some((e, asked)) = found else {
            return Ok(out);
        };
        let now = out.take().unwrap_or_else(|| Parted {
            body: body.clone(),
            changes: Changes::default(),
            asks: asks.to_vec(),
            places: (0..asks.len()).collect(),
            opts: opts.clone(),
            lines: Vec::new(),
            of: BTreeMap::new(),
        });
        match cut(&now, &e, &mut meter, cx) {
            Ok(next) => out = Some(next),
            Err(Uncut::Ends(e)) => return Err(e),
            Err(Uncut::Whole(face, cause)) if asked => {
                return Err(InsertError::OneFace { face, cause });
            }
            Err(Uncut::Whole(..)) => {
                left.insert(e.edge);
                out = (!now.lines.is_empty()).then_some(now);
            }
        }
    }
}

/// A sharp edge with `face` on both its sides, and its two uses' pcurves over the edge.
struct Crease {
    edge: EdgeId,
    face: FaceId,
    /// The direction of the surface its two sides are apart in, and the ranges they lie in.
    axis: ParamAxis,
    low: f64,
    high: f64,
}

/// The first edge of the module docs on `body` for `asks`, not of `left`, and whether it is
/// asked: an asked one first.
fn creased(
    body: &Brep,
    asks: &[BlendAsk],
    left: &BTreeSet<EdgeId>,
    meter: &mut Meter<'_>,
) -> Result<Option<(Crease, bool)>, InsertError> {
    meter.spend(0)?;
    let edges = || {
        asks.iter()
            .flat_map(|a| a.edges.iter().map(move |&e| (e, a)))
    };
    let asked: BTreeSet<EdgeId> = edges().map(|(e, _)| e).collect();
    for (e, ask) in edges().filter(|(e, _)| !left.contains(e)) {
        if let Some((c, _)) = crease(body, e, ask.size.scale().mm(), meter)? {
            return Ok(Some((c, true)));
        }
    }
    let zone = body.resolution().zone().mm();
    let mut seen = BTreeSet::new();
    for (e, ask) in edges() {
        for v in body.edge(e).map(scx_brep::Edge::ends).into_iter().flatten() {
            for x in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
                let id = x.id();
                if asked.contains(&id) || left.contains(&id) || !seen.insert(id) {
                    continue;
                }
                if let Some((c, turn)) = crease(body, id, ask.size.scale().mm(), meter)?
                    && turn
                        > crate::join_gap::behind(2.0 * ask.size.scale().mm(), zone, TANGENCY_TOL)
                {
                    return Ok(Some((c, false)));
                }
            }
        }
    }
    Ok(None)
}

/// The box `use_`'s pcurve runs in, by samples: it only places a line.
fn runs_in(use_: Use<'_>) -> Option<[Point2; 2]> {
    let UseGeom::Pcurve { curve, interval } = use_.geom() else {
        return None;
    };
    let at = |k: u32| {
        let s = f64::from(k) / 16.0;
        curve.point(interval.min() + interval.length() * s)
    };
    (0..=16).map(at).fold(None, |b: Option<[Point2; 2]>, p| {
        Some(b.map_or([p, p], |[lo, hi]| {
            [
                Point2::new(lo.x.min(p.x), lo.y.min(p.y)),
                Point2::new(hi.x.max(p.x), hi.y.max(p.y)),
            ]
        }))
    })
}

/// Edge `e` as a [`Crease`] with the angle its two sides turn by at its middle; `None` where it
/// is not two fins of one face, its sides are not apart on the surface, or it is not sharp.
fn crease(
    body: &Brep,
    e: EdgeId,
    size: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<(Crease, f64)>, InsertError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let mut fins = edge.fins();
    let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
        return Ok(None);
    };
    if a.face != b.face || a.sense == b.sense {
        return Ok(None);
    }
    let Some(face) = body.face(a.face) else {
        return Ok(None);
    };
    // these meet themselves smoothly or not at all (module docs)
    if face.surface().is_analytic() {
        return Ok(None);
    }
    meter.spend(1)?;
    Ok(sides_of(body, face, e, size))
}

/// [`crease`] of edge `e`, a fin of `face` on each of its sides.
fn sides_of(body: &Brep, face: Face<'_>, e: EdgeId, size: f64) -> Option<(Crease, f64)> {
    let on = |sense: Sense| {
        face.uses()
            .find(|u| u.edge().id() == e && u.sense() == sense)
    };
    let uses = [on(Sense::Forward)?, on(Sense::Reversed)?];
    let boxes = [runs_in(uses[0])?, runs_in(uses[1])?];
    // the direction the two are farther apart in, by its share of the face's own room there
    let room = face.uv_box()?;
    let gap = |of: fn(Point2) -> f64, wide: f64| {
        let [[a0, a1], [b0, b1]] = boxes.map(|b| b.map(of));
        let (low, high) = if a1 < b0 { (a1, b0) } else { (b1, a0) };
        (low < high && wide > 0.0).then(|| ((high - low) / wide, low, high))
    };
    let u = gap(|p| p.x, room.x_max() - room.x_min());
    let v = gap(|p| p.y, room.y_max() - room.y_min());
    let (axis, (_, low, high)) = match (u, v) {
        (Some(u), Some(v)) if v.0 > u.0 => (ParamAxis::V, v),
        (Some(u), _) => (ParamAxis::U, u),
        (None, Some(v)) => (ParamAxis::V, v),
        (None, None) => return None,
    };
    let (curve, [t0, t1]) = curve_of(body, e).ok()?;
    let mid = 0.5 * (t0 + t1);
    let along: Vec3 = curve.jet::<1>(mid, Approach::Above).d[0];
    let along = along / along.length();
    let surface = face.surface();
    // each side read from the side of the edge the face is on there
    let read = |u: &Use<'_>| {
        let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
            return None;
        };
        let p = pc.point(mid);
        let inward = if along_axis(p, axis) <= low {
            Approach::Above
        } else {
            Approach::Below
        };
        let side = match axis {
            ParamAxis::U => [inward, Approach::Above],
            ParamAxis::V => [Approach::Above, inward],
        };
        let n = surface.normal(p, side)?.as_vec();
        let run = if u.sense() == Sense::Forward {
            along
        } else {
            -along
        };
        let w = n.cross(run);
        Some((p, n, w / w.length()))
    };
    let [(p0, n0, w0), (p1, n1, w1)] = [read(&uses[0])?, read(&uses[1])?];
    let r = Reading {
        p: curve.point(mid),
        faces: [face.id(); 2],
        uv: [p0, p1],
        n: [n0, n1],
        into: [w0, w1],
    };
    decide_sides(body, e, &r, size).ok()?;
    let turn = fmath::atan2(n0.cross(n1).length(), n0.dot(n1));
    Some((
        Crease {
            edge: e,
            face: face.id(),
            axis,
            low,
            high,
        },
        turn,
    ))
}

/// The coordinate of `p` along `axis`.
const fn along_axis(p: Point2, axis: ParamAxis) -> f64 {
    match axis {
        ParamAxis::U => p.x,
        ParamAxis::V => p.y,
    }
}

/// A place a trim meets the line at.
#[derive(Debug, Clone, Copy)]
struct Met {
    /// The parameter to cut the edge at, in `within`.
    t: f64,
    /// The stretch the crossing is proved to be in, as narrow as the trim's own enclosures tell
    /// it: before it the trim is on one side of the line, after it on the other.
    within: [f64; 2],
    /// The stretch round it over which the trim runs one way across the line.
    run: [f64; 2],
}

/// Where a line crosses the face's boundary: the loop, the use in it, its edge, and the place.
#[derive(Clone, Copy)]
struct Crossing {
    at: (usize, usize),
    edge: EdgeId,
    met: Met,
}

/// How many times a trim is halved for a stretch that is clear of the line, or runs one way
/// across it. A trim that needs more runs all but along the line, and the line is not taken.
const HALVINGS: u32 = 16;

/// The coordinate along `axis` of an enclosed place.
const fn across_axis(p: Point2<Ivl>, axis: ParamAxis) -> Ivl {
    match axis {
        ParamAxis::U => p.x,
        ParamAxis::V => p.y,
    }
}

/// The side of `m` that `x` is all on: whether below it. `None` where neither is proved.
fn side_of(x: Ivl, m: f64) -> Option<bool> {
    if x.hi < m {
        Some(true)
    } else if x.lo > m {
        Some(false)
    } else {
        None
    }
}

/// Where the line at `m` along `axis` crosses the trim `curve` over `over`, each place with the
/// stretch round it over which the trim runs one way: every one there is, proved. The trim is
/// halved until each stretch is clear of the line or moves across it one way all along, by its
/// enclosures, so between two of the places' stretches it is on one side of the line. `None`
/// where that is not shown.
fn crossed_by(
    curve: &Curve2,
    over: Extent1d,
    axis: ParamAxis,
    m: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Vec<Met>>, InsertError> {
    // the stretches that run one way, and whether up
    let mut runs: Vec<([f64; 2], bool)> = Vec::new();
    let mut left = vec![(over.min(), over.max(), 0)];
    while let Some((a, b, halved)) = left.pop() {
        meter.spend(1)?;
        let jet = curve.enclose_jet_over(a, b);
        if side_of(across_axis(jet.point, axis), m).is_some() {
            continue;
        }
        let [d] = jet.d;
        let d = match axis {
            ParamAxis::U => d.x,
            ParamAxis::V => d.y,
        };
        if let Some(down) = side_of(d, 0.0) {
            match runs.last_mut() {
                Some((run, up)) if *up != down && run[1] == a => run[1] = b,
                _ => runs.push(([a, b], !down)),
            }
            continue;
        }
        let mid = 0.5 * (a + b);
        if halved == HALVINGS || !(a < mid && mid < b) {
            return Ok(None);
        }
        left.push((mid, b, halved + 1));
        left.push((a, mid, halved + 1));
    }
    let mut out = Vec::new();
    for (run, up) in runs {
        let end = |t: f64| side_of(across_axis(curve.point_over(Ivl::from(t)), axis), m);
        let [Some(from), Some(to)] = run.map(end) else {
            return Ok(None);
        };
        if from == to {
            continue;
        }
        let within = narrowed(curve, run, up, axis, m, meter)?;
        out.push(Met {
            t: 0.5 * (within[0] + within[1]),
            within,
            run,
        });
    }
    Ok(Some(out))
}

/// The part of `run` the trim `curve` crosses the line in. Over `run` it goes one way across the
/// line, up or down, and its ends are proved on the two sides. Halved where the middle is proved
/// on a side; where it is not (the trim is there as near the line as its coordinates are
/// rounded), the crossing is no farther from the middle than the middle may be off the line over
/// the least slope there, or, with no such slope, between two places nearer it that are proved.
/// What that does not narrow stays.
fn narrowed(
    curve: &Curve2,
    run: [f64; 2],
    up: bool,
    axis: ParamAxis,
    m: f64,
    meter: &mut Meter<'_>,
) -> Result<[f64; 2], InsertError> {
    let [mut lo, mut hi] = run;
    loop {
        let mid = 0.5 * (lo + hi);
        if !(lo < mid && mid < hi) {
            return Ok([lo, hi]);
        }
        meter.spend(1)?;
        let x = across_axis(curve.point_over(Ivl::from(mid)), axis);
        if let Some(below) = side_of(x, m) {
            if below == up {
                lo = mid;
            } else {
                hi = mid;
            }
            continue;
        }
        let [d] = curve.enclose_jet_over(lo, hi).d;
        let slope = match axis {
            ParamAxis::U => d.x,
            ParamAxis::V => d.y,
        };
        if side_of(slope, 0.0).is_some() {
            let at = Ivl::from(mid) - (x - Ivl::from(m)) / slope;
            let (a, b) = (lo.max(at.lo), hi.min(at.hi));
            if a <= b && b - a <= 0.5 * (hi - lo) {
                (lo, hi) = (a, b);
                continue;
            }
        }
        // no slope is proved over all of it, or it is down to the rounding: from both sides
        meter.spend(2)?;
        let (from, to) = (0.5 * (lo + mid), 0.5 * (mid + hi));
        let on = |t: f64| side_of(across_axis(curve.point_over(Ivl::from(t)), axis), m);
        // beside its ends a quarter point rounds to the end itself, and that narrows nothing
        let low = lo < from && on(from) == Some(up);
        let high = to < hi && on(to) == Some(!up);
        if low {
            lo = from;
        }
        if high {
            hi = to;
        }
        if !(low || high) {
            return Ok([lo, hi]);
        }
    }
}

/// Where the line at `m` along `axis` crosses the trims of `loops`, every place of it
/// ([`crossed_by`]); `None` where that is not shown of one.
fn crossings(
    loops: &[LoopRecord],
    axis: ParamAxis,
    m: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Vec<Crossing>>, InsertError> {
    let mut out = Vec::new();
    for (l, lp) in loops.iter().enumerate() {
        for (i, u) in lp.uses.iter().enumerate() {
            let (curve, interval) = match &u.geom {
                UseGeom::Pcurve { curve, interval } => (curve, *interval),
                UseGeom::Point(p) if along_axis(*p, axis) == m => return Ok(None),
                UseGeom::Point(_) => continue,
            };
            let Some(found) = crossed_by(curve, interval, axis, m, meter)? else {
                return Ok(None);
            };
            out.extend(found.into_iter().map(|met| Crossing {
                at: (l, i),
                edge: u.edge,
                met,
            }));
        }
    }
    Ok(Some(out))
}

/// Whether the trim `curve` of `surface`, its edge cut at `t` and at `p` in space, may end there
/// on the line at `m` along `axis`: the surface over all of the trim between `t` and the place
/// it meets the line at, wherever in `met.within` that is, and from there to the line, is no
/// farther than `room` from `p`. So what of the trim is left past the line is in that room too.
fn held(
    surface: &Surface,
    curve: &Curve2,
    (axis, m): (ParamAxis, f64),
    met: &Met,
    t: f64,
    p: Point3,
    room: f64,
) -> bool {
    if !(met.run[0] < t && t < met.run[1]) {
        return false;
    }
    let (a, b) = (met.within[0].min(t), met.within[1].max(t));
    let q = if a < b {
        curve.enclose_jet_over(a, b).point
    } else {
        curve.point_over(Ivl::from(t))
    };
    let line = Ivl::from(m);
    let (u, v) = match axis {
        ParamAxis::U => (q.x.hull(line), q.y),
        ParamAxis::V => (q.x, q.y.hull(line)),
    };
    Extent2d::spanning(Point2::new(u.lo, v.lo), Point2::new(u.hi, v.hi))
        .and_then(|uv| surface.box_over(uv))
        .is_some_and(|b| b.radius_upper(p) <= room)
}

/// Whether the edges the line at `m` along `axis` crosses may be cut at its two crossings `x`,
/// in space: each crossed trim is [`held`] at the parameter its edge is cut at to the resolution
/// (or what the edge states of itself, where that is more), and the places cut are clear of the
/// edges' ends and of each other. A seam crossed on both its sides is cut once, at the first
/// crossing's parameter, so both its trims are held to that.
fn lands(body: &Brep, face: Face<'_>, axis: ParamAxis, m: f64, x: &[Crossing; 2]) -> bool {
    let zone = body.resolution().zone().mm();
    let seam = x[0].edge == x[1].edge;
    let at = |x: &Crossing, t: f64| -> Option<(Point3, f64)> {
        let edge = body.edge(x.edge)?;
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return None;
        };
        let p = curve.point(t);
        let room = edge
            .accuracy()
            .map_or(zone, |a| zone.max(a.acc.length().mm()));
        let u = face.record().loops.get(x.at.0)?.uses.get(x.at.1)?;
        let UseGeom::Pcurve { curve, .. } = &u.geom else {
            return None;
        };
        let clear = edge.ends().into_iter().all(|v| {
            body.vertex(v)
                .is_some_and(|v| (v.point() - p).length() > room)
        });
        let near = held(face.surface(), curve, (axis, m), &x.met, t, p, room);
        (near && clear).then_some((p, room))
    };
    let (Some((p, a)), Some((q, b))) = (
        at(&x[0], x[0].met.t),
        at(&x[1], if seam { x[0].met.t } else { x[1].met.t }),
    ) else {
        return false;
    };
    seam || (p - q).length() > a.max(b)
}

/// Where the line lies between the two sides of `c` (module docs) and its two crossings of the
/// face's outer loop; `None` where no line tried is proved to part the face. The outer loop is
/// the one the body's own proof says is, so the line between the two is inside the face.
fn place(
    body: &Brep,
    face: Face<'_>,
    c: &Crease,
    from: Point3,
    meter: &mut Meter<'_>,
) -> Result<Option<(f64, [Crossing; 2])>, InsertError> {
    let loops = &face.record().loops;
    let outer = loops.first().and_then(|l| l.is_outer(face.surface()));
    let (Some(room), Some(true)) = (face.uv_box(), outer) else {
        return Ok(None);
    };
    let across = match c.axis {
        ParamAxis::U => 0.5 * (room.y_min() + room.y_max()),
        ParamAxis::V => 0.5 * (room.x_min() + room.x_max()),
    };
    let corners: Vec<f64> = face
        .uses()
        .flat_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, interval } => {
                [interval.min(), interval.max()].map(|t| along_axis(curve.point(t), c.axis))
            }
            UseGeom::Point(p) => [along_axis(*p, c.axis); 2],
        })
        .collect();
    let step = (c.high - c.low) / f64::from(PLACES);
    meter.spend(u64::from(PLACES))?;
    let mut tried: Vec<(f64, f64)> = (PLACES / 8..=PLACES - PLACES / 8)
        .map(|k| c.low + step * f64::from(k))
        .filter(|m| !corners.iter().any(|q| (q - m).abs() < step))
        .map(|m| {
            let uv = match c.axis {
                ParamAxis::U => Point2::new(m, across),
                ParamAxis::V => Point2::new(across, m),
            };
            ((face.surface().point(uv) - from).length(), m)
        })
        .collect();
    tried.sort_by(|a, b| b.0.total_cmp(&a.0));
    for (_, m) in tried {
        if let Some(found) = crossings(loops, c.axis, m, meter)?
            && let Ok(two) = <[Crossing; 2]>::try_from(found)
            && two.iter().all(|x| x.at.0 == 0)
            && lands(body, face, c.axis, m, &two)
        {
            return Ok(Some((m, two)));
        }
    }
    Ok(None)
}

/// The line at `m` along `axis` of `surface` as a curve by the other parameter, and the surface
/// on its low and high sides, the parameters kept: a net's, or a turned surface's across its
/// profile. `None` for another surface.
fn line_of(surface: &Surface, axis: ParamAxis, m: f64) -> Option<(Curve, [Surface; 2])> {
    match surface {
        Surface::Nurbs(net) => {
            let d = net.domain();
            let (lo, hi) = (d.min(), d.max());
            let (to, on) = match axis {
                ParamAxis::U => (Point2::new(m, hi.y), Point2::new(m, lo.y)),
                ParamAxis::V => (Point2::new(hi.x, m), Point2::new(lo.x, m)),
            };
            let part = |a: Point2, b: Point2| {
                let n = net.restrict(&Extent2d::spanning(a, b)?).ok()?;
                Some(Surface::Nurbs(Arc::new(n)))
            };
            let line = Curve::Nurbs(Arc::new(net.iso(axis, m).ok()?));
            Some((line, [part(lo, to)?, part(on, hi)?]))
        }
        Surface::Procedural(p) => {
            let (Definition::Revolution(r), ParamAxis::V) = (p.definition(), axis) else {
                return None;
            };
            // a line's or a conic's generator turned meets itself at no angle
            let Generator::Nurbs(g) = r.generator() else {
                return None;
            };
            let part = |a: f64, b: f64| {
                let over = Extent1d::new(a, b)?;
                let g = Generator::Nurbs(Arc::new(g.trimmed(over).ok()?));
                let r = Revolution::from_generator(&g, over, r.origin(), r.axis()).ok()?;
                Some(Surface::Procedural(Arc::new(Procedural::new(r).ok()?)))
            };
            let line = Curve::Nurbs(Arc::new(p.net().iso(axis, m).ok()?));
            let range = r.range();
            Some((line, [part(range.min(), m)?, part(m, range.max())?]))
        }
        _ => None,
    }
}

/// `on` with the face of `c` parted between the edge's sides; its face and why where it is not.
fn cut(on: &Parted, c: &Crease, meter: &mut Meter<'_>, cx: &mut Cx<'_>) -> Result<Parted, Uncut> {
    let no = |cause| Uncut::Whole(c.face, cause);
    let none = || no(OneFaceError::NoLine);
    let is_piece = |l: &Line| l.pieces.iter().any(|(f, _)| *f == c.face);
    if on.lines.iter().any(is_piece) {
        return Err(no(OneFaceError::Again));
    }
    let face = on.body.face(c.face).ok_or_else(none)?;
    let surface = face.surface().clone();
    let (curve, [t0, t1]) = curve_of(&on.body, c.edge).map_err(|_| none())?;
    let from = curve.point(0.5 * (t0 + t1));
    let (m, crossed) = place(&on.body, face, c, from, meter)?.ok_or_else(none)?;
    let (line, [low, high]) = line_of(&surface, c.axis, m).ok_or_else(none)?;
    let mut draft = on.body.edit();
    let mut ends: Vec<VertexId> = Vec::with_capacity(2);
    let mut halves: Vec<(EdgeId, EdgeId)> = Vec::with_capacity(2);
    for (k, x) in crossed.iter().enumerate() {
        // a seam's two uses are cut by one cut of their edge
        if k == 0 || crossed[0].edge != x.edge {
            let (v, next) =
                (draft.split_edge(x.edge, x.met.t)).map_err(|e| no(OneFaceError::Cut(e)))?;
            ends.push(v);
            halves.push((x.edge, next));
        }
    }
    // an asked edge cut in two runs on its own part of its curve: the whole of it closes on
    // itself, and an end continued past the crease would run round it
    let asked: BTreeSet<EdgeId> = on.asks.iter().flat_map(|a| a.edges.clone()).collect();
    let mut whole: Vec<(EdgeId, Curve, Curve)> = Vec::new();
    for e in halves
        .iter()
        .filter(|(x, _)| asked.contains(x))
        .flat_map(|&(a, b)| [a, b])
    {
        let Some(EdgeShape::Curve { curve, interval }) =
            draft.edge(e).map(|x| x.geometry().shape.clone())
        else {
            continue;
        };
        if let Curve::Nurbs(n) = &curve
            && let Ok(part) = n.trimmed(interval)
        {
            let part = Curve::Nurbs(Arc::new(part));
            draft
                .attach_curve(e, part.clone(), interval)
                .map_err(|_| none())?;
            whole.push((e, curve, part));
        }
    }
    let rec = draft.face(c.face).ok_or_else(none)?.record().clone();
    let l = crossed[0].at.0;
    let mut uses = rec.loops.get(l).ok_or_else(none)?.uses.clone();
    // the loop from one of the two places the line meets it at to the other, and back; the
    // trims there are on the line as near as `lands` holds them
    let starts: Vec<(usize, Point2)> = uses
        .iter()
        .enumerate()
        .filter_map(|(i, u)| {
            let v = draft.edge(u.edge)?.geometry().start(u.sense);
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                return None;
            };
            let p = curve.point(match u.sense {
                Sense::Forward => interval.min(),
                Sense::Reversed => interval.max(),
            });
            ends.contains(&v).then_some((i, p))
        })
        .collect();
    let [(i, p), (j, q)] = *starts.as_slice() else {
        return Err(none());
    };
    uses.rotate_left(i);
    let mut back = uses.split_off(j - i);
    let (vp, vq) = match *ends.as_slice() {
        [v] => (v, v),
        [v, w] => {
            let first = uses
                .first()
                .and_then(|u| Some(draft.edge(u.edge)?.geometry().start(u.sense)));
            if first == Some(v) { (v, w) } else { (w, v) }
        }
        _ => return Err(none()),
    };
    let other = |x: Point2| match c.axis {
        ParamAxis::U => x.y,
        ParamAxis::V => x.x,
    };
    let (sp, sq) = (other(p), other(q));
    let over = Extent1d::new(sp.min(sq), sp.max(sq)).ok_or_else(none)?;
    let image = match c.axis {
        ParamAxis::U => Line2::new(Point2::new(m, 0.0), Vec2::new(0.0, 1.0)),
        ParamAxis::V => Line2::new(Point2::new(0.0, m), Vec2::new(1.0, 0.0)),
    }
    .map_err(|_| none())?;
    let up = sp < sq;
    let shape = EdgeShape::Curve {
        curve: line.clone(),
        interval: over,
    };
    let between = draft
        .add_edge(EdgeGeom::new(shape, if up { [vp, vq] } else { [vq, vp] }))
        .map_err(|_| none())?;
    draft
        .derive(between, Origin::Face(c.face))
        .map_err(|_| none())?;
    let use_of = |sense: Sense| {
        EdgeUse::new(
            between,
            sense,
            UseGeom::Pcurve {
                curve: Curve2::Line(image),
                interval: over,
            },
        )
    };
    let (go, come) = if up {
        (Sense::Forward, Sense::Reversed)
    } else {
        (Sense::Reversed, Sense::Forward)
    };
    // which side a run of uses lies on: it is all on one (`crossings`), so its farthest sample
    // from the line tells
    let is_low = |uses: &[EdgeUse]| {
        let far = uses
            .iter()
            .flat_map(|u| match &u.geom {
                UseGeom::Pcurve { curve, interval } => [0.0, 0.5, 1.0].map(|s| {
                    along_axis(curve.point(interval.min() + interval.length() * s), c.axis) - m
                }),
                UseGeom::Point(p) => [along_axis(*p, c.axis) - m; 3],
            })
            .fold(0.0_f64, |a, x| if x.abs() > a.abs() { x } else { a });
        far < 0.0
    };
    uses.push(use_of(come));
    back.push(use_of(go));
    let first_low = is_low(&uses);
    if first_low == is_low(&back) {
        return Err(none());
    }
    let (mut below, mut above) = (Vec::new(), Vec::new());
    let halves_of = if first_low {
        [uses, back]
    } else {
        [back, uses]
    };
    for (k, lp) in rec.loops.iter().enumerate() {
        if k == l {
            let [a, b] = &halves_of;
            below.push(LoopRecord::new(a.clone()));
            above.push(LoopRecord::new(b.clone()));
        } else if is_low(&lp.uses) {
            below.push(lp.clone());
        } else {
            above.push(lp.clone());
        }
    }
    // each piece on its own part of the surface, so the edge between them is no split of one
    // surface and the crease no edge a surface has with itself; the parameters stay
    draft
        .edit_face(c.face, |rec| {
            rec.surface = low.clone();
            rec.loops = below;
        })
        .ok_or_else(none)?;
    let beyond = draft
        .add_face(FaceRecord::new(high.clone(), rec.sides, above))
        .map_err(|_| none())?;
    draft
        .derive(beyond, Origin::Face(c.face))
        .map_err(|_| none())?;
    let pieces = [(c.face, low), (beyond, high)];
    let (body, first) = draft.finish(cx.doc).map_err(|_| none())?;
    let sides: BTreeSet<FaceId> = body
        .edge(c.edge)
        .into_iter()
        .flat_map(scx_brep::Edge::fins)
        .map(|f| f.face)
        .collect();
    if sides.len() != 2 {
        return Err(none());
    }
    // the asks and rules on the pieces of the edges the line cut
    let kept = |e: EdgeId| first.edges.kept(e);
    let mut asks = Vec::with_capacity(on.asks.len());
    let mut places = Vec::with_capacity(on.asks.len());
    for (a, &at) in on.asks.iter().zip(&on.places) {
        let mut by: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
        for x in a.edges.iter().flat_map(|&e| kept(e)) {
            by.entry(beside(&body, x, along(&a.size), c.face, &pieces))
                .or_default()
                .push(x);
        }
        // an ask of no edge is the plan's to refuse
        if by.is_empty() {
            by.insert(c.face, Vec::new());
        }
        for (f, edges) in by {
            asks.push(BlendAsk {
                edges,
                size: match &a.size {
                    Size::Chamfer(s) => {
                        Size::Chamfer(s.with_along(|g| if g == c.face { f } else { g }))
                    }
                    size => size.clone(),
                },
                section: a.section,
            });
            places.push(at);
        }
    }
    let mut opts = on.opts.clone();
    let ends_at = |x: EdgeId, v: Option<VertexId>| {
        v.is_none_or(|v| body.edge(x).is_some_and(|x| x.ends().contains(&v)))
    };
    opts.edge_turns = (on.opts.edge_turns.iter())
        .flat_map(|t| {
            kept(t.edge)
                .into_iter()
                .map(move |edge| EdgeTurn { edge, ..*t })
        })
        .filter(|t| ends_at(t.edge, t.vertex))
        .collect();
    let new_end = |v: VertexId| ends.contains(&v);
    opts.setbacks = (on.opts.setbacks.iter())
        .flat_map(|s| {
            let cut = kept(s.edge);
            let whole = cut.len() == 1;
            cut.into_iter().flat_map(move |edge| match s.vertex {
                None if !whole => Some(edge)
                    .into_iter()
                    .map(|edge| (edge, true, *s))
                    .collect::<Vec<_>>(),
                _ => vec![(edge, false, *s)],
            })
        })
        .flat_map(|(edge, open, s)| {
            let at: Vec<Option<VertexId>> = if open {
                (body
                    .edge(edge)
                    .map(scx_brep::Edge::ends)
                    .into_iter()
                    .flatten())
                .filter(|&v| !new_end(v))
                .map(Some)
                .collect()
            } else {
                vec![s.vertex]
            };
            at.into_iter()
                .map(move |vertex| SetBack { edge, vertex, ..s })
        })
        .filter(|s| ends_at(s.edge, s.vertex))
        .collect();
    let mut of = on.of.clone();
    for s in &first.edges.split {
        let whole = on.of.get(&s.from).copied().unwrap_or(s.from);
        for &p in &s.pieces {
            of.insert(p, whole);
        }
    }
    // a line cut before this one, on this body: an edge of it this one cut in two has two
    // pieces on the part of its curve it was put on
    let mut lines: Vec<Line> = on.lines.clone();
    for l in &mut lines {
        l.curves = (l.curves.iter())
            .flat_map(|(e, all, part)| {
                kept(*e)
                    .into_iter()
                    .map(move |e| (e, all.clone(), part.clone()))
            })
            .collect();
    }
    lines.push(Line {
        face: c.face,
        surface,
        pieces,
        edge: between,
        curve: line,
        ends,
        curves: whole,
    });
    Ok(Parted {
        changes: if on.lines.is_empty() {
            first
        } else {
            on.changes.clone().then(first, &body, |o| o)
        },
        body,
        asks,
        places,
        opts,
        lines,
        of,
    })
}

/// The face size `s` measures along, if it names one.
const fn along(s: &Size) -> Option<FaceId> {
    match s {
        Size::Chamfer(
            Chamfer::Distances { along, .. }
            | Chamfer::Offsets { along, .. }
            | Chamfer::DistanceAngle { along, .. },
        ) => Some(*along),
        _ => None,
    }
}

/// The piece of `face` beside edge `x` that a size along `face` is measured on: the only one
/// there, or the one whose fin runs with the edge. `face` where the size is along another.
fn beside(
    body: &Brep,
    x: EdgeId,
    along: Option<FaceId>,
    face: FaceId,
    pieces: &[(FaceId, Surface)],
) -> FaceId {
    if along != Some(face) {
        return face;
    }
    let mut fins: Vec<_> = body
        .edge(x)
        .into_iter()
        .flat_map(scx_brep::Edge::fins)
        .filter(|f| pieces.iter().any(|(p, _)| *p == f.face))
        .collect();
    fins.sort_by_key(|f| f.sense != Sense::Forward);
    fins.first().map_or(face, |f| f.face)
}

/// The blend `blended` of the parted body as one of the body given (module docs): each line
/// taken out again ([`undo`]), the faces made named by the edges asked, and the changes told
/// from the body given.
///
/// # Errors
///
/// [`InsertError::OneFace`] where a face's pieces are not merged again or a line is not all gone,
/// [`InsertError::Exhausted`], [`InsertError::Stopped`], and [`InsertError::Finish`].
pub(crate) fn whole(
    parted: Parted,
    blended: Blended,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let Blended {
        done,
        mut made,
        corners,
        // told by the step the blend is one of, on the body given
        ends: _,
    } = blended;
    let Done {
        mut body,
        mut changes,
        report,
        ..
    } = done;
    let bands: BTreeSet<FaceId> = made.iter().map(MadeFace::face).collect();
    for line in parted.lines.iter().rev() {
        (body, changes) = undo(line, &body, changes, &bands, cx)?;
    }
    for m in &mut made {
        m.ask = parted.places.get(m.ask).copied().unwrap_or(m.ask);
        m.edge = parted.of.get(&m.edge).copied().unwrap_or(m.edge);
    }
    let corners = crate::made_corner::traced(corners, &parted.changes);
    let changes = parted.changes.then(changes, &body, |o| o);
    Ok(Blended::new(
        Done::new(body, changes, report),
        made,
        corners,
    ))
}

/// `body` with `line` taken out, `since` what was done to the body the line was cut on up to
/// `body`, and the same up to the body returned: its pieces back on the face's surface and
/// merged across every part of the line's edge the blend left, the cut edges back on their
/// curves and one again. `bands` are the faces the blend made.
///
/// # Errors
///
/// [`InsertError::OneFace`] where the pieces are not merged, or a part of the line is still there
/// after it; [`InsertError::Exhausted`], [`InsertError::Stopped`], and [`InsertError::Finish`].
fn undo(
    line: &Line,
    body: &Brep,
    since: Changes,
    bands: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Changes), InsertError> {
    let refused = |cause| InsertError::OneFace {
        face: line.face,
        cause,
    };
    let mut draft = body.edit();
    for (f, part) in &line.pieces {
        for g in since.faces.kept(*f) {
            if draft.face(g).is_some_and(|x| x.surface() == part) {
                draft.edit_face(g, |rec| rec.surface = line.surface.clone());
            }
        }
    }
    let cut: BTreeSet<EdgeId> = (line.curves.iter())
        .flat_map(|(e, _, _)| since.edges.kept(*e))
        .collect();
    for e in cut {
        let Some(EdgeShape::Curve { curve, interval }) =
            draft.edge(e).map(|x| x.geometry().shape.clone())
        else {
            continue;
        };
        if let Some((_, all, _)) = line.curves.iter().find(|(_, _, part)| *part == curve) {
            draft
                .attach_curve(e, all.clone(), interval)
                .map_err(|_| refused(OneFaceError::Remains))?;
        }
    }
    let on_wall =
        |draft: &Draft, f: FaceId| draft.face(f).is_some_and(|x| *x.surface() == line.surface);
    let mut at: BTreeSet<VertexId> = line.ends.iter().copied().collect();
    for e in since.edges.kept(line.edge) {
        // gone with the blend's band, or with another stretch of the line
        let Some(edge) = draft.edge(e) else {
            continue;
        };
        let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let &[a, b] = faces.as_slice() else {
            continue;
        };
        if a == b || !on_wall(&draft, a) || !on_wall(&draft, b) {
            continue;
        }
        at.extend(edge.ends());
        match draft.merge_faces_across(e, &BTreeSet::new(), cx.doc) {
            Ok(_) => {}
            Err(Refusal::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(Refusal::Stopped) => return Err(InsertError::Stopped),
            Err(cause) => return Err(refused(OneFaceError::Merge(cause))),
        }
    }
    for v in at {
        if draft.vertex(v).is_some_and(|x| x.edges().count() == 2) {
            // two rounds' rails that meet there are two curves, and the vertex stays
            let _kept = draft.join_edges_at(v, &BTreeSet::new(), cx.doc);
        }
    }
    let (out, last) = draft
        .finish(cx.doc)
        .map_err(crate::pole_fault::unfinished(cx.doc.resolution()))?;
    let since = since.then(last, &out, |o| o);
    if remains(line, &out, &since, bands) {
        return Err(refused(OneFaceError::Remains));
    }
    Ok((out, since))
}

/// Whether a part of `line` is still on `body`, `since` what was done since it was cut: an edge
/// come of its edge that is on its curve or has what is left of the face on both sides, a piece,
/// or a part of one under another id, on another surface than the face's, or an edge on a part of
/// its curve only. `bands` are the blend's own faces, whose ends may run along the line.
fn remains(line: &Line, body: &Brep, since: &Changes, bands: &BTreeSet<FaceId>) -> bool {
    let wall: BTreeSet<FaceId> = (line.pieces.iter())
        .flat_map(|(f, _)| since.faces.kept(*f))
        .filter(|f| !bands.contains(f))
        .collect();
    let still = since.edges.kept(line.edge).into_iter().any(|e| {
        body.edge(e).is_some_and(|e| {
            let on_it = matches!(e.shape(), EdgeShape::Curve { curve, .. } if *curve == line.curve);
            on_it || e.fins().all(|f| wall.contains(&f.face))
        })
    });
    // the pieces by their own ids, and what a split or a merge made of them by another
    let moved = (line.pieces.iter().map(|(f, _)| f).chain(&wall))
        .filter_map(|f| body.face(*f))
        .any(|f| *f.surface() != line.surface);
    let parts = (line.curves.iter())
        .flat_map(|(e, _, part)| since.edges.kept(*e).into_iter().map(move |e| (e, part)))
        .any(|(e, part)| {
            body.edge(e).is_some_and(
                |e| matches!(e.shape(), EdgeShape::Curve { curve, .. } if curve == part),
            )
        });
    still || moved || parts
}

#[cfg(test)]
mod tests {
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// A trim of one Bezier piece over [0, 1].
    fn trim(edge: u32, poles: &[[f64; 2]]) -> EdgeUse {
        let p = poles.len() - 1;
        let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
        let c = NurbsCurve::new(KnotVector::new(p, knots).unwrap(), poles.to_vec(), None);
        EdgeUse::new(
            EdgeId::from_raw(edge),
            Sense::Forward,
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(Arc::new(c.unwrap())),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            },
        )
    }

    fn met(loops: &[LoopRecord], m: f64) -> Option<Vec<(usize, usize, f64)>> {
        let stop = Stop::new();
        let mut budget = Budget::unlimited();
        let mut meter = Meter {
            budget: &mut budget,
            stop: &stop,
        };
        crossings(loops, ParamAxis::U, m, &mut meter)
            .unwrap()
            .map(|x| x.iter().map(|x| (x.at.0, x.at.1, x.met.t)).collect())
    }

    /// The unit square with a closed trim in it whose left side bows over u = 1/2 by 1/16384
    /// about t = 31/64, so that every 32nd of it is right of the line and the line still enters
    /// and leaves the hole (review 1316K).
    fn grazed(by: f64) -> [LoopRecord; 2] {
        let a = 31.0 / 64.0;
        let from = 0.5 + a * a - by;
        let to = 0.5 + (1.0 - a) * (1.0 - a) - by;
        let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
        let sides = (0..4)
            .map(|i| trim(i, &square[i as usize..][..2]))
            .collect();
        let hole = vec![
            trim(4, &[[from, 0.25], [from - a, 0.5], [to, 0.75]]),
            trim(5, &[[to, 0.75], [0.85, 0.75]]),
            trim(6, &[[0.85, 0.75], [0.85, 0.25]]),
            trim(7, &[[0.85, 0.25], [from, 0.25]]),
        ];
        [LoopRecord::new(sides), LoopRecord::new(hole)]
    }

    /// Both places the line meets such a hole at are found, so it is no line that parts the face.
    #[test]
    fn a_line_through_the_edge_of_a_hole_is_seen() {
        let dip = 1.0 / 16384.0;
        let found = met(&grazed(dip), 0.5).unwrap();
        let at: Vec<(usize, usize)> = found.iter().map(|x| (x.0, x.1)).collect();
        assert_eq!(at, [(0, 0), (0, 2), (1, 0), (1, 0)]);
        for (x, t) in found[2..].iter().zip([61.0 / 128.0, 63.0 / 128.0]) {
            assert!((x.2 - t).abs() < 1e-12, "{} for {t}", x.2);
        }
        // the same hole clear of the line by as much, and one the line touches
        let clear = met(&grazed(-dip), 0.5).unwrap();
        assert_eq!(clear.len(), 2, "{clear:?}");
        assert_eq!(met(&grazed(0.0), 0.5), None);
    }

    /// Where the line at `m` meets a trim of its own, the walk charged to `budget`.
    fn walked(curve: &Curve2, m: f64, mut budget: Budget) -> Result<Vec<Met>, InsertError> {
        let stop = Stop::new();
        let mut meter = Meter {
            budget: &mut budget,
            stop: &stop,
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        crossed_by(curve, over, ParamAxis::U, m, &mut meter).map(Option::unwrap)
    }

    /// The steep trim of review 1319A about `m`: (m - 1/2, 0) to (m + 1/2, 1024).
    fn steep(m: f64) -> Curve2 {
        let line = Line2::new(Point2::new(m - 0.5, 0.0), Vec2::new(1.0, 1024.0));
        Curve2::Line(line.unwrap())
    }

    /// The flat net (u - m, 0, v) over u = m - 1/2 to m + 1/2 and `rows` of v, x of each row
    /// taken by its factor.
    fn flat_net(m: f64, rows: &[(f64, f64)]) -> Surface {
        let [first, last] = [rows[0].0, rows[rows.len() - 1].0];
        let v = [vec![first], rows.iter().map(|r| r.0).collect(), vec![last]].concat();
        let u = vec![m - 0.5, m - 0.5, m + 0.5, m + 0.5];
        let points = [-0.5, 0.5]
            .iter()
            .flat_map(|x| rows.iter().map(move |(v, by)| [x * by, 0.0, *v]))
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(1, u).unwrap(),
            KnotVector::new(1, v).unwrap(),
            Net::new(2, rows.len(), points).unwrap(),
            None,
        );
        Surface::Nurbs(Arc::new(net.unwrap()))
    }

    /// Where parameters are so large that they round to more than the resolution along a steep
    /// trim, the stretch a crossing is in is kept, holds it, and is told in space (review 1319A).
    /// By a rounded point the crossing was put 1.2e-7 before its place, and the net there passed
    /// for within 1e-5 of it, 1.2e-4 mm off; beside a pinched row the trim was 6.1e-5 mm past
    /// the line.
    #[test]
    fn a_crossing_known_only_to_the_rounding_is_not_taken() {
        let z = 512.0 - fmath::powi(0.5, 14);
        let e = fmath::powi(0.5, 15);
        let plain = [(0.0, 1.0), (1024.0, 1.0)];
        let pinched = [
            (0.0, 1.0),
            (z - e, 1.0),
            (z, 1024.0),
            (z + e, 1.0),
            (1024.0, 1.0),
        ];
        for (m, taken) in [(0.0, true), (fmath::powi(2.0, 30) + 10.0, false)] {
            let trim = steep(m);
            let found = walked(&trim, m, Budget::unlimited()).unwrap();
            let [met] = *found.as_slice() else {
                panic!("{found:?}");
            };
            let [lo, hi] = met.within;
            assert!(lo <= 0.5 && 0.5 <= hi, "{met:?}");
            assert!(lo <= met.t && met.t <= hi, "{met:?}");
            // a few roundings of the parameter
            assert!(hi - lo <= 8.0 * f64::EPSILON * m.max(1.0), "{met:?}");
            for rows in [&plain[..], &pinched[..]] {
                let net = flat_net(m, rows);
                // the place the edge would be cut at, and the one the rounded point gave
                for t in [met.t, 0.499_999_880_790_710_45] {
                    let p = Point3::new(t - 0.5, 0.0, 1024.0 * t);
                    let ok = held(&net, &trim, (ParamAxis::U, m), &met, t, p, 1e-5);
                    let near = t == met.t;
                    assert_eq!(ok, taken && near, "m {m}, t {t}, {} rows", rows.len());
                }
            }
        }
    }

    /// A trim whose middle is on the line, and whose slope is not proved over all of it at once,
    /// is narrowed from both sides; each step is charged.
    #[test]
    fn a_crossing_at_the_middle_of_a_wavy_trim_is_narrowed() {
        let wavy = trim(0, &[[0.0, 0.0], [0.8, 0.3], [0.2, 0.7], [1.0, 1.0]]);
        let UseGeom::Pcurve { curve, .. } = wavy.geom else {
            panic!("a trim has a curve");
        };
        let found = walked(&curve, 0.5, Budget::unlimited()).unwrap();
        let [met] = *found.as_slice() else {
            panic!("{found:?}");
        };
        assert!(met.within[0] <= 0.5 && 0.5 <= met.within[1], "{met:?}");
        assert!(met.within[1] - met.within[0] < 1e-13, "{met:?}");
        // a straight trim is one stretch, a unit; the second is the first step on it
        let one = walked(&steep(0.0), 0.25, Budget::new(1));
        assert!(
            matches!(one, Err(InsertError::Exhausted(x)) if x.limit == 1),
            "{one:?}"
        );
    }

    /// A crossing between two neighbouring parameters, where the quarter points round to the
    /// ends: the bracket is kept and the walk ends (review 1320S).
    #[test]
    fn a_crossing_between_neighbouring_parameters_ends() {
        let line = Line2::new(Point2::new(-0.6875, 0.0), Vec2::new(1.375, 1.0));
        let m = 1.5 * fmath::powi(0.5, 53);
        let found = walked(&Curve2::Line(line.unwrap()), m, Budget::new(128)).unwrap();
        let [met] = *found.as_slice() else {
            panic!("{found:?}");
        };
        // it is at 0.5 + m / 1.375, 12/11 of a step above 0.5: between the first number after 0.5
        // and `next`, the second
        let next = 0.5 + f64::EPSILON;
        assert!(met.within[0] <= 0.5 && next <= met.within[1], "{met:?}");
        assert!(
            met.within[1] - met.within[0] <= 4.0 * f64::EPSILON,
            "{met:?}"
        );
    }

    /// With the edge between the two parts gone, a piece of the wall that a split put on another
    /// face, on another surface than the wall's, is still seen (review 1319A).
    #[test]
    fn a_piece_split_off_on_another_surface_is_seen() {
        let doc = scx_brep::Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let mm = scx_num::units::Length::from_mm;
        let frame = &scx_num::frame::Frame::WORLD;
        let size = [mm(10.0), mm(10.0), mm(10.0)];
        let body = scx_make::block(frame, size, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let faces: Vec<(FaceId, Surface)> = (body.faces())
            .map(|f| (f.id(), f.surface().clone()))
            .collect();
        let [wall, other] = [0, 1].map(|i| faces[i].clone());
        let edge = body.edges().next().unwrap();
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            panic!("a block's edge has a curve");
        };
        let line = Line {
            face: wall.0,
            surface: wall.1.clone(),
            pieces: [wall.clone(), wall.clone()],
            edge: edge.id(),
            curve: curve.clone(),
            ends: Vec::new(),
            curves: Vec::new(),
        };
        let at = |since: &Changes, bands: &[FaceId]| {
            remains(&line, &body, since, &bands.iter().copied().collect())
        };
        // the edge gone, and the wall one face on its own surface
        let mut since = Changes::default();
        since.edges.removed = vec![edge.id()];
        assert!(!at(&since, &[]));
        since.faces.split = vec![scx_brep::Split {
            from: wall.0,
            pieces: vec![wall.0, other.0],
        }];
        assert!(at(&since, &[]));
        // a face the blend made of the wall is its own
        assert!(!at(&since, &[other.0]));
        // and with the piece's own id gone
        since.faces.split[0].pieces = vec![other.0];
        since.faces.removed = vec![wall.0];
        assert!(at(&since, &[]));
    }
}
