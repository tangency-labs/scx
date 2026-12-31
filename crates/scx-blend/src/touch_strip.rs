// Written for solidcorex. Apache-2.0.
//! Blends that end where two rounds touch, the wall between them narrowed to nothing (row
//! `PF10807`): the line they touch along opened to a strip of the wall of no width, the blend run
//! once on that body, and the strip sewn up again.
//!
//! Two shelves stand out of a column, the inner edges on both sides of the gap between them rounded
//! until the two rounds touch: along the **touch line** they run smoothly into each other, and the
//! column's wall `W`, which each is tangent to, has no width between them. Each shelf's side wall
//! `S` closes to a cusp at the line's end `P`: its edge with the round (the rim) leaves `P` along
//! its edge with `W` (the upright). At `P` meet the two rims, the two uprights, the touch line and,
//! where `W` is two faces there (one a level), the smooth edge between them: six edges, or five.
//!
//! Where the rounds stay apart, however little, each upright ends at a vertex of its own of three
//! edges, and a blend along the rim ends on `W` carried on past the upright. The body with the
//! rounds touching is the limit of those, and here it is written as one: the touch line becomes an
//! edge a round and, between the two faces of `W`, a middle one, all on one curve, and `P` a vertex
//! a side. The strips of `W` between them are slits of its faces, out along one edge and back along
//! the next. So each chain ends as it does beside a strip of any width, both in one pass, and
//! neither goes first.
//!
//! **What is planned** ([`lines`]), from the topology alone and before any blend: the edges at `P`
//! are these and no others, the touch line and the edge between `W`'s faces are smooth, the rims
//! convex, the uprights concave, one of the rims asked, and at `P` itself each rim leaves along its
//! upright and the same way (within rounding and never past 1e-8, or to 1e-8 where one of them is a fitted curve), the
//! sides crossing the wall and the rounds there ([`closes`]; the edges' characters are read at their
//! middles, which says nothing of `P`). No width or size is compared. The line's other end is opened too where it is such a point, and stays
//! one vertex, a slit's tip, where it is not. Every line the asks end on is planned first; all are
//! opened in one body and blended once.
//!
//! **Nothing is read off the strip.** It holds no point or number of its own: its edges are the
//! touch line, its vertices `P`, and its images on `W` are the touch line's, fitted there under the
//! operation's proofs. The blend is told one thing of it, the pairs of vertices the opening made of
//! one ([`crate::BlendOptions`]'s `opened`): the new ones made at a pair stay two, where the blend
//! takes new vertices at one point for one elsewhere, and are refused where a third vertex's comes
//! within reach of either, or where both, or one and a third's, stand on one vertex the body had. The
//! mark goes with the options through every step; one that lost it would make the two one, the wall's
//! loops would meet in it, and the body would not finish.
//!
//! **Sewing** ([`Opened::sew`]). What the blend leaves of the edges are parts of the one curve.
//! Between any two of the ends, the edges still there are zipped, two neighbours to one over the
//! stretch both have, which takes the strip between them; ends are one where the line between them
//! is proved thinner than the resolution, and the vertex kept records how far off it those moved to
//! it, or cut shorter there, end, or the strip is refused; where a chain has taken its round's edge,
//! what is left lies between `W` and what stands on the other side. The opened body never leaves this
//! module's callers.
//!
//! **What is refused as the touch line** ([`InsertError::TouchLine`], with `P` as the caller has
//! it): a refusal that names a part of a strip, or a face that closes to a point at its end; a strip
//! that cannot be opened; and one that cannot be sewn, an edge of it taken by the blend among them
//! (by a step that takes out a ring of no width, say). Every other refusal of the blend passes as it
//! is, one that names the caller's own `P` too.
//!
//! perf: every blend counts the edges at its asked edges' ends; only at five or six is their order
//! read, only in that order their convexity, and only with that the faces at `P`. A body opened fits
//! the line's image on `W`, two or four times.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done};
use scx_brep::pcurve::{FitCause, Given, PcurveWriteError};
use scx_brep::{
    Brep, Changes, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceRecord,
    Located, Locus, LoopRecord, Origin, UseGeom, VertexId, VertexRecord,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, EdgeEnd as Which, Recorded};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{SurfaceError, vertex_curve_gap};

use crate::chain::ROUNDING;
use crate::plan::{Bend, BlendAsk, Character, character};
use crate::{Blended, InsertError, PlanError};

/// What stands on one side of the touch line at its end `P` (module docs).
#[derive(Debug, Clone, Copy)]
struct Side {
    rim: EdgeId,
    upright: EdgeId,
    /// The shelf's side, between the two.
    flank: FaceId,
    /// `W`'s face there.
    wall: FaceId,
    round: FaceId,
}

/// An end `P` of a touch line.
#[derive(Debug, Clone, Copy)]
struct Cusp {
    at: VertexId,
    touch: EdgeId,
    /// The edge between `W`'s two faces, where it is two.
    seam: Option<EdgeId>,
    sides: [Side; 2],
}

/// A touch line to open: its ends at the line's start and end, one at least a cusp.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Line {
    /// The cusp it was found at, and its point.
    at: (VertexId, Point3),
    touch: EdgeId,
    ends: [Option<Cusp>; 2],
}

/// A body with its touch lines opened.
#[derive(Debug)]
pub(crate) struct Opened {
    pub(crate) body: Brep,
    changes: Changes,
    strips: Vec<Strip>,
}

/// A touch line opened.
#[derive(Debug)]
struct Strip {
    curve: Curve,
    /// The line's edges, from one round across `W` to the other.
    layers: Vec<EdgeId>,
    /// Every edge and vertex the opening made.
    split: Vec<Entity>,
    /// The vertices at each end opened, two by two: their new ones stay two.
    pairs: Vec<[VertexId; 2]>,
    refused: InsertError,
}

/// `work` units charged and the stop polled, before the walk they are for.
pub(crate) fn pay(work: usize, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    Ok(budget.charge(work as u64)?)
}

/// A walk over the uses of a face, or a copy of them, paid for: its loops before they are counted
/// over, then what they hold.
fn pay_uses(f: &FaceRecord, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    pay(f.loops.len(), budget, stop)?;
    pay(f.loops.iter().map(|l| l.uses.len()).sum(), budget, stop)
}

/// The two faces of an open edge between two; `None` for any other edge.
fn faces(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let edge = body.edge(e)?;
    if edge.start().id() == edge.end().id() {
        return None;
    }
    // a third is one too many, however many there are
    let on: Vec<FaceId> = edge.fins().take(3).map(|f| f.face).collect();
    match on[..] {
        [f, g] if f != g => Some([f, g]),
        _ => None,
    }
}

fn across([a, b]: [FaceId; 2], from: FaceId) -> Option<FaceId> {
    if a == from {
        Some(b)
    } else if b == from {
        Some(a)
    } else {
        None
    }
}

/// Every touch line an asked edge ends on in a cusp, each once, in the order of the asks (module
/// docs, "What is planned"). They are read off one body and opened together: a vertex has at most
/// one, so none takes another's end, and there are no more than the asked edges have ends.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn lines(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Line>, InsertError> {
    // the ends looked at for the unit they are charged: each a count of at most seven edges
    const A_UNIT: usize = 64;
    let mut out: Vec<Line> = Vec::new();
    let mut done: BTreeSet<VertexId> = BTreeSet::new();
    let ends = asks.iter().flat_map(|ask| {
        let size = ask.size.scale().mm();
        (ask.edges.iter())
            .filter_map(|&rim| body.edge(rim))
            .flat_map(move |e| [e.start().id(), e.end().id()].map(|v| (e.id(), v, size)))
    });
    for (k, (rim, v, size)) in ends.enumerate() {
        if (k + 1) % A_UNIT == 0 {
            crate::insert::spend(budget, stop)?;
        }
        if done.contains(&v) {
            continue;
        }
        let Some(near) = cusp(body, v, rim, size, budget, stop)? else {
            continue;
        };
        let (Some(vertex), Some(touch)) = (body.vertex(v), body.edge(near.touch)) else {
            continue;
        };
        let from_start = touch.start().id() == v;
        let far = if from_start {
            touch.end()
        } else {
            touch.start()
        };
        let other = other_end(body, &near, far, size, budget, stop)?;
        done.extend([Some(v), other.map(|c| c.at)].into_iter().flatten());
        out.push(Line {
            at: (v, vertex.point()),
            touch: near.touch,
            ends: if from_start {
                [Some(near), other]
            } else {
                [other, Some(near)]
            },
        });
    }
    Ok(out)
}

/// The cusp at the other end `far` of `near`'s line, read from the rim there of the same round:
/// `None` where it is none, or one of other faces.
fn other_end(
    body: &Brep,
    near: &Cusp,
    far: scx_brep::Vertex<'_>,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Cusp>, InsertError> {
    let [Side { round, .. }, _] = near.sides;
    // seven edges are too many for a cusp ([`shape`])
    if far.edges().take(7).count() > 6 {
        return Ok(None);
    }
    for x in far.edges() {
        crate::insert::spend(budget, stop)?;
        if x.id() != near.touch
            && faces(body, x.id()).is_some_and(|f| f.contains(&round))
            && let Some(c) = cusp(body, far.id(), x.id(), size, budget, stop)?
            && c.touch == near.touch
            && c.seam.is_some() == near.seam.is_some()
            && (c.sides.iter().zip(&near.sides))
                .all(|(a, b)| a.wall == b.wall && a.round == b.round)
        {
            return Ok(Some(c));
        }
    }
    Ok(None)
}

/// The cusp at `v` of the rim `rim`, a blend of `size` asked.
fn cusp(
    body: &Brep,
    v: VertexId,
    rim: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Cusp>, InsertError> {
    let is = |e: EdgeId, want: Character, budget: &mut Budget| match character(
        body, e, size, budget, stop,
    ) {
        Ok(c) => Ok(c == want),
        Err(PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(PlanError::Stopped) => Err(InsertError::Stopped),
        // an edge whose convexity does not read is left as it is
        Err(_) => Ok(false),
    };
    // the ring of edges reads as a cusp's from either face of the rim, the shelf's side or the
    // round: what the edges are tells which
    'ring: for c in shapes(body, v, rim) {
        for s in c.sides {
            if !is(s.rim, Character::Sharp(Bend::Convex), budget)?
                || !is(s.upright, Character::Sharp(Bend::Concave), budget)?
            {
                continue 'ring;
            }
        }
        for e in [Some(c.touch), c.seam].into_iter().flatten() {
            if !is(e, Character::Smooth, budget)? {
                continue 'ring;
            }
        }
        // an edge's character is its middle's: at `v` the faces are read
        if closes(body, &c, budget, stop)? {
            return Ok(Some(c));
        }
    }
    Ok(None)
}

/// A face read at a point: its outward normal there, and how far that can be from its normal at a
/// point of the face `off` away, to first order, for the `off` it was read with.
#[derive(Debug, Clone, Copy)]
struct Facing {
    out: Vec3,
    swing: f64,
}

/// Face `f` at the vertex point `p`, which the body has within `reach` of it; `None` where it does
/// not read.
fn facing(
    body: &Brep,
    f: FaceId,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Facing>, InsertError> {
    use Approach::{Above, Below};
    const SIDES: [[Approach; 2]; 4] = [
        [Above, Above],
        [Above, Below],
        [Below, Above],
        [Below, Below],
    ];
    crate::insert::spend(budget, stop)?;
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let s = face.surface();
    let foot = match s.invert(p, None, None, budget, stop) {
        Ok(i) => i.foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(None),
    };
    Ok((|| {
        // at a knot each side has a normal of its own, and nothing here says which the face is on:
        // every side has to read, and all as one
        let mut read: Option<(Vec3, f64)> = None;
        for side in SIDES {
            let n = s.normal(foot, side)?.as_vec();
            let [a, b] = s.principal_curvatures(foot, side)?;
            let bend = a.abs().max(b.abs());
            read = Some(match read {
                None => (n, bend),
                Some((m, _)) if n.dot(m) <= 0.0 || n.cross(m).length() > ROUNDING => return None,
                Some((m, most)) => (m, most.max(bend)),
            });
        }
        let (natural, bend) = read?;
        let swing = (reach + (s.point(foot) - p).length()) * bend;
        swing.is_finite().then_some(Facing {
            out: crate::chain::outward(body, f, natural)?,
            swing,
        })
    })())
}

/// The most a rim may turn from its upright at a cusp, as a sine, all told: a tolerance of the
/// recognition's own. It does not prove the two tangent. Neither what an edge records nor the
/// rounding it is read with adds to it. A record is of the edge's place alone (a real corner of 0.004
/// stands on an edge recorded to 9e-6 as well, review 1365A), and the rounding's bound goes with the
/// size of the coordinates (1.4e-4 for a corner of 1e-4 at 1e8 from the origin, review 1366S).
///
/// Measured on stacked shelves, a corner of a spline column and a round column, their sides upright and
/// leaning: `2.5e-9` at most near the origin and `4.7e-9` at 1e6 from it, but for the whole spline
/// column turned, whose far ends reach `3.5e-9` at 5e3 and `1.3e-8` at 1e4, which is no cusp here.
const DEPARTURE: f64 = 1e-8;

/// Whether edges `a` and `b` leave their vertex `v` the same way and along one line: to
/// [`DEPARTURE`] where either is a fitted curve, one with a recorded accuracy; else within
/// [`ROUNDING`] and the rounding of reading them, and never past [`DEPARTURE`] either.
fn one_way(body: &Brep, a: EdgeId, b: EdgeId, v: VertexId) -> bool {
    let leaving = |e: EdgeId| crate::chain::leaving(body, e, v);
    let (Some((ta, ea)), Some((tb, eb))) = (leaving(a), leaving(b)) else {
        return false;
    };
    let fitted = |e: EdgeId| body.edge(e).is_some_and(|e| e.accuracy().is_some());
    let allowed = if fitted(a) || fitted(b) {
        DEPARTURE
    } else {
        DEPARTURE.min(ROUNDING + ea + eb)
    };
    ta.dot(tb) > 0.0 && ta.cross(tb).length() <= allowed
}

/// Whether both shelves' sides close to nothing at `c`'s vertex `P`, read there and not at the
/// middles of the edges: on each side the rim leaves `P` along its upright and the same way
/// ([`one_way`]), read off the two edges themselves.
///
/// The faces at `P` are read beside that, only to refuse: the wall's and the two rounds' normals must
/// be one within what each turns over the distance the body may have `P` off the line they touch along,
/// and each side must cross them. On a tight round that allows a wide angle, so that they agree shows
/// nothing by itself. A face or an edge that does not read there is no cusp.
fn closes(body: &Brep, c: &Cusp, budget: &mut Budget, stop: &Stop) -> Result<bool, InsertError> {
    let Some(vertex) = body.vertex(c.at) else {
        return Ok(false);
    };
    for s in c.sides {
        if !one_way(body, s.rim, s.upright, c.at) {
            return Ok(false);
        }
    }
    let p = vertex.point();
    let record = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
    let on = body.edge(c.touch).and_then(scx_brep::Edge::accuracy);
    let reach = body.resolution().zone().mm() + record(vertex.accuracy()).max(record(on));
    let mut read = |f: FaceId| facing(body, f, p, reach, budget, stop);
    let [a, b] = c.sides;
    let (Some(ra), Some(rb)) = (read(a.round)?, read(b.round)?) else {
        return Ok(false);
    };
    let one = |x: Facing, y: Facing| {
        x.out.dot(y.out) > 0.0 && x.out.cross(y.out).length() <= ROUNDING + x.swing + y.swing
    };
    if !one(ra, rb) {
        return Ok(false);
    }
    for (s, round) in [(a, ra), (b, rb)] {
        let (Some(wall), Some(side)) = (read(s.wall)?, read(s.flank)?) else {
            return Ok(false);
        };
        let crosses = |x: Facing| {
            x.out.cross(side.out).length() > fmath::sin(PARALLEL_ANGLE_RAD) + x.swing + side.swing
        };
        if !(one(round, wall) && crosses(round) && crosses(wall)) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The edges at `v` in the order of a cusp's, walked round it from `rim`, the shelf's side taken
/// for one face of the rim and for the other: both may fit.
fn shapes(body: &Brep, v: VertexId, rim: EdgeId) -> Vec<Cusp> {
    faces(body, rim).map_or_default(|[a, b]| {
        [(a, b), (b, a)]
            .into_iter()
            .filter_map(|from| shape(body, v, rim, from))
            .collect()
    })
}

/// [`shapes`] with `side` the shelf's side at the rim, `round` its round.
fn shape(body: &Brep, v: VertexId, rim: EdgeId, (side, round): (FaceId, FaceId)) -> Option<Cusp> {
    let vertex = body.vertex(v)?;
    // a seventh is one too many, however many there are
    let count = vertex.edges().take(7).count();
    if !(5..=6).contains(&count) {
        return None;
    }
    let star: Vec<(EdgeId, [FaceId; 2])> = vertex
        .edges()
        .map(|e| Some((e.id(), faces(body, e.id())?)))
        .collect::<Option<_>>()?;
    // the one other edge of `face` at the vertex, and the face past it
    let past = |face: FaceId, from: EdgeId| -> Option<(EdgeId, FaceId)> {
        let mut on = star.iter().filter(|(e, f)| *e != from && f.contains(&face));
        let &(e, f) = on.next()?;
        on.next().is_none().then_some((e, across(f, face)?))
    };
    let (upright, wall) = past(side, rim)?;
    let (touch, round2) = past(round, rim)?;
    let (rim2, side2) = past(round2, touch)?;
    let (upright2, wall2) = past(side2, rim2)?;
    let seam = if wall == wall2 {
        None
    } else {
        let (seam, to) = past(wall, upright)?;
        if to != wall2 {
            return None;
        }
        Some(seam)
    };
    let mut all = vec![rim, upright, touch, rim2, upright2];
    all.extend(seam);
    all.sort_unstable();
    all.dedup();
    (all.len() == count && side != side2).then_some(Cusp {
        at: v,
        touch,
        seam,
        sides: [
            Side {
                rim,
                upright,
                flank: side,
                wall,
                round,
            },
            Side {
                rim: rim2,
                upright: upright2,
                flank: side2,
                wall: wall2,
                round: round2,
            },
        ],
    })
}

/// `body` with `lines` opened, all in one draft (module docs).
///
/// # Errors
///
/// [`InsertError::TouchLine`] where a line has no image on its wall, or the opened body does not
/// finish; a spent budget and a stop.
pub(crate) fn open(
    body: &Brep,
    lines: &[Line],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Opened, InsertError> {
    let mut d = body.edit();
    let mut strips: Vec<Strip> = Vec::with_capacity(lines.len());
    // each wall, and the first line opened on it
    let mut walls: BTreeMap<FaceId, usize> = BTreeMap::new();
    for (k, line) in lines.iter().enumerate() {
        let on: BTreeSet<FaceId> = (line.ends.iter().flatten())
            .flat_map(|c| c.sides.map(|s| s.wall))
            .collect();
        let rounds = (line.ends.iter().flatten()).flat_map(|c| c.sides.map(|s| s.round));
        for f in on.iter().copied().chain(rounds) {
            if let Some(f) = d.face(f) {
                pay_uses(f.record(), budget, cx.stop)?;
            }
        }
        strips.push(drafted(body, &mut d, line).ok_or_else(|| line.refused())?);
        for wall in on {
            walls.entry(wall).or_insert(k);
        }
    }
    for (&wall, &k) in &walls {
        let refused = || lines.get(k).map_or(InsertError::Full, Line::refused);
        let had = body
            .face(wall)
            .map(scx_brep::Face::record)
            .ok_or_else(refused)?;
        pay_uses(had, budget, cx.stop)?;
        // every use the wall had keeps its image and its record
        let given: Vec<Given> = (had.loops.iter())
            .flat_map(|l| &l.uses)
            .filter_map(|u| match &u.geom {
                UseGeom::Pcurve { curve, interval } => Some(Given {
                    edge: u.edge,
                    sense: u.sense,
                    pcurve: curve.clone(),
                    interval: *interval,
                    bound: u.bound.clone(),
                }),
                UseGeom::Point(_) => None,
            })
            .collect();
        let proofs = cx.settings.proofs;
        match d.write_pcurves_fitting_given(wall, &given, cx.doc, proofs, budget, cx.stop) {
            // a line off the wall lies on no strip of it
            Ok(fits) if fits.iter().all(|f| f.raise.is_none()) => {}
            Err(PcurveWriteError::Fit {
                cause: FitCause::Exhausted(x),
                ..
            }) => return Err(InsertError::Exhausted(x)),
            Err(PcurveWriteError::Fit {
                cause: FitCause::Stopped,
                ..
            }) => return Err(InsertError::Stopped),
            Ok(_) | Err(_) => return Err(refused()),
        }
    }
    match (d.finish(cx.doc), lines.first()) {
        (Ok((body, changes)), _) => Ok(Opened {
            body,
            changes,
            strips,
        }),
        (Err(_), first) => Err(first.map_or(InsertError::Full, Line::refused)),
    }
}

impl Line {
    /// The refusal of a blend that ends on the line.
    const fn refused(&self) -> InsertError {
        let (vertex, at) = self.at;
        InsertError::TouchLine { vertex, at }
    }
}

/// `line` of `body` opened in `d`, its images on the wall still to write.
fn drafted(body: &Brep, d: &mut Draft, line: &Line) -> Option<Strip> {
    let record = body.edge(line.touch)?;
    let EdgeShape::Curve { curve, .. } = record.shape() else {
        return None;
    };
    let near = line.ends.iter().flatten().next()?;
    let mut split: Vec<Entity> = Vec::new();
    // the line's edge on the second round, and the one between the wall's two faces
    let wanted = if near.seam.is_some() { 2 } else { 1 };
    let accuracy = record.accuracy().map(|r| Arc::new(*r));
    let mut twins = Vec::with_capacity(wanted);
    for _ in 0..wanted {
        let mut ends = [record.start().id(), record.end().id()];
        for (end, cusp) in ends.iter_mut().zip(&line.ends) {
            if cusp.is_some() {
                let old = body.vertex(*end)?;
                let mut v = VertexRecord::new(old.point());
                v.accuracy = old.accuracy().map(|r| Arc::new(*r));
                let new = d.add_vertex(v).ok()?;
                d.derive(new, Origin::Vertex(*end)).ok()?;
                split.push(new.into());
                *end = new;
            }
        }
        let mut geom = EdgeGeom::new(record.shape().clone(), ends);
        geom.accuracy.clone_from(&accuracy);
        let new = d.add_edge(geom).ok()?;
        d.derive(new, Origin::Edge(line.touch)).ok()?;
        split.push(new.into());
        twins.push((new, ends));
    }
    let &(twin, twin_ends) = twins.first()?;
    let middle = twins.get(1).copied();
    let mut pairs = Vec::new();
    for (k, cusp) in line.ends.iter().enumerate() {
        let Some(c) = cusp else { continue };
        let [_, second] = c.sides;
        let to = *twin_ends.get(k)?;
        pairs.push([c.at, to]);
        if let Some(mid) = middle.and_then(|(_, ends)| ends.get(k).copied()) {
            pairs.extend([[c.at, mid], [mid, to]]);
        }
        re_end(d, second.rim, c.at, to)?;
        re_end(d, second.upright, c.at, to)?;
        if let (Some(seam), Some((_, ends))) = (c.seam, middle) {
            re_end(d, seam, c.at, *ends.get(k)?)?;
        }
    }
    let [first, second] = near.sides;
    rename(d, second.round, line.touch, twin)?;
    // each face of the wall takes its two edges of the line, a strip between them
    let strips = match middle {
        Some((middle, _)) => vec![
            (first.wall, 0, [line.touch, middle]),
            (second.wall, 1, [twin, middle]),
        ],
        None => vec![(first.wall, 0, [line.touch, twin])],
    };
    for (wall, side, pair) in strips {
        // at each cusp the wall's two edges there, the one beside `pair`'s first edge first
        let turns = line.ends.map(|c| {
            c.map(|c| {
                let own = if side == 0 { c.sides[0] } else { c.sides[1] };
                [own.upright, c.seam.unwrap_or(c.sides[1].upright)]
            })
        });
        d.edit_face(wall, |f| slit(f, pair, turns))??;
    }
    Some(Strip {
        curve: curve.clone(),
        layers: [Some(line.touch), middle.map(|m| m.0), Some(twin)]
            .into_iter()
            .flatten()
            .collect(),
        split,
        pairs,
        refused: line.refused(),
    })
}

/// Puts the two edges `pair` of the line into the loops of a wall: at the line's start and end
/// (`turns`) between the wall's two edges there, the first of them beside `pair`'s first; at an
/// end with none, from one of the pair to the other.
fn slit(f: &mut FaceRecord, pair: [EdgeId; 2], turns: [Option<[EdgeId; 2]>; 2]) -> Option<()> {
    let mut ring = Ring::of(f);
    let none = || UseGeom::Point(Point2::new(0.0, 0.0));
    let mut run: Option<[usize; 2]> = None;
    // the way each of the pair runs is the way that leaves the wall's turn as it was
    for (k, turn) in turns.iter().enumerate() {
        let Some([own, far]) = *turn else { continue };
        let (at, own_first) = ring.turn(own, far)?;
        let leaves = if k == 0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let comes = match leaves {
            Sense::Forward => Sense::Reversed,
            Sense::Reversed => Sense::Forward,
        };
        // the pair's edge the wall runs out along from this end, and the one it comes back on
        let [a, b] = pair;
        let new = run.is_none();
        let [ua, ub] = run.unwrap_or_else(|| {
            let [sa, sb] = if own_first {
                [leaves, comes]
            } else {
                [comes, leaves]
            };
            [(a, sa), (b, sb)].map(|(e, sense)| ring.push(EdgeUse::new(e, sense, none())))
        });
        run = Some([ua, ub]);
        let (out, back) = if own_first { (ua, ub) } else { (ub, ua) };
        if new {
            // a slit's tip, until the other end is read
            ring.link(out, back);
        }
        if ring.sense(out)? != leaves || ring.sense(back)? != comes {
            return None;
        }
        let then = ring.next(at)?;
        ring.link(at, out);
        ring.link(back, then);
    }
    run?;
    f.loops = ring.loops();
    Some(())
}

/// A face's uses, each with the one after it.
struct Ring {
    uses: Vec<EdgeUse>,
    next: Vec<usize>,
    live: Vec<bool>,
}

impl Ring {
    fn of(f: &FaceRecord) -> Self {
        let mut ring = Self {
            uses: Vec::new(),
            next: Vec::new(),
            live: Vec::new(),
        };
        for l in &f.loops {
            let (from, n) = (ring.uses.len(), l.uses.len());
            for (i, u) in l.uses.iter().enumerate() {
                ring.uses.push(u.clone());
                ring.next.push(from + (i + 1) % n);
                ring.live.push(true);
            }
        }
        ring
    }

    fn push(&mut self, u: EdgeUse) -> usize {
        self.uses.push(u);
        self.next.push(self.uses.len() - 1);
        self.live.push(true);
        self.uses.len() - 1
    }

    fn link(&mut self, from: usize, to: usize) {
        if let Some(n) = self.next.get_mut(from) {
            *n = to;
        }
    }

    fn next(&self, i: usize) -> Option<usize> {
        self.next.get(i).copied()
    }

    fn before(&self, i: usize) -> Option<usize> {
        (0..self.next.len()).find(|&j| self.live.get(j) == Some(&true) && self.next(j) == Some(i))
    }

    fn sense(&self, i: usize) -> Option<Sense> {
        self.uses.get(i).map(|u| u.sense)
    }

    fn edge(&self, i: usize) -> Option<EdgeId> {
        self.uses.get(i).map(|u| u.edge)
    }

    /// The use of `a` that `b`'s follows, or of `b` that `a`'s follows, and whether it is `a`'s:
    /// `None` where neither does, or more than one.
    fn turn(&self, a: EdgeId, b: EdgeId) -> Option<(usize, bool)> {
        let mut found =
            (0..self.uses.len()).filter_map(|i| match (self.edge(i)?, self.edge(self.next(i)?)?) {
                (x, y) if (x, y) == (a, b) => Some((i, true)),
                (x, y) if (x, y) == (b, a) => Some((i, false)),
                _ => None,
            });
        let one = found.next()?;
        found.next().is_none().then_some(one)
    }

    /// Takes the one use of `a` and the one of `b` out, what stood before each run on into
    /// what stood after the other.
    fn zip(&mut self, a: EdgeId, b: EdgeId) -> Option<()> {
        let one = |e: EdgeId| {
            let mut i = (0..self.uses.len())
                .filter(|&i| self.live.get(i) == Some(&true) && self.edge(i) == Some(e));
            let k = i.next()?;
            i.next().is_none().then_some(k)
        };
        let (i, j) = (one(a)?, one(b)?);
        if self.sense(i)? == self.sense(j)? {
            return None;
        }
        let (pi, pj) = (self.before(i)?, self.before(j)?);
        let (ni, nj) = (self.next(i)?, self.next(j)?);
        if pi != j {
            self.link(pi, nj);
        }
        if pj != i {
            self.link(pj, ni);
        }
        for k in [i, j] {
            if let Some(l) = self.live.get_mut(k) {
                *l = false;
            }
        }
        Some(())
    }

    /// The loops, each from its first use in the order they were given.
    fn loops(&self) -> Vec<LoopRecord> {
        let mut left = self.live.clone();
        let mut out = Vec::new();
        for first in 0..left.len() {
            let mut uses = Vec::new();
            let mut i = first;
            while left.get(i) == Some(&true) {
                if let Some(l) = left.get_mut(i) {
                    *l = false;
                }
                uses.extend(self.uses.get(i).cloned());
                i = self.next(i).unwrap_or(first);
            }
            if !uses.is_empty() {
                out.push(LoopRecord::new(uses));
            }
        }
        out
    }
}

/// `edge`'s ends at `from` moved to `to`.
fn re_end(d: &mut Draft, edge: EdgeId, from: VertexId, to: VertexId) -> Option<()> {
    for end in &mut d.edge_mut(edge)?.ends {
        if *end == from {
            *end = to;
        }
    }
    Some(())
}

/// `face`'s uses of `from` made uses of `to`, on the same curve over `to`'s interval.
fn rename(d: &mut Draft, face: FaceId, from: EdgeId, to: EdgeId) -> Option<()> {
    let over = match d.edge(to)?.shape()? {
        EdgeShape::Curve { interval, .. } => *interval,
        EdgeShape::Collapsed => return None,
    };
    d.edit_face(face, |f| {
        for u in f.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if u.edge == from {
                u.edge = to;
                if let UseGeom::Pcurve { interval, .. } = &mut u.geom {
                    *interval = over;
                }
            }
        }
    })
}

impl Opened {
    /// The pairs of vertices whose new ones stay two.
    pub(crate) fn pairs(&self) -> Vec<[VertexId; 2]> {
        self.strips.iter().flat_map(|s| s.pairs.clone()).collect()
    }

    /// The refusal of the blend on the opened body as the caller's body has it. One that names a
    /// part of a strip, or says that a face closes to a point at its end, is that touch line's; any
    /// other passes as it is, whatever its cause.
    pub(crate) fn named(&self, refused: InsertError) -> InsertError {
        let loci = refused.loci();
        let names = |e: Entity| {
            loci.iter()
                .any(|l| matches!(l, Locus::Entity(x) if *x == e))
        };
        // the caller's own vertex stays the first of each pair
        let end = matches!(
            refused,
            InsertError::FaceClosesToPoint { .. } | InsertError::TouchLine { .. }
        );
        let of = |s: &&Strip| {
            s.split.iter().any(|&e| names(e))
                || (end && s.pairs.iter().flatten().any(|&v| names(v.into())))
        };
        (self.strips.iter())
            .find(of)
            .map_or(refused, |s| s.refused.clone())
    }

    /// The blend made on the opened body, the strips sewn up (module docs), its changes told from
    /// the caller's body. The report's work is the blend's: the caller adds what `budget` was
    /// charged.
    ///
    /// # Errors
    ///
    /// [`InsertError::TouchLine`] where the blend left an edge of a line that is no part of its
    /// curve, or the sewn body does not finish; a spent budget and a stop.
    pub(crate) fn sew(
        self,
        built: Blended,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Blended, InsertError> {
        let Blended {
            done,
            made,
            corners,
            ends: _,
        } = built;
        let mut sewing = Sewing::of(&done.body, budget, cx.stop);
        for strip in self.strips.iter().rev() {
            match strip.sewn(&mut sewing) {
                Ok(()) => {}
                Err(Unsewn::Cut(e)) => return Err(e),
                Err(Unsewn::Refused) => return Err(strip.refused.clone()),
            }
        }
        let Ok((body, more)) = sewing.d.finish(cx.doc) else {
            return Err(self
                .strips
                .first()
                .map_or(InsertError::Full, |s| s.refused.clone()));
        };
        let report = crate::insert::reported(&body, done.report.work);
        let corners = crate::made_corner::traced(corners, &self.changes);
        let changes = done.changes.then(more, &body, |o| o);
        let changes = self.changes.then(changes, &body, |o| o);
        Ok(Blended::new(
            Done::new(body, changes, report),
            made,
            corners,
        ))
    }
}

/// Why a strip was not sewn.
enum Unsewn {
    /// It cannot be: the touch line's refusal.
    Refused,
    /// The budget or the stop.
    Cut(InsertError),
}

impl From<InsertError> for Unsewn {
    fn from(e: InsertError) -> Self {
        Self::Cut(e)
    }
}

/// The blended body as its strips are sewn, each walk paid for before it is made.
struct Sewing<'a> {
    body: &'a Brep,
    d: Draft,
    /// The edges at each vertex the sewing has touched: a draft finds them by its whole edge table.
    meets: BTreeMap<VertexId, Vec<EdgeId>>,
    /// The ends of edges a strip moved, by the vertex they are at now ([`Self::cover`]).
    moved: BTreeMap<VertexId, Vec<(EdgeId, Which)>>,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

/// A piece of a layer, over its interval.
type Piece = (EdgeId, Extent1d);

impl<'a> Sewing<'a> {
    fn of(body: &'a Brep, budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            body,
            d: body.edit(),
            meets: BTreeMap::new(),
            moved: BTreeMap::new(),
            budget,
            stop,
        }
    }

    fn pay(&mut self, work: usize) -> Result<(), Unsewn> {
        Ok(pay(work, self.budget, self.stop)?)
    }

    /// The uses of the faces `edge` lies on paid for.
    fn pay_faces(&mut self, edge: EdgeId) -> Result<(), Unsewn> {
        for fin in self.d.edge(edge).ok_or(Unsewn::Refused)?.fins() {
            if let Some(f) = self.d.face(fin.face) {
                pay_uses(f.record(), self.budget, self.stop)?;
            }
        }
        Ok(())
    }

    /// The edges at `v`, a walk over them paid for: each lot of them before it is read, the first
    /// time they are.
    fn at(&mut self, v: VertexId) -> Result<&mut Vec<EdgeId>, Unsewn> {
        const LOT: usize = 64;
        if let Some(on) = self.meets.get(&v) {
            pay(on.len(), self.budget, self.stop)?;
        } else {
            let mut all = (self.body.vertex(v).into_iter())
                .flat_map(scx_brep::Vertex::edges)
                .map(scx_brep::Edge::id);
            let mut on: Vec<EdgeId> = Vec::new();
            loop {
                pay(LOT, self.budget, self.stop)?;
                let had = on.len();
                on.extend(all.by_ref().take(LOT));
                if on.len() < had + LOT {
                    break;
                }
            }
            self.meets.insert(v, on);
        }
        self.meets.get_mut(&v).ok_or(Unsewn::Refused)
    }

    /// `edge` cut at `t`: the new edge past it.
    fn split(&mut self, edge: EdgeId, t: f64) -> Result<EdgeId, Unsewn> {
        self.pay_faces(edge)?;
        let [_, end] = self.d.edge(edge).ok_or(Unsewn::Refused)?.ends();
        self.at(end)?;
        let (v, new) = self.d.split_edge(edge, t).map_err(|_| Unsewn::Refused)?;
        for e in self.at(end)? {
            if *e == edge {
                *e = new;
            }
        }
        self.meets.insert(v, vec![edge, new]);
        Ok(new)
    }

    /// Vertex `drop` made one with `keep`, its edges' ends moved there.
    fn merge(&mut self, drop: VertexId, keep: VertexId) -> Result<(), Unsewn> {
        self.at(drop)?;
        let on = self.meets.remove(&drop).ok_or(Unsewn::Refused)?;
        for &e in &on {
            let ends = self.d.edge(e).ok_or(Unsewn::Refused)?.ends();
            for (was, end) in ends.into_iter().zip([Which::Start, Which::End]) {
                if was == drop {
                    self.moved.entry(keep).or_default().push((e, end));
                }
            }
            re_end(&mut self.d, e, drop, keep).ok_or(Unsewn::Refused)?;
        }
        self.at(keep)?.extend(on);
        let zone = self.body.resolution().zone();
        let had = self.d.vertex(drop).and_then(|v| v.accuracy().copied());
        if let Some(v) = self.d.vertex_mut(keep) {
            v.accuracy = wider(v.accuracy.as_deref(), had.as_ref(), zone);
        }
        let (budget, stop) = (&mut *self.budget, self.stop);
        let one = self.d.merge_vertices(&[drop], keep, &mut || {
            pay(1, budget, stop).map_err(Unsewn::from)
        })?;
        one.ok_or(Unsewn::Refused)?;
        Ok(())
    }

    /// `edge` over `over`, a part of its interval ([`narrowed`]): an end whose parameter that
    /// changes is a changed end.
    fn narrow(&mut self, edge: EdgeId, over: Extent1d) -> Result<(), Unsewn> {
        self.pay_faces(edge)?;
        let (was, [start, end]) = match self.d.edge(edge).map(|e| (e.shape(), e.ends())) {
            Some((Some(EdgeShape::Curve { interval, .. }), ends)) => (*interval, ends),
            _ => return Err(Unsewn::Refused),
        };
        for (v, end, same) in [
            (start, Which::Start, was.min() == over.min()),
            (end, Which::End, was.max() == over.max()),
        ] {
            if !same {
                self.moved.entry(v).or_default().push((edge, end));
            }
        }
        narrowed(&mut self.d, edge, over).ok_or(Unsewn::Refused)
    }

    /// Every end moved to another vertex or to another parameter covered by its vertex's record
    /// ([`crate::insert::cover_moved`]): one that cannot be refuses the strip.
    fn cover(&mut self) -> Result<(), Unsewn> {
        let zone = self.body.resolution().zone().mm();
        for (v, ends) in core::mem::take(&mut self.moved) {
            self.pay(ends.len())?;
            // a vertex that states less than the resolution is held to what it states
            let least = (self.d.vertex(v).ok_or(Unsewn::Refused)?.accuracy())
                .and_then(Recorded::stated)
                .map_or(zone, |a| a.length().mm().min(zone));
            crate::insert::cover_moved(&mut self.d, least, v, &ends).ok_or(Unsewn::Refused)?;
        }
        Ok(())
    }
}

impl Strip {
    /// Sews the strip up. What the blend left of the layers is cut wherever another of them ends;
    /// over a stretch between two such places the pieces there are made one.
    fn sewn(&self, on: &mut Sewing<'_>) -> Result<(), Unsewn> {
        let mut over: Vec<Extent1d> = Vec::with_capacity(self.layers.len());
        for &e in &self.layers {
            let Some(EdgeShape::Curve { curve, interval }) =
                on.body.edge(e).map(scx_brep::Edge::shape)
            else {
                return Err(Unsewn::Refused);
            };
            let same = match (curve, &self.curve) {
                (Curve::Nurbs(a), Curve::Nurbs(b)) if Arc::ptr_eq(a, b) => true,
                (Curve::Nurbs(a), Curve::Nurbs(_)) => {
                    on.pay(a.knots().len())?;
                    *curve == self.curve
                }
                _ => *curve == self.curve,
            };
            if !same {
                return Err(Unsewn::Refused);
            }
            over.push(*interval);
        }
        // the places where layers end, each named by its first parameter
        let mut ends: Vec<f64> = over.iter().flat_map(|x| [x.min(), x.max()]).collect();
        ends.sort_by(f64::total_cmp);
        let mut places: Vec<f64> = Vec::new();
        for t in ends {
            let new = match places.last() {
                Some(&s) => !self.one(on, s, t)?,
                None => true,
            };
            if new {
                places.push(t);
            }
        }
        // the last place that starts no later is an end's own
        let place = |t: f64| places.partition_point(|&s| s <= t).checked_sub(1);
        let stretches = places.len().saturating_sub(1);
        let mut pieces: Vec<Vec<Piece>> = vec![Vec::new(); stretches];
        for (&e, x) in self.layers.iter().zip(&over) {
            let (Some(from), Some(to)) = (place(x.min()), place(x.max())) else {
                return Err(Unsewn::Refused);
            };
            // an edge no longer than what is taken as one place
            if from == to {
                return Err(Unsewn::Refused);
            }
            let (mut rest, mut start) = (e, x.min());
            for (k, row) in pieces.iter_mut().enumerate().take(to).skip(from) {
                let stop = if k + 1 == to {
                    x.max()
                } else {
                    *places.get(k + 1).ok_or(Unsewn::Refused)?
                };
                let past = if k + 1 == to {
                    None
                } else {
                    Some(on.split(rest, stop)?)
                };
                row.push((rest, Extent1d::new(start, stop).ok_or(Unsewn::Refused)?));
                if let Some(past) = past {
                    (rest, start) = (past, stop);
                }
            }
        }
        // the ends at one place are one vertex, the caller's own where one is there
        for k in 0..places.len() {
            let mut at: Vec<VertexId> = Vec::new();
            let before = k.checked_sub(1).and_then(|j| pieces.get(j));
            for (row, end) in [(pieces.get(k), 0), (before, 1)] {
                for (e, _) in row.into_iter().flatten() {
                    let ends = on.d.edge(*e).ok_or(Unsewn::Refused)?.ends();
                    at.extend(ends.get(end));
                }
            }
            at.sort_unstable();
            at.dedup();
            let (&keep, drop) = at.split_first().ok_or(Unsewn::Refused)?;
            for &v in drop {
                on.merge(v, keep)?;
            }
        }
        for row in &pieces {
            let Some((&(keep, first), drops)) = row.split_first() else {
                continue;
            };
            if drops.is_empty() {
                continue;
            }
            // the pieces made one run over what all of them do: no use is asked past the
            // stretch its image was made over, and what is left out at an end is thinner than
            // the resolution
            let (from, to) = drops
                .iter()
                .fold((first.min(), first.max()), |(a, b), (_, x)| {
                    (a.max(x.min()), b.min(x.max()))
                });
            let over = Extent1d::new(from, to).ok_or(Unsewn::Refused)?;
            if self.one(on, from, to)? {
                return Err(Unsewn::Refused);
            }
            on.narrow(keep, over)?;
            for &(drop, _) in drops {
                on.pay_faces(keep)?;
                on.pay_faces(drop)?;
                zip(&mut on.d, keep, drop, on.body.resolution().zone()).ok_or(Unsewn::Refused)?;
            }
        }
        on.cover()
    }

    /// Whether the line's points at `s <= t` are one end: the stretch of the line between them, which
    /// the sewing leaves out, proved thinner than the resolution (one of exactly the resolution
    /// stays). Points proved no nearer than that are two, whatever the line is between them. Points
    /// near each other are two with more of the line between them; a stretch neither proved, or of
    /// more than `PIECES` knots, is refused before any of it is read.
    fn one(&self, on: &mut Sewing<'_>, s: f64, t: f64) -> Result<bool, Unsewn> {
        const PIECES: usize = 64;
        on.pay(1)?;
        let Some(over) = Extent1d::new(s, t).filter(|x| x.length() > 0.0) else {
            return Ok(true);
        };
        let zone = on.body.resolution().zone().mm();
        let at = self.curve.point(s);
        let off = |t: f64| vertex_curve_gap(at, &self.curve, t).map_err(|_| Unsewn::Refused);
        // `at` is the line's point at `s` but for its rounding, the first of the two
        if (Ivl::from(off(t)?.lower()) - Ivl::from(off(s)?.upper())).lo >= zone {
            return Ok(false);
        }
        if let Curve::Nurbs(n) = &self.curve {
            let k = n.knots();
            let inside = k.partition_point(|&x| x < t) - k.partition_point(|&x| x <= s);
            if inside >= PIECES {
                return Err(Unsewn::Refused);
            }
        }
        on.pay(PIECES)?;
        match self.curve.length_at_most(over, zone.next_down(), PIECES) {
            Ok(Some(one)) => Ok(one),
            Ok(None) | Err(_) => Err(Unsewn::Refused),
        }
    }
}

/// The record that holds what both of two do, of two edges or two vertices made one: the larger
/// length, or the resolution `zone` where one says less than that and the other nothing
/// ([`Recorded::larger_covers`]).
fn wider(a: Option<&Recorded>, b: Option<&Recorded>, zone: Length) -> Option<Arc<Recorded>> {
    let mut both = match (a, b) {
        (Some(a), Some(b)) => {
            let (more, less) = if a.acc < b.acc { (b, a) } else { (a, b) };
            Recorded {
                acc: more.acc,
                basis: more.basis.join(less.basis),
            }
        }
        (one, other) => *one.or(other)?,
    };
    if !Recorded::larger_covers(a, b, zone) {
        both = Recorded {
            acc: Accuracy::new(zone)?,
            basis: Basis::Measured.join(both.basis),
        };
    }
    Some(Arc::new(both))
}

/// `edge` and its uses over `over`, a part of its interval.
fn narrowed(d: &mut Draft, edge: EdgeId, over: Extent1d) -> Option<()> {
    let on: BTreeSet<FaceId> = d.edge(edge)?.fins().map(|f| f.face).collect();
    match &mut d.edge_mut(edge)?.shape {
        EdgeShape::Curve { interval, .. } => *interval = over,
        EdgeShape::Collapsed => return None,
    }
    for f in on {
        rename(d, f, edge, edge)?;
    }
    Some(())
}

/// `drop` sewn onto `keep`, the same piece of one curve, the strip between them gone.
fn zip(d: &mut Draft, keep: EdgeId, drop: EdgeId, zone: Length) -> Option<()> {
    let on = |d: &Draft, e: EdgeId| -> Option<Vec<FaceId>> {
        Some(d.edge(e)?.fins().map(|f| f.face).collect())
    };
    let (a, b) = (on(d, keep)?, on(d, drop)?);
    let mut shared = a.iter().filter(|f| b.contains(f));
    let (&strip, None) = (shared.next()?, shared.next()) else {
        return None;
    };
    let past = *b.iter().find(|&&f| f != strip)?;
    d.edit_face(strip, |f| {
        let mut ring = Ring::of(f);
        ring.zip(keep, drop)?;
        f.loops = ring.loops();
        Some(())
    })??;
    rename(d, past, drop, keep)?;
    let had = d.edge(drop)?.accuracy().copied();
    let kept = d.edge_mut(keep)?;
    kept.accuracy = wider(kept.accuracy.as_deref(), had.as_ref(), zone);
    d.merge_edge(drop, keep)?;
    Some(())
}

#[cfg(test)]
mod tests;
