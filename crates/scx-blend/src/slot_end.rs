// Written for solidcorex. Apache-2.0.
//! A slot-shaped flat its blend uses up: the round or chamfer all round the end of a slot-shaped post,
//! or round the floor of a slot-shaped pocket, by half the slot's width (row `PF12071`, issue #2675).
//!
//! **The case.** The flat `F` is what lies within `R` of a segment `c0 c1`: two sides along it and a
//! half circle about each end, tangent to one another. Every wall is square to `F` and all go one
//! way from it, back into the part (a post) or out of it (a pocket's floor). A blend of `s` all
//! round leaves what lies within `R - s` of the segment, so at `R` the two long rails meet in the
//! segment itself and the rail of each end shrinks to a point of it. The traced blend has no rail there.
//! [`crate::arched_top`] does not read this flat: it is no common part of its edges' discs.
//!
//! **What is built** ([`build`]), in closed form and written straight into the body's faces (no
//! Boolean). With `d` the way the walls go, each rim edge moves by `R d` down its wall, each upright
//! between two walls is cut there, and `F` gives way to one face for each rim edge:
//!
//! - along a side the cylinder of `R` about the segment moved by `R d`, or a chamfer's plane;
//! - round an end the ball of `R` about the segment's end so moved, its pole on that end, or a
//!   chamfer's cone, its apex there.
//!
//! Neighbours meet in the section over the vertex they share, so a seam in the rim stays at its place,
//! and the two sides meet along the segment, cut where a side's own vertices stand over it.
//!
//! **Decided** ([`find`]) before anything is built, from the flat, its walls and the boxes of all
//! other faces and edges, read with the part turned into the flat's frame: none may reach what the
//! blend takes or fills. The kept side is convex, so a box with its corners in it lies in it whole.
//!
//! **How near `R`.** A blend of `s < R` leaves a flat `2 (R - s)` wide. The body at `R` stands for it only
//! where that whole width is shown thinner than the resolution, and records the strip ([`Lost`]); a flat of
//! the resolution or more stays, so the blend is left to the routes there are. Past `R` by more than the
//! numbers' rounding no ball rolls: refused naming `R`, where that builds. The accuracies the edges and faces
//! record have no part in either: a loose edge is no leave to build another size.
//!
//! **How near a slot**: the rim may stand off the ideal one by [`OFF`] of the resolution; past the
//! coordinates' rounding the new edges record it. Half its width is then a range ([`Widths`]), read from all its
//! arcs and sides wherever its loop starts: the least of it is `R`, what is built and what a size may not
//! pass, and the most of it is what a flat's width is told by.
//!
//! **Its work.** The rim is read no further than the picks go. All else is paid before it is walked, on one
//! budget with the build and what is blended after it.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use std::sync::Arc;

use scx_brep::op::{Cx, Done};
use scx_brep::pcurve::shifted;
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin,
    UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::Budget;
use scx_num::cert::{EdgeEnd, Recorded};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{ExactRound, Section};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface};

use crate::insert::{Blended, reported};
use crate::taken_whole::Lost;
use crate::{BlendAsk, Chamfer, InsertError, MadeBlend, MadeFace, Size};

/// How far the rim may stand off the ideal slot's, as a share of the resolution.
const OFF: f64 = 0.1;

/// One edge of the rim, in the flat's loop order.
#[derive(Clone)]
struct Side {
    edge: EdgeId,
    /// The way the loop runs it.
    sense: Sense,
    wall: FaceId,
    /// The index of its ask.
    ask: usize,
    /// The end of the segment an arc is about; `None` for a side along it.
    about: Option<usize>,
}

/// A vertex of the rim, where the side of its index starts.
#[derive(Clone)]
struct Corner {
    vertex: VertexId,
    at: Point3,
    /// The upright between the two walls, with whether it starts here; `None` where one wall goes on.
    upright: Option<(EdgeId, bool)>,
    /// How far along the segment it stands.
    along: f64,
}

/// A flat its blend uses up ([`find`]).
pub(crate) struct SlotEnd {
    flat: FaceId,
    sides: Vec<Side>,
    corners: Vec<Corner>,
    /// The segment's ends, on the flat.
    ends: [Point3; 2],
    /// From the first end to the second, the way the walls go, and the flat's own normal.
    along: Vec3,
    down: Vec3,
    up: Vec3,
    /// Half the width: the size built.
    half: f64,
    round: bool,
    /// How far the rim stands off the ideal one, 0 within the rounding.
    off: f64,
    lost: Option<(f64, f64)>,
}

impl SlotEnd {
    /// The rim's edges.
    pub(crate) fn edges(&self) -> BTreeSet<EdgeId> {
        self.sides.iter().map(|s| s.edge).collect()
    }

    /// What of the flat the size asked leaves and the body built does not, to be recorded.
    pub(crate) fn lost(&self) -> Option<Lost> {
        self.lost.map(|(area, bound)| Lost {
            face: self.flat,
            area,
            bound,
        })
    }

    /// The point of the segment `t` along.
    fn on_segment(&self, t: f64) -> Point3 {
        match self.ends {
            [a, _] if t <= 0.0 => a,
            [a, b] if t >= (b - a).length() => b,
            [a, _] => a + self.along * t,
        }
    }
}

/// Half the width of a rim as it is drawn, from the segment to each of its arcs and sides: each a value and the
/// rounding it was read to.
struct Widths(Vec<(f64, f64)>);

impl Widths {
    /// `R`: the least, as the arcs' own least radius `arcs` says it where no other is less past the rounding.
    fn least(&self, arcs: f64) -> f64 {
        (self.0.iter())
            .filter(|(w, by)| w + by < arcs)
            .fold(arcs, |r, (w, _)| r.min(*w))
    }

    /// No less than the most.
    fn most(&self) -> f64 {
        self.0.iter().fold(0.0, |r, (w, by)| r.max(w + by))
    }

    /// Whether `size` is past any of them.
    fn passed_by(&self, size: f64) -> bool {
        self.0.iter().any(|(w, by)| size > w + by)
    }

    /// Whether `size` is short of any of them.
    fn wider_than(&self, size: f64) -> bool {
        self.0.iter().any(|(w, by)| w - by > size)
    }
}

/// The arcs' centres about one end of the segment, as the box that holds them.
struct End([Point3; 2]);

impl End {
    fn middle(&self) -> Point3 {
        self.0[0] + (self.0[1] - self.0[0]) * 0.5
    }

    /// Takes the centre `o` in; `false` where the box would be wider than `within`.
    fn takes(&mut self, o: Point3, within: f64) -> bool {
        let [lo, hi] = self.0;
        let lo = Point3::new(lo.x.min(o.x), lo.y.min(o.y), lo.z.min(o.z));
        let hi = Point3::new(hi.x.max(o.x), hi.y.max(o.y), hi.z.max(o.z));
        if (hi - lo).length() > within {
            return false;
        }
        self.0 = [lo, hi];
        true
    }
}

/// The size of a blend this module builds, and whether it is a round.
fn sized(ask: &BlendAsk) -> Option<(f64, bool)> {
    match (&ask.size, &ask.section) {
        (Size::Radius(r), Section::Circle) => Some((r.mm(), true)),
        (Size::Chamfer(Chamfer::Equal(d)), Section::Chord) => Some((d.mm(), false)),
        _ => None,
    }
}

/// The first flat of `body` that `asks` use up (module docs), `None` where there is none to build
/// here.
///
/// # Errors
///
/// [`InsertError::TooLarge`] for a size past half the width, naming that half; a spent budget or a stop.
pub(crate) fn find(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<SlotEnd>, InsertError> {
    let mut of: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut flats: BTreeSet<FaceId> = BTreeSet::new();
    for (i, a) in asks.iter().enumerate() {
        if sized(a).is_none() {
            continue;
        }
        for &e in &a.edges {
            of.insert(e, i);
            if let Some(edge) = body.edge(e)
                && matches!(
                    edge.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                )
            {
                flats.extend(edge.fins().map(|f| f.face));
            }
        }
    }
    for f in flats {
        cx.stop.check()?;
        // perf: each flat's loop is read once and no further than its first edge not asked: no more
        // than the picks, which are paid for. What is past that is paid in `read`.
        if let Some(found) = read(body, f, asks, &of, budget, cx)? {
            return Ok(Some(found));
        }
    }
    Ok(None)
}

/// The flat `f` read as [`find`] says.
fn read(
    body: &Brep,
    f: FaceId,
    asks: &[BlendAsk],
    of: &BTreeMap<EdgeId, usize>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<SlotEnd>, InsertError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let (Surface::Plane(plane), [lp]) = (face.surface(), face.record().loops.as_slice()) else {
        return Ok(None);
    };
    let up = Vec3::from(plane.frame().z());
    let zone = body.resolution().zone().mm();
    let within = OFF * zone;
    let n = lp.uses.len();
    // the rim: lines and circles, asked at one size, each between the flat and a wall of its kind
    let mut sides: Vec<Side> = Vec::with_capacity(n);
    let mut about_ends: Vec<End> = Vec::new();
    // the arcs' least and greatest radius
    let mut radii = [f64::INFINITY, 0.0_f64];
    let mut size = None;
    let mut corners: Vec<Corner> = Vec::with_capacity(n);
    for u in &lp.uses {
        cx.stop.check()?;
        let (Some(&ask), Some(edge)) = (of.get(&u.edge), body.edge(u.edge)) else {
            return Ok(None);
        };
        let Some(own) = asks.get(ask).and_then(sized) else {
            return Ok(None);
        };
        if *size.get_or_insert(own) != own {
            return Ok(None);
        }
        let mut walls = edge.fins().map(|x| x.face).filter(|&g| g != f);
        let (Some(wall), None) = (walls.next(), walls.next()) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return Ok(None);
        };
        let about = match curve {
            Curve::Line(_) => None,
            Curve::Circle(c) => {
                let (o, r) = (c.frame().origin(), c.radius().mm());
                radii = [radii[0].min(r), radii[1].max(r)];
                if radii[1] - radii[0] > within {
                    return Ok(None);
                }
                match about_ends.iter_mut().position(|e| e.takes(o, within)) {
                    Some(known) => Some(known),
                    // a third centre: no slot
                    None if about_ends.len() == 2 => return Ok(None),
                    None => {
                        about_ends.push(End([o, o]));
                        Some(about_ends.len() - 1)
                    }
                }
            }
            _ => return Ok(None),
        };
        let vertex = edge.geometry().start(u.sense);
        let Some(at) = body.vertex(vertex).map(scx_brep::Vertex::point) else {
            return Ok(None);
        };
        corners.push(Corner {
            vertex,
            at,
            upright: None,
            along: 0.0,
        });
        sides.push(Side {
            edge: u.edge,
            sense: u.sense,
            wall,
            ask,
            about,
        });
    }
    let (Some((size, round)), [a, b]) = (size, about_ends.as_slice()) else {
        return Ok(None);
    };
    let (a, b) = (a.middle(), b.middle());
    let half = radii[0];
    let long = (b - a).length();
    let Some(along) = (b - a).normalized().map(Vec3::from) else {
        return Ok(None);
    };
    if long <= zone {
        return Ok(None);
    }
    // a flat of the resolution or more stays, and is built as any other
    if 2.0 * (half - size) >= zone {
        return Ok(None);
    }
    // the uprights, all one way from the flat
    let mut down: Option<Vec3> = None;
    let place: BTreeMap<VertexId, usize> = corners
        .iter()
        .enumerate()
        .map(|(i, c)| (c.vertex, i))
        .collect();
    if place.len() != n {
        return Ok(None);
    }
    budget.charge((n + body.edges().len()) as u64)?;
    let rim: BTreeSet<EdgeId> = sides.iter().map(|s| s.edge).collect();
    for e in body.edges().filter(|e| !rim.contains(&e.id())) {
        cx.stop.check()?;
        let ends = e.ends();
        for (k, v) in ends.iter().enumerate() {
            let Some(c) = place.get(v).and_then(|&i| corners.get_mut(i)) else {
                continue;
            };
            let EdgeShape::Curve {
                curve: curve @ Curve::Line(_),
                interval,
            } = e.shape()
            else {
                return Ok(None);
            };
            let run = curve.point(interval.max()) - curve.point(interval.min());
            let run = if k == 0 { run } else { -run };
            let way = if run.dot(up) < 0.0 { -up } else { up };
            let straight = (run - way * run.dot(way)).length() <= within;
            if c.upright.is_some()
                || !straight
                || run.dot(way) <= half + zone
                || down.is_some_and(|d| d.dot(way) < 0.0)
            {
                return Ok(None);
            }
            down = Some(way);
            c.upright = Some((e.id(), k == 0));
        }
    }
    let Some(down) = down else {
        return Ok(None);
    };
    // the ideal slot, how far the rim and its walls stand off it, and half its width as each edge has it
    let far = [a, b]
        .iter()
        .map(|p| (*p - Point3::ORIGIN).length())
        .fold(half + long, f64::max);
    let read_to = gamma(256) * far;
    let mut widths = Widths(Vec::with_capacity(2 * n));
    let across = up.cross(along);
    let mut off = 0.0_f64;
    let mut round_way = 0.0;
    for c in &mut corners {
        let w = c.at - a;
        c.along = w.dot(along).clamp(0.0, long);
        // (a side's end is the segment's own)
        for t in [0.0, long] {
            if (c.along - t).abs() <= within {
                c.along = t;
            }
        }
        let foot = a + along * c.along;
        off = off
            .max(((c.at - foot).length() - half).abs())
            .max(w.dot(up).abs());
    }
    off = off.max((b - a).dot(up).abs());
    for (i, s) in sides.iter().enumerate() {
        let (Some(p), Some(q)) = (corners.get(i), corners.get((i + 1) % n)) else {
            return Ok(None);
        };
        let (Some(edge), Some(wall)) = (body.edge(s.edge), body.face(s.wall)) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let turn = interval.max() - interval.min();
        match (curve, wall.surface(), s.about) {
            (Curve::Line(_), Surface::Plane(w), None) => {
                // on one side of the segment, over it, its wall square to the flat
                let (y, z) = ((p.at - a).dot(across), (q.at - a).dot(across));
                off = off
                    .max((y.abs() - half).abs())
                    .max((z.abs() - half).abs())
                    .max(Vec3::from(w.frame().z()).dot(up).abs() * half);
                for v in [p.at, q.at] {
                    let t = (v - a).dot(along);
                    off = off.max(-t).max(t - long);
                }
                if y * z <= 0.0 {
                    return Ok(None);
                }
                widths.0.extend([(y.abs(), read_to), (z.abs(), read_to)]);
                round_way += (q.at - p.at).length();
            }
            (Curve::Circle(c), Surface::Cylinder(w), Some(end)) => {
                let o = c.frame().origin();
                let r = c.radius().mm();
                let aside = (o - if end == 0 { a } else { b }).length();
                off = off.max(aside);
                if aside > 0.0 {
                    let by = gamma(1024) * r + read_to;
                    widths.0.extend([(r - aside, by), (r + aside, by)]);
                } else {
                    widths.0.push((r, gamma(1024) * r));
                }
                let z = Vec3::from(w.frame().z());
                let beside = w.frame().origin() - o;
                off = off
                    .max((beside - z * beside.dot(z)).length())
                    .max((w.radius().mm() - half).abs())
                    .max((r - half).abs())
                    .max(z.cross(up).length() * half)
                    .max(Vec3::from(c.frame().z()).cross(up).length() * half);
                // bowed out past its own end
                let out = if end == 0 { -along } else { along };
                if (curve.point(interval.mid()) - o).dot(out) <= 0.0 {
                    return Ok(None);
                }
                round_way += turn.abs() * half;
            }
            _ => return Ok(None),
        }
    }
    // each side and each end run through once
    // two vertices of the sides over one place of the segment stand there together, or clear of each other
    let mut over: Vec<f64> = corners.iter().map(|c| c.along).chain([0.0, long]).collect();
    over.sort_by(f64::total_cmp);
    let rounding = gamma(4096) * (half + long);
    if over
        .windows(2)
        .any(|w| matches!(w, [p, q] if (rounding..=zone).contains(&(q - p))))
    {
        return Ok(None);
    }
    let whole = 2.0 * long + 2.0 * PI * half;
    #[allow(clippy::cast_precision_loss)] // a loop's edge count, exact
    let slack = (n as f64 + 8.0) * within;
    if !(off <= within && (round_way - whole).abs() <= slack) {
        return Ok(None);
    }
    // the least half width is the one built, and the flat it takes thin all over
    let (least, most) = (widths.least(half), widths.most());
    if 2.0 * (most - size) * (1.0 + gamma(16)) >= zone {
        return Ok(None);
    }
    off += half - least;
    let half = least;
    if off <= read_to {
        off = 0.0;
    }
    let slot = SlotEnd {
        flat: f,
        sides,
        corners,
        ends: [a, b],
        along,
        down,
        up,
        half,
        round,
        off,
        lost: widths
            .wider_than(size)
            .then(|| lost(most - size, [long, most], round)),
    };
    if !clear(body, &slot, long, zone, budget, cx)? {
        return Ok(None);
    }
    if widths.passed_by(size) {
        let first = slot
            .sides
            .first()
            .map_or_else(|| EdgeId::from_raw(0), |s| s.edge);
        return Err(InsertError::too_large(first, half));
    }
    Ok(Some(slot))
}

/// The area a blend `left` short of `half` leaves of the flat, and a bound on the volume between it and
/// the one built.
fn lost(left: f64, [long, half]: [f64; 2], round: bool) -> (f64, f64) {
    let more = 1.0 + gamma(1024);
    let area = left * (2.0 * long + PI * left) * more;
    // the rim's length is the longest way round any of the sections
    let share = if round { 1.0 - FRAC_PI_4 } else { 0.5 };
    let section = share * left * (2.0 * half - left);
    (area, (2.0 * long + 2.0 * PI * half) * section * more)
}

/// Whether nothing of `body` but the flat and its walls reaches what the blend takes or fills
/// (module docs).
///
/// # Errors
///
/// A spent budget or a stop.
// perf: a copy of the part turned into the flat's frame and a box for each of its faces and edges, only
// where a slot-shaped flat is used up
fn clear(
    body: &Brep,
    s: &SlotEnd,
    long: f64,
    zone: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let across = s.down.cross(s.along);
    let Ok(turn) = Affine::into_plane_frame(s.ends[0], s.along, across) else {
        return Ok(false);
    };
    budget.charge((body.faces().len() + body.edges().len()) as u64)?;
    let mut draft = body.edit();
    if draft.transform(&turn, cx.doc).is_err() {
        return Ok(false);
    }
    let Ok((turned, _)) = draft.finish(cx.doc) else {
        return Ok(false);
    };
    let own: BTreeSet<EdgeId> = s
        .edges()
        .into_iter()
        .chain(s.corners.iter().filter_map(|c| c.upright.map(|u| u.0)))
        .collect();
    let walls: BTreeSet<FaceId> = s.sides.iter().map(|x| x.wall).chain([s.flat]).collect();
    let half = s.half;
    let stands = |b: Option<Extent3d>| {
        let Some(b) = b else { return false };
        let (lo, hi) = (b.min(), b.max());
        // beside the slot, or past the blend's depth
        if hi.x < -half - zone
            || lo.x > long + half + zone
            || hi.y < -half - zone
            || lo.y > half + zone
            || hi.z < -zone
            || lo.z > half
        {
            return true;
        }
        // or within the convex side it keeps
        lo.z > 0.0
            && [lo.x, hi.x].iter().all(|&x| {
                [lo.y, hi.y].iter().all(|&y| {
                    let past = fmath::hypot(x - x.clamp(0.0, long), y);
                    let rise = (half - lo.z).max(0.0);
                    if s.round {
                        fmath::hypot(past, rise) < half - zone
                    } else {
                        past + rise < half - 2.0 * zone
                    }
                })
            })
    };
    for f in turned.faces().filter(|f| !walls.contains(&f.id())) {
        cx.stop.check()?;
        if !stands(f.bounding_box()) {
            return Ok(false);
        }
    }
    for e in turned.edges().filter(|e| !own.contains(&e.id())) {
        cx.stop.check()?;
        if !stands(e.bounding_box()) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `curve` moved by `by`.
fn moved(curve: &Curve, by: Vec3) -> Option<Curve> {
    match curve {
        Curve::Line(l) => Line::new(l.origin() + by, l.direction())
            .ok()
            .map(Curve::Line),
        Curve::Circle(c) => {
            let f = c.frame();
            let f = Frame::from_axes(f.origin() + by, f.x().into(), f.z().into()).ok()?;
            Circle::new(f, c.radius(), c.sense())
                .ok()
                .map(Curve::Circle)
        }
        _ => None,
    }
}

/// The use `u` of an edge on `wall`, for that edge moved by `by` along the wall: its pcurve moves by
/// one step in uv.
fn carried(u: &EdgeUse, edge: EdgeId, wall: &Surface, by: Vec3) -> Option<EdgeUse> {
    let UseGeom::Pcurve { curve, interval } = &u.geom else {
        return None;
    };
    // (the step is told as one whole period of that length)
    let (moves, step) = match wall {
        Surface::Plane(p) => {
            let (x, y) = (by.dot(*p.frame().x()), by.dot(p.frame().y().into()));
            ([1.0, 1.0], [Some(x), Some(y)])
        }
        Surface::Cylinder(c) => ([0.0, 1.0], [None, Some(by.dot(c.frame().z().into()))]),
        _ => return None,
    };
    let mut next = u.clone();
    next.edge = edge;
    next.geom = UseGeom::Pcurve {
        curve: shifted(curve, moves, step)?,
        interval: *interval,
    };
    Some(next)
}

/// An edge from `a` to `b` of the draft along `curve`, recorded `off` its faces' own.
fn edge(
    draft: &mut Draft,
    curve: Curve,
    over: Extent1d,
    ends: [VertexId; 2],
    off: Option<&Arc<Recorded>>,
    from: Origin,
) -> Result<EdgeId, InsertError> {
    let shape = EdgeShape::Curve {
        curve,
        interval: over,
    };
    let mut g = EdgeGeom::new(shape, ends);
    g.accuracy = off.cloned();
    let id = draft.add_edge(g)?;
    draft.derive(id, from)?;
    Ok(id)
}

/// Notes in `at` that the edge `id` starts at the vertex of the first place and ends at that of the second;
/// a place `at` does not have is another list's.
fn ends_at(at: &mut [Vec<(EdgeId, EdgeEnd)>], id: EdgeId, places: [usize; 2]) {
    for (place, end) in places.into_iter().zip([EdgeEnd::Start, EdgeEnd::End]) {
        if let Some(ending) = at.get_mut(place) {
            ending.push((id, end));
        }
    }
}

/// `body` with the blend `s` in place of its flat (module docs).
///
/// # Errors
///
/// A body the pieces do not close ([`InsertError::Finish`]), a spent budget or a stop.
///
/// The work is left in `budget`, for the caller to note.
pub(crate) fn build(
    body: &Brep,
    s: &SlotEnd,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Blended, InsertError> {
    let first = s
        .sides
        .first()
        .map_or_else(|| EdgeId::from_raw(0), |x| x.edge);
    let bad = || InsertError::Side { edge: first };
    let n = s.sides.len();
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    budget.charge(16 * n as u64)?;
    // each upright's cut writes its two walls again, and each wall is written once more
    let mut written = 0;
    for (i, x) in s.sides.iter().enumerate() {
        cx.stop.check()?;
        let uses = |f: FaceId| {
            body.face(f)
                .map_or(0, |f| f.record().loops.iter().map(|l| l.uses.len()).sum())
        };
        let cuts = [i, (i + 1) % n]
            .iter()
            .filter(|&&k| s.corners.get(k).is_some_and(|c| c.upright.is_some()))
            .count();
        let new = usize::from(walls.insert(x.wall));
        if cuts + new > 0 {
            written += (cuts + new) * uses(x.wall);
        }
    }
    budget.charge(written as u64)?;
    let off = crate::insert::use_bound(Some(4.0 * s.off)).map_err(|_| bad())?;
    let deep = s.down * s.half;
    let mut draft = body.edit();
    let flat = body.face(s.flat).ok_or_else(bad)?.record().clone();

    // the uprights cut at the rails
    let mut feet: Vec<(VertexId, Point3)> = Vec::with_capacity(n);
    let mut cut: BTreeSet<EdgeId> = BTreeSet::new();
    // the edges that end at each new vertex
    let mut at_feet: Vec<Vec<(EdgeId, EdgeEnd)>> = vec![Vec::new(); n];
    for (c, ending) in s.corners.iter().zip(&mut at_feet) {
        cx.stop.check()?;
        let Some((e, starts)) = c.upright else {
            let p = c.at + deep;
            let v = draft.add_vertex(VertexRecord::new(p))?;
            draft.derive(v, Origin::Vertex(c.vertex))?;
            feet.push((v, p));
            continue;
        };
        let edge = draft.edge(e).ok_or_else(bad)?;
        let EdgeShape::Curve {
            curve: curve @ Curve::Line(l),
            interval,
        } = &edge.geometry().shape
        else {
            return Err(bad());
        };
        let step = s.half / l.direction().length();
        let t = if starts {
            interval.min() + step
        } else {
            interval.max() - step
        };
        let p = curve.point(t);
        let (v, after) = draft.split_edge(e, t).map_err(|_| bad())?;
        cut.insert(if starts { e } else { after });
        ending.push(if starts {
            (after, EdgeEnd::Start)
        } else {
            (e, EdgeEnd::End)
        });
        feet.push((v, p));
    }

    // the segment: its vertices and the edges between them
    let long = (s.ends[1] - s.ends[0]).length();
    let near = body.resolution().zone().mm();
    let mut knots: Vec<f64> = vec![0.0, long];
    let turned = |i: usize| s.sides.get(i).is_some_and(|x| x.about.is_some());
    for (i, c) in s.corners.iter().enumerate() {
        let on_side = !turned(i) && !turned((i + n - 1) % n);
        if on_side {
            knots.push(c.along);
        }
    }
    // (two that are not one place are farther apart than `near`: [`read`])
    knots.sort_by(f64::total_cmp);
    knots.dedup_by(|b, a| *b - *a <= near);
    let mut tops: Vec<(VertexId, Point3)> = Vec::with_capacity(knots.len());
    for &t in &knots {
        let p = s.on_segment(t);
        let v = draft.add_vertex(VertexRecord::new(p))?;
        draft.derive(v, Origin::Face(s.flat))?;
        tops.push((v, p));
    }
    let mut at_tops: Vec<Vec<(EdgeId, EdgeEnd)>> = vec![Vec::new(); tops.len()];
    let mut ridge: Vec<EdgeId> = Vec::with_capacity(knots.len());
    for (k, w) in tops.windows(2).enumerate() {
        cx.stop.check()?;
        let &[(a, p), (b, q)] = w else { continue };
        let line = Line::new(p, q - p).map_err(|_| bad())?;
        let over = Extent1d::new(0.0, 1.0).ok_or_else(bad)?;
        let from = Origin::Face(s.flat);
        let ends = [a, b];
        let id = edge(
            &mut draft,
            Curve::Line(line),
            over,
            ends,
            off.as_ref(),
            from,
        )?;
        ends_at(&mut at_tops, id, [k, k + 1]);
        ridge.push(id);
    }
    // the knot over a side's vertex, the one within `near` of it
    let nearest = |t: f64| {
        let k = knots.partition_point(|&k| k < t - near);
        knots.get(k).is_some_and(|&k| k <= t + near).then_some(k)
    };

    // the section over each corner, from its foot to the segment
    let mut sections: Vec<(EdgeId, usize)> = Vec::with_capacity(n);
    for (i, (c, &(v, foot))) in s.corners.iter().zip(&feet).enumerate() {
        cx.stop.check()?;
        let about = [i, (i + n - 1) % n]
            .iter()
            .find_map(|&k| s.sides.get(k).and_then(|x| x.about));
        let top = match about {
            Some(0) => 0,
            Some(_) => knots.len() - 1,
            None => nearest(c.along).ok_or_else(bad)?,
        };
        let &(w, tip) = tops.get(top).ok_or_else(bad)?;
        let (curve, over) = if s.round {
            let centre = tip + deep;
            let out = foot - centre;
            let f = Frame::new(centre, out.cross(-s.down), out).ok_or_else(bad)?;
            let circle = Circle::new(f, Length::from_mm(s.half), Sense::Forward);
            (Curve::Circle(circle.map_err(|_| bad())?), FRAC_PI_2)
        } else {
            let line = Line::new(foot, tip - foot).map_err(|_| bad())?;
            (Curve::Line(line), 1.0)
        };
        let over = Extent1d::new(0.0, over).ok_or_else(bad)?;
        let from = Origin::Vertex(c.vertex);
        let id = edge(&mut draft, curve, over, [v, w], off.as_ref(), from)?;
        ends_at(&mut at_feet, id, [i, usize::MAX]);
        ends_at(&mut at_tops, id, [usize::MAX, top]);
        sections.push((id, top));
    }

    // the rails, each in its edge's place on its wall
    let mut rails: Vec<EdgeId> = Vec::with_capacity(n);
    for (i, side) in s.sides.iter().enumerate() {
        cx.stop.check()?;
        let places = match side.sense {
            Sense::Forward => [i, (i + 1) % n],
            Sense::Reversed => [(i + 1) % n, i],
        };
        let foot = |k: usize| feet.get(k).map(|f| f.0).ok_or_else(bad);
        let ends = [foot(places[0])?, foot(places[1])?];
        let own = body.edge(side.edge).ok_or_else(bad)?;
        let EdgeShape::Curve { curve, interval } = own.shape() else {
            return Err(bad());
        };
        let curve = moved(curve, deep).ok_or_else(bad)?;
        // the wider of the edge's own accuracy and the rim's
        let accuracy = own
            .geometry()
            .accuracy
            .iter()
            .chain(&off)
            .max_by(|a, b| a.acc.length().mm().total_cmp(&b.acc.length().mm()))
            .cloned();
        let from = Origin::Face(side.wall);
        let id = edge(&mut draft, curve, *interval, ends, accuracy.as_ref(), from)?;
        ends_at(&mut at_feet, id, places);
        rails.push(id);
    }
    let rail_of: BTreeMap<EdgeId, EdgeId> = s
        .sides
        .iter()
        .zip(&rails)
        .map(|(x, r)| (x.edge, *r))
        .collect();
    for &w in &walls {
        cx.stop.check()?;
        let record = draft.face(w).ok_or_else(bad)?.record();
        let surface = record.surface.clone();
        let mut loops = record.loops.clone();
        for l in &mut loops {
            l.uses.retain(|u| !cut.contains(&u.edge));
            for u in &mut l.uses {
                if let Some(&r) = rail_of.get(&u.edge) {
                    *u = carried(u, r, &surface, deep).ok_or_else(bad)?;
                }
            }
        }
        draft.edit_face(w, |r| r.loops = loops).ok_or_else(bad)?;
    }

    // the blend's faces, each lying as the flat does: its natural normal rises where the flat's does
    let mut made: Vec<MadeFace> = Vec::with_capacity(n);
    for (i, side) in s.sides.iter().enumerate() {
        cx.stop.check()?;
        let (Some(&rail), Some(&(start, from)), Some(&(end, to))) =
            (rails.get(i), sections.get(i), sections.get((i + 1) % n))
        else {
            return Err(bad());
        };
        let mut uses = vec![(rail, side.sense), (end, Sense::Forward)];
        match to.cmp(&from) {
            Ordering::Equal => {
                let v = tops.get(to).ok_or_else(bad)?.0;
                let pole = draft.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))?;
                draft.derive(pole, Origin::Edge(side.edge))?;
                uses.push((pole, Sense::Forward));
            }
            Ordering::Greater => {
                let back = ridge.get(from..to).ok_or_else(bad)?;
                uses.extend(back.iter().rev().map(|&e| (e, Sense::Reversed)));
            }
            Ordering::Less => {
                let on = ridge.get(to..from).ok_or_else(bad)?;
                uses.extend(on.iter().map(|&e| (e, Sense::Forward)));
            }
        }
        uses.push((start, Sense::Reversed));
        let own = body.edge(side.edge).ok_or_else(bad)?;
        let EdgeShape::Curve { curve, interval } = own.shape() else {
            return Err(bad());
        };
        let middle = curve.point(interval.mid()) + deep;
        let round = band(s, side, middle).ok_or_else(bad)?;
        let surface = round.surface();
        let loops: Vec<LoopRecord> = draft
            .exact_loops(&surface, &[uses], cx.doc)
            .map_err(|_| bad())?;
        let face = draft.add_face(FaceRecord::new(surface, flat.sides, loops))?;
        draft.derive(face, Origin::Edge(side.edge))?;
        let size = Length::from_mm(s.half);
        let size = if s.round {
            scx_surface::blend::Size::Constant(size)
        } else {
            scx_surface::blend::Size::Setbacks([size; 2])
        };
        made.push(MadeFace {
            face,
            edge: side.edge,
            chain: 0,
            ask: side.ask,
            wedge: None,
            blend: MadeBlend::Filled { round, size },
        });
    }

    draft.remove_face(s.flat).ok_or_else(bad)?;
    for e in s.edges().into_iter().chain(cut) {
        draft.remove_edge(e).ok_or_else(bad)?;
    }
    for c in &s.corners {
        draft.remove_vertex(c.vertex).ok_or_else(bad)?;
    }
    for (&(v, _), ends) in feet.iter().chain(&tops).zip(at_feet.iter().chain(&at_tops)) {
        crate::insert::cover_moved(&mut draft, near, v, ends).ok_or_else(bad)?;
    }
    let (out, changes) = draft
        .finish(cx.doc)
        .map_err(crate::pole_fault::unfinished(cx.doc.resolution()))?;
    let report = reported(&out, budget.used());
    Ok(Blended::new(
        Done::new(out, changes, report),
        made,
        Vec::new(),
    ))
}

/// The surface of the blend along `side`, whose rail's middle is `middle`: its natural normal rises where the flat's
/// does, its seam behind the blend.
fn band(s: &SlotEnd, side: &Side, middle: Point3) -> Option<ExactRound> {
    let size = Length::from_mm(s.half);
    let deep = s.down * s.half;
    // from the segment out to the rail's middle
    let end = s.ends.get(side.about.unwrap_or(0)).copied()?;
    let w = middle - (end + deep);
    let across = match side.about {
        Some(_) => w,
        None => w - s.along * w.dot(s.along),
    };
    let out = Vec3::from(across.normalized()?);
    // the outward normal of the solid the blend bounds rises with `-down`
    let rises = if s.up.dot(s.down) < 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    if side.about.is_none() {
        if s.round {
            let f = Frame::new(end + deep, s.along, s.down - out)?;
            return Cylinder::new(f, size, rises).ok().map(ExactRound::Cylinder);
        }
        let normal = (out - s.down) * rises.sign();
        let f = Frame::new(middle, normal, s.along)?;
        return Some(ExactRound::Plane(Plane::new(f)));
    }
    let f = Frame::new(end + deep, -s.down, -out)?;
    if s.round {
        Sphere::new(f, size, rises).ok().map(ExactRound::Sphere)
    } else {
        Cone::new(f, size, -FRAC_PI_4, rises)
            .ok()
            .map(ExactRound::Cone)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::Stop;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    /// The post 14 by 6 and 12 high with its top edge asked by 3, each side in `n` pieces.
    fn divided(n: i32) -> (Brep, [BlendAsk; 1]) {
        let doc = Document::default();
        let side = |y: f64, from: f64, to: f64| {
            let at = move |k: i32| Point2::new(from + (to - from) * f64::from(k) / f64::from(n), y);
            (0..n).map(move |k| Segment::line(at(k), at(k + 1)))
        };
        let end = |x: f64, y: f64| {
            let p = |y: f64| Point2::new(x, y);
            Segment::arc(p(0.0), p(-y), p(y), Sense::Forward)
        };
        let mut ring: Vec<Segment> = side(-3.0, -4.0, 4.0).collect();
        ring.push(end(4.0, 3.0));
        ring.extend(side(3.0, 4.0, -4.0));
        ring.push(end(-4.0, -3.0));
        let region = Region::new(ring, Vec::new(), doc.resolution()).unwrap();
        let mm = Length::from_mm;
        let span = scx_make::Span::new(mm(0.0), mm(12.0));
        let post = scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let top = post.faces().find(|f| {
            f.loops()
                .all(|l| l.uses().all(|u| u.start().point().z > 11.0))
        });
        let edges = top
            .unwrap()
            .record()
            .loops
            .iter()
            .flat_map(|l| l.uses.iter().map(|u| u.edge))
            .collect();
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        };
        (post, [ask])
    }

    /// A stop set ends the reading and the build, and an allowance a unit short of either ends it, on slots
    /// whose sides are in many pieces; four times the pieces are four times the work.
    #[test]
    fn a_stop_and_a_short_allowance_end_the_read_and_the_build() {
        let doc = Document::default();
        let mut few = None;
        for n in [50, 200] {
            let (post, asks) = divided(n);
            let mut own = PlainCx::new();
            let cx = own.cx(&doc);
            let mut read = Budget::unlimited();
            let found = find(&post, &asks, &mut read, &cx).unwrap().unwrap();
            let mut built = Budget::unlimited();
            assert!(build(&post, &found, &mut built, &cx).is_ok());
            let work = [read.used(), built.used()];
            if let Some([r, b]) = few.replace(work) {
                assert!(work[0] <= 4 * r && work[1] <= 4 * b, "{r} {b} {work:?}");
            }
            for limit in [0, work[0] / 2, work[0] - 1] {
                let ended = find(&post, &asks, &mut Budget::new(limit), &cx);
                assert!(matches!(ended, Err(InsertError::Exhausted(_))));
            }
            for limit in [0, work[1] / 2, work[1] - 1] {
                let ended = build(&post, &found, &mut Budget::new(limit), &cx);
                assert!(matches!(ended, Err(InsertError::Exhausted(_))));
            }
            let stop = Stop::new();
            stop.set();
            let halted = Cx::new(&doc, cx.settings, cx.scratch, &stop, cx.trace);
            let ended = find(&post, &asks, &mut Budget::unlimited(), &halted);
            assert!(matches!(ended, Err(InsertError::Stopped)));
            let ended = build(&post, &found, &mut Budget::unlimited(), &halted);
            assert!(matches!(ended, Err(InsertError::Stopped)));
        }
    }
}
