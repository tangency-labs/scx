// Written for solidcorex. Apache-2.0.
//! A merged group's seam run on to its boundary: the pin's `complete_merged_face_seam`
//! (WR-599, `SmMerge::BooleanPostProcess` after each face merge), in the shape
//! [`super::splice`] meets it (PF1167; the sphere and torus, an arc, ledger-boolean-2).
//!
//! Faces of the two operands on one cylinder merge into a face that wraps (a disc standing on
//! a bar's round end, `PF1167`'s peg). The disc's seam ends where the disc met the bar, at a
//! vertex the merge leaves inside the face: walked across the edges inside, the merged loops
//! each wind round the cylinder alone. The pin deletes the edges inside and completes the seam
//! across the whole face, splitting the boundary edge it crosses. Here the seam's ruling is
//! run on from that inner vertex, away from the seam, to the first boundary edge it crosses;
//! that edge is split there, and the piece of ruling between is a new line edge that cuts the
//! face it crosses in two. Where the group's faces meet inside it (a coincidence's pieces,
//! PF1927: a D-shaped slab's round side merged with a collar standing past its top, the
//! collar's seam ending on the slab's top rim), the run-on crosses those edges inside on its
//! way: each is split where it is crossed, and each face between is cut by its own piece of
//! the run-on, as the pin's completed seam crosses the face the edges inside were deleted
//! from. On a sphere or a torus the ruling is the meridian circle through the
//! seam (the surface's section by the seam's half-plane through the axis), and the run-on an
//! arc of it. The walk then joins the loops through it, and the stage that joins
//! edges ([`super::join_edges`]) makes the seam and its run-on one edge.
//!
//! Everything is decided before the draft is touched:
//! - the survivor's surface is a cylinder or a cone, and the group holds exactly one seam (an
//!   edge used twice by one of its faces): a line, its ends within the zone of one ruling
//!   (the seam's own; the survivor's surface may start its angle elsewhere, and the exact
//!   writer places the seam's two uses a period apart wherever it lies); or the surface is a
//!   sphere or a torus and the seam an arc of the meridian circle in that half-plane (its
//!   centre and radius within the zone of the meridian's);
//! - exactly one end of the seam is inside the group: every other edge there is an edge
//!   inside ([`super::inside`]);
//! - on a sphere, a crossing or a vertex of the group's boundary lies on the run-on no
//!   farther than the pole it goes towards (past it the meridian leaves the half-plane). The
//!   pole itself is such a vertex where the group's boundary meets there (a quarter of a ball
//!   whose meridian edges meet at its pole, PF1942); its face's loop passes the pole along a
//!   collapsed edge, the pole's line in uv, and the run-on arrives inside that line, which
//!   is cut in two where it arrives (the pin's `split_at_seam` cutting the face's degenerate
//!   trim on the pole's line where the seam's line meets it);
//! - the crossings of the ruling with the group's boundary edges are certified counts
//!   ([`scx_brep::seam::crossings`]), the nearest one past the inner vertex lies strictly
//!   inside its edge and farther than the zone from every other, and the face that edge bounds
//!   in the group also passes the inner vertex. Edges inside crossed before it are counted
//!   alike (each crossing strictly inside its edge, apart from every other), and each piece of
//!   the run-on lies in one face of the group, a different one each, whose one loop uses the
//!   edges at both its ends once (the inner vertex's arrival for the first).
//!   A vertex of the group's boundary on the ruling (within the zone of its plane, not behind
//!   the axis) met before any boundary crossing ends the run-on there, splitting no edge, its
//!   last piece in the one face whose loop arrives at the vertex and the piece's start once
//!   (a crossing within the zone of the vertex is not proved); edges inside followed along the
//!   ruling to such a vertex are the whole run-on.
//!
//! A group that is not this shape (the first two points, read from topology and the seam's
//! line, or a sphere's run meeting its pole first) goes on to [`super::splice`]'s slits as
//! before: a route chosen up front, not after a failure. A group of this shape whose run-on is not proved (the last point) is refused as its
//! walk was (`Winds`), with no other route tried.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{
    Document, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, LoopRecord, PcurveWriteError, VertexId,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use std::f64::consts::{FRAC_PI_2, TAU};

use super::{defect, inside};
use crate::error::BooleanError;
use crate::imprint::Imprint;

mod complete;

/// The run-on, written into the draft: its `edges`, the edges inside it follows and its new
/// pieces (one, or one per face it crosses where it crosses edges inside the group), and the
/// loops of each face they cut in two, as [`super::spliced`] walks them in place of the face's
/// own.
pub(super) struct Cut {
    pub(super) faces: BTreeMap<FaceId, Vec<LoopRecord>>,
    pub(super) edges: Vec<EdgeId>,
}

/// What [`plan`] found for a group.
pub(super) enum Route {
    /// The group is not the shape (module docs), read from its topology, the seam's line and
    /// the vertices' places alone, nor a seamless group whose own seam ruling [`complete`]
    /// proves: [`super::splice`] goes on to slits, as before.
    NotShape,
    /// The shape, but the run-on is not proved (a crossing count not certified, two
    /// crossings within the zone, the nearest at an edge's end, or no one face to cut): the
    /// group is refused as its walk was (`Winds`), with no other route tried. The draft is
    /// unchanged.
    Unproved,
    /// The run-on written into the draft, or the exact writer's refusal of its own pcurves.
    Cut(Result<Cut, PcurveWriteError>),
}

/// The run-on of the group `faces`'s seam (module docs), `zone` the body's resolution.
pub(super) fn plan(
    m: &mut Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    zone: f64,
    doc: Document,
) -> Result<Route, BooleanError> {
    let Some(shape) = shape(m, faces, survivor, zone) else {
        return complete::plan(m, faces, survivor, zone, doc);
    };
    let found = match place(m, faces, &shape, zone) {
        Placed::Found(found) => found,
        Placed::Pole => return Ok(Route::NotShape),
        Placed::Unproved => return Ok(Route::Unproved),
    };
    write(m, &found, doc).map(Route::Cut)
}

/// The shape [`plan`] reads first: the seam, its inner end `v` at `pv`, the run along the
/// seam's `ruling` in the half-plane `frame`, and the group's edges (`used`, those inside
/// `inner`).
struct Shape {
    seam: EdgeId,
    ends: [VertexId; 2],
    v: VertexId,
    pv: Point3,
    ruling: Ruling,
    frame: scx_num::frame::Frame,
    used: BTreeSet<EdgeId>,
    inner: BTreeSet<EdgeId>,
}

/// The ruling the run-on follows from the inner vertex, away from the seam's other end.
#[derive(Clone, Copy)]
enum Ruling {
    /// A cylinder's or a cone's: a line, run along `dir`.
    Line { dir: Vec3 },
    /// A sphere's or a torus's: the meridian circle about `centre` of radius `r` in the
    /// half-plane, its angle `phi` measured from the frame's x towards its z (the axis), run
    /// in the sense `s` (+1 or -1) from `phi_v`, at most `limit` (a sphere's pole; a whole
    /// turn on a torus).
    Arc {
        centre: Point3,
        r: f64,
        phi_v: f64,
        s: f64,
        limit: f64,
    },
}

impl Ruling {
    /// How far along the run `p` (a point of the ruling) lies past `pv`: a length on a line,
    /// an arc length on a circle; `None` past the arc's limit.
    fn travel(&self, frame: &scx_num::frame::Frame, pv: Point3, p: Point3) -> Option<f64> {
        match *self {
            Self::Line { dir } => Some((p - pv).dot(dir)),
            Self::Arc {
                centre,
                r,
                phi_v,
                s,
                limit,
            } => {
                let turn = (s * (phi(frame, centre, p) - phi_v)).rem_euclid(TAU);
                (turn <= limit).then_some(turn * r)
            }
        }
    }
}

/// The angle of `p` about `centre` in the half-plane of `frame`, from its x towards its z.
fn phi(frame: &scx_num::frame::Frame, centre: Point3, p: Point3) -> f64 {
    let d = p - centre;
    scx_num::fmath::atan2(d.dot(frame.z().as_vec()), d.dot(frame.x().as_vec()))
}

/// What [`plan`] decided: the inner vertex `v`, the edges inside `along` the ruling it follows
/// from there to `start`, and the edges the run-on crosses in order from `start`, the last on
/// the group's boundary.
struct Found {
    v: VertexId,
    start: VertexId,
    along: Vec<EdgeId>,
    steps: Vec<Step>,
    corner: Option<Corner>,
    ruling: Ruling,
    frame: scx_num::frame::Frame,
}

/// The run-on's last piece where it ends at a vertex of the group's boundary `at`, splitting
/// no edge: it lies in the face `face`, whose loop `lp` it cuts in two. Where `at` is a
/// sphere's pole the loop passes as a collapsed edge's use, `pole` is that use's place: the
/// piece arrives inside the pole's line in uv, which is cut in two there (the pin's pole end,
/// below).
struct Corner {
    at: VertexId,
    face: FaceId,
    lp: usize,
    pole: Option<usize>,
}

/// How a loop arrives at the vertex a piece of the run-on ends at ([`arrival`]).
#[derive(Clone, Copy)]
enum Arrival {
    /// One use arrives at it.
    Once,
    /// Two arrive, once along a curve and then along the collapsed edge at this place, the
    /// pole's line in uv (the pin's `complete_merged_face_seam` meets a sphere's pole so:
    /// `split_at_seam` cuts the face's degenerate trim on the pole's line where the seam's
    /// line meets it).
    AtPole(usize),
}

impl Arrival {
    /// The collapsed use to cut, if any.
    const fn pole(self) -> Option<usize> {
        match self {
            Self::Once => None,
            Self::AtPole(i) => Some(i),
        }
    }
}

/// How the loop `lp` arrives at `w` to be cut there; `None` where it does not arrive at it
/// in one of those two ways.
fn arrival(m: &Imprint, lp: &LoopRecord, w: VertexId) -> Option<Arrival> {
    let mut at = lp.uses.iter().enumerate().filter(|(_, u)| {
        m.draft
            .edge(u.edge)
            .is_some_and(|g| g.geometry().end(u.sense) == w)
    });
    let collapsed = |e: EdgeId| {
        m.draft
            .edge(e)
            .is_some_and(|g| matches!(g.shape(), Some(EdgeShape::Collapsed)))
    };
    match (at.next(), at.next(), at.next()) {
        (Some(_), None, None) => Some(Arrival::Once),
        (Some((i, a)), Some((j, b)), None) => match (collapsed(a.edge), collapsed(b.edge)) {
            (true, false) => Some(Arrival::AtPole(i)),
            (false, true) => Some(Arrival::AtPole(j)),
            _ => None,
        },
        _ => None,
    }
}

/// One piece of the run-on: it ends where it crosses `edge` at `t`, and lies in the face
/// `face`, whose loop `lp` it cuts in two.
struct Step {
    edge: EdgeId,
    t: f64,
    face: FaceId,
    lp: usize,
}

/// What [`place`] found.
enum Placed {
    Found(Box<Found>),
    /// On a sphere, no crossing before the pole the run-on goes towards: not the shape.
    Pole,
    /// The run-on is not proved.
    Unproved,
}

fn shape(m: &Imprint, faces: &[FaceId], survivor: FaceId, zone: f64) -> Option<Shape> {
    let survivor = m.draft.face(survivor)?;
    // A cylinder or a cone: either's seam ruling is a line in the half-plane through its
    // axis, so the run-on along it is a line on the surface. A cone's ruling meets the axis
    // only at the apex, where the crossings stop (no crossing within the zone of the axis).
    // A sphere or a torus: its section by the half-plane is the meridian circle about the
    // tube's centre (`major` out along the half-plane's x; none for a sphere).
    let (axis, meridian) = match survivor.surface() {
        Surface::Cylinder(cyl) => (*cyl.frame(), None),
        Surface::Cone(cone) => (*cone.frame(), None),
        Surface::Sphere(ball) => (*ball.frame(), Some((0.0, ball.radius().mm()))),
        Surface::Torus(ring) => (*ring.frame(), Some((ring.major().mm(), ring.minor().mm()))),
        _ => return None,
    };
    // The edges the group's faces use, and those one face uses twice.
    let mut used: BTreeSet<EdgeId> = BTreeSet::new();
    let mut twice: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in faces {
        let mut once: BTreeSet<EdgeId> = BTreeSet::new();
        for u in m.draft.face(f)?.record().loops.iter().flat_map(|l| &l.uses) {
            used.insert(u.edge);
            if !once.insert(u.edge) {
                twice.insert(u.edge);
            }
        }
    }
    let inner: BTreeSet<EdgeId> = inside(m, faces).into_iter().collect();
    let seam = match twice.iter().copied().collect::<Vec<_>>().as_slice() {
        [s] => *s,
        _ => return None,
    };
    let edge = m.draft.edge(seam)?;
    let Some(EdgeShape::Curve { curve, interval }) = edge.shape() else {
        return None;
    };
    // A line on a cylinder or a cone, an arc of a circle on a sphere or a torus.
    let arc = match (curve, meridian) {
        (Curve::Line(_), None) => None,
        (Curve::Circle(c), Some(_)) => Some(*c),
        _ => return None,
    };
    let ends = edge.ends();
    let point = |v: VertexId| m.draft.vertex(v).map(scx_brep::Vertex::point);
    let [p0, p1] = [point(ends[0])?, point(ends[1])?];
    // The seam's ruling: the half-plane through the axis on the seam's side (through its
    // middle: a sphere's seam may end at a pole, on the axis); its ends a zone at most off it.
    let up = axis.z().as_vec();
    let frame = scx_num::frame::Frame::new(
        axis.origin(),
        up,
        curve.point(interval.mid()) - axis.origin(),
    )?;
    let off = |p: Point3| (p - frame.origin()).dot(frame.y().as_vec()).abs();
    if ends[0] == ends[1] || off(p0) > zone || off(p1) > zone || p0.distance(p1) <= zone {
        return None;
    }
    if arc.is_none() && (p1 - p0).dot(up).abs() <= zone {
        return None;
    }
    let is_inner = |v: VertexId| {
        let Some(view) = m.draft.vertex(v) else {
            return false;
        };
        let mut others = view
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&e| e != seam)
            .peekable();
        others.peek().is_some() && others.all(|e| inner.contains(&e))
    };
    let (v, far) = match (is_inner(ends[0]), is_inner(ends[1])) {
        (true, false) => (ends[0], p1),
        (false, true) => (ends[1], p0),
        _ => return None,
    };
    let pv = point(v)?;
    let ruling = match (arc, meridian) {
        (Some(c), Some((major, r))) => {
            // The seam is an arc of the meridian: its circle's centre and radius the
            // meridian's within the zone.
            let centre = frame.origin() + frame.x().as_vec() * major;
            if c.frame().origin().distance(centre) > zone || (c.radius().mm() - r).abs() > zone {
                return None;
            }
            let (phi_v, phi_far) = (phi(&frame, centre, pv), phi(&frame, centre, far));
            // Away from the seam's other end: the seam's arc from `far` to `v` is the shorter
            // way round on a sphere's half circle; on a torus, the way the seam does not run.
            let back = (phi_v - phi_far + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0;
            let s = if back > 0.0 { 1.0 } else { -1.0 };
            // A sphere's meridian leaves the half-plane at the pole the run goes towards.
            let limit = if major == 0.0 {
                FRAC_PI_2 - s * phi_v
            } else {
                TAU
            };
            Ruling::Arc {
                centre,
                r,
                phi_v,
                s,
                limit,
            }
        }
        _ => Ruling::Line {
            dir: if (pv - far).dot(up) > 0.0 { up } else { -up },
        },
    };
    Some(Shape {
        seam,
        ends,
        v,
        pv,
        ruling,
        frame,
        used,
        inner,
    })
}

/// The run-on's crossing and the face it cuts, each proved.
fn place(m: &Imprint, faces: &[FaceId], sh: &Shape, zone: f64) -> Placed {
    let pole = matches!(sh.ruling, Ruling::Arc { limit, .. } if limit < TAU);
    match proved(m, faces, sh, zone) {
        Ok(found) => Placed::Found(Box::new(found)),
        Err(true) if pole => Placed::Pole,
        Err(_) => Placed::Unproved,
    }
}

/// [`place`]'s reading: `Err(true)` where no crossing lies along the run (every count
/// certified), `Err(false)` where a step is not proved.
fn proved(m: &Imprint, faces: &[FaceId], sh: &Shape, zone: f64) -> Result<Found, bool> {
    let Shape {
        seam,
        ends,
        v,
        pv,
        ruling,
        ref frame,
        ref used,
        ref inner,
    } = *sh;
    let point = |w: VertexId| m.draft.vertex(w).map(scx_brep::Vertex::point);
    let on = |p: Point3| {
        let d = p - frame.origin();
        d.dot(frame.y().as_vec()).abs() <= zone && d.dot(frame.x().as_vec()) >= -zone
    };
    let travel = |p: Point3| ruling.travel(frame, pv, p);
    // Edges inside that already lie along the ruling from `v` (the merge's own pieces of the
    // seam, between two faces of the group, PF1927): the run-on follows them, each to its far
    // end on the ruling farther along, and goes on from the last.
    let mut along: Vec<EdgeId> = Vec::new();
    let mut path: Vec<VertexId> = vec![v];
    let mut start = v;
    loop {
        let here = travel(point(start).ok_or(false)?).ok_or(false)?;
        let view = m.draft.vertex(start).ok_or(false)?;
        let mut next = view.edges().filter_map(|g| {
            let e = g.id();
            if e == seam || !inner.contains(&e) || along.contains(&e) {
                return None;
            }
            let [a, b] = g.ends();
            let w = if a == start { b } else { a };
            let EdgeShape::Curve { curve, interval } = g.shape()? else {
                return None;
            };
            let (pw, mid) = (point(w)?, curve.point(interval.mid()));
            (on(pw) && on(mid) && travel(pw)? > here + zone).then_some((e, w))
        });
        match (next.next(), next.next()) {
            (None, _) => break,
            (Some((e, w)), None) => {
                along.push(e);
                path.push(w);
                start = w;
            }
            (Some(_), Some(_)) => return Err(false),
        }
    }
    // Followed to a vertex of the group's boundary: the edges inside are the whole run-on.
    let rim = |w: VertexId| {
        m.draft.vertex(w).is_some_and(|x| {
            x.edges()
                .any(|g| used.contains(&g.id()) && !inner.contains(&g.id()) && g.id() != seam)
        })
    };
    if start != v && rim(start) {
        return Ok(Found {
            v,
            start,
            along,
            steps: Vec::new(),
            corner: None,
            ruling,
            frame: *frame,
        });
    }
    let from_h = path.last().and_then(|&w| travel(point(w)?)).ok_or(false)?;
    // The nearest vertex of the group's boundary on the ruling past `start`: the run-on ends
    // there if it meets it first, splitting no edge, as the pin's completed seam ends at it.
    let mut corner: Option<(f64, VertexId)> = None;
    for &e in used.iter().filter(|e| !inner.contains(e) && **e != seam) {
        for w in m.draft.edge(e).ok_or(false)?.ends() {
            if ends.contains(&w) || path.contains(&w) {
                continue;
            }
            let pw = point(w).ok_or(false)?;
            let Some(h) = travel(pw).filter(|_| on(pw)) else {
                continue;
            };
            if h > from_h + zone && corner.is_none_or(|(c, _)| h < c) {
                corner = Some((h, w));
            }
        }
    }
    // The crossings past `start` of the ruling with the group's edges, in order along the
    // run; edges at the seam's ends or at a vertex of the path meet the ruling there.
    let mut hits: Vec<(f64, EdgeId, f64)> = Vec::new();
    for &e in used.iter().filter(|e| **e != seam) {
        let view = m.draft.edge(e).ok_or(false)?;
        if view
            .ends()
            .iter()
            .any(|w| ends.contains(w) || path.contains(w) || corner.is_some_and(|c| c.1 == *w))
        {
            continue;
        }
        let Some(EdgeShape::Curve { curve, interval }) = view.shape() else {
            continue;
        };
        for (t, _) in scx_brep::seam::crossings(curve, *interval, frame, zone).ok_or(false)? {
            let Some(h) = ruling.travel(frame, pv, curve.point(t)) else {
                continue;
            };
            if h > from_h + zone {
                hits.push((h, e, t));
            }
        }
    }
    hits.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Up to the first crossing of the boundary: edges inside crossed on the way (PF1927).
    let boundary = hits.iter().position(|&(_, e, _)| !inner.contains(&e));
    // The vertex first (an edge crossed within the zone of it is not proved), or the edge.
    let at_corner = match (corner, boundary.and_then(|i| hits.get(i))) {
        (Some((c, _)), Some(&(h, _, _))) if (h - c).abs() <= zone => return Err(false),
        (Some((c, w)), Some(&(h, _, _))) => (c < h).then_some((c, w)),
        (Some(cw), None) => Some(cw),
        (None, _) => None,
    };
    let (run, end) = if let Some((c, w)) = at_corner {
        let n = hits.iter().take_while(|x| x.0 < c).count();
        if hits.get(n).is_some_and(|x| x.0 - c <= zone) {
            return Err(false);
        }
        (hits.get(..n).ok_or(false)?, Some((c, w)))
    } else {
        let last = boundary.ok_or(true)?;
        (hits.get(..=last).ok_or(false)?, None)
    };
    if hits
        .windows(2)
        .take(run.len())
        .any(|w| matches!(w, [a, b] if b.0 - a.0 <= zone))
        || end.is_some_and(|(c, _)| run.last().is_some_and(|x| c - x.0 <= zone))
    {
        return Err(false);
    }
    let members: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut steps: Vec<Step> = Vec::with_capacity(run.len());
    for (k, &(_, e, t)) in run.iter().enumerate() {
        let view = m.draft.edge(e).ok_or(false)?;
        let c = view
            .shape()
            .and_then(|s| match s {
                EdgeShape::Curve { curve, interval }
                    if interval.min() < t && t < interval.max() =>
                {
                    Some(curve.point(t))
                }
                _ => None,
            })
            .ok_or(false)?;
        if view
            .ends()
            .iter()
            .any(|&w| point(w).is_none_or(|q| q.distance(c) <= zone))
        {
            return Err(false);
        }
        // The one face of the group this piece lies in (not the one before it) and its one
        // loop that uses the crossed edge once and arrives at `start` once (the first piece) or
        // uses the edge crossed before once.
        let before = k.checked_sub(1).and_then(|j| steps.get(j));
        let from = |u: &EdgeUse| match before {
            None => m
                .draft
                .edge(u.edge)
                .is_some_and(|g| g.geometry().end(u.sense) == start),
            Some(b) => u.edge == b.edge,
        };
        let mut found = view
            .fins()
            .filter(|f| members.contains(&f.face))
            .filter(|f| before.is_none_or(|b| b.face != f.face))
            .filter_map(|f| {
                let lp = m.draft.face(f.face)?.record().loops.iter().position(|l| {
                    l.uses.iter().filter(|u| u.edge == e).count() == 1
                        && l.uses.iter().filter(|u| from(u)).count() == 1
                })?;
                Some((f.face, lp))
            });
        let (Some((face, lp)), None) = (found.next(), found.next()) else {
            return Err(false);
        };
        // Each face is cut once, each edge split once.
        if steps.iter().any(|s| s.face == face || s.edge == e) {
            return Err(false);
        }
        steps.push(Step {
            edge: e,
            t,
            face,
            lp,
        });
    }
    // The last piece, to the corner: in the one face of the group (not the one before it)
    // whose one loop arrives at the corner once and at the piece's start once.
    let corner = match end {
        None => None,
        Some((_, w)) => {
            let before = steps.last();
            let at = |u: &EdgeUse, x: VertexId| {
                m.draft
                    .edge(u.edge)
                    .is_some_and(|g| g.geometry().end(u.sense) == x)
            };
            let from = |u: &EdgeUse| match before {
                None => at(u, start),
                Some(b) => u.edge == b.edge,
            };
            let near: BTreeSet<FaceId> = m
                .draft
                .vertex(w)
                .ok_or(false)?
                .edges()
                .flat_map(|g| g.fins().map(|f| f.face).collect::<Vec<_>>())
                .filter(|f| members.contains(f) && before.is_none_or(|b| b.face != *f))
                .collect();
            let mut found = near.into_iter().filter_map(|f| {
                let loops = &m.draft.face(f)?.record().loops;
                let (lp, pole) = loops.iter().enumerate().find_map(|(i, l)| {
                    let pole = arrival(m, l, w)?.pole();
                    (l.uses.iter().filter(|u| from(u)).count() == 1).then_some((i, pole))
                })?;
                Some((f, lp, pole))
            });
            let (Some((face, lp, pole)), None) = (found.next(), found.next()) else {
                return Err(false);
            };
            if steps.iter().any(|s| s.face == face) {
                return Err(false);
            }
            Some(Corner {
                at: w,
                face,
                lp,
                pole,
            })
        }
    };
    Ok(Found {
        v,
        start,
        along,
        steps,
        corner,
        ruling,
        frame: *frame,
    })
}

/// Splits the crossed edges, adds the run-on's pieces and cuts each piece's face's loop in two
/// at its ends.
fn write(
    m: &mut Imprint,
    f: &Found,
    doc: Document,
) -> Result<Result<Cut, PcurveWriteError>, BooleanError> {
    let at = |m: &Imprint, v: VertexId| m.draft.vertex(v).map(scx_brep::Vertex::point);
    let p0 = at(m, f.v).ok_or_else(defect)?;
    // `place` proved each `t` strictly inside its edge's curve interval, and each edge
    // crossed once, which is all a split asks of a live edge with a curve.
    let mut stops = vec![f.start];
    for step in &f.steps {
        let (c, _) = m
            .draft
            .split_edge(step.edge, step.t)
            .map_err(|_| defect())?;
        stops.push(c);
    }
    let mut cut = Cut {
        faces: BTreeMap::new(),
        edges: f.along.clone(),
    };
    let mut pieces: Vec<(FaceId, usize, Option<usize>)> =
        f.steps.iter().map(|s| (s.face, s.lp, None)).collect();
    if let Some(corner) = &f.corner {
        stops.push(corner.at);
        pieces.push((corner.face, corner.lp, corner.pole));
    }
    for (&(face, lp, pole), ends) in pieces.iter().zip(stops.windows(2)) {
        let &[v, c] = ends else {
            return Err(defect());
        };
        match piece(m, (f.ruling, &f.frame), (face, lp, pole), p0, [v, c], doc)? {
            Ok((edge, loops)) => {
                cut.edges.push(edge);
                cut.faces.insert(face, loops);
            }
            Err(e) => return Ok(Err(e)),
        }
    }
    Ok(Ok(cut))
}

/// One piece of the run-on, from `c` back to `v` (`p0` the run's start), and the loops of the
/// face `on` with its loop `lp` cut in two at the piece's ends. Where the loop passes `c` as
/// a sphere's pole along the collapsed edge's use at `pole` ([`arrival`]), that use is cut in
/// two: a new collapsed edge at the pole follows it, and the piece arrives between them, as
/// the pin's `split_at_seam` cuts the pole's degenerate trim where the seam's line meets it.
/// Each new loop then passes the pole once along its own part of the pole's line, which the
/// exact writer places from its neighbours.
fn piece(
    m: &mut Imprint,
    (ruling, half): (Ruling, &scx_num::frame::Frame),
    (on, lp, pole): (FaceId, usize, Option<usize>),
    p0: Point3,
    [v, c]: [VertexId; 2],
    doc: Document,
) -> Result<Result<(EdgeId, Vec<LoopRecord>), PcurveWriteError>, BooleanError> {
    let at = |m: &Imprint, v: VertexId| m.draft.vertex(v).map(scx_brep::Vertex::point);
    let (pc, pv) = (at(m, c).ok_or_else(defect)?, at(m, v).ok_or_else(defect)?);
    let shape = match ruling {
        Ruling::Line { .. } => EdgeShape::Curve {
            curve: Curve::Line(Line::through(pc, pv).map_err(|_| defect())?),
            interval: Extent1d::new(0.0, 1.0).ok_or_else(defect)?,
        },
        Ruling::Arc { centre, r, s, .. } => {
            // From `c` back to `v`, against the run: the meridian turned the run's other way
            // (`-s` times the half-plane's z as its y), so its angle rises from `c`. Its frame
            // is the half-plane's turned up (normal x cross z, `y` along z) whichever way the
            // run goes, the sense carrying `-s`: the seam's own circle has that normal, and
            // the join reads two arcs as one circle only where their frames agree.
            let (x, z) = (half.x().as_vec(), half.z().as_vec());
            let frame = scx_num::frame::Frame::new(centre, x.cross(z), x).ok_or_else(defect)?;
            let sense = if s < 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let circle = Circle::new(frame, scx_num::units::Length::from_mm(r), sense)
                .map_err(|_| defect())?;
            let from = -s * phi(half, centre, pc);
            let travel = |p: Point3| ruling.travel(half, p0, p).ok_or_else(defect);
            let turn = (travel(pc)? - travel(pv)?) / r;
            EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval: Extent1d::new(from, from + turn).ok_or_else(defect)?,
            }
        }
    };
    let n = m
        .draft
        .add_edge(EdgeGeom::new(shape, [c, v]))
        .map_err(|_| defect())?;
    let face = m.draft.face(on).ok_or_else(defect)?;
    let surface = face.surface().clone();
    let mut loops = face.record().loops.clone();
    let at_lp = lp;
    let mut lp = loops.get(at_lp).ok_or_else(defect)?.clone();
    let arrive = |lp: &LoopRecord, w: VertexId| {
        let mut at = lp.uses.iter().enumerate().filter(|(_, u)| {
            m.draft
                .edge(u.edge)
                .is_some_and(|g| g.geometry().end(u.sense) == w)
        });
        match (at.next(), at.next()) {
            (Some((i, _)), None) => Some(i),
            _ => None,
        }
    };
    let iv = arrive(&lp, v).ok_or_else(defect)?;
    let ic = match pole {
        None => arrive(&lp, c).ok_or_else(defect)?,
        Some(i) => {
            let mut second = lp.uses.get(i).ok_or_else(defect)?.clone();
            let half = m
                .draft
                .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [c, c]))
                .map_err(|_| defect())?;
            second.edge = half;
            lp.uses.insert(i + 1, second);
            i
        }
    };
    let iv = if pole.is_some_and(|i| iv > i) {
        iv + 1
    } else {
        iv
    };
    let mut written = match m.draft.exact_loops(
        &surface,
        &[vec![(n, Sense::Forward), (n, Sense::Reversed)]],
        &doc,
    ) {
        Ok(w) => w,
        Err(e) => return Ok(Err(e)),
    };
    let mut pair = written.pop().ok_or_else(defect)?.uses.into_iter();
    let (Some(up), Some(down)) = (pair.next(), pair.next()) else {
        return Err(defect());
    };
    // From `c` round to `v`, back down the run-on; from `v` round to `c`, up it.
    let len = lp.uses.len();
    let run = |from: usize, to: usize| -> Vec<EdgeUse> {
        let steps = (to + len - from) % len;
        (1..=steps)
            .filter_map(|k| lp.uses.get((from + k) % len).cloned())
            .collect()
    };
    let mut a = run(ic, iv);
    a.push(down);
    let mut b = run(iv, ic);
    b.push(up);
    loops.splice(at_lp..=at_lp, [LoopRecord::new(a), LoopRecord::new(b)]);
    Ok(Ok((n, loops)))
}
