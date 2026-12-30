// Written for solidcorex. Apache-2.0.
//! An edge whose new ends meet or cross (the pin's #1126,
//! `offset_executive::step_gaps::edge_flip`, the closed edge `close_loop_gap` squeezes and the
//! split `split_corner_vertices` makes of each end).
//!
//! The prism of a trapezoid whose slanted sides converge on a line past its short wall: the
//! wall drafted about its top leans out below, and its foot runs toward where the sides meet.
//! The wall's foot edge (between the wall and the bottom) ends where the wall, the bottom and
//! each side meet. Those two points close up as the foot reaches the sides' meeting line, and
//! past it they cross.
//!
//! - **Closed** (the ends within the tolerance): the edge is squeezed out, its two vertices
//!   one, as the pin squeezes an edge whose vertices met (`squeeze_closed_edge`, for a straight
//!   edge, `squeezes_to_its_vertex`).
//!   A fixed hyperbolic ridge can also shrink back to a bevel stop on a round wall.
//! - **Crossed** (by more than the tolerance): the edge flips. Its faces, `wall` and `across`,
//!   part, and the two faces at its ends (`sides`, one more at each end, which joins exactly
//!   three edges) meet instead, along their planes' line from where it meets the wall's plane
//!   (`p`) to where it meets the other's (`q`). The end vertices become `p` (with the wall's
//!   edges) and `q` (with the other face's). No end is shared by two flips, as in the pin;
//!   anything else leaves the gap refused as before. So does an end that stood still, where
//!   the moved plane cuts one of the edge's faces across behind it (`leaves_a_lip`, row PF11278).
//!
//! The pin flips between four planes alone. Here a changed edge flips between curved faces too
//! (row PF9058): the end of a coil or of a bent bar, chamfered all round, has at each corner an
//! edge a micron or so long, where the two bands reach the walls' long edge at heights that
//! differ by the walls' bend, and any wall thickness passes its ends. `p` and `q` are then
//! where the faces' sections cross the third surface ([`Work::triple`], as a split curved
//! corner's), and the new edge is the piece of the two sides' section between them
//! ([`Work::held_between`]), with what its trace owes. Which way the old edge ran is read by its
//! chord, so only an edge that runs along its chord at both ends is asked.
//!
//! At a wall cutting a ring fillet opposite a conical bevel the two ridges are
//! curved. Only a run proved monotone on its own axis can close. Past the
//! stop, the same two triple intersections as for a split give the other
//! ridge, with its own section and an independent monotonicity check. Such a place is told by
//! its faces ([`Work::at_ring`]) before anything is proved of them, and an edge there closes or
//! flips by that rule or not at all: the chord of an arc on a ring does not order its ends.
//! Not proved, it stays, and where its own loop then winds the move is refused by its name
//! ([`ReplaceRefusal::EndsPassed`](super::ReplaceRefusal::EndsPassed), row PF10226).
//!
//! Each is decided from the vertices' new places, before any edge is built.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{Meeting, Near, OutwardPlane, planes_meeting};
use scx_brep::{
    Brep, Draft, Drafting, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, Fin, UseGeom, VertexId,
};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cone, Cylinder, Plane, Surface, Torus};

use super::split::Held;
use super::{NewCurve, Stage, Taken, Work, absent};
use crate::error::{LocalDefect, LocalError};

/// An edge whose new ends cross, flipped (module docs).
pub(super) struct Flip {
    /// The edge; it goes.
    pub(super) edge: EdgeId,
    /// Its end vertices, the first becoming `p`, the second `q`.
    pub(super) ends: [VertexId; 2],
    /// At each end, the edge on `wall` and the edge on `across`.
    pub(super) wall_edges: [EdgeId; 2],
    pub(super) across_edges: [EdgeId; 2],
    /// The face at each end that the new edge runs between.
    pub(super) sides: [FaceId; 2],
    /// Where the sides' line meets the wall's plane and the other face's.
    pub(super) p: Point3,
    pub(super) q: Point3,
    /// The new edge's curve from `p` to `q` where one of the four faces is curved, with its
    /// record where a sampled trace made it. `None`: the planes' line.
    pub(super) curve: Option<(Curve, Extent1d, Option<Taken>)>,
    /// Where the generator of a round ends, the arc past it going with the edge
    /// ([`Work::retract_arc`]); the corners of the arc meet there on the way.
    pub(super) stop: Option<Point3>,
}

/// The faces and edges at the ends of an edge that may flip, the edge between `wall` and
/// `across`.
struct Around {
    /// At each end, the edge on `wall` and the edge on `across`.
    wall_edges: [EdgeId; 2],
    across_edges: [EdgeId; 2],
    /// The one more face at each end.
    sides: [FaceId; 2],
}

/// What the new ends of the changed edges reshape.
#[derive(Default)]
pub(super) struct Reshape {
    /// Edges squeezed out, in order: the edge, the vertex kept and the vertex merged into it,
    /// each as the squeezes before it left them (the same vertex twice where they already
    /// merged its ends).
    pub(super) squeezed: Vec<(EdgeId, VertexId, VertexId)>,
    pub(super) flips: Vec<Flip>,
    /// Edges at a ring's end whose new ends stand the other way round by the chord, not proved
    /// to flip ([`Work::at_ring`]). They are built as they were, and are what a loop that no
    /// longer winds is refused by ([`Self::passed`]).
    unproved: Vec<EdgeId>,
    folds: BTreeMap<FaceId, Fold>,
}

// A planar strip can close to one straight ridge. Its two short
// edges must disappear together. A single squeeze would fold the
// other two edges onto each other without joining their faces.
struct Fold {
    ends: [EdgeId; 2],
    stay: EdgeId,
    away: EdgeId,
    moved: FaceId,
}

impl Work<'_, '_> {
    fn closing_strip(&self, face: FaceId, lost: &BTreeSet<EdgeId>, out: &Reshape) -> Option<Fold> {
        let f = self.body.face(face)?;
        if lost.len() != 2
            || self.new.contains_key(&face)
            || f.loops().len() != 1
            || f.uses().count() != 4
            || !matches!(f.surface(), Surface::Plane(_))
        {
            return None;
        }
        let mut stay = None;
        let mut away = None;
        let mut corners = BTreeSet::new();
        for u in f.uses() {
            let edge = u.edge();
            let id = edge.id();
            if !matches!(
                edge.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) {
                return None;
            }
            let [a, b] = self.body.edge_face_pair(id)?;
            if a == b {
                return None;
            }
            let other = if a == face { b } else { a };
            if lost.contains(&id) {
                if !out.squeezed.iter().any(|s| s.0 == id) || self.new.contains_key(&other) {
                    return None;
                }
                corners.extend(edge.ends());
            } else if self.moves.along.contains_key(&other)
                && matches!(
                    self.new.get(&other),
                    Some(Surface::Cylinder(_) | Surface::Nurbs(_))
                )
                && matches!(
                    self.body.face(other)?.surface(),
                    Surface::Cylinder(_) | Surface::Nurbs(_)
                )
            {
                // A flat tread near the landing still has a finite
                // step. Keep it on the planar pass and its own
                // clearance check against other moving faces.
                away = Some((id, other));
            } else if !self.new.contains_key(&other)
                && matches!(self.body.face(other)?.surface(), Surface::Plane(_))
            {
                stay = Some(id);
            }
        }
        if corners.len() != 4 {
            return None;
        }
        let (away, moved) = away?;
        Some(Fold {
            ends: [*lost.first()?, *lost.last()?],
            stay: stay?,
            away,
            moved,
        })
    }
}

impl Reshape {
    /// The one edge of loop `lp` of `face`, as drafted, whose ends passed each other with no
    /// proof of a flip: why that loop winds (row PF10226). `None` where it has none or several.
    pub(super) fn passed(
        &self,
        face: scx_brep::Face<'_, Drafting<'_>>,
        lp: usize,
    ) -> Option<EdgeId> {
        let lp = face.loops().nth(lp)?;
        let edges = lp.uses().filter_map(|u| u.edge().map(scx_brep::Edge::id));
        let on: BTreeSet<EdgeId> = edges.filter(|e| self.unproved.contains(e)).collect();
        let mut on = on.into_iter();
        match (on.next(), on.next()) {
            (Some(e), None) => Some(e),
            _ => None,
        }
    }

    /// The edges that go.
    pub(super) fn gone(&self) -> impl Iterator<Item = EdgeId> + '_ {
        self.squeezed
            .iter()
            .map(|s| s.0)
            .chain(self.flips.iter().map(|f| f.edge))
    }

    /// Both old ends of each flip whose new edge is no line of planes, a flip's together: the
    /// planes that meet it stand at one or the other.
    pub(super) fn curved_ends(&self) -> impl Iterator<Item = [VertexId; 2]> + '_ {
        self.flips
            .iter()
            .filter(|f| f.curve.is_some())
            .map(|f| f.ends)
    }

    /// Whether face `f` takes a flip's new edge on a curve with no closed form.
    pub(super) fn bends(&self, f: FaceId) -> bool {
        self.flips
            .iter()
            .any(|x| x.sides.contains(&f) && matches!(x.curve, Some((Curve::Nurbs(_), ..))))
    }

    /// The ends edge `e` has after the reshape, its old ones `ends`.
    pub(super) fn ends(&self, e: EdgeId, ends: [VertexId; 2]) -> [VertexId; 2] {
        let mut out = ends;
        for &(_, keep, gone) in &self.squeezed {
            for v in &mut out {
                if *v == gone {
                    *v = keep;
                }
            }
        }
        for f in &self.flips {
            // The wall's edge at the second end now ends at the first (`p`); the other face's
            // edge at the first end, at the second (`q`).
            for (edge, from, to) in [
                (f.wall_edges[1], f.ends[1], f.ends[0]),
                (f.across_edges[0], f.ends[0], f.ends[1]),
            ] {
                if e == edge {
                    for v in &mut out {
                        if *v == from {
                            *v = to;
                        }
                    }
                }
            }
        }
        out
    }
}

/// A plane surface's point and normal.
pub(super) fn plane(s: &Surface) -> Option<(Point3, Vec3)> {
    match s {
        Surface::Plane(p) => Some((p.frame().origin(), *p.frame().z())),
        _ => None,
    }
}

/// The straight one of the two rails [`Work::cylinder_rails`] reads.
#[derive(Clone, Copy)]
struct Generator {
    /// Which rail it is.
    at: usize,
    /// The cylinder's axis.
    axis: Vec3,
    /// Its flat cuts the cylinder, and has a second generator. Else it is tangent.
    secant: bool,
}

/// Whether a straight edge between `ends` lies along `c`, within `tol`: across the axis from end
/// to end, and at both ends from the wall. The same either way round, and `false` where a number
/// is none.
fn rules(c: &Cylinder, [a, b]: [Point3; 2], tol: f64) -> bool {
    let z = c.frame().z().as_vec();
    let on =
        |p: Point3| ((p - c.frame().origin()).cross(z).length() - c.radius().mm()).abs() <= tol;
    (a - b).cross(z).length() <= tol && on(a) && on(b)
}

/// The third face at an ordinary corner of an edge, and the two
/// rails in the order of the incident faces.
fn corner(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    [w, a]: [FaceId; 2],
) -> Result<Option<(FaceId, EdgeId, EdgeId)>, LocalError> {
    let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let others: Vec<EdgeId> = vx
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&x| x != e)
        .collect();
    let mut unique = others.clone();
    unique.sort_unstable();
    unique.dedup();
    if unique.len() != 2 || others.len() != 2 {
        return Ok(None);
    }
    let mut side = None;
    let (mut on_w, mut on_a) = (None, None);
    for &x in &unique {
        let fins: Vec<FaceId> = body
            .edge(x)
            .ok_or_else(|| absent(x.into()))?
            .fins()
            .map(|f| f.face)
            .collect();
        let [f, g] = fins[..] else {
            return Ok(None);
        };
        let (here, other) = if f == w || f == a { (f, g) } else { (g, f) };
        if other == w || other == a || (here != w && here != a) {
            return Ok(None);
        }
        if side.is_some_and(|s| s != other) {
            return Ok(None);
        }
        side = Some(other);
        if here == w {
            on_w = Some(x);
        } else {
            on_a = Some(x);
        }
    }
    let (Some(s), Some(x), Some(y)) = (side, on_w, on_a) else {
        return Ok(None);
    };
    Ok(Some((s, x, y)))
}

/// The entire run advances in one direction, including between knots, by more than `zone`.
/// A fold, a complete turn or an undecided bound gives no permission.
fn advances(c: &Curve, span: Extent1d, axis: Vec3, zone: f64) -> bool {
    let run = (c.point(span.max()) - c.point(span.min())).dot(axis);
    if run.abs() <= zone {
        return false;
    }
    let d = (axis * run.signum()).map(Ivl::from);
    c.enclose_derivs_over::<1>(Ivl::new(span.min(), span.max()))
        .d[0]
        .dot(d)
        .lo
        > 0.
}

/// A plane by both readings of its frame: the normal it stores (Z), and that of the sheet its
/// points follow (`O + u X + v Y`, normal X x Y). `Frame::from_axes` keeps an X a hair off square
/// to Z, and far from the origin the two part by the distance times that lean. What a plane
/// permits here, it has to permit by both.
#[derive(Clone, Copy, Debug)]
struct Sheet {
    at: Point3,
    /// Z as stored, or turned round: for the orientation and the test for parallel planes.
    z: Vec3,
    /// Z and X x Y, enclosed, the same way.
    normals: [Vec3<Ivl>; 2],
}

impl Sheet {
    fn of(plane: &Plane) -> Self {
        let f = plane.frame();
        let [x, y, z] = [f.x(), f.y(), f.z()].map(|a| a.map(Ivl::from));
        Self {
            at: f.origin(),
            z: f.z().as_vec(),
            normals: [z, x.cross(y)],
        }
    }

    /// The same plane seen from its other side.
    fn turned(self) -> Self {
        let back = |n: Vec3<Ivl>| n.map(|c| Ivl::new(-c.hi, -c.lo));
        Self {
            at: self.at,
            z: -self.z,
            normals: self.normals.map(back),
        }
    }

    /// The signed distance of `x` along each normal, enclosed: an origin far out in the plane
    /// widens it, and never moves it.
    fn stands(&self, x: Point3) -> [Ivl; 2] {
        let d = apart(x, self.at);
        self.normals.map(|n| d.dot(n) / n.norm())
    }

    /// The most `x` stands off by either reading.
    fn off(&self, x: Point3) -> f64 {
        let [z, sheet] = self.stands(x);
        z.mag().max(sheet.mag())
    }
}

/// `x - o`, enclosed.
fn apart(x: Point3, o: Point3) -> Vec3<Ivl> {
    Vec3::new(
        Ivl::difference(x.x, o.x),
        Ivl::difference(x.y, o.y),
        Ivl::difference(x.z, o.z),
    )
}

/// The ring's axes as its points are evaluated (`O + w (cos u X + sin u Y) + s Z`): X and Z as
/// stored, which may be a hair off square (`Frame::from_axes`), and Y as the frame makes it.
fn axes(ring: &Torus) -> [Vec3<Ivl>; 3] {
    let f = ring.frame();
    [f.x(), f.y(), f.z()].map(|a| a.map(Ivl::from))
}

/// The wall cuts the ring in two disjoint ovals, one on either side of the plane [`beside`]
/// measures from.
///
/// For each minor angle the wall cuts the corresponding parallel circle twice: with `n` the
/// wall's unit normal the circle at the tube's centre reaches `R |(X . n, Y . n)|` along it, and
/// the minor angle moves either extreme by at most `r |(X . n, Y . n, Z . n)|`. An enclosure that
/// leaves this open says no.
fn two_ovals(ring: &Torus, wall: &Sheet, tol: f64) -> bool {
    let off = wall.stands(ring.frame().origin());
    wall.normals.iter().zip(off).all(|(n, off)| {
        let Some(n) = n.unit() else {
            return false;
        };
        let [a, b, c] = axes(ring).map(|x| x.dot(n));
        let tube = Ivl::from(ring.minor().mm()) * Vec3::new(a, b, c).norm();
        let reach = Ivl::from(ring.major().mm()) * Vec3::new(a, b, Ivl::from(0.0)).norm();
        (Ivl::from(off.mag()) + tube + Ivl::from(tol)).hi < reach.lo
    })
}

/// The lid, square to the ring's axis, touches the ring along a circle: the whole upper or the
/// whole lower circle `O +- r Z + R (cos u X + sin u Y)` of the ring lies within `tol` of it.
///
/// Along the lid's unit normal `m` a point of that circle stands off by the circle's centre's
/// own distance and `R (cos u (X . m) + sin u (Y . m))`, which over the turn reaches
/// `R |(X . m, Y . m)|`: a lean too small to see at the centre counts by the ring's radius, the
/// lid's or that of the ring's own X.
fn rests(ring: &Torus, lid: &Sheet, tol: f64) -> bool {
    let centre = lid.stands(ring.frame().origin());
    // One circle by both readings: the upper, or the lower.
    [1.0, -1.0].iter().any(|&side| {
        lid.normals.iter().zip(centre).all(|(m, h)| {
            let Some(m) = m.unit() else {
                return false;
            };
            let [a, b, c] = axes(ring).map(|x| x.dot(m));
            let lean = Ivl::from(ring.major().mm()) * Vec3::new(a, b, Ivl::from(0.0)).norm();
            let rise = Ivl::from(side * ring.minor().mm()) * c;
            (Ivl::from((h + rise).mag()) + lean).hi <= tol
        })
    })
}

/// How far `x` lies to one side of the plane that parts the two ovals of [`two_ovals`].
///
/// With `(a, b) = (X . n, Y . n)` the wall meets a parallel circle of radius `w` at two angles
/// alike on either side of `(a, b)`'s own. The measure is `w` times the sine of the angle from
/// there: `w (a sin u - b cos u) / |(a, b)|`, the parts of `x` along X and Y read with the axes'
/// dual, as they need not be square. It holds what either reading of the wall gives.
fn beside(x: Point3, ring: &Torus, wall: &Sheet) -> Ivl {
    let [ex, ey, ez] = axes(ring);
    let (yz, zx) = (ey.cross(ez), ez.cross(ex));
    let d = apart(x, ring.frame().origin());
    let [z, sheet] = wall.normals.map(|n| {
        let (a, b) = (ex.dot(n), ey.dot(n));
        let reach = Vec3::new(a, b, Ivl::from(0.0)).norm();
        (d.dot(zx) * a - d.dot(yz) * b) / (reach * ex.dot(yz))
    });
    z.hull(sheet)
}

/// The wall went from one side of `x` to the other, by more than `off` on either: `old` and
/// `new` its planes, their normals the same way.
fn swept(x: Point3, [old, new]: &[Sheet; 2], off: f64) -> bool {
    let (before, after) = (old.stands(x), new.stands(x));
    let over = |h: &[Ivl; 2]| h.iter().all(|h| h.lo > off);
    let under = |h: &[Ivl; 2]| h.iter().all(|h| h.hi < -off);
    (over(&before) && under(&after)) || (under(&before) && over(&after))
}

/// A direction an arc at a stop runs one way along, for one place of the wall.
#[derive(Clone, Copy)]
struct Way {
    dir: Vec3,
    /// By either reading of the wall.
    read: [Vec3<Ivl>; 2],
}

impl Way {
    /// How far `b` lies along it from `a`, holding what either reading gives.
    fn run(&self, a: Point3, b: Point3) -> Ivl {
        let [z, sheet] = self.read.map(|w| apart(b, a).dot(w));
        z.hull(sheet)
    }
}

/// How far, by the sine, the axes of a place at a ring may lean and it is still one
/// ([`Work::at_ring`]): about 6 degrees. No proof rests on it. What is proved there asks for
/// far less, and a place that leans less than this and is not proved stays refused.
const LEANS: f64 = 0.1;

/// The faces round an edge where a moved wall passes a ring's end ([`Work::at_ring`]).
struct AtRing<'a> {
    ring: &'a Torus,
    cone: &'a Cone,
    lid: &'a Plane,
    /// The edge is the wall's with the ring, not the lid's with the cone.
    along_wall: bool,
}

impl Work<'_, '_> {
    /// Whether the edge between `pair`, its ends at `ends`, stands where one moved plane wall
    /// passes the end of a ring on a lid against a cone about the wall's old normal: by the four
    /// faces' kinds and places, and by their axes only so far as to tell it from another corner
    /// ([`LEANS`]). It gives no leave to close or flip the edge ([`Self::round_stop`] and
    /// [`Self::round_flip`] prove that), and takes the edge from every other rule.
    fn at_ring(&self, pair: [FaceId; 2], ends: [FaceId; 2]) -> Option<AtRing<'_>> {
        let mut moved = self.new.iter();
        // How far the new wall leans is for the proof ([`Self::moved_wall`]): a wall turned
        // farther still passes the same ring's end (review 1333D).
        let (Some((&wall, Surface::Plane(_))), None) = (moved.next(), moved.next()) else {
            return None;
        };
        let Surface::Plane(old) = self.body.face(wall)?.surface() else {
            return None;
        };
        let along_wall = pair.contains(&wall);
        let (across, along) = if along_wall {
            (pair, ends)
        } else {
            (ends, pair)
        };
        if !across.contains(&wall) {
            return None;
        }
        let Surface::Torus(ring) = self.surface(across.into_iter().find(|&f| f != wall)?)? else {
            return None;
        };
        let ((Surface::Cone(cone), Surface::Plane(lid))
        | (Surface::Plane(lid), Surface::Cone(cone))) =
            (self.surface(along[0])?, self.surface(along[1])?)
        else {
            return None;
        };
        let z = old.frame().z().as_vec();
        let near = |a: Vec3, b: Vec3| a.cross(b).length() <= LEANS;
        (near(z, cone.frame().z().as_vec())
            && near(ring.frame().z().as_vec(), lid.frame().z().as_vec()))
        .then_some(AtRing {
            ring,
            cone,
            lid,
            along_wall,
        })
    }

    /// The one moved wall, a plane moved along itself: its planes before and after, each with
    /// its own normal, the new one turned to the old one's side where its chart is reversed.
    fn moved_wall(&self) -> Option<(FaceId, [Sheet; 2])> {
        if self.new.len() != 1 {
            return None;
        }
        let (&wall, now) = self.new.iter().next()?;
        let (Surface::Plane(old), Surface::Plane(now)) = (self.body.face(wall)?.surface(), now)
        else {
            return None;
        };
        let (old, now) = (Sheet::of(old), Sheet::of(now));
        let new = if now.z.dot(old.z) < 0. {
            now.turned()
        } else {
            now
        };
        (old.z.cross(new.z).length() <= 128. * f64::EPSILON).then_some((wall, [old, new]))
    }

    /// Whether the edge between `pair`, its ends at `ends`, is such a stop: the direction it can
    /// run one way along, on the wall before and on the wall after.
    // The wall cuts the ring in two disjoint ovals ([`two_ovals`]).
    // The cap touches the
    // ring along a circle. From that contact to the bevel, only the
    // arc on one side of the tube can run monotonically along the
    // cap/wall line. The rest of the oval goes past a turning point.
    fn round_stop(&self, pair: [FaceId; 2], ends: [FaceId; 2]) -> Option<[Way; 2]> {
        let AtRing {
            ring,
            cone,
            lid,
            along_wall,
        } = self.at_ring(pair, ends)?;
        let (_, walls) = self.moved_wall()?;
        let z = ring.frame().z().as_vec();
        let lid = Sheet::of(lid);
        let eps = 128. * f64::EPSILON;
        if walls[0].z.cross(cone.frame().z().as_vec()).length() > eps
            || z.cross(lid.z).length() > eps
            || !rests(ring, &lid, self.tol)
            || !walls.iter().all(|w| two_ovals(ring, w, self.tol))
        {
            return None;
        }
        let axis = z.map(Ivl::from);
        Some(walls.map(|w| {
            if along_wall {
                Way {
                    dir: z.cross(w.z),
                    read: w.normals.map(|n| axis.cross(n)),
                }
            } else {
                Way {
                    dir: w.z,
                    read: w.normals,
                }
            }
        }))
    }

    // The inverse event. A cap on a cylindrical wall can lose the last
    // arc between an axial plane and a transverse cut. Their line now
    // starts at the old generator's meeting with that cut.
    fn retract_arc(
        &mut self,
        edge: EdgeId,
        pair: [FaceId; 2],
        places: [Point3; 2],
    ) -> Result<Option<Flip>, LocalError> {
        let [w, a] = pair;
        let old = self.body.edge(edge).ok_or_else(|| absent(edge.into()))?;
        let ends = old.ends();
        let Some((s0, w0, a0)) = corner(self.body, edge, ends[0], pair)? else {
            return Ok(None);
        };
        let Some((s1, w1, a1)) = corner(self.body, edge, ends[1], pair)? else {
            return Ok(None);
        };
        let sides = [s0, s1];
        let (round, cap, rails) = if self.new.contains_key(&w) {
            (a, w, [a0, a1])
        } else {
            (w, a, [w0, w1])
        };
        let Some(Generator {
            at: generator,
            axis: z,
            secant,
        }) = self.cylinder_rails(round, sides, rails, cap)?
        else {
            return Ok(None);
        };
        let Some(moved) = plane(self.surface_of(cap)?) else {
            return Ok(None);
        };
        let [Some(f), Some(g)] = [plane(self.surface_of(s0)?), plane(self.surface_of(s1)?)] else {
            return Ok(None);
        };
        let Some(line) = self.planes_line(f, g, places) else {
            return Ok(None);
        };
        let Some(peak) = meet(line, moved, self.tol) else {
            return Ok(None);
        };
        let (rail, cut, before, after) = if generator == 0 {
            (rails[0], g, old.start().point(), places[0])
        } else {
            (rails[1], f, old.end().point(), places[1])
        };
        let r = self.body.edge(rail).ok_or_else(|| absent(rail.into()))?;
        // On a secant from the corner the arc shares with the rail, whichever
        // way the rail is stored: its other end may be off by the tolerance.
        let origin = if secant { before } else { r.start().point() };
        let Some(tip) = meet((origin, z), cut, self.tol) else {
            return Ok(None);
        };
        if (tip - line.0).cross(line.1).length() > self.tol {
            return Ok(None);
        }
        let zone = self.res.zone().mm();
        if places[0].distance(places[1]) <= zone {
            if places.iter().any(|&p| p.distance(tip) > self.tol) || peak.distance(tip) > self.tol {
                return Ok(None);
            }
        } else if (tip - before).dot(z) * (tip - after).dot(z) >= 0. || peak.distance(tip) <= zone {
            return Ok(None);
        }
        // A secant has two generators. The existing straight edge
        // selects the first. Project along the cylinder onto the
        // chord and stop before its other end. The continuation
        // through a second corner is a different change of topology.
        let Some(Surface::Cylinder(c)) = self.surface(round) else {
            return Ok(None);
        };
        let (_, normal) = if generator == 0 { f } else { g };
        let chord = z.cross(normal);
        let half = (c.frame().origin() - tip).dot(chord);
        if secant && peak.distance(tip) > self.tol {
            let run = (peak - tip).dot(chord) * half.signum();
            let between = run > self.tol && run + self.tol < 2. * half.abs();
            if !between {
                return Ok(None);
            }
        }
        let (p, q) = if round == w { (tip, peak) } else { (peak, tip) };
        Ok(Some(Flip {
            edge,
            ends,
            wall_edges: [w0, w1],
            across_edges: [a0, a1],
            sides,
            p,
            q,
            curve: None,
            stop: Some(tip),
        }))
    }

    // At the cylinder a straight generator meets a cross cut shorter
    // than half a turn. Require both trims on the stationary cylinder
    // and, of the four faces, a transverse plane alone to move. What
    // moves elsewhere on the body has no part in it. No seams or other
    // branches.
    fn cylinder_rails(
        &mut self,
        round: FaceId,
        faces: [FaceId; 2],
        rails: [EdgeId; 2],
        cap: FaceId,
    ) -> Result<Option<Generator>, LocalError> {
        let Some(Surface::Cylinder(c)) = self.surface(round) else {
            return Ok(None);
        };
        let c = *c;
        let z = c.frame().z().as_vec();
        let Some(Surface::Plane(to)) = self.new.get(&cap) else {
            return Ok(None);
        };
        if faces
            .iter()
            .chain([&round])
            .any(|f| self.new.contains_key(f))
            || to.frame().z().as_vec().dot(z).abs() <= crate::TANGENT_ANGLE
            || !matches!(
                self.body.face(cap).map(scx_brep::Face::surface),
                Some(Surface::Plane(_))
            )
        {
            return Ok(None);
        }
        let mut generator = None;
        for (i, (f, e)) in faces.into_iter().zip(rails).enumerate() {
            let Some((p, n)) = plane(self.surface_of(f)?) else {
                return Ok(None);
            };
            let rail = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
            let EdgeShape::Curve { curve, interval } = rail.shape() else {
                return Ok(None);
            };
            if rail.start().id() == rail.end().id() {
                return Ok(None);
            }
            match curve {
                Curve::Line(_) if generator.is_none() && z.dot(n).abs() <= 128. * f64::EPSILON => {
                    let distance = (p - c.frame().origin()).dot(n).abs();
                    let secant = if (distance - c.radius().mm()).abs() <= self.tol {
                        false
                    } else {
                        super::joints::turn(1, self.budget, self.stop)?;
                        let ends = [rail.start().point(), rail.end().point()];
                        if !(distance < c.radius().mm() && rules(&c, ends, self.tol)) {
                            return Ok(None);
                        }
                        true
                    };
                    generator = Some(Generator {
                        at: i,
                        axis: z,
                        secant,
                    });
                }
                Curve::Circle(_) | Curve::Ellipse(_)
                    if z.dot(n).abs() > crate::TANGENT_ANGLE
                        && interval.length() < core::f64::consts::PI => {}
                _ => return Ok(None),
            }
        }
        Ok(generator)
    }

    // The generator and the cross cut must both shrink, not run beyond
    // either of their other corners. Then the part lost on the old
    // cross cut determines the *same* angular interval on the new one:
    // projection along the axis maps either conic to the base circle.
    // The old interval is shorter than half a turn, so only one arc
    // between these points qualifies, even across a parameter seam.
    fn cylinder_arc(
        &mut self,
        e: EdgeId,
        sides: [FaceId; 2],
        rails: [EdgeId; 2],
        ends: [Point3; 2],
        bounds: &[Point3; 8],
    ) -> Result<Option<(Curve, Extent1d)>, LocalError> {
        for (rail, pt) in rails.into_iter().zip(ends) {
            let EdgeShape::Curve { curve, interval } = self
                .body
                .edge(rail)
                .ok_or_else(|| absent(rail.into()))?
                .shape()
            else {
                return Ok(None);
            };
            let inv = self
                .feet
                .invert(curve, pt, Some(interval), self.budget, self.stop)?;
            if curve.foot_within(interval, pt, inv).distance > self.tol {
                return Ok(None);
            }
        }
        let NewCurve::Pieces(ps, false) = self.section(e, sides[0], sides[1], bounds)? else {
            return Ok(None);
        };
        let [pc] = ps.as_slice() else {
            return Ok(None);
        };
        let c = &pc.curve;
        if !matches!(c, Curve::Circle(_) | Curve::Ellipse(_)) {
            return Ok(None);
        }
        let [p, q] = ends;
        let a = *self.feet.invert(c, p, None, self.budget, self.stop)?.foot();
        let b = *self.feet.invert(c, q, None, self.budget, self.stop)?.foot();
        if a.distance > self.tol || b.distance > self.tol {
            return Ok(None);
        }
        let angle = b.at - a.at;
        let sweep = scx_num::fmath::atan2(scx_num::fmath::sin(angle), scx_num::fmath::cos(angle));
        if sweep.abs() >= core::f64::consts::PI || sweep == 0. {
            return Ok(None);
        }
        let start = a.at * sweep.signum();
        Ok(Extent1d::new(start, start + sweep.abs())
            .map(|i| (if sweep > 0. { c.clone() } else { c.reversed() }, i)))
    }

    /// The squeezes and flips of the touched edges, or of the changed ones alone
    /// ([`Work::passing`]), `vertices` their ends' new places
    /// (module docs). A flip's ends are moved to `p` and `q` in `vertices`. `curves` are the
    /// changed edges' new curves and `corners` the box they were sought over.
    pub(super) fn reshape(
        &mut self,
        touched: &BTreeSet<EdgeId>,
        changed: &BTreeSet<EdgeId>,
        vertices: &mut BTreeMap<VertexId, Point3>,
        fixed: &BTreeSet<VertexId>,
        (curves, corners): (&BTreeMap<EdgeId, NewCurve>, Option<&[Point3; 8]>),
    ) -> Result<Reshape, LocalError> {
        let body = self.body;
        let mut out = Reshape::default();
        let mut flips: Vec<Flip> = Vec::new();
        let mut segments = BTreeSet::new();
        let zone = self.res.zone().mm();
        for &e in if self.passing { touched } else { changed } {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let [v0, v1] = edge.geometry().ends;
            // An end another change places (a split or a step) is decided there.
            if v0 == v1 || fixed.contains(&v0) || fixed.contains(&v1) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                continue;
            };
            // A fixed cap/cone branch can close back onto the round
            // and reopen on the wall. The barrel stop below only closes.
            if matches!(curve, Curve::Hyperbola(_)) && !changed.contains(&e) {
                let (held, moving, p) = match (vertices.get(&v0), vertices.get(&v1)) {
                    (Some(&p), None) => (edge.end(), edge.start(), p),
                    (None, Some(&p)) => (edge.start(), edge.end(), p),
                    _ => continue,
                };
                if edge.fins().len() != 2 {
                    continue;
                }
                let gap = p.distance(held.point());
                if gap > zone {
                    let places = if v0 == held.id() {
                        [held.point(), p]
                    } else {
                        [p, held.point()]
                    };
                    if let Some(f) = self.round_flip(e, places, curves, corners)? {
                        flips.push(f);
                        continue;
                    }
                }
                if gap > self.tol {
                    continue;
                }
                let mut fins = edge.fins();
                let (Some(l), Some(r)) = (fins.next(), fins.next()) else {
                    continue;
                };
                let sides = [l.face, r.face];
                if gap <= zone
                    && let Some((round, _, _)) = corner(body, e, held.id(), sides)?
                    && let Some((wall, _, _)) = corner(body, e, moving.id(), sides)?
                    && self.new.contains_key(&wall)
                    && let Some([dir, _]) = self.round_stop(sides, [round, wall])
                    && advances(curve, *interval, dir.dir, zone)
                {
                    out.squeezed.push((e, held.id(), moving.id()));
                    continue;
                }
                if let Some((barrel, _, _)) = corner(body, e, held.id(), sides)?
                    && let Some((stop, _, _)) = corner(body, e, moving.id(), sides)?
                    && self.bevel_stop(
                        [l.face, barrel, r.face, stop],
                        p,
                        held.point(),
                        moving.point(),
                    )
                {
                    out.squeezed.push((e, held.id(), moving.id()));
                }
                continue;
            }
            // On a fixed line one end can pass the other even
            // when only one transverse plane moves. The far end
            // then has no entry in the vertex plan.
            let (p0, p1, far) = match (vertices.get(&v0), vertices.get(&v1)) {
                (Some(&p), Some(&q)) => (p, q, None),
                (Some(&p), None) if matches!(curve, Curve::Line(_)) => {
                    (p, edge.end().point(), Some(edge.end()))
                }
                (None, Some(&q)) if matches!(curve, Curve::Line(_)) => {
                    (edge.start().point(), q, Some(edge.start()))
                }
                _ => continue,
            };
            // Only collisions need the incidence and support checks.
            let run = curve.point(interval.max()) - curve.point(interval.min());
            let length = run.length();
            // An arc on a ring is an edge as long as it is longer than the zone, and the ring's
            // own cases below ask for no more.
            let ring = far.is_none()
                && changed.contains(&e)
                && edge
                    .fins()
                    .any(|u| matches!(self.surface(u.face), Some(Surface::Torus(_))));
            let least = if ring { zone } else { self.tol };
            if length <= zone {
                continue;
            }
            let apart = p0.distance(p1);
            let on = (p1 - p0).dot(run) / length;
            let closed = apart <= least;
            let crossed = on < -least;
            // Beside a round an edge longer than the zone stays an edge,
            // as every edge does that comes no nearer to its end.
            // `apart` is the distance between its corners, along an arc its
            // chord: it bounds no other face's distance.
            let ridge = (apart <= zone, on < -zone);
            if !closed && !ridge.1 {
                continue;
            }
            let mut fins = edge.fins();
            let (Some(first), Some(second), None) = (fins.next(), fins.next(), fins.next()) else {
                continue;
            };
            let [w, a] = [first.face, second.face];
            if w == a {
                continue;
            }
            // Ends carried round together stand the other way about and have not passed.
            if !closed
                && far.is_none()
                && changed.contains(&e)
                && !matches!(curve, Curve::Line(_))
                && self.still_runs(e, [w, a], [p0, p1])?
            {
                continue;
            }
            // An arc a hair long is held as a line.
            if self.stage == Stage::Final
                && far.is_none()
                && changed.contains(&e)
                && (matches!(curve, Curve::Line(_))
                    || matches!(curve, Curve::Circle(_) | Curve::Ellipse(_))
                        && interval.length() < core::f64::consts::PI)
                && [w, a]
                    .iter()
                    .any(|&f| matches!(self.surface(f), Some(Surface::Cylinder(_))))
                && [w, a].iter().any(|&f| {
                    self.new.contains_key(&f) && matches!(self.surface(f), Some(Surface::Plane(_)))
                })
                && let Some(flip) = self.retract_arc(e, [w, a], [p0, p1])?
            {
                match ridge {
                    (true, _) => out.squeezed.push((e, v0, v1)),
                    (_, true) => flips.push(flip),
                    _ => {}
                }
                continue;
            }
            if self.stage == Stage::Final
                && let Some(v) = far
                && !changed.contains(&e)
                && let Some((round, x, y)) = corner(body, e, v.id(), [w, a])?
                && let Some((cap, _, _)) =
                    corner(body, e, if v.id() == v0 { v1 } else { v0 }, [w, a])?
                && let Some(rail) = self.cylinder_rails(round, [w, a], [x, y], cap)?
            {
                let cross_cut = if rail.at == 0 { a } else { w };
                segments.insert((cross_cut, e));
                if ridge.0 {
                    out.squeezed.push((e, v0, v1));
                } else if ridge.1
                    && let Some(bounds) = corners
                {
                    let faces = [w, a];
                    let (Some((s0, w0, a0)), Some((s1, w1, a1))) =
                        (corner(body, e, v0, faces)?, corner(body, e, v1, faces)?)
                    else {
                        continue;
                    };
                    let mid = p0 + (p1 - p0) * 0.5;
                    let Some(p) =
                        self.triple(&[(w0, s1), (w1, s0)], [w, s0, s1], mid, curves, bounds)?
                    else {
                        continue;
                    };
                    let Some(q) =
                        self.triple(&[(a0, s1), (a1, s0)], [a, s0, s1], mid, curves, bounds)?
                    else {
                        continue;
                    };
                    // An arc no longer than the zone is no edge either.
                    if p.distance(q) <= zone {
                        out.squeezed.push((e, v0, v1));
                        continue;
                    }
                    let rails = [x, y];
                    if let Some(section) = self.cylinder_arc(e, [s0, s1], rails, [p, q], bounds)? {
                        flips.push(Flip {
                            edge: e,
                            ends: [v0, v1],
                            wall_edges: [w0, w1],
                            across_edges: [a0, a1],
                            sides: [s0, s1],
                            p,
                            q,
                            curve: Some((section.0, section.1, None)),
                            stop: None,
                        });
                    }
                }
                continue;
            }
            if length <= least || (!closed && !crossed) {
                continue;
            }
            // Otherwise the additional corner lies outside the original
            // trimming set. Admit only an ordinary planar corner
            // whose two other straight runs can be retrimmed.
            if let Some(v) = far
                && (changed.contains(&e)
                    || v.edges().count() != 3
                    || !v.edges().all(|rail| {
                        matches!(
                            rail.shape(),
                            EdgeShape::Curve {
                                curve: Curve::Line(_),
                                ..
                            }
                        ) && rail.fins().len() == 2
                            && rail.fins().all(|fin| {
                                body.face(fin.face)
                                    .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
                            })
                    }))
            {
                continue;
            }
            let around = around(body, e, [v0, v1], [w, a])?;
            // A ring's place is its own rule's alone, proved or not.
            if let Some(near) = &around
                && self.at_ring([w, a], near.sides).is_some()
            {
                if !changed.contains(&e) || far.is_some() {
                    continue;
                }
                if closed {
                    if let Some([dir, _]) = self.round_stop([w, a], near.sides)
                        && advances(curve, *interval, dir.dir, zone)
                    {
                        out.squeezed.push((e, v0, v1));
                    }
                } else {
                    let flip = match curve {
                        Curve::Nurbs(_) => self.round_flip(e, [p0, p1], curves, corners)?,
                        _ => None,
                    };
                    if flip.is_none() {
                        out.unproved.push(e);
                    }
                    flips.extend(flip);
                }
                continue;
            }
            let flat = plane(self.surface_of(w)?).is_some() && plane(self.surface_of(a)?).is_some();
            // A stationary section may wrap through a seam. Only
            // a straight run is ordered by its chord.
            if !changed.contains(&e) && !matches!(curve, Curve::Line(_)) {
                continue;
            }
            if closed {
                if flat {
                    out.squeezed.push((e, v0, v1));
                }
                continue;
            }
            let Some(around) = around else {
                continue;
            };
            let planes =
                [w, a, around.sides[0], around.sides[1]].map(|f| self.surface_of(f).map(plane));
            let [pw, pa, s0, s1] = planes;
            if let (Some(pw), Some(pa), Some(s0), Some(s1)) = (pw?, pa?, s0?, s1?) {
                let flip = self.flip(e, [v0, v1], &around, [pw, pa, s0, s1], [p0, p1]);
                let lip = |f: &Flip| far.is_some_and(|v| leaves_a_lip(body, f, [first, second], v));
                flips.extend(flip.filter(|f| !lip(f)));
                continue;
            }
            // The chord orders the ends only of an edge that runs along it at both.
            let along = |t, side| curve.jet::<1>(t, side).d[0].dot(run) > 0.0;
            // Beside a ring the limits above are finer than what is asked of an end here.
            if let Some(corners) = corners
                && changed.contains(&e)
                && length > self.tol
                && (p1 - p0).dot(run) / length < -self.tol
                && along(interval.min(), Approach::Above)
                && along(interval.max(), Approach::Below)
            {
                let mid = p0 + (p1 - p0) * 0.5;
                let found = self.curved_flip(e, [v0, v1], [w, a], &around, mid, curves, corners)?;
                flips.extend(found);
            }
        }
        // An unchanged edge is judged above by where its ends would go of themselves. Where a
        // changed edge flips at one of them, the flip places that end instead (`p` or `q`), so
        // the edge has not met or passed its far end there: the flip alone is the event.
        let placed: BTreeSet<VertexId> = flips
            .iter()
            .filter(|f| changed.contains(&f.edge))
            .flat_map(|f| f.ends)
            .collect();
        let own = |e: &EdgeId, ends: [VertexId; 2]| {
            changed.contains(e) || !ends.iter().any(|v| placed.contains(v))
        };
        flips.retain(|f| own(&f.edge, f.ends));
        out.squeezed.retain(|s| own(&s.0, [s.1, s.2]));
        // A short loop cannot borrow edges from another loop of
        // the same face. Charge all disappearing edges to the
        // actual contour before accepting any of its changes.
        let mut lost = BTreeMap::<FaceId, BTreeSet<EdgeId>>::new();
        for e in out
            .squeezed
            .iter()
            .map(|s| s.0)
            .chain(flips.iter().map(|f| f.edge))
        {
            for fin in body.edge(e).into_iter().flat_map(scx_brep::Edge::fins) {
                lost.entry(fin.face).or_default().insert(e);
            }
        }
        let mut blocked = BTreeSet::new();
        for (f, removed) in lost {
            if let Some(fold) = self.closing_strip(f, &removed, &out) {
                out.folds.insert(f, fold);
                continue;
            }
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            for lp in face.loops() {
                if lp.len() >= 3 + removed.len() {
                    continue;
                }
                let losses = || {
                    lp.uses()
                        .map(|u| u.edge().id())
                        .filter(|id| removed.contains(id))
                };
                // On the transverse cut the two remaining sides can
                // bound a circular or elliptic segment. The rail at
                // the fixed end is its short arc (cylinder_rails).
                // Require a straight chord and just this one loss.
                if lp.len() == 3
                    && let Some(e) = losses().next()
                    && segments.contains(&(f, e))
                    && losses().count() == 1
                    && lp.uses().any(|u| {
                        let other = u.edge();
                        other.id() != e
                            && matches!(
                                other.shape(),
                                EdgeShape::Curve {
                                    curve: Curve::Line(_),
                                    ..
                                }
                            )
                    })
                {
                    continue;
                }
                if lp.len() < 3 + losses().count() {
                    blocked.extend(losses());
                }
            }
        }
        for fold in out.folds.values() {
            if fold.ends.iter().any(|e| blocked.contains(e)) {
                blocked.extend(fold.ends);
            }
        }
        out.folds
            .retain(|_, fold| fold.ends.iter().all(|e| !blocked.contains(e)));
        out.squeezed.retain(|s| !blocked.contains(&s.0));
        flips.retain(|f| !blocked.contains(&f.edge));
        // Only a retained squeeze can fold its rails. Opposite short
        // sides of a narrow wall can both be candidates and both stay:
        // the section test then decides each span at the body zone.
        let mut stationary = BTreeSet::new();
        for &(e, v0, v1) in &out.squeezed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            // Add a stationary endpoint only once the squeeze is
            // retained. Its other incident edges are retrimmed too.
            for v in [v0, v1] {
                if let std::collections::btree_map::Entry::Vacant(slot) = vertices.entry(v) {
                    stationary.insert(v);
                    slot.insert(body.vertex(v).ok_or_else(|| absent(v.into()))?.point());
                }
            }
            let p0 = *vertices.get(&v0).ok_or_else(|| absent(v0.into()))?;
            let p1 = *vertices.get(&v1).ok_or_else(|| absent(v1.into()))?;
            // Two parallel rails running in the same direction from
            // this short side would be folded onto one another by
            // the squeeze. The end of a thin strip is not an apex.
            for face in edge.fins().map(|fin| fin.face) {
                if out.folds.contains_key(&face) {
                    continue;
                }
                let ray = |v, p| {
                    let mut edges = body
                        .vertex(v)?
                        .edges()
                        .filter(|x| x.id() != e && x.fins().any(|u| u.face == face));
                    let rail = edges.next()?;
                    if edges.next().is_some()
                        || !matches!(
                            rail.shape(),
                            EdgeShape::Curve {
                                curve: Curve::Line(_),
                                ..
                            }
                        )
                    {
                        return None;
                    }
                    let far = if rail.start().id() == v {
                        rail.end()
                    } else {
                        rail.start()
                    };
                    let q = vertices
                        .get(&far.id())
                        .copied()
                        .unwrap_or_else(|| far.point());
                    let dir: Vec3 = q - p;
                    (dir.length() > self.tol).then_some(dir)
                };
                if let (Some(a), Some(b)) = (ray(v0, p0), ray(v1, p1))
                    && a.dot(b) > 0.
                    && a.cross(b).length() <= 128. * f64::EPSILON * a.length() * b.length()
                {
                    return Err(
                        super::gap(vec![face], super::GapCause::EdgeVanishes { edge: e }).into(),
                    );
                }
            }
        }
        // Squeezes that share a vertex chain into one point (two short edges at a corner,
        // each closing onto it): each merges the vertices its ends have become so far, as the
        // pin's `squeeze_closed_edge` squeezes one edge after another on the body as it then
        // is. An edge whose ends are one already goes with nothing more to merge (row PF5588).
        let mut into: BTreeMap<VertexId, VertexId> = BTreeMap::new();
        let root = |into: &BTreeMap<VertexId, VertexId>, mut v: VertexId| {
            while let Some(&w) = into.get(&v) {
                v = w;
            }
            v
        };
        // Keep a stationary corner exactly on its original supports,
        // even if the moving end is within tolerance. Otherwise prefer
        // the corner shared by more squeezes, then the first end.
        let mut shared: BTreeMap<VertexId, usize> = BTreeMap::new();
        for v in out.squeezed.iter().flat_map(|s| [s.1, s.2]) {
            *shared.entry(v).or_default() += 1;
        }
        let priority = |v: VertexId| {
            (
                stationary.contains(&v),
                shared.get(&v).copied().unwrap_or(0),
            )
        };
        for s in &mut out.squeezed {
            let (mut keep, mut gone) = (root(&into, s.1), root(&into, s.2));
            if priority(gone) > priority(keep) {
                (keep, gone) = (gone, keep);
            }
            if keep != gone {
                into.insert(gone, keep);
            }
            *s = (s.0, keep, gone);
        }
        // An end shared by two flips, or by a flip and a squeeze, has more changes than one
        // edge: those stay as they are (and refuse as before).
        let mut uses: BTreeMap<VertexId, usize> = BTreeMap::new();
        for v in flips
            .iter()
            .flat_map(|f| f.ends)
            .chain(out.squeezed.iter().flat_map(|s| [s.1, s.2]))
        {
            *uses.entry(v).or_default() += 1;
        }
        flips.retain(|f| f.ends.iter().all(|v| uses.get(v) == Some(&1)));
        self.came_back(vertices, &flips)?;
        for f in &flips {
            vertices.insert(f.ends[0], f.p);
            vertices.insert(f.ends[1], f.q);
        }
        for &(_, keep, gone) in &out.squeezed {
            if let Some(&p) = vertices.get(&keep) {
                vertices.insert(gone, p);
            }
        }
        out.flips = flips;
        Ok(out)
    }

    /// A translated wall crosses the point shared by the bevel, round
    /// and cap. Each end of the old ridge has a rail on either side.
    /// Pair those rails the other way, exactly as for a four-face split.
    fn round_flip(
        &mut self,
        e: EdgeId,
        places: [Point3; 2],
        curves: &BTreeMap<EdgeId, NewCurve>,
        bounds: Option<&[Point3; 8]>,
    ) -> Result<Option<Flip>, LocalError> {
        let body = self.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let ends = edge.geometry().ends;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let faces = self.fins(e)?;
        let [w, a] = faces;
        let Some((s0, w0, a0)) = corner(body, e, ends[0], faces)? else {
            return Ok(None);
        };
        let Some((s1, w1, a1)) = corner(body, e, ends[1], faces)? else {
            return Ok(None);
        };
        let sides = [s0, s1];
        let Some([axis, new_axis]) = self.round_stop(faces, sides) else {
            return Ok(None);
        };
        // The other ridge runs between the other two faces.
        let Some([_, link_axis]) = self.round_stop(sides, faces) else {
            return Ok(None);
        };
        let zone = self.res.zone().mm();
        let from = edge.start().point();
        let to = edge.end().point();
        // The new ends stand the other way round than the old ones did.
        let (was, now) = (axis.run(from, to), new_axis.run(places[0], places[1]));
        let crossed = (was.lo > 0. && now.hi < -zone) || (was.hi < 0. && now.lo > zone);
        if !crossed || !advances(curve, *interval, axis.dir, zone) {
            return Ok(None);
        }
        let Some(bounds) = bounds else {
            return Ok(None);
        };
        let near = from + (to - from) * 0.5;
        let Some(p) = self.triple(&[(w0, s1), (w1, s0)], [w, s0, s1], near, curves, bounds)? else {
            return Ok(None);
        };
        let Some(q) = self.triple(&[(a0, s1), (a1, s0)], [a, s0, s1], near, curves, bounds)? else {
            return Ok(None);
        };
        // The stationary triple point must actually have been swept
        // by the wall. Both ridges stay on its side of the ring.
        let Some((wall, walls)) = self.moved_wall() else {
            return Ok(None);
        };
        let fixed = if w == wall {
            q
        } else if a == wall {
            p
        } else if s0 == wall {
            to
        } else {
            from
        };
        // How far the point found stands off its three surfaces, the faces of the ridge that
        // are not the wall and the one across. That is a residual at this point and no bound on
        // where a nearly tangent corner lies: a wall nearer to it than that is not decided.
        let mut off = 0.0_f64;
        for f in [w, a, s0, s1].into_iter().filter(|&f| f != wall) {
            let s = self.surface_of(f)?.clone();
            off = off.max(match &s {
                Surface::Plane(p) => Sheet::of(p).off(fixed),
                _ => self.foot(&s, fixed)?.1,
            });
        }
        if !swept(fixed, &walls, off) {
            return Ok(None);
        }
        let support = if faces.contains(&wall) { faces } else { sides };
        let Some(round) = support.into_iter().find(|&f| f != wall) else {
            return Ok(None);
        };
        let Surface::Torus(ring) = self.surface_of(round)? else {
            return Ok(None);
        };
        // Every end on one oval's side, the old ends by the old wall and the new by the new.
        let [old, new] = walls;
        let at = [
            (from, old),
            (to, old),
            (p, new),
            (q, new),
            (places[0], new),
            (places[1], new),
        ]
        .map(|(x, wall)| beside(x, ring, &wall));
        if !(at.iter().all(|s| s.lo > self.tol) || at.iter().all(|s| s.hi < -self.tol)) {
            return Ok(None);
        }
        let Some(section) = self.ridge_curve(e, sides, [p, q])? else {
            return Ok(None);
        };
        let (link, span) = section.curve;
        if !advances(&link, span, link_axis.dir, zone) {
            return Ok(None);
        }
        Ok(Some(Flip {
            edge: e,
            ends,
            wall_edges: [w0, w1],
            across_edges: [a0, a1],
            sides,
            p,
            q,
            curve: Some((link, span, section.taken)),
            stop: None,
        }))
    }

    /// The flip of edge `e` between four planes (`planes`: its own two faces', then the two at
    /// its ends), or `None` where the line of the ends' planes does not meet both of its own.
    fn flip(
        &self,
        e: EdgeId,
        ends: [VertexId; 2],
        around: &Around,
        [w, a, s0, s1]: [(Point3, Vec3); 4],
        at_ends: [Point3; 2],
    ) -> Option<Flip> {
        let line = self.planes_line(s0, s1, at_ends)?;
        Some(Flip {
            edge: e,
            ends,
            wall_edges: around.wall_edges,
            across_edges: around.across_edges,
            sides: around.sides,
            p: meet(line, w, self.tol)?,
            q: meet(line, a, self.tol)?,
            curve: None,
            stop: None,
        })
    }

    /// The flip of edge `e` between `faces`, one of the four faces round it curved (module
    /// docs), its corners sought from `near`, the middle of its ends' new places; `None` where
    /// a corner or the one piece of the sides' section between the two is not found.
    #[allow(clippy::too_many_arguments)]
    fn curved_flip(
        &mut self,
        e: EdgeId,
        ends: [VertexId; 2],
        [w, a]: [FaceId; 2],
        around: &Around,
        near: Point3,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<Option<Flip>, LocalError> {
        let [s0, s1] = around.sides;
        let mut corner = |[x, y]: [EdgeId; 2], f: FaceId| {
            self.triple(&[(x, s1), (y, s0)], [f, s0, s1], near, curves, corners)
        };
        let (Some(p), Some(q)) = (
            corner(around.wall_edges, w)?,
            corner(around.across_edges, a)?,
        ) else {
            return Ok(None);
        };
        if p.distance(q) <= self.tol {
            return Ok(None);
        }
        let Held::One(curve, run, taken) = self.held_between(e, [s0, s1], [p, q])? else {
            return Ok(None);
        };
        Ok(Some(Flip {
            edge: e,
            ends,
            wall_edges: around.wall_edges,
            across_edges: around.across_edges,
            sides: around.sides,
            p,
            q,
            curve: Some((curve, run, taken)),
            stop: None,
        }))
    }

    /// The line of two planes, from [`planes_meeting`] held to the tolerance over the body's
    /// reach (the planes' and the edge ends' spread); `None` where they are parallel or no point of it can be placed.
    pub(super) fn planes_line(
        &self,
        a: (Point3, Vec3),
        b: (Point3, Vec3),
        at: [Point3; 2],
    ) -> Option<(Point3, Vec3)> {
        let reach = a.0.distance(b.0) + a.0.distance(at[0]) + a.0.distance(at[1]);
        let near = Near::new(
            Length::from_mm(self.tol),
            Length::from_mm(reach.max(self.tol)),
        )
        .ok()?;
        let plane = |(point, outward): (Point3, Vec3)| OutwardPlane { point, outward };
        match planes_meeting(&plane(a), &plane(b), &near) {
            Ok(Meeting::Line(l)) => Some((l.point, l.direction)),
            _ => None,
        }
    }
}

/// Whether a flip at `far`, an end that does not move of itself, would leave a lip there. A moved
/// plane that goes past `far` crosses each of the two other edges further on, or goes past the
/// whole of it; its corner then lies behind `far` on that edge's line. At a corner that is square
/// or sharp on the one of `faces` that edge is of (the bottom of a block beside a notch) that is the
/// face's new corner. At one that goes in, the plane's line runs through the inside of the face,
/// which is cut across and not turned over to the face at `far`: a flip would keep what
/// stands in front of the plane along the whole edge, and run the face at `far` on under it (the
/// roof of a notch through a bevel, past the notch's own wall, row PF11278).
///
/// Read from the edges' chords and the rounded corners, with no margin: it proves nothing of a
/// corner a rounding off `far`, or of a face all but straight there.
fn leaves_a_lip(body: &Brep, flip: &Flip, fins: [Fin; 2], far: scx_brep::Vertex<'_>) -> bool {
    let rail = |[a, b]: [EdgeId; 2]| if flip.ends[0] == far.id() { a } else { b };
    let [wall, across] = fins;
    [
        (wall, rail(flip.wall_edges), flip.p),
        (across, rail(flip.across_edges), flip.q),
    ]
    .into_iter()
    .any(|(fin, rail, corner)| {
        away(far, rail).is_some_and(|kept| (corner - far.point()).dot(kept) < 0.0)
            && goes_in(body, flip.edge, fin, rail, far)
    })
}

/// From `far` to the other end of its edge `e`.
fn away(far: scx_brep::Vertex<'_>, e: EdgeId) -> Option<Vec3> {
    let x = far.edges().find(|x| x.id() == e)?;
    let to = if x.start().id() == far.id() {
        x.end()
    } else {
        x.start()
    };
    Some(to.point() - far.point())
}

/// Whether the plane face of `fin`, a use of edge `e`, goes in at `far`, an end of `e` where its
/// loop has the edge `rail` too.
fn goes_in(body: &Brep, e: EdgeId, fin: Fin, rail: EdgeId, far: scx_brep::Vertex<'_>) -> bool {
    let up = body.face(fin.face).and_then(|f| plane(f.surface()));
    let (Some(edge), Some((_, up))) = (body.edge(e), up) else {
        return false;
    };
    let (Some(gone), Some(kept)) = (away(far, e), away(far, rail)) else {
        return false;
    };
    // The face lies to the left of its loops, seen against its surface's own normal: it goes in
    // where a loop turns right.
    let arrives = (fin.sense == Sense::Forward) == (far.id() == edge.end().id());
    let turn = if arrives {
        kept.cross(gone)
    } else {
        gone.cross(kept)
    };
    turn.dot(up) < 0.0
}

/// The faces and edges round edge `e`, or `None` where its ends are not each a vertex of three
/// edges with one more face, two different ones.
fn around(
    body: &Brep,
    e: EdgeId,
    ends: [VertexId; 2],
    faces: [FaceId; 2],
) -> Result<Option<Around>, LocalError> {
    // At each end: the one more face, the edge on the wall and the edge on the other.
    let Some((s0, w0, a0)) = corner(body, e, ends[0], faces)? else {
        return Ok(None);
    };
    let Some((s1, w1, a1)) = corner(body, e, ends[1], faces)? else {
        return Ok(None);
    };
    if s0 == s1 {
        return Ok(None);
    }
    Ok(Some(Around {
        wall_edges: [w0, w1],
        across_edges: [a0, a1],
        sides: [s0, s1],
    }))
}

/// Where the line `(point, unit direction)` meets the plane, `None` where it runs along it or
/// the point found is not on the plane within `tol`.
pub(super) fn meet(line: (Point3, Vec3), plane: (Point3, Vec3), tol: f64) -> Option<Point3> {
    let ((o, d), (q, n)) = (line, plane);
    let across = d.dot(n);
    if across == 0.0 {
        return None;
    }
    let p = o + d * ((q - o).dot(n) / across);
    (p.is_finite() && (p - q).dot(n).abs() <= tol * n.length()).then_some(p)
}

/// Remove a strip only after the two end squeezes have identified
/// its vertices and the new rails have been written. The surviving
/// faces get their pcurves rewritten by the usual replacement path.
pub(super) fn fold_strips(
    draft: &mut Draft,
    reshape: &Reshape,
    faces: &mut BTreeSet<FaceId>,
    zone: f64,
) -> Result<(), LocalError> {
    for (&face, fold) in &reshape.folds {
        let Fold {
            stay, away, moved, ..
        } = *fold;
        let fail = || super::gap(vec![face], super::GapCause::EdgeVanishes { edge: away });
        // A straight run is its own chord. Its difference from
        // another line is affine, so the endpoint bound covers
        // both segments. For a spline charge the certified deviation
        // from the chord as well. Limit the sum to a quarter zone.
        let rail = |id| {
            let e = draft.edge(id)?;
            let EdgeShape::Curve { curve, interval } = e.shape()? else {
                return None;
            };
            let straight = matches!(curve, Curve::Line(_));
            let at = |t| curve.point_over(Ivl::from(t));
            Some((
                e.ends(),
                [at(interval.min()), at(interval.max())],
                straight,
                curve,
                *interval,
            ))
        };
        let ([a, b], kept, true, _, _) = rail(stay).ok_or_else(fail)? else {
            return Err(fail().into());
        };
        let (ends, mut gone, straight, curve, over) = rail(away).ok_or_else(fail)?;
        let limit = if straight {
            zone / 4.
        } else {
            curve.line_within(over, zone / 8.).ok_or_else(fail)?;
            zone / 8.
        };
        if a == b || (ends != [a, b] && ends != [b, a]) {
            return Err(fail().into());
        }
        if ends != [a, b] {
            gone.reverse();
        }
        if !kept.into_iter().zip(gone).all(|(p, q)| {
            let d = p - q;
            d.dot(d).hi <= (Ivl::from(limit) * Ivl::from(limit)).lo
        }) {
            return Err(fail().into());
        }
        draft.remove_face(face).ok_or_else(fail)?;
        faces.remove(&face);
        draft
            .edit_face(moved, |f| {
                let u = f
                    .loops
                    .iter_mut()
                    .flat_map(|lp| &mut lp.uses)
                    .find(|u| u.edge == away)?;
                u.edge = stay;
                if ends != [a, b] {
                    u.sense = if u.sense == Sense::Forward {
                        Sense::Reversed
                    } else {
                        Sense::Forward
                    };
                }
                Some(())
            })
            .flatten()
            .ok_or_else(fail)?;
        draft.merge_edge(away, stay).ok_or_else(fail)?;
    }
    Ok(())
}

/// Writes the reshape into `draft`: each squeezed edge's vertices merged, and each flip's
/// edges rewired and its new edge put into its sides' loops. The gone edges are already
/// removed with their uses.
pub(super) fn build(draft: &mut Draft, reshape: &Reshape) -> Result<(), LocalError> {
    for &(_, keep, gone) in &reshape.squeezed {
        if keep == gone {
            continue;
        }
        rewire(draft, gone, keep, None)?;
        draft
            .merge_vertex(gone, keep)
            .ok_or_else(|| absent(gone.into()))?;
    }
    for f in &reshape.flips {
        let [v0, v1] = f.ends;
        rewire(draft, v1, v0, Some(f.wall_edges[1]))?;
        rewire(draft, v0, v1, Some(f.across_edges[0]))?;
        let (curve, interval, taken) = if let Some(c) = &f.curve {
            c.clone()
        } else {
            let line = Line::new(f.p, f.q - f.p).map_err(LocalDefect::Curve)?;
            let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| absent(f.edge.into()))?;
            (Curve::Line(line), unit, None)
        };
        let mut geom = EdgeGeom::new(EdgeShape::Curve { curve, interval }, [v0, v1]);
        geom.accuracy = taken.map(Taken::record);
        let e = draft.add_edge(geom)?;
        for (side, pair) in [
            (f.sides[0], [f.wall_edges[0], f.across_edges[0]]),
            (f.sides[1], [f.wall_edges[1], f.across_edges[1]]),
        ] {
            let sense = place(draft, side, pair, e, v0)?;
            draft
                .adjacency_mut(e)
                .ok_or_else(|| absent(e.into()))?
                .fins
                .push(Fin::new(side, sense));
        }
    }
    Ok(())
}

/// Every end at `from` of `only` (or of every edge) moved to `to`.
pub(super) fn rewire(
    draft: &mut Draft,
    from: VertexId,
    to: VertexId,
    only: Option<EdgeId>,
) -> Result<(), LocalError> {
    let edges: Vec<EdgeId> = match only {
        Some(e) => vec![e],
        None => draft.edges().map(scx_brep::Edge::id).collect(),
    };
    for e in edges {
        let geom = draft.edge_mut(e).ok_or_else(|| absent(e.into()))?;
        for end in &mut geom.ends {
            if *end == from {
                *end = to;
            }
        }
    }
    Ok(())
}

/// Puts a use of the new edge `e` (from `start`) into `side`'s loop between the uses of the
/// two edges `pair`, running on from where the first of them ends; the use's sense. Where the
/// two edges meet twice in the loop (a loop of just the two, as a piece's arc and its edge
/// across a side), the meeting at one of `e`'s ends.
pub(super) fn place(
    draft: &mut Draft,
    side: FaceId,
    pair: [EdgeId; 2],
    e: EdgeId,
    start: VertexId,
) -> Result<Sense, LocalError> {
    let face = draft.face(side).ok_or_else(|| absent(side.into()))?;
    let mut found = Vec::new();
    for (l, lp) in face.record().loops.iter().enumerate() {
        let nexts = lp.uses.iter().cycle().skip(1);
        for (i, (u, next)) in lp.uses.iter().zip(nexts).enumerate() {
            if pair.contains(&u.edge) && pair.contains(&next.edge) && u.edge != next.edge {
                let ends = draft.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
                let [s, t] = ends.geometry().ends;
                let end = if u.sense == Sense::Forward { t } else { s };
                found.push((l, i + 1, end));
            }
        }
    }
    if found.len() > 1 {
        let own = draft
            .edge(e)
            .ok_or_else(|| absent(e.into()))?
            .geometry()
            .ends;
        found.retain(|&(_, _, end)| own.contains(&end));
    }
    let Some(&(l, i, end)) = found.last() else {
        return Err(absent(pair[0].into()));
    };
    let sense = if end == start {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let rec = draft.face_mut(side).ok_or_else(|| absent(side.into()))?;
    let lp = rec.loops.get_mut(l).ok_or_else(|| absent(side.into()))?;
    lp.uses.insert(
        i,
        EdgeUse::new(e, sense, UseGeom::Point(Point2::new(0.0, 0.0))),
    );
    Ok(sense)
}

#[cfg(test)]
mod tests {
    use scx_num::frame::Frame;

    use super::*;

    /// A plane whose two readings are one.
    fn flat(at: Point3, z: Vec3) -> Sheet {
        let normals = [z.map(Ivl::from); 2];
        Sheet { at, z, normals }
    }

    /// A plane by its axes just as given.
    fn given(at: Point3, x: Vec3, z: Vec3) -> Sheet {
        Sheet::of(&Plane::new(Frame::from_axes(at, x, z).unwrap()))
    }

    /// An edge along the wall at one end only is none, whichever end is given first: here the ends
    /// are 0.7 of the tolerance apart across the axis, 0.72 and 1.28 of it off a radius of 5.
    #[test]
    fn a_straight_edge_is_asked_at_both_ends_and_either_way_round() {
        let c = Cylinder::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap();
        let t = 2e-5;
        let at = |y: f64, z: f64| Point3::new(3.0, 4.0 + y * t, z);
        for (ends, on) in [
            ([at(0.9, 0.0), at(1.6, 1.0)], false),
            ([at(0.5, 0.0), at(1.2, 1.0)], true),
            ([at(0.0, 0.0), at(0.0, 1.0)], true),
            // at both ends on the wall, but not along it
            ([at(-0.6, 0.0), at(0.6, 1.0)], false),
            ([at(f64::NAN, 0.0), at(0.0, 1.0)], false),
        ] {
            assert_eq!(rules(&c, ends, t), on, "{ends:?}");
            assert_eq!(
                rules(&c, [ends[1], ends[0]], t),
                on,
                "{ends:?} turned round"
            );
        }
    }

    /// 2^-13 and 2^34.
    const SMALL: f64 = 1.0 / 8192.0;
    const FAR: f64 = 17_179_869_184.0;

    /// A wall turned by 2^-46 with its origin 2^34 down in it passes the origin on the side it
    /// came from, 2^-13 away: read along the old wall's normal it had gone past.
    #[test]
    fn a_wall_with_a_far_origin_is_read_along_its_own_normal() {
        let tilt = Vec3::new(1.0, 1.0 / 70_368_744_177_664.0, 0.0);
        let o = Point3::new(0.0, 0.0, 0.0);
        let old = flat(Point3::new(-0.1, 0.0, 0.0), Vec3::X);
        // Short of the point, and past it: the same two planes by a far origin and by a near one.
        for (x, passed) in [(-SMALL, false), (SMALL, true)] {
            let far = flat(Point3::new(x + 2.0 * SMALL, -FAR, 0.0), tilt);
            let near = flat(Point3::new(x, 0.0, 0.0), tilt);
            for new in [far, near] {
                assert_eq!(swept(o, &[old, new], 0.0), passed, "{new:?}");
            }
            assert!((far.stands(o)[0].mid() + x).abs() < 1e-15);
        }
    }

    /// A wall 9.00005 from the centre of a ring of 10 with a tube of 1 misses the ring's inner
    /// circle. Rounded from an origin 5e12 out it stood 8.9995 away.
    #[test]
    fn a_wall_with_a_far_origin_does_not_cut_the_ring_twice_by_rounding() {
        let ring = |x: f64| {
            let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            Torus::new(
                f,
                Length::from_mm(10.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap()
        };
        let n = Vec3::new(0.6, 0.8, 0.0);
        let far = flat(
            Point3::new(4_398_046_511_104.0, -3_298_534_883_316.751_5, 0.0),
            n,
        );
        let c = ring(-0.002_44);
        let [off, _] = far.stands(c.frame().origin());
        assert!(
            off.lo <= -9.000_047_984_375 && -9.000_047_984_375 <= off.hi,
            "{off:?}"
        );
        let near = flat(c.frame().origin() + n * 9.000_047_984_375, n);
        assert!(!two_ovals(&c, &far, 2e-5) && !two_ovals(&c, &near, 2e-5));
        // The ring 0.1 mm nearer to the wall: cut twice, by either origin.
        let c = ring(0.164_226_666);
        let near = flat(c.frame().origin() + n * 8.900_047_984, n);
        assert!(two_ovals(&c, &far, 2e-5) && two_ovals(&c, &near, 2e-5));
    }

    /// A lid turned by 2^-46 with its origin 2^34 out lies 2^-12 from where its height along the
    /// ring's axis puts it; an origin too far out to decide says no.
    #[test]
    fn a_lid_with_a_far_origin_is_read_along_its_own_normal() {
        let ring = Torus::new(
            Frame::WORLD,
            Length::from_mm(10.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let tilt = Vec3::new(0.0, 1.0 / 70_368_744_177_664.0, 1.0);
        let lid = |z: f64, y: f64| flat(Point3::new(0.0, y, z), tilt);
        assert!(rests(&ring, &lid(1.0 + 2.0 * SMALL, -FAR), 2e-5));
        assert!(rests(&ring, &lid(1.0, 0.0), 2e-5));
        assert!(!rests(&ring, &lid(1.0, -FAR), 2e-5));
        assert!(!rests(&ring, &lid(1.0 + 2.0 * SMALL, 0.0), 2e-5));
        let n = Vec3::new(0.0, 0.6, 0.8);
        let far = flat(Point3::new(0.0, -4e15, 3e15), n);
        assert!(!rests(&ring, &far, 2e-5));
    }

    /// A lid through the top of a ring of 2^31 that leans by 2^-46 stands 3.05e-5 off the circle
    /// where it should rest, on one side out and on the other in: seen from the ring's centre it
    /// is right. The parallel lid rests, on the upper circle and on the lower one.
    #[test]
    fn a_lean_of_the_lid_counts_by_the_rings_radius() {
        let major = 2_147_483_648.0;
        let ring = |major: f64| {
            let (r, t) = (Length::from_mm(major), Length::from_mm(1.0));
            Torus::new(Frame::WORLD, r, t, Sense::Forward).unwrap()
        };
        let lean = 1.0 / 70_368_744_177_664.0;
        for top in [1.0, -1.0] {
            let at = Point3::new(0.0, 0.0, top);
            for y in [lean, -lean] {
                let lid = flat(at, Vec3::new(0.0, y, 1.0));
                let [off, _] = lid.stands(Point3::new(0.0, major, top));
                assert!(off.mig() > 3.0e-5 && off.mag() < 3.1e-5, "{off:?}");
                assert!(!rests(&ring(major), &lid, 2e-5));
                // The same lean across a ring of 10 is nothing.
                assert!(rests(&ring(10.0), &lid, 2e-5));
            }
            for z in [Vec3::Z, -Vec3::Z] {
                assert!(rests(&ring(major), &flat(at, z), 2e-5));
            }
        }
        // Through the ring's centre plane it rests on neither.
        assert!(!rests(
            &ring(10.0),
            &flat(Point3::new(0.0, 0.0, 0.0), Vec3::Z),
            2e-5
        ));
    }

    /// `Frame::from_axes` keeps an X a hair off square to Z, and the ring's points follow it. On
    /// a ring of 2^31 an X that leans by 2^-49 and a lid that leans the other way by 9 * 2^-50
    /// part by 2.1e-5 where the lid should rest. Square, or leaning the same way, they stay
    /// within 2e-5.
    #[test]
    fn a_ring_whose_x_leans_is_read_by_its_own_axes() {
        let unit = 1.0 / 1_125_899_906_842_624.0; // 2^-50
        let (r, t) = (Length::from_mm(2_147_483_648.0), Length::from_mm(1.0));
        let ring = |lean: f64| {
            let x = Vec3::new(1.0, 0.0, lean * unit);
            let f = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), x, Vec3::Z).unwrap();
            Torus::new(f, r, t, Sense::Forward).unwrap()
        };
        let lid = |lean: f64| {
            let n = Vec3::new(lean * unit, 0.0, 1.0);
            let f = Frame::new(Point3::new(0.0, 0.0, 1.0), n, Vec3::Y).unwrap();
            Sheet::of(&Plane::new(f))
        };
        for side in [1.0, -1.0] {
            for (x, z, off, holds) in [
                (2.0, 9.0, 2.098_08e-5, false),
                (0.0, 9.0, 1.716_61e-5, true),
                (2.0, -9.0, 1.335_14e-5, true),
            ] {
                let (ring, lid) = (ring(side * x), lid(side * z));
                // The ring's own points, on opposite sides of the lid.
                let at = |u: f64| lid.stands(ring.point(Point2::new(u, 0.25)))[0].mid();
                assert!((at(0.0).abs() - off).abs() < 1e-9, "{}", at(0.0));
                assert!((at(0.0) + at(0.5)).abs() < 1e-9);
                assert_eq!(rests(&ring, &lid, 2e-5), holds, "{side} {x} {z}");
            }
        }
    }

    /// The reach of the ring along a wall leaning over it takes the ring's own X too. On a ring
    /// of 2^40 along a normal (2^-10, 0, -1) it is 2^30 with a square frame, and 2^-9 less with
    /// an X that leans by 2^-49: a wall 1e-3 inside the first misses the inner circle.
    #[test]
    fn a_ring_whose_x_leans_reaches_no_further_than_its_points() {
        let two_ovals_at = |lean: f64, inside: f64| {
            let x = Vec3::new(1.0, 0.0, lean / 562_949_953_421_312.0);
            let f = Frame::from_axes(Point3::new(0.0, 0.0, 0.0), x, Vec3::Z).unwrap();
            let (r, t) = (1_099_511_627_776.0, 1.0);
            let (r, t) = (Length::from_mm(r), Length::from_mm(t));
            let ring = Torus::new(f, r, t, Sense::Forward).unwrap();
            let at = (1_073_741_824.0 - 1.0 - inside) * 1024.0;
            let n = Vec3::new(1.0 / 1024.0, 0.0, -1.0);
            two_ovals(&ring, &flat(Point3::new(at, 0.0, 0.0), n), 2e-5)
        };
        assert!(two_ovals_at(0.0, 1e-3));
        assert!(two_ovals_at(-1.0, 1e-3));
        assert!(!two_ovals_at(1.0, 1e-3));
        assert!(two_ovals_at(1.0, 1e-2));
    }

    /// The side of a point of the ring is the sine of its angle from the wall's normal, times
    /// its distance from the axis, a leaning wall and a leaning X alike.
    #[test]
    fn the_side_of_a_point_is_its_sine_from_the_walls_normal() {
        let x = Vec3::new(1.0, 0.0, 1.0 / 562_949_953_421_312.0);
        let o = Point3::new(3.0, -2.0, 5.0);
        let f = Frame::from_axes(o, x, Vec3::Z).unwrap();
        let (r, t) = (Length::from_mm(10.0), Length::from_mm(1.0));
        let ring = Torus::new(f, r, t, Sense::Forward).unwrap();
        let wall = flat(o, Vec3::new(0.6, 0.0, 0.8));
        for (u, side) in [(0.0, 0.0), (0.25, 10.0), (0.5, 0.0), (0.75, -10.0)] {
            let s = beside(ring.point(Point2::new(u, 0.25)), &ring, &wall);
            assert!(
                (s.mid() - side).abs() < 1e-12 && s.hi - s.lo < 1e-12,
                "{u}: {s:?}"
            );
        }
    }

    /// 2^-50, and 2^-49, all that `Frame::from_axes` allows of X . Z.
    const UNIT: f64 = 1.0 / 1_125_899_906_842_624.0;
    const LEAN: f64 = 2.0 * UNIT;

    fn ring(major: f64) -> Torus {
        let (r, t) = (Length::from_mm(major), Length::from_mm(1.0));
        Torus::new(Frame::WORLD, r, t, Sense::Forward).unwrap()
    }

    /// The points of a lid follow its X and Y. On a ring of 2^31 a lid whose Z leans by 9 * 2^-50
    /// and whose X by 11 * 2^-50 lies 2.098e-5 off the circle where its Z alone says 1.717e-5.
    /// With X square to Z it is that by both.
    #[test]
    fn a_lid_whose_x_leans_is_read_by_its_points_too() {
        let ring = ring(2_147_483_648.0);
        for side in [1.0, -1.0] {
            for (x, off, holds) in [(11.0, 2.098_083e-5, false), (9.0, 1.716_614e-5, true)] {
                let f = Frame::from_axes(
                    Point3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, -side * x * UNIT),
                    Vec3::new(side * 9.0 * UNIT, 0.0, 1.0),
                )
                .unwrap();
                let plane = Plane::new(f);
                let lid = Sheet::of(&plane);
                let at = Point3::new(ring.major().mm(), 0.0, 1.0);
                // The plane's own point over there.
                let under = plane.point(Point2::new(at.x, 0.0));
                assert!(((under.z - at.z).abs() - off).abs() < 1e-9, "{under:?}");
                let [by_z, by_points] = lid.stands(at).map(Ivl::mag);
                assert!((by_z - 1.716_614e-5).abs() < 1e-10, "{by_z}");
                assert!((by_points - off).abs() < 1e-10, "{by_points}");
                assert_eq!(rests(&ring, &lid, 2e-5), holds, "{side} {x}");
                assert_eq!(rests(&ring, &lid.turned(), 2e-5), holds);
            }
        }
    }

    /// A wall whose origin lies 2^34 down in it and whose X leans by 2^-49 stands 3.05e-5 to one
    /// side of where its Z puts it. It passed a point only if it did by both.
    #[test]
    fn a_wall_whose_x_leans_passes_a_point_by_both_readings() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let old = flat(Point3::new(-0.1, 0.0, 0.0), Vec3::X);
        for (lean, by, passed) in [
            (LEAN, 1e-5, true),
            (-LEAN, 1e-5, false),
            (0.0, 1e-5, true),
            (-LEAN, 1e-4, true),
            (LEAN, -1e-5, false),
            (0.0, -1e-5, false),
        ] {
            let new = given(
                Point3::new(by, -FAR, 0.0),
                Vec3::new(lean, 1.0, 0.0),
                Vec3::X,
            );
            assert_eq!(swept(o, &[old, new], 0.0), passed, "{lean} {by}");
        }
    }

    /// The same wall 1e-5 inside the reach of a ring of 10 misses it by its points if it leans
    /// away, and cuts it twice if it is square, leans the other way or lies further in.
    #[test]
    fn a_wall_whose_x_leans_cuts_a_ring_twice_by_both_readings() {
        let ring = ring(10.0);
        let wall = |lean: f64, inside: f64| {
            let at = Point3::new(9.0 - 2e-5 - inside, -FAR, 0.0);
            given(at, Vec3::new(lean, 1.0, 0.0), Vec3::X)
        };
        assert!(two_ovals(&ring, &wall(0.0, 1e-5), 2e-5));
        assert!(two_ovals(&ring, &wall(-LEAN, 1e-5), 2e-5));
        assert!(!two_ovals(&ring, &wall(LEAN, 1e-5), 2e-5));
        assert!(two_ovals(&ring, &wall(LEAN, 1e-4), 2e-5));
    }

    /// On a ring of 2^40 the plane between the ovals turns with the wall's X by 2^-9 mm: the side
    /// of a point holds both readings, and so does the way an arc runs along the wall.
    #[test]
    fn the_side_of_a_point_holds_both_readings_of_the_wall() {
        let major = 1_099_511_627_776.0;
        let ring = ring(major);
        let x = Point3::new(major, 0.0, 1.0);
        let turn: f64 = 1.0 / 512.0;
        for lean in [LEAN, -LEAN] {
            let wall = given(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(lean, 1.0, 0.0),
                Vec3::X,
            );
            let s = beside(x, &ring, &wall);
            let by_points = turn.copysign(lean);
            let (lo, hi) = (by_points.min(0.0), by_points.max(0.0));
            assert!(
                (s.lo - lo).abs() < 1e-9 && (s.hi - hi).abs() < 1e-9,
                "{s:?}"
            );
            let way = Way {
                dir: Vec3::Y,
                read: wall.normals.map(|n| Vec3::Z.map(Ivl::from).cross(n)),
            };
            let run = way.run(Point3::new(0.0, 0.0, 1.0), x);
            assert!(
                (run.lo - lo).abs() < 1e-9 && (run.hi - hi).abs() < 1e-9,
                "{run:?}"
            );
        }
    }

    /// Review 1329Y's control of the dispatch: a ring of 10 and 1, a lid at its top and a cone
    /// about X; the wall goes from 8.999 past the ring's inner circle, so it does not cut the ring
    /// in two ovals. The edge between the wall and the ring, 5.07e-4 long, turns round by its
    /// chord. The place is the ring's, nothing is proved, and no other rule is asked. With the
    /// cone turned a right angle away it is another corner, and the chord rule is.
    #[test]
    fn a_ring_not_proved_takes_its_edge_from_the_chord_rule() {
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        let [x, now, a] = [8.999_f64, 9.00001, 8.9995];
        // The cone meets the lid at x = a on the ring's top circle.
        let radius = |x: f64| (101.0 - a * a).sqrt() - 3.0 * (x - a);
        // The arc's end on the cone: the ring's `rho = 10 + s`, `z = cos t` there.
        let s = (radius(x) * radius(x) + x * x - 101.0) / 20.0;
        let [y0, y1] = [10.0, 10.0 + s].map(|rho| (rho * rho - x * x).sqrt());
        assert!((y1 - y0 - 5.07e-4).abs() < 1e-7);
        // A block with an edge along the arc's chord and faces in the four places.
        let at = Frame::new(Point3::new(0.0, y0, 0.0), Vec3::Y, Vec3::X).unwrap();
        let sides = [mm(x), mm(1.0), mm(y1 - y0)];
        let body = scx_make::block(&at, sides, &mut scx_brep::op::PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        // The face whose corners stand farthest along `n`.
        let face = |n: Vec3| {
            let far = |f: &scx_brep::Face<'_>| {
                let along = f.uses().map(|u| u.edge().start().point().to_vec().dot(n));
                along.fold(f64::INFINITY, f64::min)
            };
            let faces = body.faces();
            let last = faces.max_by(|f, g| far(f).total_cmp(&far(g)));
            last.unwrap().id()
        };
        let [wall, round, lid, bevel] = [Vec3::X, Vec3::Z, -Vec3::Y, Vec3::Y].map(face);
        let edge = body.edges().find(|e| {
            let on: BTreeSet<_> = e.fins().map(|u| u.face).collect();
            on == BTreeSet::from([wall, round])
        });
        let edge = edge.unwrap();
        let ring = Torus::new(Frame::WORLD, mm(10.0), mm(1.0), Sense::Forward).unwrap();
        let top = Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap();
        let top = Plane::new(top);
        let cone = |axis: Vec3, up: Vec3| {
            let f = Frame::new(Point3::new(a, 0.0, 0.0), axis, up).unwrap();
            let half = scx_num::fmath::atan2(3.0, 1.0);
            Surface::Cone(Cone::new(f, mm(radius(a)), half, Sense::Forward).unwrap())
        };
        // The new wall is `x = now + turn (1 - z)`. However far it turns the ring is the same.
        let rows = [
            (-Vec3::X, 0.0, true),
            (-Vec3::X, 0.1, true),
            (-Vec3::X, 0.101, true),
            (Vec3::Y, 0.0, false),
        ];
        for (axis, turn, rings) in rows {
            let to = Vec3::new(1.0, 0.0, turn);
            let moved = Frame::new(Point3::new(now, 0.0, 1.0), to, Vec3::Y).unwrap();
            let new = BTreeMap::from([(wall, Surface::Plane(Plane::new(moved)))]);
            let (mut budget, stop) = (
                scx_num::budget::Budget::unlimited(),
                scx_num::budget::Stop::new(),
            );
            let mut work = super::super::reach_extent_tests::beside_open(
                &body,
                new,
                bevel,
                &mut budget,
                &stop,
            );
            work.wide = BTreeMap::from([
                (round, Surface::Torus(ring)),
                (bevel, cone(axis, Vec3::Z)),
                (lid, Surface::Plane(top)),
            ]);
            let ends = around(&body, edge.id(), edge.ends(), [wall, round]).unwrap();
            let sides = ends.unwrap().sides;
            assert_eq!(BTreeSet::from(sides), BTreeSet::from([lid, bevel]));
            assert_eq!(work.at_ring([wall, round], sides).is_some(), rings);
            assert!(work.round_stop([wall, round], sides).is_none());
            // The ends change places, and a little more.
            let [p, q] = [edge.start().point(), edge.end().point()];
            let on = (q - p) * 0.02;
            let mut places =
                BTreeMap::from([(edge.start().id(), q + on), (edge.end().id(), p - on)]);
            let changed = BTreeSet::from([edge.id()]);
            let corners = work.work_box(&BTreeSet::new()).unwrap();
            let before = work.calls;
            let found = (&BTreeMap::new(), Some(&corners));
            let out = work.reshape(&changed, &changed, &mut places, &BTreeSet::new(), found);
            let asked = work.calls > before;
            assert_eq!(asked, !rings, "turn {turn}");
            // The edge the proof left is the one a winding loop is refused by.
            let left = out.is_ok_and(|r| r.unproved.contains(&edge.id()));
            assert_eq!(left, rings);
        }
    }

    /// The prism over an L, its inner corner at (1, 1): of all its corners only the two of the
    /// caps there go in, whichever edge of the two is asked. With a cap's ring given first the
    /// caps have the edges forward, with the walls' first reversed, so an edge comes to the
    /// corner and leaves it in either sense.
    #[test]
    fn a_face_goes_in_by_either_sense_at_either_end() {
        let outline = [[0., 0.], [2., 0.], [2., 1.], [1., 1.], [1., 2.], [0., 2.]];
        let points: Vec<Point3> = [0., 1.]
            .iter()
            .flat_map(|&z| outline.map(|[x, y]| Point3::new(x, y, z)))
            .collect();
        let caps = vec![(0..6).rev().collect::<Vec<_>>(), (6..12).collect()];
        let walls = (0..6).map(|i| {
            let j = (i + 1) % 6;
            vec![i, j, j + 6, i + 6]
        });
        let walls: Vec<Vec<usize>> = walls.collect();
        let mut seen = BTreeSet::new();
        for rings in [
            [caps.clone(), walls.clone()].concat(),
            [walls, caps].concat(),
        ] {
            let doc = scx_brep::Document::default();
            let mut set = scx_brep::op::PlainCx::new();
            let made = scx_make::polyhedron(&points, &rings, &mut set.cx(&doc)).unwrap();
            let body = made.body;
            let mut inner = 0;
            for edge in body.edges() {
                for fin in edge.fins() {
                    let (_, up) = plane(body.face(fin.face).unwrap().surface()).unwrap();
                    for far in [edge.start(), edge.end()] {
                        let mut others = far.edges().filter(|x| {
                            x.id() != edge.id() && x.fins().any(|u| u.face == fin.face)
                        });
                        let rail = others.next().unwrap().id();
                        assert!(others.next().is_none());
                        let at = far.point();
                        let want = up.z.abs() > 0.5 && (at.x, at.y) == (1., 1.);
                        assert_eq!(goes_in(&body, edge.id(), fin, rail, far), want, "{at:?}");
                        if want {
                            inner += 1;
                            let forward = fin.sense == Sense::Forward;
                            seen.insert((forward, far.id() == edge.end().id()));
                        }
                    }
                }
            }
            assert_eq!(inner, 4);
        }
        assert_eq!(seen.len(), 4, "{seen:?}");
    }

    /// A winding loop is refused by its own edge, whichever loop's edge was left first; by none
    /// where the edge left is another loop's, or two of its own were (review 1333D).
    #[test]
    fn a_winding_loop_is_named_by_its_own_edge() {
        use scx_planar::{Region, Segment};
        let doc = scx_brep::Document::default();
        let square = |lo: f64, hi: f64, turned: bool| {
            let mut at = [[lo, lo], [hi, lo], [hi, hi], [lo, hi]].map(|[x, y]| Point2::new(x, y));
            if turned {
                at.reverse();
            }
            (0..4)
                .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
                .collect::<Vec<_>>()
        };
        let holes = vec![square(2.0, 4.0, true), square(6.0, 8.0, true)];
        let region = Region::new(square(0.0, 10.0, false), holes, doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let mut cx = scx_brep::op::PlainCx::new();
        let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx.cx(&doc));
        let body = body.unwrap().body;
        let cap = body.faces().find(|f| f.loops().count() == 3).unwrap();
        let loops: Vec<Vec<EdgeId>> = cap
            .loops()
            .map(|l| l.uses().map(|u| u.edge().id()).collect())
            .collect();
        let draft = body.edit();
        let named = |unproved: Vec<EdgeId>, lp: usize| {
            let left = Reshape {
                unproved,
                ..Reshape::default()
            };
            left.passed(draft.face(cap.id()).unwrap(), lp)
        };
        let [outer, one, two] = [0, 1, 2].map(|i| loops[i][1]);
        for left in [vec![one, two], vec![two, one]] {
            assert_eq!(named(left.clone(), 1), Some(one));
            assert_eq!(named(left.clone(), 2), Some(two));
            assert_eq!(named(left, 0), None);
        }
        assert_eq!(named(vec![outer], 1), None);
        assert_eq!(named(vec![loops[1][0], one], 1), None);
        assert_eq!(named(vec![one], 3), None);
    }
}
