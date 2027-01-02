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
//! - **Closed** (the ends within the resolution, or up to twice that at a corner that stood
//!   still, where the face beside the edge is thinner than the resolution,
//!   [`Work::beside_a_rim`]): the edge is squeezed out, its two vertices one, as the pin squeezes an edge whose vertices met (`squeeze_closed_edge`,
//!   for a straight edge, `squeezes_to_its_vertex`).
//!   A fixed hyperbolic ridge can also shrink back to a bevel stop on a round wall.
//! - **Crossed** (by more than the resolution): the edge flips. Its faces, `wall` and `across`,
//!   part, and the two faces at its ends (`sides`, one more at each end, which joins exactly
//!   three edges) meet instead, along their planes' line from where it meets the wall's plane
//!   (`p`) to where it meets the other's (`q`). The end vertices become `p` (with the wall's
//!   edges) and `q` (with the other face's). No end is shared by two flips, as in the pin, but where
//!   one is made on what another leaves ([`super::onward`]);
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
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::{Expansion, difference3, dot3, vec3};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::tol::least_apart_along;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::Implicit;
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
pub(super) struct Around {
    /// At each end, the edge on `wall` and the edge on `across`.
    pub(super) wall_edges: [EdgeId; 2],
    pub(super) across_edges: [EdgeId; 2],
    /// The one more face at each end.
    pub(super) sides: [FaceId; 2],
}

/// What the new ends of the changed edges reshape.
#[derive(Default)]
pub(super) struct Reshape {
    /// Edges squeezed out, in order: the edge, the vertex kept and the vertex merged into it,
    /// each as the squeezes before it left them (the same vertex twice where they already
    /// merged its ends).
    pub(super) squeezed: Vec<(EdgeId, VertexId, VertexId)>,
    /// Each at corners of its own but for those of [`Self::in_order`], which come last.
    pub(super) flips: Vec<Flip>,
    /// The edges of the flips that are made one on what another leaves, in the order of `flips`
    /// ([`super::onward`]), and those of `after`. An edge stands until its own turn: an earlier
    /// flip is placed beside it.
    pub(super) in_order: BTreeSet<EdgeId>,
    /// Edges squeezed out once the flips are made, each as in `squeezed`.
    after: Vec<(EdgeId, VertexId, VertexId)>,
    /// Edges at a ring's end whose new ends stand the other way round by the chord, not proved
    /// to flip ([`Work::at_ring`]). They are built as they were, and are what a loop that no
    /// longer winds is refused by ([`Self::passed`]).
    unproved: Vec<EdgeId>,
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
            .chain(self.after.iter().map(|s| s.0))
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
        let squeezed = |by: &[(EdgeId, VertexId, VertexId)], mut out: [VertexId; 2]| {
            for &(_, keep, gone) in by {
                for v in &mut out {
                    if *v == gone {
                        *v = keep;
                    }
                }
            }
            out
        };
        let mut out = squeezed(&self.squeezed, ends);
        for f in &self.flips {
            out = f.leaves(e, out);
        }
        squeezed(&self.after, out)
    }
}

impl Flip {
    /// The ends edge `e` has once this edge has flipped, its old ones `ends`.
    pub(super) fn leaves(&self, e: EdgeId, ends: [VertexId; 2]) -> [VertexId; 2] {
        let mut out = ends;
        // The wall's edge at the second end now ends at the first (`p`); the other face's
        // edge at the first end, at the second (`q`).
        for (edge, from, to) in [
            (self.wall_edges[1], self.ends[1], self.ends[0]),
            (self.across_edges[0], self.ends[0], self.ends[1]),
        ] {
            if e == edge {
                for v in &mut out {
                    if *v == from {
                        *v = to;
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
pub(super) fn corner(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    own: [FaceId; 2],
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
    let mut pairs = Vec::with_capacity(2);
    for &x in &unique {
        let fins = body.edge(x).ok_or_else(|| absent(x.into()))?.fins();
        let fins: Vec<FaceId> = fins.map(|f| f.face).collect();
        let Ok(faces) = <[FaceId; 2]>::try_from(fins) else {
            return Ok(None);
        };
        pairs.push((x, faces));
    }
    Ok(<[_; 2]>::try_from(pairs)
        .ok()
        .and_then(|pairs| third(pairs, own)))
}

/// The third face at a corner of an edge between `[w, a]` and the two other edges there, each with its faces: the
/// face, then the edge on `w` and the edge on `a`.
pub(super) fn third(
    others: [(EdgeId, [FaceId; 2]); 2],
    [w, a]: [FaceId; 2],
) -> Option<(FaceId, EdgeId, EdgeId)> {
    let mut side = None;
    let (mut on_w, mut on_a) = (None, None);
    for (x, [f, g]) in others {
        let (here, other) = if f == w || f == a { (f, g) } else { (g, f) };
        if other == w || other == a || (here != w && here != a) {
            return None;
        }
        if side.is_some_and(|s| s != other) {
            return None;
        }
        side = Some(other);
        if here == w {
            on_w = Some(x);
        } else {
            on_a = Some(x);
        }
    }
    Some((side?, on_w?, on_a?))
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

    /// The plane of the face `f`, or the one its net lies by over its whole domain, and how far the net leaves it
    /// at most; `None` for any other surface. A unit for each point of the net.
    ///
    /// # Errors
    ///
    /// The stop, or the budget spent; a face the body lacks.
    pub(super) fn flat_side(&mut self, f: FaceId) -> Result<Option<(PlaneAt, f64)>, LocalError> {
        let s = self.surface_of(f)?.clone();
        self.by_a_plane(&s)
    }

    /// [`Self::flat_side`] of the surface `s`.
    ///
    /// # Errors
    ///
    /// The stop, or the budget spent.
    pub(super) fn by_a_plane(&mut self, s: &Surface) -> Result<Option<(PlaneAt, f64)>, LocalError> {
        let Surface::Nurbs(net) = s else {
            return Ok(plane(s).map(|p| (p, 0.0)));
        };
        for _ in 0..net.points().points().len() {
            crate::seams::turn(self.budget, self.stop)?;
        }
        let flat = Implicit::planar(s, &net.domain()).and_then(|i| i.plane());
        Ok(flat.map(|(at, n, off)| ((at, n), off)))
    }

    /// [`beside_a_rim`] of the short edge `e` between `sides`, on the new surfaces.
    fn thins_to(
        &mut self,
        e: EdgeId,
        sides: [FaceId; 2],
        moved: (VertexId, Point3),
        still: VertexId,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<bool, LocalError> {
        let (body, wide, new) = (self.body, &self.wide, &self.new);
        let surface = |f: FaceId| {
            let own = || body.face(f).map(scx_brep::Face::surface);
            let s = wide.get(&f).or_else(|| new.get(&f)).or_else(own);
            Ok(plane(s.ok_or_else(|| absent(f.into()))?))
        };
        let short = (e, sides);
        beside_a_rim(
            body,
            surface,
            short,
            moved,
            (still, vertices),
            self.budget,
            self.stop,
        )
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
            if length <= zone {
                continue;
            }
            // An edge longer than the resolution stays one, whatever it runs beside (D190): at the
            // section tolerance, twice that, the short end of a bevel beside another went into one corner
            // (PF11477). `apart` is the distance between its corners, along an arc its chord: it bounds
            // no other face's distance.
            let apart = p0.distance(p1);
            let mut closed = apart <= zone;
            let crossed = (p1 - p0).dot(run) / length < -zone;
            if !closed && !crossed && apart > self.tol {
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
            if !closed && !crossed {
                let Some(still) = &far else { continue };
                let moved = if still.id() == v0 { (v1, p1) } else { (v0, p0) };
                if !self.thins_to(e, [w, a], moved, still.id(), vertices)? {
                    continue;
                }
                closed = true;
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
                if closed {
                    out.squeezed.push((e, v0, v1));
                } else {
                    flips.push(flip);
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
                if closed {
                    out.squeezed.push((e, v0, v1));
                } else if let Some(bounds) = corners {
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
            // Ends that passed each other on an edge its two faces keep: nothing parts there. Where they
            // just meet, the four faces round the edge meet in one corner.
            // On a curve with a period the run between such ends is the long way round: not asked there.
            let turned = changed.contains(&e)
                && (curves.get(&e).and_then(NewCurve::picks))
                    .is_some_and(super::kept::Picks::all_open)
                && self.turned_over(e, [w, a], [v0, v1])?;
            if closed {
                if flat || turned {
                    out.squeezed.push((e, v0, v1));
                }
                continue;
            }
            if turned {
                continue;
            }
            let Some(around) = around else {
                continue;
            };
            let planes =
                [w, a, around.sides[0], around.sides[1]].map(|f| self.surface_of(f).map(plane));
            let [pw, pa, s0, s1] = planes;
            let (pw, pa, s0, s1) = (pw?, pa?, s0?, s1?);
            // Ends that passed each other by a hair, and what the crossing leaves beside the corner that stood
            // still is thinner than the resolution: that corner is where all four meet. Past the section tolerance
            // it would stand too far off the line of the wall and the face that passed it.
            let hair = apart <= self.tol;
            if hair
                && pw.is_some()
                && pa.is_some()
                && let Some(v) = far
                && let Some((s0, off0)) = self.flat_side(around.sides[0])?
                && let Some((s1, off1)) = self.flat_side(around.sides[1])?
                && thinner_than_res(v.point(), [s0, s1], [off0, off1], [p0, p1], self.res)
            {
                out.squeezed.push((e, v0, v1));
                continue;
            }
            if let (Some(pw), Some(pa), Some(s0), Some(s1)) = (pw, pa, s0, s1) {
                let flip = self.flip(e, [v0, v1], &around, [pw, pa, s0, s1], [p0, p1]);
                let lip = |f: &Flip| far.is_some_and(|v| leaves_a_lip(body, f, [first, second], v));
                let Some(flip) = flip.filter(|f| !lip(f)) else {
                    continue;
                };
                // Ends that passed each other by a hair, and no edge between the other two faces either:
                // all four meet in one place.
                if hair && flip.p.distance(flip.q) <= zone {
                    out.squeezed.push((e, v0, v1));
                } else {
                    flips.push(flip);
                }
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
        let (mut flips, aside): (Vec<Flip>, Vec<Flip>) =
            flips.into_iter().partition(|f| own(&f.edge, f.ends));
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
        // Of two that share an end the later one may be none ([`super::in_turn`]).
        self.in_turn(vertices, &mut flips)?;
        // And where one leaves an edge beside it running backwards, that one goes too ([`super::onward`]).
        let followed = if flips.is_empty() {
            super::onward::Followed::default()
        } else {
            super::joints::turn(fixed.len() + 3 * out.squeezed.len(), self.budget, self.stop)?;
            let squeezed = out.squeezed.iter().flat_map(|s| [s.1, s.2]);
            let settled = super::onward::Settled {
                corners: fixed.iter().copied().chain(squeezed).collect(),
                gone: out.squeezed.iter().map(|s| s.0).collect(),
            };
            self.onward(vertices, changed, settled, (&mut flips, &aside))?
        };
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
        let after = followed.squeezed.iter().map(|s| s.0);
        out.in_order = followed.flips.iter().map(|f| f.edge).chain(after).collect();
        flips.extend(followed.flips);
        out.after = followed.squeezed;
        self.came_back(vertices, &flips)?;
        // Of those made in order the last one at a corner says where it is.
        for f in &flips {
            vertices.insert(f.ends[0], f.p);
            vertices.insert(f.ends[1], f.q);
        }
        for &(_, keep, gone) in &out.after {
            let still = body
                .vertex(keep)
                .ok_or_else(|| absent(keep.into()))?
                .point();
            let at = *vertices.entry(keep).or_insert(still);
            vertices.insert(gone, at);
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
    /// its ends), or `None` where the line of the ends' planes does not meet both of its own
    /// ([`corner_near`]).
    pub(super) fn flip(
        &self,
        e: EdgeId,
        ends: [VertexId; 2],
        around: &Around,
        [w, a, s0, s1]: [(Point3, Vec3); 4],
        at_ends: [Point3; 2],
    ) -> Option<Flip> {
        let line = self.planes_line(s0, s1, at_ends)?;
        // As far as the four edges round `e` run from its new ends: the flip trims or lengthens those.
        let round = around.wall_edges.iter().chain(&around.across_edges);
        let reach = round
            .filter_map(|&x| self.body.edge(x))
            .flat_map(|x| [x.start().point(), x.end().point()])
            .flat_map(|x| at_ends.map(|at| at.distance(x)))
            .fold(0.0_f64, f64::max);
        let corner = |plane| corner_near(line, plane, (at_ends, reach), self.tol);
        Some(Flip {
            edge: e,
            ends,
            wall_edges: around.wall_edges,
            across_edges: around.across_edges,
            sides: around.sides,
            p: corner(w)?,
            q: corner(a)?,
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
            curve: Some((curve, run, taken.map(|t| *t))),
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
pub(super) fn leaves_a_lip(
    body: &Brep,
    flip: &Flip,
    fins: [Fin; 2],
    far: scx_brep::Vertex<'_>,
) -> bool {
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

/// Where `line` meets `plane` as a flip's corner. A line that runs along the plane but for rounding (two
/// parallels turned in space) meets it 1e15 away: no corner, as where the two are parallel to the last bit. So
/// where it leaves the plane by no more than `tol` over `reach`, how far the edges round the flip run from its
/// new ends `at_ends`, the corner is one only within that of an end. Where on the plane its given point lies, and
/// which end comes first, is no part of it.
fn corner_near(
    line: (Point3, Vec3),
    plane: (Point3, Vec3),
    (at_ends, reach): ([Point3; 2], f64),
    tol: f64,
) -> Option<Point3> {
    let p = meet(line, plane, tol)?;
    let (along, across) = (line.1, plane.1);
    let leaves = dot3(&vec3(along), &vec3(across)).quotient(&Expansion::of(1.0));
    let runs_along = leaves.abs() * reach <= tol * along.length() * across.length();
    (!runs_along || at_ends.iter().any(|at| p.distance(*at) <= reach)).then_some(p)
}

/// Whether the moved corner `v` of the short edge `e`, now at `p`, is within the resolution of an
/// edge that runs past it from `still`, the corner that stood still, along one of the two flat
/// faces `sides` of `e`. The face is thinner than the resolution there and goes (D190), so its
/// two edges end in the still corner, though `e` itself is longer. Only where that corner is
/// within the resolution of every plane that meets at `v`. `vertices` are the new places and `flat` a
/// face's new plane. A unit for each face at `v` and each edge at `still`.
///
/// # Errors
///
/// The stop, or the budget spent; an entity the body lacks.
fn beside_a_rim(
    body: &Brep,
    flat: impl Fn(FaceId) -> Result<Option<(Point3, Vec3)>, LocalError>,
    (e, sides): (EdgeId, [FaceId; 2]),
    (v, p): (VertexId, Point3),
    (still, vertices): (VertexId, &BTreeMap<VertexId, Point3>),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let res = body.resolution();
    let zone = res.zone().mm();
    let vertex = |v: VertexId| body.vertex(v).ok_or_else(|| absent(v.into()));
    let (moved, still) = (vertex(v)?, vertex(still)?);
    let from = still.point();
    for f in moved.edges().flat_map(|x| x.fins().map(|f| f.face)) {
        crate::seams::turn(budget, stop)?;
        let Some((at, n)) = flat(f)? else {
            return Ok(false);
        };
        if (from - at).dot(n).abs() > zone {
            return Ok(false);
        }
    }
    for x in still.edges() {
        crate::seams::turn(budget, stop)?;
        let mut fins = x.fins().map(|f| f.face);
        let (Some(f), Some(g), None) = (fins.next(), fins.next(), fins.next()) else {
            continue;
        };
        if x.id() == e || !sides.contains(&f) && !sides.contains(&g) {
            continue;
        }
        let (Some((_, n)), Some((_, m))) = (flat(f)?, flat(g)?) else {
            continue;
        };
        let end = if x.start().id() == still.id() {
            x.end()
        } else {
            x.start()
        };
        let end = vertices
            .get(&end.id())
            .copied()
            .unwrap_or_else(|| end.point());
        if thin_beside([from, p, end], [n, m], res) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `p` is less than the resolution off the line on which the planes of the normals `n` and `m` meet, from
/// `from` toward `end`, and `end` lies further on. The nearer the two planes are to parallel, the less their
/// normals' roundings tell of the line's direction: what it may turn by ([`TURNS`]) is taken off both answers.
fn thin_beside([from, p, end]: [Point3; 3], [n, m]: [Vec3; 2], res: Resolution) -> bool {
    let across = n.cross(m);
    let Some(rim) = across.normalized() else {
        return false;
    };
    let rim = rim.as_vec();
    let turns = TURNS * n.length() * m.length() / across.length();
    let (to, run) = (p - from, end - from);
    let size = [
        p.x.abs().max(from.x.abs()),
        p.y.abs().max(from.y.abs()),
        p.z.abs().max(from.z.abs()),
    ];
    let on = to.dot(rim);
    let past = run.dot(rim) * on.signum() - on.abs();
    let off = to - rim * on;
    // What stands exactly the resolution off stays.
    let least = if off == Vec3::ZERO {
        Some(res.zone())
    } else {
        least_apart_along(res, off, size)
    };
    least.is_some_and(|d| off.length() + turns * to.length() < d.mm())
        && past - turns * (run.length() + to.length()) > res.zone().mm()
}

/// A plane as a point of it and a normal, of any length.
type PlaneAt = (Point3, Vec3);

/// Whether `at` is less than the resolution off the line on which the two planes meet: the strip between them
/// that ends in `at` is then thinner than the resolution and goes (D190); one exactly that wide stays, and so does
/// one a rounding of the coordinates under it (`ends`, the places of the edge that the strip is read at).
///
/// The planes are read as they are stored and the distance is held against the limit squared, by exact products: a
/// plane given by another of its points, however far off, by the opposite normal or as the other of the two has
/// the same answer (PF11477). Surfaces that lie up to `off` from their planes move the line by both together over
/// the sine between them at most: that comes off the limit, every step of it rounded towards the smaller limit.
fn thinner_than_res(
    at: Point3,
    planes: [PlaneAt; 2],
    off: [f64; 2],
    ends: [Point3; 2],
    res: Resolution,
) -> bool {
    let [(o, n), (q, m)] = planes;
    let finite = [at, o, q].iter().all(|p| p.is_finite()) && n.is_finite() && m.is_finite();
    if !finite {
        return false;
    }
    let (n, m) = (vec3(n), vec3(m));
    let (x, y) = (dot3(&difference3(o, at), &n), dot3(&difference3(q, at), &m));
    let (nn, nm, mm) = (dot3(&n, &n), dot3(&n, &m), dot3(&m, &m));
    // The square of the sine between the two normals, times those of their lengths.
    let sine = nn.mul(&mm).sub(&nm.mul(&nm));
    if sine.sign() <= 0 {
        return false;
    }
    let leans = (sine.enclosure() / nn.mul(&mm).enclosure()).sqrt();
    if leans.lo <= TURNS {
        return false;
    }
    // The step from `at` to the line, square to it: `(a n + b m) / sine` meets both planes.
    let (a, b) = (mm.mul(&x).sub(&nm.mul(&y)), nn.mul(&y).sub(&nm.mul(&x)));
    // Its length times `sine`, squared, is `(a x + b y) sine`.
    let far = a.mul(&x).add(&b.mul(&y));
    let flat = off == [0.0; 2];
    if far.sign() == 0 && flat {
        return true;
    }
    let step = |n: &Expansion, m: &Expansion| nearest_ratio(&a.mul(n).add(&b.mul(m)), &sine);
    let ([n0, n1, n2], [m0, m1, m2]) = (&n, &m);
    let (Some(i), Some(j), Some(k)) = (step(n0, m0), step(n1, m1), step(n2, m2)) else {
        return false;
    };
    let [p, q] = ends;
    let most = |of: fn(Point3) -> f64| of(at).abs().max(of(p).abs()).max(of(q).abs());
    let size = [most(|p| p.x), most(|p| p.y), most(|p| p.z)];
    let to = Vec3::new(i, j, k);
    let least = if to == Vec3::ZERO {
        Some(res.zone())
    } else {
        least_apart_along(res, to, size)
    };
    let Some(least) = least.map(Length::mm) else {
        return false;
    };
    let limit = if flat {
        least
    } else {
        let [f, g] = off.map(Ivl::from);
        (Ivl::from(least) - (f + g) / leans).lo
    };
    let most = Expansion::of(limit.max(0.0));
    far.sub(&most.mul(&most).mul(&sine)).sign() < 0
}

/// What the roundings of two stored unit directions may turn the one by against the other.
const TURNS: f64 = 8.0 * f64::EPSILON;

/// Where the line `(point, unit direction)` meets the plane, `None` where it runs along it, by no
/// more than the two directions' roundings tell ([`TURNS`]), or the point found is not on the plane
/// within `tol`.
///
/// Read from the stored doubles exactly and rounded once, to the point's own coordinates: the same
/// plane given by another of its points, however far off, or by the opposite normal has the same
/// point to the last bit (row PF11477).
pub(super) fn meet(line: (Point3, Vec3), plane: (Point3, Vec3), tol: f64) -> Option<Point3> {
    let ((o, d), (q, n)) = (line, plane);
    if !(o.is_finite() && d.is_finite() && q.is_finite() && n.is_finite()) {
        return None;
    }
    let (along, normal) = (vec3(d), vec3(n));
    let across = dot3(&along, &normal);
    let leaves = across.quotient(&Expansion::of(1.0)).abs();
    if across.sign() == 0 || leaves <= TURNS * d.length() * n.length() {
        return None;
    }
    let run = dot3(&difference3(q, o), &normal);
    let at = |o: f64, d: &Expansion| {
        nearest_ratio(&Expansion::of(o).mul(&across).add(&d.mul(&run)), &across)
    };
    let [x, y, z] = &along;
    let p = Point3::new(at(o.x, x)?, at(o.y, y)?, at(o.z, z)?);
    let off = dot3(&difference3(p, q), &normal);
    let most = Expansion::of(tol * n.length());
    (off.sub(&most).sign() <= 0 && off.add(&most).sign() >= 0).then_some(p)
}

/// The double nearest `a / b`, the even one of two as near, `None` beyond the doubles' range.
/// [`Expansion::quotient`] reads the terms of its two values, and one value has several sums; held
/// against the doubles beside it exactly, the answer is told by the values alone.
fn nearest_ratio(a: &Expansion, b: &Expansion) -> Option<f64> {
    let near = a.quotient(b);
    // `|a - x b|`, as a sum whose sign is known.
    let off = |x: f64| {
        let r = a.sub(&b.mul(&Expansion::of(x)));
        if r.sign() < 0 { r.neg() } else { r }
    };
    let mut best = near.is_finite().then(|| (near, off(near)))?;
    for x in [near.next_down(), near.next_up()] {
        if !x.is_finite() {
            continue;
        }
        let by = off(x);
        let nearer = by.sub(&best.1).sign();
        if nearer < 0 || nearer == 0 && x.to_bits() % 2 == 0 {
            best = (x, by);
        }
    }
    // One zero, whichever side it was read from.
    Some(best.0 + 0.0)
}

/// Writes the reshape into `draft`: each squeezed edge's vertices merged, and each flip's
/// edges rewired and its new edge put into its sides' loops. The gone edges are already
/// removed with their uses, but for those of [`Reshape::in_order`], which go here in their turn.
///
/// The merges are paid for, a unit for each vertex and for each run of a crossing read there, and for the flips in
/// order the loops of the four faces; for an edge squeezed out after them the loops of its two faces and the draft's
/// edges.
pub(super) fn build(
    draft: &mut Draft,
    reshape: &Reshape,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LocalError> {
    let mut merges = Vec::with_capacity(reshape.squeezed.len());
    for &(_, keep, gone) in &reshape.squeezed {
        if keep == gone {
            continue;
        }
        rewire(draft, gone, keep, None)?;
        merges.push((gone, keep));
    }
    crate::merge::pairs(draft, &merges, budget, stop)?;
    // The edges made so far, by the ones they took the place of: a later flip in order names them so.
    let mut made: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for f in &reshape.flips {
        let [v0, v1] = f.ends;
        if reshape.in_order.contains(&f.edge) {
            look_through(draft, f.sides, budget, stop)?;
            take_out(draft, f.edge, budget, stop)?;
        }
        let now = |e: EdgeId| made.get(&e).copied().unwrap_or(e);
        let (wall_edges, across_edges) = (f.wall_edges.map(now), f.across_edges.map(now));
        rewire(draft, v1, v0, Some(wall_edges[1]))?;
        rewire(draft, v0, v1, Some(across_edges[0]))?;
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
        made.insert(f.edge, e);
        for (side, pair) in [
            (f.sides[0], [wall_edges[0], across_edges[0]]),
            (f.sides[1], [wall_edges[1], across_edges[1]]),
        ] {
            let sense = place(draft, side, pair, e, v0)?;
            draft
                .adjacency_mut(e)
                .ok_or_else(|| absent(e.into()))?
                .fins
                .push(Fin::new(side, sense));
        }
    }
    let mut merges = Vec::with_capacity(reshape.after.len());
    for &(e, keep, gone) in &reshape.after {
        take_out(draft, e, budget, stop)?;
        super::joints::turn(draft.edges().count(), budget, stop)?;
        rewire(draft, gone, keep, None)?;
        merges.push((gone, keep));
    }
    crate::merge::pairs(draft, &merges, budget, stop)
}

/// Pays for a look through the loops of `faces`.
fn look_through(
    draft: &Draft,
    faces: impl IntoIterator<Item = FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LocalError> {
    for f in faces {
        let loops = &draft
            .face(f)
            .ok_or_else(|| absent(f.into()))?
            .record()
            .loops;
        super::joints::turn(loops.len(), budget, stop)?;
        super::joints::turn(loops.iter().map(|lp| lp.uses.len()).sum(), budget, stop)?;
    }
    Ok(())
}

/// Edge `e` taken out of the loops of its faces, and out of the draft.
fn take_out(
    draft: &mut Draft,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LocalError> {
    let adjacency = draft.adjacency_mut(e).ok_or_else(|| absent(e.into()))?;
    let faces: Vec<FaceId> = adjacency.fins.iter().map(|f| f.face).collect();
    look_through(draft, faces.iter().copied(), budget, stop)?;
    for f in faces {
        let rec = draft.face_mut(f).ok_or_else(|| absent(f.into()))?;
        for lp in &mut rec.loops {
            lp.uses.retain(|u| u.edge != e);
        }
    }
    draft.remove_edge(e).ok_or_else(|| absent(e.into()))?;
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
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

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

    /// Review 1390E. The line along x meets the plane, 1e-3 off and leaning by 1e-9, at x = 1e6: over the 1 the
    /// edges run that is no corner, wherever on the plane its point is given and whichever end comes first.
    /// Leaning by 1e-3 it meets it at 1, and that is one.
    #[test]
    fn a_flip_s_corner_is_told_by_the_edges_and_not_by_the_plane_s_origin() {
        let line = (Point3::ORIGIN, Vec3::X);
        let ends = [Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)];
        for (lean, want) in [(1e-9, None), (1e-3, Some(1.0)), (0.0, None)] {
            let n = Vec3::new(-lean, 1.0, 0.0).normalized().unwrap().as_vec();
            let along = n.cross(Vec3::Z);
            for (up, out) in [(0.0, 0.0), (1e5, 0.0), (-1e5, 0.0), (0.0, 1e5), (3e4, -7e4)] {
                let at = Point3::new(0.0, 1e-3, 0.0) + Vec3::Z * up + along * out;
                for ends in [ends, [ends[1], ends[0]]] {
                    let n = [n, -n];
                    let got = n.map(|n| corner_near(line, (at, n), (ends, 1.0), 2e-5));
                    for p in got {
                        assert_eq!(p.is_some(), want.is_some(), "{lean} {up} {out}: {p:?}");
                        if let (Some(p), Some(x)) = (p, want) {
                            assert!((p.x + x).abs() < 1e-6, "{p:?}");
                        }
                    }
                }
            }
        }
    }

    /// Review 1392E. `(k, 1, 1)`'s two equal parts keep the plane the same to the last bit where its point goes by
    /// `(0, h, -h)`, and the line along x meets it at `x`. The verdict and the corner are the same for each `h`,
    /// either normal and either order of the ends.
    #[test]
    fn a_plane_moved_within_itself_has_the_same_corner() {
        let ends = [Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)];
        for (k, x, want) in [
            (1e-9, 2.999, true),
            (1e-9, 3.001, false),
            (1e-9, 0.25, true),
            (scx_num::fmath::powi(2.0, -48), 100.0, false),
            (scx_num::fmath::powi(2.0, -48), 0.25, true),
            (1e-3, 0.25, true),
            // Leaning by less than two stored directions tell, it has none.
            (scx_num::fmath::powi(2.0, -50), 0.25, false),
        ] {
            let n = Vec3::new(k, 1.0, 1.0).normalized().unwrap().as_vec();
            for h in [0.0, 1e5, -1e5, 1e6, 0.1] {
                let q = Point3::new(x, h, -h);
                for n in [n, -n] {
                    for d in [Vec3::X, -Vec3::X] {
                        for ends in [ends, [ends[1], ends[0]]] {
                            let line = (Point3::ORIGIN, d);
                            let got = corner_near(line, (q, n), (ends, 2.0), 2e-5);
                            let want = want.then_some(Point3::new(x, 0.0, 0.0));
                            assert_eq!(got, want, "{k:e} {x} {h}");
                        }
                    }
                }
            }
        }
    }

    /// Planes at random, each moved within itself by up to 1e6 (proved exactly: the step is square to the stored
    /// normal), its normal turned round, the line run either way and the ends exchanged: the same bits, or no
    /// corner in any of them. A corner there is lies on the line and on the plane.
    #[test]
    fn planes_moved_within_themselves_have_the_same_corners() {
        let mut rng = scx_base::Rng::new(1392);
        let mut whole = |most: f64| (rng.next_signed_unit() * most).round();
        let bits = |p: Option<Point3>| p.map(|p| [p.x, p.y, p.z].map(f64::to_bits));
        let (mut some, mut none, mut far) = (0, 0, 0.0_f64);
        for case in 0..4000 {
            let turn = |v: [f64; 3]| {
                let at = |i: usize| v[(i + case) % 3];
                Vec3::new(at(0), at(1), at(2))
            };
            // Each part a whole number of its own power of two: the steps below are exact.
            let lean = scx_num::fmath::powi(2.0, -[0, 6, 14, 22, 30][case % 5]);
            let (k, a, b) = (whole(9.0) * lean, whole(9.0), whole(9.0));
            let n = turn([k, a, b]);
            let d = [
                turn([1.0, 0.0, 0.0]),
                turn([whole(99.0), whole(99.0) * lean, whole(99.0) * lean]),
                turn([whole(99.0), b * whole(9.0), -a * whole(9.0)]),
            ][case / 5 % 3];
            let Some(d) = d.normalized() else {
                continue;
            };
            let d = d.as_vec();
            let small = scx_num::fmath::powi(2.0, -10);
            let o = Point3::ORIGIN + turn([whole(4e4), whole(4e4), whole(4e4)]) * small;
            let (x, y) = (whole(4e3), whole(4e3));
            let q = o + turn([x, b * y, -a * y]) * small;
            let reach = 1.0 + whole(20.0).abs();
            let ends = [o, o + d * (reach / 2.0)];
            let first = corner_near((o, d), (q, n), (ends, reach), 2e-5);
            for _ in 0..8 {
                let (s, t) = (whole(1.1e5), whole(1.1e5));
                let step = turn([0.0, b, -a]) * s + turn([a, -k, 0.0]) * t;
                let to = q + step;
                if dot3(&difference3(to, q), &vec3(n)).sign() != 0 {
                    continue;
                }
                far = far.max(to.distance(q));
                for (n, d, ends) in [
                    (n, d, ends),
                    (-n, d, ends),
                    (n, -d, ends),
                    (-n, -d, [ends[1], ends[0]]),
                ] {
                    let got = corner_near((o, d), (to, n), (ends, reach), 2e-5);
                    assert_eq!(bits(got), bits(first), "case {case}: {got:?} for {first:?}");
                }
                if first.is_some() {
                    some += 1;
                } else {
                    none += 1;
                }
            }
            if let Some(p) = first {
                assert!(
                    (p - o).cross(d).length() < 1e-8,
                    "case {case}: {p:?} off the line"
                );
                assert!(
                    Expansion::height(q, n, p).mag() < 2e-5,
                    "case {case}: {p:?} off the plane"
                );
            }
        }
        assert!(
            some > 1000 && none > 1000 && far > 9e5,
            "{some} {none} {far}"
        );
    }

    /// The double nearest an exact ratio, whatever sum its terms are: a tie goes to the even one.
    #[test]
    fn a_ratio_is_told_by_its_values() {
        let of = Expansion::of;
        let half = f64::EPSILON / 2.0;
        let up = 1.0 + f64::EPSILON;
        for (a, want) in [
            (of(1.0).add(&of(half)), 1.0),
            (of(up).add(&of(half)), up + f64::EPSILON),
            (of(1.0).add(&of(half)).add(&of(1e-300)), up),
            (of(1.0).add(&of(half)).sub(&of(1e-300)), 1.0),
        ] {
            for den in [1.0, 3.0, 0.1, -7.0] {
                let den = of(den);
                let got = nearest_ratio(&a.mul(&den), &den);
                assert_eq!(got.map(f64::to_bits), Some(want.to_bits()));
                let got = nearest_ratio(&a.neg().mul(&den), &den);
                assert_eq!(got.map(f64::to_bits), Some((-want).to_bits()));
            }
        }
        assert_eq!(nearest_ratio(&of(f64::MAX), &of(0.5)), None);
    }

    /// Two planes a rounding from parallel do not tell which way their line runs, and beside it is nothing. From
    /// 2e-12 apart they tell it to 1e-3: a place 0.9e-5 off is beside it 1.5e-5 along, and not known to be 0.02 along.
    #[test]
    fn a_rim_of_planes_all_but_parallel_is_none() {
        let res = Resolution::default();
        let from = Point3::ORIGIN;
        for (lean, near, far) in [
            (1e-15, false, false),
            (1e-13, false, false),
            (2e-12, true, false),
            (1e-9, true, true),
            (1e-3, true, true),
        ] {
            let m = Vec3::new(0.0, lean, 1.0);
            for (along, want) in [(1.5e-5, near), (0.02, far)] {
                let p = Point3::new(along, 0.9e-5, 0.0);
                for x in [10.0, -10.0] {
                    let end = Point3::new(x, 0.0, 0.0);
                    for normals in [[Vec3::Z, m], [m, Vec3::Z], [-m, Vec3::Z]] {
                        let got = thin_beside([from, p, end], normals, res);
                        assert_eq!(got, want && x > 0.0, "{lean} {along} {x}");
                    }
                }
            }
        }
    }

    /// What two planes that meet leave beside a point: thinner than the resolution goes, exactly that stays,
    /// however the planes lean and wherever their points are given.
    #[test]
    fn a_strip_thinner_than_the_resolution_is_told_by_its_width() {
        let res = Resolution::default();
        for angle in [0.02_f64, 0.5, 1.0, 1.5] {
            let (s, c) = (scx_num::fmath::sin(angle), scx_num::fmath::cos(angle));
            let lean = Vec3::new(s, 0.0, c);
            for (wide, want) in [(0.0, true), (9.99e-6, true), (1e-5, false), (1.1e-5, false)] {
                for far in [0.0, 30.0] {
                    let deck = (Point3::new(-far, far, 0.0), Vec3::Z);
                    let lid = (Point3::new(-wide, far, 0.0), lean);
                    for planes in [[deck, lid], [lid, deck], [(deck.0, -deck.1), lid]] {
                        let got = thinner_than_res(
                            Point3::ORIGIN,
                            planes,
                            [0.0; 2],
                            [Point3::ORIGIN; 2],
                            res,
                        );
                        assert_eq!(got, want, "{angle} {wide} {far}");
                    }
                }
            }
        }
        // Parallel planes meet nowhere.
        let flat = (Point3::ORIGIN, Vec3::Z);
        assert!(!thinner_than_res(
            Point3::ORIGIN,
            [flat, flat],
            [0.0; 2],
            [Point3::ORIGIN; 2],
            res
        ));
    }

    /// The strip's width is the planes' alone: whichever of its points gives a plane, however far off, whichever way
    /// its normal looks and however long it is, and whichever plane comes first, what is thinner than the resolution
    /// goes and exactly that stays (PF11477).
    #[test]
    fn a_strip_is_as_wide_whichever_point_gives_its_planes() {
        let res = Resolution::default();
        // Each square to `(c, 0, -a)` and to y: the line is the y axis, and each step below is exact.
        for (a, c) in [(1.0, 1.0), (1.0, -3.0), (1.0, 1024.0), (512.0, 1.0)] {
            let lean = Vec3::new(a, 0.0, c);
            for (wide, want) in [
                (0.0, true),
                (9e-6, true),
                (9.999_999e-6, true),
                (1e-5, false),
                (1.1e-5, false),
                (1.4e-5, false),
            ] {
                let at = Point3::new(wide, 0.0, 0.0);
                let mut told = 0;
                for k in [0.0, 1.0, -1024.0, 1024.0, 274_877_906_944.0] {
                    for y in [0.0, 3.0, -1_048_577.0] {
                        let deck = (Point3::new(k, y, 0.0), Vec3::Z);
                        let lid = (Point3::new(c * k, y, -a * k), lean);
                        assert_eq!(
                            dot3(&difference3(lid.0, Point3::ORIGIN), &vec3(lean)).sign(),
                            0
                        );
                        let turned = (lid.0, -lid.1);
                        let long = (lid.0, lid.1 * 4.0);
                        for planes in [[deck, lid], [lid, deck], [turned, deck], [deck, long]] {
                            let got = thinner_than_res(at, planes, [0.0; 2], [at; 2], res);
                            assert_eq!(got, want, "{a} {c} {wide} {k} {y}");
                            told += 1;
                        }
                    }
                }
                assert_eq!(told, 60);
            }
        }
        // What a surface may leave its plane by comes off the limit: 1e-6 at a right angle, twice that at 30 degrees.
        let deck = (Point3::ORIGIN, Vec3::Z);
        let at = Point3::new(8.5e-6, 0.0, 0.0);
        for (lean, want) in [
            (Vec3::X, true),
            (Vec3::new(1.0, 0.0, 3.0_f64.sqrt()), false),
        ] {
            let got = thinner_than_res(
                at,
                [deck, (Point3::ORIGIN, lean)],
                [1e-6, 0.0],
                [at; 2],
                res,
            );
            assert_eq!(got, want, "{lean:?}");
        }
        // A corner at zero of an edge 10 long: a rounding of the 10 under the resolution is still it.
        let ends = [Point3::ORIGIN, Point3::new(10.0, 0.0, 10.0)];
        for (wide, want) in [(1e-5 - 2e-15, false), (1e-5 - 1e-12, true)] {
            let wall = (Point3::new(wide, 0.0, 0.0), Vec3::X);
            let got = thinner_than_res(Point3::ORIGIN, [deck, wall], [0.0; 2], ends, res);
            assert_eq!(got, want, "{wide}");
        }
    }

    /// What a net may leave its plane by comes off the limit rounded to the safe side: a net waved by 2e-13 beside a
    /// wall whose distance and that are the resolution but for 1e-22 keeps the strip, though the nearest double of the
    /// difference is the distance; one clearly thinner goes (PF11477).
    #[test]
    fn a_net_beside_a_strip_of_the_resolution_keeps_it() {
        let res = Resolution::default();
        let poles = [-1.0, 0.0, 1.0].iter().flat_map(|&i| {
            [-1.0, 0.0, 1.0].map(|j| [i, j, if i == 0.0 { j * 2e-13 } else { 0.0 }])
        });
        let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::from_homogeneous(
            knots(),
            knots(),
            Net::new(3, 3, poles.collect()).unwrap(),
            Net::new(3, 3, vec![1.0; 9]).unwrap(),
        )
        .unwrap();
        let domain = net.domain();
        let read = Implicit::planar(&Surface::Nurbs(std::sync::Arc::new(net)), &domain);
        let (o, n, off) = read.and_then(|i| i.plane()).unwrap();
        assert!(off > 1.9e-13 && off < 2.1e-13, "{off}");
        let wide = 9.999_999_800_000_001e-6;
        // The nearest double of the limit is the very distance, and it is too much.
        assert_eq!(res.zone().mm() - off, wide);
        for (wall, x, want) in [
            (wide, 0.0, false),
            (wide, 1e-22, false),
            (9.9e-6, 0.0, true),
            (9.9e-6, 1e-22, true),
        ] {
            let at = Point3::new(x, 0.0, 0.0);
            let ends = [at, Point3::new(x, 0.0, 1.5e-5)];
            let wall = (Point3::new(wall, 0.0, 0.0), Vec3::X);
            for (planes, offs) in [([(o, n), wall], [off, 0.0]), ([wall, (o, n)], [0.0, off])] {
                let got = thinner_than_res(at, planes, offs, ends, res);
                assert_eq!(got, want, "{wall:?} {x}");
            }
        }
    }

    /// A pyramid of `n` sides cut low: its tip is where `n` edges meet, and each is paid for before it is read,
    /// as the faces at the moved corner are. A grant one short, and a stop, end the walk.
    #[test]
    fn the_edges_at_a_still_corner_are_paid_for() {
        let doc = scx_brep::Document::default();
        let mut own = scx_brep::op::PlainCx::new();
        let mut spent = Vec::new();
        for n in [12_usize, 24] {
            let mut points: Vec<Point3> = (0..n)
                .map(|i| {
                    let t = core::f64::consts::TAU * i as f64 / n as f64;
                    let (s, c) = (scx_num::fmath::sin(t), scx_num::fmath::cos(t));
                    Point3::new(10.0 * c, 10.0 * s, 0.0)
                })
                .collect();
            points.push(Point3::new(0.0, 0.0, 10.0));
            let mut loops: Vec<Vec<usize>> = vec![(0..n).rev().collect()];
            loops.extend((0..n).map(|i| vec![i, (i + 1) % n, n]));
            let made = scx_make::polyhedron(&points, &loops, &mut own.cx(&doc));
            let body = made.unwrap().body;
            let tip = body.vertices().find(|v| v.edges().count() == n).unwrap();
            let e = tip.edges().next().unwrap();
            let mut faces = e.fins().map(|f| f.face);
            let sides = [faces.next().unwrap(), faces.next().unwrap()];
            let foot = if e.start().id() == tip.id() {
                e.end()
            } else {
                e.start()
            };
            // Down the edge itself, more than the resolution from the others.
            let down = (foot.point() - tip.point()).normalized().unwrap().as_vec();
            let p = tip.point() + down * 0.01;
            let read = |budget: &mut Budget, stop: &Stop| {
                // The base passes the tip, as what closes there does.
                let flat = |f: FaceId| {
                    let s = body.face(f).unwrap().surface();
                    Ok(plane(s).map(|(at, n)| {
                        if n.z.abs() > 0.99 {
                            (tip.point(), n)
                        } else {
                            (at, n)
                        }
                    }))
                };
                let same = BTreeMap::new();
                let still = (tip.id(), &same);
                beside_a_rim(
                    &body,
                    flat,
                    (e.id(), sides),
                    (foot.id(), p),
                    still,
                    budget,
                    stop,
                )
            };
            let mut budget = Budget::unlimited();
            assert!(!read(&mut budget, &Stop::new()).unwrap());
            // Three edges of two faces at the foot, and the tip's.
            assert_eq!(budget.used(), 6 + n as u64);
            spent.push(budget.used());
            for grant in 0..budget.used() {
                let got = read(&mut Budget::new(grant), &Stop::new());
                assert!(matches!(got, Err(e) if e.spent()), "{grant}");
            }
            let stop = Stop::new();
            stop.set();
            assert!(matches!(
                read(&mut Budget::unlimited(), &stop),
                Err(LocalError::Stopped)
            ));
        }
        assert_eq!(spent, [18, 30]);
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
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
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
