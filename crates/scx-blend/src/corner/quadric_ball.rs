// Written for solidcorex. Apache-2.0.
//! A ball corner beside curved faces (row `PF898`; the pin's `blend_corner/ball.rs`,
//! `classify_ball`, `ball_centre` and `place_ball_contacts`): three (or, between spheres,
//! more: row `PF5326`) rounds of one radius `r`
//! and one convexity, along every edge of a vertex of three faces, each a plane, a cylinder,
//! a cone or a sphere, or (row `PF1144`) a torus; one of the three may be any other surface, a
//! NURBS or a procedural one (row `PF1933`).
//!
//! **The ball.** Its centre `C` is the point `r` from all three faces, on the side the rounds
//! roll on: where the faces' offsets by `r` meet. It touches each face at `C`'s foot on it. The
//! round along the edge of two faces stands, in its section through `C`, on the same ball, so
//! it ends there, on the great circle between the two feet, whatever the round's own surface
//! is: a cylinder, a torus or a net. The corner is the sphere between the three arcs.
//!
//! **The centre.** With two planes it is in closed form: their offsets meet in a line, and the
//! line meets the third face's offset in a quadratic, of which the root nearest the vertex is
//! taken. With one plane or none it is Newton's root from the vertex, and only one that
//! Krawczyk's test proves alone in a box about it ([`krawczyk_region`]).
//!
//! **Beside a free face** (row `PF1933`): where one face is neither a quadric nor a torus (a
//! spline wall, which has no implicit form), the unknowns are its foot's parameters `(u, v)`:
//! the centre is the foot moved `r` along the face's normal there, and it has to lie on the
//! other two faces' offsets, two equations in two unknowns, Newton's root from the vertex's
//! parameters proved alone by Krawczyk's test over the surface's enclosed jets
//! ([`scx_surface::patch::Patch`]), as the round's own station is. The pin reaches the same
//! sphere another way: its `classify_ball` takes no such face, so the vertex is its 3x3
//! corner, whose patch between the rounds' three sections is the sphere fitted through them
//! (`BSplineSurface::create_sphere_from_arcs`); the three arcs lie on the one ball, so the
//! fit is this sphere.
//!
//! **Between two free faces**: with two free faces the unknowns are both feet's parameters,
//! four in all: the centre is the first foot moved `r` along its face's normal, the second
//! foot moved along its own has to reach the same point (three equations), and the centre has
//! to lie on the third face's offset (one), Newton's root from the vertex's parameters on
//! both faces proved alone by Krawczyk's test over both surfaces' enclosed jets. The pin's
//! route is the same 3x3 corner as beside one free face.
//!
//! **Among three free faces**: the unknowns are all three feet's parameters, six in all, and
//! the second's and the third's centres have to reach the first's (six equations), proved
//! alike over the three surfaces' jets.
//!
//! **Four or more faces.** Every edge at the vertex rounded alike, between as many faces: all
//! spheres wider than the ball (row `PF5326`, the pin's `classify_ball` with
//! `spherical_offsets_meet`), or planes and free faces, one free at least, between straight edges
//! (row `PF7984`). The ball is the one of three of them, proved in a box by Krawczyk's test, and
//! every further face has to be the ball's radius from that whole box, within the approximation
//! tolerance (the pin's `sphere_offset_contains_root`): a sphere or a plane by its form, a free
//! face at its foot, itself proved over the box ([`Further::foot`]). Else (a pyramid on an oblong
//! base, whose offsets meet in a ridge) no one ball touches them all, and the corner is not this
//! module's. The corner is the sphere between all the rounds' arcs.
//!
//! The three are chosen by the faces' geometry, never by their order in the body
//! ([`widest`]): the normals at the vertex furthest from one plane. Beside a free face each foot has
//! to be on its face's own trimmed region too, else the corner stays as it was. No face is read
//! as a plane for it; the pin puts such faces on their planes first.
//!
//! **Rounds whose radius changes** (row `PF7169`): three rounds, at least one sized by a
//! rolling-ball radius law ([`Leg`]), end on one ball where a ball of one radius `R` touches the
//! three faces and every law, read at the station of the ball's centre along its edge (the
//! edge's point whose normal plane holds the centre), is `R`. `R` is the root of the first
//! round's law less the ball's radius; the others' have to hold it within the approximation
//! tolerance, else the corner is not this module's. A ball of a changing radius does not touch
//! its round along the great circle between its feet but along the circle through them square to
//! the centre's path, so each round ends there ([`Leg::path`]); the sphere is tangent to each
//! round along that arc. It is [`crate::law_ball`]'s corner beside curved faces.
//!
//! **What holds it to the rounds.** Each foot is looked for on the rails of the two rounds that
//! touch its face, within their runs, and has to be within the corner's reach of both. A rail's
//! run is the part of its trace on the face's own trimmed region, so a foot off the face, or a
//! centre on another sheet of an offset, is refused ([`CornerError::Apart`]).
//!
//! **Where** ([`takes`], the pin's conditions). A cylinder or a sphere has to be wider than the
//! ball by the approximation tolerance, whichever side the ball is on: at its radius the
//! offset is the axis or the centre. The three normals at the vertex have to be independent.
//! The corner of three rounds along lines between planes stays [`super::ball`]'s own, which
//! meets the rounds' axes. A spline face that is one of these kinds only by its shape (which
//! the pin recognises) is taken as a free face; a corner of a sheet, which has no material,
//! is not taken.

use core::convert::Infallible;

use scx_algo::krawczyk::{Invert, krawczyk_region, newton};
use scx_bodyq::BodyqError;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::trig::Trig;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};
use scx_surface::patch::{Jet, Patch};

use super::{
    At, CornerError, CornerFace, FaceEnd, SidesFrom, arc, ask_of, ends_at, equal_sizes, face_at,
    plane_round, size_of, sphere_on,
};
use crate::{Bend, BlendAsk, Corner, CornerKind, Plan, Size};

/// The least triple product of the three faces' unit normals at the vertex (the pin's
/// `EFF_ZERO_SQRT`).
const INDEPENDENT: f64 = 1e-6;

/// Both directions' pieces from above, as the round's station reads a surface's jet.
const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// Whether the corner is this module's (module docs).
///
/// # Errors
///
/// A stop, the budget's exhaustion, or a query's own failure where a free face's foot of the vertex
/// or a ball's foot on its face is read (row `PF9898`): the corner is then not known to be
/// another's.
pub(super) fn takes(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    Ok(Faces::of(body, plan, asks, corner, budget, stop)
        .transpose()?
        .is_some())
}

/// Whether the corner is this module's, a law among its rounds' sizes (module docs).
///
/// # Errors
///
/// As [`takes`].
pub(crate) fn takes_laws(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    Ok(
        !equal_sizes(plan, asks, corner.blended())
            && takes(body, plan, asks, corner, budget, stop)?,
    )
}

/// Whether every round at `corner` is along a line between planes.
fn plane_rounds(body: &Brep, corner: &Corner) -> bool {
    corner.blended().iter().all(|&e| plane_round(body, e))
}

/// The three faces, their surfaces with the normals out of the material, and the signed
/// distance along those to the ball's centre. A free face's kind is its tangent plane at the
/// vertex, which only the classification's tests read; its ball is solved on the surface.
struct Faces {
    on: [FaceId; 3],
    kinds: [Support; 3],
    by: f64,
    /// The free faces, by their place in `on`.
    free: Vec<(usize, Free)>,
    /// Four or more supports (rows `PF5326`, `PF7984`): the faces past the three that define the
    /// ball, each of which it has to touch too.
    more: Vec<Further>,
    /// The approximation tolerance, within which a further face's offset has to hold the
    /// centre (the pin's `tol`).
    tol: f64,
}

/// A face past the three that define the ball ([`Faces::more`]).
#[derive(Debug, Clone)]
struct Further {
    face: FaceId,
    /// Its surface about the vertex; a free face's tangent plane there.
    kind: Support,
    free: Option<Free>,
}

impl Further {
    /// The foot on this face of the ball `by` along the normals (module docs), about the
    /// vertex, where the face is that far from every point of `held`, the box its centre is
    /// proved in, within `tol`; else `None`. `c` is the centre's numerical representative,
    /// which need not lie in `held`: the box says nothing about geometry placed at `c`.
    fn foot(&self, c: Vec3, held: [Ivl; 3], by: f64, tol: f64) -> Option<Vec3> {
        let normal = match (&self.free, self.kind) {
            (Some(free), _) => free.normal_from(c, held, by, tol)?,
            (None, Support::Quadric(q)) => {
                let off = q.offset(by);
                holds_root(&off, held, tol).then(|| off.normal(c))??
            }
            (None, Support::Torus { .. }) => return None,
        };
        Some(c - normal * by)
    }
}

/// A face that is neither a quadric nor a torus (module docs, row `PF1933`).
#[derive(Debug, Clone)]
struct Free {
    surface: Surface,
    /// `1` where the surface's normal `S_u x S_v` points out of the material, else `-1`.
    sign: f64,
    /// The vertex's parameters on the surface, where Newton starts.
    start: Point2,
    /// The vertex, which the other faces' forms are about.
    at: Point3,
}

/// A free face's surface about a foot (row `PF8464`): a net read through every span a box meets, so
/// a box over a knot line is not taken for one span's, and one over a crease is refused
/// ([`Patch::jet_over_pieces`]); another kind by its formula at the foot.
struct Pieces<'s> {
    surface: &'s Surface,
    at: Patch<'s>,
}

impl Pieces<'_> {
    /// The jet over `u x v`; `None` where no one enclosure serves a root's proof there.
    fn jet(&self, u: Ivl, v: Ivl) -> Option<Jet<Ivl>> {
        match self.surface {
            Surface::Nurbs(_) => {
                Patch::jet_over_pieces(self.surface, u, v, &mut Budget::unlimited()).ok()?
            }
            _ => self.at.jet(u, v),
        }
    }
}

/// The most secant steps to the radius at which a law's ball is the corner's.
const LAW_STEPS: usize = 40;

/// How near the law has to come to that radius, of the radius.
const LAW_ROOT: f64 = 1e-14;

/// The most Newton steps to a centre's station on an edge.
const STATION_STEPS: usize = 30;

/// The least rate at which the plane square to an edge moves past a centre at its station, of the
/// edge's own (`1 - (c - C) . C'' / |C'|^2`): at nought the centre is the edge's centre of
/// curvature.
const STATION_RATE: f64 = 1e-6;

/// How small a Newton step to a station has to come, as a length along the edge, of the
/// tolerance the station is held to: the steps square the miss, so the next is far below it.
const STATION_STEP: f64 = 1e-4;

/// How a round at a corner is sized: one radius, or a law on its edge's parameter.
enum LegSize {
    Radius(f64),
    Law(scx_surface::blend::Law),
}

impl LegSize {
    /// The radius at the edge's parameter `t`.
    fn at(&self, t: f64) -> f64 {
        match self {
            Self::Radius(r) => *r,
            Self::Law(law) => law.at(t),
        }
    }

    /// The radius's rate by the edge's parameter.
    fn rate(&self, t: f64) -> f64 {
        match self {
            Self::Radius(_) => 0.0,
            Self::Law(law) => law.rate(t),
        }
    }
}

/// One round at a corner of rounds whose radius changes (module docs): its edge about the
/// vertex, and its size along it.
struct Leg<'a> {
    curve: &'a Curve,
    /// The edge's interval, and its end at the vertex.
    over: [f64; 2],
    from: f64,
    vertex: Point3,
    size: LegSize,
}

impl<'a> Leg<'a> {
    /// The round on `e` at its end `v`; `None` unless a ball's circular round of one radius or
    /// of a rolling ball's radius law in one piece, on an edge with two ends.
    fn of(body: &'a Brep, plan: &Plan, asks: &[BlendAsk], e: EdgeId, v: VertexId) -> Option<Self> {
        let ask = ask_of(plan, asks, e)?;
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let over = [interval.min(), interval.max()];
        let ends = [edge.start().id(), edge.end().id()];
        if ask.section != Section::Circle || ends[0] == ends[1] {
            return None;
        }
        let from = if ends[0] == v {
            over[0]
        } else if ends[1] == v {
            over[1]
        } else {
            return None;
        };
        let size = match &ask.size {
            Size::Radius(r) => LegSize::Radius(r.mm()),
            Size::Law(law)
                if law.measure() == Measure::Radius
                    && law.round() == LawRound::RollingBall
                    && law.pieces() == 1 =>
            {
                LegSize::Law(law.on(e, curve, over, ends).ok()?)
            }
            _ => return None,
        };
        Some(Self {
            curve,
            over,
            from,
            vertex: body.vertex(v)?.point(),
            size,
        })
    }

    /// The edge's parameter whose normal plane holds the centre `c` (about the vertex), by
    /// Newton from the vertex. `None` where it is not inside the edge; where the steps do not
    /// settle; where the plane there stands farther than `within` (mm) from `c`; and where it
    /// does not move on past `c` with the edge (`|C'|^2 - (c - C) . C''` not well above zero:
    /// `c` at or past the edge's centre of curvature, where the station is no simple root).
    fn station(&self, c: Vec3, within: f64) -> Option<f64> {
        // the plane's miss of `c` times `|C'|`, its rate against `t`, and `|C'|^2`
        let plane = |t: f64| {
            let j = self.curve.jet::<2>(t, Approach::Above);
            let w = c - (j.point - self.vertex);
            let square = j.d[0].dot(j.d[0]);
            (w.dot(j.d[0]), square - w.dot(j.d[1]), square)
        };
        let mut t = self.from;
        let mut settled = false;
        for _ in 0..STATION_STEPS {
            let (miss, rate, square) = plane(t);
            let step = miss / rate;
            t += step;
            if !t.is_finite() {
                return None;
            }
            if step.abs() * square.sqrt() <= STATION_STEP * within {
                settled = true;
                break;
            }
        }
        let inside = t > self.over[0] && t < self.over[1];
        let (miss, rate, square) = plane(t);
        // an edge that stands still there has no plane square to it, and passes any test scaled by
        // its speed
        let moves = square.is_finite() && square > 0.0;
        let held = moves && rate > STATION_RATE * square && miss.abs() <= within * square.sqrt();
        (settled && inside && held).then_some(t)
    }

    /// The direction the centre `c` moves in along the round, the ball resting at `feet` (all
    /// about the vertex): off each face at the radius's rate, and in the plane square to the
    /// edge at its station ([`Leg::station`] `within` the tolerance).
    fn path(&self, c: Vec3, feet: [Vec3; 2], within: f64) -> Option<Vec3> {
        let t = self.station(c, within)?;
        let j = self.curve.jet::<2>(t, Approach::Above);
        let [n0, n1] = [
            (c - feet[0]).normalized()?.as_vec(),
            (c - feet[1]).normalized()?.as_vec(),
        ];
        let (d, rate) = (j.d[0], self.size.rate(t));
        let along = d.dot(d) - (c - (j.point - self.vertex)).dot(j.d[1]);
        let det = n0.dot(n1.cross(d));
        let to = (n1.cross(d) + d.cross(n0)) * rate + n0.cross(n1) * along;
        Some((to * (1.0 / det)).normalized()?.as_vec())
    }
}

impl Free {
    /// The normal, out of the material, at the foot of `c` on the surface, where every point of the
    /// box `held` about `c` (about the vertex) has a foot whose signed distance to it is `by`
    /// within `tol`; else `None`. The feet are Newton's root from the vertex's parameters, proved
    /// for the whole box at once by Krawczyk's test, and the distances are enclosed over them.
    fn normal_from(&self, c: Vec3, held: [Ivl; 3], by: f64, tol: f64) -> Option<Vec3> {
        let start = self.start.to_array();
        let Ok(root) = newton(start, |x| {
            Ok::<_, Infallible>(self.jet_at(x).map(|j| foot_system(&j, self.at, c)))
        });
        let x = root?;
        let (_, columns) = foot_system(&self.jet_at(x)?, self.at, c);
        let inverse = columns.inverse_of_columns()?;
        let patch = self.pieces([x[0], x[1]])?;
        let centre = Vec3::new(held[0], held[1], held[2]);
        let over = |[u, v]: [Ivl; 2]| Some(foot_system(&patch.jet(u, v)?, self.at, centre));
        let Ok(feet) = krawczyk_region(
            x,
            inverse,
            |y| Ok::<_, Infallible>(over(y).map(|v| v.0)),
            |y| Ok(over(y).map(|v| v.1)),
        );
        let [u, v] = feet?.root;
        // the way from the feet to the centres, along the normals there
        let j = patch.jet(u, v)?;
        let n = j.su.cross(j.sv);
        let at = Vec3::new(self.at.x, self.at.y, self.at.z).map(Ivl::from);
        let from = centre - (j.p - at);
        let gap = from.dot(n) * Ivl::from(self.sign) / n.dot(n).sqrt() - Ivl::from(by);
        if !(gap.lo >= -tol && gap.hi <= tol) {
            return None;
        }
        let n = self.surface.normal(Point2::new(x[0], x[1]), ABOVE)?;
        Some(n.as_vec() * self.sign)
    }

    /// The surface about `x`, to be read over a Krawczyk test's boxes.
    fn pieces(&self, [u, v]: [f64; 2]) -> Option<Pieces<'_>> {
        Some(Pieces {
            surface: &self.surface,
            at: Patch::at(&self.surface, Point2::new(u, v))?,
        })
    }

    /// The surface's jet at `x` in `f64`, `None` where a partial is missing.
    fn jet_at(&self, x: [f64; 2]) -> Option<Jet<f64>> {
        let j = self.surface.jet::<2>(Point2::new(x[0], x[1]), ABOVE);
        Some(Jet {
            p: j.get(0, 0)?,
            su: j.get(1, 0)?,
            sv: j.get(0, 1)?,
            suu: j.get(2, 0)?,
            suv: j.get(1, 1)?,
            svv: j.get(0, 2)?,
        })
    }
}

/// The foot of the centre `c` (about the vertex `at`) on a surface, at the jet `j`: the partials
/// square to the way from `c`, and that system's Jacobian in `(u, v)` by columns.
fn foot_system<T: Trig>(j: &Jet<T>, at: Point3, c: Vec3<T>) -> ([T; 2], [[T; 2]; 2]) {
    let at = Vec3::new(T::lift(at.x), T::lift(at.y), T::lift(at.z));
    let d = j.p - at - c;
    let across = j.su.dot(j.sv) + d.dot(j.suv);
    (
        [d.dot(j.su), d.dot(j.sv)],
        [
            [j.su.dot(j.su) + d.dot(j.suu), across],
            [across, j.sv.dot(j.sv) + d.dot(j.svv)],
        ],
    )
}

/// The places in `normals` of the three furthest from one plane, for four or more faces: the
/// greatest triple product. The normals are taken in the order of their components, whatever order they
/// come in, and the first of equal triples in it, so the same faces give the same three.
/// `None` where two normals are the same (no order tells their faces apart).
fn widest(normals: &[Vec3]) -> Option<[usize; 3]> {
    let key = |i: usize| normals.get(i).map(|n| n.to_array());
    let mut by_normal: Vec<(usize, [f64; 3])> = (0..normals.len())
        .map(|i| Some((i, key(i)?)))
        .collect::<Option<_>>()?;
    let order = |a: &[f64; 3], b: &[f64; 3]| {
        let mut each = a
            .iter()
            .zip(b)
            .map(|(x, y)| (x + 0.0).total_cmp(&(y + 0.0)));
        each.find(|o| o.is_ne())
            .unwrap_or(core::cmp::Ordering::Equal)
    };
    by_normal.sort_by(|a, b| order(&a.1, &b.1));
    if by_normal
        .iter()
        .zip(by_normal.iter().skip(1))
        .any(|(a, b)| order(&a.1, &b.1).is_eq())
    {
        return None;
    }
    let mut best: Option<(f64, [usize; 3])> = None;
    for (i, &(a, _)) in by_normal.iter().enumerate() {
        for (j, &(b, _)) in by_normal.iter().enumerate().skip(i + 1) {
            for &(c, _) in by_normal.iter().skip(j + 1) {
                let [na, nb, nc] = [normals.get(a)?, normals.get(b)?, normals.get(c)?];
                let wide = na.dot(nb.cross(*nc)).abs();
                if best.is_none_or(|(w, _)| wide > w) {
                    best = Some((wide, [a, b, c]));
                }
            }
        }
    }
    best.map(|(_, at)| at)
}

/// The ball beside a free face at the jet `j` of its foot (module docs): the two other
/// faces' offset forms `a` and `b` at the centre, their Jacobian in `(u, v)` by columns, and
/// the centre about the vertex `at`; `by` the signed distance to the centre along the normal
/// `sign S_u x S_v`.
fn beside<T: Trig>(
    j: &Jet<T>,
    sign: f64,
    at: Point3,
    by: f64,
    a: &Support,
    b: &Support,
) -> ([T; 2], [[T; 2]; 2], Vec3<T>) {
    let (c, cu, cv) = moved(j, sign, at, by);
    let x = [c.x, c.y, c.z];
    let (fa, ga) = a.form(x);
    let (fb, gb) = b.form(x);
    let dot = |g: [T; 3], d: Vec3<T>| g[0] * d.x + g[1] * d.y + g[2] * d.z;
    (
        [fa, fb],
        [[dot(ga, cu), dot(gb, cu)], [dot(ga, cv), dot(gb, cv)]],
        c,
    )
}

/// The ball between two free faces at the jets `ja` and `jb` of its feet (module docs): the
/// second foot's centre less the first's and the third face's offset form `q` at the first's,
/// their Jacobian in `(u_a, v_a, u_b, v_b)` by columns, and the first's centre about the vertex
/// `at`.
fn between<T: Trig>(
    (ja, sa): (&Jet<T>, f64),
    (jb, sb): (&Jet<T>, f64),
    at: Point3,
    by: f64,
    q: &Support,
) -> ([T; 4], [[T; 4]; 4], Vec3<T>) {
    let (c, cu, cv) = moved(ja, sa, at, by);
    let (d, du, dv) = moved(jb, sb, at, by);
    let (f, g) = q.form([c.x, c.y, c.z]);
    let dot = |d: Vec3<T>| g[0] * d.x + g[1] * d.y + g[2] * d.z;
    let zero = T::lift(0.0);
    let gap = d - c;
    (
        [f, gap.x, gap.y, gap.z],
        [
            [dot(cu), zero - cu.x, zero - cu.y, zero - cu.z],
            [dot(cv), zero - cv.x, zero - cv.y, zero - cv.z],
            [zero, du.x, du.y, du.z],
            [zero, dv.x, dv.y, dv.z],
        ],
        c,
    )
}

/// The ball among three free faces at the jets `j` of its feet (module docs): the second's
/// and the third's centres less the first's, their Jacobian in the six parameters by
/// columns, and the first's centre about the vertex `at`.
fn among<T: Trig>(j: [(&Jet<T>, f64); 3], at: Point3, by: f64) -> ([T; 6], [[T; 6]; 6], Vec3<T>) {
    let [(ja, sa), (jb, sb), (jc, sc)] = j;
    let (c, cu, cv) = moved(ja, sa, at, by);
    let (d, du, dv) = moved(jb, sb, at, by);
    let (e, eu, ev) = moved(jc, sc, at, by);
    let zero = T::lift(0.0);
    let (g, h) = (d - c, e - c);
    let first = |w: Vec3<T>| {
        [
            zero - w.x,
            zero - w.y,
            zero - w.z,
            zero - w.x,
            zero - w.y,
            zero - w.z,
        ]
    };
    (
        [g.x, g.y, g.z, h.x, h.y, h.z],
        [
            first(cu),
            first(cv),
            [du.x, du.y, du.z, zero, zero, zero],
            [dv.x, dv.y, dv.z, zero, zero, zero],
            [zero, zero, zero, eu.x, eu.y, eu.z],
            [zero, zero, zero, ev.x, ev.y, ev.z],
        ],
        c,
    )
}

/// The foot at the jet `j` moved `by` along the normal `sign S_u x S_v`, about the vertex
/// `at`, and its partials in `u` and `v`.
fn moved<T: Trig>(j: &Jet<T>, sign: f64, at: Point3, by: f64) -> (Vec3<T>, Vec3<T>, Vec3<T>) {
    let n = j.su.cross(j.sv);
    let nu = j.suu.cross(j.sv) + j.su.cross(j.suv);
    let nv = j.suv.cross(j.sv) + j.su.cross(j.svv);
    let nn = n.dot(n);
    let k = T::lift(sign) / nn.sqrt();
    let m = n * k;
    let mu = (nu - n * (n.dot(nu) / nn)) * k;
    let mv = (nv - n * (n.dot(nv) / nn)) * k;
    let by_t = T::lift(by);
    let at = Vec3::new(T::lift(at.x), T::lift(at.y), T::lift(at.z));
    let c = j.p - at + m * by_t;
    let cu = j.su + mu * by_t;
    let cv = j.sv + mv * by_t;
    (c, cu, cv)
}

impl Faces {
    /// `None` where the corner is not this module's, an error where that is not read
    /// ([`takes`]).
    fn of(
        body: &Brep,
        plan: &Plan,
        asks: &[BlendAsk],
        corner: &Corner,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Result<Self, BodyqError>> {
        let edges = corner.blended();
        if equal_sizes(plan, asks, edges) {
            return Self::beside(
                body,
                plan,
                asks,
                corner,
                size_of(plan, asks, *edges.first()?)?.mm(),
                budget,
                stop,
            );
        }
        Self::on_laws(body, plan, asks, corner, budget, stop)
    }

    /// The corner of three rounds, a law among them, whose balls there are one ball (module
    /// docs); `None` where they are not, or a size or section is another kind.
    fn on_laws(
        body: &Brep,
        plan: &Plan,
        asks: &[BlendAsk],
        corner: &Corner,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Result<Self, BodyqError>> {
        let &[a, b, c] = corner.blended() else {
            return None;
        };
        let v = corner.vertex();
        let leg = |e| Leg::of(body, plan, asks, e, v);
        let legs = [leg(a)?, leg(b)?, leg(c)?];
        if !legs.iter().any(|l| matches!(l.size, LegSize::Law(_))) {
            return None;
        }
        let first = &legs[0];
        // the law less the ball's radius at the ball of radius `r`
        let off = |r: f64, budget: &mut Budget| {
            let at = match Self::beside(body, plan, asks, corner, r, budget, stop)? {
                Ok(at) => at,
                Err(e) => return Some(Err(e)),
            };
            let (centre, _) = at.ball()?;
            Some(Ok(first.size.at(first.station(centre, at.tol)?) - r))
        };
        // a secant from the radius at the vertex: the law is all but linear in the radius. Where
        // it stops short, the test of all three rounds below decides
        let mut x = first.size.at(first.from);
        let mut fx = match off(x, budget)? {
            Ok(fx) => fx,
            Err(e) => return Some(Err(e)),
        };
        let mut y = x + fx;
        for _ in 0..LAW_STEPS {
            if fx.abs() <= LAW_ROOT * x.abs() || x == y {
                break;
            }
            let fy = match off(y, budget)? {
                Ok(fy) => fy,
                Err(e) => return Some(Err(e)),
            };
            let next = y - fy * (y - x) / (fy - fx);
            (x, fx) = (y, fy);
            y = if next.is_finite() { next } else { y };
        }
        let found = match Self::beside(body, plan, asks, corner, x, budget, stop)? {
            Ok(found) => found,
            Err(e) => return Some(Err(e)),
        };
        let (centre, _) = found.ball()?;
        let holds = |l: &Leg| {
            l.station(centre, found.tol)
                .is_some_and(|t| (l.size.at(t) - x).abs() <= found.tol)
        };
        legs.iter().all(holds).then_some(Ok(found))
    }

    /// The corner for a ball of radius `r`; `None` where it is not this module's.
    fn beside(
        body: &Brep,
        plan: &Plan,
        asks: &[BlendAsk],
        corner: &Corner,
        r: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Result<Self, BodyqError>> {
        let CornerKind::Meet { bend: Some(bend) } = corner.kind() else {
            return None;
        };
        let edges: &[EdgeId] = corner.blended();
        if edges.len() < 3 || !corner.others().is_empty() || plane_rounds(body, corner) {
            return None;
        }
        let tol = body.resolution().approx().mm();
        if !(r > tol) {
            return None;
        }
        // as many faces as edges, each beside two of the edges, all distinct
        let mut beside: Vec<FaceId> = Vec::with_capacity(2 * edges.len());
        for &e in edges {
            beside.extend(body.edge(e)?.fins().map(|f| f.face));
        }
        beside.sort_unstable();
        if beside.len() != 2 * edges.len() {
            return None;
        }
        let faces: Vec<FaceId> = beside
            .as_chunks::<2>()
            .0
            .iter()
            .map(|&[f, g]| (f == g).then_some(f))
            .collect::<Option<_>>()?;
        if !faces.windows(2).all(|w| w.first() < w.get(1)) {
            return None;
        }
        let at = body.vertex(corner.vertex())?.point();
        let mut of = |f: FaceId| {
            let f = body.face(f)?;
            let surface = plan.surface_of(f.id(), f.surface());
            let solid = |side: FaceSide| f.shell(side).region().is_solid();
            let sign = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
                (false, true) => 1.0,
                (true, false) => -1.0,
                _ => return None,
            };
            if let Some(kind) = Support::of(surface, at) {
                let kind = if sign > 0.0 { kind } else { kind.turned() };
                return Some(Ok((kind, None)));
            }
            // free faces (row `PF1933`), seen here by their tangent planes at the vertex
            let start = match surface.invert(at, None, None, budget, stop) {
                Ok(found) => found.into_foot().at,
                Err(e) => return Some(Err(BodyqError::of_surface(e, f.id()))),
            };
            let n = surface.normal(start, ABOVE)?.as_vec() * sign;
            let free = Free {
                surface: surface.clone(),
                sign,
                start,
                at,
            };
            let kind = Support::Quadric(Quadric::Plane {
                o: Vec3::new(0.0, 0.0, 0.0),
                n,
            });
            Some(Ok((kind, Some(free))))
        };
        let mut seen: Vec<Further> = Vec::with_capacity(faces.len());
        for &face in &faces {
            let (kind, free) = match of(face)? {
                Ok(read) => read,
                Err(e) => return Some(Err(e)),
            };
            seen.push(Further { face, kind, free });
        }
        // four or more (the pin's `classify_ball`, row `PF5326`): all spheres, or planes and
        // free faces along lines (row `PF7984`); planes alone are `super::ball`'s own (BL29b)
        let nets = seen.len() > 3 && seen.iter().any(|f| f.free.is_some());
        if nets {
            if !super::line_rounds_on_nets(body, plan, asks, corner) {
                return None;
            }
        } else if seen.len() > 3
            && !seen
                .iter()
                .all(|f| matches!(f.kind, Support::Quadric(Quadric::Sphere { .. })))
        {
            return None;
        }
        let by = match bend {
            Bend::Convex => -r,
            Bend::Concave => r,
        };
        if !seen.iter().all(|f| f.kind.holds(r, by, tol)) {
            return None;
        }
        let normals = seen
            .iter()
            .map(|f| f.kind.normal(Vec3::new(0.0, 0.0, 0.0)))
            .collect::<Option<Vec<_>>>()?;
        let three = if seen.len() > 3 {
            widest(&normals)?
        } else {
            [0, 1, 2]
        };
        let [n0, n1, n2] = three.map(|i| normals.get(i).copied());
        if !(n0?.dot(n1?.cross(n2?)).abs() > INDEPENDENT) {
            return None;
        }
        let [a, b, c] = three.map(|i| seen.get(i).cloned());
        let first = [a?, b?, c?];
        let mut i = 0;
        seen.retain(|_| {
            i += 1;
            !three.contains(&(i - 1))
        });
        let found = Self {
            on: first.each_ref().map(|f| f.face),
            kinds: first.each_ref().map(|f| f.kind),
            by,
            free: first
                .into_iter()
                .enumerate()
                .filter_map(|(i, f)| Some((i, f.free?)))
                .collect(),
            more: seen,
            tol,
        };
        if !found.more.is_empty() {
            // the pin's `spherical_offsets_meet`: the further offsets hold the centre the three
            // prove, else no ball (a setback).
            // perf: PF7984: beside a net among four or more faces the ball is proved here, at
            // each reading of the route, and once more where it is placed
            let (_, feet) = found.ball()?;
            // each foot is where two rounds' rails end, so off its face's region they do not
            // reach it: the corner stays as it was. A foot is within `tol` of its surface.
            let near = Length::from_mm(2.0 * tol);
            if nets {
                for (f, p) in found.faces().zip(&feet) {
                    match scx_bodyq::point_on_face(body, f, at + *p, near, budget, stop) {
                        Ok(on) => on?,
                        Err(e) => return Some(Err(e)),
                    };
                }
            }
        }
        Some(Ok(found))
    }

    /// The faces, `on`'s and then `more`'s.
    fn faces(&self) -> impl Iterator<Item = FaceId> + Clone + '_ {
        self.on
            .iter()
            .copied()
            .chain(self.more.iter().map(|f| f.face))
    }

    /// The ball's centre and its feet on the faces ([`Faces::faces`]), about the vertex.
    fn ball(&self) -> Option<(Vec3, Vec<Vec3>)> {
        let free = match self.free.as_slice() {
            [] => None,
            [(i, free)] => Some(self.ball_beside(*i, free)?),
            [(i, a), (k, b)] => Some(self.ball_between([*i, *k], [a, b])?),
            [(_, a), (_, b), (_, c)] => Some(self.ball_among([a, b, c])?),
            _ => return None,
        };
        let (c, feet, held) = if let Some((c, feet, held)) = free {
            (c, feet, Some(held))
        } else {
            let off = self.kinds.map(|k| k.offset(self.by));
            let (c, held) = match off {
                // four or more: the three offsets' root, proved in a box
                _ if !self.more.is_empty() => {
                    let (c, held) = proved(&off)?;
                    (c, Some(held))
                }
                [
                    Support::Quadric(a),
                    Support::Quadric(b),
                    Support::Quadric(c),
                ] => (centre(&[a, b, c])?, None),
                _ => (proved(&off)?.0, None),
            };
            // the offset's normal at the centre is the face's at the foot
            let foot = |k: Support| Some(c - k.offset(self.by).normal(c)? * self.by);
            let [p, q, s] = self.kinds.map(foot);
            (c, [p?, q?, s?], held)
        };
        let mut feet = feet.to_vec();
        for f in &self.more {
            feet.push(f.foot(c, held?, self.by, self.tol)?);
        }
        Some((c, feet))
    }
}

/// The ball's centre about the vertex, its feet on the three faces that define it, and the box
/// the centre is proved in.
type Proved = (Vec3, [Vec3; 3], [Ivl; 3]);

impl Faces {
    /// [`Faces::ball`] beside the free face `i` (module docs): Newton's root in its foot's
    /// parameters from the vertex's, proved alone in a box about it by Krawczyk's test on the
    /// surface's piece there.
    fn ball_beside(&self, i: usize, free: &Free) -> Option<Proved> {
        let mut others = (0..3)
            .filter(|&j| j != i)
            .filter_map(|j| self.kinds.get(j).map(|k| k.offset(self.by)));
        let (a, b) = (others.next()?, others.next()?);
        let (sign, at, by) = (free.sign, free.at, self.by);
        let Ok(root) = newton(free.start.to_array(), |x| {
            Ok::<_, Infallible>(free.jet_at(x).map(|j| {
                let (f, columns, _) = beside(&j, sign, at, by, &a, &b);
                (f, columns)
            }))
        });
        let x = root?;
        let j = free.jet_at(x)?;
        let (_, columns, c) = beside(&j, sign, at, by, &a, &b);
        let inverse = columns.inverse_of_columns()?;
        let patch = free.pieces([x[0], x[1]])?;
        let over = |y: [Ivl; 2]| {
            let [u, v] = y;
            patch.jet(u, v).map(|j| beside(&j, sign, at, by, &a, &b))
        };
        let Ok(held) = krawczyk_region(
            x,
            inverse,
            |y| Ok::<_, Infallible>(over(y).map(|v| v.0)),
            |y| Ok(over(y).map(|v| v.1)),
        );
        let held = over(held?.root)?.2.to_array();
        let mut feet = [Vec3::new(0.0, 0.0, 0.0); 3];
        for (k, (foot, kind)) in feet.iter_mut().zip(self.kinds).enumerate() {
            *foot = if k == i {
                j.p - (at - Point3::ORIGIN)
            } else {
                // the offset's normal at the centre is the face's at the foot
                c - kind.offset(by).normal(c)? * by
            };
        }
        Some((c, feet, held))
    }
}

impl Faces {
    /// [`Faces::ball`] between the free faces `i` (module docs): Newton's root in both
    /// feet's parameters from the vertex's, proved alone in a box about it by Krawczyk's test
    /// on both surfaces' pieces there.
    fn ball_between(&self, i: [usize; 2], free: [&Free; 2]) -> Option<Proved> {
        let third = (0..3).find(|j| !i.contains(j))?;
        let q = self.kinds.get(third)?.offset(self.by);
        let [a, b] = free;
        let (at, by) = (a.at, self.by);
        let [u, v] = a.start.to_array();
        let [s, t] = b.start.to_array();
        let jets = |x: [f64; 4]| {
            let [u, v, s, t] = x;
            Some((a.jet_at([u, v])?, b.jet_at([s, t])?))
        };
        let Ok(root) = newton([u, v, s, t], |x| {
            Ok::<_, Infallible>(jets(x).map(|(ja, jb)| {
                let (f, columns, _) = between((&ja, a.sign), (&jb, b.sign), at, by, &q);
                (f, columns)
            }))
        });
        let x = root?;
        let (ja, jb) = jets(x)?;
        let (_, columns, c) = between((&ja, a.sign), (&jb, b.sign), at, by, &q);
        let inverse = columns.inverse_of_columns()?;
        let [u, v, s, t] = x;
        let pa = a.pieces([u, v])?;
        let pb = b.pieces([s, t])?;
        let over = |y: [Ivl; 4]| {
            let [u, v, s, t] = y;
            let (ja, jb) = (pa.jet(u, v)?, pb.jet(s, t)?);
            Some(between((&ja, a.sign), (&jb, b.sign), at, by, &q))
        };
        let Ok(held) = krawczyk_region(
            x,
            inverse,
            |y| Ok::<_, Infallible>(over(y).map(|v| v.0)),
            |y| Ok(over(y).map(|v| v.1)),
        );
        let held = over(held?.root)?.2.to_array();
        let mut feet = [Vec3::new(0.0, 0.0, 0.0); 3];
        for (k, (foot, kind)) in feet.iter_mut().zip(self.kinds).enumerate() {
            *foot = if k == i[0] {
                ja.p - (at - Point3::ORIGIN)
            } else if k == i[1] {
                jb.p - (at - Point3::ORIGIN)
            } else {
                // the offset's normal at the centre is the face's at the foot
                c - kind.offset(by).normal(c)? * by
            };
        }
        Some((c, feet, held))
    }
}

impl Faces {
    /// [`Faces::ball`] among three free faces, `on`'s order (module docs): Newton's root in
    /// all three feet's parameters from the vertex's, proved alone in a box about it by
    /// Krawczyk's test on the three surfaces' pieces there.
    fn ball_among(&self, free: [&Free; 3]) -> Option<Proved> {
        let (at, by) = (free[0].at, self.by);
        let signs = free.map(|f| f.sign);
        let [[u0, v0], [u1, v1], [u2, v2]] = free.map(|f| f.start.to_array());
        let start = [u0, v0, u1, v1, u2, v2];
        let jets = |x: [f64; 6]| {
            let [u0, v0, u1, v1, u2, v2] = x;
            let [a, b, c] = free;
            Some([
                a.jet_at([u0, v0])?,
                b.jet_at([u1, v1])?,
                c.jet_at([u2, v2])?,
            ])
        };
        let of = |j: &[Jet<f64>; 3]| {
            let [ja, jb, jc] = j;
            among([(ja, signs[0]), (jb, signs[1]), (jc, signs[2])], at, by)
        };
        let Ok(root) = newton(start, |x| {
            Ok::<_, Infallible>(jets(x).map(|j| {
                let (f, columns, _) = of(&j);
                (f, columns)
            }))
        });
        let x = root?;
        let j = jets(x)?;
        let (_, columns, c) = of(&j);
        let inverse = columns.inverse_of_columns()?;
        let [u0, v0, u1, v1, u2, v2] = x;
        let [a, b, cc] = free;
        let pa = a.pieces([u0, v0])?;
        let pb = b.pieces([u1, v1])?;
        let pc = cc.pieces([u2, v2])?;
        let over = |y: [Ivl; 6]| {
            let [u0, v0, u1, v1, u2, v2] = y;
            let (ja, jb, jc) = (pa.jet(u0, v0)?, pb.jet(u1, v1)?, pc.jet(u2, v2)?);
            Some(among(
                [(&ja, signs[0]), (&jb, signs[1]), (&jc, signs[2])],
                at,
                by,
            ))
        };
        let Ok(held) = krawczyk_region(
            x,
            inverse,
            |y| Ok::<_, Infallible>(over(y).map(|v| v.0)),
            |y| Ok(over(y).map(|v| v.1)),
        );
        let held = over(held?.root)?.2.to_array();
        let feet = j.map(|j| j.p - (at - Point3::ORIGIN));
        Some((c, feet, held))
    }
}

/// A face's surface about the corner's vertex: its implicit form is zero on it.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Quadric {
    /// The plane through `o` of unit normal `n`.
    Plane { o: Vec3, n: Vec3 },
    /// The cylinder (`k = 0`) or cone about `o` along the unit `z`, of radius `r + k h` at the
    /// height `h`; its normal points out for `sign = 1`.
    Round {
        o: Vec3,
        z: Vec3,
        r: f64,
        k: f64,
        sign: f64,
    },
    /// The sphere about `o`, its normal out for `sign = 1`.
    Sphere { o: Vec3, r: f64, sign: f64 },
}

impl Quadric {
    pub(super) fn of(s: &Surface, at: Point3) -> Option<Self> {
        Some(match s {
            Surface::Plane(p) => Self::Plane {
                o: p.frame().origin() - at,
                n: p.frame().z().as_vec(),
            },
            Surface::Cylinder(c) => Self::Round {
                o: c.frame().origin() - at,
                z: c.frame().z().as_vec(),
                r: c.radius().mm(),
                k: 0.0,
                sign: c.sense().sign(),
            },
            // its heights go along the axis its sense gives
            Surface::Cone(c) => Self::Round {
                o: c.frame().origin() - at,
                z: c.frame().z().as_vec() * c.sense().sign(),
                r: c.radius().mm(),
                k: c.slope(),
                sign: c.sense().sign(),
            },
            Surface::Sphere(c) => Self::Sphere {
                o: c.frame().origin() - at,
                r: c.radius().mm(),
                sign: c.sense().sign(),
            },
            _ => return None,
        })
    }

    /// The same surface with its normal the other way.
    pub(super) fn turned(mut self) -> Self {
        match &mut self {
            Self::Plane { n, .. } => *n = -*n,
            Self::Round { sign, .. } | Self::Sphere { sign, .. } => *sign = -*sign,
        }
        self
    }

    /// The radius of a cylinder or a sphere, which the ball's has to be under.
    fn width(&self) -> Option<f64> {
        match *self {
            Self::Round { r, k, .. } => (k == 0.0).then_some(r),
            Self::Sphere { r, .. } => Some(r),
            Self::Plane { .. } => None,
        }
    }

    /// The same surface with its origin `by` further from the frame's: `x` in the old frame is
    /// `x - by` in the new.
    pub(crate) fn moved(self, by: Vec3) -> Self {
        match self {
            Self::Plane { o, n } => Self::Plane { o: o + by, n },
            Self::Round { o, z, r, k, sign } => Self::Round {
                o: o + by,
                z,
                r,
                k,
                sign,
            },
            Self::Sphere { o, r, sign } => Self::Sphere { o: o + by, r, sign },
        }
    }

    /// The surface `d` along the normal.
    fn offset(self, d: f64) -> Self {
        match self {
            Self::Plane { o, n } => Self::Plane { o: o + n * d, n },
            Self::Round { o, z, r, k, sign } => {
                // out of the surface is `(1, -k) / sqrt(1 + k^2)` in (radius, height)
                let c = 1.0 / fmath::hypot(1.0, k);
                Self::Round {
                    o: o - z * (sign * d * k * c),
                    z,
                    r: r + sign * d * c,
                    k,
                    sign,
                }
            }
            Self::Sphere { o, r, sign } => Self::Sphere {
                o,
                r: r + sign * d,
                sign,
            },
        }
    }

    /// The implicit form at `x`, and its gradient.
    fn form<T: Ring>(&self, x: [T; 3]) -> (T, [T; 3]) {
        let v = |v: Vec3| [T::lift(v.x), T::lift(v.y), T::lift(v.z)];
        let dot = |a: [T; 3], b: [T; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let from = |o: Vec3| {
            let o = v(o);
            [x[0] - o[0], x[1] - o[1], x[2] - o[2]]
        };
        let two = T::lift(2.0);
        match *self {
            Self::Plane { o, n } => (dot(from(o), v(n)), v(n)),
            Self::Round { o, z, r, k, .. } => {
                let (w, z) = (from(o), v(z));
                let h = dot(w, z);
                let rho = T::lift(r) + T::lift(k) * h;
                let along = h + T::lift(k) * rho;
                let g = |i: usize| match (w.get(i), z.get(i)) {
                    (Some(&w), Some(&z)) => two * (w - z * along),
                    _ => T::lift(f64::NAN),
                };
                (dot(w, w) - h * h - rho * rho, [g(0), g(1), g(2)])
            }
            Self::Sphere { o, r, .. } => {
                let w = from(o);
                let r = T::lift(r);
                (dot(w, w) - r * r, w.map(|w| two * w))
            }
        }
    }

    /// The unit normal of the surface through `x` of the same form; `None` on the axis or the
    /// centre, and on a cone's other nappe.
    pub(crate) fn normal(&self, x: Vec3) -> Option<Vec3> {
        let sign = match *self {
            Self::Plane { n, .. } => return Some(n),
            Self::Round {
                o, z, r, k, sign, ..
            } => {
                if !(r + k * z.dot(x - o) > 0.0) {
                    return None;
                }
                sign
            }
            Self::Sphere { sign, .. } => sign,
        };
        let (_, [x, y, z]) = self.form([x.x, x.y, x.z]);
        Some(Vec3::new(x, y, z).normalized()?.as_vec() * sign)
    }
}

/// A face's surface about the corner's vertex, as the ball's centre is solved on it: a
/// [`Quadric`], or a torus (row `PF1144`). The ball touching a torus and two other faces
/// is found as with a quadric (its offset by the ball's radius is the torus of the tube's
/// radius moved by it), so the corner is the same exact sphere, where the pin, whose
/// `classify_ball` takes no torus, fills an N-sided hole.
#[derive(Debug, Clone, Copy)]
enum Support {
    Quadric(Quadric),
    /// The torus about `o` along the unit `z`, its tube of radius `minor` about the circle
    /// of radius `major`; its normal points out of the tube for `sign = 1`.
    Torus {
        o: Vec3,
        z: Vec3,
        major: f64,
        minor: f64,
        sign: f64,
    },
}

impl Support {
    fn of(s: &Surface, at: Point3) -> Option<Self> {
        match s {
            Surface::Torus(t) => Some(Self::Torus {
                o: t.frame().origin() - at,
                z: t.frame().z().as_vec(),
                major: t.major().mm(),
                minor: t.minor().mm(),
                sign: t.sense().sign(),
            }),
            _ => Quadric::of(s, at).map(Self::Quadric),
        }
    }

    fn turned(self) -> Self {
        match self {
            Self::Quadric(q) => Self::Quadric(q.turned()),
            Self::Torus {
                o,
                z,
                major,
                minor,
                sign,
            } => Self::Torus {
                o,
                z,
                major,
                minor,
                sign: -sign,
            },
        }
    }

    /// Whether a ball of radius `r` rolls on it, by the approximation tolerance `tol`: a
    /// cylinder or a sphere wider than the ball, a torus whose tube is wider than the ball and
    /// whose offset by `by` (the ball's centre's) keeps a tube narrower than its circle.
    fn holds(&self, r: f64, by: f64, tol: f64) -> bool {
        match *self {
            Self::Quadric(q) => q.width().is_none_or(|w| w > r + tol),
            Self::Torus {
                major, minor, sign, ..
            } => {
                let tube = minor + sign * by;
                minor > r + tol && tube > tol && tube < major - tol
            }
        }
    }

    fn offset(self, d: f64) -> Self {
        match self {
            Self::Quadric(q) => Self::Quadric(q.offset(d)),
            Self::Torus {
                o,
                z,
                major,
                minor,
                sign,
            } => Self::Torus {
                o,
                z,
                major,
                minor: minor + sign * d,
                sign,
            },
        }
    }

    /// The implicit form at `x`, and its gradient: a torus's
    /// `(|w|^2 + R^2 - rho^2)^2 - 4 R^2 (|w|^2 - h^2)`, positive out of the tube.
    fn form<T: Ring>(&self, x: [T; 3]) -> (T, [T; 3]) {
        match *self {
            Self::Quadric(q) => q.form(x),
            Self::Torus {
                o, z, major, minor, ..
            } => {
                let w = [
                    x[0] - T::lift(o.x),
                    x[1] - T::lift(o.y),
                    x[2] - T::lift(o.z),
                ];
                let z = [T::lift(z.x), T::lift(z.y), T::lift(z.z)];
                let dot = |a: [T; 3], b: [T; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
                let (q, h) = (dot(w, w), dot(w, z));
                let rr = T::lift(major * major);
                let s = q + rr - T::lift(minor * minor);
                let four = T::lift(4.0);
                let eight = T::lift(8.0);
                let g = |i: usize| match (w.get(i), z.get(i)) {
                    (Some(&w), Some(&z)) => four * s * w - eight * rr * (w - h * z),
                    _ => T::lift(f64::NAN),
                };
                (s * s - four * rr * (q - h * h), [g(0), g(1), g(2)])
            }
        }
    }

    /// The unit normal of the surface through `x` of the same form; `None` where the form has
    /// no gradient (a torus's circle).
    fn normal(&self, x: Vec3) -> Option<Vec3> {
        match *self {
            Self::Quadric(q) => q.normal(x),
            Self::Torus { sign, .. } => {
                let (_, [x, y, z]) = self.form([x.x, x.y, x.z]);
                Some(Vec3::new(x, y, z).normalized()?.as_vec() * sign)
            }
        }
    }
}

/// The point where the three surfaces meet by the origin, the corner's vertex (module docs).
fn centre(of: &[Quadric; 3]) -> Option<Vec3> {
    let planes = of.iter().filter_map(|q| match *q {
        Quadric::Plane { o, n } => Some((n, n.dot(o))),
        _ => None,
    });
    let planes: Vec<(Vec3, f64)> = planes.collect();
    let &[(n0, h0), (n1, h1), ..] = planes.as_slice() else {
        return proved(&of.map(Support::Quadric)).map(|(c, _)| c);
    };
    // the two planes' line, from its point nearest the origin
    let d = n0.cross(n1).normalized()?.as_vec();
    let s = n0.cross(n1).dot(d);
    let p = (n1.cross(d) * h0 + d.cross(n0) * h1) * (1.0 / s);
    if let Some(&(n2, h2)) = planes.get(2) {
        let along = n2.dot(d);
        return (along != 0.0).then(|| p + d * ((h2 - n2.dot(p)) / along));
    }
    let round = of.iter().find(|q| !matches!(q, Quadric::Plane { .. }))?;
    // the form along the line, `a t^2 + 2 b t + c`
    let (a, b, c) = match *round {
        Quadric::Plane { .. } => return None,
        Quadric::Round { o, z, r, k, .. } => {
            let w = p - o;
            let (dz, h) = (d.dot(z), w.dot(z));
            let rho = r + k * h;
            (
                1.0 - dz * dz * (1.0 + k * k),
                w.dot(d) - dz * (h + k * rho),
                w.dot(w) - h * h - rho * rho,
            )
        }
        Quadric::Sphere { o, r, .. } => {
            let w = p - o;
            (1.0, w.dot(d), w.dot(w) - r * r)
        }
    };
    // the root nearer the origin, without cancellation: the line's point is the nearest to
    // the origin, so it is the smaller root
    let disc = b * b - a * c;
    if !(disc >= 0.0) {
        return None;
    }
    let q = -(b + disc.sqrt().copysign(b));
    let t = if q == 0.0 { 0.0 } else { c / q };
    t.is_finite().then(|| p + d * t)
}

/// [`centre`] by Newton's method from the origin, where Krawczyk's test proves the root, and
/// the box the test proves it in.
fn proved(of: &[Support; 3]) -> Option<(Vec3, [Ivl; 3])> {
    // the three values, and the columns of their gradients' matrix
    fn system<T: Ring>(of: &[Support; 3], x: [T; 3]) -> ([T; 3], [[T; 3]; 3]) {
        let [(f0, g0), (f1, g1), (f2, g2)] = [of[0].form(x), of[1].form(x), of[2].form(x)];
        (
            [f0, f1, f2],
            [
                [g0[0], g1[0], g2[0]],
                [g0[1], g1[1], g2[1]],
                [g0[2], g1[2], g2[2]],
            ],
        )
    }
    let Ok(root) = newton([0.0; 3], |x| Ok::<_, Infallible>(Some(system(of, x))));
    let x = root?;
    let inverse = system(of, x).1.inverse_of_columns()?;
    let Ok(held) = krawczyk_region(
        x,
        inverse,
        |y: [Ivl; 3]| Ok::<_, Infallible>(Some(system(of, y).0)),
        |y| Ok(Some(system(of, y).1)),
    );
    held.map(|h| (Vec3::new(x[0], x[1], x[2]), h.root))
}

/// Whether the sphere or plane `of` (an offset, about the vertex) holds every point of `root`
/// within `tol`: for a sphere the distance from its centre less its radius, for a plane the
/// distance from it, over the box, in `[-tol, tol]` (the pin's `sphere_offset_contains_root`;
/// about the vertex, so a part far from the origin does not widen the box before the centre is
/// taken off). Any other: `false`.
fn holds_root(of: &Quadric, root: [Ivl; 3], tol: f64) -> bool {
    let gap = match *of {
        Quadric::Sphere { o, r, .. } => {
            // the squares of an interval, `[0, mag²]` where it holds 0
            let square = |x: Ivl| Ivl::new(x.mig() * x.mig(), x.mag() * x.mag());
            let [x, y, z] = root;
            let d = |x: Ivl, o: f64| square(x - Ivl::from(o));
            (d(x, o.x) + d(y, o.y) + d(z, o.z)).sqrt() - Ivl::from(r)
        }
        Quadric::Plane { .. } => of.form(root).0,
        Quadric::Round { .. } => return false,
    };
    gap.lo >= -tol && gap.hi <= tol
}

/// Solves the corner at `v` where it is this module's: trims each round's rails at the ball's
/// feet, ends each round on its arc of the ball, and gives the sphere between them. `None`
/// where it is [`super::ball`]'s own.
///
/// # Errors
///
/// [`CornerError::NoBall`] where no ball is found (module docs); [`CornerError::Apart`] where a
/// rail's run passes a foot by more than `reach`; those of the trims and of the ribs; as
/// [`takes`].
#[allow(clippy::too_many_arguments)]
pub(super) fn solve(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    all: &mut [Vec<crate::BlendFace>],
    v: VertexId,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<CornerFace>, CornerError> {
    let corner = plan.corners().iter().find(|c| c.vertex() == v);
    let found = corner.and_then(|c| Faces::of(body, plan, asks, c, budget, stop));
    let Some(found) = found.transpose()? else {
        return Ok(None);
    };
    let at: Vec<At> = ends_at(all, v);
    let point = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let (c, feet) = found.ball().ok_or(CornerError::NoBall)?;
    let (centre, r) = (point + c, found.by.abs());
    let faces = found.faces();
    let foot = |f: FaceId| {
        faces
            .clone()
            .zip(&feet)
            .find_map(|(g, p)| (g == f).then_some(point + *p))
            .ok_or(CornerError::Faces)
    };
    let dirs: Vec<Vec3> = feet.iter().map(|p| *p - c).collect();
    let sphere = sphere_on(centre, r, &dirs)?;
    let laws = corner.is_some_and(|k| !equal_sizes(plan, asks, k.blended()));
    let mut ribs = Vec::with_capacity(at.len());
    for (slot, &x) in at.iter().enumerate() {
        let f = face_at(all, x)?;
        let (surface, edge) = (f.surface.clone(), f.lead());
        let net = f.exact.is_none();
        let ends = [foot(f.rails[0].face)?, foot(f.rails[1].face)?];
        for (rail, want) in f.rails.iter_mut().zip(ends) {
            if net {
                crate::turn::trim_net_to(body, rail, x.2, want, reach, res, edge, budget, stop)?;
            } else {
                crate::turn::trim_exact_to(
                    body, &surface, rail, x.2, want, reach, res, edge, budget, stop,
                )?;
            }
        }
        let (curve, over) = if laws {
            // the circle a ball of a changing radius touches its round along (module docs)
            let axis = Leg::of(body, plan, asks, edge, v)
                .and_then(|l| l.path(c, ends.map(|p| p - point), found.tol))
                .ok_or(CornerError::Shape)?;
            let along = 0.5 * ((ends[0] - centre) + (ends[1] - centre)).dot(axis);
            let middle = centre + axis * along;
            arc(middle, axis, (ends[0] - middle).length(), ends[0], ends[1])?
        } else {
            let axis = (ends[0] - centre)
                .cross(ends[1] - centre)
                .normalized()
                .ok_or(CornerError::Shape)?
                .as_vec();
            arc(centre, axis, r, ends[0], ends[1])?
        };
        ribs.push((
            slot,
            scx_surface::pcurve_of(&curve, &sphere, over, res).map_err(CornerError::Pcurve)?,
        ));
        let rib = if net {
            crate::turn::rib_on_net(f, &curve, over, res, budget, stop)?
        } else {
            super::rib_on(f, &curve, over, res)?
        };
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib,
            };
        }
    }
    let like = at.first().copied().ok_or(CornerError::Faces)?;
    Ok(Some(CornerFace {
        vertex: v,
        surface: sphere,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: Vec::new(),
        seams: Vec::new(),
        pole: false,
    }))
}

#[cfg(test)]
mod tests;
