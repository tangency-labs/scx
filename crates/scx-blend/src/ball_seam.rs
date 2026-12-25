// Written for solidcorex. Apache-2.0.
//! Where a ball's own seam at a corner is no edge of it (rows `PF7447`, `PF7490`).
//!
//! The seam of a ball's face runs from the face's boundary to a pole, with the face on both its
//! sides. A round's rail crosses it as it crosses any edge, and it is left where it is, but in three
//! places, all read from the body before anything is drawn:
//!
//! - **The corner is itself on a pole** ([`at_pole`]). Every meridian ends there, so the seam has no
//!   direction of its own to be crossed in: the same corner has it along one of its edges, or
//!   between two, or out over the ball, as the chart was laid.
//! - **The pole it runs to is inside the band** one round takes off the ball, at a vertex where the
//!   ball's boundary runs on smoothly and both its edges there are that round's ([`in_band`]). The
//!   rail passes beyond the pole and never meets the seam. A closed edge's vertex has the same rule
//!   ([`crate::short_seam`], the pin's `seams_short_of_rails`).
//! - **The seam runs on along an asked arc**, both on one stored circle ([`along`]). The rail runs
//!   beside the two and does not cross them. A seam near that circle and not on it is crossed.
//!
//! There the corner reads its edges without the seam ([`parted`]). The blend is built so, and the
//! seam is laid again on the ball's own line at its longitude, from the pole to where it first
//! meets the face's new boundary ([`crate::insert`]'s `pole_seat`): nothing of the ball is turned,
//! and the seam is cut where it crosses the blend, whichever edge that is. Where the blend takes
//! the pole too, the seam goes with it.
//!
//! The seam at a corner on a pole may run to the other one. The two are read apart: the pole
//! at the corner stays on the face's boundary where an edge of the face runs on over it, or comes to
//! lie inside, or goes.
//!
//! A ball held as a net is read in the second place only, where the pole and the seam go and nothing
//! is laid again on the net; the net is proved a ball first, and the band is asked by the net's own
//! normals beside the pole ([`touch_of`], row `PF5973`).
//!
//! **Not these.** The vertex of a closed edge or of a closed chain is no corner: the seam there is
//! read by [`crate::short_seam`]. A seam cut short of its pole by another edge of the body, and
//! the seams of other surfaces, stay the corner's edges.

use scx_algo::bernstein::Bounded3;
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Boundary, NurbsSurface};
use scx_surface::{RecognizeKinds, Surface, recognize_kinds};

use crate::plan::Reach;

/// A ball's own seam that ends at a corner, and what it is laid again from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct BallSeam {
    pub(crate) seam: EdgeId,
    /// The ball's face, on both its sides.
    pub(crate) face: FaceId,
    /// The vertex on the pole it runs to.
    pub(crate) pole: VertexId,
    /// The pole's collapsed edges, all on `face`.
    pub(crate) collapsed: Vec<EdgeId>,
    /// Where the corner itself is on the other pole: that pole's collapsed edges on `face`.
    pub(crate) here: Option<Vec<EdgeId>>,
}

/// `seam`, an edge at the end `v` of the asked `edge`, as a ball's own seam that is no edge of that
/// end: `v` on the ball's pole, or the seam along `edge` ([`along`]); `None` where it is not one.
pub(crate) fn at_end(body: &Brep, v: VertexId, seam: EdgeId, edge: EdgeId) -> Option<BallSeam> {
    own(body, v, seam).filter(|s| s.here.is_some() || along(body, v, s, edge))
}

/// Whether `seam` runs on from `edge` past its end `v`, both arcs of one circle: centre, radius and
/// plane equal as stored, the plane's normal either way.
#[allow(clippy::float_cmp)]
fn along(body: &Brep, v: VertexId, s: &BallSeam, edge: EdgeId) -> bool {
    let seam = s.seam;
    // a net's seam would have to be laid again beside the rail
    if !(body.face(s.face)).is_some_and(|f| matches!(f.surface(), Surface::Sphere(_))) {
        return false;
    }
    let circle = |e: EdgeId| match body.edge(e)?.shape() {
        EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(c),
            ..
        } => Some((c.frame().origin(), c.radius().mm(), c.frame().z().as_vec())),
        _ => None,
    };
    let (Some((o, r, z)), Some((p, q, w))) = (circle(seam), circle(edge)) else {
        return false;
    };
    o == p && r == q && (z == w || z == -w) && crate::plan::continues_at(body, edge, seam, v)
}

/// `seam`, an edge at `v`, as a ball's own seam from there to a pole; `None` where it is not one.
fn own(body: &Brep, v: VertexId, seam: EdgeId) -> Option<BallSeam> {
    let edge = body.edge(seam)?;
    let mut fins = edge.fins();
    let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
        return None;
    };
    let face = a.face;
    if b.face != face || !matches!(edge.shape(), EdgeShape::Curve { .. }) {
        return None;
    }
    let f = body.face(face)?;
    let zone = body.resolution().zone().mm();
    // a net's pole by its line, a collapsed edge of the face: which net is a ball, and so whether
    // its seam is a ball's, is asked last, by [`in_band`]
    let on_pole = |w: &scx_brep::Vertex<'_>| match f.surface() {
        Surface::Sphere(ball) => {
            let at = w.point();
            ball.poles().iter().any(|p| p.point.distance(at) <= zone)
        }
        Surface::Nurbs(_) => w
            .edges()
            .any(|e| matches!(e.shape(), EdgeShape::Collapsed) && e.fins().any(|x| x.face == face)),
        _ => false,
    };
    let (near, far) = match [edge.start(), edge.end()] {
        [s, e] if s.id() == v => (s, e),
        [s, e] if e.id() == v => (e, s),
        _ => return None,
    };
    if !on_pole(&far) {
        return None;
    }
    let mut collapsed = Vec::new();
    for e in far.edges().filter(|e| e.id() != seam) {
        let own = matches!(e.shape(), EdgeShape::Collapsed) && e.fins().all(|x| x.face == face);
        if !own {
            return None;
        }
        collapsed.push(e.id());
    }
    if collapsed.is_empty() {
        return None;
    }
    // no seam is laid to a pole inside a net: only a seam that goes with its pole is taken off one
    let net = matches!(f.surface(), Surface::Nurbs(_));
    if net && on_pole(&near) {
        return None;
    }
    let here = on_pole(&near).then(|| {
        let at = near
            .edges()
            .filter(|e| matches!(e.shape(), EdgeShape::Collapsed));
        at.filter(|e| e.fins().all(|x| x.face == face))
            .map(scx_brep::Edge::id)
            .collect()
    });
    Some(BallSeam {
        seam,
        face,
        pole: far.id(),
        collapsed,
        here,
    })
}

/// Whether the pole `s` runs to from `v` lies inside the band one round takes off the ball, the
/// ball's boundary running on smoothly through `v`. `rolls` is the round each edge at `v` is
/// covered by, asked or a wrap's.
///
/// The edges of the ball's face at `v` are then two, one the other's tangent, and both have to be
/// covered, by rounds of one constant radius: beside an edge that is not asked nothing is taken
/// off, and of two sizes neither says where the other's rail runs. The band beside one
/// is where the round's ball, touching the ball's face, reaches past the face across that edge
/// ([`crate::short_seam::ball_off`], the closed edge's rule: a plane or a cylinder, in closed form);
/// it is asked at the pole, strictly between the planes square to the edge at its ends. The rail,
/// where that ball just touches, then passes beyond the pole. The ball has to reach on both sides
/// of the ball's face, so whichever way the edge bends, and by more than the zone: at the band's
/// rim, and against any other surface, the seam stays an edge.
fn in_band(
    body: &Brep,
    v: VertexId,
    s: &BallSeam,
    rolls: impl Fn(EdgeId) -> Option<Reach>,
) -> bool {
    let Some(at) = body.vertex(v) else {
        return false;
    };
    let beside: Vec<_> = at
        .edges()
        .filter(|e| e.id() != s.seam && !matches!(e.shape(), EdgeShape::Collapsed))
        .filter(|e| e.fins().any(|f| f.face == s.face))
        .collect();
    let [a, b] = beside[..] else {
        return false;
    };
    // no ball, no band known: a chamfer's, a net's section
    let ball = |e: &scx_brep::Edge<'_>| rolls(e.id()).and_then(Reach::ball);
    let Some(size) = ball(&a).filter(|&r| ball(&b) == Some(r)) else {
        return false;
    };
    if !crate::plan::continues_at(body, a.id(), b.id(), v) {
        return false;
    }
    let Some(pole) = body.vertex(s.pole).map(scx_brep::Vertex::point) else {
        return false;
    };
    // the pole between the edge's ends, each seen along the edge from it
    let beside = |e: &scx_brep::Edge<'_>| {
        [e.start(), e.end()].into_iter().all(|w| {
            crate::runout::leaving(body, e.id(), w.id())
                .is_some_and(|d| (pole - w.point()).dot(d) > 0.0)
        })
    };
    if ![a, b].iter().any(beside) {
        return false;
    }
    let zone = body.resolution().zone().mm();
    let Some(touch) = body
        .face(s.face)
        .and_then(|f| touch_of(f, pole, size, zone))
    else {
        return false;
    };
    [a, b].iter().any(|e| {
        beside(e)
            && e.fins().filter(|f| f.face != s.face).any(|f| {
                body.face(f.face)
                    .is_some_and(|g| touch.reaches(g.surface(), pole, size, zone))
            })
    })
}

/// Where a round's ball touching a ball's face at its pole has its centre: from the pole along `out`,
/// either way, by the ball's radius, to within `off` (mm).
#[derive(Debug, Clone, Copy)]
struct Touch {
    out: Vec3,
    off: f64,
}

impl Touch {
    /// Whether the round's ball of radius `size` at `pole` reaches past `g` on both sides of the face,
    /// by more than the zone, wherever within `off` its centre is: a point's distance from `g`
    /// changes by no more than the point moves.
    fn reaches(&self, g: &Surface, pole: Point3, size: f64, zone: f64) -> bool {
        [self.out, -self.out].into_iter().all(|m| {
            crate::short_seam::ball_off(g, pole, m, size, zone)
                .is_some_and(|d| d + self.off < size - zone)
        })
    }
}

/// How a round's ball of radius `size` touches `f` at its `pole`: a ball's own face along its radius,
/// a net proved to be a ball's along the net's own normals ([`touch_beside`]), promotion on or off
/// (the net stays the face's surface; it is asked only where its pole goes). `None` for any other
/// surface, where [`PIECES`] do not prove the net a ball's within the zone over the whole face, and
/// where its normals are not bounded: the seam then stays an edge.
// perf: one certificate and one strip of the net, for a net's pole beside a smooth joint of one
// round's edges
fn touch_of(f: Face<'_>, pole: Point3, size: f64, zone: f64) -> Option<Touch> {
    match f.surface() {
        Surface::Sphere(ball) => {
            let out = *(pole - ball.frame().origin()).normalized()?;
            Some(Touch { out, off: 0.0 })
        }
        s @ Surface::Nurbs(net) => {
            // what the face runs past an open end by, a rounding at its pole, is charged
            let (over, past) = f.net_cover_past()?;
            let points = Extent3d::hull(net.points().points().iter().map(|&p| Point3::from(p)))?;
            let room = zone - past * points.size().length() * (1.0 + 1e-12);
            (room > 0.0 && is_ball(s, &over, room))
                .then(|| touch_beside(net, pole, size, zone))
                .flatten()
        }
        _ => None,
    }
}

/// Whether `s` is proved within `zone` of a ball over `over`. That bounds where its points lie and
/// not which way they face: a net may lean beside its pole by far more than the zone over the
/// ball's radius, and [`touch_beside`] reads that. The side the net's normals take there may be left
/// unproved: [`Touch::reaches`] asks both.
fn is_ball(s: &Surface, over: &Extent2d, zone: f64) -> bool {
    let Some(acc) = Accuracy::new(Length::from_mm(zone)) else {
        return false;
    };
    let mut budget = Budget::new(PIECES);
    let kinds = RecognizeKinds::UpToCylinder;
    matches!(
        recognize_kinds(s, over, acc, kinds, &mut budget, &Stop::new()),
        Ok(Some(r)) if r.deviation <= acc.length() && matches!(r.surface, Surface::Sphere(_))
    )
}

/// The most pieces of a net [`is_ball`] reads: a ball's own net is proved on its first few.
const PIECES: u64 = 1 << 10;

/// How a round's ball of radius `size` touches `net` round `pole`, by the net's own normals.
///
/// A row that is one point to rounding has no normal to speak of on it, so they are read on an
/// iso-line a little way in, every span of it ([`scx_nurbs_surface::NurbsSurface::beside_pole`]).
/// `out` is the middle of them, and `off` holds how far the line's points lie from the pole and how
/// far the normals turn from `out`, over the radius. So where [`Touch::reaches`] holds, the round's
/// ball reaches past the other face from every point of a line that goes round the pole: the rail,
/// where that ball just touches, does not cross the line, and passes beyond the pole.
///
/// `None` where not just one side of the net is at `pole` within `zone`, and where the normals are
/// not bounded within a quarter turn.
fn touch_beside(net: &NurbsSurface<3>, pole: Point3, size: f64, zone: f64) -> Option<Touch> {
    let (lo, hi) = (net.domain().min(), net.domain().max());
    let mut sides = [
        (Boundary::UMin, [[lo.x, lo.y], [lo.x, hi.y]]),
        (Boundary::UMax, [[hi.x, lo.y], [hi.x, hi.y]]),
        (Boundary::VMin, [[lo.x, lo.y], [hi.x, lo.y]]),
        (Boundary::VMax, [[lo.x, hi.y], [hi.x, hi.y]]),
    ]
    .into_iter()
    .filter(|(_, ends)| {
        ends.iter().all(|&uv| {
            let from = [(uv[0], lo.x), (uv[1], lo.y)].map(|(x, low)| {
                if x > low {
                    Approach::Below
                } else {
                    Approach::Above
                }
            });
            net.point(uv, from)
                .is_ok_and(|p| Point3::from(p).distance(pole) <= zone)
        })
    })
    .map(|(side, _)| side);
    let (Some(side), None) = (sides.next(), sides.next()) else {
        return None;
    };
    let pieces: Vec<_> = net
        .beside_pole(side, pole.to_array(), 0.0)
        .ok()?
        .collect::<Result<_, _>>()
        .ok()?;
    let vectors = |b: &Bounded3| -> Vec<Vec3> {
        let [x, y, z] = [&b.x, &b.y, &b.z].map(|c| c.f.coefficients());
        let xy = x.iter().zip(y).zip(z);
        xy.map(|((&x, &y), &z)| Vec3::new(x, y, z)).collect()
    };
    let error = |b: &Bounded3| Vec3::new(b.x.err, b.y.err, b.z.err).length();
    let middle = pieces.iter().flat_map(|p| vectors(&p.normals));
    let out = *middle.fold(Vec3::ZERO, |sum, n| sum + n).normalized()?;
    // a few roundings of each figure below
    let pad = 1.0 + 64.0 * f64::EPSILON;
    let (mut away, mut turn) = (0.0_f64, 0.0_f64);
    for p in &pieces {
        let least = p.weight.f.min_coefficient() - p.weight.err;
        let err = error(&p.points);
        for x in vectors(&p.points) {
            let d = (x.length() + err) * pad / least;
            // a weight not positive, and no number, bound nothing
            if !(least > 0.0 && d.is_finite()) {
                return None;
            }
            away = away.max(d);
        }
        // a mean of vectors within a cone about `out` is in it
        let err = error(&p.normals);
        for n in vectors(&p.normals) {
            let (along, size) = (n.dot(out), n.length());
            let along = along - err - 64.0 * f64::EPSILON * size;
            let across = n.cross(out).length() + err + 64.0 * f64::EPSILON * size;
            if !(along > 0.0 && across.is_finite()) {
                return None;
            }
            turn = turn.max(across / along * pad);
        }
    }
    // a unit vector turned by an angle moves by less than the angle's tangent
    Some(Touch {
        out,
        off: (away + size * turn) * pad,
    })
}

/// `seam` at `v` as a ball's own seam that is no edge there for the rounds `asked` there, each edge
/// with its own (module docs).
fn no_edge(body: &Brep, v: VertexId, seam: EdgeId, asked: &[(EdgeId, Reach)]) -> Option<BallSeam> {
    let rolls = |e| asked.iter().find(|a| a.0 == e).map(|a| a.1);
    own(body, v, seam).filter(|s| {
        s.here.is_some()
            || asked.iter().any(|&(e, _)| along(body, v, s, e))
            || in_band(body, v, s, rolls)
    })
}

/// `seam` at `v` as a ball's own seam that is no edge of an arc wrapped there: `v` on the ball's
/// pole, or the pole inside the band of the round that `rolls` over both edges beside it, the
/// wrap's own pieces among them.
fn no_edge_of_wrap(
    body: &Brep,
    v: VertexId,
    seam: EdgeId,
    rolls: impl Fn(EdgeId) -> Option<Reach>,
) -> Option<BallSeam> {
    own(body, v, seam).filter(|s| s.here.is_some() || in_band(body, v, s, rolls))
}

/// The corner `v`'s `others`, its edges besides the asked ones, parted into those that are and
/// the balls' own seams among them that are not, for the rounds `asked` ([`no_edge`]).
pub(crate) fn parted(
    body: &Brep,
    v: VertexId,
    others: Vec<EdgeId>,
    asked: &[(EdgeId, Reach)],
) -> (Vec<EdgeId>, Vec<BallSeam>) {
    let mut seams = Vec::new();
    let mut rest = Vec::with_capacity(others.len());
    for x in others {
        match no_edge(body, v, x, asked) {
            Some(s) => seams.push(s),
            None => rest.push(x),
        }
    }
    (rest, seams)
}

/// The edges a wrap of a round of `reach` about `edge` covers: those that are one with it but for the
/// balls' own seams that end between them, `edge` among them, in no order. At each vertex between
/// two, nothing else ends, and neither is `asked`: an asked edge has its own round.
pub(crate) fn run(
    body: &Brep,
    edge: EdgeId,
    reach: Reach,
    asked: impl Fn(EdgeId) -> bool,
) -> Vec<EdgeId> {
    let mut run = vec![edge];
    let mut i = 0;
    while let Some(&x) = run.get(i) {
        i += 1;
        for v in body.edge(x).map_or_default(|e| e.ends().to_vec()) {
            let Some(at_v) = body.vertex(v) else {
                continue;
            };
            let mut seams = false;
            let mut rest = Vec::new();
            for e in at_v.edges() {
                let e = (e.id(), matches!(e.shape(), EdgeShape::Collapsed));
                if e.0 == x || e.1 {
                    continue;
                }
                let rolls = |e| (!asked(e)).then_some(reach);
                if no_edge_of_wrap(body, v, e.0, rolls).is_some() {
                    seams = true;
                } else {
                    rest.push(e.0);
                }
            }
            if let ([next], true) = (&rest[..], seams)
                && !asked(*next)
                && !run.contains(next)
            {
                run.push(*next);
            }
        }
    }
    run
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_nurbs_surface::ParamAxis;
    use scx_surface::{Plane, Sphere};

    const ZONE: f64 = 1e-5;

    /// A ball of radius 2 as a net all round, its pole at `(x, 0, 2)`, with the row of points beside
    /// the pole moved by `lean`, which is given each one from the pole. The row is of a span
    /// 0.1 mm long, whose other end stays on the ball.
    fn ball(x: f64, lean: impl Fn(Vec3) -> Vec3) -> (NurbsSurface<3>, Point3, Extent2d) {
        let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let ball = Sphere::new(at, Length::from_mm(2.0), Sense::Forward).unwrap();
        let s = Surface::Sphere(ball);
        let turn = s.domain().u.period().unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, turn, 1.0).unwrap();
        let pole = ball.poles()[1].point;
        let cut = 1.0 - 0.1 / (2.0 * core::f64::consts::PI);
        let net = ball.to_nurbs(&over).unwrap();
        let net = net.insert_knot(ParamAxis::V, cut, 2).unwrap();
        let n = net.points().rows().next().unwrap().len();
        let mut k = 0;
        let points = net.points().map(|p| {
            k += 1;
            let p = Point3::from(*p);
            let beside = k % n == n - 1;
            (if beside { p + lean(p - pole) } else { p }).to_array()
        });
        let (u, v) = (net.knot_vector(ParamAxis::U), net.knot_vector(ParamAxis::V));
        let net = NurbsSurface::new(u.clone(), v.clone(), points, net.weights().cloned()).unwrap();
        (net, pole, over)
    }

    /// Whether the net is proved a ball's, and whether a round of radius 1 beside the wall `x = 0`
    /// takes its pole.
    fn asked(net: &NurbsSurface<3>, pole: Point3, over: &Extent2d) -> (bool, bool) {
        let wall = Surface::Plane(Plane::new(
            Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap(),
        ));
        let touch = touch_beside(net, pole, 1.0, ZONE);
        let s = Surface::Nurbs(net.clone().into());
        (
            is_ball(&s, over, ZONE),
            touch.is_some_and(|t| t.reaches(&wall, pole, 1.0, ZONE)),
        )
    }

    /// t2's 1294V: the pole 0.99998 from a wall, a round of radius 1, the zone 1e-5. Along the ball's
    /// radius the round's centre stands 0.99998 from the wall, inside the band by the zone. A net
    /// turned by 3e-5 beside its pole is as much a ball within the zone, and its round's centre
    /// stands at 1.00001 on one side: the band does not take the pole. So with normals 3e-5 off
    /// all round, whose middle is the radius. An upright net's pole is taken 1e-5 farther in, by
    /// what its own normals turn over the line they are read on.
    #[test]
    fn a_net_leaning_beside_its_pole_is_asked_by_its_own_normals() {
        let (net, pole, over) = ball(0.99997, |_| Vec3::ZERO);
        assert_eq!(asked(&net, pole, &over), (true, true), "upright");
        let straight = touch_beside(&net, pole, 1.0, ZONE).unwrap();
        assert!(straight.off < 2e-5, "{straight:?}");
        let x = 0.99998;
        for tilt in [3e-5, -3e-5] {
            let (net, pole, over) = ball(x, |d| Vec3::Y.cross(d) * tilt);
            assert_eq!(asked(&net, pole, &over), (true, false), "leaning {tilt}");
            let t = touch_beside(&net, pole, 1.0, ZONE).unwrap();
            assert!((t.out.x / t.out.z - tilt).abs() < 1e-6, "{t:?}");
        }
        for rise in [3e-5, -3e-5] {
            let (net, pole, over) = ball(x, |d| Vec3::Z * (d.length() * rise));
            assert_eq!(asked(&net, pole, &over), (true, false), "a cone of {rise}");
            assert!(touch_beside(&net, pole, 1.0, ZONE).unwrap().off >= 2.9e-5);
        }
        // well inside the band the lean is paid for
        let (net, pole, over) = ball(0.99, |d| Vec3::Y.cross(d) * 3e-5);
        assert_eq!(asked(&net, pole, &over), (true, true), "leaning, inside");
        // and a pole elsewhere is not the net's
        assert!(touch_beside(&net, pole + Vec3::X, 1.0, ZONE).is_none());
    }
}
