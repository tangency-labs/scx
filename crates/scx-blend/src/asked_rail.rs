// Written for solidcorex. Apache-2.0.
//! Where the ask puts a rail, read before any rail is traced or fitted (row `PF6447`).
//!
//! Between two plane faces a round or chamfer of one size meets each face on a line beside
//! its edge, at a distance the ask and the wedge give: the setback asked, or
//! `r tan(b/2)` for a ball of radius `r`, `b` the angle between the outward normals (`r` itself
//! where the faces are square). Whether that line lies within the model's zone of another
//! edge of the face is then a question about the body and the size alone. It is answered in
//! exact arithmetic on the stored numbers ([`Expansion`]), or, where the wedge is not square,
//! on an enclosure of the distance a few roundings wide.
//!
//! The rail as built stands a few roundings off that line, on either side of it: a strip of
//! exactly one zone read off the curves was one zone less a rounding under `Proofs::Sample`
//! and one more under `Proofs::Prove`, two bodies for one ask. So the ask decides, and the
//! built curves are held to the ask: every point of the rail within [`NEAR`] of the zone (the
//! width a gap search at the zone ends at) of the line asked for.
//!
//! Both edges are proved straight first, by their control points: two points of an edge say
//! nothing of a bow between them. An edge exactly on its line is read to the last bit; one on
//! it to a rounding widens the distance by that rounding.
//!
//! A NURBS face's plane is that of the patch the face lies on, not of its whole net: a span
//! the face does not reach may go anywhere. Where the control points that make the patch are
//! exactly coplanar the wedge is read from them; else the plane is known to the rounding the
//! patch is proved flat to, and the distance is as wide as the planes that near allow.
//!
//! Anything else (a curved face or edge, a law, a chamfer by offsets or by an angle) is not read,
//! and its caller measures the curves.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Bracket, NEAR, Surface};

use crate::flat::{Halt, proved_patch};
use crate::{Chamfer, Size};

/// How the rail asked for stands to another edge of its face, over the run they share.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Asked {
    /// Within the zone of it all along: the rail is to be that edge.
    Within,
    /// Farther than the zone from it somewhere, or not told from that by the roundings of the
    /// stored numbers alone (an enclosure about the zone no wider than [`NEAR`] of it, row
    /// `PF7133`): a strip of the face is to stay. A strip is given up only where it is proved
    /// within the zone, and one kept is then no narrower than the zone less that share.
    Past,
    /// The enclosure of the distance holds the zone and is wider than that: not decided.
    Open(Bracket),
}

type Exact = [Expansion; 3];

fn exact(v: Vec3) -> Exact {
    [v.x, v.y, v.z].map(Expansion::of)
}

fn from_to(p: Point3, q: Point3) -> Exact {
    [(q.x, p.x), (q.y, p.y), (q.z, p.z)].map(|(a, b)| Expansion::difference(a, b))
}

fn dot([a, b, c]: &Exact, [x, y, z]: &Exact) -> Expansion {
    a.mul(x).add(&b.mul(y)).add(&c.mul(z))
}

fn cross([a, b, c]: &Exact, [x, y, z]: &Exact) -> Exact {
    [
        b.mul(z).sub(&c.mul(y)),
        c.mul(x).sub(&a.mul(z)),
        a.mul(y).sub(&b.mul(x)),
    ]
}

/// The length of `v`.
fn length(v: &Exact) -> Ivl {
    dot(v, v).enclosure().sqrt()
}

/// A normal of a face's plane, of any length and either sense.
#[derive(Debug)]
enum Normal {
    /// Of the plane the face lies on exactly.
    Exact(Exact),
    /// An enclosure of the normals of the planes the face is within a rounding of.
    Within([Ivl; 3]),
}

impl Normal {
    fn enclosure(&self) -> [Ivl; 3] {
        match self {
            Self::Exact(n) => n.each_ref().map(Expansion::enclosure),
            Self::Within(n) => *n,
        }
    }

    /// How far `v` reaches along the normal.
    fn reach(&self, v: &Exact) -> Ivl {
        match self {
            Self::Exact(n) => dot(n, v).enclosure() / length(n),
            Self::Within(n) => ivl_dot(n, &v.each_ref().map(Expansion::enclosure)) / ivl_length(n),
        }
    }
}

/// The cosine and the sine of the angle between two normals, and whether it is a right one
/// exactly.
fn angle(on: &Normal, off: &Normal) -> (Ivl, Ivl, bool) {
    if let (Normal::Exact(on), Normal::Exact(off)) = (on, off) {
        let (cos, lengths) = (dot(on, off), length(on) * length(off));
        let sin = length(&cross(on, off)) / lengths;
        return (cos.enclosure() / lengths, sin, cos.sign() == 0);
    }
    let (on, off) = (on.enclosure(), off.enclosure());
    let lengths = ivl_length(&on) * ivl_length(&off);
    let sin = ivl_length(&ivl_cross(&on, &off)) / lengths;
    (ivl_dot(&on, &off) / lengths, sin, false)
}

pub(crate) fn ivl_dot([a, b, c]: &[Ivl; 3], [x, y, z]: &[Ivl; 3]) -> Ivl {
    *a * *x + *b * *y + *c * *z
}

pub(crate) fn ivl_cross([a, b, c]: &[Ivl; 3], [x, y, z]: &[Ivl; 3]) -> [Ivl; 3] {
    [*b * *z - *c * *y, *c * *x - *a * *z, *a * *y - *b * *x]
}

pub(crate) fn ivl_length(v: &[Ivl; 3]) -> Ivl {
    (v[0].square() + v[1].square() + v[2].square()).sqrt()
}

/// What is known of the rail as built, held to where the ask puts it ([`stands`]).
#[derive(Debug, Clone, Copy)]
pub(crate) enum Built<'a> {
    /// One foot of it, before the rail is made.
    Foot(Point3),
    /// The rail over the run.
    Rail(&'a Curve, Extent1d),
}

/// How the rail of the edge `edge` on its face `face`, asked at `size`, stands to the edge
/// `beside` of the face, a curve over the run the two share. `None` where the ask does not
/// give the rail (module docs), where either edge is not proved straight, or where `built`
/// is farther than [`NEAR`] of the zone from where the ask puts it: the ask is not what was
/// built there.
///
/// # Errors
///
/// [`Halt`] where the budget runs out or the call is stopped.
pub(crate) fn stands(
    body: &Brep,
    (edge, face): (EdgeId, FaceId),
    size: &Size,
    built: Built<'_>,
    beside: (&Curve, Extent1d),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Asked>, Halt> {
    let zone = body.resolution().zone().mm();
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(None);
    };
    let ends = |(c, over): (&Curve, Extent1d)| [over.min(), over.max()].map(|t| c.point(t));
    let run = ends(beside);
    // the rail's middle too: it tells the wedge from its supplement ([`distance`])
    let feet = match built {
        Built::Foot(p) => [p; 3],
        Built::Rail(c, over) => {
            let [a, b] = ends((c, over));
            [c.point(over.mid()), a, b]
        }
    };
    let rounding = run
        .iter()
        .chain(&feet)
        .fold(size_of(curve.point(interval.mid())), |m, p| {
            m.max(size_of(*p))
        });
    let rounding = rounding_of_copies(rounding).mm();
    let (Some(from), Some(far)) = (
        line(curve, *interval, rounding),
        line(beside.0, beside.1, rounding),
    ) else {
        return Ok(None);
    };
    let (p, d) = (from.at, &from.along);
    let Some(other) = e.fins().map(|f| f.face).find(|f| *f != face) else {
        return Ok(None);
    };
    // perf: a NURBS face is proved a plane here, two proofs a run; a curve's gap, asked
    // after, costs more
    let mut normals = [face, other]
        .into_iter()
        .map(|f| normal(body, f, rounding, budget, stop));
    let (Some(on), Some(off)) = (
        normals.next().transpose()?.flatten(),
        normals.next().transpose()?.flatten(),
    ) else {
        return Ok(None);
    };
    let Some(at) = distance(size, face, (&on, &off), away(&p, d, feet[0]), zone) else {
        return Ok(None);
    };
    // how far a point stands off the face's own plane
    let lift = |q: Point3| on.reach(&from_to(p, q)).mag();
    // and off the line asked for, in the plane and across it
    let off_line = |q: Point3| hypot((away(&p, d, q) - at).mag(), lift(q));
    // a point's distance from a line is largest, along a chord, at one of its ends; the
    // rail stands off its own chord by its control points' distance at most
    let allowed = 0.5 * NEAR * zone;
    let held = feet.iter().all(|q| off_line(*q) <= allowed)
        && match built {
            Built::Foot(_) => true,
            Built::Rail(c, over) => c.line_within(over, allowed).is_some(),
        };
    let lifted = lift(run[0]).max(lift(run[1]));
    // read off an enclosed normal, a point in the plane is off it by the enclosure's width: a
    // point lifted by `h` is farther from the rail by `2h` at most than read in the plane
    let (room, at) = match on {
        Normal::Exact(_) => (rounding, at),
        Normal::Within(_) => (allowed, at + Ivl::new(-2.0 * lifted, 2.0 * lifted)),
    };
    if !held || lifted > room {
        return Ok(None);
    }
    let m = dot(d, d);
    let read = |q: Point3, at: Ivl| {
        let w = cross(&from_to(p, q), d);
        strip(&dot(&w, &w), &m, at, zone)
    };
    let parallel = cross(d, &far.along).iter().all(|c| c.sign() == 0);
    let stood = if from.exact && far.exact && parallel {
        // one distance all along: read at a stored point of the far edge's line
        [read(far.at, at); 2]
    } else {
        // both are straight, so they are farthest apart at an end of the run. The rounding
        // is the edges' own off their lines, and the run's ends' as evaluated
        let slack = 2.0 * rounding;
        run.map(|q| read(q, at + Ivl::new(-slack, slack)))
    };
    Ok(match stood {
        [Some(Asked::Past), _] | [_, Some(Asked::Past)] => Some(Asked::Past),
        [Some(Asked::Open(g)), _] | [_, Some(Asked::Open(g))] if g.width() <= NEAR * zone => {
            Some(Asked::Past)
        }
        [Some(open @ Asked::Open(_)), _] | [_, Some(open @ Asked::Open(_))] => Some(open),
        [Some(Asked::Within), Some(Asked::Within)] => Some(Asked::Within),
        _ => None,
    })
}

/// How a point whose distance from a line, squared, is `n / m` stands to the parallel line
/// `at` from the first on the same side: within `zone` of it, past it, or `at`'s enclosure
/// leaves it open. `None` where there is no enclosure of the distance.
fn strip(n: &Expansion, m: &Expansion, at: Ivl, zone: f64) -> Option<Asked> {
    // the sign of the distance less `a + b`, exactly
    let past = |a: f64, b: f64| {
        let r = Expansion::of(a).add(&Expansion::of(b));
        if r.sign() < 0 {
            1
        } else {
            n.sub(&r.mul(&r).mul(m)).sign()
        }
    };
    if past(at.lo, zone) <= 0 && past(at.hi, -zone) >= 0 {
        return Some(Asked::Within);
    }
    if past(at.hi, zone) > 0 || past(at.lo, -zone) < 0 {
        return Some(Asked::Past);
    }
    let gap = (n.enclosure() / m.enclosure()).sqrt() - at;
    Bracket::new(gap.mig(), gap.mag()).map(Asked::Open)
}

/// The line an edge lies on.
struct Straight {
    /// A stored point of it.
    at: Point3,
    along: Exact,
    /// Whether the edge lies on it exactly, not to a rounding.
    exact: bool,
}

/// The line `curve` lies on over `over`: a line's own, or that of a NURBS curve proved within
/// `rounding` of the line through its ends by all its control points.
fn line(curve: &Curve, over: Extent1d, rounding: f64) -> Option<Straight> {
    let n = match curve {
        Curve::Line(l) => {
            return Some(Straight {
                at: l.origin(),
                along: exact(l.direction()),
                exact: true,
            });
        }
        Curve::Nurbs(n) => n,
        _ => return None,
    };
    curve.line_within(over, rounding)?;
    let stored = |p: &[f64; 3]| Point3::new(p[0], p[1], p[2]);
    let (p, q) = (stored(n.points().first()?), stored(n.points().last()?));
    let d = from_to(p, q);
    if dot(&d, &d).sign() == 0 {
        return None;
    }
    let on = |c: &[f64; 3]| {
        cross(&from_to(p, stored(c)), &d)
            .iter()
            .all(|x| x.sign() == 0)
    };
    let exact = n.points().iter().all(on);
    Some(Straight {
        at: p,
        along: d,
        exact,
    })
}

/// The largest coordinate of `p`.
fn size_of(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// A normal of `face`'s plane: a plane's own, or that of the patch of a NURBS surface the
/// face lies on, proved within `rounding` of a plane.
fn normal(
    body: &Brep,
    face: FaceId,
    rounding: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Normal>, Halt> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let s = f.surface();
    if let Surface::Plane(p) = s {
        return Ok(Some(Normal::Exact(exact(p.frame().z().as_vec()))));
    }
    let Some(within) = Accuracy::new(Length::from_mm(rounding)) else {
        return Ok(None);
    };
    let (Surface::Nurbs(n), Some(over)) = (s, proved_patch(body, face, within, budget, stop)?)
    else {
        return Ok(None);
    };
    Ok(Some(
        net_normal(n, &over).unwrap_or_else(|| corner_normal(s, &over, rounding)),
    ))
}

/// The normal of the plane the patch `over` of `s` lies on exactly: that of the control
/// points whose functions reach into it, where they are coplanar to the last bit and not on
/// one line. Every point of the patch is an affine combination of them. `None` elsewhere, and
/// on a net closed on itself.
fn net_normal(s: &NurbsSurface<3>, over: &Extent2d) -> Option<Normal> {
    if [ParamAxis::U, ParamAxis::V]
        .iter()
        .any(|a| s.period(*a).is_some())
    {
        return None;
    }
    let net = s.points();
    let us = reaching(s.knot_vector(ParamAxis::U), over.x_min(), over.x_max());
    let vs = reaching(s.knot_vector(ParamAxis::V), over.y_min(), over.y_max());
    let points: Vec<Point3> = us
        .flat_map(|i| vs.clone().map(move |j| (i, j)))
        .map(|(i, j)| net.get(i, j).map(|p| Point3::new(p[0], p[1], p[2])))
        .collect::<Option<_>>()?;
    let nonzero = |v: &Exact| dot(v, v).sign() > 0;
    let (o, rest) = points.split_first()?;
    let a = rest.iter().map(|q| from_to(*o, *q)).find(nonzero)?;
    let n = rest
        .iter()
        .map(|q| cross(&a, &from_to(*o, *q)))
        .find(nonzero)?;
    rest.iter()
        .all(|q| dot(&n, &from_to(*o, *q)).sign() == 0)
        .then_some(Normal::Exact(n))
}

/// The control points of a direction with knots `k` whose functions reach into `lo`..`hi`:
/// the function of point `i` is nonzero only between the knots `i` and `i + degree + 1`.
fn reaching(k: &KnotVector, lo: f64, hi: f64) -> core::ops::Range<usize> {
    let span = k.degree() + 1;
    let ends = k.knots().iter().skip(span);
    let first = ends.take_while(|e| **e <= lo).count();
    let last = k.knots().iter().take_while(|s| **s < hi).count();
    first..last.min(k.point_count())
}

/// The normals of the planes the patch `over` of `s`, proved within `rounding` of a plane, is
/// that near to: over three corners of it, each anywhere within the rounding of the proof and
/// its own as evaluated. Where the corners are so near a line that this holds no direction
/// back, what is divided by its length is unbounded, and nothing is read from it.
fn corner_normal(s: &Surface, over: &Extent2d, rounding: f64) -> Normal {
    let [o, a, b] = [
        (over.x_min(), over.y_min()),
        (over.x_max(), over.y_min()),
        (over.x_min(), over.y_max()),
    ]
    .map(|(u, v)| {
        let p = s.point(Point2::new(u, v));
        let off = rounding + rounding_of_copies(size_of(p)).mm();
        [p.x, p.y, p.z].map(|c| Ivl::from(c) + Ivl::new(-off, off))
    });
    let side = |q: [Ivl; 3]| [q[0] - o[0], q[1] - o[1], q[2] - o[2]];
    Normal::Within(ivl_cross(&side(a), &side(b)))
}

/// How far the point `b` stands from the line through `p` along `d`.
fn away(p: &Point3, d: &Exact, b: Point3) -> Ivl {
    length(&cross(&from_to(*p, b), d)) / length(d)
}

/// How far from the edge the ask `size` puts the rail on `face`, between planes of normals
/// `on` (the face's) and `off`. The normals' senses are not known, so an angle is the wedge's
/// or its supplement: `built`, the rail's distance as built, tells which.
fn distance(
    size: &Size,
    face: FaceId,
    (on, off): (&Normal, &Normal),
    built: Ivl,
    zone: f64,
) -> Option<Ivl> {
    let one = Ivl::from(1.0);
    let (cos, sin, square) = angle(on, off);
    let sides = match size {
        Size::Radius(r) if square => return Some(r.mm().into()),
        // tan(b/2) = sin b / (1 + cos b)
        Size::Radius(r) => [one + cos, one - cos].map(|c| Ivl::from(r.mm()) * sin / c),
        // w = 2 d sin(a/2), and 2 sin(a/2)^2 = 1 - cos a
        Size::ChordWidth(w) => {
            [one + cos, one - cos].map(|c| Ivl::from(w.mm()) / (Ivl::from(2.0) * c).sqrt())
        }
        Size::Chamfer(Chamfer::Equal(d)) => return Some(d.mm().into()),
        Size::Chamfer(Chamfer::Distances {
            first,
            second,
            along,
        }) => return Some(if *along == face { first } else { second }.mm().into()),
        Size::Chamfer(Chamfer::Offsets { .. } | Chamfer::DistanceAngle { .. }) | Size::Law(_) => {
            return None;
        }
    };
    let [a, b] = sides;
    if !(a.is_finite() && b.is_finite()) {
        return None;
    }
    // so near square that the rail as built does not tell the two apart
    if (a - b).mag() <= 4.0 * NEAR * zone {
        return Some(a.hull(b));
    }
    Some(if (a - built).mig() <= (b - built).mig() {
        a
    } else {
        b
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::{
        Asked, Built, Normal, angle, corner_normal, exact, line, net_normal, stands, strip,
    };
    use crate::Size;
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
    use scx_curve::Curve;
    use scx_num::budget::{Budget, Stop};
    use scx_num::expansion::Expansion;
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Frame;
    use scx_num::interval::Ivl;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    use std::sync::Arc;

    /// The strip between a point `far` from a line and its parallel at `at`, at a zone of 1e-5.
    fn at(far: f64, at: Ivl) -> Asked {
        let n = Expansion::of(far);
        strip(&n.mul(&n), &Expansion::of(1.0), at, 1e-5).unwrap()
    }

    /// `30 - 29.99999` as doubles is less than the zone by 3.8e-16, under one rounding of 30:
    /// read exactly it is within, on either side of the far line, and the next size down past.
    #[test]
    fn a_strip_is_read_to_the_last_bit_of_the_size() {
        let r = 30.0 - 1e-5;
        assert_eq!(at(30.0, r.into()), Asked::Within);
        assert_eq!(at(30.0, r.next_down().into()), Asked::Past);
        assert_eq!(at(30.0, 30.0.into()), Asked::Within);
        assert_eq!(at(30.0, 29.9999.into()), Asked::Past);
        assert_eq!(at(30.0, 30.0001.into()), Asked::Past);
    }

    /// A distance known to a few roundings about the zone is open, with the bracket.
    #[test]
    fn an_enclosure_about_the_zone_is_open() {
        let r = 30.0 - 1e-5;
        let Asked::Open(g) = at(30.0, Ivl::new(r - 1e-14, r + 1e-14)) else {
            unreachable!("decided");
        };
        assert!(g.lower() < 1e-5 && 1e-5 < g.upper(), "{g:?}");
        assert!(g.upper() - g.lower() < 1e-13, "{g:?}");
    }

    /// A wall over `z` 20..40 through the points `along` of the plane `z` = 0, a knot at each.
    fn wall(along: [[f64; 2]; 3]) -> NurbsSurface<3> {
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rows = along.map(|[x, y]| [[x, y, 20.0], [x, y, 40.0]]);
        NurbsSurface::new(u, v, Net::new(3, 2, rows.concat()).unwrap(), None).unwrap()
    }

    /// A face on the first span of a wall takes its wedge from that span: where the net goes
    /// after it changes nothing. A patch that reaches past the knot is on no one plane.
    #[test]
    fn a_wall_is_read_where_its_face_lies_and_not_past_it() {
        let end = Normal::Exact(exact(Vec3::new(1.0, 0.0, 0.0)));
        let first = Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0).unwrap();
        let past = Extent2d::from_bounds(0.0, 0.0, 0.5_f64.next_up(), 1.0).unwrap();
        let slope = |far: [f64; 2], over: &Extent2d| {
            let n = net_normal(&wall([[0.0, -40.0], [100.0, 10.0], far]), over)?;
            let (cos, sin, square) = angle(&end, &n);
            assert!(!square);
            Some((cos / sin).mig())
        };
        let straight = slope([200.0, 60.0], &first).unwrap();
        assert!((straight - 0.5).abs() < 1e-14, "{straight}");
        assert_eq!(slope([200.0, 60.000_000_02], &first), Some(straight));
        assert_eq!(slope([200.0, 60.000_000_02], &past), None);
        assert!(slope([200.0, 60.0], &past).is_some());
        // square to the end, to the last bit
        let square = wall([[0.0, 10.0], [100.0, 10.0], [200.0, 10.5]]);
        assert!(angle(&end, &net_normal(&square, &first).unwrap()).2);
    }

    /// A wall one control point of which is a rounding off the plane of the others: no exact
    /// plane, and the enclosure holds the wedges of the planes by any three of them.
    #[test]
    fn a_wall_flat_to_a_rounding_gives_an_enclosure_of_its_wedge() {
        let end = Normal::Exact(exact(Vec3::new(1.0, 0.0, 0.0)));
        let first = Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0).unwrap();
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let off = 1e-13;
        let pts = vec![
            [0.0, -40.0, 20.0],
            [0.0, -40.0, 40.0],
            [100.0, 10.0, 20.0],
            [100.0, 10.0 + off, 40.0],
        ];
        let net = Net::new(2, 2, pts).unwrap();
        let n = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        assert!(net_normal(&n, &first).is_none());
        let n = corner_normal(&Surface::Nurbs(Arc::new(n)), &first, off);
        let (cos, sin, square) = angle(&end, &n);
        assert!(!square);
        let slope = cos / sin;
        let (lo, hi) = (slope.mig(), slope.mag());
        assert!(lo < 0.5 && 0.5 + off / 100.0 < hi, "{slope:?}");
        assert!(hi - lo < 1e-12, "{slope:?}");
    }

    /// The parabola by three control points at `z` 0, 20 and 40, `y` 40 less these.
    fn parabola(less: [f64; 3]) -> Option<bool> {
        let knots = KnotVector::new(2, [[0.0; 3], [1.0; 3]].concat()).unwrap();
        let pts = [0.0, 20.0, 40.0]
            .into_iter()
            .zip(less)
            .map(|(z, y)| [100.0, 40.0 - y, z])
            .collect();
        let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()));
        line(&c, Extent1d::new(0.5, 1.0).unwrap(), 1e-13).map(|l| l.exact)
    }

    /// An edge is a line by all of its control points: a bow of a thousandth of the zone, its
    /// ends on the line, is none; one of a rounding is one, not exactly.
    #[test]
    fn a_bowed_edge_is_not_read_as_a_line() {
        assert_eq!(parabola([0.0; 3]), Some(true));
        assert_eq!(parabola([0.0, 2e-14, 0.0]), Some(false));
        assert_eq!(parabola([0.0, 2e-8, 0.0]), None);
    }

    /// The block `x` 0..100, `y` 0..40, `z` 0..40, its edge `x` = 100, `y` = 0 and its face
    /// `x` = 100, which the edge `x` = 100, `y` = 40 ends.
    fn block() -> (Brep, EdgeId, FaceId) {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let size = [100.0, 40.0, 40.0].map(Length::from_mm);
        let doc = Document::default();
        let b = scx_make::block(&frame, size, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let mid = |e: scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
            EdgeShape::Collapsed => unreachable!("a block"),
        };
        let at = |p: Point3| {
            let mut found = b.edges().filter(|e| (mid(*e) - p).length() < 1e-9);
            found.next().unwrap()
        };
        let edge = at(Point3::new(100.0, 0.0, 20.0));
        let top = at(Point3::new(100.0, 20.0, 40.0));
        let face = edge
            .fins()
            .map(|f| f.face)
            .find(|f| top.fins().any(|g| g.face == *f))
            .unwrap();
        let edge = edge.id();
        (b, edge, face)
    }

    /// The parabola in `x` = 100 over `z` 20..40, `y` = `at` less `ends` there and less
    /// `middle` halfway, from `z` 0 on: the part from 1/2 of its parameter is that run.
    fn bowed(at: f64, ends: f64, middle: f64) -> Curve {
        let y = |z: f64| at - middle - (ends - middle) * ((z - 30.0) / 10.0) * ((z - 30.0) / 10.0);
        // the middle control point is where the end tangents meet
        let apex = 2.0 * y(20.0) - 0.5 * (y(0.0) + y(40.0));
        let pts = vec![
            [100.0, y(0.0), 0.0],
            [100.0, apex, 20.0],
            [100.0, y(40.0), 40.0],
        ];
        let knots = KnotVector::new(2, [[0.0; 3], [1.0; 3]].concat()).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
    }

    /// A rail along part of the far edge, one end of the run inside it. The ask decides only
    /// between two lines: a far edge 0.9995 of the zone off the rail at both ends of the run
    /// and 1.0005 halfway is the curves' to measure, and they are proved apart, though the bow
    /// is within the share a fit is allowed. So is a rail that bows off the line asked for,
    /// its ends and its middle on it.
    #[test]
    fn the_ask_decides_between_two_lines_only() {
        let (b, edge, face) = block();
        let zone = b.resolution().zone().mm();
        let r = 40.0 - 2.0 * zone;
        let run = Extent1d::new(0.5, 1.0).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut read = |rail: &Curve, far: &Curve| {
            let size = Size::Radius(Length::from_mm(r));
            let built = Built::Rail(rail, run);
            stands(
                &b,
                (edge, face),
                &size,
                built,
                (far, run),
                &mut budget,
                &stop,
            )
            .unwrap()
        };
        let rail = bowed(r, 0.0, 0.0);
        // the far edge `k` zones past the rail
        let off = |ends: f64, middle: f64| bowed(r, -ends * zone, -middle * zone);
        assert_eq!(read(&rail, &off(0.5, 0.5)), Some(Asked::Within));
        assert_eq!(read(&rail, &off(1.5, 1.5)), Some(Asked::Past));
        let bow = off(0.9995, 1.0005);
        assert_eq!(read(&rail, &bow), None);
        for (rail, far) in [(&rail, &bow), (&bow, &rail)] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let run = crate::insert::apart_at(rail, far, run, zone, &mut budget, &stop);
            assert!(run, "proved apart");
        }
        // the rail: ends and middle on the line, a quarter of the run 0.6 NEAR zones off it
        let knots = KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
        let s = |off: f64| {
            let y = [0.0, off, -off, 0.0].map(|o| r + o * zone * 1e-3);
            let z = [0.0, 40.0 / 3.0, 80.0 / 3.0, 40.0];
            let pts = z.iter().zip(y).map(|(z, y)| [100.0, y, *z]).collect();
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots.clone(), pts, None).unwrap()))
        };
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        let far = off(0.5, 0.5);
        for (off, want) in [(0.4, Some(Asked::Within)), (4.0, None)] {
            let size = Size::Radius(Length::from_mm(r));
            let c = s(off);
            assert!((c.point(0.5).y - r).abs() < 1e-12);
            let built = Built::Rail(&c, whole);
            let got = stands(
                &b,
                (edge, face),
                &size,
                built,
                (&far, whole),
                &mut budget,
                &stop,
            );
            assert_eq!(got.unwrap(), want, "{off}");
        }
    }
}
