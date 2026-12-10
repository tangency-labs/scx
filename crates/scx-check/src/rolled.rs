// Written for solidcorex. Apache-2.0.
//! A tube face against a face kept clear of its spine (research 101 §"Tube", row `PF2597`):
//! two faces sharing an edge that cannot cross, decided from their two surfaces alone.
//!
//! **The tube.** Every point of a cylinder lies at its radius `r` from its axis, every
//! point of a torus at its minor radius `r` from its core circle, every point of a sphere
//! at its radius from its centre: each is a tube of radius `r` about a spine (a line, a
//! circle, a point). A constant round between two supports is such a face, its spine the
//! ball's centre.
//!
//! **The lemma.** Let `T` be a tube face of radius `r` about spine `σ`, and `S` another
//! face's surface. A point `p` of `T` lies at `r` from a spine point `c` of its own section
//! (for a cylinder, the axis point at `p`'s height, inside the axial span of `T`'s box). If
//! every such spine point is at least `r - m` from all of `S`, a point of `T` on `S` lies
//! where `S` reaches at most `m` inside the ball about `c`: `S` meets the solid tube only in
//! the shell between radii `r - m` and `r`, so wherever the two surfaces meet they part by at
//! most `m`. That is a contact, never a crossing, for `m` within the pair's coincidence
//! reach (the check's strip rule: surfaces that part by no more than the tolerance between
//! two crossings are one tangent piece). Here `m` is [`crate::cross::WITHIN`] of the reach
//! with no accuracy joined (the least reach any of the pair's records gives), so the bound
//! holds at every reach the check could ask the pair at.
//!
//! The round's supports pass by construction (its spine is each support's offset by `r`,
//! and for the surfaces read here the offset distance is the distance from the whole
//! surface); a face that cuts through the ball (a round's end face) does not.
//!
//! **Which pairs.** Only faces that share an edge (one shell, so the shell-touch question
//! does not arise). The spine's distance from `S` is bounded in closed form, in
//! outward-rounded intervals:
//!
//! - a line spine (a cylinder, over the axial span of the face's box) against a plane (an
//!   affine distance, read at the span's ends), a cylinder or a sphere (the squared distance
//!   from the axis or the centre is a quadratic along the line);
//! - a circle spine (a torus, the whole circle) against a plane (the distance swings by the
//!   circle's radius times the sine of the axes' angle), a sphere, or a cylinder (bounded by
//!   the circle's offset from the cylinder's axis and the axes' angle);
//! - a point spine (a sphere) against any surface ([`Surface::distance_floor`]).
//!
//! Any other pair is not decided here and is asked whole.

use scx_brep::{Brep, Face};
use scx_num::interval::Ivl;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

type V = [Ivl; 3];

fn v(p: Vec3) -> V {
    [p.x, p.y, p.z].map(Ivl::from)
}

fn diff(a: Point3, b: Point3) -> V {
    [(a.x, b.x), (a.y, b.y), (a.z, b.z)].map(|(x, y)| Ivl::from(x) - Ivl::from(y))
}

fn dot(a: &V, b: &V) -> Ivl {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `x` squared, never below zero.
fn sq(x: Ivl) -> Ivl {
    let m = Ivl::new(x.mig(), x.mag());
    m * m
}

fn norm2(a: &V) -> Ivl {
    sq(a[0]) + sq(a[1]) + sq(a[2])
}

/// `a` less its part along the unit-ish `w` (`w` divided by its squared length).
fn perp(a: &V, w: &V) -> V {
    let k = dot(a, w) / norm2(w);
    [a[0] - k * w[0], a[1] - k * w[1], a[2] - k * w[2]]
}

/// The range of `|q + t a|` over `t` in `[t0, t1]`.
fn along(q: &V, a: &V, t: [f64; 2]) -> Option<Ivl> {
    let (aa, qa, qq) = (norm2(a), dot(q, a), norm2(q));
    let at = |t: f64| aa * sq(Ivl::from(t)) + Ivl::from(2.0 * t) * qa + qq;
    let range = at(t[0]).hull(at(t[1]));
    if aa.lo <= 0.0 {
        // a direction that may vanish (a spine along the axis, up to rounding): `|q + t a|`
        // moves by at most `|a|` per unit of `t`, so it is at least its middle value less
        // `|a|` times the half-span
        let (mid, half) = (
            0.5 * (t[0] + t[1]),
            Ivl::from(0.5) * (Ivl::from(t[1]) - Ivl::from(t[0])),
        );
        let m = Ivl::new(at(mid).lo.max(0.0), at(mid).hi).sqrt();
        let slack = Ivl::new(0.0, aa.hi.max(0.0)).sqrt() * half;
        let hi = range.hi.max(0.0);
        let r = Ivl::new((m - slack).lo.max(0.0), Ivl::new(hi, hi).sqrt().hi);
        return r.is_finite().then_some(r);
    }
    // the vertex `-qa / aa`, where it may lie in the span: its value bounds the least
    let tv = Ivl::from(0.0) - qa / aa;
    let range = if tv.hi >= t[0] && tv.lo <= t[1] {
        range.hull(qq - sq(qa) / aa)
    } else {
        range
    };
    let r = Ivl::new(range.lo.max(0.0), range.hi).sqrt();
    r.is_finite().then_some(r)
}

/// Whether the interval `d` of distances from an axis or centre keeps at least `need` from
/// the radius `big` on one side.
fn apart(d: Ivl, big: f64, need: f64) -> bool {
    let b = Ivl::from(big);
    let n = Ivl::from(need);
    d.is_finite() && (d.lo >= (b + n).hi || d.hi <= (b - n).lo)
}

/// Whether a signed distance interval keeps at least `need` on one side of zero.
fn off(d: Ivl, need: f64) -> bool {
    d.is_finite() && (d.lo >= need || d.hi <= -need)
}

/// A line spine `o + t z`, `t` in `span` (`z` of any length), at least `need` from `s`.
fn line_clear(o: Point3, z: Vec3, span: [f64; 2], s: &Surface, need: f64) -> bool {
    let a = v(z);
    match s {
        Surface::Plane(p) => {
            let f = p.frame();
            let m = v(f.z().as_vec());
            let len = norm2(&m).sqrt();
            let q = diff(o, f.origin());
            let d = |t: f64| (dot(&q, &m) + Ivl::from(t) * dot(&a, &m)) / len;
            off(d(span[0]), need)
                && off(d(span[1]), need)
                && (d(span[0]).lo > 0.0) == (d(span[1]).lo > 0.0)
        }
        Surface::Cylinder(c) => {
            let f = c.frame();
            let w = v(f.z().as_vec());
            let q = diff(o, f.origin());
            along(&perp(&q, &w), &perp(&a, &w), span)
                .is_some_and(|d| apart(d, c.radius().mm(), need))
        }
        Surface::Sphere(c) => along(&diff(o, c.frame().origin()), &a, span)
            .is_some_and(|d| apart(d, c.radius().mm(), need)),
        _ => false,
    }
}

/// The whole circle about `c` in the plane square to `n`, of radius `rc`, at least `need`
/// from `s`.
fn circle_clear(c: Point3, n: Vec3, rc: f64, s: &Surface, need: f64) -> bool {
    let nn = v(n);
    let rc = Ivl::from(rc);
    match s {
        Surface::Plane(p) => {
            let f = p.frame();
            let m = v(f.z().as_vec());
            let len = norm2(&m).sqrt();
            let d0 = dot(&diff(c, f.origin()), &m) / len;
            // the swing: rc |m less its part along n| / |m|
            let swing = rc * norm2(&perp(&m, &nn)).sqrt() / len;
            off(Ivl::new((d0 - swing).lo, (d0 + swing).hi), need)
        }
        Surface::Sphere(sp) => {
            let q = diff(c, sp.frame().origin());
            let d2 = norm2(&q) + sq(rc);
            let swing = Ivl::from(2.0) * rc * norm2(&perp(&q, &nn)).sqrt();
            let lo = (d2 - swing).lo.max(0.0);
            let d = Ivl::new(lo, (d2 + swing).hi).sqrt();
            apart(d, sp.radius().mm(), need)
        }
        Surface::Cylinder(cy) => {
            let f = cy.frame();
            let w = v(f.z().as_vec());
            // k: the sine of the axes' angle; a circle point's offset square to w is
            // between rc sqrt(1 - k^2) and rc, moved by at most the centre's offset
            let wn = norm2(&w).sqrt();
            let nl = norm2(&nn).sqrt();
            let along_w = dot(&nn, &w) / (wn * nl);
            let k2 = Ivl::from(1.0) - sq(along_w);
            let k2 = Ivl::new(k2.lo.max(0.0), k2.hi.min(1.0));
            let inner = rc * (Ivl::from(1.0) - k2).sqrt();
            let off_axis = norm2(&perp(&diff(c, f.origin()), &w)).sqrt();
            let lo = (inner - off_axis).lo.max(0.0);
            let d = Ivl::new(lo, (rc + off_axis).hi);
            apart(d, cy.radius().mm(), need)
        }
        _ => false,
    }
}

/// Whether `t`, a tube face, keeps `other`'s surface outside its tube less `margin`
/// (module doc), from the surfaces and `t`'s box alone.
fn tube_clear(t: Face<'_>, other: Face<'_>, margin: f64) -> bool {
    let s = other.surface();
    let r = match t.surface() {
        Surface::Cylinder(c) => c.radius().mm(),
        Surface::Torus(tor) => tor.minor().mm(),
        Surface::Sphere(sp) => sp.radius().mm(),
        _ => return false,
    };
    // a reach past the radius leaves nothing to keep clear
    if r - margin <= 0.0 || r.is_nan() {
        return false;
    }
    match t.surface() {
        Surface::Cylinder(c) => {
            let Some(bx) = t.bounding_box() else {
                return false;
            };
            let f = c.frame();
            let (o, z) = (f.origin(), f.z().as_vec());
            let zz = z.dot(z);
            if zz.is_nan() || zz <= 0.0 {
                return false;
            }
            // the axial span of the box's corners, widened by its rounding
            let (lo, hi) = (bx.min(), bx.max());
            let mut span = [f64::INFINITY, f64::NEG_INFINITY];
            for i in 0..8 {
                let p = Point3::new(
                    if i & 1 == 0 { lo.x } else { hi.x },
                    if i & 2 == 0 { lo.y } else { hi.y },
                    if i & 4 == 0 { lo.z } else { hi.z },
                );
                let h = dot(&diff(p, o), &v(z)) / Ivl::from(zz);
                span = [span[0].min(h.lo), span[1].max(h.hi)];
            }
            if !(span[0].is_finite() && span[1].is_finite()) {
                return false;
            }
            line_clear(o, z, span, s, c.radius().mm() - margin)
        }
        Surface::Torus(tor) => {
            let f = tor.frame();
            circle_clear(
                f.origin(),
                f.z().as_vec(),
                tor.major().mm(),
                s,
                tor.minor().mm() - margin,
            )
        }
        Surface::Sphere(sp) => {
            let need = sp.radius().mm() - margin;
            s.distance_floor(sp.frame().origin(), other.uv_box().as_ref(), need)
                .is_some_and(|d| d >= need)
        }
        _ => false,
    }
}

/// Whether the pair `a`, `b` of `body`, which share an edge, is decided clean by the tube
/// lemma (module doc), either face taken as the tube.
pub(crate) fn clear(body: &Brep, a: Face<'_>, b: Face<'_>) -> bool {
    let shares = a.loops().any(|l| {
        l.uses().any(|u| {
            b.loops()
                .any(|m| m.uses().any(|w| w.edge().id() == u.edge().id()))
        })
    });
    if !shares {
        return false;
    }
    let size = body.bounding_box().map_or(0.0, |e| {
        [e.min(), e.max()]
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(0.0, |m: f64, x| m.max(x.abs()))
    });
    let reach = coincidence_reach_3d(body.resolution(), Accuracy::ZERO, Accuracy::ZERO, size);
    let margin = crate::cross::WITHIN * reach.mm();
    tube_clear(a, b, margin) || tube_clear(b, a, margin)
}

#[cfg(test)]
mod tests {
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::{Cylinder, Plane};

    use super::*;

    fn plane(z: f64, tilt: f64) -> Surface {
        let n = Vec3::new(tilt, 0.0, 1.0);
        Surface::Plane(Plane::new(
            Frame::new(Point3::new(0.0, 0.0, z), n, Vec3::new(1.0, 0.0, -tilt)).unwrap(),
        ))
    }

    /// A line spine along x at height 4 over a span of 10 keeps the plane z = 0 at 4: clear
    /// for any need up to 4, not past it; tilted so it comes nearer at one end, not clear.
    #[test]
    fn a_line_spine_against_a_plane() {
        let (o, z) = (Point3::new(0.0, 0.0, 4.0), Vec3::new(1.0, 0.0, 0.0));
        assert!(line_clear(o, z, [0.0, 10.0], &plane(0.0, 0.0), 4.0 - 1e-9));
        assert!(!line_clear(o, z, [0.0, 10.0], &plane(0.0, 0.0), 4.0 + 1e-9));
        // the plane tilted by -1e-6: at x = 10 the spine is 1e-5 nearer
        assert!(!line_clear(
            o,
            z,
            [0.0, 10.0],
            &plane(0.0, -1e-6),
            4.0 - 1e-6
        ));
        assert!(line_clear(
            o,
            z,
            [0.0, 10.0],
            &plane(0.0, -1e-6),
            4.0 - 2e-5
        ));
        // a plane through the spine is never clear
        assert!(!line_clear(o, z, [0.0, 10.0], &plane(4.0, 0.0), 1e-9));
    }

    /// A line spine parallel to a cylinder's axis at 7 from it, against radius 3: clear by 4
    /// outside; a spine that crosses the cylinder's axis is not.
    #[test]
    fn a_line_spine_against_a_cylinder() {
        let cyl = Surface::Cylinder(
            Cylinder::new(Frame::WORLD, Length::from_mm(3.0), Sense::Forward).unwrap(),
        );
        let z = Vec3::new(0.0, 0.0, 1.0);
        assert!(line_clear(
            Point3::new(7.0, 0.0, 0.0),
            z,
            [-5.0, 5.0],
            &cyl,
            4.0 - 1e-9
        ));
        assert!(!line_clear(
            Point3::new(7.0, 0.0, 0.0),
            z,
            [-5.0, 5.0],
            &cyl,
            4.0 + 1e-9
        ));
        let across = Vec3::new(-1.0, 0.0, 0.0);
        assert!(!line_clear(
            Point3::new(7.0, 0.0, 0.0),
            across,
            [0.0, 14.0],
            &cyl,
            1.0
        ));
    }

    /// A circle of radius 10 at height 2 about z: the plane z = 0 is 2 from all of it; a
    /// plane tilted by 1e-3 swings it by 1e-2 and is clear only for a need below that.
    #[test]
    fn a_circle_spine_against_a_plane() {
        let (c, n) = (Point3::new(0.0, 0.0, 2.0), Vec3::new(0.0, 0.0, 1.0));
        assert!(circle_clear(c, n, 10.0, &plane(0.0, 0.0), 2.0 - 1e-9));
        assert!(!circle_clear(c, n, 10.0, &plane(0.0, 0.0), 2.0 + 1e-9));
        assert!(!circle_clear(c, n, 10.0, &plane(0.0, 1e-3), 2.0 - 1e-3));
        assert!(circle_clear(c, n, 10.0, &plane(0.0, 1e-3), 2.0 - 2e-2));
    }

    /// A circle of radius 10 about z against a coaxial cylinder of radius 6: 4 apart; the
    /// cylinder moved 1 off the axis brings it to 3.
    #[test]
    fn a_circle_spine_against_a_cylinder() {
        let (c, n) = (Point3::new(0.0, 0.0, 2.0), Vec3::new(0.0, 0.0, 1.0));
        let at = |x: f64| {
            Surface::Cylinder(
                Cylinder::new(
                    Frame::new(Point3::new(x, 0.0, 0.0), n, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
                    Length::from_mm(6.0),
                    Sense::Forward,
                )
                .unwrap(),
            )
        };
        assert!(circle_clear(c, n, 10.0, &at(0.0), 4.0 - 1e-9));
        assert!(!circle_clear(c, n, 10.0, &at(0.0), 4.0 + 1e-9));
        assert!(!circle_clear(c, n, 10.0, &at(1.0), 3.5));
        assert!(circle_clear(c, n, 10.0, &at(1.0), 3.0 - 1e-9));
    }
}
