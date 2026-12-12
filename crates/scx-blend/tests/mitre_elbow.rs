// Written for solidcorex. Apache-2.0.
//! The joint of a mitred pipe elbow, rounded (row PF1255, beyond the pin).
//!
//! Two cylinders of radius `r` meet at a mitre: leg A along +z ends at the mitre plane through
//! the origin, leg B leaves it along `d = (sin b, 0, cos b)` for the bend `b`. The joint is
//! the ellipse `E(t) = (r cos t, r sin t, -k r cos t)` with `k = tan(b / 2)`, `t` measured
//! from the inner side of the bend. The angle `psi` between the faces' normals there has
//! `sin(psi / 2) = |cos t| sin(b / 2)`: the edge is concave on the inner half, convex on the
//! outer half, and the faces are tangent at the side points `t = +-pi/2`. A round of constant
//! radius `rho` is two lens-shaped faces, each a pipe of radius `rho` about an ellipse of ball
//! centres in the mitre plane (semi-axes `(r -+ rho) / cos(b / 2)` and `r -+ rho`), each
//! running to zero width at both side points (coord notes, mitre elbow fillet, section 2).
//!
//! The truth is the elbow's volume `2 pi r^2 L` less the convex lens plus the concave lens,
//! each lens by the divergence theorem over its strip on A, its strip on B (`2 r^2 k rho`
//! each, closed form) and its pipe patch, integrated by Gauss's rule (Gauss-Legendre of 48
//! points a side; 32 agree to 1e-11).
//!
//! The pin refuses every layout: at the edge's middle when that is a side point
//! (`EdgeFacesTangent`), else in its corner stage (`Corner Edge Computation Failure`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Turn;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The legs' length from the mitre along their axes, for tubes of radius `r`: three radii
/// (30 at `r` 10). A leg must run past the joint, which reaches `k r` (`k = tan(b / 2)`) from
/// the mitre's centre along each axis: a shorter one ends inside the joint, and its end cap
/// cuts the joint, leaving another body (row PF3170: at a fixed 30, `r` 40 bent `pi / 2`
/// was cut so, and refused `MixedOfFourEdges` at the cap's corner).
fn leg(r: f64) -> f64 {
    3.0 * r
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

/// How the elbow's tubes are made: by the cylinder maker, or as a rectangle turned a whole
/// turn about the tube's axis (the pin's test revolves its tubes so).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Tube {
    /// `scx_make::cylinder`.
    Made,
    /// `scx_make::revolve` of the rectangle from the axis to radius `r`, its seam in the
    /// rectangle's plane.
    Revolved,
}

/// The elbow of radius `r` and bend `bend` (radians), the cylinders' seams turned `seam_a`
/// about A's axis from +x and `seam_b` about B's from its in-plane side.
pub(crate) fn elbow(r: f64, bend: f64, seam_a: f64, seam_b: f64) -> Brep {
    elbow_of(Tube::Made, r, bend, seam_a, seam_b)
}

/// [`elbow`] with its tubes made as `tube` says.
pub(crate) fn elbow_of(tube: Tube, r: f64, bend: f64, seam_a: f64, seam_b: f64) -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(bend);
    let (hs, hc) = fmath::sin_cos(0.5 * bend);
    let m = Vec3::new(hs, 0.0, hc);
    let side = Vec3::new(-hc, 0.0, hs);
    let far = f64::max(200.0, 10.0 * r);
    let leg = leg(r);
    assert!(
        fmath::tan(0.5 * bend) * r < leg,
        "r {r} bend {bend}: the joint reaches past the legs"
    );
    let height = leg + 3.0 * r;
    // the tube from `o` along `z`, its seam toward `x`
    let cylinder = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| match tube {
        Tube::Made => {
            scx_make::cylinder(
                &frame(o, z, x),
                mm(r),
                mm(height),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body
        }
        Tube::Revolved => {
            // the revolve's frame: its y the axis, its x the seam (the rectangle's plane)
            let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
            let f = Frame::new(Point3::new(o[0], o[1], o[2]), v(x).cross(v(z)), v(x)).unwrap();
            let corners = [(0.0, 0.0), (r, 0.0), (r, height), (0.0, height)];
            let segs = corners
                .iter()
                .zip(corners.iter().cycle().skip(1))
                .map(|(&(ax, ay), &(bx, by))| {
                    Segment::line(Point2::new(ax, ay), Point2::new(bx, by))
                })
                .collect();
            let region = Region::new(segs, vec![], doc.resolution()).unwrap();
            scx_make::revolve(&region, &f, Turn::Full, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        }
    };
    let (sa, ca) = fmath::sin_cos(seam_a);
    let (sb, cb) = fmath::sin_cos(seam_b);
    let a = cylinder([0.0, 0.0, -leg], [0.0, 0.0, 1.0], [ca, sa, 0.0]);
    let b = cylinder(
        [-3.0 * r * s, 0.0, -3.0 * r * c],
        [s, 0.0, c],
        [c * cb, sb, -s * cb],
    );
    // the half-space on the `sign` side of the mitre plane
    let half = |sign: f64| {
        let z = m * sign;
        let o = (side + z.cross(side)) * -far;
        scx_make::block(
            &Frame::new(Point3::ORIGIN + o, z, side).unwrap(),
            [mm(2.0 * far), mm(2.0 * far), mm(far)],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let cut = |x: &Brep, sign: f64| {
        boolean(
            x,
            &half(sign),
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let (a, b) = (cut(&a, 1.0), cut(&b, -1.0));
    boolean(&a, &b, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edges of the joint: those lying in the mitre plane.
pub(crate) fn joint(body: &Brep, bend: f64) -> Vec<EdgeId> {
    let (hs, hc) = fmath::sin_cos(0.5 * bend);
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.2, 0.5, 0.8].iter().all(|&f| {
                let q = curve.point(interval.evaluate(f));
                (q.x * hs + q.z * hc).abs() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The elbow's joint rounded at `rho`, checked solid: the body and its volume.
pub(crate) fn rounded(body: &Brep, bend: f64, rho: f64) -> (Brep, f64) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let ask = BlendAsk {
        edges: joint(body, bend),
        size: Size::Radius(mm(rho)),
        section: Section::Circle,
    };
    let done = blend(body, &[ask], &mut cx)
        .unwrap_or_else(|e| panic!("bend {bend} rho {rho}: {e:?}"))
        .done
        .body;
    let report = scx_check::check(&done, &mut cx, Scope::Import).unwrap();
    assert_eq!(
        report.class,
        Class::Solid,
        "bend {bend} rho {rho}: {report:?}"
    );
    let v = scx_mass::volume(
        &done,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (done, v)
}

/// The nodes and weights of Gauss-Legendre's rule of `n` points on [-1, 1], by Newton's
/// method on the Legendre polynomial.
fn legendre(n: usize) -> Vec<(f64, f64)> {
    (1..=n)
        .map(|i| {
            let nf = n as f64;
            let mut x = fmath::cos(PI * (i as f64 - 0.25) / (nf + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for j in 2..=n {
                    let jf = j as f64;
                    (p0, p1) = (p1, ((2.0 * jf - 1.0) * x * p1 - (jf - 1.0) * p0) / jf);
                }
                dp = nf * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The truth volume of the elbow of radius `r` and bend `bend` with its joint rounded at
/// `rho` (the module docs).
pub(crate) fn truth(r: f64, bend: f64, rho: f64) -> f64 {
    truth_halves(r, bend, rho, [true, true])
}

/// [`truth`] with only the halves `rounded` (convex, concave) rounded: the convex half's lens
/// taken off, the concave half's added, each alone (the module docs).
pub(crate) fn truth_halves(r: f64, bend: f64, rho: f64, rounded: [bool; 2]) -> f64 {
    let [convex, concave] = rounded;
    let off = if convex {
        lens(r, bend, rho, Fill::Round, 1.0)
    } else {
        0.0
    };
    let on = if concave {
        lens(r, bend, rho, Fill::Round, -1.0)
    } else {
        0.0
    };
    2.0 * PI * r * r * leg(r) - off + on
}

/// What fills a lens between the rails of the round of radius `rho`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Fill {
    /// The round: the pipe of radius `rho` about the ball centres' ellipse.
    Round,
    /// The chord between the round's rails: at each station the straight line from the rail
    /// on A to the rail on B, a ruled face.
    Chord,
}

/// The volume of the lens on the convex (`sign` 1) or concave (-1) half of the joint of the
/// elbow of radius `r` and bend `bend`, between the faces and the `fill` of the round of
/// radius `rho` (the module docs): by the divergence theorem over its strip on A, its strip on
/// B (`2 r^2 k rho` each, closed form) and the fill's patch, by Gauss's rule.
pub(crate) fn lens(r: f64, bend: f64, rho: f64, fill: Fill, sign: f64) -> f64 {
    let k = fmath::tan(0.5 * bend);
    let (hs, hc) = fmath::sin_cos(0.5 * bend);
    let m = Vec3::new(hs, 0.0, hc);
    let rule = legendre(48);
    let on = |a: f64, b: f64| {
        rule.iter()
            .map(move |&(x, w)| (0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w))
    };
    let mirror = |u: Vec3| u - m * (2.0 * m.dot(u));
    // the fill's point at the angle `t` round A and the share `p` from A's rail to B's, with its
    // two partial derivatives; the round's normal `u` there orients the patch (the pipe:
    // `c(t) + sign rho u(t, p)`, u from A's normal to B's; the chord: the line between the
    // pipe's ends)
    let big = r - sign * rho;
    let (from, to) = if sign > 0.0 {
        (FRAC_PI_2, 3.0 * FRAC_PI_2)
    } else {
        (-FRAC_PI_2, FRAC_PI_2)
    };
    let mut patch = 0.0;
    for (t, wt) in on(from, to) {
        let (st, ct) = fmath::sin_cos(t);
        let c = Vec3::new(big * ct, big * st, -k * big * ct);
        let c_t = Vec3::new(-big * st, big * ct, k * big * st);
        let (ua, ua_t) = (Vec3::new(ct, st, 0.0), Vec3::new(-st, ct, 0.0));
        let (ub, ub_t) = (mirror(ua), mirror(ua_t));
        for (p, wp) in on(0.0, 1.0) {
            let w = ua * (1.0 - p) + ub * p;
            let len = w.length();
            let u = w / len;
            let (s, s_t, s_p) = match fill {
                Fill::Round => {
                    // the derivative of w / |w| along w': (w' - u (u . w')) / |w|
                    let unit = |dw: Vec3| (dw - u * u.dot(dw)) / len;
                    (
                        c + u * (sign * rho),
                        c_t + unit(ua_t * (1.0 - p) + ub_t * p) * (sign * rho),
                        unit(ub - ua) * (sign * rho),
                    )
                }
                Fill::Chord => {
                    let (ra, rb) = (c + ua * (sign * rho), c + ub * (sign * rho));
                    let (ra_t, rb_t) = (c_t + ua_t * (sign * rho), c_t + ub_t * (sign * rho));
                    (
                        ra * (1.0 - p) + rb * p,
                        ra_t * (1.0 - p) + rb_t * p,
                        rb - ra,
                    )
                }
            };
            let n = s_t.cross(s_p);
            let n = if n.dot(u) < 0.0 { -n } else { n };
            patch += wt * wp * (-sign) * s.dot(n);
        }
    }
    let strips = sign * 2.0 * (2.0 * r * r * k * rho);
    (patch + strips) / 3.0
}

/// The truth helper against the probe's independent script (complex-step derivatives,
/// 120 points a side) at the layouts the notes record.
#[test]
fn the_truth_helper_takes_the_scripts_volumes() {
    for (bend, rho, v) in [
        (90.0, 1.0, 18_849.524_465_140),
        (90.0, 3.0, 18_848.706_598_763),
        (60.0, 3.0, 18_849.467_017_737),
        (120.0, 3.0, 18_844.259_368_713),
    ] {
        let t = truth(10.0, f64::to_radians(bend), rho);
        assert!(
            (t - v).abs() < 2e-9,
            "bend {bend} rho {rho}: {t} against {v}"
        );
    }
}

/// The joint split at the side points by the cylinders' seams (A's at y = r, B's at y = -r):
/// the two lenses meet at those vertices, where the two halves of the joint run straight on
/// through each other. Each lens runs to zero width there, and the rails on each face leave
/// the vertex at `atan(rho sin b / 2 r)` to either side of the joint, apart. The round builds
/// solid with the truth's volume: faces A, B, two caps and two lenses.
#[test]
fn a_joint_split_at_its_side_points_rounds_to_two_lenses() {
    let r = 10.0;
    for (bend, rho) in [
        (60.0, 1.0),
        (90.0, 1.0),
        (120.0, 1.0),
        (60.0, 3.0),
        (90.0, 3.0),
    ] {
        let b = f64::to_radians(bend);
        let body = elbow(r, b, FRAC_PI_2, -FRAC_PI_2);
        assert_eq!(joint(&body, b).len(), 2, "bend {bend}");
        let (done, v) = rounded(&body, b, rho);
        let counts = (
            done.faces().count(),
            done.edges().count(),
            done.vertices().count(),
        );
        assert_eq!(counts, (6, 12, 4), "bend {bend} rho {rho}");
        let t = truth(r, b, rho);
        assert!(
            (v - t).abs() < 1e-7,
            "bend {bend} rho {rho}: {v} against {t}"
        );
    }
}

/// The joint wherever the cylinders' seams cut it (as one closed edge, or cut off the side
/// points): the blend first cuts it at the side points, where its faces are tangent and the
/// crease changes sign (`tangent_split`), and the round is the same two lenses, with the
/// truth's volume whatever the layout. A seam's vertex inside a lens is a plain join, so the
/// lens is two faces there.
#[test]
fn a_joint_is_cut_at_its_tangent_points_wherever_its_seams_lie() {
    let r = 10.0;
    for (bend, rho, seams) in [
        (90.0, 1.0, [0.0, 0.0]),
        (90.0, 3.0, [0.0, 0.0]),
        (90.0, 1.0, [0.5, 0.5]),
        (60.0, 3.0, [0.3, -1.1]),
        (120.0, 1.0, [0.5, 0.5]),
    ] {
        let b = f64::to_radians(bend);
        let body = elbow(r, b, seams[0], seams[1]);
        let (_, v) = rounded(&body, b, rho);
        let t = truth(r, b, rho);
        assert!(
            (v - t).abs() < 1e-7,
            "bend {bend} rho {rho} seams {seams:?}: {v} against {t}"
        );
    }
}

/// Row PF3170: a SolidCraft-sized elbow, `r` 40 bent `pi / 2` (the pin's #27115 elbow), its
/// whole joint rounded at `r / 10` and `r / 8` with the seams together at the inner point and
/// at the tangent points: each builds solid with the truth's volume. The joint is cut where its
/// crease turns over and the two lenses meet there as at `r` 10. (On 12-12 these were refused
/// `MixedOfFourEdges` only because legs of a fixed 30 ended inside the joint: [`leg`].)
#[test]
fn a_solidcraft_sized_elbows_joint_rounds_to_two_lenses() {
    let (r, b) = (40.0, FRAC_PI_2);
    for (rho, seams) in [
        (4.0, [0.0, 0.0]),
        (5.0, [0.0, 0.0]),
        (5.0, [FRAC_PI_2, FRAC_PI_2]),
    ] {
        let body = elbow(r, b, seams[0], seams[1]);
        let (_, v) = rounded(&body, b, rho);
        let t = truth(r, b, rho);
        assert!(
            (v - t).abs() < 1e-12 * t,
            "rho {rho} seams {seams:?}: {v} against {t}"
        );
    }
}
