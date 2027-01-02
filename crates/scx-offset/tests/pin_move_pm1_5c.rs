// Written for solidcorex. Apache-2.0.
//! The offset scenarios of the pin moves of research 80 `PM1-5-c` rows `PF43` and `PF45`
//! (`PF43+PF45 as built`), each against its closed form:
//!
//! - #23956 (solidcraft#23493): the napkin ring (the ball of radius 5 less the cylinder of
//!   radius 3 along z) grown with rounded joins. Each rim's tube is part of a ring torus
//!   while the distance is below the rim's radius 3, so it builds.
//! - #23920: the rim of a block shelled open at its top, a ring 1.5 wide, moved in 0.2.
//! - #23106: a cylinder's rounded top rim cut by a notch, a hole, or a small hole reaching
//!   into the round; the top moved up, the round following.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces, offset_faces_with, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(what: &str, got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} vs {want}"
    );
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &up(o),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        &up(o),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The plane face square to z through `(0, 0, z)`.
fn flat_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let n = s.frame().z().as_vec();
                n.z.abs() > 1.0 - 1e-12 && (s.frame().origin().z - z).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

// ------------------------------------------------------------------- #23956

/// The napkin ring: the ball of radius 5 about the origin less the cylinder of radius 3
/// along z.
fn napkin_ring() -> Brep {
    let ball = scx_make::sphere(
        &Frame::WORLD,
        mm(5.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    op(
        &ball,
        &cylinder([0.0, 0.0, -6.0], 3.0, 12.0),
        BooleanOp::Subtract,
    )
}

/// The napkin ring grown by `d`, by Pappus. The ring is revolved about z and a point's
/// nearest point of it lies in its own meridian half-plane, so the grown ring is the meridian
/// section `S = {r >= 3, r^2 + z^2 <= 25}` grown by the disc of radius `d`, cut at the axis
/// `r >= 0`: `S` (first moment 128/3), the band `max(3 - d, 0) <= r <= 3` along the hole
/// (`4 (9 - max(3 - d, 0)^2)`), the band `5 <= rho <= 5 + d` along the ball for
/// `|z| <= rho 4/5` (`((5 + d)^3 - 125) / 3 2 (4/5)`), and at each rim `(3, +-4)` the
/// sector of radius `d` from the outward normal `(3, +-4) / 5` (angle `t0 = atan(4/3)` off
/// the axis' normal) round to `(-1, 0)`, or, past `d = 3`, to the axis at angle
/// `tm = acos(-3/d)`: the sector's moment `3 d^2 (tm - t0) / 2 + d^3 (sin tm - sin t0) / 3`
/// and, past 3, the triangle between it and the axis, `3 d sin tm / 2`. The volume is
/// `2 pi` times the sum; at `d = 1` it is `2 pi (332/3 + 3 (pi - t0))`, the pin test's.
fn grown_napkin_ring_volume(d: f64) -> f64 {
    let t0 = fmath::atan2(4.0, 3.0);
    let tm = if d > 3.0 { fmath::acos(-3.0 / d) } else { PI };
    let inner = (3.0 - d).max(0.0);
    let hole = 4.0 * (9.0 - inner * inner);
    let ball = (fmath::powi(5.0 + d, 3) - 125.0) * 8.0 / 15.0;
    let sector = 1.5 * d * d * (tm - t0) + d * d * d * (fmath::sin(tm) - fmath::sin(t0)) / 3.0;
    let triangle = 1.5 * d * fmath::sin(tm);
    2.0 * PI * (128.0 / 3.0 + hole + ball + 2.0 * (sector + triangle))
}

/// #23956 (solidcraft#23493): the napkin ring grown with rounded joins, by 1 (the issue's),
/// by 2.9 (just short of the rim's radius, where the pin's rim tube is still a ring torus),
/// and by 3.5 and 4 (past it, where the pin refuses the folded spindle tube): each builds
/// solid, at its closed form. scx rounds by a rolling ball, which trims what folds past the
/// axis, so it has no tube certificate to fail and builds the truth the pin refuses.
#[test]
fn a_napkin_ring_grows_by_its_rims_ring_tori() {
    let ring = napkin_ring();
    close("the ring", vol(&ring), 4.0 * PI * 64.0 / 3.0, 1e-9);
    close(
        "the pin's closed form",
        grown_napkin_ring_volume(1.0),
        2.0 * PI * (332.0 / 3.0 + 3.0 * (PI - fmath::atan2(4.0, 3.0))),
        1e-14,
    );
    close(
        "the closed form across the rim's radius",
        grown_napkin_ring_volume(3.0 + 1e-9),
        grown_napkin_ring_volume(3.0),
        1e-9,
    );
    for d in [1.0, 2.9, 3.5, 4.0] {
        let asks: Vec<(FaceId, Length)> = ring.faces().map(|f| (f.id(), mm(d))).collect();
        let got = with_cx(|cx| offset_faces(&ring, &asks, Join::Round, cx))
            .unwrap_or_else(|e| panic!("grown by {d}: {e:?}"))
            .body;
        assert_eq!(class(&got), Class::Solid, "grown by {d}");
        close(
            &format!("grown by {d}"),
            vol(&got),
            grown_napkin_ring_volume(d),
            1e-9,
        );
    }
}

/// TG22, a growth equal to a rim's radius: the grown napkin ring at `d = 3`, a rim's radius
/// (where the sector round the rim just reaches the axis, the hole closing), and 1e-6 either
/// side of it, each against [`grown_napkin_ring_volume`] (Pappus). At 3 itself it is the
/// closed form to 1e-9. Either side the answer is within a tenth of the surface's area times
/// the kernel's resolution (1e-6 mm: the grown surface, 805 mm^2 here, is placed to that),
/// which is 1.2e-4 mm^3 of 2076 and not a result of the round.
#[test]
fn a_napkin_ring_grown_by_exactly_its_rims_radius_builds() {
    let ring = napkin_ring();
    for (d, rel) in [(3.0 - 1e-6, 1e-7), (3.0, 1e-9), (3.0 + 1e-6, 1e-7)] {
        let asks: Vec<(FaceId, Length)> = ring.faces().map(|f| (f.id(), mm(d))).collect();
        let got = with_cx(|cx| offset_faces(&ring, &asks, Join::Round, cx))
            .unwrap_or_else(|e| panic!("grown by {d}: {e:?}"))
            .body;
        assert_eq!(class(&got), Class::Solid, "grown by {d}");
        close(
            &format!("grown by {d}"),
            vol(&got),
            grown_napkin_ring_volume(d),
            rel,
        );
    }
}

/// The first moment about the axis of the convex meridian polygon `poly` (counter-clockwise,
/// in `(r, z)`) grown by the disc of radius `d`, times `2 pi`: the volume of the solid of
/// revolution grown with rounded joins while `d` stays below the least `r` of the polygon (a
/// point's nearest point lies in its own meridian half-plane, and nothing crosses the axis).
/// Exact piece by piece: the polygon's own `int r dA`, each edge's rectangle `d` out along
/// its outward normal, and each vertex's sector of radius `d` between the two normals.
fn grown_revolved_volume(poly: &[[f64; 2]], d: f64) -> f64 {
    let n = poly.len();
    let mut moment = 0.0;
    for i in 0..n {
        let (p, q) = (poly[i], poly[(i + 1) % n]);
        moment += (p[0] + q[0]) * (p[0] * q[1] - q[0] * p[1]) / 6.0;
    }
    let normal = |p: [f64; 2], q: [f64; 2]| {
        let (e, l) = (
            [q[0] - p[0], q[1] - p[1]],
            fmath::hypot(q[0] - p[0], q[1] - p[1]),
        );
        ([e[1] / l, -e[0] / l], l)
    };
    for i in 0..n {
        let (p, q) = (poly[i], poly[(i + 1) % n]);
        let (nm, l) = normal(p, q);
        moment += l * d * (0.5 * (p[0] + q[0]) + 0.5 * d * nm[0]);
        let (before, _) = normal(poly[(i + n - 1) % n], p);
        let mut turn = fmath::atan2(nm[1], nm[0]) - fmath::atan2(before[1], before[0]);
        if turn < 0.0 {
            turn += 2.0 * PI;
        }
        let a0 = fmath::atan2(before[1], before[0]);
        let a1 = a0 + turn;
        moment += 0.5 * turn * d * d * p[0] + d * d * d * (fmath::sin(a1) - fmath::sin(a0)) / 3.0;
    }
    2.0 * PI * moment
}

/// The arc of the circle or ellipse `centre + (a cos t, b sin t)` from angle `lo` to `hi`, a
/// polygon of 20000 vertices.
fn meridian_arc(centre: [f64; 2], a: f64, b: f64, [lo, hi]: [f64; 2]) -> Vec<[f64; 2]> {
    let m = 20_000;
    (0..=m)
        .map(|i| {
            let t = lo + (hi - lo) * f64::from(i) / f64::from(m);
            [centre[0] + a * fmath::cos(t), centre[1] + b * fmath::sin(t)]
        })
        .collect()
}

/// The ring made by turning about z the meridian region bounded by the arc of the ellipse
/// about `centre` with semi-axes `a`, `b` between the angles `ends` and the straight bore
/// joining its rims, grown `d` with rounded joins on every face: its volume, and the truth,
/// [`grown_revolved_volume`] of the section's polygon. Both are returned for the caller.
fn grown_ring(
    centre: [f64; 2],
    a: f64,
    b: f64,
    ends: [f64; 2],
    d: f64,
) -> Result<[f64; 2], String> {
    let poly = meridian_arc(centre, a, b, ends);
    let (lo, hi) = (poly[0], poly[poly.len() - 1]);
    let p = Point2::new;
    let (lo, hi) = (p(lo[0], lo[1]), p(hi[0], hi[1]));
    let arc = Segment::ellipse(
        p(centre[0], centre[1]),
        Vec2::new(a, 0.0),
        b / a,
        [lo, hi],
        Sense::Forward,
    );
    let doc = Document::default();
    let region = Region::new(
        vec![arc, Segment::line(hi, lo)],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let xz = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let ring = scx_make::revolve(
        &region,
        &xz,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let asks: Vec<(FaceId, Length)> = ring.faces().map(|f| (f.id(), mm(d))).collect();
    let got = with_cx(|cx| offset_faces(&ring, &asks, Join::Round, cx))
        .map_err(|e| format!("grown by {d}: {e:?}"))?
        .body;
    assert_eq!(class(&got), Class::Solid, "grown by {d}");
    Ok([vol(&got), grown_revolved_volume(&poly, d)])
}

/// TG22's truth: the Minkowski moments of the napkin ring's section, a polygon, against
/// [`grown_napkin_ring_volume`] (Pappus, closed form) at d = 1, 2 and 2.9, to 1e-6.
#[test]
fn the_grown_meridian_moments_are_the_napkin_rings_closed_form() {
    let t = fmath::asin(0.8);
    let napkin = meridian_arc([0.0, 0.0], 5.0, 5.0, [-t, t]);
    for d in [1.0, 2.0, 2.9] {
        close(
            &format!("d {d}"),
            grown_revolved_volume(&napkin, d),
            grown_napkin_ring_volume(d),
            1e-6,
        );
    }
}

/// TG22, rings that are not the pin's napkin ring, grown with rounded joins against the exact
/// Minkowski moments of their (convex) meridian sections ([`grown_revolved_volume`], a polygon
/// of 20000 vertices, good to 1e-7 here, shown above against Pappus):
/// - the napkin ring's ball moved up 1.5 on the bore (rims at z -2.5 and 5.5, off the origin),
///   grown 1 and 2.9;
/// - a conical bore (radius `3 + z / 4`) through the ball, whose two rims differ in radius
///   (1.84 and 3.81) and height, grown 1 and 1.8.
#[test]
fn rings_off_the_origin_and_with_unequal_rims_grow_by_their_meridians_minkowski_sum() {
    type Case<'a> = (&'a str, [f64; 2], [f64; 2], &'a [f64]);
    let t = fmath::asin(0.8);
    let cases: [Case<'_>; 2] = [
        ("ball up 1.5", [0.0, 1.5], [-t, t], &[1.0, 2.9]),
        ("conical bore", [0.0, 0.0], cone_ends(), &[1.0, 1.8]),
    ];
    for (what, centre, ends, ds) in cases {
        for &d in ds {
            let [got, want] = grown_ring(centre, 5.0, 5.0, ends, d).unwrap();
            close(&format!("{what} grown {d}"), got, want, 1e-7);
        }
    }
}

/// TG22, a bore of radius 3 through a spheroid (semi-axes 5 across and 4 along z, so rims at
/// z = +-3.2), grown 1, 2 and 2.9: its ellipse-turned face is read on its net, offset as the
/// revolution of its offset meridian and continued by its margins (row `PF1737`; the base
/// continued first carried the ellipse past the axis). The pin builds it too, 4 faces each
/// (pin probe, 12-07: 615.7408, 1153.1990, 1753.3484).
#[test]
fn a_bore_through_a_spheroid_grows_by_its_meridians_minkowski_sum() {
    let t = fmath::asin(0.8);
    for d in [1.0, 2.0, 2.9] {
        let [got, want] = grown_ring([0.0, 0.0], 5.0, 4.0, [-t, t], d).unwrap();
        close(&format!("spheroid grown {d}"), got, want, 1e-7);
    }
}

/// The angles on the r 5 circle of the conical bore `r = 3 + z / 4`'s two rims: the roots of
/// `(3 + z / 4)^2 + z^2 = 25` (`z = (-1.5 +- sqrt(70.25)) / 2.125`).
fn cone_ends() -> [f64; 2] {
    let root = 70.25_f64.sqrt();
    [-1.5 - root, -1.5 + root].map(|n| {
        let z = n / 2.125;
        fmath::atan2(z, 3.0 + z / 4.0)
    })
}

/// The pin's `napkin_ring_rim_tubes_are_regular` (#25823, for #23493): each rim circle at
/// `z = +-4` has curvature `1 / 3`, so the tube of radius 1 about it is regular in every normal
/// direction, read either way. The outset half of the pin test is
/// `a_napkin_ring_grows_by_its_rims_ring_tori` above.
#[test]
fn napkin_ring_rim_tubes_are_regular() {
    let ring = napkin_ring();
    let mut rims = 0;
    for e in ring.edges() {
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            continue;
        };
        let scx_curve::Curve::Circle(c) = curve else {
            continue;
        };
        if (c.frame().origin().z.abs() - 4.0).abs() > 1e-9 {
            continue;
        }
        rims += 1;
        for outward in [false, true] {
            let got = scx_bodyq::tube_regularity(
                &ring,
                e.id(),
                1.0,
                outward,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(got, scx_bodyq::TubeRegularity::Regular, "outward {outward}");
        }
    }
    assert_eq!(rims, 2, "both rim circles are checked");
}

// ------------------------------------------------------------------- #23920

/// #23920: the block 30 x 20 x 10 shelled open at its top by 1.5 leaves a rim face 1.5
/// wide; moved in 0.2 it takes `0.2` times the rim's area off, the wall below it 8.5 deep.
#[test]
fn a_thin_rim_moves_in() {
    let b = block([0.0; 3], [30.0, 20.0, 10.0]);
    let top = flat_at(&b, 10.0);
    let cup = with_cx(|cx| shell(&b, &[top], mm(-1.5), Join::Extend, cx))
        .unwrap()
        .body;
    let shelled = vol(&cup);
    close("shelled", shelled, 6000.0 - 27.0 * 17.0 * 8.5, 1e-9);
    let rim = flat_at(&cup, 10.0);
    let got = with_cx(|cx| offset_faces(&cup, &[(rim, mm(-0.2))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("rim moved in 0.2: {e:?}"))
        .body;
    assert_eq!(class(&got), Class::Solid);
    let area = 30.0 * 20.0 - 27.0 * 17.0;
    close("rim moved in 0.2", vol(&got), shelled - 0.2 * area, 1e-9);
}

/// TG23 (#23920's app-layer tests, "moves in too far", have no kernel counterpart; the first
/// test above is one rim, 1.5 wide, in 0.2). The block 30 x 20 x 10 shelled open at its top by
/// `w` and its rim moved in `d`: the rim `w` wide, `0.05` in, takes `0.05` times its area off
/// (`600 - (30 - 2w)(20 - 2w)`) for `w` 0.1 and 0.5, each against that closed form.
#[test]
fn thin_rims_move_in_by_their_area_times_the_depth() {
    for w in [0.1, 0.5] {
        let b = block([0.0; 3], [30.0, 20.0, 10.0]);
        let top = flat_at(&b, 10.0);
        let cup = with_cx(|cx| shell(&b, &[top], mm(-w), Join::Extend, cx))
            .unwrap()
            .body;
        let inner = (30.0 - 2.0 * w) * (20.0 - 2.0 * w);
        let wall = 10.0 - w;
        close("shelled", vol(&cup), 6000.0 - inner * wall, 1e-9);
        let rim = flat_at(&cup, 10.0);
        let got = with_cx(|cx| offset_faces(&cup, &[(rim, mm(-0.05))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("rim {w} moved in 0.05: {e:?}"))
            .body;
        assert_eq!(class(&got), Class::Solid, "{w}");
        close(
            &format!("rim {w} moved in"),
            vol(&got),
            vol(&cup) - 0.05 * (600.0 - inner),
            1e-9,
        );
    }
}

/// TG23: a rim moved in past the wall's depth. The pin's app layer refuses ("moves in too
/// far"); the kernel has no such refusal and its answer is the geometry, checked here (the
/// premise of a typed refusal is stale). The wall stands 8.5 above the cup's floor. Moved in
/// `d` the rim's ring column, `d` deep, is cut away: up to 8.5 the wall shortens; at 8.5 the
/// wall is gone and the body is the 30 x 20 x 1.5 floor. Past it the cavity's floor, inside the
/// rim's outline, goes along (rows PF8476 and PF8492), as under any hole, and no island of it stays:
/// `600 (10 - d)`. At 10 (the whole height) and beyond nothing is left, and the
/// refusal says how far it can go.
#[test]
fn a_rim_moved_in_past_the_walls_depth_takes_the_floor_along() {
    let b = block([0.0; 3], [30.0, 20.0, 10.0]);
    let top = flat_at(&b, 10.0);
    let cup = with_cx(|cx| shell(&b, &[top], mm(-1.5), Join::Extend, cx))
        .unwrap()
        .body;
    let rim = flat_at(&cup, 10.0);
    let area = 30.0 * 20.0 - 27.0 * 17.0;
    for d in [8.4, 8.5, 8.6, 9.0, 9.9] {
        let got = with_cx(|cx| {
            offset_faces_with(
                &cup,
                &[(rim, mm(-d))],
                Join::Extend,
                scx_local::PastEnd::AsBefore,
                cx,
            )
        })
        .unwrap_or_else(|e| panic!("rim moved in {d}: {e:?}"))
        .body;
        let what = format!("rim moved in {d}");
        assert_eq!(class(&got), Class::Solid, "{what}");
        let shortened = vol(&cup) - area * d;
        let left = if d > 8.5 {
            600.0 * (10.0 - d)
        } else {
            shortened
        };
        close(&what, vol(&got), left, 1e-9);
    }
    for d in [10.0, 10.5, 20.0] {
        let got = with_cx(|cx| {
            offset_faces_with(
                &cup,
                &[(rim, mm(-d))],
                Join::Extend,
                scx_local::PastEnd::AsBefore,
                cx,
            )
        });
        assert!(
            matches!(got, Err(OffsetError::NoRoom { .. } | OffsetError::NoSolid)),
            "rim moved in {d}: {:?}",
            got.map(|d| vol(&d.body))
        );
    }
    close(
        "the wall gone",
        vol(&with_cx(|cx| {
            offset_faces_with(
                &cup,
                &[(rim, mm(-8.5))],
                Join::Extend,
                scx_local::PastEnd::AsBefore,
                cx,
            )
        })
        .unwrap()
        .body),
        30.0 * 20.0 * 1.5,
        1e-9,
    );
}

// ------------------------------------------------------------------- #23106

/// The edges whose curve's points at a few parameters all satisfy `on`.
fn edges(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4).all(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 4.0;
                on(curve.point(t))
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// A cylinder of radius `radius` and height `height` on the xy plane, its top rim rounded
/// `round`.
fn rim_rounded(radius: f64, height: f64, round: f64) -> Brep {
    let b = cylinder([0.0; 3], radius, height);
    let rim = edges(&b, |p| {
        (p.z - height).abs() < 1e-7 && (fmath::hypot(p.x, p.y) - radius).abs() < 1e-7
    });
    assert!(!rim.is_empty(), "the top rim");
    let ask = BlendAsk {
        edges: rim,
        section: Section::Circle,
        size: Size::Radius(mm(round)),
    };
    with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body
}

/// A rim-rounded cylinder's volume: the round leaves out the `r x r` square at the rim (its
/// centroid at `R - r/2`) less the quarter disc of the round's section (its centroid at
/// `R - r + 4r/(3 pi)`), each turned about the axis (Pappus).
fn rim_rounded_volume(radius: f64, height: f64, round: f64) -> f64 {
    let (big, r) = (radius, round);
    PI * big * big * height
        - 2.0
            * PI
            * (r * r * (big - r / 2.0) - (PI * r * r / 4.0) * (big - r + 4.0 * r / (3.0 * PI)))
}

/// What a rim round of radius `round` on a cylinder of radius `radius` leaves out under its
/// top plane, over the part of a region whose angular width at radius `rho` is `width(rho)`:
/// the integral over `rho` in `[lo, hi]` (within the round) of
/// `(r - sqrt(r^2 - (rho - (R - r))^2)) width(rho) rho`, by the midpoint rule after
/// `rho = hi - (hi - lo) u^2` (which takes the square-root end at `hi` out of the integrand).
fn round_gap(radius: f64, round: f64, lo: f64, hi: f64, width: impl Fn(f64) -> f64) -> f64 {
    let inner = radius - round;
    let n = 200_000;
    let mut sum = 0.0;
    for i in 0..n {
        let u = (f64::from(i) + 0.5) / f64::from(n);
        let rho = hi - (hi - lo) * u * u;
        let drho = 2.0 * (hi - lo) * u / f64::from(n);
        let gap = round
            - (round * round - (rho - inner) * (rho - inner))
                .max(0.0)
                .sqrt();
        sum += gap * width(rho) * rho * drho;
    }
    sum
}

/// `body`'s top plane at `z` moved up `d`, solid.
fn top_moved(body: &Brep, z: f64, d: f64, case: &str) -> Brep {
    let top = flat_at(body, z);
    let got = with_cx(|cx| offset_faces(body, &[(top, mm(d))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .body;
    assert_eq!(class(&got), Class::Solid, "{case}");
    got
}

/// #23106 (#22810): a cylinder r 20, 60 high, its rim rounded r 2, with a 4 wide notch cut
/// through the rim at +y down to z 50 (x in [-2, 2], y from 16 out), its top moved up 2.
/// The result is the part modelled 2 taller: the rounded cylinder 62 high less the notch,
/// 12 deep inside the round's contact circle (rho 18) and down to the round outside it.
#[test]
fn a_rim_round_a_notch_cuts_follows_the_top() {
    let part = rim_rounded(20.0, 60.0, 2.0);
    let notch = block([-2.0, 16.0, 50.0], [4.0, 6.0, 11.0]);
    let body = op(&part, &notch, BooleanOp::Subtract);
    let got = top_moved(&body, 60.0, 2.0, "notch");
    // the notch's footprint in the disc: x in [-2, 2], 16 <= y <= sqrt(400 - x^2)
    let footprint = 2.0 * 396f64.sqrt() + 400.0 * fmath::asin(0.1) - 64.0;
    let gap = round_gap(20.0, 2.0, 18.0, 20.0, |rho| 2.0 * fmath::asin(2.0 / rho));
    let want = rim_rounded_volume(20.0, 62.0, 2.0) - (12.0 * footprint - gap);
    close("notch", vol(&got), want, 1e-9);
}

/// #23106 (#22810): the same cylinder with a hole r 2 at x 17 down to z 50, its wall cutting
/// the round (rho 15 to 19 across the contact circle at 18), the top moved up 2: the rounded
/// cylinder 62 high less the hole, 12 deep but where the round dips under the top.
#[test]
fn a_rim_round_a_hole_cuts_follows_the_top() {
    let part = rim_rounded(20.0, 60.0, 2.0);
    let body = op(
        &part,
        &cylinder([17.0, 0.0, 50.0], 2.0, 11.0),
        BooleanOp::Subtract,
    );
    let got = top_moved(&body, 60.0, 2.0, "hole");
    // the hole's angular width at rho: rho^2 + 17^2 - 34 rho cos(phi) <= 4
    let gap = round_gap(20.0, 2.0, 18.0, 19.0, |rho| {
        2.0 * fmath::acos(((rho * rho + 285.0) / (34.0 * rho)).clamp(-1.0, 1.0))
    });
    let want = rim_rounded_volume(20.0, 62.0, 2.0) - (PI * 4.0 * 12.0 - gap);
    close("hole", vol(&got), want, 1e-9);
}

/// #23106 (#18277's script): a cylinder r 1, 3 high, its rim rounded r 0.1, a hole r 0.12
/// at x 0.85 down to z 2 reaching into the round (rho 0.73 to 0.97, the contact circle at
/// 0.9), the top moved up 0.8.
#[test]
fn a_small_hole_into_the_rim_round_follows_the_top_up() {
    let part = rim_rounded(1.0, 3.0, 0.1);
    let (c, h) = (0.85, 0.12);
    let body = op(&part, &cylinder([c, 0.0, 2.0], h, 1.5), BooleanOp::Subtract);
    let got = top_moved(&body, 3.0, 0.8, "small hole");
    let gap = round_gap(1.0, 0.1, 0.9, c + h, |rho| {
        2.0 * fmath::acos(((rho * rho + c * c - h * h) / (2.0 * c * rho)).clamp(-1.0, 1.0))
    });
    let want = rim_rounded_volume(1.0, 3.8, 0.1) - (PI * h * h * 1.8 - gap);
    close("small hole", vol(&got), want, 1e-9);
}

/// #24678 (#18277's script, the hole off the cylinder's seam): the part above with the hole
/// turned about the axis by -0.6131, pi/2 and pi, its tool from z 2 to the top. The round's
/// seam stays in the face; the volume is the one above.
#[test]
fn a_small_hole_into_the_rim_round_off_its_seam_follows_the_top_up() {
    let (c, h) = (0.85, 0.12);
    let gap = round_gap(1.0, 0.1, 0.9, c + h, |rho| {
        2.0 * fmath::acos(((rho * rho + c * c - h * h) / (2.0 * c * rho)).clamp(-1.0, 1.0))
    });
    let want = rim_rounded_volume(1.0, 3.8, 0.1) - (PI * h * h * 1.8 - gap);
    for at in [-0.6131, PI / 2.0, PI] {
        let part = rim_rounded(1.0, 3.0, 0.1);
        let centre = [c * fmath::cos(at), c * fmath::sin(at), 2.0];
        let body = op(&part, &cylinder(centre, h, 1.0), BooleanOp::Subtract);
        let case = format!("hole at {at}");
        let got = top_moved(&body, 3.0, 0.8, &case);
        close(&case, vol(&got), want, 1e-9);
    }
}

/// `b` turned and moved in space; its ids stay.
fn turned(b: &Brep) -> Brep {
    let at = Point3::new(3.0, -7.0, 11.0);
    let map = Affine::rotation(at, Vec3::new(0.3, -0.5, 0.8), 0.7).unwrap();
    let mut d = b.clone().into_draft();
    let doc = Document::default();
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// `b` with each edge between two points of it rounded by its radius.
fn rounds(mut b: Brep, at: &[(f64, [Point3; 2])]) -> Brep {
    for &(r, [p, q]) in at {
        let d = q - p;
        let on = edges(&b, |x| {
            let t = (x - p).dot(d) / d.dot(d);
            (-1e-9..=1.0 + 1e-9).contains(&t) && x.distance(p + d * t) < 1e-7
        });
        assert_eq!(on.len(), 1);
        let ask = BlendAsk {
            edges: on,
            section: Section::Circle,
            size: Size::Radius(mm(r)),
        };
        b = with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body;
    }
    b
}

/// The top of `b`, at `z`, moved by `d`: the volume, or the refusal. Turned in space it is the
/// same volume, or refused as well (PF808: the heal's reach is held in the frame of the
/// piece's first deleted face, so its boxes are as tight turned as along the axes).
fn both_ways(b: &Brep, z: f64, d: f64) -> Result<f64, OffsetError> {
    let top = flat_at(b, z);
    let [flat, askew] = [b.clone(), turned(b)].map(|b| {
        with_cx(|cx| offset_faces(&b, &[(top, mm(d))], Join::Extend, cx)).map(|d| {
            assert_eq!(class(&d.body), Class::Solid);
            vol(&d.body)
        })
    });
    match (&flat, askew) {
        (Ok(f), Ok(w)) => close("turned", w, *f, 1e-9),
        (Err(_), Err(_)) => {}
        (f, w) => panic!("turned in space: {w:?}, along the axes: {f:?}"),
    }
    flat
}

/// The top of `b`, at `z`, moved by `d`, and the same turned in space: both build, to the
/// same volume (PF808: a plane face is held in its own plane, not only in its box along the
/// axes, so the heal names no face the turned box meets and the face does not).
fn turned_too(b: &Brep, z: f64, d: f64) -> f64 {
    let top = flat_at(b, z);
    let [flat, askew] = [b.clone(), turned(b)].map(|b| {
        let d = with_cx(|cx| offset_faces(&b, &[(top, mm(d))], Join::Extend, cx)).unwrap();
        assert_eq!(class(&d.body), Class::Solid);
        vol(&d.body)
    });
    close("turned", askew, flat, 1e-9);
    flat
}

/// The piece of the top front edge of a block 10 high from `x0` to `x1`, rounded by `r`.
fn piece(r: f64, x0: f64, x1: f64) -> (f64, [Point3; 2]) {
    (r, [Point3::new(x0, 0.0, 10.0), Point3::new(x1, 0.0, 10.0)])
}

/// What a round of radius `r` takes off a square edge, per length.
fn off(r: f64) -> f64 {
    r * r * (1.0 - PI / 4.0)
}

/// A block whose top front edge a notch parts in two, its top moved up 2: each piece keeps its
/// own round or stays sharp (PF678: rounds of two sizes between the same two faces).
#[test]
fn each_piece_of_a_parted_edge_keeps_its_round_or_stays_sharp() {
    let cut = op(
        &block([0.0; 3], [30.0, 20.0, 10.0]),
        &block([12.0, -1.0, 4.0], [6.0, 5.0, 8.0]),
        BooleanOp::Subtract,
    );
    for [r0, r1] in [
        [1.0, 0.0],
        [0.0, 1.0],
        [1.0, 1.0],
        [1.0, 2.0],
        [2.0, 1.0],
        [0.3, 3.5],
    ] {
        let at: Vec<_> = [piece(r0, 0.0, 12.0), piece(r1, 18.0, 30.0)]
            .into_iter()
            .filter(|p| p.0 > 0.0)
            .collect();
        // 30 x 20 x 12 less the notch, 6 x 4 and 8 deep.
        let want = 7200.0 - 192.0 - 12.0 * (off(r0) + off(r1));
        let got = turned_too(&rounds(cut.clone(), &at), 10.0, 2.0);
        close("parted edge", got, want, 1e-9);
    }
}

/// Two notches part the edge in three, two of the rounds alike: the pieces are told apart by the
/// faces they end on. And a half round notch, whose one wall both pieces end on.
#[test]
fn three_pieces_and_pieces_ending_on_one_wall_keep_their_rounds() {
    let plain = block([0.0; 3], [30.0, 20.0, 10.0]);
    let notch = |b: &Brep, x: f64| {
        let tool = block([x, -1.0, 4.0], [4.0, 5.0, 8.0]);
        op(b, &tool, BooleanOp::Subtract)
    };
    let cut = notch(&notch(&plain, 8.0), 18.0);
    for r in [[1.0, 2.0, 1.0], [1.0, 1.0, 2.0], [0.5, 1.0, 2.0]] {
        let at = [
            piece(r[0], 0.0, 8.0),
            piece(r[1], 12.0, 18.0),
            piece(r[2], 22.0, 30.0),
        ];
        let want = 7200.0 - 256.0 - 8.0 * off(r[0]) - 6.0 * off(r[1]) - 8.0 * off(r[2]);
        let got = turned_too(&rounds(cut.clone(), &at), 10.0, 2.0);
        close("three pieces", got, want, 1e-9);
    }
    let round = op(
        &plain,
        &cylinder([15.0, 0.0, 4.0], 3.0, 8.0),
        BooleanOp::Subtract,
    );
    let body = rounds(round, &[piece(1.0, 0.0, 12.0), piece(2.0, 18.0, 30.0)]);
    // The truth is the part made 2 taller and the same edges rounded.
    let tall = op(
        &block([0.0; 3], [30.0, 20.0, 12.0]),
        &cylinder([15.0, 0.0, 4.0], 3.0, 10.0),
        BooleanOp::Subtract,
    );
    let up = |(r, p): (f64, [Point3; 2])| (r, p.map(|p| p + Vec3::Z * 2.0));
    let tall = rounds(
        tall,
        &[up(piece(1.0, 0.0, 12.0)), up(piece(2.0, 18.0, 30.0))],
    );
    let got = turned_too(&body, 10.0, 2.0);
    close("one wall", got, vol(&tall), 1e-9);
}

/// #23106 with two notches, a quarter turn apart: the round is in two pieces between the same
/// two faces, and one blend goes back on both.
#[test]
fn a_rim_round_two_notches_cut_follows_the_top() {
    let part = rim_rounded(20.0, 60.0, 2.0);
    let one = op(
        &part,
        &block([-2.0, 16.0, 50.0], [4.0, 6.0, 11.0]),
        BooleanOp::Subtract,
    );
    let body = op(
        &one,
        &block([16.0, -2.0, 50.0], [6.0, 4.0, 11.0]),
        BooleanOp::Subtract,
    );
    let got = top_moved(&body, 60.0, 2.0, "two notches");
    let footprint = 2.0 * 396f64.sqrt() + 400.0 * fmath::asin(0.1) - 64.0;
    let gap = round_gap(20.0, 2.0, 18.0, 20.0, |rho| 2.0 * fmath::asin(2.0 / rho));
    let want = rim_rounded_volume(20.0, 62.0, 2.0) - 2.0 * (12.0 * footprint - gap);
    close("two notches", vol(&got), want, 1e-9);
}

// ------------------------------------------------------------------- PF735

/// The block `size` with its four top edges rounded 2 and mitred, `cuts` taken off.
fn mitred(size: [f64; 3], cuts: &[Brep]) -> Brep {
    let b = block([0.0; 3], size);
    let ask = BlendAsk {
        edges: edges(&b, |p| (p.z - size[2]).abs() < 1e-7),
        section: Section::Circle,
        size: Size::Radius(mm(2.0)),
    };
    let b = with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body;
    cuts.iter().fold(b, |b, c| op(&b, c, BooleanOp::Subtract))
}

/// Its volume uncut: at `t` under the top each side is in by `w = r - sqrt(2 r t - t^2)`, so
/// `a b c - 2 (a + b) int w + 4 int w^2` with `int w = r^2 (1 - pi/4)` and
/// `int w^2 = r^3 (5/3 - pi/2)`.
fn mitred_volume([a, b, c]: [f64; 3]) -> f64 {
    a * b * c - 2.0 * (a + b) * off(2.0) + 32.0 * (5.0 / 3.0 - PI / 2.0)
}

/// A block's four mitred rounds cut by a notch in one side follow the top: the rounds are one
/// chain from one wall of the notch round to the other. The notch takes off its footprint to the
/// top less what the round had taken already.
#[test]
fn mitred_rounds_a_notch_cuts_follow_the_top() {
    let size = [40.0, 30.0, 20.0];
    for (x, w) in [(18.0, 4.0), (2.5, 4.0), (3.0, 34.0), (30.0, 7.0)] {
        let notch = block([x, -1.0, 12.0], [w, 5.0, 30.0]);
        let body = mitred(size, &[notch]);
        for d in [2.0, -1.0, 15.0] {
            let want = mitred_volume([40.0, 30.0, 20.0 + d]) - w * (4.0 * (8.0 + d) - off(2.0));
            let got = both_ways(&body, 20.0, d).unwrap();
            close(&format!("{x} {w} {d}"), got, want, 1e-12);
        }
    }
    // No notch, and the sides moved out under a top that stays.
    let plain = mitred(size, &[]);
    let got = both_ways(&plain, 20.0, 2.0).unwrap();
    close("plain", got, mitred_volume([40.0, 30.0, 22.0]), 1e-9);
    let sides: Vec<_> = plain
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() < 0.5))
        .map(|f| (f.id(), mm(1.0)))
        .collect();
    assert_eq!(sides.len(), 4);
    let got = with_cx(|cx| offset_faces(&plain, &sides, Join::Extend, cx)).unwrap();
    assert_eq!(class(&got.body), Class::Solid);
    close(
        "sides",
        vol(&got.body),
        mitred_volume([42.0, 32.0, 20.0]),
        1e-12,
    );
}

/// Bites that touch, overlap or lean: each is the part made taller, or refused.
#[test]
fn notches_that_touch_overlap_or_lean_are_exact_or_refused() {
    let size = |h: f64| [40.0, 30.0, h];
    let at = |x: f64, y: f64, z: f64, w: f64, l: f64| block([x, y, z], [w, l, 40.0]);
    // A notch with its inner corner at `y`, one wall along `(dx, -1)` from there.
    let lean = |y: f64, dx: f64, w: f64| {
        let o = Point3::new(20.0, y, 12.0);
        let frame = Frame::new(o, Vec3::Z, Vec3::new(dx, -1.0, 0.0)).unwrap();
        with_cx(|cx| scx_make::block(&frame, [20.0, w, 40.0].map(mm), cx))
            .unwrap()
            .body
    };
    let cases: Vec<(&str, bool, Vec<Brep>)> = vec![
        (
            "stepped",
            true,
            vec![
                at(18.0, -1.0, 12.0, 4.0, 5.0),
                at(20.0, -1.0, 12.0, 4.0, 8.0),
            ],
        ),
        (
            "stepped floor",
            true,
            vec![
                at(18.0, -1.0, 12.0, 4.0, 5.0),
                at(20.0, -1.0, 15.0, 4.0, 5.0),
            ],
        ),
        (
            "side by side",
            true,
            vec![
                at(14.0, -1.0, 12.0, 4.0, 5.0),
                at(18.0, -1.0, 12.0, 4.0, 5.0),
            ],
        ),
        (
            "two in one side",
            true,
            vec![
                at(8.0, -1.0, 12.0, 4.0, 5.0),
                at(24.0, -1.0, 12.0, 4.0, 5.0),
            ],
        ),
        (
            "two sides",
            true,
            vec![
                at(18.0, -1.0, 12.0, 4.0, 5.0),
                at(-1.0, 10.0, 12.0, 5.0, 4.0),
            ],
        ),
        ("a corner", true, vec![at(-1.0, -1.0, 12.0, 5.0, 5.0)]),
        (
            "round notch",
            true,
            vec![cylinder([20.0, 0.0, 12.0], 4.0, 40.0)],
        ),
        ("askew", true, vec![lean(4.0, 0.3, 5.0)]),
        ("point in", true, vec![lean(6.0, -1.0, 20.0)]),
        (
            "touch at an edge",
            false,
            vec![
                at(14.0, -1.0, 12.0, 4.0, 5.0),
                at(18.0, 4.0, 12.0, 4.0, 5.0),
            ],
        ),
        ("near a corner", false, vec![at(1.0, -1.0, 12.0, 5.0, 5.0)]),
        (
            "short of the side",
            false,
            vec![at(18.0, 1.0, 12.0, 4.0, 5.0)],
        ),
        ("hole", false, vec![cylinder([20.0, 2.5, 12.0], 1.5, 40.0)]),
    ];
    for (what, builds, cuts) in cases {
        let body = mitred(size(20.0), &cuts);
        match both_ways(&body, 20.0, 2.0) {
            Ok(v) => close(what, v, vol(&mitred(size(22.0), &cuts)), 1e-12),
            Err(e) => assert!(!builds, "{what}: {e:?}"),
        }
    }
}

/// A drill of radius `r` from `base`, 20 long, square to z at `angle` from x about the origin.
fn radial(base: [f64; 3], r: f64, angle: f64) -> Brep {
    let (c, s) = (fmath::cos(angle), fmath::sin(angle));
    let at = Frame::new(
        Point3::new(
            c * base[0] - s * base[1],
            s * base[0] + c * base[1],
            base[2],
        ),
        Vec3::new(c, s, 0.0),
        Vec3::Z,
    )
    .unwrap();
    with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(20.0), cx))
        .unwrap()
        .body
}

/// What `radial([10, y, z], r, _)` takes out of a cylinder r 20 about z: the integral over the
/// drill's section of `sqrt(400 - (y + r sin t)^2) - 10`, by the midpoint rule in `t` (a
/// smooth periodic integrand, so to rounding).
fn radial_volume(y: f64, r: f64) -> f64 {
    let n = 2000;
    (0..n)
        .map(|i| {
            let t = 2.0 * PI * (f64::from(i) + 0.5) / f64::from(n);
            let (c, s) = (r * fmath::cos(t), y + r * fmath::sin(t));
            c * c * ((400.0 - s * s).sqrt() - 10.0)
        })
        .sum::<f64>()
        * (2.0 * PI / f64::from(n))
}

/// What two drills `radial([10, 0, z], r, _)` turned `turn` from each other both take out of
/// the cylinder r 20: at the height `r sin t` each is a strip `w = r cos t` to each side of its
/// axis, and half of what the strips share (the half past the line midway) is under the circle,
/// under the far side of the other strip and over the other drill's end.
fn shared_radial_volume(r: f64, turn: f64) -> f64 {
    let (s, c) = (fmath::sin(0.5 * turn), fmath::cos(0.5 * turn));
    let n = 200_000;
    let mut sum = 0.0;
    for i in 0..n {
        let w = r * fmath::cos(PI * ((f64::from(i) + 0.5) / f64::from(n) - 0.5));
        let end = w * c - 10.0 * s;
        if end <= 0.0 {
            continue;
        }
        // from the midway line to `arc` the circle bounds it, from there to `end` the strip
        let arc = (20.0 * fmath::sin(fmath::asin(w / 20.0) - 0.5 * turn)).max(0.0);
        let disc = 0.5 * (arc * (400.0 - arc * arc).sqrt() + 400.0 * fmath::asin(arc / 20.0));
        let under = (10.0 * arc + 0.5 * arc * arc * s) / c;
        let height = (w - arc * c) / s - (10.0 + arc * s) / c;
        sum += 2.0 * (disc - under + 0.5 * (end - arc) * height) * w;
    }
    sum * PI / f64::from(n)
}

/// #23106 for holes across the side: a cylinder r 20, 60 high, its rim rounded r 2, drilled
/// square to its axis through the round alone (z 59) or across its lower rail (z 58), the top
/// moved up 2. The round is then above z 60 and each hole comes out on the cylinder. The holes
/// lie on the cylinder's seam, off it, with their own seam on it, beside and above each other,
/// and overlapping (PF676: the edges the walls meet in run on with them).
#[test]
fn radial_holes_into_a_rim_round_follow_the_top() {
    let hole =
        |z: f64, r: f64, angle: f64| (radial([10.0, 0.0, z], r, angle), radial_volume(0.0, r));
    // one that overlaps the hole of its size 0.03 before it
    let next = |z: f64, r: f64, angle: f64| {
        let (d, v) = hole(z, r, angle);
        (d, v - shared_radial_volume(r, 0.03))
    };
    let cases = [
        ("on the seam", vec![hole(59.0, 0.5, 0.0)]),
        ("off the seam", vec![hole(59.0, 0.5, 2.0)]),
        ("across the seam", vec![hole(59.0, 0.5, 0.01)]),
        ("touching the seam", vec![hole(59.0, 0.5, 0.025)]),
        (
            "off the axis",
            vec![(radial([10.0, 5.0, 59.0], 0.5, 1.0), radial_volume(5.0, 0.5))],
        ),
        ("two", vec![hole(59.0, 0.5, 0.0), hole(59.0, 0.5, 2.0)]),
        (
            "side by side",
            vec![hole(59.0, 0.5, 2.0), hole(59.0, 0.5, 2.11)],
        ),
        (
            "one above the other",
            vec![hole(58.6, 0.4, 0.0), hole(59.5, 0.3, 0.0)],
        ),
        ("across the rail", vec![hole(58.0, 0.8, 0.0)]),
        ("across the rail, askew", vec![hole(58.0, 0.8, 0.02)]),
        (
            "across the rail and above",
            vec![hole(58.0, 0.8, 0.0), hole(59.3, 0.3, 0.0)],
        ),
        (
            "across the rail and beside",
            vec![hole(58.0, 0.8, 0.0), hole(59.0, 0.5, 2.0)],
        ),
        (
            "overlapping",
            vec![hole(59.0, 0.5, 2.0), next(59.0, 0.5, 2.03)],
        ),
        (
            "overlapping on the seam",
            vec![hole(59.0, 0.5, -0.015), next(59.0, 0.5, 0.015)],
        ),
    ];
    for (what, holes) in cases {
        let body = holes
            .iter()
            .fold(rim_rounded(20.0, 60.0, 2.0), |b, (d, _)| {
                op(&b, d, BooleanOp::Subtract)
            });
        let want = rim_rounded_volume(20.0, 62.0, 2.0) - holes.iter().map(|h| h.1).sum::<f64>();
        let top = flat_at(&body, 60.0);
        for (way, b) in [("", body.clone()), (", turned", turned(&body))] {
            let got = with_cx(|cx| offset_faces(&b, &[(top, mm(2.0))], Join::Extend, cx))
                .unwrap_or_else(|e| panic!("{what}{way}: {e:?}"))
                .body;
            assert_eq!(class(&got), Class::Solid, "{what}{way}");
            close(&format!("{what}{way}"), vol(&got), want, 1e-9);
        }
    }
}

/// #23106 for two holes that overlap, down to z 50 across the top's rail of a cylinder r 20
/// rounded r 2, drilled from below and from above, the top moved up 2 (PF676): both walls run
/// on, and the edge they meet in with them.
#[test]
fn two_holes_that_overlap_in_a_rim_round_follow_the_top() {
    let turn = PI / 18.0;
    // each 2 to each side of its middle, 17 out
    let d = 34.0 * fmath::sin(0.5 * turn);
    let lens = 8.0 * fmath::acos(0.25 * d) - 0.5 * d * (16.0 - d * d).sqrt();
    let gap = round_gap(20.0, 2.0, 18.0, 19.0, |rho| {
        let wide = 2.0 * fmath::acos(((rho * rho + 285.0) / (34.0 * rho)).clamp(-1.0, 1.0));
        wide + wide.min(turn)
    });
    let down = |a: f64, z: Vec3| {
        let (s, c) = (fmath::sin(a), fmath::cos(a));
        let from = if z.z > 0.0 { 50.0 } else { 80.0 };
        let at = Frame::new(Point3::new(17.0 * c, 17.0 * s, from), z, Vec3::X).unwrap();
        with_cx(|cx| scx_make::cylinder(&at, mm(2.0), mm(30.0), cx))
            .unwrap()
            .body
    };
    let want = rim_rounded_volume(20.0, 62.0, 2.0) - 12.0 * (8.0 * PI - lens) + gap;
    for (what, z, a) in [
        ("from below", Vec3::Z, 0.2),
        ("from above", -Vec3::Z, 2.0),
        ("across the seam", Vec3::Z, -0.1),
    ] {
        let body = [a, a + turn]
            .iter()
            .fold(rim_rounded(20.0, 60.0, 2.0), |b, a| {
                op(&b, &down(*a, z), BooleanOp::Subtract)
            });
        let got = both_ways(&body, 60.0, 2.0).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        close(what, got, want, 1e-9);
    }
}

/// Holes into a rim round with the top moved by `d`: the part made again at its new height, or
/// refused. `builds` says which; the pin refuses those marked.
#[test]
fn holes_into_a_rim_round_are_exact_or_refused() {
    let side = |z: f64, r: f64, angle: f64| radial([10.0, 0.0, z], r, angle);
    let down = |x: f64, y: f64, r: f64| cylinder([x, y, 50.0], r, 30.0);
    let through = {
        let at = Frame::new(Point3::new(-30.0, 0.0, 59.0), Vec3::X, Vec3::Y).unwrap();
        with_cx(|cx| scx_make::cylinder(&at, mm(0.5), mm(60.0), cx))
            .unwrap()
            .body
    };
    let one = || vec![side(59.0, 0.5, 2.0)];
    let cases = [
        ("through both sides", true, 2.0, vec![through]),
        (
            "one drill through another",
            true,
            2.0,
            vec![side(59.0, 0.5, 2.0), side(59.0, 0.5, 2.06)],
        ),
        (
            "with a hole down the top's rail",
            true,
            2.0,
            vec![side(59.0, 0.5, 2.0), down(17.0, 1.0, 2.0)],
        ),
        (
            "across the rail, with one down the top's",
            true,
            2.0,
            vec![side(58.0, 0.8, 0.0), down(8.0, 15.0, 2.0)],
        ),
        // the pin refuses these two
        (
            "across the rail off the seam",
            false,
            2.0,
            vec![side(58.0, 0.8, 2.0)],
        ),
        (
            "two across the rail that overlap",
            false,
            2.0,
            vec![side(58.0, 0.8, 0.0), side(58.0, 0.8, 0.05)],
        ),
        (
            "two of two sizes down the top's rail that overlap",
            true,
            2.0,
            vec![down(16.7, 2.9, 2.0), down(16.1, 5.2, 1.5)],
        ),
        (
            "two that overlap down the top's rail and one across",
            true,
            2.0,
            vec![
                down(16.7, 2.9, 2.0),
                down(16.0, 5.8, 2.0),
                side(59.0, 0.5, 2.0),
            ],
        ),
        // the pin builds this one, and refuses the next
        (
            "three down the top's rail that overlap",
            false,
            2.0,
            vec![
                down(16.7, 2.9, 2.0),
                down(16.0, 5.8, 2.0),
                down(14.7, 8.5, 2.0),
            ],
        ),
        (
            "two that overlap, one of them out through the side",
            false,
            2.0,
            vec![down(16.7, 2.9, 2.0), down(17.4, 6.3, 2.0)],
        ),
        // the new round is to be cut by a hole that does not reach its rails
        (
            "a hole down the round",
            true,
            2.0,
            vec![down(16.6, 9.6, 0.3)],
        ),
        (
            "a hole down the round and a radial one",
            true,
            2.0,
            vec![down(16.6, 9.6, 0.3), side(59.0, 0.5, 2.0)],
        ),
        ("up less than the round", false, 0.5, one()),
        ("down less than the round", false, -0.25, one()),
        ("down past the hole", false, -3.0, one()),
    ];
    for (what, builds, d, cuts) in cases {
        let part = |h: f64| {
            cuts.iter().fold(rim_rounded(20.0, h, 2.0), |b, c| {
                op(&b, c, BooleanOp::Subtract)
            })
        };
        match both_ways(&part(60.0), 60.0, d) {
            Ok(v) => close(what, v, vol(&part(60.0 + d)), 1e-9),
            Err(e) => assert!(!builds, "{what}: {e:?}"),
        }
    }
}

/// Row `PF809`: a hole down the round (r 0.3 at (16.6, 9.6), up from z 50), its mouth whole in
/// the strip the round takes, clear of both rails, with the top moved up 2. The round made
/// again at z 62 opens the hole (the blend keeps the cut, row `PT202`), alone and with a
/// radial hole beside it. Against the closed form: the rim-rounded cylinder 62 high less the
/// hole's void up to the torus, by the midpoint rule over the disc (the torus is smooth over
/// it), and the radial hole's own void. The current pin gives 77802.754993776 for the
/// first, the same to 1e-15 of it (the earlier pin's 77802.760109045 and 77794.907354691
/// were each 5.1e-3 over).
#[test]
fn a_hole_down_the_round_is_opened_by_the_round_made_again() {
    let (c, r, (n, m)) = ([16.6, 9.6], 0.3, (200, 400));
    let void: f64 = (0..n)
        .map(|i| {
            let s = r * (f64::from(i) + 0.5) / f64::from(n);
            (0..m)
                .map(|j| {
                    let t = 2.0 * PI * (f64::from(j) + 0.5) / f64::from(m);
                    let rho = fmath::hypot(c[0] + s * fmath::cos(t), c[1] + s * fmath::sin(t));
                    s * (60.0 + (4.0 - (rho - 18.0) * (rho - 18.0)).sqrt() - 50.0)
                })
                .sum::<f64>()
        })
        .sum::<f64>()
        * (r / f64::from(n))
        * (2.0 * PI / f64::from(m));
    let want = rim_rounded_volume(20.0, 62.0, 2.0) - void;
    close("closed form", want, 77_802.754_993_776, 1e-11);
    let down = cylinder([c[0], c[1], 50.0], r, 30.0);
    let alone = op(&rim_rounded(20.0, 60.0, 2.0), &down, BooleanOp::Subtract);
    close("alone", both_ways(&alone, 60.0, 2.0).unwrap(), want, 1e-9);
    // the radial hole's void, from the radial hole alone moved (its closed form is
    // `radial_holes_into_a_rim_round_follow_the_top`'s); the two holes are apart
    let radial = radial([10.0, 0.0, 59.0], 0.5, 2.0);
    let rim = rim_rounded(20.0, 60.0, 2.0);
    let side = rim_rounded_volume(20.0, 62.0, 2.0)
        - both_ways(&op(&rim, &radial, BooleanOp::Subtract), 60.0, 2.0).unwrap();
    let with_radial = op(&alone, &radial, BooleanOp::Subtract);
    let got = both_ways(&with_radial, 60.0, 2.0).unwrap();
    close("with a radial one", got, want - side, 1e-9);
    close("the pin's case", got, 77_794.902_239_423, 1e-11);
}

// ------------------------------------------------------------------- #22810

/// The rim-rounded cylinder r 20, 60 high, round r 2, with `feature` joined on its top
/// (standing across the round's contact circle at rho 18), the top (the plane at z 60 with
/// the most room; the feature's underside lies there too, facing down) moved by `d`
/// (#22810).
fn feature_on_the_rim_round_moved(feature: &Brep, d: f64, case: &str) -> Brep {
    let body = op(&rim_rounded(20.0, 60.0, 2.0), feature, BooleanOp::Union);
    let top = body
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(s) => (s.frame().origin().z - 60.0).abs() < 1e-9,
            _ => false,
        })
        .max_by(|a, b| {
            let w = |f: &scx_brep::Face<'_>| f.bounding_box().unwrap().max_length();
            w(a).total_cmp(&w(b))
        })
        .unwrap()
        .id();
    let got = with_cx(|cx| offset_faces(&body, &[(top, mm(d))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .body;
    assert_eq!(class(&got), Class::Solid, "{case}");
    got
}

/// #22810's script: a boss r 2, 5 high, at rho 17 on the top of the rim-rounded cylinder (it
/// spans rho 15 to 19 across the round's contact circle at rho 18, its underside overhanging
/// the round past it), the top moved up 2. The result is the part modelled 2 taller with the
/// boss's top where it was: the rounded cylinder 62 high and the boss standing on the plane
/// z 62, 3 high. On the round's seam (+x), at SolidCraft's 0.6131 rad round and a quarter
/// turn.
#[test]
fn a_boss_standing_on_the_rim_round_follows_the_top_up() {
    let want = rim_rounded_volume(20.0, 62.0, 2.0) + PI * 4.0 * 3.0;
    close("closed form", want, 77_843.736, 1e-8);
    for at in [0.0, -0.6131, PI / 2.0] {
        let boss = cylinder(
            [17.0 * fmath::cos(at), 17.0 * fmath::sin(at), 60.0],
            2.0,
            5.0,
        );
        let got = feature_on_the_rim_round_moved(&boss, 2.0, "boss up");
        close(&format!("boss up at {at}"), vol(&got), want, 1e-9);
    }
}

/// The same boss with the top moved down 1: the part modelled 1 lower, the boss 6 high
/// standing on the plane z 59.
#[test]
fn a_boss_standing_on_the_rim_round_follows_the_top_down() {
    let boss = cylinder([17.0, 0.0, 60.0], 2.0, 5.0);
    let got = feature_on_the_rim_round_moved(&boss, -1.0, "boss down");
    let want = rim_rounded_volume(20.0, 59.0, 2.0) + PI * 4.0 * 6.0;
    close("boss down", vol(&got), want, 1e-9);
}

/// A pad 4 x 4, 5 high, x 15 to 19 and y -2 to 2, on the same top (its far corners at rho
/// 19.1, inside the rim, past the contact circle), the top moved up 2: the rounded cylinder
/// 62 high and the pad 3 high, 16 x 3 = 48.
#[test]
fn a_pad_standing_on_the_rim_round_follows_the_top_up() {
    let pad = block([15.0, -2.0, 60.0], [4.0, 4.0, 5.0]);
    let got = feature_on_the_rim_round_moved(&pad, 2.0, "pad up");
    let want = rim_rounded_volume(20.0, 62.0, 2.0) + 48.0;
    close("pad up", vol(&got), want, 1e-9);
}

/// TG42 (PF646, `blends::made_between`'s lineage rule): a 40 x 20 x 10 block whose front top
/// edge (y = 0, z = 10) is parted by two notches (x in [18, 22] and [30, 32], through the
/// front, down to z = 7) into three pieces; only the left piece (x 0 to 18) is rounded, r 1,
/// so the middle (22 to 30) and right (32 to 40) pieces are sharp edges between the same top
/// and front wall. Moving the top up 2 (the walls extend, the notches stay 3 deep from the
/// old top, 5 from the new) makes the round again and must leave the sharp pieces sharp: the
/// result is the block 12 high less the notches (4 x 6 and 2 x 6 in plan, 5 deep from the
/// new top) less the round's `(1 - pi / 4)` square-minus-quarter-disc section along its 18.
#[test]
fn a_sharp_piece_of_a_parted_edge_stays_sharp_when_the_top_moves() {
    let part = block([0.0; 3], [40.0, 20.0, 10.0]);
    let part = op(
        &part,
        &block([18.0, -1.0, 7.0], [4.0, 7.0, 4.0]),
        BooleanOp::Subtract,
    );
    let part = op(
        &part,
        &block([30.0, -1.0, 7.0], [2.0, 7.0, 4.0]),
        BooleanOp::Subtract,
    );
    let left = edges(&part, |p| {
        p.y.abs() < 1e-7 && (p.z - 10.0).abs() < 1e-7 && p.x < 18.0 + 1e-7
    });
    assert_eq!(left.len(), 1, "{left:?}");
    let ask = BlendAsk {
        edges: left,
        section: Section::Circle,
        size: Size::Radius(mm(1.0)),
    };
    let rounded = with_cx(|cx| blend(&part, &[ask], cx)).unwrap().done.body;
    let got = top_moved(&rounded, 10.0, 2.0, "parted");
    let section = 1.0 - PI / 4.0;
    let want = 40.0 * 20.0 * 12.0 - (4.0 + 2.0) * 6.0 * 5.0 - section * 18.0;
    close("parted", vol(&got), want, 1e-9);
    // the sharp pieces stayed sharp: no round over the notches' neighbours, only the one
    // cylinder face of the left piece's round
    let rounds = got
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .count();
    assert_eq!(rounds, 1);
}

/// The same part with a pillar (x in [24, 26], y in [0, 6], z to 13, its front flush with the
/// block's) standing on the middle sharp piece: the moved top (z 12) meets the pillar's two
/// walls, so the move splits the sharp piece (22 to 24 and 26 to 30) as well. Both stay
/// sharp; the pillar's last mm above the new top adds `2 x 6 x 1`.
#[test]
fn a_sharp_piece_the_move_also_splits_stays_sharp() {
    let part = block([0.0; 3], [40.0, 20.0, 10.0]);
    let part = op(
        &part,
        &block([18.0, -1.0, 7.0], [4.0, 7.0, 4.0]),
        BooleanOp::Subtract,
    );
    let part = op(
        &part,
        &block([30.0, -1.0, 7.0], [2.0, 7.0, 4.0]),
        BooleanOp::Subtract,
    );
    let part = op(
        &part,
        &block([24.0, 0.0, 9.0], [2.0, 6.0, 4.0]),
        BooleanOp::Union,
    );
    let left = edges(&part, |p| {
        p.y.abs() < 1e-7 && (p.z - 10.0).abs() < 1e-7 && p.x < 18.0 + 1e-7
    });
    assert_eq!(left.len(), 1, "{left:?}");
    let ask = BlendAsk {
        edges: left,
        section: Section::Circle,
        size: Size::Radius(mm(1.0)),
    };
    let rounded = with_cx(|cx| blend(&part, &[ask], cx)).unwrap().done.body;
    let got = top_moved(&rounded, 10.0, 2.0, "split");
    let want = 40.0 * 20.0 * 12.0 - (4.0 + 2.0) * 6.0 * 5.0 - (1.0 - PI / 4.0) * 18.0 + 12.0;
    close("split", vol(&got), want, 1e-9);
    let rounds = got
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .count();
    assert_eq!(rounds, 1);
}
