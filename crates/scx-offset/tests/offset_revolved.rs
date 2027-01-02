// Written for solidcorex. Apache-2.0.
//! Closed groups of revolutions offset whole (research 74 §104, `CO22`), against the volume
//! of the exact offset meridian's solid of revolution, integrated here from the ellipse's
//! closed-form normal: an oblate spheroid grown and shrunk by either join; a cube with a
//! spheroidal cavity grown and shrunk with the round join (the cube's closed-form rounded
//! growth less the cavity's offset); a NURBS ball grown to the ball of `r + d`, its poles on
//! the axis; the spheroid hollowed by the shell; the same result twice; and the fold
//! refused where the cavity is shrunk past its least radius of curvature.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::Turn;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, OffsetError, OffsetFacesError, OffsetSurfaceError, Part};
use scx_offset::{offset_faces, shell};
use scx_planar::{Region, Segment};

/// The spheroid's radial and axial semi-axes: its least radius of curvature is `C^2 / A`.
const A: f64 = 6.0;
const C: f64 = 3.0;

fn doc() -> Document {
    Document::default()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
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

/// Within the fit's aim over the surface: the resolution's approximation tolerance times
/// the area, with room.
fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-6 * want.abs(),
        "{got} != {want} ({:e})",
        (got - want) / want
    );
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(Point3::from(o), Vec3::from(z), Vec3::from(x)).unwrap()
}

/// The half ellipse of the spheroid, two quarters and the axis.
fn profile() -> Region {
    let q = |s: Point2, e: Point2| {
        Segment::ellipse(
            p(0.0, 0.0),
            Vec2::new(A, 0.0),
            C / A,
            [s, e],
            Sense::Forward,
        )
    };
    let segs = vec![
        q(p(0.0, -C), p(A, 0.0)),
        q(p(A, 0.0), p(0.0, C)),
        Segment::line(p(0.0, C), p(0.0, -C)),
    ];
    Region::new(segs, vec![], doc().resolution()).unwrap()
}

/// The oblate spheroid of semi-axes `A, A, C` about y.
fn spheroid() -> Brep {
    let axis = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    scx_make::revolve(
        &profile(),
        &axis,
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// A cube of side 20 about the origin with the spheroid as a cavity.
fn cavity() -> Brep {
    scx_make::block_with_cavity(
        &frame([-10.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [Length::from_mm(20.0); 3],
        &profile(),
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The ball of radius `r` as one NURBS face (Piegl and Tiller §8.5's 9 x 5 net).
fn nurbs_ball(r: f64) -> Brep {
    let h = FRAC_1_SQRT_2;
    let circle = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, h),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, h),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, h),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, h),
        (1.0, 0.0, 1.0),
    ];
    let meridian = [
        (0.0, -1.0, 1.0),
        (1.0, -1.0, h),
        (1.0, 0.0, 1.0),
        (1.0, 1.0, h),
        (0.0, 1.0, 1.0),
    ];
    let (mut pts, mut ws) = (vec![], vec![]);
    for (cx, cy, cw) in circle {
        for (mx, mz, mw) in meridian {
            pts.push([r * mx * cx, r * mx * cy, r * mz]);
            ws.push(cw * mw);
        }
    }
    let u = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let v = vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    let s = NurbsSurface::new(
        KnotVector::new(2, u).unwrap(),
        KnotVector::new(2, v).unwrap(),
        Net::new(9, 5, pts).unwrap(),
        Some(Net::new(9, 5, ws).unwrap()),
    )
    .unwrap();
    scx_make::nurbs_solid(s, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The volume inside the spheroid's offset by `d` along its outward normal: `pi` times the
/// integral of `rho^2 dz` along the exact offset meridian `e(t) + d n(t)`, `e` the ellipse
/// at angle `t`, by Simpson's rule on 2^16 panels (its error is far under the fit's).
fn spheroid_offset_volume(d: f64) -> f64 {
    let at = |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        let w = (C * C * c * c + A * A * s * s).sqrt();
        let dw = (A * A - C * C) * s * c / w;
        let rho = c * (A + d * C / w);
        let dz = c * (C + d * A / w) - s * d * A * dw / (w * w);
        rho * rho * dz
    };
    let n = 1 << 16;
    let h = PI / f64::from(n);
    let mut sum = at(-FRAC_PI_2) + at(FRAC_PI_2);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * at(-FRAC_PI_2 + f64::from(i) * h);
    }
    PI * sum * h / 3.0
}

fn all(b: &Brep, d: f64) -> Vec<(FaceId, Length)> {
    b.faces().map(|f| (f.id(), Length::from_mm(d))).collect()
}

fn offset(b: &Brep, d: f64, join: Join) -> Result<Brep, OffsetError> {
    with_cx(|cx| offset_faces(b, &all(b, d), join, cx)).map(|done| done.body)
}

#[test]
fn the_steiner_volume_of_the_closed_form_spheroid_is_the_integral() {
    // The truth's own check: at d = 0 the spheroid, and the convex growth's Steiner cubic
    // at d -> its leading terms (volume, then area).
    close(spheroid_offset_volume(0.0), 4.0 / 3.0 * PI * A * A * C);
    let e = (1.0 - C * C / (A * A)).sqrt();
    let area = 2.0 * PI * A * A + PI * C * C / e * fmath::ln((1.0 + e) / (1.0 - e));
    let h = 1e-4;
    let slope = (spheroid_offset_volume(h) - spheroid_offset_volume(-h)) / (2.0 * h);
    assert!((slope - area).abs() <= 1e-6 * area, "{slope} vs {area}");
}

#[test]
fn an_oblate_spheroid_grows_and_shrinks_by_either_join() {
    let b = spheroid();
    for d in [1.0, -1.0] {
        for join in [Join::Round, Join::Extend] {
            let made = offset(&b, d, join).unwrap();
            assert_eq!(made.faces().count(), 2);
            close(vol(&made), spheroid_offset_volume(d));
            assert_eq!(class(&made), Class::Solid);
        }
    }
}

/// The work it says is the least limit that makes it, the last look at the grown or shrunk body with it.
#[test]
fn a_spheroid_goes_on_the_work_it_says() {
    let (b, doc) = (spheroid(), doc());
    for (d, join) in [(0.5, Join::Extend), (-0.5, Join::Round)] {
        let asks = all(&b, d);
        let run = |grant: u64| {
            let mut own = PlainCx::with_budget(grant);
            let made = offset_faces(&b, &asks, join, &mut own.cx(&doc));
            // counted only: nothing is made of the report here
            made.map(|Done { body, report, .. }| (vol(&body).to_bits(), report.work))
                .map_err(|e| e.kind())
        };
        let (whole, work) = run(u64::MAX).unwrap();
        assert_eq!(run(work), Ok((whole, work)));
        assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
    }
}

#[test]
fn the_offset_is_the_same_twice() {
    let b = spheroid();
    let (one, two) = (
        offset(&b, 1.0, Join::Round).unwrap(),
        offset(&b, 1.0, Join::Round).unwrap(),
    );
    assert_eq!(vol(&one).to_bits(), vol(&two).to_bits());
    for (f, g) in one.faces().zip(two.faces()) {
        assert_eq!(f.surface(), g.surface());
    }
}

#[test]
fn a_cube_with_a_spheroidal_cavity_grows_and_shrinks_round() {
    let b = cavity();
    let l = 20.0;
    // Grown: the cube's rounded growth (Steiner, a box) less the cavity shrunk.
    let grown = offset(&b, 1.0, Join::Round).unwrap();
    let cube = l * l * l + 6.0 * l * l + 3.0 * PI * l + 4.0 / 3.0 * PI;
    close(vol(&grown), cube - spheroid_offset_volume(-1.0));
    assert_eq!(class(&grown), Class::Solid);
    // Shrunk: the box of side 18 less the cavity grown.
    let shrunk = offset(&b, -1.0, Join::Round).unwrap();
    close(
        vol(&shrunk),
        fmath::powi(18.0, 3) - spheroid_offset_volume(1.0),
    );
    assert_eq!(class(&shrunk), Class::Solid);
}

#[test]
fn a_cavity_shrunk_past_its_least_radius_of_curvature_is_refused() {
    // The cube grown by 2 moves the cavity's wall 2 into it, past C^2 / A = 1.5 at its rim.
    let e = offset(&cavity(), 2.0, Join::Round).unwrap_err();
    let OffsetError::Faces(OffsetFacesError::Face {
        cause: OffsetSurfaceError::Collapses { part, radius, at },
        ..
    }) = e
    else {
        panic!("{e:?}");
    };
    assert!(matches!(part, Part::Fold { .. }));
    assert!(radius <= 0.0 && at.abs() <= 2.0, "{radius} {at}");
}

#[test]
fn a_nurbs_ball_grows_to_the_ball_of_r_plus_d() {
    let b = nurbs_ball(5.0);
    for join in [Join::Round, Join::Extend] {
        let made = offset(&b, 2.0, join).unwrap();
        close(vol(&made), 4.0 / 3.0 * PI * 343.0);
        assert_eq!(class(&made), Class::Solid);
        // The poles are on the axis, at the ball's radius.
        for e in made.edges() {
            if matches!(e.shape(), EdgeShape::Collapsed) {
                let q = e.start().point();
                assert_eq!((q.x, q.y), (0.0, 0.0));
                assert!((q.z.abs() - 7.0).abs() <= 1e-6, "{q:?}");
            }
        }
    }
}

#[test]
fn a_spheroid_hollowed_by_the_shell_keeps_a_wall_of_its_thickness() {
    let b = spheroid();
    let made = with_cx(|cx| shell(&b, &[], Length::from_mm(-1.0), Join::Extend, cx))
        .unwrap()
        .body;
    close(
        vol(&made),
        spheroid_offset_volume(0.0) - spheroid_offset_volume(-1.0),
    );
    assert_eq!(class(&made), Class::Solid);
}

/// Ten-point Gauss-Legendre nodes and weights on `[-1, 1]`, exact for polynomials of degree
/// up to 19.
const GAUSS10: [(f64, f64); 5] = [
    (0.148_874_338_981_631_2, 0.295_524_224_714_752_9),
    (0.433_395_394_129_247_2, 0.269_266_719_309_996_4),
    (0.679_409_568_299_024_4, 0.219_086_362_515_982_04),
    (0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
    (0.973_906_528_517_171_7, 0.066_671_344_308_688_14),
];

/// `f` integrated over `[a, b]` by ten-point Gauss on `n` equal panels.
fn gauss(f: &dyn Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    (0..n)
        .map(|k| {
            let m = a + h * (f64::from(k) + 0.5);
            GAUSS10
                .iter()
                .map(|&(x, w)| w * (f(m - 0.5 * h * x) + f(m + 0.5 * h * x)))
                .sum::<f64>()
                * 0.5
                * h
        })
        .sum()
}

/// The quintic Bezier of SolidCraft's `shell_a_body_revolved_from_one_spline_from_the_axis_back_to_it`:
/// its point and first and second derivatives at `t`.
fn nose_tip(t: f64) -> ([f64; 2], [f64; 2], [f64; 2]) {
    const P: [[f64; 2]; 6] = [
        [0.0, 0.0],
        [10.0, 0.0],
        [24.0, 30.0],
        [26.0, 90.0],
        [10.0, 150.0],
        [0.0, 180.0],
    ];
    // de Casteljau's derivative nets: degree 5, its differences times 5, theirs times 4
    let d1: Vec<[f64; 2]> = (0..5)
        .map(|i| [5.0 * (P[i + 1][0] - P[i][0]), 5.0 * (P[i + 1][1] - P[i][1])])
        .collect();
    let d2: Vec<[f64; 2]> = (0..4)
        .map(|i| {
            [
                4.0 * (d1[i + 1][0] - d1[i][0]),
                4.0 * (d1[i + 1][1] - d1[i][1]),
            ]
        })
        .collect();
    let eval = |net: &[[f64; 2]]| {
        let mut q = net.to_vec();
        while q.len() > 1 {
            q = q
                .windows(2)
                .map(|w| {
                    [
                        w[0][0] + t * (w[1][0] - w[0][0]),
                        w[0][1] + t * (w[1][1] - w[0][1]),
                    ]
                })
                .collect();
        }
        q[0]
    };
    (eval(&P), eval(&d1), eval(&d2))
}

/// SolidCraft's `shell_a_body_revolved_from_one_spline_from_the_axis_back_to_it`
/// (`crates/kernel-solidcore/src/tests.rs`, #28696, PF3018 batch B1; row PF3015): a body
/// revolved from one quintic Bezier that leaves the axis square to it (a smooth nose) and
/// comes back to it at a sharp tip, its one face a pole at each end, shelled closed with
/// walls 2 and 0.5. Truth, independent of the app's literals (which it checks): the body is
/// `pi` times the integral of `r^2 dy` along the Bezier (a polynomial, ten-point Gauss exact);
/// the cavity the same along the offset `c + d n` from the nose's offset `(0, d)` to where it
/// meets the axis short of the tip. The wall is their difference, within a millionth (the
/// offset is fitted), in two faces and two shells. The pin refuses both walls (status 1001);
/// SolidCraft builds them after its post-pin fix (#28697).
#[test]
#[ignore = "PF3015: the closed shell of a body revolved from one spline refuses the wall"]
fn shell_a_body_revolved_from_one_spline_from_the_axis_back_to_it() {
    let mut segs = vec![
        Segment::bezier(&[
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(24.0, 30.0),
            p(26.0, 90.0),
            p(10.0, 150.0),
            p(0.0, 180.0),
        ])
        .unwrap(),
    ];
    segs.push(Segment::line(p(0.0, 180.0), p(0.0, 0.0)));
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let b = scx_make::revolve(
        &region,
        &Frame::WORLD,
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let body_vol = PI
        * gauss(
            &|t| {
                let (c, dc, _) = nose_tip(t);
                c[0] * c[0] * dc[1]
            },
            0.0,
            1.0,
            1,
        );
    assert!(
        (body_vol - 114_905.085_148_081_42).abs() < 1e-9 * body_vol,
        "{body_vol}"
    );
    close(vol(&b), body_vol);
    assert_eq!(b.faces().count(), 1);
    // the inward offset by `d`: c + d n, n the left normal (-c'.y, c'.x) / |c'|, and its
    // derivative c' + d n', n' = k (c' turned) with k the signed curvature
    let offset = |t: f64, d: f64| {
        let (c, dc, ddc) = nose_tip(t);
        let s = (dc[0] * dc[0] + dc[1] * dc[1]).sqrt();
        let n = [-dc[1] / s, dc[0] / s];
        let k = (dc[0] * ddc[1] - dc[1] * ddc[0]) / (s * s * s);
        let o = [c[0] + d * n[0], c[1] + d * n[1]];
        let dn = [-k * dc[0], -k * dc[1]];
        (o, [dc[0] + d * dn[0], dc[1] + d * dn[1]])
    };
    for (wall, want) in [(2.0, 28_161.276_840_144_725), (0.5, 7_487.506_530_504_761)] {
        // where the offset meets the axis near the tip: bisection on x(t) = 0 over [0.5, 1)
        let (mut lo, mut hi) = (0.5, 1.0 - 1e-12);
        assert!(offset(lo, wall).0[0] > 0.0 && offset(hi, wall).0[0] < 0.0);
        for _ in 0..200 {
            let m = 0.5 * (lo + hi);
            if offset(m, wall).0[0] > 0.0 {
                lo = m;
            } else {
                hi = m;
            }
        }
        let cavity = PI
            * gauss(
                &|t| {
                    let (o, d) = offset(t, wall);
                    o[0] * o[0] * d[1]
                },
                0.0,
                lo,
                400,
            );
        let truth = body_vol - cavity;
        assert!(
            (truth - want).abs() < 1e-9 * want,
            "wall {wall}: {truth} vs the app's {want}"
        );
        let s = with_cx(|cx| shell(&b, &[], Length::from_mm(-wall), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("wall {wall}: {e:?}"))
            .body;
        assert_eq!(class(&s), Class::Solid, "wall {wall}");
        close(vol(&s), truth);
        assert_eq!(s.faces().count(), 2, "wall {wall}");
        let solid = s.regions().find(|r| r.is_solid()).unwrap();
        assert_eq!(solid.shells().count(), 2, "wall {wall}");
    }
}
