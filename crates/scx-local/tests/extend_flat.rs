// Written for solidcorex. Apache-2.0.
//! A sheet's edge run off flat ([`Continuation::Ruled`], SolidCraft's Tangent since #31971) and the
//! refusal of an extension that runs back through the face it extends (SolidCraft #34464, #34307).
//! Every expected value is a closed form or an integral worked out here.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used,
    clippy::indexing_slicing
)]

use crate::common;

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use common::{class, doc, edge_through, mm, plain, rel, total_area, with_cx};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, EdgeId};
use scx_check::Class;
use scx_local::{
    Continuation, ExtendRefusal, ExtendUnsupported, Extended, LocalCause, LocalError, LocalRefusal,
    Measure, extend_sheet, extend_sheet_to_cut,
};
use scx_make::{Span, extrude_sheet, nurbs_sheet};
use scx_num::budget::Stop;
use scx_num::cert::{Owed, Proofs};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Polycurve, Segment};
use scx_surface::{Plane, Surface};

const HOWS: [Continuation; 4] = [
    Continuation::Natural,
    Continuation::Ruled,
    Continuation::Tangent,
    Continuation::Curvature,
];

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// `chain` in z = 0, extruded along z from `z0` to `z1`.
fn walls(chain: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    extrude_sheet(
        &Polycurve::new(chain, doc().resolution()).unwrap(),
        &plain(),
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The quarter circle of radius `r` about the origin from the x axis to the y axis.
fn quarter(r: f64) -> Segment {
    Segment::arc(p2(0.0, 0.0), p2(r, 0.0), p2(0.0, r), Sense::Forward)
}

/// The quarter cylinder of radius `r` about z, `h` high.
fn strip(r: f64, h: f64) -> Brep {
    walls(vec![quarter(r)], 0.0, h)
}

/// [`strip`] as one rational B-spline face.
fn rational_strip(r: f64, h: f64) -> Brep {
    let w = FRAC_1_SQRT_2;
    let arc = [[r, 0.0], [r, r], [0.0, r]];
    let net: Vec<[f64; 3]> = arc
        .iter()
        .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], h]])
        .collect();
    let s = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, net).unwrap(),
        Some(Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap()),
    )
    .unwrap();
    nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn grown(
    b: &Brep,
    edges: &[EdgeId],
    d: f64,
    how: Continuation,
    proofs: Proofs,
) -> Result<Done<Extended>, LocalError> {
    let doc = doc();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    extend_sheet(b, edges, mm(d), how, Measure::AllAlong, &mut cx)
}

/// `b` past the edge through `at`, built with no warning, in both modes alike.
fn built(b: &Brep, at: [f64; 3], d: f64, how: Continuation) -> Brep {
    let e = edge_through(b, at);
    let [p, s] = [Proofs::Prove, Proofs::Sample].map(|proofs| {
        let done = grown(b, &[e], d, how, proofs).unwrap_or_else(|x| panic!("{how:?} {d}: {x}"));
        assert!(
            done.report.warnings.is_empty(),
            "{how:?} {d} {proofs:?}: {:?}",
            done.report.warnings
        );
        done.body
    });
    assert_eq!(total_area(&p).to_bits(), total_area(&s).to_bits());
    p
}

/// `b` past the edge through `at` is refused, in both modes, as running back through itself.
fn runs_back(b: &Brep, at: [f64; 3], d: f64, how: Continuation) {
    let e = edge_through(b, at);
    let f = b.faces().next().unwrap().id();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        match grown(b, &[e], d, how, proofs) {
            Err(LocalError::Refused(LocalRefusal::Extend(r))) => {
                assert_eq!(r, ExtendRefusal::RunsBack(f), "{how:?} {d} {proofs:?}");
            }
            Err(x) => panic!("{how:?} {d} {proofs:?}: {x}"),
            Ok(done) => panic!("{how:?} {d} {proofs:?}: built, {:?}", done.report.warnings),
        }
    }
}

/// The box of the vertices, `[x0, y0, z0, x1, y1, z1]`.
fn vbox(b: &Brep) -> [f64; 6] {
    let mut out = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        -f64::INFINITY,
        -f64::INFINITY,
        -f64::INFINITY,
    ];
    for v in b.vertices() {
        let p = v.point();
        for (i, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            out[i] = out[i].min(c);
            out[i + 3] = out[i + 3].max(c);
        }
    }
    out
}

/// The length of the cubic with controls `c`, by Simpson's rule on 4096 steps.
fn length(c: [[f64; 2]; 4]) -> f64 {
    let speed = |t: f64| {
        let s = 1.0 - t;
        let d = |k: usize| {
            3.0 * (s * s * (c[1][k] - c[0][k])
                + 2.0 * s * t * (c[2][k] - c[1][k])
                + t * t * (c[3][k] - c[2][k]))
        };
        (d(0) * d(0) + d(1) * d(1)).sqrt()
    };
    let n = 4096_u32;
    let at = |k: u32| speed(f64::from(k) / f64::from(n));
    let sum: f64 = (1..n)
        .map(|k| if k % 2 == 1 { 4.0 * at(k) } else { 2.0 * at(k) })
        .sum();
    (at(0) + sum + at(n)) / (3.0 * f64::from(n))
}

/// SolidCraft's hook: one cubic from (0, 0) to (4, 6), leaving it straight down.
const HOOK: [[f64; 2]; 4] = [[0.0, 0.0], [15.0, 0.0], [4.0, 12.0], [4.0, 6.0]];

/// The polynomial curve of one span with controls `c` in x, z, or in x, y where `up`, swept `w` along the third
/// axis, one B-spline face.
fn curve_sheet<const N: usize>(c: [[f64; 2]; N], w: f64, up: bool) -> Brep {
    let at = |p: [f64; 2], t: f64| if up { [p[0], p[1], t] } else { [p[0], t, p[1]] };
    let net = c.iter().flat_map(|&p| [at(p, 0.0), at(p, w)]).collect();
    let s = NurbsSurface::new(
        KnotVector::new(N - 1, [[0.0; N], [1.0; N]].concat()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(N, 2, net).unwrap(),
        None,
    )
    .unwrap();
    nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// [`HOOK`] `k` times as large, 20 `k` tall.
fn hook(k: f64) -> Brep {
    curve_sheet(HOOK.map(|p| p.map(|x| x * k)), 20.0 * k, true)
}

/// The plane through `at` with normal `n`.
fn plane(at: [f64; 3], n: [f64; 3]) -> Surface {
    let n = Vec3::new(n[0], n[1], n[2]);
    let x = if n.z.abs() > 0.5 * n.length() {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let x = x - n * (x.dot(n) / n.dot(n));
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(at[0], at[1], at[2]), n, x).unwrap(),
    ))
}

/// SolidCraft's strip, 0 to 90 degrees, radius 10, 20 tall, its side at (0, 10) run off flat: along
/// -x on the plane y = 10, `20 d` more, one face, nothing said (its
/// `a_tangent_extension_runs_off_flat..`, 10 to 40 mm; the old Tangent curled back through the face from
/// 26 on). The same as a cylinder, as its B-spline, and 2000 times as large.
#[test]
fn the_strips_side_runs_off_flat_at_every_length() {
    for k in [1.0, 2000.0] {
        for b in [
            strip(10.0 * k, 20.0 * k),
            rational_strip(10.0 * k, 20.0 * k),
        ] {
            for d in [10.0, 15.0, 20.0, 26.0, 30.0, 40.0] {
                let out = built(&b, [0.0, 10.0 * k, 10.0 * k], d * k, Continuation::Ruled);
                let want = (5.0 * PI + d) * 20.0 * k * k;
                assert!(
                    rel(total_area(&out), want) < 1e-9,
                    "{k} {d}: {}",
                    total_area(&out)
                );
                assert_eq!(out.faces().count(), 1);
                let bx = vbox(&out);
                assert!(
                    (bx[0] + d * k).abs() < 1e-8 * k && (bx[4] - 10.0 * k).abs() < 1e-8 * k,
                    "{bx:?}"
                );
                assert_eq!(class(&out), Class::Sheet);
            }
        }
    }
}

/// The same strip in each continuation, 10 to 40 mm, `20 (5 pi + d)` where it is built. On the
/// cylinder each goes on round it and none runs back. On its B-spline the mirror
/// ([`Continuation::Tangent`]) is the length asked but curls in: from 26 on it comes back
/// through the face, and is refused; short of that, and by the others, it is clear, and nothing
/// is said. Past the lengths here the others are refused for their reach, as before.
#[test]
fn the_strip_goes_on_clear_or_is_refused_in_every_continuation() {
    let side = [0.0, 10.0, 10.0];
    let clear = |b: &Brep, d: f64, how| {
        let out = built(b, side, d, how);
        let want = 20.0 * (5.0 * PI + d);
        assert!(rel(total_area(&out), want) < 1e-7, "{how:?} {d}");
    };
    let round = strip(10.0, 20.0);
    for how in HOWS {
        for d in [10.0, 15.0, 20.0, 26.0, 30.0, 40.0] {
            clear(&round, d, how);
        }
    }
    let round = rational_strip(10.0, 20.0);
    for d in [10.0, 15.0, 20.0, 25.0] {
        clear(&round, d, Continuation::Tangent);
    }
    for d in [26.0, 30.0, 40.0] {
        runs_back(&round, side, d, Continuation::Tangent);
    }
    for how in [Continuation::Natural, Continuation::Curvature] {
        for d in [10.0, 15.0] {
            clear(&round, d, how);
        }
    }
}

/// `b` cut by `tool`, the part holding `keep` kept.
fn cut_by(b: &Brep, tool: &Surface, keep: [f64; 3]) -> Brep {
    with_cx(|cx| {
        let keep = [Point3::new(keep[0], keep[1], keep[2])];
        scx_boolean::trim_by(b, scx_boolean::Tool::Surface(tool), &keep, cx)
    })
    .unwrap()
    .body
}

/// `b` past the edge through `at` has no flat run-off on its surface.
fn no_run_off(b: &Brep, at: [f64; 3], d: f64) {
    let e = edge_through(b, at);
    let err = grown(b, &[e], d, Continuation::Ruled, Proofs::Prove).unwrap_err();
    assert!(
        matches!(
            &err,
            LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::FlatRunOff(x))) if *x == e
        ),
        "{err:?}"
    );
}

/// The strip's top, a circle square to its axis: the cylinder is straight across it, so its flat
/// run-off is the cylinder itself.
#[test]
fn a_cylinders_top_runs_off_on_the_cylinder() {
    let b = strip(10.0, 20.0);
    let s = 10.0 * FRAC_1_SQRT_2;
    let up = built(&b, [s, s, 20.0], 5.0, Continuation::Ruled);
    assert!(rel(total_area(&up), 125.0 * PI) < 1e-12);
    let f = up.faces().next().unwrap();
    assert!(matches!(f.surface(), Surface::Cylinder(_)));
}

/// SolidCraft's `extend_tangent_off_a_side_trimmed_within_its_cylinder_runs_off_flat`: the half on
/// x < 0 of a cylinder of radius 5.75, 10.5 high, either side run off 10 along
/// +x: 5.75 pi 10.5 + 105.
#[test]
fn a_side_of_a_cut_cylinder_runs_off_flat() {
    let r = 5.75;
    let half = Segment::arc(p2(0.0, 0.0), p2(0.0, r), p2(0.0, -r), Sense::Forward);
    let b = walls(vec![half], 0.0, 10.5);
    assert_eq!(b.faces().count(), 1);
    for y in [r, -r] {
        let out = built(&b, [0.0, y, 5.0], 10.0, Continuation::Ruled);
        let want = PI * r * 10.5 + 105.0;
        assert!(rel(total_area(&out), want) < 1e-9, "{}", total_area(&out));
        let bx = vbox(&out);
        assert!((bx[3] - 10.0).abs() < 1e-9, "{bx:?}");
        assert!(bx[4] < r + 1e-9 && bx[1] > -r - 1e-9, "{bx:?}");
    }
}

/// SolidCraft's `extend_a_trimmed_edge_of_a_half_cylinder`: the half cylinder of radius 10, 20
/// high, cut flat at z = 15, is straight across its top, so a flat run-off of 5 is the cylinder
/// itself (200 pi). Cut on a slant it bends across the top: the flat run-off is not on its
/// surface, and is refused as such for the caller to build from the edge.
#[test]
fn a_trimmed_top_runs_off_only_where_its_surface_is_straight_across() {
    let half = Segment::arc(p2(0.0, 0.0), p2(10.0, 0.0), p2(-10.0, 0.0), Sense::Forward);
    let half = walls(vec![half], 0.0, 20.0);
    let cut = |n: [f64; 3]| cut_by(&half, &plane([0.0, 0.0, 15.0], n), [0.0, 10.0, 1.0]);
    let out = built(
        &cut([0.0, 0.0, 1.0]),
        [0.0, 10.0, 15.0],
        5.0,
        Continuation::Ruled,
    );
    assert!(rel(total_area(&out), 200.0 * PI) < 1e-9);
    assert_eq!(out.faces().count(), 1);
    no_run_off(&cut([0.0, 0.5, 1.0]), [0.0, 10.0, 10.0], 5.0);
}

/// SolidCraft's `tangent_runs_off_flat_where_the_surface_bends_only_past_the_edge` (#31971): the
/// S-shaped cubic z = 5 (2 s^3 + 1.5 s), s = x / 20, over y 0..10, cut at x = 0, where it is flat,
/// and by y + 0.2 x = 10. It bends past the edge on x = 0, so it is not its own run-off there.
/// (`scx_surfacing::law::law_extend` at 0 builds the strip SolidCraft sews on.)
#[test]
fn a_surface_flat_at_the_edge_that_bends_past_it_is_not_its_run_off() {
    let c = [
        [-10.0, -5.0],
        [-10.0 / 3.0, 0.0],
        [10.0 / 3.0, 0.0],
        [10.0, 5.0],
    ];
    let b = curve_sheet(c, 10.0, false);
    let on = |x: f64, y: f64| {
        let s = x / 20.0;
        [x, y, 5.0 * (2.0 * s * s * s + 1.5 * s)]
    };
    let b = cut_by(&b, &plane([0.0; 3], [1.0, 0.0, 0.0]), on(5.0, 5.0));
    let b = cut_by(&b, &plane([0.0, 10.0, 0.0], [0.2, 1.0, 0.0]), on(5.0, 2.0));
    no_run_off(&b, [0.0, 5.0, 0.0], 5.0);
}

/// SolidCraft's `tangent_faces_curved_across_their_edges_meet_at_their_corner` (#31971): two
/// quarter strips stacked on the arc at z = 10, their straight sides at (0, 10) run off 5
/// together: each on the plane y = 10 out to x = -5, both ending on (-5, 10, 10) and sharing
/// one edge: 100 pi + 100.
#[test]
fn faces_curved_across_their_edges_run_off_to_one_corner() {
    let halves = [
        walls(vec![quarter(10.0)], 0.0, 10.0),
        walls(vec![quarter(10.0)], 10.0, 20.0),
    ];
    let b = with_cx(|cx| {
        scx_stitch::stitch(&[&halves[0], &halves[1]], scx_stitch::Want::Sheets, cx).unwrap()
    })
    .done
    .body;
    assert_eq!(b.faces().count(), 2);
    let picks = [5.0, 15.0].map(|z| edge_through(&b, [0.0, 10.0, z]));
    let done = grown(&b, &picks, 5.0, Continuation::Ruled, Proofs::Prove).unwrap();
    assert!(
        done.report.warnings.is_empty(),
        "{:?}",
        done.report.warnings
    );
    let out = done.body;
    assert_eq!(out.faces().count(), 2);
    let want = 100.0 * PI + 100.0;
    assert!(rel(total_area(&out), want) < 1e-9, "{}", total_area(&out));
    let bx = vbox(&out);
    assert!(
        (bx[0] + 5.0).abs() < 1e-9 && (bx[4] - 10.0).abs() < 1e-9,
        "{bx:?}"
    );
    let corner = Point3::new(-5.0, 10.0, 10.0);
    assert!(out.vertices().any(|v| v.point().distance(corner) < 1e-9));
    assert_eq!(out.edges().filter(|e| e.fins().len() == 2).count(), 1);
    assert_eq!(class(&out), Class::Sheet);
}

/// SolidCraft's `a_hooked_sheet_run_back_through_itself_is_never_passed_in_silence`: the hook's
/// flat run-off goes straight down x = 4 from y = 6 and meets the hook again at y = 0.38. 3 on, it
/// stops short of it and builds, `20 (L + 3)`, `L` the cubic's length; 10 on and more it passes
/// through, and is refused. Every other continuation turns back too by 15. The same
/// 2000 times as large.
#[test]
fn a_hook_run_back_through_itself_is_refused() {
    for k in [1.0, 2000.0] {
        let b = hook(k);
        let end = [4.0 * k, 6.0 * k, 10.0 * k];
        let out = built(&b, end, 3.0 * k, Continuation::Ruled);
        let want = 20.0 * (length(HOOK) + 3.0) * k * k;
        assert!(
            rel(total_area(&out), want) < 1e-9,
            "{} {want}",
            total_area(&out)
        );
        assert_eq!(out.faces().count(), 1);
        // the length across the other two is not measured at 2000
        let hows = if k == 1.0 { 4 } else { 2 };
        for &how in HOWS.iter().take(hows) {
            for d in [15.0, 20.0] {
                runs_back(&b, end, d * k, how);
            }
        }
    }
}

/// A sheet that comes back to touch itself: x = 4 + 500 (t - 1)^2 (t - 1/4)^2, y = 8 - 32 (t -
/// 3/4)^2, ends at (4, 6) going straight down x = 4, which it touches from one side at t = 1/4,
/// (4, 0). Run on flat 5, it stops short and builds. 10 on it lies along itself there and does not
/// cross: Prove refuses by name; Sample builds it, owing the proof, and says so.
#[test]
fn an_extension_that_touches_its_own_face_is_refused_or_owed() {
    let c = [
        [35.25, -10.0],
        [-42.875, 2.0],
        [50.875, 26.0 / 3.0],
        [4.0, 10.0],
        [4.0, 6.0],
    ];
    let b = curve_sheet(c, 20.0, true);
    let end = [4.0, 6.0, 10.0];
    built(&b, end, 5.0, Continuation::Ruled);
    let e = edge_through(&b, end);
    let f = b.faces().next().unwrap().id();
    let err = grown(&b, &[e], 10.0, Continuation::Ruled, Proofs::Prove).unwrap_err();
    assert!(
        matches!(
            &err,
            LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::RunBackUndecided(x))) if *x == f
        ),
        "{err:?}"
    );
    let done = grown(&b, &[e], 10.0, Continuation::Ruled, Proofs::Sample).unwrap();
    let more = total_area(&done.body) - total_area(&b);
    assert!((more - 200.0).abs() < 1e-6, "{more}");
    let said = &done.report.warnings;
    assert!(
        matches!(
            said.as_slice(),
            [w] if matches!(w.kind, WarningKind::Sampled { owed: Owed::RunsBack })
        ),
        "{said:?}"
    );
}

/// A sheet only a reach, for the caller to cut back, is not asked: the hook 10 on is given.
#[test]
fn a_reach_to_be_cut_back_is_not_asked_whether_it_runs_back() {
    let b = hook(1.0);
    let e = edge_through(&b, [4.0, 6.0, 10.0]);
    let (how, at) = (Continuation::Ruled, Measure::AtMiddle);
    let out = with_cx(|cx| extend_sheet_to_cut(&b, &[e], mm(10.0), how, at, cx)).unwrap();
    let want = 20.0 * (length(HOOK) + 10.0);
    assert!(rel(total_area(&out.body), want) < 1e-9);
}

/// A net of three points along u, `xy` of them (0, 0), (1, 1), (2, 0), by two along v, row `j` at
/// `z[j]` with weights `w[j]`, cut at z = 0, the part below kept.
fn cut_net(z: [[f64; 3]; 2], w: [[f64; 3]; 2]) -> Brep {
    let xy = [[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]];
    let each = |i: usize| [0, 1].map(|j: usize| ([xy[i][0], xy[i][1], z[j][i]], w[j][i]));
    let (points, weights) = (0..3).flat_map(each).unzip();
    let s = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        Some(Net::new(3, 2, weights).unwrap()),
    )
    .unwrap();
    let b = nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    cut_by(&b, &plane([0.0; 3], [0.0, 0.0, 1.0]), [0.0, 0.0, -5.0])
}

/// Control points that are vertical lines apart are not a wall where the two rows' weights differ
/// (t2, 1232Y): with `b = 2 u (1 - u)` the surface is `(2 u + v b, b (1 + v), 10 (2 v - 1) (1 + b)) /
/// (1 + v b)`, whose lines along v lean by as much as `v b` moves them, and which bends across the
/// edge at z = 0. It is not its own flat run-off there.
#[test]
fn a_net_whose_rows_weigh_apart_is_not_straight_across() {
    let b = cut_net(
        [[-10.0, -20.0, -10.0], [10.0; 3]],
        [[1.0; 3], [1.0, 2.0, 1.0]],
    );
    no_run_off(&b, [1.0, 0.75 / 1.25, 0.0], 5.0);
}

/// The wall of a rational arch, its rows' weights the same or in one ratio, cut at z = 0 and run
/// off 5: the wall itself, 15 high. The arch is `(2 u + b, 2 b) / (1 + b)`, `b = 2 u (1 - u)`.
#[test]
fn a_rational_wall_runs_off_flat_on_itself() {
    let arch = |u: f64| {
        let b = 2.0 * u * (1.0 - u);
        [(2.0 * u + b) / (1.0 + b), 2.0 * b / (1.0 + b)]
    };
    // chords, and their error of order two taken off
    let chords = |n: u32| -> f64 {
        let at = |k: u32| arch(f64::from(k) / f64::from(n));
        (0..n)
            .map(|k| {
                let ([a, b], [c, d]) = (at(k), at(k + 1));
                scx_num::fmath::hypot(c - a, d - b)
            })
            .sum()
    };
    let long = (4.0 * chords(4096) - chords(2048)) / 3.0;
    for k in [1.0, 3.0] {
        let b = cut_net([[-10.0; 3], [10.0; 3]], [[1.0, 2.0, 1.0], [k, 2.0 * k, k]]);
        let [x, y] = arch(0.5);
        let e = edge_through(&b, [x, y, 0.0]);
        // the trim's own route is measured, and says so in both modes
        let done = grown(&b, &[e], 5.0, Continuation::Ruled, Proofs::Prove).unwrap();
        let not_run_back = |w: &scx_brep::op::Warning| {
            !matches!(
                w.kind,
                WarningKind::Sampled {
                    owed: Owed::RunsBack
                }
            )
        };
        assert!(done.report.warnings.iter().all(not_run_back));
        let out = done.body;
        assert!(
            rel(total_area(&out), 15.0 * long) < 1e-8,
            "{} {long}",
            total_area(&out)
        );
        assert_eq!(out.faces().count(), 1);
    }
}

/// The hook's flat run-off goes down x = 4 and meets the hook at one height, found here by halving.
/// A thousandth short of it the sheet is clear, a thousandth past it is refused; ending on it, the
/// two are one place within the resolution at an edge, and neither is proved: Prove refuses by name and Sample owes.
#[test]
fn a_hook_run_back_to_its_own_face_is_decided_by_where_it_stops() {
    let at = |t: f64, k: usize| {
        let s = 1.0 - t;
        s * s * s * HOOK[0][k]
            + 3.0 * s * s * t * HOOK[1][k]
            + 3.0 * s * t * t * HOOK[2][k]
            + t * t * t * HOOK[3][k]
    };
    let (mut lo, mut hi) = (0.0, 0.2);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if at(m, 0) < 4.0 { lo = m } else { hi = m }
    }
    let reach = 6.0 - at(lo, 1);
    assert!((5.5..5.7).contains(&reach), "{reach}");
    let b = hook(1.0);
    let end = [4.0, 6.0, 10.0];
    built(&b, end, reach - 1e-3, Continuation::Ruled);
    runs_back(&b, end, reach + 1e-3, Continuation::Ruled);
    let e = edge_through(&b, end);
    let err = grown(&b, &[e], reach, Continuation::Ruled, Proofs::Prove).unwrap_err();
    assert!(
        matches!(
            &err,
            LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::RunBackUndecided(_)))
        ),
        "{err:?}"
    );
    let done = grown(&b, &[e], reach, Continuation::Ruled, Proofs::Sample).unwrap();
    let said = &done.report.warnings;
    assert!(
        matches!(
            said.as_slice(),
            [w] if matches!(w.kind, WarningKind::Sampled { owed: Owed::RunsBack })
        ),
        "{said:?}"
    );
}

/// `chain` in z = 0, a line then the hook, extruded 20: SolidCraft's sheet of two faces, the hook
/// met tangent by a flat face before it.
fn hook_after_a_flat() -> Brep {
    let [a, b, c, d] = HOOK.map(|q| p2(q[0], q[1]));
    walls(
        vec![Segment::line(p2(-10.0, 0.0), a), Segment::cubic(a, b, c, d)],
        0.0,
        20.0,
    )
}

/// SolidCraft's `a_tangent_extension_of_the_issues_two_face_sheet_runs_off_flat_at_every_distance`
/// and `.._builds_flat_at_every_distance` (#35135): the quarter strip with a flat one (y = 0, x
/// from 10 to 20) beside it, one sheet. The strip's side at (0, 10) runs off flat alone on
/// y = 10, `20 d` more, clear of both faces; naturally it goes on round the cylinder, 26 of 90 to
/// 239 degrees; with the flat face's far side too, that runs on in its plane, `20 d` more again.
#[test]
fn one_face_of_a_two_face_sheet_runs_off_flat() {
    let b = walls(
        vec![Segment::line(p2(20.0, 0.0), p2(10.0, 0.0)), quarter(10.0)],
        0.0,
        20.0,
    );
    assert_eq!(b.faces().count(), 2);
    let base = 100.0 * PI + 200.0;
    let (side, far) = ([0.0, 10.0, 10.0], [20.0, 0.0, 10.0]);
    let is = |out: &Brep, want: f64, lo: f64, hi: f64, what: &str| {
        let a = total_area(out);
        assert!(rel(a, want) < 1e-9, "{what}: {a} for {want}");
        let bx = vbox(out);
        assert!(
            (bx[0] - lo).abs() < 1e-9 && (bx[3] - hi).abs() < 1e-9 && (bx[4] - 10.0).abs() < 1e-9,
            "{what}: {bx:?}"
        );
        assert_eq!(
            (out.faces().count(), class(out)),
            (2, Class::Sheet),
            "{what}"
        );
    };
    for d in [15.0, 26.0, 30.0, 40.0] {
        let out = built(&b, side, d, Continuation::Ruled);
        is(&out, base + 20.0 * d, -d, 20.0, &format!("{d}"));
    }
    let round = built(&b, side, 26.0, Continuation::Natural);
    assert!(rel(total_area(&round), base + 520.0) < 1e-9);
    assert_eq!(round.faces().count(), 2);
    let picks = [side, far].map(|at| edge_through(&b, at));
    for d in [15.0, 26.0] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let done = grown(&b, &picks, d, Continuation::Ruled, proofs).unwrap();
            assert!(
                done.report.warnings.is_empty(),
                "{d}: {:?}",
                done.report.warnings
            );
            is(
                &done.body,
                base + 40.0 * d,
                -d,
                20.0 + d,
                &format!("both {d}"),
            );
        }
    }
}

/// SolidCraft's `a_hooked_face_of_a_two_face_sheet_run_back_through_itself_is_never_passed_in_silence`
/// and `a_two_face_hook_saved_through_itself_by_0_69_0_is_refused_when_opened` (#35135): the hook
/// with a flat face before it. Its run-off meets no other face, only the hook itself, at y = 0.34:
/// 3 on it stops short and builds, 10 on it is refused, naming the hook, as a sheet of one face is.
#[test]
fn a_hook_beside_another_face_run_back_through_itself_is_refused() {
    let b = hook_after_a_flat();
    assert_eq!(b.faces().count(), 2);
    let end = [4.0, 6.0, 10.0];
    let out = built(&b, end, 3.0, Continuation::Ruled);
    let want = 20.0 * (10.0 + length(HOOK) + 3.0);
    assert!(
        rel(total_area(&out), want) < 1e-9,
        "{} for {want}",
        total_area(&out)
    );
    assert_eq!(out.faces().count(), 2);
    assert!(vbox(&out)[1].abs() < 1e-9, "{:?}", vbox(&out));
    let e = edge_through(&b, end);
    let hook = b
        .faces()
        .find(|f| !matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        match grown(&b, &[e], 10.0, Continuation::Ruled, proofs) {
            Err(LocalError::Refused(LocalRefusal::Extend(r))) => {
                assert_eq!(r, ExtendRefusal::RunsBack(hook), "{proofs:?}");
            }
            Err(x) => panic!("{proofs:?}: {x}"),
            Ok(done) => panic!("{proofs:?}: built, {:?}", done.report.warnings),
        }
    }
}
