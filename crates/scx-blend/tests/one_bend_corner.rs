// Written for solidcorex. Apache-2.0.
//! Two rounds asked set back at a corner whose third edge stays sharp (row `PF8521`, a user's
//! block of 40): the fill bends one way, as a round of the sharp edge would that fades out to
//! nothing at the edge's end. Checked on the body itself: every face of the fill bends away
//! from the outside at every point read (the tangent patch it replaces was hollow on the
//! corner's bisecting plane), no point of it is farther from the sharp corner than the ball
//! that rounds all three edges reaches, it meets the rounds and the faces tangent, and the
//! sharp edge ends at its setback `max(1.5 r, least + r/4)`.
//!
//! The ball: of radius `r` on the three planes through the corner `o` with outward normals
//! `n_i`, centre `c` with `n_i . (c - o) = -r`, nearest the corner at `|c - o| - r`, which is
//! `(sqrt 3 - 1) r` at a box corner. The patch before was at `1.068 r` there.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Blended, CornerChoice, blend_with};
use scx_bodyq::Order;
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::sc::b3::{
    block, close, cylinder, edge_at, extrude_on, op, p3, plane_xy, plane_xz, polygon, round_ask,
    vol, with_cx,
};

/// `asks` on `body`, its corners set back.
fn set_back(body: &Brep, asks: &[BlendAsk]) -> Blended {
    let opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(body, asks, &opts, cx)).unwrap()
}

/// The centre of the ball of radius `r` on the planes through `o` of outward normals `n`.
fn ball(o: Point3, n: [Vec3; 3], r: f64) -> Point3 {
    let det = n[0].dot(n[1].cross(n[2]));
    let sum = n[1].cross(n[2]) + n[2].cross(n[0]) + n[0].cross(n[1]);
    o - sum * (r / det)
}

/// The largest curvature out of the solid over the fill's faces, and the least distance from
/// `o` to them, read at a grid inside each. `inside` is a point of the solid, which is convex.
fn bends(out: &Blended, o: Point3, inside: Point3) -> (f64, f64) {
    let (mut hollow, mut near) = (f64::MIN, f64::MAX);
    let fills = out.fills();
    let [fill] = fills.as_slice() else {
        panic!("{:?}", out.fills());
    };
    for &f in fill.faces() {
        let face = out.done.body.face(f).unwrap();
        for i in 1..40 {
            for j in 1..40 {
                let uv = Point2::new(f64::from(i) / 40.0, f64::from(j) / 40.0);
                let jet = face.surface().jet::<2>(uv, [Approach::Above; 2]);
                let at = |i, j| jet.get(i, j).unwrap();
                let (su, sv) = (at(1, 0), at(0, 1));
                let p = Point3::ORIGIN + at(0, 0);
                let mut n = su.cross(sv).normalized().unwrap().as_vec();
                if n.dot(p - inside) < 0.0 {
                    n = -n;
                }
                let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
                let (l, m, k) = (at(2, 0).dot(n), at(1, 1).dot(n), at(0, 2).dot(n));
                let det = e * g - f * f;
                let mean = (e * k - 2.0 * f * m + g * l) / (2.0 * det);
                let gauss = (l * k - m * m) / det;
                let most = mean + (mean * mean - gauss).max(0.0).sqrt();
                hollow = hollow.max(most);
                near = near.min((p - o).length());
            }
        }
    }
    (hollow, near)
}

/// The largest angle (degrees) across the fill's edges, 15 stations inside each.
fn crease(out: &Blended) -> f64 {
    let body = &out.done.body;
    let fill = out.fills()[0].faces();
    let mut worst = 0.0f64;
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let faces: Vec<_> = e.fins().map(|f| f.face).collect();
        if !faces.iter().any(|f| fill.contains(f)) {
            continue;
        }
        for k in 1..16 {
            let p = curve
                .point(interval.min() + (interval.max() - interval.min()) * f64::from(k) / 16.0);
            let n: Vec<Vec3> = faces
                .iter()
                .map(|&f| {
                    let s = body.face(f).unwrap().surface();
                    let foot = s.invert(p, None, None, &mut Budget::unlimited(), &Stop::new());
                    let uv = foot.unwrap().foot().at;
                    s.normal(uv, [Approach::Above; 2]).unwrap().as_vec()
                })
                .collect();
            let sin = n[0].cross(n[1]).length();
            worst = worst.max(scx_num::fmath::atan2(sin, n[0].dot(n[1]).abs()).to_degrees());
        }
    }
    worst
}

/// Rounds of `r` at the edges by `at` of the convex `body`, whose corner `o` they meet at and
/// whose edge by `sharp` stays: held to the module's claims, `n` the corner's outward normals,
/// and the fill no deeper than `over` times the ball.
fn held(
    label: &str,
    body: &Brep,
    at: [Point3; 2],
    sharp: Point3,
    r: [f64; 2],
    o: Point3,
    n: [Vec3; 3],
    over: f64,
) {
    let asks: Vec<_> = at
        .iter()
        .zip(r)
        .map(|(&p, r)| round_ask(vec![edge_at(body, p)], r))
        .collect();
    let out = set_back(body, &asks);
    let report = with_cx(|cx| scx_check::check(&out.done.body, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{label}: {:?}",
        report.list
    );
    let most = r[0].max(r[1]);
    let inside = ball(o, n, 3.0 * most);
    let (hollow, near) = bends(&out, o, inside);
    let deep = (ball(o, n, most) - o).length() - most;
    let angle = crease(&out);
    assert!(hollow <= 1e-9 / most, "{label}: bends out by {hollow}");
    assert!(
        near <= over * deep,
        "{label}: {near} below the corner, the ball {deep}"
    );
    assert!(angle < 1e-4, "{label}: {angle} degrees");
    // the sharp edge keeps its line and ends at its setback, the default 1.5 r here
    let e = out.done.body.edge(edge_at(body, sharp)).unwrap();
    let gap = e
        .ends()
        .map(|v| (out.done.body.vertex(v).unwrap().point() - o).length())
        .into_iter()
        .fold(f64::MAX, f64::min);
    assert!(
        gap >= 1.5 * most - 1e-9 && gap <= 3.0 * most,
        "{label}: {gap}"
    );
}

/// `u` along y, `v` up.
fn plane_yz() -> Frame {
    Frame::new(
        p3(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap()
}

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn cube(label: &str, body: &Brep, r: [f64; 2]) {
    let n = [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0), UP];
    let at = [p3(40.0, 20.0, 40.0), p3(20.0, 0.0, 40.0)];
    held(
        label,
        body,
        at,
        p3(40.0, 0.0, 20.0),
        r,
        p3(40.0, 0.0, 40.0),
        n,
        1.0,
    );
}

#[test]
fn a_box_corner_with_a_sharp_upright_bends_one_way() {
    let body = block([0.0; 3], [40.0; 3]);
    for r in [1.0, 2.0, 5.0, 10.0] {
        cube(&format!("box r {r}"), &body, [r, r]);
    }
}

#[test]
fn unequal_rounds_beside_a_sharp_upright_bend_one_way() {
    let body = block([0.0; 3], [40.0; 3]);
    for r in [
        [2.0, 3.0],
        [2.0, 4.0],
        [6.0, 2.0],
        [1.0, 5.0],
        [2.0, 2.000001],
        [2.0, 2.1],
    ] {
        cube(&format!("box r {r:?}"), &body, r);
    }
}

#[test]
fn a_box_corner_on_nets_with_a_sharp_upright_bends_one_way() {
    let body = scx_bodyq::nurbs_twin(&block([0.0; 3], [40.0; 3]), &[])
        .unwrap()
        .body;
    assert!(
        body.faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    cube("twin r 2", &body, [2.0, 2.0]);
    cube("twin r [2, 3]", &body, [2.0, 3.0]);
}

/// A prism 40 tall whose corner at the origin has the angle `deg` between its walls. From about
/// 135 degrees the ball leaves no room for a fill certified to bend one way: the mitre of the
/// two rounds, the least any fill takes off, comes that close to it. The fill then goes
/// deeper, by a third at 150 degrees.
#[test]
fn a_corner_of_another_angle_with_a_sharp_upright_bends_one_way() {
    for (deg, over) in [
        (60.0f64, 1.0),
        (75.0, 1.0),
        (120.0, 1.0),
        (135.0, 1.12),
        (150.0, 1.35),
    ] {
        let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
        let far = [40.0 * c, 40.0 * s];
        let outline = polygon(&[[0.0, 0.0], [40.0, 0.0], [40.0 + far[0], far[1]], far]);
        let body = extrude_on(&plane_xy(), outline, Vec::new(), 0.0, 40.0);
        let n = [Vec3::new(0.0, -1.0, 0.0), Vec3::new(-s, c, 0.0), UP];
        let at = [p3(20.0, 0.0, 40.0), p3(20.0 * c, 20.0 * s, 40.0)];
        held(
            &format!("angle {deg}"),
            &body,
            at,
            p3(0.0, 0.0, 20.0),
            [2.0, 2.0],
            p3(0.0, 0.0, 40.0),
            n,
            over,
        );
    }
}

/// Both walls at the corner lean in (or out) by `deg` as they rise.
#[test]
fn a_drafted_corner_with_a_sharp_upright_bends_one_way() {
    for deg in [5.0f64, 15.0, -10.0] {
        let t = scx_num::fmath::tan(deg.to_radians()) * 40.0;
        // walls through (0, 0) at the foot, leaning to t at the top
        let side = polygon(&[[0.0, 0.0], [60.0, 0.0], [60.0, 40.0], [t, 40.0]]);
        let a = extrude_on(&plane_xz(), side.clone(), Vec::new(), -60.0, 60.0);
        let b = extrude_on(&plane_yz(), side, Vec::new(), -60.0, 60.0);
        let body = op(&a, &b, BooleanOp::Intersect);
        let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
        let n = [Vec3::new(-c, 0.0, s), Vec3::new(0.0, -c, s), UP];
        let at = [p3(20.0, t, 40.0), p3(t, 20.0, 40.0)];
        held(
            &format!("draft {deg}"),
            &body,
            at,
            p3(t / 2.0, t / 2.0, 20.0),
            [2.0, 2.0],
            p3(t, t, 40.0),
            n,
            1.0,
        );
    }
}

/// At 165 degrees no setback up to twice the default is certified to bend one way: the corner
/// still builds, with the patch that may bend both ways.
#[test]
fn a_nearly_flat_corner_with_a_sharp_upright_still_builds() {
    let (s, c) = scx_num::fmath::sin_cos(165.0f64.to_radians());
    let far = [40.0 * c, 40.0 * s];
    let outline = polygon(&[[0.0, 0.0], [40.0, 0.0], [40.0 + far[0], far[1]], far]);
    let body = extrude_on(&plane_xy(), outline, Vec::new(), 0.0, 40.0);
    let at = [p3(20.0, 0.0, 40.0), p3(20.0 * c, 20.0 * s, 40.0)];
    let picks = at.iter().map(|&p| edge_at(&body, p)).collect();
    let out = set_back(&body, &[round_ask(picks, 2.0)]);
    let report = with_cx(|cx| scx_check::check(&out.done.body, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{:?}",
        report.list
    );
    assert_eq!(out.fills()[0].faces().len(), 5);
}

/// The seams of the fill at the sharp edge's end, where its surface has no normal, are read
/// within a small budget: undecided at that end alone, and proved tangent before it.
#[test]
fn the_seams_at_the_sharp_edge_s_end_are_read_cheaply() {
    let body = block([0.0; 3], [20.0; 3]);
    let at = [p3(20.0, 10.0, 20.0), p3(10.0, 0.0, 20.0)];
    let picks = at.iter().map(|&p| edge_at(&body, p)).collect();
    let out = set_back(&body, &[round_ask(picks, 3.0)]);
    let b = &out.done.body;
    let tol = scx_bodyq::ContinuityTolerances {
        gap: scx_num::units::Length::from_mm(1e-6),
        angle: 1e-6,
        curvature: 1e-6,
        curvature_rate: 1e-6,
        curvature_accel: 1e-6,
    };
    let end = p3(20.0, 0.0, 15.5);
    let mut read = 0;
    for e in b.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed)
            || !e.fins().any(|f| out.fills()[0].faces().contains(&f.face))
        {
            continue;
        }
        let c = scx_bodyq::continuity(b, e.id(), &tol, &mut Budget::new(4_000), &Stop::new());
        let c = c.unwrap_or_else(|x| panic!("{}: {x:?}", e.id()));
        let at_end = [e.start(), e.end()]
            .iter()
            .any(|v| (v.point() - end).length() < 1e-9);
        let least = if at_end { Order::G0 } else { Order::G1 };
        assert!(c.proved >= Some(least), "{}: {c:?}", e.id());
        read += usize::from(at_end);
    }
    assert_eq!(read, 2);
}

/// A later round of the sharp upright into the cusp (block 40, the two top edges at (40, 0, 40)
/// rounded `r` and set back): it takes the cusp's own patch whole, and the parts of the fill it
/// covers. What it takes off is the body over the footprint `[40 - u, 40] x [0, u]` outside the
/// round's disc, cut here by a Boolean of exact primitives, no blend; and, to the error of a
/// chordal mesh (chord 0.004 at r 2, scaled by 2 for r 4), the figures read off the set-back
/// body's mesh, neither blend nor Boolean (read again when the patch's degree became 9, row
/// `PF8801`; before, r 4 u 2 gave 30.8337).
#[test]
fn a_later_round_of_the_sharp_upright_takes_the_cusp_s_patch() {
    let body = block([0.0; 3], [40.0; 3]);
    let at = [p3(40.0, 20.0, 40.0), p3(20.0, 0.0, 40.0)];
    for (r, u, mesh) in [
        (4.0, 1.7, None),
        (4.0, 2.0, Some(30.9582)),
        (4.0, 3.0, Some(70.7215)),
        (4.0, 4.0, Some(127.0680)),
        (4.0, 5.0, Some(200.0859)),
        (4.0, 6.0, Some(289.8640)),
        (2.0, 1.0, Some(8.1618)),
        (2.0, 2.0, Some(33.0516)),
    ] {
        let picks = at.iter().map(|&p| edge_at(&body, p)).collect();
        let b = set_back(&body, &[round_ask(picks, r)]).done.body;
        let asks = [round_ask(vec![edge_at(&b, p3(40.0, 0.0, 10.0))], u)];
        let out = with_cx(|cx| blend_with(&b, &asks, &BlendOptions::default(), cx))
            .unwrap_or_else(|e| panic!("r {r} u {u}: {e:?}"))
            .done
            .body;
        let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
        assert!(
            report.list.is_empty() && report.class == Class::Solid,
            "r {r} u {u}: {:?}",
            report.list
        );
        let square = block([40.0 - u, -1.0, -1.0], [41.0, u, 41.0]);
        let rod = cylinder([40.0 - u, u, -2.0], [0.0, 0.0, 1.0], u, 44.0);
        let truth = op(
            &b,
            &op(&square, &rod, BooleanOp::Subtract),
            BooleanOp::Subtract,
        );
        let foot = u * u * (1.0 - core::f64::consts::FRAC_PI_4);
        let (got, want) = (vol(&b) - vol(&out), vol(&b) - vol(&truth));
        // the two cuts of the same nets, each within the approximation over the footprint, and
        // the volumes' own relative accuracy
        let allow = 2.0 * foot * b.resolution().approx().mm() + 1e-10 * vol(&b);
        assert!((got - want).abs() <= allow, "r {r} u {u}: {got} for {want}");
        if let Some(mesh) = mesh {
            // a chord 0.004 inside a body of r 2, over the footprint
            assert!(
                (got - mesh).abs() <= foot * 0.004 * r / 2.0,
                "r {r} u {u}: {got} for {mesh}"
            );
        }
    }
}

/// A setback asked of one round is kept as asked (row `PF8521`, ruled 12-25): 2.5 is certified
/// to bend one way; at 2.1 nothing is, and the corner takes the n-sided patch it took before, to
/// the bit of its volume, hollow as it was (row `PF8821`). Neither is refused or grown.
#[test]
fn a_setback_asked_beside_a_sharp_upright_is_kept() {
    let body = block([0.0; 3], [40.0; 3]);
    let [e0, e1] = [p3(20.0, 0.0, 40.0), p3(0.0, 20.0, 40.0)].map(|p| edge_at(&body, p));
    for (d, faces, one_way) in [(2.5, 14, true), (2.1, 13, false)] {
        let opts = BlendOptions {
            corner: CornerChoice::Setback,
            setbacks: vec![scx_blend::SetBack {
                edge: e0,
                vertex: None,
                distance: scx_num::units::Length::from_mm(d),
            }],
            ..BlendOptions::default()
        };
        let asks = [round_ask(vec![e0], 2.0), round_ask(vec![e1], 2.0)];
        let out = with_cx(|cx| blend_with(&body, &asks, &opts, cx)).unwrap();
        let report = with_cx(|cx| scx_check::check(&out.done.body, cx, Scope::Full).unwrap());
        assert!(
            report.list.is_empty() && report.class == Class::Solid,
            "{d}: {:?}",
            report.list
        );
        assert_eq!(out.done.body.faces().count(), faces, "{d}");
        let (out_most, _) = bends(&out, p3(0.0, 0.0, 40.0), p3(10.0, 10.0, 20.0));
        assert_eq!(out_most < 1e-9, one_way, "{d}: {out_most}");
        if !one_way {
            close(
                vol(&out.done.body),
                63_929.280_529_815,
                1e-12,
                "the n-sided patch's volume",
            );
        }
    }
}

/// Whether `out` owes [`Owed::ScxRetry`]: in its report and on its body, or in neither.
fn owes_retry(out: &Blended, what: &str) -> bool {
    let retried = WarningKind::Sampled {
        owed: Owed::ScxRetry,
    };
    let [said, kept] = [
        out.done.report.warnings.clone(),
        sampled_warnings(&out.done.body),
    ]
    .map(|w| w.iter().any(|w| w.kind == retried));
    assert_eq!(said, kept, "{what}: the report and the body differ");
    said
}

/// A corner says, in either mode, where its fill is not the first one asked for (row `PF8521`):
/// a box corner takes the first; walls at 150 degrees leave the ball no room, at 165 nothing is
/// certified to bend one way; a setback asked at 2.5 takes the first, at 2.1 the n-sided patch.
#[test]
fn a_corner_that_takes_another_fill_than_the_first_says_so() {
    let up = |deg: f64| {
        let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
        let far = [40.0 * c, 40.0 * s];
        let outline = polygon(&[[0.0, 0.0], [40.0, 0.0], [40.0 + far[0], far[1]], far]);
        let body = extrude_on(&plane_xy(), outline, Vec::new(), 0.0, 40.0);
        (body, [p3(20.0, 0.0, 40.0), p3(20.0 * c, 20.0 * s, 40.0)])
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (deg, asked, other) in [
            (90.0, None, false),
            (150.0, None, true),
            (165.0, None, true),
            (90.0, Some(2.5), false),
            (90.0, Some(2.1), true),
        ] {
            let (body, at) = up(deg);
            let edges: Vec<_> = at.iter().map(|&p| edge_at(&body, p)).collect();
            let opts = BlendOptions {
                corner: CornerChoice::Setback,
                setbacks: asked
                    .map(|d| scx_blend::SetBack {
                        edge: edges[0],
                        vertex: None,
                        distance: scx_num::units::Length::from_mm(d),
                    })
                    .into_iter()
                    .collect(),
                ..BlendOptions::default()
            };
            let what = format!("{proofs:?} {deg} {asked:?}");
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = blend_with(&body, &[round_ask(edges, 2.0)], &opts, &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_eq!(owes_retry(&out, &what), other, "{what}");
        }
    }
}
