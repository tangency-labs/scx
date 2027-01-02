// Written for solidcorex. Apache-2.0.
//! Issue #4103: two rims blended in one call, whose circles on the flat between them touch at one
//! point. The two blends share one vertex there wherever the seams of the rims lie, and the flat's
//! outline passes it twice.
//!
//! A bar of radius 12 and height 24, a boss of radius 3 on its top with the axis at `x = -0.5`. The
//! bar's rim blended by 8 reaches in to radius 4, the boss's foot blended by 0.5 out to 3.5: the
//! two circles touch at `(-4, 0, 24)`. The volumes are closed form: the rods, less and more the
//! rings by Pappus.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{BlendAsk, InsertError, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::{Class, Scope, Undecided};
use scx_make::{Span, extrude_joined};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::SsiError;
use scx_testkit::bodies::made::{self, Region, Segment};

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{mm, rel, sound, union, vol, with_cx};

/// A rod from `at` up, its seam `seam` degrees round from `+x`.
fn rod(at: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let at = Point3::new(at[0], at[1], at[2]);
    let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    made::cylinder(&f, mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

/// The bar with its boss, their seams at `bar` and `boss` degrees.
fn bossed(bar: f64, boss: f64) -> Brep {
    let foot = rod([-0.5, 0.0, 21.0], 3.0, 6.0, boss);
    union(&rod([0.0; 3], 12.0, 24.0, bar), &foot)
}

/// The edges on the circle of radius `r` about `(x, 0, z)`.
fn rim(b: &Brep, [x, z]: [f64; 2], r: f64) -> Vec<EdgeId> {
    let on = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => [0.0, 0.3, 0.6, 0.9].iter().all(|k| {
            let p = curve.point(interval.min() + k * interval.length());
            (p.z - z).abs() < 1e-6 && (fmath::hypot(p.x - x, p.y) - r).abs() < 1e-6
        }),
        EdgeShape::Collapsed => false,
    };
    let of: Vec<EdgeId> = b.edges().filter(on).map(scx_brep::Edge::id).collect();
    assert!(!of.is_empty(), "no rim of radius {r} at {x}, {z}");
    of
}

fn ask(round: bool, edges: Vec<EdgeId>, size: f64) -> BlendAsk {
    if round {
        round_ask(edges, size)
    } else {
        chamfer_ask(edges, size)
    }
}

fn blended(b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Brep, InsertError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, asks, &mut cx).map(|d| d.done.body)
}

/// One solid and no fault under the full check. The round of a net is a procedural surface, and
/// whether two such faces cross the check does not decide: it says so, touch or no touch.
fn clean(case: &str, net: bool, b: &Brep) {
    if net {
        clean_net(case, b, |_| false);
    } else {
        sound(case, b);
    }
}

/// [`clean`] for a body on nets, that leaves open nothing else but what `also` takes.
fn clean_net(case: &str, b: &Brep, also: impl Fn(&SsiError) -> bool) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    let procedural = SsiError::Procedural { operand: 1 };
    let open = |u: &Undecided| match u {
        Undecided::SsiRefused { cause, .. } => *cause == procedural || also(cause),
        _ => false,
    };
    assert!(
        found.list.is_empty() && found.class == Class::Solid && found.undecided.iter().all(open),
        "{case}: {found:?}"
    );
}

/// The volume a blend `d` takes off a rod's rim (`side` -1) or adds at its foot (`side` 1).
fn ring(round: bool, r: f64, d: f64, side: f64) -> f64 {
    if round {
        // the square less the quarter disc, whose middle is `4 d / (3 pi)` from its centre
        let square = d * d * (r + side * d / 2.0);
        let disc = FRAC_PI_4 * d * d * (r + side * (d - 4.0 * d / (3.0 * PI)));
        2.0 * PI * (square - disc)
    } else {
        2.0 * PI * d * d / 2.0 * (r + side * d / 3.0)
    }
}

/// What the bar with its boss holds, its rim blended by `big` and the boss's foot by `small`.
fn holds(round: bool, big: f64, small: f64) -> f64 {
    PI * (144.0 * 24.0 + 27.0) - ring(round, 12.0, big, -1.0) + ring(round, 3.0, small, 1.0)
}

/// The faces of `b` whose outline lies at height `z`.
fn flats(b: &Brep, z: f64) -> impl Iterator<Item = scx_brep::Face<'_>> {
    let level = move |e: scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => [0.1, 0.5, 0.8].iter().all(|k| {
            let p = curve.point(interval.min() + k * interval.length());
            (p.z - z).abs() < 1e-6
        }),
        EdgeShape::Collapsed => false,
    };
    b.faces().filter(move |f| f.uses().all(|u| level(u.edge())))
}

/// The vertices the outline of `b`'s flat at height `z` passes twice.
fn passed_twice(b: &Brep, z: f64) -> Vec<(VertexId, Point3)> {
    let (mut seen, mut twice) = (Vec::new(), Vec::new());
    for f in flats(b, z) {
        for v in f.uses().map(scx_brep::Use::start) {
            if seen.contains(&v.id()) {
                twice.push((v.id(), v.point()));
            }
            seen.push(v.id());
        }
    }
    twice
}

/// The two blends share one vertex at each place of `at`, and no other.
fn meets_at(case: &str, b: &Brep, z: f64, at: &[[f64; 2]]) {
    let twice = passed_twice(b, z);
    assert_eq!(twice.len(), at.len(), "{case}: {twice:?}");
    for [x, y] in at {
        let p = Point3::new(*x, *y, z);
        let by = |q: Point3| q.distance(p) <= 1e-4;
        assert!(twice.iter().any(|t| by(t.1)), "{case}: {twice:?}");
        assert_eq!(
            b.vertices().filter(|v| by(v.point())).count(),
            1,
            "{case}: one vertex at {p:?}"
        );
    }
}

/// The bar with its boss at these seams, rim and foot blended: one solid under the full check, its
/// volume, and the vertex the two blends share.
fn touches(b: &Brep, case: &str, net: bool, round: bool, proofs: Proofs) {
    let asks = [
        ask(round, rim(b, [0.0, 24.0], 12.0), 8.0),
        ask(round, rim(b, [-0.5, 24.0], 3.0), 0.5),
    ];
    let case = format!("{case}, round {round}, {proofs:?}");
    let m = blended(b, &asks, proofs).unwrap();
    clean(&case, net, &m);
    let (got, want) = (vol(&m), holds(round, 8.0, 0.5));
    assert!(rel(got, want) < 1e-7, "{case}: {got}, not {want}");
    assert_eq!(m.faces().len(), 7, "{case}");
    meets_at(&case, &m, 24.0, &[[-4.0, 0.0]]);
}

/// The closed forms are the volumes of the issue.
#[test]
fn the_rings_are_the_volumes_of_the_issue() {
    for (round, big, small, want) in [
        (false, 8.0, 0.5, 9_068.076_295),
        (false, 7.99, 0.5, 9_072.096_276),
        (false, 8.0, 0.49, 9_067.975_292),
        (true, 8.0, 0.5, 10_061.864_926),
        (true, 7.99, 0.5, 10_063.874_650),
        (true, 8.0, 0.49, 10_061.822_665),
    ] {
        let got = holds(round, big, small);
        assert!((got - want).abs() < 1e-6, "{round} {big} {small}: {got}");
    }
}

/// The bar with its boss at the issue's seams, as `net` its twin on nets.
fn issues(net: bool) -> impl Iterator<Item = (f64, Brep)> {
    [0.0, 90.0, 180.0].into_iter().map(move |bar| {
        let b = bossed(bar, 0.0);
        let b = if net {
            scx_bodyq::nurbs_twin(&b, &[]).unwrap().body
        } else {
            b
        };
        (bar, b)
    })
}

/// The issue's first two rows, or rounds of the same sizes.
fn touching_rows(net: bool, round: bool) {
    for (bar, b) in issues(net) {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            touches(&b, &format!("net {net}, seam {bar}"), net, round, proofs);
        }
    }
}

#[test]
fn a_rim_and_a_foot_that_touch_share_a_vertex() {
    touching_rows(false, false);
    touching_rows(false, true);
}

#[test]
fn chamfers_that_touch_on_nets_share_a_vertex() {
    touching_rows(true, false);
}

#[test]
fn rounds_that_touch_on_nets_share_a_vertex() {
    touching_rows(true, true);
}

/// The boss's seam turned too: at the touch, beside it, and anywhere, with the bar's at the touch,
/// beside it and elsewhere.
#[test]
fn the_shared_vertex_is_there_wherever_both_seams_lie() {
    for boss in [7.0, 100.0, 174.0, 179.99, 180.0, 183.0, 270.0] {
        for bar in [0.0, 45.7, 90.0, 174.0, 180.0, 180.01, 186.0, 315.7] {
            let b = bossed(bar, boss);
            for round in [false, true] {
                touches(
                    &b,
                    &format!("seams {bar}, {boss}"),
                    false,
                    round,
                    Proofs::default(),
                );
            }
        }
    }
    // the rims' samples lie so that the search from the nearest two ends beside the touch
    let b = bossed(15.057, 75.057);
    for round in [false, true] {
        touches(&b, "seams 15, 75", false, round, Proofs::default());
    }
    // on nets the seam at the touch, on either rim and on both
    for [bar, boss] in [[0.0, 180.0], [180.0, 90.0], [180.0, 180.0]] {
        let net = scx_bodyq::nurbs_twin(&bossed(bar, boss), &[]).unwrap();
        for round in [false, true] {
            touches(
                &net.body,
                &format!("nets, seams {bar}, {boss}"),
                true,
                round,
                Proofs::default(),
            );
        }
    }
}

/// Rims that lie over each other or apart by less than two places that are one: the same vertex.
#[test]
fn a_touch_that_is_off_by_a_rounding_is_the_same_touch() {
    for off in [-1e-6, 1e-6, 1e-5] {
        for [bar, boss] in [[0.0, 0.0], [90.0, 0.0], [180.0, 0.0], [90.0, 180.0]] {
            let b = bossed(bar, boss);
            let asks = [
                ask(true, rim(&b, [0.0, 24.0], 12.0), 8.0 + off),
                ask(true, rim(&b, [-0.5, 24.0], 3.0), 0.5),
            ];
            let case = format!("off by {off}, seams {bar}, {boss}");
            let m = blended(&b, &asks, Proofs::default()).unwrap();
            sound(&case, &m);
            let (got, want) = (vol(&m), holds(true, 8.0 + off, 0.5));
            assert!(rel(got, want) < 1e-9, "{case}: {got}, not {want}");
            meets_at(&case, &m, 24.0, &[[-4.0, 0.0]]);
        }
    }
}

/// Rims apart by the reach of a vertex itself, 0.00002 mm, with the boss's seam at the place: a
/// vertex there would stand a rounding too far from the rim's split edge, which the finished body
/// refuses. The flat stays a ring, as it does just past that gap.
#[test]
fn a_gap_of_a_vertexs_reach_at_a_seam_leaves_the_ring() {
    for bar in [0.0, 90.0] {
        let b = bossed(bar, 180.0);
        for round in [false, true] {
            for gap in [2e-5, 2.01e-5] {
                let asks = [
                    ask(round, rim(&b, [0.0, 24.0], 12.0), 8.0 - gap),
                    ask(round, rim(&b, [-0.5, 24.0], 3.0), 0.5),
                ];
                let case = format!("gap {gap}, seam {bar}, round {round}");
                let m = blended(&b, &asks, Proofs::default()).unwrap();
                sound(&case, &m);
                let (got, want) = (vol(&m), holds(round, 8.0 - gap, 0.5));
                assert!(rel(got, want) < 1e-9, "{case}: {got}, not {want}");
                meets_at(&case, &m, 24.0, &[]);
            }
        }
    }
}

/// Rims that lie over each other by more than that with a seam at the touch: refused by name.
#[test]
fn an_overlap_at_a_seam_is_refused_by_name() {
    for [bar, boss] in [[0.0, 180.0], [90.0, 180.0], [180.0, 0.0], [180.0, 180.0]] {
        let b = bossed(bar, boss);
        let asks = [
            ask(true, rim(&b, [0.0, 24.0], 12.0), 8.000_03),
            ask(true, rim(&b, [-0.5, 24.0], 3.0), 0.5),
        ];
        let got = blended(&b, &asks, Proofs::default());
        assert!(
            matches!(got, Err(InsertError::BandsCross { .. })),
            "seams {bar}, {boss}: {got:?}"
        );
    }
}

/// The issue's other rows: a hundredth short of the touch the flat is a ring all round, and no
/// vertex is shared.
fn rows_just_short(net: bool, round: bool) {
    for (bar, b) in issues(net) {
        for (big, small) in [(7.99, 0.5), (8.0, 0.49)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("net {net}, {bar}, {big}, {small}, {round}, {proofs:?}");
                let asks = [
                    ask(round, rim(&b, [0.0, 24.0], 12.0), big),
                    ask(round, rim(&b, [-0.5, 24.0], 3.0), small),
                ];
                let m = blended(&b, &asks, proofs).unwrap();
                clean(&case, net, &m);
                let (got, want) = (vol(&m), holds(round, big, small));
                assert!(rel(got, want) < 1e-7, "{case}: {got}, not {want}");
                let count = [m.faces().len(), m.edges().len(), m.vertices().len()];
                assert_eq!(count, [7, 10, 6], "{case}");
                meets_at(&case, &m, 24.0, &[]);
            }
        }
    }
}

#[test]
fn just_short_of_the_touch_the_flat_is_a_ring() {
    rows_just_short(false, false);
    rows_just_short(false, true);
}

#[test]
fn chamfers_just_short_of_it_on_nets_leave_a_ring() {
    rows_just_short(true, false);
}

#[test]
fn rounds_just_short_of_it_on_nets_leave_a_ring() {
    rows_just_short(true, true);
}

/// Just past the touch the two would run through each other: refused by name, whatever the seam.
#[test]
fn past_the_touch_the_call_is_refused_by_name() {
    for bar in [0.0, 90.0, 180.0] {
        let b = bossed(bar, 0.0);
        let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for b in [&b, &net] {
            for round in [false, true] {
                let asks = [
                    ask(round, rim(b, [0.0, 24.0], 12.0), 8.05),
                    ask(round, rim(b, [-0.5, 24.0], 3.0), 0.5),
                ];
                let got = blended(b, &asks, Proofs::default());
                assert!(
                    matches!(
                        got,
                        Err(InsertError::BandsCross { .. } | InsertError::TooLarge { .. })
                    ),
                    "{bar}, {round}: {got:?}"
                );
            }
        }
    }
}

/// Two feet on one plate whose circles touch from outside, radii 4 and 6.
#[test]
fn two_feet_that_touch_side_by_side_share_a_vertex() {
    let plate = rod([0.0; 3], 30.0, 10.0, 45.0);
    for one in [0.0, 40.0, 180.0] {
        for two in [0.0, 75.0, 180.0] {
            let b = union(&plate, &rod([0.0, 0.0, 5.0], 3.0, 10.0, one));
            let b = union(&b, &rod([10.0, 0.0, 5.0], 5.0, 10.0, two));
            for round in [false, true] {
                let case = format!("seams {one}, {two}, round {round}");
                let asks = [
                    ask(round, rim(&b, [0.0, 10.0], 3.0), 1.0),
                    ask(round, rim(&b, [10.0, 10.0], 5.0), 1.0),
                ];
                let m = blended(&b, &asks, Proofs::default()).unwrap();
                sound(&case, &m);
                let want = PI * (9_000.0 + 45.0 + 125.0)
                    + ring(round, 3.0, 1.0, 1.0)
                    + ring(round, 5.0, 1.0, 1.0);
                let got = vol(&m);
                assert!(rel(got, want) < 1e-9, "{case}: {got}, not {want}");
                meets_at(&case, &m, 10.0, &[[4.0, 0.0]]);
            }
        }
    }
}

/// Three circles in a row: a rim in to radius 12, a foot of radius 4 that touches it, and one in the
/// middle that touches the first foot. The rim's samples are three times as far apart as the foot's.
#[test]
fn a_foot_between_a_rim_and_another_foot_shares_a_vertex_with_each() {
    let bar = rod([0.0; 3], 20.0, 24.0, 0.0);
    for first in [0.0, 100.0, 180.0] {
        for middle in [0.0, 60.0, 180.0] {
            let b = union(&bar, &rod([-8.0, 0.0, 21.0], 3.0, 6.0, first));
            let b = union(&b, &rod([0.0, 0.0, 21.0], 3.0, 6.0, middle));
            let asks = [
                chamfer_ask(rim(&b, [0.0, 24.0], 20.0), 8.0),
                chamfer_ask(rim(&b, [-8.0, 24.0], 3.0), 1.0),
                chamfer_ask(rim(&b, [0.0, 24.0], 3.0), 1.0),
            ];
            let case = format!("seams {first}, {middle}");
            let m = blended(&b, &asks, Proofs::default()).unwrap();
            sound(&case, &m);
            let want = PI * (9_600.0 + 54.0) - ring(false, 20.0, 8.0, -1.0)
                + 2.0 * ring(false, 3.0, 1.0, 1.0);
            let got = vol(&m);
            assert!(rel(got, want) < 1e-9, "{case}: {got}, not {want}");
            meets_at(&case, &m, 24.0, &[[-12.0, 0.0], [-4.0, 0.0]]);
        }
    }
}

/// The rim of an elliptic plate and the foot of a round boss, which touch at both ends of the
/// ellipse's short axis: the flat is two faces that meet at the two vertices. The rim is one edge
/// or two, and the boss's seam lies at a touch, beside it and away from both.
///
/// At `s` in from a rim of perimeter `P` the section has lost `P s - pi s^2`, so a chamfer `c` takes
/// `P c^2 / 2 - pi c^3 / 3`.
#[test]
fn a_foot_that_touches_an_elliptic_rim_twice_shares_two_vertices() {
    let half = |s: f64| Segment::Ellipse {
        centre: Point2::new(0.0, 0.0),
        major: Vec2::new(20.0, 0.0),
        ratio: 0.6,
        start: Point2::new(s * 20.0, 0.0),
        end: Point2::new(-s * 20.0, 0.0),
        sense: Sense::Forward,
    };
    let step = 2.0 * PI / 20_000.0;
    let perimeter: f64 = (0..20_000)
        .map(|i| fmath::sin_cos((f64::from(i) + 0.5) * step))
        .map(|(s, c)| fmath::hypot(20.0 * s, 12.0 * c) * step)
        .sum();
    let want = PI * (240.0 * 10.0 + 64.0 * 5.0) - (perimeter * 2.0 - PI * 8.0 / 3.0)
        + ring(false, 8.0, 2.0, 1.0);
    for joined in [false, true] {
        let plate = with_cx(|cx| {
            let region = Region::new(vec![half(1.0), half(-1.0)], vec![], cx.doc.resolution());
            let span = Span::new(mm(0.0), mm(10.0));
            let joins = [vec![joined; 2]];
            extrude_joined(&region.unwrap(), &joins, &Frame::WORLD, span, cx)
        });
        let plate = plate.unwrap().body;
        for seam in [0.0, 33.0, 89.0, 90.0, 270.0] {
            let b = union(&plate, &rod([0.0, 0.0, 5.0], 8.0, 10.0, seam));
            let on_rim = |e: &scx_brep::Edge<'_>| match e.shape() {
                EdgeShape::Curve { curve, interval } => [0.1, 0.4, 0.8].iter().all(|k| {
                    let p = curve.point(interval.min() + k * interval.length());
                    let off = fmath::hypot(p.x / 20.0, p.y / 12.0) - 1.0;
                    (p.z - 10.0).abs() < 1e-6 && off.abs() < 1e-6
                }),
                EdgeShape::Collapsed => false,
            };
            let top: Vec<EdgeId> = b.edges().filter(on_rim).map(scx_brep::Edge::id).collect();
            assert_eq!(top.len(), if joined { 1 } else { 2 });
            let asks = [
                chamfer_ask(top, 2.0),
                chamfer_ask(rim(&b, [0.0, 10.0], 8.0), 2.0),
            ];
            let case = format!("joined {joined}, seam {seam}");
            let m = blended(&b, &asks, Proofs::default()).unwrap();
            sound(&case, &m);
            let got = vol(&m);
            assert!(rel(got, want) < 1e-6, "{case}: {got}, not {want}");
            assert_eq!(flats(&m, 10.0).count(), 2, "{case}");
            for y in [-10.0, 10.0] {
                let p = Point3::new(0.0, y, 10.0);
                let by = |f: &scx_brep::Face<'_>| {
                    let mut at = f.uses().map(scx_brep::Use::start);
                    at.find(|v| v.point().distance(p) <= 1e-4)
                        .map(scx_brep::Vertex::id)
                };
                let shared: Vec<_> = flats(&m, 10.0).map(|f| by(&f)).collect();
                assert!(shared[0].is_some(), "{case}: no vertex at {p:?}");
                assert_eq!(shared[0], shared[1], "{case}: one vertex at {p:?}");
            }
        }
    }
}

/// A rim forty times as wide as the foot that touches it: the rim's samples are further apart than
/// the foot is wide.
#[test]
fn a_small_foot_that_touches_a_wide_rim_shares_a_vertex() {
    for bar in [0.0, 5.0, 90.0, 180.0] {
        for boss in [0.0, 100.0, 180.0] {
            let b = union(
                &rod([0.0; 3], 48.0, 24.0, bar),
                &rod([39.0, 0.0, 21.0], 0.5, 6.0, boss),
            );
            for round in [false, true] {
                let asks = [
                    ask(round, rim(&b, [0.0, 24.0], 48.0), 8.0),
                    ask(round, rim(&b, [39.0, 24.0], 0.5), 0.5),
                ];
                let case = format!("seams {bar}, {boss}, round {round}");
                let m = blended(&b, &asks, Proofs::default()).unwrap();
                sound(&case, &m);
                let want = PI * (2304.0 * 24.0 + 0.25 * 3.0) - ring(round, 48.0, 8.0, -1.0)
                    + ring(round, 0.5, 0.5, 1.0);
                let got = vol(&m);
                assert!(rel(got, want) < 1e-9, "{case}: {got}, not {want}");
                meets_at(&case, &m, 24.0, &[[40.0, 0.0]]);
            }
        }
    }
}

/// A foot nearly as wide as the rim it lies in: the two part so slowly that they are within a
/// vertex's reach of each other for longer than half the step between the rim's samples. They
/// touch at one point all the same, and the rest of the flat is a thin crescent.
#[test]
fn a_foot_nearly_as_wide_as_its_rim_shares_a_vertex() {
    for short in [0.03, 0.01] {
        for ([bar, boss], net) in [
            ([0.0, 0.0], false),
            ([90.0, 0.0], false),
            ([180.0, 0.0], false),
            ([0.0, 180.0], false),
            ([37.0, 211.0], false),
            ([180.0, 180.0], false),
            ([90.0, 0.0], true),
        ] {
            let r = 3.5 - short;
            let b = union(
                &rod([0.0; 3], 12.0, 24.0, bar),
                &rod([-short, 0.0, 21.0], r, 6.0, boss),
            );
            let b = if net {
                scx_bodyq::nurbs_twin(&b, &[]).unwrap().body
            } else {
                b
            };
            for round in [false, true] {
                let asks = [
                    ask(round, rim(&b, [0.0, 24.0], 12.0), 8.0),
                    ask(round, rim(&b, [-short, 24.0], r), 0.5),
                ];
                let case = format!("{short}, seams {bar}, {boss}, net {net}, round {round}");
                let m = blended(&b, &asks, Proofs::default()).unwrap();
                // rounds on nets lie so near each other about the touch that the check does not
                // resolve there whether they cross, and says so
                let touch = Point3::new(-4.0, 0.0, 24.0);
                let beside = |e: &SsiError| match e {
                    SsiError::Unresolved { at, .. } => at.distance(touch) < 0.01,
                    _ => false,
                };
                if net && round {
                    clean_net(&case, &m, beside);
                } else {
                    clean(&case, net, &m);
                }
                let want = PI * (144.0 * 24.0 + 3.0 * r * r) - ring(round, 12.0, 8.0, -1.0)
                    + ring(round, r, 0.5, 1.0);
                let got = vol(&m);
                assert!(rel(got, want) < 1e-7, "{case}: {got}, not {want}");
                meets_at(&case, &m, 24.0, &[[-4.0, 0.0]]);
            }
        }
    }
}

/// The plate of half axes 20 and 12 with a round boss near its narrow end, both edges chamfered by
/// 1 mm. The foot's circle touches the rim's curve at two places, `high` either side of the long axis,
/// and the two part by `hump` between: by little more than the 4e-5 within which two rails touch, so
/// that one run about either touch may be taken for both. The two blends share one vertex at each,
/// with the seams on the axis between them, at a touch and away from both, the rim of one edge or of two,
/// and the blends asked in either order. The flat is two faces, one of them the strip between.
#[test]
fn two_near_touches_with_a_shallow_strip_between_share_two_vertices() {
    let half = |s: f64| Segment::Ellipse {
        centre: Point2::new(0.0, 0.0),
        major: Vec2::new(20.0, 0.0),
        ratio: 0.6,
        start: Point2::new(s * 20.0, 0.0),
        end: Point2::new(-s * 20.0, 0.0),
        sense: Sense::Forward,
    };
    let step = 2.0 * PI / 20_000.0;
    let perimeter: f64 = (0..20_000)
        .map(|i| fmath::sin_cos((f64::from(i) + 0.5) * step))
        .map(|(s, c)| fmath::hypot(20.0 * s, 12.0 * c) * step)
        .sum();
    // the boss's axis and radius, by the least distance from the axis to the rim moved in by 1
    for (hump, x, r, high) in [
        (
            4.54e-5,
            12.779_515_970_885_946,
            5.220_438_629_114_055,
            0.584_63,
        ),
        (
            6e-5,
            12.776_446_516_105_871,
            5.223_493_483_894_129,
            0.626_91,
        ),
    ] {
        assert!(f64::abs(18.0 - x - r - hump) < 1e-9, "{hump}");
        // as in the test of the elliptic rim
        let want = PI * (240.0 * 10.0 + r * r * 5.0) - (perimeter / 2.0 - PI / 3.0)
            + ring(false, r, 1.0, 1.0);
        for joined in [false, true] {
            let plate = with_cx(|cx| {
                let region = Region::new(vec![half(1.0), half(-1.0)], vec![], cx.doc.resolution());
                let span = Span::new(mm(0.0), mm(10.0));
                let joins = [vec![joined; 2]];
                extrude_joined(&region.unwrap(), &joins, &Frame::WORLD, span, cx)
            });
            let plate = plate.unwrap().body;
            for seam in [0.0, 3.0, 5.393, 33.0, 180.0, 354.607] {
                let b = union(&plate, &rod([x, 0.0, 5.0], r, 10.0, seam));
                let on_rim = |e: &scx_brep::Edge<'_>| match e.shape() {
                    EdgeShape::Curve { curve, interval } => [0.1, 0.4, 0.8].iter().all(|k| {
                        let p = curve.point(interval.min() + k * interval.length());
                        let off = fmath::hypot(p.x / 20.0, p.y / 12.0) - 1.0;
                        (p.z - 10.0).abs() < 1e-6 && off.abs() < 1e-6
                    }),
                    EdgeShape::Collapsed => false,
                };
                let top: Vec<EdgeId> = b.edges().filter(on_rim).map(scx_brep::Edge::id).collect();
                let first = chamfer_ask(top, 1.0);
                let second = chamfer_ask(rim(&b, [x, 10.0], r), 1.0);
                let proofs = if seam == 33.0 {
                    Proofs::Sample
                } else {
                    Proofs::default()
                };
                for asks in [[first.clone(), second.clone()], [second, first]] {
                    let case = format!("{hump}, joined {joined}, seam {seam}, {proofs:?}");
                    let m = blended(&b, &asks, proofs).unwrap();
                    sound(&case, &m);
                    let got = vol(&m);
                    assert!(rel(got, want) < 1e-7, "{case}: {got}, not {want}");
                    let of = |f: scx_brep::Face<'_>| -> Vec<_> {
                        f.uses()
                            .map(|u| (u.start().id(), u.start().point()))
                            .collect()
                    };
                    let faces: Vec<Vec<_>> = flats(&m, 10.0).map(of).collect();
                    assert_eq!(faces.len(), 2, "{case}");
                    // the vertices of both faces: one at each touch, on the run about it, which ends
                    // where the strip is 4e-5 wide
                    let both = faces[0]
                        .iter()
                        .filter(|v| faces[1].iter().any(|w| w.0 == v.0));
                    let mut at: Vec<f64> = both.map(|v| v.1.y).collect();
                    at.sort_by(f64::total_cmp);
                    assert_eq!(at.len(), 2, "{case}: {at:?}");
                    let near = at[0] < 0.0 && at[1] > 0.0;
                    let on = at.iter().all(|y| (y.abs() - high).abs() < 0.4);
                    assert!(near && on, "{case}: {at:?}");
                }
            }
        }
    }
}
