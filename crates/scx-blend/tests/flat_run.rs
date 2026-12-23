// Written for solidcorex. Apache-2.0.
//! Rounds of picked edges whose bands overlap on the flats between them.
//!
//! - Row `PF7483` (the pin's #36673, `run_out::plan_past_swallowed_edges`): a prism's uprights
//!   rounded past its inner circle leave no flat; each round stands alone and neighbours are
//!   trimmed where they cross. The size asked is built, not the inner circle's.
//! - Row `PF7484` (the pin's `blend::consume`,
//!   `blend_room.rs::a_corner_of_rounds_swallows_a_small_cut_of_its_upright_edge`): the rounds of
//!   a cube's corner over a small cut of its upright take the cut whole, its own end edge picked
//!   or not.
//!
//! Truths are closed forms, checked apart against a radial and a sliced integral. In both proof
//! modes, on planes and on their nets.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(profile: &[[f64; 2]], h: f64) -> Brep {
    let doc = Document::default();
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// `body` with every face on its net.
fn on_nets(body: &Brep) -> Brep {
    let all: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    scx_bodyq::nurbs_twin_of(body, &all).unwrap().body
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "{best:?}");
    best.1.unwrap()
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    let acc = RelAccuracy::new(1e-11).unwrap();
    volume(b, acc, &mut s, &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn rounds(body: &Brep, at: &[[f64; 3]], r: f64, proofs: Proofs) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: at.iter().map(|&p| edge_at(body, p)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    blend(body, &asks, &mut cx)
}

fn sound(b: &Brep, case: &str) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(b, &mut plain.cx(&doc), scx_check::Scope::Full).unwrap();
    assert_eq!(report.class, scx_check::Class::Solid, "{case}: {report:?}");
    scx_check::contract(b, &mut plain.cx(&doc), scx_check::Contacts::Refused)
        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
}

/// The corners of a regular polygon of `n` sides, `big` from the axis, the first at 0.3 rad.
fn corners(n: u32, big: f64) -> Vec<[f64; 2]> {
    (0..n)
        .map(|i| 0.3 + 2.0 * PI * f64::from(i) / f64::from(n))
        .map(|t| [big * fmath::cos(t), big * fmath::sin(t)])
        .collect()
}

/// What rounds of `r` on all `n` corners leave of that polygon, no flat left between them: each
/// side is met by two rounds whose centres lie `c` past the axis from their corners, a round the
/// sector of half angle `b` less the two triangles between its centre and the axis.
fn outline(n: u32, big: f64, r: f64) -> f64 {
    let a = PI / f64::from(n);
    let c = r / fmath::cos(a) - big;
    let b = a - fmath::asin(c * fmath::sin(a) / r);
    f64::from(n) * (r * r * b - c * r * fmath::sin(b))
}

/// What rounds of `r` on `m` neighbouring corners of it leave: the polygon less the corners'
/// cuts, with what two neighbours both take given back once. All `n` corners close the ring, so
/// there are `n` such pairs, and `m - 1` otherwise.
fn partly(n: u32, big: f64, r: f64, m: u32) -> f64 {
    let (a, all) = (PI / f64::from(n), f64::from(n));
    let whole = 0.5 * all * big * big * fmath::sin(2.0 * a);
    let cut = r * r * (fmath::sin(a) / fmath::cos(a) - a);
    let both = (outline(n, big, r) - whole + all * cut) / all;
    let pairs = if m == n { n } else { m - 1 };
    whole - f64::from(m) * cut + f64::from(pairs) * both
}

/// The uprights at the first `m` corners of `pts`, in a prism 5 high.
fn uprights(pts: &[[f64; 2]], m: u32) -> Vec<[f64; 3]> {
    pts.iter()
        .take(m as usize)
        .map(|p| [p[0], p[1], 2.5])
        .collect()
}

fn close(got: f64, want: f64, case: &str) {
    assert!((got - want).abs() <= 1e-9 * want, "{case}: {got} {want}");
}

/// Every upright rounded past the inner circle: the size asked, no flat left. The pin gives the
/// same volumes to 1e-9 mm3, and refuses the pentagon's 12 and the hexagon's 8.7.
#[test]
fn a_prism_s_uprights_rounded_past_its_inner_circle_meet_with_no_flat_left() {
    assert!((outline(5, 7.7, 6.3) - 121.477_835_522_8).abs() < 1e-9);
    assert!((outline(6, 10.0, 9.0) - 233.686_072_506_4).abs() < 1e-9);
    for (n, big, r) in [
        (5, 7.7, 6.2295),
        (5, 7.7, 6.3),
        (5, 7.7, 8.0),
        (5, 7.7, 12.0),
        (6, 10.0, 8.7),
        (6, 10.0, 9.0),
        (8, 10.0, 9.3),
        (12, 10.0, 9.7),
    ] {
        let pts = corners(n, big);
        let b = prism(&pts, 5.0);
        for proofs in MODES {
            let case = format!("{n} sides, {r}, {proofs:?}");
            let out = rounds(&b, &uprights(&pts, n), r, proofs).unwrap().done.body;
            sound(&out, &case);
            close(vol(&out), 5.0 * outline(n, big, r), &case);
            assert_eq!(out.faces().count(), n as usize + 2, "{case}");
        }
    }
}

/// Some uprights left sharp: the rounds asked still stand each alone (pin: 626.881658562 and
/// 646.374175167 on the pentagon, 1190.196922009, 1211.964879200 and
/// 1233.732836391 on the hexagon, 1337.593750430 and 1352.876096895 on the octagon at 12).
#[test]
fn some_of_a_prism_s_uprights_rounded_past_its_inner_circle_stand_alone() {
    for (n, big, r, m) in [
        (5, 7.7, 6.3, 4),
        (5, 7.7, 6.3, 3),
        (6, 10.0, 9.0, 5),
        (6, 10.0, 9.0, 4),
        (8, 10.0, 9.3, 6),
        // the first two or more were one corner here once, the others beside it
        (6, 10.0, 9.0, 3),
        (8, 10.0, 9.3, 4),
        (8, 10.0, 12.0, 5),
        (8, 10.0, 12.0, 4),
        (12, 10.0, 12.0, 8),
        (12, 10.0, 12.0, 7),
    ] {
        let pts = corners(n, big);
        let b = prism(&pts, 5.0);
        for proofs in MODES {
            let case = format!("{m} of {n}, {r}, {proofs:?}");
            let out = rounds(&b, &uprights(&pts, m), r, proofs).unwrap().done.body;
            sound(&out, &case);
            close(vol(&out), 5.0 * partly(n, big, r, m), &case);
            assert_eq!(out.faces().count(), n as usize + 3, "{case}");
        }
    }
}

#[test]
fn a_prism_on_nets_is_rounded_past_its_inner_circle_as_on_planes() {
    for (n, big, r) in [(5, 7.7, 6.3), (6, 10.0, 9.0)] {
        let pts = corners(n, big);
        let b = on_nets(&prism(&pts, 5.0));
        for (m, proofs) in [(n, MODES[0]), (n, MODES[1]), (n - 1, MODES[1])] {
            let case = format!("{m} of {n} on nets, {r}, {proofs:?}");
            let out = rounds(&b, &uprights(&pts, m), r, proofs).unwrap().done.body;
            sound(&out, &case);
            close(vol(&out), 5.0 * partly(n, big, r, m), &case);
        }
    }
}

/// Between parallel or closing sides nothing changes: a square's and a triangle's uprights past
/// the inner circle are refused, naming it.
#[test]
fn a_square_s_and_a_triangle_s_uprights_name_their_inner_circle() {
    for (n, r) in [(3, 5.1), (4, 7.2)] {
        let pts = corners(n, 10.0);
        let inner = 10.0 * fmath::cos(PI / f64::from(n));
        let got = rounds(&prism(&pts, 5.0), &uprights(&pts, n), r, MODES[0]);
        let Err(InsertError::TooLarge { fits, .. }) = got else {
            panic!("{n}: {got:?}");
        };
        assert!(fits <= inner && fits > inner - 1e-6, "{n}: {fits}");
    }
}

/// A 20 mm cube's upright at (20, 0) cut back `c`, and the points of the edges asked: the
/// cut's two uprights, and at each height of `ends` the front's and the right's edge, with the
/// cut's own where `cut` says.
fn cut_cube(c: f64, ends: &[f64], cut: bool) -> (Brep, Vec<[f64; 3]>) {
    let l = 20.0;
    let b = prism(&[[0.0, 0.0], [l - c, 0.0], [l, c], [l, l], [0.0, l]], l);
    let mut at = vec![[l - c, 0.0, 10.0], [l, c, 10.0]];
    for &z in ends {
        at.push([0.5 * (l - c), 0.0, z]);
        if cut {
            at.push([l - 0.5 * c, 0.5 * c, z]);
        }
        at.push([l, 0.5 * (l + c), z]);
    }
    (b, at)
}

/// The cube with its upright and, at `ends` of its ends, the two edges beside it rounded `r`,
/// each corner a ball: no trace of the cut.
fn rounded_cube(ends: f64, r: f64) -> f64 {
    let (l, q) = (20.0, 1.0 - PI / 4.0);
    let ball = r * r * r * (1.0 - PI / 6.0);
    l * l * l - q * r * r * (l - ends * r) - ends * (2.0 * q * r * r * (l - r) + ball)
}

/// The pin gives 7987.291294089, 7949.834793499, 7989.692388465 and 7962.759143597 for one end,
/// 7978.874624911 for both at 0.2 and 1.
#[test]
fn a_corner_of_rounds_swallows_a_small_cut_of_its_upright_edge() {
    assert!((rounded_cube(1.0, 1.0) - 7_987.291_294_089).abs() < 1e-8);
    for (c, r) in [(0.2, 1.0), (0.5, 2.0), (0.5, 0.9), (1.0, 1.72)] {
        for ends in [&[20.0][..], &[20.0, 0.0][..]] {
            for cut in [true, false] {
                let (b, at) = cut_cube(c, ends, cut);
                for nets in [false, true] {
                    let b = if nets { on_nets(&b) } else { b.clone() };
                    for proofs in MODES {
                        let n = ends.len();
                        let case =
                            format!("{r} on {c}, {n} ends, cut {cut}, nets {nets}, {proofs:?}");
                        let got = rounds(&b, &at, r, proofs).unwrap();
                        let out = &got.done.body;
                        sound(out, &case);
                        close(vol(out), rounded_cube(f64::from(n as u32), r), &case);
                        assert_eq!(out.faces().count(), 7 + 3 * n, "{case}");
                        // the cut is named as gone, and no pick as unmet
                        let said = &got.done.report.warnings;
                        let of = |f: fn(&WarningKind) -> bool| {
                            said.iter().filter(|w| f(&w.kind)).count()
                        };
                        let gone = of(|k| {
                            matches!(
                                k,
                                WarningKind::FeatureRemoved {
                                    how: Removal::Rounded
                                }
                            )
                        });
                        let unmet = of(|k| matches!(k, WarningKind::PickNotHonoured { .. }));
                        assert_eq!((gone, unmet), (1, 0), "{case}: {said:?}");
                    }
                }
            }
        }
    }
}

/// A cut the corner's ball would reach is not swallowed: 1 on a cut of 1 leaves a strip of it.
/// The pin gives 7980.774822731.
#[test]
fn a_corner_of_rounds_leaves_a_cut_its_ball_would_reach() {
    let (b, at) = cut_cube(1.0, &[20.0], true);
    for proofs in MODES {
        if let Ok(got) = rounds(&b, &at, 1.0, proofs) {
            sound(&got.done.body, "1 on 1");
            assert!((vol(&got.done.body) - rounded_cube(1.0, 1.0)).abs() > 1.0);
        }
    }
}
