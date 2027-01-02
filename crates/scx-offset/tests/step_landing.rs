// Written for solidcorex. Apache-2.0.
//! Two ends that meet or pass a hair apart (rows PF3447, PF3448, PF3486).
//!
//! - A step's tread offset up to within the zone of its top (`offset_faces`): the move lands
//!   on the top and the two are one face. Where the riser left is thinner than the resolution
//!   but more than the inputs can tell apart from none, the step is gone with a
//!   `FeatureRemoved` warning on the riser and a record bounding the volume it moved; an exact
//!   landing says nothing (PF3448). A chamfer beside the tread that closes past the distance
//!   by under the zone is gone the same way, with its warning and record (PF3486).
//! - A short arc between two flats of a cylinder, one flat moved past where they meet so the
//!   arc's ends cross by one to a few zones: the replacement runs the arc on the long way
//!   round (its interval cannot tell crossed ends on a periodic curve), and the passed-ends
//!   test after it refuses `EndsPassed` before anything is built (PF1747); nothing is built
//!   the long way round (PF3447).

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use core::f64::consts::FRAC_1_SQRT_2;
use scx_brep::op::{Done, PlainCx, Removal, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_local::{LocalError, LocalRefusal, Motion, ReplaceRefusal, move_faces};

use scx_num::error::ErrorKind;
use scx_num::fmath::{acos, asin, cos};
use scx_offset::{Join, OffsetError, offset_faces, shell};

use crate::sc_b11::{
    block, common, cylinder, extrude_xy, face_at, mm, polygon, sound, vol, with_cx,
};

/// `warnings` are the one that says `face` was used up alone, `after` along the move.
fn used_up(case: &str, warnings: &[Warning], face: FaceId, after: f64) {
    let [w] = warnings else {
        panic!("{case}: {warnings:?}")
    };
    assert_eq!(w.entity, Entity::Face(face), "{case}");
    let WarningKind::FaceUsedUp {
        after: Some(got),
        others: 0,
        ..
    } = w.kind
    else {
        panic!("{case}: {w:?}")
    };
    assert!((got.mm() - after).abs() < 1e-9, "{case}: {got:?} {after}");
}

/// An L-section bar 10 deep: a floor 20 wide at `y = 10`, its left half raised by a riser 3
/// zones tall.
fn step(zone: f64) -> (Brep, f64) {
    let top = 10.0 + 3.0 * zone;
    let b = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, top],
            [0.0, top],
        ]),
        0.0,
        10.0,
    );
    (b, top)
}

/// The tread raised by `3 - k` zones, leaving a riser `k` zones tall (`k < 0`: past the top).
/// Under the zone the tread lands on the top: 6 faces, the step gone with a warning on the
/// riser and one `Collapsed` record whose bound holds the volume moved (the tread's 100 mm^2
/// times the riser left) and is within `area x zone`; landed exactly, nothing is removed and the one
/// warning says the riser was used up (Brett's D128, row PF7500). From the zone
/// up the step stands (8 faces), exact: a riser of the zone itself (`k = +-1`) is no landing
/// and no removal; `k = 1` passes Full too, its riser's length decided exactly (row PF3449).
/// (`k = -1` is joined by the winding route, named and recorded, below.)
#[test]
fn a_step_left_under_the_zone_is_gone_with_a_warning() {
    let zone = Document::default().resolution().zone().mm();
    let (b, top) = step(zone);
    let tread = face_at(&b, [15.0, 10.0, 5.0]);
    let riser = face_at(&b, [10.0, 10.0 + 1.5 * zone, 5.0]);
    for k in [3.0, 1.5, 1.02, 1.0, 0.5, 0.2, 0.0, -0.5, -1.0, -1.5] {
        let d = (3.0 - k) * zone;
        let truth = 10.0 * (20.0 * (10.0 + d) + 10.0 * (top - 10.0 - d));
        let made = with_cx(|cx| offset_faces(&b, &[(tread, mm(d))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("k {k}: {e:?}"));
        let v = vol(&made.body);
        sound(&format!("k {k}"), &made.body);
        if k == -1.0 {
            // No landing at the zone itself. The face-by-face join refuses the crossed
            // riser, and the winding route then joins the two planes one zone apart (an
            // edge the zone long is too short for a body): 6 faces, as main builds it, but
            // named (PF3513): a `FeatureRemoved` warning on the tread and the top it joined
            // and one `Collapsed` record whose bound holds the volume moved (the riser left,
            // the tread's 100 mm^2 times the zone).
            assert_eq!(made.body.faces().len(), 6, "k {k}");
            let top_face = face_at(&b, [5.0, top, 5.0]);
            let mut named: Vec<_> = made
                .report
                .warnings
                .iter()
                .filter(|w| {
                    w.kind
                        == WarningKind::FeatureRemoved {
                            how: Removal::Collapsed,
                        }
                })
                .map(|w| w.entity)
                .collect();
            named.sort();
            let mut want = vec![Entity::Face(tread), Entity::Face(top_face)];
            want.sort();
            assert_eq!(named, want, "k {k}: {:?}", made.report.warnings);
            let [r] = made.body.removed() else {
                panic!("k {k}: {:?}", made.body.removed());
            };
            assert_eq!(r.how, Removal::Collapsed, "k {k}");
            let moved = (v - truth).abs();
            assert!(
                (moved - 100.0 * zone).abs() <= 1e-12 * truth,
                "k {k}: {v} {truth}"
            );
            assert!(r.area >= 100.0, "k {k}: {r:?}");
            assert!(r.bound >= moved, "k {k}: {r:?} moved {moved}");
            continue;
        }
        if k.abs() >= 1.0 {
            assert_eq!(made.body.faces().len(), 8, "k {k}");
            // Past the top by more than the zone, the top is left standing below (row PF8520).
            let left: Vec<f64> = made
                .report
                .warnings
                .iter()
                .map(|w| match w.kind {
                    WarningKind::LeftStanding { above, .. } => above.mm(),
                    _ => panic!("k {k}: {w:?}"),
                })
                .collect();
            assert_eq!(left.len(), usize::from(k < 0.0), "k {k}: {left:?}");
            assert!(
                left.iter().all(|a| (a - k * zone).abs() < 1e-9),
                "k {k}: {left:?}"
            );
            assert!(made.body.removed().is_empty(), "k {k}");
            assert!((v - truth).abs() <= 1e-12 * truth, "k {k}: {v} {truth}");
            continue;
        }
        assert_eq!(made.body.faces().len(), 6, "k {k}");
        if k == 0.0 {
            // landed exactly: the riser is used up at the end of the move, nothing removed
            used_up(&format!("k {k}"), &made.report.warnings, riser, d);
            assert!(made.body.removed().is_empty(), "k {k}");
            assert!((v - truth).abs() <= 1e-12 * truth, "k {k}: {v} {truth}");
            continue;
        }
        let removed: Vec<_> = made
            .report
            .warnings
            .iter()
            .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
            .collect();
        assert_eq!(removed.len(), 1, "k {k}: {:?}", made.report.warnings);
        assert_eq!(removed[0].entity, Entity::Face(riser), "k {k}");
        assert_eq!(
            removed[0].kind,
            WarningKind::FeatureRemoved {
                how: Removal::Collapsed
            },
            "k {k}"
        );
        let [r] = made.body.removed() else {
            panic!("k {k}: {:?}", made.body.removed());
        };
        assert!(
            r.area >= 100.0 && r.area <= 100.0 * (1.0 + 1e-12),
            "k {k}: {r:?}"
        );
        // the volume is good to 1e-12 of itself
        let moved = (v - truth).abs();
        assert!(
            r.bound >= moved - 1e-12 * truth,
            "k {k}: {r:?} moved {moved}"
        );
        assert!(r.bound <= r.area * zone, "k {k}: {r:?}");
        // the volume moved is the riser left over the tread, and no more
        let step = 100.0 * k.abs() * zone;
        assert!((moved - step).abs() <= 1e-12 * truth, "k {k}: {v} {truth}");
    }
}

/// The work it says of a tread that lands is the least limit that makes it, the last look at the body with it.
#[test]
fn a_step_lands_on_the_work_it_says() {
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    let (b, _) = step(zone);
    let asks = [(face_at(&b, [15.0, 10.0, 5.0]), mm(3.0 * zone))];
    let run = |grant: u64| {
        let mut own = PlainCx::with_budget(grant);
        let made = offset_faces(&b, &asks, Join::Extend, &mut own.cx(&doc));
        // counted only: nothing is made of the report here
        made.map(|Done { body, report, .. }| (vol(&body).to_bits(), report.work))
            .map_err(|e| e.kind())
    };
    let (whole, work) = run(u64::MAX).unwrap();
    assert_eq!(run(work), Ok((whole, work)));
    assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
}

/// The signed area of polygon `pts`.
fn shoelace(pts: &[[f64; 2]]) -> f64 {
    0.5 * pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum::<f64>()
}

/// The tread at `y = 10` of `profile` (10 deep) offset by `d`: built under the zone of the
/// top at `top`, the faces `gone` (found at their points in the input) each named by a
/// `FeatureRemoved` warning, one `Collapsed` record of `area` (the region the top gained, at
/// its height, not the tread's own) whose bound holds the volume moved from `truth`'s
/// (the polygon's area times 10).
fn lands(profile: &[[f64; 2]], tread: [f64; 3], gone: &[[f64; 3]], d: f64, truth: f64, area: f64) {
    let b = extrude_xy(polygon(profile), 0.0, 10.0);
    let zone = b.resolution().zone().mm();
    let tread = face_at(&b, tread);
    let gone: Vec<_> = gone.iter().map(|&q| face_at(&b, q)).collect();
    let case = format!("{profile:?} d {d}");
    let made = with_cx(|cx| offset_faces(&b, &[(tread, mm(d))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(&case, &made.body);
    assert_eq!(made.body.faces().len(), 6, "{case}");
    let mut named: Vec<_> = made
        .report
        .warnings
        .iter()
        .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
        .map(|w| w.entity)
        .collect();
    named.sort();
    let mut want: Vec<_> = gone.iter().map(|&f| Entity::Face(f)).collect();
    want.sort();
    assert_eq!(named, want, "{case}: {:?}", made.report.warnings);
    let [r] = made.body.removed() else {
        panic!("{case}: {:?}", made.body.removed());
    };
    assert_eq!(r.how, Removal::Collapsed, "{case}");
    assert!(
        r.area >= area && r.area <= area * (1.0 + 1e-12),
        "{case}: {r:?} want {area}"
    );
    let moved = (vol(&made.body) - truth).abs();
    assert!(
        r.bound >= moved - 1e-12 * truth,
        "{case}: {r:?} moved {moved}"
    );
    assert!(r.bound <= r.area * zone, "{case}: {r:?}");
}

/// The bound holds the area the landing replaces, not the moved face's own: a tread whose end
/// neighbour slopes out (slope 1) lands on a top `hr` above it over a region `(10 + hr) x
/// 10` (the tread is 10 x 10); a tread beside a second closing face (a 3:2 slope up to the
/// end wall, meeting no face that stays) lands over 10 x 10 (the tread is 8 x 10), and that
/// slope is named too.
#[test]
fn a_landing_bounds_the_region_it_replaces() {
    let zone = Document::default().resolution().zone().mm();
    for hr in [1.0, 5.0] {
        let top = 10.0 + hr;
        let profile = [
            [0.0, 0.0],
            [10.0, 0.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, top],
            [0.0, top],
        ];
        for k in [0.5, 0.2, -0.5] {
            let d = hr - k * zone;
            let truth = 10.0
                * shoelace(&[
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [20.0 + d, 10.0 + d],
                    [10.0, 10.0 + d],
                    [10.0, top],
                    [0.0, top],
                ]);
            let riser = [10.0, 10.0 + 0.5 * hr, 5.0];
            lands(
                &profile,
                [15.0, 10.0, 5.0],
                &[riser],
                d,
                truth,
                (10.0 + hr) * 10.0,
            );
        }
    }
    let profile = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 13.0],
        [18.0, 10.0],
        [10.0, 10.0],
        [10.0, 13.0],
        [0.0, 13.0],
    ];
    for k in [0.5, 0.2, -0.5] {
        let d = 3.0 - k * zone;
        let truth = 10.0
            * if d < 3.0 {
                shoelace(&[
                    [0.0, 0.0],
                    [20.0, 0.0],
                    [20.0, 13.0],
                    [18.0 + 2.0 * d / 3.0, 10.0 + d],
                    [10.0, 10.0 + d],
                    [10.0, 13.0],
                    [0.0, 13.0],
                ])
            } else {
                shoelace(&[
                    [0.0, 0.0],
                    [20.0, 0.0],
                    [20.0, 10.0 + d],
                    [10.0, 10.0 + d],
                    [10.0, 13.0],
                    [0.0, 13.0],
                ])
            };
        let gone = [[10.0, 11.5, 5.0], [19.0, 11.5, 5.0]];
        lands(&profile, [14.0, 10.0, 5.0], &gone, d, truth, 100.0);
    }
}

/// A chamfer 2 x 2 in the corner between a tread (`y = 10`) and a riser (`x = 10`), 10 deep:
/// the tread raised by `2 - k` zones closes the chamfer `k` zones past the distance (row
/// PF3486), leaving it `k` zones tall and `k sqrt 2` zones wide. The tread moved
/// (`move_faces`) and offset (`offset_faces`) alike (PF3485). Left narrower than the zone, or
/// the zone wide to the last bits (`0 < k <= 1 / sqrt 2`), it is gone: 8 faces, a
/// `FeatureRemoved` warning on the chamfer and one `Collapsed` record whose bound holds the
/// volume moved (the chamfer's triangle left) and is within `area x zone`. Left wider than
/// the zone it stays, exact (9 faces), also where it is under the zone tall (heights 0.98, 1
/// and 1.02 zone; width 1.02 zone); closed on the way (`k <= 0`) it is squeezed out as the
/// pin's pass squeezes it, exact, with one warning that it was used up after 2 (PF7500).
#[test]
fn a_chamfer_left_under_the_zone_past_the_distance_is_gone_with_a_warning() {
    let b = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 10.0],
            [12.0, 10.0],
            [10.0, 12.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ]),
        0.0,
        10.0,
    );
    let zone = b.resolution().zone().mm();
    let tread = face_at(&b, [15.0, 10.0, 5.0]);
    let chamfer = face_at(&b, [11.0, 11.0, 5.0]);
    let w = FRAC_1_SQRT_2;
    for k in [
        3.0,
        1.02,
        1.0,
        0.98,
        1.02 * w,
        w,
        0.98 * w,
        0.5,
        0.2,
        0.0,
        -0.5,
        -1.0,
        -3.0,
    ] {
        let d = 2.0 - k * zone;
        // gone where the chamfer's width across is not proved past the zone (the zone wide
        // to the last bits included)
        let gone = k > 0.0 && k <= w;
        let leg = (2.0 - d).max(0.0);
        let truth = 10.0 * (300.0 + 10.0 * d + 0.5 * leg * leg);
        let of = with_cx(|cx| offset_faces(&b, &[(tread, mm(d))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("offset k {k}: {e:?}"));
        let mv = with_cx(|cx| move_faces(&b, &[tread], Motion::Offset(mm(d)), cx))
            .unwrap_or_else(|e| panic!("move k {k}: {e:?}"));
        assert_eq!(mv.report.warnings, of.report.warnings, "k {k}");
        assert_eq!(mv.body.removed(), of.body.removed(), "k {k}");
        for (op, body, warnings) in [
            ("move", &mv.body, &mv.report.warnings),
            ("offset", &of.body, &of.report.warnings),
        ] {
            sound(&format!("{op} k {k}"), body);
            let v = vol(body);
            if !gone {
                let faces = if k > 0.0 { 9 } else { 8 };
                assert_eq!(body.faces().len(), faces, "{op} k {k}");
                if k > 0.0 {
                    assert!(warnings.is_empty(), "{op} k {k}: {warnings:?}");
                } else {
                    used_up(&format!("{op} k {k}"), warnings, chamfer, 2.0);
                }
                assert!(body.removed().is_empty(), "{op} k {k}");
                assert!(
                    (v - truth).abs() <= 1e-12 * truth,
                    "{op} k {k}: {v} {truth}"
                );
                continue;
            }
            assert_eq!(body.faces().len(), 8, "{op} k {k}");
            assert_eq!(
                *warnings,
                vec![Warning {
                    entity: Entity::Face(chamfer),
                    kind: WarningKind::FeatureRemoved {
                        how: Removal::Collapsed
                    }
                }],
                "{op} k {k}"
            );
            let [r] = body.removed() else {
                panic!("{op} k {k}: {:?}", body.removed());
            };
            assert_eq!(r.how, Removal::Collapsed, "{op} k {k}");
            // the area the tread gained in the deletion: the chamfer's 2 x 10 footprint
            assert!(
                r.area >= 20.0 && r.area <= 20.0 * (1.0 + 1e-12),
                "{op} k {k}: {r:?}"
            );
            let moved = (v - truth).abs();
            assert!(
                r.bound >= moved - 1e-12 * truth,
                "{op} k {k}: {r:?} moved {moved}"
            );
            assert!(r.bound <= r.area * zone, "{op} k {k}: {r:?}");
        }
    }
}

const R: f64 = 10.0;
const B: f64 = 8.0;
const H: f64 = 10.0;

/// The area of the disk of radius `r` with `x <= a` and `y <= b`.
fn area(r: f64, a: f64, b: f64) -> f64 {
    let seg = |c: f64| r * r * acos(c / r) - c * (r * r - c * c).sqrt();
    let mut area = core::f64::consts::PI * r * r - seg(a) - seg(b);
    if a * a + b * b < r * r {
        let f = |x: f64| 0.5 * (x * (r * r - x * x).sqrt() + r * r * asin(x / r)) - b * x;
        area += f((r * r - b * b).sqrt()) - f(a);
    }
    area
}

fn passed(e: &LocalError) -> bool {
    matches!(
        e,
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::EndsPassed { .. }))
    )
}

/// The cylinder of radius 10 and height 10 cut by the flats `x <= 8` and `y <= 8`, a short
/// arc (36.9 to 53.1 degrees) between them. The flat `x = 8` moved (`move_faces`) and offset
/// (`offset_faces`) so that arc is `k` zones long, the two alike (PF3485): past the zone it
/// is built exact (6 faces); its chord under the zone or not told apart from it (`k` 1 to
/// 0.02, the arc the zone long to the last bits included) it is gone with a `FeatureRemoved`
/// warning and a record holding the volume moved (5 faces); closed at the distance or
/// crossed, the flat meets the other flat inside the circle and the arc closes on the way,
/// built exact (5 faces, one warning that the arc was used up, PF7500), never the long way round. Shelled 3.17 so the inner
/// arc is `k` zones long: closed, the crossed cavity builds its corner exact (11 faces); open
/// at the top, the crossed arc refuses `EndsPassed`.
#[test]
fn a_short_arc_whose_ends_cross_is_never_built_the_long_way_round() {
    let a0 = 8.0;
    let body = common(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], R, H),
        &block([-20.0, -20.0, -1.0], [20.0 + a0, 20.0 + B, 12.0]),
    );
    let zone = body.resolution().zone().mm();
    let flat = face_at(&body, [a0, 0.0, 5.0]);
    let top = face_at(&body, [0.0, 0.0, H]);
    let phib = asin(B / R);
    let arc = face_at(&body, [R * FRAC_1_SQRT_2, R * FRAC_1_SQRT_2, 5.0]);
    for k in [
        3.0, 1.5, 1.02, 1.0, 0.98, 0.5, 0.02, 0.0, -0.5, -0.98, -1.0, -1.02, -1.5, -1.98, -3.0,
        -10.0,
    ] {
        let a = R * cos(phib - k * zone / R);
        let truth = area(R, a, B) * H;
        let mv = with_cx(|cx| move_faces(&body, &[flat], Motion::Offset(mm(a - a0)), cx))
            .unwrap_or_else(|e| panic!("move k {k}: {e:?}"));
        let of = with_cx(|cx| offset_faces(&body, &[(flat, mm(a - a0))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("offset k {k}: {e:?}"));
        assert_eq!(mv.report.warnings, of.report.warnings, "k {k}");
        assert_eq!(mv.body.removed(), of.body.removed(), "k {k}");
        for (op, b, warnings) in [
            ("move", &mv.body, &mv.report.warnings),
            ("offset", &of.body, &of.report.warnings),
        ] {
            sound(&format!("{op} k {k}"), b);
            let v = vol(b);
            if k > 1.0 || k <= 0.0 {
                assert_eq!(b.faces().len(), if k > 0.0 { 6 } else { 5 }, "{op} k {k}");
                if k > 0.0 {
                    // Within two resolutions of its end the arc is not told to be short of it or past it.
                    let near = |w: &Warning| k < 2.0 && w.kind == WarningKind::EndNotDecided;
                    assert!(warnings.iter().all(near), "{op} k {k}: {warnings:?}");
                } else {
                    used_up(&format!("{op} k {k}"), warnings, arc, a0 - R * cos(phib));
                }
                assert!(b.removed().is_empty(), "{op} k {k}");
                assert!(
                    (v - truth).abs() <= 1e-12 * truth,
                    "{op} k {k}: {v} {truth}"
                );
                continue;
            }
            assert_eq!(b.faces().len(), 5, "{op} k {k}");
            let told: Vec<_> = (warnings.iter().copied())
                .filter(|w| w.kind != WarningKind::EndNotDecided)
                .collect();
            assert_eq!(
                told,
                vec![Warning {
                    entity: Entity::Face(arc),
                    kind: WarningKind::FeatureRemoved {
                        how: Removal::Collapsed
                    }
                }],
                "{op} k {k}"
            );
            let [r] = b.removed() else {
                panic!("{op} k {k}: {:?}", b.removed());
            };
            assert!(
                r.bound >= (v - truth).abs(),
                "{op} k {k}: {r:?} {v} {truth}"
            );
            assert!(r.bound <= r.area * zone, "{op} k {k}: {r:?}");
        }
    }
    let t0 = (8.0 * 2f64.sqrt() - 10.0) / (2f64.sqrt() - 1.0);
    for k in [3.0, 1.02, -1.02, -1.5, -1.98, -3.0] {
        let len = |t: f64| (R - t) * (asin((B - t) / (R - t)) - acos((a0 - t) / (R - t)));
        let (mut lo, mut hi) = (t0 - 0.5, t0 + 0.5);
        for _ in 0..200 {
            let m = 0.5 * (lo + hi);
            if len(m) > k * zone {
                lo = m;
            } else {
                hi = m;
            }
        }
        let t = 0.5 * (lo + hi);
        let (outer, inner) = (area(R, a0, B), area(R - t, a0 - t, B - t));
        let closed = with_cx(|cx| shell(&body, &[], mm(-t), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("closed k {k}: {e:?}"));
        let want = outer * H - inner * (H - 2.0 * t);
        let v = vol(&closed.body);
        assert_eq!(
            closed.body.faces().len(),
            if k > 0.0 { 12 } else { 11 },
            "closed k {k}"
        );
        assert!((v - want).abs() <= 1e-12 * want, "closed k {k}: {v} {want}");
        let open = with_cx(|cx| shell(&body, &[top], mm(-t), Join::Extend, cx));
        if k > 0.0 {
            let b = open.unwrap().body;
            let want = outer * H - inner * (H - t);
            let v = vol(&b);
            assert_eq!(b.faces().len(), 11, "open k {k}");
            assert!((v - want).abs() <= 1e-12 * want, "open k {k}: {v} {want}");
        } else {
            assert!(
                matches!(&open, Err(OffsetError::Local(e)) if passed(e)),
                "open k {k}: {open:?}"
            );
        }
    }
}

/// Both long faces border all three ribs. The two lower ribs land on
/// the base together while the middle one stays a millimetre proud.
#[test]
fn the_shorter_ribs_land_together() {
    let mut pts = vec![[0.0, 0.0], [12.0, 0.0], [12.0, 5.0]];
    for (x, y) in [(9.0, 6.0), (5.0, 7.0), (1.0, 6.0)] {
        pts.extend([[x + 2.0, 5.0], [x + 2.0, y], [x, y], [x, 5.0]]);
    }
    pts.push([0.0, 5.0]);
    let b = extrude_xy(polygon(&pts), 0.0, 2.0);
    let asks =
        [[2.0, 6.0, 1.0], [6.0, 7.0, 1.0], [10.0, 6.0, 1.0]].map(|q| (face_at(&b, q), mm(-1.0)));
    let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
    sound("landed ribs", &made.body);
    assert_eq!(made.body.faces().len(), 10);
    assert!((vol(&made.body) - 124.0).abs() < 1e-9);
    assert_eq!(
        face_at(&made.body, [2.0, 5.0, 1.0]),
        face_at(&made.body, [4.0, 5.0, 1.0])
    );
    assert_eq!(
        face_at(&made.body, [8.0, 5.0, 1.0]),
        face_at(&made.body, [10.0, 5.0, 1.0])
    );
}

/// The end tread reaches the side of the bar. Its closure lengthens the
/// two rim edges of the next high face. At their other ends, the interior
/// tread joins that same face to its coplanar neighbour.
#[test]
fn the_end_and_interior_treads_land_together() {
    let b = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [40.0, 0.0],
            [40.0, 10.0],
            [30.0, 10.0],
            [30.0, 12.0],
            [20.0, 12.0],
            [20.0, 10.0],
            [10.0, 10.0],
            [10.0, 12.0],
            [0.0, 12.0],
        ]),
        0.0,
        10.0,
    );
    let end = face_at(&b, [35.0, 10.0, 5.0]);
    let inside = face_at(&b, [15.0, 10.0, 5.0]);
    for ids in [[end, inside], [inside, end]] {
        let asks = ids.map(|f| (f, mm(2.0)));
        let landed = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
        let moved = with_cx(|cx| {
            move_faces(
                &b,
                &ids,
                Motion::Translate(scx_num::vector3d::Vec3::new(0.0, 2.0, 0.0)),
                cx,
            )
        })
        .unwrap();
        assert!(moved.body.same_content(&landed.body));
        assert_eq!(moved.changes, landed.changes);
        sound("both treads", &landed.body);
        assert_eq!(landed.body.faces().len(), 6);
        assert!((vol(&landed.body) - 4800.0).abs() < 1e-9);
        let top = face_at(&landed.body, [5.0, 12.0, 5.0]);
        for x in [15.0, 25.0, 35.0] {
            assert_eq!(face_at(&landed.body, [x, 12.0, 5.0]), top);
        }
    }
}
