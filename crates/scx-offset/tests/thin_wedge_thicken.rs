// Written for solidcorex. Apache-2.0.
//! Thicken of a sheet whose outline has a long thin wedge (row `PF13947`, #4667): two edges that leave
//! one corner at an angle of a billionth are two sides of a face, not one edge lying back over the
//! other. The gate's question for an edge that runs back (`runs_back`) must not take them for one.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_check::{Class, Findings, Scope, Undecided, check};
use scx_local::remove_faces;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Region, Segment};

/// The plate `(0,0) (l,0) (l,-4) (l+4,-4) (l+4,4) (l,4) (l,w)`, 1 high, with its top and its wall at
/// `x = l + 4` kept, thickened outwards by 0.1: the volume and what the Full check says. The corner at
/// the origin is the wedge.
fn thickened(l: f64, w: f64, turned: bool, proofs: Proofs) -> (f64, Findings) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut corners = [
        [0.0, 0.0],
        [l, 0.0],
        [l, -4.0],
        [l + 4.0, -4.0],
        [l + 4.0, 4.0],
        [l, 4.0],
        [l, w],
    ];
    // the other way up: the wedge's two edges change places in the loop
    if turned {
        corners = corners.map(|[x, y]| [x, -y]);
        corners.reverse();
    }
    let at = |i: usize| Point2::new(corners[i % 7][0], corners[i % 7][1]);
    let sides = (0..7).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::ZERO, Length::from_mm(1.0));
    let solid = scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body;
    let away: Vec<_> = solid
        .faces()
        .filter(|f| {
            let all = |on: &dyn Fn([f64; 3]) -> bool| {
                f.loops().all(|r| {
                    r.uses().all(|u| {
                        let p = u.start().point();
                        on([p.x, p.y, p.z])
                    })
                })
            };
            !all(&|p| (p[2] - 1.0).abs() < 1e-9) && !all(&|p| (p[0] - l - 4.0).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(away.len(), 7);
    let sheet = remove_faces(&solid, &away, cx).unwrap().done.body;
    let how = Thicken::Out(Length::from_mm(0.1));
    let made = thicken(&sheet, how, Join::Extend, cx).unwrap_or_else(|e| panic!("{l} {w}: {e:?}"));
    let report = check(&made.body, cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{l} {w}: {report:?}");
    let acc = RelAccuracy::new(1e-11).unwrap();
    let mut budget = Budget::unlimited();
    let got = volume(&made.body, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value;
    (got, report)
}

/// The top `8 * 4 + l w / 2` and the wall `8 * 1`, each 0.1 thick, and the bend's square between them.
fn by_hand(l: f64, w: f64) -> f64 {
    0.1 * (32.0 + 0.5 * l * w + 8.0) + 8.0 * 0.1 * 0.1
}

#[test]
fn a_long_wedge_wider_than_the_resolution_at_its_end_is_thickened() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for turned in [false, true] {
            for (l, w) in [
                (50_000.0, 5.000_005e-5),
                (50_000.0, 5.000_015e-5),
                (50_000.0, 5.000_02e-5),
                (20_000.0, 2.000_002e-5),
            ] {
                let (got, report) = thickened(l, w, turned, proofs);
                let want = by_hand(l, w);
                assert!(report.is_clean(), "{l} {w} {turned} {proofs:?}: {report:?}");
                assert!((got - want).abs() < 1e-8, "{l} {w}: {got} for {want}");
            }
        }
    }
}

/// Three resolutions wide at its end the wedge is made too. Under Prove the Full check leaves open
/// whether two of the body's faces touch; it finds no fault in either mode.
#[test]
fn a_thinner_one_is_thickened_and_left_to_the_full_check() {
    let (l, w) = (50_000.0, 3e-5);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (got, report) = thickened(l, w, false, proofs);
        let want = by_hand(l, w);
        assert!((got - want).abs() < 1e-8, "{got} for {want}");
        assert!(report.list.is_empty(), "{report:?}");
        match proofs {
            Proofs::Sample => assert!(report.undecided.is_empty(), "{report:?}"),
            _ => assert!(
                matches!(report.undecided[..], [Undecided::FacesTangent { .. }]),
                "{report:?}"
            ),
        }
    }
}
