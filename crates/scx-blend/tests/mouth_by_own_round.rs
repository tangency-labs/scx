// Written for solidcorex. Apache-2.0.
//! A slot's mouth rounded by exactly the radius of the upright round beside it (row `PF14103`).
//!
//! A step: a floor `z = 0` with a wall `y = 0` on its back half, and the wall's upright edge
//! rounded `u`. Blending the floor's side edge and the foot of the wall leaves the foot's rail
//! ending at `x = -u` and the side's rail at `x = -r`. With `r = u` the first ends on the second:
//! the bands touch along the foot's end and take nothing twice. Main took that for a crossing.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, SurfaceExtension, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const SIDE: [f64; 3] = [0.0, -10.0, 0.0];
const FOOT: [f64; 3] = [-10.0, 0.0, 0.0];
const FAR_SIDE: [f64; 3] = [-20.0, -10.0, 0.0];
const BOTH_MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Round,
    Chamfer,
}

fn boxed(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), up, x).unwrap();
    let doc = Document::default();
    made::block(&frame, size.map(Length::from_mm), &doc)
        .unwrap()
        .body
}

fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let near = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=480)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 480.0)
            .map(|t| (curve.point(t) - p).length())
            .fold(f64::INFINITY, f64::min)
    };
    let (d, e) = (b.edges().map(|e| (near(&e), e.id())))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 0.1, "no edge at {p:?}: {d}");
    e
}

fn run(
    b: &Brep,
    of: &[([f64; 3], f64)],
    kind: Kind,
    ends: SurfaceExtension,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = (of.iter())
        .map(|&(p, r)| BlendAsk {
            edges: vec![edge_at(b, p)],
            size: match kind {
                Kind::Round => Size::Radius(Length::from_mm(r)),
                Kind::Chamfer => Size::Chamfer(Chamfer::Equal(Length::from_mm(r))),
            },
            section: match kind {
                Kind::Round => Section::Circle,
                Kind::Chamfer => Section::Chord,
            },
        })
        .collect();
    let opts = BlendOptions {
        surface_extension: ends,
        ..BlendOptions::default()
    };
    let (doc, stop) = (Document::default(), Stop::new());
    let (settings, mut scratch) = (Settings::new().with_proofs(proofs), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &opts, &mut cx).map(|x| x.done.body)
}

/// The step, 20 wide, its wall's upright edge at `x = 0` rounded `u`, and the one at `x = -20`
/// too where `two`.
fn step(u: f64, two: bool) -> Brep {
    let doc = Document::default();
    let floor = boxed([-20.0, -20.0, -10.0], [20.0, 40.0, 10.0]);
    let wall = boxed([-20.0, 0.0, 0.0], [20.0, 20.0, 10.0]);
    let body = boolean(
        &floor,
        &wall,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let mut of = vec![([0.0, 0.0, 5.0], u)];
    if two {
        of.push(([-20.0, 0.0, 5.0], u));
    }
    run(
        &body,
        &of,
        Kind::Round,
        SurfaceExtension::Tangent,
        Proofs::Prove,
    )
    .unwrap()
}

fn vol(b: &Brep) -> f64 {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let to = RelAccuracy::new(1e-10).unwrap();
    volume(b, to, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// The step's volume with its side blended `side` and its foot `foot`, `n` uprights and sides.
///
/// The side's blend takes its section along the 20 in front of the wall, and behind it what lies
/// under the floor between the edge and the upright's round: at `x` from the edge the blend is
/// `h(x)` deep and the floor `w(x) = u - sqrt(u² - (u - x)²)` long. The foot's fills its section
/// over the wall's flat part, `20 - n u`.
fn truth(kind: Kind, u: f64, side: f64, foot: f64, n: f64) -> f64 {
    const N: u32 = 200_000;
    let corner = 1.0 - PI / 4.0;
    let (area, depth): (f64, fn(f64, f64) -> f64) = match kind {
        Kind::Round => (corner, |r, x| r - (r * r - (r - x) * (r - x)).sqrt()),
        Kind::Chamfer => (0.5, |r, x| r - x),
    };
    let to = side.min(u);
    // both depths fall as a root from the edge: with x = to s², the midpoint rule closes
    let behind: f64 = (0..N)
        .map(|i| {
            let s = (f64::from(i) + 0.5) / f64::from(N);
            let x = to * s * s;
            let w = u - (u * u - (u - x) * (u - x)).sqrt();
            depth(side, x) * w * 2.0 * to * s / f64::from(N)
        })
        .sum();
    12000.0 - n * corner * u * u * 10.0 - n * (area * side * side * 20.0 + behind)
        + area * foot * foot * (20.0 - n * u)
}

/// `out` is a clean solid of `truth`'s volume with `faces` faces.
fn is(case: &str, out: &Brep, truth: f64, faces: usize) {
    let v = vol(out);
    assert!((v - truth).abs() < 1e-6, "{case}: {v}, not {truth}");
    assert_eq!(out.faces().count(), faces, "{case}");
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(out, &mut plain.cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{case}");
    scx_check::contract(out, &mut plain.cx(&doc), Contacts::Refused)
        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
}

#[test]
fn a_mouth_blended_by_the_uprights_own_radius_builds() {
    // at 2 by hand: 10 of the upright and 20 of the side less 18 of the foot, each of section
    // 4 (1 - pi/4), and behind the wall 40/3 - 4 pi
    let by_hand = 12000.0 - 48.0 * (1.0 - PI / 4.0) - (40.0 / 3.0 - 4.0 * PI);
    assert!((truth(Kind::Round, 2.0, 2.0, 2.0, 1.0) - by_hand).abs() < 1e-7);
    for u in [1.0, 2.0, 3.0] {
        let b = step(u, false);
        for kind in [Kind::Round, Kind::Chamfer] {
            let v = truth(kind, u, u, u, 1.0);
            for proofs in BOTH_MODES {
                for of in [[(SIDE, u), (FOOT, u)], [(FOOT, u), (SIDE, u)]] {
                    let case = format!("{kind:?} {u} {proofs:?} {of:?}");
                    let out = run(&b, &of, kind, SurfaceExtension::Tangent, proofs);
                    is(&case, &out.unwrap_or_else(|e| panic!("{case}: {e}")), v, 12);
                }
            }
        }
    }
}

#[test]
fn the_sizes_about_it_join_up() {
    let b = step(2.0, false);
    for r in [1.99, 1.999, 2.0 - 1e-6, 2.0, 2.0 + 1e-6, 2.0 + 9e-6] {
        for kind in [Kind::Round, Kind::Chamfer] {
            let case = format!("{kind:?} {r}");
            let out = run(
                &b,
                &[(SIDE, r), (FOOT, r)],
                kind,
                SurfaceExtension::Tangent,
                Proofs::Prove,
            )
            .unwrap_or_else(|e| panic!("{case}: {e}"));
            is(&case, &out, truth(kind, 2.0, r, r, 1.0), 12);
        }
    }
    // from the resolution on the bands overlap, and the size named builds
    for r in [2.0 + 1e-5, 2.0 + 2e-5, 2.001, 2.1] {
        let ask = |r| {
            let of = [(SIDE, r), (FOOT, r)];
            run(
                &b,
                &of,
                Kind::Round,
                SurfaceExtension::Tangent,
                Proofs::Prove,
            )
        };
        let Err(InsertError::TooLarge { fits, .. }) = ask(r) else {
            panic!("{r}");
        };
        assert!(fits <= 2.0 + 1e-5 && fits > 2.0 - 1e-3, "{r}: {fits}");
        is(
            "the size named",
            &ask(fits).unwrap(),
            truth(Kind::Round, 2.0, fits, fits, 1.0),
            12,
        );
    }
    for r in [2.0 + 1e-5, 2.0 + 2e-5, 2.001] {
        let of = [(SIDE, r), (FOOT, r)];
        let ends = SurfaceExtension::Tangent;
        let got = run(&b, &of, Kind::Chamfer, ends, Proofs::Prove);
        let refused = matches!(
            got,
            Err(InsertError::BandsCross { .. } | InsertError::TooLarge { .. })
        );
        assert!(refused, "{r}: {got:?}");
    }
}

#[test]
fn unlike_sizes_both_end_styles_and_three_edges_build() {
    let b = step(2.0, false);
    for foot in [1.0, 2.0, 3.0] {
        for ends in [SurfaceExtension::Tangent, SurfaceExtension::Follow] {
            let case = format!("foot {foot} {ends:?}");
            let out = run(
                &b,
                &[(SIDE, 2.0), (FOOT, foot)],
                Kind::Round,
                ends,
                Proofs::Prove,
            )
            .unwrap_or_else(|e| panic!("{case}: {e}"));
            is(&case, &out, truth(Kind::Round, 2.0, 2.0, foot, 1.0), 12);
        }
    }
    // the foot's rail ends on a side's at both its ends
    let b = step(2.0, true);
    for kind in [Kind::Round, Kind::Chamfer] {
        let of = [(SIDE, 2.0), (FOOT, 2.0), (FAR_SIDE, 2.0)];
        let out = run(&b, &of, kind, SurfaceExtension::Tangent, Proofs::Prove)
            .unwrap_or_else(|e| panic!("three {kind:?}: {e}"));
        is("three", &out, truth(kind, 2.0, 2.0, 2.0, 2.0), 15);
    }
}

#[test]
fn a_spline_copy_of_the_uprights_round_builds_the_same() {
    let b = step(2.0, false);
    let round = (b.faces())
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let b = crate::plan::as_nurbs(&b, round);
    for kind in [Kind::Round, Kind::Chamfer] {
        for proofs in BOTH_MODES {
            let of = [(SIDE, 2.0), (FOOT, 2.0)];
            let case = format!("{kind:?} {proofs:?}");
            let out = run(&b, &of, kind, SurfaceExtension::Tangent, proofs)
                .unwrap_or_else(|e| panic!("{case}: {e}"));
            is(&case, &out, truth(kind, 2.0, 2.0, 2.0, 1.0), 12);
        }
    }
}
