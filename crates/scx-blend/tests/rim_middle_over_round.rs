// Written for solidcorex. Apache-2.0.
//! A hole's rim that stays on a block's flat top, blended wide enough that the blend's rail
//! runs over the tangent line of a round beside it and back (row `PF8638`,
//! `hole_rim_over_round`): the rim is one closed edge, and where it comes nearest the round its
//! blend's rail is off the top. The block `[0, 50] x [0, 50] x [0, 10]` with its top edge at
//! `x = 0` rounded `big`, the hole r 5 about `(hx, 25)`, `big < hx - 5 < big + size`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

/// The one edge every sample of which `on` holds for.
fn edge(body: &Brep, on: impl Fn(Point3) -> bool) -> EdgeId {
    let mut found = body.edges().filter(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=4).all(|k| {
            let width = interval.max() - interval.min();
            on(curve.point(interval.min() + width * f64::from(k) / 4.0))
        }),
        EdgeShape::Collapsed => false,
    });
    let e = found.next().unwrap().id();
    assert!(found.next().is_none());
    e
}

fn blended(
    body: &Brep,
    edge: EdgeId,
    size: Size,
    section: Section,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![edge],
        size,
        section,
    }];
    let out = blend(body, &asks, &mut cx)?.done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    Ok(out)
}

/// The block with its round `big` and the hole about `(hx, 25)`, and the hole's top rim.
fn holed(big: f64, hx: f64) -> (Brep, EdgeId) {
    holed_from(big, hx, 5.0, 0.0)
}

/// [`holed`], the hole's radius `r` and its seam (its rim's own vertex) turned `seam` degrees from `+x`.
fn holed_from(big: f64, hx: f64, r: f64, seam: f64) -> (Brep, EdgeId) {
    let holed = drilled(big, hx, r, seam);
    let rim = edge(&holed, |q| {
        (fmath::hypot(q.x - hx, q.y - 25.0) - r).abs() < 1e-7 && (q.z - 10.0).abs() < 1e-9
    });
    (holed, rim)
}

/// [`holed_from`]'s block, whatever its rim is made of.
fn drilled(big: f64, hx: f64, r: f64, seam: f64) -> Brep {
    let doc = Document::default();
    let sizes = [mm(50.0), mm(50.0), mm(10.0)];
    let b = block(&up(Point3::ORIGIN), sizes, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let top = edge(&b, |q| q.x.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    let radius = Size::Radius(mm(big));
    let rounded = blended(&b, top, radius, Section::Circle, Proofs::Prove).unwrap();
    let (sin, cos) = fmath::sin_cos(seam.to_radians());
    let hole = cylinder(
        &Frame::new(
            Point3::new(hx, 25.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(cos, sin, 0.0),
        )
        .unwrap(),
        mm(r),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cx = &mut PlainCx::new();
    boolean(&rounded, &hole, BooleanOp::Subtract, &mut cx.cx(&doc))
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    volume(b, accuracy, &mut s, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// What each blend leaves, integrated without a kernel, in the planes through the hole's axis:
/// the round's ball, `size` from the wall, touching the top's flat or the round `big`
/// (sections of the band it takes, over the angle about the axis); the chamfer's foot `size`
/// along the flat and on along the round (ruling D59), and `size` down the wall.
#[test]
fn a_rims_blend_runs_over_a_rounds_tangent_line_and_back() {
    for (big, hx, size, round, chamfer) in [
        (4.5, 10.0, 1.0, 23_990.198_225, 23_980.539_333),
        (4.25, 10.0, 1.0, 24_013.731_053, 24_004.029_043),
        (4.8, 10.0, 1.0, 23_960.127_625, 23_950.575_573),
        (8.0, 14.0, 2.0, 23_497.992_660, 23_456.518_173),
    ] {
        let (body, rim) = holed(big, hx);
        for (what, ask, section, truth) in [
            ("round", Size::Radius(mm(size)), Section::Circle, round),
            (
                "chamfer",
                Size::Chamfer(Chamfer::Equal(mm(size))),
                Section::Chord,
                chamfer,
            ),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let at = format!("{what} {size} beside {big}, {proofs:?}");
                let out = blended(&body, rim, ask.clone(), section, proofs)
                    .unwrap_or_else(|e| panic!("{at}: {e:?}"));
                let got = vol(&out);
                assert!((got - truth).abs() < 1e-3, "{at}: {got}, not {truth}");
            }
        }
    }
}

/// Two more holes in the top, one of them past the first from the round: they stay in the top, which
/// the blend's rail leaves and comes back to. Each takes its own cylinder and nothing else.
#[test]
fn a_rims_blend_over_a_round_beside_other_holes() {
    let (mut body, _) = holed(4.5, 10.0);
    let mut less = 0.0;
    for (x, y, r) in [(30.0, 25.0, 3.0), (40.0, 8.0, 2.0)] {
        let doc = Document::default();
        let hole = up(Point3::new(x, y, -1.0));
        let hole = cylinder(&hole, mm(r), mm(12.0), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let cx = &mut PlainCx::new();
        body = boolean(&body, &hole, BooleanOp::Subtract, &mut cx.cx(&doc))
            .unwrap()
            .body;
        less += core::f64::consts::PI * r * r * 10.0;
    }
    let rim = edge(&body, |q| {
        (fmath::hypot(q.x - 10.0, q.y - 25.0) - 5.0).abs() < 1e-7 && (q.z - 10.0).abs() < 1e-9
    });
    let size = Size::Radius(mm(1.0));
    let out = blended(&body, rim, size, Section::Circle, Proofs::Prove).unwrap();
    let (got, truth) = (vol(&out), 23_990.198_225 - less);
    assert!((got - truth).abs() < 1e-3, "{got}, not {truth}");
}

/// The hole r 2, its blend 1.1: the rail, 3.1 from the hole's axis, is off the top over more
/// than a quarter turn (the tangent line 2.1 from the axis: 94.7 degrees). With the rim's own
/// vertex turned 45 degrees either way its middle and one quarter are off and the other quarter
/// is on: the run starts at the quarter on the top, the first or the second, and the blend is
/// the one with the vertex away from the round (integrated as above).
#[test]
fn a_rims_blend_starts_at_the_quarter_on_its_face() {
    for (size, section, truth) in [
        (Size::Radius(mm(1.1)), Section::Circle, 24_183.817_023),
        (
            Size::Chamfer(Chamfer::Equal(mm(1.1))),
            Section::Chord,
            24_178.581_419,
        ),
    ] {
        for seam in [0.0, 45.0, -45.0] {
            let (body, rim) = holed_from(8.0, 10.1, 2.0, seam);
            let out = blended(&body, rim, size.clone(), section, Proofs::Sample)
                .unwrap_or_else(|e| panic!("{section:?}, seam at {seam}: {e:?}"));
            let got = vol(&out);
            assert!(
                (got - truth).abs() < 1e-3,
                "seam at {seam}: {got}, not {truth}"
            );
        }
    }
}

/// Row `PF14226`: the hole stands with its axis on the round's tangent line, half its rim on the flat
/// top and half on the round, and the whole rim is chamfered by as much as its wall is high. On the top
/// the chamfer's foot on the wall runs along the wall's lower edge, and its run past each end is held at the
/// farthest place the arc lets it come to, short of where it is asked on to. It was traced again
/// twelve times to such a place, for 14.5 million units in all against 5.1 without.
///
/// The volume has no step at this size: it is the mean of the two beside it, but for the square of
/// their distance from it, 1e-6, times how fast the chamfer's area grows.
#[test]
fn a_chamfer_as_large_as_its_wall_is_high_is_not_traced_again_to_the_same_end() {
    let body = drilled(10.0, 10.0, 5.0, 0.0);
    // the hole's edges but its seam and its foot on the bottom
    let rim: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at =
                    |k: f64| curve.point(interval.min() + (interval.max() - interval.min()) * k);
                let upright = fmath::hypot(at(0.0).x - at(0.3).x, at(0.0).y - at(0.3).y) < 0.1;
                let on_hole = [0.0, 0.3, 0.7, 1.0].iter().all(|&k| {
                    let q = at(k);
                    (fmath::hypot(q.x - 10.0, q.y - 25.0) - 5.0).abs() < 1e-6 && q.z > 0.5
                });
                on_hole && !upright
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let chamfered = |d: f64| {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(Proofs::Prove);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let asks = [BlendAsk {
            edges: rim.clone(),
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        }];
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = blend(&body, &asks, &mut cx)
            .unwrap_or_else(|e| panic!("{d}: {e:?}"))
            .done
            .body;
        (vol(&out), scratch.charged())
    };
    let (below, _) = chamfered(9.999);
    let (at, work) = chamfered(10.0);
    let (above, _) = chamfered(10.001);
    let mean = 0.5 * (below + above);
    assert!(above < at && at < below, "{below} {at} {above}");
    assert!((at - mean).abs() < 1e-3, "{at}, not {mean}");
    assert!(work < 6_000_000, "{work}");
}
