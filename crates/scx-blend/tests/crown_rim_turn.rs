// Written for solidcorex. Apache-2.0.
//! A crown rim that is nearly closed (row `PF2341`): a disc of radius `R` cut by a chord, its
//! arc `360 - gap` degrees, extruded to `H`, with the arc's top edge rounded at `a` and the
//! upright at one end of the chord rounded at `c`. The top round's far end is the chord's other
//! end, only `2 R sin(gap / 2)` away, so where the rounds turn at the near end its side rail's
//! nearer end can be the far one (the `blend-vertex-ends-1` audit, docs/research/88).
//!
//! Whether a pair builds is the pin's answer (`solidcore_ops::blend::blend` on the same part at
//! pin ba1011fe0d with all its fixes, either order): it refuses every pair at a gap of 10 to 30
//! degrees (`TrimLeaks`, `CornerEdgesNotComputed`, or `CalcFilletIntSideFace` failing), the
//! larger radii up to 60, and builds the rest; scx refuses and builds the same pairs, refusing
//! `CornerSolve` `Apart` at the corner, and its bodies' volumes are the pin's.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, CornerError, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 10.0;
const H: f64 = 10.0;

/// The part: the arc from `gap / 2` to `-gap / 2` degrees about the z axis, closed by the chord
/// `x = R cos(gap / 2)`, and its top edge and the upright at `(R cos, R sin)`.
fn part(gap_deg: f64) -> (Brep, [EdgeId; 2]) {
    let doc = Document::default();
    let h = (0.5 * gap_deg).to_radians();
    let (c, s) = (fmath::cos(h), fmath::sin(h));
    let p = Point2::new;
    let (a, b) = (p(R * c, R * s), p(R * c, -R * s));
    let segs = vec![
        Segment::arc(p(0.0, 0.0), a, b, Sense::Forward),
        Segment::line(b, a),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(H));
    let body = made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body;
    let top = edge_at(&body, Point3::new(-R, 0.0, H));
    let up = edge_at(&body, Point3::new(R * c, R * s, 0.5 * H));
    (body, [top, up])
}

/// The edge through `p`.
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=64).any(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                (curve.point(t) - p).length() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// Rounds the top edge at `a` and the upright at `c` (`swap`: asked the other way round); a
/// built body passes the Full check as one solid.
fn blended(gap_deg: f64, a: f64, c: f64, swap: bool) -> Result<Brep, InsertError> {
    let (part, [top, up]) = part(gap_deg);
    let mut asks = [(top, a), (up, c)];
    if swap {
        asks.reverse();
    }
    rounded(&part, &asks)
}

/// Rounds each edge of `asks` at its radius; a built body passes the Full check as one solid.
fn rounded(part: &Brep, asks: &[(EdgeId, f64)]) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|&(e, r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        })
        .collect();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = blend_with(part, &asks, &BlendOptions::default(), &mut cx)?
        .done
        .body;
    let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
    Ok(body)
}

fn mass(b: &Brep) -> f64 {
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

/// The refusal at the corner, the turn's rails apart.
fn refused_apart(gap_deg: f64, a: f64, c: f64, swap: bool) {
    let got = blended(gap_deg, a, c, swap);
    assert!(
        matches!(
            got,
            Err(InsertError::CornerSolve {
                cause: CornerError::Apart { .. },
                ..
            })
        ),
        "gap {gap_deg} top {a} upright {c} swap {swap}: {got:?}"
    );
}

/// The 350 degree rim (chord 1.743) refuses at the radii of the audit's probe, either order,
/// as the pin does.
#[test]
fn a_nearly_closed_rim_refuses_its_turn_as_the_pin_does() {
    for (a, c) in [(1.6, 0.5), (1.6, 1.0), (1.0, 0.5)] {
        refused_apart(10.0, a, c, false);
    }
    refused_apart(10.0, 1.6, 0.5, true);
}

/// Where the pin builds, scx's body has the pin's volume.
fn built_as_the_pin(gap_deg: f64, a: f64, c: f64, pin: f64) {
    for swap in [false, true] {
        let body = blended(gap_deg, a, c, swap).unwrap();
        let v = mass(&body);
        assert!(
            (v - pin).abs() < 1e-9 * pin,
            "gap {gap_deg} top {a} upright {c} swap {swap}: volume {v}, pin {pin}"
        );
    }
}

/// Opening the rim, the pin builds the smaller radii first and the larger ones later, and scx
/// builds and refuses the same pairs, with the pin's volume.
#[test]
fn an_opener_rim_builds_where_the_pin_builds() {
    refused_apart(40.0, 1.0, 0.5, false);
    refused_apart(60.0, 1.6, 0.5, false);
    for (gap, a, c, pin) in [
        (60.0, 1.0, 0.5, 3_039.827_820_172_494),
        (70.0, 1.6, 0.5, 2_973.128_223_738_340),
    ] {
        built_as_the_pin(gap, a, c, pin);
    }
}

/// At a 40 degree gap the pin builds the equal radii 0.5 and 0.5 (and refuses 1.0 and 0.5,
/// above); scx builds it with the pin's volume, Full-check clean. The cylinder's axis is on
/// the torus's spine, so the two are tangent where the mitre ends on the outer wall; the
/// check decides that corner by the mitre's band over the least ball about it, on the
/// centred slope (row `PF2343`; before, `FacesCross` `AtAllowance` there, depth up to 2.2e-4
/// against 1e-5).
#[test]
fn equal_radii_at_a_forty_degree_gap_build_clean() {
    built_as_the_pin(40.0, 0.5, 0.5, 3_110.917_091_457_185);
}

/// The top round alone (row `PF2344`). The arc runs into the chord's top edge turning by half
/// the gap, so up to a 20 degree gap within the pin's fillet tangency of 10 degrees: the round
/// ends at the smooth vertex (`EndKind::AtSmooth`, the pin's `end_at_smooth_vertex`), cut
/// square to its edge there and capped, so it takes the corner over the arc's angles only:
/// `(2 pi - gap)` times the first moment of the corner's section about the axis,
/// `a (2 R a - a^2) / 2 - (R - a) pi a^2 / 4 - a^3 / 3`. The pin refuses these (a step after
/// its choice of the smooth end fails, `CalcFilletIntSideFace`); scx builds the closed form.
/// Past the tangency (30 degrees) the round runs out over the chord's face, which cuts it: it takes
/// `∫ (a - sqrt(a^2 - (r - R + a)^2)) r (2 pi - 2 acos(min(1, R cos 15 / r))) dr` over `R - a..R`,
/// 3.11174644, worked outside the kernel (the pin refuses it).
#[test]
fn a_rim_round_alone_ends_square_where_the_chord_runs_on_nearly_tangent() {
    let a = 0.5;
    let first = a * (2.0 * R * a - a * a) / 2.0
        - (R - a) * core::f64::consts::PI * a * a / 4.0
        - a * a * a / 3.0;
    for gap in [10.0, 16.0] {
        let h = (0.5f64 * gap).to_radians();
        let disc = core::f64::consts::PI * R * R - 0.5 * R * R * (2.0 * h - fmath::sin(2.0 * h));
        let truth = disc * H - (core::f64::consts::TAU - 2.0 * h) * first;
        let (part, [top, _]) = part(gap);
        let body = rounded(&part, &[(top, a)]).unwrap();
        assert_eq!(body.faces().count(), 7, "gap {gap}");
        let v = mass(&body);
        assert!(
            (v - truth).abs() < 1e-9 * truth,
            "gap {gap}: volume {v}, closed form {truth}"
        );
    }
    // past it: the round of the whole rim, less where the chord's face has cut the disc off
    let (part, [top, _]) = part(30.0);
    let body = rounded(&part, &[(top, a)]).unwrap();
    let took = mass(&part) - mass(&body);
    assert!((took - 3.111_746_44).abs() < 1e-7, "gap 30: took {took}");
}
