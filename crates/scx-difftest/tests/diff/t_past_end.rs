// Written for solidcorex. Apache-2.0.
//! The pin's past-an-end refusal (#14846, `fillet_exact::ball_past_an_end`) on its own body:
//! SolidCraft's fuzz `atomic_commands` seed 2, `b27`, as the pin's `tangent_rollover` tests
//! read it. Edge 28 there is the crease of an R3 convex round (the cylinder about the line
//! x = 3, z = 4.5 along y, between the planes x = 0 and z = 7.5, which it meets tangentially
//! along x = 0, z = 4.5 and x = 3, z = 7.5) with a spherical pocket (radius 10 about
//! (2.5, 50, 0)).

use std::io::Read as _;

use serde_json::Value as Json;

use super::pin_record::tree;
use scx_blend::{BlendAsk, InsertError, PlanError, Size, TraceError, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::Stop;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

fn b27() -> Brep {
    let doc = Document::default();
    let gz =
        std::fs::File::open(super::pin_cases::ops_data().join("atomic_seed2_b27.bodies.json.gz"))
            .unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let r = scx_import_sc::record::Brep::from_value(&tree(&all["b27"]).unwrap()).unwrap();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut cx)
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=64)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 64.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

fn round(body: &Brep, e: EdgeId, r: f64) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx).map(|d| d.done.body)
}

/// Edge 28 of `b27`.
fn edge_28(body: &Brep) -> EdgeId {
    edge_at(body, [0.879, 42.683, 6.621])
}

/// The fit margin: a thousand of edge 28's tolerance, 1e-5.
const B27_FIT_MARGIN: f64 = 1000.0 * 1e-5;

/// In closed form, the radius above which no ball touching both of edge 28's faces lies
/// between the edge's ends (the pin's derivation). Its end V = (0, 50 - sqrt(73.5), 4.5) on
/// the plane x = 0 has tangent along (0, 4.5, sqrt(73.5)): its End's plane is
/// 4.5 (y - `V_y`) + sqrt(73.5) (z - 4.5) = 0. A ball of radius r touching the round along
/// its far tangent edge (x = 3, z = 7.5) has its centre at (3, y, 7.5 - r), and touching the
/// pocket from outside (y - 50)^2 = 43.5 + 35 r. That centre lies in V's plane where
/// 98 r^2 - 2415 r + 4338 = 0, whose smaller root is (2415 - sqrt(4131729)) / 196 = 1.950686...
fn b27_edge_28_cutoff() -> f64 {
    (2415.0 - 4_131_729.0_f64.sqrt()) / 196.0
}

/// The trace's refusal of edge 28 rounded `r`, or `None` where it is not one.
fn refusal(body: &Brep, r: f64) -> Option<TraceError> {
    match round(body, edge_28(body), r) {
        Err(InsertError::Plan(PlanError::Trace { cause, .. })) => Some(cause),
        _ => None,
    }
}

/// Edge 28 of `b27` rounded at or above the cutoff (and up to r 3, where the round's offset
/// collapses onto its axis) is refused: every ball on its faces lies past its end on x = 0,
/// so the round has no section between its ends. Each refusal names the closed-form cutoff
/// less the fit margin; at r 3 the collapsed offset's refusal names it too, as the size below
/// the face's radius that first has a section (the pin's test of the same name).
#[test]
fn a_round_whose_every_ball_lies_past_an_end_names_the_radius_that_has_a_section() {
    let b = b27();
    let want = b27_edge_28_cutoff() - B27_FIT_MARGIN;
    match refusal(&b, 3.0) {
        Some(TraceError::OffsetCollapses { fits, .. }) => {
            assert!((fits - want).abs() <= 1e-9, "r 3: {fits} against {want}");
        }
        other => panic!("r 3: {other:?}"),
    }
    for r in [2.99, 2.5, 2.0, 1.97] {
        match refusal(&b, r) {
            Some(TraceError::RollsPastEnd {
                fits: Some(fits),
                at,
                ..
            }) => {
                assert!((fits - want).abs() <= 1e-9, "r {r}: {fits} against {want}");
                assert!(at.x.abs() <= 1e-9, "r {r}: the end on x = 0, not {at:?}");
            }
            other => panic!("r {r}: {other:?}"),
        }
    }
}

/// The premise of those refusals, sampled across the whole of the R3 round: below r 3 and at
/// or above the cutoff, the ball touching the round at angle t about its axis (t from 90
/// degrees, its tangent edge z = 7.5, to 180, its tangent edge x = 0) and the pocket from
/// outside has its centre past the End's plane at V, at 4001 angles each. Below the cutoff
/// the ball on the tangent edge z = 7.5 is on the span's side (the pin's test).
#[test]
fn every_ball_on_the_r3_round_lies_past_the_end_at_or_above_the_cutoff() {
    use core::f64::consts::PI;
    let rc = b27_edge_28_cutoff();
    let vy = 50.0 - 73.5_f64.sqrt();
    // the End's plane through V, its normal along the edge into the span
    let past = |c: [f64; 3]| -(4.5 * (c[1] - vy) + 73.5_f64.sqrt() * (c[2] - 4.5));
    let centre = |r: f64, t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        let (x, z) = (3.0 + (3.0 - r) * c, 4.5 + (3.0 - r) * s);
        let y = 50.0 - ((10.0 + r) * (10.0 + r) - (x - 2.5) * (x - 2.5) - z * z).sqrt();
        [x, y, z]
    };
    for r in [rc, 1.97, 2.0, 2.5, 2.99] {
        for i in 0..=4000 {
            let t = PI / 2.0 + PI / 2.0 * f64::from(i) / 4000.0;
            let d = past(centre(r, t));
            assert!(d >= -1e-12, "r {r}, t {t}: {d} on the span's side");
        }
    }
    assert!(past(centre(rc - B27_FIT_MARGIN, PI / 2.0)) < 0.0);
}

/// Edge 28 of `b27` rounded at each `(r, volume)`: built, a valid solid (the full check
/// finds nothing wrong), smaller than the input, and of the volume the pin builds within
/// `1e-3` (the pin's `blend_ordered` of edge 28 alone, measured on the pin at 1e-9 relative
/// accuracy: its tests assert only valid and smaller, and the rails on their faces).
#[expect(
    clippy::panic,
    reason = "a test helper: a refusal fails the test, naming the radius"
)]
fn builds_as_the_pin(sizes: &[(f64, f64)]) {
    let b = b27();
    let before = volume(&b);
    for &(r, pin) in sizes {
        let made = round(&b, edge_28(&b), r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let report = scx_check::check(&made, &mut cx, scx_check::Scope::Full)
            .unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        assert!(report.list.is_empty(), "r {r}: {:?}", report.list);
        let after = volume(&made);
        assert!(after > 0.0 && after < before, "r {r}: {after} of {before}");
        assert!((after - pin).abs() <= 1e-3, "r {r}: {after}, the pin {pin}");
    }
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Row `PF1087`: the size the past-an-end refusal names, and 1.94, build (the pin's test of
/// the same name). Below the cutoff the middle plane of the edge holds no ball, so the run
/// starts on the centre curve; its rail on the R3 round crosses the End's plane at x = 0 some
/// 60 degrees round the round, on the trace's extension back past the end, where the End's
/// cap cuts it, and the ball rolls over the round's far tangent edge (x = 3, z = 7.5) onto
/// the plane z = 7.5 part way along, which carries the round on to the other end (the pin's
/// `ProcessRollOver`, the run split at the crossing).
#[test]
fn the_size_the_past_an_end_refusal_names_builds() {
    builds_as_the_pin(&[
        (b27_edge_28_cutoff() - B27_FIT_MARGIN, 5568.8798),
        (1.94, 5568.8840),
    ]);
}

/// A radius part of whose round lies between the edge's ends is not refused as rolling past
/// an end, and builds (1.9 and 1.7, the pin's test of the same name).
#[test]
fn a_round_partly_between_the_ends_is_not_refused_past_an_end() {
    builds_as_the_pin(&[(1.9, 5569.1279), (1.7, 5570.3406)]);
}

/// At 1.5 and 1.6 the middle station's foot on the R3 round lies past its tangent edge
/// z = 7.5 (the ball there rests on the plane), while the section in the edge's plane at the
/// end on x = 0 has both feet on their faces: the run starts there on the centre curve, as
/// the pin traces it from its first section (`c3_trace_start`), and the End's cap is built
/// (the pin's `a_round_whose_rail_end_is_off_its_face_by_the_rails_tolerance_builds_its_end_cap`;
/// its volumes fall as the radius grows).
#[test]
fn a_round_whose_rail_end_is_off_its_face_by_the_rails_tolerance_builds_its_end_cap() {
    builds_as_the_pin(&[(1.5, 5571.5301), (1.6, 5570.9393), (1.7, 5570.3406)]);
}

/// In the sliver between 1.945 and the cutoff the End's cap is built too (the pin's test of
/// the same name).
#[test]
fn a_round_in_the_sliver_below_the_cutoff_builds_its_end_cap() {
    builds_as_the_pin(&[
        (1.945, 5568.8535),
        (1.948, 5568.8351),
        (1.95, 5568.8230),
        (1.9505, 5568.8199),
    ]);
}

/// Row `PF1724`: at r 1.0 the middle has a section, and the run goes on past both ends with
/// the R3 round's rail already off its face. Past the end on x = 0 the edge's own planes turn
/// tangent to the centre's path (the edge's curvature times the centre's distance passes 1
/// on the run-on), so the run is the centre curve's from the start, as the pin traces it on
/// the supports' offsets; the round builds at the pin's volume (the pin's `blend_ordered` of
/// edge 28 alone, 5574.282822720). Main's edge march stalled there and refused `Stalled`.
#[test]
fn a_round_whose_planes_turn_tangent_past_an_end_runs_on_the_centre_curve() {
    builds_as_the_pin(&[(1.0, 5574.2828)]);
}

/// The distance from `p` to the centres of the balls that roll edge 28's round at r 1.0, in
/// closed form: on the R3 round (centres 2 from its axis x = 3, z = 4.5, from its tangent
/// edge z = 7.5 on round past x = 0) and, where the ball rolls over that edge, on the plane
/// z = 7.5 (centres on z = 6.5, x >= 3), each 11 from the pocket's centre (2.5, 50, 0), on
/// its y < 50 side. Each curve is sampled, then its nearest sample refined by golden-section.
fn from_centres(p: Point3) -> f64 {
    use core::f64::consts::PI;
    let on_round = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        let (x, z) = (3.0 + 2.0 * c, 4.5 + 2.0 * s);
        let y = 50.0 - (121.0 - (x - 2.5) * (x - 2.5) - z * z).sqrt();
        Point3::new(x, y, z)
    };
    // the plane's centres: (x - 2.5)^2 + (y - 50)^2 = 121 - 6.5^2, from x = 3 on
    let ring = (121.0_f64 - 6.5 * 6.5).sqrt();
    let on_plane = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        Point3::new(2.5 + ring * c, 50.0 + ring * s, 6.5)
    };
    let plane_from = scx_num::fmath::atan2(-(ring * ring - 0.25).sqrt(), 0.5);
    let nearest = |at: &dyn Fn(f64) -> Point3, lo: f64, hi: f64| {
        let d = |t: f64| (at(t) - p).length();
        let n = 2000;
        let step = (hi - lo) / f64::from(n);
        let i = (0..=n)
            .min_by(|&a, &b| d(lo + step * f64::from(a)).total_cmp(&d(lo + step * f64::from(b))))
            .unwrap_or(0);
        let (mut a, mut b) = (
            (lo + step * (f64::from(i) - 1.0)).max(lo),
            (lo + step * (f64::from(i) + 1.0)).min(hi),
        );
        let g = (5.0_f64.sqrt() - 1.0) / 2.0;
        for _ in 0..100 {
            let (c1, c2) = (b - g * (b - a), a + g * (b - a));
            if d(c1) < d(c2) {
                b = c2;
            } else {
                a = c1;
            }
        }
        d(0.5 * (a + b))
    };
    nearest(&on_round, PI / 2.0, 1.25 * PI).min(nearest(&on_plane, plane_from, 0.0))
}

/// Row `PF1816`: edge 28 of `b27` rounded r 1.0 lies on the true rolling-ball surface and
/// holds the true volume. Every point of scx's round (its faces meshed at 0.01) is 1 from
/// the balls' closed-form centres within the face's recorded accuracy. The true volume is
/// the pin's body (5574.282822720, `blend_ordered` of edge 28 alone, its volume at 1e-12)
/// with its rounds moved onto the true surface: the integral over each of the pin's round
/// faces of its distance off the true surface (its rational spline round, -1.73622e-5 over
/// 7.5125 mm^2, up to 3.70e-5 inside; its rolled-over round, +5.3e-9), 5574.282840088. scx
/// holds that within the volume band of its round (the faces' accuracy times their area,
/// 6.5e-6; measured, its round is within 7e-8 of the true surface and its rolled-over piece
/// within 1e-11); the pin's own volume lies outside it (`bug:round-fit-inside-rolling-ball`).
#[test]
fn the_r1_round_lies_on_the_rolling_balls_and_holds_the_true_volume() {
    const TRUE_VOLUME: f64 = 5574.282840088;
    const PIN_VOLUME: f64 = 5574.282822720;
    let b = b27();
    let made = round(&b, edge_28(&b), 1.0).unwrap();
    let rounds: Vec<_> = made
        .faces()
        .filter(|f| match f.surface() {
            scx_surface::Surface::Procedural(p) => {
                matches!(p.definition(), scx_surface::Definition::Blend(_))
            }
            _ => false,
        })
        .collect();
    assert!(!rounds.is_empty(), "no round face");
    let mut band = 0.0;
    for f in &rounds {
        // the round's own fit bound, on its uses (research 98 (a1e): `Face::accuracy` skips
        // a use bound its edge's record already holds)
        let acc = f
            .uses()
            .filter_map(|u| u.bound().map(|r| r.acc.length().mm()))
            .reduce(f64::max)
            .unwrap_or_else(|| made.resolution().zone().mm());
        let area = scx_mass::face_area(
            *f,
            scx_mass::RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut scx_num::budget::Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        band += acc * area;
        let spec = scx_tess::TessSpec::new(Length::from_mm(0.01), made.resolution()).unwrap();
        let mesh = scx_tess::tessellate_faces(
            &made,
            &spec,
            &[f.id()],
            &mut scx_num::budget::Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        // the positions the face's triangles use (the mesh keeps every vertex of the body)
        let mut used: Vec<u32> = mesh.triangles.iter().flatten().copied().collect();
        used.sort_unstable();
        used.dedup();
        let worst = used
            .iter()
            .map(|&i| (from_centres(mesh.positions[i as usize]) - 1.0).abs())
            .fold(0.0, f64::max);
        assert!(
            worst <= acc,
            "face {:?}: {worst} off, accuracy {acc}",
            f.id()
        );
    }
    let after = volume(&made);
    assert!(
        (after - TRUE_VOLUME).abs() <= band,
        "{after} against {TRUE_VOLUME} within {band}"
    );
    assert!((PIN_VOLUME - TRUE_VOLUME).abs() > band);
}
