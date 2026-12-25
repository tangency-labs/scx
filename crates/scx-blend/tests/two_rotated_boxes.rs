// Written for solidcorex. Apache-2.0.
//! Two 20 mm cubes, the second turned about (-0.2811, 0.6786, 0.6786) through their centre,
//! joined, and the 20 edges between them rounded (rows PF5992, PF5999, Brett's
//! `two_rotated_boxes`).
//!
//! At the exact angle acos((sqrt2 - 1/2)/2) edges of one cube cross edges of the other at 10
//! points. At SolidCraft's rounded 62.7994 deg four of those crossings miss by 2.4e-6 mm, and the
//! turned cube's faces are off square to the fixed cube's by as little: a round between a top
//! face and a turned face then has a section of 90 degrees and 8e-6 of a degree. Its corner
//! fill's side, a circle's arc on the quarter grid of its frame, ran a sliver of 1.45e-7 mm past
//! the quarter joint: a span the curve check reads as an inner pole (`CurveShape:InnerPoles` on
//! four edges at u 0.9999998). The n-sided patch's circle side now takes the sliver into the
//! span beside it (`scx_make`'s `without_end_slivers`).
//!
//! **Reference.** The pin refuses every one of these rounds (a corner of a kind its blends do not
//! take), so the reference is scx's own at the exact angle, where the crossings are exact: 180
//! faces. Turning the cube by `d` (rad) about an axis through its centre moves every point of it
//! by at most `d` times its half diagonal `10 sqrt 3`; the body's area times that is the
//! continuity tolerance the volume is held to (a regression bound: the cube's move alone does not
//! prove the rounds' boundary moves no more).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, Undecided};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::crossing_fill;
use crate::sc::{area, block, edge_at, mm, union, vol};

/// The turn's axis as SolidCraft's move saved it.
const AXIS: [f64; 3] = [
    -0.281_084_637_714_820_23,
    0.678_598_344_545_847,
    0.678_598_344_545_847,
];

/// acos((sqrt2 - 1/2)/2) in degrees: the angle at which the crossings are exact.
fn exact_deg() -> f64 {
    fmath::acos((2f64.sqrt() - 0.5) / 2.0).to_degrees()
}

/// `v` turned by `deg` about [`AXIS`] (Rodrigues).
fn turn(v: Vec3, deg: f64) -> Vec3 {
    let k = Vec3::new(AXIS[0], AXIS[1], AXIS[2]);
    let k = k * (1.0 / k.length());
    let t = deg.to_radians();
    let (s, c) = (fmath::sin(t), fmath::cos(t));
    v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
}

/// The join of the fixed cube and the cube turned by `deg` about (10,10,10).
fn joined(deg: f64) -> Brep {
    let centre = Vec3::new(10.0, 10.0, 10.0);
    let corner = turn(Vec3::new(-10.0, -10.0, -10.0), deg) + centre;
    let f = Frame::new(
        Point3::new(corner.x, corner.y, corner.z),
        turn(Vec3::new(0.0, 0.0, 1.0), deg),
        turn(Vec3::new(1.0, 0.0, 0.0), deg),
    )
    .unwrap();
    let turned = crate::sc::with_cx(|cx| {
        scx_make::block(&f, [mm(20.0), mm(20.0), mm(20.0)], cx)
            .unwrap()
            .body
    });
    union(&turned, &block([0.0; 3], [20.0; 3]))
}

/// The 20 inside edges' midpoints (SolidCraft's picks at 62.7994 deg).
const INSIDE: [[f64; 3]; 20] = [
    [12.928_931, 12.928_930, 20.0],
    [12.928_932, 20.0, 15.000_002],
    [20.0, 12.928_930, 15.000_002],
    [2.928_932, 17.071_070, 20.0],
    [5.857_866, 20.0, 9.999_999],
    [0.0, 14.142_138, 10.000_001],
    [2.928_934, 17.071_068, 0.0],
    [7.071_064, 7.071_069, 20.0],
    [0.0, 7.071_070, 14.999_998],
    [7.071_064, 0.0, 14.999_998],
    [17.071_064, 2.928_930, 20.0],
    [14.142_134, 0.0, 10.0],
    [20.0, 5.857_862, 10.0],
    [17.071_068, 2.928_930, 0.0],
    [12.928_935, 20.0, 5.000_001],
    [20.0, 12.928_930, 5.000_002],
    [12.928_936, 12.928_932, 0.0],
    [0.0, 7.071_068, 4.999_999],
    [7.071_068, 0.0, 4.999_998],
    [7.071_069, 7.071_069, 0.0],
];

/// The 20 inside edges of `b` rounded `r` under `proofs`.
fn round_in(b: &Brep, r: f64, proofs: Proofs) -> Result<Brep, scx_blend::InsertError> {
    let edges: Vec<_> = INSIDE.iter().map(|p| edge_at(b, *p)).collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

/// The faces of the exact angle's rounded body (r 1), the reference.
const EXACT_FACES: usize = 180;

/// A rounded body's measures and what its Full check left open.
struct Built {
    vol: f64,
    area: f64,
    faces: usize,
    /// Face pairs whose intersection the check refused (`SsiRefused`, its only undecided kind
    /// allowed): each a pair the check did not decide.
    refused: usize,
    /// Decisions the check made by sampling, not proved (a Sample build lists them).
    sampled: usize,
}

/// The rounded body at `off` degrees from the exact angle. Its full check is a solid with no
/// defect listed; what it leaves open is counted, not asserted away: undecided face pairs whose
/// intersection was refused (`SsiRefused`, left at the exact angle too; any other undecided
/// kind is new and fails here), and decisions made by sampling (none under Prove). Such a
/// report is sound as far as it decides, not a fully decided one (that has both counts 0).
fn rounded(off: f64, r: f64, proofs: Proofs) -> Built {
    let b = joined(exact_deg() + off);
    let x = round_in(&b, r, proofs).unwrap_or_else(|e| panic!("off {off:e}: {e}"));
    let report = crate::sc::with_cx(|cx| scx_check::check(&x, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == scx_check::Class::Solid,
        "off {off:e} r {r}: {:?}",
        report.list
    );
    for u in &report.undecided {
        assert!(
            matches!(u, Undecided::SsiRefused { .. }),
            "off {off:e} r {r}: {u:?}"
        );
    }
    if proofs == Proofs::Prove {
        assert!(
            report.unchecked.is_empty(),
            "off {off:e} r {r}: unchecked {:?}",
            report.unchecked
        );
    }
    Built {
        vol: vol(&x),
        area: area(&x),
        faces: x.faces().count(),
        refused: report.undecided.len(),
        sampled: report.unchecked.len(),
    }
}

/// The volume at `off` within the continuity tolerance of the exact angle's `at0`, and the
/// reference's faces. A continuity check, not a proof: the turn moves the cube's points by at
/// most `10 sqrt 3 |off|`, and the body's area times that bounds the volume's move only if the
/// rounds' boundary moves no more, which nothing here proves.
fn continuous(off: f64, at0: &Built, at: &Built) {
    let moved = 10.0 * 3f64.sqrt() * off.abs().to_radians();
    assert!(
        (at.vol - at0.vol).abs() <= at0.area * moved,
        "off {off:e}: volume {} against {} (tolerance {})",
        at.vol,
        at0.vol,
        at0.area * moved
    );
    assert_eq!(at.faces, EXACT_FACES, "off {off:e}: faces");
}

/// Row `PF5992`: the 20 inside rounds at the exact angle (r 1: the reference's 180 faces) and at
/// SolidCraft's 62.7994 deg (2.96e-5 deg short of it; `ui_inside_fillet_0.5`, `_1`) at r 0.5 and
/// 1 under both proof modes build with no defect; at r 1 the same faces as the exact angle's and
/// a volume within the continuity tolerance of its.
#[test]
fn solidcraft_s_inside_rounds_at_its_rounded_angle_build_sound() {
    let at0 = rounded(0.0, 1.0, Proofs::Sample);
    assert_eq!(at0.faces, EXACT_FACES, "the exact angle's faces");
    let off = 62.7994 - exact_deg();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let _ = rounded(off, 0.5, proofs);
        continuous(off, &at0, &rounded(off, 1.0, proofs));
    }
}

/// Row `PF5992`: the rounds (r 1) at 1e-6 and 1e-5 deg either side of the exact angle build with
/// no defect, the reference's faces and a volume within the continuity tolerance of its.
#[test]
#[ignore = "about 80 s in a debug build (five blends and their Full checks): CI's slow tier"]
fn the_inside_rounds_near_the_exact_angle_build_sound_and_continuous() {
    let at0 = rounded(0.0, 1.0, Proofs::Sample);
    for off in [1e-6, -1e-6, 1e-5, -1e-5] {
        continuous(off, &at0, &rounded(off, 1.0, Proofs::Sample));
    }
}

/// Row `PF5999`: at 1e-4 deg either side of the exact angle the crossings miss by 8e-6 mm and the
/// join merges each pair into one vertex up to 6.9e-6 mm off the edges' lines. The setback corner
/// there took its sections' feet and its sharp edges' lines through the vertex, so a section's
/// arc left its round's cylinder by as much (refused, "a rib has no closed-form pcurve"); they now
/// stand on the edges' own lines. Each side, on its own against the exact angle's build: the
/// rounds (r 1) are a solid with no defect listed and the exact angle's 180 faces, and the volume
/// is within the continuity tolerance of the exact angle's (about 0.09 mm³ at 1e-4 deg: a
/// continuity check, not a proof). The Full report is not fully decided, here as at the exact
/// angle: refused face pairs and sampled decisions stay open, counted apart and no more than
/// there.
#[test]
fn the_inside_rounds_a_ten_thousandth_of_a_degree_off_build_sound() {
    let at0 = rounded(0.0, 1.0, Proofs::Sample);
    for off in [1e-4, -1e-4] {
        let at = rounded(off, 1.0, Proofs::Sample);
        continuous(off, &at0, &at);
        // what the check leaves open is no more than at the exact angle (there 13 refused
        // pairs and 3 sampled decisions; here 11 and 3): sound as far as it decides, not a
        // fully decided report
        assert!(
            at.refused <= at0.refused && at.sampled <= at0.sampled,
            "off {off:e}: open {} refused, {} sampled; the exact angle's {} and {}",
            at.refused,
            at.sampled,
            at0.refused,
            at0.sampled
        );
    }
}

/// Row `PF6266` (slice 1): at each of the 10 crossings of the cubes' own 44 convex edges
/// rounded 1 (4 rounds and the 4 inside edges left sharp), the least setback solved on the
/// NURBS twin's faces (the rails' crossings found on the faces themselves, each sharp edge a
/// round of radius 0) is the planes' closed form's (`clearing`): the twin is the same point set, so the same rails cross at the
/// same places. The bound: the station's Newton stops within `1e-3` of the resolution and its
/// arc length is a bracket as wide, so `2e-3` of it. Nothing reads a NURBS face as a plane: the twin's faces are no planes to the
/// route chosen (geometry promotion is a blend's, not the least's).
#[test]
fn the_convex_crossings_least_on_the_nurbs_twin_is_the_planes() {
    use scx_blend::{LeastSetback, least_setback};
    use scx_num::budget::{Budget, Stop};
    let body = joined(exact_deg());
    let inside: Vec<_> = INSIDE.iter().map(|p| edge_at(&body, *p)).collect();
    let convex: Vec<_> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| !inside.contains(e))
        .collect();
    assert_eq!(convex.len(), 44);
    let asks = [BlendAsk {
        edges: convex,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap();
    assert_eq!(twin.rewritten.len(), 40, "every face a NURBS image");
    let tol = Document::default().resolution().approx();
    let leasts = |b: &Brep| -> Vec<LeastSetback> {
        let plan = scx_blend::plan(b, &asks, tol, &mut Budget::unlimited(), &Stop::new()).unwrap();
        plan.corners()
            .iter()
            .filter(|c| c.others().len() == 4)
            .map(|c| {
                least_setback(b, &plan, &asks, c, &mut Budget::unlimited(), &Stop::new()).unwrap()
            })
            .collect()
    };
    let (planes, nets) = (leasts(&body), leasts(&twin.body));
    assert_eq!(planes.len(), 10, "the 10 crossings");
    assert_eq!(nets.len(), 10);
    for (a, b) in planes.iter().zip(&nets) {
        // the closed form owes nothing; the crossings solved on the nets say what they owe
        assert_eq!((a.owed, b.owed), (None, Some(Owed::CrossingNewton)));
        let (a, b) = (&a.length.mm(), &b.length.mm());
        assert!(
            *a > 0.0 && (a - b).abs() <= 2e-3 * tol.mm(),
            "{a} on the planes, {b} on the nets"
        );
    }
}

/// `edges` of `b` rounded `r` under `proofs`, geometry promotion on or off.
fn round_edges(
    b: &Brep,
    edges: Vec<scx_brep::EdgeId>,
    r: f64,
    proofs: Proofs,
    promote: bool,
) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new().with_geometry_promotion_disabled(!promote);
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

/// Row `PF6266` (option D): at each crossing of the 44 convex edges, the NURBS twin's hole is
/// the planes', each of its creased springs' halves proved on the net it lies on: the same
/// controls to the feet's accuracy, and on each half the plane's normal.
#[test]
fn the_convex_crossings_holes_on_the_nurbs_twin_are_the_planes() {
    use scx_blend::{BlendOptions, SetbackHole, setback_hole};
    use scx_num::budget::{Budget, Stop};
    let body = joined(exact_deg());
    let inside: Vec<_> = INSIDE.iter().map(|p| edge_at(&body, *p)).collect();
    let asks = [BlendAsk {
        edges: body
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|e| !inside.contains(e))
            .collect(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let tol = Document::default().resolution().approx();
    let holes = |b: &Brep| -> Vec<SetbackHole> {
        let plan = scx_blend::plan(b, &asks, tol, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let corners = plan.corners().iter().filter(|c| c.others().len() == 4);
        corners
            .map(|c| {
                setback_hole(
                    b,
                    &plan,
                    &asks,
                    c,
                    &BlendOptions::default(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("{e:?}"))
            })
            .collect()
    };
    let (planes, nets) = (holes(&body), holes(&twin));
    assert_eq!((planes.len(), nets.len()), (10, 10));
    let mut halves = 0;
    for (a, b) in planes.iter().zip(&nets) {
        assert_eq!(a.springs.len(), b.springs.len());
        for (x, y) in a.springs.iter().zip(&b.springs) {
            assert_eq!((x.faces, x.normals), (y.faces, [None; 2]));
            for (p, q) in x.controls().iter().zip(y.controls()) {
                assert!((*p - q).length() <= 1e-2 * tol.mm(), "{p:?}, {q:?}");
            }
            for (face, n) in y.faces.iter().zip(y.normals) {
                let scx_surface::Surface::Plane(k) = body.face(*face).unwrap().surface() else {
                    panic!("a cube's face");
                };
                let m = Vec3::from(k.normal(scx_num::vector2d::Point2::new(0.0, 0.0)));
                assert!(n.unwrap().cross(m).length() <= 1e-7, "{n:?}, {m:?}");
                halves += 1;
            }
        }
    }
    assert_eq!(halves, 80, "40 springs, two halves each");
}

/// The join with its outside edges rounded 1, by a program outside the kernel (docs/12
/// `rotated-cubes-outside-rounds-refused`): the cubes rounded apart, and at each crossing the
/// volume between its planes, its sections and the fill built from its sides, by the divergence
/// theorem about the crossing point. A check of the corner law the fill is made by, no truth the
/// rounds alone fix.
const OUTSIDE_VOLUME: f64 = 9_915.260_847_172;

/// Rows `PF6266`, `PF6111`: the inside or the outside edges of the join's NURBS twin rounded,
/// promotion on and off, are the join's own rounded: a solid as sound, of as many faces and the
/// same volume, to the resolution over the body's area.
fn twin_as_analytic(off: f64, r: f64, convex: bool, proofs: Proofs, promote: bool) {
    let label = format!("off {off:e} r {r} convex {convex} {proofs:?} promote {promote}");
    let body = joined(exact_deg() + off);
    let inside: Vec<_> = INSIDE.iter().map(|p| edge_at(&body, *p)).collect();
    let edges: Vec<_> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| inside.contains(e) != convex)
        .collect();
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let want = round_edges(&body, edges.clone(), r, proofs, true)
        .unwrap_or_else(|e| panic!("{label}, planes: {e}"));
    let got = round_edges(&twin, edges, r, proofs, promote)
        .unwrap_or_else(|e| panic!("{label}, twin: {e}"));
    let report = crate::sc::with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
    println!(
        "{label}: volume {} against {}, {} faces against {}, {:?}, {} undecided",
        vol(&got),
        vol(&want),
        got.faces().count(),
        want.faces().count(),
        report.list,
        report.undecided.len()
    );
    assert!(report.list.is_empty(), "{label}, twin: {:?}", report.list);
    if convex {
        // Row PF7557: no fold in the outside corners' narrow patches, found or left open, on planes
        // as on the twin. Neither report is fully decided: face pairs whose intersection was
        // refused stay open, and nothing else may.
        let planes = crate::sc::with_cx(|cx| scx_check::check(&want, cx, Scope::Full).unwrap());
        assert!(planes.list.is_empty(), "{label}, planes: {:?}", planes.list);
        println!("{label}: {} undecided on planes", planes.undecided.len());
        for (on, report) in [("planes", &planes), ("twin", &report)] {
            for u in &report.undecided {
                assert!(
                    matches!(u, Undecided::SsiRefused { .. }),
                    "{label}, {on}: {u:?}"
                );
            }
        }
    }
    assert!(report.class == scx_check::Class::Solid, "{label}");
    assert_eq!(got.faces().count(), want.faces().count(), "{label}: faces");
    let within = area(&want) * Document::default().resolution().approx().mm();
    assert!((vol(&got) - vol(&want)).abs() <= within, "{label}");
    if convex && off == 0.0 && r == 1.0 {
        let v = vol(&want);
        assert!((v - OUTSIDE_VOLUME).abs() <= 1e-6, "{label}: {v}");
    }
}

#[test]
fn the_inside_rounds_on_the_nurbs_twin_are_the_planes() {
    twin_as_analytic(0.0, 1.0, false, Proofs::Sample, true);
}

#[test]
fn the_inside_rounds_on_the_nurbs_twin_need_no_promotion() {
    twin_as_analytic(0.0, 1.0, false, Proofs::Sample, false);
}

#[test]
fn the_inside_rounds_on_the_nurbs_twin_are_the_planes_under_prove() {
    twin_as_analytic(0.0, 1.0, false, Proofs::Prove, true);
}

#[test]
fn the_half_size_inside_rounds_on_the_nurbs_twin_are_the_planes() {
    twin_as_analytic(0.0, 0.5, false, Proofs::Sample, true);
}

#[test]
fn the_inside_rounds_on_the_turned_nurbs_twins_are_the_planes() {
    for off in [1e-6, -2.96e-5, 1e-4, -1e-4] {
        twin_as_analytic(off, 1.0, false, Proofs::Sample, true);
    }
}

/// Turned 1e-4 degrees off, an inside round's rail crosses the sharp edge beside it a true
/// 2.87e-7 mm ahead of the vertex, where its ball's other contact lies past that face's end;
/// turned the other way it crosses behind. The round's least is set by its other face: on the
/// twin it is the planes' at each corner, at both signs.
#[test]
fn a_rail_crossing_just_ahead_of_the_vertex_keeps_the_planes_least_setbacks() {
    use scx_blend::least_setback;
    use scx_num::budget::{Budget, Stop};
    let tol = Document::default().resolution().approx();
    for off in [1e-4, -1e-4] {
        let body = joined(exact_deg() + off);
        let asks = [BlendAsk {
            edges: INSIDE.iter().map(|p| edge_at(&body, *p)).collect(),
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        }];
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let leasts = |b: &Brep| -> Vec<f64> {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let plan = scx_blend::plan(b, &asks, tol, &mut budget, &stop).unwrap();
            plan.corners()
                .iter()
                .map(|c| {
                    least_setback(b, &plan, &asks, c, &mut budget, &stop)
                        .unwrap_or_else(|e| panic!("off {off:e}: {e:?}"))
                        .length
                        .mm()
                })
                .collect()
        };
        let (planes, nets) = (leasts(&body), leasts(&twin));
        assert!(!planes.is_empty() && planes.len() == nets.len());
        for (a, b) in planes.iter().zip(&nets) {
            assert!(
                *a > 0.0 && (a - b).abs() <= 2e-3 * tol.mm(),
                "off {off:e}: {a}, {b}"
            );
        }
    }
}

#[test]
fn the_outside_rounds_on_the_nurbs_twin_are_the_planes() {
    twin_as_analytic(0.0, 1.0, true, Proofs::Sample, true);
}

#[test]
fn the_outside_rounds_on_the_nurbs_twin_need_no_promotion() {
    twin_as_analytic(0.0, 1.0, true, Proofs::Sample, false);
}

/// Rows `PF6266`, `PF6017`: every edge of the join's NURBS twin rounded, each crossing set back
/// past its rails' crossings on the nets themselves, at the exact angle and at Brett's point,
/// is the join's own: sound, of as many faces and the same volume.
fn both_on_twin(off: f64, r: f64, promote: bool) {
    let body = joined(exact_deg() + off);
    let edges: Vec<_> = body.edges().map(scx_brep::Edge::id).collect();
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let want = round_edges(&body, edges.clone(), r, Proofs::Sample, true).unwrap();
    let got = round_edges(&twin, edges, r, Proofs::Sample, promote)
        .unwrap_or_else(|e| panic!("off {off:e} r {r} promote {promote}: {e}: {e:?}"));
    let report = crate::sc::with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
    println!(
        "off {off:e} r {r} promote {promote}: volume {} against {}, {} faces against {}",
        vol(&got),
        vol(&want),
        got.faces().count(),
        want.faces().count()
    );
    assert!(
        report.list.is_empty() && report.class == scx_check::Class::Solid,
        "{:?}",
        report.list
    );
    assert_eq!(got.faces().count(), want.faces().count());
    let within = area(&want) * Document::default().resolution().approx().mm();
    assert!((vol(&got) - vol(&want)).abs() <= within);
}

#[test]
fn every_edge_rounded_on_the_nurbs_twin_is_the_planes() {
    both_on_twin(0.0, 1.0, true);
}

#[test]
fn every_edge_rounded_on_the_nurbs_twin_needs_no_promotion() {
    both_on_twin(0.0, 1.0, false);
}

#[test]
fn every_edge_rounded_on_the_nurbs_twin_at_the_reported_point_is_the_planes() {
    both_on_twin(-1e-4, 0.87, true);
}

/// The volume of the join at the exact angle with every edge rounded r 1 (Sample and Prove
/// alike), measured once the closed-form checks of [`both_rounded`] passed: a regression
/// record, not a truth (t2 1221zzRT), of the patch whose two derivatives across each inner side
/// are each the mean of both sides' cubics (row `PF6893`). The pin builds no solid here.
const BOTH_VOLUME: f64 = 9915.52295148687;

/// A line edge of the join between two planes: its faces' planes, each a point of it and its
/// unit outward normal, and the edge's unit direction, their normals' cross product.
struct LineEdge {
    planes: [(Point3, Vec3); 2],
    along: Vec3,
}

/// The lines of `b`'s edges, each a line between two planes (the join's 64 edges), read from
/// their planes alone: each line once, with how many edges lie on it (a cube's edge crossed
/// by the other cube is two or three edges of the join, on its two planes).
fn line_edges(b: &Brep) -> Vec<(LineEdge, usize)> {
    let mut out: Vec<(LineEdge, usize)> = Vec::new();
    for e in b.edges() {
        let planes: Vec<(Point3, Vec3)> = e
            .fins()
            .map(|f| match b.face(f.face).unwrap().surface() {
                scx_surface::Surface::Plane(p) => {
                    let uv = scx_num::vector2d::Point2::new(0.0, 0.0);
                    (p.point(uv), Vec3::from(p.normal(uv)))
                }
                other => panic!("a face beside an edge is no plane: {other:?}"),
            })
            .collect();
        let along = planes[0].1.cross(planes[1].1);
        let line = LineEdge {
            planes: [planes[0], planes[1]],
            along: along * (1.0 / along.length()),
        };
        let same = |a: &(Point3, Vec3), b: &(Point3, Vec3)| {
            (a.1 - b.1).length() <= 1e-12 && (a.0 - b.0).dot(a.1).abs() <= 1e-9
        };
        if let Some(k) = out.iter().position(|(l, _)| {
            (same(&l.planes[0], &line.planes[0]) && same(&l.planes[1], &line.planes[1]))
                || (same(&l.planes[0], &line.planes[1]) && same(&l.planes[1], &line.planes[0]))
        }) {
            out[k].1 += 1;
        } else {
            out.push((line, 1));
        }
    }
    out
}

/// Every round of `x` (a cylinder face) checked against the closed form of the join's edge it
/// rounds (`edges`), independently of the blend: radius `r`, axis along the edge `r` inside
/// both its planes for a convex edge or `r` outside both for a concave one, and both tangent
/// feet: the face's straight rails each at `r` from the axis on one of the two planes, one on
/// each. Returns the edges' runs: how many cylinder faces round each, and how many of the
/// lines are convex (the axis inside).
fn rounds_against_edges(x: &Brep, edges: &[(LineEdge, usize)], r: f64) -> (Vec<usize>, Vec<bool>) {
    let mut runs = vec![0; edges.len()];
    let mut convex = vec![false; edges.len()];
    let tol = 1e-7;
    for f in x.faces() {
        let scx_surface::Surface::Cylinder(c) = f.surface() else {
            continue;
        };
        assert!(
            (c.radius().mm() - r).abs() <= 1e-9,
            "radius {}",
            c.radius().mm()
        );
        let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
        let mut found = None;
        for (k, (e, _)) in edges.iter().enumerate() {
            if e.along.cross(z).length() > 1e-9 {
                continue;
            }
            for s in [-r, r] {
                let off = e.planes.map(|(a, n)| (o - a).dot(n) - s);
                if off.iter().all(|d| d.abs() <= tol) {
                    assert!(found.is_none(), "a cylinder about {o:?} rounds two edges");
                    found = Some((k, s < 0.0));
                }
            }
        }
        let (k, inside) = found.unwrap_or_else(|| panic!("a cylinder about {o:?} rounds no edge"));
        runs[k] += 1;
        convex[k] = inside;
        // both tangent feet: straight rails on the two planes, at r from the axis
        let mut on = [0usize; 2];
        for u in f.uses() {
            let edge = u.edge();
            let [p, q] = edge.ends().map(|v| x.vertex(v).unwrap().point());
            let d = q - p;
            if d.length() <= tol || d.cross(z).length() > 1e-9 * d.length() {
                continue;
            }
            let from_axis = |y: Point3| {
                let w = y - o;
                (w - z * w.dot(z)).length()
            };
            assert!(
                (from_axis(p) - r).abs() <= tol && (from_axis(q) - r).abs() <= tol,
                "a rail off the round's radius"
            );
            let e = &edges[k].0;
            for (m, (a, n)) in e.planes.iter().enumerate() {
                if (p - *a).dot(*n).abs() <= tol && (q - *a).dot(*n).abs() <= tol {
                    on[m] += 1;
                }
            }
        }
        assert!(on[0] >= 1 && on[1] >= 1, "a round's tangent feet: {on:?}");
    }
    (runs, convex)
}

/// Every edge of `b` rounded `r` under `proofs`, the edges given in reverse when `reversed`.
fn all_blended(
    b: &Brep,
    r: f64,
    proofs: Proofs,
    reversed: bool,
) -> Result<Brep, scx_blend::InsertError> {
    let mut edges: Vec<_> = b.edges().map(scx_brep::Edge::id).collect();
    if reversed {
        edges.reverse();
    }
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

/// The join at `off` with every edge (64) rounded `r` under `proofs`, the edges given in
/// reverse when `reversed`: the Full check sound as [`rounded`]'s, every round the closed
/// form's (one run each, 44 convex and 20 concave), and its volume. The Full check is run once
/// for each of `checks`.
fn both_rounded(off: f64, r: f64, proofs: Proofs, reversed: bool, checks: &[Proofs]) -> Built {
    let b = joined(exact_deg() + off);
    let edges = line_edges(&b);
    assert_eq!(
        edges.iter().map(|e| e.1).sum::<usize>(),
        64,
        "off {off:e}: the join's edges"
    );
    let x = all_blended(&b, r, proofs, reversed)
        .unwrap_or_else(|e| panic!("off {off:e} r {r} {proofs:?}: {e}"));
    let (doc, stop) = (Document::default(), scx_num::budget::Stop::new());
    // the Full check in each mode asked: what it finds, and what it leaves open
    let mut open = Vec::new();
    let mut unchecked = Vec::new();
    for &check in checks {
        let mut settings = Settings::new();
        settings.proofs = check;
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let report = scx_check::check(&x, &mut cx, Scope::Full).unwrap();
        assert!(
            report.list.is_empty() && report.class == scx_check::Class::Solid,
            "off {off:e} r {r} {proofs:?}, checked {check:?}: {:?}",
            report.list
        );
        open.push(report.undecided);
        unchecked.push(report.unchecked.len());
    }
    // the fills clear of themselves and all else, not by the check: every pair it leaves open
    // is one of a kind shown clear
    let corners = crossings(&b);
    let fills = crossing_fill::fills(&x, &corners);
    let pairs = crossing_fill::clear(&x, &fills, &open);
    for ((check, p), n) in checks.iter().zip(&pairs).zip(&unchecked) {
        println!("off {off:e} r {r} {proofs:?}, checked {check:?}: {p:?}, {n} unchecked");
    }
    // every edge's round surviving as one run on its line, the closed form's
    let (runs, convex) = rounds_against_edges(&x, &edges, r);
    for ((_, n), got) in edges.iter().zip(&runs) {
        assert_eq!(got, n, "off {off:e} r {r}: runs on a line");
    }
    let outside: usize = edges
        .iter()
        .zip(&convex)
        .filter(|(_, c)| **c)
        .map(|(e, _)| e.1)
        .sum();
    assert_eq!(outside, 44, "off {off:e} r {r}: the outside rounds");
    if off == 0.0 {
        let [oblique, square] = crossings_match(&b, &x, r);
        println!("{proofs:?}: a crossing's change, oblique {oblique}, square {square}");
    }
    for (k, fill) in fills.iter().enumerate() {
        let bend = crossing_fill::shape(&x, fill, r);
        println!("fill {k} at {:?}: {bend:?}", fill.at);
        // records of the construction, no truth: at |off| 1e-4 and any radius as at off 0, r 1.
        // A square crossing's fill bends less than an oblique one's.
        assert!(
            bend.excess <= 1.54 && bend.back <= 4,
            "fill {k} turns to and fro {bend:?}"
        );
        assert!(
            bend.spoke_jump <= 27.5 && bend.rim_jump <= 5.0,
            "fill {k} jumps {bend:?}"
        );
    }
    println!("off {off:e} r {r} {proofs:?}: volume {}", vol(&x));
    Built {
        vol: vol(&x),
        area: area(&x),
        faces: x.faces().count(),
        refused: open[0].len(),
        sampled: unchecked[0],
    }
}

/// The ten crossings of the join `b`, its vertices of eight edges, each with the outward
/// normals of its eight faces (every face of either cube looks away from their centre).
fn crossings(b: &Brep) -> Vec<(Point3, Vec<Vec3>)> {
    let centre = Point3::new(10.0, 10.0, 10.0);
    let mut out = Vec::new();
    for v in b.vertices() {
        let at = v.point();
        let mut faces: Vec<_> = b
            .edges()
            .filter(|e| e.ends().contains(&v.id()))
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect();
        if faces.len() != 16 {
            continue;
        }
        faces.sort();
        faces.dedup();
        assert_eq!(faces.len(), 8, "the faces at a crossing");
        let normals = faces
            .into_iter()
            .map(|f| {
                let scx_surface::Surface::Plane(p) = b.face(f).unwrap().surface() else {
                    panic!("no plane");
                };
                let n = Vec3::from(p.normal(scx_num::vector2d::Point2::new(0.0, 0.0)));
                if (at - centre).dot(n) > 0.0 {
                    n
                } else {
                    n * -1.0
                }
            })
            .collect();
        out.push((at, normals));
    }
    assert_eq!(out.len(), 10, "the crossings");
    out
}

/// Row `PF5994` (Brett's report d67d9ad3, "this should build"; t2 1221zzRT, route A): every edge
/// of the join rounded r 1 at the exact angle under Sample. The pin refuses (`NotSolidBecause`).
/// Each of the ten crossings, two convex ridges crossing, is set back past both its crossings
/// and filled by one n-sided patch of sixteen sides. A sound solid; every one of the 44
/// outside and 20 inside rounds the closed form's cylinder with both its tangent feet on its
/// planes ([`rounds_against_edges`], independent of the blend), and each crossing's fill on
/// its construction ([`crossings_match`]). No volume bound is taken as
/// the truth (t2 1221zzRT); the volume is recorded for regression only.
#[test]
fn every_edge_rounded_sets_each_crossing_back_past_both_its_crossings() {
    let at0 = both_rounded(0.0, 1.0, Proofs::Sample, false, &[Proofs::Prove]);
    assert!(
        (at0.vol - BOTH_VOLUME).abs() <= 1e-6 * BOTH_VOLUME,
        "volume {}",
        at0.vol
    );
}

/// Rows `PF5994`, `PF6121`: the volumes at the exact angle, r 1, and at Brett's point
/// (-1e-4 deg, r 0.87). A record of the two-sided mean patch (row `PF6893`), no truth: the pin
/// refuses both (`NotSolidBecause`, `BlendFailed`). What holds of any right patch is
/// [`mirrored_or_picked_in_reverse_it_keeps_its_volume`].
#[test]
fn every_edge_rounded_keeps_its_volume_at_two_points() {
    let points = [(0.0, 1.0, BOTH_VOLUME), (-1e-4, 0.87, 9_942.708_945_625)];
    let off_by = points.map(|(off, r, kept)| {
        let x = all_blended(&joined(exact_deg() + off), r, Proofs::Sample, false)
            .unwrap_or_else(|e| panic!("off {off:e} r {r}: {e}"));
        let got = vol(&x);
        println!("off {off:e} r {r}: volume {got}, kept {kept}");
        got - kept
    });
    assert!(off_by.iter().all(|d| d.abs() <= 1e-6), "{off_by:?}");
}

/// Row `PF6893`: the mirrored join, every crossing's loop run the other way round, and the
/// edges picked in reverse are the same body to the rounding of the mirrored coordinates.
#[test]
fn mirrored_or_picked_in_reverse_it_keeps_its_volume() {
    let b = joined(exact_deg());
    let mirrored = {
        let across = Affine::reflection(Point3::new(10.0, 10.0, 10.0), Vec3::X).unwrap();
        let mut d = b.edit();
        d.transform(&across, &Document::default()).unwrap();
        d.finish(&Document::default()).unwrap().0
    };
    let made = |b: &Brep, reversed: bool| {
        vol(&all_blended(b, 1.0, Proofs::Sample, reversed).unwrap_or_else(|e| panic!("{e}")))
    };
    let v = made(&b, false);
    for (what, got) in [
        ("mirrored", made(&mirrored, false)),
        ("reversed", made(&b, true)),
    ] {
        assert!((got - v).abs() <= 1e-7, "{what}: {got} against {v}");
    }
}

/// Row `PF5994`: the same under Prove, in the reverse pick order, at Brett's point (-1e-4 deg,
/// r 0.87) and at 1e-5 deg either side of the exact angle (r 1): each sound, every round the
/// closed form's; Prove's and the reversed order's volume the same as Sample's, the turned
/// ones within the continuity tolerance of it.
#[test]
#[ignore = "six blends of 64 edges and eight Full checks of 3 to 5 minutes each: run by hand"]
fn every_edge_rounded_builds_in_both_modes_either_order_and_turned() {
    let at0 = both_rounded(0.0, 1.0, Proofs::Sample, false, &Proofs::ALL);
    for (proofs, reversed) in [(Proofs::Prove, false), (Proofs::Sample, true)] {
        let x = both_rounded(0.0, 1.0, proofs, reversed, &[Proofs::Prove]);
        assert!(
            (x.vol - at0.vol).abs() <= 1e-9 * at0.vol,
            "{proofs:?} reversed {reversed}: {} against {}",
            x.vol,
            at0.vol
        );
    }
    let _ = both_rounded(-1e-4, 0.87, Proofs::Sample, false, &[Proofs::Prove]);
    for off in [1e-5, -1e-5] {
        let x = both_rounded(off, 1.0, Proofs::Sample, false, &[Proofs::Prove]);
        let moved = 10.0 * 3f64.sqrt() * off.abs().to_radians();
        assert!(
            (x.vol - at0.vol).abs() <= at0.area * moved,
            "off {off:e}: volume {} against {}",
            x.vol,
            at0.vol
        );
        assert_eq!(x.faces, at0.faces, "off {off:e}: faces");
    }
}

/// One of the eight edges of the join at a crossing: its direction away from the vertex, its
/// two planes' unit outward normals, whether it is convex, and the station (its length from
/// the vertex) where its round ends.
struct Arm {
    along: Vec3,
    normals: [Vec3; 2],
    convex: bool,
    station: f64,
}

impl Arm {
    /// The angle its round turns through: its normals'.
    fn turn(&self) -> f64 {
        fmath::acos(self.normals[0].dot(self.normals[1]))
    }

    /// The signed area its round of radius `r` adds to the sharp edge's section: the kite of
    /// the two tangent lines less the sector, gone from a convex edge, added at a concave one.
    fn section(&self, r: f64) -> f64 {
        let t = self.turn();
        let kite = r * r * (fmath::tan(t / 2.0) - t / 2.0);
        if self.convex { -kite } else { kite }
    }
}

/// One face's corner at a crossing: the two arms beside it, the face's normal, and the
/// parabola the fill's spring there must be: the ends of the two rounds' rails on the face,
/// and the rails' crossing between them.
struct Sector {
    normal: Vec3,
    spring: [Vec3; 3],
}

/// The crossing of the join `b` at `v` with rounds of radius `r`, from the join's planes
/// alone. On a face, two edges at the angle `t` with their rails `d`, `e` in from them have
/// the rails cross at the station `(e + d cos t) / sin t` along the first. A round ends past
/// the farther of its two by the default rule: `max(3/2 r, farther + r/4)`.
fn crossing(b: &Brep, v: scx_brep::VertexId, r: f64) -> (Vec<Arm>, Vec<Sector>) {
    let at = b.vertex(v).unwrap().point();
    let mut arms: Vec<Arm> = Vec::new();
    for e in b.edges() {
        let [s, t] = e.ends();
        if s != v && t != v {
            continue;
        }
        let d = b.vertex(if s == v { t } else { s }).unwrap().point() - at;
        let normals: Vec<Vec3> = e
            .fins()
            .map(|f| match b.face(f.face).unwrap().surface() {
                scx_surface::Surface::Plane(p) => {
                    Vec3::from(p.normal(scx_num::vector2d::Point2::new(0.0, 0.0)))
                }
                other => panic!("no plane: {other:?}"),
            })
            .collect();
        // outward whichever way the plane runs: a cube's face looks away from its centre
        let centre = Point3::new(10.0, 10.0, 10.0);
        let out = |n: Vec3| {
            if (at - centre).dot(n) > 0.0 {
                n
            } else {
                n * -1.0
            }
        };
        arms.push(Arm {
            along: d * (1.0 / d.length()),
            normals: [out(normals[0]), out(normals[1])],
            convex: false,
            station: 0.0,
        });
    }
    assert_eq!(arms.len(), 8, "the edges at a crossing");
    // the ridges' halves: the edges that run straight on through the vertex
    for i in 0..8 {
        arms[i].convex = (0..8).any(|j| (arms[i].along + arms[j].along).length() < 1e-9);
    }
    let shares = |a: &Arm, n: Vec3| a.normals.iter().any(|m| (*m - n).length() < 1e-9);
    let mut pairs = Vec::new();
    for i in (0..8).filter(|&i| arms[i].convex) {
        for n in arms[i].normals {
            // the inside edge nearer this half of the ridge on the face
            let j = (0..8)
                .filter(|&j| !arms[j].convex && shares(&arms[j], n))
                .max_by(|&j, &k| {
                    let c = |k: usize| arms[i].along.dot(arms[k].along);
                    c(j).total_cmp(&c(k))
                })
                .unwrap();
            pairs.push((i, j, n));
        }
    }
    assert_eq!(pairs.len(), 8, "the faces' corners at a crossing");
    let rail = |a: &Arm| r * fmath::tan(a.turn() / 2.0);
    let mut farther = [0.0f64; 8];
    for &(i, j, _) in &pairs {
        let c = arms[i].along.dot(arms[j].along);
        let s = (1.0 - c * c).sqrt();
        let (d, e) = (rail(&arms[i]), rail(&arms[j]));
        farther[i] = farther[i].max((e + d * c) / s);
        farther[j] = farther[j].max((d + e * c) / s);
    }
    for (a, f) in arms.iter_mut().zip(farther) {
        a.station = (1.5 * r).max(f + 0.25 * r);
    }
    let sectors = pairs
        .iter()
        .map(|&(i, j, normal)| {
            let (a, g) = (&arms[i], &arms[j]);
            let c = a.along.dot(g.along);
            let s = (1.0 - c * c).sqrt();
            let end =
                |x: &Arm, y: &Arm| x.along * x.station + (y.along - x.along * c) * (rail(x) / s);
            Sector {
                normal,
                spring: [
                    end(a, g),
                    (a.along * rail(g) + g.along * rail(a)) * (1.0 / s),
                    end(g, a),
                ],
            }
        })
        .collect();
    (arms, sectors)
}

/// `points` along the edge `e` of `x`, ends included.
fn along_edge(x: &Brep, e: scx_brep::EdgeId, points: usize) -> Vec<Point3> {
    let scx_brep::EdgeShape::Curve { curve, interval } = x.edge(e).unwrap().shape() else {
        panic!("a collapsed edge");
    };
    let (lo, hi) = (interval.min(), interval.max());
    (0..points)
        .map(|k| curve.point(lo + (hi - lo) * k as f64 / (points - 1) as f64))
        .collect()
}

/// `1/3` the flux of `p - at` through the whole patch `s`, its normal taken on `out`'s side:
/// Gauss's five points on a 16 x 16 grid of its domain.
fn cone_volume(s: &scx_surface::Surface, at: Point3, out: Vec3) -> f64 {
    const X: [f64; 3] = [0.0, 0.538_469_310_105_683_1, 0.906_179_845_938_664];
    const W: [f64; 3] = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_47,
        0.236_926_885_056_189_08,
    ];
    let nodes = |d: scx_num::domain::ParamDomain| {
        let scx_num::domain::ParamDomain::Bounded(e) = d else {
            panic!("an unbounded patch");
        };
        let h = (e.max() - e.min()) / 16.0;
        let mut v = Vec::new();
        for k in 0..16 {
            let mid = e.min() + h * (f64::from(k) + 0.5);
            for (x, w) in X.into_iter().zip(W) {
                v.push((mid + x * h / 2.0, w * h / 2.0));
                if x > 0.0 {
                    v.push((mid - x * h / 2.0, w * h / 2.0));
                }
            }
        }
        v
    };
    let d = s.domain();
    let mut sum = 0.0;
    let mut facing = 0.0;
    for (u, wu) in nodes(d.u) {
        for (v, wv) in nodes(d.v) {
            let uv = scx_num::vector2d::Point2::new(u, v);
            let j = s.jet::<1>(uv, [scx_nurbs::Approach::Above; 2]);
            let n = j.get(1, 0).unwrap().cross(j.get(0, 1).unwrap());
            sum += (s.point(uv) - at).dot(n) * wu * wv;
            facing += n.dot(out) * wu * wv;
        }
    }
    sum / 3.0 * facing.signum()
}

/// The ten crossing fills of `x`, the join `b` with every edge rounded `r` at the exact angle,
/// against the setback construction from the join's planes ([`crossing`]), each crossing
/// alone; t2 1221zzRT asks each apart since opposite errors cancel in the total.
///
/// - Arcs: every edge between the fill and a round lies on the round's circle at its station,
///   and on each round they add to the whole turn.
/// - Springs: every edge between the fill and a plane lies on the parabola of the rails' ends
///   and crossing, tangent there to both rails; on each they add to the whole parabola.
/// - Volume: a fill's local signed change is a third of the flux of `p - v` through it and the
///   rounds' end sections (the faces through `v` give none). Equal over the eight oblique
///   crossings (|dot| 1/2), and over the two square ones.
/// - Balance: the changes, the rounds' closed-form prisms between their stations and the
///   cubes' sixteen rounded corners add to the body's volume less the join's.
///
/// Returns the oblique and the square crossing's change.
fn crossings_match(b: &Brep, x: &Brep, r: f64) -> [f64; 2] {
    let degree = |v| b.edges().filter(|e| e.ends().contains(&v)).count();
    let at: Vec<_> = b
        .vertices()
        .map(|v| (v.id(), v.point()))
        .filter(|&(v, _)| degree(v) == 8)
        .collect();
    assert_eq!(at.len(), 10, "the crossings");
    let mut fills: Vec<Vec<scx_brep::FaceId>> = vec![Vec::new(); 10];
    for f in x.faces() {
        if !matches!(f.surface(), scx_surface::Surface::Nurbs(_)) {
            continue;
        }
        let p = x
            .vertex(f.uses().next().unwrap().start().id())
            .unwrap()
            .point();
        let near = |k: &usize| (at[*k].1 - p).length();
        let k = (0..10).min_by(|j, k| near(j).total_cmp(&near(k))).unwrap();
        fills[k].push(f.id());
    }
    let mut changes: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
    let mut balance = 0.0;
    // the end stations of the rounds: a crossing's, or the radius at a cube's corner
    let mut stations: Vec<(scx_brep::VertexId, Vec<Arm>)> = Vec::new();
    for (&(v, c), fill) in at.iter().zip(&fills) {
        assert_eq!(fill.len(), 16, "the patches of a crossing");
        let (arms, sectors) = crossing(b, v, r);
        let mut turned = [0.0f64; 8];
        let mut sprung = [0.0f64; 8];
        for e in x.edges() {
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            let Some(&beside) = faces.iter().find(|f| !fill.contains(f)) else {
                continue;
            };
            if !faces.iter().any(|f| fill.contains(f)) {
                continue;
            }
            let pts = along_edge(x, e.id(), 9);
            match x.face(beside).unwrap().surface() {
                scx_surface::Surface::Cylinder(_) => {
                    let on = |a: &Arm| {
                        let [m, n] = a.normals;
                        let side = if a.convex { -r } else { r };
                        let o = a.along * a.station + (m + n) * (side / (1.0 + m.dot(n)));
                        pts.iter().all(|p| {
                            let w = (*p - c) - o;
                            w.dot(a.along).abs() <= 1e-7 && (w.length() - r).abs() <= 1e-7
                        })
                    };
                    let k = arms
                        .iter()
                        .position(on)
                        .unwrap_or_else(|| panic!("an arc off every section"));
                    turned[k] += pts
                        .windows(2)
                        .map(|w| 2.0 * fmath::asin((w[1] - w[0]).length() / (2.0 * r)))
                        .sum::<f64>();
                }
                scx_surface::Surface::Plane(_) => {
                    // x - X = (1 - t)^2 (P - X) + t^2 (Q - X)
                    let param = |s: &Sector, p: Point3| {
                        let [a, m, q] = s.spring;
                        let (a, q, w) = (a - m, q - m, (p - c) - m);
                        let n = a.cross(q);
                        let l = n.dot(n);
                        let i = w.cross(q).dot(n) / l;
                        let j = a.cross(w).dot(n) / l;
                        let (i, j) = (i.max(0.0).sqrt(), j.max(0.0).sqrt());
                        ((p - c).dot(s.normal).abs() <= 1e-7 && (i + j - 1.0).abs() <= 1e-6)
                            .then_some(j)
                    };
                    let (k, span) = sectors
                        .iter()
                        .enumerate()
                        .find_map(|(k, s)| {
                            let t: Option<Vec<f64>> = pts.iter().map(|p| param(s, *p)).collect();
                            t.map(|t| (k, (t[8] - t[0]).abs()))
                        })
                        .unwrap_or_else(|| panic!("a spring off every parabola"));
                    sprung[k] += span;
                }
                other => panic!("a fill beside {other:?}"),
            }
        }
        for (a, t) in arms.iter().zip(turned) {
            assert!((t - a.turn()).abs() <= 1e-6, "arc {t} of {}", a.turn());
        }
        for t in sprung {
            assert!((t - 1.0).abs() <= 1e-4, "spring covered {t}");
        }
        let out = sectors
            .iter()
            .fold(Vec3::new(0.0, 0.0, 0.0), |s, k| s + k.normal);
        let change = fill
            .iter()
            .map(|f| cone_volume(x.face(*f).unwrap().surface(), c, out))
            .sum::<f64>()
            + arms
                .iter()
                .map(|a| a.station * a.section(r) / 3.0)
                .sum::<f64>();
        let ridges: Vec<_> = arms.iter().filter(|a| a.convex).collect();
        let dot = ridges
            .iter()
            .map(|a| a.along.dot(ridges[0].along).abs())
            .fold(1.0, f64::min);
        let square = dot < 1e-9;
        assert!(square || (dot - 0.5).abs() < 1e-9, "ridges at |dot| {dot}");
        changes[usize::from(square)].push(change);
        balance += change;
        stations.push((v, arms));
    }
    assert_eq!([changes[0].len(), changes[1].len()], [8, 2], "the classes");
    for class in &changes {
        for c in class {
            assert!(
                (c - class[0]).abs() <= 1e-6,
                "changes in a class: {class:?}"
            );
        }
    }
    let mut corners = 0;
    for e in b.edges() {
        let [s, t] = e.ends();
        let d = b.vertex(t).unwrap().point() - b.vertex(s).unwrap().point();
        let (mut length, along) = (d.length(), d * (1.0 / d.length()));
        // a cube's own edge, square and convex, where no crossing says otherwise
        let mut section = -(1.0 - core::f64::consts::FRAC_PI_4) * r * r;
        for (v, toward) in [(s, along), (t, along * -1.0)] {
            if let Some((_, arms)) = stations.iter().find(|(w, _)| *w == v) {
                let a = arms
                    .iter()
                    .find(|a| (a.along - toward).length() < 1e-9)
                    .unwrap();
                length -= a.station;
                section = a.section(r);
            } else {
                length -= r;
                corners += 1;
            }
        }
        balance += section * length;
    }
    assert_eq!(corners, 48, "three edges at each of the cubes' corners");
    balance -= 16.0 * (1.0 - core::f64::consts::FRAC_PI_6) * r * r * r;
    let got = vol(x) - vol(b);
    assert!(
        (got - balance).abs() <= 1e-5,
        "volume moved {got}, the parts' {balance}"
    );
    [changes[0][0], changes[1][0]]
}
