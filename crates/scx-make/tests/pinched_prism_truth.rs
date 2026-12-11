// Written for solidcorex. Apache-2.0.
//! The prism of a pinched profile (PF1155, PF75 #24571, built under PF1656's route): a
//! 40 x 20 rectangle less two r 5 discs, each touching a short side from inside, read by
//! `find_profiles` and extruded 10. The solid touches itself along each touch line, where
//! scx keeps one edge of four fins (BO31, brep slice 20). Checked against truths beyond the
//! counts and volume `profile_pinches` reads:
//! - the body contract: `Contacts::Radial` proves it; the manifold-only default refuses it by
//!   name at a touch edge, and the edges of more than two fins are exactly the touch lines;
//! - the relation to the Boolean: the rectangle's prism less the two discs' prisms
//!   (`scx_boolean`) opens each wall pinched at a touch line (PF2786): a manifold within its
//!   recorded bound of the same volume, where the prism keeps the four-fin edges;
//! - `classify_point` in each cusp, past the zone: material beside the circle, void inside
//!   it, and the touch line on the body's boundary;
//! - the tessellation's volume within the chord's bound of the closed form, and the mesh
//!   valid with only the touch lines' sides pinched.
//!
//! The closed form: `h (w l - 2 pi r^2)`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_bodyq::PointClass;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::{Breach, Contacts, ContractError};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, find_profiles};
use scx_testkit::mesh as oracle;

const W: f64 = 40.0;
const L: f64 = 20.0;
const R: f64 = 5.0;
const H: f64 = 10.0;

fn doc() -> Document {
    Document::default()
}

fn flat() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn prism(region: &Region) -> Brep {
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(H));
    extrude(region, &flat(), span, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The closed form: the rectangle's area less the two discs', times the height.
fn exact() -> f64 {
    H * (W * L - 2.0 * PI * R * R)
}

/// The two touch points, where the circles meet the short sides.
fn touches() -> [Point2; 2] {
    [Point2::new(0.0, 0.5 * L), Point2::new(W, 0.5 * L)]
}

/// The drawing: the rectangle's sides, each short side split at its touch point, and the two
/// circles, turning `sense`.
fn drawing(sense: Sense) -> Vec<Segment> {
    let l = |a: [f64; 2], b: [f64; 2]| Segment::line(Point2::from(a), Point2::from(b));
    let y = 0.5 * L;
    vec![
        l([0.0, 0.0], [W, 0.0]),
        l([W, 0.0], [W, y]),
        l([W, y], [W, L]),
        l([W, L], [0.0, L]),
        l([0.0, L], [0.0, y]),
        l([0.0, y], [0.0, 0.0]),
        Segment::circle(Point2::new(R, y), R, sense),
        Segment::circle(Point2::new(W - R, y), R, sense),
    ]
}

/// The pinched profile `find_profiles` reads from the drawing: the rectangle with the two
/// circles as holes, pinched at both touch points.
fn pinched(sense: Sense) -> Region {
    let found = find_profiles(
        &drawing(sense),
        doc().resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(found.profiles.len(), 3, "the frame and each disc");
    let mut with: Vec<_> = found
        .profiles
        .into_iter()
        .filter(|p| !p.region.pinches().is_empty())
        .collect();
    assert_eq!(with.len(), 1);
    let region = with.remove(0).region;
    assert_eq!(region.holes().len(), 2);
    let mut at = region.pinches().to_vec();
    at.sort_by(|a, b| a.x.total_cmp(&b.x));
    assert_eq!(at, touches());
    region
}

fn volume(b: &Brep) -> f64 {
    let spec = scx_mass::MassSpec::new(scx_mass::RelAccuracy::new(1e-10).unwrap());
    scx_mass::mass(
        b,
        &spec,
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
    .abs()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The edges of more than two fins, each with its fin count and its two end points, lower first, ordered by `x`.
fn radial_lines(b: &Brep) -> Vec<(usize, [Point3; 2])> {
    let mut out: Vec<_> = b
        .edges()
        .filter(|e| e.fins().len() > 2)
        .map(|e| {
            let [p, q] = e.ends().map(|v| b.vertex(v).unwrap().point());
            let ends = if p.z <= q.z { [p, q] } else { [q, p] };
            (e.fins().len(), ends)
        })
        .collect();
    out.sort_by(|a, b| a.1[0].x.total_cmp(&b.1[0].x));
    out
}

/// The touch lines: from each touch point on the base to the same point on the top.
fn touch_lines() -> Vec<(usize, [Point3; 2])> {
    touches()
        .iter()
        .map(|t| (4, [Point3::new(t.x, t.y, 0.0), Point3::new(t.x, t.y, H)]))
        .collect()
}

#[test]
fn a_pinched_prism_is_proved_with_radial_contacts_and_refused_without() {
    for sense in [Sense::Forward, Sense::Reversed] {
        let body = prism(&pinched(sense));
        assert_eq!(radial_lines(&body), touch_lines(), "{sense:?}");
        let (mut p, d) = (PlainCx::new(), doc());
        let mut cx = p.cx(&d);
        let proved = scx_check::contract(&body, &mut cx, Contacts::Radial).unwrap();
        // The proved enclosure of the solid's volume holds the closed form.
        let v = proved.volume();
        assert!(v.lo <= exact() && exact() <= v.hi, "{v:?}");
        let fours: Vec<_> = body
            .edges()
            .filter(|e| e.fins().len() == 4)
            .map(scx_brep::Edge::id)
            .collect();
        match scx_check::contract(&body, &mut cx, Contacts::Refused) {
            Err(ContractError::Broken(Breach::NonManifoldEdge { edge, fins: 4 })) => {
                assert!(fours.contains(&edge), "{edge:?} not a touch edge");
            }
            other => panic!("{sense:?}: {other:?}"),
        }
    }
}

#[test]
fn a_pinched_prism_is_the_rectangles_prism_less_the_discs_prisms() {
    let doc = doc();
    let res = doc.resolution();
    let rect = Region::new(
        vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(W, 0.0)),
            Segment::line(Point2::new(W, 0.0), Point2::new(W, L)),
            Segment::line(Point2::new(W, L), Point2::new(0.0, L)),
            Segment::line(Point2::new(0.0, L), Point2::new(0.0, 0.0)),
        ],
        Vec::new(),
        res,
    )
    .unwrap();
    let disc = |c: Point2| {
        Region::new(vec![Segment::circle(c, R, Sense::Forward)], Vec::new(), res).unwrap()
    };
    // The discs' prisms run past both caps, so only the side walls touch.
    let tall = |region: &Region| {
        let span = Span::new(Length::from_mm(-1.0), Length::from_mm(H + 1.0));
        extrude(region, &flat(), span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let mut cut = prism(&rect);
    for c in [Point2::new(R, 0.5 * L), Point2::new(W - R, 0.5 * L)] {
        cut = boolean(
            &cut,
            &tall(&disc(c)),
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
    }
    let made = prism(&pinched(Sense::Forward));
    let (vc, vm) = (volume(&cut), volume(&made));
    // The Boolean opens each wall pinched between a disc's void and the outside (PF2786,
    // Brett's sub-resolution ruling 12-10 (a), (b)): a manifold, each mouth recorded, the
    // volume within the records' bound of the closed form. The prism keeps the profile's
    // touch lines (four fins).
    let bound: f64 = cut.removed().iter().map(|r| r.bound).sum();
    assert_eq!(cut.removed().len(), 2, "{:?}", cut.removed());
    assert!(
        cut.removed()
            .iter()
            .all(|r| r.how == scx_brep::op::Removal::Opened)
    );
    assert!(
        (vc - exact()).abs() <= bound + 1e-9 * exact(),
        "Boolean {vc} within {bound}"
    );
    assert!(rel(vm, exact()) < 1e-9, "prism {vm}");
    assert!(radial_lines(&cut).is_empty(), "the Boolean's contacts");
    assert!(cut.edges().all(|e| e.fins().len() == 2));
    assert_eq!(radial_lines(&made), touch_lines(), "the prism's contacts");
}

#[test]
fn a_point_in_a_cusp_of_a_pinched_prism_is_classified_past_the_zone() {
    let body = prism(&pinched(Sense::Forward));
    let zone = doc().resolution().zone().mm();
    let class = |p: Point3| {
        scx_bodyq::classify_point(&body, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    let solid = |p: Point3| match class(p) {
        PointClass::In(r) => body.region(r).unwrap().is_solid(),
        other => panic!("{p:?}: {other:?}"),
    };
    let z = 0.5 * H;
    // Ten zones in from the side, the circle stands sqrt(2 r d - d^2) off the touch line
    // (about 0.0316 for a zone of 1e-5): material beyond twice that, void within half.
    let d = 10.0 * zone;
    let half = (2.0 * R * d - d * d).sqrt();
    for x in [d, W - d] {
        for s in [-1.0, 1.0] {
            let y = 0.5 * L + s * 2.0 * half;
            assert!(solid(Point3::new(x, y, z)), "material at {x}, {y}");
            let y = 0.5 * L + s * 0.5 * half;
            assert!(!solid(Point3::new(x, y, z)), "void at {x}, {y}");
        }
    }
    for t in touches() {
        match class(Point3::new(t.x, t.y, z)) {
            PointClass::On(scx_brep::Entity::Edge(e)) => {
                assert_eq!(body.edge(e).unwrap().fins().len(), 4);
            }
            other => panic!("touch line: {other:?}"),
        }
    }
}

#[test]
fn a_pinched_prism_meshes_to_its_volume_with_only_the_touch_lines_pinched() {
    let body = prism(&pinched(Sense::Forward));
    let res = doc().resolution();
    for chord in [1e-2, 1e-1, 1.0] {
        let spec = scx_tess::TessSpec::new(Length::from_mm(chord), res).unwrap();
        let m = scx_tess::tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("{chord}: {e}"));
        let m = oracle::Mesh {
            vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: m.triangles,
        };
        // The mesh's vertices on the touch lines, base and top paired by position.
        let at = |q: [f64; 3]| -> Vec<u32> {
            (0..m.vertices.len())
                .filter(|&i| m.vertices[i] == q)
                .map(|i| u32::try_from(i).unwrap())
                .collect()
        };
        let mut pinched = Vec::new();
        for t in touches() {
            let (lo, hi) = (at([t.x, t.y, 0.0]), at([t.x, t.y, H]));
            assert_eq!((lo.len(), hi.len()), (1, 1), "{chord}: one vertex each end");
            pinched.push([lo[0], hi[0]]);
        }
        let bad = oracle::pinched_violations(&m, &pinched, oracle::Limits::default());
        assert!(bad.is_empty(), "{chord}: {bad:?}");
        let gap = oracle::volume_gap(&m, exact(), oracle::chord_bound(chord, m.area()));
        assert!(gap.holds(), "{chord}: {gap:?}");
    }
}
