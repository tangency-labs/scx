// Written for solidcorex. Apache-2.0.
//! A revolved arc whose circle touches the axis inside the arc (PF1273 part 2): scx splits it
//! at the touch, which is a pole vertex of both halves, as every scx pole is (a vertex with
//! each face's own collapsed edge there).
//!
//! **The pin.** It turns the arc to one horn-torus wall holding the pole inside its face:
//! `[faces, edges, vertices]` of the half disc below are `[2, 4, 2]` for a whole turn and
//! `[5, 8, 5]` for a quarter turn. scx gives `[3, 7, 3]` and `[5, 10, 5]`: the same solid,
//! with the pole a vertex (ruled 12-06 a representation difference, not adopted).
//!
//! **Truth.** Pappus: the half disc of radius 2 about `(2, 0)` left of `x = 2` has area
//! `2 pi` and centroid `x = 2 - 8 / (3 pi)`. A box through the pole meets it, and the union
//! and the intersection hold the two volumes between them.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Finding, Scope};
use scx_make::{Turn, Wall, block, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

fn frame() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The half disc of radius 2 about `(2, 0)` left of `x = 2`, its arc through the axis at the
/// origin, drawn either way round.
fn half_disc(sense: Sense) -> Region {
    let p = Point2::new;
    let (top, bottom) = (p(2.0, 2.0), p(2.0, -2.0));
    let segs = if sense == Sense::Forward {
        vec![
            Segment::arc(p(2.0, 0.0), top, bottom, Sense::Forward),
            Segment::line(bottom, top),
        ]
    } else {
        vec![
            Segment::line(top, bottom),
            Segment::arc(p(2.0, 0.0), bottom, top, Sense::Reversed),
        ]
    };
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

/// Sound: the contract passes (a pinch at a pole is a contact it allows, as a horn torus's,
/// `scx-check` tests/horn.rs), the oracle finds nothing, and the check names nothing but the
/// pinch at the pole, if the body still has it.
fn clean(b: &Brep) {
    let doc = Document::default();
    scx_check::contract(b, &mut PlainCx::new().cx(&doc), Contacts::Refused)
        .unwrap_or_else(|e| panic!("contract {e:?}"));
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.undecided.is_empty(), "{found:?}");
    for f in &found.list {
        let Finding::VertexNotManifold { vertex, pieces: 2 } = *f else {
            panic!("{found:?}");
        };
        assert!(
            b.vertex(vertex).unwrap().point().distance(Point3::ORIGIN) <= 1e-12,
            "{f:?}"
        );
    }
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

/// The half disc turned by `angle` (Pappus).
fn pappus(angle: f64) -> f64 {
    angle * (2.0 - 8.0 / (3.0 * PI)) * TAU
}

#[test]
fn an_arc_touching_the_axis_inside_itself_is_split_at_the_pole() {
    let quarter = Turn::Partial {
        from: 0.0,
        to: FRAC_PI_2,
    };
    for sense in [Sense::Forward, Sense::Reversed] {
        for (turn, angle, want) in [
            (Turn::Full, TAU, [3, 7, 3]),
            (quarter, FRAC_PI_2, [5, 10, 5]),
        ] {
            let m = revolve(
                &half_disc(sense),
                &frame(),
                turn,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap();
            clean(&m.body);
            assert_eq!(counts(&m.body), want, "{sense:?} {turn:?}");
            let v = volume(&m.body);
            let truth = pappus(angle);
            assert!((v - truth).abs() <= 1e-9 * truth, "{v} against {truth}");
            // the arc's wall is split, the line's is one face
            let walls = &m.faces.walls[0];
            assert_eq!(
                walls
                    .iter()
                    .filter(|w| matches!(w, Wall::Split { .. }))
                    .count(),
                1,
                "{walls:?}"
            );
            assert!(
                m.body
                    .vertices()
                    .any(|v| v.point().distance(Point3::ORIGIN) <= 1e-12),
                "a vertex at the pole"
            );
        }
    }
}

/// A box through the pole: the union and the intersection are sound and hold the two volumes
/// between them, and the box takes the pole's neighbourhood out of the difference.
#[test]
fn a_box_through_the_pole_meets_the_split_walls() {
    let doc = Document::default();
    let turned = revolve(
        &half_disc(Sense::Forward),
        &frame(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let corner = Frame::new(
        Point3::new(-0.5, -0.5, -0.5),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cube = block(
        &corner,
        [Length::from_mm(1.0); 3],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let run = |op| {
        let b = boolean(&turned, &cube, op, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
            .body;
        clean(&b);
        volume(&b)
    };
    let (union, common, cut) = (
        run(BooleanOp::Union),
        run(BooleanOp::Intersect),
        run(BooleanOp::Subtract),
    );
    let (a, b) = (pappus(TAU), 1.0);
    assert!(
        (union + common - a - b).abs() <= 1e-8 * a,
        "{union} + {common} against {a} + {b}"
    );
    assert!(
        (cut + common - a).abs() <= 1e-8 * a,
        "{cut} + {common} against {a}"
    );
    assert!(common > 0.0 && common < b);
}

/// A whole circle touching the axis sweeps the same horn torus wherever its seam lies (the
/// pin's `full_tangent_circle_revolve_is_independent_of_profile_seam`, solidcore#27744 from
/// SolidCraft#24225; scx seams a whole touching circle at the touch, so its one wall has the
/// pole on its boundary). Circles of radius 10 about `(c, 15.91)`: touching the axis on
/// either side, a hair off it (within the resolution, so touching) and 0.01 off it (a ring
/// torus); seams along the radius either way and along the axis. Truth: Pappus,
/// `2 pi^2 |c| r^2`.
#[test]
fn a_whole_circle_touching_the_axis_sweeps_one_torus_whatever_its_seam() {
    let r = 10.0;
    let up = UnitVec2::Y;
    let (right, left) = (UnitVec2::X, UnitVec2::X.perp().perp());
    for (c, seam) in [
        (-10.0, right),
        (10.01, right),
        (10.0, left),
        (10.0, right),
        (10.0, up),
        (10.000_000_000_1, right),
    ] {
        let what = format!("centre {c}, seam {seam:?}");
        let circle = Segment::circle_from(Point2::new(c, 15.91), r, seam, Sense::Forward);
        let region = Region::new(vec![circle], vec![], Document::default().resolution()).unwrap();
        let m = revolve(
            &region,
            &frame(),
            Turn::Full,
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let doc = Document::default();
        scx_check::contract(&m.body, &mut PlainCx::new().cx(&doc), Contacts::Refused)
            .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
        let found = scx_check::check(&m.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(found.undecided.is_empty(), "{what}: {found:?}");
        for f in &found.list {
            assert!(
                matches!(f, Finding::VertexNotManifold { pieces: 2, .. }),
                "{what}: {found:?}"
            );
        }
        assert_eq!(m.body.regions().len(), 2, "{what}: one solid and the void");
        let v = volume(&m.body);
        let truth = 2.0 * PI * PI * c.abs() * r * r;
        assert!(
            (v - truth).abs() <= 1e-9 * truth,
            "{what}: {v} against {truth}"
        );
    }
}

/// Truth row (PF7171): a spindle, the arc from (0, -10) through (3, 0) to (0, 10) turned about
/// the line between its ends, is meshed whole under the display angle, its edges with it. Its
/// wall is a revolution held with a fitted net, so its two tips are the wall's own poles; they
/// were not read there, no box beside a tip had a bound on the normal's turn, and the wall was
/// refused ("no curvature bound for a procedural surface face"). Volume: two of the arc's
/// halves, `2 pi (r^2 h - h^3 / 3 - d (h sqrt(r^2 - h^2) + r^2 asin(h / r)) + d^2 h)`.
#[test]
fn a_wall_that_closes_on_its_axis_at_both_ends_is_meshed_under_the_angle() {
    let p = Point2::new;
    // the circle through the three points: its centre on the far side of the axis
    let (d, h) = (91.0 / 6.0, 10.0);
    let r = d + 3.0;
    let segs = vec![
        Segment::arc(p(-d, 0.0), p(0.0, -h), p(0.0, h), Sense::Forward),
        Segment::line(p(0.0, h), p(0.0, -h)),
    ];
    let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    let doc = Document::default();
    let body = revolve(&region, &frame(), Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let root = (r * r - h * h).sqrt();
    let half = r * r * h - h * h * h / 3.0 - d * (h * root + r * r * (h / r).asin()) + d * d * h;
    let truth = TAU * half;
    assert!((volume(&body) - truth).abs() <= 1e-8 * truth);
    let size = scx_tess::extent(&body);
    let angle = scx_tess::MeshTolerance::display_of(size).angle.unwrap();
    // the display's spec, and each edge alone under a chord and the angle with no floor under it
    // (how an application lists a body's edges)
    let mut bad = Vec::new();
    for chord in [size * 1e-3, 1e-3, 1e-4] {
        let spec = scx_tess::TessSpec::new(Length::from_mm(chord), body.resolution())
            .unwrap()
            .with_angle(angle)
            .unwrap();
        for e in body.edges() {
            let got = scx_tess::sample_edge(e, &spec, &mut Budget::unlimited(), &Stop::new());
            if let Err(x) = got {
                bad.push(format!("edge {chord} {x}"));
            }
        }
        match scx_tess::plan(&body, &spec, &mut Budget::unlimited(), &Stop::new()) {
            Ok((_, st)) if st.unmeshed.is_empty() => {}
            Ok((_, st)) => bad.push(format!("mesh {chord} {:?}", st.unmeshed)),
            Err(x) => bad.push(format!("mesh {chord} {x}")),
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
    let spec = scx_tess::MeshTolerance::display_of(size)
        .spec(size, body.resolution())
        .unwrap();
    let (mesh, stats) =
        scx_tess::plan(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    let mesh = scx_testkit::mesh::Mesh {
        vertices: mesh.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
        triangles: mesh.triangles,
    };
    let bad = scx_testkit::mesh::violations(&mesh, scx_testkit::mesh::Limits::default());
    assert!(bad.is_empty(), "{bad:?}");
}
