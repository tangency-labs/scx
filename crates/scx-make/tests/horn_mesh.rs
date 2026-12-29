// Written for solidcorex. Apache-2.0.
//! The mesh of a slender horn (PF11286): a loft from a circle of radius 10 through a second circle
//! to a point far aside. Toward the point the wall is thinner than the chord, so its two sheets lie
//! within one triangle's length of each other. And of a prism with one narrow bump in a side of 300
//! control points, whose shaping never ended by the same cause.
//!
//! Work and triangles are counted, not time.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::loft::{LoftEnd, Section, loft_to_point};
use scx_make::{Span, cone, cylinder, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment, nurbs_segments};
use scx_tess::{CurvedFaces, FaceModes, MeshTolerance, PlanStats, PlanarFaces, display_plan};
use scx_testkit::relations::{Map, moved, turned};

/// The smallest angle asked of a shaped mesh, 25 degrees.
const ANGLE: f64 = 25.0;

fn horn(r: f64) -> Brep {
    let doc = Document::default();
    let ring = |z: f64, r: f64| {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let circle = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
        Section::new(frame, vec![circle])
    };
    loft_to_point(
        &[ring(0.0, 10.0), ring(6.0, r)],
        Point3::new(40.0, 0.0, 12.0),
        LoftEnd::Free,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// A block `wide` by 10 by `high` whose far side is a cubic spline of 300 points in a line, the
/// middle one raised by 0.45.
fn bumped(wide: f64, high: f64) -> Brep {
    let doc = Document::default();
    let n = 300_u32;
    let points = (0..n)
        .map(|i| {
            let x = wide - wide * f64::from(i) / f64::from(n - 1);
            [x, if i == n / 2 { 10.45 } else { 10.0 }]
        })
        .collect();
    let mut knots = vec![0.0; 4];
    knots.extend((1..n - 3).map(|i| f64::from(i) / f64::from(n - 3)));
    knots.extend([1.0; 4]);
    let spline = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
    let mut outline = nurbs_segments(&spline).unwrap();
    let mut joins = vec![true; outline.len()];
    joins[0] = false;
    let corners = [(0.0, 10.0), (0.0, 0.0), (wide, 0.0), (wide, 10.0)];
    for w in corners.windows(2) {
        let at = |k: usize| Point2::new(w[k].0, w[k].1);
        outline.push(Segment::line(at(0), at(1)));
    }
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    extrude_joined(
        &region,
        &[joins],
        &Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        Span::new(Length::from_mm(0.0), Length::from_mm(high)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// What is asked of a mesh.
#[derive(Clone, Copy, Debug)]
enum Ask {
    /// The display's angle between normals, no smallest angle.
    Display,
    /// An export at a smallest angle whose curved faces are held to the chord alone and whose flat
    /// ones are filled with no point inside.
    Chord,
    /// The chord and the smallest angle [`ANGLE`] on every face.
    Shaped,
}

/// The triangles of `body`'s mesh, checked: every face meshed within `chord`, no more than `work`
/// spent, and the volume the triangles enclose within `chord` times their area of the body's. A
/// face left sharper than the angle asked says what limited it.
fn meshed(body: &Brep, ask: Ask, chord: f64, proofs: Proofs, work: u64) -> (usize, PlanStats) {
    let name = format!("{ask:?} {proofs:?} chord {chord}");
    let tolerance = match ask {
        Ask::Display => MeshTolerance::display(chord),
        Ask::Chord | Ask::Shaped => MeshTolerance::chord(chord),
    };
    let mut spec = tolerance
        .spec(scx_tess::extent(body), body.resolution())
        .unwrap();
    match ask {
        Ask::Display => {}
        Ask::Chord => {
            spec = spec
                .with_min_angle(ANGLE.to_radians())
                .unwrap()
                .with_faces(FaceModes {
                    planar: PlanarFaces::Compact,
                    curved: CurvedFaces::Chord,
                });
        }
        Ask::Shaped => spec = spec.with_min_angle(ANGLE.to_radians()).unwrap(),
    }
    let mut budget = Budget::new(work);
    let (plan, stats) = display_plan(body, &spec, proofs, &mut budget, &Stop::new())
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert!(plan.unmeshed.is_empty(), "{name}: {:?}", plan.unmeshed);
    let mesh = &plan.mesh;
    assert_eq!(mesh.chord_bound.len(), body.faces().count(), "{name}");
    for (face, sag) in &mesh.chord_bound {
        assert!(sag.mm() <= chord * (1.0 + 1e-9), "{name}: {face:?} {sag:?}");
    }
    for u in &stats.unshaped {
        assert!(!u.limits.is_empty(), "{name}: {u:?} says no limit");
    }
    let origin = mesh.positions[0];
    let (mut enclosed, mut area) = (0.0, 0.0);
    for t in &mesh.triangles {
        let [a, b, c] = t.map(|i| mesh.positions[i as usize] - origin);
        enclosed += a.dot(b.cross(c)) / 6.0;
        area += (b - a).cross(c - a).length() / 2.0;
    }
    let exact = volume(
        body,
        RelAccuracy::new(1e-8).unwrap(),
        &mut Scratch::default(),
        &mut Budget::new(1 << 30),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (enclosed - exact).abs() <= chord * area,
        "{name}: the mesh encloses {enclosed}, the body {exact}"
    );
    (mesh.triangles.len(), stats)
}

/// Without a smallest angle the whole wall is meshed under every mode. Its proof was refused near
/// the point: a point put inside a long triangle that folds leaves it as long.
#[test]
fn a_slender_horn_is_meshed_whole_under_every_mode() {
    for (r, chord) in [
        (3.0, 0.1),
        (3.0, 0.055),
        (3.0, 0.0134),
        (10.0, 0.055),
        (20.0, 0.055),
    ] {
        let body = horn(r);
        for proofs in [Proofs::Defer, Proofs::Sample, Proofs::Prove] {
            let (count, _) = meshed(&body, Ask::Display, chord, proofs, 1_500_000);
            let most = if proofs == Proofs::Prove {
                300_000
            } else {
                20_000
            };
            assert!(count <= most, "r {r} chord {chord} {proofs:?}: {count}");
        }
    }
}

/// The wall's two sheets shared a chord across the thin part, and the repair, which knew a chord by
/// its points' numbers, could not find one that ends at a point inside the face.
#[test]
fn a_chord_both_sheets_of_a_horn_share_is_split() {
    for chord in [0.0475, 0.055, 0.0675] {
        let body = horn(3.0);
        for proofs in [Proofs::Defer, Proofs::Sample] {
            let (count, _) = meshed(&body, Ask::Chord, chord, proofs, 100_000);
            assert!(count <= 10_000, "chord {chord} {proofs:?}: {count}");
        }
    }
}

/// Folds that multiply beside the point, each halved into more, are held to the rounds: the proof
/// ends far inside its budget, whether or not it gives the wall.
#[test]
fn folds_that_multiply_beside_a_point_end() {
    let body = horn(2.5);
    let spec = MeshTolerance::chord(0.0552)
        .spec(scx_tess::extent(&body), body.resolution())
        .unwrap()
        .with_faces(FaceModes {
            planar: PlanarFaces::Compact,
            curved: CurvedFaces::Chord,
        });
    let mut budget = Budget::new(1_000_000);
    display_plan(&body, &spec, Proofs::Prove, &mut budget, &Stop::new()).unwrap();
}

/// A smallest angle no triangle at the point can have ends the shaping by itself, far inside its
/// budget (at chord 0.055 the wall of radius 3 took over 100 000 points a round without end), and
/// the face says what limited it.
#[test]
fn shaping_a_slender_horn_ends_and_names_its_limit() {
    for (r, chord) in [
        (3.0, 0.1),
        (3.0, 0.055),
        (3.0, 0.0134),
        (10.0, 0.055),
        (20.0, 0.055),
    ] {
        let body = horn(r);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let (count, stats) = meshed(&body, Ask::Shaped, chord, proofs, 6_000_000);
            assert!(count <= 60_000, "r {r} chord {chord} {proofs:?}: {count}");
            assert!(!stats.unshaped.is_empty(), "r {r} chord {chord} {proofs:?}");
        }
    }
}

/// A section so small that the loft parts its wall into two that meet beside the point: one of them
/// had triangles from a seam point to its own copy across the face, and cut the seam for them in
/// every round.
#[test]
fn a_seam_joined_to_itself_across_a_thin_wall_is_parted_inside() {
    for r in [1.0, 2.0] {
        let (count, _) = meshed(&horn(r), Ask::Shaped, 0.1, Proofs::Sample, 5_000_000);
        assert!(count <= 20_000, "r {r}: {count}");
    }
}

/// The same horn far out and turned.
#[test]
fn a_slender_horn_moved_is_meshed_whole() {
    let far = Map {
        name: "far",
        affine: Affine::translation(Vec3::new(700.0, -450.0, 300.0)),
        scale: 1.0,
    };
    for map in [far, turned()] {
        let body = moved(&horn(3.0), &map).unwrap();
        for (ask, proofs, work) in [
            (Ask::Display, Proofs::Defer, 1_500_000),
            (Ask::Display, Proofs::Prove, 1_500_000),
            (Ask::Chord, Proofs::Sample, 1_500_000),
            (Ask::Shaped, Proofs::Sample, 2_000_000),
        ] {
            meshed(&body, ask, 0.055, proofs, work);
        }
    }
}

/// One narrow bump in a long side: the flips joined points across it, and shaping put points
/// between them without end. The one the unrestrained flips do bring to the angle keeps it.
#[test]
fn shaping_a_side_with_one_narrow_bump_ends() {
    for (wide, high, chord) in [(20.0, 3.0, 0.05), (20.0, 20.0, 0.05), (40.0, 2.0, 0.01)] {
        let body = bumped(wide, high);
        let (count, stats) = meshed(&body, Ask::Shaped, chord, Proofs::Sample, 2_000_000);
        assert!(count <= 10_000, "{wide} by {high}, {chord}: {count}");
        if chord < 0.05 {
            assert!(stats.unshaped.is_empty(), "{:?}", stats.unshaped);
        }
    }
}

/// A plain slender cone at the angle every export asks: its tip is thinner than the chord as the
/// horn's is. It did not end in 300 million units of work; now it takes a third of a million, and
/// the angle is out of reach at the tip alone.
#[test]
fn shaping_a_slender_cone_ends() {
    let doc = Document::default();
    let radii = [Length::from_mm(10.0), Length::from_mm(0.0)];
    let height = Length::from_mm(60.0);
    let body = cone(&Frame::WORLD, radii, height, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let (count, stats) = meshed(&body, Ask::Shaped, 0.06, proofs, 400_000);
        assert!(count <= 6_000, "{proofs:?}: {count}");
        let [u] = stats.unshaped.as_slice() else {
            panic!("{proofs:?}: {:?}", stats.unshaped);
        };
        assert!(!u.limits.is_empty(), "{u:?}");
    }
}

/// A cylinder no wider than four chords: its first triangles join its sides, and points put in one
/// beside another part them, nine deep. It is not taken for a face whose flips never settle, and
/// reaches 30 degrees everywhere.
#[test]
fn a_thin_cylinder_whose_triangles_join_its_sides_reaches_its_angle() {
    let doc = Document::default();
    let (radius, height) = (Length::from_mm(1.0), Length::from_mm(30.0));
    let cx = &mut PlainCx::new();
    let body = cylinder(&Frame::WORLD, radius, height, &mut cx.cx(&doc))
        .unwrap()
        .body;
    let spec = MeshTolerance::chord(0.5)
        .spec(scx_tess::extent(&body), body.resolution())
        .unwrap()
        .with_min_angle(30.0_f64.to_radians())
        .unwrap();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let mut budget = Budget::new(100_000);
        let (plan, stats) = display_plan(&body, &spec, proofs, &mut budget, &Stop::new()).unwrap();
        assert!(plan.unmeshed.is_empty(), "{proofs:?}: {:?}", plan.unmeshed);
        assert!(
            stats.unshaped.is_empty(),
            "{proofs:?}: {:?}",
            stats.unshaped
        );
    }
}
