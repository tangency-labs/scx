// Written for solidcorex. Apache-2.0.
//! Two cubes on one plate that touch each other along one upright edge (issue 704). The edge stands on the
//! plate's top, so the body is one solid, and the edge has four faces.
//!
//! The plate is 50 x 50 x 5 and each cube has the side 20: `12500 + 2 * 8000 = 28500`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Edge};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

const PROOFS: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn made(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = size.map(Length::from_mm);
    block(&frame, size, &Document::default()).unwrap().body
}

fn joined(a: &Brep, b: &Brep, proofs: Proofs) -> Brep {
    let made = with(proofs, |cx| boolean(a, b, BooleanOp::Union, cx));
    made.unwrap().body
}

/// The one body of the plate and the two cubes: its volume, its one lump, and its one edge of four faces from
/// the plate's top to the cubes' tops. The full check finds nothing.
fn right(b: &Brep, what: &str) {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let v = volume(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop);
    let v = v.unwrap().value;
    assert!((v - 28500.0).abs() <= 1e-9 * 28500.0, "{what}: {v}");
    assert_eq!(b.lumps().count(), 1, "{what}: the lumps");
    let four: Vec<Edge<'_>> = b.edges().filter(|e| e.fins().len() == 4).collect();
    assert_eq!(four.len(), 1, "{what}: the edges of four faces");
    let mut ends = [four[0].start(), four[0].end()];
    ends.sort_by(|a, b| a.point().z.total_cmp(&b.point().z));
    let at = ends.map(scx_brep::Vertex::point);
    let want = [5.0, 25.0].map(|z| Point3::new(25.0, 25.0, z));
    assert!(
        at.iter().zip(want).all(|(p, q)| p.distance(q) <= 1e-9),
        "{what}: {at:?}"
    );
    for proofs in PROOFS {
        let found = with(proofs, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
        assert!(found.is_clean(), "{what}: {found:?}");
        assert_eq!(found.class, Class::Solid, "{what}");
    }
}

/// Joined in every order of the three, two at a time, and with either one first.
#[test]
fn two_cubes_on_a_plate_with_one_edge_in_common_are_one_solid_in_every_order() {
    let parts = [
        ("plate", made([0.0; 3], [50.0, 50.0, 5.0])),
        ("cube a", made([5.0, 5.0, 5.0], [20.0; 3])),
        ("cube b", made([25.0, 25.0, 5.0], [20.0; 3])),
    ];
    for proofs in PROOFS {
        for order in [[0, 1, 2], [0, 2, 1], [1, 2, 0]] {
            let [(a, one), (b, two), (c, three)] = order.map(|i| (&parts[i].0, &parts[i].1));
            for [x, y] in [[one, two], [two, one]] {
                let pair = joined(x, y, proofs);
                for (how, [p, q]) in [("first", [&pair, three]), ("last", [three, &pair])] {
                    let what = format!("({a} and {b}) {how}, {c}, {proofs:?}");
                    right(&joined(p, q, proofs), &what);
                }
            }
        }
    }
}
