// Written for solidcorex. Apache-2.0.
//! A cube in the void of a cube (issue 704): material, void and material again, one in the other, in every
//! order of the Booleans that make it, and its record written and read back.
//!
//! A cube of side 10 less one of side 6 about the same centre is `1000 - 216 = 784`, and with a cube of
//! side 2 in the middle of the void `784 + 8 = 792`.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_record::{Limits, decode, encode, read_text, write_text};
use scx_testkit::bodies::made::block;

const PROOFS: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The cube of side `side` about the origin.
fn cube(side: f64) -> Brep {
    let low = Point3::new(-side / 2.0, -side / 2.0, -side / 2.0);
    let frame = Frame::new(low, Vec3::Z, Vec3::X).unwrap();
    let size = [Length::from_mm(side); 3];
    block(&frame, size, &Document::default()).unwrap().body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Brep {
    with(proofs, |cx| boolean(a, b, op, cx)).unwrap().body
}

fn whole(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let budget = &mut Budget::unlimited();
    let v = volume(b, accuracy, &mut scratch, budget, &stop);
    v.unwrap().value
}

/// The volumes of the lumps of `b`, the least first, each measured as a body of its own.
fn lumps(b: &Brep) -> Vec<f64> {
    let doc = Document::default();
    let of = |r| whole(&b.part(&[r], &doc).unwrap().0);
    let mut all: Vec<f64> = b.lumps().map(of).collect();
    all.sort_by(f64::total_cmp);
    all
}

fn is_material(b: &Brep, x: f64) -> bool {
    let at = Point3::new(x, 0.1 * x, 0.2 * x);
    match classify_point(b, at, &mut Budget::unlimited(), &Stop::new()).unwrap() {
        PointClass::In(r) => b.region(r).unwrap().is_solid(),
        other => panic!("{x} is not in a region: {other:?}"),
    }
}

/// `b` passes the full check and has lumps of the volumes `want`, in `regions` regions, with material where
/// `inside` says.
fn right(b: &Brep, want: &[f64], regions: usize, inside: [bool; 4], what: &str) {
    for proofs in PROOFS {
        let found = with(proofs, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
        assert!(found.is_clean(), "{what}: {found:?}");
        assert_eq!(found.class, Class::Solid, "{what}");
    }
    let got = lumps(b);
    let near = |(g, w): (&f64, &f64)| (g - w).abs() <= 1e-9 * w;
    assert!(
        got.len() == want.len() && got.iter().zip(want).all(near),
        "{what}: {got:?}, want {want:?}"
    );
    let sum: f64 = want.iter().sum();
    assert!((whole(b) - sum).abs() <= 1e-9 * sum, "{what}: {}", whole(b));
    assert_eq!(b.regions().count(), regions, "{what}: the regions");
    // In the inner cube, in the void round it, in the wall, and outside.
    let found = [0.5, 2.0, 4.0, 6.0].map(|x| is_material(b, x));
    assert_eq!(found, inside, "{what}");
}

/// `b` written and read back, as bytes and as text: the same record again, and the body read back.
fn read_back(b: &Brep, what: &str) -> [Brep; 2] {
    let doc = Document::default();
    let (bytes, text) = (encode(b).unwrap(), write_text(b).unwrap());
    let of_bytes = decode(&bytes, &doc, Limits::default()).unwrap();
    let of_text = read_text(&text, &doc, Limits::default()).unwrap();
    for read in [&of_bytes, &of_text] {
        assert_eq!(encode(read).unwrap(), bytes, "{what}: the bytes");
        assert_eq!(write_text(read).unwrap(), text, "{what}: the text");
    }
    [of_bytes, of_text]
}

/// The hollow cube, 784, and the same with a cube in its void, 792: the inner one joined to the hollow one or
/// the other way round, or the void cut from the outer cube as the difference of the two inner cubes.
#[test]
fn a_cube_in_the_void_of_a_cube_is_792_in_every_order_and_reads_back() {
    let (outer, void, inner) = (cube(10.0), cube(6.0), cube(2.0));
    for proofs in PROOFS {
        let hollow = op(&outer, &void, BooleanOp::Subtract, proofs);
        let room = op(&void, &inner, BooleanOp::Subtract, proofs);
        let made = [
            (
                "inner to hollow",
                op(&hollow, &inner, BooleanOp::Union, proofs),
            ),
            (
                "hollow to inner",
                op(&inner, &hollow, BooleanOp::Union, proofs),
            ),
            (
                "the room cut out",
                op(&outer, &room, BooleanOp::Subtract, proofs),
            ),
        ];
        let what = format!("hollow, {proofs:?}");
        let empty = [false, false, true, false];
        right(&hollow, &[784.0], 3, empty, &what);
        for read in read_back(&hollow, &what) {
            right(&read, &[784.0], 3, empty, &format!("{what}, read"));
        }
        for (how, body) in made {
            let what = format!("{how}, {proofs:?}");
            let filled = [true, false, true, false];
            right(&body, &[8.0, 784.0], 4, filled, &what);
            for read in read_back(&body, &what) {
                right(&read, &[8.0, 784.0], 4, filled, &format!("{what}, read"));
                // The body read back is worked on as the one written: the inner cube taken out again.
                let out = op(&read, &inner, BooleanOp::Subtract, proofs);
                right(&out, &[784.0], 3, empty, &format!("{what}, taken out"));
            }
        }
    }
}
