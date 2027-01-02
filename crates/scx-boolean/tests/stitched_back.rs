// Written for solidcorex. Apache-2.0.
//! Boolean results taken apart into one sheet per face and stitched back (74 §4.4, ST4),
//! judged against the closed-form solid and against themselves in any sheet order.
//!
//! Moved here from scx-stitch's `tests/truth.rs` (PF1304, 12-07): scx-stitch sits below
//! scx-boolean in layers.txt, so its tests may not build operands with the Boolean. The
//! assertions are the same; `permuted_sheets_give_the_same_bits_for_every_recipe` keeps
//! the testkit recipes there and the Boolean union's case is
//! `permuted_sheets_of_a_boolean_union_give_the_same_bits` here.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceSide};
use scx_check::{Contacts, contract};
use scx_mass::{RelAccuracy, area, outward, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{StitchError, Stitched, Want, stitch};
use scx_testkit::bodies::{Kind, generate, made};
use scx_testkit::relations::explode;

/// The unit block scaled to `side` and moved to `lo` on each axis.
fn cube(lo: f64, side: f64) -> Brep {
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let doc = Document::default();
    d.transform(
        &Affine::uniform_scaling(Point3::ORIGIN, side).unwrap(),
        &doc,
    )
    .unwrap();
    d.transform(&Affine::translation(Vec3::new(lo, lo, lo)), &doc)
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn boolean_of(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

fn run(sheets: &[&Brep]) -> Result<Stitched, StitchError> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    stitch(sheets, Want::Solid, &mut cx)
}

/// Shells, faces, edges and vertices.
fn counts(b: &Brep) -> [usize; 4] {
    [
        b.shells().count(),
        b.faces().count(),
        b.edges().count(),
        b.vertices().count(),
    ]
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn surface_area(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: {got}, want {want}"
    );
}

/// `body` taken apart and stitched back is the same solid: the counts, the volume and
/// the area (`truth`, closed form, and the body's own), the outward certificate and the
/// check's contract.
fn same_solid(body: &Brep, truth: (f64, f64), what: &str) {
    let sheets = explode(body).unwrap();
    let refs: Vec<&Brep> = sheets.iter().collect();
    let out = run(&refs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let b = out.done.body;
    assert_eq!(counts(&b), counts(body), "{what}: counts");
    assert_eq!(
        b.regions().count(),
        body.regions().count(),
        "{what}: regions"
    );
    assert!(out.report.left.is_empty(), "{what}: {:?}", out.report.left);
    close(vol(&b), vol(body), what);
    close(surface_area(&b), surface_area(body), what);
    close(vol(&b), truth.0, what);
    close(surface_area(&b), truth.1, what);
    outward(
        &b,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    contract(&b, &mut cx, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e:?}"));
}

#[test]
fn exploded_boolean_results_are_the_same_solid() {
    // Unit cubes: [0,1]^3 and [1/2,3/2]^3 overlap in an eighth.
    let (a, b) = (cube(0.0, 1.0), cube(0.5, 1.0));
    let union = boolean_of(&a, &b, BooleanOp::Union);
    let cut = boolean_of(&a, &b, BooleanOp::Subtract);
    let both = boolean_of(&a, &b, BooleanOp::Intersect);
    // The L-shaped difference has the cube's area: the notch swaps three faces for three.
    same_solid(&union, (1.875, 6.0 + 6.0 - 1.5), "union");
    same_solid(&cut, (0.875, 6.0), "difference");
    same_solid(&both, (0.125, 1.5), "intersection");
    // A cube less a smaller cube cutting through a corner, then a cylinder of faces.
    let small = cube(0.75, 0.5);
    let notched = boolean_of(&a, &small, BooleanOp::Subtract);
    same_solid(&notched, (1.0 - 0.015_625, 6.0), "notched");
}

type Key = Vec<String>;

/// The body's geometry as sorted text, which holds every float to its bits (`Debug` prints
/// the shortest text that reads back as the same float) and no id.
fn geometry(b: &Brep) -> (Key, Key, Key) {
    let pt = |v: scx_brep::VertexId| format!("{:?}", b.vertex(v).unwrap().record());
    let mut vs: Key = b.vertices().map(|v| format!("{:?}", v.record())).collect();
    let edge = |e: scx_brep::EdgeId| {
        let g = b.edge(e).unwrap().geometry().clone();
        format!(
            "{:?} {:?} {}|{}",
            g.shape,
            g.accuracy,
            pt(g.ends[0]),
            pt(g.ends[1])
        )
    };
    let mut es: Key = b.edges().map(|e| edge(e.id())).collect();
    let mut fs: Key = b
        .faces()
        .map(|f| {
            let mut uses: Vec<String> = f
                .uses()
                .map(|u| format!("{} {:?}", edge(u.edge().id()), u.sense()))
                .collect();
            uses.sort();
            let side = |s| f.shell(s).region().is_solid();
            format!(
                "{:?} {} {}{} {uses:?}",
                f.record().surface,
                f.record().loops.len(),
                u8::from(side(FaceSide::Back)),
                u8::from(side(FaceSide::Front)),
            )
        })
        .collect();
    vs.sort();
    es.sort();
    fs.sort();
    (vs, es, fs)
}

/// A deterministic shuffle of `0..n`.
fn shuffled(n: usize, mut seed: u64) -> Vec<usize> {
    let mut v: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let j = usize::try_from(seed >> 33).unwrap() % (i + 1);
        v.swap(i, j);
    }
    v
}

/// A box whose side lies on the wall of the box it is in: its faces and the outer one's don't bound
/// the open pocket, whose outer face has a hole, so the stitch refuses (issue 3746). The Boolean
/// makes it: 1000 - 216, the holed face among the outer six and five in the pocket.
#[test]
fn a_pocket_the_stitch_refuses_is_open_by_the_boolean() {
    let doc = Document::default();
    let at = |o: [f64; 3], side: f64| {
        let f = Frame::new(Point3::from_array(o), Vec3::Z, Vec3::X).unwrap();
        let size = [Length::from_mm(side); 3];
        made::block(&f, size, &doc).unwrap().body
    };
    let (outer, inner) = (at([0.0; 3], 10.0), at([4.0, 2.0, 2.0], 6.0));
    let sheets: Vec<Brep> = [&outer, &inner]
        .iter()
        .flat_map(|b| explode(b).unwrap())
        .collect();
    let e = run(&sheets.iter().collect::<Vec<_>>()).unwrap_err();
    assert!(e.to_string().contains("Boolean"), "{e}");

    let pocket = boolean_of(&outer, &inner, BooleanOp::Subtract);
    assert_eq!(pocket.faces().count(), 11);
    assert!((vol(&pocket) - 784.0).abs() < 1e-9, "{}", vol(&pocket));
    let mut plain = PlainCx::new();
    let found = scx_check::check(&pocket, &mut plain.cx(&doc), scx_check::Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
}

#[test]
fn permuted_sheets_of_a_boolean_union_give_the_same_bits() {
    let (a, b) = (cube(0.0, 1.0), cube(0.5, 1.0));
    let body = boolean_of(&a, &b, BooleanOp::Union);
    let sheets = explode(&body).unwrap();
    let refs: Vec<&Brep> = sheets.iter().collect();
    let first = run(&refs).unwrap();
    let want = geometry(&first.done.body);
    let want_gaps = first.report.joined.len();
    let n = sheets.len();
    let mut orders = vec![(0..n).rev().collect::<Vec<_>>()];
    orders.extend((1..=5).map(|s| shuffled(n, s)));
    for order in orders {
        let ordered: Vec<&Brep> = order.iter().map(|&i| &sheets[i]).collect();
        let out = run(&ordered).unwrap();
        assert_eq!(geometry(&out.done.body), want, "order {order:?}");
        assert_eq!(out.report.joined.len(), want_gaps);
        assert_eq!(out.report.identified.len(), first.report.identified.len());
    }
}
