// Written for solidcorex. Apache-2.0.
//! Closed bodies taken apart into their faces and stitched, all of them at once, where they stand
//! flush against each other (issue #3701): faces of both leave one line alike, so no radial order
//! is proved there. Each body comes back a solid of its own. The volumes are the boxes' and the
//! cylinders', by hand.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, Origin, RegionId, Vertex};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{
    Left, NestingPending, SolidFault, StitchError, StitchRefusal, StitchUnsupported, Stitched,
    Want, gather, sew, stitch, stitch_within,
};
use scx_surface::Surface;
use scx_testkit::bodies::made;

mod common;

use common::{explode, refs, regions, vol};

/// A box: its least corner and its sizes.
type Block = ([f64; 3], [f64; 3]);

const LOWER: Block = ([0.0, 0.0, 0.0], [20.0, 20.0, 10.0]);

fn block((at, size): Block) -> Brep {
    let frame = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    made::block(&frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn volume((_, [x, y, z]): &Block) -> f64 {
    x * y * z
}

fn stitched(sheets: &[&Brep], want: Want, proofs: Proofs) -> Result<Stitched, StitchError> {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    stitch(
        sheets,
        want,
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
}

/// The sheet and the entity `e` names as run through by another body, where it says that.
fn crossing(e: &StitchError) -> Option<(usize, Entity)> {
    match e {
        StitchError::Refused(StitchRefusal::NotSolid {
            operand,
            at,
            why: SolidFault::Crossing,
        }) => Some((operand.index(), *at)),
        _ => None,
    }
}

/// Each solid of `b` as a body of its own ([`Brep::part`]).
fn solids(b: &Brep) -> Vec<Brep> {
    let doc = Document::default();
    b.lumps().map(|r| b.part(&[r], &doc).unwrap().0).collect()
}

/// The box `b` as its least corner and sizes.
fn extent(b: &Brep) -> Block {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in b.vertices().map(Vertex::point) {
        for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
            (lo[k], hi[k]) = (lo[k].min(x), hi[k].max(x));
        }
    }
    (lo, [0, 1, 2].map(|k| hi[k] - lo[k]))
}

/// `sheets` stitched, for both wants and both kinds of proof, are `count` closed solids of `want`
/// mm³ together, no edge left open and each edge of two faces, and every solid by itself passes the
/// full check. Its solids are returned, for each of the four.
fn closes(sheets: &[&Brep], count: usize, want: f64, edges: usize, what: &str) -> Vec<Vec<Brep>> {
    let mut made = Vec::new();
    for ask in [Want::Closed, Want::Solid] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = stitched(sheets, ask, proofs)
                .unwrap_or_else(|e| panic!("{what} {ask:?} {proofs:?}: {e}"));
            let b = &got.done.body;
            assert!(got.report.left.is_empty(), "{what}: {:?}", got.report.left);
            assert_eq!(regions(b), (count, 0), "{what} {ask:?} {proofs:?}");
            assert!(b.edges().all(|e| e.fins().len() == 2), "{what}");
            assert_eq!(b.edges().count(), edges, "{what} {ask:?} {proofs:?}");
            assert!((vol(b) - want).abs() < 1e-9 * want, "{what}: {}", vol(b));
            let each = solids(b);
            for s in &each {
                let doc = Document::default();
                let found = scx_check::check(s, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
                let (list, open) = (&found.list, &found.undecided);
                assert!(found.is_clean(), "{what}: {list:?} {open:?}");
            }
            made.push(each);
        }
    }
    made
}

/// `given`, each taken apart into its six faces, come back as they were, for the faces in several
/// orders and some of them turned over.
fn come_back(given: &[Block], what: &str) {
    let mut want = given.to_vec();
    want.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let all: f64 = given.iter().map(volume).sum();
    for turned in 0..3 {
        let sheets: Vec<Brep> = given
            .iter()
            .flat_map(|&b| explode(&block(b), |f| turned > 0 && f.index() % 3 < turned))
            .collect();
        let n = sheets.len();
        // each step has no factor in common with the count, so it takes every face once
        for (from, step) in [(0, 1), (n - 1, n - 1), (5, n / 2 + 1 + (n / 2) % 2), (7, 1)] {
            let order: Vec<&Brep> = (0..n).map(|k| &sheets[(from + k * step) % n]).collect();
            let what = format!("{what}, turned {turned}, from {from} by {step}");
            for each in closes(&order, given.len(), all, 12 * given.len(), &what) {
                let mut got: Vec<Block> = each.iter().map(extent).collect();
                got.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let numbers = |bs: &[Block]| -> Vec<f64> {
                    bs.iter()
                        .flat_map(|(at, size)| [*at, *size])
                        .flatten()
                        .collect()
                };
                let (a, b) = (numbers(&got), numbers(&want));
                assert_eq!(a.len(), b.len(), "{what}");
                let near = a.iter().zip(&b).all(|(x, y)| (x - y).abs() < 1e-9);
                assert!(near, "{what}: {got:?}");
                for (b, of) in each.iter().map(|b| (b, extent(b))) {
                    assert!(
                        (vol(b) - volume(&of)).abs() < 1e-9 * all,
                        "{what}: {}",
                        vol(b)
                    );
                }
            }
        }
    }
}

/// The table of the issue: a box on the lower one, or beside it, with one or more sides flush.
#[test]
fn a_box_flush_with_another_comes_back_as_a_solid_of_its_own() {
    for (at, size, what) in [
        ([5.0, 5.0, 10.0], [10.0, 10.0, 10.0], "inside the edges"),
        (
            [5.0, 0.001, 10.0],
            [10.0, 10.0, 10.0],
            "front a little behind",
        ),
        (
            [5.0, -0.001, 10.0],
            [10.0, 10.0, 10.0],
            "front a little before",
        ),
        ([5.0, 0.0, 10.0], [10.0, 10.0, 10.0], "front flush"),
        ([0.0, 0.0, 10.0], [10.0, 10.0, 10.0], "front and left flush"),
        (
            [0.0, 0.0, 10.0],
            [20.0, 10.0, 10.0],
            "front and both sides flush",
        ),
        ([0.0, 0.0, 10.0], [20.0, 20.0, 10.0], "all sides flush"),
        (
            [20.0, 5.0, 0.0],
            [10.0, 10.0, 10.0],
            "beside it, floor and top flush",
        ),
        (
            [20.0, 0.0, 0.0],
            [10.0, 20.0, 10.0],
            "beside it, all sides flush",
        ),
    ] {
        come_back(&[LOWER, (at, size)], what);
    }
}

#[test]
fn three_boxes_flush_with_each_other_come_back_as_three() {
    let row = |x: f64| ([x, 0.0, 0.0], [10.0, 10.0, 10.0]);
    come_back(&[row(0.0), row(10.0), row(20.0)], "three in a row");
    let on = |x: f64| ([x, 0.0, 10.0], [5.0, 10.0, 10.0]);
    come_back(&[LOWER, on(2.0), on(10.0)], "two on one, apart");
    come_back(&[LOWER, on(5.0), on(10.0)], "two on one, side by side");
}

/// Four boxes about one line, each flush with its two neighbours and touching the fourth at the line.
#[test]
fn four_boxes_about_one_line_come_back_as_four() {
    let at = |x: f64, y: f64| ([x, y, 0.0], [10.0, 10.0, 10.0]);
    come_back(
        &[at(0.0, 0.0), at(10.0, 0.0), at(0.0, 10.0), at(10.0, 10.0)],
        "four",
    );
}

/// A pin in a plate's hole, both ends flush: the walls lie on each other over their whole length, and
/// neither has another edge to tell whose it is.
#[test]
fn a_pin_flush_in_its_hole_comes_back_beside_the_plate() {
    let (doc, r, h) = (Document::default(), 4.0, Length::from_mm(12.0));
    let frame = |x: f64, y: f64| Frame::new(Point3::new(x, y, 0.0), Vec3::Z, Vec3::X).unwrap();
    let hole = made::Hole {
        centre: [10.0, 10.0],
        radius: r,
    };
    let plate = made::plate(&frame(0.0, 0.0), [20.0, 20.0], h, &[hole], &doc).unwrap();
    let pin = made::cylinder(&frame(10.0, 10.0), Length::from_mm(r), h, &doc).unwrap();
    let mut sheets = explode(&pin.body, |_| false);
    sheets.extend(explode(&plate.body, |_| false));
    assert_eq!(sheets.len(), 3 + 7);
    let mut back = refs(&sheets);
    back.reverse();
    for order in [refs(&sheets), back] {
        for each in closes(&order, 2, 20.0 * 20.0 * 12.0, 3 + 15, "pin and plate") {
            let rod = each.iter().find(|b| b.faces().count() == 3).unwrap();
            let want = core::f64::consts::PI * r * r * 12.0;
            assert!((vol(rod) - want).abs() < 1e-9 * want, "{}", vol(rod));
        }
    }
}

/// Two cylinders of one radius, one on the other: a single round line of four faces, the caps lying
/// on each other and the walls going on into each other.
#[test]
fn a_cylinder_on_another_of_its_radius_comes_back_as_its_own() {
    let doc = Document::default();
    let (r, h) = (5.0, [7.0, 3.0]);
    let on = |z: f64, h: f64| {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        made::cylinder(&frame, Length::from_mm(r), Length::from_mm(h), &doc).unwrap()
    };
    let mut sheets = explode(&on(0.0, h[0]).body, |_| false);
    sheets.extend(explode(&on(h[0], h[1]).body, |_| false));
    let disc = core::f64::consts::PI * r * r;
    for each in closes(&refs(&sheets), 2, disc * 10.0, 6, "one on the other") {
        let mut got: Vec<f64> = each.iter().map(vol).collect();
        got.sort_by(f64::total_cmp);
        for (v, h) in got.iter().zip([h[1], h[0]]) {
            assert!((v - disc * h).abs() < 1e-9 * v, "{got:?}");
        }
    }
}

/// With a face missing the bodies do not all close, and the line is left as it was: open, each of its
/// four edges told with the other three.
#[test]
fn a_missing_face_leaves_the_line_open() {
    let on = ([5.0, 0.0, 10.0], [10.0, 10.0, 10.0]);
    let mut sheets = explode(&block(LOWER), |_| false);
    sheets.extend(explode(&block(on), |_| false));
    // the upper box's back, which has no part in the line
    let back = sheets
        .iter()
        .skip(6)
        .position(|s| s.vertices().all(|v| (v.point().y - 10.0).abs() < 1e-9));
    sheets.remove(6 + back.unwrap());
    let got = stitched(&refs(&sheets), Want::Closed, Proofs::Prove).unwrap();
    let four = |l: &&Left| matches!(l, Left::Ambiguous { partners, .. } if partners.len() == 3);
    assert_eq!(got.report.left.iter().filter(four).count(), 4);
    // the bodies are not told apart, so none was refused
    assert!(got.report.flush.is_none());
    assert_eq!(regions(&got.done.body), (0, 0));
    stitched(&refs(&sheets), Want::Solid, Proofs::Prove).unwrap_err();
}

/// A box inside the lower one, flush with its front and its floor: a cavity there would be open to the
/// outside, and is no part of a solid. The sheets are left as they were, and what the bodies were
/// refused for is told.
#[test]
fn a_box_inside_another_flush_with_two_of_its_sides_is_no_cavity() {
    let on = ([5.0, 0.0, 0.0], [10.0, 10.0, 5.0]);
    let mut sheets = explode(&block(LOWER), |_| false);
    sheets.extend(explode(&block(on), |_| false));
    let got = stitched(&refs(&sheets), Want::Closed, Proofs::Prove).unwrap();
    assert_eq!(got.report.left.len(), 4, "{:?}", got.report.left);
    assert_eq!(regions(&got.done.body), (0, 0));
    let refused = stitched(&refs(&sheets), Want::Solid, Proofs::Prove).unwrap_err();
    // it touches the wall it lies in (issue #3746), and the face named is one of its own
    let StitchError::Unsupported(StitchUnsupported::Nesting {
        operand,
        why: NestingPending::Touching,
        ..
    }) = &refused
    else {
        panic!("{refused}");
    };
    assert!(operand.index() >= 6, "{refused}");
    assert_eq!(got.report.flush.as_deref(), Some(&refused));
}

/// Sheets that are asked for as sheets stay so, and the line stays open.
#[test]
fn sheets_asked_for_as_sheets_are_not_told_apart() {
    let on = ([5.0, 0.0, 10.0], [10.0, 10.0, 10.0]);
    let mut sheets = explode(&block(LOWER), |_| false);
    sheets.extend(explode(&block(on), |_| false));
    let got = stitched(&refs(&sheets), Want::Sheets, Proofs::Prove).unwrap();
    assert_eq!(got.report.left.len(), 4, "{:?}", got.report.left);
}

/// Boxes that fill a part of the space twice are no two solids, though their edges tell them apart:
/// flush on four sides and half in each other, a hair in each other, and one the half of the other.
/// They are refused as crossing, and asked for as closed the sheets are left as they were with that
/// refusal beside them. In the last the edges do not tell the two apart, and the line is open.
#[test]
fn flush_boxes_that_overlap_are_no_two_solids() {
    let one: Block = ([0.0, 0.0, 0.0], [20.0, 10.0, 10.0]);
    for (x, length) in [(10.0, 20.0), (19.999, 20.0), (10.0, 10.0)] {
        let two: Block = ([x, 0.0, 0.0], [length, 10.0, 10.0]);
        for pair in [[one, two], [two, one]] {
            let sheets: Vec<Brep> = pair
                .iter()
                .flat_map(|&b| explode(&block(b), |_| false))
                .collect();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = stitched(&refs(&sheets), Want::Closed, proofs).unwrap();
                assert!(!got.report.left.is_empty(), "{x} {length} {proofs:?}");
                assert_eq!(regions(&got.done.body), (0, 0), "{x} {length} {proofs:?}");
                let refused = stitched(&refs(&sheets), Want::Solid, proofs).unwrap_err();
                let told = length > 10.0;
                assert_eq!(
                    crossing(&refused).is_some(),
                    told,
                    "{x} {length}: {refused}"
                );
                let kept = got.report.flush.as_deref();
                assert_eq!(kept, told.then_some(&refused), "{x} {length}");
            }
        }
    }
}

/// A row of orders of `n` things, each made from the last by steps that take every place once.
fn orders(n: usize, count: usize) -> Vec<Vec<usize>> {
    let mut seed = 0x9E37_79B9_7F4A_7C15_u64;
    let mut order: Vec<usize> = (0..n).collect();
    (0..count)
        .map(|_| {
            for i in (1..n).rev() {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                order.swap(i, (seed >> 11) as usize % (i + 1));
            }
            order.clone()
        })
        .collect()
}

/// For each solid of `got`, which of the bodies its faces came from: `from` names the body each
/// sheet was of.
fn sources(got: &Stitched, from: &[usize]) -> Vec<Vec<usize>> {
    let b = &got.done.body;
    let body = |f: scx_brep::FaceId| {
        let origins = got.done.changes.faces.origins(f);
        let sheet = origins.and_then(|o| {
            o.iter().find_map(|o| match o {
                Origin::Operand(k, Entity::Face(_)) => Some(k.index()),
                _ => None,
            })
        });
        // the first sheet is the body the others are stitched to, and keeps its face
        from[sheet.unwrap_or(0)]
    };
    let within = |r: RegionId| {
        let mut all: Vec<usize> = b
            .faces()
            .filter(|f| {
                let sides = f.record().sides;
                sides
                    .iter()
                    .any(|&s| b.shell(s).unwrap().record().region == r)
            })
            .map(|f| body(f.id()))
            .collect();
        all.sort_unstable();
        all.dedup();
        all
    };
    b.lumps().map(within).collect()
}

fn rod(z: f64, radius: f64, height: f64, seam: f64) -> Brep {
    let x = Vec3::new(scx_num::fmath::cos(seam), scx_num::fmath::sin(seam), 0.0);
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, x).unwrap();
    let (r, h) = (Length::from_mm(radius), Length::from_mm(height));
    made::cylinder(&frame, r, h, &Document::default())
        .unwrap()
        .body
}

/// `b` with its flat faces written as spline surfaces that reach `more` past them.
fn flat_as_spline(b: &Brep, more: f64) -> Brep {
    let mut d = b.edit();
    for f in b.faces() {
        let Surface::Plane(_) = f.surface() else {
            continue;
        };
        let (u, v) = {
            let over = f.uv_box().unwrap();
            (over.x_interval(), over.y_interval())
        };
        let over = Extent2d::from_bounds(
            u.min() - more,
            v.min() - more,
            u.max() + 2.0 * more,
            v.max() + more,
        );
        let net = f.surface().to_nurbs(&over.unwrap()).unwrap();
        d.edit_face(f.id(), |rec| {
            rec.surface = Surface::Nurbs(std::sync::Arc::new(net));
        });
    }
    d.finish(&Document::default()).unwrap().0
}

/// Two faces that lie on each other with one outline: each goes back to the body it was of, whatever
/// the order of the sheets, so that a box keeps the colour and the name of its own top. The seam of
/// the upper cylinder is turned to where a drawn cylinder has it, and to others.
#[test]
fn each_of_two_faces_on_each_other_goes_back_to_its_own_body() {
    let mut pairs = vec![
        vec![block(LOWER), block(([0.0, 0.0, 10.0], [20.0, 20.0, 10.0]))],
        vec![block(LOWER), block(([20.0, 0.0, 0.0], [10.0, 20.0, 10.0]))],
        [0.0, 10.0, 20.0]
            .map(|x| block(([x, 0.0, 0.0], [10.0; 3])))
            .to_vec(),
    ];
    for seam in [0.0, 0.6131, 1.226, 1.9] {
        pairs.push(vec![rod(0.0, 5.0, 7.0, 0.0), rod(7.0, 5.0, 3.0, seam)]);
    }
    for (n, bodies) in pairs.iter().enumerate() {
        let sheets: Vec<(usize, Brep)> = bodies
            .iter()
            .enumerate()
            .flat_map(|(k, b)| explode(b, |_| false).into_iter().map(move |s| (k, s)))
            .collect();
        for order in orders(sheets.len(), 12) {
            let list: Vec<&Brep> = order.iter().map(|&k| &sheets[k].1).collect();
            let from: Vec<usize> = order.iter().map(|&k| sheets[k].0).collect();
            let got = stitched(&list, Want::Solid, Proofs::Prove).unwrap();
            let mut of = sources(&got, &from);
            of.sort();
            let own: Vec<Vec<usize>> = (0..bodies.len()).map(|k| vec![k]).collect();
            assert_eq!(of, own, "part {n}, order {order:?}");
        }
    }
}

/// Half the resolution between the two: the faces lie on each other, and each still goes to the box
/// whose edges it lies on, also where the faces were turned over before.
#[test]
fn faces_half_the_resolution_apart_go_to_the_nearer_box() {
    let two = [LOWER, ([0.0, 0.0, 10.000_005], [20.0, 20.0, 10.0])];
    for turned in 0..3 {
        let sheets: Vec<(usize, Brep)> = (0..2)
            .flat_map(|k| {
                let faces = explode(&block(two[k]), |f| turned > 0 && f.index() % 3 < turned);
                faces.into_iter().map(move |s| (k, s))
            })
            .collect();
        for order in orders(sheets.len(), 12) {
            let list: Vec<&Brep> = order.iter().map(|&k| &sheets[k].1).collect();
            let from: Vec<usize> = order.iter().map(|&k| sheets[k].0).collect();
            let got = stitched(&list, Want::Solid, Proofs::Prove).unwrap();
            let mut of = sources(&got, &from);
            of.sort();
            assert_eq!(of, [[0], [1]], "turned {turned}, order {order:?}");
        }
    }
}

/// The upper box leans by a hair, so that its floor touches the lower's lid along one side, or
/// crosses it: the edges come together where the boxes meet, and each still lies on its own box all
/// along. Each box keeps its own faces.
#[test]
fn a_box_that_leans_on_another_keeps_its_own_faces() {
    let upper = block(([0.0, 0.0, 10.0], [20.0, 20.0, 10.0]));
    let mid = Point3::new(10.0, 10.0, 10.0);
    for [near, far] in [[4.0e-6, 0.0], [-4.0e-6, 0.0], [4.0e-6, -4.0e-6]] {
        for axis in [Vec3::X, Vec3::Y] {
            let mut d = upper.edit();
            let doc = Document::default();
            let lean = Affine::rotation(mid, axis, (far - near) / 20.0).unwrap();
            d.transform(&lean, &doc).unwrap();
            let lift = Vec3::new(0.0, 0.0, 0.5 * (near + far));
            d.transform(&Affine::translation(lift), &doc).unwrap();
            let leaning = d.finish(&doc).unwrap().0;
            let sheets: Vec<(usize, Brep)> = [&block(LOWER), &leaning]
                .into_iter()
                .enumerate()
                .flat_map(|(k, b)| explode(b, |_| false).into_iter().map(move |s| (k, s)))
                .collect();
            for order in orders(sheets.len(), 4) {
                let list: Vec<&Brep> = order.iter().map(|&k| &sheets[k].1).collect();
                let from: Vec<usize> = order.iter().map(|&k| sheets[k].0).collect();
                let got = stitched(&list, Want::Solid, Proofs::Prove).unwrap();
                let mut of = sources(&got, &from);
                of.sort();
                assert_eq!(of, [[0], [1]], "{near} {far} {axis:?} {order:?}");
                for s in solids(&got.done.body) {
                    assert!((vol(&s) - 4000.0).abs() < 1.0e-6, "{}", vol(&s));
                }
            }
        }
    }
}

/// Stitched within 0.5, two boxes 0.3 apart have the edges of both in reach of each other. The two
/// faces between them go each to the box it lies on: exchanged, both boxes would reach over the gap.
/// Where the boxes overlap by 0.3, they are no two solids in any order, and the edges stay open.
#[test]
fn faces_a_gap_apart_are_not_exchanged() {
    for apart in [0.3, -0.3] {
        let two = [LOWER, ([0.0, 0.0, 10.0 + apart], [20.0, 20.0, 10.0])];
        for turned in 0..2 {
            let sheets: Vec<(usize, Brep)> = (0..2)
                .flat_map(|k| {
                    let faces = explode(&block(two[k]), |f| turned > 0 && f.index() % 2 == 0);
                    faces.into_iter().map(move |s| (k, s))
                })
                .collect();
            for order in orders(sheets.len(), 12) {
                let list: Vec<&Brep> = order.iter().map(|&k| &sheets[k].1).collect();
                let from: Vec<usize> = order.iter().map(|&k| sheets[k].0).collect();
                let (doc, settings) = (Document::default(), Settings::new());
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got =
                    stitch_within(&list, Length::from_mm(0.5), Want::Closed, &mut cx).unwrap();
                if apart < 0.0 {
                    assert_eq!(got.report.left.len(), 16, "{order:?}");
                    assert_eq!(regions(&got.done.body), (0, 0), "{order:?}");
                    continue;
                }
                let mut of = sources(&got, &from);
                of.sort();
                assert_eq!(of, [[0], [1]], "{order:?}");
                for s in solids(&got.done.body) {
                    assert!((vol(&s) - 4000.0).abs() < 1e-6, "{order:?}: {}", vol(&s));
                }
            }
        }
    }
}

/// Flat faces written as splines are flat faces: two boxes with all sides flush come back as two,
/// one of them of splines or both, though no two of the surfaces are the same numbers. Both of
/// splines is stitched once: the crossing test of two splines on each other takes seconds.
#[test]
fn flat_faces_written_as_splines_are_told_apart_alike() {
    let (low, high) = (block(LOWER), block(([0.0, 0.0, 10.0], [20.0, 20.0, 10.0])));
    let (low_net, high_net) = (flat_as_spline(&low, 1.0), flat_as_spline(&high, 2.0));
    for (one, two, what) in [
        (&low, &high_net, "the upper"),
        (&low_net, &high, "the lower"),
    ] {
        let mut sheets = explode(one, |_| false);
        sheets.extend(explode(two, |_| false));
        for order in orders(sheets.len(), 4) {
            let list: Vec<&Brep> = order.iter().map(|&k| &sheets[k]).collect();
            for each in closes(&list, 2, 8000.0, 24, what) {
                assert!(
                    each.iter().all(|b| (vol(b) - 4000.0).abs() < 1e-6),
                    "{what}"
                );
            }
        }
    }
    let mut sheets = explode(&low_net, |_| false);
    sheets.extend(explode(&high_net, |_| false));
    let got = stitched(&refs(&sheets), Want::Solid, Proofs::Prove).unwrap();
    let each = solids(&got.done.body);
    assert_eq!(each.len(), 2);
    assert!(each.iter().all(|b| (vol(b) - 4000.0).abs() < 1e-6));
}

fn on_budget(sheets: &[&Brep], budget: u64, stop: &Stop) -> Result<Stitched, StitchError> {
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let settings = Settings::new().with_budget(budget);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    stitch(sheets, Want::Closed, &mut cx)
}

/// A budget too small for the two boxes is told as that, by the error or beside the edges it left
/// undecided: at one unit less than the least grant that builds them, found by halving, and at the
/// sixty tried below it. That grant is what the shares need, not the work reported: the reading of
/// one pair may take only a part of what is left. The same for a stop, set before or on the way.
#[test]
fn a_short_budget_or_a_stop_is_told_and_leaves_no_open_line() {
    let two = [LOWER, ([0.0, 0.0, 10.0], [20.0, 20.0, 10.0])];
    let sheets: Vec<Brep> = two
        .iter()
        .flat_map(|&b| explode(&block(b), |_| false))
        .collect();
    let list = refs(&sheets);
    let solids = |b: u64| match on_budget(&list, b, &Stop::new()) {
        // a pair of edges whose share ran out is told as that, and is no line left open for good
        Ok(got) if !got.report.left.is_empty() => {
            assert!(
                got.report.spent().is_some(),
                "with {b}: {:?}",
                got.report.left
            );
            false
        }
        Ok(got) => {
            assert_eq!(regions(&got.done.body), (2, 0), "with {b}");
            true
        }
        Err(StitchError::Exhausted { .. }) => false,
        Err(e) => panic!("with {b}: {e}"),
    };
    let (mut short, mut enough) = (0, 1 << 40);
    while enough - short > 1 {
        let b = short + (enough - short) / 2;
        if solids(b) { enough = b } else { short = b }
    }
    assert!(solids(enough) && !solids(enough - 1), "{enough}");
    for part in 1..60 {
        assert!(!solids(enough * part / 60), "{part}");
    }
    let stop = Stop::new();
    stop.set();
    let ended = on_budget(&list, u64::MAX, &stop);
    assert!(matches!(ended, Err(StitchError::Cancelled)));
    for wait in 0..40 {
        let stop = Stop::new();
        let got = std::thread::scope(|s| {
            s.spawn(|| {
                std::thread::sleep(std::time::Duration::from_micros(150 * wait));
                stop.set();
            });
            on_budget(&list, u64::MAX, &stop)
        });
        match got {
            Ok(got) => assert_eq!(regions(&got.done.body), (2, 0)),
            Err(e) => assert!(matches!(e, StitchError::Cancelled), "{e}"),
        }
    }
}

/// Boxes in a row, 8 and 32: the work paid grows by less than the square of their number.
#[test]
fn a_longer_row_of_boxes_pays_for_its_work() {
    let work = |n: u32| {
        let sheets: Vec<Brep> = (0..n)
            .map(|k| block(([10.0 * f64::from(k), 0.0, 0.0], [10.0; 3])))
            .flat_map(|b| explode(&b, |_| false))
            .collect();
        let got = stitched(&refs(&sheets), Want::Closed, Proofs::Prove).unwrap();
        assert_eq!(regions(&got.done.body), (n as usize, 0));
        got.done.report.work
    };
    let (few, many) = (work(8), work(32));
    assert!(many > 4 * few && many < 16 * few, "{few} {many}");
}

/// `n` pairs of boxes of 20 by 20 by 10, one on the other, in a row from `x` down by 60: each sheet
/// with the box it is of, the faces `turned` names of the first pair turned over. The upper box of
/// the first pair stands `gap` over the lower.
fn pairs(
    n: usize,
    x: f64,
    gap: f64,
    turned: impl Fn(&Brep, scx_brep::FaceId) -> bool,
) -> Vec<(usize, Brep)> {
    let mut out = Vec::new();
    for i in 0..n {
        for upper in 0..2 {
            let z = f64::from(upper) * (10.0 + if i == 0 { gap } else { 0.0 });
            let b = block(([x - 60.0 * i as f64, 0.0, z], [20.0, 20.0, 10.0]));
            let own = 2 * i + upper as usize;
            out.extend(
                explode(&b, |f| i == 0 && turned(&b, f))
                    .into_iter()
                    .map(|s| (own, s)),
            );
        }
    }
    out
}

/// Whether the face lies level.
fn level(b: &Brep, f: scx_brep::FaceId) -> bool {
    let z = b.face(f).unwrap().bounding_box().unwrap().z_interval();
    z.max() - z.min() < 0.1
}

fn stitched_near(
    sheets: &[&Brep],
    gap: Option<f64>,
    want: Want,
    proofs: Proofs,
) -> Result<Stitched, StitchError> {
    let Some(gap) = gap else {
        return stitched(sheets, want, proofs);
    };
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    stitch_within(sheets, Length::from_mm(gap), want, &mut cx)
}

/// Far from the origin, two boxes a hair in each other: each face lies on its own box to the last
/// digit and 0.000035 from the other's. Eight more pairs beside them, which touch neither, do not
/// make it the other's, however the level faces were turned before: the boxes overlap and are
/// refused for it.
#[test]
fn boxes_elsewhere_do_not_give_a_box_the_face_of_another() {
    for n in [1, 8, 9] {
        for turned in [true, false] {
            let sheets = pairs(n, 8.0e6, -0.000_035, |b, f| turned && level(b, f));
            for order in orders(sheets.len(), 3) {
                let list: Vec<&Brep> = order.iter().map(|&k| &sheets[k].1).collect();
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{n} pairs, turned {turned}, {proofs:?}, {order:?}");
                    let refused = stitched_near(&list, Some(0.5), Want::Solid, proofs)
                        .map(|got| got.report)
                        .unwrap_err();
                    assert!(crossing(&refused).is_some(), "{what}: {refused}");
                    let got = stitched_near(&list, Some(0.5), Want::Closed, proofs).unwrap();
                    assert_eq!(regions(&got.done.body), (0, 0), "{what}");
                    assert_eq!(got.report.flush.as_deref(), Some(&refused), "{what}");
                }
            }
        }
    }
}

/// Two boxes 0.000002 apart, three to eight kilometres from the origin: each comes back with its
/// own six faces and its own 4000 mm³, with another pair beside them or without. Exchanged, each
/// would be 0.0008 more.
#[test]
fn a_box_far_out_keeps_its_own_faces() {
    for x in [3.0e6, 3.9e6, 4.1e6, 8.0e6] {
        for n in [1, 2] {
            for turned in [true, false] {
                let sheets = pairs(n, x, 0.000_002, |b, f| turned && level(b, f));
                for order in orders(sheets.len(), 3) {
                    let list: Vec<&Brep> = order.iter().map(|&k| &sheets[k].1).collect();
                    let from: Vec<usize> = order.iter().map(|&k| sheets[k].0).collect();
                    for want in [Want::Solid, Want::Closed] {
                        for proofs in [Proofs::Prove, Proofs::Sample] {
                            let what = format!("{x}, {n}, turned {turned}, {want:?} {proofs:?}");
                            let got = stitched(&list, want, proofs)
                                .unwrap_or_else(|e| panic!("{what}: {e}"));
                            let mut of = sources(&got, &from);
                            of.sort();
                            // where the pair stands flush to rounding and is turned over, either may
                            // have either's face
                            let own = |k: usize| vec![k];
                            if turned {
                                assert_eq!(of[..2], [own(0), own(1)], "{what}");
                                assert_eq!(of.len(), 2 * n, "{what}");
                            } else {
                                assert_eq!(of, (0..2 * n).map(own).collect::<Vec<_>>(), "{what}");
                            }
                            for s in solids(&got.done.body) {
                                assert!((vol(&s) - 4000.0).abs() < 1.0e-4, "{what}: {}", vol(&s));
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Two boxes that run through each other, and beside them two that stand flush: the crossing is
/// told, with its face, as it is without the two beside them. Asked for as closed, the sheets come
/// back with the flush line open and the crossing named. The same through [`sew`], in the sewn
/// body's own ids.
#[test]
fn a_crossing_is_told_beside_two_flush_boxes() {
    let through = [LOWER, ([3.0, 4.0, 5.0], [24.0, 11.0, 17.0])];
    let mut sheets: Vec<Brep> = Vec::new();
    for b in through {
        sheets.extend(explode(&block(b), |_| false));
    }
    let alone = stitched(&refs(&sheets), Want::Solid, Proofs::Prove).unwrap_err();
    let place = crossing(&alone).unwrap();
    for (at, size) in [LOWER, ([5.0, 0.0, 10.0], [10.0, 10.0, 10.0])] {
        sheets.extend(explode(
            &block(([at[0] + 60.0, at[1], at[2]], size)),
            |_| false,
        ));
    }
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let refused = stitched(&refs(&sheets), Want::Solid, proofs).unwrap_err();
        assert_eq!(crossing(&refused), Some(place), "{proofs:?}: {refused}");
        let got = stitched(&refs(&sheets), Want::Closed, proofs).unwrap();
        assert_eq!(got.report.left.len(), 4, "{:?}", got.report.left);
        assert_eq!(got.report.flush.as_deref(), Some(&refused));
    }
    let doc = Document::default();
    let one = gather(&refs(&sheets), &mut PlainCx::new().cx(&doc)).unwrap();
    let one = one.body;
    let refused = sew(&one, Want::Solid, &mut PlainCx::new().cx(&doc)).unwrap_err();
    let (_, Entity::Face(f)) = crossing(&refused).unwrap() else {
        panic!("{refused}");
    };
    // the face of the gathered body, one of the two that run through each other
    assert!(
        one.face(f)
            .unwrap()
            .bounding_box()
            .unwrap()
            .x_interval()
            .max()
            < 30.0
    );
    let sewn = sew(&one, Want::Closed, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(sewn.report.flush.as_deref(), Some(&refused));
}

/// Both of splines, in several orders: whether they close is not promised for every order (issue
/// #3991), but what closes is right, and what does not says so. A stop on the way ends it.
#[test]
fn two_spline_boxes_are_right_or_refused_in_any_order() {
    let (low, high) = (block(LOWER), block(([5.0, 0.0, 10.0], [10.0, 10.0, 10.0])));
    let (low, high) = (flat_as_spline(&low, 1.0), flat_as_spline(&high, 2.0));
    let mut sheets = explode(&low, |_| false);
    sheets.extend(explode(&high, |_| false));
    for order in orders(sheets.len(), 3) {
        let list: Vec<&Brep> = order.iter().map(|&k| &sheets[k]).collect();
        match stitched(&list, Want::Solid, Proofs::Prove) {
            Ok(got) => {
                let mut each: Vec<f64> = solids(&got.done.body).iter().map(vol).collect();
                each.sort_by(f64::total_cmp);
                assert_eq!(each.len(), 2, "{order:?}");
                let near = |v: f64, w: f64| (v - w).abs() < 1.0e-6;
                assert!(near(each[0], 1000.0) && near(each[1], 4000.0), "{each:?}");
            }
            Err(e) => assert!(
                matches!(e, StitchError::Refused(_) | StitchError::Unsupported(_)),
                "{order:?}: {e}"
            ),
        }
    }
    let stop = Stop::new();
    let ended = std::thread::scope(|s| {
        s.spawn(|| {
            std::thread::sleep(std::time::Duration::from_millis(100));
            stop.set();
        });
        on_budget(&refs(&sheets), u64::MAX, &stop)
    });
    assert!(matches!(ended, Err(StitchError::Cancelled)), "{ended:?}");
}
