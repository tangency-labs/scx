// Written for solidcorex. Apache-2.0.
//! The cellular merge (BO12, 75 §7): its cells and selections against closed forms, the
//! same cells and the same order of cells about each shared edge for every order of the
//! operands, and the two-operand Boolean as a selection over the merge.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use scx_bodyq::{PointClass, classify_point};
use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, Faces, Membership, Rule, boolean, merge,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn doc() -> Document {
    Document::default()
}

/// Runs `f` with a fresh context of the default settings.
fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    scx_testkit::bodies::made::block(&frame, size, &doc())
        .unwrap()
        .body
}

/// A cylinder on the x axis from `x0` to `x1` of radius `r`.
fn collar(x0: f64, x1: f64, r: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(x0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    scx_testkit::bodies::made::cylinder(
        &frame,
        Length::from_mm(r),
        Length::from_mm(x1 - x0),
        &doc(),
    )
    .unwrap()
    .body
}

fn volume(b: &Brep) -> f64 {
    if b.faces().len() == 0 {
        return 0.0;
    }
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-7 * a.abs().max(b.abs()).max(1.0)
}

/// Every order of `0..n`.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut all = Vec::new();
    for rest in orders(n - 1) {
        for at in 0..=rest.len() {
            let mut o = rest.clone();
            o.insert(at, n - 1);
            all.push(o);
        }
    }
    all
}

/// A membership of the merge of `order` (bit `j` for `order[j]`) in the operands' own
/// numbering.
fn renumbered(m: Membership, order: &[usize]) -> u64 {
    order
        .iter()
        .enumerate()
        .filter(|&(j, _)| m.contains(j))
        .fold(0, |bits, (_, &i)| bits | 1 << i)
}

/// The volume of the cell of boxes `boxes` in exactly the operands of `bits`, by
/// inclusion and exclusion over the boxes' intersections.
fn cell_volume(boxes: &[([f64; 3], [f64; 3])], bits: u64) -> f64 {
    let n = boxes.len();
    let common = |set: u64| -> f64 {
        (0..3)
            .map(|k| {
                let lo = (0..n)
                    .filter(|i| set & 1 << i != 0)
                    .map(|i| boxes[i].0[k])
                    .fold(f64::MIN, f64::max);
                let hi = (0..n)
                    .filter(|i| set & 1 << i != 0)
                    .map(|i| boxes[i].1[k])
                    .fold(f64::MAX, f64::min);
                (hi - lo).max(0.0)
            })
            .product()
    };
    (0..1u64 << n)
        .filter(|t| t & bits == bits)
        .map(|t| {
            let sign = if (t ^ bits).count_ones().is_multiple_of(2) {
                1.0
            } else {
                -1.0
            };
            sign * common(t)
        })
        .sum()
}

/// Boxes in general position: no two faces on one plane.
const GENERAL: [([f64; 3], [f64; 3]); 4] = [
    ([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]),
    ([1.0, 0.5, 0.25], [3.0, 2.5, 1.75]),
    ([0.5, 1.0, 0.75], [2.5, 3.0, 2.25]),
    ([-0.5, -0.5, 1.0], [1.5, 1.5, 3.0]),
];

/// Boxes sharing face planes: each pair has faces on one plane, some overlapping.
const SHARED: [([f64; 3], [f64; 3]); 3] = [
    ([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]),
    ([1.0, 0.0, 0.0], [3.0, 2.0, 1.0]),
    ([0.0, 1.0, 0.0], [3.0, 3.0, 2.0]),
];

/// Each cell's volume, selected alone, for every order of `boxes`, against the closed form.
fn cells_by_selection(boxes: &[([f64; 3], [f64; 3])]) {
    let bodies: Vec<Brep> = boxes.iter().map(|&(lo, hi)| cuboid(lo, hi)).collect();
    let n = boxes.len();
    for order in orders(n) {
        let ops: Vec<&Brep> = order.iter().map(|&i| &bodies[i]).collect();
        with_cx(|cx| {
            let merged = merge(&ops, cx).unwrap();
            for bits in 1..1u64 << n {
                let want = cell_volume(boxes, renumbered(Membership::from_bits(bits), &order));
                let solid = move |m: Membership| m.bits() == bits;
                let rule = Rule {
                    solid: &solid,
                    faces: Faces::Boundary,
                };
                let got = volume(&merged.select(&rule, cx).unwrap().body);
                assert!(close(got, want), "{order:?} cell {bits:b}: {got} vs {want}");
            }
        });
    }
}

#[test]
fn each_cell_of_three_boxes_has_its_closed_form_volume_in_every_order() {
    cells_by_selection(&GENERAL[..3]);
}

#[test]
fn each_cell_of_boxes_sharing_planes_has_its_closed_form_volume_in_every_order() {
    cells_by_selection(&SHARED);
}

/// What the merge's cells are, in the operands' own numbering: the count of regions of
/// each membership, and about each straight edge more than two faces bound (by its middle,
/// rounded), the cyclic order of the cells round it, read by classifying points on a
/// small circle about it.
type Seen = (BTreeMap<u64, usize>, BTreeMap<[i64; 3], Vec<u64>>);

fn seen(ops: &[&Brep], order: &[usize]) -> Seen {
    with_cx(|cx| {
        let cells = merge(ops, cx).unwrap().cells(cx).unwrap();
        let body = &cells.done.body;
        let label = |m: Membership| renumbered(m, order);
        let mut regions = BTreeMap::new();
        for (r, m) in &cells.regions {
            if body.region(*r).is_some_and(|r| !r.is_outside()) {
                *regions.entry(label(*m)).or_insert(0) += 1;
            }
        }
        let mut about = BTreeMap::new();
        for e in body.edges() {
            if e.fins().len() < 3 {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let (p, q) = (e.start().point(), e.end().point());
            let mid = curve.point(interval.mid());
            let chord = Vec3::new(q.x - p.x, q.y - p.y, q.z - p.z);
            let off = Vec3::new(
                mid.x - (p.x + q.x) / 2.0,
                mid.y - (p.y + q.y) / 2.0,
                mid.z - (p.z + q.z) / 2.0,
            );
            if off.length() > 1e-9 || chord.length() < 1e-6 {
                continue;
            }
            // The edge's direction, made the same whichever way the edge runs.
            let mut t = scaled(chord, 1.0 / chord.length());
            if [t.x, t.y, t.z]
                .iter()
                .find(|c| c.abs() > 1e-9)
                .is_some_and(|c| *c < 0.0)
            {
                t = scaled(t, -1.0);
            }
            let helper = if t.x.abs() < 0.9 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            let u = t.cross(helper);
            let u = scaled(u, 1.0 / u.length());
            let v = t.cross(u);
            let mut ring: Vec<u64> = Vec::new();
            for k in 0..64 {
                let a = f64::from(k) * 2.0 * PI / 64.0 + 0.01;
                let s = 1e-3;
                let (sa, ca) = scx_num::fmath::sin_cos(a);
                let x = Point3::new(
                    mid.x + s * (ca * u.x + sa * v.x),
                    mid.y + s * (ca * u.y + sa * v.y),
                    mid.z + s * (ca * u.z + sa * v.z),
                );
                if let Ok(PointClass::In(r)) =
                    classify_point(body, x, &mut Budget::unlimited(), &Stop::new())
                {
                    let m = label(cells.regions[&r]);
                    if ring.last() != Some(&m) {
                        ring.push(m);
                    }
                }
            }
            if ring.len() > 1 && ring.first() == ring.last() {
                ring.pop();
            }
            let key = [mid.x, mid.y, mid.z].map(|c| (c * 1e6).round() as i64);
            about.insert(key, ring);
        }
        (regions, about)
    })
}

#[test]
fn four_boxes_make_the_same_cells_and_radial_orders_in_every_order() {
    let bodies: Vec<Brep> = GENERAL.iter().map(|&(lo, hi)| cuboid(lo, hi)).collect();
    let mut first: Option<Seen> = None;
    for order in orders(4) {
        let ops: Vec<&Brep> = order.iter().map(|&i| &bodies[i]).collect();
        let s = seen(&ops, &order);
        // Each nonempty cell is one box-shaped piece or a few: none is missing.
        for bits in 1..16u64 {
            assert_eq!(
                s.0.contains_key(&bits),
                cell_volume(&GENERAL, bits) > 1e-12,
                "{order:?} cell {bits:b}"
            );
        }
        assert!(!s.1.is_empty(), "the walls meet along edges");
        match &first {
            None => first = Some(s),
            Some(f) => assert_eq!(&s, f, "{order:?}"),
        }
    }
}

#[test]
fn unions_of_boxes_and_of_collars_have_their_closed_form_volumes() {
    let union = Rule::of(BooleanOp::Union);
    let boxes: Vec<Brep> = GENERAL.iter().map(|&(lo, hi)| cuboid(lo, hi)).collect();
    let want: f64 = (1..16u64).map(|b| cell_volume(&GENERAL, b)).sum();
    let ops: Vec<&Brep> = boxes.iter().collect();
    let got = with_cx(|cx| volume(&merge(&ops, cx).unwrap().select(&union, cx).unwrap().body));
    assert!(close(got, want), "{got} vs {want}");
    // Coaxial collars of one radius, each overlapping the next: one cylinder.
    let r = 1.3;
    let collars = [
        collar(0.0, 4.0, r),
        collar(3.0, 7.0, r),
        collar(6.0, 10.0, r),
    ];
    for order in orders(3) {
        let ops: Vec<&Brep> = order.iter().map(|&i| &collars[i]).collect();
        let got = with_cx(|cx| volume(&merge(&ops, cx).unwrap().select(&union, cx).unwrap().body));
        assert!(close(got, PI * r * r * 10.0), "{order:?}: {got}");
    }
}

#[test]
fn collars_between_blocks_merge_in_every_order() {
    let r = 1.3;
    for (name, a1, b0) in [("overlap 2", 5.0, 3.0), ("ring", 4.0, 4.0)] {
        let parts = [
            cuboid([-6.0, -3.0, -3.0], [0.0, 3.0, 3.0]),
            cuboid([8.0, -3.0, -3.0], [14.0, 3.0, 3.0]),
            collar(0.0, a1, r),
            collar(b0, 8.0, r),
        ];
        let want = 2.0 * 216.0 + PI * r * r * 8.0;
        for order in orders(4) {
            let ops: Vec<&Brep> = order.iter().map(|&i| &parts[i]).collect();
            let got = with_cx(|cx| {
                volume(
                    &merge(&ops, cx)
                        .unwrap()
                        .select(&Rule::of(BooleanOp::Union), cx)
                        .unwrap()
                        .body,
                )
            });
            assert!(close(got, want), "{name} {order:?}: {got} vs {want}");
        }
    }
}

#[test]
fn the_boolean_is_the_selection_over_the_merge_of_its_operands() {
    let a = cuboid([0.0; 3], [2.0; 3]);
    let pairs = [
        cuboid([1.0, 0.5, 0.25], [3.0, 2.5, 1.75]),
        cuboid([1.0, 0.0, 0.0], [3.0, 2.0, 1.0]),
        collar(-1.0, 3.0, 0.7),
    ];
    for b in &pairs {
        for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
            let direct = with_cx(|cx| boolean(&a, b, op, cx).unwrap());
            let selected = with_cx(|cx| {
                merge(&[&a, b], cx)
                    .unwrap()
                    .select(&Rule::of(op), cx)
                    .unwrap()
            });
            assert_eq!(direct.changes, selected.changes, "{op:?}");
            // The Boolean asks the stages with its selection's pinch (PF2786); a selection
            // over a merge made without one reads the merge's tangent contacts for a pinch
            // first, work the Boolean does not do (and asks the stages again where one is).
            assert!(
                direct.report.work <= selected.report.work,
                "{op:?}: {} against {}",
                direct.report.work,
                selected.report.work
            );
            assert_eq!(
                direct.body.faces().len(),
                selected.body.faces().len(),
                "{op:?}"
            );
            assert!(
                close(volume(&direct.body), volume(&selected.body)),
                "{op:?}"
            );
        }
    }
}

#[test]
fn a_chain_of_boxes_on_shared_planes_merges_and_selects() {
    // Each box overlaps the next and shares its side planes with every other: each
    // walls step meets the last one's walls lying in its coincident faces (BO12b).
    for n in [3_u32, 5] {
        let boxes: Vec<Brep> = (0..n)
            .map(|i| {
                let x = f64::from(i) * 0.4;
                cuboid([x, 0.0, 0.0], [x + 1.0, 1.0, 1.0])
            })
            .collect();
        let ops: Vec<&Brep> = boxes.iter().collect();
        let got = with_cx(|cx| {
            volume(
                &merge(&ops, cx)
                    .unwrap()
                    .select(&Rule::of(BooleanOp::Union), cx)
                    .unwrap()
                    .body,
            )
        });
        let want = 1.0 + 0.4 * f64::from(n - 1);
        assert!(close(got, want), "{n}: {got} {want}");
    }
}

#[test]
fn a_merge_of_one_operand_selects_it_and_lists_are_bounded() {
    let a = cuboid([0.0; 3], [2.0; 3]);
    let got = with_cx(|cx| {
        volume(
            &merge(&[&a], cx)
                .unwrap()
                .select(&Rule::of(BooleanOp::Union), cx)
                .unwrap()
                .body,
        )
    });
    assert!(close(got, 8.0), "{got}");
    let refused = |e: BooleanError| match e {
        BooleanError::Refused(r) => r,
        e => panic!("{e:?}"),
    };
    assert_eq!(
        with_cx(|cx| merge(&[], cx).map(|_| ()).map_err(refused)),
        Err(BooleanRefusal::NoOperands)
    );
    let many: Vec<&Brep> = std::iter::repeat_n(&a, 65).collect();
    assert_eq!(
        with_cx(|cx| merge(&many, cx).map(|_| ()).map_err(refused)),
        Err(BooleanRefusal::TooManyOperands { count: 65 })
    );
}

#[test]
fn a_selection_counts_the_merge_work_and_composes_lineage_against_operand_0() {
    let bodies: Vec<Brep> = GENERAL[..3]
        .iter()
        .map(|&(lo, hi)| cuboid(lo, hi))
        .collect();
    let ops: Vec<&Brep> = bodies.iter().collect();
    with_cx(|cx| {
        let merged = merge(&ops, cx).unwrap();
        let done = merged.select(&Rule::of(BooleanOp::Union), cx).unwrap();
        // The build charges little of its own (coincidence checks), so at least the merge's.
        assert!(merged.work() > 0 && done.report.work >= merged.work());
        // Each new face names an operand face: operand 0's as a face of the body
        // edited, the others' as operands 1 and 2.
        let mut named = [false; 3];
        for (_, origins) in &done.changes.faces.created {
            for o in origins {
                match *o {
                    scx_brep::Origin::Face(f) => {
                        assert!(bodies[0].face(f).is_some(), "{f:?}");
                        named[0] = true;
                    }
                    scx_brep::Origin::Operand(k, scx_brep::Entity::Face(f)) => {
                        assert!(bodies[k.index()].face(f).is_some(), "{k} {f:?}");
                        named[k.index()] = true;
                    }
                    o => panic!("{o:?}"),
                }
            }
        }
        // Operand 0's faces keep their ids where they survive whole or as one piece.
        named[0] |= done.body.faces().any(|f| {
            done.changes.faces.origins(f.id()).is_none() && bodies[0].face(f.id()).is_some()
        });
        assert_eq!(named, [true; 3]);
        for f in &done.changes.faces.removed {
            assert!(bodies[0].face(*f).is_some());
        }
    });
}

/// `v` times `s`.
fn scaled(v: Vec3, s: f64) -> Vec3 {
    Vec3::new(v.x * s, v.y * s, v.z * s)
}
