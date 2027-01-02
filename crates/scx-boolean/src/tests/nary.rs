// Written for solidcorex. Apache-2.0.
//! `boolean_all`: closed-form volumes, operand order, work summed step by step, the budget
//! and the refusals; box-disjoint tools composed into one cut (BO28).
//!
//! Ported (judged by outcome, against closed forms): solidcore's `union_all` tests of two
//! disjoint boxes, two overlapping boxes, a five-box chain and a single body.

use std::f64::consts::PI;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Operand, ShellId};
use scx_num::budget::Stop;
use scx_num::units::{Length, Resolution};

use super::cuboid;
use super::face_face::{X, Z, cyl};
use super::whole::{INTERSECT, SUBTRACT, UNION, checked, near, op, volume};
use crate::nary::{Split, composed, corner, folded};
use crate::{BooleanError, BooleanOp, BooleanRefusal, NoItems, boolean_all};

fn all(
    first: &Brep,
    rest: &[&Brep],
    which: BooleanOp,
    doc: Document,
    settings: &Settings,
) -> Result<Done<NoItems>, BooleanError> {
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    boolean_all(first, rest, which, &mut cx)
}

/// `boolean_all` checked by the contract.
fn all_checked(first: &Brep, rest: &[&Brep], which: BooleanOp, doc: Document) -> Done<NoItems> {
    let done = all(first, rest, which, doc, &Settings::new())
        .unwrap_or_else(|e| panic!("{which:?}: {e:?}"));
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    if let Err(e) = scx_check::contract(&done.body, &mut cx, scx_check::Contacts::Refused) {
        panic!("{which:?}: contract {e:?}");
    }
    done
}

/// `n` unit blocks, each `step` along x from the last.
fn chain(n: u32, step: f64, doc: Document) -> Vec<Brep> {
    (0..n)
        .map(|i| {
            let x = f64::from(i) * step;
            cuboid([x, 0.0, 0.0], [x + 1.0, 1.0, 1.0], doc)
        })
        .collect()
}

fn refs(v: &[Brep]) -> Vec<&Brep> {
    v.iter().collect()
}

#[test]
fn two_disjoint_blocks_unite_to_the_sum() {
    let doc = Document::default();
    let a = cuboid([0.0; 3], [1.0; 3], doc);
    let b = cuboid([3.0, 0.0, 0.0], [4.0, 1.0, 1.0], doc);
    let done = all_checked(&a, &[&b], UNION, doc);
    near(volume(&done.body), 2.0, 1e-9);
}

#[test]
fn two_overlapping_blocks_unite_without_double_counting() {
    let doc = Document::default();
    let a = cuboid([0.0; 3], [2.0, 1.0, 1.0], doc);
    let b = cuboid([1.0, 0.0, 0.0], [3.0, 1.0, 1.0], doc);
    near(volume(&all_checked(&a, &[&b], UNION, doc).body), 3.0, 1e-9);
}

#[test]
fn a_five_block_chain_unites_to_its_staircase() {
    // Three levels, one operand carried across a level unpaired; each overlaps the next by
    // half: five unit blocks span 3.
    let doc = Document::default();
    let v = chain(5, 0.5, doc);
    let r = refs(&v);
    let done = all_checked(r[0], &r[1..], UNION, doc);
    near(volume(&done.body), 3.0, 1e-9);
}

#[test]
fn one_operand_is_no_boolean() {
    let doc = Document::default();
    let a = cuboid([0.0; 3], [2.0, 1.0, 1.0], doc);
    for which in [UNION, SUBTRACT, INTERSECT] {
        let done = all(&a, &[], which, doc, &Settings::new()).unwrap();
        near(volume(&done.body), 2.0, 1e-9);
        assert_eq!(done.report.work, 0);
        assert!(done.changes.is_empty());
        assert_eq!(done.body.faces().count(), 6);
    }
}

#[test]
fn two_operands_are_the_boolean_of_two() {
    let doc = Document::default();
    let a = cuboid([0.0; 3], [10.0; 3], doc);
    let b = cuboid([5.0; 3], [15.0; 3], doc);
    for which in [UNION, SUBTRACT, INTERSECT] {
        let one = checked(&a, &b, which, doc);
        let n = all_checked(&a, &[&b], which, doc);
        assert_eq!(n.report.work, one.report.work, "{which:?}");
        assert_eq!(n.body.faces().count(), one.body.faces().count());
        near(volume(&n.body), volume(&one.body), 1e-12);
    }
}

#[test]
fn disjoint_cylinders_unite_to_k_times_one() {
    let doc = Document::default();
    let v: Vec<Brep> = (0..3)
        .map(|i| cyl([4.0 * f64::from(i), 0.0, 0.0], Z, X, 1.0, 2.0, doc))
        .collect();
    let r = refs(&v);
    let done = all_checked(r[0], &r[1..], UNION, doc);
    near(volume(&done.body), 6.0 * PI, 1e-9);
    assert_eq!(done.body.faces().count(), 9);
}

#[test]
fn a_plate_less_two_bores_is_the_plate_less_both() {
    let doc = Document::default();
    let plate = cuboid([-2.0, -2.0, 0.0], [6.0, 2.0, 1.0], doc);
    let b0 = cyl([0.0, 0.0, -1.0], Z, X, 1.0, 3.0, doc);
    let b1 = cyl([4.0, 0.0, -1.0], Z, X, 1.0, 3.0, doc);
    let done = all_checked(&plate, &[&b0, &b1], SUBTRACT, doc);
    near(volume(&done.body), 32.0 - 2.0 * PI, 1e-9);
    // The plate's six faces and each bore's wall.
    assert_eq!(done.body.faces().count(), 8);
}

#[test]
fn three_overlapping_cubes_subtract_and_intersect() {
    let doc = Document::default();
    let a = cuboid([0.0; 3], [10.0; 3], doc);
    let b = cuboid([5.0; 3], [15.0; 3], doc);
    let c = cuboid([7.0; 3], [17.0; 3], doc);
    // a less b or c: c's share of a lies in b's, so 1000 - 125.
    near(
        volume(&all_checked(&a, &[&b, &c], SUBTRACT, doc).body),
        875.0,
        1e-9,
    );
    near(
        volume(&all_checked(&a, &[&b, &c], INTERSECT, doc).body),
        27.0,
        1e-9,
    );
    near(
        volume(&all_checked(&a, &[&b, &c], UNION, doc).body),
        3.0 * 1000.0 - 125.0 - 27.0 - 512.0 + 27.0,
        1e-9,
    );
}

/// Every order of four blocks gives one volume, one face count and the closed form.
#[test]
fn union_of_four_blocks_is_the_same_in_every_order() {
    let doc = Document::default();
    let v = chain(4, 0.4, doc);
    let mut order = [0usize, 1, 2, 3];
    let mut seen = 0;
    permute(&mut order, 0, &mut |p| {
        let r: Vec<&Brep> = p.iter().map(|&i| &v[i]).collect();
        let done = all_checked(r[0], &r[1..], UNION, doc);
        near(volume(&done.body), 2.2, 1e-9);
        assert_eq!(done.body.faces().count(), 6, "{p:?}");
        seen += 1;
    });
    assert_eq!(seen, 24);
}

fn permute(a: &mut [usize], k: usize, f: &mut impl FnMut(&[usize])) {
    if k == a.len() {
        f(a);
        return;
    }
    for i in k..a.len() {
        a.swap(k, i);
        permute(a, k + 1, f);
        a.swap(k, i);
    }
}

#[test]
fn the_same_operands_give_the_same_work() {
    let doc = Document::default();
    let v = chain(5, 0.4, doc);
    let r = refs(&v);
    let a = all(r[0], &r[1..], UNION, doc, &Settings::new()).unwrap();
    let b = all(r[0], &r[1..], UNION, doc, &Settings::new()).unwrap();
    assert_eq!(a.report.work, b.report.work);
    assert_eq!(a.body.faces().count(), b.body.faces().count());
}

#[test]
fn work_is_the_steps_summed_in_the_folds_order() {
    // Four operands fold as (0 u 1) u (2 u 3).
    let doc = Document::default();
    let v = chain(4, 0.4, doc);
    let r = refs(&v);
    let left = op(r[0], r[1], UNION, doc).unwrap();
    let right = op(r[2], r[3], UNION, doc).unwrap();
    let top = op(&left.body, &right.body, UNION, doc).unwrap();
    let by_hand = left.report.work + right.report.work + top.report.work;
    let done = all(r[0], &r[1..], UNION, doc, &Settings::new()).unwrap();
    assert_eq!(done.report.work, by_hand);
    // Subtraction: the tools unioned first, then subtracted.
    let plate = cuboid([-2.0, -2.0, 0.0], [6.0, 2.0, 1.0], doc);
    let b0 = cyl([0.0, 0.0, -1.0], Z, X, 1.0, 3.0, doc);
    let b1 = cyl([4.0, 0.0, -1.0], Z, X, 1.0, 3.0, doc);
    // The two bores' boxes are apart (BO28): they are composed, one unit per face copied
    // (b1's three), and cut in one step.
    let tools = op(&b0, &b1, UNION, doc).unwrap();
    let cut = op(&plate, &tools.body, SUBTRACT, doc).unwrap();
    let done = all(&plate, &[&b0, &b1], SUBTRACT, doc, &Settings::new()).unwrap();
    assert_eq!(done.report.work, 3 + cut.report.work);
    // Overlapping bores take the fold: their union, then the cut.
    let b2 = cyl([1.0, 0.0, -1.0], Z, X, 1.0, 3.0, doc);
    let tools = op(&b0, &b2, UNION, doc).unwrap();
    let cut = op(&plate, &tools.body, SUBTRACT, doc).unwrap();
    let done = all(&plate, &[&b0, &b2], SUBTRACT, doc, &Settings::new()).unwrap();
    assert_eq!(done.report.work, tools.report.work + cut.report.work);
}

#[test]
fn the_right_fold_receives_the_remaining_balance() {
    let doc = Document::default();
    let v = chain(4, 0.4, doc);
    let r = refs(&v);
    let left = all(r[0], &[r[1]], UNION, doc, &Settings::new()).unwrap();
    let right = all(r[2], &[r[3]], UNION, doc, &Settings::new()).unwrap();
    let failed = |bodies: &[&Brep], limit| {
        let mut plain = scx_brep::op::PlainCx::with_budget(limit);
        let mut cx = plain.cx(&doc);
        let e = boolean_all(bodies[0], &bodies[1..], UNION, &mut cx).unwrap_err();
        assert_eq!(e, BooleanError::Exhausted { limit });
        cx.scratch.unreported()
    };
    let partial = failed(&r[2..], 1);
    assert!(partial > 1 && partial < right.report.work);
    assert_eq!(failed(&r, left.report.work + 1), left.report.work + partial);
    let both = left.report.work + right.report.work;
    assert_eq!(
        failed(&r, both + 1),
        both + failed(&[&left.body, &right.body], 1)
    );

    // The disjoint route composes the two tools before the final join.
    let apart = chain(3, 2., doc);
    assert_eq!(failed(&refs(&apart), 1), 6);
}

#[test]
fn the_budget_is_the_whole_folds() {
    let doc = Document::default();
    let v = chain(4, 0.4, doc);
    let r = refs(&v);
    let total = all(r[0], &r[1..], UNION, doc, &Settings::new())
        .unwrap()
        .report
        .work;
    let fits = all(
        r[0],
        &r[1..],
        UNION,
        doc,
        &Settings::new().with_budget(total),
    );
    assert_eq!(fits.unwrap().report.work, total);
    // Short of the sum by one, though every step alone fits: the fold runs out.
    let short = all(
        r[0],
        &r[1..],
        UNION,
        doc,
        &Settings::new().with_budget(total - 1),
    )
    .unwrap_err();
    assert_eq!(short, BooleanError::Exhausted { limit: total - 1 });
}

#[test]
fn an_operand_of_another_document_is_refused_by_its_place_in_the_call() {
    let doc = Document::default();
    let other = Document::with_resolution(Resolution::new(Length::from_mm(1e-4)).unwrap());
    let a = cuboid([0.0; 3], [1.0; 3], doc);
    let b = cuboid([3.0, 0.0, 0.0], [4.0, 1.0, 1.0], doc);
    let c = cuboid([6.0, 0.0, 0.0], [7.0, 1.0, 1.0], other);
    let e = all(&a, &[&b, &c], UNION, doc, &Settings::new()).unwrap_err();
    assert_eq!(
        e,
        BooleanError::Refused(BooleanRefusal::OtherDocument {
            operand: Operand::from_raw(2)
        })
    );
}

// BO28: box-disjoint tools composed into one cut.

/// A plate `4n` square and 1 thick, and an `n` x `n` grid of through bores of radius 1 at
/// the centres of its 4 x 4 cells, in rows.
fn grid(n: u32, doc: Document) -> (Brep, Vec<Brep>) {
    let side = 4.0 * f64::from(n);
    let plate = cuboid([0.0; 3], [side, side, 1.0], doc);
    let bores = (0..n * n)
        .map(|k| {
            let (i, j) = (f64::from(k % n), f64::from(k / n));
            cyl([4.0 * i + 2.0, 4.0 * j + 2.0, -1.0], Z, X, 1.0, 3.0, doc)
        })
        .collect();
    (plate, bores)
}

/// The fold (BO11) of `first` and `rest`, whatever the boxes.
fn by_fold(first: &Brep, rest: &[&Brep], which: BooleanOp, doc: Document) -> Done<NoItems> {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    folded::<()>(first, rest, which, settings.budget, &mut cx)
        .unwrap()
        .0
}

/// Two bodies equal to the bit: every vertex's point, every edge's ends, shape and fins,
/// every face's surface, sides and loops, by id, and the volume. A side's shell is named by
/// its region's solidity and its least face, not its id (a union numbers shells its own way).
fn assert_same_bits(a: &Brep, b: &Brep) {
    let vs = |x: &Brep| -> Vec<_> {
        x.vertices()
            .map(|v| {
                let p = v.point();
                (v.id(), [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
            })
            .collect()
    };
    assert_eq!(vs(a), vs(b));
    let es = |x: &Brep| -> Vec<_> {
        x.edges()
            .map(|e| {
                let fins: Vec<_> = e.fins().collect();
                (e.id(), e.ends(), format!("{:?}", e.geometry().shape), fins)
            })
            .collect()
    };
    assert_eq!(es(a), es(b));
    let fs = |x: &Brep| -> Vec<_> {
        let side = |s: ShellId| {
            let sh = x.shells().find(|t| t.id() == s).unwrap();
            (
                sh.region().is_solid(),
                sh.faces().map(|(f, _)| f.id()).min(),
            )
        };
        x.faces()
            .map(|f| {
                let r = f.record();
                (
                    f.id(),
                    format!("{:?}", r.surface),
                    r.sides.map(side),
                    r.loops.clone(),
                )
            })
            .collect()
    };
    let (fa, fb) = (fs(a), fs(b));
    assert_eq!(fa.len(), fb.len());
    for (p, q) in fa.iter().zip(&fb) {
        assert_eq!(p, q);
    }
    assert_eq!(a.regions().count(), b.regions().count());
    assert_eq!(a.shells().count(), b.shells().count());
    assert_eq!(volume(a).to_bits(), volume(b).to_bits());
}

#[test]
fn hole_grids_have_their_closed_form_volumes() {
    let doc = Document::default();
    for n in [2u32, 10, 32] {
        let (plate, bores) = grid(n, doc);
        let r = refs(&bores);
        let done = if n <= 10 {
            all_checked(&plate, &r, SUBTRACT, doc)
        } else {
            all(&plate, &r, SUBTRACT, doc, &Settings::new()).unwrap()
        };
        let (side, k) = (4.0 * f64::from(n), f64::from(n * n));
        near(volume(&done.body), side * side - k * PI, 1e-9);
        // The plate's six faces and each bore's wall.
        assert_eq!(done.body.faces().count(), 6 + (n * n) as usize, "{n}");
    }
}

#[test]
fn composed_cuts_are_the_folds_to_the_bit() {
    // The fold's union of box-disjoint tools copies them in, in order (its shells are
    // numbered otherwise): given in the order of their boxes, the cut of `first` by it is
    // the cut by the composed body, to the bit.
    let doc = Document::default();
    for n in [2u32, 5] {
        let (plate, bores) = grid(n, doc);
        let r = refs(&bores);
        let split = Split::of(&r).unwrap();
        assert!(split.groups.is_empty());
        let fold = by_fold(&plate, &split.apart, SUBTRACT, doc);
        let new = all(&plate, &r, SUBTRACT, doc, &Settings::new()).unwrap();
        assert_same_bits(&new.body, &fold.body);
        assert_eq!(new.changes, fold.changes);
    }
    // A union of disjoint cylinders.
    let v: Vec<Brep> = (0..3)
        .map(|i| cyl([4.0 * f64::from(i), 0.0, 0.0], Z, X, 1.0, 2.0, doc))
        .collect();
    let r = refs(&v);
    let new = all(r[0], &r[1..], UNION, doc, &Settings::new()).unwrap();
    assert_same_bits(&new.body, &by_fold(r[0], &r[1..], UNION, doc).body);
}

#[test]
fn any_order_of_the_tools_gives_the_same_body() {
    let doc = Document::default();
    let (plate, bores) = grid(3, doc);
    let base = all(&plate, &refs(&bores), SUBTRACT, doc, &Settings::new()).unwrap();
    let mut r = refs(&bores);
    for turn in 0..r.len() {
        r.rotate_left(1);
        if turn % 2 == 0 {
            r.reverse();
        }
        let done = all(&plate, &r, SUBTRACT, doc, &Settings::new()).unwrap();
        assert_same_bits(&done.body, &base.body);
        assert_eq!(done.changes, base.changes);
        assert_eq!(done.report.work, base.report.work);
    }
}

#[test]
fn separated_and_overlapping_tools_mix() {
    // Four bores apart, and two overlapping by half a radius each way: the two are unioned
    // by the fold, then composed with the four. Their union's section is two unit discs
    // less the lens between centres 1 apart.
    let doc = Document::default();
    let plate = cuboid([0.0; 3], [16.0, 8.0, 1.0], doc);
    let mut v: Vec<Brep> = (0..4)
        .map(|i| cyl([2.0 + 4.0 * f64::from(i), 2.0, -1.0], Z, X, 1.0, 3.0, doc))
        .collect();
    v.push(cyl([5.5, 6.0, -1.0], Z, X, 1.0, 3.0, doc));
    v.push(cyl([6.5, 6.0, -1.0], Z, X, 1.0, 3.0, doc));
    let r = refs(&v);
    let split = Split::of(&r).unwrap();
    assert_eq!((split.apart.len(), sizes(&split)), (4, vec![2]));
    let lens = 2.0 * core::f64::consts::FRAC_PI_3 - 0.5 * 3.0f64.sqrt();
    let want = 128.0 - 4.0 * PI - (2.0 * PI - lens);
    let done = all_checked(&plate, &r, SUBTRACT, doc);
    near(volume(&done.body), want, 1e-9);
    // The fold of the same tools agrees with the closed form too.
    near(volume(&by_fold(&plate, &r, SUBTRACT, doc).body), want, 1e-9);
    // Bosses: the same tools standing on the plate, from half its depth to 2.
    let bosses: Vec<Brep> = v
        .iter()
        .map(|b| {
            let x = b.bounding_box().unwrap();
            let c = [
                (x.min().x + x.max().x) / 2.0,
                (x.min().y + x.max().y) / 2.0,
                0.5,
            ];
            cyl(c, Z, X, 1.0, 1.5, doc)
        })
        .collect();
    let r = refs(&bosses);
    let done = all_checked(&plate, &r, UNION, doc);
    near(
        volume(&done.body),
        128.0 + 4.0 * PI + (2.0 * PI - lens),
        1e-9,
    );
}

#[test]
fn a_tool_touching_anothers_box_but_not_its_solid_takes_the_fold() {
    // Bores at (2, 2) and (4, 4): their boxes share the line x = y = 3 (grown, they
    // overlap), their solids are 2 sqrt 2 - 2 apart. Both go to the fold, the third is
    // composed.
    let doc = Document::default();
    let plate = cuboid([0.0; 3], [12.0, 8.0, 1.0], doc);
    let v = [
        cyl([2.0, 2.0, -1.0], Z, X, 1.0, 3.0, doc),
        cyl([4.0, 4.0, -1.0], Z, X, 1.0, 3.0, doc),
        cyl([9.0, 4.0, -1.0], Z, X, 1.0, 3.0, doc),
    ];
    let r: Vec<&Brep> = v.iter().collect();
    let split = Split::of(&r).unwrap();
    assert_eq!((split.apart.len(), sizes(&split)), (1, vec![2]));
    let done = all_checked(&plate, &r, SUBTRACT, doc);
    near(volume(&done.body), 96.0 - 3.0 * PI, 1e-9);
    assert_eq!(done.body.faces().count(), 9);
}

#[test]
fn tools_whose_boxes_all_meet_take_the_fold_unchanged() {
    let doc = Document::default();
    let v = chain(4, 0.4, doc);
    let r = refs(&v);
    assert!(Split::of(&r[1..]).is_none());
    let plate = cuboid([-1.0, -1.0, 0.25], [4.0, 2.0, 0.75], doc);
    let new = all(&plate, &r, SUBTRACT, doc, &Settings::new()).unwrap();
    let fold = by_fold(&plate, &r, SUBTRACT, doc);
    assert_same_bits(&new.body, &fold.body);
    assert_eq!(new.report.work, fold.report.work);
}

/// The sizes of `split`'s groups, in order.
fn sizes(split: &Split<'_>) -> Vec<usize> {
    split.groups.iter().map(Vec::len).collect()
}

// PM1-3c-e: groups of tools united on their own and composed.

/// `first` op `rest` through [`composed`] with every group of `rest`'s split made one, in
/// box order (the path before PM1-3c-e: one fold of all the tools that meet another).
fn one_group(first: &Brep, rest: &[&Brep], which: BooleanOp, doc: Document) -> Done<NoItems> {
    let split = Split::of(rest).unwrap();
    let mut all: Vec<_> = split.groups.concat();
    all.sort_by(|(a, _), (b, _)| corner(a, b));
    let merged = Split {
        apart: split.apart,
        groups: vec![all],
    };
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    composed::<()>(first, &merged, which, settings.budget, false, &mut cx)
        .unwrap()
        .0
}

#[test]
fn two_groups_of_overlapping_bores_are_united_apart_and_composed() {
    // Two pairs of bores, each pair overlapping by half a radius, the pairs far apart, and
    // one bore apart from both: the pairs are two groups, each united on its own.
    let doc = Document::default();
    let plate = cuboid([0.0; 3], [16.0, 8.0, 1.0], doc);
    let v = [
        cyl([2.5, 4.0, -1.0], Z, X, 1.0, 3.0, doc),
        cyl([3.5, 4.0, -1.0], Z, X, 1.0, 3.0, doc),
        cyl([8.0, 4.0, -1.0], Z, X, 1.0, 3.0, doc),
        cyl([12.5, 4.0, -1.0], Z, X, 1.0, 3.0, doc),
        cyl([13.5, 4.0, -1.0], Z, X, 1.0, 3.0, doc),
    ];
    let r: Vec<&Brep> = v.iter().collect();
    let split = Split::of(&r).unwrap();
    assert_eq!((split.apart.len(), sizes(&split)), (1, vec![2, 2]));
    let lens = 2.0 * core::f64::consts::FRAC_PI_3 - 0.5 * 3.0f64.sqrt();
    let want = 128.0 - PI - 2.0 * (2.0 * PI - lens);
    let done = all_checked(&plate, &r, SUBTRACT, doc);
    near(volume(&done.body), want, 1e-9);
    let one = one_group(&plate, &r, SUBTRACT, doc);
    near(volume(&one.body), want, 1e-9);
    assert!(
        done.report.work < one.report.work,
        "{} {}",
        done.report.work,
        one.report.work
    );
}

#[test]
fn pairs_of_pegs_on_a_plate_are_united_pair_by_pair_then_joined_once() {
    // Three pairs of pegs standing in a plate, each pair overlapping, the pairs far apart,
    // and a peg apart from them: three groups, each pair united, the pairs and the lone peg
    // composed and joined to the plate in one step.
    let doc = Document::default();
    let plate = cuboid([0.0; 3], [30.0, 4.0, 1.0], doc);
    let pegs: Vec<Brep> = [2.0, 2.8, 10.0, 10.8, 18.0, 18.8, 26.0]
        .into_iter()
        .map(|x| cyl([x, 2.0, 0.5], Z, X, 1.0, 1.5, doc))
        .collect();
    let r: Vec<&Brep> = pegs.iter().collect();
    let split = Split::of(&r).unwrap();
    assert_eq!((split.apart.len(), sizes(&split)), (1, vec![2, 2, 2]));
    // two unit discs 0.8 apart, 1 high above the plate
    let lens = 2.0 * scx_num::fmath::acos(0.4) - 0.4 * 3.36f64.sqrt();
    let want = 120.0 + PI + 3.0 * (2.0 * PI - lens);
    let done = all_checked(&plate, &r, UNION, doc);
    near(volume(&done.body), want, 1e-9);
    let one = one_group(&plate, &r, UNION, doc);
    near(volume(&one.body), want, 1e-9);
    assert!(
        done.report.work < one.report.work,
        "{} {}",
        done.report.work,
        one.report.work
    );
}

#[test]
fn groups_with_no_tool_apart_keep_the_fold() {
    // Pairs of pegs and no peg apart: no split, the fold (which this shape costs less).
    let doc = Document::default();
    let pegs: Vec<Brep> = [2.0, 2.8, 10.0, 10.8]
        .into_iter()
        .map(|x| cyl([x, 2.0, 0.5], Z, X, 1.0, 1.5, doc))
        .collect();
    let r: Vec<&Brep> = pegs.iter().collect();
    assert!(Split::of(&r).is_none());
}

/// Independent oracle for straight edges. Both endpoints must lie on
/// the same input segment, even when a cutter has shortened that segment.
fn check_ancestry(first: &Brep, rest: &[&Brep], which: BooleanOp, doc: Document) -> usize {
    let mut plain = scx_brep::op::PlainCx::new();
    let (done, ids) =
        crate::boolean_all_with_new_edges(first, rest, which, &mut plain.cx(&doc)).unwrap();
    let base = all_checked(first, rest, which, doc);
    assert_eq!(base.report.work, done.report.work);
    assert_eq!(base.changes, done.changes);
    assert_eq!(
        scx_record::write_text(&done.body).unwrap(),
        scx_record::write_text(&base.body).unwrap()
    );
    for e in done.body.edges() {
        let old = std::iter::once(first).chain(rest.iter().copied()).any(|b| {
            b.edges().any(|a| {
                let x = a.start().point();
                let y = a.end().point();
                [e.start().point(), e.end().point()]
                    .iter()
                    .all(|&p| (p - x).cross(y - x).length() == 0. && (p - x).dot(p - y) <= 0.)
            })
        });
        assert_eq!(
            ids.contains(&e.id()),
            !old,
            "{which:?} {:?} {:?}",
            e.id(),
            e.middle()
        );
    }
    ids.len()
}
#[test]
fn fresh_edges_follow_both_children_and_disjoint_copies() {
    let doc = Document::default();
    let a = cuboid([0.; 3], [20.; 3], doc);
    let b = cuboid([2., 2., -3.], [9., 9., 23.], doc);
    let c = cuboid([6., 5., -4.], [12., 11., 24.], doc);
    let d = cuboid([14., 2., -1.], [18., 9., 22.], doc);
    assert_eq!(check_ancestry(&a, &[], UNION, doc), 0);
    for which in [SUBTRACT, UNION, INTERSECT] {
        assert_eq!(check_ancestry(&a, &[&b], which, doc), 8);
        for tools in [[&b, &c], [&c, &b]] {
            assert!(check_ancestry(&a, &tools, which, doc) > 0);
        }
        if which != INTERSECT {
            for tools in [[&b, &c, &d], [&d, &c, &b], [&b, &d, &c]] {
                assert!(check_ancestry(&a, &tools, which, doc) > 0);
            }
        }
    }
}

#[test]
fn older_intentional_dividers_cut_again_are_not_fresh() {
    use scx_num::{
        frame::Frame,
        vector3d::{Point3, Vec3},
    };
    use scx_surface::{Plane, Surface};
    let doc = Document::default();
    let a = cuboid([0.; 3], [20.; 3], doc);
    let frame = Frame::new(Point3::new(10., 0., 0.), Vec3::X, Vec3::Y).unwrap();
    let cutter = Surface::Plane(Plane::new(frame));
    let faces = a.faces().map(scx_brep::Face::id).collect::<Vec<_>>();
    let split = crate::split_faces(
        &a,
        &faces,
        &[crate::Tool::Surface(&cutter)],
        &mut scx_brep::op::PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    assert!(split.faces().len() > 6);
    let cut = cuboid([8., 3., -1.], [12., 8., 21.], doc);
    let other = cuboid([6., 10., -2.], [13., 15., 22.], doc);
    for which in [SUBTRACT, UNION, INTERSECT] {
        assert!(check_ancestry(&split, &[&cut], which, doc) > 0);
        assert!(check_ancestry(&cut, &[&split], which, doc) > 0);
        if which != INTERSECT {
            assert!(check_ancestry(&split, &[&cut, &other], which, doc) > 0);
        }
    }
}
