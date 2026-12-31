// Written for solidcorex. Apache-2.0.
//! A slot's mouth chamfered wider than the strip between the slot and a groove beside it (row `PF12822`):
//! the chamfers go on over the groove and take the stock on its far side, as if the groove were not there.
//! The cut was ended at the groove's near side, as at a wall a peg stands on, and the stock past it was
//! left standing without a word. So it was at one edge beside a groove or a step, with no slot. A peg on such
//! a wall still stays whole.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
/// The part's length, and the slot's inner end, sides and floor.
const LONG: f64 = 34.0;
const INNER: f64 = 12.0;
const SIDES: [f64; 2] = [-3.5, 3.5];
const FLOOR: f64 = 17.0;
/// The part's top.
const TOP: f64 = 24.0;
const SIZE: [f64; 2] = [5.5, 5.5];
/// A groove's depth, a hair over the resolution.
const HAIR: f64 = 2e-5;

type Boxed = ([f64; 3], [f64; 3]);

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn block((a, b): Boxed) -> Brep {
    let frame = Frame::new(Point3::new(a[0], a[1], a[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [b[0] - a[0], b[1] - a[1], b[2] - a[2]].map(Length::from_mm);
    made::block(&frame, size, &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with(Proofs::Prove, |cx| boolean(a, b, how, cx))
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    let (mut s, acc) = (Scratch::new(), RelAccuracy::new(1e-12).unwrap());
    volume(b, acc, &mut s, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .value
}

/// `b` at the scale `s`; a coordinate `d` mm short of a place by [`HAIR`] keeps that depth.
fn at(s: f64, (a, b): Boxed) -> Boxed {
    let to = |x: f64| {
        let whole = (x * 4.0).round() / 4.0;
        whole * s + (x - whole)
    };
    (a.map(to), b.map(to))
}

/// The part with its slot, out past the end `x = LONG`; `width` is where it ends at y > 0.
fn slotted(s: f64, width: f64) -> Brep {
    let stock = block(at(s, ([0.0, -18.0, 0.0], [LONG, width, TOP])));
    let slot = at(s, ([INNER, SIDES[0], FLOOR], [50.0, SIDES[1], 40.0]));
    op(&stock, &block(slot), BooleanOp::Subtract)
}

/// The slot's six mouth edges: three on the top and three on the end.
fn mouth(b: &Brep, s: f64) -> Vec<EdgeId> {
    let near = |a: f64, b: f64| (a - b).abs() < 1e-6 * s.max(1.0);
    let picks: Vec<_> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            let [x, y, z] = [p.x / s, p.y / s, p.z / s];
            let wall = near(x, INNER) || near(y.abs(), SIDES[1]) || near(z, FLOOR);
            let inside = y.abs() < SIDES[1] + 1e-6 && z > FLOOR - 1e-6 && x > INNER - 1e-6;
            wall && inside && (near(x, LONG) || near(z, TOP))
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(picks.len(), 6);
    picks
}

/// The mouth chamfered, `out` back along the part's top or end and `into` down the slot's own faces.
fn chamfered(b: &Brep, s: f64, [out, into]: [f64; 2], proofs: Proofs) -> Result<Brep, InsertError> {
    let mm = |x: f64| Length::from_mm(x * s);
    let outer = |e: EdgeId| {
        let near = |a: f64, b: f64| (a - b).abs() < 1e-6 * s.max(1.0);
        let flat = |f: &scx_brep::FaceId, k: usize, at: f64| {
            let corner = |u: scx_brep::Use<'_>| u.edge().start().point();
            b.face(*f)
                .unwrap()
                .uses()
                .map(corner)
                .all(|p| near([p.x, p.y, p.z][k], at * s))
        };
        let mut faces = b.edge(e).unwrap().fins().map(|x| x.face);
        faces.find(|f| flat(f, 2, TOP) || flat(f, 0, LONG)).unwrap()
    };
    let ask = |edges, size| BlendAsk {
        edges,
        size: Size::Chamfer(size),
        section: Section::Chord,
    };
    let asks: Vec<BlendAsk> = if out == into {
        vec![ask(mouth(b, s), Chamfer::Equal(mm(out)))]
    } else {
        let two = |e| Chamfer::Distances {
            first: mm(out),
            second: mm(into),
            along: outer(e),
        };
        mouth(b, s)
            .into_iter()
            .map(|e| ask(vec![e], two(e)))
            .collect()
    };
    with(proofs, |cx| blend(b, &asks, cx)).map(|d| d.done.body)
}

fn clean(b: &Brep, proofs: Proofs) -> bool {
    with(proofs, |cx| scx_check::check(b, cx, Scope::Full))
        .is_ok_and(|f| f.class == Class::Solid && f.list.is_empty() && f.undecided.is_empty())
}

/// What is cut from the part beside its slot, a box or two, and what the chamfers then do.
fn cuts() -> Vec<(&'static str, Vec<Boxed>)> {
    let (far, high) = (50.0, 40.0);
    let mut out = Vec::new();
    // (y > 0 and its mirror image)
    for (side, mirrored) in [("right", false), ("left", true)] {
        let mut add = |what: &str, boxes: Vec<Boxed>| {
            let turned = boxes.into_iter().map(|(a, b)| {
                if mirrored {
                    ([a[0], -b[1], a[2]], [b[0], -a[1], b[2]])
                } else {
                    (a, b)
                }
            });
            let name: &'static str = Box::leak(format!("{what}, {side}").into_boxed_str());
            out.push((name, turned.collect()));
        };
        // across the end, from bottom to top: the strip beside the slot is 1.25 wide
        add("end groove", vec![([31.5, 4.75, -9.0], [far, 6.5, high])]);
        add(
            "end groove a hair deep",
            vec![([LONG - HAIR, 4.75, -9.0], [far, 6.5, high])],
        );
        add(
            "blind end groove",
            vec![([31.5, 4.75, 9.0], [far, 6.5, high])],
        );
        // along the top, over the part's whole length
        add("top groove", vec![([-9.0, 5.0, 21.5], [far, 6.75, high])]);
        add(
            "top groove a hair deep",
            vec![([-9.0, 5.0, TOP - HAIR], [far, 6.75, high])],
        );
        add(
            "short top groove",
            vec![([20.0, 5.0, 21.5], [far, 6.75, high])],
        );
        // wider than the chamfer goes, its floor in the chamfer
        add(
            "wide top groove",
            vec![([-9.0, 5.0, 23.0], [far, 12.0, high])],
        );
        // the stock past it is lower, or there is no far side: a step
        let low = ([-9.0, 6.75, 23.25], [far, 30.0, high]);
        add(
            "top groove, lower past it",
            vec![([-9.0, 5.0, 21.5], [far, 6.75, high]), low],
        );
        add("step", vec![([-9.0, 5.0, 23.0], [far, 30.0, high])]);
        // stock left across the groove, which its near wall goes round
        add(
            "groove in two about a web",
            vec![
                ([-9.0, 5.0, 16.0], [22.0, 6.75, high]),
                ([26.0, 5.0, 16.0], [far, 6.75, high]),
                ([20.0, 5.0, 21.5], [28.0, 6.75, high]),
                ([31.0, 5.0, -9.0], [far, 6.75, 17.0]),
            ],
        );
    }
    out
}

/// The volume is the part's less what the same chamfers take of the part without the groove, where nothing
/// is in their way: the groove takes some of that before.
#[test]
fn chamfers_go_on_past_a_groove_beside_the_slot() {
    go_on(SIZE);
}

/// The same with one distance along the part's faces and a shorter one down the slot's. Not beside a groove
/// through the whole part that ends inside the chamfers: a thin wedge still stays on its far side there, a
/// fault of its own that 0.5.0 has too.
#[test]
fn chamfers_of_two_distances_go_on_past_a_groove_too() {
    go_on([5.5, 3.5]);
}

fn go_on(size: [f64; 2]) {
    let mut wrong = Vec::new();
    for s in [1.0, 0.1, 100.0] {
        let plain = slotted(s, 18.0);
        let made = chamfered(&plain, s, size, Proofs::Prove).unwrap();
        let cut = op(&plain, &made, BooleanOp::Subtract);
        for (what, boxes) in cuts() {
            let through = ["end groove,", "top groove,"];
            if size[0] != size[1] && through.iter().any(|t| what.starts_with(t)) {
                continue;
            }
            let part = boxes.iter().fold(plain.clone(), |p, b| {
                op(&p, &block(at(s, *b)), BooleanOp::Subtract)
            });
            let want = vol(&op(&part, &cut, BooleanOp::Subtract));
            for proofs in BOTH {
                let row = format!("{what}, scale {s}, {proofs:?}");
                match chamfered(&part, s, size, proofs) {
                    Err(e) => wrong.push(format!("{row}: {e}")),
                    Ok(b) => {
                        let off = (vol(&b) - want) / (s * s * s);
                        println!("{row}: {off:.6}");
                        // (a face a hair off is out by up to the resolution over the band)
                        if off.abs() > 2e-3 / s.min(1.0) || !clean(&b, proofs) {
                            wrong.push(format!(
                                "{row}: off by {off:.6}, clean {}",
                                clean(&b, proofs)
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// What stands on the part's own side, 1.25 from the slot, stays whole: a peg, one with a bore along it
/// into the slot, and a long one from behind the slot's inner end on. The chamfer comes out through that side
/// at 24 - 5.5 + 1.25 = 19.75, over the lower part of each foot.
#[test]
fn what_stands_on_the_side_past_the_strip_stays_whole() {
    let mut wrong = Vec::new();
    for s in [1.0, 0.1, 100.0] {
        let plain = slotted(s, 4.75);
        for (what, a, b, bored) in [
            ("peg", [20.0, 4.75, 17.5], [23.0, 8.0, 21.0], false),
            ("bored peg", [20.0, 4.75, 17.5], [23.0, 8.0, 21.0], true),
            ("long peg", [13.0, 4.75, 17.5], [27.0, 8.0, 21.0], false),
        ] {
            let mut part = op(&plain, &block(at(s, (a, b))), BooleanOp::Union);
            if bored {
                let hole = ([21.0, 3.0, 17.75], [21.5, 9.0, 18.0]);
                part = op(&part, &block(at(s, hole)), BooleanOp::Subtract);
            }
            for proofs in BOTH {
                let row = format!("{what}, scale {s}, {proofs:?}");
                // the chamfers of the part without it
                let cut = {
                    let made = chamfered(&plain, s, SIZE, Proofs::Prove).unwrap();
                    vol(&plain) - vol(&made)
                };
                match chamfered(&part, s, SIZE, proofs) {
                    Err(e) => wrong.push(format!("{row}: {e}")),
                    Ok(b) => {
                        let off = (vol(&part) - cut - vol(&b)) / (s * s * s);
                        println!("{row}: {off:.6}");
                        if off.abs() > 1e-6 || !clean(&b, proofs) {
                            wrong.push(format!(
                                "{row}: off by {off:.6}, clean {}",
                                clean(&b, proofs)
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A peg in the groove, on its near side, and the chamfers reach it and the stock past the groove. No one
/// plane ends the cut rightly there: it is refused by name, or it goes through both. It never stops short of
/// the stock without a word.
#[test]
fn a_peg_in_the_groove_never_leaves_the_stock_past_it_standing() {
    let mut wrong = Vec::new();
    let plain = slotted(1.0, 18.0);
    let made = chamfered(&plain, 1.0, SIZE, Proofs::Prove).unwrap();
    let cut = op(&plain, &made, BooleanOp::Subtract);
    for (what, groove, peg) in [
        // its foot held below the chamfer, and taken whole by it
        (
            "along the top",
            ([-9.0, 5.0, 16.0], [50.0, 6.75, 40.0]),
            ([14.0, 5.0, 18.0], [17.0, 5.75, 22.0]),
        ),
        (
            "across the end",
            ([31.5, 4.75, -9.0], [50.0, 6.5, 40.0]),
            ([32.25, 4.75, 18.0], [33.25, 5.5, 20.0]),
        ),
    ] {
        let part = op(&plain, &block(groove), BooleanOp::Subtract);
        let part = op(&part, &block(peg), BooleanOp::Union);
        let want = vol(&op(&part, &cut, BooleanOp::Subtract));
        for proofs in BOTH {
            match chamfered(&part, 1.0, SIZE, proofs) {
                Err(e) => println!("{what}, {proofs:?}: {e}"),
                Ok(b) => {
                    let off = vol(&b) - want;
                    println!("{what}, {proofs:?}: {off:.6}");
                    if off.abs() > 1e-6 {
                        wrong.push(format!("{what}, {proofs:?}: off by {off:.6}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A block 50 x 30 x 26, its top edge at x = 0 chamfered 9, and beside it over the whole edge a groove or a
/// step 2.5 deep from x = 3.5: no slot, one edge. The chamfer takes a triangle of 9 x 9 / 2 less what is gone
/// of it: `min(2.5, 9 - x)` high from 3.5 to the groove's far side or to 9.
#[test]
fn a_chamfer_of_one_edge_goes_on_past_a_groove_or_a_step() {
    let gone = |to: f64| {
        // whole to 6.5, then under the chamfer's slope
        let slope = |x: f64| 9.0 * x - 0.5 * x * x;
        3.0 * 2.5 + slope(to) - slope(6.5)
    };
    for (what, to, gone) in [("groove", 8.0, gone(8.0)), ("step", 60.0, gone(9.0))] {
        for s in [1.0, 0.1, 100.0] {
            let stock = block(at(s, ([0.0; 3], [50.0, 30.0, 26.0])));
            let tool = block(at(s, ([3.5, -5.0, 23.5], [to, 35.0, 40.0])));
            let part = op(&stock, &tool, BooleanOp::Subtract);
            let edge = part
                .edges()
                .find(|e| {
                    let on = |p: Point3| p.x.abs() < 1e-6 * s && (p.z - 26.0 * s).abs() < 1e-6 * s;
                    on(e.start().point()) && on(e.end().point())
                })
                .unwrap()
                .id();
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(Chamfer::Equal(Length::from_mm(9.0 * s))),
                section: Section::Chord,
            };
            let deep = 2.5 * (to.min(50.0) - 3.5);
            let want = 30.0 * (50.0 * 26.0 - deep - (40.5 - gone));
            for proofs in BOTH {
                let b = with(proofs, |cx| blend(&part, std::slice::from_ref(&ask), cx));
                let b = b.unwrap().done.body;
                let off = vol(&b) / (s * s * s) - want;
                assert!(
                    off.abs() < 1e-6,
                    "{what}, scale {s}, {proofs:?}: off by {off}"
                );
                assert!(clean(&b, proofs), "{what}, scale {s}, {proofs:?}");
            }
        }
    }
}
