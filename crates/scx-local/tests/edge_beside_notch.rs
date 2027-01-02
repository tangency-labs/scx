// Written for solidcorex. Apache-2.0.
//! Row PF12230: a block's end moved in or out beside a bevel along it, with a notch through the end whose floor stands
//! at the bevel's lower edge. The end borders on the bevel along the line of the floor, as an underside does on a
//! leaning bar that goes out through a side (row PF11966). But the floor ends at the notch's own walls, or goes on in
//! a slot behind the bevel, and what stands there does not lean out over it: the bevel is trimmed, as with the floor
//! above that edge or below it.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use crate::common;

use common::move_in_plane as move_faces;
use common::{doc, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_local::Motion;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// From and to along x, y and z.
type Span3 = [[f64; 2]; 3];

fn slab([x, y, z]: Span3) -> Brep {
    let at = Frame::new(Point3::new(x[0], y[0], z[0]), Vec3::Z, Vec3::X).unwrap();
    let size = [x, y, z].map(|[a, b]| mm(b - a));
    with_cx(|cx| scx_make::block(&at, size, cx).unwrap().body)
}

/// The outline (x, z) of a block 18 long and 14 high, its end at x = `end`, over y from 0 to 16, less the `notches`.
/// The upper edge of the end is taken off through (18, 14 - `down`) and (18 - `back`, 14), carried on past both.
fn part(end: f64, [back, down]: [f64; 2], notches: &[Span3]) -> Brep {
    let foot = 14.0 - down - (end - 18.0) * down / back;
    let q = Point2::new;
    let corners = [
        q(0.0, 0.0),
        q(end, 0.0),
        q(end, foot),
        q(18.0 - back, 14.0),
        q(0.0, 14.0),
    ];
    let sides = corners.iter().zip(corners.iter().cycle().skip(1));
    let sides = sides.map(|(&start, &end)| Segment::Line { start, end });
    less(&over(sides.collect(), [0.0, 16.0]), notches)
}

/// The outline of `sides`, as (x, z), over y from `from` to `to`.
fn over(sides: Vec<Segment>, [from, to]: [f64; 2]) -> Brep {
    let on = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    with_cx(|cx| {
        let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(-to), mm(-from));
        scx_make::extrude(&region, &on, span, cx).unwrap().body
    })
}

fn less(b: &Brep, notches: &[Span3]) -> Brep {
    notches.iter().fold(b.clone(), |b, &n| {
        let mut own = PlainCx::new();
        let cut = boolean(&b, &slab(n), BooleanOp::Subtract, &mut own.cx(&doc()));
        cut.unwrap().body
    })
}

/// The volume of `b`, its full check clean.
fn size(b: &Brep) -> f64 {
    with_cx(|cx| {
        let check = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
        assert!(check.is_clean(), "{check:?}");
        let to = scx_mass::RelAccuracy::new(1e-12).unwrap();
        let mut budget = scx_num::budget::Budget::unlimited();
        scx_mass::volume(b, to, cx.scratch, &mut budget, cx.stop)
            .unwrap()
            .value
    })
}

/// `b` with its end at x = 18 moved out by `by`.
fn moved(b: &Brep, by: f64) -> Result<Brep, String> {
    let at = |f: &scx_brep::Face<'_>| {
        f.outward_flat()
            .is_some_and(|(p, n)| n.x > 0.999_999_9 && (p.x - 18.0).abs() < 1e-7)
    };
    let f = b.faces().find(at).unwrap().id();
    with_cx(|cx| move_faces(b, &[f], Motion::Offset(mm(by)), cx))
        .map(|m| m.body)
        .map_err(|e| format!("{e:?}"))
}

/// A row that is wrong, or refused where it may not be.
fn fault(of: &str, got: Result<Brep, String>, want: f64, may_refuse: bool) -> Option<String> {
    match got.map(|b| size(&b)) {
        Ok(v) if (v - want).abs() < 1e-6 => None,
        Err(_) if may_refuse => None,
        got => Some(format!("{of}: {got:?} for {want}")),
    }
}

#[test]
fn an_end_trims_the_bevel_beside_a_notch_whose_floor_is_at_its_foot() {
    let mut bad: Vec<String> = Vec::new();
    for bevel @ [back, down] in [[4.0, 4.0], [1.5, 1.5], [1.2, 3.6], [3.6, 1.2]] {
        let foot = 14.0 - down;
        let deep = 17.6 - back;
        let x = [deep, 30.0];
        // The floor at the bevel's foot, as near to it as the resolution, and well off it.
        for floor in [0.0, 4e-6, -4e-6, 0.4, -0.4] {
            let z = [foot + floor, 30.0];
            let side = [x, [-1.0, 5.0], z];
            let middle = [x, [6.0, 11.0], z];
            // Slots across, behind the bevel, their floor level with the notch's: over a part of it, over no
            // more of it than the resolution, and over all of it.
            let slot = |from: f64, to: f64| [[deep - 2.0, deep], [from, to], z];
            for (kind, notches) in [
                ("side", vec![side]),
                ("middle", vec![middle]),
                ("two", vec![side, [x, [11.0, 17.0], z]]),
                ("one wide end", vec![middle, slot(3.0, 11.0)]),
                ("wide by a hair", vec![middle, slot(6.0 - 4e-6, 13.0)]),
                ("across", vec![middle, slot(-1.0, 17.0)]),
            ] {
                let b = part(18.0, bevel, &notches);
                for by in [-0.25 * back, -0.7 * back, 0.3] {
                    let of = format!("{bevel:?} {floor} {kind} {by}");
                    let want = size(&part(18.0 + by, bevel, &notches));
                    // Moved out past a floor at the bevel's foot or below it, the end would lose an edge.
                    let may_refuse = by > 0.0 && floor < 0.1;
                    bad.extend(fault(&of, moved(&b, by), want, may_refuse));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// A round in place of the bevel. One tangent to the end belongs to it: its move is refused by name.
#[test]
fn an_end_trims_the_round_beside_a_notch_whose_floor_is_at_its_foot() {
    let mut bad: Vec<String> = Vec::new();
    let q = Point2::new;
    for (centre, foot, back, tangent) in [
        (q(15.0, 11.0), 11.0, 15.0, true),
        (q(14.0, 10.0), 12.0, 16.0, false),
    ] {
        let line = |start, end| Segment::Line { start, end };
        let base = over(
            vec![
                line(q(0.0, 0.0), q(18.0, 0.0)),
                line(q(18.0, 0.0), q(18.0, foot)),
                Segment::Arc {
                    centre,
                    start: q(18.0, foot),
                    end: q(back, 14.0),
                    sense: Sense::Forward,
                },
                line(q(back, 14.0), q(0.0, 14.0)),
                line(q(0.0, 14.0), q(0.0, 0.0)),
            ],
            [0.0, 16.0],
        );
        let notch = [[12.0, 30.0], [6.0, 11.0], [foot, 30.0]];
        for notches in [
            vec![notch],
            vec![notch, [[10.0, 12.0], [-1.0, 17.0], [foot, 30.0]]],
        ] {
            let b = less(&base, &notches);
            for by in [-0.3, -1.1] {
                let of = format!("{foot} {} {by}", notches.len());
                let want = size(&less(
                    &b,
                    &[[[18.0 + by, 30.0], [-1.0, 17.0], [-1.0, 15.0]]],
                ));
                bad.extend(fault(&of, moved(&b, by), want, tangent));
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The polygon (x, z) `at` over y from `from` to `to`.
fn prism(at: &[[f64; 2]], y: [f64; 2]) -> Brep {
    let corner = |i: usize| {
        let [x, z] = at.get(i % at.len()).copied().unwrap();
        Point2::new(x, z)
    };
    let side = |i| Segment::Line {
        start: corner(i),
        end: corner(i + 1),
    };
    over((0..at.len()).map(side).collect(), y)
}

/// Two notches at the ends of one bevel, their floors at its foot, and undercut slots behind them. The wall of the one
/// slot is parallel to the bevel over all of it, the other's over a part. Whatever edge the end's outline starts on,
/// in what order the slots were cut and on which side they lie, the move has one answer: the end trimmed, or a refusal
/// by name wherever a slot's wall overhangs the floor: a slab between two parallel planes is a bar's as well as a
/// bevel's, and the faces do not say which.
#[test]
fn an_end_is_moved_alike_whatever_edge_its_outline_starts_on() {
    let mut bad: Vec<String> = Vec::new();
    let whole = [[10.0, 10.0], [12.0, 10.0], [7.0, 15.0], [5.0, 15.0]];
    let partly = [[13.0, 10.0], [14.0, 10.0], [12.0, 15.0], [11.0, 15.0]];
    let upright = [[10.0, 10.0], [12.0, 10.0], [12.0, 15.0], [10.0, 15.0]];
    let sloped = [[10.0, 10.0], [12.0, 10.0], [10.0, 15.0], [8.0, 15.0]];
    let between = [2.0, 13.0];
    for (kind, first, second, refused) in [
        ("both", Some((whole, between)), Some(partly), true),
        ("the parallel one", Some((whole, between)), None, true),
        ("the part one", None, Some(partly), true),
        ("upright", Some((upright, between)), None, false),
        ("less steep", Some((sloped, between)), None, true),
        ("none", None, None, false),
        (
            "a parallel one across",
            Some((whole, [-1.0, 17.0])),
            None,
            true,
        ),
        (
            "an upright one across",
            Some((upright, [-1.0, 17.0])),
            None,
            false,
        ),
    ] {
        for (mirrored, back) in [(false, false), (true, false), (false, true), (true, true)] {
            let y = |[a, b]: [f64; 2]| {
                if mirrored {
                    [16.0 - b, 16.0 - a]
                } else {
                    [a, b]
                }
            };
            let rect = |x: f64| [[x, 10.0], [30.0, 10.0], [30.0, 20.0], [x, 20.0]];
            let mut tools = vec![
                prism(&rect(9.0), y([-1.0, 4.0])),
                prism(&rect(12.8), y([12.0, 17.0])),
            ];
            tools.extend(first.map(|(at, over)| prism(&at, y(over))));
            tools.extend(second.map(|at| prism(&at, y([9.0, 14.0]))));
            if back {
                tools.reverse();
            }
            let mut own = PlainCx::new();
            let b = tools.iter().fold(part(18.0, [4.0, 4.0], &[]), |b, t| {
                boolean(&b, t, BooleanOp::Subtract, &mut own.cx(&doc()))
                    .unwrap()
                    .body
            });
            // The end is 16 wide and 10 high, and the bevel's wedge 8 wide between the notches.
            let want = size(&b) - 164.0;
            let end = |b: &Brep| {
                let at = |f: &scx_brep::Face<'_>| {
                    f.outward_flat()
                        .is_some_and(|(p, n)| n.x > 0.999_999_9 && (p.x - 18.0).abs() < 1e-7)
                };
                b.faces().find(at).unwrap().id()
            };
            for start in 0..6 {
                let mut d = b.edit();
                let record = d.face_mut(end(&b)).unwrap();
                assert_eq!(record.loops[0].uses.len(), 6);
                record.loops[0].uses.rotate_left(start);
                let turned = d.finish(&doc()).map_err(|u| u.cause).unwrap().0;
                let of = format!("{kind} {mirrored} {back} {start}");
                let got = moved(&turned, -1.0);
                if refused && !got.as_ref().is_err_and(|e| e.contains("PassesEnd")) {
                    bad.push(format!("{of}: made, {:?}", got.map(|b| size(&b) - want)));
                } else {
                    bad.extend(fault(&of, got, want, refused));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
