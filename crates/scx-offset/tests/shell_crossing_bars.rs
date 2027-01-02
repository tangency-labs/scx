// Written for solidcorex. Apache-2.0.
//! Shells of two crossing bars, with a wall that pulls their moved sides apart (issue #4755): one
//! hollow, its way from bar to bar rounded about the edge they meet in.
//!
//! The volumes are by hand, from one integral along that edge: both bars' own walls, less the wall under
//! the part of each side that lies in the other bar, and the sector of the wall's radius between the
//! two normals about each point of the edge, its bend taken into account. An open end takes the disc of
//! the moved radius off, one wall deep.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_offset::{Join, OffsetError, OffsetUnsupported, ShellWhy, offset_faces, shell};

use crate::sc_b11::{cylinder, frame, shelled, union, vol, with_cx};
use crate::shell_parted_edges::on_nets;

const ALONG_X: [f64; 3] = [1.0, 0.0, 0.0];
const ENDS: [[f64; 3]; 4] = [
    [20.0, 0.0, 0.0],
    [-20.0, 0.0, 0.0],
    [0.0, 20.0, 8.0],
    [0.0, -20.0, 8.0],
];

/// The place `by` back from `middle`.
fn back([x, y, z]: [f64; 3], [a, b, c]: [f64; 3], by: f64) -> [f64; 3] {
    [x - by * a, y - by * b, z - by * c]
}

/// A bar 40 long about `middle`.
fn bar(middle: [f64; 3], along: [f64; 3], r: f64) -> Brep {
    cylinder(back(middle, along, 20.0), along, r, 40.0)
}

/// A bar of radius `r` along x, and one of radius `s`, `apart` above it and turned by `degrees`.
fn bars(r: f64, s: f64, apart: f64, degrees: f64) -> [Brep; 2] {
    let (sin, cos) = (sin(degrees.to_radians()), cos(degrees.to_radians()));
    let along = if degrees == 90.0 {
        [0.0, 1.0, 0.0]
    } else {
        [cos, sin, 0.0]
    };
    [bar([0.0; 3], ALONG_X, r), bar([0.0, 0.0, apart], along, s)]
}

fn equal_bars() -> Brep {
    let [a, b] = bars(5.0, 5.0, 8.0, 90.0);
    union(&a, &b)
}

/// The closed shells of [`equal_bars`].
const CLOSED: [(f64, f64); 6] = [
    (1.0, 2_382.437_344),
    (1.5, 3_338.614_048),
    (2.0, 4_146.473_689),
    (2.5, 4_812.299_450),
    (3.0, 5_342.374_517),
    (3.4, 5_672.916_372),
];

/// What is wrong with the shell of `b`, if anything: its volume, the full check, the sides of its
/// skins (two each: a closed shell has its outside and one hollow).
fn wrong(name: &str, b: &Brep, open: &[[f64; 3]], wall: f64, want: f64) -> Option<String> {
    let made = match shelled(b, open, wall) {
        Ok(made) => made,
        Err(e) => return Some(format!("{name} {wall}: {e:?}")),
    };
    let got = vol(&made);
    let full = with_cx(|cx| scx_check::check(&made, cx, scx_check::Scope::Full).unwrap());
    let shells = made.shells().len();
    println!("{name} {wall}: {got:.6} for {want:.6}, {shells} shells");
    let one = shells == if open.is_empty() { 4 } else { 2 };
    ((got - want).abs() > 1e-6 * want || !full.list.is_empty() || !one).then(|| {
        format!(
            "{name} {wall}: {got} for {want}, {shells} shells, {:?}",
            full.list
        )
    })
}

fn all_right(rows: impl IntoIterator<Item = Option<String>>) {
    let wrong: Vec<String> = rows.into_iter().flatten().collect();
    assert!(wrong.is_empty(), "{wrong:#?}");
}

#[test]
fn closed_bars_have_one_rounded_hollow() {
    let b = equal_bars();
    all_right(CLOSED.map(|(wall, want)| wrong("closed", &b, &[], wall, want)));
}

#[test]
fn bars_open_at_one_end_or_two_have_one_rounded_hollow() {
    let b = equal_bars();
    let opens: [(&str, &[[f64; 3]]); 4] = [
        ("one end", &ENDS[..1]),
        ("the other bar's end", &ENDS[3..]),
        ("both ends of one bar", &ENDS[..2]),
        ("an end of each bar", &ENDS[1..3]),
    ];
    let rows = opens.into_iter().flat_map(|(name, open)| {
        CLOSED[..4].iter().map(move |&(wall, closed)| {
            let ends: f64 = open
                .iter()
                .map(|_| PI * (5.0 - wall) * (5.0 - wall) * wall)
                .sum();
            (name, open, wall, closed - ends)
        })
    });
    all_right(rows.map(|(name, open, wall, want)| wrong(name, &b, open, wall, want)));
}

/// Unlike radii, a slanted crossing, and either bar given first.
#[test]
fn unlike_and_slanted_bars_have_one_rounded_hollow() {
    let bodies = [
        (
            [5.0, 4.0, 7.0, 90.0],
            [(1.5, 2_919.700_557), (3.0, 4_550.283_220)].as_slice(),
        ),
        (
            [5.0, 5.0, 8.0, 60.0],
            &[(1.5, 3_323.566_877), (1.75, 3_745.581_150)],
        ),
        ([6.0, 6.0, 10.0, 90.0], &[(1.5, 4_215.438_497)]),
        ([5.0, 3.0, 4.0, 90.0], &[(2.2, 3_160.548_880)]),
    ];
    let mut rows = Vec::new();
    for ([r, s, apart, degrees], walls) in bodies {
        let [a, b] = bars(r, s, apart, degrees);
        for (order, body) in [("", union(&a, &b)), (", turned about", union(&b, &a))] {
            for &(wall, want) in walls {
                let name = format!("{r} {s} {apart} {degrees}{order}");
                rows.push(wrong(&name, &body, &[], wall, want));
            }
        }
    }
    all_right(rows);
}

#[test]
fn bars_on_splines_have_the_same_hollow() {
    let b = on_nets(&equal_bars());
    all_right(
        [CLOSED[0], CLOSED[1], CLOSED[3]].map(|(wall, want)| wrong("splines", &b, &[], wall, want)),
    );
}

/// While the moved sides meet, the corner between them stays sharp: the body less the two moved bars.
#[test]
fn bars_whose_moved_sides_meet_keep_a_sharp_corner() {
    let b = equal_bars();
    for wall in [0.5, 0.9, 0.99] {
        let [x, y] = [
            cylinder(
                [-20.0 + wall, 0.0, 0.0],
                ALONG_X,
                5.0 - wall,
                40.0 - 2.0 * wall,
            ),
            cylinder(
                [0.0, -20.0 + wall, 8.0],
                [0.0, 1.0, 0.0],
                5.0 - wall,
                40.0 - 2.0 * wall,
            ),
        ];
        let want = vol(&b) - vol(&union(&x, &y));
        all_right([wrong("sharp", &b, &[], wall, want)]);
    }
}

/// From some wall on the tube about the edge folds over itself: refused, as solidcore refuses it. Two
/// hollows are wrong there too, also once the way between them has closed (4.13): a strip of the round stays
/// along the edge, and at a wall of 4.3 they leave 2.2 too much.
#[test]
fn a_wall_at_which_the_round_folds_is_refused_by_name() {
    let [a, b] = bars(5.0, 5.0, 8.0, 60.0);
    let rows = [
        (equal_bars(), [3.5, 4.0, 4.3], 3.478_965),
        (union(&a, &b), [1.9, 2.5, 4.0], 1.82),
    ];
    for (body, walls, folds) in rows {
        for wall in walls {
            match shelled(&body, &[], wall) {
                Err(OffsetError::TubeFolds {
                    largest: Some(r), ..
                }) => {
                    println!("{wall}: up to {}", r.mm());
                    assert!(
                        r.mm() <= folds && r.mm() > 0.5 * folds,
                        "{wall}: {}",
                        r.mm()
                    );
                }
                made => panic!("{wall}: {:?}", made.map(|b| vol(&b))),
            }
        }
    }
}

/// Bars whose edge is rounded already: the round moves with them where its walls part. The bars rounded by
/// 0.5 are bars of 5.5 moved in by 0.5, so their hollow is the thicker bars' by 0.5 more.
#[test]
fn bars_with_their_edge_rounded_keep_one_hollow() {
    let thick = {
        let long = |middle: [f64; 3], along: [f64; 3]| {
            cylinder(back(middle, along, 20.5), along, 5.5, 41.0)
        };
        union(
            &long([0.0; 3], ALONG_X),
            &long([0.0, 0.0, 8.0], [0.0, 1.0, 0.0]),
        )
    };
    let asks: Vec<(FaceId, Length)> = (thick.faces())
        .map(|f| (f.id(), Length::from_mm(-0.5)))
        .collect();
    let b = with_cx(|cx| offset_faces(&thick, &asks, Join::Round, cx))
        .unwrap()
        .body;
    all_right([1.5, 2.0].map(|wall| {
        let hollow = vol(&thick) - vol(&shelled(&thick, &[], wall + 0.5).unwrap());
        wrong("rounded", &b, &[], wall, vol(&b) - hollow)
    }));
}

/// The same hollow wherever the walls' seams lie, one through the edge between the bars among them, with
/// proofs asked and without.
#[test]
fn the_hollow_does_not_turn_on_the_seams_or_the_proofs() {
    let seamed = |a: f64, b: f64| {
        let x = frame([-20.0, 0.0, 0.0], ALONG_X, [0.0, cos(a), sin(a)]);
        let y = frame([0.0, -20.0, 8.0], [0.0, 1.0, 0.0], [-cos(b), 0.0, sin(b)]);
        with_cx(|cx| {
            let mut bar = |f| {
                scx_make::cylinder(&f, Length::from_mm(5.0), Length::from_mm(40.0), cx)
                    .unwrap()
                    .body
            };
            (bar(x), bar(y))
        })
    };
    let turns = [
        (0.6131, 0.6131),
        (PI / 2.0, 0.0),
        (PI / 2.0, -PI / 2.0),
        (1.226, 1.9),
    ];
    let mut rows = Vec::new();
    for (a, b) in turns {
        let (x, y) = seamed(a, b);
        let body = union(&x, &y);
        for (wall, want) in [CLOSED[1], CLOSED[3]] {
            rows.push(wrong(
                &format!("seams at {a} and {b}"),
                &body,
                &[],
                wall,
                want,
            ));
        }
    }
    let b = equal_bars();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = shell(&b, &[], Length::from_mm(-1.5), Join::Extend, &mut cx);
        let (got, want) = (made.map(|d| vol(&d.body)), CLOSED[1].1);
        println!("{proofs:?}: {got:?}");
        if !got
            .as_ref()
            .is_ok_and(|got| (got - want).abs() <= 1e-6 * want)
        {
            rows.push(Some(format!("{proofs:?}: {got:?} for {want}")));
        }
    }
    all_right(rows);
}

/// Bars of radius 5, 8 apart, the lower one from x = -20 to `end`.
fn short_bar(end: f64) -> Brep {
    let x = cylinder([-20.0, 0.0, 0.0], ALONG_X, 5.0, 20.0 + end);
    union(&x, &bar([0.0, 0.0, 8.0], [0.0, 1.0, 0.0], 5.0))
}

fn with_proofs(b: &Brep, wall: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    shell(b, &[], Length::from_mm(-wall), Join::Extend, &mut cx).map(|d| d.body)
}

/// The round stands out to x = 4 along the lower bar, where the edge between the bars ends. The bar's
/// end, moved in by the wall, comes to it: with the end at 5 and a wall of 3.4 the round would leave only
/// 3 and 2.5 of wall at (2, 0.05, 2) and (2.5, 0.05, 1.8). Refused by name, with proofs and without.
/// As long as the moved end stands clear of the round the shell is the long bars' less the straight
/// piece that is gone.
#[test]
fn a_bar_end_that_comes_to_the_round_is_refused_by_name() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (end, wall) in [(5.0, 1.5), (5.0, 2.0), (5.0, 3.4), (7.3, 3.4), (7.399, 3.4)] {
            // the moved side's own rims cross where the end cuts them, which the offset sees first
            match with_proofs(&short_bar(end), wall, proofs) {
                Err(e) => {
                    println!("{proofs:?} {end} {wall}: {e:?}");
                    let named = [ErrorKind::Unsupported, ErrorKind::Refused];
                    assert!(named.contains(&e.kind()), "{proofs:?} {end} {wall}: {e:?}");
                }
                Ok(made) => {
                    let at = |[x, y, z]: [f64; 3]| {
                        let p = Point3::new(x, y, z);
                        let free = &mut Budget::unlimited();
                        scx_bodyq::classify_point(&made, p, free, &Stop::new())
                    };
                    let places = [[2.0, 0.05, 2.0], [2.5, 0.05, 1.8]].map(at);
                    panic!("{proofs:?} {end} {wall}: {} {places:?}", vol(&made));
                }
            }
        }
        for (end, (wall, long)) in [(7.41, CLOSED[5]), (8.0, CLOSED[5]), (6.1, CLOSED[2])] {
            let inner = 5.0 - wall;
            let want = long - PI * (25.0 - inner * inner) * (20.0 - end);
            let got = with_proofs(&short_bar(end), wall, proofs).map(|b| vol(&b));
            println!("{proofs:?} {end} {wall}: {got:?} for {want}");
            assert!(
                (got.as_ref()).is_ok_and(|got| (got - want).abs() < 1e-6 * want),
                "{proofs:?} {end} {wall}: {got:?} for {want}"
            );
        }
    }
}

/// The same where the edge between the bars is rounded by 0.5 already, so that the round is one of the
/// body's own faces and moves with it.
#[test]
fn a_bar_end_that_comes_to_a_round_the_body_has_is_refused_by_name() {
    let rounded = |end: f64| {
        let x = cylinder([-20.5, 0.0, 0.0], ALONG_X, 5.5, 21.0 + end);
        let y = cylinder([0.0, -20.5, 8.0], [0.0, 1.0, 0.0], 5.5, 41.0);
        let thick = union(&x, &y);
        let asks: Vec<(FaceId, Length)> = (thick.faces())
            .map(|f| (f.id(), Length::from_mm(-0.5)))
            .collect();
        with_cx(|cx| offset_faces(&thick, &asks, Join::Round, cx))
            .unwrap()
            .body
    };
    let made = shelled(&rounded(5.0), &[], 2.9);
    assert!(
        matches!(
            made,
            Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                ShellWhy::RoundMeets { .. }
            )))
        ),
        "{:?}",
        made.map(|b| vol(&b))
    );
    let [short, long] = [rounded(9.0), rounded(20.0)].map(|b| vol(&shelled(&b, &[], 2.0).unwrap()));
    let want = long - PI * (25.0 - 9.0) * 11.0;
    assert!((short - want).abs() < 1e-6 * want, "{short} for {want}");
}

/// Two bars across a third, their rounds 0.9 apart along it: each way is the one it is alone.
#[test]
fn two_bars_across_a_third_have_each_its_own_round() {
    let long = cylinder([-25.0, 0.0, 0.0], ALONG_X, 5.0, 60.0);
    let across = |x: f64| bar([x, 0.0, 7.0], [0.0, 1.0, 0.0], 5.0);
    let first = union(&long, &across(0.0));
    let second = union(&long, &across(10.02));
    let both = union(&first, &across(10.02));
    for wall in [2.0, 3.0] {
        let of = |b: &Brep| vol(&shelled(b, &[], wall).unwrap());
        let want = of(&first) + of(&second) - of(&long);
        all_right([wrong("two across", &both, &[], wall, want)]);
    }
}

/// On half of what its report says, or less, the shell is `Exhausted`, never another refusal.
#[test]
fn a_shell_of_bars_on_a_short_budget_says_so() {
    let b = equal_bars();
    let run = |wall: f64, grant: u64| {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(grant));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        (shell(&b, &[], Length::from_mm(-wall), Join::Extend, &mut cx))
            .map(|d| d.report.work)
            .map_err(|e| e.kind())
    };
    for wall in [1.5, 3.4] {
        let work = run(wall, u64::MAX).unwrap();
        for part in [2, 4, 16, 256, 4096] {
            let short = run(wall, work / part);
            assert_eq!(short, Err(ErrorKind::Exhausted), "{wall}: {work} / {part}");
        }
        assert_eq!(run(wall, 0), Err(ErrorKind::Exhausted), "{wall}: 0");
    }
}
