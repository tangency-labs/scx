// Written for solidcorex. Apache-2.0.
//! A side moved beside a rounded corner that a hole cuts right through, so that the round is two
//! strips: the round follows at its radius and the hole stays, as if it were drilled after the move
//! (solidcore's #41724; row PF10906).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{HoleWhy, Join, OffsetError, OffsetUnsupported, offset_faces};

use crate::sc_b12::{
    block, common, counts, cut, cylinder, extrude_in, face_at, fillet, frame, mm, polygon, rel,
    vol, with_cx,
};

/// A plate 10 thick over x 0 to `x`, y `y` to 40, the corner at (x, y) rounded by `r`.
fn plate([x, y]: [f64; 2], r: f64) -> Brep {
    let b = block([0.0, y, 0.0], [x, 40.0 - y, 10.0]);
    fillet(&b, &[[x, y, 5.0]], r)
}

/// An upright bore of `q` at `at`, from `from` up.
fn bore(at: [f64; 2], q: f64, from: f64) -> Brep {
    cylinder([at[0], at[1], from], [0.0, 0.0, 1.0], q, 40.0)
}

/// `b` with the faces at `picks` moved by `d`, held to `want` made that way from the start.
fn follows(b: &Brep, picks: &[([f64; 3], f64)], want: &Brep, what: &str) {
    let asks: Vec<_> = picks.iter().map(|&(p, d)| (face_at(b, p), mm(d))).collect();
    let done = with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let made = &done.body;
    let report = with_cx(|cx| scx_check::check(made, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
    let (got, is) = (vol(made), vol(want));
    assert!(rel(got, is) < 1e-9, "{what}: {got} for {is}");
    assert_eq!(counts(made), counts(want), "{what}");
}

/// The row's part: a plate 40 x 40 x 10, the corner rounded 10, a hole of 3 at (36, 4). The volumes
/// of the first four are solidcore's.
#[test]
fn a_corner_cut_by_a_hole_follows_its_side() {
    let hole = bore([36.0, 4.0], 3.0, -5.0);
    let b = cut(&plate([40.0, 0.0], 10.0), &hole);
    for (d, known) in [
        (-1.0, Some(15_206.361_9)),
        (0.5, Some(15_745.102_9)),
        (2.0, Some(16_306.36)),
        (5.0, Some(17_502.65)),
        (-3.0, None),
        (-1e-5, None),
        (1e-5, None),
    ] {
        let want = cut(&plate([40.0, -d], 10.0), &hole);
        if let Some(v) = known {
            assert!((vol(&want) - v).abs() < 1e-2, "{d}: {}", vol(&want));
        }
        follows(&b, &[([10.0, 0.0, 5.0], d)], &want, &format!("front {d}"));
        let want = cut(&plate([40.0 + d, 0.0], 10.0), &hole);
        follows(&b, &[([40.0, 30.0, 5.0], d)], &want, &format!("side {d}"));
        // both at once, asked in either order
        let want = cut(&plate([40.0 + d, -d], 10.0), &hole);
        let both = [([10.0, 0.0, 5.0], d), ([40.0, 30.0, 5.0], d)];
        follows(&b, &both, &want, &format!("both {d}"));
        follows(&b, &[both[1], both[0]], &want, &format!("both, turned {d}"));
    }
}

/// A countersunk hole keeps its cone. A blind one leaves the round whole under it, and does not fill:
/// refused by name.
#[test]
fn a_countersunk_hole_stays_and_a_blind_one_is_refused() {
    let sink = {
        let rim = [
            [0.0, -5.0],
            [2.0, -5.0],
            [2.0, 7.0],
            [7.0, 12.0],
            [0.0, 12.0],
        ];
        with_cx(|cx| {
            let region =
                scx_planar::Region::new(polygon(&rim), Vec::new(), cx.doc.resolution()).unwrap();
            let f = frame([36.0, 4.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
            scx_make::revolve(&region, &f, scx_make::Turn::Full, cx)
                .unwrap()
                .body
        })
    };
    let b = cut(&plate([40.0, 0.0], 10.0), &sink);
    for d in [-1.0, 0.5] {
        let want = cut(&plate([40.0, -d], 10.0), &sink);
        follows(&b, &[([10.0, 0.0, 5.0], d)], &want, &format!("sunk {d}"));
    }
    let b = cut(&plate([40.0, 0.0], 10.0), &bore([36.0, 4.0], 3.0, 4.0));
    let asks = [(face_at(&b, [10.0, 0.0, 5.0]), mm(-1.0))];
    let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx));
    assert!(matches!(
        made,
        Err(OffsetError::Unsupported(OffsetUnsupported::Hole {
            why: HoleWhy::Fill,
            ..
        }))
    ));
}

/// A hole of 4.5 at (30, 4) takes the whole line along which the round ran into the front: what is left
/// of it touches the other side alone, and still follows either.
#[test]
fn a_corner_that_lost_its_line_on_a_side_follows_it() {
    let hole = bore([30.0, 4.0], 4.5, -5.0);
    let b = cut(&plate([40.0, 0.0], 10.0), &hole);
    for d in [-0.25, -1e-5, 1e-5, 0.25] {
        let want = cut(&plate([40.0, -d], 10.0), &hole);
        follows(&b, &[([10.0, 0.0, 5.0], d)], &want, &format!("front {d}"));
        let want = cut(&plate([40.0 + d, 0.0], 10.0), &hole);
        follows(&b, &[([40.0, 30.0, 5.0], d)], &want, &format!("side {d}"));
    }
}

/// Turned, and turned about a point 1e5 off, which takes it as far out.
#[test]
fn a_cut_corner_follows_wherever_it_stands() {
    let hole = bore([36.0, 4.0], 3.0, -5.0);
    let b = cut(&plate([40.0, 0.0], 10.0), &hole);
    let doc = Document::default();
    for k in [0.0, 1e5] {
        let turn =
            Affine::rotation(Point3::new(k, -k, 0.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
        let placed = |b: &Brep| {
            let mut draft = b.edit();
            draft.transform(&turn, &doc).unwrap();
            draft.finish(&doc).unwrap().0
        };
        let p = turn.apply(Point3::new(10.0, 0.0, 5.0));
        for d in [-1.0, 0.5] {
            let want = placed(&cut(&plate([40.0, -d], 10.0), &hole));
            let what = format!("{k} out, {d}");
            follows(&placed(&b), &[([p.x, p.y, p.z], d)], &want, &what);
        }
    }
}

/// `b` with every loop beginning `k` edges on.
fn begun(b: &Brep, k: usize) -> Brep {
    let mut draft = b.edit();
    for f in b.faces().map(scx_brep::Face::id) {
        draft
            .edit_face(f, |r| {
                for l in &mut r.loops {
                    let n = l.uses.len();
                    l.uses.rotate_left(k % n.max(1));
                }
            })
            .unwrap();
    }
    draft.finish(&Document::default()).unwrap().0
}

/// The most edges a loop of `b` has.
fn longest(b: &Brep) -> usize {
    b.faces()
        .flat_map(|f| f.loops().map(|l| l.uses().count()).collect::<Vec<_>>())
        .max()
        .unwrap()
}

/// A plate under a roof that falls from 10 at the corner to 2 at the far end, 80 off: the hole opens on
/// it, whichever edge the roof's loop begins on, the low far one too.
#[test]
fn a_hole_opens_on_a_leaning_roof_wherever_its_loop_begins() {
    // the corner at (x, y) rounded by 10, the roof z = 10 - x / 10
    let under = |[x, y]: [f64; 2]| {
        let side = [[x, 0.0], [80.0, 0.0], [80.0, 2.0], [x, 10.0 - 0.1 * x]];
        let at = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let b = extrude_in(&at, polygon(&side), Vec::new(), -40.0, -y);
        fillet(&b, &[[x, y, 5.0]], 10.0)
    };
    let hole = bore([4.0, 4.0], 3.0, -5.0);
    let b = cut(&under([0.0; 2]), &hole);
    for k in 0..longest(&b) {
        let b = begun(&b, k);
        for d in [-1.0, 0.5] {
            let want = cut(&under([0.0, -d]), &hole);
            follows(
                &b,
                &[([20.0, 0.0, 4.0], d)],
                &want,
                &format!("front {d}, {k}"),
            );
            let want = cut(&under([-d, 0.0]), &hole);
            follows(
                &b,
                &[([0.0, 20.0, 4.0], d)],
                &want,
                &format!("side {d}, {k}"),
            );
        }
    }
}

/// A round notch in the front of a block parts the round over the front, and stands on its own floor: it
/// is no hole to fill, whichever edges its loops begin on, and the top moves with the notch deeper.
#[test]
fn a_notch_that_stands_on_a_floor_stays_a_notch_wherever_its_loops_begin() {
    let part = |h: f64| {
        let b = fillet(&block([0.0; 3], [40.0, 30.0, h]), &[[20.0, 0.0, h]], 2.0);
        cut(&b, &bore([20.0, 0.0], 4.0, 12.0))
    };
    let b = part(20.0);
    for k in 0..longest(&b) {
        let b = begun(&b, k);
        for d in [2.0, -1.0] {
            follows(
                &b,
                &[([20.0, 25.0, 20.0], d)],
                &part(20.0 + d),
                &format!("{d}, {k}"),
            );
        }
    }
}

/// The same notch on a floor that leans, so steep that it meets the wall both sides of the middle too.
#[test]
fn a_notch_on_a_leaning_floor_stays_a_notch() {
    for lean in [0.2, 1.0] {
        let low = [
            [0.0, 12.0 - 20.0 * lean],
            [40.0, 12.0 + 20.0 * lean],
            [40.0, 80.0],
            [0.0, 80.0],
        ];
        let at = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let over = extrude_in(&at, polygon(&low), Vec::new(), -30.0, 30.0);
        let tool = common(&bore([20.0, 0.0], 4.0, 0.0), &over);
        let part = |h: f64| {
            let b = fillet(&block([0.0; 3], [40.0, 30.0, h]), &[[20.0, 0.0, h]], 2.0);
            cut(&b, &tool)
        };
        let b = part(20.0);
        for k in 0..longest(&b) {
            follows(
                &begun(&b, k),
                &[([20.0, 25.0, 20.0], 2.0)],
                &part(22.0),
                &format!("{lean}, {k}"),
            );
        }
    }
}

/// A side that leans, as a mould's does: a hole that breaks out through it along all its length opens on
/// it, also where the hole's axis passes from the part to the open.
#[test]
fn a_hole_out_through_a_leaning_side_is_a_hole() {
    for lean in [0.05, 0.2] {
        let ring = [
            [0.0, 0.0],
            [40.0, 0.0],
            [40.0 - 10.0 * lean, 10.0],
            [0.0, 10.0],
        ];
        let at = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        for c in [[36.0, 4.0], [38.5, 1.5], [40.0, 10.0]] {
            let part = |y: f64| {
                let b = extrude_in(&at, polygon(&ring), Vec::new(), -40.0, -y);
                let b = fillet(&b, &[[40.0 - 5.0 * lean, y, 5.0]], 10.0);
                cut(&b, &bore(c, 3.0, -5.0))
            };
            let what = format!("{lean} {c:?}");
            follows(&part(0.0), &[([10.0, 0.0, 5.0], 0.25)], &part(-0.25), &what);
        }
    }
}

/// A stop set before the move is the answer, also where a hole parts the round.
#[test]
fn a_stop_ends_the_look_at_a_cut_corner() {
    let (doc, stop) = (Document::default(), Stop::new());
    stop.set();
    let b = cut(&plate([40.0, 0.0], 10.0), &bore([36.0, 4.0], 3.0, -5.0));
    let asks = [(face_at(&b, [10.0, 0.0, 5.0]), mm(0.25))];
    let mut own = PlainCx::new();
    let made = offset_faces(&b, &asks, Join::Extend, &mut own.cx_stopping(&doc, &stop));
    assert_eq!(
        made.map(|_| ()).map_err(|e| e.kind()),
        Err(ErrorKind::Cancelled)
    );
}

/// What the look at the hole, the filling, the move and the drilling take is all said, once, and every
/// grant short of it ends the move. While the look is read nothing is spent past the grant; after it no more
/// past it than the same move of the plate without a hole spends, whose own steps can overrun a little,
/// and what more one charge takes: the round made again pays for the list of the draft's edges, emptied
/// places too, before it reads them, 21 units without a hole, 34 and 41 with one, and ends there (row PF13345).
#[test]
fn a_short_grant_ends_the_look_at_a_cut_corner() {
    let doc = Document::default();
    let plain = plate([40.0, 0.0], 10.0);
    // the least grant that is enough by the report, and the most spent past a grant, below and from `look`
    let read = |b: &Brep, look: u64, what: &str| {
        let asks = [(face_at(b, [10.0, 0.0, 5.0]), mm(0.25))];
        let run = |grant: u64| {
            let mut own = PlainCx::with_budget(grant);
            // (chamfers stay in their planes, so nothing looks for them)
            let made = crate::in_plane::offset_faces(b, &asks, Join::Extend, &mut own.cx(&doc));
            let told = made.map(|m| m.report.work).map_err(|e| e.kind());
            (told, own.charged())
        };
        let (free, whole) = run(1 << 40);
        assert_eq!(free, Ok(whole), "{what}");
        let mut past = [0; 2];
        for grant in 0..whole {
            let (told, spent) = run(grant);
            assert_eq!(
                told,
                Err(ErrorKind::Exhausted),
                "{what}: {grant} of {whole}"
            );
            let over = &mut past[usize::from(grant > look)];
            *over = spent.saturating_sub(grant).max(*over);
        }
        past
    };
    let [_, most] = read(&plain, 0, "no hole");
    // up to and with the grant that the look takes whole, the filling not begun
    for (at, q, look, list) in [
        ([36.0, 4.0], 3.0, 20, 34 - 21),
        ([30.0, 4.0], 4.5, 31, 41 - 21),
    ] {
        let past = read(&cut(&plain, &bore(at, q, -5.0)), look, &format!("{q}"));
        assert!(
            // whether the side stops at an end is read first: it pays for the edges of a face at once, 5 units at most
            past[0] <= 4 && past[1] <= most + list,
            "{q}: {past:?}, {most} and {list}"
        );
    }
}
