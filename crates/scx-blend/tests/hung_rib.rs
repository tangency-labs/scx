// Written for solidcorex. Apache-2.0.
//! #4657: a plate with a wall at one end of its top edge and a rib in the corner, which stands on
//! the plate and hangs on the wall. Under [`WallFoot::Stop`](scx_blend::WallFoot::Stop) a chamfer
//! or round of that edge keeps the material under the rib, also where the rib's whole foot lies
//! inside its band and its contact line passes the foot by.
//!
//! The plate is 30 x 24 x 12 from the origin and the wall 30 x 6 x 26 from (0, -6, 0); the edge
//! picked is the top's at x = 0, 24 long. What a blend takes is worked out by hand: its depth
//! below the top, integrated over the strip, less the same over each rib's foot.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{
    blended, block, chamfer, chamfer_cut_under, cylinder, edge_at, mm, rel, round, round_cut_under,
    sound, union, vol,
};

/// A rib's foot: its span in from the picked edge, and its span along it.
type Foot = ([f64; 2], [f64; 2]);

/// The issue's rib, 1 wide out of the wall at y = 0.
const AT_WALL: Foot = ([4.0, 8.0], [0.0, 1.0]);

/// The issue's rib as the issue draws it, 7 long from `y`.
fn of_issue(y: f64) -> Foot {
    ([4.0, 8.0], [y, y + 7.0])
}

/// The plate with the wall at y = 0, one more at y = 24 if `both`, and a rib 14 high on each foot.
/// A rib that starts at a wall runs on into it.
fn part(both: bool, feet: &[Foot]) -> Brep {
    let mut b = union(
        &block([0.0; 3], [30.0, 24.0, 12.0]),
        &block([0.0, -6.0, 0.0], [30.0, 6.0, 26.0]),
    );
    if both {
        b = union(&b, &block([0.0, 24.0, 0.0], [30.0, 6.0, 26.0]));
    }
    for &([x0, x1], [y0, y1]) in feet {
        let y0 = if y0 == 0.0 { -3.0 } else { y0 };
        let y1 = if y1 == 24.0 { 27.0 } else { y1 };
        let rib = block([x0, y0, 12.0], [x1 - x0, y1 - y0, 14.0]);
        b = union(&b, &rib);
    }
    b
}

/// The area the section takes below the top from `a` to `b` in from the edge.
#[derive(Clone, Copy)]
enum Cut {
    /// A chamfer this far in along the top and this far down.
    Chamfer(f64, f64),
    /// A round of this radius.
    Round(f64),
}

impl Cut {
    /// Its area from `x` in to where it ends.
    fn past(self, x: f64) -> f64 {
        match self {
            Self::Chamfer(along, down) => {
                let u = (along - x).max(0.0);
                0.5 * u * u * down / along
            }
            Self::Round(r) => {
                let u = (r - x).max(0.0);
                r * u - 0.5 * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r))
            }
        }
    }

    /// What it takes off the plate, the material under `feet` kept.
    fn takes(self, feet: &[Foot]) -> f64 {
        let under = |&([x0, x1], [y0, y1]): &Foot| (self.past(x0) - self.past(x1)) * (y1 - y0);
        24.0 * self.past(0.0) - feet.iter().map(under).sum::<f64>()
    }
}

/// `got` is sound and `b` less what `cut` takes beside `feet`.
fn kept(case: &str, b: &Brep, cut: Cut, feet: &[Foot], got: Result<Brep, InsertError>) {
    let got = got.unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(case, &got);
    let (v, right) = (vol(&got), vol(b) - cut.takes(feet));
    assert!(rel(v, right) < 1e-9, "{case}: volume {v} against {right}");
}

/// The chamfer and the round of the plate's edge of `b` at each of `sizes`.
fn both_kinds(case: &str, b: &Brep, feet: &[Foot], sizes: &[f64]) {
    let edge = [edge_at(b, [0.0, 12.0, 12.0])];
    for &s in sizes {
        let (c, r) = (Cut::Chamfer(s, s), Cut::Round(s));
        kept(
            &format!("{case}, chamfer {s}"),
            b,
            c,
            feet,
            chamfer(b, &edge, s),
        );
        kept(
            &format!("{case}, round {s}"),
            b,
            r,
            feet,
            round(b, &edge, s),
        );
    }
}

/// Band ends before the foot, inside it, at its far side, and past it.
const SIZES: [f64; 6] = [3.0, 5.0, 7.9, 8.0, 9.0, 10.0];

#[test]
fn the_material_under_a_rib_at_the_wall_stays() {
    // (the issue's table: its rib is 7 long)
    both_kinds(
        "the issue's",
        &part(false, &[of_issue(0.0)]),
        &[of_issue(0.0)],
        &SIZES,
    );
    both_kinds("1 out", &part(false, &[AT_WALL]), &[AT_WALL], &SIZES);
}

#[test]
fn a_rib_standing_free_is_as_before() {
    let rib = of_issue(2.0);
    both_kinds("free", &part(false, &[rib]), &[rib], &SIZES);
}

#[test]
fn a_rib_at_the_other_end_is_kept_too() {
    let rib = ([4.0, 8.0], [17.0, 24.0]);
    both_kinds("far end", &part(true, &[rib]), &[rib], &SIZES);
}

#[test]
fn every_rib_at_the_walls_is_kept() {
    let two = [([2.0, 3.5], [0.0, 1.0]), ([5.0, 7.0], [0.0, 3.0])];
    both_kinds("two at one wall", &part(false, &two), &two, &SIZES);
    let ends = [([4.0, 6.0], [0.0, 1.0]), ([3.0, 7.0], [20.0, 24.0])];
    both_kinds("one at each", &part(true, &ends), &ends, &SIZES);
    let free = [AT_WALL, ([3.0, 6.0], [10.0, 14.0])];
    both_kinds("one free", &part(false, &free), &free, &SIZES);
}

#[test]
fn a_chamfer_of_two_distances_keeps_it() {
    let b = part(false, &[AT_WALL]);
    let edge = edge_at(&b, [0.0, 12.0, 12.0]);
    let top = b
        .edge(edge)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| b.face(f).unwrap().uses().count() > 4)
        .unwrap();
    for (along, down) in [(5.0, 3.0), (9.0, 4.0), (9.0, 11.0), (4.5, 9.0)] {
        let size = Size::Chamfer(Chamfer::Distances {
            first: mm(along),
            second: mm(down),
            along: top,
        });
        let got = blended(&b, &[edge], size, Section::Chord);
        let cut = Cut::Chamfer(along, down);
        kept(&format!("{along} by {down}"), &b, cut, &[AT_WALL], got);
    }
}

#[test]
fn flat_faces_stored_as_splines_give_the_same() {
    let flat = part(false, &[AT_WALL]);
    let faces: Vec<_> = flat.faces().map(scx_brep::Face::id).collect();
    let b = scx_bodyq::nurbs_twin_of(&flat, &faces).unwrap().body;
    both_kinds("splines", &b, &[AT_WALL], &[5.0, 9.0]);
}

#[test]
fn cut_under_still_cuts_under_it() {
    let b = part(false, &[AT_WALL]);
    let edge = [edge_at(&b, [0.0, 12.0, 12.0])];
    let (c, r) = (Cut::Chamfer(9.0, 9.0), Cut::Round(9.0));
    kept("chamfer", &b, c, &[], chamfer_cut_under(&b, &edge, 9.0));
    kept("round", &b, r, &[], round_cut_under(&b, &edge, 9.0));
}

#[test]
fn two_edges_blended_together_each_keep_their_rib() {
    // the plate's other top edge, at x = 30, has a rib of its own
    let b = part(false, &[AT_WALL, ([23.0, 26.0], [0.0, 2.0])]);
    let (near, far) = (AT_WALL, ([4.0, 7.0], [0.0, 2.0]));
    let edges = [[0.0, 12.0, 12.0], [30.0, 12.0, 12.0]].map(|p| edge_at(&b, p));
    for s in [5.0, 9.0] {
        for order in [edges, [edges[1], edges[0]]] {
            for (kind, cut, got) in [
                ("chamfer", Cut::Chamfer(s, s), chamfer(&b, &order, s)),
                ("round", Cut::Round(s), round(&b, &order, s)),
            ] {
                let got = got.unwrap_or_else(|e| panic!("{kind} {s}: {e:?}"));
                sound(kind, &got);
                let right = vol(&b) - cut.takes(&[near]) - cut.takes(&[far]);
                assert!(rel(vol(&got), right) < 1e-9, "{kind} {s}: {}", vol(&got));
            }
        }
    }
}

/// A half-round rib of radius 2 about (6, 0): its foot is an arc from the wall to the wall.
#[test]
fn a_half_round_rib_is_kept() {
    let post = cylinder([6.0, 0.0, 12.0], [0.0, 0.0, 1.0], 2.0, 14.0);
    let b = union(&part(false, &[]), &post);
    let edge = [edge_at(&b, [0.0, 12.0, 12.0])];
    // the foot in strips along the edge, each as deep as the arc at its middle
    let strips = 20_000;
    let feet: Vec<Foot> = (0..strips)
        .map(|k| {
            let at = |k: f64| 4.0 + 4.0 * k / f64::from(strips);
            let (k, x) = (f64::from(k), at(f64::from(k) + 0.5) - 6.0);
            ([at(k), at(k + 1.0)], [0.0, (4.0 - x * x).sqrt()])
        })
        .collect();
    for s in [5.0, 7.0, 9.0] {
        for (kind, cut, got) in [
            ("chamfer", Cut::Chamfer(s, s), chamfer(&b, &edge, s)),
            ("round", Cut::Round(s), round(&b, &edge, s)),
        ] {
            let got = got.unwrap_or_else(|e| panic!("{kind} {s}: {e:?}"));
            sound(kind, &got);
            let took = vol(&b) - vol(&got);
            let right = cut.takes(&feet);
            assert!(
                (took - right).abs() < 1e-4,
                "{kind} {s}: {took}, not {right}"
            );
        }
    }
}

/// Every grant short of the work the report gives ends as spent, and never in another body.
#[test]
fn a_short_grant_is_spent() {
    let b = part(false, &[AT_WALL]);
    let edges = vec![edge_at(&b, [0.0, 12.0, 12.0])];
    for (size, section) in [
        (Size::Chamfer(Chamfer::Equal(mm(9.0))), Section::Chord),
        (Size::Radius(mm(9.0)), Section::Circle),
    ] {
        let ask = BlendAsk {
            edges: edges.clone(),
            size,
            section,
        };
        let on = |grant: Option<u64>| {
            let (doc, stop) = (Document::default(), Stop::new());
            let settings = match grant {
                Some(units) => Settings::new().with_budget(units),
                None => Settings::new(),
            };
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            blend(&b, core::slice::from_ref(&ask), &mut cx).map(|d| d.done.report.work)
        };
        let whole = on(None).unwrap();
        for k in 0..40 {
            let grant = whole * k / 40;
            let e = on(Some(grant)).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant} of {whole}: {e:?}");
        }
    }
}
