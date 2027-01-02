// Written for solidcorex. Apache-2.0.
//! `thicken` of a ring of walls with one uneven bend (scx#4352): the two walls of that bend hang together round
//! the ring. Every volume is by hand.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::Done;
use scx_brep::{Brep, FaceId, Origin};
use scx_num::fmath::tan;
use scx_offset::{Thicken, Thickened};
use scx_planar::Region;

use crate::sc_b11::{frame, inside, mm, polygon, with_cx};
use crate::thicken_shared_edge::{BOTH, both, made, nameless, stitched};
use crate::thicken_walls_on_a_line::{P, cornered, none, one_sided, wrong};
use crate::touching_hollows::splined;
use crate::uneven_bends::ends_by_name;

/// The places of the corners of a ring of `n` walls, each 20 long, from the origin along x.
fn corners(n: usize) -> Vec<P> {
    match n {
        3 => vec![[0.0, 0.0], [20.0, 0.0], [10.0, 300f64.sqrt()]],
        4 => vec![[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]],
        _ => panic!("{n}"),
    }
}

/// The walls of a ring, 6 high, the top of the first going from `high[0]` to `high[1]`. That wall has a 2 by 2
/// opening `hole` along it where that is given, 1 over the foot.
fn walls(n: usize, high: P, hole: Option<f64>) -> Vec<Brep> {
    let at = corners(n);
    (0..n)
        .map(|i| {
            let ([x, y], [to_x, to_y]) = (at[i], at[(i + 1) % n]);
            let [u, v] = [(to_x - x) / 20.0, (to_y - y) / 20.0];
            let [from, to] = if i == 0 { high } else { [6.0; 2] };
            let holes = hole
                .filter(|_| i == 0)
                .map(|h| polygon(&[[h, 1.0], [h, 3.0], [h + 2.0, 3.0], [h + 2.0, 1.0]]));
            with_cx(|cx| {
                let outline = polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, to], [0.0, from]]);
                let r = Region::new(outline, holes.into_iter().collect(), cx.doc.resolution());
                let on = frame([x, y, 0.0], [v, -u, 0.0], [u, v, 0.0]);
                scx_make::sheet(&[r.unwrap()], &on, cx).unwrap().body
            })
        })
        .collect()
}

/// The volume of a ring of `n` walls, `i` thick inside and `o` outside, one top rising by 4 over its 20.
///
/// Each wall ends at the mitre, `c` off the corner for each mm of thickness: inside the triangle beside it, of area
/// `c i^2 / 2`, is taken off, and outside one is added. All are 6 high but the rising wall's at its low end, whose
/// top is 1 in 5 higher at the triangle's middle, `c i / 3` along, and as much lower outside. At its high end
/// that wall ends square above 6.
fn by_hand(n: usize, [i, o]: P) -> f64 {
    let half = [30.0, 45.0][n - 3];
    let c = 1.0 / tan(f64::to_radians(half));
    let walls = 120.0 * f64::from(u32::try_from(n).unwrap()) + 40.0;
    let beside = |t: f64| c * t * t / 2.0 * 12.0 * f64::from(u32::try_from(n).unwrap());
    let slope = |t: f64| c * t * t / 2.0 * (0.2 * c * t / 3.0);
    walls * (i + o) - beside(i) + beside(o) - slope(i) - slope(o)
}

/// The sheet by 1 in all, to the inside, the outside and half each way, `less` taken off each.
fn held(name: &str, sheet: &Brep, n: usize, less: f64) -> Vec<String> {
    let volume = |t| by_hand(n, t) - less;
    let mut found = wrong(name, sheet, both(0.5), volume([0.5, 0.5]), 1);
    let one = [volume([1.0, 0.0]), volume([0.0, 1.0])];
    found.extend(one_sided(name, sheet, one));
    found
}

#[test]
fn a_ring_with_one_uneven_bend_is_built() {
    assert!((by_hand(4, [1.0, 0.0]) - (496.0 - 1.0 / 30.0)).abs() < 1e-9);
    let mut found = Vec::new();
    for n in [3, 4] {
        for high in [[6.0, 10.0], [10.0, 6.0]] {
            let all = walls(n, high, None);
            // from each wall on round the ring, and backwards
            for first in 0..n {
                let mut order = all.clone();
                order.rotate_left(first);
                found.extend(held(
                    &format!("{n} {high:?} {first}"),
                    &stitched(&order),
                    n,
                    0.0,
                ));
                order.reverse();
                found.extend(held(
                    &format!("{n} {high:?} {first} back"),
                    &stitched(&order),
                    n,
                    0.0,
                ));
            }
        }
    }
    none(&found);
}

#[test]
fn a_ring_with_one_uneven_bend_is_built_as_spline_copies() {
    let mut found = Vec::new();
    for n in [3, 4] {
        let all = walls(n, [6.0, 10.0], None);
        found.extend(held("all", &splined(&stitched(&all)), n, 0.0));
        let mut one = all;
        one[0] = splined(&one[0]);
        found.extend(held("the higher", &stitched(&one), n, 0.0));
    }
    none(&found);
}

/// An opening in the higher wall stays open. The walls are made without a strip beside the bend, and the bend's own
/// solid has one and a half mitres of them: an opening nearer than that is refused at the bend.
#[test]
fn an_opening_in_the_higher_wall_of_a_ring_is_kept_or_refused() {
    let one_way = [Thicken::Out(mm(1.0)), Thicken::In(mm(1.0))];
    let sheet = |hole: f64| stitched(&walls(4, [6.0, 10.0], Some(hole)));
    let far = sheet(8.0);
    let mut found = held("far", &far, 4, 4.0);
    // 1 from the bend: more than one and a half mitres of 0.5, less than those of 1
    let near = sheet(17.0);
    found.extend(wrong(
        "near",
        &near,
        both(0.5),
        by_hand(4, [0.5; 2]) - 4.0,
        1,
    ));
    none(&found);
    for how in one_way {
        assert!(cornered(&near, how), "{how:?}");
    }
    let nearest = sheet(17.9);
    for how in [both(0.5), one_way[0], one_way[1]] {
        assert!(cornered(&nearest, how), "{how:?}");
    }
    let body = made(&far, both(0.5), BOTH[0]).unwrap().body;
    assert!(!inside(&body, [9.0, 0.0, 2.0]));
    assert!(inside(&body, [9.0, 0.0, 4.0]));
}

/// The faces of the body that name nothing of the sheet. The face that closes a corner whose rims leave at a slant
/// is that corner's.
pub fn strangers(sheet: &Brep, done: &Done<Thickened>) -> Vec<FaceId> {
    let of_a_corner = |f: FaceId| {
        let origins = done.changes.faces.origins(f);
        origins.is_some_and(|o| {
            o.iter()
                .all(|o| matches!(*o, Origin::Vertex(v) if sheet.vertex(v).is_some()))
        })
    };
    let mut left = nameless(sheet, done);
    left.retain(|&f| !of_a_corner(f));
    left
}

#[test]
fn a_ring_names_every_face_and_pays() {
    let sheet = stitched(&walls(4, [6.0, 10.0], None));
    for how in [Thicken::Out(mm(1.0)), Thicken::In(mm(1.0)), both(0.5)] {
        for proofs in BOTH {
            let done = made(&sheet, how, proofs).unwrap();
            assert_eq!(strangers(&sheet, &done), vec![], "{how:?}");
        }
        ends_by_name(&sheet, how);
    }
}
