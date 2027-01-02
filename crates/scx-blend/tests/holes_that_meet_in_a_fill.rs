// Written for solidcorex. Apache-2.0.
//! Straight holes under a concave blend that goes over their mouths (scx issue 4036): two that cross inside the fill,
//! and one that rises out of it. Each part is the same whichever is made first, the blend or the holes.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::Brep;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::b3::{
    chamfer, close, cut, extrude_on, fillet, frame, full_clean, mm, p3, polygon, shells, vol,
    with_cx,
};

/// A bar 30 along y: a floor at z 10 for x < 15, and behind it a wall from (15, 10) up to (15 - `lean`, 18).
fn bar(lean: f64) -> Brep {
    let at = frame(
        p3(0.0, 30.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let side = polygon(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 18.0],
        [15.0 - lean, 18.0],
        [15.0, 10.0],
        [0.0, 10.0],
    ]);
    extrude_on(&at, side, vec![], 0.0, 30.0)
}

/// A rod of radius `r` about the line through `c` along `d`, from `back` before `c` to `ahead` past it.
fn rod(c: Point3, d: [f64; 3], r: f64, [back, ahead]: [f64; 2]) -> Brep {
    let d = Vec3::new(d[0], d[1], d[2]);
    let z = d * (1.0 / d.length());
    let x = z.cross(Vec3::Z);
    let at = frame(c - z * back, z, x * (1.0 / x.length()));
    with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(back + ahead), cx))
        .unwrap()
        .body
}

/// The wall of `lean` with `holes` and then its foot blended, beside its foot first and then the holes.
fn alike(lean: f64, holes: &[Brep], (size, round): (f64, bool), what: &str) {
    let what = format!("{what}, lean {lean}, size {size}, round {round}");
    let foot = |b: &Brep| {
        let at = [p3(15.0, 2.0, 10.0)];
        let made = if round {
            fillet(b, &at, size)
        } else {
            chamfer(b, &at, size)
        };
        made.unwrap_or_else(|e| panic!("{what}: {e}"))
    };
    let all = |b: &Brep| holes.iter().fold(b.clone(), |b, h| cut(&b, h));
    let (made, first) = (foot(&all(&bar(lean))), all(&foot(&bar(lean))));
    full_clean(&made, &what);
    close(vol(&made), vol(&first), 1e-9, &what);
    assert_eq!(shells(&made), shells(&first), "{what}");
    assert_eq!(made.faces().count(), first.faces().count(), "{what}");
}

/// Two holes side by side in the wall whose lines cross in front of it, inside the fill: behind the crossing each goes
/// on to the fill's face, in either order.
#[test]
fn two_holes_that_cross_in_the_fill_both_come_out_of_it() {
    for lean in [0.0, 2.0] {
        let x = 15.0 - 2.0 * lean / 8.0;
        let one = rod(p3(x, 13.8, 12.0), [1.0, -1.0, 0.0], 0.5, [12.0, 8.0]);
        let other = rod(p3(x, 16.2, 12.0), [1.0, 1.0, 0.0], 0.5, [12.0, 8.0]);
        for blend in [(5.0, true), (3.0, false), (4.0, false)] {
            alike(lean, &[one.clone(), other.clone()], blend, "one, other");
            alike(lean, &[other.clone(), one.clone()], blend, "other, one");
        }
    }
}

/// A hole that rises steeply out of a chamfer, its mouth partly above it.
#[test]
fn a_hole_that_rises_out_of_a_chamfer_past_its_upper_edge_is_built() {
    for (lean, z) in [(2.0, 12.5), (4.0, 11.5), (4.0, 12.5)] {
        let c = p3(15.0 - (z - 10.0) * lean / 8.0, 15.0, z);
        let hole = rod(c, [1.0, 0.0, -0.6], 0.8, [12.0, 25.0]);
        alike(lean, &[hole], (3.0, false), &format!("at {z}"));
    }
}
