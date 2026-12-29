// Written for solidcorex. Apache-2.0.
//! A strip along one direction that lies on itself, near the origin and far out.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

use super::super::{StripError, StripRefusal};
use super::{Asked, clear};

/// The strip along `v`, 1e-5 the resolution, off the polyline up at `P`, over to `R` and down there,
/// over to `Q` and up again; `a` is where it stands. `Q` is `P + (3, 4)`, so where both stand, `z`
/// from -1 to 1, `Q` is on the ruling along `(6, 8, 0)` from `P`, 5 along it.
fn asked(a: f64, v: Vec3) -> Result<bool, StripError> {
    let p = [a + 1.0, a + 4.0];
    let q = [p[0] + 3.0, p[1] + 4.0];
    let r = [p[0] + 8.0, p[1] - 6.0];
    let base: Vec<[f64; 3]> = [
        (p, -1.0),
        (p, 2.0),
        (r, 2.0),
        (r, -2.0),
        (q, -2.0),
        (q, 1.0),
    ]
    .map(|([x, y], z)| [x, y, z])
    .to_vec();
    let top = base
        .iter()
        .map(|b| (Point3::from_array(*b) + v).to_array())
        .collect();
    let line = |points| {
        let knots = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0];
        NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
    };
    let (base, top) = (line(base), line(top));
    let s = Asked {
        base: &base,
        top: &top,
        place: 0,
        along: Some(v),
        given: false,
        plain: false,
        zone: 1e-5,
    };
    clear(&s, &mut Budget::unlimited(), &Stop::new())
}

/// The overlap of 5 is found wherever the strip stands and whichever way it goes; one 4 long, or
/// 3.75, stops short of the other part and is proved clear, its far edge as stored included.
#[test]
fn rulings_on_one_line_are_found_far_out_too() {
    let far = 68_719_476_736.0;
    for a in [0.0, far, -far] {
        for way in [1.0, -1.0] {
            let v = Vec3::new(6.0, 8.0, 0.0) * way;
            let e = asked(a, v).unwrap_err();
            let StripError::Refused(StripRefusal::CrossesItself { strip: 0, at }) = e else {
                panic!("{a} {way}: {e}")
            };
            assert!(at.z.abs() <= 1.0 + 1e-4, "{a} {way}: {at:?}");
            for part in [0.375, 0.4] {
                assert_eq!(asked(a, v * part), Ok(true), "{a} {way} {part}");
            }
        }
    }
}

/// Where the far edge as stored is off by more than the resolution, the same overlap is never said
/// to be clear.
#[test]
fn a_far_edge_rounded_past_the_resolution_leaves_it_open() {
    let far = 1_099_511_627_776.0;
    for way in [1.0, -1.0] {
        let said = asked(far, Vec3::new(6.000_06, 8.000_08, 0.0) * way);
        assert_ne!(said, Ok(true), "{way}");
    }
}
