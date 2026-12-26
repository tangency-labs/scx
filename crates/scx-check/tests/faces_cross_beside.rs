// Written for solidcorex. Apache-2.0.
//! Row PF7402: a wall touching a plane along its rim and along a line inside it,
//! `(10 u, 4 v, 20 v^3 (v - 1/2)^2)`, turned, over a floor that runs on past it on every side. With
//! its rim 1e-13 under the floor it comes up through the floor where `5 v^3 = 1e-13`, 1.1e-4 in from
//! the rim: eleven times the coincidence, and never deeper than that 1e-13. The trace gives the two
//! tangent curves; the check reads them as touches and says that it has not proved more. With the rim
//! as far over the floor there is no crossing, and nothing is owed. (A wall that touches along
//! its rim alone is settled before any trace: all of that contact is at the face's own boundary.)

#![allow(missing_docs, clippy::unwrap_used)]

use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Document, Entity};
use scx_check::{Findings, faces_cross};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::faces_cross_flat_net::{Leaf, Sewing, along};

/// A sheet over the unit square: its corners at `u, v` = 00, 10, 01, 11 with straight sides but the two
/// along `v`, whose control points are `sides`.
fn sheet(s: &mut Sewing<'_>, sides: &[Vec<[f64; 3]>; 2]) -> Leaf {
    let [left, right] = sides;
    let ends = sides
        .each_ref()
        .map(|q| [*q.first().unwrap(), *q.last().unwrap()]);
    let [[a, c], [b, d]] = ends.map(|e| e.map(|p| s.vertex(p)));
    let (ab, cd) = (s.line([a, b]), s.line([c, d]));
    let (ac, bd) = (s.bezier(left, [a, c]), s.bezier(right, [b, d]));
    let uses = vec![
        (ab, Sense::Forward, along([0.0, 0.0], [1.0, 0.0])),
        (bd, Sense::Forward, along([1.0, 0.0], [0.0, 1.0])),
        (cd, Sense::Reversed, along([0.0, 1.0], [1.0, 0.0])),
        (ac, Sense::Reversed, along([0.0, 0.0], [0.0, 1.0])),
    ];
    ([1, left.len() - 1], sides.concat(), None, uses)
}

/// The heights over the floor of the wall's six control points along `v`, for `c = 1`: `v^5 - v^4 +
/// v^3 / 4` as a Bezier's.
const HEIGHTS: [f64; 6] = [0.0, 0.0, 0.0, 0.025, -0.1, 0.25];

/// The floor and the wall, its rim `low` under the floor.
fn lying(low: f64, turned_round: bool) -> Brep {
    let m = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let mut s = Sewing::new(&m);
    let wall = [0.0, 10.0].map(|x| {
        let along = [0.0, 0.8, 1.6, 2.4, 3.2, 4.0].into_iter();
        let mut row: Vec<_> = along.zip(HEIGHTS).map(|(y, z)| [x, y, 20.0 * z]).collect();
        *row.first_mut().unwrap() = [x, 0.0, -low];
        row
    });
    let wall = sheet(&mut s, &wall);
    s.on_floor(wall, [[-1.0, -1.0], [11.0, 5.0]], turned_round)
}

fn check(b: &Brep, proofs: Proofs) -> Findings {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    faces_cross(
        b,
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
    .unwrap()
}

#[test]
fn a_wall_that_may_cross_beside_its_touch_leaves_both_faces_unchecked() {
    for turned_round in [false, true] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for low in [1e-13, -1e-13] {
                let body = lying(low, turned_round);
                let f = check(&body, proofs);
                let both = body
                    .faces()
                    .map(|f| (Entity::Face(f.id()), Owed::BesideTangent));
                let want: Vec<_> = both.filter(|_| low > 0.0).collect();
                let name = format!("{low:e} {proofs:?} {turned_round}: {f:?}");
                assert!(f.is_clean(), "{name}");
                assert_eq!(f.unchecked, want, "{name}");
                assert_eq!(f.is_proved(), low < 0.0, "{name}");
            }
        }
    }
}
