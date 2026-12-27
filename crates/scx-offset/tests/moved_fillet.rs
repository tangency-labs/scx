// Written for solidcorex. Apache-2.0.
//! A round in a corner moved alone, its two walls left where they are (PF9505). Its material lies
//! between the arc and the corner, so it is no bore opened into a notch: closing it and cutting
//! the circle again took the fillet away and left a groove in each wall.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, asin, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3 as P, Vec3 as V};
use scx_offset::OffsetError;
use scx_offset::direct::replace_faces;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

type At = [f64; 2];

/// The section's frame, turned about the prism's axis, or for a negative angle with that axis
/// leaning as far from X in the plane of X and Y.
fn frame(degrees: f64) -> Frame {
    let a = degrees.to_radians();
    let turned = V::X * cos(a) + V::Y * sin(a);
    if degrees < 0. {
        Frame::new(P::ORIGIN, turned, V::Z).unwrap()
    } else {
        Frame::new(P::ORIGIN, V::Z, turned).unwrap()
    }
}

/// A prism 20 long over straight runs through `points`, then the arc about `centre` from the last
/// point back to the first.
fn prism(points: &[At], arc: (At, Sense), turn: f64, cx: &mut Cx<'_>) -> Brep {
    prism_in(&frame(turn), points, arc, cx)
}

fn prism_in(frame: &Frame, points: &[At], (centre, sense): (At, Sense), cx: &mut Cx<'_>) -> Brep {
    let p = |q: At| Point2::new(q[0], q[1]);
    let mut outer: Vec<_> = points
        .array_windows()
        .map(|&[a, b]| Segment::line(p(a), p(b)))
        .collect();
    let (first, last) = (points[0], points[points.len() - 1]);
    outer.push(Segment::arc(p(centre), p(last), p(first), sense));
    let region = Region::new(outer, vec![], cx.doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.), Length::from_mm(20.));
    scx_make::extrude(&region, frame, span, cx).unwrap().body
}

/// An L about the corner (10, 10), its inside edge rounded by `r`: 17200 with the edge sharp.
fn notch(r: f64, turn: f64, cx: &mut Cx<'_>) -> Brep {
    let c = 10. - r;
    let points = [
        [10., c],
        [10., -10.],
        [20., -10.],
        [20., 32.],
        [-10., 32.],
        [-10., 10.],
        [c, 10.],
    ];
    prism(&points, ([c, c], Sense::Reversed), turn, cx)
}

/// A block of 20, its edge at (10, 10) rounded by `r`.
fn block(r: f64, turn: f64, cx: &mut Cx<'_>) -> Brep {
    let c = 10. - r;
    let points = [[c, 10.], [-10., 10.], [-10., -10.], [10., -10.], [10., c]];
    prism(&points, ([c, c], Sense::Forward), turn, cx)
}

/// The one round face, moved by `by` in the section with nothing else.
fn moved(b: &Brep, by: At, turn: f64, cx: &mut Cx<'_>) -> Result<Brep, OffsetError> {
    let f = frame(turn);
    let v = f.x().as_vec() * by[0] + f.y().as_vec() * by[1];
    let round = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    let mut rounds = b.faces().filter(|&f| round(f)).map(scx_brep::Face::id);
    let id: FaceId = rounds.next().unwrap();
    assert!(rounds.next().is_none());
    let to = b.face(id).unwrap().surface();
    let to = to.transformed(&Affine::translation(v)).unwrap().0;
    replace_faces(b, &[(id, to)], cx).map(|d| d.body)
}

fn holds(b: &Brep, want: f64, what: &str, cx: &mut Cx<'_>) {
    near(b, want, 1e-7, what, cx);
}

fn near(b: &Brep, want: f64, slack: f64, what: &str, cx: &mut Cx<'_>) {
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let got = volume(b, accuracy, &mut scratch, &mut budget, &Stop::new()).unwrap();
    assert!(
        (got.value - want).abs() < slack,
        "{what}: {} for {want}",
        got.value
    );
    let full = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(
        full.is_clean() && full.class == scx_check::Class::Solid,
        "{what}"
    );
}

/// The integral of the circle's height over 0..x.
fn under(r: f64, x: f64) -> f64 {
    (x * (r * r - x * x).max(0.).sqrt() + r * r * asin(x / r)) / 2.
}

/// The area between the circle and the corner, the walls at `d` and `e` from its centre.
fn corner(r: f64, [d, e]: At) -> f64 {
    let a = (r * r - d * d).max(0.).sqrt();
    d * (e - a) - (under(r, e) - under(r, a))
}

#[test]
fn a_fillet_moved_alone_keeps_its_material() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    // the last two are uneven: solidcore takes the wrong crossing at (0.5, 2)
    let ways = [
        [0.001, 0.001],
        [0.1, 0.1],
        [0.5, 0.5],
        [1., 1.],
        [0.1, 0.],
        [0., 3.],
        [0.02, 0.3],
        [0.5, 2.],
    ];
    for turn in [0., 37., -37.] {
        for by in ways {
            for r in [4., 8.] {
                let what = format!("r {r} by {by:?} turned {turn}");
                let left = 20. * corner(r, by.map(|m| r - m));
                let got = moved(&notch(r, turn, cx), by, turn, cx).unwrap();
                holds(&got, 17200. + left, &what, cx);
                let got = moved(&block(r, turn, cx), by, turn, cx).unwrap();
                holds(&got, 8000. - left, &what, cx);
            }
        }
    }
    // the values the row was filed with
    for (d, want) in [(0.1, 17255.248763), (0.5, 17219.833534), (1., 17201.202468)] {
        assert!((17200. + 20. * corner(4., [4. - d; 2]) - want).abs() < 1e-6);
    }
}

/// A second move starts where the walls already cut the round.
#[test]
fn a_moved_fillet_moves_again_and_back() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let once = moved(&notch(4., 0., cx), [0.5, 0.5], 0., cx).unwrap();
    let further = moved(&once, [0.3, 0.1], 0., cx).unwrap();
    holds(
        &further,
        17200. + 20. * corner(4., [3.2, 3.4]),
        "further",
        cx,
    );
    let back = moved(&once, [-0.4, -0.4], 0., cx).unwrap();
    holds(&back, 17200. + 20. * corner(4., [3.9, 3.9]), "back", cx);
}

/// Off both walls, used up in the corner, or past a wall: no fillet is left to build, and it does
/// not go without a word.
#[test]
fn a_round_that_no_longer_joins_its_walls_is_refused() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let off = [[-0.001; 2], [-0.5; 2], [-3.; 2], [0.1, -0.1]];
    let gone = [[1.2; 2], [3.; 2], [8., 0.], [2., 8.]];
    for by in off.into_iter().chain(gone) {
        for b in [notch(4., 0., cx), block(4., 0., cx)] {
            assert!(moved(&b, by, 0., cx).is_err(), "{by:?}");
        }
    }
}

/// A bore of 4 about (8, 6) in the L: it touches one wall, cuts the other, and leaves the piece of
/// their corner behind it. Closed and cut again it would lose that piece.
#[test]
fn a_bore_with_the_corner_behind_it_is_refused() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let points = [
        [10., 6. - f64::sqrt(12.)],
        [10., -10.],
        [20., -10.],
        [20., 32.],
        [-10., 32.],
        [-10., 10.],
        [8., 10.],
    ];
    let b = prism(&points, ([8., 6.], Sense::Reversed), 0., cx);
    for by in [[0.1, 0.], [-0.5, -0.5], [0.3, 0.3]] {
        assert!(moved(&b, by, 0., cx).is_err(), "{by:?}");
    }
}

/// A bore that took the corner of a block, both walls cut, is still moved as a bore.
#[test]
fn a_bore_opened_at_a_corner_still_moves() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (r, c) = (4., 8.);
    let h = f64::sqrt(r * r - 4.);
    let points = [
        [c - h, 10.],
        [-10., 10.],
        [-10., -10.],
        [10., -10.],
        [10., c - h],
    ];
    let b = prism(&points, ([c, c], Sense::Reversed), 0., cx);
    for by in [[0.01, 0.], [-0.5, 0.], [0.3, 0.7], [1., 1.]] {
        // the disc less its two caps past the walls; what is past both is in both caps
        let d = by.map(|m| 10. - c - m);
        let cap = |d: f64| r * r * acos(d / r) - d * (r * r - d * d).sqrt();
        let end = (r * r - d[1] * d[1]).sqrt();
        let both = under(r, end) - under(r, d[0]) - d[1] * (end - d[0]);
        let bite = PI * r * r - cap(d[0]) - cap(d[1]) + both;
        let got = moved(&b, by, 0., cx).unwrap();
        holds(&got, 8000. - 20. * bite, &format!("{by:?}"), cx);
    }
}

/// A bore of 4 that took the corner of a block, its axis by the top's plane, `delta` nearer the
/// other wall than its radius: it cuts the top deep and that wall only `delta`, on both sides of
/// the zone. With the axis `low` under the top the corner lies 4e-6 past the circle, within the
/// zone, else inside it. It is a bore and moves as one.
#[test]
fn a_bore_that_only_just_cuts_one_wall_still_moves() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let r = 4_f64;
    let shapes = [
        (1e-6, 0.),
        (3e-6, 0.),
        (9e-6, 0.),
        (1.1e-5, 0.),
        (1e-4, 0.),
        (0., 0.),
        (3e-6, 0.0075),
    ];
    for (delta, low, turn) in shapes
        .into_iter()
        .flat_map(|(d, l)| [(d, l, 0.), (d, l, -37.)])
    {
        let c = [10. - r + delta, 10. - low];
        let half = (delta * (2. * r - delta)).sqrt();
        let points = [
            [c[0] - (r * r - low * low).sqrt(), 10.],
            [-10., 10.],
            [-10., -10.],
            [10., -10.],
            [10., c[1] - half],
        ];
        let b = prism(&points, (c, Sense::Reversed), turn, cx);
        for by in [[0.1, 0.], [1., 0.], [-0.1, 0.], [0.2, -0.1]] {
            // the disc below the top and short of the wall, `up` and `wall` from its centre
            let (up, wall) = (low - by[1], (10. - c[0] - by[0]).min(r));
            let end = (r * r - up * up).sqrt();
            let flat = wall.min(end);
            let above =
                under(r, r) - under(r, end) + up * (flat + end) + under(r, wall) - under(r, flat);
            let bite = under(r, r) + under(r, wall) + above;
            let got = moved(&b, by, turn, cx).unwrap();
            let what = format!("{delta} {low} {by:?} {turn}");
            // the piece past the circle, under 4e-6 thick and 0.013 long
            let slack = if low > 0. { 2e-6 } else { 1e-7 };
            near(&got, 8000. - 20. * bite, slack, &what, cx);
        }
    }
}

/// A block whose top falls by 0.05 degrees from x = 10 on, and a bore of 4 that touches the top
/// there and cuts the slope 1.5e-6 deep. Beside the arc it looks like a round in that corner, but
/// the corner is not past the circle.
#[test]
fn a_bore_at_a_blunt_corner_is_no_round() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (r, slope) = (4_f64, 0.05_f64.to_radians());
    let fall = |s: f64| [10. + s * cos(slope), 10. - s * sin(slope)];
    let foot = fall(20.);
    let points = [
        [10., 10.],
        [-10., 10.],
        [-10., -10.],
        [foot[0], -10.],
        foot,
        fall(2. * r * sin(slope)),
    ];
    let b = prism(&points, ([10., 6.], Sense::Reversed), 0., cx);
    let area = 20. * (foot[0] + 10.) - (10. - foot[1]) * (foot[0] - 10.) / 2.;
    for by in [[0.1, 0.], [1., 0.], [-0.5, -0.5]] {
        // from the moved axis to the slope: past it the disc loses a cap
        let d = (r - by[1]) * cos(slope) - by[0] * sin(slope);
        let cap = if d < r {
            r * r * acos(d / r) - d * (r * r - d * d).sqrt()
        } else {
            0.
        };
        let got = moved(&b, by, 0., cx).unwrap();
        let want = 20. * (area - PI * r * r + cap);
        holds(&got, want, &format!("{by:?}"), cx);
    }
}

/// The circle of 4 through the corner of two walls 0.05 degrees apart, touching the second there:
/// a half bore in the material, or one that only grazes it. Far along the first wall its corner may
/// be stored past its circle, and it moves as it does at the origin.
#[test]
fn a_bore_through_the_corner_itself_moves_far_out() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (r, slope) = (4_f64, 0.05_f64.to_radians());
    let (sn, cs) = (sin(slope), cos(slope));
    for (fall, inside) in [(1., true), (-1., false)] {
        let foot = [10. + 20. * cs, 10. - 20. * fall * sn];
        let points = [
            [10. - 2. * r * sn, 10.],
            [-10., 10.],
            [-10., -10.],
            [foot[0], -10.],
            foot,
            [10., 10.],
        ];
        let c = [10. - r * sn, 10. - r * cs * fall];
        let area = 20. * (foot[0] + 10.) + (foot[1] - 10.) * (foot[0] - 10.) / 2.;
        for h in [0., f64::from(1 << 29)] {
            let at = Frame::new(P::new(h, 0., 0.), V::Z, V::X).unwrap();
            let b = prism_in(&at, &points, (c, Sense::Reversed), cx);
            for by in [[0.1, 0.], [0., 0.1]] {
                let o = [c[0] + by[0], c[1] + by[1]];
                let cut = if inside {
                    PI * r * r - over(r, [10. - o[0], 10. - o[1]], [cs, -sn])
                } else if by[1] > 0. {
                    0.
                } else {
                    // clear of the first wall, it dips into the second
                    let d = r - by[0] * sn;
                    r * r * acos(d / r) - d * (r * r - d * d).sqrt()
                };
                let what = format!("{fall} {h} {by:?}");
                let got = moved(&b, by, 0., cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                // coordinates step by 1.2e-7 there, over 2500 of walls and ends
                let slack = if h > 0. { 3e-4 } else { 1e-6 };
                near(&got, 20. * (area - cut), slack, &what, cx);
            }
        }
    }
}

/// The same circle, touching the first of the two walls at their corner, far out along both axes
/// of the section: rounded each way, the stored walls may meet behind the ruling. The move is
/// right or refused, and never a body with the walls run on past the circle.
#[test]
fn walls_stored_as_meeting_behind_the_ruling_give_no_wrong_body() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (r, slope) = (4_f64, 0.05_f64.to_radians());
    let (sn, cs) = (sin(slope), cos(slope));
    let foot = [10. + 20. * cs, 10. - 20. * sn];
    let ruling = 2. * r * sn;
    let points = [
        [10., 10.],
        [-10., 10.],
        [-10., -10.],
        [foot[0], -10.],
        foot,
        [10. + ruling * cs, 10. - ruling * sn],
    ];
    let c = [10., 10. - r];
    let area = 20. * (foot[0] + 10.) + (foot[1] - 10.) * (foot[0] - 10.) / 2.;
    for h in [0., f64::from(1 << 29)] {
        let at = Frame::new(P::new(h, h, h), V::Z, V::X).unwrap();
        let b = prism_in(&at, &points, (c, Sense::Reversed), cx);
        for by in [[0.1, 0.], [1., 0.], [0.2, -0.1]] {
            let q = [-by[0], r - by[1]];
            let want = 20. * (area - PI * r * r + over(r, q, [cs, -sn]));
            match moved(&b, by, 0., cx) {
                Ok(got) => near(&got, want, 3e-4, &format!("{h} {by:?}"), cx),
                Err(e) => assert!(h > 0., "{by:?}: {e:?}"),
            }
        }
    }
}

/// A circle of 4 over that corner, cutting one of the walls by 1e-8 or less. Stored far out along
/// both axes of the section, the corner lies a hair past the circle or behind a ruling, and it
/// moves as the bore it is (review 1329E).
#[test]
fn a_shallow_bore_whose_corner_is_stored_beside_it_moves_far_out() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (r, slope) = (4_f64, 0.05_f64.to_radians());
    for fall in [1., -1.] {
        let on = [cos(slope), -fall * sin(slope)];
        let foot = [10. + 20. * on[0], 10. + 20. * on[1]];
        let area = 20. * (foot[0] + 10.) + (foot[1] - 10.) * (foot[0] - 10.) / 2.;
        for (level, w, cut) in [(true, 0.4, 1e-10), (true, -0.4, 1e-8), (false, 0.4, 1e-8)] {
            let t = if level { [-1., 0.] } else { on };
            let along = w * f64::sqrt(cut * (2. * r - cut));
            // the axis lies on the side that leaves the corner in the circle
            let off = fall * (r - cut);
            let c = [
                10. + t[0] * along - t[1] * off,
                10. + t[1] * along + t[0] * off,
            ];
            let ruling = |d: At| {
                let v = [10. - c[0], 10. - c[1]];
                let b = v[0] * d[0] + v[1] * d[1];
                let s = f64::sqrt(b * b - (v[0] * v[0] + v[1] * v[1] - r * r)) - b;
                [10. + s * d[0], 10. + s * d[1]]
            };
            let points = [
                ruling([-1., 0.]),
                [-10., 10.],
                [-10., -10.],
                [foot[0], -10.],
                foot,
                ruling(on),
            ];
            for h in [0., f64::from(1 << 29)] {
                let at = Frame::new(P::new(h, h, h), V::Z, V::X).unwrap();
                let b = prism_in(&at, &points, (c, Sense::Reversed), cx);
                for by in [[0.1, 0.], [0., 0.1], [0.2, -0.1]] {
                    let q = [10. - c[0] - by[0], 10. - c[1] - by[1]];
                    // the disc in the material, by the smaller part
                    let bite = if c[1] < 10. {
                        PI * r * r - over(r, q, on)
                    } else {
                        over(r, [q[0], -q[1]], [on[0], -on[1]])
                    };
                    let what = format!("{fall} {level} {w} {cut} {h} {by:?}");
                    let got = moved(&b, by, 0., cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let slack = if h > 0. { 3e-4 } else { 1e-6 };
                    near(&got, 20. * (area - bite), slack, &what, cx);
                }
            }
        }
    }
}

/// The part of the disc of `r` above two walls that meet at `q` from its centre, the first level
/// from the left, the second along `on` to the right.
fn over(r: f64, q: At, on: At) -> f64 {
    let reach = |d: At| {
        let b = q[0] * d[0] + q[1] * d[1];
        let left = b * b - (q[0] * q[0] + q[1] * q[1] - r * r);
        (left > 0.).then(|| (-b - left.sqrt(), -b + left.sqrt()))
    };
    let to = |d: At, s: f64| [q[0] + d[0] * s, q[1] + d[1] * s];
    let cross = |a: At, b: At| a[0] * b[1] - a[1] * b[0];
    let sector = |a: At, b: At| r * r * acos(((a[0] * b[0] + a[1] * b[1]) / (r * r)).min(1.)) / 2.;
    // each wall's stretch in the disc, from the corner on
    let along = |d: At| {
        reach(d)
            .filter(|&(_, far)| far > 0.)
            .map(|(near, far)| (to(d, near.max(0.)), to(d, far)))
    };
    match (along([-1., 0.]), along(on)) {
        (Some((q1, a)), Some((q2, b))) if q1 == q && q2 == q => {
            sector(a, b) - (cross(b, q) + cross(q, a)) / 2.
        }
        (first, second) => [first, second]
            .into_iter()
            .flatten()
            .map(|(a, b)| sector(a, b) - cross(a, b).abs() / 2.)
            .sum(),
    }
}

/// A slot 4 wide, its bottom at 5: a half round of radius 2 the sides touch, or a bore of radius 3
/// they run into.
fn slot(r: f64, cx: &mut Cx<'_>) -> Brep {
    let foot = 5. + f64::sqrt(r * r - 4.);
    let points = [
        [-2., foot],
        [-2., 20.],
        [-20., 20.],
        [-20., -10.],
        [20., -10.],
        [20., 20.],
        [2., 20.],
        [2., foot],
    ];
    prism(&points, ([0., 5.], Sense::Reversed), 0., cx)
}

/// The round end of a slot moves along it. The bore of a keyhole is refused: its sides never meet,
/// so it can't be closed and cut again.
#[test]
fn the_end_of_a_slot_moves_along_it() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for up in [-4., -0.5, 0.5, 4.] {
        let got = moved(&slot(2., cx), [0., up], 0., cx).unwrap();
        let want = 20. * (1200. - 2. * PI - 4. * (15. - up));
        holds(&got, want, &format!("{up}"), cx);
        assert!(moved(&slot(3., cx), [0., up], 0., cx).is_err(), "{up}");
    }
}

/// The same half round in a slot splayed by 0.05 radians, wider below or above. Moved towards the
/// narrow end it cuts both sides twice, and each ends where the round runs on from it below, as it
/// did. Moved the other way it leaves them, and is refused.
#[test]
fn the_end_of_a_splayed_slot_moves_into_its_sides() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let r = 2_f64;
    for splay in [0.05_f64, -0.05] {
        let (sn, cs) = (sin(splay), cos(splay));
        // half the slot's width at a height
        let half = |y: f64| (r - sn * (y - 5.)) / cs;
        let foot = 5. + r * sn;
        let points = [
            [-half(foot), foot],
            [-half(20.), 20.],
            [-20., 20.],
            [-20., -10.],
            [20., -10.],
            [20., 20.],
            [half(20.), 20.],
            [half(foot), foot],
        ];
        for far in [0.5, 2.] {
            let b = prism(&points, ([0., 5.], Sense::Reversed), 0., cx);
            let up = far * splay.signum();
            let d = r - up * sn;
            // the lower crossing, from the moved axis
            let low = d * sn - f64::sqrt(r * r - d * d) * cs;
            let y = 5. + up + low;
            let below = r * r * (PI / 2. + asin(low / r)) + low * f64::sqrt(r * r - low * low);
            let void = (half(20.) + half(y)) * (20. - y) + below;
            let got = moved(&b, [0., up], 0., cx).unwrap();
            holds(&got, 20. * (1200. - void), &format!("{splay} {up}"), cx);
            assert!(moved(&b, [0., -up], 0., cx).is_err(), "{splay} {up}");
        }
    }
}
