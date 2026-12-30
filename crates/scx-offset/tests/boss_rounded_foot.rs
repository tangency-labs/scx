// Written for solidcorex. Apache-2.0.
//! A boss with a rounded foot on a plate, hollowed (issue 2736). The wall leaves nothing of the round of an
//! upright whose radius it reaches, and none of one that is sharp, so the foot's round has no offset at that
//! corner: the rounds along the two walls meet in a mitre, above a tip of the round about the corner.
//!
//! What is right is worked out here by quadrature over the height, from the sizes alone: the body, less the
//! same shape in from every wall.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
#![allow(clippy::indexing_slicing)] // outlines and sides whose lengths are set here

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::Done;
use scx_brep::{Brep, Changes, Edge, EdgeId, EdgeShape, Entity, FaceId, Origin};
use scx_num::fmath::{asin, atan2, cos, hypot, sin, tan};
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, Shelled, offset_faces, shell};
use scx_planar::Segment;
use scx_surface::Surface;

use crate::issue_walls::issue_kit::{
    BOTH, Kit, Wrong, X, Z, edge_at, face_at, frame, misses, mm, p, polygon, short, volume,
};

/// The plate of the issue, about the origin, on z = 0.
const PLATE: [f64; 3] = [60.0, 46.0, 14.0];

/// A corner of an outline: where, and the radius of its upright.
type Corner = ([f64; 2], f64);

/// Where a body is: the directions of its z and its x.
type Turned = [[f64; 3]; 2];

const UP: Turned = [Z, X];

/// A boss on the plate.
#[derive(Debug, Clone)]
struct Boss {
    /// Counter-clockwise.
    corners: Vec<Corner>,
    foot: f64,
    high: f64,
    turned: Turned,
}

/// The boss of the issue, its uprights rounded by `uprights`.
fn issue(uprights: [f64; 4], foot: f64) -> Boss {
    let at = [[15.0, 10.0], [-15.0, 10.0], [-15.0, -10.0], [15.0, -10.0]];
    Boss {
        corners: at.into_iter().zip(uprights).collect(),
        foot,
        high: 18.0,
        turned: UP,
    }
}

/// The volume between a deck and `top` above it, of a shape with the area `section(e)` where its outline is
/// `e` further out, `e = 0` for the outline that the ball's radius `d` is about, and a foot of the radius `d`.
/// `bends` are the `e` at which the section's law changes.
fn standing(section: impl Fn(f64) -> f64, d: f64, top: f64, bends: &[f64]) -> f64 {
    let mut cuts: Vec<f64> = (bends.iter())
        .filter(|&&e| e > 0.0 && e < d)
        .map(|e| asin(1.0 - e / d))
        .chain([0.0, FRAC_PI_2])
        .collect();
    cuts.sort_by(f64::total_cmp);
    let foot: f64 = (cuts.windows(2))
        .map(|c| simpson([c[0], c[1]], |t| section(d - d * sin(t)) * d * sin(t)))
        .sum();
    foot + section(0.0) * (top - d)
}

/// The integral of `f` between `ends`, by Simpson's rule.
fn simpson([a, b]: [f64; 2], f: impl Fn(f64) -> f64) -> f64 {
    let n = 2000;
    let h = (b - a) / f64::from(n);
    (0..n)
        .map(|i| {
            let x = a + h * f64::from(i);
            h / 6.0 * (f(x) + 4.0 * f(x + 0.5 * h) + f(x + h))
        })
        .sum()
}

/// Half the angle the outline turns by at each corner: below 0 where it turns in.
fn half_turns(corners: &[Corner]) -> Vec<f64> {
    let n = corners.len();
    let to = |i: usize, j: usize| {
        let ([a, b], [c, d]) = (corners[i % n].0, corners[j % n].0);
        [c - a, d - b]
    };
    (0..n)
        .map(|i| {
            let ([a, b], [c, d]) = (to(i + n - 1, i), to(i, i + 1));
            0.5 * atan2(a * d - b * c, a * c + b * d)
        })
        .collect()
}

/// The area inside the outline moved out by `e`: a sharp corner that turns in stays sharp, one that turns
/// out has a round of its upright's radius and `e` together.
fn area(corners: &[Corner], e: f64) -> f64 {
    let next = corners.iter().cycle().skip(1);
    let (mut twice, mut round) = (0.0, 0.0);
    for (&([a, b], _), &([c, d], _)) in corners.iter().zip(next) {
        twice += a * d - b * c;
        round += hypot(c - a, d - b);
    }
    let mut area = 0.5 * twice + round * e;
    for (half, &(_, r)) in half_turns(corners).into_iter().zip(corners) {
        area += tan(half) * e * e;
        let spared = tan(half) - half;
        if half > 0.0 {
            area -= spared * (r + e).max(0.0) * (r + e).max(0.0);
        } else if r > 0.0 {
            area -= spared * (r - e) * (r - e);
        }
    }
    area
}

impl Boss {
    /// The volume of the shape in by `wall` from every side, the plate's bottom and the boss's top less so
    /// where they are `open`.
    fn volume(&self, wall: f64, open: [bool; 2]) -> f64 {
        let [bottom, top] = open.map(|open| if open { 0.0 } else { wall });
        let plate = (PLATE[0] - 2.0 * wall) * (PLATE[1] - 2.0 * wall);
        let bends: Vec<f64> = self.corners.iter().map(|c| wall - c.1).collect();
        plate * (PLATE[2] - wall - bottom)
            + standing(
                |e| area(&self.corners, e - wall),
                self.foot + wall,
                self.high + wall - top,
                &bends,
            )
    }

    /// `q` of the outline's own axes, z from the plate's bottom, in space.
    fn at(&self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        let [up, along] = self.turned.map(|[x, y, z]| Vec3::new(x, y, z));
        let v = along * x + up.cross(along) * y + up * z;
        [v.x, v.y, v.z]
    }

    /// The outline with its rounds drawn: two that take up a side between them and have one centre are one.
    fn outline(&self) -> Vec<Segment> {
        let n = self.corners.len();
        let halves = half_turns(&self.corners);
        let ends: Vec<[[f64; 2]; 3]> = (0..n)
            .map(|i| {
                let ([x, y], r) = self.corners[i];
                let along = |[a, b]: [f64; 2], [c, d]: [f64; 2]| {
                    let l = hypot(c - a, d - b);
                    [(c - a) / l, (d - b) / l]
                };
                let into = along(self.corners[(i + n - 1) % n].0, [x, y]);
                let on = along([x, y], self.corners[(i + 1) % n].0);
                let back = r * tan(halves[i].abs());
                let first = [x - back * into[0], y - back * into[1]];
                let r = r * halves[i].signum();
                [
                    first,
                    [first[0] - r * into[1], first[1] + r * into[0]],
                    [x + back * on[0], y + back * on[1]],
                ]
            })
            .collect();
        let near = |a: [f64; 2], b: [f64; 2]| hypot(a[0] - b[0], a[1] - b[1]) < 1e-9;
        let mut out = Vec::new();
        for i in 0..n {
            let ([first, centre, last], next) = (ends[i], ends[(i + 1) % n]);
            let before = ends[(i + n - 1) % n];
            let sense = if halves[i] > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let joined = |[_, c, last]: [[f64; 2]; 3], [first, d, _]: [[f64; 2]; 3]| {
                near(c, d) && near(last, first)
            };
            let sharp = near(first, last);
            if !sharp && !joined(before, ends[i]) {
                let end = if joined(ends[i], next) { next[2] } else { last };
                let [c, a, b] = [centre, first, end].map(|[x, y]| p(x, y));
                out.push(Segment::arc(c, a, b, sense));
            }
            if !near(last, next[0]) {
                out.push(Segment::line(
                    p(last[0], last[1]),
                    p(next[0][0], next[0][1]),
                ));
            }
        }
        out
    }

    /// The boss on its plate, its foot still sharp.
    fn sharp(&self, k: Kit) -> Brep {
        let [x, y, z] = PLATE;
        let [up, along] = self.turned;
        let corners = [[0.0, 0.0], [x, 0.0], [x, y], [0.0, y]];
        let corners = corners.map(|[a, b]| [a - 0.5 * x, b - 0.5 * y]);
        let plate = k.prism(&frame([0.0; 3], up, along), polygon(&corners), z);
        let on = frame(self.at([0.0, 0.0, z]), up, along);
        k.union(&plate, &k.prism(&on, self.outline(), self.high))
    }

    /// Its foot's edges on `body`: those at the deck, inside the plate's own.
    fn rim(&self, body: &Brep) -> Vec<EdgeId> {
        let [up, along] = self.turned.map(|[x, y, z]| Vec3::new(x, y, z));
        let inside = |q: Point3| {
            let q = q - Point3::ORIGIN;
            let (x, y, z) = (q.dot(along), q.dot(up.cross(along)), q.dot(up));
            let [a, b, deck] = PLATE;
            (z - deck).abs() < 1e-6 && x.abs() < 0.5 * a - 1e-6 && y.abs() < 0.5 * b - 1e-6
        };
        let middle = |e: &Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some(curve.point(0.5 * (interval.min() + interval.max())))
            }
            EdgeShape::Collapsed => None,
        };
        (body.edges())
            .filter(|e| middle(e).is_some_and(inside))
            .map(Edge::id)
            .collect()
    }

    /// The boss on its plate.
    fn body(&self, k: Kit) -> Brep {
        let sharp = self.sharp(k);
        rounded(k, &sharp, self.rim(&sharp), self.foot)
    }

    /// The middle of the plate's bottom, and of the boss's top.
    fn ends(&self) -> [[f64; 3]; 2] {
        [[0.0; 3], self.at([0.0, 0.0, PLATE[2] + self.high])]
    }

    /// Hollows `body` at every wall of `walls`, closed and with each end open, against the volumes by hand.
    fn holds(&self, wrong: &mut Wrong, (what, k): (&str, Kit), body: &Brep, walls: &[f64]) {
        let whole = self.volume(0.0, [false; 2]);
        if misses(volume(body), whole, 1e-7) {
            wrong.say(what, k, format!("the body: {}, not {whole}", volume(body)));
        }
        for &wall in walls {
            for open in [[false; 2], [true, false], [false, true]] {
                let what = format!("{what}, wall {wall}, open {open:?}");
                let at: Vec<_> = (self.ends().into_iter().zip(open))
                    .filter_map(|(at, open)| open.then_some(at))
                    .collect();
                let want = whole - self.volume(wall, open);
                let made = hollowed(k, body, &at, wall).map(|d| d.body);
                wrong.solid((&what, k), made.map_err(|e| short(&e)), (want, 1e-6), None);
            }
        }
    }
}

/// `b` with `edges` rounded by `r`.
fn rounded(k: Kit, b: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: scx_surface::blend::Section::Circle,
    };
    k.cx(|cx| blend(b, &[ask], cx).unwrap().done.body)
}

/// `b` hollowed to a wall of `wall`, open at the faces through `open`.
fn hollowed(k: Kit, b: &Brep, open: &[[f64; 3]], wall: f64) -> Result<Done<Shelled>, OffsetError> {
    let open: Vec<_> = open.iter().map(|&at| face_at(b, at)).collect();
    k.cx(|cx| shell(b, &open, mm(-wall), Join::Extend, cx))
}

/// The issue's boss made as one makes it: the uprights rounded by `upright`, then the foot by `foot`.
fn as_made(k: Kit, upright: f64, foot: f64) -> (Boss, Brep) {
    let sharp = issue([0.0; 4], foot);
    let mut body = sharp.sharp(k);
    if upright > 0.0 {
        let up = |&([x, y], _): &Corner| edge_at(&body, [x, y, 25.0]);
        body = rounded(k, &body, sharp.corners.iter().map(up).collect(), upright);
    }
    let body = rounded(k, &body, sharp.rim(&body), foot);
    (issue([upright; 4], foot), body)
}

/// The volumes of the issue, so that the quadrature here is held to numbers worked out apart from it.
#[test]
fn the_quadrature_gives_the_known_volumes() {
    // no wall, uprights that the foot's round goes about: the outside of a quarter ring at each corner
    for (r, f) in [(0.0, 1.0), (1.0, 2.0), (3.0, 3.0)] {
        let flat = 60.0 * 46.0 * 14.0 + 18.0 * (600.0 - (4.0 - PI) * r * r);
        let along = (100.0 - 8.0 * r) * (1.0 - PI / 4.0) * f * f;
        // Pappus: the square of the section less its quarter disc, about the upright's axis
        let square = f * f * (r + 0.5 * f);
        let disc = PI / 4.0 * f * f * (r + f) - f * f * f / 3.0;
        let want = flat + along + 2.0 * PI * (square - disc);
        let got = issue([r; 4], f).volume(0.0, [false; 2]);
        assert!((got - want).abs() < 1e-8, "{r}, {f}: {got}, not {want}");
    }
}

/// The issue's first row: sharp uprights.
#[test]
fn a_boss_with_sharp_uprights_has_its_foot_in_the_cavity() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for foot in [1.0, 3.0] {
            let (boss, body) = as_made(k, 0.0, foot);
            boss.holds(
                &mut wrong,
                (&format!("foot {foot}"), k),
                &body,
                &[0.5, 1.0, 2.0],
            );
        }
    }
    wrong.done();
}

/// The issue's second row: walls past the uprights' radius.
#[test]
fn a_wall_past_the_uprights_has_the_foot_in_the_cavity() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for upright in [1.0, 2.0, 3.0] {
            for foot in [2.0, 3.0] {
                let (boss, body) = as_made(k, upright, foot);
                let walls = [0.5, 1.0, 2.0].map(|more| upright + more);
                boss.holds(
                    &mut wrong,
                    (&format!("uprights {upright}, foot {foot}"), k),
                    &body,
                    &walls,
                );
            }
        }
    }
    wrong.done();
}

/// The issue's third row, and the wall that is the uprights' radius: a corner with no mitre.
#[test]
fn a_wall_up_to_the_uprights_has_the_foot_in_the_cavity() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for (upright, walls) in [
            (1.0, &[0.5, 1.0][..]),
            (2.0, &[0.5, 1.0, 1.5, 2.0]),
            (3.0, &[0.5, 1.0, 2.0, 3.0]),
        ] {
            for foot in [2.0, 3.0] {
                let (boss, body) = as_made(k, upright, foot);
                boss.holds(
                    &mut wrong,
                    (&format!("uprights {upright}, foot {foot}"), k),
                    &body,
                    walls,
                );
            }
        }
    }
    wrong.done();
}

/// A wall a hair to either side of the uprights' radius, past it from far under the resolution on.
#[test]
fn a_wall_a_hair_from_the_uprights_radius() {
    let mut wrong = Wrong::default();
    let k = Kit(BOTH[0]);
    let (boss, body) = as_made(k, 2.0, 3.0);
    // (a round that would be left under the resolution is refused with a foot or without one)
    let under = [3e-5, 1e-4, 1e-3].map(|h| 2.0 - h);
    let over = [
        1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 3e-5, 1e-4, 1e-3,
    ]
    .map(|h| 2.0 + h);
    let walls: Vec<f64> = under.into_iter().chain(over).collect();
    boss.holds(&mut wrong, ("a hair", k), &body, &walls);
    wrong.done();
}

/// Uprights of several radii on one boss: the corners whose rounds stay, one that is just used up, and
/// sharp ones, in one foot.
#[test]
fn uprights_of_several_radii() {
    let mut wrong = Wrong::default();
    let k = Kit(BOTH[0]);
    for uprights in [
        [0.0, 1.0, 2.0, 4.0],
        [4.0, 0.0, 4.0, 0.0],
        [1.0, 1.0, 0.0, 6.0],
    ] {
        let boss = issue(uprights, 2.0);
        let body = boss.body(k);
        let what = format!("uprights {uprights:?}");
        boss.holds(&mut wrong, (&what, k), &body, &[1.0, 2.0, 3.0]);
    }
    wrong.done();
}

/// Other angles than square ones: a triangle's sharp corners, a hexagon's blunt ones, an L's that turns in.
#[test]
fn corners_of_other_angles() {
    let mut wrong = Wrong::default();
    let k = Kit(BOTH[0]);
    let ring = |n: u32, size: f64, r: f64| -> Vec<Corner> {
        (0..n)
            .map(|i| {
                let a = 0.3 + TAU * f64::from(i) / f64::from(n);
                ([size * cos(a), size * sin(a)], r)
            })
            .collect()
    };
    let ell = |r: f64, inner: f64| -> Vec<Corner> {
        vec![
            ([-16.0, -10.0], r),
            ([14.0, -10.0], r),
            ([14.0, 0.0], r),
            ([-4.0, 0.0], inner),
            ([-4.0, 12.0], r),
            ([-16.0, 12.0], r),
        ]
    };
    for (what, corners, foot) in [
        ("a triangle, sharp", ring(3, 15.0, 0.0), 1.0),
        ("a triangle", ring(3, 15.0, 0.5), 1.0),
        ("a hexagon, sharp", ring(6, 12.0, 0.0), 2.0),
        ("a hexagon", ring(6, 12.0, 1.0), 2.0),
        ("an L, sharp", ell(0.0, 0.0), 2.0),
        ("an L, round inside", ell(1.0, 5.0), 2.0),
    ] {
        let boss = Boss {
            corners,
            foot,
            high: 18.0,
            turned: UP,
        };
        let body = boss.body(k);
        boss.holds(&mut wrong, (what, k), &body, &[0.75, 1.5]);
    }
    wrong.done();
}

/// One end of the boss a half round, with the seam of its wall at several places: in its middle, near a flat,
/// where it joins one, and off the face; and the whole turned in space.
#[test]
fn a_seam_wherever_it_is() {
    let mut wrong = Wrong::default();
    let k = Kit(BOTH[0]);
    let tilt = {
        let (c, s) = (cos(0.7), sin(0.7));
        [[0.6 * c, 0.6 * s, 0.8], [-s, c, 0.0]]
    };
    for seam in [0.0, 0.6, -1.3, FRAC_PI_2, 3.0] {
        for (turned, upright) in [(UP, 0.0), ([X, Z], 1.0), (tilt, 1.0)] {
            let what = format!(
                "a seam at {seam}, uprights {upright}, z along {:?}",
                turned[0]
            );
            let flat = Boss {
                corners: vec![
                    ([4.0, -8.0], 0.0),
                    ([4.0, 8.0], 0.0),
                    ([-12.0, 8.0], upright),
                    ([-12.0, -8.0], upright),
                ],
                foot: 2.0,
                high: 18.0,
                turned,
            };
            let along = flat.at([cos(seam), sin(seam), 0.0]);
            let round = frame(flat.at([4.0, 0.0, PLATE[2]]), turned[0], along);
            let sharp = k.union(&flat.sharp(k), &k.rod(&round, 8.0, flat.high));
            // the union leaves the seam where the rod has it
            let end = sharp.face(face_at(&sharp, flat.at([12.0, 0.0, 25.0])));
            let Surface::Cylinder(wall) = end.unwrap().surface() else {
                panic!("{what}");
            };
            let at = wall.frame().x().as_vec();
            assert!((at - Vec3::new(along[0], along[1], along[2])).length() < 1e-9);
            // the half round is the rounds of two uprights that take up the end between them
            let mut boss = flat;
            boss.corners[0] = ([12.0, -8.0], 8.0);
            boss.corners[1] = ([12.0, 8.0], 8.0);
            let body = rounded(k, &sharp, boss.rim(&sharp), boss.foot);
            boss.holds(&mut wrong, (&what, k), &body, &[0.5, 2.0]);
        }
    }
    wrong.done();
}

/// The foot's edges picked in other orders, and the open faces named in another: the same shell.
#[test]
fn whatever_the_order_of_the_picks() {
    let mut wrong = Wrong::default();
    let k = Kit(BOTH[0]);
    let boss = issue([0.0, 0.0, 1.0, 1.0], 2.0);
    let sharp = boss.sharp(k);
    let rim = boss.rim(&sharp);
    assert_eq!(rim.len(), 6);
    for by in 0..rim.len() {
        let mut edges = rim.clone();
        edges.rotate_left(by);
        if by % 2 == 1 {
            edges.reverse();
        }
        let body = rounded(k, &sharp, edges, 2.0);
        let what = format!("order {by}");
        boss.holds(&mut wrong, (&what, k), &body, &[1.5]);
        let [bottom, top] = boss.ends();
        let want = boss.volume(0.0, [false; 2]) - boss.volume(1.5, [true; 2]);
        for open in [[bottom, top], [top, bottom]] {
            let made = hollowed(k, &body, &open, 1.5).map(|d| d.body);
            wrong.solid((&what, k), made.map_err(|e| short(&e)), (want, 1e-6), None);
        }
    }
    wrong.done();
}

/// A bore down the boss and through the plate, and a second boss beside the first.
#[test]
fn with_a_bore_and_beside_another_boss() {
    let mut wrong = Wrong::default();
    let bored = |r: f64, w: f64| PI * (r + w) * (r + w) * (32.0 - 2.0 * w);
    for k in BOTH.map(Kit) {
        let (boss, body) = as_made(k, 1.0, 2.0);
        let body = k.cut(&body, &k.rod(&frame([2.0, 1.0, -1.0], Z, X), 3.0, 40.0));
        let square = |x: f64, y: f64, h: f64| -> Vec<Corner> {
            [[h, h], [-h, h], [-h, -h], [h, -h]]
                .map(|[a, b]| ([x + a, y + b], 0.0))
                .to_vec()
        };
        let two = [(-15.0, 3.0, 5.0), (12.0, -4.0, 6.0)].map(|(x, y, h)| Boss {
            corners: square(x, y, h),
            foot: 1.5,
            high: 18.0,
            turned: UP,
        });
        let pair = k.union(&two[0].sharp(k), &two[1].sharp(k));
        let pair = rounded(k, &pair, two[0].rim(&pair), 1.5);
        let plate = |w: f64| (60.0 - 2.0 * w) * (46.0 - 2.0 * w) * (14.0 - 2.0 * w);
        for wall in [1.0, 2.0] {
            let hole = |w: f64| boss.volume(w, [false; 2]) - bored(3.0, w);
            let both =
                |w: f64| two[0].volume(w, [false; 2]) + two[1].volume(w, [false; 2]) - plate(w);
            for (what, body, want) in [
                ("a bore", &body, hole(0.0) - hole(wall)),
                ("two bosses", &pair, both(0.0) - both(wall)),
            ] {
                let what = format!("{what}, wall {wall}");
                let made = hollowed(k, body, &[], wall).map(|d| d.body);
                wrong.solid((&what, k), made.map_err(|e| short(&e)), (want, 1e-6), None);
            }
        }
    }
    wrong.done();
}

/// A boss whose one side is flush with the plate's: its foot ends there on both hands.
#[test]
fn a_foot_that_ends_at_the_plate_s_side() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for upright in [0.0, 1.0] {
            let corners = [[15.0, -3.0], [-15.0, -3.0], [-15.0, -23.0], [15.0, -23.0]];
            let boss = Boss {
                corners: corners
                    .into_iter()
                    .zip([upright, upright, 0.0, 0.0])
                    .collect(),
                foot: 2.0,
                high: 18.0,
                turned: UP,
            };
            // in by `w`: that side and the plate's are in alike, so the outline there ends at the plate's
            let solid = |w: f64| {
                let section = |e: f64| {
                    let e = e - w;
                    let r = (upright + e).max(0.0);
                    (30.0 + 2.0 * e) * (20.0 + e - w) - (2.0 - FRAC_PI_2) * r * r
                };
                (60.0 - 2.0 * w) * (46.0 - 2.0 * w) * (14.0 - 2.0 * w)
                    + standing(section, 2.0 + w, 18.0, &[w - upright])
            };
            let body = boss.body(k);
            assert!(!misses(volume(&body), solid(0.0), 1e-7));
            for wall in [0.5, 1.0, 2.0, 3.0] {
                let what = format!("uprights {upright}, wall {wall}");
                let made = hollowed(k, &body, &[], wall).map(|d| d.body);
                let want = solid(0.0) - solid(wall);
                wrong.solid((&what, k), made.map_err(|e| short(&e)), (want, 1e-6), None);
            }
        }
    }
    wrong.done();
}

/// The rounds along the top's edge, which the wall uses up with the uprights, are no hindrance.
#[test]
fn a_boss_rounded_at_its_top_too() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let (boss, body) = as_made(k, 2.0, 2.0);
        let top = |e: &Edge<'_>| [e.start(), e.end()].iter().all(|v| v.point().z > 31.9);
        let edges = body.edges().filter(top).map(Edge::id).collect();
        let body = rounded(k, &body, edges, 1.0);
        for wall in [1.0, 2.0, 3.0] {
            let what = format!("wall {wall}");
            let want = volume(&body) - boss.volume(wall, [false; 2]);
            let made = hollowed(k, &body, &[], wall).map(|d| d.body);
            wrong.solid((&what, k), made.map_err(|e| short(&e)), (want, 1e-6), None);
        }
    }
    wrong.done();
}

/// Every face moved in is the cavity's shape on its own.
#[test]
fn the_whole_body_moved_in() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for (upright, by) in [(0.0, 1.0), (1.0, 1.0), (1.0, 2.5)] {
            let (boss, body) = as_made(k, upright, 2.0);
            let all: Vec<_> = body.faces().map(|f| (f.id(), mm(-by))).collect();
            let made = k.cx(|cx| offset_faces(&body, &all, Join::Extend, cx).map(|d| d.body));
            let what = format!("uprights {upright}, in by {by}");
            let want = boss.volume(by, [false; 2]);
            wrong.solid((&what, k), made.map_err(|e| short(&e)), (want, 1e-6), None);
        }
    }
    wrong.done();
}

/// The faces that `changes` says are the offset of the body's face `f`.
fn offsets_of(changes: &Changes, f: FaceId) -> Vec<FaceId> {
    let of = Origin::Offset(Entity::Face(f));
    (changes.faces.created.iter())
        .filter(|(_, from)| from.iter().any(|&o| o == of))
        .map(|&(f, _)| f)
        .collect()
}

/// Each round of the foot is told to have its own in the cavity, about the same path.
#[test]
fn each_round_of_the_foot_is_told_its_own() {
    let k = Kit(BOTH[0]);
    for upright in [0.0, 1.0, 2.0] {
        let (_, body) = as_made(k, upright, 2.0);
        let made = hollowed(k, &body, &[], 1.0).unwrap();
        let (mut along, mut corners) = (0, 0);
        for f in body.faces() {
            let low = |u: scx_brep::Use<'_>| u.start().point().z;
            let foot = f.uses().all(|u| low(u) < 16.1) && f.uses().any(|u| low(u) > 14.1);
            if !foot {
                continue;
            }
            let own = offsets_of(&made.changes, f.id());
            let [own] = own[..] else {
                panic!("uprights {upright}: {:?} has {own:?}", f.id());
            };
            let of = |s: &Surface| match s {
                Surface::Cylinder(s) => Some((0.0, s.radius().mm())),
                Surface::Torus(s) => Some((s.major().mm(), s.minor().mm())),
                Surface::Procedural(_) => None,
                s => panic!("{s:?}"),
            };
            let (major, minor) = of(f.surface()).unwrap();
            match of(made.body.face(own).unwrap().surface()) {
                Some(own) if major > 0.0 => {
                    corners += 1;
                    assert!((own.0 - major).abs() < 1e-9 && (own.1 - minor - 1.0).abs() < 1e-9);
                }
                Some(own) => {
                    along += 1;
                    assert!((own.1 - minor - 1.0).abs() < 1e-9);
                }
                // the tip of the round, a piece of a ring whose tube passes its axis
                None => {
                    corners += 1;
                    assert!(upright < 1.0);
                    let face = made.body.face(own).unwrap();
                    let poles = face
                        .uses()
                        .filter(|u| matches!(u.edge().shape(), EdgeShape::Collapsed));
                    assert_eq!(poles.count(), 1);
                }
            }
        }
        assert_eq!((along, corners), (4, 4), "uprights {upright}");
        assert!(made.report.warnings.is_empty());
    }
}

/// A cavity with no room for the foot has another shape, which is not made: the refusal is by name.
#[test]
fn a_foot_with_no_room_is_refused_by_name() {
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        // the boss's wall is lower than the foot's radius in the cavity; and the deck narrower
        let low = Boss {
            high: 4.0,
            ..issue([0.0; 4], 3.0)
        };
        let wide = Boss {
            corners: vec![
                ([26.0, 19.0], 1.0),
                ([-26.0, 19.0], 1.0),
                ([-26.0, -19.0], 1.0),
                ([26.0, -19.0], 1.0),
            ],
            ..issue([0.0; 4], 2.0)
        };
        for (what, boss, wall) in [("low", low, 2.0), ("wide", wide, 3.0)] {
            let body = boss.body(k);
            let foot = |f: &FaceId| {
                let round = body.face(*f).unwrap();
                matches!(round.surface(), Surface::Cylinder(s) if s.radius().mm() > 1.5)
                    || matches!(round.surface(), Surface::Torus(_))
            };
            match hollowed(k, &body, &[], wall) {
                Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                    faces, ..
                })) if !faces.is_empty() && faces.iter().all(foot) => {}
                Err(e) => wrong.say(what, k, short(&e)),
                Ok(d) => wrong.say(what, k, format!("made, volume {}", volume(&d.body))),
            }
        }
    }
    wrong.done();
}
