// Written for solidcorex. Apache-2.0.
//! PF14096 (#4844): the side of a plate moved, where its rounded corners stand beside a boss with a round
//! or chamfer at its foot and a hole with one at its mouth. The corner rounds are taken off and made again
//! on the moved side. The mouth's strip lies inside the corner though its box does not, and where the side
//! comes in, the round made again runs over it. All volumes are worked out by hand, slice by slice.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::Stop;
use scx_num::fmath::{acos, atan2, cos, sin};
use scx_offset::direct::{move_faces, prepare};
use scx_offset::{Join, OffsetError, offset_faces};

use crate::sc_b12::{block, chamfer, cut, face_at, fillet, frame, mm, sound, union, vol, with_cx};

/// A plate `size` with its corner at the origin, the upright edges at `x = size[0]` rounded by
/// `corners`, a boss up to `top` and a hole right through, each about a point with a radius.
#[derive(Clone, Copy, Debug)]
struct Plate {
    size: [f64; 3],
    corners: [f64; 2],
    boss: ([f64; 2], f64),
    top: f64,
    hole: ([f64; 2], f64),
    foot: Strip,
    mouth: Strip,
    /// Where the seams of the boss and of the hole run, in degrees from +X.
    seam: f64,
}

/// What runs round the boss's foot or the hole's mouth, and its size.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Strip {
    None,
    Round(f64),
    Chamfer(f64),
}

/// A plate whose strips stand close to both corner rounds.
const CLOSE: Plate = Plate {
    size: [51.081, 31.859, 6.924],
    corners: [10.052, 6.447],
    boss: ([46.849, 6.4446], 2.561),
    top: 14.655,
    hole: ([46.3526, 26.1231], 4.142),
    foot: Strip::Round(0.829),
    mouth: Strip::Chamfer(0.438),
    seam: 0.0,
};

/// The plate of #4844.
const PLAIN: Plate = Plate {
    size: [50.0, 32.0, 7.0],
    corners: [10.0, 6.5],
    boss: ([46.0, 6.5], 2.5),
    top: 15.0,
    hole: ([45.5, 26.2], 4.1),
    foot: Strip::Round(0.8),
    mouth: Strip::Chamfer(0.4),
    seam: 0.0,
};

fn turn(a: f64) -> f64 {
    a.rem_euclid(2.0 * PI)
}

impl Plate {
    /// How much of the circle of radius `r` about `at` is on the plate with its side at `l`, in radians.
    fn on(&self, l: f64, [x, y]: [f64; 2], r: f64) -> f64 {
        let mut cuts = vec![0.0, 2.0 * PI];
        if (l - x).abs() < r {
            let a = acos((l - x) / r);
            cuts.extend([a, 2.0 * PI - a]);
        }
        let [_, w, _] = self.size;
        let [c0, c1] = self.corners;
        let corners = [(c0, c0), (c1, w - c1)];
        for (c, v) in corners {
            let (dx, dy) = (l - c - x, v - y);
            let s = (dx * dx + dy * dy).sqrt();
            let k = (r * r + s * s - c * c) / (2.0 * r * s);
            if k.abs() < 1.0 {
                let (m, a) = (atan2(dy, dx), acos(k));
                cuts.extend([turn(m + a), turn(m - a)]);
            }
        }
        cuts.sort_by(f64::total_cmp);
        let inside = |a: f64| {
            let (px, py) = (x + r * cos(a), y + r * sin(a));
            px < l
                && corners.iter().all(|&(c, v)| {
                    let out = if v < w / 2.0 { v - py } else { py - v };
                    let dx = px - (l - c);
                    dx < 0.0 || out < 0.0 || dx * dx + out * out < c * c
                })
        };
        cuts.windows(2)
            .filter(|w| inside(0.5 * (w[0] + w[1])))
            .map(|w| w[1] - w[0])
            .sum()
    }

    /// What a strip round the circle of radius `b` about `at` holds over the plate.
    fn strip(&self, l: f64, (at, b): ([f64; 2], f64), s: Strip) -> f64 {
        const N: u32 = 4000;
        (0..N)
            .map(|i| {
                let u = (f64::from(i) + 0.5) / f64::from(N);
                let (r, high, wide) = match s {
                    Strip::None => return 0.0,
                    Strip::Round(f) => {
                        let a = u * PI / 2.0;
                        let wide = f * cos(a) * PI / 2.0;
                        (b + f * (1.0 - sin(a)), f * (1.0 - cos(a)), wide)
                    }
                    Strip::Chamfer(f) => (b + f * u, f * (1.0 - u), f),
                };
                high * r * self.on(l, at, r) * wide / f64::from(N)
            })
            .sum()
    }

    fn made(&self) -> Brep {
        let [l, w, h] = self.size;
        let mut b = block([0.0; 3], self.size);
        b = fillet(&b, &[[l, 0.0, h / 2.0]], self.corners[0]);
        b = fillet(&b, &[[l, w, h / 2.0]], self.corners[1]);
        let to = self.seam.to_radians();
        let post = |[x, y]: [f64; 2], z: f64, r: f64, high: f64| {
            let on = frame([x, y, z], [0.0, 0.0, 1.0], [cos(to), sin(to), 0.0]);
            with_cx(|cx| scx_make::cylinder(&on, mm(r), mm(high), cx))
                .unwrap()
                .body
        };
        let ([x, y], r) = self.boss;
        b = union(&b, &post([x, y], h - 1.0, r, self.top - h + 1.0));
        let blend = |b: Brep, at, s| match s {
            Strip::None => b,
            Strip::Round(f) => fillet(&b, &[at], f),
            Strip::Chamfer(f) => chamfer(&b, &[at], f),
        };
        b = blend(b, [x - r, y, h], self.foot);
        let ([x, y], r) = self.hole;
        b = cut(&b, &post([x, y], -1.0, r, 20.0));
        blend(b, [x - r, y, h], self.mouth)
    }

    /// The volume with the side moved out by `d`.
    fn volume(&self, d: f64) -> f64 {
        const N: u32 = 20_000;
        let [l, w, h] = self.size;
        let l = l + d;
        let corners: f64 = self.corners.iter().map(|c| (1.0 - PI / 4.0) * c * c).sum();
        let (r, high) = (self.boss.1, self.top - h);
        let (at, hole) = self.hole;
        let step = hole / f64::from(N);
        let open: f64 = (0..N)
            .map(|i| (f64::from(i) + 0.5) * step)
            .map(|r| self.on(l, at, r) * r * step)
            .sum();
        (l * w - corners - open) * h + PI * r * r * high + self.strip(l, self.boss, self.foot)
            - self.strip(l, self.hole, self.mouth)
    }

    /// The side of `b`, this plate, moved out by `d`.
    fn moved(&self, b: &Brep, d: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
        let side = self.side(b);
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let settings = Settings::new().with_proofs(proofs);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        offset_faces(b, &[(side, mm(d))], Join::Extend, &mut cx).map(|m| m.body)
    }

    /// [`Self::moved`] is a sound body of the volume by hand, with as many faces as the plate.
    fn holds(&self, b: &Brep, d: f64, proofs: Proofs) {
        let what = format!("{self:?} by {d}, {proofs:?}");
        let m = self
            .moved(b, d, proofs)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&what, &m);
        let (got, want) = (vol(&m), self.volume(d));
        assert!((got - want).abs() < 2e-6, "{what}: {got}, by hand {want}");
        assert_eq!(m.faces().len(), b.faces().len(), "{what}");
    }
}

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// In until the hole's chamfer runs out through the side itself (past
/// 0.148) and out.
#[test]
fn a_side_moves_beside_a_foot_round_and_a_chamfered_hole() {
    let b = CLOSE.made();
    assert!((vol(&b) - CLOSE.volume(0.0)).abs() < 1e-6);
    for d in [-0.01, -0.1022, -0.15, -0.3, 0.1] {
        for proofs in BOTH {
            CLOSE.holds(&b, d, proofs);
        }
    }
}

/// #4844's plate, whose mouth reaches over the corner round as drawn, with the strips that are there.
#[test]
fn a_side_moves_beside_either_strip() {
    use Strip::{Chamfer, None, Round};
    for (foot, mouth) in [
        (Round(0.8), None),
        (None, Chamfer(0.4)),
        (Round(0.8), Chamfer(0.4)),
        (Chamfer(0.8), Chamfer(0.4)),
        (None, Round(0.4)),
        (Round(0.8), Round(0.4)),
    ] {
        let plate = Plate {
            foot,
            mouth,
            ..PLAIN
        };
        let b = plate.made();
        for d in [-0.05, -0.1, 0.1] {
            plate.holds(&b, d, Proofs::Sample);
        }
    }
}

/// A round at the mouth stands inside the corner's box as the chamfer does. Where the corner comes to lie
/// over it, it comes off first and is cut by the corner as it goes back (#4963).
#[test]
fn a_side_moves_beside_a_rounded_mouth() {
    let plate = Plate {
        mouth: Strip::Round(0.438),
        ..CLOSE
    };
    let b = plate.made();
    for d in [-0.1022, -0.2, -0.25, -0.3, -0.35, -0.4, -0.45, 0.1] {
        plate.holds(&b, d, Proofs::Sample);
        plate.push_holds(&b, d, Proofs::Sample);
    }
}

/// On spline copies the rim of the mouth dips into the round made again by 0.002 mm and more. (With a strip
/// at the foot too the copy is refused for the foot's sake, #3876 and #4197.)
#[test]
fn a_side_moves_beside_a_chamfered_hole_on_a_spline_copy() {
    let plate = Plate {
        foot: Strip::None,
        ..CLOSE
    };
    let b = scx_bodyq::nurbs_twin(&plate.made(), &[]).unwrap().body;
    for d in [-0.01, -0.1022, -0.15, 0.1] {
        for proofs in BOTH {
            plate.holds(&b, d, proofs);
        }
    }
}

/// The plate of #5028 with a boss and a hole at one corner, the strips of both over its round.
const BOTH_OVER_ONE: Plate = Plate {
    corners: [10.0, 6.5],
    boss: ([47.0, 8.0], 2.0),
    hole: ([41.5, 3.6], 2.9),
    foot: Strip::Round(0.9),
    mouth: Strip::Chamfer(0.7),
    ..PLAIN
};

impl Plate {
    fn side(&self, b: &Brep) -> FaceId {
        let [l, w, h] = self.size;
        face_at(b, [l, w / 2.0 - 1.0, h / 2.0])
    }

    /// The side of `b` pushed out by `d`, by one call and as one step of a drag.
    fn pushed(&self, b: &Brep, d: f64, proofs: Proofs) -> [Result<Brep, OffsetError>; 2] {
        let side = self.side(b);
        let by = Motion::Offset(mm(d));
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let settings = Settings::new().with_proofs(proofs);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let once = move_faces(b, &[side], by, &mut cx).map(|m| m.body);
        let drag = prepare(b, &[side], &mut cx).and_then(|p| p.apply(by, &mut cx));
        [once, drag.map(|m| m.body)]
    }

    /// Each of [`Self::pushed`] is a sound body of the volume by hand, with as many faces as the plate.
    fn push_holds(&self, b: &Brep, d: f64, proofs: Proofs) {
        for (made, how) in self.pushed(b, d, proofs).into_iter().zip(["once", "drag"]) {
            let what = format!("{self:?} by {d}, {proofs:?}, {how}");
            let m = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            sound(&what, &m);
            let (got, want) = (vol(&m), self.volume(d));
            assert!((got - want).abs() < 2e-6, "{what}: {got}, by hand {want}");
            assert_eq!(m.faces().len(), b.faces().len(), "{what}");
        }
    }
}

/// The side pushed directly beside a strip that stays inside the corner round until the push.
#[test]
fn a_side_pushed_directly_beside_a_chamfered_hole() {
    let plate = Plate {
        foot: Strip::None,
        ..CLOSE
    };
    let b = plate.made();
    for d in [-0.1022, 0.1] {
        for proofs in BOTH {
            plate.push_holds(&b, d, proofs);
        }
    }
}

/// #5028: a strip that runs over the corner round before the push comes off first and goes back last, as in
/// the face offset.
#[test]
fn a_side_pushed_directly_beside_a_strip_over_its_corner_round() {
    use Strip::{Chamfer, None, Round};
    for (foot, mouth) in [
        (None, Chamfer(0.4)),
        (None, Round(0.4)),
        (Round(0.8), None),
        (Chamfer(0.8), None),
        (Round(0.8), Chamfer(0.4)),
    ] {
        let plate = Plate {
            foot,
            mouth,
            ..PLAIN
        };
        let b = plate.made();
        for d in [-0.1, 0.1] {
            for proofs in BOTH {
                plate.push_holds(&b, d, proofs);
            }
        }
    }
}

/// A boss's foot and a hole's mouth over the same corner round. (Out by 0.1 the round at the foot does not go
/// back with its proof, whether there is a hole or not; in and out by 0.05 it does.)
#[test]
fn a_side_pushed_directly_beside_two_strips_over_one_round() {
    for mouth in [Strip::Chamfer(0.7), Strip::Round(0.7)] {
        let plate = Plate {
            mouth,
            ..BOTH_OVER_ONE
        };
        let b = plate.made();
        for (d, proofs) in [
            (-0.1, Proofs::Prove),
            (0.05, Proofs::Prove),
            (-0.1, Proofs::Sample),
            (0.1, Proofs::Sample),
        ] {
            plate.push_holds(&b, d, proofs);
        }
    }
}

/// In by 0.5 the corner round opens the hole itself, and not its chamfer alone: the chamfer stays on.
#[test]
fn a_side_moves_until_the_corner_opens_a_chamfered_hole() {
    let plate = Plate {
        foot: Strip::None,
        ..CLOSE
    };
    let m = plate.moved(&plate.made(), -0.5, Proofs::Sample).unwrap();
    sound("in by 0.5", &m);
    let (got, want) = (vol(&m), plate.volume(-0.5));
    assert!((got - want).abs() < 2e-5, "{got}, by hand {want}");
}

/// Wherever the seams of the boss and the hole run: into the corner round, along its ends and away from it.
#[test]
fn a_side_pushed_directly_beside_strips_wherever_their_seams_are() {
    for seam in [30.0, 35.1, 70.2, 90.0, 180.0, 318.0] {
        for (foot, mouth) in [
            (Strip::Round(0.8), Strip::Round(0.4)),
            (Strip::Chamfer(0.8), Strip::Chamfer(0.4)),
        ] {
            let plate = Plate {
                foot,
                mouth,
                seam,
                ..PLAIN
            };
            let b = plate.made();
            for d in [-0.1, 0.1] {
                plate.push_holds(&b, d, Proofs::Sample);
            }
        }
    }
}
