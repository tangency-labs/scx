// Written for solidcorex. Apache-2.0.
//! A round or chamfer that takes everything a boss, a post or a pin stands on (row `PF8065`). The
//! feature is neither taken away with the corner nor left as a loose piece: the blend is refused and
//! names it. One still held by a part of its foot stays whole.
//!
//! The part is a block 24 x 24 x 12 with its upright corner at the origin cut 2.5 back along both
//! sides: a strip. Every volume is a closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, KeepError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{block, cut, edge_at, extrude_xy, frame, mm, polygon, sound, union, vol, with_cx};

/// How far the corner is cut back.
const BACK: f64 = 2.5;
/// The part's side and height.
const SIDE: f64 = 24.0;
const HIGH: f64 = 12.0;

/// The part's size and its place along x.
#[derive(Clone, Copy, Debug)]
struct Place {
    scale: f64,
    far: f64,
}

const HERE: Place = Place {
    scale: 1.0,
    far: 0.0,
};

impl Place {
    fn at(self, p: [f64; 3]) -> [f64; 3] {
        let [x, y, z] = p.map(|c| c * self.scale);
        [x + self.far, y, z]
    }

    fn block(self, corner: [f64; 3], size: [f64; 3]) -> Brep {
        block(self.at(corner), size.map(|c| c * self.scale))
    }

    /// A round pin of radius `r` from `base` along `axis`, `h` high, its seam turned `seam` degrees.
    fn pin(self, base: [f64; 3], axis: [f64; 3], [r, h, seam]: [f64; 3]) -> Brep {
        let (s, c) = (fmath::sin(seam.to_radians()), fmath::cos(seam.to_radians()));
        // two directions square to the axis, which is along z or square to it
        let (u, v) = if axis[2] == 0.0 {
            ([-axis[1], axis[0], 0.0], [0.0, 0.0, 1.0])
        } else {
            ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
        };
        let x = [0, 1, 2].map(|i| c * u[i] + s * v[i]);
        let at = frame(self.at(base), axis, x);
        with_cx(|cx| {
            scx_make::cylinder(&at, mm(r * self.scale), mm(h * self.scale), cx)
                .unwrap()
                .body
        })
    }

    /// The part.
    fn part(self) -> Brep {
        let p = [
            [BACK, 0.0],
            [SIDE, 0.0],
            [SIDE, SIDE],
            [0.0, SIDE],
            [0.0, BACK],
        ]
        .map(|[x, y]| [x * self.scale + self.far, y * self.scale]);
        extrude_xy(polygon(&p), Vec::new(), 0.0, HIGH * self.scale)
    }

    /// The strip's two edges.
    fn strip(self, b: &Brep) -> Vec<EdgeId> {
        [[BACK, 0.0, 5.0], [0.0, BACK, 5.0]]
            .map(|p| edge_at(b, self.at(p)))
            .to_vec()
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Round,
    Chamfer,
}

fn blended(
    b: &Brep,
    edges: &[EdgeId],
    (kind, r): (Kind, f64),
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let (size, section) = match kind {
        Kind::Round => (Size::Radius(mm(r)), Section::Circle),
        Kind::Chamfer => (Size::Chamfer(Chamfer::Equal(mm(r))), Section::Chord),
    };
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &BlendOptions::default(), cx).map(|d| d.done.body)
}

/// What chamfers of `s` on the strip's two edges take, a unit along them: two triangles `s` by `s` at
/// 135 degrees, less the one over the overlap of their bands on the strip, its sides at 22.5 degrees.
fn chamfers_take(s: f64) -> f64 {
    let over = (2.0 * s - BACK * SQRT_2).max(0.0);
    s * s * FRAC_1_SQRT_2 - over * over * fmath::tan(PI / 8.0) / 4.0
}

const PART: f64 = (SIDE * SIDE - 0.5 * BACK * BACK) * HIGH;

/// The faces the refusal names, the one the feature stands on first.
fn named(why: Result<Brep, InsertError>, what: &str) -> (FaceId, Vec<FaceId>) {
    match why {
        Err(InsertError::Kept {
            cause:
                KeepError::SupportTaken {
                    support: Some(on),
                    feature,
                },
            ..
        }) => (on, feature),
        Err(e) => panic!("{what}: refused otherwise: {e:.300}"),
        Ok(b) => panic!("{what}: built, {} in {} pieces", vol(&b), b.lumps().count()),
    }
}

/// Whether `f` of `b` is flat with all its corners at `level` along z.
fn level(b: &Brep, f: FaceId, level: f64) -> bool {
    b.face(f)
        .unwrap()
        .uses()
        .all(|u| (u.edge().start().point().z - level).abs() < 1e-6)
}

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// Chamfers of 2.8 take the corner under a pin of radius 0.3 on the part's top. They took the pin
/// away with it and said nothing.
#[test]
fn chamfers_under_a_whole_pin_on_the_end_are_refused() {
    let far = Place { far: 1e5, ..HERE };
    let small = Place {
        scale: 0.01,
        ..HERE
    };
    let large = Place {
        scale: 1000.0,
        ..HERE
    };
    for (place, seam) in [
        (HERE, 0.0),
        (HERE, 0.6131_f64.to_degrees()),
        (HERE, 90.0),
        (HERE, 180.0),
        (far, 0.0),
        (small, 0.0),
        (large, 0.0),
    ] {
        let up = [0.0, 0.0, 1.0];
        let pin = place.pin([3.2, 0.4, HIGH], up, [0.3, 2.0, seam]);
        let b = union(&place.part(), &pin);
        for proofs in MODES {
            let what = format!("{place:?}, seam {seam}, {proofs:?}");
            let picks = place.strip(&b);
            let size = (Kind::Chamfer, 2.8 * place.scale);
            let (on, feature) = named(blended(&b, &picks, size, proofs), &what);
            assert!(level(&b, on, HIGH * place.scale), "{what}: the top");
            assert_eq!(feature.len(), 2, "{what}: the pin's side and its end");
        }
    }
}

/// A pin with a part of its foot past the chamfers stays whole and hangs over the flat there: they
/// cut into it as deep as they took the corner.
#[test]
fn chamfers_under_a_part_of_a_pin_s_foot_leave_it_whole() {
    let up = [0.0, 0.0, 1.0];
    for (at, r) in [([4.5, 1.2], 0.8), ([1.6, 1.8], 0.5), ([9.0, 9.0], 1.0)] {
        for s in [2.6, 2.8, 3.7, 5.0] {
            let pin = HERE.pin([at[0], at[1], HIGH], up, [r, 2.0, 0.0]);
            let b = union(&HERE.part(), &pin);
            // taken whole at this place by the largest
            if at[0] < 2.0 && s > 4.0 {
                continue;
            }
            for proofs in MODES {
                let what = format!("{at:?}, {s}, {proofs:?}");
                let o = blended(&b, &HERE.strip(&b), (Kind::Chamfer, s), proofs)
                    .unwrap_or_else(|e| panic!("{what}: {e:.300}"));
                sound(&what, &o);
                let want = PART - chamfers_take(s) * HIGH + PI * r * r * 2.0;
                assert!(
                    (vol(&o) - want).abs() < 1e-7,
                    "{what}: {} for {want}",
                    vol(&o)
                );
                assert_eq!(o.lumps().count(), 1, "{what}");
            }
        }
    }
}

/// A post over most of the top, set back 1.3 from both sides of the corner: the chamfers take the
/// block's corner under it and none of the post.
#[test]
fn chamfers_under_a_wide_post_leave_it_whole() {
    let wide = SIDE - 1.3;
    let post = HERE.block([1.3, 1.3, HIGH], [wide, wide, 4.0]);
    let b = union(&HERE.part(), &post);
    let s = 3.4;
    for proofs in MODES {
        let o = blended(&b, &HERE.strip(&b), (Kind::Chamfer, s), proofs).unwrap();
        sound("post", &o);
        let want = PART - chamfers_take(s) * HIGH + wide * wide * 4.0;
        assert!((vol(&o) - want).abs() < 1e-7, "{} for {want}", vol(&o));
    }
}

/// The part's end leans: the chamfers run to it, and a pin on it is refused or stays as on a square
/// one. `z = 12 + (x + y) / 6` over the part.
#[test]
fn a_leaning_end_holds_a_pin_as_a_square_one_does() {
    let tall = extrude_xy(
        polygon(&[
            [BACK, 0.0],
            [SIDE, 0.0],
            [SIDE, SIDE],
            [0.0, SIDE],
            [0.0, BACK],
        ]),
        Vec::new(),
        0.0,
        30.0,
    );
    let n = [-1.0 / 6.0, -1.0 / 6.0, 1.0];
    let len = (n[0] * n[0] + n[1] * n[1] + 1.0_f64).sqrt();
    let n = n.map(|c| c / len);
    let x = [FRAC_1_SQRT_2, -FRAC_1_SQRT_2, 0.0];
    let above = {
        let f = frame([0.0, 0.0, HIGH], n, x);
        crate::sc::extrude_in(
            &f,
            polygon(&[[-60.0, -60.0], [60.0, -60.0], [60.0, 60.0], [-60.0, 60.0]]),
            Vec::new(),
            0.0,
            60.0,
        )
    };
    let part = cut(&tall, &above);
    let s = 2.8;
    let plain = blended(&part, &HERE.strip(&part), (Kind::Chamfer, s), Proofs::Prove).unwrap();
    let top = |x: f64, y: f64| HIGH + (x + y) / 6.0;
    // square to the end, from a little under it
    let pin = |x: f64, y: f64, r: f64| {
        let f = frame([x, y, top(x, y)], n, [FRAC_1_SQRT_2, -FRAC_1_SQRT_2, 0.0]);
        with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(2.0), cx).unwrap().body)
    };
    let whole = union(&part, &pin(3.2, 0.4, 0.25));
    let held = union(&part, &pin(4.5, 1.2, 0.8));
    for proofs in MODES {
        let size = (Kind::Chamfer, s);
        let (_, feature) = named(
            blended(&whole, &HERE.strip(&whole), size, proofs),
            "leaning",
        );
        assert_eq!(feature.len(), 2);
        let o = blended(&held, &HERE.strip(&held), size, proofs).unwrap();
        sound("leaning, held", &o);
        let want = vol(&plain) + PI * 0.64 * 2.0;
        assert!((vol(&o) - want).abs() < 1e-7, "{} for {want}", vol(&o));
    }
}

/// A pin on the strip itself, its two edges rounded wider than the strip: the round of the faces past
/// it takes the strip, and left the pin loose inside the corner, or took a short one with it.
#[test]
fn rounds_that_take_a_strip_under_a_pin_are_refused() {
    let out = [-FRAC_1_SQRT_2, -FRAC_1_SQRT_2, 0.0];
    for (r, long, size) in [
        (0.6, 2.2, 6.0),
        (1.1, 3.0, 7.5),
        (0.2, 0.4, 5.0),
        (0.2, 1.0, 5.0),
    ] {
        for seam in [0.0, 90.0] {
            let pin = HERE.pin([BACK / 2.0, BACK / 2.0, 6.0], out, [r, long, seam]);
            let b = union(&HERE.part(), &pin);
            for proofs in MODES {
                let what = format!("{r}, {size}, seam {seam}, {proofs:?}");
                let made = blended(&b, &HERE.strip(&b), (Kind::Round, size), proofs);
                let (on, feature) = named(made, &what);
                assert_eq!(feature.len(), 2, "{what}: the pin's side and its end");
                let strip = b.face(on).unwrap();
                assert_eq!(
                    strip.uses().count(),
                    5,
                    "{what}: the strip, its pin's foot in it"
                );
            }
        }
    }
}

/// A square post on a plate's top near an upright edge that is rounded: the round takes the corner
/// under it, and left it hanging. A post beside it that the round misses changes nothing.
#[test]
fn a_round_of_an_upright_edge_under_a_post_is_refused() {
    let plate = block([0.0; 3], [18.0, 16.0, 7.0]);
    let post = block([0.4, 0.6, 7.0], [0.8, 0.8, 3.0]);
    let beside = block([9.0, 9.0, 7.0], [2.0, 2.0, 3.0]);
    let b = union(&plate, &post);
    let both = union(&b, &beside);
    let clear = union(&plate, &beside);
    for proofs in MODES {
        for (b, what) in [(&b, "alone"), (&both, "with another")] {
            let edge = edge_at(b, [0.0, 0.0, 2.0]);
            let made = blended(b, &[edge], (Kind::Round, 6.0), proofs);
            // the blend's own overflow tells it first
            let why = made.expect_err(what).to_string();
            assert!(why.contains("loose"), "{what}: {why}");
        }
        let edge = edge_at(&clear, [0.0, 0.0, 2.0]);
        let o = blended(&clear, &[edge], (Kind::Round, 6.0), proofs).unwrap();
        let want = 18.0 * 16.0 * 7.0 + 12.0 - (1.0 - PI / 4.0) * 36.0 * 7.0;
        assert!((vol(&o) - want).abs() < 1e-8, "{} for {want}", vol(&o));
    }
}

/// The two shapes of #3024: a cube of 20, its upright edge at (0, 20) chamfered 3, and both edges of
/// that flat blended. A boss on the top vanished, one on the flat was left loose; a round of 5 leaves
/// that one a strip of the flat to stand on.
#[test]
fn a_boss_by_a_chamfered_corner_is_refused_once_nothing_is_left_under_it() {
    let cube = block([0.0; 3], [20.0; 3]);
    let corner = edge_at(&cube, [0.0, 20.0, 1.0]);
    let part = blended(&cube, &[corner], (Kind::Chamfer, 3.0), Proofs::Prove).unwrap();
    let top = union(
        &part,
        &HERE.pin([3.3, 19.5, 20.0], [0.0, 0.0, 1.0], [0.3, 2.5, 0.0]),
    );
    let out = [-FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0];
    let flat = union(&part, &HERE.pin([1.5, 18.5, 10.0], out, [0.5, 4.0, 0.0]));
    let picks = |b: &Brep| [[3.0, 20.0, 1.0], [0.0, 17.0, 1.0]].map(|p| edge_at(b, p));
    for proofs in MODES {
        let size = (Kind::Chamfer, 3.0);
        let both = blended(&top, &picks(&top), size, proofs);
        let one = blended(&top, &picks(&top)[..1], size, proofs);
        for (made, what) in [(&both, "both edges"), (&one, "one edge")] {
            let why = made.as_ref().expect_err(what).to_string();
            assert!(why.contains("loose"), "{what}, {proofs:?}: {why}");
        }
        let (on, feature) = named(both, "the top");
        assert!(level(&top, on, 20.0), "{proofs:?}: the top");
        assert_eq!(feature.len(), 2, "{proofs:?}: the boss's side and its end");

        let made = blended(&flat, &picks(&flat), (Kind::Round, 8.0), proofs);
        let (_, feature) = named(made, "the flat");
        assert_eq!(feature.len(), 2, "{proofs:?}: the boss's side and its end");
        let held = blended(&flat, &picks(&flat), (Kind::Round, 5.0), proofs).unwrap();
        sound("round of 5", &held);
        assert_eq!(held.lumps().count(), 1, "{proofs:?}");
        assert!((vol(&held) - 7891.631).abs() < 5e-4, "{}", vol(&held));
    }
}

/// A post whose foot the round leaves a sliver of stands on that and stays: its far corner, at 1.8 from
/// both sides, is 4.2 * sqrt(2) = 5.9397 from the axis of the round of 6. One solid, and the round's rim
/// crosses the post's two far sides 6 - sqrt(36 - 4.2^2) = 1.7151 from the plate's.
#[test]
fn a_post_held_by_a_sliver_of_its_foot_stays() {
    let plate = block([0.0; 3], [18.0, 16.0, 7.0]);
    let b = union(&plate, &block([0.9, 0.9, 7.0], [0.9, 0.9, 3.0]));
    let cross = 6.0 - (36.0_f64 - 4.2 * 4.2).sqrt();
    for proofs in MODES {
        let edge = edge_at(&b, [0.0, 0.0, 2.0]);
        let o = blended(&b, &[edge], (Kind::Round, 6.0), proofs).unwrap();
        sound("a sliver", &o);
        assert_eq!(o.lumps().count(), 1, "{proofs:?}");
        let want = 18.0 * 16.0 * 7.0 + 0.81 * 3.0 - (1.0 - PI / 4.0) * 36.0 * 7.0;
        assert!((vol(&o) - want).abs() < 1e-8, "{} for {want}", vol(&o));
        for [x, y] in [[1.8, cross], [cross, 1.8], [1.8, 1.8]] {
            let met = o.vertices().any(|v| {
                let p = v.point();
                (p.x - x).abs() < 1e-6 && (p.y - y).abs() < 1e-6 && (p.z - 7.0).abs() < 1e-6
            });
            assert!(met, "{proofs:?}: a corner of the held foot at {x}, {y}");
        }
    }
}

/// A peg on the wall past the strip, 3.4 to 4.2 from the corner's side, and the strip's other edge
/// chamfered wider than the strip: the cut leaves through that wall at `(s + BACK) * tan(22.5)` and went
/// on through the peg. Where the peg's foot is clear of it the peg stays whole, where a part is left
/// it hangs on that, and where nothing is left the chamfer is refused.
#[test]
fn a_chamfer_past_the_strip_takes_none_of_a_peg_on_the_wall_there() {
    let part = HERE.part();
    let b = union(&part, &HERE.block([-3.0, 3.4, 5.0], [3.0, 0.8, 0.8]));
    for (s, stays) in [(4.5, true), (5.4, true), (6.4, true), (9.0, false)] {
        for proofs in MODES {
            let what = format!("{s}, {proofs:?}");
            let one = |b: &Brep| {
                let edge = edge_at(b, [BACK, 0.0, 3.0]);
                blended(b, &[edge], (Kind::Chamfer, s), proofs)
            };
            let made = one(&b);
            if !stays {
                let why = made.expect_err(&what).to_string();
                assert!(why.contains("loose"), "{what}: {why}");
                continue;
            }
            let o = made.unwrap_or_else(|e| panic!("{what}: {e:.300}"));
            sound(&what, &o);
            assert_eq!(o.lumps().count(), 1, "{what}");
            let want = vol(&one(&part).unwrap()) + 0.64 * 3.0;
            assert!(
                (vol(&o) - want).abs() < 1e-7,
                "{what}: {} for {want}",
                vol(&o)
            );
        }
    }
}

/// What only meets the cut on that wall: a peg whose foot starts just where the cut leaves the wall stays
/// whole, one whose foot ends there has nothing left under it and is refused. A pocket in the wall is no
/// peg: it is cut by the chamfer as before.
#[test]
fn a_foot_that_touches_the_cut_and_a_pocket_in_the_wall() {
    let s = 5.4;
    let part = HERE.part();
    let leaves = (s + BACK) * fmath::tan(PI / 8.0);
    let one = |b: &Brep, proofs| {
        let edge = edge_at(b, [BACK, 0.0, 3.0]);
        blended(b, &[edge], (Kind::Chamfer, s), proofs)
    };
    let peg = |y: f64| union(&part, &HERE.block([-3.0, y, 5.0], [3.0, 0.8, 0.8]));
    for proofs in MODES {
        let bare = vol(&one(&part, proofs).unwrap());
        let o = one(&peg(leaves), proofs).unwrap();
        sound("starts there", &o);
        assert_eq!(o.lumps().count(), 1, "{proofs:?}");
        assert!((vol(&o) - bare - 1.92).abs() < 1e-7, "{}", vol(&o));

        let why = one(&peg(leaves - 0.8), proofs).unwrap_err().to_string();
        assert!(why.contains("loose"), "{proofs:?}: {why}");

        // 0.8 wide about that line and 3 deep: the chamfer takes a triangle of it, 0.4 by 0.4 / tan(22.5)
        let pocket = HERE.block([-1.0, leaves - 0.4, 5.0], [4.0, 0.8, 0.8]);
        let o = one(&cut(&part, &pocket), proofs).unwrap();
        sound("a pocket", &o);
        let left = 0.8 * (0.8 * 3.0 - 0.5 * 0.4 * 0.4 / fmath::tan(PI / 8.0));
        assert!((vol(&o) - bare + left).abs() < 1e-7, "{}", vol(&o));
    }
}

/// The same peg with both edges chamfered 5.4, on either wall: it stands on what is left under its foot,
/// filled down to its own edge's chamfer, a depth of `(5.4 + 2.5 - y) * tan(22.5)`, and is not cut by
/// the other. On one of the two walls the blend is refused, as it was; which one hangs on the numbers of
/// the edges.
#[test]
fn chamfers_of_both_edges_take_none_of_a_peg_on_the_wall() {
    let s = 5.4;
    let under = 0.64 * (s + BACK - 3.8) * fmath::tan(PI / 8.0);
    let want = PART - chamfers_take(s) * HIGH + 0.64 * 3.0 + under;
    for proofs in MODES {
        let mut built = 0;
        for peg in [
            HERE.block([-3.0, 3.4, 5.0], [3.0, 0.8, 0.8]),
            HERE.block([3.4, -3.0, 5.0], [0.8, 3.0, 0.8]),
        ] {
            let b = union(&HERE.part(), &peg);
            let Ok(o) = blended(&b, &HERE.strip(&b), (Kind::Chamfer, s), proofs) else {
                continue;
            };
            built += 1;
            sound("both", &o);
            assert!((vol(&o) - want).abs() < 1e-7, "{} for {want}", vol(&o));
            assert_eq!(o.lumps().count(), 1);
        }
        assert!(built > 0, "{proofs:?}: refused on both walls");
    }
}

/// A round peg on that wall, its foot over the line where the cut leaves it: whole, and the same volume,
/// wherever its seam is, with its foot in one arc or two, with one edge picked and with both in either
/// order. One of the two orders is refused, as a peg on the other wall is
/// ([`chamfers_of_both_edges_take_none_of_a_peg_on_the_wall`]): wherever the seam is, or nowhere.
#[test]
fn where_a_round_peg_s_seam_is_makes_no_difference() {
    let s = 5.4;
    let part = HERE.part();
    let peg = |seam| {
        union(
            &part,
            &HERE.pin([0.0, 3.4, 5.0], [-1.0, 0.0, 0.0], [0.45, 3.0, seam]),
        )
    };
    let more = PI * 0.45 * 0.45 * 3.0;
    let mut pegs: Vec<(Brep, f64)> = [0.0, 45.0, 90.0, 180.0, 270.0]
        .map(|seam| (peg(seam), seam))
        .to_vec();
    for seam in [0.0, 90.0] {
        let b = peg(seam);
        let foot = b
            .edges()
            .find(|e| {
                matches!(e.shape(), scx_brep::EdgeShape::Curve { curve: scx_curve::Curve::Circle(c), .. }
                    if c.frame().origin().x.abs() < 1e-9)
            })
            .unwrap();
        let scx_brep::EdgeShape::Curve { interval, .. } = foot.shape() else {
            panic!("a circle")
        };
        let mid = 0.5 * (interval.min() + interval.max());
        let id = foot.id();
        let two = with_cx(|cx| scx_local::split_edge(&b, id, mid, cx).unwrap().done.body);
        pegs.push((two, seam));
    }
    for proofs in MODES {
        let orders = |b: &Brep| {
            let [x, y] = [[BACK, 0.0, 5.0], [0.0, BACK, 3.0]].map(|p| edge_at(b, p));
            [vec![x], vec![x, y], vec![y, x]]
        };
        let bare = orders(&part)
            .map(|picks| vol(&blended(&part, &picks, (Kind::Chamfer, s), proofs).unwrap()));
        let mut both: [Vec<Option<f64>>; 2] = [Vec::new(), Vec::new()];
        for (b, seam) in &pegs {
            for (k, picks) in orders(b).into_iter().enumerate() {
                let what = format!("seam {seam}, picks {k}, {proofs:?}");
                let made = blended(b, &picks, (Kind::Chamfer, s), proofs);
                if k == 0 {
                    let o = made.unwrap_or_else(|e| panic!("{what}: {e:.300}"));
                    sound(&what, &o);
                    let want = bare[0] + more;
                    assert!(
                        (vol(&o) - want).abs() < 1e-6,
                        "{what}: {} for {want}",
                        vol(&o)
                    );
                } else {
                    both[k - 1].push(made.ok().map(|o| {
                        sound(&what, &o);
                        vol(&o)
                    }));
                }
            }
        }
        // its own edge's chamfer leaves the column under the foot, less what the other takes of it
        let n = 40_000;
        let t = fmath::tan(PI / 8.0);
        let under: f64 = (0..n)
            .map(|i| {
                let u = 0.45 * (2.0 * (f64::from(i) + 0.5) / f64::from(n) - 1.0);
                let y = 3.4 + u;
                let deep = (s + BACK - y) * t - (s + BACK - y / t).max(0.0);
                2.0 * (0.45 * 0.45 - u * u).sqrt() * deep.max(0.0) * 0.9 / f64::from(n)
            })
            .sum();
        let want = bare[1] + more + under;
        assert!(
            both.iter().flatten().any(Option::is_some),
            "{proofs:?}: refused in both orders"
        );
        for (v, order) in both.iter().flat_map(|o| o.iter().map(move |v| (v, o))) {
            assert_eq!(v.is_some(), order[0].is_some(), "{proofs:?}: {both:?}");
            assert!(
                v.is_none_or(|v| (v - want).abs() < 1e-4),
                "{want}: {both:?}"
            );
        }
    }
}

/// A low boss on that wall just past the chamfer, in the box round the cut and not in the cut, changes
/// nothing of it: neither beside a pocket and a peg whose foot is rounded, which the chamfer meets, nor
/// alone.
#[test]
fn a_boss_beside_the_cut_changes_none_of_it() {
    let s = 5.4;
    let part = HERE.part();
    let rounded = {
        let b = union(
            &part,
            &HERE.pin([0.0, 3.3, 5.0], [-1.0, 0.0, 0.0], [0.5, 2.0, 0.0]),
        );
        let foot = edge_at(&b, [0.0, 3.3, 5.5]);
        blended(&b, &[foot], (Kind::Round, 0.2), Proofs::Prove).unwrap()
    };
    let pocket = cut(&part, &HERE.block([-1.0, 3.0, 5.0], [3.0, 0.6, 0.8]));
    // the cut goes on past the wall to y = 3.2723 + 0.4142 d at a distance d from it
    let far = HERE.block([-0.2, 3.6, 9.0], [0.2, 0.8, 0.8]);
    let mut built = 0;
    for proofs in MODES {
        for (b, what) in [
            (&part, "alone"),
            (&pocket, "a pocket"),
            (&rounded, "a rounded foot"),
        ] {
            let one = |b: &Brep| {
                let edge = edge_at(b, [BACK, 0.0, 3.0]);
                blended(b, &[edge], (Kind::Chamfer, s), proofs)
            };
            let (before, after) = (one(b), one(&union(b, &far)));
            match (before, after) {
                (Ok(before), Ok(after)) => {
                    built += 1;
                    sound(what, &after);
                    let more = vol(&after) - vol(&before);
                    assert!((more - 0.128).abs() < 1e-7, "{what}, {proofs:?}: {more}");
                }
                (Err(_), Err(_)) => {}
                (before, after) => panic!(
                    "{what}, {proofs:?}: {:?} and {:?}",
                    before.map(|b| vol(&b)),
                    after.map(|b| vol(&b))
                ),
            }
        }
    }
    assert!(built >= 4, "{built}");
}

/// A bridge from the strip to the wall past it or to the part's end, both strip edges rounded wider than
/// the strip. It is still held there, so it is not said to have lost its support: the round would go
/// through its foot, and it is refused as in the way. The same foot alone is refused by name, and the leg
/// on the end alone stays whole over the round.
#[test]
fn a_bridge_from_the_strip_is_in_the_way_and_not_loose() {
    // boxes in the strip's frame: along it, up, and out of it
    let on_strip = |[u, z, d]: [f64; 3], size: [f64; 3]| {
        let (q, m) = (FRAC_1_SQRT_2, 0.5 * BACK);
        let at = frame(
            [m + (u - d) * q, m - (u + d) * q, z],
            [-q, -q, 0.0],
            [q, -q, 0.0],
        );
        let [w, h, l] = size;
        crate::sc::extrude_in(
            &at,
            polygon(&[[0.0, 0.0], [w, 0.0], [w, h], [0.0, h]]),
            Vec::new(),
            0.0,
            l,
        )
    };
    let foot = union(&HERE.part(), &on_strip([-0.4, 6.0, 0.0], [0.8, 0.8, 4.0]));
    let over = union(&foot, &on_strip([-0.4, 6.0, 3.0], [12.0, 0.8, 1.0]));
    let to_wall = union(&over, &on_strip([11.0, 6.0, -11.0], [0.5, 0.8, 15.0]));
    let leg = on_strip([-0.4, 12.0, -9.0], [0.8, 2.0, 13.0]);
    let up = union(&foot, &on_strip([-0.4, 6.0, 3.0], [0.8, 8.0, 1.0]));
    let to_end = union(&up, &leg);
    let on_end = union(&HERE.part(), &leg);
    let plain = HERE.part();
    for proofs in MODES {
        for size in [5.0, 6.0, 8.0] {
            let what = format!("{size}, {proofs:?}");
            let run = |b: &Brep| blended(b, &HERE.strip(b), (Kind::Round, size), proofs);
            let (_, feature) = named(run(&foot), &what);
            assert_eq!(
                feature.len(),
                5,
                "{what}: the foot's four sides and its end"
            );
            for bridge in [&to_wall, &to_end] {
                let why = run(bridge).map(|o| vol(&o));
                assert!(
                    matches!(why, Err(InsertError::InTheWay { .. })),
                    "{what}: {why:?}"
                );
            }
            let o = run(&on_end).unwrap();
            sound(&what, &o);
            let more = vol(&o) - vol(&run(&plain).unwrap());
            assert!((more - 20.8).abs() < 1e-6, "{what}: {more}");
        }
    }
}

/// A pin with a foot of two splines on the strip above the part of its two edges that is rounded, on a part that leans every
/// way: the box round its foot reaches down over the picks, the foot does not. It stays, and the round is
/// the one of the part without it.
#[test]
fn a_curved_foot_past_a_partial_pick_is_not_in_the_way() {
    let third = 1.0 / 3.0_f64.sqrt();
    let (z, x) = ([third; 3], [FRAC_1_SQRT_2, -FRAC_1_SQRT_2, 0.0]);
    // z cross x
    let y = [
        third * FRAC_1_SQRT_2,
        third * FRAC_1_SQRT_2,
        -2.0 * third * FRAC_1_SQRT_2,
    ];
    let to = |p: [f64; 3]| [0, 1, 2].map(|i| p[0] * x[i] + p[1] * y[i] + p[2] * z[i]);
    let corners = [
        [BACK, 0.0],
        [SIDE, 0.0],
        [SIDE, SIDE],
        [0.0, SIDE],
        [0.0, BACK],
    ];
    let at = frame([0.0; 3], z, x);
    let part = crate::sc::extrude_in(&at, polygon(&corners), Vec::new(), 0.0, HIGH);
    let part = [[BACK, 0.0, 3.0], [0.0, BACK, 3.0]]
        .map(to)
        .iter()
        .fold(part, |b, &p| {
            let id = edge_at(&b, p);
            let scx_brep::EdgeShape::Curve { curve, interval } = b.edge(id).unwrap().shape() else {
                panic!("a line")
            };
            let high = |t: f64| {
                let p = curve.point(t);
                third * (p.x + p.y + p.z)
            };
            let (a, c) = (interval.min(), interval.max());
            let t = a + (c - a) * (7.2 - high(a)) / (high(c) - high(a));
            with_cx(|cx| scx_local::split_edge(&b, id, t, cx).unwrap().done.body)
        });
    // two parabola arcs that bow 0.45 up and down over a chord of 1.2
    let out = to([-FRAC_1_SQRT_2, -FRAC_1_SQRT_2, 0.0]);
    let pin = frame(to([0.5 * BACK, 0.5 * BACK, 7.75]), out, z);
    let p = scx_num::vector2d::Point2::new;
    let lens = vec![
        Segment::cubic(p(0.0, -0.6), p(0.6, -0.2), p(0.6, 0.2), p(0.0, 0.6)),
        Segment::cubic(p(0.0, 0.6), p(-0.6, 0.2), p(-0.6, -0.2), p(0.0, -0.6)),
    ];
    let b = union(
        &part,
        &crate::sc::extrude_in(&pin, lens, Vec::new(), 0.0, 2.0),
    );
    let picks = |b: &Brep| [[BACK, 0.0, 3.0], [0.0, BACK, 3.0]].map(|p| edge_at(b, to(p)));
    for proofs in MODES {
        for size in [
            (Kind::Round, 4.0),
            (Kind::Round, 3.0),
            (Kind::Chamfer, 1.7),
            (Kind::Chamfer, 1.2),
        ] {
            let bare = blended(&part, &picks(&part), size, proofs).unwrap();
            let made = blended(&b, &picks(&b), size, proofs).unwrap();
            sound("a splined foot", &made);
            let more = vol(&made) - vol(&bare);
            assert!((more - 1.44).abs() < 1e-6, "{size:?}, {proofs:?}: {more}");
        }
    }
}

fn squared(x: f64) -> f64 {
    x * x
}

/// The volume under a square of 40 with its rim blended all round by `s`, less a hollow from 20 to 28 whose
/// area is `hollow` at a height where the blend is `inset` in from the sides. Simpson's rule on the sections,
/// between the heights where a formula changes: for chamfers exact.
fn hollow_block(kind: Kind, s: f64, hollow: fn(f64) -> f64) -> f64 {
    let low = 30.0 - s;
    let inset = |h: f64| {
        let up = (h - low).max(0.0);
        match kind {
            Kind::Chamfer => up,
            Kind::Round => s - (s * s - up * up).max(0.0).sqrt(),
        }
    };
    // where the blend is 5 in, over the hollow's walls
    let at_wall = match kind {
        Kind::Chamfer => low + 5.0,
        Kind::Round => low + (s * s - squared(s - 5.0)).max(0.0).sqrt(),
    };
    let mut at = [0.0, low, 20.0, 28.0, at_wall.min(30.0), 30.0];
    at.sort_by(f64::total_cmp);
    let mut sum = 0.0;
    for w in at.windows(2) {
        let (a, wide) = (w[0], w[1] - w[0]);
        let inside = (20.0..28.0).contains(&(a + 0.5 * wide));
        // the steps crowd to the upper end, where a round's section turns level
        let area = |t: f64| {
            let i = inset(a + wide * t * (2.0 - t));
            let gone = if inside { hollow(i) } else { 0.0 };
            (squared(40.0 - 2.0 * i) - gone) * 2.0 * (1.0 - t) * wide
        };
        let n = 2_000_u32;
        for k in 0..n {
            let [t0, t1] = [k, k + 1].map(|k| f64::from(k) / f64::from(n));
            sum += (area(t0) + 4.0 * area(0.5 * (t0 + t1)) + area(t1)) * (t1 - t0) / 6.0;
        }
    }
    sum
}

const RIM: [[f64; 3]; 4] = [
    [20.0, 0.0, 30.0],
    [40.0, 20.0, 30.0],
    [20.0, 40.0, 30.0],
    [0.0, 20.0, 30.0],
];

/// A block 40 x 40 x 30 with a closed hollow 30 x 30 x 8 under a lid of 2, its rim blended. Past 7 a chamfer,
/// and past 7 + sqrt(20) = 11.47 a round, opens the hollow all round, and the lid is a solid of its own: it
/// stood on nothing the blend took, so that is built (row `PF12823`). With a boss under the lid or on it as well,
/// which it keeps.
#[test]
fn a_blend_that_opens_a_hollow_leaves_its_lid() {
    let hollow = |i: f64| squared((40.0 - 2.0 * i).min(30.0));
    let plain = cut(
        &block([0.0; 3], [40.0, 40.0, 30.0]),
        &block([5.0, 5.0, 20.0], [30.0, 30.0, 8.0]),
    );
    let under = union(&plain, &block([15.0, 15.0, 24.0], [6.0, 6.0, 4.0]));
    let on = union(&plain, &block([15.0, 15.0, 30.0], [6.0, 6.0, 4.0]));
    for proofs in MODES {
        for (kind, sizes, opens) in [
            (
                Kind::Chamfer,
                &[3.0, 6.0, 6.9, 7.1, 8.0, 9.0, 12.0][..],
                7.0,
            ),
            (Kind::Round, &[8.0, 11.0, 12.0, 14.0][..], 11.4722),
        ] {
            for &s in sizes {
                for (b, more) in [(&plain, 0.0), (&under, 144.0), (&on, 144.0)] {
                    let what = format!("{kind:?} {s}, {more}, {proofs:?}");
                    let rim = RIM.map(|p| edge_at(b, p));
                    let o = blended(b, &rim, (kind, s), proofs);
                    let o = o.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    sound(&what, &o);
                    let parts = if s > opens { 2 } else { 1 };
                    assert_eq!(o.lumps().count(), parts, "{what}");
                    let off = vol(&o) - more - hollow_block(kind, s, hollow);
                    assert!(off.abs() < 1e-5, "{what}: {off}");
                }
            }
        }
    }
    let by_hand = hollow_block(Kind::Chamfer, 8.0, hollow);
    assert!((by_hand - 36_421.333_333).abs() < 1e-5, "{by_hand}");
}

/// The same with the hollow open at one side, rounded: the lid was held by three walls. (Chamfers past 7 are
/// refused there for the opening.)
#[test]
fn a_round_that_opens_a_side_pocket_leaves_its_lid() {
    let b = cut(
        &block([0.0; 3], [40.0, 40.0, 30.0]),
        &block([5.0, -1.0, 20.0], [30.0, 36.0, 8.0]),
    );
    let pocket = |i: f64| (40.0 - 2.0 * i).min(30.0) * ((40.0 - i).min(35.0) - i);
    for proofs in MODES {
        for (s, parts) in [(8.0, 1), (12.0, 2), (14.0, 2)] {
            let o = blended(&b, &RIM.map(|p| edge_at(&b, p)), (Kind::Round, s), proofs).unwrap();
            sound("a side pocket", &o);
            assert_eq!(o.lumps().count(), parts, "{s}, {proofs:?}");
            let off = vol(&o) - hollow_block(Kind::Round, s, pocket);
            assert!(off.abs() < 1e-5, "{s}, {proofs:?}: {off}");
        }
    }
}

/// Two such blocks on one base, both rims chamfered by 8 in one go: two lids.
#[test]
fn two_hollows_opened_at_once_leave_two_lids() {
    let b = cut(
        &block([0.0; 3], [90.0, 40.0, 30.0]),
        &block([40.0, -1.0, 20.0], [10.0, 42.0, 11.0]),
    );
    let b = [5.0, 55.0].iter().fold(b, |b, &x| {
        cut(&b, &block([x, 5.0, 20.5], [30.0, 30.0, 7.5]))
    });
    let rims: Vec<EdgeId> = [0.0, 50.0]
        .iter()
        .flat_map(|x| RIM.map(|p| [p[0] + x, p[1], p[2]]))
        .map(|p| edge_at(&b, p))
        .collect();
    let hollow = |i: f64| squared((40.0 - 2.0 * i).min(30.0));
    // each hollow starts half a millimetre higher than the one of `hollow_block`
    let one = hollow_block(Kind::Chamfer, 8.0, hollow) + 450.0;
    for proofs in MODES {
        let o = blended(&b, &rims, (Kind::Chamfer, 8.0), proofs).unwrap();
        sound("two lids", &o);
        assert_eq!(o.lumps().count(), 3);
        let off = vol(&o) - 2.0 * one - 10.0 * 40.0 * 20.0;
        assert!(off.abs() < 1e-5, "{proofs:?}: {off}");
    }
}

/// A lid freed and, in the same blend, a pin that loses all it stands on: refused for the pin, by name.
#[test]
fn a_pin_beside_a_freed_lid_is_still_named() {
    let hollowed = cut(&HERE.part(), &block([4.0, 4.0, 7.0], [16.0, 16.0, 4.0]));
    assert_eq!(hollowed.lumps().count(), 1);
    let pin = HERE.pin([1.7, 1.7, HIGH], [0.0, 0.0, 1.0], [0.3, 2.0, 0.0]);
    let b = union(&hollowed, &pin);
    let rim = [
        [12.0, 0.0, HIGH],
        [SIDE, 12.0, HIGH],
        [12.0, SIDE, HIGH],
        [0.0, 12.0, HIGH],
        [0.5 * BACK, 0.5 * BACK, HIGH],
    ];
    for proofs in MODES {
        let picks = |b: &Brep| rim.map(|p| edge_at(b, p));
        let bare = blended(&hollowed, &picks(&hollowed), (Kind::Chamfer, 5.5), proofs).unwrap();
        assert_eq!(bare.lumps().count(), 2, "{proofs:?}");
        let why = blended(&b, &picks(&b), (Kind::Chamfer, 5.5), proofs);
        let (_, feature) = named(why, "a pin and a lid");
        let is_pin = |f: FaceId| {
            let mut ends = b.face(f).unwrap().uses().map(|u| u.edge().start().point());
            ends.any(|p| p.z > HIGH + 1.0)
        };
        assert!(
            feature.iter().all(|&f| is_pin(f)),
            "{proofs:?}: {feature:?}"
        );
    }
}

/// A solid that was loose before the blend is none of its features.
#[test]
fn a_solid_that_was_loose_before_stays() {
    let b = union(&HERE.part(), &block([40.0, 0.0, 0.0], [3.0, 3.0, 3.0]));
    assert_eq!(b.lumps().count(), 2);
    for (kind, size, taken) in [
        (Kind::Chamfer, 2.8, chamfers_take(2.8)),
        (
            Kind::Round,
            6.0,
            (1.0 - PI / 4.0) * 36.0 - 0.5 * BACK * BACK,
        ),
    ] {
        for proofs in MODES {
            let o = blended(&b, &HERE.strip(&b), (kind, size), proofs).unwrap();
            assert_eq!(o.lumps().count(), 2, "{kind:?}");
            let want = PART + 27.0 - taken * HIGH;
            assert!(
                (vol(&o) - want).abs() < 1e-7,
                "{kind:?}: {} for {want}",
                vol(&o)
            );
        }
    }
}

/// On nets and with the picks in two pieces the answers are the same, or the blend is refused by some
/// other name: never the part without its pin, and never in pieces.
#[test]
fn nets_and_divided_edges_lose_no_pin() {
    let up = [0.0, 0.0, 1.0];
    let whole = HERE.pin([3.2, 0.4, HIGH], up, [0.3, 2.0, 0.0]);
    let held = HERE.pin([4.5, 1.2, HIGH], up, [0.8, 2.0, 0.0]);
    let on_strip = {
        let out = [-FRAC_1_SQRT_2, -FRAC_1_SQRT_2, 0.0];
        HERE.pin([BACK / 2.0, BACK / 2.0, 6.0], out, [0.6, 2.2, 0.0])
    };
    let mut built = 0;
    for (pin, kind, size, stays) in [
        (&whole, Kind::Chamfer, 2.8, None),
        (&held, Kind::Chamfer, 2.8, Some(PI * 0.64 * 2.0)),
        (&on_strip, Kind::Round, 6.0, None),
    ] {
        let b = union(&HERE.part(), pin);
        let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        let nets = scx_bodyq::nurbs_twin_of(&b, &all).unwrap().body;
        let divided = {
            let id = edge_at(&b, [BACK, 0.0, 5.0]);
            let scx_brep::EdgeShape::Curve { interval, .. } = b.edge(id).unwrap().shape() else {
                panic!("a line")
            };
            let mid = 0.5 * (interval.min() + interval.max());
            with_cx(|cx| scx_local::split_edge(&b, id, mid, cx).unwrap().done.body)
        };
        for (twin, picks, what) in [
            (&nets, vec![[BACK, 0.0, 5.0], [0.0, BACK, 5.0]], "nets"),
            (
                &divided,
                vec![[BACK, 0.0, 2.0], [BACK, 0.0, 9.0], [0.0, BACK, 5.0]],
                "divided",
            ),
        ] {
            let picks: Vec<EdgeId> = picks.iter().map(|&p| edge_at(twin, p)).collect();
            for proofs in MODES {
                let what = format!("{what}, {kind:?}, {proofs:?}");
                match (blended(twin, &picks, (kind, size), proofs), stays) {
                    (Err(_), _) => {}
                    (Ok(o), Some(more)) => {
                        built += 1;
                        let want = PART - chamfers_take(size) * HIGH + more;
                        assert!(
                            (vol(&o) - want).abs() < 1e-5,
                            "{what}: {} for {want}",
                            vol(&o)
                        );
                        assert_eq!(o.lumps().count(), 1, "{what}");
                    }
                    (Ok(o), None) => {
                        panic!("{what}: {} in {} pieces", vol(&o), o.lumps().count())
                    }
                }
            }
        }
    }
    assert!(built >= 2, "the pin that is held is built: {built}");
}
