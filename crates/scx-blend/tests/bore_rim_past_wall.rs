// Written for solidcorex. Apache-2.0.
//! A bore beside a raised wall, its rim blended so wide that the blend runs a little way into the wall
//! (issue 4101). The step that takes the wall off cuts the rim in pieces where it is wider than that
//! step's box reaches; the blend is of all of them, on planes and on their nets, wherever the bore's seam
//! lies. Beside a bore of several edges, a slot or an ellipse in two halves, too: the ellipse was cut in
//! pieces on planes as well.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_make::cylinder;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Segment, Sense};
use scx_surface::blend::Section;

use crate::sc::{
    SEAM_ANGLE, arc, block, circle, cut, edge_at, extrude_xy, line, mm, union, vol, with_cx,
};

/// The bore's radius.
const R: f64 = 6.0;

/// What stands beside the bore, its nearest point this far from the bore's axis.
#[derive(Clone, Copy, Debug)]
enum Beside {
    /// A wall across the block.
    Wall(f64),
    /// A wall on either side.
    Walls(f64, f64),
    /// A round boss of radius 5.
    Boss(f64),
    /// A wall under the block, at the bore's other end.
    Under(f64),
}

impl Beside {
    /// The block with what stands on it and the bore, its seam `seam` radians from `+x`.
    fn part(self, seam: f64) -> Brep {
        let base = block([-20.0, -20.0, 0.0], [40.0, 40.0, 10.0]);
        let left = |g: f64, z: f64| block([-20.0, -20.0, z], [20.0 - g, 40.0, 15.0]);
        let whole = match self {
            Self::Wall(g) => union(&base, &left(g, 5.0)),
            Self::Walls(g, h) => {
                let right = block([h, -20.0, 5.0], [20.0 - h, 40.0, 15.0]);
                union(&union(&base, &left(g, 5.0)), &right)
            }
            Self::Boss(g) => {
                let boss = extrude_xy(circle([-g - 5.0, 0.0], 5.0), vec![], 5.0, 20.0);
                union(&base, &boss)
            }
            Self::Under(g) => union(&base, &left(g, -10.0)),
        };
        let (s, c) = fmath::sin_cos(seam);
        let at = Point3::new(0.0, 0.0, -20.0);
        let at = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let bore = with_cx(|cx| cylinder(&at, mm(R), mm(60.0), cx).unwrap().body);
        cut(&whole, &bore)
    }

    /// The part of the circle of radius `r` about the bore's axis that is clear of what stands there.
    fn clear(self, r: f64) -> f64 {
        let past = |g: f64| if r > g { fmath::acos(g / r) / PI } else { 0.0 };
        match self {
            Self::Wall(g) | Self::Under(g) => 1.0 - past(g),
            Self::Walls(g, h) => 1.0 - past(g) - past(h),
            Self::Boss(g) if r > g => {
                let c = g + 5.0;
                1.0 - fmath::acos((r * r + c * c - 25.0) / (2.0 * r * c)) / PI
            }
            Self::Boss(_) => 1.0,
        }
    }

    /// What the blend of `d` takes: its depth over the floor round the bore, less where something
    /// stands.
    fn taken(self, d: f64, round: bool) -> f64 {
        const N: u32 = 100_000;
        let step = d / f64::from(N);
        let ring = |i: u32| {
            let r = R + (f64::from(i) + 0.5) * step;
            let in_from_foot = R + d - r;
            let deep = if round {
                d - (d * d - in_from_foot * in_from_foot).sqrt()
            } else {
                in_from_foot
            };
            2.0 * PI * r * self.clear(r) * deep * step
        };
        (0..N).map(ring).sum()
    }

    fn rim(self) -> [f64; 3] {
        let z = if matches!(self, Self::Under(_)) {
            0.0
        } else {
            10.0
        };
        [0.6 * R, 0.8 * R, z]
    }
}

/// `body`'s rim blended by `d`: the volume taken and the number of faces.
fn blended(at: Beside, body: &Brep, size: (f64, bool), how: (Proofs, bool)) -> (f64, usize) {
    let what = format!("{at:?} {size:?} {how:?}");
    taken_by(&what, body, vec![edge_at(body, at.rim())], size, how)
}

/// What the blend of `edges` by `d` takes, and the number of faces then. The result is one sound solid.
fn taken_by(
    what: &str,
    body: &Brep,
    edges: Vec<EdgeId>,
    (d, round): (f64, bool),
    (proofs, off): (Proofs, bool),
) -> (f64, usize) {
    let (size, section) = if round {
        (Size::Radius(mm(d)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(off);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(body, &[ask], &mut cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let out = out.done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert!(
        report.class == Class::Solid && report.list.is_empty(),
        "{what}: {report:?}"
    );
    (vol(body) - vol(&out), out.faces().len())
}

/// `at` blended by each of `sizes`, with the bore's seam at each of `seams`: planes and nets take the
/// volume of the integral and have the same faces.
fn holds(at: Beside, sizes: &[(f64, bool)], seams: &[f64], off: bool) {
    for &seam in seams {
        let plain = at.part(seam);
        let net = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
        for &size in sizes {
            let want = at.taken(size.0, size.1);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let (took, faces) = blended(at, &plain, size, (proofs, false));
                let what = format!("{at:?} {size:?} seam {seam} {proofs:?}");
                assert!(
                    (took - want).abs() < 1e-5 * want,
                    "{what}: planes {took} {want}"
                );
                let nets = blended(at, &net, size, (proofs, off));
                assert!(
                    (nets.0 - want).abs() < 1e-5 * want,
                    "{what}: nets {nets:?} {want}"
                );
                assert_eq!(nets.1, faces, "{what}");
            }
        }
    }
}

const fn degrees(d: f64) -> f64 {
    d * (PI / 180.0)
}

/// The issue's sizes. At 2.5 to 3.1 the rim is wider than the box; at 2 the blend only touches the wall
/// and at 3.5 the box is wider than the rim.
#[test]
fn a_rim_past_a_wall_loses_no_piece_under_the_wall() {
    let sizes = [2.0, 2.5, 3.5].map(|d| [(d, false), (d, true)]);
    holds(
        Beside::Wall(8.0),
        sizes.as_flattened(),
        &[degrees(180.0)],
        false,
    );
}

#[test]
fn nor_at_any_seam() {
    let seams = [0.0, SEAM_ANGLE, degrees(90.0), degrees(180.0)];
    holds(
        Beside::Wall(8.0),
        &[(3.0, false), (3.0, true)],
        &seams,
        false,
    );
}

/// The issue's volumes themselves.
#[test]
fn the_issues_volumes() {
    for seam in [0.0, degrees(180.0)] {
        let at = Beside::Wall(8.0);
        let net = scx_bodyq::nurbs_twin(&at.part(seam), &[]).unwrap().body;
        for (d, round, want) in [
            (2.5, false, 19_535.237_424),
            (3.0, false, 19_473.305_176),
            (2.5, true, 19_613.778_171),
            (3.0, true, 19_588.292_873),
        ] {
            let (took, _) = blended(at, &net, (d, round), (Proofs::Sample, false));
            let left = vol(&net) - took;
            assert!(
                (left - want).abs() < 1e-5,
                "{d} {round} seam {seam}: {left} {want}"
            );
        }
    }
}

/// (a boss over the place opposite the seam is refused by name on nets, issue 3841)
#[test]
fn nor_beside_two_walls_a_boss_or_at_the_bores_other_end() {
    let sizes = [(3.0, false), (3.0, true)];
    let seams = [degrees(90.0), degrees(180.0)];
    holds(Beside::Boss(8.0), &sizes, &seams, false);
    for at in [Beside::Walls(8.0, 8.3), Beside::Under(8.0)] {
        holds(at, &sizes, &[0.0, degrees(180.0)], false);
    }
}

#[test]
fn nor_with_no_geometry_promoted() {
    let sizes = [(3.0, false), (3.0, true)];
    holds(Beside::Wall(8.0), &sizes, &[degrees(90.0)], true);
}

/// A place of a bore's outline: the point, the normal out of the bore, the length it stands for and the
/// curvature there.
type Place = ([f64; 2], [f64; 2], f64, f64);

/// What the blend of `d` takes round a bore with the outline `places`: along each normal its depth over
/// the floor, as far as the wall 8 from the middle.
fn ring(places: &[Place], d: f64, round: bool) -> f64 {
    const N: u32 = 600;
    let mut sum = 0.0;
    for &(p, n, long, bend) in places {
        let to = if n[0] < 0.0 {
            ((p[0] + 8.0) / -n[0]).clamp(0.0, d)
        } else {
            d
        };
        for i in 0..N {
            // (by the square: a round's depth starts as a root)
            let v = (f64::from(i) + 0.5) / f64::from(N);
            let u = to * v * v;
            let deep = if round {
                d - (d * d - (d - u) * (d - u)).sqrt()
            } else {
                d - u
            };
            sum += long * (1.0 + bend * u) * deep * to * 2.0 * v / f64::from(N);
        }
    }
    sum
}

/// The block with the wall and a bore of the outline `bore`; its rim through `picks` blended takes
/// what the integral says, on the body and on its nets.
fn bored(what: &str, bore: Vec<Segment>, picks: &[[f64; 2]], places: &[Place], sizes: &[f64]) {
    let base = block([-20.0, -20.0, 0.0], [40.0, 40.0, 10.0]);
    let whole = union(&base, &block([-20.0, -20.0, 5.0], [12.0, 40.0, 15.0]));
    let plain = cut(&whole, &extrude_xy(bore, vec![], -1.0, 30.0));
    let net = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
    for &d in sizes {
        for round in [false, true] {
            let want = ring(places, d, round);
            for (name, body) in [("planes", &plain), ("nets", &net)] {
                let edges = picks.iter().map(|p| edge_at(body, [p[0], p[1], 10.0]));
                let edges = edges.collect();
                let what = format!("{what} {d} round {round} {name}");
                let (took, _) = taken_by(&what, body, edges, (d, round), (Proofs::Sample, false));
                assert!((took - want).abs() < 1e-5 * want, "{what}: {took} {want}");
            }
        }
    }
}

/// An ellipse in two halves parted where the box does not reach, wrong on planes too before.
#[test]
fn nor_round_an_ellipse() {
    const N: u32 = 6000;
    let at = |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        [6.0 * c, 4.5 * s]
    };
    let places: Vec<Place> = (0..N)
        .map(|i| {
            let step = 2.0 * PI / f64::from(N);
            let t = (f64::from(i) + 0.5) * step;
            let (s, c) = fmath::sin_cos(t);
            let speed = (36.0 * s * s + 20.25 * c * c).sqrt();
            let bend = 27.0 / (speed * speed * speed);
            (
                at(t),
                [4.5 * c / speed, 6.0 * s / speed],
                speed * step,
                bend,
            )
        })
        .collect();
    let from = degrees(40.0);
    let [p, q] = [at(from), [-at(from)[0], -at(from)[1]]].map(|p| Point2::new(p[0], p[1]));
    let half = |ends: [Point2; 2]| {
        Segment::ellipse(
            Point2::new(0.0, 0.0),
            Vec2::new(6.0, 0.0),
            0.75,
            ends,
            Sense::Forward,
        )
    };
    let picks = [at(from + 0.5 * PI), at(from + 1.5 * PI)];
    bored(
        "ellipse",
        vec![half([p, q]), half([q, p])],
        &picks,
        &places,
        &[2.1],
    );
}

/// A slot along the wall: the box ends across both its round ends.
#[test]
fn nor_round_a_slot() {
    const N: u32 = 6000;
    let part = |i: u32| (f64::from(i) + 0.5) / f64::from(N);
    let mut places: Vec<Place> = Vec::new();
    for i in 0..N {
        let (s, c) = fmath::sin_cos(2.0 * PI * part(i));
        let end = [6.0 * c, 6.0 * s + 3.0 * s.signum()];
        places.push((end, [c, s], 12.0 * PI / f64::from(N), 1.0 / 6.0));
        for x in [-1.0, 1.0] {
            let side = [6.0 * x, 6.0 * part(i) - 3.0];
            places.push((side, [x, 0.0], 6.0 / f64::from(N), 0.0));
        }
    }
    let bore = vec![
        line([6.0, -3.0], [6.0, 3.0]),
        arc([0.0, 3.0], 6.0, 0.0, PI),
        line([-6.0, 3.0], [-6.0, -3.0]),
        arc([0.0, -3.0], 6.0, PI, PI),
    ];
    let picks = [[6.0, 0.0], [0.0, 9.0], [-6.0, 0.0], [0.0, -9.0]];
    bored("slot", bore, &picks, &places, &[2.1, 2.9]);
}
