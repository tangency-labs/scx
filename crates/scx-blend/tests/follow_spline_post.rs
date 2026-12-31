// Written for solidcorex. Apache-2.0.
//! A round or chamfer of a plate's edge that ends on an upright wall as high as the plate, carried on
//! (row `PF13022`, issue #3751): the same body whether the wall is written as the cylinder it is or as a
//! spline surface, with no surface read as another kind.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, SurfaceExtension, blend_with};
use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::nurbs_segments;
use scx_surface::blend::Section;

use crate::sc::{block, common, cut, edge_at, extrude_xy, frame, mm, sound, union, vol, with_cx};

const TALL: f64 = 30.0;

/// What stands at the plate's start, its top level with the plate's.
#[derive(Debug, Clone, Copy)]
enum Wall {
    /// A cylinder of radius 8 about (-2.5, 6), its seam at this angle.
    Round(f64),
    /// A closed cubic spline of eight spans whose bend changes all along it, begun at this one of its
    /// knots: no cylinder.
    Oval(usize),
    /// A cylinder leaning along the plate by this slope.
    Leaning(f64),
    /// The hollow side of a cylinder of radius 10 about (12, 6), its seam at this angle.
    Hollow(f64),
}

/// The oval's control points, one a knot.
const OVAL: [[f64; 2]; 8] = [
    [6.6, 5.0],
    [3.5, 13.0],
    [-3.0, 15.5],
    [-9.0, 12.0],
    [-11.0, 5.0],
    [-8.0, -2.5],
    [-2.0, -4.5],
    [4.4, -2.0],
];

/// The oval as one curve from its knot `from`: a uniform cubic spline, its end knots repeated.
fn oval(from: usize) -> NurbsCurve<2> {
    let c = |i: usize| OVAL[(from + i) % 8];
    let mix = |w: &[(f64, [f64; 2])]| {
        let sum = |k: usize| w.iter().map(|(w, p)| w * p[k]).sum::<f64>();
        [sum(0), sum(1)]
    };
    let sixth = 1.0 / 6.0;
    let end = mix(&[(sixth, c(0)), (4.0 * sixth, c(1)), (sixth, c(2))]);
    let mut points = vec![end, mix(&[(2.0 / 3.0, c(1)), (1.0 / 3.0, c(2))])];
    points.extend((2..9).map(c));
    points.push(mix(&[(1.0 / 3.0, c(8)), (2.0 / 3.0, c(9))]));
    points.push(end);
    let mut knots = vec![0.0; 3];
    knots.extend((0..=8).map(f64::from));
    knots.extend([8.0; 3]);
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
}

impl Wall {
    /// The wall and the plate to x = 22.5, joined.
    fn body(self) -> Brep {
        let up = [0.0, 0.0, 1.0];
        let turned = |a: f64| [fmath::cos(a), fmath::sin(a), 0.0];
        let made = |f, r, h| with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body);
        let (post, from) = match self {
            Self::Round(a) => (
                made(frame([-2.5, 6.0, 0.0], up, turned(a)), 8.0, TALL),
                -2.5,
            ),
            Self::Oval(from) => {
                let outline = nurbs_segments(&oval(from)).unwrap();
                (extrude_xy(outline, Vec::new(), 0.0, TALL), -2.5)
            }
            Self::Leaning(k) => {
                let long = (1.0 + k * k).sqrt();
                let f = frame(
                    [-2.5 - 10.0 * k, 6.0, -10.0],
                    [k, 0.0, 1.0],
                    [0.0, 1.0, 0.0],
                );
                let slab = block([-60.0, -60.0, 0.0], [120.0, 120.0, TALL]);
                (common(&made(f, 8.0, 50.0 * long), &slab), -2.5)
            }
            Self::Hollow(a) => {
                let bore = made(frame([12.0, 6.0, -5.0], up, turned(a)), 10.0, 40.0);
                (
                    cut(&block([-8.0, -3.0, 0.0], [14.0, 18.0, TALL]), &bore),
                    0.5,
                )
            }
        };
        union(&block([from, 0.0, 0.0], [22.5 - from, 12.0, TALL]), &post)
    }

    /// How far along the plate it reaches.
    fn reach(self, y: f64, z: f64) -> f64 {
        let half = |r: f64| (r * r - (y - 6.0) * (y - 6.0)).sqrt();
        match self {
            Self::Round(_) => half(8.0) - 2.5,
            Self::Leaning(k) => half(8.0) * (1.0 + k * k).sqrt() - 2.5 + k * z,
            Self::Hollow(_) => 12.0 - half(10.0),
            Self::Oval(_) => {
                // the two spans that face the plate, y rising along them
                let c = oval(5);
                let at = |t: f64| c.point(t, Approach::Above).unwrap();
                let (mut lo, mut hi) = (0.5, 3.9);
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if at(mid)[1] < y { lo = mid } else { hi = mid }
                }
                at(lo)[0]
            }
        }
    }
}

/// What the blend takes of the plate's edge at `y`: how far the plate goes on past the wall, over the
/// section, by Gauss's rule of eight points on 60 strips across and one down.
fn taken(wall: Wall, y: f64, d: f64, round: bool) -> f64 {
    const G: [(f64, f64); 4] = [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
    ];
    let gauss = |f: &dyn Fn(f64) -> f64, a: f64, b: f64| {
        let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
        h * G
            .iter()
            .map(|&(x, w)| w * (f(m - h * x) + f(m + h * x)))
            .sum::<f64>()
    };
    let across = |s: f64| {
        let w = d * s * s;
        let h = if round {
            d - (d * d - (d - w) * (d - w)).sqrt()
        } else {
            d - w
        };
        let at = (y - w).abs();
        let down = |rise: f64| 22.5 - wall.reach(at, TALL - rise);
        2.0 * d * s * gauss(&down, 0.0, h)
    };
    (0..60)
        .map(|i| gauss(&across, f64::from(i) / 60.0, f64::from(i + 1) / 60.0))
        .sum()
}

/// Every blend of `sizes` at both long edges of the plate, on the part as made and with every face and
/// edge a spline, no spline read as a simpler shape: sound, and the volume of the integral.
fn ends_on(wall: Wall, sizes: &[(f64, bool)], as_made: bool) {
    let made = wall.body();
    let twin = scx_bodyq::nurbs_twin(&made, &[]).unwrap().body;
    let mut forms = vec![("splines", &twin)];
    if as_made {
        forms.push(("as made", &made));
    }
    for y in [0.0, 12.0] {
        for &(d, round) in sizes {
            let truth = taken(wall, y, d, round);
            let (size, section) = if round {
                (Size::Radius(mm(d)), Section::Circle)
            } else {
                (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
            };
            for proofs in [Proofs::Sample, Proofs::Prove] {
                for &(form, b) in &forms {
                    let case = format!("{wall:?} y {y} size {d} round {round} {proofs:?} {form}");
                    let ask = BlendAsk {
                        edges: vec![edge_at(b, [14.0, y, TALL])],
                        size: size.clone(),
                        section,
                    };
                    let doc = scx_brep::Document::default();
                    let settings = Settings::new()
                        .with_proofs(proofs)
                        .with_geometry_promotion_disabled(true);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let opts = BlendOptions {
                        surface_extension: SurfaceExtension::Follow,
                        ..BlendOptions::default()
                    };
                    let done = blend_with(b, core::slice::from_ref(&ask), &opts, &mut cx);
                    let out = done.unwrap_or_else(|e| panic!("{case}: {e:?}")).done.body;
                    sound(&case, &out);
                    let took = vol(b) - vol(&out);
                    assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
                }
            }
        }
    }
}

const ROUNDS: [(f64, bool); 6] = [
    (1.0, true),
    (3.0, true),
    (4.0, true),
    (5.0, true),
    (6.0, true),
    (8.0, true),
];

#[test]
fn a_round_follows_a_level_cylinder_written_as_a_spline() {
    for seam in [0.0, 0.6131, 1.1] {
        ends_on(Wall::Round(seam), &ROUNDS, true);
    }
}

#[test]
fn a_round_follows_a_level_cylinder_with_its_seam_elsewhere() {
    for seam in [1.226, 2.4, 3.3, 5.0] {
        ends_on(Wall::Round(seam), &ROUNDS, true);
    }
}

#[test]
fn a_blend_follows_a_spline_that_is_no_cylinder() {
    let sizes = [
        (1.0, true),
        (3.0, true),
        (5.0, true),
        (3.0, false),
        (5.0, false),
    ];
    for from in [3, 6] {
        ends_on(Wall::Oval(from), &sizes, false);
    }
}

#[test]
fn a_round_follows_a_leaning_cylinder_written_as_a_spline() {
    for lean in [0.1, -0.1] {
        ends_on(Wall::Leaning(lean), &ROUNDS[..5], true);
    }
}

#[test]
fn a_blend_follows_the_hollow_side_of_a_cylinder_written_as_a_spline() {
    let sizes = [
        (1.0, true),
        (5.0, true),
        (8.0, true),
        (3.0, false),
        (5.0, false),
    ];
    for seam in [0.0, 2.4] {
        ends_on(Wall::Hollow(seam), &sizes, true);
    }
}
