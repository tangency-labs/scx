// Written for solidcorex. Apache-2.0.
//! Shells of the pin's c32 move (row PF8954): plates and blocks less boxes and round holes,
//! each shelled volume worked out here from the section, layer by layer.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    clippy::type_complexity
)]

use core::f64::consts::PI;

use scx_brep::{Brep, Document, FaceId};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{OffsetError, OffsetUnsupported};

use crate::sc_b11::{
    at, block, chamfer, cut, cylinder, extrude_xy, face_at, fillet, frame, inside, mm, polygon,
    shelled, sound, sphere, union, vol, with_cx,
};

/// The outline of a cut across z.
#[derive(Clone, Copy, Debug)]
enum Shape {
    Rect([f64; 2], [f64; 2]),
    Disc([f64; 2], f64),
}

/// A cut from a block: its outline and the heights it runs between.
#[derive(Clone, Copy, Debug)]
struct Cut(Shape, f64, f64);

use Shape::{Disc, Rect};

impl Shape {
    fn grown(self, t: f64) -> Self {
        match self {
            Rect(lo, hi) => Rect([lo[0] - t, lo[1] - t], [hi[0] + t, hi[1] + t]),
            Disc(c, r) => Disc(c, r + t),
        }
    }

    /// The part of the line at `x` it covers.
    fn chord(self, x: f64) -> Option<[f64; 2]> {
        match self {
            Rect(lo, hi) => (x > lo[0] && x < hi[0]).then_some([lo[1], hi[1]]),
            Disc(c, r) => {
                let s = r * r - fmath::powi(x - c[0], 2);
                (s > 0.0).then(|| [c[1] - s.sqrt(), c[1] + s.sqrt()])
            }
        }
    }

    fn holds(self, p: [f64; 2]) -> bool {
        self.chord(p[0]).is_some_and(|[a, b]| p[1] > a && p[1] < b)
    }

    /// The x where its outline has a corner, an end, or crosses a corner's height or a circle of `o`.
    fn breaks(self, o: Self, at: &mut Vec<f64>) {
        match (self, o) {
            (Rect(lo, hi), _) => at.extend([lo[0], hi[0]]),
            (Disc(c, r), Rect(lo, hi)) => {
                at.extend([c[0] - r, c[0] + r]);
                for y in [lo[1], hi[1]] {
                    let s = r * r - fmath::powi(y - c[1], 2);
                    if s > 0.0 {
                        at.extend([c[0] - s.sqrt(), c[0] + s.sqrt()]);
                    }
                }
            }
            (Disc(a, r), Disc(b, q)) => {
                at.extend([a[0] - r, a[0] + r]);
                let v = [b[0] - a[0], b[1] - a[1]];
                let d = fmath::hypot(v[0], v[1]);
                if d > (r - q).abs() && d < r + q {
                    let along = (d * d + r * r - q * q) / (2.0 * d);
                    let off = (r * r - along * along).sqrt();
                    for s in [-off, off] {
                        at.push(a[0] + (v[0] * along - v[1] * s) / d);
                    }
                }
            }
        }
    }
}

/// The area of the rectangle `lo` to `hi` outside every one of `cuts`: the length left at x,
/// by Simpson's rule in the angle that takes the circles' ends smoothly, between every x where the
/// outlines change.
fn left(lo: [f64; 2], hi: [f64; 2], cuts: &[Shape]) -> f64 {
    let whole = Rect(lo, hi);
    let mut at = vec![lo[0], hi[0]];
    for a in cuts {
        a.breaks(whole, &mut at);
        for b in cuts {
            a.breaks(*b, &mut at);
        }
    }
    at.retain(|x| *x >= lo[0] && *x <= hi[0]);
    at.sort_by(f64::total_cmp);
    let free = |x: f64| {
        let mut on: Vec<[f64; 2]> = cuts.iter().filter_map(|c| c.chord(x)).collect();
        on.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let (mut y, mut sum) = (lo[1], 0.0);
        for [a, b] in on {
            sum += (a.min(hi[1]) - y).max(0.0);
            y = y.max(b);
        }
        sum + (hi[1] - y).max(0.0)
    };
    let n = 200;
    at.windows(2)
        .filter(|w| w[1] - w[0] > 1e-12)
        .map(|w| {
            let (mid, half) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
            let step = PI / f64::from(n);
            (1..n)
                .map(|i| {
                    let q = step * f64::from(i);
                    let weight = if i % 2 == 1 { 4.0 } else { 2.0 };
                    weight * half * fmath::sin(q) * free(mid - half * fmath::cos(q))
                })
                .sum::<f64>()
                * step
                / 3.0
        })
        .sum()
}

/// The block `lo` to `hi` less `cuts`, layer by layer.
fn left_of(lo: [f64; 3], hi: [f64; 3], cuts: &[Cut]) -> f64 {
    let mut z: Vec<f64> = cuts.iter().flat_map(|c| [c.1, c.2]).collect();
    z.extend([lo[2], hi[2]]);
    z.retain(|z| *z >= lo[2] && *z <= hi[2]);
    z.sort_by(f64::total_cmp);
    z.windows(2)
        .filter(|w| w[1] - w[0] > 1e-12)
        .map(|w| {
            let m = 0.5 * (w[0] + w[1]);
            let on: Vec<Shape> = cuts
                .iter()
                .filter(|c| c.1 < m && m < c.2)
                .map(|c| c.0)
                .collect();
            (w[1] - w[0]) * left([lo[0], lo[1]], [hi[0], hi[1]], &on)
        })
        .sum()
}

/// A block less cuts.
#[derive(Clone, Debug)]
struct Part {
    lo: [f64; 3],
    hi: [f64; 3],
    cuts: Vec<Cut>,
}

impl Part {
    fn body(&self) -> Brep {
        let size = |lo: [f64; 3], hi: [f64; 3]| [0, 1, 2].map(|i| hi[i] - lo[i]);
        let mut b = block(self.lo, size(self.lo, self.hi));
        for Cut(shape, z0, z1) in &self.cuts {
            let tool = match *shape {
                Rect(lo, hi) => {
                    let (lo, hi) = ([lo[0], lo[1], *z0], [hi[0], hi[1], *z1]);
                    block(lo, size(lo, hi))
                }
                Disc(c, r) => cylinder([c[0], c[1], *z0], [0.0, 0.0, 1.0], r, z1 - z0),
            };
            b = cut(&b, &tool);
        }
        b
    }

    /// What is left shelled `t` with the top open, or closed.
    fn shell(&self, t: f64, open: bool) -> f64 {
        let grown: Vec<Cut> = self
            .cuts
            .iter()
            .map(|c| Cut(c.0.grown(t), c.1 - t, c.2 + t))
            .collect();
        // a corner another cut takes away leaves no corner to grow
        let grown: Vec<Cut> = grown
            .into_iter()
            .zip(&self.cuts)
            .enumerate()
            .flat_map(|(i, (g, c))| {
                let (Rect(glo, ghi), Rect(lo, hi)) = (g.0, c.0) else {
                    return vec![g];
                };
                let mut out = vec![
                    Cut(Rect([glo[0], lo[1]], [ghi[0], hi[1]]), g.1, g.2),
                    Cut(Rect([lo[0], glo[1]], [hi[0], ghi[1]]), g.1, g.2),
                ];
                for (x, a) in [(lo[0], glo[0]), (hi[0], ghi[0])] {
                    for (y, b) in [(lo[1], glo[1]), (hi[1], ghi[1])] {
                        let gone = self.cuts.iter().enumerate().any(|(j, o)| {
                            j != i && o.1 <= c.1 && o.2 >= c.2 && o.0.grown(-1e-9).holds([x, y])
                        });
                        if !gone {
                            let square = Rect([x.min(a), y.min(b)], [x.max(a), y.max(b)]);
                            out.push(Cut(square, g.1, g.2));
                        }
                    }
                }
                out
            })
            .collect();
        let lo = self.lo.map(|x| x + t);
        let mut hi = self.hi.map(|x| x - t);
        if open {
            hi[2] = self.hi[2];
        }
        left_of(self.lo, self.hi, &self.cuts) - left_of(lo, hi, &grown)
    }
}

/// `b` shelled `t` with the faces at `open` left open is a sound solid of the volume `want`.
#[track_caller]
fn builds(name: &str, b: &Brep, open: &[[f64; 3]], t: f64, want: f64) {
    let made = shelled(b, open, t).unwrap_or_else(|e| panic!("{name}, wall {t}: {e:?}"));
    let got = vol(&made);
    assert!(
        (got - want).abs() <= 1e-8 * want,
        "{name}, wall {t}: {got} against {want}"
    );
    sound(name, &made);
}

fn part(lo: [f64; 3], hi: [f64; 3], cuts: &[Cut]) -> Part {
    Part {
        lo,
        hi,
        cuts: cuts.to_vec(),
    }
}

/// Pins, feet and a dome thinner than two walls stay solid on a block with another face open
/// (the pin's #38087): what lies in the wall of its own sides is wall whatever is open elsewhere.
#[test]
fn features_thinner_than_the_wall_stay_solid_beside_an_open_face() {
    let base = || block([0.0; 3], [30.0, 20.0, 10.0]);
    let pins = |at: &[[f64; 2]]| {
        at.iter().fold(base(), |b, &[x, y]| {
            union(&b, &cylinder([x, y, 10.0], [0.0, 0.0, 1.0], 1.25, 5.0))
        })
    };
    let pin = PI * 1.25 * 1.25 * 5.0;
    let below = |t: f64| 6000.0 - (30.0 - 2.0 * t) * (20.0 - 2.0 * t) * (10.0 - t);
    let (bottom, side) = ([15.0, 10.0, 0.0], [0.0, 10.0, 5.0]);
    let one = pins(&[[15.0, 10.0]]);
    for t in [1.25, 2.0] {
        builds("a pin", &one, &[bottom], t, below(t) + pin);
    }
    let feet = pins(&[[4.0, 4.0], [26.0, 4.0], [4.0, 16.0], [26.0, 16.0]]);
    let solid = 6000.0 + 4.0 * pin;
    builds("feet", &feet, &[bottom], 2.0, below(2.0) + 4.0 * pin);
    builds(
        "feet, a side open",
        &feet,
        &[side],
        2.0,
        solid - 28.0 * 16.0 * 6.0,
    );
    builds(
        "feet, two open",
        &feet,
        &[bottom, side],
        2.0,
        solid - 28.0 * 16.0 * 8.0,
    );
    let dome = union(&base(), &sphere([15.0, 10.0, 10.0], 1.5));
    builds("a dome", &dome, &[bottom], 2.0, below(2.0) + 2.25 * PI);
    // the pin on the face that is opened stands on no wall
    let on_the_open = shelled(&one, &[[2.0, 2.0, 10.0]], 2.0);
    assert!(
        matches!(on_the_open, Err(OffsetError::WallTooThin { .. })),
        "{on_the_open:?}"
    );
}

/// Plates with a round hole that runs into a rectangular one near its next side, each with the wall
/// at which the hole's grown circle comes back out past that side, or nearly.
fn holed() -> Vec<(&'static str, Part, f64)> {
    let q = |x0: f64, y0: f64, x1: f64, y1: f64| Rect([x0, y0], [x1, y1]);
    let plate = |h: f64, y1: f64| ([-35.0, -35.0, 0.0], [35.0, y1, h]);
    let mut all = Vec::new();
    let mut add = |name, (lo, hi): ([f64; 3], [f64; 3]), cuts: &[(Shape, f64)], t| {
        let cuts: Vec<Cut> = cuts.iter().map(|&(s, z)| Cut(s, z, hi[2] + 2.0)).collect();
        all.push((name, part(lo, hi, &cuts), t));
    };
    let u = -1.0;
    add(
        "past the side",
        plate(9.0, 35.0),
        &[(Disc([-1.8, 3.3], 3.0), u), (q(0.0, 0.0, 7.0, 6.0), u)],
        4.1,
    );
    add(
        "side past the hole",
        plate(9.0, 35.0),
        &[(Disc([-1.8, 3.3], 3.0), u), (q(0.0, 0.0, 7.0, 6.5), u)],
        4.1,
    );
    let sixty = ([0.0; 3], [60.0, 50.0, 15.0]);
    let slot = (q(20.0, 15.0, 40.0, 35.0), u);
    add(
        "two sides",
        sixty,
        &[slot, (Disc([25.0, 30.0], 6.0), u)],
        3.0,
    );
    add(
        "off the side",
        sixty,
        &[slot, (Disc([18.5, 31.0], 4.1), u)],
        4.0,
    );
    let c = [
        (q(0.0, 0.0, 5.8, 13.27), u),
        (Disc([-0.66, 11.24], 2.06), u),
    ];
    add("in the plate's wall", plate(9.0, 18.17), &c, 3.0);
    add("half in the plate's wall", plate(9.0, 19.29), &c, 3.0);
    add(
        "in a second hole's wall",
        plate(9.0, 35.0),
        &[
            (q(0.0, 0.0, 8.281, 5.4), u),
            (Disc([-1.52, 3.04], 2.7), u),
            (Disc([-3.61, 10.5], 2.876), u),
        ],
        4.59,
    );
    add(
        "from another side",
        ([0.0; 3], [60.0, 50.0, 20.954]),
        &[
            (q(19.764, 17.254, 29.093, 21.41), u),
            (q(13.295, 17.254, 29.093, 20.733), u),
            (Disc([25.672, 15.699], 6.767), u),
        ],
        3.565,
    );
    for (name, depth) in [("blind", 6.78), ("shallow blind", 5.0)] {
        add(
            name,
            plate(14.1, 35.0),
            &[
                (q(0.0, 0.0, 11.241, 10.829), u),
                (Disc([-1.64, 9.06], 2.0), u),
                (Disc([-4.71, 19.62], 2.8), 14.1 - depth),
            ],
            4.3,
        );
    }
    add(
        "stepped pocket",
        ([0.0; 3], [60.0, 50.0, 19.403]),
        &[
            (q(18.354, 16.972, 22.655, 24.794), 8.898),
            (q(14.099, 16.972, 22.655, 23.638), 8.898),
            (Disc([22.615, 21.553], 4.47), u),
        ],
        1.146,
    );
    add(
        "inside a pocket",
        plate(7.7, 13.94),
        &[
            (q(0.0, 0.0, 9.044, 10.08), u),
            (q(-6.12, 5.6, 0.5, 10.67), u),
            (Disc([-1.08, 8.38], 2.32), u),
        ],
        2.5,
    );
    add(
        "at a pocket's corner",
        plate(15.8, 22.02),
        &[
            (q(0.0, 0.0, 4.47, 11.4), u),
            (q(-7.6, 2.0, 0.302, 12.34), u),
            (Disc([-2.57, 8.85], 3.7), u),
        ],
        5.097,
    );
    all
}

/// `made`, the shell of `b` by `t`, has material wherever `b` has it, all round each round hole of
/// `p` at 0.96 of the wall from it, near its top and at its middle.
#[track_caller]
fn walled(name: &str, p: &Part, b: &Brep, made: &Brep, t: f64) {
    for Cut(shape, low, _) in &p.cuts {
        let Disc(c, r) = *shape else { continue };
        let (top, low) = (p.hi[2], low.max(p.lo[2]));
        for z in [0.5 * (low + top), top - 0.01] {
            for i in 0..90 {
                let q = 2.0 * PI * (f64::from(i) + 0.37) / 90.0;
                let far = r + 0.96 * t;
                let w = [c[0] + far * fmath::cos(q), c[1] + far * fmath::sin(q), z];
                let in_block = (0..2).all(|k| p.lo[k] < w[k] && w[k] < p.hi[k]);
                assert!(
                    !in_block || !inside(b, w) || inside(made, w),
                    "{name}, wall {t}: no wall at {w:?}"
                );
            }
        }
    }
}

/// A round hole runs into a side of a rectangular one, and its circle, grown by the wall, crosses
/// the next side's moved line past the corner (the pin's #37947): the second piece of its wall is
/// there. no edge leads to
/// it. The pin refuses four of these (past the side, off the side, half in the plate's wall, the shallow
/// blind hole); each is built here with all of its wall. It came out up to 4 mm3 short with no word.
#[test]
fn a_hole_that_comes_back_out_keeps_the_whole_wall() {
    for (name, p, own) in holed() {
        let b = p.body();
        let open = [p.lo[0] + 0.3, p.lo[1] + 0.3, p.hi[2]];
        // the second hole's plate is refused between about half and two thirds of its wall
        for t in [0.35 * own, own, 1.25 * own] {
            if t < 0.95 * p.hi[2] {
                builds(name, &b, &[open], t, p.shell(t, true));
                walled(name, &p, &b, &shelled(&b, &[open], t).unwrap(), t);
            }
        }
    }
}

/// The images of the axes under no turn, and under a turn about x by the angle of 3-4-5.
const TURNS: [[[f64; 3]; 3]; 2] = [
    [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    [[1.0, 0.0, 0.0], [0.0, 0.8, -0.6], [0.0, 0.6, 0.8]],
];

/// `b` with its axes turned to `to`, and where a point goes.
fn turned(b: &Brep, to: [[f64; 3]; 3]) -> (Brep, impl Fn([f64; 3]) -> [f64; 3] + use<>) {
    let [x, y, z] = to.map(|a| Vec3::new(a[0], a[1], a[2]));
    let doc = Document::with_resolution(b.resolution());
    let mut d = b.edit();
    d.transform(&Affine::from_axes(x, y, z, Point3::ORIGIN), &doc)
        .unwrap();
    let moved = d.finish(&doc).map(|(b, _)| b).unwrap();
    let place = move |q: [f64; 3]| {
        let p = Point3::ORIGIN + x * q[0] + y * q[1] + z * q[2];
        [p.x, p.y, p.z]
    };
    (moved, place)
}

/// The first plate with some of its round hole filled: from below, up to four heights, and by a block
/// beside the empty rest of it over all the plate's height, of five widths. The piece of the hole's wall past the
/// pocket's next side is missing where the hole stays empty (a point of it 3.96 from the
/// hole's face, the wall 4.1), so the shell is refused by the hole's name, however the body lies.
/// The wall came out thin there with no word.
#[test]
fn a_partly_filled_hole_is_refused_where_its_wall_comes_back_out() {
    let (_, p, t) = holed().remove(0);
    let below = [2.7, 6.99, 7.5, 8.0].map(|h| ([-5.8, -0.7, 0.0], [4.0, 8.0, h], 8.75));
    let beside = [0.75, 1.0, 2.0, 3.0, 4.0].map(|y| ([-6.0, -1.0, 0.0], [5.9, 1.0 + y, 9.0], 7.0));
    let mut others = Vec::new();
    for (at, size, h) in below.into_iter().chain(beside) {
        for to in TURNS {
            let (b, place) = turned(&union(&p.body(), &block(at, size)), to);
            let name = format!("{size:?} turned {to:?}");
            // stock, and empty 3.96 from it
            assert!(inside(&b, place([-1.7, 10.25, h])), "{name}");
            assert!(!inside(&b, place([-1.7, 6.29, h])), "{name}");
            let hole = face_at(&b, place([-1.8, 6.3, h]));
            match shelled(&b, &[place([-34.7, -34.7, 9.0])], t) {
                Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                    faces,
                    cause: None,
                })) if faces.contains(&hole) => {}
                other => others.push(format!("{name}: {other:?}")),
            }
        }
    }
    assert!(others.is_empty(), "{others:#?}");
}

/// A bar 20 long over a lip 0.25 wide and 2.4 high, its side above the lip leaning by the slope `s`
/// from there to the top at 5, between two end blocks.
fn leaning_lip(s: f64) -> Brep {
    let side = polygon(&[
        [0.0, 0.0],
        [3.0, 0.0],
        [3.0, 5.0],
        [0.25 + 2.6 * s, 5.0],
        [0.25, 2.4],
        [0.0, 2.4],
    ]);
    [-4.0, 20.0]
        .iter()
        .fold(extrude_xy(side, 0.0, 20.0), |b, &z| {
            union(&b, &block([0.0, 0.0, z], [3.0, 8.0, 4.0]))
        })
}

/// A lip under an open side that leans by the slope `s`, either way: the wall 0.4 is thicker than
/// the lip, 0.25, and its line crosses the opening's far past the body, so the lip's top turns
/// over. With no slope the shell is whole, its wall 0.4 up to the lip's top (row `PF13047`): the stock less the cavity
/// between the opening and the inset sides, by hand. With one it is that or refused by the lip's name or an end
/// block's, never thin.
#[test]
fn a_lip_beside_a_leaning_opening_shells_at_any_small_slope() {
    let t = 0.4;
    for s in [
        0.0, 9e-9, 1.1e-8, -1.1e-8, 1e-5, -1e-5, 1e-3, -1e-3, 0.02, -0.02,
    ] {
        let b = leaning_lip(s);
        let stock = 479.0 - 20.0 * s * 2.6 * 2.6 / 2.0;
        let cavity = (3.0 - 2.0 * t) * (28.0 - 2.0 * t) * (5.0 - 2.0 * t)
            + 2.0 * (3.0 - 2.0 * t) * (4.0 - 2.0 * t) * 3.0
            + 20.0 * ((t - 0.25) * (2.6 - t) - 0.5 * s * (2.6 - t) * (2.6 - t));
        for to in TURNS {
            let (b, place) = turned(&b, to);
            let open = [place([0.25 + 1.6 * s, 4.0, 10.0])];
            match shelled(&b, &open, t) {
                Err(OffsetError::FaceCloses { largest, .. }) if s != 0.0 => {
                    assert!(largest.mm() < 0.26, "lip {s}: {largest:?}");
                    continue;
                }
                made => drop(made.unwrap()),
            }
            builds(
                &format!("lip {s} turned {to:?}"),
                &b,
                &open,
                t,
                stock - cavity,
            );
            let made = shelled(&b, &open, t).unwrap();
            // the wall is whole up to the lip's top
            assert!(inside(&made, place([0.39, 2.3, 10.0])), "lip {s}");
            assert!(inside(&made, place([0.39, 1.9, 10.0])), "lip {s}");
            assert!(!inside(&made, place([0.41, 1.9, 10.0])), "lip {s}");
        }
    }
}

/// The same bar leaning more: from the slope 0.15 / 2.2 the wall's line crosses the opening's inside the
/// cavity, and the lip's side wall must not come out thinner than the lip. The wall's inset ends on
/// the opening, or, where the lip's side and the opening meet below the bar, the shell is refused
/// with the largest wall that leaves the lip's top a width.
#[test]
fn a_lip_beside_an_opening_that_leans_more_ends_its_wall_on_it_or_is_refused() {
    let t = 0.4;
    for s in [0.07, 0.08, 0.1, 0.2, 0.4, 0.6] {
        for to in TURNS {
            let b = leaning_lip(s);
            let (b, place) = turned(&b, to);
            let open = [place([0.25 + 1.6 * s, 4.0, 10.0])];
            if s > 0.15 {
                // the inset box less what lies past the opening's plane above the crossing
                let up = 4.6 - (2.4 + 0.15 / s);
                let cavity = (3.0 - 2.0 * t) * (28.0 - 2.0 * t) * (5.0 - 2.0 * t)
                    + 2.0 * (3.0 - 2.0 * t) * (4.0 - 2.0 * t) * 3.0
                    - (20.0 + 2.0 * t) * s * up * up / 2.0;
                let stock = 479.0 - 20.0 * s * 2.6 * 2.6 / 2.0;
                builds(
                    &format!("lip {s} turned {to:?}"),
                    &b,
                    &open,
                    t,
                    stock - cavity,
                );
                continue;
            }
            let top = face_at(&b, place([0.1, 2.4, 10.0]));
            match shelled(&b, &open, t) {
                Err(OffsetError::FaceCloses { face, largest, .. }) => {
                    assert_eq!(face, top, "lip {s}");
                    assert!(
                        (largest.mm() - 0.25 / (1.0 + s)).abs() < 1e-9,
                        "{largest:?}"
                    );
                    let made = shelled(&b, &open, 0.99 * largest.mm()).unwrap();
                    sound("the largest wall", &made);
                }
                other => panic!("lip {s}: {other:?}"),
            }
        }
    }
}

/// A bar 6 wide with a lip on each side, both openings leaning, between two end blocks: the body, a
/// point of each opening and the lips' tops.
fn two_lips(left: f64, right: f64) -> (Brep, [[f64; 3]; 2], [[f64; 3]; 2]) {
    let side = polygon(&[
        [0.0, 0.0],
        [6.0, 0.0],
        [6.0, 2.4],
        [5.75, 2.4],
        [5.75 - 2.6 * right, 5.0],
        [0.25 + 2.6 * left, 5.0],
        [0.25, 2.4],
        [0.0, 2.4],
    ]);
    let b = [-4.0, 20.0]
        .iter()
        .fold(extrude_xy(side, 0.0, 20.0), |b, &z| {
            union(&b, &block([0.0, 0.0, z], [6.0, 8.0, 4.0]))
        });
    let open = [
        [0.25 + 1.6 * left, 4.0, 10.0],
        [5.75 - 1.6 * right, 4.0, 10.0],
    ];
    (b, open, [[0.1, 2.4, 10.0], [5.9, 2.4, 10.0]])
}

/// Two lips: by the slope 0.2 the wall's inset ends on the opening, by 0.08 the body does not close
/// without the lip's top. The refusal names the lip that fails, whichever side it is on; where
/// both fail, neither is known to be the one, and the deletion's own refusal stands. It may stand on
/// a turned body too, whose rounded normals need not be coplanar, but no other lip is named.
#[test]
fn of_two_lips_the_one_that_does_not_close_is_named() {
    for (left, right) in [(0.2, 0.08), (0.08, 0.2), (0.08, 0.07)] {
        for (i, to) in TURNS.into_iter().enumerate() {
            let (b, open, tops) = two_lips(left, right);
            let (b, place) = turned(&b, to);
            let tops = tops.map(|q| face_at(&b, place(q)));
            let made = shelled(&b, &open.map(&place), 0.4);
            let lone = [(left, tops[0]), (right, tops[1])]
                .into_iter()
                .filter(|(s, _)| *s < 0.15)
                .collect::<Vec<_>>();
            match (&made, lone.as_slice()) {
                (Err(OffsetError::FaceCloses { face, largest, .. }), [(s, top)]) => {
                    assert_eq!(face, top, "{left} {right}");
                    assert!((largest.mm() - 0.25 / (1.0 + s)).abs() < 1e-9);
                }
                (Err(OffsetError::Local(_)), [_, _]) => {}
                (Err(OffsetError::Local(_)), [_]) if i > 0 => {}
                _ => panic!("{left} {right} turned {to:?}: {made:?}"),
            }
        }
    }
}

/// The two lips over a floor that rises or falls along the bar, `y = 0.8 + 0.06 (z - 10)`. The side of
/// a lip by 0.2 and its opening meet at y = 1.15, over the floor at one end and under it at the
/// other, so that lip fails too beside one by 0.08, and none is named. By 0.25 they meet at 1.4,
/// where the floor ends, and the shell is built.
#[test]
fn of_two_lips_over_a_floor_tilted_along_them_none_is_named() {
    for tilt in [0.06, -0.06] {
        let below = polygon(&[
            [-5.0, -1.0],
            [25.0, -1.0],
            [25.0, 0.8 + 15.0 * tilt],
            [-5.0, 0.8 - 15.0 * tilt],
        ]);
        let below = extrude_xy(below, -7.0, 1.0);
        let along = [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]];
        let (below, _) = turned(&below, along);
        for (left, right) in [(0.2, 0.08), (0.08, 0.2), (0.2, 0.2), (0.25, 0.25)] {
            let (b, open, _) = two_lips(left, right);
            let b = cut(&b, &below);
            let name = format!("lips {left} {right}, floor {tilt}");
            if left < 0.25 {
                let made = shelled(&b, &open, 0.4);
                assert!(
                    matches!(made, Err(OffsetError::Local(_))),
                    "{name}: {made:?}"
                );
                continue;
            }
            // the floor's mean height is 0.8, that of its inset 0.4 / cos more; at the low end it
            // passes under the bar's own bottom, and its inset under the bottom's
            let under = |depth: f64| 0.5 * depth * depth / 0.06;
            let up = 0.4 * (1.0 + tilt * tilt).sqrt();
            let gone = 0.25 * 2.6 + 0.25 * 2.6 * 2.6 / 2.0;
            let stock = 20.0 * (30.0 - 2.0 * gone) + 2.0 * 6.0 * 8.0 * 4.0
                - 6.0 * (28.0 * 0.8 + under(0.06 * 14.0 - 0.8));
            let cavity = 5.2 * (27.2 * (4.6 - 0.8 - up) - under(0.06 * 13.6 - 0.4 - up))
                + 2.0 * 5.2 * 3.2 * 3.0
                - 2.0 * 20.8 * 0.25 * 1.6 * 1.6 / 2.0;
            builds(&name, &b, &open, 0.4, stock - cavity);
        }
    }
}

/// A lip under an open side, its own side along the opening, on a body turned in space: past the
/// lip's width the lip's top turns over and the shell is whole, the volume that of
/// `crossing_loops::a_lip_thinner_than_the_wall_turns_its_edges_and_its_top_over`.
#[test]
fn a_lip_along_its_opening_shells_past_its_width_when_turned() {
    let parts = [
        ([0.25, -4.0, 0.0], [2.75, 28.0, 5.0]),
        ([0.0, 0.0, 0.0], [0.25, 20.0, 2.4]),
        ([0.0, -4.0, 0.0], [3.0, 4.0, 8.0]),
        ([0.0, 20.0, 0.0], [3.0, 4.0, 8.0]),
    ]
    .map(|(at, size)| block(at, size));
    let b = parts[1..]
        .iter()
        .fold(parts[0].clone(), |b, p| union(&b, p));
    let (x, y, z) = (
        Vec3::new(0.6, 0.8, 0.0),
        Vec3::new(-0.224, 0.168, 0.96),
        Vec3::new(0.768, -0.576, 0.28),
    );
    let turn = Affine::from_axes(x, y, z, Point3::ORIGIN);
    let doc = Document::with_resolution(b.resolution());
    let mut d = b.edit();
    d.transform(&turn, &doc).unwrap();
    let b = d.finish(&doc).map(|(b, _)| b).unwrap();
    let q = Point3::ORIGIN + x * 0.25 + y * 10.0 + z * 4.0;
    for t in [0.3, 0.4, 0.5] {
        let cavity = (3.0 - 2.0 * t) * (28.0 - 2.0 * t) * (5.0 - 2.0 * t)
            + 2.0 * (3.0 - 2.0 * t) * (4.0 - 2.0 * t) * 3.0
            + (t - 0.25) * 20.0 * (2.6 - t);
        builds("turned lip", &b, &[[q.x, q.y, q.z]], t, 479.0 - cavity);
    }
}

/// The upper half's outline of a plate that narrows from `w` at `x0` to `f` at `x1` and runs to
/// `x2`, a closed polygon; its reflex corners at `x1`.
fn tapered([w, f, x0, x1, x2]: [f64; 5]) -> Vec<[f64; 2]> {
    vec![
        [0.0, -w],
        [x0, -w],
        [x1, -f],
        [x2, -f],
        [x2, f],
        [x1, f],
        [x0, w],
        [0.0, w],
    ]
}

/// The section of [`tapered`] moved in by `t`, open at its lower slanted side or not at all. At
/// each x the inside runs between the two sides' own insets: under the wide side's, and under the
/// taper's or the flat's, whichever is farther out. Where the plate's end is narrower than two walls
/// the two pass each other, and there is no inside.
fn tapered_cavity([w, f, x0, x1, x2]: [f64; 5], t: f64, open_low: bool) -> f64 {
    let len = fmath::hypot(x1 - x0, w - f);
    let edge = |x: f64, slant: f64| {
        let taper = f + (w - f) * (x1 - x) / (x1 - x0) - slant * len / (x1 - x0);
        (w - t).min(taper.max(f - t))
    };
    let n = 400_000;
    let step = (x2 - 2.0 * t) / f64::from(n);
    (0..n)
        .map(|i| {
            let x = t + (f64::from(i) + 0.5) * step;
            (edge(x, if open_low { 0.0 } else { t }) + edge(x, t)).max(0.0) * step
        })
        .sum()
}

/// A plate that narrows at a slant and ends in a flat `L` long, shelled open at one slant (the
/// pin's #37840). With `m` the taper's run for each unit across, the flat's inset runs backwards
/// past a wall of `L / (1 + m)`. The end's inset then ends on the open slant from a wall of `L` to
/// `(x2 - x0) / (1 + m)`, and between them the shell is refused, naming that largest wall. It cut into the wall
/// of the end, up to 187 mm3 short. Where the end is narrower than two walls (the last plate) the
/// cavity stops before it, and every wall builds: 46825.584 at 5.
#[test]
fn a_wall_beside_a_slanted_opening_is_whole_or_refused() {
    for (g, h, walls) in [
        (
            [10.1466, 6.0341, 60.0, 63.5278, 65.317],
            21.3253,
            &[0.9, 0.97, 1.5, 2.0, 2.8, 2.9][..],
        ),
        (
            [10.5481, 5.3168, 60.0, 65.0559, 67.1275],
            23.8418,
            &[0.9, 2.0, 2.2, 3.5, 3.7766],
        ),
        ([10.0, 4.0, 60.0, 66.0, 67.0], 20.0, &[0.4, 1.8, 3.0, 4.0]),
        ([10.0, 4.0, 60.0, 66.0, 70.0], 20.0, &[1.9, 3.0]),
        ([20.0, 2.0, 60.0, 78.0, 87.0], 30.0, &[1.9, 3.0, 5.0, 6.0]),
    ] {
        let b = extrude_xy(polygon(&tapered(g)), 0.0, h);
        let [w, f, x0, x1, x2] = g;
        let m = (x1 - x0) / (w - f);
        let largest = (x2 - x1) / (1.0 + m);
        for &t in walls {
            for s in [-1.0, 1.0] {
                let open = [0.5 * (x0 + x1), s * 0.5 * (w + f), 0.5 * h];
                let name = format!("{g:?} open at side {s}");
                let on_the_opening = t > x2 - x1 && t < (x2 - x0) / (1.0 + m);
                if t < largest || on_the_opening || t > f {
                    let want = vol(&b) - (h - 2.0 * t) * tapered_cavity(g, t, true);
                    builds(&name, &b, &[open], t, want);
                    continue;
                }
                let flat = face_at(&b, [0.5 * (x1 + x2), s * f, 0.5 * h]);
                match shelled(&b, &[open], t) {
                    Err(OffsetError::FaceCloses {
                        face, largest: l, ..
                    }) => {
                        assert_eq!(face, flat, "{name}, wall {t}");
                        assert!((l.mm() - largest).abs() < 1e-9, "{name}, wall {t}: {l:?}");
                    }
                    other => panic!("{name}, wall {t}: {other:?}"),
                }
            }
        }
    }
}

/// The plate of a flat 1 or 4 long past a taper, shelled open at its top (the pin's #37451): where the
/// flat's inset runs backwards the cavity ends square at the end's.
#[test]
fn a_shell_thicker_than_a_flat_past_a_taper_ends_square() {
    for (x2, t) in [(67.0, 1.0), (67.0, 2.0), (67.0, 3.0), (70.0, 3.0)] {
        let g = [10.0, 4.0, 60.0, 66.0, x2];
        let b = extrude_xy(polygon(&tapered(g)), 0.0, 20.0);
        let want = vol(&b) - (20.0 - t) * tapered_cavity(g, t, false);
        builds("the flat past the taper", &b, &[[30.0, 0.0, 20.0]], t, want);
    }
}

/// What of `poly` lies left of the line from `a` to `b`, moved `t` to the left.
fn clip(poly: &[[f64; 2]], a: [f64; 2], b: [f64; 2], t: f64) -> Vec<[f64; 2]> {
    let d = [b[0] - a[0], b[1] - a[1]];
    let len = fmath::hypot(d[0], d[1]);
    let at = |p: [f64; 2]| ((p[1] - a[1]) * d[0] - (p[0] - a[0]) * d[1]) / len - t;
    let mut next = Vec::new();
    for (j, &p) in poly.iter().enumerate() {
        let q = poly[(j + 1) % poly.len()];
        let (u, v) = (at(p), at(q));
        if u >= 0.0 {
            next.push(p);
        }
        if (u >= 0.0) != (v >= 0.0) {
            let k = u / (u - v);
            next.push([p[0] + k * (q[0] - p[0]), p[1] + k * (q[1] - p[1])]);
        }
    }
    next
}

fn area(poly: &[[f64; 2]]) -> f64 {
    let m = poly.len();
    (0..m)
        .map(|i| 0.5 * (poly[i][0] * poly[(i + 1) % m][1] - poly[(i + 1) % m][0] * poly[i][1]))
        .sum()
}

/// A slot turned 3.4 degrees in the side of a small block (the pin's #38262): its long side, moved out,
/// ends 3.6e-4 short of the front face at a wall of 0.2.
#[test]
fn a_block_with_a_slot_turned_a_few_degrees_shells() {
    let given = [
        [0.905_693_9, -1.018_216_4],
        [0.765_279_8, 1.327_595_7],
        [-0.023_298_9, 1.112_864_3],
        [0.107_123_3, -1.066_016_7],
    ];
    let tool = extrude_xy(polygon(&given), 0.8, 1.0);
    let b = cut(&block([0.0; 3], [3.0, 2.4, 2.0]), &tool);
    // the slot's outline moved out by `t`, inside the rectangle from `lo` to `hi`
    let slot = |t: f64, lo: [f64; 2], hi: [f64; 2]| {
        let mut p = vec![lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]];
        for i in 0..4 {
            p = clip(&p, given[i], given[(i + 1) % 4], -t);
        }
        area(&p)
    };
    for t in [0.05, 0.19, 0.2, 0.21, 0.4] {
        let solid = 14.4 - 0.2 * slot(0.0, [0.0; 2], [3.0, 2.4]);
        let hollow = (3.0 - 2.0 * t) * (2.4 - 2.0 * t) * (2.0 - t)
            - (0.2 + 2.0 * t) * slot(t, [t; 2], [3.0 - t, 2.4 - t]);
        builds("the turned slot", &b, &[[1.5, 1.8, 0.0]], t, solid - hollow);
    }
}

fn drafted(b: &Brep, faces: &[FaceId], z: f64, degrees: f64) -> Brep {
    use scx_num::vector3d::{UnitVec3, Vec3};
    let plane = scx_surface::Plane::new(at([0.0, 0.0, z]));
    let up = UnitVec3::checked(Vec3::Z).unwrap();
    with_cx(|cx| {
        scx_offset::draft_faces(
            b,
            faces,
            &plane,
            up,
            scx_local::DraftAngle::FromPull(degrees.to_radians()),
            cx,
        )
    })
    .unwrap()
    .body
}

/// An L with sides leaning in 1 degree and a round of 3 on a bottom edge that ends at the inner
/// corner (the pin's #38004). The section inset by `t` is a square less the notch's, 23 a side at
/// every height; the round is a prism 23 long, of radius `3 - t` in the cavity.
#[test]
fn a_drafted_l_with_a_round_at_its_inner_corner_shells() {
    let at = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 17.0],
        [17.0, 17.0],
        [17.0, 40.0],
        [0.0, 40.0],
    ];
    let b = extrude_xy(polygon(&at), 0.0, 12.0);
    let sides: Vec<FaceId> = [
        [20.0, 0.0, 6.0],
        [40.0, 8.0, 6.0],
        [28.0, 17.0, 6.0],
        [17.0, 28.0, 6.0],
        [8.0, 40.0, 6.0],
        [0.0, 20.0, 6.0],
    ]
    .map(|p| face_at(&b, p))
    .to_vec();
    let b = drafted(&b, &sides, 0.0, 1.0);
    let b = fillet(&b, &[[28.0, 17.0, 0.0]], 3.0);
    let (s, h) = (fmath::tan(PI / 180.0), 1.0 / fmath::cos(PI / 180.0));
    let inset = |t: f64| {
        let cube = |z: f64| fmath::powi(40.0 - 2.0 * (s * z + t * h), 3);
        let r = (3.0 - t).max(0.0);
        let half = 45.5f64.to_radians();
        (cube(t) - cube(12.0)) / (6.0 * s)
            - 529.0 * (12.0 - t)
            - 23.0 * r * r * (fmath::tan(half) - half)
    };
    for t in [0.9, 1.3, 2.499, 2.501, 2.95, 3.5] {
        builds(
            "the drafted L",
            &b,
            &[[8.0, 8.0, 12.0]],
            t,
            inset(0.0) - inset(t),
        );
    }
}

fn turned_cylinder(at: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    let f = frame(
        at,
        [0.0, 0.0, 1.0],
        [fmath::cos(seam), fmath::sin(seam), 0.0],
    );
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
}

fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 2000;
    let h = (b - a) / f64::from(n);
    let mid: f64 = (1..n)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * f(a + f64::from(i) * h))
        .sum();
    (f(a) + f(b) + mid) * h / 3.0
}

/// A block with sides leaning 15 degrees and a hole that widens at 5 until it breaks out through one
/// of them (the pin's #37757), wherever the seams of the hole lie. The cavity is, at each height, a
/// rectangle less a disc.
#[test]
fn a_hole_widening_through_a_leaning_side_shells() {
    let tan = |d: f64| fmath::tan(d.to_radians());
    let cos = |d: f64| fmath::cos(d.to_radians());
    let slab = block([-54.0, -108.0, -46.36], [108.0, 216.0, 41.6]);
    let sides: Vec<FaceId> = [
        [-54.0, 0.0, -20.0],
        [54.0, 0.0, -20.0],
        [0.0, -108.0, -20.0],
        [0.0, 108.0, -20.0],
    ]
    .map(|p| face_at(&slab, p))
    .to_vec();
    let foot = 1.6383 + 41.275 * tan(5.0);
    let part = |seams: [f64; 2]| {
        let whole = union(
            &drafted(&slab, &sides, -4.76, -15.0),
            &block([-54.0, -108.0, -4.76], [108.0, 216.0, 4.76]),
        );
        let b = cut(
            &whole,
            &turned_cylinder([50.8, 0.0, -41.275], 1.6383, 41.275, seams[0].to_radians()),
        );
        let q = seams[1].to_radians();
        let f = frame(
            [50.8, 0.0, -45.72],
            [0.0, 0.0, 1.0],
            [fmath::cos(q), fmath::sin(q), 0.0],
        );
        let cone = with_cx(|cx| {
            scx_make::cone(&f, [mm(foot), mm(1.6383)], mm(41.275), cx)
                .unwrap()
                .body
        });
        cut(&b, &cone)
    };
    let hollow = |t: f64| {
        let side = |z: f64| (54.0 - t).min(54.0 + (z + 4.76) * tan(15.0) - t / cos(15.0));
        let hole = |z: f64| (1.6383 + t).max(1.6383 - (z + 4.445) * tan(5.0) + t / cos(5.0));
        let short = |r: f64, d: f64| {
            let d = d.clamp(-r, r);
            PI * r * r - r * r * fmath::acos(d / r) + d * (r * r - d * d).max(0.0).sqrt()
        };
        let mut z = vec![
            t - 46.36,
            0.0,
            -4.76 + t * (1.0 / cos(15.0) - 1.0) / tan(15.0),
            -4.445 + t * (1.0 / cos(5.0) - 1.0) / tan(5.0),
        ];
        z.sort_by(f64::total_cmp);
        for s in [1.0, -1.0] {
            let gap = |z: f64| side(z) - 50.8 - s * hole(z);
            for i in 0..3 {
                let (g, h) = (gap(z[i]), gap(z[i + 1]));
                if g * h < 0.0 {
                    z.push(z[i] + (z[i + 1] - z[i]) * g / (g - h));
                }
            }
        }
        z.sort_by(f64::total_cmp);
        z.windows(2)
            .filter(|w| w[1] - w[0] > 1e-12)
            .map(|w| {
                simpson(w[0], w[1], |z| {
                    4.0 * side(z) * (side(z) + 54.0) - short(hole(z), side(z) - 50.8)
                })
            })
            .sum::<f64>()
    };
    for (t, seams) in [
        (0.8, [0.0, 0.0]),
        (0.9, [180.0, 180.0]),
        (0.9, [40.0, 40.0]),
        (3.5, [0.0, 0.0]),
        (5.08, [180.0, 180.0]),
        (5.08, [90.0, 200.0]),
    ] {
        let b = part(seams);
        builds(
            "the widening hole",
            &b,
            &[[0.0; 3]],
            t,
            937_871.059_694_625_4 - hollow(t),
        );
    }
}

/// Three quarters of a disc of radius 30, 12.5 high, one rim chamfered 1, shelled closed (the
/// pin's #38090, its closed form).
#[test]
fn a_part_disc_with_a_chamfered_rim_shells() {
    use scx_planar::Region;
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let b = with_cx(|cx| {
        let outer = polygon(&[[0.0, 0.0], [0.0, -12.5], [30.0, -12.5], [30.0, 0.0]]);
        let region = Region::new(outer, vec![], cx.doc.resolution()).unwrap();
        let turn = scx_make::Turn::Partial {
            from: 0.0,
            to: 1.5 * PI,
        };
        scx_make::revolve(&region, &f, turn, cx).unwrap().body
    });
    let on = [
        30.0 * fmath::cos(0.75 * PI),
        30.0 * fmath::sin(0.75 * PI),
        0.0,
    ];
    builds(
        "the part disc",
        &chamfer(&b, &[on], 1.0),
        &[],
        1.0,
        6_261.787_510_372_669,
    );
}
