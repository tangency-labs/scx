// Written for solidcorex. Apache-2.0.
//! A weld bead with rounded tips (#3458): a triangular section run along a drawn curve, its size
//! shrinking toward the path at each end as a quarter ellipse down to a few percent, where a small
//! flat triangle closes it. Its long walls are straight across and cubic along the path. At a tip
//! the edges between them run almost square to the path, and the walls are far narrower than they
//! are along the rest of the bead.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The bead's geometry, not code under test.
#![allow(clippy::disallowed_methods)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Finding, Findings, Scope, Undecided, check};
use scx_curve::{Curve, Line};
use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace, spline_body};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

/// A bead by its plain numbers.
#[derive(Clone, Debug)]
struct Bead {
    /// The points its path is drawn through.
    through: Vec<[f64; 3]>,
    /// The section's legs, to the left of the path and up.
    legs: [f64; 2],
    /// How long each end shrinks over.
    taper: f64,
    /// Which ends shrink: the start, the far one.
    ends: [bool; 2],
    /// The size the shrinking stops at, as a share of the section's.
    tip: f64,
    /// The section turned about the path, in radians.
    lean: f64,
    /// Half the turn of the arc the sloping face swells out along, in radians (0 for a flat one).
    swell: f64,
}

/// The sloping wall's row of control points and weights across, for the `k`-th of the rows of the
/// three rails.
type Across<'a> = &'a dyn Fn(usize, [Vec3; 3]) -> Vec<(Vec3, f64)>;

/// Straight across.
fn flat(_: usize, [_, l, u]: [Vec3; 3]) -> Vec<(Vec3, f64)> {
    vec![(l, 1.0), (u, 1.0)]
}

/// An arc across that turns by `2 half`, outward, on legs in the ratio `legs`.
fn arc(half: f64, legs: [f64; 2], [c, l, u]: [Vec3; 3]) -> Vec<(Vec3, f64)> {
    let r = legs[1] / legs[0];
    let out = ((l - c) * r + (u - c) * (1.0 / r)) * (0.5 * half.tan());
    vec![(l, 1.0), ((l + u) * 0.5 + out, half.cos()), (u, 1.0)]
}

/// A cubic across that leaves one edge on the wrong side of the wall it shares it with and comes
/// back through that wall `at` of the way over: the wall on the flat leg, or the one on the upright
/// leg (`top`).
fn dipping(at: f64, top: bool, [c, l, u]: [Vec3; 3]) -> Vec<(Vec3, f64)> {
    let (from, to) = if top { (u, l) } else { (l, u) };
    let away = to - c;
    let down = at * (2.0 / 3.0 * (1.0 - at) + at / 3.0) / ((1.0 - at) * (1.0 - at));
    let mut row = vec![
        from,
        from + (c - from) * (1.0 / 3.0) - away * down,
        from + (c - from) * (2.0 / 3.0) + away * (2.0 / 3.0),
        to,
    ];
    if top {
        row.reverse();
    }
    row.into_iter().map(|q| (q, 1.0)).collect()
}

fn v(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

/// The centripetal Catmull-Rom curve through `pts`, its end tangents along the first and last
/// chords: each piece's cubic control points.
fn drawn(pts: &[[f64; 3]]) -> Vec<[Vec3; 4]> {
    let p: Vec<Vec3> = pts.iter().map(|&q| v(q)).collect();
    let n = p.len();
    let dt: Vec<f64> = (1..n).map(|i| (p[i] - p[i - 1]).length().sqrt()).collect();
    let slope = |i: usize| {
        if i == 0 {
            (p[1] - p[0]) * (1.0 / dt[0])
        } else if i == n - 1 {
            (p[i] - p[i - 1]) * (1.0 / dt[i - 1])
        } else {
            (p[i] - p[i - 1]) * (1.0 / dt[i - 1])
                - (p[i + 1] - p[i - 1]) * (1.0 / (dt[i - 1] + dt[i]))
                + (p[i + 1] - p[i]) * (1.0 / dt[i])
        }
    };
    (0..n - 1)
        .map(|i| {
            let h = dt[i] / 3.0;
            [
                p[i],
                p[i] + slope(i) * h,
                p[i + 1] - slope(i + 1) * h,
                p[i + 1],
            ]
        })
        .collect()
}

/// The point and the derivative of a cubic piece at `t`.
fn cubic(b: &[Vec3; 4], t: f64) -> [Vec3; 2] {
    let s = 1.0 - t;
    [
        b[0] * (s * s * s)
            + b[1] * (3.0 * s * s * t)
            + b[2] * (3.0 * s * t * t)
            + b[3] * (t * t * t),
        (b[1] - b[0]) * (3.0 * s * s)
            + (b[2] - b[1]) * (6.0 * s * t)
            + (b[3] - b[2]) * (3.0 * t * t),
    ]
}

/// The path by its length: the points of it a fixed small step of its parameter apart.
struct Path {
    pieces: Vec<[Vec3; 4]>,
    /// The length run at each step's start.
    run: Vec<f64>,
}

const STEPS: usize = 2000;

impl Path {
    fn new(pts: &[[f64; 3]]) -> Self {
        let pieces = drawn(pts);
        let mut run = vec![0.0];
        for b in &pieces {
            for k in 0..STEPS {
                let speed = |x: f64| cubic(b, (k as f64 + x) / STEPS as f64)[1].length();
                let step = (speed(0.0) + 4.0 * speed(0.5) + speed(1.0)) / 6.0 / STEPS as f64;
                run.push(run[run.len() - 1] + step);
            }
        }
        Self { pieces, run }
    }

    fn length(&self) -> f64 {
        self.run[self.run.len() - 1]
    }

    /// The point `s` along it and the direction there.
    fn at(&self, s: f64) -> [Vec3; 2] {
        let k = self
            .run
            .partition_point(|&r| r <= s)
            .clamp(1, self.run.len() - 1)
            - 1;
        let x = (s - self.run[k]) / (self.run[k + 1] - self.run[k]);
        let piece = (k / STEPS).min(self.pieces.len() - 1);
        let t = ((k - piece * STEPS) as f64 + x) / STEPS as f64;
        let [p, d] = cubic(&self.pieces[piece], t);
        [p, d * (1.0 / d.length())]
    }
}

impl Bead {
    /// The bead of #3458.
    fn drawn_in_space() -> Self {
        Self {
            through: vec![
                [0.0, 0.0, 0.0],
                [10.0, 4.0, 0.0],
                [20.0, 0.0, 3.0],
                [30.0, 4.0, 0.0],
            ],
            legs: [1.5, 1.5],
            taper: 1.5,
            ends: [true; 2],
            tip: 0.03,
            lean: 0.0,
            swell: 0.0,
        }
    }

    /// The section's size `s` along a path of length `len`, as a share of the whole.
    fn size(&self, s: f64, len: f64) -> f64 {
        // The quarter ellipse is begun where it has the tip's height.
        let from = 1.0 - (1.0 - self.tip * self.tip).sqrt();
        let near = [s, len - s].into_iter().zip(self.ends);
        let near = near.filter(|e| e.1).fold(f64::MAX, |a, e| a.min(e.0));
        let x = from + near.max(0.0) / self.taper;
        if x >= 1.0 {
            1.0
        } else {
            (x * (2.0 - x)).sqrt()
        }
    }

    /// Where the walls' spans meet: closer the nearer a tip.
    fn stations(&self, len: f64) -> Vec<f64> {
        let from = 1.0 - (1.0 - self.tip * self.tip).sqrt();
        let (mut near, mut angle) = (vec![0.0], self.tip.asin());
        loop {
            angle *= 1.75;
            if angle > 1.4 {
                break;
            }
            near.push((1.0 - angle.cos() - from) * self.taper);
        }
        near.push((1.0 - from) * self.taper);
        let last = near[near.len() - 1];
        let middle = ((len - 2.0 * last) / 1.5).ceil() as usize;
        let mut all = near.clone();
        for k in 1..middle {
            all.push(last + (len - 2.0 * last) * k as f64 / middle as f64);
        }
        all.extend(near.iter().rev().map(|x| len - x));
        all
    }

    /// The section's corners `s` along `path`: on it, to its left and above it.
    fn corners(&self, path: &Path, s: f64) -> [Vec3; 3] {
        let [p, t] = path.at(s);
        let left = Vec3::new(0.0, 0.0, 1.0).cross(t);
        let left = left * (1.0 / left.length());
        let up = t.cross(left);
        let (sin, cos) = self.lean.sin_cos();
        let (l, u) = (left * cos + up * sin, up * cos - left * sin);
        let size = self.size(s, path.length());
        [
            p,
            p + l * (self.legs[0] * size),
            p + u * (self.legs[1] * size),
        ]
    }

    /// The control points of the three edges along the path, and their knots.
    fn rails(&self) -> (Vec<f64>, [Vec<Vec3>; 3]) {
        let path = Path::new(&self.through);
        let at = self.stations(path.length());
        let last = at.len() - 1;
        let rail = |c: usize| {
            let point = |s: f64| self.corners(&path, s)[c];
            // Each station's derivative by differences about it, on its own side at an end and
            // where the shrinking ends.
            let slope = |k: usize| {
                let room = [
                    k.checked_sub(1).map(|j| at[k] - at[j]),
                    at.get(k + 1).map(|b| b - at[k]),
                ];
                let h = room.iter().flatten().fold(f64::MAX, |a, &b| a.min(b)) * 1e-3;
                let s = at[k];
                match room {
                    [None, _] => {
                        (point(s + h) * 4.0 - point(s + 2.0 * h) - point(s) * 3.0) * (0.5 / h)
                    }
                    [_, None] => {
                        (point(s) * 3.0 + point(s - 2.0 * h) - point(s - h) * 4.0) * (0.5 / h)
                    }
                    _ => (point(s + h) - point(s - h)) * (0.5 / h),
                }
            };
            let mut net = vec![
                point(at[0]),
                point(at[0]) + slope(0) * ((at[1] - at[0]) / 3.0),
            ];
            for k in 1..last {
                net.push(point(at[k]) - slope(k) * ((at[k] - at[k - 1]) / 3.0));
                net.push(point(at[k]) + slope(k) * ((at[k + 1] - at[k]) / 3.0));
            }
            net.push(point(at[last]) - slope(last) * ((at[last] - at[last - 1]) / 3.0));
            net.push(point(at[last]));
            net
        };
        let mut knots = vec![at[0]; 4];
        knots.extend(at[1..last].iter().flat_map(|&s| [s, s]));
        knots.extend([at[last]; 4]);
        (knots, [rail(0), rail(1), rail(2)])
    }

    fn body(&self) -> Brep {
        let (knots, rails) = self.rails();
        let swelling = |_: usize, q: [Vec3; 3]| arc(self.swell, self.legs, q);
        if self.swell == 0.0 {
            solid(&knots, &rails, &flat)
        } else {
            solid(&knots, &rails, &swelling)
        }
    }
}

/// The solid between three rails on one knot vector: three walls straight across (the one from
/// the second rail to the third as `across` has it) and two flat ends.
fn solid(knots: &[f64], rails: &[Vec<Vec3>; 3], across: Across<'_>) -> Brep {
    let n = rails[0].len();
    let sloping: Vec<Vec<(Vec3, f64)>> = (0..n)
        .map(|k| across(k, [rails[0][k], rails[1][k], rails[2][k]]))
        .collect();
    let wide = sloping[0].len();
    let crossed = || {
        let mut k = vec![0.0; wide];
        k.extend(vec![1.0; wide]);
        KnotVector::new(wide - 1, k).unwrap()
    };
    let kv = || KnotVector::new(3, knots.to_vec()).unwrap();
    let whole = Extent1d::new(knots[0], knots[knots.len() - 1]).unwrap();
    let point = |q: Vec3| Point3::new(q.x, q.y, q.z);
    let array = |q: Vec3| [q.x, q.y, q.z];
    let mut points = Vec::new();
    for end in [0, n - 1] {
        points.extend(rails.iter().map(|r| point(r[end])));
    }
    let mut edges = Vec::new();
    for (i, r) in rails.iter().enumerate() {
        let curve = NurbsCurve::new(kv(), r.iter().map(|&q| array(q)).collect(), None).unwrap();
        edges.push(SplineEdge {
            curve: Curve::Nurbs(Arc::new(curve)),
            interval: whole,
            ends: [i, i + 3],
            accuracy: None,
        });
    }
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    for end in 0..2 {
        for i in 0..3 {
            let ends = [end * 3 + i, end * 3 + (i + 1) % 3];
            let (a, b) = (points[ends[0]], points[ends[1]]);
            let curve = if i == 1 && wide > 2 {
                let row = &sloping[end * (n - 1)];
                let net = row.iter().map(|q| array(q.0)).collect();
                let weights = row.iter().map(|q| q.1).collect();
                Curve::Nurbs(Arc::new(
                    NurbsCurve::new(crossed(), net, Some(weights)).unwrap(),
                ))
            } else {
                Curve::Line(Line::new(a, b - a).unwrap())
            };
            edges.push(SplineEdge {
                curve,
                interval: unit,
                ends,
                accuracy: None,
            });
        }
    }
    let mut faces = Vec::new();
    for i in 0..3 {
        let j = (i + 1) % 3;
        let straight = |k: usize| flat(k, [rails[0][k], rails[i][k], rails[j][k]]);
        let (rows, over): (Vec<_>, _) = if i == 1 {
            (sloping.clone(), crossed())
        } else {
            let over = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            ((0..n).map(straight).collect(), over)
        };
        let m = rows[0].len();
        let net = rows.iter().flatten().map(|q| array(q.0)).collect();
        let weights: Vec<f64> = rows.iter().flatten().map(|q| q.1).collect();
        let weights = weights
            .iter()
            .any(|&w| w != 1.0)
            .then(|| Net::new(n, m, weights).unwrap());
        let s = NurbsSurface::new(kv(), over, Net::new(n, m, net).unwrap(), weights).unwrap();
        faces.push(SplineFace {
            surface: Surface::Nurbs(Arc::new(s)),
            front: Sense::Reversed,
            loops: vec![vec![
                (i, Sense::Forward),
                (6 + i, Sense::Forward),
                (j, Sense::Reversed),
                (3 + i, Sense::Reversed),
            ]],
            pcurves: Vec::new(),
        });
    }
    for (end, front) in [(0, Sense::Reversed), (1, Sense::Forward)] {
        let q = &points[end * 3..end * 3 + 3];
        let (x, y) = (q[1] - q[0], q[2] - q[0]);
        let frame = Frame::new(q[0], x.cross(y), x).unwrap();
        faces.push(SplineFace {
            surface: Surface::Plane(Plane::new(frame)),
            front,
            loops: vec![(0..3).map(|i| (3 + end * 3 + i, Sense::Forward)).collect()],
            pcurves: Vec::new(),
        });
    }
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let laid = SplineBody {
        points,
        edges,
        collapsed: Vec::new(),
        faces,
        kind: BodyKind::Solid,
    };
    spline_body(&laid, &cx).unwrap().body
}

fn asked(body: &Brep, proofs: Proofs) -> Findings {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    check(body, &mut cx, Scope::Full).unwrap()
}

/// How far the sloping wall goes through its neighbour on the flat leg (`top`: on the upright one),
/// and how far from their edge it comes back through it.
fn through(body: &Brep, top: bool) -> [f64; 2] {
    let walls: Vec<Surface> = body.faces().take(3).map(|f| f.surface().clone()).collect();
    let len = Path::new(&Bead::drawn_in_space().through).length();
    let mut most = [0.0f64; 2];
    for k in 0..4000 {
        // Finer toward both ends.
        let x = f64::from(k) / 3999.0;
        let s = len * x * x * (3.0 - 2.0 * x);
        let at = |i: usize, v: f64| walls[i].point(Point2::new(s, v));
        let [c, l, u] = [at(0, 0.0), at(0, 1.0), at(2, 0.0)];
        let (beside, away) = if top { (u - c, l - c) } else { (l - c, u - c) };
        let away = away - beside * (away.dot(beside) / beside.length_squared());
        let up = away * (1.0 / away.length());
        for j in 1..200 {
            let v = 0.4 * f64::from(j) / 200.0;
            let q = at(1, if top { 1.0 - v } else { v });
            let deep = -(q - c).dot(up);
            if deep > 1e-7 {
                most[0] = most[0].max(deep);
                most[1] = most[1].max((q - if top { u } else { l }).length());
            }
        }
    }
    most
}

/// The first five control points of the bead's rails as #3458 states them: the path's corner, the
/// end of the flat leg and the top of the upright one.
#[allow(clippy::excessive_precision)]
const STATED: [[[f64; 3]; 5]; 3] = [
    [
        [-1.7763568394002505e-15, 0.0, 0.0],
        [
            0.00043005322387305975,
            0.0001720212895499344,
            1.9031866254877605e-20,
        ],
        [
            0.0008600996120927386,
            0.00034405966823820584,
            -7.433774794677576e-09,
        ],
        [
            0.0025983840609018483,
            0.0010395337060863442,
            -6.753064648010555e-08,
        ],
        [
            0.0039065656823188575,
            0.0015631104253601893,
            -1.8155716206463652e-07,
        ],
    ],
    [
        [
            -0.016712580435937586,
            0.04178145108983953,
            3.466673899897261e-35,
        ],
        [
            -0.021974576793885245,
            0.05618038645821843,
            1.8982882802610008e-20,
        ],
        [
            -0.025033083850329357,
            0.0650676993815015,
            -7.411599403796008e-09,
        ],
        [
            -0.036481871080495096,
            0.09870062994602524,
            -6.719343555246222e-08,
        ],
        [
            -0.0412568010477287,
            0.11439608813499763,
            -1.804548516446909e-07,
        ],
    ],
    [
        [
            -1.777960023919596e-15,
            2.326442372034235e-18,
            0.04500000000000307,
        ],
        [
            0.0004305002680920692,
            0.0001722001072375422,
            0.06032333224945725,
        ],
        [
            0.0008613974670319044,
            0.00034457883409750375,
            0.06971087035426403,
        ],
        [
            0.0026038909556405096,
            0.0010417368271690998,
            0.10519002702221124,
        ],
        [
            0.00391707179197687,
            0.0015673140564480582,
            0.12153586380975592,
        ],
    ],
];

/// The volume by slices square to the path: each slice's area by how fast its centroid moves
/// through it (Pappus).
fn sliced(b: &Bead) -> f64 {
    let path = Path::new(&b.through);
    let (len, n) = (path.length(), 40_000);
    let slice = |s: f64| {
        let [c, l, u] = b.corners(&path, s);
        ((c + l + u) * (1.0 / 3.0), (l - c).cross(u - c) * 0.5)
    };
    (0..n)
        .map(|k| {
            // Finer toward both ends, where the size changes fast.
            let at = |k: i32| {
                let x = f64::from(k) / f64::from(n);
                len * x * x * (3.0 - 2.0 * x)
            };
            let (from, to) = (at(k), at(k + 1));
            (slice(to).0 - slice(from).0).dot(slice(0.5 * (from + to)).1)
        })
        .sum()
}

#[track_caller]
fn clean(body: &Brep, what: &str) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let f = asked(body, proofs);
        assert_eq!(f.class, Class::Solid, "{what}, {proofs:?}");
        assert!(f.list.is_empty(), "{what}, {proofs:?}: {:?}", f.list);
        assert!(
            f.undecided.is_empty(),
            "{what}, {proofs:?}: {:?}",
            f.undecided
        );
    }
}

#[track_caller]
fn holds(body: &Brep, want: f64, what: &str) {
    let accuracy = RelAccuracy::new(1e-9).unwrap();
    let budget = &mut Budget::unlimited();
    let v = volume(body, accuracy, &mut Scratch::new(), budget, &Stop::new());
    let v = v.unwrap().value;
    // The walls are cubics between stations at most 1.5 mm apart, on a path that turns on radii of
    // several millimetres: some thousandths of a millimetre off the slices at most.
    assert!(
        (v - want).abs() <= 1e-3 * want,
        "{what}: {v}, by slices {want}"
    );
}

/// The bead of #3458 with its first two spans as stated there: the walls that meet along the top of
/// the upright leg, and along the end of the flat one, were left undecided with exact proofs, each
/// 2.8e-6 mm from the first vertex of their edge.
#[test]
fn a_bead_with_rounded_tips_leaves_no_two_walls_undecided() {
    let bead = Bead::drawn_in_space();
    let (mut knots, mut rails) = bead.rails();
    for (rail, stated) in rails.iter_mut().zip(STATED) {
        for (q, p) in rail.iter_mut().zip(stated) {
            *q = v(p);
        }
    }
    knots[4..6].fill(0.001_389_544_491_843_302);
    knots[6..8].fill(0.005_616_747_519_083_99);
    let body = solid(&knots, &rails, &flat);
    holds(&body, sliced(&bead), "as stated");
    clean(&body, "as stated");
}

/// The three others of #3458: a convex sloping face, and a bead four times as large, flat and convex.
#[test]
fn the_other_beads_with_rounded_tips_are_decided_too() {
    let small = Bead::drawn_in_space();
    let large = Bead {
        through: vec![
            [0.0, 0.0, 0.0],
            [40.0, 16.0, 10.0],
            [80.0, 0.0, 30.0],
            [120.0, 16.0, 20.0],
        ],
        legs: [6.0, 6.0],
        taper: 6.0,
        ..small.clone()
    };
    holds(&large.body(), sliced(&large), "large");
    clean(&large.body(), "large");
    for (b, what) in [(small, "convex"), (large, "large, convex")] {
        clean(&Bead { swell: 0.3, ..b }.body(), what);
    }
}

/// Other sizes: tips from 1 % to 10 %, short and long ones, one end alone, unequal legs, and the
/// section leaning, whose tips are askew to the axes.
#[test]
fn tips_of_other_sizes_are_decided() {
    let own = Bead::drawn_in_space;
    for b in [
        Bead {
            legs: [0.5, 0.5],
            taper: 0.5,
            tip: 0.01,
            ..own()
        },
        Bead {
            legs: [0.5, 0.5],
            taper: 1.0,
            tip: 0.01,
            lean: 0.4,
            ..own()
        },
        Bead {
            legs: [0.7, 1.9],
            taper: 1.1,
            tip: 0.02,
            lean: 0.4,
            ..own()
        },
        Bead {
            taper: 0.75,
            tip: 0.1,
            ..own()
        },
        Bead {
            ends: [true, false],
            ..own()
        },
        Bead {
            ends: [false, true],
            ..own()
        },
    ] {
        let body = b.body();
        let what = format!("{b:?}");
        holds(&body, sliced(&b), &what);
        clean(&body, &what);
    }
}

/// The sloping wall dips through a neighbour beside the edge the two share, within the first spans of
/// a tip, and comes back through it some micrometres to tenths of a millimetre from that edge. The
/// check never clears those two walls.
#[test]
fn a_wall_that_dips_through_its_neighbour_at_a_tip_is_never_cleared() {
    for (leg, tip, at) in [
        (0.5, 0.01, 0.1),
        (1.5, 0.03, 0.03),
        (1.5, 0.03, 0.1),
        (6.0, 0.03, 0.3),
    ] {
        let bead = Bead {
            legs: [leg, leg],
            taper: leg,
            tip,
            ..Bead::drawn_in_space()
        };
        let (knots, rails) = bead.rails();
        let last = rails[0].len() - 1;
        for top in [false, true] {
            for rows in [1..=4, 2..=5, last - 4..=last - 1] {
                // The same flat wall where it doesn't dip.
                let across = |k: usize, q: [Vec3; 3]| {
                    if rows.contains(&k) {
                        dipping(at, top, q)
                    } else {
                        let [_, l, u] = q;
                        let on = |i: i32| (l + (u - l) * (f64::from(i) / 3.0), 1.0);
                        (0..4).map(on).collect()
                    }
                };
                let body = solid(&knots, &rails, &across);
                let what = format!("leg {leg}, tip {tip}, at {at}, top {top}, rows {rows:?}");
                let [deep, off] = through(&body, top);
                assert!(deep > 1e-6 && off > 2e-5, "{what}: {deep} deep, {off} off");
                let id = |i: usize| body.faces().nth(i).unwrap().id();
                let pair = if top { [id(1), id(2)] } else { [id(0), id(1)] };
                let f = asked(&body, Proofs::Prove);
                let open = f.undecided.iter().any(|u| match u {
                    Undecided::SsiRefused { a, b, .. } | Undecided::FacesCross { a, b, .. } => {
                        [*a, *b] == pair
                    }
                    _ => false,
                });
                let found = f
                    .list
                    .iter()
                    .any(|x| matches!(x, Finding::FacesCross { a, b, .. } if [*a, *b] == pair));
                assert!(open || found, "{what}: {:?} {:?}", f.list, f.undecided);
            }
        }
    }
}
