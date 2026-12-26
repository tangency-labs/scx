// Written for solidcorex. Apache-2.0.
//! What a document's solids measure, from its numbers alone: the elements are read as a tree,
//! the surfaces and curves evaluated here, and each face integrated over what its loops bound.
//!
//! A face's integral of `f` is `-∮ G du` round its loops, `G(u, v)` the integral of `f` along v
//! from a fixed `v0` (Green), or `∮ F dv` where a loop goes round in v. A pole has no edge in a
//! document, so a loop jumps there. On a surface that closes, the sum is then right but for the
//! integral over the whole surface, which is added where the area is not above 0.

use std::f64::consts::{FRAC_PI_2, TAU};

use scx_num::fmath;

use crate::bodies::V;
use crate::model::{Doc, cross, curve_point, dot, norm, sub};
use crate::tree::{Node, numbers};

/// `|n|`, `p·n / 3` and `p² n / 2`: area, volume and the volume's first moments.
type Five = [f64; 5];

fn plus(a: Five, b: Five, k: f64) -> Five {
    std::array::from_fn(|i| a[i] + k * b[i])
}

/// The five integrands at a point and its normal `S_u x S_v`.
fn integrands((p, n): (V, V)) -> Five {
    let first = |i: usize| p[i] * p[i] * n[i] / 2.0;
    [norm(n), dot(p, n) / 3.0, first(0), first(1), first(2)]
}

const GAUSS: [(f64, f64); 5] = [
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.0, 0.568_888_888_888_888_9),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];

/// The integral of `f` from `a` to `b`, by pieces between `breaks`.
fn integral(a: f64, b: f64, breaks: &[f64], f: impl Fn(f64) -> Five) -> Five {
    let (lo, hi) = (a.min(b), a.max(b));
    let mut at = vec![lo];
    at.extend(breaks.iter().copied().filter(|k| lo < *k && *k < hi));
    at.push(hi);
    let mut sum = [0.0; 5];
    for w in at.windows(2) {
        let h = (w[1] - w[0]) / 6.0 / 2.0;
        for k in 0..6 {
            let middle = w[0] + h * f64::from(2 * k + 1);
            for (x, g) in GAUSS {
                sum = plus(sum, f(middle + h * x), g * h);
            }
        }
    }
    if a <= b { sum } else { sum.map(|x| -x) }
}

/// A spline's basis functions of `order` at `t`, and their derivatives.
fn basis(order: usize, knots: &[f64], t: f64) -> (Vec<f64>, Vec<f64>) {
    let n = knots.len() - order;
    let span = (order - 1..n)
        .rev()
        .find(|k| knots[*k] <= t && knots[*k] < knots[*k + 1])
        .unwrap_or(order - 1);
    let mut b = vec![0.0; knots.len() - 1];
    b[span] = 1.0;
    let part = |x: f64, w: f64| if w > 0.0 { x / w } else { 0.0 };
    let mut slopes = vec![0.0; n];
    for m in 2..=order {
        if m == order {
            let p = (order - 1) as f64;
            for (i, s) in slopes.iter_mut().enumerate() {
                *s = part(p * b[i], knots[i + m - 1] - knots[i])
                    - part(p * b[i + 1], knots[i + m] - knots[i + 1]);
            }
        }
        for i in 0..knots.len() - m {
            b[i] = part((t - knots[i]) * b[i], knots[i + m - 1] - knots[i])
                + part((knots[i + m] - t) * b[i + 1], knots[i + m] - knots[i + 1]);
        }
    }
    b.truncate(n);
    (b, slopes)
}

struct Net {
    orders: [usize; 2],
    knots: [Vec<f64>; 2],
    points: Vec<V>,
    weights: Vec<f64>,
}

impl Net {
    fn range(&self, i: usize) -> [f64; 2] {
        let k = &self.knots[i];
        [k[self.orders[i] - 1], k[k.len() - self.orders[i]]]
    }

    /// The point and both first partials.
    fn jet(&self, uv: [f64; 2]) -> [V; 3] {
        let (nu, du) = basis(self.orders[0], &self.knots[0], uv[0]);
        let (nv, dv) = basis(self.orders[1], &self.knots[1], uv[1]);
        let mut h = [[0.0; 4]; 3];
        for j in 0..nv.len() {
            for i in 0..nu.len() {
                // Along u fastest.
                let k = i + j * nu.len();
                let (p, w) = (self.points[k], self.weights[k]);
                for (h, b) in h
                    .iter_mut()
                    .zip([nu[i] * nv[j], du[i] * nv[j], nu[i] * dv[j]])
                {
                    for x in 0..3 {
                        h[x] += b * w * p[x];
                    }
                    h[3] += b * w;
                }
            }
        }
        let p: V = std::array::from_fn(|x| h[0][x] / h[0][3]);
        let d = |k: usize| std::array::from_fn(|x| (h[k][x] - h[k][3] * p[x]) / h[0][3]);
        [p, d(1), d(2)]
    }
}

enum Shape {
    Plane,
    /// Radius at height 0 and its slope.
    Round(f64, f64),
    Sphere(f64),
    Torus(f64, f64),
    Net(Net),
}

struct Patch {
    o: V,
    /// The first axis, the second and the third.
    x: V,
    y: V,
    z: V,
    shape: Shape,
    period: [Option<f64>; 2],
    /// The parameters of the whole surface, where the document's own bounds end it.
    whole: Option<[[f64; 2]; 2]>,
}

impl Patch {
    fn of(s: &Node) -> Self {
        let framed = |o: &str, z: &str, x: &str| {
            let (z, x) = (s.at(z).point(), s.at(x).point());
            (s.at(o).point(), x, cross(z, x), z)
        };
        let axis = |x: &str| framed("Axis/AxisPoint", "Axis/Direction", x);
        let half = |name: &str| s.at(name).number() / 2.0;
        let all = [0.0, TAU];
        let ((o, x, y, z), shape, period, whole) = match s.name.as_str() {
            "Plane23Core" => {
                let (u, v) = (s.at("DirU").point(), s.at("DirV").point());
                let at = (s.at("Origin").point(), u, v, cross(u, v));
                (at, Shape::Plane, [None; 2], None)
            }
            "Cylinder23Core" => {
                let shape = Shape::Round(half("Diameter"), 0.0);
                (axis("Sweep/DirBeg"), shape, [Some(TAU), None], None)
            }
            "Cone23Core" => {
                let (a, b) = (half("DiameterBottom"), half("DiameterTop"));
                let shape = Shape::Round(a, (b - a) / s.at("Length").number());
                (axis("Sweep/DirBeg"), shape, [Some(TAU), None], None)
            }
            "Sphere23Core" => (
                framed(
                    "Location",
                    "LatitudeLongitudeSweep/DirNorthPole",
                    "LatitudeLongitudeSweep/DirMeridianPrime",
                ),
                Shape::Sphere(half("Diameter")),
                [Some(TAU), None],
                Some([all, [-FRAC_PI_2, FRAC_PI_2]]),
            ),
            "Torus23Core" => (
                axis("LatitudeLongitudeSweep/DirMeridianPrime"),
                Shape::Torus(half("DiameterMajor"), half("DiameterMinor")),
                [Some(TAU); 2],
                Some([all, all]),
            ),
            "Nurbs23Core" => {
                let points = s.at("CPs").numbers();
                let points: Vec<V> = points.chunks(3).map(|p| p.try_into().unwrap()).collect();
                let net = Net {
                    orders: ["OrderU", "OrderV"].map(|o| s.at(o).number() as usize),
                    knots: ["KnotsU", "KnotsV"].map(|k| s.at(k).numbers()),
                    weights: s
                        .find("Weights")
                        .map_or_else(|| vec![1.0; points.len()], Node::numbers),
                    points,
                };
                let range = [net.range(0), net.range(1)];
                let closed = |i: usize| {
                    let far = (0..9).map(|k| {
                        let t = f64::from(k) / 8.0;
                        let other = range[1 - i][0] * (1.0 - t) + range[1 - i][1] * t;
                        let at = |e: usize| {
                            let mut uv = [other; 2];
                            uv[i] = range[i][e];
                            net.jet(uv)[0]
                        };
                        norm(sub(at(0), at(1)))
                    });
                    far.fold(0.0, f64::max) < 1e-9
                };
                let period = [0, 1].map(|i| closed(i).then(|| range[i][1] - range[i][0]));
                let o = ([0.0; 3], [0.0; 3], [0.0; 3], [0.0; 3]);
                (o, Shape::Net(net), period, Some(range))
            }
            other => panic!("{other}"),
        };
        Self {
            o,
            x,
            y,
            z,
            shape,
            period,
            whole,
        }
    }

    /// Whether the net is one point along the `end` of its parameter `i`.
    fn pole(&self, i: usize, end: usize) -> bool {
        let (Shape::Net(net), Some(w)) = (&self.shape, self.whole) else {
            return false;
        };
        let at = |t: f64| {
            let mut uv = [w[1 - i][0] * (1.0 - t) + w[1 - i][1] * t; 2];
            uv[i] = w[i][end];
            net.jet(uv)[0]
        };
        (1..9).all(|k| norm(sub(at(0.0), at(f64::from(k) / 9.0))) < 1e-9)
    }

    fn sum(&self, a: f64, b: f64, c: f64) -> V {
        std::array::from_fn(|i| a * self.x[i] + b * self.y[i] + c * self.z[i])
    }

    /// Parameters of a net in its range: a closed one goes on where it began.
    fn wrapped(&self, uv: [f64; 2]) -> [f64; 2] {
        let whole = self.whole.unwrap();
        [0, 1].map(|i| {
            let [a, b] = whole[i];
            match self.period[i] {
                Some(p) => a + (uv[i] - a).rem_euclid(p),
                None => uv[i].clamp(a, b),
            }
        })
    }

    /// The point and the normal `S_u x S_v`.
    fn at(&self, uv: [f64; 2]) -> (V, V) {
        let (s, c) = fmath::sin_cos(uv[0]);
        let from = |q: V| std::array::from_fn(|i| self.o[i] + q[i]);
        match &self.shape {
            Shape::Plane => (from(self.sum(uv[0], uv[1], 0.0)), self.z),
            Shape::Round(r, k) => {
                let r = r + k * uv[1];
                let p = self.sum(r * c, r * s, uv[1]);
                (from(p), self.sum(c, s, -k).map(|x| x * r))
            }
            Shape::Sphere(r) => {
                let (sv, cv) = fmath::sin_cos(uv[1]);
                let n = self.sum(cv * c, cv * s, sv);
                (from(n.map(|x| x * r)), n.map(|x| x * r * r * cv))
            }
            Shape::Torus(big, r) => {
                let (sv, cv) = fmath::sin_cos(uv[1]);
                let out = big + r * cv;
                let p = self.sum(out * c, out * s, r * sv);
                let n = self.sum(cv * c, cv * s, sv);
                (from(p), n.map(|x| x * r * out))
            }
            Shape::Net(net) => {
                let [p, du, dv] = net.jet(self.wrapped(uv));
                (p, cross(du, dv))
            }
        }
    }

    /// The parameters of `q`, near `hint`; one that a pole leaves open is `hint`'s, or `None`.
    fn find(&self, q: V, hint: Option<[f64; 2]>) -> [Option<f64>; 2] {
        let d = sub(q, self.o);
        let [x, y, z] = [dot(d, self.x), dot(d, self.y), dot(d, self.z)];
        let turn = |open: bool| (!open).then(|| fmath::atan2(y, x));
        let out = fmath::hypot(x, y);
        let found = match &self.shape {
            Shape::Plane => [Some(x), Some(y)],
            Shape::Round(..) => [turn(out < 1e-9), Some(z)],
            Shape::Sphere(_) => [turn(out < 1e-9), Some(fmath::atan2(z, out))],
            Shape::Torus(big, _) => [turn(false), Some(fmath::atan2(z, out - big))],
            Shape::Net(net) => self.search(net, q, hint),
        };
        // The turn nearest the hint.
        [0, 1].map(|i| match (found[i], hint, self.period[i]) {
            (Some(t), Some(h), Some(p)) => Some(t + ((h[i] - t) / p).round() * p),
            (None, Some(h), _) => Some(h[i]),
            (t, _, _) => t,
        })
    }

    fn search(&self, net: &Net, q: V, hint: Option<[f64; 2]>) -> [Option<f64>; 2] {
        let whole = self.whole.unwrap();
        let far = |uv: [f64; 2]| norm(sub(net.jet(self.wrapped(uv))[0], q));
        let grid = (0..33 * 33).map(|k| {
            [(0, k % 33), (1, k / 33)]
                .map(|(i, j)| whole[i][0] + (whole[i][1] - whole[i][0]) * f64::from(j) / 32.0)
        });
        let nearest = || {
            grid.clone()
                .min_by(|a, b| far(*a).total_cmp(&far(*b)))
                .unwrap()
        };
        let from = |start: [f64; 2]| {
            let mut uv = start;
            for _ in 0..40 {
                let [p, du, dv] = net.jet(self.wrapped(uv));
                let r = sub(q, p);
                let (a, b, c) = (dot(du, du), dot(du, dv), dot(dv, dv));
                // Damped, so that a parameter a pole leaves open stays.
                let (a, c) = (a + 1e-13 * (a + c), c + 1e-13 * (a + c));
                let (g, h, det) = (dot(du, r), dot(dv, r), a * c - b * b);
                let step = [(g * c - h * b) / det, (h * a - g * b) / det];
                for i in 0..2 {
                    let most = (whole[i][1] - whole[i][0]) / 8.0;
                    uv[i] += step[i].clamp(-most, most);
                    if self.period[i].is_none() {
                        uv[i] = uv[i].clamp(whole[i][0], whole[i][1]);
                    }
                }
            }
            uv
        };
        let uv = hint
            .map(from)
            .filter(|uv| far(*uv) < 1e-7)
            .unwrap_or_else(|| from(nearest()));
        assert!(far(uv) < 1e-6, "{q:?} is {} off its net", far(uv));
        let [_, du, dv] = net.jet(self.wrapped(uv));
        let size = norm(du).max(norm(dv));
        [(uv[0], du), (uv[1], dv)].map(|(t, d)| (norm(d) > 1e-6 * size).then_some(t))
    }

    /// The parameters round a loop of points; the last is the first, gone round or not.
    fn trace(&self, points: &[V]) -> Vec<[f64; 2]> {
        let first = points
            .iter()
            .find_map(|q| match self.find(*q, None) {
                [Some(u), Some(v)] => Some([u, v]),
                _ => None,
            })
            .unwrap();
        let mut hint = first;
        points
            .iter()
            .enumerate()
            .map(|(k, q)| {
                // An edge that begins at a pole leaves it along its own next point.
                if k % (STEPS as usize + 2) == 0 && self.find(*q, None).contains(&None) {
                    let next = self.find(points[k + 1], Some(hint)).map(Option::unwrap);
                    let open = self.find(*q, None).map(|t| t.is_none());
                    hint = [0, 1].map(|i| if open[i] { next[i] } else { hint[i] });
                }
                hint = self.find(*q, Some(hint)).map(Option::unwrap);
                hint
            })
            .collect()
    }

    /// The integrals over the face that `loops` bound, each a list of edges' points.
    fn over(&self, loops: &[Vec<V>]) -> Five {
        let traces: Vec<_> = loops.iter().map(|l| self.trace(l)).collect();
        let round = |i: usize| {
            traces.iter().any(|t| {
                let gone = t[t.len() - 1][i] - t[0][i];
                self.period[i].is_some_and(|p| gone.abs() > p / 2.0)
            })
        };
        // Along v, unless a loop goes round in v.
        let (along, across, sign) = if round(1) { (0, 1, 1.0) } else { (1, 0, -1.0) };
        assert!(!(round(0) && round(1)), "loops that go round both ways");
        let start = match (&self.shape, along) {
            // The apex, where a loop's jump counts nothing.
            (Shape::Round(r, k), 1) if *k != 0.0 => -r / k,
            // The same for a net whose far end is a pole.
            (Shape::Net(_), _) if self.pole(along, 1) && !self.pole(along, 0) => {
                self.whole.unwrap()[along][1]
            }
            _ => self.whole.map_or(0.0, |w| w[along][0]),
        };
        // Where a net's pieces meet, with the turns before and after.
        let breaks = [0, 1].map(|i| {
            let Shape::Net(net) = &self.shape else {
                return Vec::new();
            };
            let p = self.period[i].unwrap_or(0.0);
            let mut all: Vec<f64> = net.knots[i]
                .iter()
                .flat_map(|k| [k - p, *k, k + p])
                .collect();
            all.sort_by(f64::total_cmp);
            all.dedup();
            all
        });
        let f = |along: usize, t: f64, other: f64| {
            let mut uv = [other; 2];
            uv[along] = t;
            integrands(self.at(uv))
        };
        let mut sum = [0.0; 5];
        for t in &traces {
            let g: Vec<Five> = t
                .iter()
                .map(|uv| {
                    integral(start, uv[along], &breaks[along], |x| {
                        f(along, x, uv[across])
                    })
                })
                .collect();
            let rule = |step: usize| {
                let mut s = [0.0; 5];
                for k in (0..t.len() - 1).step_by(step) {
                    let d = (t[k + step][across] - t[k][across]) / 2.0;
                    s = plus(plus(s, g[k], d), g[k + step], d);
                }
                s
            };
            // The trapezoid's error is halved twice at half the step.
            let (fine, coarse) = (rule(1), rule(2));
            let best = std::array::from_fn(|i| (4.0 * fine[i] - coarse[i]) / 3.0);
            sum = plus(sum, best, sign);
        }
        if let Some(w) = self.whole {
            let whole = integral(w[across][0], w[across][1], &breaks[across], |o| {
                integral(w[along][0], w[along][1], &breaks[along], |x| f(along, x, o))
            });
            while sum[0] < 1e-6 * whole[0] {
                sum = plus(sum, whole, 1.0);
            }
            while sum[0] > whole[0] * (1.0 + 1e-6) {
                sum = plus(sum, whole, -1.0);
            }
        }
        assert!(sum[0] > 0.0, "a face of area {}", sum[0]);
        sum
    }
}

/// What a document's faces measure together, in its own unit.
#[derive(Clone, Copy, Debug)]
pub struct Measured {
    pub area: f64,
    pub volume: f64,
    /// Of the volume.
    pub centre: V,
}

/// Points an edge is taken at, less one: even, for the rule at twice the step.
const STEPS: u32 = 160;

pub fn measured(root: &Node) -> Measured {
    let doc = Doc::new(root);
    let mut sum = [0.0; 5];
    for face in root.named("Face") {
        let patch = Patch::of(&doc.to(face.at("Surface")).children[0]);
        let loops: Vec<Vec<V>> = face.find("LoopIds").map_or_else(Vec::new, |l| {
            l.ids()
                .iter()
                .map(|id| points(&doc, doc.by_id[id]))
                .collect()
        });
        let side = if face.given("turned") == Some("true") {
            -1.0
        } else {
            1.0
        };
        let mut of = patch.over(&loops);
        for x in &mut of[1..] {
            *x *= side;
        }
        sum = plus(sum, of, 1.0);
    }
    Measured {
        area: sum[0],
        volume: sum[1],
        centre: [2, 3, 4].map(|i| sum[i] / sum[1]),
    }
}

/// Points round a loop. An edge's first point stands beside the last of the one before, so every
/// edge has the same even number of steps and one of no length joins two.
fn points(doc: &Doc<'_>, l: &Node) -> Vec<V> {
    let mut out: Vec<V> = Vec::new();
    for c in &l.at("CoEdges").children {
        let oriented = c.at("EdgeOriented");
        let core = &doc.to(doc.to(oriented).at("Curve")).children[0];
        let [a, b]: [f64; 2] = numbers(core.given("domain").unwrap()).try_into().unwrap();
        let mut edge: Vec<V> = (0..=STEPS)
            .map(|k| f64::from(k) / f64::from(STEPS))
            .map(|t| curve_point(core, a * (1.0 - t) + b * t))
            .collect();
        if oriented.given("turned") == Some("true") {
            edge.reverse();
        }
        // Two steps of no length keep the count even.
        if let Some(last) = out.last().copied() {
            out.push(last);
        }
        out.extend(edge);
    }
    out
}
