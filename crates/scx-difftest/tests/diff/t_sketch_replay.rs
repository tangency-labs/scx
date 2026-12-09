// Written for solidcorex. Apache-2.0.
//! The pin's sketch tests replayed against `scx-sketch` (research 81 §57 row PR4, §62).
//!
//! The pin's sketch crate is the application's, outside the public mirror CI builds, so the
//! replay does not link it: each constraint-solving test of the pin's sketch files is
//! re-expressed as a small scene (points, lines, constraints, edit steps) and the outcome
//! the pin's own assertions state (solved or refused, degrees of freedom, redundant rows,
//! positions at the test's tolerance, the side a point keeps). An adapter maps the scene's
//! constraint kinds to `scx_sketch::Constraint` and solves it; the one line per case in
//! `sketch_replay_count.txt` is the comparison:
//!
//! - `match-truth`: scx reaches what the test states and the test states a closed form or a
//!   certificate (a distance met, a rectangle's corners);
//! - `match-pin`: the same, where what the test states is the pin's behaviour (its
//!   degrees-of-freedom count, the side a drag keeps);
//! - `refused-by-name`: the pin refuses (a conflict) and scx refuses it naming the unmet
//!   constraints;
//! - `unsupported`: the case needs something `scx-sketch` has no constraint kind, curve kind
//!   or feature for (the first missing one is named); the list is
//!   `sketch_replay_unsupported.txt`, made from the pin's test sources by name;
//! - `pending`: the case is expressible with what scx has and is not yet transcribed;
//! - `skipped-D`: the test checks the pin's internals (seed, decomposition, counters);
//! - `differs`: scx and the test disagree, with what differs.
//!
//! The adapter's rules, each a place where the pin's model and scx's differ and the replay
//! chooses: a pin `DistanceX`/`DistanceY` is the magnitude of an offset along an axis, scx's
//! is signed, so the adapter signs it by the side the points have when the constraint is
//! first solved and keeps that sign through edits (the pin's "keeps its side"); a pin `Fix`
//! is a fixed variable pair at the point's position when the case starts; a held (dragged)
//! point is a fixed pair at its new position for that solve; a line's constraints are on its
//! two points; the pin's `PointOnCurve` on a line is the infinite line, as scx's; the
//! degrees of freedom are scx's `analyze` at the solved values.
//!
//! The file is the regression record: the test fails when its output differs from the
//! committed file. `SCX_BLESS_SKETCH_REPLAY=1` rewrites it.

#![allow(clippy::disallowed_methods)]

use std::fmt::Write as _;

use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;
use scx_sketch::pierce::pierce_point;
use scx_sketch::rank::analyze;
use scx_sketch::{
    CircleVar, Constraint, ConstraintId, Contact, Objective, PointVar, Prepare, Side, SolveError,
    System, solve_from,
};

const COUNT: &str = include_str!("sketch_replay_count.txt");
const COUNT_FILE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/diff/sketch_replay_count.txt"
);
const LISTED: &str = include_str!("sketch_replay_unsupported.txt");
const BLESS: &str = "SCX_BLESS_SKETCH_REPLAY";
/// How tightly a solved constraint is met, mm.
const MET: f64 = 1e-6;

/// A constraint of the pin's kinds that `scx-sketch` has (or composes from its own).
#[derive(Clone, Copy, Debug)]
#[allow(dead_code)]
enum C {
    Coin(usize, usize),
    OnLine(usize, usize),
    Hor(usize),
    Ver(usize),
    HPts(usize, usize),
    VPts(usize, usize),
    Collinear(usize, usize),
    Mid(usize, usize),
    Sym(usize, usize, usize),
    Fix(usize),
    Dist(usize, usize, f64),
    DX(usize, usize, f64),
    DY(usize, usize, f64),
    Len(usize, f64),
    /// A point on a circle (or an arc's circle), by circle index.
    OnCirc(usize, usize),
    Rad(usize, f64),
    EqR(usize, usize),
    EqLen(usize, usize),
    /// A line and a circle tangent.
    TanLineCirc(usize, usize),
    /// Two circles tangent.
    TanCircles(usize, usize),
    /// Two circles with one centre.
    Conc(usize, usize),
    /// A point's distance to a circle's edge, the pin's `inside` flag (#4064).
    PCDist(usize, usize, f64, bool),
    /// A line's distance to a circle's edge, the pin's `inside` flag (#1803).
    LCDist(usize, usize, f64, bool),
    /// The distance between two circles' edges, as they lie.
    CircDist(usize, usize, f64, Lie),
    /// A circle's diameter.
    Diam(usize, f64),
    /// A point's distance to a line, unsigned as the pin's.
    PLDist(usize, usize, f64),
    /// Two lines parallel.
    Par(usize, usize),
    /// Two lines perpendicular.
    Perp(usize, usize),
    /// The turn from one line to another, the pin's `flip` adding a half turn.
    Ang(usize, usize, f64, bool),
    /// A point of this sketch held where the other sketch's curve (the scene's world
    /// polyline of that index) crosses this sketch's plane, the XY plane (the pin's
    /// `Pierce`): placed there before the solve and locked, adding no rows of its own.
    Pierce(usize, usize),
}

/// How two circles lie for an edge distance (the pin's `TwoCircles`).
#[derive(Clone, Copy, Debug)]
enum Lie {
    Apart,
    Crossing,
    Nested,
}

impl C {
    fn with_value(self, v: f64) -> Self {
        match self {
            Self::Dist(p, q, _) => Self::Dist(p, q, v),
            Self::DX(p, q, _) => Self::DX(p, q, v),
            Self::DY(p, q, _) => Self::DY(p, q, v),
            Self::Len(l, _) => Self::Len(l, v),
            Self::Rad(k, _) => Self::Rad(k, v),
            Self::PCDist(p, k, _, i) => Self::PCDist(p, k, v, i),
            Self::LCDist(l, k, _, i) => Self::LCDist(l, k, v, i),
            Self::CircDist(a, b, _, lie) => Self::CircDist(a, b, v, lie),
            Self::Diam(k, _) => Self::Diam(k, v),
            Self::PLDist(q, l, _) => Self::PLDist(q, l, v),
            Self::Ang(a, b, _, f) => Self::Ang(a, b, v, f),
            c => c,
        }
    }
}

/// Points (index 0 is the sketch origin, fixed), lines over points, circles (a centre point
/// and a start radius; the radii's values follow the points' in the value vector),
/// constraints in order. An arc is a circle and its two ends held on it (`OnCirc`).
#[derive(Clone)]
struct Scene {
    pts: Vec<(f64, f64)>,
    lines: Vec<(usize, usize)>,
    circles: Vec<(usize, f64)>,
    cons: Vec<C>,
    /// World polylines (of another sketch) that `C::Pierce` pierces.
    worlds: Vec<World>,
}

impl Scene {
    fn new() -> Self {
        Self {
            pts: vec![(0.0, 0.0)],
            lines: Vec::new(),
            circles: Vec::new(),
            cons: Vec::new(),
            worlds: Vec::new(),
        }
    }
    fn world(&mut self, w: &[(f64, f64, f64)]) -> usize {
        self.worlds.push(w.to_vec());
        self.worlds.len() - 1
    }
    fn circle(&mut self, centre: usize, r: f64) -> usize {
        self.circles.push((centre, r));
        self.circles.len() - 1
    }
    /// An arc: a circle about `c` through `a` (its radius at the start), with `a` and `b` on
    /// it. Returns the circle.
    fn arc(&mut self, c: usize, a: usize, b: usize) -> usize {
        let (pc, pa) = (self.pts[c], self.pts[a]);
        let k = self.circle(c, (pa.0 - pc.0).hypot(pa.1 - pc.1));
        self.add(C::OnCirc(a, k));
        self.add(C::OnCirc(b, k));
        k
    }
    fn pt(&mut self, x: f64, y: f64) -> usize {
        self.pts.push((x, y));
        self.pts.len() - 1
    }
    fn line(&mut self, a: usize, b: usize) -> usize {
        self.lines.push((a, b));
        self.lines.len() - 1
    }
    fn add(&mut self, c: C) -> usize {
        self.cons.push(c);
        self.cons.len() - 1
    }
    /// Four points and the four sides joining them in a ring.
    fn rect(&mut self, p: [(f64, f64); 4]) -> ([usize; 4], [usize; 4]) {
        let ids = p.map(|(x, y)| self.pt(x, y));
        let ls = [0, 1, 2, 3].map(|i| self.line(ids[i], ids[(i + 1) % 4]));
        (ids, ls)
    }
    /// A rectangle's sides level and plumb with two lengths.
    fn dimension_rect(&mut self, ls: [usize; 4], w: f64, h: f64) {
        self.add(C::Hor(ls[0]));
        self.add(C::Hor(ls[2]));
        self.add(C::Ver(ls[1]));
        self.add(C::Ver(ls[3]));
        self.add(C::Len(ls[0], w));
        self.add(C::Len(ls[1], h));
    }
    fn dists(&mut self, ids: &[usize], pairs: &[(usize, usize)], truth: &[(f64, f64)]) {
        for &(a, b) in pairs {
            let d = (truth[a].0 - truth[b].0).hypot(truth[a].1 - truth[b].1);
            self.add(C::Dist(ids[a], ids[b], d));
        }
    }
}

/// What the case states of one step's outcome.
#[derive(Default, Clone)]
struct Want {
    /// The pin refuses (a conflict); scx must refuse it by name.
    fails: bool,
    /// The solve is cancelled before it starts.
    cancelled: bool,
    dof: Option<usize>,
    redundant: Option<usize>,
    /// Points that are at a position, with the tolerance.
    at: Vec<(usize, f64, f64, f64)>,
    /// Triples whose orientation (a turn's sign) equals what it was before the step.
    keep: Vec<(usize, usize, usize)>,
    /// Triples whose orientation is the reverse of what it was before the step.
    flip: Vec<(usize, usize, usize)>,
    /// A tighter "every constraint is met" bound than `MET`, where the test states one.
    met: Option<f64>,
    /// Point pairs `a -> b` whose unit direction is `(x, y)` within 1e-6.
    dir: Vec<(usize, usize, f64, f64)>,
    /// Point pairs at least this far apart.
    apart: Vec<(usize, usize, f64)>,
}

fn want_ok(dof: usize) -> Want {
    Want {
        dof: Some(dof),
        ..Want::default()
    }
}

/// A polyline of another sketch's curve in world coordinates (a Pierce's curve).
type World = Vec<(f64, f64, f64)>;

#[derive(Default, Clone)]
struct Step {
    edit: Vec<(usize, f64)>,
    /// World polylines replaced before the step (the other sketch's curve moved).
    reworld: Vec<(usize, World)>,
    add: Vec<C>,
    hold: Vec<(usize, f64, f64)>,
    cancel: bool,
    want: Want,
}

#[derive(Clone, Copy, PartialEq)]
enum Basis {
    Truth,
    Pin,
}

struct Case {
    key: String,
    basis: Basis,
    least: bool,
    /// Whether the solve keeps the turns of the values before each step (the pin's
    /// reference pose); false for the pin's reference that is ignored.
    reference: bool,
    scene: Scene,
    steps: Vec<Step>,
}

struct Row {
    key: String,
    outcome: &'static str,
    detail: String,
}

fn at(p: usize, x: f64, y: f64) -> (usize, f64, f64, f64) {
    (p, x, y, 1e-7)
}

fn at_tol(p: usize, x: f64, y: f64, tol: f64) -> (usize, f64, f64, f64) {
    (p, x, y, tol)
}

// ---------------------------------------------------------------------------------------
// The adapter and the comparison.
// ---------------------------------------------------------------------------------------

fn pos(v: &[f64], p: usize) -> (f64, f64) {
    (v[2 * p], v[2 * p + 1])
}

fn turn(v: &[f64], a: usize, b: usize, c: usize) -> f64 {
    let (pa, pb, pc) = (pos(v, a), pos(v, b), pos(v, c));
    let cross = (pb.0 - pa.0) * (pc.1 - pa.1) - (pb.1 - pa.1) * (pc.0 - pa.0);
    if cross > 0.0 {
        1.0
    } else if cross < 0.0 {
        -1.0
    } else {
        0.0
    }
}

fn line_dist(p: (f64, f64), a: (f64, f64), b: (f64, f64)) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let len = dx.hypot(dy);
    if len == 0.0 {
        return (p.0 - a.0).hypot(p.1 - a.1);
    }
    (dx * (p.1 - a.1) - dy * (p.0 - a.0)) / len
}

/// The residual rows of `c` at `v`, as the pin's tests would measure them (magnitudes for
/// the axis offsets), for the "every constraint is met" truth.
fn residuals(s: &Scene, c: C, v: &[f64]) -> Vec<f64> {
    let p = |i: usize| pos(v, i);
    let ln = |l: usize| {
        let (a, b) = s.lines[l];
        (p(a), p(b))
    };
    let circ = |k: usize| (p(s.circles[k].0), v[2 * s.pts.len() + k]);
    match c {
        C::Coin(a, b) => vec![p(b).0 - p(a).0, p(b).1 - p(a).1],
        C::OnLine(q, l) => {
            let (a, b) = ln(l);
            vec![line_dist(p(q), a, b)]
        }
        C::Hor(l) => {
            let (a, b) = ln(l);
            vec![b.1 - a.1]
        }
        C::Ver(l) => {
            let (a, b) = ln(l);
            vec![b.0 - a.0]
        }
        C::HPts(a, b) => vec![p(b).1 - p(a).1],
        C::VPts(a, b) => vec![p(b).0 - p(a).0],
        C::Collinear(a, b) => {
            let (a0, a1) = ln(a);
            let (b0, b1) = ln(b);
            vec![line_dist(b0, a0, a1), line_dist(b1, a0, a1)]
        }
        C::Mid(q, l) => {
            let (a, b) = ln(l);
            vec![p(q).0 - (a.0 + b.0) / 2.0, p(q).1 - (a.1 + b.1) / 2.0]
        }
        C::Sym(a, b, l) => {
            let (l0, l1) = ln(l);
            let mid = ((p(a).0 + p(b).0) / 2.0, (p(a).1 + p(b).1) / 2.0);
            let (dx, dy) = (l1.0 - l0.0, l1.1 - l0.1);
            let len = dx.hypot(dy);
            vec![
                line_dist(mid, l0, l1),
                ((p(b).0 - p(a).0) * dx + (p(b).1 - p(a).1) * dy) / len,
            ]
        }
        C::Fix(_) | C::Pierce(..) => vec![],
        C::Dist(a, b, d) => {
            let n = (p(b).0 - p(a).0).hypot(p(b).1 - p(a).1);
            vec![n - d]
        }
        C::Len(l, d) => {
            let (a, b) = ln(l);
            vec![(b.0 - a.0).hypot(b.1 - a.1) - d]
        }
        C::DX(a, b, d) => vec![(p(b).0 - p(a).0).abs() - d],
        C::DY(a, b, d) => vec![(p(b).1 - p(a).1).abs() - d],
        C::OnCirc(q, k) => {
            let (c, r) = circ(k);
            vec![(p(q).0 - c.0).hypot(p(q).1 - c.1) - r]
        }
        C::Rad(k, d) => vec![circ(k).1 - d],
        C::EqR(a, b) => vec![circ(b).1 - circ(a).1],
        C::EqLen(a, b) => {
            let ((a0, a1), (b0, b1)) = (ln(a), ln(b));
            vec![(b1.0 - b0.0).hypot(b1.1 - b0.1) - (a1.0 - a0.0).hypot(a1.1 - a0.1)]
        }
        C::TanLineCirc(l, k) => {
            let (a, b) = ln(l);
            let (c, r) = circ(k);
            vec![line_dist(c, a, b).abs() - r]
        }
        C::TanCircles(a, b) => {
            let ((ca, ra), (cb, rb)) = (circ(a), circ(b));
            let d = (cb.0 - ca.0).hypot(cb.1 - ca.1);
            vec![(d - (ra + rb)).abs().min((d - (ra - rb).abs()).abs())]
        }
        C::Conc(a, b) => {
            let (ca, cb) = (circ(a).0, circ(b).0);
            vec![cb.0 - ca.0, cb.1 - ca.1]
        }
        C::PCDist(q, k, d, inside) => {
            let (c, r) = circ(k);
            let n = (p(q).0 - c.0).hypot(p(q).1 - c.1);
            vec![if inside { r - n } else { n - r } - d]
        }
        C::LCDist(l, k, d, inside) => {
            let (a, b) = ln(l);
            let (c, r) = circ(k);
            let n = line_dist(c, a, b).abs();
            vec![if inside { r - n } else { n - r } - d]
        }
        C::CircDist(a, b, g, lie) => {
            let ((ca, ra), (cb, rb)) = (circ(a), circ(b));
            let d = (cb.0 - ca.0).hypot(cb.1 - ca.1);
            let gap = match lie {
                Lie::Apart => d - ra - rb,
                Lie::Crossing => ra + rb - d,
                Lie::Nested => (ra - rb).abs() - d,
            };
            vec![gap - g]
        }
        C::Diam(k, d) => vec![2.0 * circ(k).1 - d],
        C::PLDist(q, l, d) => {
            let (a, b) = ln(l);
            vec![line_dist(p(q), a, b).abs() - d]
        }
        C::Par(a, b) | C::Perp(a, b) | C::Ang(a, b, ..) => {
            let ((a0, a1), (b0, b1)) = (ln(a), ln(b));
            let (da, db) = ((a1.0 - a0.0, a1.1 - a0.1), (b1.0 - b0.0, b1.1 - b0.1));
            let (cross, dot) = (da.0 * db.1 - da.1 * db.0, da.0 * db.0 + da.1 * db.1);
            let turn = cross.atan2(dot);
            let want = match c {
                C::Par(..) => turn - (turn / std::f64::consts::PI).round() * std::f64::consts::PI,
                C::Perp(..) => {
                    let t = turn - std::f64::consts::FRAC_PI_2;
                    t - (t / std::f64::consts::PI).round() * std::f64::consts::PI
                }
                C::Ang(_, _, v, f) => {
                    let t = turn - v - if f { std::f64::consts::PI } else { 0.0 };
                    t - (t / std::f64::consts::TAU).round() * std::f64::consts::TAU
                }
                _ => unreachable!(),
            };
            // An angle as the arc it sweeps at the lines' mean length.
            vec![want * 0.5 * (da.0.hypot(da.1) + db.0.hypot(db.1))]
        }
    }
}

/// What scx did with one solve.
enum Got {
    Solved {
        values: Vec<f64>,
        dof: usize,
        redundant: usize,
    },
    Conflict {
        named: Vec<usize>,
    },
    Cancelled,
    Refused(String),
}

struct Built {
    sys: System,
    /// For each scx constraint, the scene constraint it came from.
    owner: Vec<usize>,
}

fn build(
    s: &Scene,
    signs: &mut Vec<Option<f64>>,
    vals: &[f64],
    held: &[usize],
) -> Result<Built, String> {
    let mut sys = System::new();
    let mut fixed = vec![false; s.pts.len()];
    fixed[0] = true;
    for c in &s.cons {
        if let C::Fix(p) | C::Pierce(p, _) = c {
            fixed[*p] = true;
        }
    }
    for &h in held {
        fixed[h] = true;
    }
    let pv: Vec<PointVar> = fixed
        .iter()
        .map(|&f| if f { sys.fixed_point() } else { sys.point() })
        .collect();
    let cv: Vec<CircleVar> = s
        .circles
        .iter()
        .map(|&(c, _)| CircleVar {
            centre: pv[c],
            radius: sys.var(),
        })
        .collect();
    // Only a scene with circles has tangents to place; the others skip the bookkeeping.
    let touch = (!s.circles.is_empty()).then(|| Touch::new(s));
    signs.resize(s.cons.len(), None);
    let mut owner = Vec::new();
    for (ci, c) in s.cons.iter().enumerate() {
        let ln = |l: usize| (pv[s.lines[l].0], pv[s.lines[l].1]);
        let sign = |a: usize, b: usize, axis: usize, signs: &mut Vec<Option<f64>>| -> f64 {
            *signs[ci].get_or_insert_with(|| {
                let d = vals[2 * b + axis] - vals[2 * a + axis];
                if d < 0.0 { -1.0 } else { 1.0 }
            })
        };
        let made: Vec<Constraint> = match *c {
            C::Coin(a, b) => vec![Constraint::Coincident { a: pv[a], b: pv[b] }],
            C::OnLine(p, l) => {
                let (a, b) = ln(l);
                vec![Constraint::PointOnLine { p: pv[p], a, b }]
            }
            C::Hor(l) => {
                let (a, b) = ln(l);
                vec![Constraint::Horizontal { a, b }]
            }
            C::Ver(l) => {
                let (a, b) = ln(l);
                vec![Constraint::Vertical { a, b }]
            }
            C::HPts(a, b) => vec![Constraint::Horizontal { a: pv[a], b: pv[b] }],
            C::VPts(a, b) => vec![Constraint::Vertical { a: pv[a], b: pv[b] }],
            C::Collinear(a, b) => {
                let (a0, a1) = ln(a);
                let (b0, b1) = ln(b);
                vec![
                    Constraint::PointOnLine {
                        p: b0,
                        a: a0,
                        b: a1,
                    },
                    Constraint::PointOnLine {
                        p: b1,
                        a: a0,
                        b: a1,
                    },
                ]
            }
            C::Mid(p, l) => {
                let (a, b) = ln(l);
                vec![Constraint::Midpoint { m: pv[p], a, b }]
            }
            C::Sym(p, q, l) => {
                let (a, b) = ln(l);
                vec![Constraint::Symmetric {
                    p: pv[p],
                    q: pv[q],
                    a,
                    b,
                }]
            }
            C::Fix(_) | C::Pierce(..) => vec![],
            C::Dist(a, b, d) => {
                // A distance between two points held level (plumb) is a distance along that
                // axis, and the pin keeps its side through zero (`keep_sides_at_zero`): where
                // the start has the points together, the side they last had apart decides;
                // elsewhere it is unsigned.
                let signed = aligned(s, a, b).and_then(|axis| {
                    let off = vals[2 * b + axis] - vals[2 * a + axis];
                    if off != 0.0 {
                        signs[ci] = Some(off.signum());
                    }
                    let sg = signs[ci]?;
                    (off == 0.0 && d > 0.0).then_some((axis, sg * d))
                });
                match signed {
                    Some((0, dv)) => vec![Constraint::HorizontalDistance {
                        a: pv[a],
                        b: pv[b],
                        distance: dv,
                    }],
                    Some((_, dv)) => vec![Constraint::VerticalDistance {
                        a: pv[a],
                        b: pv[b],
                        distance: dv,
                    }],
                    None => vec![Constraint::Distance {
                        a: pv[a],
                        b: pv[b],
                        distance: d,
                    }],
                }
            }
            C::Len(l, d) => {
                let (a, b) = ln(l);
                vec![Constraint::Distance { a, b, distance: d }]
            }
            C::DX(a, b, d) => {
                let sg = sign(a, b, 0, signs);
                vec![Constraint::HorizontalDistance {
                    a: pv[a],
                    b: pv[b],
                    distance: sg * d,
                }]
            }
            C::DY(a, b, d) => {
                let sg = sign(a, b, 1, signs);
                vec![Constraint::VerticalDistance {
                    a: pv[a],
                    b: pv[b],
                    distance: sg * d,
                }]
            }
            C::OnCirc(p, k) => vec![Constraint::OnCircle {
                p: pv[p],
                circle: cv[k],
            }],
            C::Rad(k, d) => vec![Constraint::Radius {
                circle: cv[k],
                radius: d,
            }],
            C::EqR(a, b) => vec![Constraint::EqualRadius { a: cv[a], b: cv[b] }],
            C::EqLen(a, b) => {
                let ((a0, b0), (a1, b1)) = (ln(a), ln(b));
                vec![Constraint::EqualLength { a0, b0, a1, b1 }]
            }
            C::TanLineCirc(l, k) => {
                let (a, b) = ln(l);
                let circle = cv[k];
                if let Some(p) = touch.as_ref().and_then(|t| t.line_circle(l, k)) {
                    vec![Constraint::TangentLineAt {
                        circle,
                        a,
                        b,
                        p: pv[p],
                    }]
                } else {
                    // The side the centre is on when first solved, kept (as the DX sign).
                    let sg = *signs[ci].get_or_insert_with(|| {
                        let (la, lb) = s.lines[l];
                        let at = |i: usize| (vals[2 * i], vals[2 * i + 1]);
                        if line_dist(at(s.circles[k].0), at(la), at(lb)) < 0.0 {
                            -1.0
                        } else {
                            1.0
                        }
                    });
                    let side = if sg > 0.0 { Side::Left } else { Side::Right };
                    vec![Constraint::TangentLine { circle, a, b, side }]
                }
            }
            C::TanCircles(ka, kb) => {
                let (a, b) = (cv[ka], cv[kb]);
                if let Some(p) = touch.as_ref().and_then(|t| t.circles(ka, kb)) {
                    vec![Constraint::TangentCirclesAt { a, b, p: pv[p] }]
                } else {
                    // The contact nearest to holding at the start, kept.
                    let code = *signs[ci].get_or_insert_with(|| {
                        let n = 2 * s.pts.len();
                        let at = |i: usize| (vals[2 * i], vals[2 * i + 1]);
                        let (ca, cb) = (at(s.circles[ka].0), at(s.circles[kb].0));
                        let (ra, rb) = (vals[n + ka], vals[n + kb]);
                        let d = (cb.0 - ca.0).hypot(cb.1 - ca.1);
                        let gaps = [
                            (d - (ra + rb)).abs(),
                            (d - (ra - rb)).abs(),
                            (d - (rb - ra)).abs(),
                        ];
                        let best = (0..3)
                            .min_by(|&i, &j| gaps[i].total_cmp(&gaps[j]))
                            .unwrap_or(0);
                        best as f64
                    });
                    let contact = match code as usize {
                        0 => Contact::Outside,
                        1 => Contact::BInsideA,
                        _ => Contact::AInsideB,
                    };
                    vec![Constraint::TangentCircles { a, b, contact }]
                }
            }
            C::Conc(a, b) => vec![Constraint::Coincident {
                a: cv[a].centre,
                b: cv[b].centre,
            }],
            C::PCDist(p, k, d, inside) => vec![Constraint::PointCircleDistance {
                p: pv[p],
                circle: cv[k],
                gap: if inside { -d } else { d },
            }],
            C::LCDist(l, k, d, inside) => {
                let (a, b) = ln(l);
                // The side the centre is on when first solved, kept (as `TanLineCirc`).
                let sg = *signs[ci].get_or_insert_with(|| {
                    let (la, lb) = s.lines[l];
                    let at = |i: usize| (vals[2 * i], vals[2 * i + 1]);
                    if line_dist(at(s.circles[k].0), at(la), at(lb)) < 0.0 {
                        -1.0
                    } else {
                        1.0
                    }
                });
                let side = if sg > 0.0 { Side::Left } else { Side::Right };
                vec![Constraint::LineCircleDistance {
                    circle: cv[k],
                    a,
                    b,
                    side,
                    gap: if inside { -d } else { d },
                }]
            }
            C::CircDist(ka, kb, g, lie) => {
                let (a, b) = (cv[ka], cv[kb]);
                let (contact, gap) = match lie {
                    Lie::Apart => (Contact::Outside, g),
                    Lie::Crossing => (Contact::Outside, -g),
                    Lie::Nested => {
                        // Which circle is outside, from the radii at the start, kept: the
                        // pin's unsigned wall also holds with the radii swapped.
                        let n = 2 * s.pts.len();
                        let sg = *signs[ci].get_or_insert_with(|| {
                            if vals[n + ka] >= vals[n + kb] {
                                1.0
                            } else {
                                -1.0
                            }
                        });
                        let contact = if sg > 0.0 {
                            Contact::BInsideA
                        } else {
                            Contact::AInsideB
                        };
                        (contact, g)
                    }
                };
                vec![Constraint::CircleCircleDistance { a, b, contact, gap }]
            }
            C::Diam(k, d) => vec![Constraint::Radius {
                circle: cv[k],
                radius: d / 2.0,
            }],
            C::PLDist(q, l, d) => {
                let (a, b) = ln(l);
                // The side the point is on when first solved, kept through edits (and
                // through 0, the pin's `keep_sides_at_zero`); on the line at the start, left.
                let sg = *signs[ci].get_or_insert_with(|| {
                    let (la, lb) = s.lines[l];
                    let at = |i: usize| (vals[2 * i], vals[2 * i + 1]);
                    if line_dist(at(q), at(la), at(lb)) < 0.0 {
                        -1.0
                    } else {
                        1.0
                    }
                });
                let side = if sg > 0.0 { Side::Left } else { Side::Right };
                vec![Constraint::PointLineDistance {
                    p: pv[q],
                    a,
                    b,
                    side,
                    distance: d,
                }]
            }
            C::Par(a, b) => {
                let ((a0, b0), (a1, b1)) = (ln(a), ln(b));
                vec![Constraint::Parallel { a0, b0, a1, b1 }]
            }
            C::Perp(a, b) => {
                let ((a0, b0), (a1, b1)) = (ln(a), ln(b));
                vec![Constraint::Perpendicular { a0, b0, a1, b1 }]
            }
            C::Ang(a, b, v, f) => {
                let ((a0, b0), (a1, b1)) = (ln(a), ln(b));
                let angle = v + if f { std::f64::consts::PI } else { 0.0 };
                vec![Constraint::Angle {
                    a0,
                    b0,
                    a1,
                    b1,
                    angle,
                }]
            }
        };
        for m in made {
            sys.add(m).map_err(|e| format!("refused when added: {e}"))?;
            owner.push(ci);
        }
    }
    Ok(Built { sys, owner })
}

/// The axis along which a distance between `a` and `b` runs when the scene holds them level
/// (0, along x) or plumb (1, along y).
fn aligned(s: &Scene, a: usize, b: usize) -> Option<usize> {
    let pair = |p: usize, q: usize| (p, q) == (a, b) || (p, q) == (b, a);
    s.cons.iter().find_map(|c| match *c {
        C::HPts(p, q) if pair(p, q) => Some(0),
        C::VPts(p, q) if pair(p, q) => Some(1),
        C::Hor(l) if pair(s.lines[l].0, s.lines[l].1) => Some(0),
        C::Ver(l) if pair(s.lines[l].0, s.lines[l].1) => Some(1),
        _ => None,
    })
}

/// Where a tangency touches, as the pin finds it: a point lying on the round curve (an arc's
/// end, a point held on it) tied by `Coincident` constraints (possibly none) to a point lying
/// on the other curve (a line's end, a point held on it, its midpoint). With one, the tangency
/// is read at that point; without, the touch-free form, whose touch point is a double root.
struct Touch {
    class: Vec<usize>,
    on_line: Vec<Vec<usize>>,
    on_circle: Vec<Vec<usize>>,
}

impl Touch {
    fn new(s: &Scene) -> Self {
        fn root(parent: &mut [usize], mut i: usize) -> usize {
            while parent[i] != i {
                parent[i] = parent[parent[i]];
                i = parent[i];
            }
            i
        }
        let mut parent: Vec<usize> = (0..s.pts.len()).collect();
        let mut on_line: Vec<Vec<usize>> = s.lines.iter().map(|&(a, b)| vec![a, b]).collect();
        let mut on_circle: Vec<Vec<usize>> = vec![Vec::new(); s.circles.len()];
        for c in &s.cons {
            match *c {
                C::Coin(a, b) => {
                    let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
                    parent[ra.max(rb)] = ra.min(rb);
                }
                C::OnLine(p, l) | C::Mid(p, l) => on_line[l].push(p),
                C::OnCirc(p, k) => on_circle[k].push(p),
                _ => {}
            }
        }
        let class = (0..s.pts.len()).map(|i| root(&mut parent, i)).collect();
        Self {
            class,
            on_line,
            on_circle,
        }
    }
    fn meet(&self, round: &[usize], other: &[usize]) -> Option<usize> {
        round
            .iter()
            .copied()
            .find(|&p| other.iter().any(|&q| self.class[q] == self.class[p]))
    }
    fn line_circle(&self, l: usize, k: usize) -> Option<usize> {
        self.meet(&self.on_circle[k], &self.on_line[l])
    }
    fn circles(&self, a: usize, b: usize) -> Option<usize> {
        self.meet(&self.on_circle[b], &self.on_circle[a])
    }
}

/// Solves from `start` keeping the turns of `reference`, the values before the step
/// (`None`: the start's own, as the pin's ignored reference).
fn scx_solve(b: &Built, start: &[f64], reference: Option<&[f64]>, least: bool, stop: &Stop) -> Got {
    let res = Resolution::DEFAULT;
    let objective = if least {
        Objective::LeastMotion
    } else {
        Objective::Feasible
    };
    match solve_from(
        &b.sys,
        start,
        reference.unwrap_or(start),
        res,
        Prepare::Construct,
        objective,
        &mut Budget::unlimited(),
        stop,
    ) {
        Ok(solved) => {
            let (dof, redundant) = match analyze(
                &b.sys,
                &solved.values,
                res,
                &mut Budget::unlimited(),
                &Stop::new(),
            ) {
                Ok(a) => (a.dof(), a.redundant.len()),
                Err(e) => return Got::Refused(format!("rank analysis refused: {e}")),
            };
            Got::Solved {
                values: solved.values,
                dof,
                redundant,
            }
        }
        Err(SolveError::Inconsistent { unmet, .. }) => {
            let mut named: Vec<usize> = unmet
                .iter()
                .map(|u: &scx_sketch::Unmet| b.owner[u.constraint.index()])
                .collect();
            named.dedup();
            Got::Conflict { named }
        }
        Err(SolveError::Collapsed { constraints, .. }) => {
            let mut named: Vec<usize> = constraints.iter().map(|c| b.owner[c.index()]).collect();
            named.dedup();
            Got::Conflict { named }
        }
        Err(SolveError::Cancelled) => Got::Cancelled,
        Err(SolveError::Degenerate { constraint, cause }) => Got::Refused(format!(
            "degenerate: constraint {} ({cause})",
            b.owner[constraint.index()]
        )),
        Err(e) => Got::Refused(short(&e)),
    }
}

fn short(e: &SolveError) -> String {
    match e {
        SolveError::Start(_) => "start refused".into(),
        SolveError::Reference(_) => "reference refused".into(),
        SolveError::Exhausted { .. } => "budget exhausted".into(),
        SolveError::Cancelled => "cancelled".into(),
        SolveError::Degenerate { .. } => "degenerate".into(),
        SolveError::Inconsistent { .. } => "inconsistent".into(),
        SolveError::Collapsed { .. } => "collapsed".into(),
    }
}

fn _unused(_: ConstraintId) {}

/// Runs a case; returns the outcome and its detail.
fn run_case(c: &Case) -> Row {
    let mut scene = c.scene.clone();
    let mut vals: Vec<f64> = scene.pts.iter().flat_map(|&(x, y)| [x, y]).collect();
    vals.extend(scene.circles.iter().map(|&(_, r)| r));
    let mut signs: Vec<Option<f64>> = Vec::new();
    let mut diffs: Vec<String> = Vec::new();
    let mut refused_named: Option<Vec<usize>> = None;
    let mut last_dof: Option<usize> = None;
    for (si, st) in c.steps.iter().enumerate() {
        for &(ci, v) in &st.edit {
            scene.cons[ci] = scene.cons[ci].with_value(v);
        }
        scene.cons.extend(st.add.iter().copied());
        for (w, pts) in &st.reworld {
            scene.worlds[*w].clone_from(pts);
        }
        let before = vals.clone();
        let mut held = Vec::new();
        // The pierced points, placed at the crossings before the solve (the pin's
        // `place_pierced_points`); a curve that never crosses is refused naming the
        // constraint (the pin's `add_constraint` check).
        let mut unpierced = Vec::new();
        for (ci, cn) in scene.cons.iter().enumerate() {
            if let C::Pierce(p, w) = *cn {
                let world: Vec<Point3> = scene.worlds[w]
                    .iter()
                    .map(|&(x, y, z)| Point3::new(x, y, z))
                    .collect();
                match pierce_point(&Frame::WORLD, &world) {
                    Ok(at) => {
                        vals[2 * p] = at.x;
                        vals[2 * p + 1] = at.y;
                    }
                    Err(e) => unpierced.push((ci, e)),
                }
            }
        }
        if let Some(&(ci, e)) = unpierced.first() {
            if st.want.fails {
                refused_named = Some(unpierced.iter().map(|u| u.0).collect());
            } else {
                diffs.push(format!("step {si}: pierce {ci} refused: {e}"));
            }
            vals = before;
            continue;
        }
        for &(p, x, y) in &st.hold {
            vals[2 * p] = x;
            vals[2 * p + 1] = y;
            held.push(p);
        }
        let built = match build(&scene, &mut signs, &before, &held) {
            Ok(b) => b,
            Err(e) => {
                diffs.push(format!("step {si}: {e}"));
                break;
            }
        };
        let stop = Stop::new();
        if st.cancel {
            stop.set();
        }
        let reference = c.reference.then_some(before.as_slice());
        let got = scx_solve(&built, &vals, reference, c.least, &stop);
        let tag = |m: String| format!("step {si}: {m}");
        let w = &st.want;
        match got {
            Got::Cancelled => {
                if !w.cancelled {
                    diffs.push(tag("scx cancelled".into()));
                }
                vals = before;
            }
            Got::Refused(why) => {
                diffs.push(tag(format!("scx refused: {why}")));
                vals = before;
            }
            Got::Conflict { named } => {
                if w.fails {
                    if named.is_empty() {
                        diffs.push(tag("scx failed without naming a constraint".into()));
                    } else {
                        refused_named = Some(named);
                    }
                } else {
                    diffs.push(tag(format!(
                        "scx found a conflict, named {named:?}, where the pin solves"
                    )));
                }
                vals = before;
            }
            Got::Solved {
                values,
                dof,
                redundant,
            } => {
                if w.fails {
                    diffs.push(tag("scx solved where the pin refuses".into()));
                } else if w.cancelled {
                    diffs.push(tag("scx solved a cancelled solve".into()));
                } else {
                    last_dof = Some(dof);
                    if let Some(d) = w.dof
                        && d != dof
                    {
                        diffs.push(tag(format!("dof {dof}, wanted {d}")));
                    }
                    if let Some(r) = w.redundant
                        && r != redundant
                    {
                        diffs.push(tag(format!("{redundant} redundant, wanted {r}")));
                    }
                    for &(p, x, y, tol) in &w.at {
                        let g = pos(&values, p);
                        let e = (g.0 - x).hypot(g.1 - y);
                        if e > tol || !e.is_finite() {
                            diffs.push(tag(format!(
                                "point {p} at ({:.4}, {:.4}), wanted ({x:.4}, {y:.4}) within {tol:e}",
                                g.0, g.1
                            )));
                        }
                    }
                    for &(a, b, cc) in &w.keep {
                        if turn(&values, a, b, cc) != turn(&before, a, b, cc) {
                            diffs.push(tag(format!(
                                "the turn {a}-{b}-{cc} flipped; the pin keeps it"
                            )));
                        }
                    }
                    for &(a, b, cc) in &w.flip {
                        if turn(&values, a, b, cc) == turn(&before, a, b, cc) {
                            diffs
                                .push(tag(format!("the turn {a}-{b}-{cc} kept; the pin flips it")));
                        }
                    }
                    for &(a, b, x, y) in &w.dir {
                        let (pa, pb) = (pos(&values, a), pos(&values, b));
                        let n = (pb.0 - pa.0).hypot(pb.1 - pa.1);
                        let (ux, uy) = ((pb.0 - pa.0) / n, (pb.1 - pa.1) / n);
                        let e = (ux - x).hypot(uy - y);
                        if e > 1e-6 || !e.is_finite() {
                            diffs.push(tag(format!(
                                "{a} -> {b} points ({ux:.6}, {uy:.6}), wanted ({x}, {y})"
                            )));
                        }
                    }
                    for &(a, b, d) in &w.apart {
                        let (pa, pb) = (pos(&values, a), pos(&values, b));
                        let n = (pb.0 - pa.0).hypot(pb.1 - pa.1);
                        if n.partial_cmp(&d) != Some(std::cmp::Ordering::Greater) {
                            diffs
                                .push(tag(format!("{a} and {b} are {n:e} apart, want over {d:e}")));
                        }
                    }
                    let mut worst = 0.0f64;
                    for cn in &scene.cons {
                        for r in residuals(&scene, *cn, &values) {
                            worst = worst.max(r.abs());
                        }
                    }
                    if worst > w.met.unwrap_or(MET) || !worst.is_finite() {
                        diffs.push(tag(format!("a constraint is off by {worst:.2e}")));
                    }
                    vals = values;
                }
            }
        }
    }
    let key = c.key.clone();
    if !diffs.is_empty() {
        diffs.truncate(3);
        return Row {
            key,
            outcome: "differs",
            detail: diffs.join("; "),
        };
    }
    if let Some(named) = refused_named {
        return Row {
            key,
            outcome: "refused-by-name",
            detail: format!("named {named:?}"),
        };
    }
    let outcome = match c.basis {
        Basis::Truth => "match-truth",
        Basis::Pin => "match-pin",
    };
    let detail = last_dof.map_or_else(|| "cancelled".to_string(), |d| format!("dof {d}"));
    Row {
        key,
        outcome,
        detail,
    }
}

// ---------------------------------------------------------------------------------------
// The cases, from the pin's sketch tests. The key is `<file>::<test>`, `#` a variant.
// ---------------------------------------------------------------------------------------

/// The pin tests' generator: a linear congruential stream (Knuth's MMIX constants).
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + self.next() * (hi - lo)
    }
    fn sign(&mut self) -> f64 {
        if self.next() < 0.5 { 1.0 } else { -1.0 }
    }
}

fn step(want: Want) -> Step {
    Step {
        want,
        ..Step::default()
    }
}

fn case(key: &str, basis: Basis, scene: Scene, steps: Vec<Step>) -> Case {
    Case {
        key: key.to_string(),
        basis,
        least: false,
        reference: true,
        scene,
        steps,
    }
}

/// `n` by `n` grid of points 10 apart, jittered by an LCG, one corner fixed, every
/// neighbouring pair level or plumb at a distance of 10.
fn grid(n: usize) -> (Scene, usize) {
    let mut s = Scene::new();
    let mut rnd = Lcg(12345);
    let mut id = vec![vec![0; n]; n];
    for (r, row) in id.iter_mut().enumerate() {
        for (c, slot) in row.iter_mut().enumerate() {
            let (jx, jy) = if r == 0 && c == 0 {
                (0.0, 0.0)
            } else {
                (rnd.next() * 2.0 - 1.0, rnd.next() * 2.0 - 1.0)
            };
            *slot = s.pt(c as f64 * 10.0 + jx, r as f64 * 10.0 + jy);
        }
    }
    s.add(C::Fix(id[0][0]));
    let rows = id
        .iter()
        .flat_map(|row| row.windows(2).map(|w| (w[0], w[1], true)));
    let cols = (0..n).flat_map(|c| id.windows(2).map(move |w| (w[0][c], w[1][c], false)));
    for (p, q, horizontal) in rows.chain(cols).collect::<Vec<_>>() {
        let l = s.line(p, q);
        s.add(if horizontal { C::Hor(l) } else { C::Ver(l) });
        s.add(C::Dist(p, q, 10.0));
    }
    let last = id[n - 1][n - 1];
    (s, last)
}

const BRACKET: [(f64, f64); 5] = [
    (0.0, 0.0),
    (60.0, 0.0),
    (10.0, 30.0),
    (45.0, 35.0),
    (25.0, 55.0),
];
const BRACKET_PAIRS: [(usize, usize); 6] = [(2, 3), (3, 4), (2, 4), (0, 2), (0, 4), (1, 3)];

fn bracket(shift: (f64, f64)) -> (Scene, Vec<usize>) {
    let mut s = Scene::new();
    let ids: Vec<usize> = BRACKET
        .iter()
        .enumerate()
        .map(|(i, p)| {
            if i < 2 {
                s.pt(p.0, p.1)
            } else {
                s.pt(p.0 + shift.0, p.1 + shift.1)
            }
        })
        .collect();
    s.add(C::Fix(ids[0]));
    s.add(C::Fix(ids[1]));
    s.dists(&ids, &BRACKET_PAIRS, &BRACKET);
    (s, ids)
}

fn cases() -> Vec<Case> {
    use Basis::{Pin, Truth};
    let mut out: Vec<Case> = Vec::new();

    // tests.rs ----------------------------------------------------------------------
    {
        let mut s = Scene::new();
        let (ids, l) = s.rect([(0.3, -0.2), (38.0, 1.0), (41.0, 29.0), (-1.0, 31.0)]);
        s.add(C::Hor(l[0]));
        s.add(C::Hor(l[2]));
        s.add(C::Ver(l[1]));
        s.add(C::Ver(l[3]));
        s.add(C::Coin(ids[0], 0));
        s.add(C::Len(l[0], 40.0));
        s.add(C::Len(l[1], 30.0));
        let want1 = Want {
            dof: Some(0),
            at: vec![
                at(ids[0], 0.0, 0.0),
                at(ids[1], 40.0, 0.0),
                at(ids[2], 40.0, 30.0),
            ],
            ..Want::default()
        };
        let want2 = Want {
            dof: Some(0),
            at: vec![at(ids[1], 55.0, 0.0)],
            ..Want::default()
        };
        out.push(case(
            "tests.rs::fully_constrained_rectangle",
            Truth,
            s,
            vec![
                step(want1),
                Step {
                    edit: vec![(5, 55.0)],
                    want: want2,
                    ..Step::default()
                },
            ],
        ));
    }
    for fixed in [false, true] {
        for (vname, value) in [("0", 0.0), ("1e-12", 1e-12)] {
            let mut s = Scene::new();
            let (p, q) = if fixed {
                (0, s.pt(0.0, 0.0))
            } else {
                let p = s.pt(2.0, 3.0);
                (p, s.pt(2.0, 3.0))
            };
            s.add(C::Dist(p, q, value));
            let (px, py) = if fixed { (0.0, 0.0) } else { (2.0, 3.0) };
            let want = Want {
                dof: Some(if fixed { 0 } else { 2 }),
                redundant: Some(0),
                at: vec![at_tol(q, px, py, 1e-8)],
                ..Want::default()
            };
            out.push(case(
                &format!("tests.rs::zero_distance_matches_coincident#fixed={fixed},value={vname}"),
                Pin,
                s,
                vec![step(want)],
            ));
        }
    }
    for vertical in [false, true] {
        let mut s = Scene::new();
        let q = s.pt(3.0, 4.0);
        if vertical {
            s.add(C::DY(0, q, 4.0));
            s.add(C::DX(0, q, 3.0));
        } else {
            s.add(C::DX(0, q, 3.0));
            s.add(C::DY(0, q, 4.0));
        }
        let steps = [0.0, 0.5, 0.0, 3.0]
            .iter()
            .map(|&value| Step {
                edit: vec![(0, value)],
                want: Want {
                    dof: Some(0),
                    redundant: Some(0),
                    at: vec![if vertical {
                        at(q, 3.0, value)
                    } else {
                        at(q, value, 4.0)
                    }],
                    ..Want::default()
                },
                ..Step::default()
            })
            .collect();
        out.push(case(
            &format!(
                "tests.rs::component_distance_edited_from_zero_opens_again#vertical={vertical}"
            ),
            Truth,
            s,
            steps,
        ));
    }
    {
        let mut s = Scene::new();
        let a = s.pt(0.0, 0.0);
        let b = s.pt(10.0, 0.0);
        let l = s.line(a, b);
        s.add(C::Fix(a));
        s.add(C::Len(l, 0.0));
        let want = Want {
            dof: Some(0),
            redundant: Some(0),
            at: vec![at_tol(b, 0.0, 0.0, 1e-6)],
            ..Want::default()
        };
        out.push(case(
            "tests.rs::zero_length_keeps_the_line_constrained",
            Truth,
            s,
            vec![step(want)],
        ));
    }
    for least in [false, true] {
        let mut s = Scene::new();
        let a = s.pt(0.0, 0.0);
        let b = s.pt(10.0, 1.0);
        let l = s.line(a, b);
        s.add(C::Hor(l));
        let mut want = want_ok(3);
        if least {
            want.at = vec![at_tol(a, 0.0, 0.5, 0.05), at_tol(b, 10.0, 0.5, 0.05)];
        }
        let mut c = case(
            &format!(
                "tests.rs::under_constrained_reports_dof#{}",
                if least { "least-motion" } else { "feasible" }
            ),
            Pin,
            s,
            vec![step(want)],
        );
        c.least = least;
        out.push(c);
    }
    {
        let mut s = Scene::new();
        let a = s.pt(0.0, 0.0);
        let b = s.pt(10.0, 0.0);
        let l = s.line(a, b);
        s.add(C::Hor(l));
        s.add(C::Ver(l));
        s.add(C::Len(l, 10.0));
        let want = Want {
            fails: true,
            ..Want::default()
        };
        out.push(case(
            "tests.rs::conflicting_constraints_fail_and_restore",
            Truth,
            s,
            vec![step(want)],
        ));
    }
    {
        let mut s = Scene::new();
        let (_, l) = s.rect([(0.3, -0.2), (38.0, 1.0), (41.0, 29.0), (-1.0, 31.0)]);
        s.add(C::Hor(l[0]));
        s.add(C::Hor(l[2]));
        s.add(C::Ver(l[1]));
        s.add(C::Ver(l[3]));
        s.add(C::Len(l[0], 40.0));
        s.add(C::Len(l[1], 30.0));
        out.push(case(
            "tests.rs::cancelled_solve_stops_and_restores",
            Pin,
            s,
            vec![
                Step {
                    cancel: true,
                    want: Want {
                        cancelled: true,
                        ..Want::default()
                    },
                    ..Step::default()
                },
                step(want_ok(2)),
            ],
        ));
    }
    {
        let mut s = Scene::new();
        for i in 0..150 {
            let o = i as f64 * 50.0;
            let (_, l) = s.rect([(o, 0.0), (o + 40.0, 0.5), (o + 40.5, 30.0), (o - 0.3, 30.2)]);
            s.dimension_rect(l, 40.0, 30.0);
        }
        out.push(case(
            "tests.rs::large_sketch_solves_fast",
            Truth,
            s,
            vec![step(want_ok(300))],
        ));
    }
    {
        let mut s = Scene::new();
        let mut prev = 0;
        let mut ids = Vec::new();
        for i in 0..300 {
            let p = s.pt(
                (i + 1) as f64 * 10.0 + 0.3,
                if i % 2 == 0 { 0.4 } else { -0.2 },
            );
            let l = s.line(prev, p);
            s.add(C::Hor(l));
            s.add(C::Len(l, 10.0));
            ids.push(p);
            prev = p;
        }
        let want = Want {
            dof: Some(0),
            at: vec![at(ids[0], 10.0, 0.0), at(ids[299], 3000.0, 0.0)],
            ..Want::default()
        };
        out.push(case(
            "tests.rs::long_connected_chain_solves",
            Truth,
            s,
            vec![step(want)],
        ));
    }
    for vertical in [false, true] {
        for value in [0.0, 0.5, 1.0] {
            let mut s = Scene::new();
            let q = if vertical {
                s.pt(10.0, 3.0)
            } else {
                s.pt(3.0, 10.0)
            };
            s.add(if vertical {
                C::DX(0, q, 10.0)
            } else {
                C::DY(0, q, 10.0)
            });
            let added = if vertical {
                C::DY(0, q, value)
            } else {
                C::DX(0, q, value)
            };
            let want2 = Want {
                dof: Some(0),
                redundant: Some(0),
                at: vec![if vertical {
                    at(q, 10.0, value)
                } else {
                    at(q, value, 10.0)
                }],
                ..Want::default()
            };
            out.push(case(
                &format!("tests.rs::zero_component_dimensions_keep_independent_rank#vertical={vertical},value={value}"),
                Truth,
                s,
                vec![
                    step(want_ok(1)),
                    Step {
                        add: vec![added],
                        want: want2,
                        ..Step::default()
                    },
                ],
            ));
        }
    }

    // construct_tests.rs --------------------------------------------------------------
    {
        const TRUE: [(f64, f64); 6] = [
            (0.0, 0.0),
            (40.0, 0.0),
            (18.0, 30.0),
            (8.0, 55.0),
            (52.0, 48.0),
            (30.0, 80.0),
        ];
        const PAIRS: [(usize, usize); 9] = [
            (0, 1),
            (1, 2),
            (2, 0),
            (3, 4),
            (4, 5),
            (5, 3),
            (0, 3),
            (1, 4),
            (2, 5),
        ];
        let mut s = Scene::new();
        let ids: Vec<usize> = TRUE
            .iter()
            .enumerate()
            .map(|(i, p)| {
                let at = if i == 0 {
                    *p
                } else {
                    (
                        p.0 + 1.5 * ((i * 7 % 5) as f64 - 2.0),
                        p.1 - 1.2 * ((i * 3 % 4) as f64 - 1.5),
                    )
                };
                s.pt(at.0, at.1)
            })
            .collect();
        s.add(C::Fix(ids[0]));
        let l = s.line(ids[0], ids[1]);
        s.add(C::Hor(l));
        s.dists(&ids, &PAIRS, &TRUE);
        out.push(case(
            "construct_tests.rs::triconnected_linkage_still_solves_exactly",
            Truth,
            s,
            vec![step(want_ok(0))],
        ));
    }
    {
        let (mut s, corner) = grid(8);
        let (cx, cy) = s.pts[corner];
        let q = s.pt(cx + 7.0, cy);
        s.add(C::Dist(corner, q, 5.0));
        let mut want = want_ok(1);
        want.at = vec![at_tol(corner, 70.0, 70.0, 1e-9)];
        out.push(case(
            "construct_tests.rs::lm_iterates_on_what_the_construction_leaves",
            Truth,
            s,
            vec![step(want)],
        ));
    }
    {
        let (mut s, corner) = grid(4);
        let (cx, cy) = s.pts[corner];
        let q = s.pt(cx + 7.0, cy);
        s.add(C::Dist(corner, q, 5.0));
        s.add(C::Dist(corner, q, 9.0));
        out.push(case(
            "construct_tests.rs::a_failed_pinned_solve_is_retried_once",
            Truth,
            s,
            vec![step(Want {
                fails: true,
                ..Want::default()
            })],
        ));
    }
    {
        let mut s = Scene::new();
        let a = s.pt(0.0, 0.0);
        let b = s.pt(40.0, 0.0);
        let c = s.pt(20.0, 15.0);
        s.add(C::Fix(a));
        s.add(C::Dist(a, c, 25.0));
        s.add(C::Dist(b, c, 25.0));
        out.push(case(
            "construct_tests.rs::dragging_a_base_across_and_back_returns_to_the_start",
            Pin,
            s,
            vec![
                Step {
                    hold: vec![(b, -40.0, 0.0)],
                    want: Want {
                        dof: Some(0),
                        keep: vec![(a, b, c)],
                        ..Want::default()
                    },
                    ..Step::default()
                },
                Step {
                    hold: vec![(b, 40.0, 0.0)],
                    want: Want {
                        dof: Some(0),
                        at: vec![at(c, 20.0, 15.0)],
                        ..Want::default()
                    },
                    ..Step::default()
                },
            ],
        ));
    }
    {
        let mut s = Scene::new();
        let a = s.pt(0.0, 0.0);
        let d = s.pt(-10.0, 25.0);
        let b = s.pt(40.0, 0.0);
        let c = s.pt(20.0, 15.0);
        s.add(C::Fix(a));
        s.add(C::Fix(b));
        s.add(C::Dist(a, c, 26.0));
        s.add(C::Dist(b, c, 26.0));
        s.add(C::Dist(a, d, 28.0));
        s.add(C::Dist(c, d, 30.0));
        let want = Want {
            dof: Some(0),
            at: vec![at_tol(c, 20.0, 276.0f64.sqrt(), 1e-9)],
            ..Want::default()
        };
        out.push(case(
            "construct_tests.rs::points_out_of_dependency_order_are_seeded",
            Truth,
            s,
            vec![step(want)],
        ));
    }
    for (name, o, c_at, r2) in [
        (
            "construct_tests.rs::far_from_the_origin_a_flat_triangle_still_has_two_branches#flat",
            (1e5, 1e5),
            (20.0, 0.05),
            20.0f64.hypot(0.05),
        ),
        (
            "construct_tests.rs::far_from_the_origin_a_flat_triangle_still_has_two_branches#near-concentric",
            (1e6, 1e6),
            (0.5, -(100.0f64 - 0.25).sqrt()),
            10.0,
        ),
    ] {
        let mut s = Scene::new();
        let flat = r2 < 20.5 && r2 > 19.0;
        let (bx, cx, cy) = if flat {
            (40.0, 20.0, 0.05)
        } else {
            (1.0, 0.4, -9.0)
        };
        let a = s.pt(o.0, o.1);
        let b = s.pt(o.0 + bx, o.1);
        let c = s.pt(o.0 + cx, o.1 + cy);
        s.add(C::Fix(a));
        s.add(C::Fix(b));
        s.add(C::Dist(a, c, r2));
        s.add(C::Dist(b, c, r2));
        let want = Want {
            dof: Some(0),
            at: vec![at_tol(c, o.0 + c_at.0, o.1 + c_at.1, 1e-6)],
            ..Want::default()
        };
        out.push(case(name, Truth, s, vec![step(want)]));
    }
    {
        let mut s = Scene::new();
        let a = s.pt(0.0, 0.0);
        let b = s.pt(40.0, 0.0);
        let c = s.pt(18.0, 3.0);
        s.add(C::Fix(a));
        s.add(C::Fix(b));
        s.add(C::Dist(a, c, 15.0));
        s.add(C::Dist(b, c, 25.0));
        let want = Want {
            dof: Some(0),
            at: vec![at_tol(c, 15.0, 0.0, 1e-3)],
            ..Want::default()
        };
        out.push(case(
            "construct_tests.rs::touching_loci_are_left_to_lm",
            Truth,
            s,
            vec![step(want)],
        ));
    }
    for dx in [32.0, 31.0] {
        let mut s = Scene::new();
        let p = s.pt(10.0, 10.0);
        let q = s.pt(0.0, -21.0);
        let r = s.pt(31.0, -17.0);
        s.add(C::Fix(p));
        let truth = [(10.0, 10.0), (-2.0, -20.0), (30.0, -20.0)];
        s.dists(&[p, q, r], &[(0, 1), (1, 2), (0, 2)], &truth);
        s.add(C::DX(q, r, dx));
        let mut want = want_ok(0);
        if dx == 32.0 {
            want.at = vec![at_tol(q, -2.0, -20.0, 1e-3), at_tol(r, 30.0, -20.0, 1e-3)];
        }
        out.push(case(
            &format!("construct_tests.rs::touching_cluster_merges_are_left_to_lm#dx={dx}"),
            Truth,
            s,
            vec![step(want)],
        ));
    }
    for extra in [0usize, 5] {
        let mut s = Scene::new();
        let p1 = s.pt(0.0, 0.0);
        let p2 = s.pt(0.0, 30.0);
        let p3 = s.pt(20.0, 30.0);
        s.add(C::Fix(p1));
        s.add(C::Dist(p1, p2, 30.0));
        s.add(C::Dist(p2, p3, 20.0));
        let mut want = want_ok(0);
        if extra == 0 {
            want.keep = vec![(p1, p3, p2)];
        } else {
            want.flip = vec![(p1, p3, p2)];
        }
        want.dof = None;
        let mut cs = case(
            &format!(
                "construct_tests.rs::short_reference_covers_its_points_and_long_one_is_ignored#extra={extra}"
            ),
            Pin,
            s,
            vec![Step {
                hold: vec![(p3, -20.0, 30.0)],
                want,
                ..Step::default()
            }],
        );
        // The pin ignores a reference longer than the sketch; scx takes none.
        cs.reference = extra == 0;
        out.push(cs);
    }
    {
        let mut s = Scene::new();
        let a = s.pt(0.0, 0.0);
        let b = s.pt(31.0, 39.0);
        let c = s.pt(60.0, 0.0);
        s.add(C::Fix(a));
        s.add(C::DX(a, b, 30.0));
        s.add(C::DY(a, b, 40.0));
        s.add(C::Dist(a, b, 60.0));
        s.add(C::Dist(a, c, 60.0));
        s.add(C::Dist(b, c, 50.0));
        out.push(case(
            "construct_tests.rs::inconsistent_offsets_are_not_placed",
            Truth,
            s,
            vec![step(Want {
                fails: true,
                ..Want::default()
            })],
        ));
    }
    {
        let mut s = Scene::new();
        let a = s.pt(0.0, 0.0);
        let b = s.pt(40.0, 0.0);
        let c = s.pt(21.0, 14.0);
        s.add(C::Fix(a));
        s.add(C::Fix(b));
        s.add(C::Dist(a, c, 25.0));
        s.add(C::Dist(b, c, 25.0));
        let p = s.pt(100.0, 0.0);
        let q = s.pt(130.0, 7.0);
        s.add(C::Dist(p, q, 10.0));
        s.add(C::Dist(p, q, 20.0));
        out.push(case(
            "construct_tests.rs::an_unseeded_failing_component_is_not_solved_twice",
            Truth,
            s,
            vec![step(Want {
                fails: true,
                ..Want::default()
            })],
        ));
    }
    {
        let mut s = Scene::new();
        let mut prev = s.pt(0.0, 0.0);
        s.add(C::Fix(prev));
        for i in 1..300 {
            let p = s.pt(i as f64 * 10.0, (i % 3) as f64);
            s.add(C::Dist(prev, p, 10.0));
            prev = p;
        }
        out.push(case(
            "construct_tests.rs::no_graph_is_built_where_the_decomposition_can_place_nothing",
            Truth,
            s,
            vec![step(want_ok(299))],
        ));
    }
    {
        let mut s = Scene::new();
        let mut widths = Vec::new();
        for k in 0..50 {
            let o = (k as f64 * 30.0, 100.0);
            let ps: Vec<usize> = [(0.0, 0.0), (20.0, 0.0), (20.0, 10.0), (0.0, 10.0)]
                .iter()
                .map(|d| s.pt(o.0 + d.0, o.1 + d.1))
                .collect();
            for i in 0..4 {
                let l = s.line(ps[i], ps[(i + 1) % 4]);
                s.add(if i % 2 == 0 { C::Hor(l) } else { C::Ver(l) });
                let ci = s.add(C::Len(l, if i % 2 == 0 { 20.0 } else { 10.0 }));
                if i % 2 == 0 {
                    widths.push(ci);
                }
            }
        }
        out.push(case(
            "construct_tests.rs::floating_rectangles_are_placed_by_their_reference_pose",
            Truth,
            s,
            vec![
                step(want_ok(100)),
                Step {
                    edit: vec![(widths[0], 26.0), (widths[1], 26.0)],
                    want: want_ok(100),
                    ..Step::default()
                },
            ],
        ));
    }

    // decompose_tests.rs --------------------------------------------------------------
    for (vname, shift) in [("0", (0.0, 0.0)), ("6", (6.0, -6.0))] {
        let (s, ids) = bracket(shift);
        let mut want = want_ok(0);
        if shift == (0.0, 0.0) {
            want.at = (2..5)
                .map(|i| at_tol(ids[i], BRACKET[i].0, BRACKET[i].1, 1e-9))
                .collect();
        } else {
            // Every triangle keeps its orientation: the pin's decomposition keeps them.
            want.keep = vec![
                (ids[2], ids[3], ids[4]),
                (ids[0], ids[2], ids[4]),
                (ids[0], ids[1], ids[3]),
            ];
        }
        out.push(case(
            &format!("decompose_tests.rs::canonical_bracket_is_placed_exactly#shift={vname}"),
            Truth,
            s,
            vec![step(want)],
        ));
    }
    for (vname, cy) in [("current", 15.0), ("reference", -15.0)] {
        let mut s = Scene::new();
        let a = s.pt(0.0, 0.0);
        let b = s.pt(40.0, 0.0);
        let c = s.pt(20.0, cy);
        s.add(C::Fix(a));
        s.add(C::Fix(b));
        s.add(C::Dist(a, c, 25.0));
        s.add(C::Dist(b, c, 25.0));
        let want = Want {
            dof: Some(0),
            at: vec![at_tol(c, 20.0, cy, 1e-9)],
            ..Want::default()
        };
        out.push(case(
            &format!("decompose_tests.rs::branch_follows_the_reference_not_the_current_geometry#start={vname}"),
            Truth,
            s,
            vec![step(want)],
        ));
    }
    {
        let mut s = Scene::new();
        let p = s.pt(10.0, 10.0);
        let q = s.pt(0.0, -21.0);
        let r = s.pt(31.0, -19.0);
        s.add(C::Fix(p));
        let truth = [(10.0, 10.0), (-2.0, -20.0), (30.0, -20.0)];
        s.dists(&[p, q, r], &[(0, 1), (1, 2), (0, 2)], &truth);
        let l = s.line(q, r);
        s.add(C::Hor(l));
        let want = Want {
            dof: Some(0),
            at: vec![at_tol(q, -2.0, -20.0, 1e-9), at_tol(r, 30.0, -20.0, 1e-9)],
            ..Want::default()
        };
        out.push(case(
            "decompose_tests.rs::rigid_cluster_with_a_horizontal_edge_is_oriented",
            Truth,
            s,
            vec![step(want)],
        ));
    }
    {
        let n = 20_000;
        let mut s = Scene::new();
        let mut last = 0;
        for i in 0..n {
            let (x, y) = ((i % 200) as f64 + 1.0, (i / 200) as f64 + 1.0);
            let q = s.pt(x, y);
            s.add(C::DX(0, q, x));
            s.add(C::DY(0, q, y));
            last = q;
        }
        let want = Want {
            dof: Some(0),
            at: vec![at_tol(last, 200.0, 100.0, 1e-9)],
            ..Want::default()
        };
        out.push(case(
            "decompose_tests.rs::work_is_bounded_on_a_star_of_oriented_pairs",
            Truth,
            s,
            vec![step(want)],
        ));
    }
    {
        let truth = [(0.0, 0.0), (12.0, 0.0), (6.0, 8.0), (6.0, 8.0), (20.0, 8.0)];
        let turned = |v: (f64, f64)| (v.0 * 0.98 - v.1 * 0.17, v.0 * 0.17 + v.1 * 0.98);
        let mut s = Scene::new();
        let ids: Vec<usize> = truth
            .iter()
            .enumerate()
            .map(|(i, t)| {
                let (x, y) = turned(*t);
                if i == 3 {
                    s.pt(x + 0.2, y - 0.1)
                } else {
                    s.pt(x, y)
                }
            })
            .collect();
        s.add(C::Fix(ids[0]));
        s.dists(
            &ids,
            &[(0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (0, 4), (1, 4)],
            &truth,
        );
        s.add(C::HPts(ids[2], ids[3]));
        s.add(C::HPts(ids[2], ids[4]));
        let want = Want {
            dof: Some(0),
            at: (0..5)
                .map(|i| at_tol(ids[i], truth[i].0, truth[i].1, 1e-9))
                .collect(),
            ..Want::default()
        };
        out.push(case(
            "decompose_tests.rs::orient_tries_every_bond",
            Truth,
            s,
            vec![step(want)],
        ));
    }
    {
        let mut s = Scene::new();
        let p = s.pt(0.0, 0.0);
        let q = s.pt(20.0, 0.0);
        let r = s.pt(10.0, 1.0);
        s.add(C::Fix(p));
        s.add(C::Coin(p, q));
        s.add(C::DX(q, r, 5.0));
        s.add(C::HPts(q, r));
        let want = Want {
            dof: Some(0),
            at: vec![at_tol(q, 0.0, 0.0, 1e-9), at_tol(r, -5.0, 0.0, 1e-9)],
            ..Want::default()
        };
        out.push(case(
            "decompose_tests.rs::signs_come_from_the_constrained_point_not_its_coincident_group",
            Pin,
            s,
            vec![step(want)],
        ));
    }
    {
        let mut s = Scene::new();
        let a = s.pt(0.0, 0.0);
        let b = s.pt(40.0, 0.0);
        let c = s.pt(20.0, -15.0);
        let d = s.pt(20.0, 15.0);
        s.add(C::Fix(a));
        s.add(C::Fix(b));
        s.add(C::Coin(c, d));
        s.add(C::Dist(a, d, 25.0));
        s.add(C::Dist(b, d, 25.0));
        let want = Want {
            dof: Some(0),
            at: vec![at_tol(c, 20.0, 15.0, 1e-9), at_tol(d, 20.0, 15.0, 1e-9)],
            ..Want::default()
        };
        out.push(case(
            "decompose_tests.rs::triangle_turn_comes_from_the_constrained_point",
            Pin,
            s,
            vec![step(want)],
        ));
    }
    {
        let mut s = Scene::new();
        let f = s.pt(0.0, 0.0);
        let e = s.pt(5.0, 0.0);
        let g = s.pt(-40.0, 0.0);
        let p = s.pt(-30.0, 10.0);
        let q = s.pt(-20.0, 3.0);
        s.add(C::Fix(f));
        s.add(C::Fix(e));
        s.add(C::Coin(f, g));
        let pts = [(-40.0, 0.0), (-30.0, 10.0), (-20.0, 3.0)];
        s.dists(&[g, p, q], &[(0, 1), (0, 2), (1, 2)], &pts);
        s.add(C::HPts(e, q));
        let radius = 409.0f64.sqrt();
        let want = Want {
            dof: Some(0),
            at: vec![at_tol(q, radius, 0.0, 1e-9)],
            ..Want::default()
        };
        out.push(case(
            "decompose_tests.rs::hinge_side_comes_from_the_constrained_pivot",
            Pin,
            s,
            vec![step(want)],
        ));
    }
    {
        let mut s = Scene::new();
        let a = s.pt(0.0, 0.0);
        let b = s.pt(40.0, 0.0);
        let c = s.pt(20.0, 10.0);
        let c2 = s.pt(21.0, 11.0);
        s.add(C::Fix(a));
        s.add(C::Fix(b));
        s.add(C::Dist(c, c2, 0.0));
        s.add(C::Dist(a, c, 25.0));
        s.add(C::Dist(b, c2, 25.0));
        let want = Want {
            dof: Some(0),
            at: vec![at_tol(c, 20.0, 15.0, 1e-9), at_tol(c2, 20.0, 15.0, 1e-9)],
            ..Want::default()
        };
        out.push(case(
            "decompose_tests.rs::zero_distance_joins_points",
            Truth,
            s,
            vec![step(want)],
        ));
    }
    {
        let mut s = Scene::new();
        let a = s.pt(0.0, 0.0);
        let b = s.pt(40.0, 0.0);
        let c = s.pt(20.0, 10.0);
        let c2 = s.pt(21.0, 11.0);
        s.add(C::Fix(a));
        s.add(C::Fix(b));
        s.add(C::Coin(c, c2));
        s.add(C::Dist(a, c, 25.0));
        let id = s.add(C::Dist(b, c2, 25.0));
        let want1 = Want {
            dof: Some(0),
            at: vec![at_tol(c, 20.0, 15.0, 1e-9), at_tol(c2, 20.0, 15.0, 1e-9)],
            ..Want::default()
        };
        out.push(case(
            "decompose_tests.rs::coincident_points_and_unreachable_triangles",
            Truth,
            s,
            vec![
                step(want1),
                Step {
                    edit: vec![(id, 5.0)],
                    want: Want {
                        fails: true,
                        ..Want::default()
                    },
                    ..Step::default()
                },
            ],
        ));
    }

    // continuation_tests.rs -----------------------------------------------------------
    {
        let mut s = Scene::new();
        let o = s.pt(0.0, 0.0);
        let p = s.pt(-10.0, -5.0);
        s.add(C::Fix(o));
        let dx = s.add(C::DX(o, p, 10.0));
        let dy = s.add(C::DY(o, p, 5.0));
        let mut steps = vec![step(want_ok(0))];
        for (c, value, want) in [
            (dy, 0.0, (-10.0, 0.0)),
            (dy, 5.0, (-10.0, -5.0)),
            (dx, 0.0, (0.0, -5.0)),
            (dx, 4.0, (-4.0, -5.0)),
        ] {
            steps.push(Step {
                edit: vec![(c, value)],
                want: Want {
                    dof: Some(0),
                    at: vec![at_tol(p, want.0, want.1, 1e-6)],
                    ..Want::default()
                },
                ..Step::default()
            });
        }
        out.push(case(
            "continuation_tests.rs::an_axis_distance_edited_through_zero_keeps_its_side",
            Pin,
            s,
            steps,
        ));
    }
    for vertical in [true, false] {
        let mut s = Scene::new();
        let o = s.pt(0.0, 0.0);
        let p = if vertical {
            s.pt(0.0, -5.0)
        } else {
            s.pt(-5.0, 0.0)
        };
        s.add(C::Fix(o));
        s.add(if vertical {
            C::VPts(o, p)
        } else {
            C::HPts(o, p)
        });
        let d = s.add(C::Dist(o, p, 5.0));
        let far = if vertical { (0.0, -5.0) } else { (-5.0, 0.0) };
        out.push(case(
            &format!("continuation_tests.rs::an_aligned_point_distance_edited_through_zero_keeps_its_side#vertical={vertical}"),
            Pin,
            s,
            vec![
                step(want_ok(0)),
                Step {
                    edit: vec![(d, 0.0)],
                    want: Want {
                        at: vec![at_tol(p, 0.0, 0.0, 1e-6)],
                        ..Want::default()
                    },
                    ..Step::default()
                },
                Step {
                    edit: vec![(d, 5.0)],
                    want: Want {
                        at: vec![at_tol(p, far.0, far.1, 1e-6)],
                        ..Want::default()
                    },
                    ..Step::default()
                },
            ],
        ));
    }

    // construct_rounds_tests.rs -------------------------------------------------------
    {
        let (o, u) = ((5.0f64, -3.0f64), (0.4f64.cos(), 0.4f64.sin()));
        let mut s = Scene::new();
        let p = s.pt(o.0, o.1);
        let z = s.pt(o.0 + u.0 * 12.0, o.1 + u.1 * 12.0);
        s.add(C::Fix(p));
        s.add(C::Fix(z));
        s.add(C::Dist(p, z, 12.0));
        let mut at_all = Vec::new();
        for j in 0..40 {
            let d = 20.0 + 3.0 * j as f64;
            let q = s.pt(o.0 + u.0 * d + 0.5, o.1 + u.1 * d - 0.4);
            let l = s.line(p, q);
            s.add(C::Dist(p, q, d));
            s.add(C::OnLine(z, l));
            at_all.push(at_tol(q, o.0 + u.0 * d, o.1 + u.1 * d, 1e-9));
        }
        let want = Want {
            dof: Some(0),
            at: at_all,
            ..Want::default()
        };
        out.push(case(
            "construct_rounds_tests.rs::long_growth_chains_are_not_starved",
            Truth,
            s,
            vec![step(want)],
        ));
    }

    // least_motion_tests.rs -----------------------------------------------------------
    {
        let mut s = Scene::new();
        let (c, sides) = s.rect([(0.0, 0.0), (40.0, 0.0), (40.0, 30.0), (0.0, 30.0)]);
        let bottom = s.pt(20.0, 0.0);
        let top = s.pt(20.0, 30.0);
        s.line(bottom, top);
        s.add(C::OnLine(bottom, sides[0]));
        s.add(C::OnLine(top, sides[2]));
        let want = Want {
            at: vec![
                at_tol(top, 20.0, 30.0, 0.6),
                at_tol(c[2], 40.0, 30.0, 0.3),
                at_tol(c[1], 40.0, 0.0, 1e-6),
                at_tol(bottom, 20.0, 0.0, 1e-6),
            ],
            ..Want::default()
        };
        let mut cs = case(
            "least_motion_tests.rs::a_point_held_on_a_line_slides_instead_of_swinging_the_line",
            Pin,
            s,
            vec![Step {
                hold: vec![(c[3], 1.0, 31.0)],
                want,
                ..Step::default()
            }],
        );
        cs.least = true;
        out.push(cs);
    }
    {
        let mut s = Scene::new();
        let (c, sides) = s.rect([(0.0, 0.0), (40.0, 0.0), (40.0, 30.0), (0.0, 30.0)]);
        let bottom = s.pt(20.0, 0.0);
        let top = s.pt(20.0, 30.0);
        s.line(bottom, top);
        s.add(C::OnLine(bottom, sides[0]));
        s.add(C::OnLine(top, sides[2]));
        let steps = (1..=10)
            .map(|k| Step {
                hold: vec![(c[2], 40.0, 30.0 - k as f64)],
                want: if k == 10 {
                    Want {
                        at: vec![at_tol(c[3], 0.0, 30.0, 0.1)],
                        ..Want::default()
                    }
                } else {
                    Want::default()
                },
                ..Step::default()
            })
            .collect();
        let mut cs = case(
            "least_motion_tests.rs::the_far_corner_stays_when_the_side_a_point_is_held_on_turns",
            Pin,
            s,
            steps,
        );
        cs.least = true;
        out.push(cs);
    }
    round_cases(&mut out);
    edge_cases(&mut out);
    angle_cases(&mut out);
    tangent_cases(&mut out);
    pierce_cases(&mut out);
    out
}

/// Circumcentre of three points.
fn circumcentre(a: (f64, f64), t: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let d = 2.0 * (a.0 * (t.1 - b.1) + t.0 * (b.1 - a.1) + b.0 * (a.1 - t.1));
    let sq = |p: (f64, f64)| p.0 * p.0 + p.1 * p.1;
    let (a2, t2, b2) = (sq(a), sq(t), sq(b));
    (
        (a2 * (t.1 - b.1) + t2 * (b.1 - a.1) + b2 * (a.1 - t.1)) / d,
        (a2 * (b.0 - t.0) + t2 * (a.0 - b.0) + b2 * (t.0 - a.0)) / d,
    )
}

/// `coincident_tangent_tests.rs`'s joint: the line (0,0)-(10,0) and the arc through (10,0),
/// (15,5), (10,10), each coordinate moved by `j`, the line's end tied to the arc's start
/// (unless `tie` is off) and the two tangent. Returns the scene, the line, the circle, the
/// line's end, the arc's start and the arc's centre.
fn joint(j: [f64; 10], tie: bool) -> (Scene, usize, usize, usize, usize, usize) {
    let mut s = Scene::new();
    let (l0, l1) = (s.pt(j[0], j[1]), s.pt(10.0 + j[2], j[3]));
    let line = s.line(l0, l1);
    let (a, t, b) = (
        (10.0 + j[4], j[5]),
        (15.0 + j[6], 5.0 + j[7]),
        (10.0 + j[8], 10.0 + j[9]),
    );
    let cc = circumcentre(a, t, b);
    let c = s.pt(cc.0, cc.1);
    let (pa, pb) = (s.pt(a.0, a.1), s.pt(b.0, b.1));
    let k = s.arc(c, pa, pb);
    if tie {
        s.add(C::Coin(l1, pa));
    }
    s.add(C::TanLineCirc(line, k));
    (s, line, k, l1, pa, c)
}

/// The sketch-circle tests (SK10 slice 1, research 79 §41): circles and arcs with a radius,
/// tangency, radius, equal and concentric.
#[allow(clippy::too_many_lines)]
fn round_cases(out: &mut Vec<Case>) {
    use Basis::{Pin, Truth};
    const F: &str = "coincident_tangent_tests.rs::";
    let tight = |dof: usize| Want {
        dof: Some(dof),
        redundant: Some(0),
        met: Some(1e-8),
        ..Want::default()
    };
    // The pin states a tangency error under 1e-8 mm and 6 degrees of freedom from every start.
    let mut rng = Lcg(12345);
    for (i, amp) in [
        0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0,
    ]
    .into_iter()
    .enumerate()
    {
        let j: [f64; 10] = std::array::from_fn(|_| rng.range(-amp, amp));
        let (s, ..) = joint(j, true);
        out.push(case(
            &format!("{F}coincident_tangent_holds_in_the_stored_points#{i}"),
            Truth,
            s,
            vec![step(tight(6))],
        ));
    }
    let rough = [
        0.03, -0.04, 0.02, 0.05, -0.05, 0.04, 0.04, -0.03, -0.02, 0.05,
    ];
    for (name, j) in [("exact", [0.0; 10]), ("rough", rough)] {
        let (s, ..) = joint(j, true);
        out.push(case(
            &format!("{F}coincident_tangent_dof_does_not_depend_on_the_start#{name}"),
            Truth,
            s,
            vec![step(tight(6))],
        ));
    }
    {
        let (mut s, _, _, end, start, _) = joint(rough, false);
        let mid = s.pt(10.0, 0.0);
        s.add(C::Coin(end, mid));
        s.add(C::Coin(mid, start));
        out.push(case(
            &format!("{F}a_coincident_chain_still_finds_the_touch_point"),
            Truth,
            s,
            vec![step(Want {
                met: Some(1e-8),
                ..Want::default()
            })],
        ));
    }
    {
        let (mut s, line, ..) = joint([0.0; 10], true);
        s.add(C::Len(line, 10.0));
        s.add(C::Len(line, 10.0));
        out.push(case(
            &format!("{F}a_duplicate_dimension_beside_the_tangent_joint_is_still_redundant"),
            Pin,
            s,
            vec![step(Want {
                dof: Some(5),
                redundant: Some(1),
                ..Want::default()
            })],
        ));
    }
    {
        let (mut s, line, ..) = joint([0.0; 10], true);
        s.add(C::Len(line, 10.0));
        s.add(C::Len(line, 12.0));
        out.push(case(
            &format!("{F}conflicting_dimensions_beside_the_tangent_joint_still_fail"),
            Truth,
            s,
            vec![step(Want {
                fails: true,
                ..Want::default()
            })],
        ));
    }
    {
        // The line through the centre while tangent: only a radius of 0 holds.
        let (mut s, line, _, _, _, c) = joint(rough, true);
        s.add(C::OnLine(c, line));
        out.push(case(
            &format!("{F}a_tangent_to_a_collapsed_round_curve_fails"),
            Truth,
            s,
            vec![step(Want {
                fails: true,
                ..Want::default()
            })],
        ));
    }
    // A line at y = 5 and a circle of radius 5 at the origin; the contact a free point tied to
    // the line's end (4 freedoms) or held on the line (5).
    let mut rng = Lcg(2024);
    for tied in [true, false] {
        for amp in [0.0, 0.01, 0.05, 0.5, 1.0] {
            let j: [f64; 8] = std::array::from_fn(|_| {
                if amp == 0.0 {
                    0.0
                } else {
                    rng.range(-amp, amp)
                }
            });
            let mut s = Scene::new();
            let a = s.pt(-8.0 + j[0], 5.0 + j[1]);
            let b = s.pt(if tied { 0.0 } else { 8.0 } + j[2], 5.0 + j[3]);
            let line = s.line(a, b);
            let c = s.pt(j[4], j[5]);
            let k = s.circle(c, 5.0);
            let p = s.pt(j[6], 5.0 + j[7]);
            s.add(if tied {
                C::Coin(p, b)
            } else {
                C::OnLine(p, line)
            });
            s.add(C::OnCirc(p, k));
            s.add(C::TanLineCirc(line, k));
            s.add(C::Rad(k, 5.0));
            out.push(case(
                &format!(
                    "{F}a_free_point_contact_is_tangent_and_counted_the_same_from_every_start#tied={tied},amp={amp}"
                ),
                Truth,
                s,
                vec![step(tight(if tied { 4 } else { 5 }))],
            ));
        }
    }
    let mut rng = Lcg(5);
    for amp in [0.0, 0.05, 0.5] {
        let j: [f64; 6] = std::array::from_fn(|_| {
            if amp == 0.0 {
                0.0
            } else {
                rng.range(-amp, amp)
            }
        });
        let mut s = Scene::new();
        let (a, b) = (s.pt(-8.0 + j[0], 5.0 + j[1]), s.pt(8.0 + j[2], 5.0 + j[3]));
        let l = s.line(a, b);
        let c = s.pt(j[4], j[5]);
        let k = s.circle(c, 5.0);
        let m = s.pt(0.0, 5.0);
        s.add(C::Mid(m, l));
        s.add(C::OnCirc(m, k));
        s.add(C::TanLineCirc(l, k));
        out.push(case(
            &format!(
                "{F}a_midpoint_contact_is_tangent_and_counted_the_same_from_every_start#amp={amp}"
            ),
            Truth,
            s,
            vec![step(tight(5))],
        ));
    }

    // construct_rounds_tests.rs: P, Q, R from distances to fixed O1, O2, a fourth point (the
    // midpoint of P R, or the centre of a radius-6 circle tangent to P R on Q's side, 25 from Q)
    // tied to O2; every point at its truth.
    for tangent in [false, true] {
        let truth = [
            (0.0, 0.0),
            (60.0, 0.0),
            (10.0, 30.0),
            (45.0, 35.0),
            (25.0, 55.0),
        ];
        let dist = |a: (f64, f64), b: (f64, f64)| (a.0 - b.0).hypot(a.1 - b.1);
        let mut s = Scene::new();
        let ids: Vec<usize> = truth
            .iter()
            .enumerate()
            .map(|(i, t)| {
                let o = if i < 2 { 0.0 } else { i as f64 };
                s.pt(t.0 + 0.7 * o, t.1 - 0.4 * o)
            })
            .collect();
        let [o1, o2, p, q, r] = [ids[0], ids[1], ids[2], ids[3], ids[4]];
        s.add(C::Fix(o1));
        s.add(C::Fix(o2));
        let pr = s.line(p, r);
        for (a, b, ta, tb) in [(p, q, 2, 3), (q, r, 3, 4), (o1, p, 0, 2), (o1, r, 0, 4)] {
            s.add(C::Dist(a, b, dist(truth[ta], truth[tb])));
        }
        s.add(C::Dist(p, r, dist(truth[2], truth[4])));
        if tangent {
            let (a, b) = (truth[2], truth[4]);
            let len = dist(a, b);
            let d = ((b.0 - a.0) / len, (b.1 - a.1) / len);
            let side = (d.0 * (truth[3].1 - a.1) - d.1 * (truth[3].0 - a.0)).signum();
            let n = (-d.1 * side, d.0 * side);
            let foot = (a.0 + 6.0 * (d.0 + n.0), a.1 + 6.0 * (d.1 + n.1));
            let rel = (foot.0 - truth[3].0, foot.1 - truth[3].1);
            let cross = rel.0 * d.1 - rel.1 * d.0;
            let t = -(rel.0 * d.0 + rel.1 * d.1) + (625.0 - cross * cross).sqrt();
            let k_at = (foot.0 + d.0 * t, foot.1 + d.1 * t);
            let c = s.pt(k_at.0 + 0.5, k_at.1 + 0.3);
            let k = s.circle(c, 6.0);
            s.add(C::Rad(k, 6.0));
            s.add(C::TanLineCirc(pr, k));
            s.add(C::Dist(q, c, 25.0));
            s.add(C::Dist(o2, c, dist(truth[1], k_at)));
        } else {
            let m = s.pt(17.5 + 0.4, 42.5 + 0.2);
            s.add(C::Mid(m, pr));
            s.add(C::Dist(o2, m, dist(truth[1], (17.5, 42.5))));
        }
        let want = Want {
            dof: Some(0),
            at: [(p, 2), (q, 3), (r, 4)]
                .into_iter()
                .map(|(i, t)| at_tol(i, truth[t].0, truth[t].1, 1e-9))
                .collect(),
            ..Want::default()
        };
        out.push(case(
            &format!(
                "construct_rounds_tests.rs::decomposition_grows_clusters_through_lines_and_tangency#tangent={tangent}"
            ),
            Truth,
            s,
            vec![step(want)],
        ));
    }

    // construct_tests.rs: the pin carries an arc's free ends with its constructed centre.
    {
        let mut s = Scene::new();
        let c = s.pt(1.0, 1.0);
        let (a, b) = (s.pt(1.0, 7.0), s.pt(1.0, -5.0));
        s.arc(c, a, b);
        s.add(C::Coin(c, 0));
        out.push(case(
            "construct_tests.rs::an_arc_follows_its_constructed_centre",
            Pin,
            s,
            vec![step(Want {
                at: vec![
                    at_tol(c, 0.0, 0.0, 1e-9),
                    at_tol(a, 0.0, 6.0, 1e-9),
                    at_tol(b, 0.0, -6.0, 1e-9),
                ],
                ..Want::default()
            })],
        ));
    }

    // line_circle_tests.rs: a circle tangent inside an angle stays inside it when an edit moves
    // the angle's far end.
    {
        let mut s = Scene::new();
        let bl = s.pt(0.0, 0.0);
        let tl = s.pt(0.0, 200.0);
        let tm = s.pt(35.0, 200.0);
        let br = s.pt(71.24, 0.0);
        s.line(bl, tl);
        s.line(tl, tm);
        let diagonal = s.line(tm, br);
        let bottom = s.line(bl, br);
        s.add(C::Fix(bl));
        s.add(C::VPts(bl, tl));
        s.add(C::HPts(tl, tm));
        s.add(C::HPts(bl, br));
        s.add(C::Dist(bl, tl, 200.0));
        let centre = s.pt(59.27, 10.0);
        let k = s.circle(centre, 10.0);
        s.add(C::Rad(k, 10.0));
        s.add(C::TanLineCirc(bottom, k));
        s.add(C::TanLineCirc(diagonal, k));
        let keep = Want {
            keep: vec![(tm, br, centre)],
            ..Want::default()
        };
        let mut cs = case(
            "line_circle_tests.rs::adding_a_length_dimension_keeps_a_tangent_circle_inside_the_angle",
            Pin,
            s,
            vec![
                step(keep.clone()),
                Step {
                    add: vec![C::Dist(bl, br, 60.0)],
                    want: keep,
                    ..Step::default()
                },
            ],
        );
        cs.least = true;
        out.push(cs);
    }

    // tests.rs ----------------------------------------------------------------------------
    {
        let mut s = Scene::new();
        let c1 = s.circle(0, 5.0);
        let p2 = s.pt(12.0, 1.0);
        let c2 = s.circle(p2, 3.0);
        let p3 = s.pt(3.0, 3.0);
        let c3 = s.circle(p3, 2.0);
        s.add(C::Rad(c1, 10.0));
        s.add(C::EqR(c1, c2));
        s.add(C::TanCircles(c1, c2));
        out.push(case(
            "tests.rs::circles_tangent_equal_concentric",
            Truth,
            s,
            vec![
                step(Want::default()),
                Step {
                    add: vec![C::Conc(c3, c2)],
                    ..Step::default()
                },
            ],
        ));
    }
    {
        let mut s = Scene::new();
        let (la, lb) = (s.pt(-5.0, 0.0), s.pt(5.0, 0.0));
        let l = s.line(la, lb);
        let p = s.pt(1.0, 1.0);
        s.add(C::Mid(p, l));
        let (c, a, b) = (s.pt(0.0, 0.0), s.pt(4.0, 0.0), s.pt(0.0, 4.0));
        let k = s.arc(c, a, b);
        s.add(C::Rad(k, 6.0));
        let q = s.pt(3.0, 3.0);
        s.add(C::OnCirc(q, k));
        let (s1, s2) = (s.pt(-2.0, 1.0), s.pt(3.0, -1.5));
        let (xa, xb) = (s.pt(0.0, -10.0), s.pt(0.0, 10.0));
        let axis = s.line(xa, xb);
        s.add(C::Ver(axis));
        s.add(C::Sym(s1, s2, axis));
        out.push(case(
            "tests.rs::midpoint_symmetry_point_on_curve_arc",
            Truth,
            s,
            vec![step(Want::default())],
        ));
    }
}

/// A fixed point at `(x, y)` and a circle of radius `r` about it, its radius set.
fn fixed_circle(s: &mut Scene, x: f64, y: f64, r: f64) -> (usize, usize) {
    let c = s.pt(x, y);
    s.add(C::Fix(c));
    let k = s.circle(c, r);
    s.add(C::Rad(k, r));
    (k, c)
}

/// The fixed circle of radius 5 at (20, 15) and a point level with its centre at `x`
/// (`circle_edge_tests.rs::circle_and_point`).
fn circle_and_point(x: f64) -> (Scene, usize, usize, usize) {
    let mut s = Scene::new();
    let (k, c) = fixed_circle(&mut s, 20.0, 15.0, 5.0);
    let p = s.pt(x, 15.0);
    s.add(C::HPts(c, p));
    (s, k, c, p)
}

/// A fixed circle of radius `ra` at the origin and a free one of radius `rb` at (`x`, 0)
/// level with it (`circle_edge_tests.rs::two_circles`): both circles and the free centre.
fn two_circles(ra: f64, x: f64, rb: f64) -> (Scene, usize, usize, usize) {
    let mut s = Scene::new();
    let (a, ca) = fixed_circle(&mut s, 0.0, 0.0, ra);
    let cb = s.pt(x, 0.0);
    let b = s.circle(cb, rb);
    s.add(C::Rad(b, rb));
    s.add(C::HPts(ca, cb));
    (s, a, b, cb)
}

/// A fixed line along x from (0, 0) to (40, 0) and a circle of radius `r` about a free
/// centre (`line_circle_tests.rs::line_and_circle`): the line, the circle, the line's start
/// and the centre.
fn line_and_circle(cx: f64, cy: f64, r: f64) -> (Scene, usize, usize, usize, usize) {
    let mut s = Scene::new();
    let (a, b) = (s.pt(0.0, 0.0), s.pt(40.0, 0.0));
    let l = s.line(a, b);
    s.add(C::Fix(a));
    s.add(C::Fix(b));
    let ci = s.pt(cx, cy);
    let k = s.circle(ci, r);
    s.add(C::Rad(k, r));
    (s, l, k, a, ci)
}

fn edit(ci: usize, v: f64, want: Want) -> Step {
    Step {
        edit: vec![(ci, v)],
        want,
        ..Step::default()
    }
}

fn want_at(at: Vec<(usize, f64, f64, f64)>, dof: Option<usize>) -> Want {
    Want {
        at,
        dof,
        ..Want::default()
    }
}

/// The edge distances (SK10c): `circle_edge_tests.rs` and `line_circle_tests.rs`. Every
/// position the tests state is a closed form (the gap plus the radii along the level line);
/// the rows stating the pin's degrees of freedom or a kept side are `Pin`.
fn edge_cases(out: &mut Vec<Case>) {
    use Basis::{Pin, Truth};
    {
        let (mut s, k, _, p) = circle_and_point(32.0);
        let d = s.add(C::PCDist(p, k, 7.0, false));
        out.push(case(
            "circle_edge_tests.rs::a_point_to_circle_distance_places_the_point_its_gap_from_the_edge",
            Pin,
            s,
            vec![
                step(Want::default()),
                edit(d, 3.0, want_at(vec![at(p, 28.0, 15.0)], Some(0))),
                edit(d, 0.0, want_at(vec![at(p, 25.0, 15.0)], None)),
            ],
        ));
    }
    {
        let (mut s, k, _, p) = circle_and_point(22.0);
        let d = s.add(C::PCDist(p, k, 3.0, true));
        out.push(case(
            "circle_edge_tests.rs::a_point_inside_the_circle_measures_how_far_within_the_edge_it_lies",
            Truth,
            s,
            vec![
                step(Want::default()),
                edit(d, 1.0, want_at(vec![at(p, 24.0, 15.0)], None)),
            ],
        ));
    }
    {
        let (mut s, a, b, cb) = two_circles(5.0, 20.0, 3.0);
        let d = s.add(C::CircDist(a, b, 12.0, Lie::Apart));
        out.push(case(
            "circle_edge_tests.rs::two_circles_apart_are_placed_their_gap_from_each_other",
            Pin,
            s,
            vec![
                step(Want::default()),
                edit(d, 4.0, want_at(vec![at(cb, 12.0, 0.0)], Some(0))),
                edit(d, 0.0, want_at(vec![at(cb, 8.0, 0.0)], None)),
            ],
        ));
    }
    {
        let (mut s, a, b, cb) = two_circles(5.0, 6.0, 3.0);
        let d = s.add(C::CircDist(a, b, 2.0, Lie::Crossing));
        out.push(case(
            "circle_edge_tests.rs::crossing_circles_measure_how_far_they_overlap",
            Truth,
            s,
            vec![edit(d, 1.0, want_at(vec![at(cb, 7.0, 0.0)], None))],
        ));
    }
    for swap in [false, true] {
        let (mut s, a, b, cb) = two_circles(10.0, 4.0, 3.0);
        let (a, b) = if swap { (b, a) } else { (a, b) };
        let d = s.add(C::CircDist(a, b, 3.0, Lie::Nested));
        out.push(case(
            &format!(
                "circle_edge_tests.rs::nested_circles_measure_the_narrowest_gap_between_them#swap={swap}"
            ),
            Truth,
            s,
            vec![edit(d, 1.0, want_at(vec![at(cb, 6.0, 0.0)], None))],
        ));
    }
    for swap in [false, true] {
        for dimension_first in [false, true] {
            for drive_inner in [false, true] {
                // Two circles about the fixed origin, radii 20 and 10.
                let mut s = Scene::new();
                let outer = s.circle(0, 20.0);
                let inner = s.circle(0, 10.0);
                let (a, b) = if swap { (inner, outer) } else { (outer, inner) };
                let wall = C::CircDist(a, b, 10.0, Lie::Nested);
                let diameter = if drive_inner {
                    C::Diam(inner, 20.0)
                } else {
                    C::Diam(outer, 40.0)
                };
                let kinds = if dimension_first {
                    [diameter, wall]
                } else {
                    [wall, diameter]
                };
                for kind in kinds {
                    s.add(kind);
                }
                let di = usize::from(!dimension_first);
                let diameters = if drive_inner {
                    [50.0, 6.0, 100.0, 20.0]
                } else {
                    [24.0, 200.0, 40.0, 30.0]
                };
                // The radii's values follow the points' (the origin alone), so "point 1" is
                // the pair (outer radius, inner radius).
                let mut steps = vec![step(Want::default())];
                for dm in diameters {
                    let ri = if drive_inner {
                        dm / 2.0
                    } else {
                        dm / 2.0 - 10.0
                    };
                    steps.push(Step {
                        edit: vec![(di, dm)],
                        want: Want {
                            at: vec![(1, ri + 10.0, ri, 1e-6)],
                            ..Want::default()
                        },
                        ..Step::default()
                    });
                }
                out.push(case(
                    &format!(
                        "circle_edge_tests.rs::nested_circles_keep_their_radius_order_after_diameter_edits#swap={swap},dimension_first={dimension_first},drive_inner={drive_inner}"
                    ),
                    Pin,
                    s,
                    steps,
                ));
            }
        }
    }
    {
        // The point 5 right of the centre and 8 from the edge: 13 from it, so 12 above.
        let mut s = Scene::new();
        let (k, c) = fixed_circle(&mut s, 20.0, 15.0, 5.0);
        let p = s.pt(24.0, 26.0);
        s.add(C::DX(c, p, 5.0));
        s.add(C::PCDist(p, k, 8.0, false));
        out.push(case(
            "circle_edge_tests.rs::the_seed_places_them_by_construction#point",
            Pin,
            s,
            vec![step(want_at(vec![at_tol(p, 25.0, 27.0, 1e-9)], Some(0)))],
        ));
        // Apart by 4, radii 5 and 3: the free centre 12 along the level line.
        let (mut s, a, b, cb) = two_circles(5.0, 20.0, 3.0);
        s.add(C::CircDist(a, b, 4.0, Lie::Apart));
        out.push(case(
            "circle_edge_tests.rs::the_seed_places_them_by_construction#circles",
            Truth,
            s,
            vec![step(want_at(vec![at_tol(cb, 12.0, 0.0, 1e-9)], None))],
        ));
    }
    // PointLineDistance, tests.rs and construct_tests.rs ------------------------------------
    for value in [0.0, 1e-12] {
        for (sx, sy) in [(2.0, 2.0), (3.0, 1.0)] {
            // A fixed line through (1, 1) and (4, 4) and a free point at the start: dof 1,
            // and a point-on-line added to it is redundant.
            let mut s = Scene::new();
            let (a, b) = (s.pt(1.0, 1.0), s.pt(4.0, 4.0));
            let l = s.line(a, b);
            s.add(C::Fix(a));
            s.add(C::Fix(b));
            let p = s.pt(sx, sy);
            s.add(C::PLDist(p, l, value));
            out.push(case(
                &format!(
                    "tests.rs::zero_distance_to_line_matches_point_on_line#value={value},start=({sx},{sy})"
                ),
                Pin,
                s,
                vec![
                    step(want_ok(1)),
                    Step {
                        add: vec![C::OnLine(p, l)],
                        want: Want {
                            dof: Some(1),
                            redundant: Some(1),
                            ..Want::default()
                        },
                        ..Step::default()
                    },
                ],
            ));
        }
    }
    let r2 = std::f64::consts::FRAC_1_SQRT_2;
    for point_line in [false, true] {
        for (dname, dir) in [
            ("x", (1.0, 0.0)),
            ("y", (0.0, 1.0)),
            ("diagonal", (r2, -r2)),
        ] {
            let mut s = Scene::new();
            let p = s.pt(dir.0 * 5.0, dir.1 * 5.0);
            let d = if point_line {
                // A fixed line through the origin across the direction.
                let along = (-dir.1 * 10.0, dir.0 * 10.0);
                let (a, b) = (s.pt(-along.0, -along.1), s.pt(along.0, along.1));
                let l = s.line(a, b);
                s.add(C::Fix(a));
                s.add(C::Fix(b));
                s.add(C::PLDist(p, l, 5.0))
            } else {
                s.add(C::Dist(0, p, 5.0))
            };
            match dname {
                "x" => {
                    s.add(C::HPts(0, p));
                }
                "y" => {
                    s.add(C::VPts(0, p));
                }
                _ => {
                    let (a, b) = (
                        s.pt(-dir.0 * 10.0, -dir.1 * 10.0),
                        s.pt(dir.0 * 10.0, dir.1 * 10.0),
                    );
                    let l = s.line(a, b);
                    s.add(C::Fix(a));
                    s.add(C::Fix(b));
                    s.add(C::OnLine(p, l));
                }
            }
            // The pin states the distance from the origin and dof 0; a point-line distance
            // keeps its side, so it is at the value along the direction.
            let steps = [5.0, 0.0, 5.0]
                .into_iter()
                .map(|v| {
                    let at = if point_line {
                        vec![(p, dir.0 * v, dir.1 * v, 1e-6)]
                    } else {
                        Vec::new()
                    };
                    edit(d, v, want_at(at, Some(0)))
                })
                .collect();
            out.push(case(
                &format!(
                    "tests.rs::zero_distance_edits_preserve_dimension_rank#point_line={point_line},direction={dname}"
                ),
                Pin,
                s,
                steps,
            ));
        }
    }
    for (name, qx, qy) in [("level", 10.0, 0.0), ("slanted", 8.0, 6.0)] {
        // The same count of freedoms with the distance at its longest as in general: 12
        // coordinates less 8 rows.
        let mut s = Scene::new();
        let (r0, r1) = (s.pt(qx, -5.0), s.pt(qx, 5.0));
        let r = s.line(r0, r1);
        let q = s.pt(qx, qy);
        let (h0, h1) = (s.pt(0.0, 0.0), s.pt(20.0, 0.0));
        let h = s.line(h0, h1);
        let t = s.pt(qx + 4.0, 0.0);
        s.add(C::Coin(h0, 0));
        s.add(C::Hor(h));
        s.add(C::Ver(r));
        s.add(C::OnLine(q, r));
        s.add(C::Dist(0, q, 10.0));
        s.add(C::OnLine(t, h));
        s.add(C::PLDist(t, r, 4.0));
        out.push(case(
            &format!("tests.rs::a_distance_at_its_longest_leaves_what_hangs_off_it_free#{name}"),
            Pin,
            s,
            vec![step(want_ok(4))],
        ));
    }
    {
        // A free vertical axis, a mirrored pair, the near point 25 from the axis, and a
        // distance to a free point: the pin's axis does not move.
        let mut s = Scene::new();
        let (a0, a1) = (s.pt(50.0, 0.0), s.pt(50.0, 100.0));
        let axis = s.line(a0, a1);
        let p = s.pt(25.0, 25.0);
        let q = s.pt(75.0, 25.0);
        s.add(C::Sym(p, q, axis));
        s.add(C::Ver(axis));
        s.add(C::PLDist(p, axis, 25.0));
        let t = s.pt(50.0, 100.0);
        s.add(C::Dist(p, t, 10.0));
        // The pin's motion holds a mirror's axis (its MIRROR_AXIS_WEIGHT): least motion.
        let mut cs = case(
            "tests.rs::mirror_axis_does_not_drift_when_dimensioning_mirrored_geometry",
            Pin,
            s,
            vec![step(want_at(
                vec![at_tol(a0, 50.0, 0.0, 1e-6), at_tol(a1, 50.0, 100.0, 1e-6)],
                None,
            ))],
        );
        cs.least = true;
        out.push(cs);
    }

    {
        // A unit line and a point 1 from its end cannot be 10 from the line: the pin floats
        // the cluster and leaves it, truth refuses it.
        let mut s = Scene::new();
        let (a, b, c) = (s.pt(0.0, 0.0), s.pt(20.0, 0.0), s.pt(10.0, 8.0));
        let l = s.line(a, b);
        s.add(C::Dist(a, b, 1.0));
        s.add(C::Dist(b, c, 1.0));
        s.add(C::PLDist(c, l, 10.0));
        out.push(case(
            "construct_tests.rs::a_tie_that_misses_floats_its_cluster",
            Truth,
            s,
            vec![step(Want {
                fails: true,
                ..Want::default()
            })],
        ));
    }

    // line_circle_tests.rs ------------------------------------------------------------------
    {
        let (mut s, l, k, _, ci) = line_and_circle(20.0, 15.0, 5.0);
        let d = s.add(C::LCDist(l, k, 10.0, false));
        out.push(case(
            "line_circle_tests.rs::a_line_to_circle_distance_places_the_circle_its_gap_from_the_line",
            Pin,
            s,
            vec![
                step(Want::default()),
                edit(d, 7.0, want_at(vec![at(ci, 20.0, 12.0)], None)),
                edit(d, 0.0, want_at(vec![at(ci, 20.0, 5.0)], None)),
            ],
        ));
    }
    {
        let (mut s, l, k, _, ci) = line_and_circle(20.0, -15.0, 5.0);
        let d = s.add(C::LCDist(l, k, 10.0, false));
        out.push(case(
            "line_circle_tests.rs::a_circle_below_the_line_stays_below_it",
            Pin,
            s,
            vec![
                step(Want::default()),
                edit(d, 3.0, want_at(vec![at(ci, 20.0, -8.0)], None)),
            ],
        ));
    }
    {
        let (mut s, l, k, _, ci) = line_and_circle(20.0, 3.0, 5.0);
        let d = s.add(C::LCDist(l, k, 2.0, true));
        out.push(case(
            "line_circle_tests.rs::a_line_that_cuts_the_circle_measures_how_far_its_edge_reaches_past_it",
            Truth,
            s,
            vec![
                step(Want::default()),
                edit(d, 4.0, want_at(vec![at(ci, 20.0, 1.0)], None)),
            ],
        ));
    }
    for (cy, inside, value, want) in [(15.0, false, 7.0, 12.0), (3.0, true, 4.0, 1.0)] {
        let (mut s, l, k, a, ci) = line_and_circle(20.0, cy, 5.0);
        s.add(C::DX(a, ci, 20.0));
        s.add(C::LCDist(l, k, value, inside));
        out.push(case(
            &format!(
                "line_circle_tests.rs::the_seed_places_the_centre_by_construction#inside={inside}"
            ),
            Pin,
            s,
            vec![step(want_at(vec![at_tol(ci, 20.0, want, 1e-9)], Some(0)))],
        ));
    }
}

/// `a_cluster_pinned_at_one_point_turns_about_it`: a rigid triangle with its first vertex
/// jumped and held; the pin keeps the triangle's turn and moves it with the pin.
fn cluster_pinned_row() -> Row {
    let mut rng = Lcg(41);
    let (mut solved, mut kept_turn, mut moved_with) = (0, 0, 0);
    let runs = 200;
    for _ in 0..runs {
        let pin = (rng.range(-50.0, 50.0), rng.range(-50.0, 50.0));
        let turn_angle = rng.range(0.0, std::f64::consts::TAU);
        let u = (turn_angle.cos(), turn_angle.sin());
        let sg = rng.sign();
        let n = (-u.1 * sg, u.0 * sg);
        let h = (4.0f64 - 1.95 * 1.95).sqrt();
        let pts = [
            pin,
            (pin.0 + u.0 * 3.9, pin.1 + u.1 * 3.9),
            (pin.0 + u.0 * 1.95 + n.0 * h, pin.1 + u.1 * 1.95 + n.1 * h),
        ];
        let mut s = Scene::new();
        let ids: Vec<usize> = pts.iter().map(|p| s.pt(p.0, p.1)).collect();
        for (p, q, value) in [(0, 1, 3.9), (1, 2, 2.0), (2, 0, 2.0)] {
            s.add(C::Dist(ids[p], ids[q], value));
        }
        let jump = rng.range(0.0, std::f64::consts::TAU);
        let r = rng.range(5.0, 40.0);
        let to = (pin.0 + jump.cos() * r, pin.1 + jump.sin() * r);
        let before: Vec<f64> = s.pts.iter().flat_map(|&(x, y)| [x, y]).collect();
        let mut vals = before.clone();
        vals[2 * ids[0]] = to.0;
        vals[2 * ids[0] + 1] = to.1;
        let mut signs = Vec::new();
        let Ok(b) = build(&s, &mut signs, &before, &[ids[0]]) else {
            continue;
        };
        if let Got::Solved { values, dof, .. } =
            scx_solve(&b, &vals, Some(&before), false, &Stop::new())
        {
            if dof == 1 {
                solved += 1;
            }
            if turn(&values, ids[0], ids[1], ids[2]) == turn(&before, ids[0], ids[1], ids[2]) {
                kept_turn += 1;
            }
            let translated = (1..3).all(|i| {
                let was = (
                    before[2 * ids[i]] - before[2 * ids[0]],
                    before[2 * ids[i] + 1] - before[2 * ids[0] + 1],
                );
                let now = (values[2 * ids[i]] - to.0, values[2 * ids[i] + 1] - to.1);
                (was.0 - now.0).hypot(was.1 - now.1) < 1e-9
            });
            if translated {
                moved_with += 1;
            }
        }
    }
    let key = "decompose_tests.rs::a_cluster_pinned_at_one_point_turns_about_it".to_string();
    if solved == runs && kept_turn == runs && moved_with == runs {
        Row {
            key,
            outcome: "match-pin",
            detail: format!("{runs} jumps: solved, turn kept, moved with the pin"),
        }
    } else {
        Row {
            key,
            outcome: "differs",
            detail: format!(
                "of {runs} jumps: dof 1 in {solved}, turn kept in {kept_turn}, moved with the pin (not turned) in {moved_with}"
            ),
        }
    }
}

fn rows() -> Vec<Row> {
    let mut rows: Vec<Row> = cases().iter().map(run_case).collect();
    rows.push(cluster_pinned_row());
    rows.extend(profile_rows());
    rows.extend(
        crate::t_sketch_profiles3d::rows()
            .into_iter()
            .map(|(key, outcome, detail)| Row {
                key,
                outcome,
                detail,
            }),
    );
    rows.extend(
        crate::t_sketch_sense::rows()
            .into_iter()
            .map(|(key, outcome, detail)| Row {
                key,
                outcome,
                detail,
            }),
    );
    rows.extend(
        crate::t_sketch_wire::rows()
            .into_iter()
            .map(|(key, outcome, detail)| Row {
                key,
                outcome,
                detail,
            }),
    );
    for l in LISTED.lines() {
        let l = l.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let mut it = l.splitn(4, '|');
        let key = it.next().unwrap_or_default().to_string();
        let class = it.next().unwrap_or_default();
        let mut reason = it.next().unwrap_or_default().to_string();
        // what the pin's test asserts, for the parity table
        if let Some(pin) = it.next() {
            reason.push_str(" pin=");
            reason.push_str(pin);
        }
        let outcome = match class {
            "unsupported" => "unsupported",
            "pending" => "pending",
            _ => "skipped-D",
        };
        rows.push(Row {
            key,
            outcome,
            detail: reason,
        });
    }
    rows.sort_by(|a, b| a.key.cmp(&b.key));
    rows
}

fn render(rows: &[Row]) -> String {
    let mut out = String::new();
    for r in rows {
        let _ = writeln!(out, "{} {} {}", r.key, r.outcome, r.detail);
    }
    let mut tally: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
    for r in rows {
        *tally.entry(r.outcome).or_default() += 1;
    }
    let _ = write!(out, "# totals {}", rows.len());
    for (k, v) in tally {
        let _ = write!(out, ", {k} {v}");
    }
    out.push('\n');
    out
}

/// The replay: the committed count file is the record; a line that changes fails the test
/// (bless with `SCX_BLESS_SKETCH_REPLAY=1` after reading the change).
#[test]
fn sketch_replay() {
    let rows = rows();
    let now = render(&rows);
    eprintln!("{}", now.lines().last().unwrap_or_default());
    if std::env::var_os(BLESS).is_some() {
        super::bless::write(COUNT_FILE, &now);
        return;
    }
    let mut fails = Vec::new();
    let was: std::collections::BTreeMap<&str, &str> =
        COUNT.lines().filter_map(|l| l.split_once(' ')).collect();
    for l in now.lines() {
        if let Some((k, rest)) = l.split_once(' ')
            && was.get(k) != Some(&rest)
        {
            fails.push(format!(
                "{k}: now `{rest}`, recorded `{}`",
                was.get(k).copied().unwrap_or("-")
            ));
        }
    }
    for k in was.keys() {
        if !now
            .lines()
            .any(|l| l.split_once(' ').is_some_and(|(n, _)| n == *k))
        {
            fails.push(format!("{k}: recorded, not produced"));
        }
    }
    assert!(fails.is_empty(), "{}", fails.join("\n"));
}

/// The replay is deterministic: two runs give the same text.
#[test]
fn sketch_replay_is_deterministic() {
    assert_eq!(render(&rows()), render(&rows()));
}

/// Pierce scenes (PT26b): a point held where another sketch's curve crosses this plane.
fn pierce_cases(out: &mut Vec<Case>) {
    use Basis::Truth;
    // tests.rs ---------------------------------------------------------------------------------
    {
        // A line on the XZ plane crossing the XY plane at (5, 0, 0).
        let mut s = Scene::new();
        let p = s.pt(20.0, 20.0);
        let w = s.world(&[(5.0, 0.0, -5.0), (5.0, 0.0, 5.0)]);
        s.add(C::Pierce(p, w));
        out.push(case(
            "tests.rs::a_pierce_constraint_holds_its_point_where_the_other_sketches_curve_crosses_this_plane",
            Truth,
            s,
            vec![step(Want {
                at: vec![at_tol(p, 5.0, 0.0, 1e-9)],
                ..want_ok(0)
            })],
        ));
    }
    {
        // A line on the XZ plane staying above the XY plane: refused, naming the pierce.
        let mut s = Scene::new();
        let p = s.pt(20.0, 20.0);
        let w = s.world(&[(5.0, 0.0, 1.0), (5.0, 0.0, 5.0)]);
        s.add(C::Pierce(p, w));
        out.push(case(
            "tests.rs::a_pierce_constraint_whose_curve_never_crosses_the_plane_is_refused",
            Truth,
            s,
            vec![step(Want {
                fails: true,
                ..Want::default()
            })],
        ));
    }
    {
        // The other sketch's line moves from x = 5 to x = 7: the point follows.
        let mut s = Scene::new();
        let p = s.pt(20.0, 20.0);
        let w = s.world(&[(5.0, 0.0, -5.0), (5.0, 0.0, 5.0)]);
        s.add(C::Pierce(p, w));
        out.push(case(
            "tests.rs::a_pierced_point_follows_the_curve_of_the_other_sketch",
            Truth,
            s,
            vec![
                step(Want {
                    at: vec![at_tol(p, 5.0, 0.0, 1e-9)],
                    ..want_ok(0)
                }),
                Step {
                    reworld: vec![(w, vec![(7.0, 0.0, -5.0), (7.0, 0.0, 5.0)])],
                    want: Want {
                        at: vec![at_tol(p, 7.0, 0.0, 1e-9)],
                        ..want_ok(0)
                    },
                    ..Step::default()
                },
            ],
        ));
    }
}

/// Parallel, perpendicular and angle scenes (SK10c).
fn angle_cases(out: &mut Vec<Case>) {
    use Basis::{Pin, Truth};
    use std::f64::consts::FRAC_PI_4;
    // least_motion_tests.rs --------------------------------------------------------------------
    {
        // A reference of 1e-7 already horizontal, a line at 45 degrees to it: nothing to do.
        let mut s = Scene::new();
        let e = s.pt(1e-7, 0.0);
        let f = s.pt(10.0, 10.0);
        let (r, l) = (s.line(0, e), s.line(0, f));
        s.add(C::Hor(r));
        s.add(C::Ang(r, l, FRAC_PI_4, false));
        out.push(case(
            "least_motion_tests.rs::an_existing_short_angular_reference_still_solves",
            Pin,
            s,
            vec![step(Want::default())],
        ));
    }
    {
        // Drag the line's end along its own 45 degrees in 20 held steps: every step solves and
        // the reference keeps its length. (The pin's other four targets leave the line and
        // assert only when a step solves; not translated.)
        let mut s = Scene::new();
        let e = s.pt(20.0, 0.0);
        let f = s.pt(10.0, 10.0);
        let (r, l) = (s.line(0, e), s.line(0, f));
        s.add(C::Hor(r));
        s.add(C::Ang(r, l, FRAC_PI_4, false));
        let mut steps = vec![step(Want::default())];
        for k in 1..=20 {
            let t = 10.0 + k as f64 / 20.0;
            steps.push(Step {
                hold: vec![(f, t, t)],
                want: Want {
                    apart: vec![(0, e, 1e-4)],
                    ..Want::default()
                },
                ..Step::default()
            });
        }
        let mut cs = case(
            "least_motion_tests.rs::dragging_an_angular_constrained_line_keeps_its_construction_reference#target=(11,11)",
            Pin,
            s,
            steps,
        );
        cs.least = true;
        out.push(cs);
    }
    // degenerate_line_tests.rs -----------------------------------------------------------------
    for (vertical, sign, origin) in [
        (false, 1.0, (0.0, 0.0)),
        (true, 1.0, (0.0, 0.0)),
        (false, -1.0, (0.0, 0.0)),
        (true, -1.0, (0.0, 0.0)),
        (false, 1.0, (25.0, -17.0)),
        (true, 1.0, (25.0, -17.0)),
    ] {
        for length in [6.36e-8, 1.0] {
            let mut s = Scene::new();
            s.pts[0] = origin;
            let d = if vertical { (0.0, sign) } else { (sign, 0.0) };
            let arm = if vertical {
                (-10.0, 12.0)
            } else {
                (12.0, 10.0)
            };
            let e = s.pt(origin.0 + d.0 * length, origin.1 + d.1 * length);
            let f = s.pt(origin.0 + arm.0 * sign, origin.1 + arm.1 * sign);
            let (axis, arm_line) = (s.line(0, e), s.line(0, f));
            s.add(if vertical { C::Ver(axis) } else { C::Hor(axis) });
            s.add(C::Ang(axis, arm_line, 30f64.to_radians(), false));
            out.push(case(
                &format!(
                    "degenerate_line_tests.rs::an_angle_keeps_a_short_infinite_reference_horizontal_or_vertical#vertical={vertical},sign={sign},origin=({},{}),length={length}",
                    origin.0, origin.1
                ),
                Pin,
                s,
                vec![step(Want {
                    dir: vec![(0, e, d.0, d.1)],
                    ..Want::default()
                })],
            ));
        }
    }
    // construct_rounds_tests.rs ----------------------------------------------------------------
    for perpendicular in [false, true] {
        // The pin's test reads the seed only; the scene itself is contradictory (a horizontal
        // line parallel to a vertical one, or perpendicular to another horizontal one), which
        // truth refuses.
        let mut s = Scene::new();
        let (a, b) = (s.pt(0.0, 0.0), s.pt(40.0, 0.5));
        let (c, d) = if perpendicular {
            (s.pt(0.0, 30.0), s.pt(30.0, 30.4))
        } else {
            (s.pt(0.0, 30.0), s.pt(0.3, 60.0))
        };
        let (l1, l2) = (s.line(a, b), s.line(c, d));
        s.add(C::Fix(a));
        s.add(C::Fix(c));
        s.add(C::Hor(l1));
        s.add(C::Len(l1, 40.0));
        s.add(if perpendicular {
            C::Hor(l2)
        } else {
            C::Ver(l2)
        });
        s.add(C::Len(l2, 30.0));
        s.add(if perpendicular {
            C::Perp(l1, l2)
        } else {
            C::Par(l1, l2)
        });
        out.push(case(
            &format!(
                "construct_rounds_tests.rs::contradictory_levels_still_read_each_line_on_its_own#perpendicular={perpendicular}"
            ),
            Truth,
            s,
            vec![step(Want {
                fails: true,
                ..Want::default()
            })],
        ));
    }
    // tests.rs ---------------------------------------------------------------------------------
    {
        // The right side held 20.8 long against a left side of 20 between level top and
        // bottom: no solve. (The pin's iteration counts are its own.)
        let mut s = Scene::new();
        let p: Vec<usize> = [(-6.0, -20.0), (23.5, -20.8), (23.5, 0.0), (-6.0, 0.0)]
            .iter()
            .map(|&(x, y)| s.pt(x, y))
            .collect();
        let [bottom, right, top, left] = [0, 1, 2, 3].map(|i| s.line(p[i], p[(i + 1) % 4]));
        s.add(C::Hor(bottom));
        s.add(C::Hor(top));
        s.add(C::Ver(right));
        s.add(C::Ver(left));
        s.add(C::Len(left, 20.0));
        s.add(C::Perp(top, left));
        out.push(case(
            "tests.rs::a_held_solve_that_cannot_succeed_stops_once_it_stalls",
            Pin,
            s,
            vec![Step {
                hold: vec![(p[1], 23.5, -20.8), (p[2], 23.5, 0.0)],
                want: Want {
                    fails: true,
                    ..Want::default()
                },
                ..Step::default()
            }],
        ));
    }
}

// ---------------------------------------------------------------------------------------
// Profile detection (research 79 row SK11): scenes solved by `scx-sketch`, their curves
// passed to `scx_planar::find_profiles`, the regions compared with what the pins test

// ---------------------------------------------------------------------------------------
// Profile detection (research 79 row SK11): scenes solved by `scx-sketch`, their curves
// passed to `scx_planar::find_profiles`, the regions compared with what the pin's test
// asserts (count, area, the pieces on the outline, the holes).
// ---------------------------------------------------------------------------------------

use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Segment, find_profiles};

/// A drawn curve of a profile scene, in the pin's drawing order.
#[derive(Clone, Copy)]
enum Piece {
    Line(usize),
    /// Counter-clockwise from the first point to the second, on the circle of that index.
    Arc(usize, usize, usize),
    /// The whole circle of that index, counter-clockwise.
    Circle(usize),
    /// The cubic Bézier over those four points (the pin's degree-3 control spline of four
    /// points, one span).
    Cubic([usize; 4]),
    /// The closed (periodic) cubic B-spline over `count` points from the first, as
    /// [`scx_planar::spline::control_beziers`] puts it in spans.
    ClosedControl(usize, usize),
    /// The cubic spline through `count` points from the first, natural, or closed back to
    /// the first, as [`scx_planar::spline::fit_beziers`] puts it (the pin's fit spline).
    Fit(usize, usize, bool),
}

/// What a profile test asserts of the regions found.
struct ProfileWant {
    /// The areas, least first, with a tolerance each.
    areas: Vec<(f64, f64)>,
    /// The number of input pieces on the outline of the first profile.
    outer_pieces: Option<usize>,
    /// The number of holes of the first profile.
    holes: Option<usize>,
    /// The sum of the areas, with a tolerance.
    total: Option<(f64, f64)>,
    /// The region the point lies inside, its area with a tolerance; when set and `areas`
    /// is empty, the other regions are not counted.
    at: Option<((f64, f64), f64, f64)>,
    /// The test's other assertions over the regions found (which input pieces bound which
    /// region, closed outlines, corners), each failure worded.
    check: Option<ProfileCheck>,
}

/// A profile test's own assertions over the regions `find_profiles` found.
type ProfileCheck = Box<dyn Fn(&[scx_planar::Profile]) -> Vec<String>>;

struct ProfileCase {
    key: &'static str,
    scene: Scene,
    pieces: Vec<Piece>,
    /// The resolution `find_profiles` joins and cuts at, mm.
    resolution: f64,
    want: ProfileWant,
}

fn profile_segments(c: &ProfileCase, v: &[f64]) -> Vec<Segment> {
    let pt = |i: usize| {
        let (x, y) = pos(v, i);
        Point2::new(x, y)
    };
    let mut out = Vec::new();
    for p in &c.pieces {
        match *p {
            Piece::Line(l) => {
                out.push(Segment::line(
                    pt(c.scene.lines[l].0),
                    pt(c.scene.lines[l].1),
                ));
            }
            Piece::Arc(k, a, b) => {
                out.push(Segment::arc(
                    pt(c.scene.circles[k].0),
                    pt(a),
                    pt(b),
                    Sense::Forward,
                ));
            }
            Piece::Circle(k) => out.push(Segment::circle(
                pt(c.scene.circles[k].0),
                v[2 * c.scene.pts.len() + k],
                Sense::Forward,
            )),
            Piece::Cubic([a, b, cc, d]) => out.push(Segment::cubic(pt(a), pt(b), pt(cc), pt(d))),
            Piece::ClosedControl(first, n) => {
                let controls: Vec<Point2> = (first..first + n).map(pt).collect();
                out.extend(
                    closed_cubics(&controls)
                        .into_iter()
                        .map(|[a, b, cc, d]| Segment::cubic(a, b, cc, d)),
                );
            }
            Piece::Fit(first, n, closed) => {
                let mut through: Vec<Point2> = (first..first + n).map(pt).collect();
                if closed {
                    through.push(pt(first));
                }
                out.extend(
                    fit_cubics(&through, closed)
                        .into_iter()
                        .map(|[a, b, cc, d]| Segment::cubic(a, b, cc, d)),
                );
            }
        }
    }
    out
}

/// The spans of the closed cubic B-spline over `controls`, as Bézier controls.
fn closed_cubics(controls: &[Point2]) -> Vec<[Point2; 4]> {
    scx_planar::spline::control_beziers(controls, 3, scx_planar::spline::Closure::Closed)
        .map(|spans| {
            spans
                .iter()
                .filter_map(|b| <[Point2; 4]>::try_from(b.controls()).ok())
                .collect()
        })
        .unwrap_or_default()
}

/// The spans of the spline through `through` (closed: its last point the first), as Bézier
/// controls.
fn fit_cubics(through: &[Point2], closed: bool) -> Vec<[Point2; 4]> {
    let closure = if closed {
        scx_planar::spline::Closure::Closed
    } else {
        scx_planar::spline::Closure::Open
    };
    scx_planar::spline::fit_beziers(through, closure).unwrap_or_default()
}

/// The cubic Bézier `c` at `t` (de Casteljau) with its controls over `[0, t]` and `[t, 1]`.
fn split_cubic(c: [Point2; 4], t: f64) -> ([Point2; 4], [Point2; 4]) {
    let mix = |a: Point2, b: Point2| Point2::new(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t);
    let [p0, p1, p2, p3] = c;
    let (a, b, cc) = (mix(p0, p1), mix(p1, p2), mix(p2, p3));
    let (d, e) = (mix(a, b), mix(b, cc));
    let f = mix(d, e);
    ([p0, a, d, f], [f, e, cc, p3])
}

/// [`bezier_term`] of Bézier controls as points.
fn term_of(c: [Point2; 4]) -> f64 {
    bezier_term(c.map(|q| (q.x, q.y)))
}

/// The signed area term `(x dy - y dx) / 2` of the cubic Bézier `p`, integrated in closed
/// form: `(6 p0×p1 + 3 p0×p2 + p0×p3 + 3 p1×p2 + 3 p1×p3 + 6 p2×p3) / 20`. A loop's area is
/// the sum over its pieces (a line `p×q / 2`).
fn bezier_term(p: [(f64, f64); 4]) -> f64 {
    let x = |a: (f64, f64), b: (f64, f64)| a.0 * b.1 - a.1 * b.0;
    let [p0, p1, p2, p3] = p;
    (6.0 * x(p0, p1)
        + 3.0 * x(p0, p2)
        + x(p0, p3)
        + 3.0 * x(p1, p2)
        + 3.0 * x(p1, p3)
        + 6.0 * x(p2, p3))
        / 20.0
}

/// Solves the scene with `scx-sketch`, finds the profiles of the solved curves, and compares.
fn run_profile_case(c: &ProfileCase) -> Row {
    let key = c.key.to_string();
    let differs = |detail: String| Row {
        key: key.clone(),
        outcome: "differs",
        detail,
    };
    let mut vals: Vec<f64> = c.scene.pts.iter().flat_map(|&(x, y)| [x, y]).collect();
    vals.extend(c.scene.circles.iter().map(|&(_, r)| r));
    let built = match build(&c.scene, &mut Vec::new(), &vals, &[]) {
        Ok(b) => b,
        Err(e) => return differs(format!("scene refused: {e}")),
    };
    let solved = match scx_solve(&built, &vals, Some(&vals), false, &Stop::new()) {
        Got::Solved { values, .. } => values,
        Got::Conflict { named } => return differs(format!("solve conflict {named:?}")),
        Got::Cancelled => return differs("solve cancelled".into()),
        Got::Refused(why) => return differs(format!("solve refused: {why}")),
    };
    let worst = c
        .scene
        .cons
        .iter()
        .flat_map(|&cn| residuals(&c.scene, cn, &solved))
        .fold(0.0f64, |w, r| w.max(r.abs()));
    if worst > MET || !worst.is_finite() {
        return differs(format!("a constraint is off by {worst:.2e}"));
    }
    let Some(res) = Resolution::new(Length::from_mm(c.resolution)) else {
        return differs("bad resolution".into());
    };
    let found = match find_profiles(
        &profile_segments(c, &solved),
        res,
        &mut Budget::unlimited(),
        &Stop::new(),
    ) {
        Ok(f) => f.profiles,
        // A region pinched at a touch builds where the touch is proved to rounding (PF75,
        // `find_profiles` with `Region::with_pinches`); curves the arrangement met within the
        // zone but apart by more than rounding are refused by name (PF1155 ruling 4), where
        // the pin builds them.
        Err(scx_planar::ProfilesError::Arrangement(scx_planar::RegionBooleanError::Pinched)) => {
            return Row {
                key,
                outcome: "unsupported",
                detail:
                    "a pinch whose curves miss by more than rounding (Pinched, PF1155 ruling 4)"
                        .into(),
            };
        }
        Err(e) => return differs(format!("find_profiles refused: {e:?}")),
    };
    let mut got: Vec<f64> = found.iter().map(|p| p.region.area()).collect();
    got.sort_by(f64::total_cmp);
    let mut diffs = Vec::new();
    if let Some(((x, y), area, tol)) = c.want.at {
        let q = Point2::new(x, y);
        let inside: Vec<f64> = found
            .iter()
            .filter(|p| p.region.classify(q) == Ok(scx_planar::Place::Inside))
            .map(|p| p.region.area())
            .collect();
        match inside.as_slice() {
            [a] if (a - area).abs() <= tol => {}
            _ => diffs.push(format!(
                "regions about ({x}, {y}) {inside:?}, wanted one of {area} within {tol:e}"
            )),
        }
    }
    if (c.want.at.is_some() || c.want.check.is_some()) && c.want.areas.is_empty() {
    } else if got.len() != c.want.areas.len() {
        diffs.push(format!(
            "{} profiles {got:.6?}, wanted {}",
            got.len(),
            c.want.areas.len()
        ));
    } else {
        for (g, &(a, tol)) in got.iter().zip(&c.want.areas) {
            if (g - a).abs() > tol {
                diffs.push(format!("area {g}, wanted {a} within {tol:e}"));
            }
        }
    }
    if let Some((t, tol)) = c.want.total {
        let sum: f64 = got.iter().sum();
        if (sum - t).abs() > tol {
            diffs.push(format!("areas sum to {sum}, wanted {t} within {tol:e}"));
        }
    }
    if let (Some(n), Some(p)) = (c.want.outer_pieces, found.first())
        && p.outer_pieces.len() != n
    {
        diffs.push(format!(
            "{} pieces on the outline, wanted {n}",
            p.outer_pieces.len()
        ));
    }
    if let (Some(n), Some(p)) = (c.want.holes, found.first())
        && p.region.holes().len() != n
    {
        diffs.push(format!("{} holes, wanted {n}", p.region.holes().len()));
    }
    if let Some(check) = &c.want.check {
        diffs.extend(check(&found));
    }
    if !diffs.is_empty() {
        return differs(diffs.join("; "));
    }
    Row {
        key,
        outcome: "match-truth",
        detail: format!("{} profiles, areas {got:.6?}", got.len()),
    }
}

fn plain(areas: &[(f64, f64)]) -> ProfileWant {
    ProfileWant {
        total: None,
        areas: areas.to_vec(),
        outer_pieces: None,
        holes: None,
        at: None,
        check: None,
    }
}

/// The pin's `tangent_joint_end_plate`: the end plate of #14256. `held` puts the arcs' ends on
/// the lines and circles with constraints (the solver places them); otherwise they stay where
/// the pin's solver left them. The horizontal line is raised by `lift`.
fn end_plate(lift: f64, held: bool) -> (Scene, Vec<Piece>) {
    let mut s = Scene::new();
    let knee_x = (50.0_f64.powi(2) - 11.125_f64.powi(2)).sqrt();
    let top_left = s.pt(-14.0, 90.0);
    let top_right = s.pt(14.0, 90.0);
    let shoulder = s.pt(14.0, 48.0);
    let knee = s.pt(knee_x, 11.125);
    let right_top = s.pt(90.0, 11.125);
    let right_bottom = s.pt(90.0, -11.125);
    let step_bottom = s.pt(25.0, -11.125);
    let step_top = s.pt(25.0, 0.0);
    let arc_start = s.pt(24.999_999_999_949_498, 5.025_035_674_136_865e-5);
    let arc_end = s.pt(0.000_225_212_847_214_982_2, 24.999_999_999_324_313);
    let ledge_right = s.pt(0.0, 25.0 + lift);
    let ledge_left = s.pt(-14.0, 25.0 + lift);
    let big = s.circle(0, 50.0);
    let small = s.circle(0, 25.0);
    let mut pieces = Vec::new();
    let mut ls = Vec::new();
    for (a, b) in [(top_left, top_right), (top_right, shoulder)] {
        ls.push(s.line(a, b));
    }
    let first = ls.len();
    for (a, b) in [
        (right_top, knee),
        (right_bottom, right_top),
        (step_bottom, right_bottom),
        (step_top, step_bottom),
    ] {
        ls.push(s.line(a, b));
    }
    let arc_pos = first;
    let (ledge, closing) = (
        s.line(ledge_left, ledge_right),
        s.line(top_left, ledge_left),
    );
    let step = ls[first + 3];
    pieces.extend(ls[..first].iter().map(|&l| Piece::Line(l)));
    pieces.push(Piece::Arc(big, knee, shoulder));
    pieces.extend(ls[arc_pos..].iter().map(|&l| Piece::Line(l)));
    pieces.push(Piece::Arc(small, arc_start, arc_end));
    pieces.extend([ledge, closing].map(Piece::Line));
    for p in [
        top_left,
        top_right,
        shoulder,
        knee,
        right_top,
        right_bottom,
        step_bottom,
        step_top,
        ledge_right,
        ledge_left,
    ] {
        s.add(C::Fix(p));
    }
    s.add(C::Rad(big, 50.0));
    s.add(C::Rad(small, 25.0));
    s.add(C::OnCirc(knee, big));
    s.add(C::OnCirc(shoulder, big));
    if held {
        s.add(C::OnCirc(arc_start, small));
        s.add(C::OnCirc(arc_end, small));
        s.add(C::OnLine(arc_start, step));
        s.add(C::OnLine(arc_end, ledge));
    } else {
        s.add(C::Fix(arc_start));
        s.add(C::Fix(arc_end));
    }
    (s, pieces)
}

fn end_plate_area() -> f64 {
    let knee = (50.0_f64.powi(2) - 11.125_f64.powi(2)).sqrt();
    let corners = [
        (25.0, -11.125),
        (90.0, -11.125),
        (90.0, 11.125),
        (knee, 11.125),
        (14.0, 48.0),
        (14.0, 90.0),
        (-14.0, 90.0),
        (-14.0, 25.0),
        (0.0, 25.0),
        (25.0, 0.0),
    ];
    let polygon: f64 = (0..corners.len())
        .map(|i| {
            let ((x0, y0), (x1, y1)) = (corners[i], corners[(i + 1) % corners.len()]);
            x0 * y1 - x1 * y0
        })
        .sum();
    // A circular segment of radius r and sweep t has area r^2 (t - sin t) / 2.
    let segment = |r: f64, sweep: f64| r * r / 2.0 * (sweep - sweep.sin());
    polygon / 2.0 + segment(50.0, 48.0_f64.atan2(14.0) - 11.125_f64.atan2(knee))
        - segment(25.0, core::f64::consts::FRAC_PI_2)
}

fn profile_cases() -> Vec<ProfileCase> {
    use std::f64::consts::PI;
    let mut out = Vec::new();

    // PF1362: a line across a circle gives two half discs; a belt (two circles joined by two
    // lines tangent to both, their ends held on the circles) gives the two discs and the band
    // between them.
    {
        let mut s = Scene::new();
        let k = s.circle(0, 10.0);
        let (a, b) = (s.pt(-15.0, 0.0), s.pt(15.0, 0.0));
        let l = s.line(a, b);
        s.add(C::Rad(k, 10.0));
        s.add(C::Fix(a));
        s.add(C::Fix(b));
        out.push(ProfileCase {
            key: "tests.rs::profiles_split_at_crossings_and_touch_points#crossing",
            scene: s,
            pieces: vec![Piece::Circle(k), Piece::Line(l)],
            resolution: 1e-4,
            want: plain(&[(PI * 50.0, 1e-6), (PI * 50.0, 1e-6)]),
        });
    }
    {
        let mut s = Scene::new();
        let c1 = s.circle(0, 20.0);
        let o2 = s.pt(50.0, 0.0);
        let c2 = s.circle(o2, 10.0);
        let (a1, b1) = (s.pt(3.0, 19.0), s.pt(47.0, 13.0));
        let (a2, b2) = (s.pt(1.0, -22.0), s.pt(44.0, -8.0));
        let (l1, l2) = (s.line(a1, b1), s.line(a2, b2));
        for (p, k) in [(a1, c1), (b1, c2), (a2, c1), (b2, c2)] {
            s.add(C::OnCirc(p, k));
        }
        for (l, k) in [(l1, c1), (l1, c2), (l2, c1), (l2, c2)] {
            s.add(C::TanLineCirc(l, k));
        }
        s.add(C::Rad(c1, 20.0));
        s.add(C::Rad(c2, 10.0));
        out.push(ProfileCase {
            key: "tests.rs::profiles_split_at_crossings_and_touch_points#belt",
            scene: s,
            pieces: vec![
                Piece::Circle(c1),
                Piece::Circle(c2),
                Piece::Line(l1),
                Piece::Line(l2),
            ],
            resolution: 1e-4,
            want: want_with(&[], |found| {
                let areas: Vec<f64> = found.iter().map(|p| p.region.area()).collect();
                let total: f64 = areas.iter().sum();
                let mut d = Vec::new();
                if areas.len() != 3 {
                    d.push(format!(
                        "{} profiles {areas:.6?}, wanted the two discs and the band",
                        areas.len()
                    ));
                }
                if total <= PI * 500.0 {
                    d.push(format!("total {total}, wanted over {}", PI * 500.0));
                }
                d
            }),
        });
    }

    // A square standing on a longer line, a line hanging across it 2e-5 from the corner.
    {
        let mut s = Scene::new();
        let long = (s.pt(0.0, 0.0), s.pt(3.0, 0.0));
        let l0 = s.line(long.0, long.1);
        let [a, b, c, d] =
            [(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0)].map(|(x, y)| s.pt(x, y));
        let sides = [s.line(b, c), s.line(c, d), s.line(d, a)];
        s.add(C::OnLine(a, l0));
        s.add(C::OnLine(b, l0));
        let (h0, h1) = (s.pt(1.0 - 2e-5, -0.5), s.pt(1.0 - 2e-5, 0.5));
        let hang = s.line(h0, h1);
        let mut pieces = vec![Piece::Line(l0)];
        pieces.extend(sides.map(Piece::Line));
        pieces.push(Piece::Line(hang));
        out.push(ProfileCase {
            key: "tests.rs::profiles_crossing_next_to_a_corner_keeps_the_corner",
            scene: s,
            pieces,
            resolution: 1e-4,
            want: plain(&[(1.0, 1e-4)]),
        });
    }

    // A rectangle cut by a line, and a stray line ending 1e-3 from where it crosses a side.
    {
        let mut s = Scene::new();
        let (ids, ls) = s.rect([(0.0, -1.0), (1.0, -1.0), (1.0, 1.0), (0.0, 1.0)]);
        s.dimension_rect(ls, 1.0, 2.0);
        s.add(C::Fix(ids[0]));
        let (a, b) = (s.pt(-1.0, 0.0), s.pt(2.0, 0.0));
        let cut = s.line(a, b);
        let (c, d) = (s.pt(0.000_999_98, 0.000_009_9), s.pt(0.3, 0.6));
        let stray = s.line(c, d);
        let mut pieces: Vec<Piece> = ls.map(Piece::Line).to_vec();
        pieces.extend([Piece::Line(cut), Piece::Line(stray)]);
        out.push(ProfileCase {
            key: "tests.rs::profiles_crossing_next_to_a_stray_end_still_splits",
            scene: s,
            pieces,
            resolution: 1e-4,
            // The stray end is 1e-5 from the cut line, inside the resolution, so the arrangement
            // puts the cut at the end (9.9e-6 off the line): each half is off by half that
            // times its width. The pin's exact 1e-9 is not asked of a resolution of 1e-4.
            want: plain(&[(1.0, 1e-5), (1.0, 1e-5)]),
        });
    }

    // A line overshooting a crossing line by 2e-5, a rectangle standing on it 1e-3 on.
    {
        let mut s = Scene::new();
        let (a, b) = (s.pt(-2e-5, 0.0), s.pt(3.0, 0.0));
        let base = s.line(a, b);
        let (c, d) = (s.pt(0.0, -0.5), s.pt(0.0, 0.5));
        let cross = s.line(c, d);
        let x = 0.000_999_99;
        let p: Vec<usize> = [(x, 0.000_009_9), (x, 1.0), (2.0, 1.0), (2.0, 0.0)]
            .iter()
            .map(|&(px, py)| s.pt(px, py))
            .collect();
        let mut pieces = vec![Piece::Line(base), Piece::Line(cross)];
        for w in p.windows(2) {
            pieces.push(Piece::Line(s.line(w[0], w[1])));
        }
        s.add(C::Fix(a));
        out.push(ProfileCase {
            key: "tests.rs::profiles_crossing_next_to_an_overshooting_end_keeps_the_corner_beside_it",
            scene: s,
            pieces,
            resolution: 1e-4,
            want: plain(&[(2.0 - x, 1e-4)]),
        });
    }

    // A square whose side ends miss by 3e-5 to 5e-5. The pin leaves it open (its caller's join
    // tolerance is tighter than the gaps); scx opens it at a resolution below the gaps and closes
    // it at 1e-4, where every gap is within the resolution.
    for (suffix, resolution, areas) in [
        ("", 2e-5, vec![]),
        ("#closes_at_1e-4", 1e-4, vec![(100.0, 1e-3)]),
    ] {
        let mut s = Scene::new();
        let [bl, br, rb, tr, tl, lt, lb] = [
            (0.0, 0.0),
            (10.0, 0.0),
            (10.000_05, 0.0),
            (10.0, 10.0),
            (0.0, 10.0),
            (0.0, 10.000_03),
            (0.0, 0.000_04),
        ]
        .map(|(x, y)| s.pt(x, y));
        let pieces = [(bl, br), (rb, tr), (tr, tl), (lt, lb)]
            .map(|(a, b)| Piece::Line(s.line(a, b)))
            .to_vec();
        out.push(ProfileCase {
            key: leak(format!(
                "tests.rs::profiles_keep_a_lone_short_piece_open{suffix}"
            )),
            scene: s,
            pieces,
            resolution,
            want: plain(&areas),
        });
    }

    // The end plate: arcs meeting lines at tangent joints, ends placed by the solver.
    {
        let (s, pieces) = end_plate(0.0, true);
        out.push(ProfileCase {
            key: "tests.rs::profiles_join_line_and_arc_ends_that_lie_on_each_other_at_a_tangent_joint",
            scene: s,
            pieces,
            resolution: 1e-4,
            want: ProfileWant {
                at: None,
                check: None,
                total: None,
                areas: vec![(end_plate_area(), 1e-6)],
                outer_pieces: Some(10),
                holes: Some(0),
            },
        });
    }

    // Raised 1e-5, the line's end is off the arc's end by 2.25e-4: a real gap, the outline
    // stays open (the arc's end stays where the pin's solver left it).
    {
        let (s, pieces) = end_plate(1e-5, false);
        out.push(ProfileCase {
            key: "tests.rs::profiles_join_line_and_arc_ends_that_lie_on_each_other_at_a_tangent_joint#lifted_1e-5_stays_open",
            scene: s,
            pieces,
            resolution: 1e-4,
            want: plain(&[]),
        });
    }

    // The arc's end as the pin's solver left it is 2.25e-4 along the tangent from the line's end.
    // The pin joins it because each end lies on the other curve; `find_profiles` joins within
    // its resolution only, so the outline is open at 1e-4 (recorded in the as-built section as a
    // gap) and closes at 3e-4.
    {
        let (s, pieces) = end_plate(0.0, false);
        out.push(ProfileCase {
            key: "tests.rs::profiles_join_line_and_arc_ends_that_lie_on_each_other_at_a_tangent_joint#pin_solver_ends_at_3e-4",
            scene: s,
            pieces,
            resolution: 3e-4,
            want: ProfileWant {
                at: None,
                check: None,
                total: None,
                areas: vec![(end_plate_area(), 1e-3)],
                outer_pieces: Some(10),
                holes: Some(0),
            },
        });
    }

    // An imported outline of 3000 short segments is one profile naming every piece.
    {
        let n = 3000usize;
        let mut s = Scene::new();
        let at = |k: usize| {
            let a = core::f64::consts::TAU * k as f64 / n as f64;
            (100.0 * a.cos(), 100.0 * a.sin())
        };
        let mut pieces = Vec::new();
        for k in 0..n {
            let (p0, p1) = (at(k), at(k + 1));
            let (a, b) = (s.pt(p0.0, p0.1), s.pt(p1.0, p1.1));
            pieces.push(Piece::Line(s.line(a, b)));
        }
        // The regular n-gon of circumradius 100.
        let area = 0.5 * n as f64 * 100.0 * 100.0 * (core::f64::consts::TAU / n as f64).sin();
        out.push(ProfileCase {
            key: "profiles.rs::an_imported_outline_of_short_segments_is_one_profile",
            scene: s,
            pieces,
            resolution: 1e-7,
            want: ProfileWant {
                at: None,
                check: None,
                total: None,
                areas: vec![(area, 1e-6)],
                outer_pieces: Some(n),
                holes: Some(0),
            },
        });
    }

    // Solver tangencies (SK10d): two fixed circles and two free lines, longer than the band,
    // made tangent to both; the band is the hull less the two discs.
    for (suffix, r1, r2, d) in [
        ("", 15.0, 8.0, 40.0),
        ("#r_20_10", 20.0, 10.0, 50.0),
        ("#r_7.3_7.3", 7.3, 7.3, 21.1),
    ] {
        let mut s = Scene::new();
        let (o1, o2) = (s.pt(0.0, 0.0), s.pt(d, 0.0));
        let (c1, c2) = (s.circle(o1, r1), s.circle(o2, r2));
        let (a1, b1) = (s.pt(-r1, r1 + 2.0), s.pt(d + r2 + 5.0, r2 - 1.0));
        let (a2, b2) = (s.pt(-r1, -r1 - 2.0), s.pt(d + r2 + 5.0, 1.0 - r2));
        let (l1, l2) = (s.line(a1, b1), s.line(a2, b2));
        s.add(C::Fix(o1));
        s.add(C::Fix(o2));
        s.add(C::Rad(c1, r1));
        s.add(C::Rad(c2, r2));
        for (l, k) in [(l1, c1), (l1, c2), (l2, c1), (l2, c2)] {
            s.add(C::TanLineCirc(l, k));
        }
        let alpha = ((r1 - r2) / d).asin();
        let tangent_len = (d * d - (r1 - r2) * (r1 - r2)).sqrt();
        let hull =
            r1 * r1 * (PI / 2.0 + alpha) + r2 * r2 * (PI / 2.0 - alpha) + (r1 + r2) * tangent_len;
        let (d1, d2) = (PI * r1 * r1, PI * r2 * r2);
        let mut areas = vec![(d1, 1e-6), (d2, 1e-6), (hull - d1 - d2, 1e-6 * hull)];
        areas.sort_by(|a, b| a.0.total_cmp(&b.0));
        out.push(ProfileCase {
            key: leak(format!(
                "tests.rs::solver_tangencies_split_profiles{suffix}"
            )),
            scene: s,
            pieces: vec![
                Piece::Circle(c1),
                Piece::Circle(c2),
                Piece::Line(l1),
                Piece::Line(l2),
            ],
            resolution: 1e-4,
            want: ProfileWant {
                at: None,
                check: None,
                total: None,
                areas,
                outer_pieces: None,
                holes: None,
            },
        });
    }

    // The same test's square, a fixed side tangent to a circle the solver places inside it
    // and outside it.
    // The pin's fourth scene, the disc tangent inside the square's top side, leaves the square
    // less the disc pinched at the touch: `find_profiles` refuses it by name
    // (`RegionBooleanError::Pinched`, research 79 `SK12` Open), so it is not replayed here.
    for (suffix, inside, centre) in [("#square_outside", false, (5.0, 16.7))] {
        let mut s = Scene::new();
        let corners = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)].map(|(x, y)| s.pt(x, y));
        let sides: Vec<usize> = (0..4)
            .map(|k| s.line(corners[k], corners[(k + 1) % 4]))
            .collect();
        for &p in &corners {
            s.add(C::Fix(p));
        }
        let o = s.pt(centre.0, centre.1);
        let k = s.circle(o, 3.7);
        s.add(C::Rad(k, 3.7));
        s.add(C::TanLineCirc(sides[2], k));
        let disc = PI * 3.7 * 3.7;
        let mut areas = if inside {
            vec![(disc, 1e-6), (100.0 - disc, 1e-6)]
        } else {
            vec![(disc, 1e-6), (100.0, 1e-6)]
        };
        areas.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut pieces: Vec<Piece> = sides.iter().map(|&l| Piece::Line(l)).collect();
        pieces.push(Piece::Circle(k));
        out.push(ProfileCase {
            key: leak(format!(
                "tests.rs::solver_tangencies_split_profiles{suffix}"
            )),
            scene: s,
            pieces,
            resolution: 1e-4,
            want: ProfileWant {
                at: None,
                check: None,
                total: None,
                areas,
                outer_pieces: None,
                holes: None,
            },
        });
    }
    general_profile_cases(&mut out);
    detection_profile_cases(&mut out);
    out
}

/// The bump `(0,0) (0,h) (w,h) (w,0)` above a level `k` over its base: `x' = 6w u`,
/// `y = 3h u` with `u = t(1-t)`, the area integrated in closed form between the roots of
/// `3h u = k`.
fn bump_cap(w: f64, h: f64, k: f64) -> f64 {
    let disc = (1.0 - 4.0 * k / (3.0 * h)).sqrt();
    let (t1, t2) = (0.5 * (1.0 - disc), 0.5 * (1.0 + disc));
    let iu = |t: f64| t * t / 2.0 - t * t * t / 3.0;
    let iu2 = |t: f64| t * t * t / 3.0 - t * t * t * t / 2.0 + t * t * t * t * t / 5.0;
    18.0 * h * w * (iu2(t2) - iu2(t1)) - 6.0 * w * k * (iu(t2) - iu(t1))
}

/// Adds the cubic over `controls` to the scene; its piece.
fn cubic_piece(s: &mut Scene, controls: [(f64, f64); 4]) -> Piece {
    Piece::Cubic(controls.map(|(x, y)| s.pt(x, y)))
}

/// The pin's profile tests over cubics (PT26b): `find_profiles` cuts them as chords and puts
/// the exact curve back; the areas are closed forms (Green's theorem over the Béziers).
fn general_profile_cases(out: &mut Vec<ProfileCase>) {
    use std::f64::consts::PI;
    // Three cubics with the same ends: an arch of height 3, one of height 2 under it, and a
    // dip of depth 3 back.
    {
        let mut s = Scene::new();
        let a = [(0.0, 0.0), (0.0, 3.0), (3.0, 3.0), (3.0, 0.0)];
        let b = [(3.0, 0.0), (3.0, -3.0), (0.0, -3.0), (0.0, 0.0)];
        let c = [(0.0, 0.0), (0.0, 2.0), (3.0, 2.0), (3.0, 0.0)];
        let pieces = vec![
            cubic_piece(&mut s, a),
            cubic_piece(&mut s, b),
            cubic_piece(&mut s, c),
        ];
        let mut areas = [
            (bezier_term(a) - bezier_term(c)).abs(),
            (bezier_term(c) + bezier_term(b)).abs(),
        ];
        areas.sort_by(f64::total_cmp);
        out.push(ProfileCase {
            key: "profiles.rs::cubic_boundaries_with_the_same_ends_keep_their_distinct_regions",
            scene: s,
            pieces,
            resolution: 1e-7,
            want: plain(&areas.map(|a| (a, 1e-9))),
        });
    }
    // The pin's `cubic_lens` (an SVG outline in pixels, y down), drawn twice: the copy the
    // same way or reversed, and moved 10 right or not.
    let lens = |reversed: bool| {
        let scale = 25.4 / 96.0;
        let mut spans = [
            [(0.0, 0.0), (0.0, 5.0), (12.0, 4.0), (11.0, -1.0)],
            [(11.0, -1.0), (10.0, -6.0), (-1.0, -5.0), (0.0, 0.0)],
        ]
        .map(|c| c.map(|(x, y): (f64, f64)| (x * scale, -y * scale)));
        if reversed {
            for c in &mut spans {
                c.reverse();
            }
        }
        spans
    };
    let lens_area = (bezier_term(lens(false)[0]) + bezier_term(lens(false)[1])).abs();
    for (key, reversed, shift) in [
        (
            "profiles.rs::duplicate_cubic_outlines_keep_the_profile_and_source_curves#reversed",
            true,
            0.0,
        ),
        (
            "profiles.rs::duplicate_cubic_outlines_keep_the_profile_and_source_curves#same_way",
            false,
            0.0,
        ),
        (
            "profiles.rs::moving_a_duplicate_cubic_outline_updates_cached_profiles",
            true,
            10.0,
        ),
    ] {
        let mut s = Scene::new();
        let mut pieces: Vec<Piece> = lens(false)
            .into_iter()
            .map(|c| cubic_piece(&mut s, c))
            .collect();
        for c in lens(reversed) {
            pieces.push(cubic_piece(&mut s, c.map(|(x, y)| (x + shift, y))));
        }
        let areas: Vec<(f64, f64)> = vec![(lens_area, 1e-12); if shift == 0.0 { 1 } else { 2 }];
        out.push(ProfileCase {
            key,
            scene: s,
            pieces,
            resolution: 1e-7,
            want: plain(&areas),
        });
    }
    // An arch of height 6 over a line, cut or not by a line at 0.1 inside its end chords.
    for cut in [false, true] {
        let mut s = Scene::new();
        let arch = cubic_piece(&mut s, [(0.0, 0.0), (0.0, 6.0), (10.0, 6.0), (10.0, 0.0)]);
        let (a, b) = (s.pt(10.0, 0.0), s.pt(0.0, 0.0));
        let mut pieces = vec![arch, Piece::Line(s.line(a, b))];
        let whole = 0.6 * 10.0 * 6.0;
        let mut areas = vec![(whole, 1e-9)];
        if cut {
            let (c, d) = (s.pt(-1.0, 0.1), s.pt(11.0, 0.1));
            pieces.push(Piece::Line(s.line(c, d)));
            let top = bump_cap(10.0, 6.0, 0.1);
            areas = vec![(whole - top, 1e-9), (top, 1e-9)];
            areas.sort_by(|x, y| x.0.total_cmp(&y.0));
        }
        out.push(ProfileCase {
            key: if cut {
                "profiles.rs::a_loop_between_crossings_in_a_splines_end_pieces_takes_only_the_part_between_them#cut"
            } else {
                "profiles.rs::a_loop_between_crossings_in_a_splines_end_pieces_takes_only_the_part_between_them#whole"
            },
            scene: s,
            pieces,
            resolution: 1e-7,
            want: plain(&areas),
        });
    }
    // A cubic across a circle of radius 5: the two parts are the disc.
    {
        let mut s = Scene::new();
        let o = s.pt(0.0, 0.0);
        let k = s.circle(o, 5.0);
        let spline = cubic_piece(&mut s, [(0.5, -8.0), (6.0, -3.0), (6.5, 3.5), (1.0, 8.0)]);
        out.push(ProfileCase {
            key: "profiles.rs::a_spline_crossing_a_circle_keeps_its_exact_curve_to_the_crossings",
            scene: s,
            pieces: vec![Piece::Circle(k), spline],
            resolution: 1e-7,
            want: ProfileWant {
                at: None,
                check: None,
                areas: vec![(0.0, f64::INFINITY); 2],
                outer_pieces: Some(2),
                holes: None,
                total: Some((25.0 * PI, 1e-6)),
            },
        });
    }
    // A closed cubic B-spline over twelve points of the ellipse 30 by 10, cut by a line
    // 0.004 under the top of its 24-per-span polyline: the cap and the rest are the hull.
    {
        let mut s = Scene::new();
        let ring: Vec<Point2> = (0..12)
            .map(|k| {
                let a = std::f64::consts::TAU * f64::from(k) / 12.0;
                Point2::new(30.0 * a.cos(), 10.0 * a.sin())
            })
            .collect();
        let first = s.pts.len();
        for q in &ring {
            s.pt(q.x, q.y);
        }
        let spans = closed_cubics(&ring);
        let hull: f64 = spans
            .iter()
            .map(|c| bezier_term(c.map(|q| (q.x, q.y))))
            .sum::<f64>()
            .abs();
        let top = spans
            .iter()
            .flat_map(|&[a, b, c, d]| {
                (0..=24).map(move |i| {
                    let t = f64::from(i) / 24.0;
                    let u = 1.0 - t;
                    u * u * u * a.y
                        + 3.0 * u * u * t * b.y
                        + 3.0 * u * t * t * c.y
                        + t * t * t * d.y
                })
            })
            .fold(f64::MIN, f64::max);
        let (a, b) = (s.pt(-40.0, top - 0.004), s.pt(40.0, top - 0.004));
        let cut = s.line(a, b);
        out.push(ProfileCase {
            key: "profiles.rs::a_line_crossing_a_spline_at_a_shallow_angle_keeps_the_exact_curve",
            scene: s,
            pieces: vec![Piece::ClosedControl(first, 12), Piece::Line(cut)],
            resolution: 1e-7,
            want: ProfileWant {
                at: None,
                check: None,
                areas: vec![(0.0, f64::INFINITY); 2],
                outer_pieces: None,
                holes: None,
                total: Some((hull, 1e-6)),
            },
        });
    }
    pin_touch_profile_cases(out);
}

/// The pin's profile tests over near copies and a fit spline (`PT26d`): areas from
/// Green's theorem over the exact curves.
fn pin_touch_profile_cases(out: &mut Vec<ProfileCase>) {
    // A region between two lines ending on a cubic split in two and a near copy of it (the
    // copies 0.0004 apart): the region about (30, 0) is the part right of the copy within
    // the pin's bound (the copies apart plus its chord tolerance, over the 4 high region).
    {
        let mut s = Scene::new();
        let (y0, y1) = (-2.0006, 1.9994);
        let (a, b, cc, d) = (
            s.pt(10.0, y0),
            s.pt(35.0, y0),
            s.pt(10.0, y1),
            s.pt(35.0, y1),
        );
        let mut pieces = vec![
            Piece::Line(s.line(a, b)),
            Piece::Line(s.line(cc, d)),
            Piece::Line(s.line(b, d)),
        ];
        let copy = [
            (19.8991, -2.01),
            (20.03515, -0.66338),
            (20.03416, 0.69358),
            (19.89613, 2.04),
        ];
        for controls in [
            [
                (19.89975, -2.0),
                (19.96654, -1.33543),
                (20.0, -0.66792),
                (20.0, 0.0),
            ],
            [
                (20.0, 0.0),
                (20.0, 0.66792),
                (19.96654, 1.33543),
                (19.89975, 2.0),
            ],
            copy,
        ] {
            pieces.push(cubic_piece(&mut s, controls));
        }
        // The copy between the lines (its y rises with t), closed by the lines and x = 35.
        let copy = copy.map(|(x, y)| Point2::new(x, y));
        let t_at = |y: f64| {
            let (mut lo, mut hi) = (0.0f64, 1.0f64);
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if split_cubic(copy, mid).0[3].y < y {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        };
        let (t0, t1) = (t_at(y0), t_at(y1));
        let upper = split_cubic(copy, t0).1;
        let part = split_cubic(upper, (t1 - t0) / (1.0 - t0)).0;
        let line = |p: Point2, q: Point2| 0.5 * (p.x * q.y - p.y * q.x);
        let (top, bottom) = (Point2::new(35.0, part[3].y), Point2::new(35.0, part[0].y));
        let right =
            (term_of(part) + line(part[3], top) + line(top, bottom) + line(bottom, part[0])).abs();
        out.push(ProfileCase {
            key: "profiles.rs::a_region_ending_on_two_near_copies_of_a_spline_is_a_closed_loop",
            scene: s,
            pieces,
            resolution: 1e-5,
            want: ProfileWant {
                areas: Vec::new(),
                outer_pieces: None,
                holes: None,
                total: None,
                at: Some(((30.0, 0.0), right, 6e-3)),
                check: None,
            },
        });
    }
    // A closed fit spline through six points, and an open one bulging out of it from the
    // middle of its first span, out past the second fit point by 15 %, to the middle of
    // its second: the inside and the bulge.
    {
        let mut s = Scene::new();
        let ring = [
            (20.0, 0.0),
            (10.0, 17.0),
            (-10.0, 17.0),
            (-20.0, 0.0),
            (-10.0, -17.0),
            (10.0, -17.0),
        ];
        let first = s.pts.len();
        for &(x, y) in &ring {
            s.pt(x, y);
        }
        let mut through: Vec<Point2> = ring.iter().map(|&(x, y)| Point2::new(x, y)).collect();
        through.push(Point2::new(ring[0].0, ring[0].1));
        let spans = fit_cubics(&through, true);
        let inside: f64 = spans.iter().map(|&c| term_of(c)).sum::<f64>().abs();
        let (_, fwd0) = split_cubic(spans[0], 0.5);
        let (back1, _) = split_cubic(spans[1], 0.5);
        let (start, end) = (fwd0[0], back1[3]);
        let corner = Point2::new(spans[0][3].x * 1.15, spans[0][3].y * 1.15);
        let bulge = [start, corner, end];
        let b0 = s.pts.len();
        for q in &bulge {
            s.pt(q.x, q.y);
        }
        let lens = (fit_cubics(&bulge, false)
            .iter()
            .map(|&c| term_of(c))
            .sum::<f64>()
            - term_of(fwd0)
            - term_of(back1))
        .abs();
        out.push(ProfileCase {
            key: "profiles.rs::a_spline_ending_on_a_spline_between_its_samples_closes_a_region",
            scene: s,
            pieces: vec![Piece::Fit(first, 6, true), Piece::Fit(b0, 3, false)],
            resolution: 1e-5,
            want: plain(&[(lens, 1e-9), (inside, 1e-9)]),
        });
    }
}

fn profile_rows() -> Vec<Row> {
    profile_cases().iter().map(run_profile_case).collect()
}

/// A key built at run time, kept for the process (a handful of short strings).
fn leak(s: String) -> &'static str {
    Box::leak(s.into_boxed_str())
}

/// The pin's tests of tangents among other constraints (SK10d): every curve and point of the
/// test is in the scene from the start, the pin's later constraints added by step.
fn tangent_cases(out: &mut Vec<Case>) {
    use Basis::Truth;
    use std::f64::consts::PI;
    {
        // A circle of radius 10 about the origin with a horizontal tangent line; then a line
        // from the origin turned 30 degrees from it, 8 long; then a third line perpendicular
        // to that one (and parallel to itself, which holds).
        let mut s = Scene::new();
        let k = s.circle(0, 10.0);
        s.add(C::Rad(k, 10.0));
        let (la, lb) = (s.pt(-20.0, 12.0), s.pt(20.0, 11.0));
        let l = s.line(la, lb);
        s.add(C::TanLineCirc(l, k));
        s.add(C::Hor(l));
        let q = s.pt(10.0, 3.0);
        let m = s.line(0, q);
        let (n0, n1) = (s.pt(1.0, 1.0), s.pt(2.0, 5.0));
        let n2 = s.line(n0, n1);
        let (sin, cos) = (PI / 6.0).sin_cos();
        out.push(case(
            "tests.rs::line_tangent_to_circle_and_angles",
            Truth,
            s,
            vec![
                // The line, the free end of the second and the third line: 2 + 2 + 4.
                step(Want {
                    dof: Some(8),
                    dir: vec![(la, lb, 1.0, 0.0)],
                    ..Want::default()
                }),
                Step {
                    add: vec![C::Ang(l, m, PI / 6.0, false), C::Len(m, 8.0)],
                    want: Want {
                        dof: Some(6),
                        dir: vec![(0, q, cos, sin)],
                        at: vec![at(q, 8.0 * cos, 8.0 * sin)],
                        ..Want::default()
                    },
                    ..Step::default()
                },
                Step {
                    add: vec![C::Perp(m, n2), C::Par(n2, n2)],
                    want: Want::default(),
                    ..Step::default()
                },
            ],
        ));
    }
    {
        // continuation_tests.rs: two hexagons on circles of radius 8 centred on the ends of a
        // horizontal line 100 long whose midpoint is the origin; the line made 400 long in one
        // edit carries each hexagon out with its end, every side still 8.
        let mut s = Scene::new();
        let (start, end) = (s.pt(50.0, 0.0), s.pt(-50.0, 0.0));
        let axis = s.line(start, end);
        s.add(C::Mid(0, axis));
        let length = s.add(C::Len(axis, 100.0));
        s.add(C::Hor(axis));
        let mut corners = Vec::new();
        for (x, on) in [(-50.0, end), (50.0, start)] {
            let c = s.pt(x, 0.0);
            let k = s.circle(c, 8.0);
            s.add(C::Coin(on, c));
            s.add(C::Rad(k, 8.0));
            let ps: Vec<usize> = (0..6)
                .map(|i| {
                    let a = PI / 3.0 * f64::from(i + 4);
                    s.pt(x + 8.0 * a.cos(), 8.0 * a.sin())
                })
                .collect();
            let lines: Vec<usize> = (0..6).map(|i| s.line(ps[i], ps[(i + 1) % 6])).collect();
            for i in 0..5 {
                s.add(C::EqLen(lines[i], lines[i + 1]));
            }
            for &p in &ps {
                s.add(C::OnCirc(p, k));
            }
            s.add(C::Hor(lines[3]));
            corners.push((x.signum(), ps));
        }
        let want = |scale: f64| Want {
            dof: Some(0),
            at: corners
                .iter()
                .flat_map(|(side, ps)| {
                    ps.iter().zip(0u32..).map(move |(&p, i)| {
                        let a = PI / 3.0 * f64::from(i + 4);
                        at_tol(p, side * scale + 8.0 * a.cos(), 8.0 * a.sin(), 1e-6)
                    })
                })
                .collect(),
            ..Want::default()
        };
        out.push(case(
            "continuation_tests.rs::a_large_edit_moves_hexagons_on_a_lines_ends_instead_of_squeezing_their_sides",
            Truth,
            s,
            vec![
                step(want(50.0)),
                Step {
                    edit: vec![(length, 400.0)],
                    want: want(200.0),
                    ..Step::default()
                },
            ],
        ));
    }
}

// ---------------------------------------------------------------------------------------
// The pin's profile detection tests (`tests.rs`, PF1359): drawn lines, arcs and circles with
// no constraints, passed to `find_profiles` at the pin's endpoint join tolerance (its
// `ENDPOINT_JOIN_TOL`, 1e-4 mm). Each scene is the test's drawing in its drawing order, so a
// piece's index is the curve's place in the test; the assertions are the test's own, with
// the pin's curve ids read as those indices. A projected (linked) curve is drawn geometry to
// the profile search and is a piece here; a construction curve is no piece.
// ---------------------------------------------------------------------------------------

/// A drawing being built for a detection case: the scene's points and the pieces in order.
struct Drawn {
    s: Scene,
    pieces: Vec<Piece>,
}

impl Drawn {
    fn new() -> Self {
        Self {
            s: Scene::new(),
            pieces: Vec::new(),
        }
    }
    fn p(&mut self, x: f64, y: f64) -> usize {
        self.s.pt(x, y)
    }
    /// The line between two points; its piece index.
    fn line(&mut self, a: usize, b: usize) -> usize {
        let l = self.s.line(a, b);
        self.pieces.push(Piece::Line(l));
        self.pieces.len() - 1
    }
    /// The line between two new points.
    fn seg(&mut self, a: (f64, f64), b: (f64, f64)) -> usize {
        let (a, b) = (self.p(a.0, a.1), self.p(b.0, b.1));
        self.line(a, b)
    }
    /// The arc about `c` counter-clockwise from `a` to `b` (the pin's `add_arc`), its ends
    /// where they are drawn.
    fn arc(&mut self, c: (f64, f64), a: usize, b: usize) -> usize {
        let centre = self.p(c.0, c.1);
        let pa = self.s.pts[a];
        let k = self.s.circle(centre, (pa.0 - c.0).hypot(pa.1 - c.1));
        self.pieces.push(Piece::Arc(k, a, b));
        self.pieces.len() - 1
    }
    /// The arc between two new points.
    fn arc_at(&mut self, c: (f64, f64), a: (f64, f64), b: (f64, f64)) -> usize {
        let (a, b) = (self.p(a.0, a.1), self.p(b.0, b.1));
        self.arc(c, a, b)
    }
    fn circle(&mut self, c: (f64, f64), r: f64) -> usize {
        let centre = self.p(c.0, c.1);
        let k = self.s.circle(centre, r);
        self.pieces.push(Piece::Circle(k));
        self.pieces.len() - 1
    }
    fn case(self, key: &'static str, want: ProfileWant) -> ProfileCase {
        self.case_at(key, 1e-4, want)
    }
    /// At another resolution, where the test is about the pin's on-curve tolerance
    /// (`MERGE_TOL`, 1e-6 mm) rather than its endpoint join.
    fn case_at(self, key: &'static str, resolution: f64, want: ProfileWant) -> ProfileCase {
        ProfileCase {
            key,
            scene: self.s,
            pieces: self.pieces,
            resolution,
            want,
        }
    }
}

/// The areas, least first, and the test's other assertions.
fn want_with(
    areas: &[(f64, f64)],
    check: impl Fn(&[scx_planar::Profile]) -> Vec<String> + 'static,
) -> ProfileWant {
    ProfileWant {
        check: Some(Box::new(check)),
        ..plain(areas)
    }
}

/// The widest gap between a piece's end and the next one's start on any outline found.
fn outline_gap(found: &[scx_planar::Profile]) -> f64 {
    let mut worst = 0.0f64;
    for p in found {
        let segs = p.region.outer().segments();
        for (i, s) in segs.iter().enumerate() {
            let next = &segs[(i + 1) % segs.len()];
            worst = worst.max(s.end().distance(next.start()));
        }
    }
    worst
}

/// The pin's `p.region.outer.is_closed(tol)` for every profile.
fn closed_within(found: &[scx_planar::Profile], tol: f64) -> Vec<String> {
    let gap = outline_gap(found);
    if gap > tol {
        vec![format!(
            "an outline is open by {gap:e}, wanted within {tol:e}"
        )]
    } else {
        Vec::new()
    }
}

/// The areas of the profiles holding `q` (the pin's `profile_at_point`).
fn areas_at(found: &[scx_planar::Profile], q: (f64, f64)) -> Vec<f64> {
    let q = Point2::new(q.0, q.1);
    found
        .iter()
        .filter(|p| p.region.classify(q) == Ok(scx_planar::Place::Inside))
        .map(|p| p.region.area())
        .collect()
}

fn all_areas(found: &[scx_planar::Profile]) -> Vec<(Vec<usize>, f64)> {
    found
        .iter()
        .map(|p| (p.outer_pieces.clone(), p.region.area()))
        .collect()
}

/// The keys of a test run over several inputs: the test's own name for the first, a `#`
/// suffix naming the input for the rest.
fn variant(test: &str, first: bool, suffix: String) -> &'static str {
    if first {
        leak(format!("tests.rs::{test}"))
    } else {
        leak(format!("tests.rs::{test}#{suffix}"))
    }
}

#[allow(clippy::too_many_lines)]
fn detection_profile_cases(out: &mut Vec<ProfileCase>) {
    use std::f64::consts::{FRAC_PI_2, PI};

    // profiles_rectangle_with_hole_and_split: a rectangle round a circle, then one split.
    {
        let mut d = Drawn::new();
        let c = [(0.0, 0.0), (40.0, 0.0), (40.0, 30.0), (0.0, 30.0)].map(|(x, y)| d.p(x, y));
        for i in 0..4 {
            d.line(c[i], c[(i + 1) % 4]);
        }
        d.circle((20.0, 15.0), 5.0);
        out.push(d.case(
            "tests.rs::profiles_rectangle_with_hole_and_split",
            want_with(&[(PI * 25.0, 1e-6), (1200.0 - PI * 25.0, 1e-6)], |f| {
                let big: Vec<_> = f.iter().filter(|p| p.region.holes().len() == 1).collect();
                match big.as_slice() {
                    [p] if p.hole_pieces.len() == 1 && p.hole_pieces[0] == [4] => Vec::new(),
                    _ => vec!["wanted one region with the circle as its one hole".into()],
                }
            }),
        ));
        let mut d = Drawn::new();
        let pts = [
            (0.0, 0.0),
            (10.0, 0.0),
            (40.0, 0.0),
            (40.0, 30.0),
            (10.0, 30.0),
            (0.0, 30.0),
        ]
        .map(|(x, y)| d.p(x, y));
        for i in 0..6 {
            d.line(pts[i], pts[(i + 1) % 6]);
        }
        d.line(pts[1], pts[4]);
        out.push(d.case(
            "tests.rs::profiles_rectangle_with_hole_and_split#split",
            plain(&[(300.0, 1e-9), (900.0, 1e-9)]),
        ));
    }

    // profile_with_arcs_and_construction_ignored: a slot; the construction line is no piece.
    {
        let mut d = Drawn::new();
        let p = [(0.0, 0.0), (20.0, 0.0), (20.0, 10.0), (0.0, 10.0)].map(|(x, y)| d.p(x, y));
        d.line(p[0], p[1]);
        d.arc((20.0, 5.0), p[1], p[2]);
        d.line(p[2], p[3]);
        d.arc((0.0, 5.0), p[3], p[0]);
        out.push(d.case(
            "tests.rs::profile_with_arcs_and_construction_ignored",
            ProfileWant {
                outer_pieces: Some(4),
                ..plain(&[(200.0 + PI * 25.0, 1e-6)])
            },
        ));
    }

    // profiles_join_unconstrained_nearby_line_arc_endpoints: the arc starts 4e-5 from the
    // bottom line's end.
    {
        let mut d = Drawn::new();
        let bl = d.p(0.0, 0.0);
        let br = d.p(20.0, 0.0);
        let arc_start = d.p(20.00004, 5.0 - (25.0_f64 - 0.00004_f64.powi(2)).sqrt());
        let tr = d.p(20.0, 10.0);
        let tl = d.p(0.0, 10.0);
        d.line(bl, br);
        d.arc((20.0, 5.0), arc_start, tr);
        d.line(tr, tl);
        d.arc((0.0, 5.0), tl, bl);
        out.push(d.case(
            "tests.rs::profiles_join_unconstrained_nearby_line_arc_endpoints",
            want_with(&[(200.0 + PI * 25.0, 1e-6)], |f| closed_within(f, 1e-6)),
        ));
    }

    // profiles_ignore_near_zero_arcs_left_by_a_split_at_a_touching_line (#14512).
    {
        let mut d = Drawn::new();
        let bottom_left = d.p(-0.6213203435596425, -1.5);
        let bottom_right = d.p(0.6213203435596425, -1.5);
        let right = d.p(1.0606601717798214, -1.0606601717798212);
        let corner = d.p(-1.0606821956789731, -1.060638147870911);
        let sliver = d.p(-1.0606633888849604, -1.0606569546649243);
        let sliver_end = d.p(-1.060656954688482, -1.0606633888614028);
        d.line(bottom_left, bottom_right);
        d.line(bottom_right, right);
        d.line(bottom_left, corner);
        d.arc((0.0, 0.0), right, corner);
        d.arc((0.0, 0.0), corner, sliver);
        d.arc((0.0, 0.0), sliver, sliver_end);
        let (r, polygon) = (1.5, 1.8639610306789276);
        out.push(d.case(
            "tests.rs::profiles_ignore_near_zero_arcs_left_by_a_split_at_a_touching_line",
            plain(&[(0.75 * PI * r * r + polygon, 1e-6)]),
        ));
    }

    // a_curve_meeting_a_side_on_a_projected_line_meets_both_at_once (#635): a rectangle's
    // side 3e-10 off a longer projected line, drawn before or after it, either way round,
    // with a circle touching the side or a shallow line crossing it.
    let mut first = true;
    for y0 in [3e-10, -3e-10, 0.0] {
        for reference_first in [true, false] {
            for reversed in [false, true] {
                for shallow in [false, true] {
                    let mut d = Drawn::new();
                    let far = if shallow { 440.0 } else { 40.0 };
                    let x1 = if shallow { 405.0 } else { 25.0 };
                    if reference_first {
                        d.seg((-10.0, 0.0), (far, 0.0));
                    }
                    let (a, b) = if reversed { (x1, 5.0) } else { (5.0, x1) };
                    let c = [(a, y0), (b, y0), (b, 15.0), (a, 15.0)].map(|(x, y)| d.p(x, y));
                    for i in 0..4 {
                        d.line(c[i], c[(i + 1) % 4]);
                    }
                    if shallow {
                        d.seg((0.0, -0.002), (430.0, 0.0023));
                    } else {
                        d.circle((15.0, 5.0), 5.0);
                    }
                    if !reference_first {
                        d.seg((-10.0, 0.0), (far, 0.0));
                    }
                    let areas = if shallow {
                        [(0.210125, 1e-6), (6000.0 - 0.210125, 1e-6)]
                    } else {
                        [(25.0 * PI, 1e-6), (300.0 - 25.0 * PI, 1e-6)]
                    };
                    let key = variant(
                        "a_curve_meeting_a_side_on_a_projected_line_meets_both_at_once",
                        first,
                        format!(
                            "y0={y0},reference_{},reversed={reversed},{}",
                            if reference_first { "first" } else { "last" },
                            if shallow {
                                "shallow_line"
                            } else {
                                "touching_circle"
                            }
                        ),
                    );
                    first = false;
                    out.push(d.case(key, plain(&areas)));
                }
            }
        }
    }

    // curves_solved_onto_each_other_keep_the_regions_on_both_sides: two rectangles side by
    // side, the second's shared side a round-off off the first's; the shared side is the
    // first rectangle's (pieces 0-3, then 4-7 with 7 the shared side).
    let mut first = true;
    for (x0, x1) in [
        (1e-12, -1e-12),
        (-2e-12, -1e-12),
        (2.2e-12, 1.6e-12),
        (0.0, 0.0),
    ] {
        let mut d = Drawn::new();
        let a = [(0.0, 0.0), (20.0, 0.0), (20.0, 15.0), (0.0, 15.0)].map(|(x, y)| d.p(x, y));
        for i in 0..4 {
            d.line(a[i], a[(i + 1) % 4]);
        }
        let b = [
            (20.0 + x0, 0.0),
            (40.0, 0.0),
            (40.0, 15.0),
            (20.0 + x1, 15.0),
        ]
        .map(|(x, y)| d.p(x, y));
        for i in 0..4 {
            d.line(b[i], b[(i + 1) % 4]);
        }
        let key = variant(
            "curves_solved_onto_each_other_keep_the_regions_on_both_sides",
            first,
            format!("rectangles_{x0}_{x1}"),
        );
        first = false;
        out.push(d.case(
            key,
            want_with(&[(300.0, 1e-6), (300.0, 1e-6)], |f| {
                let got: Vec<&Vec<usize>> = f.iter().map(|p| &p.outer_pieces).collect();
                // scx names every copy of a shared edge (the pin the first drawn): the pin's
                // pieces plus the twin, 7.
                if got == [&vec![0, 1, 2, 3, 7], &vec![1, 4, 5, 6, 7]] {
                    Vec::new()
                } else {
                    vec![format!(
                        "outlines {got:?}, wanted [0, 1, 2, 3] and [1, 4, 5, 6] with the twin 7"
                    )]
                }
            }),
        ));
    }
    // ...and a quarter disc whose arc lies a round-off off a projected circle of radius 10.
    for (dx, dr) in [(1e-12, 2e-12), (-1e-12, -1e-12), (0.0, 0.0)] {
        for circle_first in [true, false] {
            let mut d = Drawn::new();
            let early = circle_first.then(|| d.circle((0.0, 0.0), 10.0));
            let c = d.p(dx, -dx);
            let (p0, p1) = (d.p(10.0 + dr, 0.0), d.p(0.0, 10.0 + dr));
            let arc = d.arc((dx, -dx), p0, p1);
            let (l0, l1) = (d.line(c, p0), d.line(p1, c));
            let circle = early.unwrap_or_else(|| d.circle((0.0, 0.0), 10.0));
            // The pin names the first drawn of the arc and the circle; scx names both.
            let mut named = vec![circle, arc, l0, l1];
            named.sort_unstable();
            let key = leak(format!(
                "tests.rs::curves_solved_onto_each_other_keep_the_regions_on_both_sides#quarter_{dx}_{dr}_circle_{}",
                if circle_first { "first" } else { "last" }
            ));
            out.push(d.case(
                key,
                want_with(&[(25.0 * PI, 1e-6), (75.0 * PI, 1e-6)], move |f| {
                    match f.iter().find(|p| p.region.area() < 100.0) {
                        Some(q) if q.outer_pieces == named => Vec::new(),
                        Some(q) => vec![format!(
                            "quarter bounded by {:?}, wanted {named:?}",
                            q.outer_pieces
                        )],
                        None => vec!["no quarter".into()],
                    }
                }),
            ));
        }
    }

    // curves_lying_on_one_another_do_not_chain_past_the_tolerance: two circles 16e-6 apart and
    // an arc between them; the discs' union once.
    {
        let (dd, r) = (16e-6, 10.0_f64);
        let mut d = Drawn::new();
        d.circle((0.0, 0.0), r);
        d.circle((dd, 0.0), r);
        let c = (dd / 2.0, 0.0);
        let at = |a: f64| (c.0 + r * a.cos(), c.1 + r * a.sin());
        d.arc_at(c, at(PI / 4.0), at(3.0 * PI / 4.0));
        let lens =
            2.0 * r * r * (dd / (2.0 * r)).acos() - dd / 2.0 * (4.0 * r * r - dd * dd).sqrt();
        // Circles 16e-6 apart are two curves to the pin (its on-curve tolerance is 1e-6 mm);
        // at the endpoint join's 1e-4 they would be one.
        out.push(d.case_at(
            "tests.rs::curves_lying_on_one_another_do_not_chain_past_the_tolerance",
            1e-6,
            want_with(&[], move |f| {
                let sum: f64 = f.iter().map(|p| p.region.area()).sum();
                let want = 2.0 * PI * r * r - lens;
                if (sum - want).abs() < 1e-6 {
                    Vec::new()
                } else {
                    vec![format!(
                        "areas sum to {sum}, wanted {want}: {:?}",
                        all_areas(f)
                    )]
                }
            }),
        ));
        // Two dividers of a square, each carried by a short line 8e-6 off it.
        let mut d = Drawn::new();
        d.seg((-20.0, 0.0), (-10.0, 0.0));
        d.seg((0.0, -20.0), (0.0, -10.0));
        let c =
            [(-15.0, -15.0), (15.0, -15.0), (15.0, 15.0), (-15.0, 15.0)].map(|(x, y)| d.p(x, y));
        for i in 0..4 {
            d.line(c[i], c[(i + 1) % 4]);
        }
        d.seg((-15.0, 8e-6), (15.0, 8e-6));
        d.seg((8e-6, -15.0), (8e-6, 15.0));
        out.push(d.case(
            "tests.rs::curves_lying_on_one_another_do_not_chain_past_the_tolerance#dividers",
            want_with(&[], |f| {
                let sum: f64 = f.iter().map(|p| p.region.area()).sum();
                if f.len() == 4 && (sum - 900.0).abs() < 1e-6 {
                    Vec::new()
                } else {
                    vec![format!(
                        "{} regions summing to {sum}, wanted 4 summing to 900",
                        f.len()
                    )]
                }
            }),
        ));
    }

    // profiles_line_passing_next_to_a_junction_splits_the_loop (#755).
    {
        let mut d = Drawn::new();
        let (r0, r1) = (d.p(0.0, -1.0), d.p(0.0, 1.0));
        d.arc((0.0, 0.0), r0, r1);
        let (l0, l1) = (d.p(-5.0, 1.0), d.p(-5.0, -1.0));
        d.arc((-5.0, 0.0), l0, l1);
        d.line(r1, l0);
        d.line(l1, r0);
        let dd = 2e-5;
        let top = (2.0 * (FRAC_PI_2 + dd).cos(), 2.0 * (FRAC_PI_2 + dd).sin());
        let (o, t, b) = (d.p(0.0, 0.0), d.p(top.0, top.1), d.p(0.0, -2.0));
        d.line(o, t);
        let o2 = d.p(0.0, 0.0);
        d.line(o2, b);
        d.arc((0.0, 0.0), b, t);
        out.push(d.case(
            "tests.rs::profiles_line_passing_next_to_a_junction_splits_the_loop",
            plain(&[
                (FRAC_PI_2, 1e-3),
                (FRAC_PI_2 * 3.0, 1e-3),
                (10.0 + FRAC_PI_2, 1e-3),
            ]),
        ));
    }

    // a_circle_drawn_twice_is_one_hole (#10521): circles 0 (r 1.6), 1 (its twin), 2 (3.25),
    // 3 (4). The pin lists the twins' disc twice, once named by each; scx lists it once,
    // named by both (as it names every copy of a shared edge): a different list on purpose,
    // the regions the same.
    let mut first = true;
    for twin in [1.6, 1.6 + 8.9e-11, 1.6 - 8.9e-11] {
        let mut d = Drawn::new();
        for r in [1.6, twin, 3.25, 4.0] {
            d.circle((0.0, 0.0), r);
        }
        let disc = |r: f64| PI * r * r;
        let key = variant(
            "a_circle_drawn_twice_is_one_hole",
            first,
            format!("twin_radius_{twin}"),
        );
        first = false;
        out.push(d.case(
            key,
            want_with(&[], move |f| {
                let mut why = Vec::new();
                let discs = f
                    .iter()
                    .filter(|p| (p.region.area() - disc(1.6)).abs() < 1e-6)
                    .count();
                if discs != 1 {
                    why.push(format!("{discs} discs of the twins, wanted one"));
                }
                for (c, area) in [(0, disc(1.6)), (3, disc(4.0) - disc(3.25))] {
                    if !f.iter().any(|p| {
                        p.outer_pieces.contains(&c) && (p.region.area() - area).abs() < 1e-6
                    }) {
                        why.push(format!("no region of {area} bounded by circle {c}"));
                    }
                }
                match f.iter().find(|p| p.outer_pieces == [2]) {
                    Some(ring)
                        if ring.region.holes().len() == 1
                            && (ring.region.area() - (disc(3.25) - disc(1.6))).abs() < 1e-6 => {}
                    _ => why.push("the ring is not the 3.25 disc less one 1.6 hole".into()),
                }
                why
            }),
        ));
    }

    // a_cap_whose_arcs_leave_a_ring_along_its_sides_closes_a_profile.
    let mut first = true;
    for lift in [1e-6, -1e-6] {
        let mut d = Drawn::new();
        let (bl, left, left_top) = (d.p(0.0, -100.0), d.p(0.0, 0.0), d.p(6.0, 6.0));
        let (right_top, right, br) = (d.p(94.0, 6.0), d.p(100.0, 0.0), d.p(100.0, -100.0));
        d.line(bl, left);
        d.arc((6.0, 0.0), left_top, left);
        d.line(left_top, right_top);
        d.arc((94.0, 0.0), right, right_top);
        d.line(right, br);
        d.line(br, bl);
        let (cap_left, cap_right) = (d.p(15.0, 15.0), d.p(85.0, 15.0));
        let cap = d.arc((15.0, lift), cap_left, left);
        d.line(cap_right, cap_left);
        let short = d.p(85.0 + 2e-5, (225.0 - 4e-10_f64).sqrt());
        d.arc((85.0, 0.0), right, short);
        let want = 70.0 * 15.0 + PI * 225.0 / 2.0 - (88.0 * 6.0 + PI * 36.0 / 2.0);
        let key = variant(
            "a_cap_whose_arcs_leave_a_ring_along_its_sides_closes_a_profile",
            first,
            format!("lift_{lift}"),
        );
        first = false;
        out.push(d.case(
            key,
            want_with(&[], move |f| {
                let mut why = closed_within(f, 1e-6);
                match f.iter().find(|p| p.outer_pieces.contains(&cap)) {
                    Some(b) if (b.region.area() - want).abs() < 1e-3 => {}
                    Some(b) => why.push(format!("band {} vs {want}", b.region.area())),
                    None => why.push(format!("no profile through the cap: {:?}", all_areas(f))),
                }
                why
            }),
        ));
    }

    // tangent_corner_arcs_keep_their_shared_corner.
    {
        let g = 1e-10;
        let mut d = Drawn::new();
        let (big_top, small_top) = (d.p(15.0, 15.0), d.p(6.0, 6.0 + g));
        let (right_low, right_high) = (d.p(30.0, 6.0 + g), d.p(30.0, 15.0));
        let o = d.p(0.0, 0.0);
        d.arc((15.0, 0.0), big_top, o);
        let og = d.p(-g, 0.0);
        d.arc((6.0, 0.0), small_top, og);
        d.line(small_top, right_low);
        d.line(right_low, right_high);
        d.line(right_high, big_top);
        out.push(d.case(
            "tests.rs::tangent_corner_arcs_keep_their_shared_corner",
            want_with(&[], |f| {
                let Some(band) = f.iter().find(|p| p.outer_pieces.len() == 5) else {
                    return vec![format!("no profile between the arcs: {:?}", all_areas(f))];
                };
                let mut why = closed_within(std::slice::from_ref(band), 1e-9);
                let corner = band
                    .region
                    .outer()
                    .segments()
                    .iter()
                    .map(Segment::start)
                    .min_by(|a, b| a.x.total_cmp(&b.x));
                match corner {
                    Some(c) if c.x.abs() < 1e-9 && c.y.abs() < 1e-9 => {}
                    c => why.push(format!("corner at {c:?}")),
                }
                why
            }),
        ));
    }

    // two_caps_leaving_one_line_along_its_direction_each_close_a_profile.
    let mut first = true;
    for tilt in [0.0, 1e-7, 5e-6] {
        let mut d = Drawn::new();
        let (bl, left, left_top) = (d.p(0.0, -50.0), d.p(0.0, 0.0), d.p(6.0, 6.0));
        let (right_top, right, br) = (d.p(94.0, 6.0), d.p(100.0, 0.0), d.p(100.0, -50.0));
        d.line(bl, left);
        d.arc((6.0, 0.0), left_top, left);
        let ring_top = d.line(left_top, right_top);
        d.arc((94.0, 0.0), right, right_top);
        d.line(right, br);
        d.line(br, bl);
        let (top_left, top_right) = (d.p(15.0, 15.0), d.p(85.0 + 1.8e-4, 15.0));
        d.line(top_right, top_left);
        let wide_right = d.p(85.0 + 1.7e-4, 14.999999999036667);
        d.arc((85.0, 0.0), right, wide_right);
        let narrow_right = d.p(85.0, 15.0);
        d.arc((85.0, 6.0), right_top, narrow_right);
        let dd = tilt * 15.0;
        let wide_start = d.p(15.0, 15.0);
        d.arc((15.0 + dd, -dd), wide_start, left);
        let (narrow_start, narrow_end) = (d.p(15.0 - 2e-5, 15.0), d.p(6.0 - 2e-5, 6.0));
        let narrow = d.arc((15.0 - 2e-5, 6.0), narrow_start, narrow_end);
        let want = 70.0 * 9.0 + PI * 81.0 / 2.0;
        let key = variant(
            "two_caps_leaving_one_line_along_its_direction_each_close_a_profile",
            first,
            format!("tilt_{tilt}"),
        );
        first = false;
        out.push(d.case(
            key,
            want_with(&[], move |f| {
                let mut why = closed_within(f, 1e-6);
                if f.len() != 4 {
                    why.push(format!(
                        "{} profiles, wanted 4: {:?}",
                        f.len(),
                        all_areas(f)
                    ));
                }
                match f.iter().find(|p| {
                    p.outer_pieces.contains(&ring_top) && p.outer_pieces.contains(&narrow)
                }) {
                    Some(u) if (u.region.area() - want).abs() < 1e-3 => {}
                    Some(u) => why.push(format!("under the cap {} vs {want}", u.region.area())),
                    None => why.push(format!(
                        "no profile under the narrow cap: {:?}",
                        all_areas(f)
                    )),
                }
                why
            }),
        ));
    }

    // circle_touching_two_caps_corner_closes_the_regions_there.
    let mut first = true;
    for (e, tilt, above) in [
        (0.0, 0.0, 127.23450247038662),
        (8e-5, 0.0, 127.2336805209291),
        (8e-5, 5.5e-6, 127.2336805209291),
    ] {
        let mut d = Drawn::new();
        let (bl, left, left_top) = (d.p(0.0, -50.0), d.p(0.0, 0.0), d.p(6.0, 6.0));
        let (right_top, right, br) = (d.p(94.0, 6.0), d.p(100.0, 0.0), d.p(100.0, -50.0));
        d.line(bl, left);
        let corner = d.arc((6.0, 0.0), left_top, left);
        let ring_top = d.line(left_top, right_top);
        d.arc((94.0, 0.0), right, right_top);
        d.line(right, br);
        d.line(br, bl);
        let (top_left, top_right) = (d.p(15.0, 15.0), d.p(85.0, 15.0));
        d.line(top_right, top_left);
        let dd = tilt * 15.0;
        let cap = d.arc((15.0 + dd, -dd), top_left, left);
        d.arc((85.0, 0.0), right, top_right);
        let circle = d.circle((15.0, 6.0 + e), 9.0 - e);
        let key = variant(
            "circle_touching_two_caps_corner_closes_the_regions_there",
            first,
            format!("e_{e}_tilt_{tilt}"),
        );
        first = false;
        out.push(d.case(
            key,
            want_with(&[], move |f| {
                let mut why = closed_within(f, 1e-6);
                let has = |p: &scx_planar::Profile, c: &[usize]| {
                    c.iter().all(|i| p.outer_pieces.contains(i))
                };
                if !f.iter().any(|p| has(p, &[cap, corner, circle])) {
                    why.push(format!("no region left of the circle: {:?}", all_areas(f)));
                }
                let halves: Vec<f64> = f
                    .iter()
                    .filter(|p| {
                        p.outer_pieces.iter().all(|&c| c == ring_top || c == circle)
                            && has(p, &[ring_top, circle])
                    })
                    .map(|p| p.region.area())
                    .collect();
                if halves.len() != 2 || !halves.iter().any(|a| (a - above).abs() < 1e-3) {
                    why.push(format!("circle halves {halves:?}, wanted two, one {above}"));
                }
                if f.len() != 5 {
                    why.push(format!(
                        "{} profiles, wanted 5: {:?}",
                        f.len(),
                        all_areas(f)
                    ));
                }
                why
            }),
        ));
    }

    // circle_just_inside_hexagon_corners_keeps_the_regions (#20661) and
    // circle_crossing_hexagon_sides_near_the_corners_finds_every_region (#20992).
    let hexagon = |d: &mut Drawn, big: f64, half: f64| {
        let c = [
            (big, 0.0),
            (half, 1.0),
            (-half, 1.0),
            (-big, 0.0),
            (-half, -1.0),
            (half, -1.0),
        ]
        .map(|(x, y)| d.p(x, y));
        for i in 0..6 {
            d.line(c[i], c[(i + 1) % 6]);
        }
    };
    let mut first = true;
    for gap in [0.0, 2e-4, 5e-4, 1e-3] {
        let (big, half) = (1.1547005, 0.57735027);
        let mut d = Drawn::new();
        hexagon(&mut d, big, half);
        d.circle((0.0, 0.0), big - gap);
        let key = variant(
            "circle_just_inside_hexagon_corners_keeps_the_regions",
            first,
            format!("gap_{gap}"),
        );
        first = false;
        let slivers = if gap == 0.0 { 0 } else { 6 };
        out.push(d.case(
            key,
            want_with(&[], move |f| {
                let mut why = Vec::new();
                if areas_at(f, (0.0, 0.0)).is_empty() {
                    why.push("no profile at the centre".into());
                }
                let got = f.iter().filter(|p| p.region.area() < 1e-3).count();
                if got != slivers {
                    why.push(format!(
                        "{got} slivers, wanted {slivers}: {:?}",
                        all_areas(f)
                    ));
                }
                why
            }),
        ));
    }
    let mut first = true;
    for radius in [1.1, 1.1545, 1.15469] {
        let mut d = Drawn::new();
        hexagon(&mut d, 1.154_700_538_379_251_5, 0.577_350_269_189_625_8);
        d.circle((0.0, 0.0), radius);
        let key = variant(
            "circle_crossing_hexagon_sides_near_the_corners_finds_every_region",
            first,
            format!("radius_{radius}"),
        );
        first = false;
        out.push(d.case(
            key,
            want_with(&[], move |f| {
                let mut why = Vec::new();
                // At 1.15469 the circle misses each corner by 1.05e-5 and crosses its two sides
                // about 1.2e-5 from it: the six corner slivers the pin finds are narrower than
                // the case's 1e-4 zone, so at that resolution they are the corners and the
                // regions are the hexagon and the six caps (PF2394 ruling, 12-09).
                let wanted = if radius > 1.1546 { 7 } else { 13 };
                if f.len() != wanted {
                    why.push(format!("{} profiles, wanted {wanted}", f.len()));
                }
                let biggest = f.iter().map(|p| p.region.area()).fold(0.0, f64::max);
                match areas_at(f, (0.0, 0.0)).as_slice() {
                    [c] if (c - biggest).abs() < 1e-12 => {}
                    got => why.push(format!("centre regions {got:?}, largest {biggest}")),
                }
                why
            }),
        ));
    }
}
