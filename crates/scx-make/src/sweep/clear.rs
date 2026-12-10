// Written for solidcorex. Apache-2.0.
//! Whether a profile carried rigidly along a path keeps clear of itself where the path comes
//! back near itself (PF2805): the guard of the oblique plain sweep, along lines and arcs
//! (`along`, PF1046) and along a free-form path (`scx_paths::sweep_point_path`, PF2693).
//!
//! The fold rules (`along`'s `crosses_one_way`, `scx_paths`' bend rule read through the
//! lean) prove each wall crosses its carried plane one way: locally the sections stack and do
//! not fold. They say nothing of a path that leaves and comes back: an oblique profile
//! sticks out along the path by up to `r sin(theta)` past its section, so its start cap can
//! run into the tube coming back (cs-review-1's back-loop, Full's `FacesCross`). The pin
//! skins such a path unchecked.
//!
//! **The sections.** The profile moves rigidly: the rotation-minimising frame `M(s)` carries
//! its point `q` to `p(s) + M(s) (q - p0)`, `p0` the path's start. So every section lies in
//! the ball of radius `R` (the profile's farthest point from `p0`) about `p(s)`, in the
//! carried plane of unit normal `n(s) = M(s) n0`, and `n . t = a` stays the start's
//! (`a = |n0 . t0|`, the lean's inverse) since both turn together.
//!
//! **Pairs of stretches.** The path is cut into stretches (lines, arcs of at most a quarter
//! turn, free-form spans between the skin's stations), held in a tree; pairs of parts of it
//! are proved apart by the first of these that holds, else split (the larger part first) and
//! tried again:
//!
//! - **One exact piece.** Two parts of one line or arc piece: a line translates a planar
//!   section it crosses one way, and an arc of under a whole turn turns it about an axis whose
//!   circles each cross the section's plane once only where every section point crosses it
//!   the same way (which the fold rule proved): no two sections of one piece meet.
//! - **Local** (the fold rule's reach). Fix a point `X` and let `h(s) = n(s) . (X - c(s))`,
//!   `c(s)` the carried plane's origin: `X` lies on section `s` only where `h(s) = 0`.
//!   Differentiating, `h' = kappa (B x n) . (X - p(s)) - n . t`, so `|h'| >= a - kappa |X -
//!   p(s)|`. Over a stretch of the path (the whole of it from the first part's start to the
//!   second's end) within a box of diameter `D` and curvature at most `kappa`, a point of a
//!   section there is within `R + D` of every point of it, so `h` is strictly monotone and has
//!   one zero while `kappa (R + D) < a`: sections there do not meet. This covers the part of the path the fold rule already holds together.
//! - **Apart** (the balls). Sections in the balls of radius `R` about points of two boxes more
//!   than `2 R` (and the zone) apart do not meet.
//! - **Planes apart.** A section of the second part misses the plane of every section of the
//!   first, so the two cannot meet: writing `X2 = p2 + M2 (q - p0)`,
//!   `n1 . (X2 - c1) = n1 . (p2 - p1) + (M2^T n1) . w + o (n1 . n2 - 1)`, `w` the profile
//!   point's offset in its plane from the foot of `p0` (at most `R`) and `o` the start's
//!   distance from the plane: past `R sin(psi) + |o| (1 - cos psi)` in one sign, `psi` the
//!   angle between the normals, the section lies on one side. The normals over a stretch are
//!   its start's within the stretch's turn (a line's none, an arc's its angle, a free-form
//!   span's its curvature bound times its length, or its stations' frames), which bounds
//!   `n1` and `psi`. Either way round.
//!
//! A pair still undecided when both parts are smaller than the reach over [`LEAST`], or
//! after [`MOST_PAIRS`] pairs, is refused: [`Refusal::MeetsItself`], at the two parts'
//! fractions of the path. No sample decides; along lines and arcs every bound is exact up to
//! rounding (the boxes widened by it). Along a free-form path the normals between stations
//! are the skin's own frames bounded as above, as the skin between stations is Sampled
//! (`Owed::PathSkin`) already.
//!
//! Cost: the parts are pruned by box first, so a path that never comes back within `2 R` of
//! itself settles in a few pairs per tree level.

use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::error::Refusal;
use crate::frames::Rotation;

/// The most pairs of parts tried before the guard refuses.
pub const MOST_PAIRS: usize = 1 << 15;

/// Parts finer than the reach over this are not cut again: a pair of them not proved apart
/// is refused.
pub const LEAST: f64 = 1024.0;

/// The most control points a free-form stretch holds (degree 9, `scx_paths`'
/// `MAX_BEZIER_DEGREE`).
pub const MOST_CTRL: usize = 10;

/// A homogeneous control point `[x w, y w, z w, w]`.
type H = [f64; 4];

/// The course of one stretch of the path.
// perf: held inline (copied on every cut), not boxed per span
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, Copy, PartialEq)]
enum Course {
    /// A straight line.
    Line { a: Point3, b: Point3 },
    /// An arc of at most a quarter turn: `from` turned `angle` about `axis` through `centre`
    /// (the foot of `from` on the axis).
    Arc {
        centre: Point3,
        axis: UnitVec3,
        from: Point3,
        angle: f64,
    },
    /// A rational Bezier span (positive weights), `n + 1` homogeneous points.
    Span { n: usize, h: [H; MOST_CTRL] },
}

/// One stretch of the path, with what the guard reads of the sections along it.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Stretch {
    course: Course,
    /// The fractions of the path at its ends (for the refusal only).
    at: [f64; 2],
    /// The carried plane's unit normal at its start.
    normal: Vec3,
    /// The most the normal turns from `normal` over the stretch (radians).
    turn: f64,
    /// The most curvature over it (1/mm).
    kappa: f64,
    /// The path piece it lies on, where that piece is a line or an arc of under a whole turn
    /// (module docs, "One exact piece").
    exact: Option<usize>,
}

/// The sections a profile sweeps, for [`Stretches::clear_of_itself`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sections {
    /// The profile's farthest point from the path's start (mm).
    pub reach: f64,
    /// The path's start's distance from the profile's plane (mm).
    pub off: f64,
    /// `|n0 . t0|`: the profile's plane's unit normal against the start's unit tangent.
    pub lean: f64,
}

/// The path cut into stretches for the guard (module docs), in path order.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Stretches {
    list: Vec<Stretch>,
}

impl Stretches {
    /// No stretches yet.
    #[must_use]
    pub const fn new() -> Self {
        Self { list: Vec::new() }
    }

    /// A line from `a` to `b`, the carried plane's unit normal `normal` along it (within
    /// `slack` radians), between the fractions `at` of the path, on path piece `piece`.
    pub fn line(
        &mut self,
        (a, b): (Point3, Point3),
        normal: Vec3,
        slack: f64,
        at: [f64; 2],
        piece: usize,
    ) {
        self.list.push(Stretch {
            course: Course::Line { a, b },
            at,
            normal,
            turn: slack,
            kappa: 0.0,
            exact: Some(piece),
        });
    }

    /// An arc: `from` turned `angle` (signed) about the unit `axis` through `centre`, the
    /// normal `normal` at its start (within `slack` radians), cut into quarter turns whose
    /// normals turn with it. `whole` arcs of a whole turn or more are held only by the other
    /// rules.
    pub fn arc(
        &mut self,
        (centre, axis, from, angle): (Point3, UnitVec3, Point3, f64),
        normal: Vec3,
        slack: f64,
        at: [f64; 2],
        piece: usize,
    ) {
        let k = axis.as_vec();
        let foot = centre + k * k.dot(from - centre);
        let radius = (from - foot).length();
        let kappa = if radius > 0.0 {
            1.0 / radius
        } else {
            f64::INFINITY
        };
        let parts = (angle.abs() / core::f64::consts::FRAC_PI_2).ceil().max(1.0);
        let exact = (angle.abs() < core::f64::consts::TAU).then_some(piece);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let count = parts as usize;
        let step = angle / parts;
        for i in 0..count {
            #[allow(clippy::cast_precision_loss)]
            let turned = Rotation::about(axis, step * i as f64);
            #[allow(clippy::cast_precision_loss)]
            let f = |j: usize| at[0] + (at[1] - at[0]) * (j as f64 / parts);
            self.list.push(Stretch {
                course: Course::Arc {
                    centre: foot,
                    axis,
                    from: foot + turned.apply(from - foot),
                    angle: step,
                },
                at: [f(i), f(i + 1)],
                normal: turned.apply(normal),
                turn: step.abs() + slack,
                kappa,
                exact,
            });
        }
    }

    /// A rational Bezier span by its homogeneous control points (2 to [`MOST_CTRL`], positive
    /// weights), the normal `normal` at its start within `turn` radians over it, its curvature
    /// at most `kappa`. `None` (nothing pushed) for a span out of that range.
    pub fn span(
        &mut self,
        ctrl: &[H],
        normal: Vec3,
        turn: f64,
        kappa: f64,
        at: [f64; 2],
    ) -> Option<()> {
        if !(2..=MOST_CTRL).contains(&ctrl.len())
            || ctrl.iter().any(|&[.., w]| w.is_nan() || w <= 0.0)
        {
            return None;
        }
        let mut h = [[0.0; 4]; MOST_CTRL];
        h.get_mut(..ctrl.len())?.copy_from_slice(ctrl);
        self.list.push(Stretch {
            course: Course::Span {
                n: ctrl.len() - 1,
                h,
            },
            at,
            normal,
            turn,
            kappa,
            exact: None,
        });
        Some(())
    }

    /// Whether the sections `sections` swept along these stretches keep clear of each other
    /// by more than `zone` (module docs).
    ///
    /// # Errors
    ///
    /// [`Refusal::MeetsItself`] for two parts of the path not proved apart.
    pub fn clear_of_itself(&self, sections: &Sections, zone: f64) -> Result<(), Refusal> {
        if self.list.is_empty() {
            return Ok(());
        }
        let tree = Tree::new(&self.list);
        let guard = Guard {
            tree: &tree,
            leaves: &self.list,
            reach: sections.reach,
            off: sections.off.abs(),
            lean: sections.lean,
            zone,
            least: sections.reach / LEAST,
        };
        guard.settle()
    }
}

/// An axis-aligned box.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Aabb {
    lo: [f64; 3],
    hi: [f64; 3],
}

impl Aabb {
    const EMPTY: Self = Self {
        lo: [f64::INFINITY; 3],
        hi: [f64::NEG_INFINITY; 3],
    };
    const ALL: Self = Self {
        lo: [f64::NEG_INFINITY; 3],
        hi: [f64::INFINITY; 3],
    };

    fn add(&mut self, p: Point3) {
        for (k, v) in [p.x, p.y, p.z].into_iter().enumerate() {
            if let (Some(lo), Some(hi)) = (self.lo.get_mut(k), self.hi.get_mut(k)) {
                *lo = lo.min(v);
                *hi = hi.max(v);
            }
        }
    }

    fn join(&self, o: &Self) -> Self {
        let mut out = *self;
        for k in 0..3 {
            if let (Some(lo), Some(hi), Some(a), Some(b)) = (
                out.lo.get_mut(k),
                out.hi.get_mut(k),
                o.lo.get(k),
                o.hi.get(k),
            ) {
                *lo = lo.min(*a);
                *hi = hi.max(*b);
            }
        }
        out
    }

    /// Widened by `by` each way.
    fn widened(&self, by: f64) -> Self {
        Self {
            lo: self.lo.map(|v| v - by),
            hi: self.hi.map(|v| v + by),
        }
    }

    /// The box's diameter (an upper bound: rounded up).
    fn diameter(&self) -> f64 {
        let s: f64 = (0..3)
            .map(|k| {
                let d =
                    self.hi.get(k).copied().unwrap_or(0.0) - self.lo.get(k).copied().unwrap_or(0.0);
                d * d
            })
            .sum();
        s.sqrt() * (1.0 + gamma(8))
    }

    /// The least distance between the two boxes (a lower bound: rounded down).
    fn gap(&self, o: &Self) -> f64 {
        let s: f64 = (0..3)
            .map(|k| {
                let (a0, a1, b0, b1) = (
                    self.lo.get(k).copied().unwrap_or(0.0),
                    self.hi.get(k).copied().unwrap_or(0.0),
                    o.lo.get(k).copied().unwrap_or(0.0),
                    o.hi.get(k).copied().unwrap_or(0.0),
                );
                let g = (b0 - a1).max(a0 - b1).max(0.0);
                g * g
            })
            .sum();
        s.sqrt() * (1.0 - gamma(8))
    }

    /// The interval of `n . (q - p)` over `p` in `self`, `q` in `o`, and the most `|q - p|`.
    fn across(&self, o: &Self, n: Vec3) -> (f64, f64, f64) {
        let (mut lo, mut hi, mut far) = (0.0, 0.0, 0.0);
        for (k, c) in [n.x, n.y, n.z].into_iter().enumerate() {
            let (a0, a1, b0, b1) = (
                self.lo.get(k).copied().unwrap_or(0.0),
                self.hi.get(k).copied().unwrap_or(0.0),
                o.lo.get(k).copied().unwrap_or(0.0),
                o.hi.get(k).copied().unwrap_or(0.0),
            );
            let (d0, d1) = (b0 - a1, b1 - a0);
            let (x, y) = (c * d0, c * d1);
            lo += x.min(y);
            hi += x.max(y);
            let m = d0.abs().max(d1.abs());
            far += m * m;
        }
        let far = far.sqrt();
        // the sums' rounding: three products and adds of terms at most |n| far
        let err = gamma(8) * (n.length() + 1.0) * far;
        (lo - err, hi + err, far * (1.0 + gamma(8)))
    }
}

impl Stretch {
    /// Points whose convex hull holds the stretch.
    fn hull(&self) -> ([Point3; MOST_CTRL], usize) {
        let mut out = [Point3::ORIGIN; MOST_CTRL];
        let count = match self.course {
            Course::Line { a, b } => {
                out[0] = a;
                out[1] = b;
                2
            }
            Course::Arc {
                centre,
                axis,
                from,
                angle,
            } => {
                // the ends and where their tangents meet (a quarter turn at most)
                let to = centre + Rotation::about(axis, angle).apply(from - centre);
                let mid = from.lerp(to, 0.5);
                let half = 0.5 * angle;
                let c = fmath::cos(half);
                out[0] = from;
                out[1] = centre + (mid - centre) * (1.0 / (c * c));
                out[2] = to;
                3
            }
            Course::Span { n, h } => {
                for (o, q) in out.iter_mut().zip(h.iter().take(n + 1)) {
                    *o = Point3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3]);
                }
                n + 1
            }
        };
        (out, count)
    }

    fn bbox(&self) -> Aabb {
        let (pts, n) = self.hull();
        let mut b = Aabb::EMPTY;
        let mut size = 0.0_f64;
        for &p in pts.iter().take(n) {
            b.add(p);
            size = size.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
        }
        // the hull's own rounding (a turned point, an apex, a quotient)
        b.widened(gamma(32) * size)
    }

    /// The stretch's piece between its own parameters `t0 < t1` (in `[0, 1]`: a line's and
    /// a span's own, an arc's share of its angle), its normal turned to the piece's start
    /// where that is known in closed form (an arc's).
    fn sub(&self, t0: f64, t1: f64) -> Self {
        let share = t1 - t0;
        let (course, normal, turn) = match self.course {
            Course::Line { a, b } => (
                Course::Line {
                    a: a.lerp(b, t0),
                    b: a.lerp(b, t1),
                },
                self.normal,
                self.turn,
            ),
            Course::Arc {
                centre,
                axis,
                from,
                angle,
            } => {
                let turned = Rotation::about(axis, angle * t0);
                (
                    Course::Arc {
                        centre,
                        axis,
                        from: centre + turned.apply(from - centre),
                        angle: angle * share,
                    },
                    turned.apply(self.normal),
                    // the slack past the arc's own angle stays; its angle shrinks
                    (self.turn - angle.abs() * (1.0 - share)).max(0.0),
                )
            }
            Course::Span { n, h } => {
                // the part before `t1`, then its part after `t0 / t1`; a span's piece keeps the
                // whole span's turn bound
                let (head, _) = split(n, &h, t1);
                let (_, tail) = split(n, &head, if t1 > 0.0 { t0 / t1 } else { 0.0 });
                (Course::Span { n, h: tail }, self.normal, self.turn)
            }
        };
        let at = |t: f64| self.at[0] + (self.at[1] - self.at[0]) * t;
        Self {
            course,
            at: [at(t0), at(t1)],
            normal,
            turn,
            ..*self
        }
    }
}

/// The span `h` (degree `n`) split at the parameter `x`: the part before and the part after
/// (homogeneous de Casteljau; positive weights stay positive).
fn split(n: usize, h: &[H; MOST_CTRL], x: f64) -> ([H; MOST_CTRL], [H; MOST_CTRL]) {
    let (mut l, mut r) = ([[0.0; 4]; MOST_CTRL], [[0.0; 4]; MOST_CTRL]);
    let mut w = *h;
    if let (Some(a), Some(b)) = (l.get_mut(0), w.first()) {
        *a = *b;
    }
    if let (Some(a), Some(b)) = (r.get_mut(n), w.get(n)) {
        *a = *b;
    }
    for k in 1..=n {
        for i in 0..=(n - k) {
            if let (Some(&u), Some(&v)) = (w.get(i), w.get(i + 1))
                && let Some(t) = w.get_mut(i)
            {
                *t = [
                    u[0] + (v[0] - u[0]) * x,
                    u[1] + (v[1] - u[1]) * x,
                    u[2] + (v[2] - u[2]) * x,
                    u[3] + (v[3] - u[3]) * x,
                ];
            }
        }
        if let (Some(a), Some(b)) = (l.get_mut(k), w.first()) {
            *a = *b;
        }
        if let (Some(a), Some(b)) = (r.get_mut(n - k), w.get(n - k)) {
            *a = *b;
        }
    }
    (l, r)
}

/// A node of the tree over the stretches: the leaves `lo..hi`, their box, and its halves.
#[derive(Debug, Clone, Copy)]
struct Node {
    lo: usize,
    hi: usize,
    bbox: Aabb,
    kids: Option<(usize, usize)>,
}

/// The stretches' tree, with range tables of the boxes and curvatures for the local rule.
struct Tree {
    nodes: Vec<Node>,
    /// `boxes[j][i]`, `kappas[j][i]`: over leaves `i .. i + 2^j`.
    boxes: Vec<Vec<Aabb>>,
    kappas: Vec<Vec<f64>>,
}

impl Tree {
    fn new(leaves: &[Stretch]) -> Self {
        let base: Vec<Aabb> = leaves.iter().map(Stretch::bbox).collect();
        let mut nodes = Vec::with_capacity(2 * leaves.len());
        build(&base, 0, leaves.len(), &mut nodes);
        let mut boxes = vec![base];
        let mut kappas = vec![leaves.iter().map(|s| s.kappa).collect::<Vec<f64>>()];
        let mut width = 1;
        while 2 * width <= leaves.len() {
            let (Some(pb), Some(pk)) = (boxes.last(), kappas.last()) else {
                break;
            };
            let nb: Vec<Aabb> = (0..=(leaves.len() - 2 * width))
                .map(|i| match (pb.get(i), pb.get(i + width)) {
                    (Some(a), Some(b)) => a.join(b),
                    _ => Aabb::EMPTY,
                })
                .collect();
            let nk: Vec<f64> = (0..=(leaves.len() - 2 * width))
                .map(|i| {
                    pk.get(i)
                        .copied()
                        .unwrap_or(f64::INFINITY)
                        .max(pk.get(i + width).copied().unwrap_or(f64::INFINITY))
                })
                .collect();
            boxes.push(nb);
            kappas.push(nk);
            width *= 2;
        }
        Self {
            nodes,
            boxes,
            kappas,
        }
    }

    /// The box and the most curvature of leaves `lo..hi` (`lo < hi`).
    fn range(&self, lo: usize, hi: usize) -> (Aabb, f64) {
        let len = hi.saturating_sub(lo).max(1);
        let j = usize::BITS - 1 - len.leading_zeros();
        let w = 1_usize << j;
        let at = |i: usize| -> (Aabb, f64) {
            match (
                self.boxes.get(j as usize).and_then(|b| b.get(i)),
                self.kappas.get(j as usize).and_then(|k| k.get(i)),
            ) {
                (Some(b), Some(k)) => (*b, *k),
                _ => (Aabb::ALL, f64::INFINITY),
            }
        };
        let (b0, k0) = at(lo);
        let (b1, k1) = at(hi.saturating_sub(w));
        (b0.join(&b1), k0.max(k1))
    }
}

fn build(base: &[Aabb], lo: usize, hi: usize, nodes: &mut Vec<Node>) -> usize {
    let me = nodes.len();
    nodes.push(Node {
        lo,
        hi,
        bbox: Aabb::EMPTY,
        kids: None,
    });
    let bbox = if hi - lo == 1 {
        base.get(lo).copied().unwrap_or(Aabb::EMPTY)
    } else {
        let mid = lo + (hi - lo) / 2;
        let a = build(base, lo, mid, nodes);
        let b = build(base, mid, hi, nodes);
        if let Some(n) = nodes.get_mut(me) {
            n.kids = Some((a, b));
        }
        match (nodes.get(a), nodes.get(b)) {
            (Some(x), Some(y)) => x.bbox.join(&y.bbox),
            _ => Aabb::EMPTY,
        }
    };
    if let Some(n) = nodes.get_mut(me) {
        n.bbox = bbox;
    }
    me
}

/// A part of the path: a node of the tree, or a piece (its own parameters `t`) of one leaf
/// cut finer.
// perf: held inline on the pair stack, not boxed per cut
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, Copy)]
enum Part {
    Node(usize),
    Cut {
        leaf: usize,
        t: [f64; 2],
        stretch: Stretch,
        bbox: Aabb,
    },
}

/// What the guard reads of a part: its leaves `lo..hi`, its box, its one stretch where it is
/// one, and its parameters in its leaf where it is a cut.
struct Read {
    lo: usize,
    hi: usize,
    bbox: Aabb,
    one: Option<Stretch>,
    t: Option<[f64; 2]>,
}

struct Guard<'a> {
    tree: &'a Tree,
    leaves: &'a [Stretch],
    reach: f64,
    off: f64,
    lean: f64,
    zone: f64,
    least: f64,
}

impl Guard<'_> {
    fn read(&self, p: &Part) -> Read {
        match *p {
            Part::Node(i) => match self.tree.nodes.get(i) {
                Some(n) => Read {
                    lo: n.lo,
                    hi: n.hi,
                    bbox: n.bbox,
                    one: (n.hi - n.lo == 1)
                        .then(|| self.leaves.get(n.lo).copied())
                        .flatten(),
                    t: None,
                },
                None => Read {
                    lo: 0,
                    hi: 0,
                    bbox: Aabb::ALL,
                    one: None,
                    t: None,
                },
            },
            Part::Cut {
                leaf,
                t,
                stretch,
                bbox,
            } => Read {
                lo: leaf,
                hi: leaf + 1,
                bbox,
                one: Some(stretch),
                t: Some(t),
            },
        }
    }

    fn split(&self, p: &Part) -> Option<(Part, Part)> {
        match *p {
            Part::Node(i) => {
                let n = self.tree.nodes.get(i)?;
                match n.kids {
                    Some((a, b)) => Some((Part::Node(a), Part::Node(b))),
                    None => Some(self.cut(n.lo, [0.0, 1.0])),
                }
            }
            Part::Cut { leaf, t, .. } => Some(self.cut(leaf, t)),
        }
    }

    /// Leaf `leaf`'s piece `t` cut in halves.
    fn cut(&self, leaf: usize, [t0, t1]: [f64; 2]) -> (Part, Part) {
        let mid = 0.5 * (t0 + t1);
        let piece = |t: [f64; 2]| {
            let stretch = self.leaves.get(leaf).map(|s| s.sub(t[0], t[1]));
            match stretch {
                Some(stretch) => Part::Cut {
                    leaf,
                    t,
                    stretch,
                    bbox: stretch.bbox(),
                },
                None => Part::Node(usize::MAX),
            }
        };
        (piece([t0, mid]), piece([mid, t1]))
    }

    /// Whether the fold rule's reach holds the path from the start of `p` to the end of `q`
    /// together (module docs, "Local"; `q` after `p`, or `p` itself): the box of that whole
    /// stretch of path and its most curvature.
    fn local(&self, p: &Read, q: &Read) -> bool {
        let (_, kappa) = self.tree.range(p.lo, q.hi);
        if kappa == 0.0 {
            return true;
        }
        let leaf = |i: usize, t0: f64, t1: f64| {
            self.leaves
                .get(i)
                .map_or(Aabb::ALL, |s| s.sub(t0, t1).bbox())
        };
        let bbox = if core::ptr::eq(p, q) {
            p.bbox
        } else if let (Some(tp), Some(tq)) = (p.t, q.t)
            && p.lo == q.lo
        {
            leaf(p.lo, tp[0], tq[1])
        } else {
            let mut b = Aabb::EMPTY;
            let (mut lo, mut hi) = (p.lo, q.hi);
            if let Some(tp) = p.t {
                b = b.join(&leaf(p.lo, tp[0], 1.0));
                lo += 1;
            }
            if let Some(tq) = q.t {
                b = b.join(&leaf(q.lo, 0.0, tq[1]));
                hi -= 1;
            }
            if lo < hi {
                b = b.join(&self.tree.range(lo, hi).0);
            }
            b
        };
        kappa * (self.reach + bbox.diameter()) * (1.0 + gamma(8)) < self.lean
    }

    /// Whether every section over `a` misses the plane of every section over `b`, or the
    /// other way round (module docs, "Planes apart").
    fn planes_apart(&self, (sa, ba): (&Stretch, &Aabb), (sb, bb): (&Stretch, &Aabb)) -> bool {
        let between = fmath::atan2(
            sa.normal.cross(sb.normal).length(),
            sa.normal.dot(sb.normal),
        );
        let psi = (between + sa.turn + sb.turn) * (1.0 + gamma(8)) + gamma(8);
        let sin = if psi >= core::f64::consts::FRAC_PI_2 {
            1.0
        } else {
            fmath::sin(psi)
        };
        let omc = if psi >= core::f64::consts::PI {
            2.0
        } else {
            1.0 - fmath::cos(psi)
        };
        let slack = (self.reach * sin + self.off * omc) * (1.0 + gamma(8)) + self.zone;
        let side = |s: &Stretch, from: &Aabb, to: &Aabb| {
            let (lo, hi, far) = from.across(to, s.normal);
            let wobble =
                far * 2.0 * fmath::sin(0.5 * s.turn.min(core::f64::consts::PI)) * (1.0 + gamma(8));
            lo - wobble > slack || hi + wobble < -slack
        };
        side(sa, ba, bb) || side(sb, bb, ba)
    }

    fn refuse(&self, p: &Read, q: &Read) -> Refusal {
        let at = |r: &Read| {
            r.one.map_or_else(
                || self.leaves.get(r.lo).map_or(0.0, |s| s.at[0]),
                |s| s.at[0],
            )
        };
        Refusal::MeetsItself {
            first: at(p),
            second: at(q),
        }
    }

    fn settle(&self) -> Result<(), Refusal> {
        let root = Part::Node(0);
        let mut stack: Vec<(Part, Part, bool)> = vec![(root, root, true)];
        let mut tried = 0_usize;
        while let Some((p, q, same)) = stack.pop() {
            tried += 1;
            let pr = self.read(&p);
            if same {
                if pr.one.is_some_and(|s| s.exact.is_some()) || self.local(&pr, &pr) {
                    continue;
                }
                if tried > MOST_PAIRS || pr.bbox.diameter() <= self.least {
                    return Err(self.refuse(&pr, &pr));
                }
                let Some((a, b)) = self.split(&p) else {
                    return Err(self.refuse(&pr, &pr));
                };
                stack.push((a, b, false));
                stack.push((b, b, true));
                stack.push((a, a, true));
                continue;
            }
            let qr = self.read(&q);
            // one exact piece, the fold rule's reach, the balls, the planes
            if let (Some(a), Some(b)) = (pr.one, qr.one)
                && a.exact.is_some()
                && a.exact == b.exact
            {
                continue;
            }
            if pr.bbox.gap(&qr.bbox) > 2.0 * self.reach * (1.0 + gamma(8)) + self.zone {
                continue;
            }
            if let (Some(a), Some(b)) = (pr.one.as_ref(), qr.one.as_ref())
                && self.planes_apart((a, &pr.bbox), (b, &qr.bbox))
            {
                continue;
            }
            if self.local(&pr, &qr) {
                continue;
            }
            let (dp, dq) = (pr.bbox.diameter(), qr.bbox.diameter());
            if tried > MOST_PAIRS || (dp <= self.least && dq <= self.least) {
                return Err(self.refuse(&pr, &qr));
            }
            // the larger part first
            let (Some((a, b)), larger) = (
                if dp >= dq {
                    self.split(&p)
                } else {
                    self.split(&q)
                },
                dp >= dq,
            ) else {
                return Err(self.refuse(&pr, &qr));
            };
            if larger {
                stack.push((b, q, false));
                stack.push((a, q, false));
            } else {
                stack.push((p, b, false));
                stack.push((p, a, false));
            }
        }
        Ok(())
    }
}
