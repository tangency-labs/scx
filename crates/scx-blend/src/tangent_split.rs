// Written for solidcorex. Apache-2.0.
//! An asked edge whose faces meet tangentially at points inside it is cut there before the
//! blend (row PF1255, beyond the pin; coord notes, mitre elbow fillet, approach A).
//!
//! Along an edge between faces 0 and 1 the signed crease `s(t) = (n0 x n1) . C'(t)` (the
//! faces' normals at the edge's point, its derivative) is positive on one side of the
//! edge's convexity and negative on the other. Where it changes sign the faces are tangent
//! and the round must change side: no rolling ball crosses that point, and each run of a
//! constant radius has no width there (the notes' proof). So the edge is cut at each such
//! point, inside the one ask, and the round is two runs that vanish there (research 80
//! `BL52d`'s vanishing end; the pieces meet at a vertex where they run straight on through
//! each other, which [`crate::law_split`]'s cone test reads in the faces' parameter planes).
//!
//! Decided up front from the geometry, before any trace: this is not a retry. Read where
//! both faces' normals are affine in the point (a plane, a cylinder, a sphere: `n(p) =
//! M p + q`, unnormalised; a positive scale changes no sign), where `s` and `s'` have closed
//! forms in the edge curve's jet. Any other face leaves the edge as it was, for the trace to
//! decide as before.
//!
//! The zeros are proved by interval arithmetic over pieces of the edge's interval: a piece
//! whose enclosure of `s` holds no 0 has no zero; one whose enclosure of `s'` holds no 0 has
//! at most one, and exactly one, simple, where `s` takes strictly opposite signs at its
//! ends (each read on a point interval). Every other piece is halved, down to a piece whose
//! chord is no longer than the resolution's zone; a piece that gets there undecided (a
//! double tangency, or faces tangent along a run) leaves the whole edge as it was. A zero
//! within the zone of an end of the edge is that end's (its vertex's tangency, which the
//! trace reads), not a cut.
//!
//! Asks of one constant radius and a circular section only; edges of a closed chain or
//! seams anywhere are cut alike. Asks with no edge read here cost one scan of the asks and
//! a match on each asked edge's faces' surface kinds.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, SplitError};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::error::{PlanError, TraceError};
use crate::insert::spend;
use crate::pole_fault::unfinished;
use crate::{BlendAsk, InsertError, Size};

/// The body with each read edge cut at its interior tangent points, and the asks on it.
pub(crate) struct Split {
    /// The cut body.
    pub body: Brep,
    /// What the cut changed.
    pub changes: Changes,
    /// The asks on the cut body: each cut edge's pieces in its place.
    pub asks: Vec<BlendAsk>,
    /// Each new piece of a cut edge to the asked edge it is part of.
    pub back: BTreeMap<EdgeId, EdgeId>,
}

/// [`Split`] of `body` for `asks`; `None` where no asked edge has an interior tangent point.
///
/// # Errors
///
/// [`InsertError::Full`] and [`InsertError::Finish`] for the draft, and a
/// [`TraceError::NoEdge`] for a parameter the draft does not take as inside its edge.
pub(crate) fn split(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Split>, InsertError> {
    let zone = body.resolution().approx().mm();
    let mut budget = cx.budget();
    let mut cuts: Vec<(usize, EdgeId, Vec<f64>)> = Vec::new();
    for (i, ask) in asks.iter().enumerate() {
        if !matches!(
            (&ask.size, &ask.section),
            (Size::Radius(_), Section::Circle)
        ) {
            continue;
        }
        for &e in &ask.edges {
            let at = interior_zeros(body, e, zone, &mut budget, cx.stop)?;
            if !at.is_empty() {
                cuts.push((i, e, at));
            }
        }
    }
    if cuts.is_empty() {
        return Ok(None);
    }
    let mut draft = body.clone().into_draft();
    let mut out = asks.to_vec();
    let mut back = BTreeMap::new();
    for (i, e, mut at) in cuts {
        // cut from the top of the parameter down: `e` keeps the bottom each time
        at.sort_by(|a, b| b.total_cmp(a));
        let mut pieces = Vec::with_capacity(at.len());
        for t in at {
            let (_, new) = draft.split_edge(e, t).map_err(|c| match c {
                SplitError::Full(_) => InsertError::Full,
                _ => InsertError::Plan(PlanError::Trace {
                    ask: i,
                    cause: TraceError::NoEdge { edge: e },
                }),
            })?;
            back.insert(new, e);
            pieces.push(new);
        }
        if let Some(ask) = out.get_mut(i) {
            ask.edges.extend(pieces);
        }
    }
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(unfinished(cx.doc.resolution()))?;
    Ok(Some(Split {
        body,
        changes,
        asks: out,
        back,
    }))
}

/// A face's natural normal, unnormalised, affine in the point: `n(p) = M p + q`, `M` by
/// rows.
#[derive(Debug, Clone, Copy)]
struct Affine {
    m: [[f64; 3]; 3],
    q: [f64; 3],
}

impl Affine {
    /// The normal of a plane, a cylinder or a sphere, up to a positive scale and a sign
    /// constant over the surface; `None` for any other surface.
    fn of(s: &Surface) -> Option<Self> {
        match s {
            Surface::Plane(p) => Some(Self {
                m: [[0.0; 3]; 3],
                q: vec(p.frame().z().as_vec()),
            }),
            Surface::Cylinder(c) => {
                // the radial part of p - o: (I - z z^T)(p - o)
                let [zx, zy, zz] = vec(c.frame().z().as_vec());
                let m = [
                    [1.0 - zx * zx, -zx * zy, -zx * zz],
                    [-zy * zx, 1.0 - zy * zy, -zy * zz],
                    [-zz * zx, -zz * zy, 1.0 - zz * zz],
                ];
                let o = point(c.frame().origin());
                Some(Self {
                    m,
                    q: m.map(|row| -dot(row, o)),
                })
            }
            Surface::Sphere(s) => {
                let [ox, oy, oz] = point(s.frame().origin());
                Some(Self {
                    m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                    q: [-ox, -oy, -oz],
                })
            }
            _ => None,
        }
    }

    /// Whether the normal is constant (a plane).
    fn is_constant(&self) -> bool {
        self.m == [[0.0; 3]; 3]
    }

    /// `M p + q`.
    fn at<T: Num>(&self, p: [T; 3]) -> [T; 3] {
        let [a, b, c] = self.m;
        let [qa, qb, qc] = self.q;
        [
            dot_t(a, p) + T::from(qa),
            dot_t(b, p) + T::from(qb),
            dot_t(c, p) + T::from(qc),
        ]
    }

    /// `M d`.
    fn along<T: Num>(&self, d: [T; 3]) -> [T; 3] {
        let [a, b, c] = self.m;
        [dot_t(a, d), dot_t(b, d), dot_t(c, d)]
    }
}

/// The numbers the crease is read in: `f64` and [`Ivl`] (each operation rounding outward).
trait Num:
    Copy
    + From<f64>
    + core::ops::Add<Output = Self>
    + core::ops::Sub<Output = Self>
    + core::ops::Mul<Output = Self>
{
}

impl Num for f64 {}
impl Num for Ivl {}

fn vec(v: scx_num::vector3d::Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

fn point(p: scx_num::vector3d::Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    let ([ax, ay, az], [bx, by, bz]) = (a, b);
    ax * bx + ay * by + az * bz
}

fn dot_t<T: Num>(a: [f64; 3], b: [T; 3]) -> T {
    let ([ax, ay, az], [bx, by, bz]) = (a, b);
    T::from(ax) * bx + T::from(ay) * by + T::from(az) * bz
}

fn dot3<T: Num>(a: [T; 3], b: [T; 3]) -> T {
    let ([ax, ay, az], [bx, by, bz]) = (a, b);
    ax * bx + ay * by + az * bz
}

fn cross<T: Num>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    let ([ax, ay, az], [bx, by, bz]) = (a, b);
    [ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx]
}

fn add<T: Num>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    let ([ax, ay, az], [bx, by, bz]) = (a, b);
    [ax + bx, ay + by, az + bz]
}

/// The crease `s = (n0 x n1) . C'` and its derivative
/// `s' = ((M0 C') x n1 + n0 x (M1 C')) . C' + (n0 x n1) . C''`, from the curve's jet.
fn crease<T: Num>(n: [&Affine; 2], jet: &CurveJet<2, T>) -> (T, T) {
    let c = [jet.point.x, jet.point.y, jet.point.z];
    let [d1, d2] = jet.d.map(|d| [d.x, d.y, d.z]);
    let [a, b] = n;
    let (n0, n1) = (a.at(c), b.at(c));
    let x = cross(n0, n1);
    let turn = add(cross(a.along(d1), n1), cross(n0, b.along(d1)));
    (dot3(x, d1), dot3(turn, d1) + dot3(x, d2))
}

/// The sign of `s` at `t`, read on a point interval: `None` where its enclosure holds 0.
fn sign_at(curve: &Curve, n: [&Affine; 2], t: f64) -> Option<bool> {
    let jet = curve.jet_over::<Ivl, 2>(Ivl::from(t), Approach::Above);
    let (s, _) = crease(n, &jet);
    if s.lo > 0.0 {
        Some(true)
    } else if s.hi < 0.0 {
        Some(false)
    } else {
        None
    }
}

/// Whether an interval holds 0.
fn holds_zero(x: Ivl) -> bool {
    !(x.lo > 0.0 || x.hi < 0.0)
}

/// The parameters inside edge `e` where its faces' crease changes sign, each proved a simple
/// zero (module docs), sorted; empty where there is none, or where the edge is not read
/// here or a piece stays undecided down to `zone`. Each piece read and each halving of a
/// zero's bracket charges one unit of `budget` and polls `stop` (PF1442).
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
fn interior_zeros(
    body: &Brep,
    e: EdgeId,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, InsertError> {
    let none = Ok(Vec::new());
    let Some(edge) = body.edge(e) else {
        return none;
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return none;
    };
    let fins: Vec<_> = edge.fins().collect();
    let [f0, f1] = match fins.as_slice() {
        [a, b] if a.face != b.face => [a.face, b.face],
        _ => return none,
    };
    let normal = |f| body.face(f).and_then(|x| Affine::of(x.surface()));
    let (Some(a), Some(b)) = (normal(f0), normal(f1)) else {
        return none;
    };
    // two planes meet along a line, where the crease is constant
    if a.is_constant() && b.is_constant() {
        return none;
    }
    let n = [&a, &b];
    let (lo, hi) = (interval.min(), interval.max());
    let ends = [curve.point(lo), curve.point(hi)];
    let near_end = |t: f64| {
        let q = curve.point(t);
        ends.iter().any(|&x| (q - x).length() <= zone)
    };
    let mut zeros = Vec::new();
    let mut stack = vec![(lo, hi)];
    while let Some((t0, t1)) = stack.pop() {
        spend(budget, stop)?;
        let jet = curve.enclose_derivs_over::<2>(Ivl::new(t0, t1));
        let (s, ds) = crease(n, &jet);
        if !holds_zero(s) {
            continue;
        }
        if !holds_zero(ds) {
            // monotone: one simple zero where the ends' signs are strictly opposite
            match (sign_at(curve, n, t0), sign_at(curve, n, t1)) {
                (Some(x), Some(y)) if x != y => {
                    let t = bracketed(curve, n, t0, t1, x, budget, stop)?;
                    if !near_end(t) {
                        zeros.push(t);
                    }
                    continue;
                }
                (Some(x), Some(y)) if x == y => continue,
                // a zero within rounding of a piece's end: that end, where it is inside
                // the edge and not within the zone of its ends
                (None, _) if !near_end(t0) => {
                    zeros.push(t0);
                    continue;
                }
                (_, None) if !near_end(t1) => {
                    zeros.push(t1);
                    continue;
                }
                (None, _) | (_, None) => continue,
                _ => {}
            }
        }
        // undecided: halve, down to a piece whose chord is within the zone
        let speed = {
            let [x, y, z] = jet.d.first().map_or([Ivl::whole(); 3], |d| [d.x, d.y, d.z]);
            (x * x + y * y + z * z).sqrt().mag()
        };
        let reach = speed * (t1 - t0);
        if reach.is_nan() || reach <= zone {
            return none;
        }
        let mid = 0.5 * (t0 + t1);
        stack.push((mid, t1));
        stack.push((t0, mid));
    }
    zeros.sort_by(f64::total_cmp);
    zeros.dedup();
    Ok(zeros)
}

/// The zero of `s` in `[t0, t1]`, where `s` is monotone with the sign `at_t0` at `t0` and
/// the other at `t1`: halved on its floating-point sign until the bracket is two
/// neighbouring numbers, a unit of `budget` a halving.
fn bracketed(
    curve: &Curve,
    n: [&Affine; 2],
    mut t0: f64,
    mut t1: f64,
    at_t0: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, InsertError> {
    loop {
        let mid = 0.5 * (t0 + t1);
        if !(mid > t0 && mid < t1) {
            return Ok(mid);
        }
        spend(budget, stop)?;
        let (s, _) = crease(n, &curve.jet::<2>(mid, Approach::Above));
        if s == 0.0 {
            return Ok(mid);
        }
        if (s > 0.0) == at_t0 {
            t0 = mid;
        } else {
            t1 = mid;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A hole's rim, the plane z = 0 on a cylinder about z: the crease is constant.
    #[test]
    fn a_cylinder_cut_square_by_a_plane_has_no_tangent_point() {
        // the plane z = 0 and the cylinder of radius 2 about z: n0 = (0, 0, 1), n1 radial
        let plane = Affine {
            m: [[0.0; 3]; 3],
            q: [0.0, 0.0, 1.0],
        };
        let cyl = Affine {
            m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 0.0]],
            q: [0.0; 3],
        };
        for t in [0.0, 1.0, 2.5, 4.0, 6.0] {
            let (st, ct) = scx_num::fmath::sin_cos(t);
            let jet = CurveJet {
                point: scx_num::vector3d::Point3::new(2.0 * ct, 2.0 * st, 0.0),
                d: [
                    scx_num::vector3d::Vec3::new(-2.0 * st, 2.0 * ct, 0.0),
                    scx_num::vector3d::Vec3::new(-2.0 * ct, -2.0 * st, 0.0),
                ],
            };
            let (s, ds) = crease([&plane, &cyl], &jet);
            // (z x 2 r) . 2 r' = 4 (z x r) . r' = 4
            assert!((s - 4.0).abs() < 1e-12, "{t}: {s}");
            assert!(ds.abs() < 1e-12, "{t}: {ds}");
        }
    }

    /// A zero's bracket is halved a unit of budget at a time (PF1442): the plane `z = 0` and
    /// a cylinder about x along the line `y = t - 1`, where the crease `-y` changes sign at
    /// `t = 1`; a budget below the halvings ends it `Exhausted`, a set stop `Stopped`.
    #[test]
    fn a_zeros_bracket_charges_and_stops() {
        use scx_num::vector3d::{Point3, Vec3};
        let plane = Affine {
            m: [[0.0; 3]; 3],
            q: [0.0, 0.0, 1.0],
        };
        let cyl = Affine {
            m: [[0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            q: [0.0; 3],
        };
        let line =
            scx_curve::Line::new(Point3::new(0.0, -1.0, 1.0), Vec3::new(1.0, 1.0, 0.0)).unwrap();
        let curve = Curve::Line(line);
        let n = [&plane, &cyl];
        let (t0, t1) = (0.0, 3.0);
        let (Some(x), Some(y)) = (sign_at(&curve, n, t0), sign_at(&curve, n, t1)) else {
            panic!("signs at the ends")
        };
        assert_ne!(x, y);
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        let t = bracketed(&curve, n, t0, t1, x, &mut all, &stop).unwrap();
        assert!(curve.point(t).y.abs() < 1e-12, "{t}");
        assert!(all.used() >= 50, "{}", all.used());
        let mut short = Budget::new(10);
        let got = bracketed(&curve, n, t0, t1, x, &mut short, &stop);
        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
        stop.set();
        let got = bracketed(&curve, n, t0, t1, x, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    }
}
