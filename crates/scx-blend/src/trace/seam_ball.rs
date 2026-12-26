// Written for solidcorex. Apache-2.0.

//! A run that starts on the centre curve at a seam ball (row `PF2076`, route (a), ruled
//! 12-08).
//!
//! Where a round is nearly as tight as the face it lies on (fuzz body b27's edge 28: a ball
//! of 2.99 inside a 3 mm round, against a sphere), the supports' offsets meet in a centre
//! curve of a few hundredths of a millimetre, and the edge's own normal plane at an end of
//! the link need not hold any ball at all. The pin traces the offsets' intersection inside
//! the supports' domains, so its run starts where the centre curve leaves the support face
//! across its smooth seam: the seam ball, the ball on the seam curve that also touches the
//! face beyond (tangent to the support there). That is the run's end here too, decided up
//! front:
//!
//! 1. [`plane_misses`]: the end's normal plane is proved to hold no centre at all: no point
//!    of it lies on both offsets ([`Offset`], closed forms for planes, spheres and cylinders),
//!    by rounded intervals over boxes of the plane inside a box holding both offsets' meeting
//!    (a sphere's, or for two cylinders on axes not parallel the box their tubes share, row
//!    PF5143: SolidCraft's `issue_851` ball of 1.95 to 1.99 inside an r 2 round, against the
//!    knife part's arc wall). Where no such box is known (two cylinders on parallel axes, a
//!    plane with a cylinder), a support is of another kind, or the boxes do not decide within
//!    [`MOST_BOXES`], nothing is proved and the route is unchanged.
//! 2. [`seam_ball`]: the centre on the seam curve `q(s)` (the support face's smooth edge at
//!    the end vertex), `c(s) = q(s) + o m(q(s))`, on the other support's offset: a regular
//!    root of one unknown, proved by Krawczyk's test. The ball also touches the face beyond
//!    (tangent there), so as a root of the three offsets it is singular and is not proved
//!    that way.
//!
//! Nothing here is retried: an end with no proof keeps the edge's plane.

use scx_algo::krawczyk::{inverse3, krawczyk, newton};
use scx_brep::{Brep, EdgeId, FaceId, UseGeom, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::blend::Support;
use scx_surface::{Definition, Generator, Surface, SurfaceError};

use super::ABOVE;
use crate::TraceError;
use crate::chain::curve_of;
use crate::leave::iso::iso_of;
use crate::link_edge::LinkEdge;

/// The most plane boxes [`plane_misses`] judges before it gives up undecided: a bound on the
/// work of a decision, not a tolerance (an undecided plane keeps the edge's route).
pub(super) const MOST_BOXES: usize = 4096;

/// A support's offset by the ball's offset, in closed form: the surface the ball's centre
/// lies on.
#[derive(Clone, Copy, Debug)]
pub(super) enum Offset {
    /// The points `x` with `(x - at) . n = 0`, `n` unit.
    Plane { at: Point3, n: Vec3 },
    /// The sphere about `at` of radius `r`; `out` is `+1` where the support's normal points
    /// away from `at`.
    Sphere {
        at: Point3,
        r: f64,
        base: f64,
        out: f64,
    },
    /// The cylinder about the axis through `at` along unit `u`, radius `r`; `base` and `out`
    /// as for a sphere.
    Cylinder {
        at: Point3,
        u: Vec3,
        r: f64,
        base: f64,
        out: f64,
    },
}

type V3 = [Ivl; 3];

/// A coordinate of [`plane_misses`]'s plane: the normal's part, the point's and the bounds.
type Axis = (f64, f64, [f64; 2]);

/// A box's point from its two free coordinates and the solved one ([`plane_misses`]).
type Order = fn(Ivl, Ivl, Ivl) -> V3;

fn iv(p: [f64; 3]) -> V3 {
    p.map(Ivl::from)
}

fn sub(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a0 - b0, a1 - b1, a2 - b2]
}

fn add(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a0 + b0, a1 + b1, a2 + b2]
}

fn scale(a: V3, k: Ivl) -> V3 {
    a.map(|x| x * k)
}

fn dot(a: V3, b: V3) -> Ivl {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    a0 * b0 + a1 * b1 + a2 * b2
}

/// The cross product `a x b`.
fn cross(a: V3, b: V3) -> V3 {
    let [a0, a1, a2] = a;
    let [b0, b1, b2] = b;
    [a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0]
}

/// `a` less its part along unit `u`.
fn across(a: V3, u: V3) -> V3 {
    sub(a, scale(u, dot(a, u)))
}

impl Offset {
    /// The offset of support `s` by `o`, where its surface is a plane, a sphere or a
    /// cylinder whose offset keeps a radius; `None` otherwise.
    pub(super) fn of(s: &Support, o: f64) -> Option<Self> {
        let side = s.side().sign();
        let surface = s.surface();
        let uv = Point2::ORIGIN;
        let n = surface.normal(uv, ABOVE)?.as_vec();
        let p = surface.point(uv);
        let form = match surface {
            Surface::Plane(_) => Self::Plane {
                at: p + n * (side * o),
                n,
            },
            Surface::Sphere(sp) => {
                let at = sp.frame().origin();
                let base = sp.radius().mm();
                let out = n.dot(p - at).signum();
                let r = base + side * o * out;
                (r > 0.0).then_some(Self::Sphere { at, r, base, out })?
            }
            Surface::Cylinder(c) => {
                let (at, u) = (c.frame().origin(), c.frame().z().as_vec());
                let base = c.radius().mm();
                let out = n.dot(p - at).signum();
                let r = base + side * o * out;
                (r > 0.0).then_some(Self::Cylinder {
                    at,
                    u,
                    r,
                    base,
                    out,
                })?
            }
            _ => return None,
        };
        Some(form)
    }

    /// An implicit form of the offset over the box `x`: zero exactly on it (squared
    /// distances for a sphere and a cylinder).
    fn implicit(self, x: V3) -> Ivl {
        match self {
            Self::Plane { at, n } => dot(sub(x, iv(at.to_array())), iv(n.to_array())),
            Self::Sphere { at, r, .. } => {
                let d = sub(x, iv(at.to_array()));
                dot(d, d) - Ivl::from(r) * Ivl::from(r)
            }
            Self::Cylinder { at, u, r, .. } => {
                let d = across(sub(x, iv(at.to_array())), iv(u.to_array()));
                dot(d, d) - Ivl::from(r) * Ivl::from(r)
            }
        }
    }

    /// The implicit form's derivative at `x` along `w`, over boxes.
    fn implicit_along(self, x: V3, w: V3) -> Ivl {
        match self {
            Self::Plane { n, .. } => dot(w, iv(n.to_array())),
            Self::Sphere { at, .. } => Ivl::from(2.0) * dot(sub(x, iv(at.to_array())), w),
            Self::Cylinder { at, u, .. } => {
                let u = iv(u.to_array());
                Ivl::from(2.0) * dot(across(sub(x, iv(at.to_array())), u), across(w, u))
            }
        }
    }

    /// The ball's centre from its foot `q` on the support (`q` on its surface), moved by the
    /// offset along the support's normal there, and that move's derivative along `w`: for a
    /// plane, the plane's normal; for a sphere and a cylinder, `q`'s direction from the
    /// centre or the axis over the support's radius.
    fn centre_from(self, o: f64, side: f64, q: V3, w: V3) -> (V3, V3) {
        let k = Ivl::from(side * o);
        match self {
            Self::Plane { n, .. } => (add(q, scale(iv(n.to_array()), k)), w),
            Self::Sphere { at, base, out, .. } => {
                let m = Ivl::from(out) / Ivl::from(base);
                let d = sub(q, iv(at.to_array()));
                (add(q, scale(d, k * m)), add(w, scale(w, k * m)))
            }
            Self::Cylinder {
                at, u, base, out, ..
            } => {
                let u = iv(u.to_array());
                let m = Ivl::from(out) / Ivl::from(base);
                let d = across(sub(q, iv(at.to_array())), u);
                (add(q, scale(d, k * m)), add(w, scale(across(w, u), k * m)))
            }
        }
    }

    /// The bounded box the offset lies in, where it is bounded (a sphere's).
    fn bounds(self) -> Option<[[f64; 2]; 3]> {
        match self {
            Self::Sphere { at, r, .. } => Some(at.to_array().map(|c| [c - r, c + r])),
            _ => None,
        }
    }

    /// A box holding every point on both `offsets`: the sphere's ([`Offset::bounds`]), or
    /// for two cylinders whose axes are not parallel (row PF5143: a ball nearly as wide as a
    /// round, against a wall square to it) the one [`cylinder_pair_box`] proves. `None` for
    /// any other pair, whose meeting is not bounded here, and for two cylinders where
    /// `cylinders` is false (see [`ends`]).
    fn pair_bounds(offsets: [Self; 2], cylinders: bool) -> Option<[[f64; 2]; 3]> {
        let [a, b] = offsets;
        if let Some(bx) = a.bounds().or_else(|| b.bounds()) {
            return Some(bx);
        }
        if !cylinders {
            return None;
        }
        let (
            Self::Cylinder {
                at: a1,
                u: u1,
                r: r1,
                ..
            },
            Self::Cylinder {
                at: a2,
                u: u2,
                r: r2,
                ..
            },
        ) = (a, b)
        else {
            return None;
        };
        let one = cylinder_pair_box((a1, u1, r1), (a2, u2, r2))?;
        let two = cylinder_pair_box((a2, u2, r2), (a1, u1, r1))?;
        // both hold every common point, so their overlap does too (an empty overlap is left
        // undecided, as no box to judge)
        let mut bx = one;
        for (slot, [l2, h2]) in bx.iter_mut().zip(two) {
            let [l1, h1] = *slot;
            *slot = [l1.max(l2), h1.min(h2)];
        }
        bx.iter().all(|[l, h]| l <= h).then_some(bx)
    }

    /// The offset's unit normal at the point `x` on it (its implicit form's gradient).
    fn normal_at(self, x: Point3) -> Option<Vec3> {
        let g = match self {
            Self::Plane { n, .. } => n,
            Self::Sphere { at, .. } => x - at,
            Self::Cylinder { at, u, .. } => {
                let d = x - at;
                d - u * d.dot(u)
            }
        };
        g.normalized().map(UnitVec3::as_vec)
    }
}

/// A box holding every point within `r1` of the line through `a1` along `u1` and within
/// `r2` of the line through `a2` along `u2`, the lines not parallel (row PF5143). A point
/// within `r1` of the first line's point `f = a1 + s u1` and within `r2` of the second line
/// has `f` within `r1 + r2` of the second line (a distance to a line moves no faster than
/// its point). The first line's points lie `d0^2 + (s - s*)^2 |n|^2 / |u2|^2` from the second
/// squared, `n = u1 x u2` and `s* = ((a2 - a1) x u2) . n / |n|^2` the parameter of the
/// lines' nearest approach: so `|s - s*| <= (r1 + r2) |u2| / |n|`, and each coordinate is
/// `f`'s within `r1`. All of it in outward-rounded intervals (row PF5344: the form
/// `(b e - d) / sin^2` in floats lost the transverse term to cancellation far from the
/// origin, and the box excluded a real centre), so the box holds every such point of the
/// two lines as given. `None` where the axes are parallel to within `1e-9` (no useful bound;
/// a box that long is not judged within [`MOST_BOXES`]) or the bound is not finite.
fn cylinder_pair_box(
    (a1, u1, r1): (Point3, Vec3, f64),
    (a2, u2, r2): (Point3, Vec3, f64),
) -> Option<[[f64; 2]; 3]> {
    if !(u1.cross(u2).length() > 1e-9) {
        return None;
    }
    let (a1, u1, a2, u2) = (
        iv(a1.to_array()),
        iv(u1.to_array()),
        iv(a2.to_array()),
        iv(u2.to_array()),
    );
    let n = cross(u1, u2);
    let nn = dot(n, n);
    if !(nn.lo > 0.0) {
        return None;
    }
    let near = dot(cross(sub(a2, a1), u2), n) / nn;
    let half = (Ivl::from(r1) + Ivl::from(r2)) * dot(u2, u2).sqrt() / nn.sqrt();
    let s = near + Ivl::new(-half.hi, half.hi);
    let foot = add(a1, scale(u1, s));
    let bx = foot.map(|c| {
        let x = c + Ivl::new(-r1, r1);
        [x.lo, x.hi]
    });
    bx.iter().flatten().all(|x| x.is_finite()).then_some(bx)
}

/// Step 1 (module docs): whether the plane through `at` normal to `d` is proved to hold no
/// point on both `offsets`. `false` where it is not proved (it may meet them, or the boxes
/// did not decide), which keeps the edge's route. Two cylinders are judged only where
/// `cylinders` ([`Offset::pair_bounds`]).
pub(super) fn plane_misses(
    offsets: [Offset; 2],
    at: Point3,
    d: Vec3,
    cylinders: bool,
    budget: &mut Budget,
) -> Result<bool, TraceError> {
    let [a, b] = offsets;
    let Some(bounds) = Offset::pair_bounds(offsets, cylinders) else {
        return Ok(false);
    };
    // the plane over its two coordinates other than the normal's largest: the third from
    // them exactly (in intervals), so each box is the plane's own over its two ranges
    let ([d0, d1, d2], [p0, p1, p2]) = (d.to_array(), at.to_array());
    let [b0, b1, b2] = bounds;
    // (the free coordinates' normal parts, points and bounds; then the solved one's), and
    // the box's point in the frame's order
    let (free, solved, order): ([Axis; 2], Axis, Order) =
        if d0.abs() >= d1.abs() && d0.abs() >= d2.abs() {
            ([(d1, p1, b1), (d2, p2, b2)], (d0, p0, b0), |u, v, w| {
                [w, u, v]
            })
        } else if d1.abs() >= d2.abs() {
            ([(d0, p0, b0), (d2, p2, b2)], (d1, p1, b1), |u, v, w| {
                [u, w, v]
            })
        } else {
            ([(d0, p0, b0), (d1, p1, b1)], (d2, p2, b2), |u, v, w| {
                [u, v, w]
            })
        };
    let [(du, pu, bu), (dv, pv, bv)] = free;
    let (dw, pw, bw) = solved;
    if !(dw.abs() > 0.0) {
        return Ok(false);
    }
    let outside = |x: Ivl, [lo, hi]: [f64; 2]| x.hi < lo || x.lo > hi;
    let mut boxes = vec![[bu, bv]];
    let mut judged = 0;
    while let Some(bx) = boxes.pop() {
        judged += 1;
        if judged > MOST_BOXES {
            return Ok(false);
        }
        budget.charge(1)?;
        let [[u0, u1], [v0, v1]] = bx;
        let (u, v) = (Ivl::new(u0, u1), Ivl::new(v0, v1));
        let s = Ivl::from(du) * (u - Ivl::from(pu)) + Ivl::from(dv) * (v - Ivl::from(pv));
        let w = Ivl::from(pw) - s / Ivl::from(dw);
        // a box off either offset, or off the bounded one's box, holds no centre
        let x = order(u, v, w);
        if outside(w, bw) || a.implicit(x).mig() > 0.0 || b.implicit(x).mig() > 0.0 {
            continue;
        }
        let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
        if !(u0 < um && um < u1 && v0 < vm && vm < v1) {
            return Ok(false);
        }
        if u1 - u0 >= v1 - v0 {
            boxes.push([[u0, um], [v0, v1]]);
            boxes.push([[um, u1], [v0, v1]]);
        } else {
            boxes.push([[u0, u1], [v0, vm]]);
            boxes.push([[u0, u1], [vm, v1]]);
        }
    }
    Ok(true)
}

/// A seam ball (step 2, module docs): its centre and the centre curve's unit tangent there.
#[derive(Clone, Copy, Debug)]
pub(super) struct SeamBall {
    pub(super) centre: Point3,
    pub(super) tangent: Vec3,
    /// The proved root on the seam's own parameter, the seam's point there, and a bound on
    /// that point's distance from the seam's point at the exact root.
    pub(super) at: f64,
    pub(super) foot: Point3,
    pub(super) bound: f64,
}

/// Where a run that ends at a seam ball (row `PF2076`) crosses its support's smooth seam:
/// the rail whose face the seam bounds reaches the seam at the ball, tangent to the face
/// across, which the ball rolls on onto (the pin's trace leaves its support's domain there).
/// Proved by the Krawczyk test of [`seam_ball`] or [`proved_ball`], so it is the plan's
/// smooth crossing of that rail at that end ([`crate::Leave`]) without a crossing read.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct SeamCross {
    /// The rail that reaches the seam.
    pub(crate) rail: usize,
    /// The seam: a smooth edge at the end's vertex.
    pub(crate) seam: EdgeId,
    /// The face across the seam.
    pub(crate) onto: FaceId,
    /// The rail's foot on the seam, its parameter on the seam's curve, and a certified bound
    /// on the foot's distance from the exact crossing.
    pub(crate) foot: Point3,
    pub(crate) at: f64,
    pub(crate) bound: f64,
    /// The end's vertex.
    pub(crate) vertex: VertexId,
}

/// Step 2 (module docs): the seam ball at the end vertex `v` of edge `e`, whose supports
/// lie on `faces` with offsets `o`: the centre on a smooth edge at `v` of support `k`'s face
/// (other than `e`), moved off it by that support's offset, that lies on the other's offset,
/// proved by Krawczyk's test on the seam's own parameter and on that edge. `None` where no
/// such edge or root is found. The tangent is unoriented.
#[allow(clippy::too_many_arguments)]
pub(super) fn seam_ball(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    supports: &[Support; 2],
    faces: [FaceId; 2],
    o: [f64; 2],
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(SeamBall, SeamCross)>, TraceError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let forms = [0, 1].map(|k| {
        let (s, ok) = (supports.get(k)?, o.get(k)?);
        Offset::of(s, *ok)
    });
    for x in vertex.edges() {
        let xid = x.id();
        if xid == e {
            continue;
        }
        let fins: Vec<FaceId> = x.fins().map(|f| f.face).collect();
        let Some(k) = (0..2).find(|&k| faces.get(k).is_some_and(|f| fins.contains(f))) else {
            continue;
        };
        // the seam leaves support k's face for a face that is not the other support's
        if fins.iter().any(|f| Some(f) == faces.get(1 - k)) || fins.len() != 2 {
            continue;
        }
        match crate::sides(body, xid, scale, budget, stop) {
            Err(TraceError::Smooth { .. }) => {}
            Err(err @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(err),
            _ => continue,
        }
        let (Some(Some(own)), Some(Some(other)), Some(s), Some(&ok)) =
            (forms.get(k), forms.get(1 - k), supports.get(k), o.get(k))
        else {
            continue;
        };
        let (curve, [t0, t1]) = curve_of(body, xid)?;
        let at_v = if x.start().id() == v { t0 } else { t1 };
        let Some(&onto) = fins.iter().find(|f| Some(*f) != faces.get(k)) else {
            continue;
        };
        if let Some(ball) = root_on(curve, [t0, t1], at_v, *own, *other, ok, s.side().sign())? {
            let cross = SeamCross {
                rail: k,
                seam: xid,
                onto,
                foot: ball.foot,
                at: ball.at,
                bound: ball.bound,
                vertex: v,
            };
            return Ok(Some((ball, cross)));
        }
    }
    Ok(None)
}

/// The proved root `s` in `[t0, t1]` of `g(s) = F(c(s))`, `F` the other support's implicit
/// offset and `c(s)` the centre from the seam's point (module docs), by Newton from `start`
/// and Krawczyk's test about it.
fn root_on(
    curve: &Curve,
    [t0, t1]: [f64; 2],
    start: f64,
    own: Offset,
    other: Offset,
    o: f64,
    side: f64,
) -> Result<Option<SeamBall>, TraceError> {
    let at = |t: Ivl| {
        let j = curve.jet_over::<Ivl, 1>(t, scx_nurbs::Approach::Above);
        let q = [j.point.x, j.point.y, j.point.z];
        let [dq] = j.d;
        own.centre_from(o, side, q, [dq.x, dq.y, dq.z])
    };
    let g = |t: Ivl| {
        let (c, dc) = at(t);
        (other.implicit(c), other.implicit_along(c, dc))
    };
    let Ok(Some([s])) = newton::<TraceError, _, 1>([start], |[s]| {
        let (f, df) = g(Ivl::from(s));
        Ok(Some(([f.mid()], [[df.mid()]])))
    }) else {
        return Ok(None);
    };
    let (_, df) = g(Ivl::from(s));
    let slope = df.mid();
    if !(slope.is_finite() && slope != 0.0) {
        return Ok(None);
    }
    let proved = krawczyk::<TraceError, _, _, 1>(
        [s],
        [[1.0 / slope]],
        |[t]| Ok(Some([g(t).0])),
        |[t]| Ok(Some([[g(t).1]])),
    )?;
    let Some([root]) = proved else {
        return Ok(None);
    };
    if !(t0 <= root.lo && root.hi <= t1) {
        return Ok(None);
    }
    let (c, _) = at(Ivl::from(root.mid()));
    let centre = Point3::new(c[0].mid(), c[1].mid(), c[2].mid());
    let (Some(m_own), Some(m_other)) = (own.normal_at(centre), other.normal_at(centre)) else {
        return Ok(None);
    };
    let Some(tangent) = m_own.cross(m_other).normalized() else {
        return Ok(None);
    };
    let at = root.mid();
    let foot = curve.point(at);
    // the seam's points over the proved root hold the exact crossing: the box's diagonal
    // from the foot bounds its distance
    let over = curve
        .jet_over::<Ivl, 0>(root, scx_nurbs::Approach::Above)
        .point;
    let bound = [(over.x, foot.x), (over.y, foot.y), (over.z, foot.z)]
        .into_iter()
        .map(|(b, p)| {
            let d = (Ivl::from(b.hi) - Ivl::from(p))
                .mag()
                .max((Ivl::from(p) - Ivl::from(b.lo)).mag());
            Ivl::from(d) * Ivl::from(d)
        })
        .fold(Ivl::from(0.0), |a, b| a + b)
        .sqrt()
        .hi;
    Ok(Some(SeamBall {
        centre,
        tangent: tangent.as_vec(),
        at,
        foot,
        bound,
    }))
}

/// A support's foot of a point: its uv, the point there and the unit normal toward the ball.
type Foot = (Point2, Point3, Vec3);

/// A seam-ball end: the centre, the spine's tangent there, and the rail's crossing.
pub(super) type SeamBallEnd = (Point3, Vec3, SeamCross);

/// The seam balls (module docs) that end the link `e` over `[ta, tb]` of `curve`, its
/// supports on `faces` at offsets `o`: at each end whose normal plane is proved to hold no
/// centre ([`plane_misses`]) and whose seam ball is proved ([`seam_ball`]), that ball and the
/// centre curve's tangent there, forward along the link (toward the other end's seam ball,
/// or the edge's point there), with the rail's crossing of the seam there ([`SeamCross`]);
/// `None` at every other end, which keeps the edge's plane.
///
/// Two cylinders' meeting is bounded (row PF5143) only for a `sampled` trace that the caller
/// samples (`Proofs::Sample`, row PF5355): the certified march from such a seam ball runs on
/// over the round's still tail (the ball barely moving along the wall), and its net there,
/// bisected to the floor, has spans whose wall rail moves under the curve check's pole zone
/// (`InnerPoles` on `issue_851`'s knife at 1.99 and on `still_ball`'s hollow front at 1.99). A
/// certified trace, and a Prove run sampled for its own reason (a seam unrolled), keeps the
/// edge's plane there, as before PF5143.
#[allow(clippy::too_many_arguments)]
pub(super) fn ends(
    body: &Brep,
    e: &LinkEdge<'_>,
    curve: &Curve,
    [ta, tb]: [f64; 2],
    supports: &[Support; 2],
    faces: [FaceId; 2],
    o: [f64; 2],
    joined: [bool; 2],
    scale: f64,
    sampled: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Option<SeamBallEnd>; 2], TraceError> {
    let [Some(a), Some(b)] = [0, 1].map(|k| Offset::of(supports.get(k)?, *o.get(k)?)) else {
        return net_ends(
            body,
            e,
            curve,
            [ta, tb],
            supports,
            faces,
            o,
            joined,
            scale,
            budget,
            stop,
        );
    };
    let vertices = e.ends(body)?;
    let jets = [
        curve.jet::<1>(ta, scx_nurbs::Approach::Above),
        curve.jet::<1>(tb, scx_nurbs::Approach::Below),
    ];
    let mut balls = [None, None];
    for (((jet, v), slot), end) in jets.iter().zip(vertices).zip(&mut balls).zip([0, 1]) {
        let [d] = jet.d;
        if plane_misses([a, b], jet.point, d, sampled, budget)? {
            *slot = seam_ball(
                body,
                e.at_end(end),
                v,
                supports,
                faces,
                o,
                scale,
                budget,
                stop,
            )?;
        }
    }
    let [s, t] = balls;
    let [ps, pt] = jets.each_ref().map(|j| j.point);
    let from = s.map_or(ps, |(b, _)| b.centre);
    let to = t.map_or(pt, |(b, _)| b.centre);
    let forward = |(b, cross): (SeamBall, SeamCross)| {
        let k = if b.tangent.dot(to - from) < 0.0 {
            -1.0
        } else {
            1.0
        };
        (b.centre, b.tangent * k, cross)
    };
    Ok([s.map(forward), t.map(forward)])
}

/// [`ends`] where a support is a net nearly as tight as the ball (row `PF7913`: a ball of
/// 1.9 inside an earlier round of 2 along a curved side, against the plate's end wall), at the
/// joined ends of the link. The centres run round a tube of their difference about the net's
/// focal curve, which leans to the edge, from the ball on one of the net's long seams to the
/// ball on the other.
///
/// An end's plane is passed over where both those balls stand off it to one side by more than
/// they are apart: a quarter turn of the tube stays that near either. Two balls no further
/// apart than an intersection's tolerance give the centres no direction, and the edge's planes
/// stay. A route choice, no claim: the run is certified by its own march on either spine.
#[allow(clippy::too_many_arguments)]
fn net_ends(
    body: &Brep,
    e: &LinkEdge<'_>,
    curve: &Curve,
    [ta, tb]: [f64; 2],
    supports: &[Support; 2],
    faces: [FaceId; 2],
    o: [f64; 2],
    joined: [bool; 2],
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Option<SeamBallEnd>; 2], TraceError> {
    // each end's vertex and the link's own edge there
    let [from, to] = e.ends(body)?;
    let ends = [(from, e.at_end(0)), (to, e.at_end(1))];
    // the net whose long seams both hold a ball
    let mut found = None;
    for (k, s) in supports.iter().enumerate() {
        if found.is_some() || joined == [false; 2] || !matches!(s.surface(), Surface::Nurbs(_)) {
            continue;
        }
        let mut balls = [None, None];
        for ((v, e), slot) in ends.into_iter().zip(&mut balls) {
            *slot = net_seam_ball(body, e, v, supports, faces, o, k, scale, budget, stop)?;
        }
        if let [Some(a), Some(b)] = balls {
            found = Some([a, b]);
        }
    }
    let Some([(c0, t0, x0), (c1, t1, x1)]) = found else {
        return Ok([None, None]);
    };
    let run = c1 - c0;
    if run.length() <= body.resolution().xsect().mm() {
        return Ok([None, None]);
    }
    let forward = |t: Vec3| if t.dot(run) < 0.0 { -t } else { t };
    let jets = [
        curve.jet::<1>(ta, scx_nurbs::Approach::Above),
        curve.jet::<1>(tb, scx_nurbs::Approach::Below),
    ];
    let misses = jets.map(|j| {
        let [d] = j.d;
        let off = |c: Point3| (c - j.point).dot(d) / d.length();
        let (a, b) = (off(c0), off(c1));
        a * b > 0.0 && a.abs().min(b.abs()) > run.length()
    });
    let [m0, m1] = misses;
    let [j0, j1] = joined;
    Ok([
        (m0 && j0).then(|| (c0, forward(t0), x0)),
        (m1 && j1).then(|| (c1, forward(t1), x1)),
    ])
}

/// The ball on a smooth seam of the net support `k`'s face at the vertex `v` of `e`, touching
/// the other support: its centre, the centre curve's unit tangent there, and the rail's
/// crossing of the seam. The centre `q(s) + o m(q(s))` from the seam's point is put near the
/// other support's offset by secant steps on the seam's parameter from `v`; [`proved_ball`]
/// then proves the ball there and encloses its foot on the net. `None` where no such edge,
/// near root or proof is found, or the seam's edge stands off the net by more than an
/// intersection may ([`scx_num::units::Resolution::xsect`]).
#[allow(clippy::too_many_arguments)]
fn net_seam_ball(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    supports: &[Support; 2],
    faces: [FaceId; 2],
    o: [f64; 2],
    k: usize,
    scale: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<SeamBallEnd>, TraceError> {
    let (Some(vertex), Some(net), Some(wall), Some(&face), Some(&ok), Some(&oj)) = (
        body.vertex(v),
        supports.get(k),
        supports.get(1 - k),
        faces.get(k),
        o.get(k),
        o.get(1 - k),
    ) else {
        return Ok(None);
    };
    for x in vertex.edges() {
        let xid = x.id();
        let fins: Vec<FaceId> = x.fins().map(|f| f.face).collect();
        let onto = match fins[..] {
            [a, b] if a == face => b,
            [a, b] if b == face => a,
            _ => continue,
        };
        if xid == e || onto == face || Some(&onto) == faces.get(1 - k) {
            continue;
        }
        match crate::sides(body, xid, scale, budget, stop) {
            Err(TraceError::Smooth { .. }) => {}
            Err(err @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(err),
            _ => continue,
        }
        let (curve, [t0, t1]) = curve_of(body, xid)?;
        let (from, to) = if x.start().id() == v {
            (t0, t1)
        } else {
            (t1, t0)
        };
        // the seam on the net's own uv, on the edge's parameter
        let Some(seam) = x.uses().find_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, .. } if u.face().id() == face => Some(curve),
            _ => None,
        }) else {
            continue;
        };
        // a support's foot of a point, and the unit normal toward the ball there
        let mut near = |s: &Support, p: Point3| -> Result<Option<Foot>, TraceError> {
            budget.charge(1)?;
            let foot = match s.surface().invert(p, None, None, budget, stop) {
                Ok(f) => *f.foot(),
                Err(SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
                Err(SurfaceError::Stopped) => return Err(TraceError::Stopped),
                Err(_) => return Ok(None),
            };
            let n = s.surface().normal(foot.at, ABOVE);
            Ok(n.map(|n| {
                (
                    foot.at,
                    s.surface().point(foot.at),
                    n.as_vec() * s.side().sign(),
                )
            }))
        };
        // how far the seam's ball stands off the other support's offset, its centre and its
        // foot there
        let mut read = |s: f64| -> Result<Option<(f64, Point3, Point2)>, TraceError> {
            let Some((_, _, m)) = near(net, curve.point(s))? else {
                return Ok(None);
            };
            let c = curve.point(s) + m * ok;
            Ok(near(wall, c)?.map(|(uv, p, n)| ((c - p).dot(n) - oj, c, uv)))
        };
        let mut s = [from, from + (to - from) / 1024.0];
        let (Some(a), Some(b)) = (read(s[0])?, read(s[1])?) else {
            continue;
        };
        let mut g = [a.0, b.0];
        let mut last = b;
        let settled = |x: &(f64, Point3, Point2)| {
            x.0.abs() <= 8.0 * f64::EPSILON * (1.0 + x.1.to_vec().length())
        };
        for _ in 0..SECANT_STEPS {
            if settled(&last) {
                break;
            }
            let slope = (g[1] - g[0]) / (s[1] - s[0]);
            let next = s[1] - g[1] / slope;
            if !(t0 <= next && next <= t1) || next == s[1] {
                break;
            }
            let Some(at) = read(next)? else {
                break;
            };
            s = [s[1], next];
            g = [g[1], at.0];
            last = at;
        }
        let ([_, at], (_, _, uv)) = (s, last);
        budget.charge(1)?;
        let Some(ball) = proved_ball([net, wall], seam, [ok, oj], [at, uv.x, uv.y]) else {
            continue;
        };
        if !(t0 <= ball.at.lo && ball.at.hi <= t1) {
            continue;
        }
        let at = ball.at.mid();
        let foot = curve.point(at);
        let off = sub(ball.foot, iv([foot.x, foot.y, foot.z])).map(|d| Ivl::from(d.mag()));
        let bound = dot(off, off).sqrt().hi;
        if !(bound <= body.resolution().xsect().mm()) {
            continue;
        }
        let cross = SeamCross {
            rail: k,
            seam: xid,
            onto,
            foot,
            at,
            bound,
            vertex: v,
        };
        return Ok(Some((ball.centre, ball.tangent, cross)));
    }
    Ok(None)
}

/// A ball proved to touch a net on a seam of it and another surface ([`proved_ball`]).
struct SeamTouch {
    /// Encloses the seam's parameter.
    at: Ivl,
    /// Encloses the foot on the net.
    foot: V3,
    centre: Point3,
    /// The centre curve's unit tangent, unoriented.
    tangent: Vec3,
}

/// A support's point, unit normal toward the ball, and both their partials over a uv box.
struct Touch {
    p: V3,
    n: V3,
    by: [(V3, V3); 2],
}

/// Whether a direction's parameters `x` lie in its knots' domain and meet no inner knot there of
/// full multiplicity, where the partials, and with them the normal, may jump.
fn on_one_smooth_run(knots: &scx_nurbs::KnotVector, x: Ivl) -> bool {
    let (p, d) = (knots.degree(), knots.domain());
    let all = knots.knots();
    let met = all.partition_point(|&k| k < x.lo)..all.partition_point(|&k| k <= x.hi);
    d.min() <= x.lo
        && x.hi <= d.max()
        && all.get(met).is_some_and(|met| {
            met.iter()
                .all(|&k| k == d.min() || k == d.max() || knots.multiplicity(k) < p)
        })
}

/// Whether the box `uv` lies in the surface's own domain and its unit normal is continuous over
/// it, so that a jet's hull over the box holds for every step between two of its points. A box
/// past an end is not cut back to it: the jet at the end says nothing of the rest (t2 1274L).
fn whole(s: &Surface, uv: [Ivl; 2]) -> bool {
    let of = |g: &Generator| match g {
        Generator::Nurbs(n) => Some(Some(n.knot_vector().clone())),
        Generator::Line { .. } | Generator::Conic { .. } => Some(None),
        // a screw's section, which neither an extrusion nor a revolution has
        _ => None,
    };
    let knots = match s {
        Surface::Nurbs(n) => {
            [ParamAxis::U, ParamAxis::V].map(|axis| Some(n.knot_vector(axis).clone()))
        }
        Surface::Procedural(p) => match p.definition() {
            Definition::Extrusion(e) => match of(&e.generator()) {
                Some(k) => [k, None],
                None => return false,
            },
            Definition::Revolution(r) => match of(&r.generator()) {
                Some(k) => [None, k],
                None => return false,
            },
            _ => return false,
        },
        _ => [None, None],
    };
    let d = s.domain();
    uv.iter().zip([d.u, d.v]).zip(knots).all(|((&x, d), k)| {
        d.holds(x.lo) && d.holds(x.hi) && k.is_none_or(|k| on_one_smooth_run(&k, x))
    })
}

/// [`Touch`] of `s` over the box `[u, v]`; `None` where the box is not [`whole`] on it, where it
/// has no enclosure or where its normal may vanish.
fn touch(s: &Support, [u, v]: [Ivl; 2]) -> Option<Touch> {
    if !whole(s.surface(), [u, v]) {
        return None;
    }
    let b = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?;
    let j = s.surface().swept_jet_over(b)?;
    let [su, sv, suu, suv, svv] = [j.su, j.sv, j.suu, j.suv, j.svv].map(|d| [d.x, d.y, d.z]);
    let up = cross(su, sv);
    let long = dot(up, up).sqrt();
    if !(long.lo > 0.0) {
        return None;
    }
    let one = up.map(|x| x / long);
    let sign = Ivl::from(s.side().sign());
    // the unit normal's partial: the partial of `su x sv` across it, over its length
    let turn = |d: V3| across(d, one).map(|x| x / long * sign);
    let nu = turn(add(cross(suu, sv), cross(su, suv)));
    let nv = turn(add(cross(suv, sv), cross(su, svv)));
    Some(Touch {
        p: [j.p.x, j.p.y, j.p.z],
        n: scale(one, sign),
        by: [(su, nu), (sv, nv)],
    })
}

/// The ball touching the net `net` on its seam `seam` (a pcurve) at offset `on` and `wall` at
/// `ow`, near `start` (the seam's parameter and the foot on `wall`), proved by Krawczyk's test on
///
/// `F(s, u, v) = N(seam(s)) + on m(seam(s)) - W(u, v) - ow n(u, v)`
///
/// with every term and partial enclosed from the surfaces' own jets: one root in the box, both
/// feet moving on their surfaces with it, so there is no choice of foot along the way. `None`
/// where that is not shown, as where the box leaves the seam's range or a support's domain, meets
/// a knot the normal may turn at ([`whole`]), or a rational seam's stored products are rounded.
fn proved_ball(
    [net, wall]: [&Support; 2],
    seam: &Curve2,
    [on, ow]: [f64; 2],
    start: [f64; 3],
) -> Option<SeamTouch> {
    // the ball's centre from the net and its derivative along the seam, with the net's point
    // and normal
    let held = iso_of(seam);
    let from_net = |s: Ivl| {
        let run = seam.domain();
        if !(run.holds(s.lo) && run.holds(s.hi)) {
            return None;
        }
        // the jet reads a rational curve from its control points, the seam is the stored
        // products, which may be rounded: one coordinate in every point is then none in the
        // curve (t2 1281L)
        if let Curve2::Nurbs(n) = seam
            && n.numerators_off(s.lo, s.hi) != 0.0
        {
            return None;
        }
        let j = seam.jet_over::<Ivl, 1>(s, scx_nurbs::Approach::Above);
        let ([mut d], mut at) = (j.d, j.point);
        // a seam along the net's own rim holds that parameter exactly, with no rounding past it
        match held {
            Some((0, u)) => (at.x, d.x) = (Ivl::from(u), Ivl::from(0.0)),
            Some((_, v)) => (at.y, d.y) = (Ivl::from(v), Ivl::from(0.0)),
            None => {}
        }
        let t = touch(net, [at.x, at.y])?;
        let [(pu, nu), (pv, nv)] = t.by;
        let along = |a: V3, b: V3| add(scale(a, d.x), scale(b, d.y));
        let c = add(t.p, scale(t.n, Ivl::from(on)));
        let dc = add(along(pu, pv), scale(along(nu, nv), Ivl::from(on)));
        Some((c, dc, t.p, t.n))
    };
    let from_wall = |u: Ivl, v: Ivl| {
        let t = touch(wall, [u, v])?;
        let by = t.by.map(|(p, n)| add(p, scale(n, Ivl::from(ow))));
        Some((add(t.p, scale(t.n, Ivl::from(ow))), by, t.n))
    };
    let value = |[s, u, v]: [Ivl; 3]| Some(sub(from_net(s)?.0, from_wall(u, v)?.0));
    let columns = |[s, u, v]: [Ivl; 3]| {
        let [wu, wv] = from_wall(u, v)?.1;
        Some([from_net(s)?.1, wu.map(|x| -x), wv.map(|x| -x)])
    };
    let mid = columns(start.map(Ivl::from))?.map(|c| {
        let [x, y, z] = c.map(Ivl::mid);
        Vec3::new(x, y, z)
    });
    let proved = krawczyk::<core::convert::Infallible, _, _, 3>(
        start,
        inverse3(mid)?,
        |x| Ok(value(x)),
        |x| Ok(columns(x)),
    );
    let Ok(Some([at, u, v])) = proved else {
        return None;
    };
    let (c, _, foot, m) = from_net(at)?;
    let n = from_wall(u, v)?.2;
    let [centre, m, n] = [c, m, n].map(|x| {
        let [x, y, z] = x.map(Ivl::mid);
        Vec3::new(x, y, z)
    });
    Some(SeamTouch {
        at,
        foot,
        centre: Point3::ORIGIN + centre,
        tangent: m.cross(n).normalized()?.as_vec(),
    })
}

/// The secant steps at most of [`net_seam_ball`].
const SECANT_STEPS: usize = 32;

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use scx_curve::{Line, Line2};

    /// Row PF7913: a ball of 1 on a net's own edge, the plane `z = 0`'s along x, touches a wall `x = 5`
    /// that is a net too: its foot is proved at 4, enclosed to rounding, whichever foot on the wall
    /// it is begun at. Beside a wall the edge runs along, no one ball touches both, and none is
    /// proved.
    #[test]
    fn a_ball_on_a_net_s_seam_is_proved_only_where_there_is_one() {
        use scx_surface::blend::Side;
        let net = |p: [[f64; 3]; 4]| {
            let points = scx_nurbs_surface::Net::new(2, 2, p.to_vec()).unwrap();
            let kv = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let n = scx_nurbs_surface::NurbsSurface::new(kv(), kv(), points, None).unwrap();
            let on = Line2::through(Point2::ORIGIN, Point2::new(1.0, 0.0)).unwrap();
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(n))),
                Side::Front,
                Curve2::Line(on),
            )
        };
        let floor = net([
            [0.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
        ]);
        let seam = Curve2::Line(Line2::through(Point2::ORIGIN, Point2::new(1.0, 0.0)).unwrap());
        // its normal is -x
        let wall = net([
            [5.0, -5.0, -5.0],
            [5.0, -5.0, 5.0],
            [5.0, 5.0, -5.0],
            [5.0, 5.0, 5.0],
        ]);
        let n = wall
            .surface()
            .normal(Point2::new(0.5, 0.5), ABOVE)
            .unwrap()
            .as_vec();
        let ow = if n.x < 0.0 { 1.0 } else { -1.0 };
        for uv in [[0.5, 0.6], [0.45, 0.65]] {
            let ball =
                proved_ball([&floor, &wall], &seam, [1.0, ow], [0.41, uv[0], uv[1]]).unwrap();
            assert!(ball.at.lo <= 0.4 && 0.4 <= ball.at.hi, "{:?}", ball.at);
            let [x, y, z] = ball.foot;
            assert!(x.lo <= 4.0 && 4.0 <= x.hi && x.hi - x.lo < 1e-9, "{x:?}");
            assert!(y.mag().max(z.mag()) < 1e-9);
            assert!((ball.centre - Point3::new(4.0, 0.0, 1.0)).length() < 1e-9);
            assert!(ball.tangent.x.abs().max(ball.tangent.z.abs()) < 1e-9);
        }
        // the same plane from y = 0.01 up (t2 1274L): the ball's foot would stand just off it
        let short = net([
            [5.0, 0.01, -5.0],
            [5.0, 0.01, 5.0],
            [5.0, 10.01, -5.0],
            [5.0, 10.01, 5.0],
        ]);
        assert!(proved_ball([&floor, &short], &seam, [1.0, ow], [0.4, 0.0, 0.6]).is_none());
        let beside = net([
            [0.0, 1.0, -5.0],
            [0.0, 1.0, 5.0],
            [10.0, 1.0, -5.0],
            [10.0, 1.0, 5.0],
        ]);
        for ow in [1.0, -1.0] {
            assert!(proved_ball([&floor, &beside], &seam, [1.0, ow], [0.4, 0.4, 0.6]).is_none());
        }
    }

    /// A rational seam along the rim `v = b` of a floor, both its control points at `b`: at 0.125
    /// the stored products are exact and the ball is proved; at 0.1 the second is rounded up, the
    /// seam leaves the floor's domain by up to 2^-57 / 1.75, and none is (t2 1281L).
    #[test]
    fn a_ball_on_a_rational_seam_is_proved_only_where_its_products_are_exact() {
        use scx_surface::blend::Side;
        let net = |b: f64, p: [[f64; 3]; 4]| {
            let points = scx_nurbs_surface::Net::new(2, 2, p.to_vec()).unwrap();
            let kv = |b| scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, b, b]).unwrap();
            let n = scx_nurbs_surface::NurbsSurface::new(kv(1.0), kv(b), points, None).unwrap();
            let on = Line2::through(Point2::ORIGIN, Point2::new(1.0, 0.0)).unwrap();
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(n))),
                Side::Front,
                Curve2::Line(on),
            )
        };
        let wall = net(
            1.0,
            [
                [5.0, -5.0, -5.0],
                [5.0, -5.0, 5.0],
                [5.0, 5.0, -5.0],
                [5.0, 5.0, 5.0],
            ],
        );
        let n = wall
            .surface()
            .normal(Point2::new(0.5, 0.5), ABOVE)
            .unwrap()
            .as_vec();
        let ow = if n.x < 0.0 { 1.0 } else { -1.0 };
        for (b, exact) in [(0.125, true), (0.1, false)] {
            let floor = net(
                b,
                [
                    [0.0, -10.0, 0.0],
                    [0.0, 0.0, 0.0],
                    [10.0, -10.0, 0.0],
                    [10.0, 0.0, 0.0],
                ],
            );
            let kv = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let seam =
                scx_nurbs::NurbsCurve::new(kv, vec![[0.0, b], [1.0, b]], Some(vec![1.0, 1.75]))
                    .unwrap();
            assert_eq!(seam.numerators_off(0.0, 1.0) == 0.0, exact, "{b}");
            let seam = Curve2::Nurbs(Arc::new(seam));
            assert_eq!(iso_of(&seam), Some((1, b)));
            // the ball touches the floor at x = 4, where 1.75 t / (1 + 0.75 t) = 0.4
            let ball = proved_ball([&floor, &wall], &seam, [1.0, ow], [8.0 / 29.0, 0.5, 0.6]);
            assert_eq!(ball.is_some(), exact, "{b}");
            if let Some(ball) = ball {
                assert!((ball.centre - Point3::new(4.0, 0.0, 1.0)).length() < 1e-9);
            }
        }
    }

    /// A box is read past no end and over no knot the partials may jump at, and over a smooth one
    /// it is.
    #[test]
    fn a_box_is_whole_inside_the_knots_and_over_smooth_ones() {
        let kv = |p, k: &[f64]| scx_nurbs::KnotVector::new(p, k.to_vec()).unwrap();
        let smooth = kv(2, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]);
        let creased = kv(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]);
        for (k, lo, hi, want) in [
            (&smooth, 0.4, 0.6, true),
            (&smooth, 0.0, 1.0, true),
            (&smooth, -1e-12, 0.1, false),
            (&smooth, 0.9, 1.0 + 1e-12, false),
            (&creased, 0.4, 0.6, false),
            (&creased, 0.5, 0.6, false),
            (&creased, 0.51, 1.0, true),
        ] {
            assert_eq!(on_one_smooth_run(k, Ivl::new(lo, hi)), want, "[{lo}, {hi}]");
        }
    }

    /// Fuzz body b27's edge 28 (row PF2076): the r 3 round's cylinder about the axis through
    /// (3, y, 4.5) along -y, holding a ball of 2.99 inside it (offset tube of radius 0.01),
    /// against the sphere about (2.5, 50, 0) of radius 10, the ball outside it (offset
    /// sphere of radius 12.99).
    fn b27() -> [Offset; 2] {
        [
            Offset::Cylinder {
                at: Point3::new(3.0, 50.0, 4.5),
                u: Vec3::new(0.0, -1.0, 0.0),
                r: 0.01,
                base: 3.0,
                out: 1.0,
            },
            Offset::Sphere {
                at: Point3::new(2.5, 50.0, 0.0),
                r: 12.99,
                base: 10.0,
                out: 1.0,
            },
        ]
    }

    #[test]
    fn the_edge_start_plane_of_the_near_focal_round_is_proved_to_hold_no_centre() {
        let mut budget = Budget::unlimited();
        // the edge's start (0, 41.427, 4.5) on plane x = 0, its tangent square to the
        // cylinder's radius there and to the sphere's: the plane misses the centre loop at
        // y 37.82 by about 1.7 (the PF2076 probe) and the one at y 62.18 by more
        let p = Point3::new(0.0, 50.0 - 73.5_f64.sqrt(), 4.5);
        let to_sphere = p - Point3::new(2.5, 50.0, 0.0);
        let d = Vec3::new(1.0, 0.0, 0.0).cross(to_sphere);
        assert!(plane_misses(b27(), p, d, true, &mut budget).unwrap());
    }

    /// SolidCraft's `issue_851` knife part (row PF5143): the r 2 round's cylinder about the
    /// axis through (0, -19, 8) along x, holding a ball of 1.95 inside it (a tube of radius
    /// 0.05), against the arc wall, the cylinder of radius 21 about the vertical axis through
    /// (62 1/6, -21, 0), the ball outside it (offset radius 22.95).
    fn knife() -> [Offset; 2] {
        [
            Offset::Cylinder {
                at: Point3::new(0.0, -19.0, 8.0),
                u: Vec3::new(1.0, 0.0, 0.0),
                r: 0.05,
                base: 2.0,
                out: 1.0,
            },
            Offset::Cylinder {
                at: Point3::new(62.0 + 1.0 / 6.0, -21.0, 0.0),
                u: Vec3::new(0.0, 0.0, 1.0),
                r: 22.95,
                base: 21.0,
                out: 1.0,
            },
        ]
    }

    #[test]
    fn the_top_end_plane_of_the_knife_s_near_round_ball_is_proved_to_hold_no_centre() {
        let mut budget = Budget::unlimited();
        // the edge's top end, where the round meets the top face on the arc wall: x the
        // wall's at y = -19; its tangent square to the round's normal (z) and the wall's
        // radius there. The centres lie at x 39.30, within 0.05 of y = -19, which the plane
        // passes about 0.18 off
        let tip = 62.0 + 1.0 / 6.0;
        let p = Point3::new(tip - (21.0_f64 * 21.0 - 4.0).sqrt(), -19.0, 10.0);
        let radius = p - Point3::new(tip, -21.0, 10.0);
        let d = Vec3::new(0.0, 0.0, 1.0).cross(radius);
        assert!(Offset::pair_bounds(knife(), true).is_some());
        assert!(
            Offset::pair_bounds(knife(), false).is_none(),
            "a certified trace keeps the plane"
        );
        assert!(plane_misses(knife(), p, d, true, &mut budget).unwrap());
        // the plane z = 8.05 holds the centre above the round's axis
        let c = Point3::new(tip - (22.95_f64 * 22.95 - 4.0).sqrt(), -19.0, 8.05);
        let up = Vec3::new(0.0, 0.0, 1.0);
        assert!(!plane_misses(knife(), c, up, true, &mut budget).unwrap());
    }

    #[test]
    fn two_cylinders_on_parallel_axes_bound_nothing() {
        let [tube, _] = knife();
        let Offset::Cylinder { at, u, .. } = tube else {
            panic!("{tube:?}")
        };
        let beside = Offset::Cylinder {
            at: at + Vec3::new(0.0, 1.0, 0.0),
            u: -u,
            r: 3.0,
            base: 2.0,
            out: 1.0,
        };
        assert!(Offset::pair_bounds([tube, beside], true).is_none());
    }

    /// Row PF5344 (reviewer's BF3 case): two tubes of radius 1 mm, one along x through
    /// (shift, -r, r), the other through the origin along x tilted by 1e-8 toward y. Both
    /// hold p = (0, 0, r) (each axis passes r from it), on the plane x = 0,
    /// wherever the first axis's origin sits along that axis: the plane is never proved to
    /// miss, in either order. At shift 300000 the float form of the nearest approach lost
    /// the transverse term and the box began at x 99999.9985.
    #[test]
    fn cylinder_origin_shift_preserves_a_known_centre() {
        let r = 0.001;
        let p = Point3::new(0.0, 0.0, r);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let tilt = Vec3::new(1.0, 1e-8, 0.0).normalized().unwrap().as_vec();
        let tube = |at, u| Offset::Cylinder {
            at,
            u,
            r,
            base: 2.0 * r,
            out: 1.0,
        };
        let b = tube(Point3::new(0.0, 0.0, 0.0), tilt);
        for shift in [0.0, 300_000.0, -300_000.0, 1e9] {
            let a = tube(Point3::new(shift, -r, r), x);
            for pair in [[a, b], [b, a]] {
                let bx = Offset::pair_bounds(pair, true).expect("not parallel");
                for (c, [lo, hi]) in p.to_array().into_iter().zip(bx) {
                    assert!(lo <= c && c <= hi, "shift {shift}: {bx:?}");
                }
                assert!(!plane_misses(pair, p, x, true, &mut Budget::unlimited()).unwrap());
            }
        }
    }

    #[test]
    fn a_plane_through_a_centre_is_not_proved_to_miss() {
        let mut budget = Budget::unlimited();
        // the plane y = s through the seam ball's centre (2.99, s, 4.5), which lies on both
        // offsets
        let s = 50.0 - 148.2499_f64.sqrt();
        let p = Point3::new(2.99, s, 4.5);
        assert!(!plane_misses(b27(), p, Vec3::new(0.0, 1.0, 0.0), true, &mut budget).unwrap());
    }

    #[test]
    fn the_seam_ball_is_the_closed_form_root_on_the_seam_line() {
        let [own, other] = b27();
        // the seam where plane x = 0 runs on tangent from the cylinder: the ruling (0, s, 4.5)
        let seam =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 4.5), Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let start = 50.0 - 73.5_f64.sqrt();
        let ball = root_on(&seam, [0.0, start], start, own, other, 2.99, -1.0)
            .unwrap()
            .unwrap();
        // (0.49)^2 + (s - 50)^2 + 4.5^2 = 12.99^2
        let s = 50.0 - (12.99_f64 * 12.99 - 0.49 * 0.49 - 4.5 * 4.5).sqrt();
        let want = Point3::new(2.99, s, 4.5);
        assert!((ball.centre - want).length() < 1e-12, "{:?}", ball.centre);
        // the centre curve's tangent is square to both offsets' normals there
        let to_sphere = (want - Point3::new(2.5, 50.0, 0.0)) * (1.0 / 12.99);
        assert!(ball.tangent.dot(to_sphere).abs() < 1e-12);
        assert!(ball.tangent.dot(Vec3::new(1.0, 0.0, 0.0)).abs() < 1e-12);
    }

    #[test]
    fn a_root_off_the_seam_edge_is_no_seam_ball() {
        let [own, other] = b27();
        let seam =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 4.5), Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let start = 50.0 - 73.5_f64.sqrt();
        // the edge stops short of the root at about 37.82
        assert!(
            root_on(&seam, [39.0, start], start, own, other, 2.99, -1.0)
                .unwrap()
                .is_none()
        );
    }
}
