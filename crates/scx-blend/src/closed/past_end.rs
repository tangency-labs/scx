// Written for solidcorex. Apache-2.0.

//! A round with no section between its edge's ends (the pin's `ball_past_an_end` and its
//! certificate `past_end`, #14846).
//!
//! Where one face F of the edge is a plane or a cylinder that ends at both of the edge's
//! ends in a straight edge tangent to the face beyond (the R3 round of a block's rim between
//! two of its planes, the edge the round's crease with a pocket), a ball touching F along one
//! of those edges has its centre on that edge moved by the ball along F's normal (constant
//! along it), and on the other face's offset: the two meet in closed form, a quadratic along
//! the line ([`ball_on_line`]). Where both of those balls lie past one end's plane (square to
//! the edge there) by more than the approximation tolerance, the end is refused only once
//! every ball touching F at a foot within F and the other face is PROVEN to lie past that
//! plane by more than that tolerance ([`every_ball_on_face_past_plane`]): the round then has
//! no section between the ends, its rail on F leaving F before either end. An end where the
//! chain runs on into another asked edge is not an End and is not judged; where nothing is
//! proven the round is built as it would be without this refusal.
//!
//! The size named is computed from the same closed form, never by building: the root,
//! bisected to rounding on `(0, r)`, of the signed distance from that end's plane of the ball
//! on F's far tangent edge (at radius 0 that ball is the far end's vertex, inside the span).
//!
//! The certificate bounds F's feet by F's boundary: on a plane or a cylinder every line `s`
//! constant (a line of the plane, a ruling of the cylinder) that meets F meets it in a set
//! whose ends lie on F's boundary, so the `s` F covers, and at each the range of `h`, lie
//! within those of the boundary's points. Each boundary edge's curve is enclosed over
//! [`PIECES`] pieces of each knot span ([`Curve::enclose_over`]), grown by the edge's
//! accuracy; their chart coordinates enclose the boundary points they stand for. The range of
//! `s` is cut into [`CELLS`] cells, each given the hull of the `h` ranges of the pieces that
//! meet it, and each box `(s, h)` is judged by interval arithmetic on the centres of every
//! foot in it: no ball is there where the other face's offset excludes 0, and every ball
//! there lies past where the plane's signed distance is below `-margin`. A box neither clears
//! is halved along its longer side, up to [`BOXES`] boxes; past that nothing is proven.

use core::f64::consts::{PI, TAU};

use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::{Section, Size};

use super::{Ask, foot_on};
use crate::TraceError;

/// The most boxes the subdivision judges before it gives up, nothing proven (the pin's
/// `BUDGET`). The refusals of fuzz body b27's edge 28 close in at most 221 (MEASURED in
/// the pin).
const BOXES: usize = 1 << 16;
/// The cells the parameter range across F is first cut into (the pin's `CELLS`).
const CELLS: u32 = 64;
/// The pieces each knot span of F's boundary edges is enclosed in (the pin's `PIECES`).
const PIECES: u32 = 8;

type IVec = [Ivl; 3];
type Box3 = [Ivl; 3];
/// A boundary piece's chart coordinates: its `s` range (`None`: every angle) and `h` range.
type Piece = (Option<Ivl>, Ivl);

/// An end the round rolls past: where its plane is, and the largest radius whose round has
/// a section between the ends.
#[derive(Debug, Clone, Copy)]
pub(crate) struct PastAnEnd {
    /// The end's point.
    pub(crate) at: Point3,
    /// The largest radius whose ball on F's far tangent edge is on the span's side.
    pub(crate) radius: f64,
}

/// One of F's straight edges at an end of the blended edge, tangent to the face beyond.
#[derive(Clone, Copy)]
struct TangentLine {
    vertex: Point3,
    dir: Vec3,
    length: f64,
}

/// The size a past-an-end refusal names: `radius` less the fit margin `margin` (open: at
/// `radius` the far ball's section is the end's), where the refusal does not refuse that size
/// too (the pin's `note_past_end_fit`): otherwise `None`, so no size is named that the
/// refusal itself would refuse.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn fit(
    ask: &Ask<'_, '_>,
    radius: f64,
    margin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    let size = (radius - margin).max(0.0);
    if !(size > 0.0) || past_an_end(ask, Some(size), budget, stop)?.is_some() {
        return Ok(None);
    }
    Ok(Some(size))
}

/// The end of the asked round past which every ball of radius `radius` (`None`: the asked
/// one) lies, with the radius below which it has a section between the ends (module docs);
/// `None` where it has one or where this is not judged.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn past_an_end(
    ask: &Ask<'_, '_>,
    radius: Option<f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<PastAnEnd>, TraceError> {
    let (Section::Circle, Size::Constant(r)) = (ask.blend.section(), ask.blend.size()) else {
        return Ok(None);
    };
    let r = radius.unwrap_or_else(|| r.mm());
    let Some(vertices) = ask.edge.vertices(ask.body) else {
        return Ok(None);
    };
    if vertices[0].id() == vertices[1].id() || !(r > 0.0) {
        return Ok(None);
    }
    let (curve, [a, b]) = ask.edge.curve(ask.body)?;
    // the edge's two ends: their points and the unit tangents into the span
    let (Some(d0), Some(d1)) = (
        curve
            .jet::<1>(a, Approach::Above)
            .d
            .first()
            .and_then(|d| d.normalized()),
        curve
            .jet::<1>(b, Approach::Below)
            .d
            .first()
            .and_then(|d| d.normalized()),
    ) else {
        return Ok(None);
    };
    let ends = [
        (curve.point(a), d0.as_vec()),
        (curve.point(b), -d1.as_vec()),
    ];
    let tol = ask.tol;
    let approx = ask.body.resolution().approx().mm();
    let supports = ask.blend.supports();
    let offs = supports.each_ref().map(|s| s.side().sign() * r);

    for f in 0..2 {
        let (Some(own), Some(other), Some(&off), Some(&off_other), Some(&face)) = (
            supports.get(f),
            supports.get(1 - f),
            offs.get(f),
            offs.get(1 - f),
            ask.faces.get(f),
        ) else {
            return Ok(None);
        };
        let own = own.surface();
        let other = other.surface();
        if !matches!(own, Surface::Plane(_) | Surface::Cylinder(_))
            || !matches!(
                other,
                Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_) | Surface::Cone(_)
            )
        {
            continue;
        }
        // F's straight edges at the blended edge's two ends, each tangent to the face beyond
        let mut lines = Vec::new();
        for v in vertices {
            let mut sides = v
                .edges()
                .filter(|x| !ask.edge.covers(x.id()) && x.fins().any(|fin| fin.face == face));
            let (Some(side), None) = (sides.next(), sides.next()) else {
                break;
            };
            let EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } = side.shape()
            else {
                break;
            };
            if !crate::chain::tangent(ask.body, side.id(), r, budget, stop).or_else(quiet)? {
                break;
            }
            let far = if side.start().id() == v.id() {
                side.end()
            } else {
                side.start()
            };
            let along = far.point() - v.point();
            let length = along.length();
            let Some(dir) = along.normalized() else {
                break;
            };
            lines.push(TangentLine {
                vertex: v.point(),
                dir: dir.as_vec(),
                length,
            });
        }
        let (Some(&ta), Some(&tb), 2) = (lines.first(), lines.get(1), lines.len()) else {
            continue;
        };
        // F's normal along each line (constant along a plane's or a cylinder's straight
        // edge), as the surface's at the line's vertex
        let mut normals = [Vec3::new(0.0, 0.0, 0.0); 2];
        let mut found = true;
        for (n, line) in normals.iter_mut().zip([ta, tb]) {
            match foot_on(own, line.vertex, None, budget, stop)? {
                Some((uv, p)) if (p - line.vertex).length() <= tol => {
                    match own.normal(uv, [Approach::Above; 2]) {
                        Some(u) => *n = u.as_vec(),
                        None => found = false,
                    }
                }
                _ => found = false,
            }
        }
        if !found {
            continue;
        }
        let [na, nb] = normals;
        let lines = [(ta, na), (tb, nb)];
        // F as a chart of its feet, with the centres of the balls of radius r on them
        let chart = FaceChart::of(own, ta.vertex, na, off);
        let sign = |x: f64| if x < 0.0 { -1.0 } else { 1.0 };
        // the signed distances from end `e`'s plane of the balls of radius `s` on the two
        // lines (`None`: one has no ball, not judged)
        let beyond = |s: f64, e: usize| -> Option<[f64; 2]> {
            let (pa, da) = *ends.get(e)?;
            let moved = moved(other, sign(off_other) * s)?;
            let mut out = [0.0; 2];
            for (slot, (line, n)) in out.iter_mut().zip(lines) {
                let centre = ball_on_line(line, n * (sign(off) * s), &moved, tol)?;
                *slot = (centre - pa).dot(da);
            }
            Some(out)
        };
        for (e, (&(at, along), join)) in ends.iter().zip(ask.joins).enumerate() {
            let Some(v) = vertices.get(e) else {
                continue;
            };
            if join.is_some() || ask.rims.runs_on(v.id(), &ask.edge) {
                continue;
            }
            let Some(sigma) = beyond(r, e) else {
                continue;
            };
            if !sigma.iter().all(|&d| d < -approx) {
                continue;
            }
            // every ball on F past the plane, not only those on its tangent edges
            let proven = match &chart {
                Some(chart) => every_ball_on_face_past_plane(
                    ask.body,
                    face,
                    chart,
                    other,
                    off_other,
                    (at, along),
                    approx,
                    tol,
                    budget,
                    stop,
                )?,
                None => false,
            };
            if !proven {
                continue;
            }
            // the largest radius whose far ball is on the span's side: the far line's ball
            // at radius 0 is the far end's vertex, inside the span
            let far = |s: f64| beyond(s, e).map(|d| d[0].max(d[1]));
            let (mut lo, mut hi) = (0.0, r);
            for _ in 0..64 {
                let m = 0.5 * (lo + hi);
                if !(m > lo && m < hi) {
                    break;
                }
                match far(m) {
                    Some(d) if d >= 0.0 => lo = m,
                    Some(_) => hi = m,
                    None => return Ok(None),
                }
            }
            return Ok(Some(PastAnEnd { at, radius: lo }));
        }
    }
    Ok(None)
}

/// A tangency test that does not read is no tangency; the budget's and the stop's pass.
fn quiet(e: TraceError) -> Result<bool, TraceError> {
    match e {
        TraceError::Exhausted(_) | TraceError::Stopped => Err(e),
        _ => Ok(false),
    }
}

/// The quadric `q` moved `d` along its normal, as each kind's own offset moves it; `None`
/// where it collapses or is not a quadric judged here.
fn moved(q: &Surface, d: f64) -> Option<Surface> {
    let d = Length::from_mm(d);
    Some(match q {
        Surface::Plane(s) => Surface::Plane(s.offset(d).ok()?.0),
        Surface::Sphere(s) => Surface::Sphere(s.offset(d).ok()?.0),
        Surface::Cylinder(s) => Surface::Cylinder(s.offset(d).ok()?.0),
        Surface::Cone(s) => Surface::Cone(s.offset(d).ok()?.0),
        _ => return None,
    })
}

/// The quadric `surface` (a plane, a sphere, a cylinder or a cone, both nappes) along the
/// line `q0 + t d`: `Q = qa t^2 + 2 qb t + qc`, zero on the surface.
fn along_line(surface: &Surface, q0: Point3, d: Vec3) -> Option<[f64; 3]> {
    let perp = |v: Vec3, w: Vec3| v - w * v.dot(w);
    Some(match surface {
        Surface::Plane(p) => {
            let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
            [0.0, 0.5 * d.dot(n), (q0 - o).dot(n)]
        }
        Surface::Sphere(s) => {
            let x = q0 - s.frame().origin();
            let rho = s.radius().mm();
            [d.dot(d), x.dot(d), x.dot(x) - rho * rho]
        }
        Surface::Cylinder(c) => {
            let w = c.frame().z().as_vec();
            let (x, pd) = (perp(q0 - c.frame().origin(), w), perp(d, w));
            let rho = c.radius().mm();
            [pd.dot(pd), x.dot(pd), x.dot(x) - rho * rho]
        }
        Surface::Cone(c) => {
            // the radius `r + k z` at height `z` along the axis
            let w = c.frame().z().as_vec();
            let rel = q0 - c.frame().origin();
            let (x, pd) = (perp(rel, w), perp(d, w));
            let (k, r0) = (c.slope(), c.radius().mm());
            let (dz, rho) = (d.dot(w), r0 + k * rel.dot(w));
            [
                pd.dot(pd) - k * k * dz * dz,
                x.dot(pd) - k * dz * rho,
                x.dot(x) - rho * rho,
            ]
        }
        _ => return None,
    })
}

/// The centre of the ball touching a face along the straight `line` (its foot on the line,
/// nearest the line's vertex, between its ends within `tol`), the face's normal there moved
/// by the ball being `shift`, that lies on `other` (the other face's offset by the ball): the
/// line moved by `shift` meets the quadric in a quadratic along it (the pin's
/// `ball_on_line`). `None` where it does not.
fn ball_on_line(line: TangentLine, shift: Vec3, other: &Surface, tol: f64) -> Option<Point3> {
    let q0 = line.vertex + shift;
    let d = line.dir;
    let [qa, qb, qc] = along_line(other, q0, d)?;
    let mut roots = Vec::new();
    // the pin's `EFF_ZERO`
    let eff_zero = 1.0e-11;
    if qa.abs() <= eff_zero * (1.0 + qb.abs()) {
        if qb.abs() > eff_zero {
            roots.push(-qc / (2.0 * qb));
        }
    } else {
        let disc = qb * qb - qa * qc;
        if disc < 0.0 {
            return None;
        }
        let root = disc.sqrt();
        roots.push((-qb - root) / qa);
        roots.push((-qb + root) / qa);
    }
    roots
        .into_iter()
        .filter(|&t| t >= -tol && t <= line.length + tol)
        .min_by(|x, y| x.abs().total_cmp(&y.abs()))
        .map(|t| q0 + d * t)
}

fn ivec(v: Vec3) -> IVec {
    [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)]
}

fn idot(a: IVec, b: IVec) -> Ivl {
    let ([a0, a1, a2], [b0, b1, b2]) = (a, b);
    a0 * b0 + a1 * b1 + a2 * b2
}

fn icross(a: IVec, b: IVec) -> IVec {
    let ([a0, a1, a2], [b0, b1, b2]) = (a, b);
    [a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0]
}

/// An enclosure of `a / |a|` for every vector `a` in the enclosure; `None` where it may hold
/// the zero vector.
fn iunit(a: IVec) -> Option<IVec> {
    let length = idot(a, a).sqrt();
    if !(length.is_finite() && length.lo > 0.0) {
        return None;
    }
    Some(a.map(|x| x / length))
}

/// The exact unit frame `(x, y, n / |n|)` of the float vector `n`: `x` the unit vector along
/// `n x e`, `e` the coordinate axis `n` is least along (its coordinates are `n`'s, exactly),
/// and `y = (n / |n|) x x`, each enclosed.
fn unit_frame(n: Vec3) -> Option<[IVec; 3]> {
    let (ax, ay, az) = (n.x.abs(), n.y.abs(), n.z.abs());
    // n x e_x = (0, z, -y), n x e_y = (-z, 0, x), n x e_z = (y, -x, 0): no rounding
    let across = if ax <= ay && ax <= az {
        Vec3::new(0.0, n.z, -n.y)
    } else if ay <= az {
        Vec3::new(-n.z, 0.0, n.x)
    } else {
        Vec3::new(n.y, -n.x, 0.0)
    };
    let z = iunit(ivec(n))?;
    let x = iunit(ivec(across))?;
    Some([x, icross(z, x), z])
}

/// `2 pi`, enclosed (`TAU` is the double below it).
fn two_pi() -> Ivl {
    Ivl::new(TAU, scx_num::interval::round_up(TAU))
}

/// F's surface as a chart `(s, h)` of its feet, with the centre of the ball whose foot is
/// there: on a plane `s`, `h` are lengths along two directions in it; on a cylinder `s` is
/// the angle about the axis and `h` the length along it. The chart's frame is the exact unit
/// frame of the surface's axis, enclosed ([`unit_frame`]).
#[derive(Debug, Clone, Copy)]
enum FaceChart {
    /// The foot `origin + s x + h y`; the centre moved by `shift` along the unit normal `n`.
    Plane {
        origin: Point3,
        x: IVec,
        y: IVec,
        n: IVec,
        shift: f64,
    },
    /// The foot `axis + radius (cos s u + sin s v) + h w`; the centre on the same radial
    /// line at `radius + side shift` from the axis (`side` +1 where the face's normal points
    /// away from the axis).
    Cylinder {
        axis: Point3,
        u: IVec,
        v: IVec,
        w: IVec,
        radius: f64,
        side: f64,
        shift: f64,
    },
}

impl FaceChart {
    /// The chart of the plane or cylinder `s`, its normal at `at` being `n`, the ball's
    /// centre `shift` along it.
    fn of(s: &Surface, at: Point3, n: Vec3, shift: f64) -> Option<Self> {
        match s {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                let dir = if z.dot(n) < 0.0 { -z } else { z };
                let [x, y, n] = unit_frame(dir)?;
                Some(Self::Plane {
                    origin: p.frame().origin(),
                    x,
                    y,
                    n,
                    shift,
                })
            }
            Surface::Cylinder(c) => {
                let (o, w) = (c.frame().origin(), c.frame().z().as_vec());
                let [u, v, wi] = unit_frame(w)?;
                let rel = at - o;
                let radial = (rel - w * rel.dot(w)).normalized()?.as_vec();
                let along = n.dot(radial);
                let radius = c.radius().mm();
                // the face's normal is radial on a cylinder
                if along.abs() < 0.5 || !(radius > 0.0) {
                    return None;
                }
                Some(Self::Cylinder {
                    axis: o,
                    u,
                    v,
                    w: wi,
                    radius,
                    side: if along < 0.0 { -1.0 } else { 1.0 },
                    shift,
                })
            }
            _ => None,
        }
    }

    /// Whether `s` is an angle (wrapping every `2 pi`).
    const fn periodic(&self) -> bool {
        matches!(self, Self::Cylinder { .. })
    }

    /// An enclosure of the chart coordinates `(s, h)` of every point of `bx` (an angle range
    /// for a cylinder, `None` for every angle: where the box holds the axis or comes near a
    /// half turn round it).
    fn coordinates(&self, bx: Box3) -> Option<Piece> {
        match *self {
            Self::Plane { origin, x, y, .. } => {
                let rel = sub_point(bx, origin);
                let (s, h) = (idot(rel, x), idot(rel, y));
                (s.is_finite() && h.is_finite()).then_some((Some(s), h))
            }
            Self::Cylinder { axis, u, v, w, .. } => {
                let rel = sub_point(bx, axis);
                let (px, py, h) = (idot(rel, u), idot(rel, v), idot(rel, w));
                if !(px.is_finite() && py.is_finite() && h.is_finite()) {
                    return None;
                }
                if px.lo <= 0.0 && px.hi >= 0.0 && py.lo <= 0.0 && py.hi >= 0.0 {
                    return Some((None, h));
                }
                // a box clear of the axis is seen from it within less than a half turn,
                // spanned by its corners; each corner's angle is taken within half a turn of
                // the box's middle, decided only well inside that half turn
                let mid = scx_num::fmath::atan2(py.mid(), px.mid());
                let mut arc: Option<Ivl> = None;
                for (cy, cx) in [
                    (py.lo, px.lo),
                    (py.hi, px.lo),
                    (py.lo, px.hi),
                    (py.hi, px.hi),
                ] {
                    let corner = <Ivl as Trig>::atan2(Ivl::from(cy), Ivl::from(cx));
                    let mut d = corner - Ivl::from(mid);
                    if d.mid() > PI {
                        d = d - two_pi();
                    } else if d.mid() < -PI {
                        d = d + two_pi();
                    }
                    if !(d.is_finite() && d.lo > 0.1 - PI && d.hi < PI - 0.1) {
                        return Some((None, h));
                    }
                    arc = Some(arc.map_or(d, |a| a.hull(d)));
                }
                Some((arc.map(|a| Ivl::from(mid) + a), h))
            }
        }
    }

    /// The length the foot or the centre moves at most over `s`.
    fn s_length(&self, s: Ivl) -> f64 {
        let w = s.hi - s.lo;
        match *self {
            Self::Plane { .. } => w,
            Self::Cylinder {
                radius,
                side,
                shift,
                ..
            } => w * radius.max((radius + side * shift).abs()),
        }
    }

    /// An enclosure of the centres of the balls whose feet are at `(s, h)` in the box.
    fn centres(&self, s: Ivl, h: Ivl) -> Option<Box3> {
        let at = |a: IVec, i: usize| a.get(i).copied().unwrap_or(Ivl::whole());
        Some(match *self {
            Self::Plane {
                origin,
                x,
                y,
                n,
                shift,
            } => {
                let (shift, o) = (Ivl::from(shift), ivec(origin.to_vec()));
                core::array::from_fn(|i| at(o, i) + s * at(x, i) + h * at(y, i) + at(n, i) * shift)
            }
            Self::Cylinder {
                axis,
                u,
                v,
                w,
                radius,
                side,
                shift,
            } => {
                if !(s.is_finite() && s.hi - s.lo <= 0.5 * PI) {
                    return None;
                }
                let (sn, cs) = s.sin_cos();
                let rho = Ivl::from(radius) + Ivl::from(side) * Ivl::from(shift);
                let o = ivec(axis.to_vec());
                core::array::from_fn(|i| {
                    at(o, i) + rho * (cs * at(u, i) + sn * at(v, i)) + h * at(w, i)
                })
            }
        })
    }
}

fn sub_point(bx: Box3, o: Point3) -> Box3 {
    let [x, y, z] = bx;
    [x - Ivl::from(o.x), y - Ivl::from(o.y), z - Ivl::from(o.z)]
}

/// `x^2` over `x`, never below 0.
fn sqr(x: Ivl) -> Ivl {
    let (lo, hi) = (Ivl::from(x.mig()), Ivl::from(x.mag()));
    Ivl::new((lo * lo).lo.max(0.0), (hi * hi).hi)
}

fn norm2(x: Box3) -> Ivl {
    let [a, b, e] = x;
    sqr(a) + sqr(b) + sqr(e)
}

/// An enclosure, over the box `c`, of the quadric `q` moved by `dist` along its normal, as
/// [`Surface::offset`] moves it: 0 on that surface (both nappes of a cone). `None` for kinds
/// not judged.
fn offset_value(q: &Surface, dist: f64, c: Box3) -> Option<Ivl> {
    let dist = Ivl::from(dist);
    let axis = |o: Point3, w: Vec3| {
        let w = ivec(w);
        (sub_point(c, o), w, idot(w, w))
    };
    Some(match q {
        Surface::Plane(p) => {
            let (x, w, ww) = axis(p.frame().origin(), p.frame().z().as_vec());
            idot(x, w) - dist * ww.sqrt()
        }
        Surface::Sphere(s) => {
            let rho = Ivl::from(s.radius().mm()) + Ivl::from(s.sense().sign()) * dist;
            norm2(sub_point(c, s.frame().origin())) - sqr(rho)
        }
        Surface::Cylinder(cy) => {
            let (x, w, ww) = axis(cy.frame().origin(), cy.frame().z().as_vec());
            let rho = Ivl::from(cy.radius().mm()) + Ivl::from(cy.sense().sign()) * dist;
            let along = idot(x, w) / ww;
            let [a, b, e] = x;
            let [w0, w1, w2] = w;
            norm2([a - w0 * along, b - w1 * along, e - w2 * along]) - sqr(rho)
        }
        Surface::Cone(cn) => {
            // moved by `d`: radius `r + s d cos(h)` where the origin was moved `-d sin(h)`
            // along the axis, the slope kept ([`Surface::offset`]); at height `z` from the
            // old origin the radius is `r + s d cos(h) + k (z + d sin(h))`
            let (x, w, ww) = axis(cn.frame().origin(), cn.frame().z().as_vec());
            let (sin, cos) = Ivl::from(cn.half_angle()).sin_cos();
            let k = Ivl::from(cn.slope());
            let z = idot(x, w) / ww.sqrt();
            let rho = Ivl::from(cn.radius().mm())
                + Ivl::from(cn.sense().sign()) * dist * cos
                + k * (z + dist * sin);
            let along = idot(x, w) / ww;
            let [a, b, e] = x;
            let [w0, w1, w2] = w;
            norm2([a - w0 * along, b - w1 * along, e - w2 * along]) - sqr(rho)
        }
        _ => return None,
    })
}

/// F's boundary pieces: for each edge of `f`, the chart coordinates enclosing every point
/// within the edge's accuracy of each box covering its curve. `None` where an edge has no
/// curve or a piece has no coordinates.
fn boundary_pieces(body: &Brep, f: FaceId, chart: &FaceChart, tol: f64) -> Option<Vec<Piece>> {
    let face = body.face(f)?;
    let mut es: Vec<_> = face.uses().map(|u| u.record().edge).collect();
    es.sort_unstable();
    es.dedup();
    let mut pieces = Vec::new();
    for e in es {
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let pad = tol.max(crate::chain::accuracy(body, edge));
        if !pad.is_finite() {
            return None;
        }
        let grow = Ivl::new(-pad, pad);
        let (a, b) = (interval.min(), interval.max());
        // the knot spans over the edge's range
        let mut breaks = vec![a];
        if let Curve::Nurbs(n) = curve {
            for &k in n.knots() {
                if k > a && k < b && breaks.last().is_some_and(|&l| k > l) {
                    breaks.push(k);
                }
            }
        }
        breaks.push(b);
        for span in breaks.windows(2) {
            let (Some(&lo), Some(&hi)) = (span.first(), span.get(1)) else {
                continue;
            };
            for i in 0..PIECES {
                let p0 = lo + (hi - lo) * f64::from(i) / f64::from(PIECES);
                let p1 = if i + 1 == PIECES {
                    hi
                } else {
                    lo + (hi - lo) * f64::from(i + 1) / f64::from(PIECES)
                };
                if !(p1 > p0) {
                    continue;
                }
                let p = curve.enclose_over(p0, p1);
                let piece = chart.coordinates([p.x + grow, p.y + grow, p.z + grow])?;
                pieces.push(piece);
            }
        }
    }
    (!pieces.is_empty()).then_some(pieces)
}

/// Whether the angle range `a` (or every angle, `None`) meets `s` for some turn.
fn meets(periodic: bool, a: Option<Ivl>, s: Ivl) -> bool {
    let Some(a) = a else {
        return true;
    };
    let turns: &[f64] = if periodic {
        &[-2.0, -1.0, 0.0, 1.0, 2.0]
    } else {
        &[0.0]
    };
    turns.iter().any(|&k| {
        let shifted = a + Ivl::from(k) * two_pi();
        shifted.lo <= s.hi && s.lo <= shifted.hi
    })
}

/// Whether every ball touching F (the face `f`, charted by `chart`) at a foot within F, and
/// touching `other` moved by `other_dist` along its normal, has its centre `c` with
/// `(c - at) . dir < -margin`: PROVEN when `true` (`false`: not proven, whatever the cause;
/// module docs).
///
/// # Errors
///
/// The budget's (a box each) and the stop's.
#[allow(clippy::too_many_arguments)]
fn every_ball_on_face_past_plane(
    body: &Brep,
    f: FaceId,
    chart: &FaceChart,
    other: &Surface,
    other_dist: f64,
    plane: (Point3, Vec3),
    margin: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let Some(pieces) = boundary_pieces(body, f, chart, tol) else {
        return Ok(false);
    };
    every_ball_over_pieces(
        &pieces, chart, other, other_dist, plane, margin, budget, stop,
    )
}

/// [`every_ball_on_face_past_plane`] over F's boundary pieces `pieces`.
#[allow(clippy::too_many_arguments)]
fn every_ball_over_pieces(
    pieces: &[Piece],
    chart: &FaceChart,
    other: &Surface,
    other_dist: f64,
    plane: (Point3, Vec3),
    margin: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let (at, dir) = plane;
    if margin.is_nan() || margin < 0.0 || pieces.is_empty() {
        return Ok(false);
    }
    let periodic = chart.periodic();
    // the range of s the cells cut: on a cylinder a little over a whole turn
    let range = if periodic {
        match pieces.iter().find_map(|(s, _)| *s) {
            Some(s) if pieces.iter().all(|(s, _)| s.is_some()) => {
                Ivl::new(s.mid() - 3.15, s.mid() + 3.15)
            }
            _ => Ivl::new(-3.15, 3.15),
        }
    } else {
        let mut range: Option<Ivl> = None;
        for s in pieces.iter().filter_map(|(s, _)| *s) {
            range = Some(range.map_or(s, |r| r.hull(s)));
        }
        let Some(range) = range else {
            return Ok(false);
        };
        range
    };
    let mut work: Vec<(Ivl, Ivl)> = Vec::new();
    let width = range.hi - range.lo;
    for i in 0..CELLS {
        let lo = range.lo + width * f64::from(i) / f64::from(CELLS);
        let hi = if i + 1 == CELLS {
            range.hi
        } else {
            range.lo + width * f64::from(i + 1) / f64::from(CELLS)
        };
        let s = Ivl::new(lo, hi);
        let mut h: Option<Ivl> = None;
        for (ps, ph) in pieces {
            if meets(periodic, *ps, s) {
                h = Some(h.map_or(*ph, |x| x.hull(*ph)));
            }
        }
        if let Some(h) = h {
            work.push((s, h));
        }
    }
    let idir = ivec(dir);
    let mut judged = 0_usize;
    while let Some((s, h)) = work.pop() {
        judged += 1;
        if judged > BOXES {
            return Ok(false);
        }
        budget.charge(1)?;
        stop.check()?;
        let Some(c) = chart.centres(s, h) else {
            return Ok(false);
        };
        let Some(q) = offset_value(other, other_dist, c) else {
            return Ok(false);
        };
        if q.lo > 0.0 || q.hi < 0.0 {
            continue;
        }
        if idot(sub_point(c, at), idir).hi < -margin {
            continue;
        }
        let (ls, lh) = (chart.s_length(s), h.hi - h.lo);
        let split = |x: Ivl| {
            let m = x.mid();
            (m > x.lo && m < x.hi).then_some((Ivl::new(x.lo, m), Ivl::new(m, x.hi)))
        };
        if ls >= lh {
            let Some((a, z)) = split(s) else {
                return Ok(false);
            };
            work.push((a, h));
            work.push((z, h));
        } else {
            let Some((a, z)) = split(h) else {
                return Ok(false);
            };
            work.push((s, a));
            work.push((s, z));
        }
    }
    Ok(true)
}
