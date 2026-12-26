// Written for solidcorex. Apache-2.0.

//! Row `PF2362` (rulings 12-10 (1), (a), (b) as amended): radial end sections for a corner
//! link and its neighbour across the joint, decided once per pair before any link is traced.
//!
//! **The corner** ([`corner_section`]). A cylinder support of radius `R` with the ball inside
//! it at offset `o < R` holds every centre on the tube of radius `rho = R - o` about its axis.
//! The other support's offset meets the tube in the loop the corner's centres run on. Where
//! the plane through an end point square to the edge (the edge's plane, the section an end
//! otherwise takes) provably holds no centre of that loop near the end ([`Tube::misses`]), its
//! solve could only fail. The end's section is then the cylinder's radial plane there: the
//! plane through the axis and the end point, which holds the ball whose cylinder foot lies on
//! the generator through the end point.
//!
//! The proof, with certified enclosures only and no sampling, over the other support's uv:
//! - Solve the centre `c` in the radial plane (the ball touching both supports there) and
//!   read its foot on the other support.
//! - Take a box `B` about the loop the offset's tangent plane at `c` cuts from the tube (an
//!   ellipse in uv, in closed form from the offset map's Jacobian there), [`MARGIN`] times its
//!   half-widths. `B` must hold the foot and lie in the surface's domain, except along a
//!   periodic direction.
//! - Cut each side of `B` into [`SIDE_PIECES`] pieces. Enclose each piece's offset (the
//!   surface's box plus the offset times its unit normal's box), and prove its distance from
//!   the axis is either all over `rho` or all under it. Then no centre (a point of the offset
//!   at distance exactly `rho` from the axis) has its foot on `B`'s boundary. The loop's feet
//!   form a connected curve, so the loop through `c`, whose foot lies in `B`, has every foot
//!   inside `B`.
//! - Cut `B` into [`CELLS`] x [`CELLS`] cells. Each cell whose offset's axis distance may be
//!   `rho` gives its interval of signed distance from the edge's plane. Where the hull of
//!   those intervals keeps one sign by more than the aim, the edge's plane holds no centre of
//!   that loop.
//!
//! Any enclosure that is not had, or a step that does not close, leaves the edge's plane:
//! the corner refuses as before.
//!
//! **The neighbour** ([`axis_in_plane`]). Both links at a joint end on one section. The link
//! across the joint takes the corner's radial plane only where its own support at the joint
//! (its face the corner link does not share) is a cylinder whose axis provably lies in that
//! plane, and neither link's end there rolls onto a face beyond. Its wall foot at the joint
//! then lies on that face, so in the face's box. A centre in the plane at `rho' = R -+ o` from
//! the axis (inside or outside the wall) has its foot radially from the axis point at its own
//! height, which, standing `d` off the plane, puts the foot `d o / rho'` off it. So the axis's
//! signed distance `d` from the plane is enclosed outward over every height of the face's box,
//! which covers both the axis's direction and its offset, and `|d| o / rho'` and
//! `|d| max(R, o) / R` must both be within the aim. Inside the wall `rho'` shrinks as `o` nears
//! `R`, so the foot's bound grows without limit there.
//!
//! Rounds tangent to a wall cylinder along a generator meet this exactly: the two axes and the
//! generator through the joint lie in one plane, the radial plane of both. Where the proof
//! does not close, neither link takes a radial section. The proof does not show the joint
//! closes (the two links' joint balls one ball): that rests on insert's check, where the
//! joint's rib must meet both rails' ends within the vertex reach or the build refuses
//! (`blend_rib`).
//!
//! A plane wall (amend 2) is the cylinder's limit as its radius grows: it takes the radial
//! plane where its unit normal `m` provably lies in it, `|m . n|` enclosed within
//! `aim / max(1, o)`. A ball's foot `c - o m` off a centre `c` in the plane then stands off it
//! by `o |m . n|`, within the aim. Any other support (a cone, a NURBS wall) refuses.
//!
//! The pin's end-section choice is the edge's plane, then on failure the plane through the
//! offsets' midpoint square to `n1 x n2` (`FilletSolver`'s plane adjust), a retry. On 20176's
//! stem foot at r 1.9 that plane meets the loop nowhere near the corner's ends and builds
//! nothing (12-09). Here the sections follow the geometry, decided up front instead.

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Section, Support};
use scx_surface::{Cylinder, Surface};

use crate::TraceError;
use crate::chain::{Chain, Measured, Reading, curve_of, decide_sides};
use crate::closed;
use crate::link_edge::LinkEdge;
use crate::size::Size;

/// How much wider than the tangent plane's loop the proof's uv box is tried: room for the
/// surface's curvature and the box's enclosures. A choice of method (how big a box is tried),
/// not a tolerance: every claim is proved by its own enclosure.
const MARGIN: f64 = 1.5;

/// The pieces each side of the box is enclosed in.
const SIDE_PIECES: u32 = 8;

/// The cells per direction the box is cut into for the plane's distance.
const CELLS: u32 = 8;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// A plane, by a point on it and its unit normal.
pub(super) type EndPlane = (Point3, Vec3);

/// Per link of a chain in order, the section each end (at its edge's `ta`, `tb`) takes in
/// place of the edge's plane, `None` where it keeps that plane (module docs).
pub(super) fn joint_sections(
    body: &Brep,
    chain: &Chain,
    measured: &[Measured],
    size_of: &dyn Fn(EdgeId) -> Size,
    section: Section,
    rims: &closed::Rims<'_>,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<[Option<EndPlane>; 2]>, TraceError> {
    let links = chain.links();
    let mut out = vec![[None; 2]; links.len()];
    if section != Section::Circle {
        return Ok(out);
    }
    // each pair's two ends, the corner's and its neighbour's, with their planes
    let mut pairs: Vec<[(usize, usize, EndPlane); 2]> = Vec::new();
    for (k, link) in links.iter().enumerate() {
        let own = link.along(body)?;
        // where its reading is; the faces are the same along a pair
        let (e, _) = own.middle(body)?;
        // cheap first: a corner has a cylinder face
        if !faces_of(body, e).iter().any(|f| is_cylinder(body, *f)) {
            continue;
        }
        let Some(m) = measured.get(k) else {
            continue;
        };
        let (joins, beside) = super::link_context(body, chain, k, link)?;
        // an end the link across may roll onto keeps its edge's plane
        let rolled = super::rolls_onto(
            body,
            chain,
            &own,
            (joins, beside),
            [None; 2],
            size_of(e).scale().mm(),
        );
        for end in 0..2 {
            if rolled.get(end).copied().unwrap_or(true) {
                continue;
            }
            let (Some(Some(v)), Some(Some(x))) = (joins.get(end), beside.get(end)) else {
                continue;
            };
            // a link joined to itself (a closed rim) has no neighbour
            if link.covers(*x) {
                continue;
            }
            let Some((kx, xlink)) = links.iter().enumerate().find(|(_, l)| l.covers(*x)) else {
                continue;
            };
            // the neighbour's end at the same vertex, read first: cheap, and the corner's
            // proof (a centre solve and its enclosures) runs only where a neighbour may take it
            let (jx, bx) = super::link_context(body, chain, kx, xlink)?;
            let Some(xend) = (0..2).find(|&i| jx.get(i).copied().flatten() == Some(*v)) else {
                continue;
            };
            let xrolled = super::rolls_onto(
                body,
                chain,
                &LinkEdge::of(body, xlink.pieces())?,
                (jx, bx),
                [None; 2],
                size_of(*x).scale().mm(),
            );
            if xrolled.get(xend).copied().unwrap_or(true) || !wall_kind(body, *x, e) {
                continue;
            }
            let Some(mx) = measured.get(kx) else {
                continue;
            };
            let Some(plane) = corner_section(
                body,
                own.at_end(end),
                m,
                &size_of(e),
                section,
                rims,
                end,
                aim,
                budget,
                stop,
            )?
            else {
                continue;
            };
            if let Some(xplane) = neighbour_section(
                body,
                *x,
                e,
                mx,
                &size_of(*x),
                section,
                rims,
                xend,
                plane,
                aim,
            )? {
                pairs.push([(k, end, plane), (kx, xend, xplane)]);
            }
        }
    }
    // an end two pairs claim with different planes (two corners across one joint): neither
    // pair takes its sections
    let claims = |k: usize, end: usize, p: EndPlane| {
        pairs
            .iter()
            .flatten()
            .any(|&(kk, ee, q)| kk == k && ee == end && !same_plane(p, q))
    };
    for pair in &pairs {
        if pair.iter().any(|&(k, end, p)| claims(k, end, p)) {
            continue;
        }
        for &(k, end, p) in pair {
            if let Some(slot) = out.get_mut(k).and_then(|s| s.get_mut(end)) {
                *slot = Some(p);
            }
        }
    }
    Ok(out)
}

/// Whether the neighbour `x` of corner link `e` has one face of its own (not `e`'s) and
/// that face is a cylinder or a plane, the walls [`axis_in_plane`] reads.
fn wall_kind(body: &Brep, x: EdgeId, e: EdgeId) -> bool {
    let corner = faces_of(body, e);
    let own: Vec<FaceId> = faces_of(body, x)
        .into_iter()
        .filter(|f| !corner.contains(f))
        .collect();
    matches!(own.as_slice(), [f] if body.face(*f).is_some_and(|x| matches!(x.surface(), Surface::Cylinder(_) | Surface::Plane(_))))
}

/// The same plane, as two ends' sections read it: one point and the normal up to its sense.
fn same_plane(a: EndPlane, b: EndPlane) -> bool {
    a.0 == b.0 && (a.1 == b.1 || a.1 == -b.1)
}

/// The faces along `e`.
fn faces_of(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    body.edge(e)
        .map_or_else(Vec::new, |edge| edge.fins().map(|f| f.face).collect())
}

fn is_cylinder(body: &Brep, f: FaceId) -> bool {
    body.face(f)
        .is_some_and(|x| matches!(x.surface(), Surface::Cylinder(_)))
}

/// A round link's supports at its middle reading: its faces' own surfaces on their sides
/// and the ball's offsets off them. `None` for what this does not cover: a law, a cusp, a
/// chamfer measured on curves, a side rolled over onto a face beyond.
pub(super) fn supports_of(
    body: &Brep,
    e: EdgeId,
    m: &Measured,
    size: &Size,
    section: Section,
    rims: Option<&closed::Rims<'_>>,
) -> Option<(Reading, [Support; 2], [f64; 2])> {
    if matches!(size, Size::Law(_)) || m.curved.is_some() {
        return None;
    }
    let reading = *m.reading.as_ref().ok()?;
    if rims.is_some_and(|r| reading.faces.iter().any(|f| r.onto(e, *f).is_some())) {
        return None;
    }
    let (sides, cusp) = decide_sides(body, e, &reading, size.scale().mm()).ok()?;
    if cusp.is_some() {
        return None;
    }
    let [b0, b1] = reading.into;
    let theta = fmath::acos(b0.dot(b1).clamp(-1.0, 1.0));
    let at = size
        .at_wedge(e, reading.faces, m.wedge.unwrap_or(theta), section)
        .ok()?;
    let mut supports = Vec::with_capacity(2);
    for ((f, side), uv) in reading.faces.iter().zip(sides).zip(reading.uv) {
        let s = body.face(*f)?.surface().clone();
        supports.push(Support::new(Arc::new(s), side, closed::constant2(uv)?));
    }
    let supports: [Support; 2] = supports.try_into().ok()?;
    Some((reading, supports, at.offsets))
}

/// The corner link `e`'s radial section at its end `end` (0 at `ta`, 1 at `tb`), where its
/// edge's plane there provably holds no centre (module docs).
#[allow(clippy::too_many_arguments)]
fn corner_section(
    body: &Brep,
    e: EdgeId,
    m: &Measured,
    size: &Size,
    section: Section,
    rims: &closed::Rims<'_>,
    end: usize,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EndPlane>, TraceError> {
    let Some((reading, supports, offsets)) = supports_of(body, e, m, size, section, Some(rims))
    else {
        return Ok(None);
    };
    let Some(tube) = Tube::of(&supports, reading.uv, offsets) else {
        return Ok(None);
    };
    let (curve, [ta, tb]) = curve_of(body, e)?;
    let own = super::edge_piece(body, &e.into(), curve, [ta, tb]);
    let curve = own.as_ref().unwrap_or(curve);
    let jet = if end == 0 {
        curve.jet::<1>(ta, Approach::Above)
    } else {
        curve.jet::<1>(tb, Approach::Below)
    };
    let [d] = jet.d;
    let (p, Some(t)) = (jet.point, d.normalized()) else {
        return Ok(None);
    };
    let Some(n) = tube.radial(p, d) else {
        return Ok(None);
    };
    let mut uv = reading.uv;
    let scale = size.scale().mm().max(1.0);
    let Some((c, _)) = super::centre_on(
        &supports, &mut uv, offsets, p, p, n, scale, aim, budget, stop,
    ) else {
        return Ok(None);
    };
    let k = tube.other;
    let (Some(s), Some(o), Some(foot)) = (supports.get(k), offsets.get(k), uv.get(k)) else {
        return Ok(None);
    };
    Ok(tube
        .misses(s, *o, *foot, c, (p, t.as_vec()), aim)
        .then_some((p, n)))
}

/// The neighbour `x`'s section at its end `xend`, the joint where it meets corner link `e`
/// whose section there is `plane`: the same plane, faced along `x`, where its support there
/// is a cylinder whose axis, or a plane whose normal, provably lies in it ([`axis_in_plane`]).
#[allow(clippy::too_many_arguments)]
fn neighbour_section(
    body: &Brep,
    x: EdgeId,
    e: EdgeId,
    m: &Measured,
    size: &Size,
    section: Section,
    rims: &closed::Rims<'_>,
    xend: usize,
    (p, n): EndPlane,
    aim: f64,
) -> Result<Option<EndPlane>, TraceError> {
    let corner = faces_of(body, e);
    let own: Vec<FaceId> = faces_of(body, x)
        .into_iter()
        .filter(|f| !corner.contains(f))
        .collect();
    let [f] = own.as_slice() else {
        return Ok(None);
    };
    // a side rolled onto a face beyond the joint has its foot off the wall: excluded
    let Some((reading, supports, offsets)) = supports_of(body, x, m, size, section, Some(rims))
    else {
        return Ok(None);
    };
    let Some(k) = reading.faces.iter().position(|g| g == f) else {
        return Ok(None);
    };
    let (Some(face), Some(s), Some(o), Some(uv)) = (
        body.face(*f),
        supports.get(k),
        offsets.get(k),
        reading.uv.get(k),
    ) else {
        return Ok(None);
    };
    let inside = match face.surface() {
        Surface::Cylinder(c) => ball_inside(s, c, *uv),
        _ => Some(false),
    };
    // the wall's feet lie on the face (its side is not rolled over), so in the face's box
    let (Some(inside), Some(feet)) = (inside, face.bounding_box()) else {
        return Ok(None);
    };
    let (lo, hi) = (feet.min(), feet.max());
    let feet = Vec3::new(
        Ivl::new(lo.x, hi.x),
        Ivl::new(lo.y, hi.y),
        Ivl::new(lo.z, hi.z),
    );
    if !axis_in_plane(face.surface(), (p, n), *o, Wall { inside, feet }, aim) {
        return Ok(None);
    }
    let (curve, [ta, tb]) = curve_of(body, x)?;
    let d = if xend == 0 {
        curve.jet::<1>(ta, Approach::Above).d[0]
    } else {
        curve.jet::<1>(tb, Approach::Below).d[0]
    };
    Ok(Some((p, if n.dot(d) < 0.0 { -n } else { n })))
}

/// Where a neighbour's ball meets its wall at the joint: whether the ball lies inside the
/// wall (a cylinder's, toward its axis), and a box holding every foot it may have there.
#[derive(Clone, Copy, Debug)]
pub(super) struct Wall {
    pub(super) inside: bool,
    pub(super) feet: Vec3<Ivl>,
}

/// Whether `surface` is a cylinder whose axis lies in the plane `(p, n)` (unit `n`) at every
/// height of `wall`'s feet, so that a ball centred in the plane at offset `o` has its foot
/// within `aim` of it, or a plane whose unit normal lies in it to within `aim / max(1, o)`,
/// enclosed outward; `false` for any other surface (module docs).
pub(super) fn axis_in_plane(
    surface: &Surface,
    (p, n): EndPlane,
    o: f64,
    wall: Wall,
    aim: f64,
) -> bool {
    match surface {
        Surface::Cylinder(c) => axis_distance(c, p, n, wall.feet).is_some_and(|d| {
            // the axis `d` off the plane at a centre's height: the ball's foot, radially from
            // the axis at `rho' = R -+ o`, stands `d o / rho'` off it (inside, `rho' = R - o`,
            // which grows without bound as `o` nears `R`); the axis itself is held to the
            // aim as well, times `max(R, o) / R`
            let (r, o) = (Ivl::from(c.radius().mm()), Ivl::from(o.abs()));
            let rho = if wall.inside { r - o } else { r + o };
            if !(rho.lo > 0.0) {
                return false;
            }
            let d = Ivl::from(d.lo.abs().max(d.hi.abs()));
            let foot = d * o / rho;
            let axis = d * Ivl::from(r.hi.max(o.hi)) / r;
            foot.is_finite() && axis.is_finite() && foot.hi <= aim && axis.hi <= aim
        }),
        // ruling 12-10 (b) amend 2: a plane wall's unit normal in the plane, so a ball's foot
        // `c - o m` off a centre `c` in it stands off it by `o |m . n|`
        Surface::Plane(w) => {
            let m = ivl3(w.frame().z().as_vec());
            let d = m.dot(ivl3(n));
            d.is_finite() && d.lo.abs().max(d.hi.abs()) * o.abs().max(1.0) <= aim
        }
        _ => false,
    }
}

/// The signed distance from the plane `(p, n)` of the cylinder's axis points at every height
/// of `feet` (a box, as vectors from the origin), enclosed: `(origin - p) . n + h (z . n)` over
/// those heights `h = (feet - origin) . z`. A foot lies radially from the axis point at its
/// own height, as does its ball's centre.
fn axis_distance(c: &Cylinder, p: Point3, n: Vec3, feet: Vec3<Ivl>) -> Option<Ivl> {
    let frame = c.frame();
    let (origin, z) = (
        ivl3(frame.origin() - Point3::ORIGIN),
        ivl3(frame.z().as_vec()),
    );
    let (p, n) = (ivl3(p - Point3::ORIGIN), ivl3(n));
    let r = origin - p;
    let h = (feet - origin).dot(z);
    let d = r.dot(n) + h * z.dot(n);
    d.is_finite().then_some(d)
}

/// A cylinder support's tube: the ball inside it at an offset under its radius.
pub(super) struct Tube {
    origin: Point3,
    /// The axis's unit direction.
    z: Vec3,
    /// The cylinder's radius less the ball's offset off it.
    rho: f64,
    /// `rho` enclosed, for the proof's strict comparisons.
    rho_ivl: Ivl,
    /// Which support is the other one, the loop's.
    other: usize,
}

impl Tube {
    /// The tube of `supports` at `offsets`, their feet seeded at `uv` (which side of the
    /// cylinder the ball lies on is read there); `None` where neither support is a cylinder
    /// with the ball inside it at an offset under its radius.
    pub(super) fn of(supports: &[Support; 2], uv: [Point2; 2], offsets: [f64; 2]) -> Option<Self> {
        for k in 0..2 {
            let (s, o) = (supports.get(k)?, *offsets.get(k)?);
            let Surface::Cylinder(c) = s.surface() else {
                continue;
            };
            let frame = c.frame();
            let (origin, z) = (frame.origin(), frame.z().as_vec());
            let rho = c.radius().mm() - o;
            let rho_ivl = Ivl::from(c.radius().mm()) - Ivl::from(o);
            // the ball inside the cylinder: its offset toward the axis, and short of it
            if ball_inside(s, c, *uv.get(k)?)? && rho > 0.0 && rho_ivl.lo > 0.0 {
                return Some(Self {
                    origin,
                    z,
                    rho,
                    rho_ivl,
                    other: 1 - k,
                });
            }
        }
        None
    }

    /// The radial plane's unit normal at `p`, faced along `d`: square to the axis and to
    /// `p`'s direction from it. `None` on the axis.
    fn radial(&self, p: Point3, d: Vec3) -> Option<Vec3> {
        let r = p - self.origin;
        let r = r - self.z * r.dot(self.z);
        let n = self.z.cross(r).normalized()?.as_vec();
        Some(if n.dot(d) < 0.0 { -n } else { n })
    }

    /// Whether the plane through `p` normal to unit `t` provably holds no centre of the loop
    /// through `c`, whose foot on the other support `s` (at offset `o`) is `foot`, by more
    /// than `aim` (module docs).
    pub(super) fn misses(
        &self,
        s: &Support,
        o: f64,
        foot: Point2,
        c: Point3,
        (p, t): (Point3, Vec3),
        aim: f64,
    ) -> bool {
        self.proved(s, o, foot, c, p, t, aim).unwrap_or(false)
    }

    #[allow(clippy::too_many_arguments)]
    fn proved(
        &self,
        s: &Support,
        o: f64,
        foot: Point2,
        c: Point3,
        p: Point3,
        t: Vec3,
        aim: f64,
    ) -> Option<bool> {
        let surface = s.surface();
        let side = s.side().sign();
        // the offset map's partials at the foot, S_i + o m_i, with m the unit normal toward
        // the ball and m_i = (N_i - (N_i . m) m) / |N| its derivative, N = S_u x S_v
        let jet = surface.jet::<2>(foot, ABOVE);
        let g = |i, j| jet.get(i, j);
        let (su, sv) = (g(1, 0)?, g(0, 1)?);
        let big_n = su.cross(sv);
        let len = big_n.length();
        // the surface's own normal may face either way of `S_u x S_v`: read its sign
        let sense = surface.normal(foot, ABOVE)?.as_vec().dot(big_n).signum();
        let m = big_n * (side * sense / len);
        let dn = [
            g(2, 0)?.cross(sv) + su.cross(g(1, 1)?),
            g(1, 1)?.cross(sv) + su.cross(g(0, 2)?),
        ];
        let partial = |si: Vec3, ni: Vec3| {
            let ni = ni * (side * sense);
            let mi = (ni - m * ni.dot(m)) * (1.0 / len);
            si + mi * o
        };
        // the loop of the offset's tangent plane at `c`: `|q + A d| = rho` over uv steps `d`,
        // `q` the centre's reach from the axis and `A` the offset's partials, both square to
        // the axis; an ellipse about `d0 = -M^-1 A^T q` (`M = A^T A`) of half-widths
        // `r sqrt((M^-1)_ii)`, `r^2 = rho^2 - |q|^2 + (A^T q)^T M^-1 (A^T q)`
        let flat = |v: Vec3| v - self.z * v.dot(self.z);
        let (a, b) = (flat(partial(su, dn[0])), flat(partial(sv, dn[1])));
        let q = flat(c - self.origin);
        let (maa, mab, mbb) = (a.dot(a), a.dot(b), b.dot(b));
        let det = maa * mbb - mab * mab;
        if !(det > 0.0) {
            return None;
        }
        let inv = [mbb / det, -mab / det, maa / det];
        let (aq, bq) = (a.dot(q), b.dot(q));
        let d0 = [-(inv[0] * aq + inv[1] * bq), -(inv[1] * aq + inv[2] * bq)];
        let r2 = self.rho * self.rho - q.dot(q)
            + aq * (inv[0] * aq + inv[1] * bq)
            + bq * (inv[1] * aq + inv[2] * bq);
        let r = r2.max(0.0).sqrt();
        let w = [MARGIN * r * inv[0].sqrt(), MARGIN * r * inv[2].sqrt()];
        if !(w.iter().all(|w| w.is_finite() && *w > 0.0) && d0.iter().all(|d| d.is_finite())) {
            return None;
        }
        let mid = Point2::new(foot.x + d0[0], foot.y + d0[1]);
        let b = Extent2d::from_bounds(mid.x - w[0], mid.y - w[1], mid.x + w[0], mid.y + w[1])?;
        // the foot itself must lie in the box: the loop is the one through `c`
        if !(b.min().x < foot.x && foot.x < b.max().x && b.min().y < foot.y && foot.y < b.max().y) {
            return None;
        }
        let (lo, hi) = (b.min(), b.max());
        // the box in the domain (a periodic direction runs on)
        let domain = surface.domain();
        if !(within(domain.u, lo.x, hi.x) && within(domain.v, lo.y, hi.y)) {
            return None;
        }
        // the normal's enclosure faces as the point normal at the foot does
        let at = Extent2d::from_bounds(foot.x, foot.y, foot.x, foot.y)?;
        let n_at = surface.normal_over(at)?.unit()?;
        let point_m = surface.normal(foot, ABOVE)?.as_vec() * side;
        let agree = n_at.dot(ivl3(point_m));
        let face = if agree.lo > 0.0 {
            1.0
        } else if agree.hi < 0.0 {
            -1.0
        } else {
            return None;
        };
        // the centre sits on the tube: a guard on the solve only
        let c_gap = self.gap(ivl3(c - Point3::ORIGIN));
        if !(c_gap.lo <= self.rho + aim && c_gap.hi >= self.rho - aim) {
            return None;
        }
        // no foot of a centre on the box's sides
        // the `i`th of `n` cuts of `[l, h]`, exactly `l` and `h` at the ends
        let at_f = |l: f64, h: f64, i: u32, n: u32| {
            if i == n {
                h
            } else {
                l + (h - l) * (f64::from(i) / f64::from(n))
            }
        };
        for i in 0..SIDE_PIECES {
            let (u0, u1) = (
                at_f(lo.x, hi.x, i, SIDE_PIECES),
                at_f(lo.x, hi.x, i + 1, SIDE_PIECES),
            );
            let (v0, v1) = (
                at_f(lo.y, hi.y, i, SIDE_PIECES),
                at_f(lo.y, hi.y, i + 1, SIDE_PIECES),
            );
            for piece in [
                Extent2d::from_bounds(u0, lo.y, u1, lo.y)?,
                Extent2d::from_bounds(u0, hi.y, u1, hi.y)?,
                Extent2d::from_bounds(lo.x, v0, lo.x, v1)?,
                Extent2d::from_bounds(hi.x, v0, hi.x, v1)?,
            ] {
                let gap = self.gap(offset_over(surface, face, o, piece)?);
                if !(gap.lo > self.rho_ivl.hi || gap.hi < self.rho_ivl.lo) {
                    return Some(false);
                }
            }
        }
        // the plane's signed distance over the cells that may hold a centre
        let mut d: Option<Ivl> = None;
        for i in 0..CELLS {
            for j in 0..CELLS {
                let cell = Extent2d::from_bounds(
                    at_f(lo.x, hi.x, i, CELLS),
                    at_f(lo.y, hi.y, j, CELLS),
                    at_f(lo.x, hi.x, i + 1, CELLS),
                    at_f(lo.y, hi.y, j + 1, CELLS),
                )?;
                let x = offset_over(surface, face, o, cell)?;
                let gap = self.gap(x);
                if gap.lo > self.rho_ivl.hi || gap.hi < self.rho_ivl.lo {
                    continue;
                }
                let here = (x - ivl3(p - Point3::ORIGIN)).dot(ivl3(t));
                d = Some(d.map_or(here, |d| d.hull(here)));
            }
        }
        // no cell may hold a centre: the loop is not there, nothing proved
        let d = d?;
        Some(d.lo > aim || d.hi < -aim)
    }

    /// The distance from the axis of every point of `x` (a box as a vector from the origin),
    /// enclosed.
    fn gap(&self, x: Vec3<Ivl>) -> Ivl {
        let r = x - ivl3(self.origin - Point3::ORIGIN);
        let z = ivl3(self.z);
        let across = r - z * r.dot(z);
        across.norm()
    }
}

/// Whether the ball off cylinder support `s` (on `c`), its foot at `foot`, lies inside it:
/// its offset toward the axis. `None` where the normal is not had.
fn ball_inside(s: &Support, c: &Cylinder, foot: Point2) -> Option<bool> {
    let frame = c.frame();
    let (origin, z) = (frame.origin(), frame.z().as_vec());
    let f = s.surface().point(foot);
    let m = s.surface().normal(foot, ABOVE)?.as_vec() * s.side().sign();
    let radial = (f - origin) - z * (f - origin).dot(z);
    Some(m.dot(radial) < 0.0)
}

/// Whether `[lo, hi]` lies in `d`, or `d` runs on (periodic).
fn within(d: ParamDomain, lo: f64, hi: f64) -> bool {
    match d {
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => true,
        ParamDomain::Bounded(x) => x.min() <= lo && hi <= x.max(),
        ParamDomain::AtLeast { from, .. } => from <= lo,
        ParamDomain::AtMost { to, .. } => hi <= to,
    }
}

/// `v` as a degenerate enclosure.
fn ivl3(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// The offset by `o` toward side `face` of `surface` over `uv`, enclosed, as vectors from the
/// origin: the surface's box plus `o` times its unit normal's box (faced by `face`).
fn offset_over(surface: &Surface, face: f64, o: f64, uv: Extent2d) -> Option<Vec3<Ivl>> {
    let b = surface.box_over(uv)?;
    let (lo, hi) = (b.min(), b.max());
    let p = Vec3::new(
        Ivl::new(lo.x, hi.x),
        Ivl::new(lo.y, hi.y),
        Ivl::new(lo.z, hi.z),
    );
    let m = surface.normal_over(uv)?.unit()?;
    Some(p + m * Ivl::from(o * face))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use super::*;
    use scx_curve::{Curve2, Line2};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_surface::blend::Side;
    use scx_surface::{Cone, Plane};

    /// The wall: a cylinder of radius 2 about `z`, its normal out of the material, the ball
    /// inside it (`Side::Back`); the floor: a plane through the origin tilted 0.3 rad about
    /// `y`, ball above it. Each centre at offset 1.9 is 0.1 from the axis and 1.9 above the
    /// floor: the loop `(rho cos s, rho sin s, h(s))`.
    fn wall_and_floor() -> ([Support; 2], Frame, Vec3, f64, f64) {
        let (big, r, tilt) = (2.0, 1.9, 0.3_f64);
        let m = Vec3::new(fmath::sin(tilt), 0.0, fmath::cos(tilt));
        let floor = Frame::new(Point3::ORIGIN, m, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let wall = Cylinder::new(Frame::WORLD, Length::from_mm(big), Sense::Forward).unwrap();
        let line = Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap());
        let support = |s: Surface, side| Support::new(Arc::new(s), side, line.clone());
        let supports = [
            support(Plane::new(floor).into(), Side::Front),
            support(wall.into(), Side::Back),
        ];
        (supports, floor, m, big, r)
    }

    /// The proof never claims a plane misses the loop where a dense sample of the loop
    /// crosses it or stands within the aim of it, and it closes for planes well clear of it.
    #[test]
    fn the_tube_proof_misses_a_plane_only_where_every_centre_of_the_loop_lies_to_one_side() {
        let (supports, floor, m, big, r) = wall_and_floor();
        let tube = Tube::of(&supports, [Point2::ORIGIN, Point2::new(0.0, 1.0)], [r, r]).unwrap();
        let rho = big - r;
        assert!((tube.rho - rho).abs() < 1e-15);
        assert_eq!(tube.other, 0);
        let n = 4096;
        let loop_: Vec<Point3> = (0..n)
            .map(|k| {
                let s = core::f64::consts::TAU * f64::from(k) / f64::from(n);
                let (c, sn) = (fmath::cos(s), fmath::sin(s));
                Point3::new(rho * c, rho * sn, (r - rho * m.x * c) / m.z)
            })
            .collect();
        // the radial centre the proof starts from, and its foot on the floor
        let c = loop_[0];
        let q = c - m * r - floor.origin();
        let foot = Point2::new(q.dot(floor.x().as_vec()), q.dot(floor.y().as_vec()));
        assert!((supports[0].surface().point(foot) + m * r - c).length() < 1e-12);
        let aim = 5e-6;
        let (mut missed, mut met) = (0, 0);
        for i in 0..9 {
            for j in 0..7 {
                let a = 0.7 * f64::from(i);
                let b = 0.45 * f64::from(j) - 1.3;
                let t = Vec3::new(
                    fmath::cos(a) * fmath::cos(b),
                    fmath::sin(a) * fmath::cos(b),
                    fmath::sin(b),
                );
                for off in [-0.6, -0.2, -0.05, 0.0, 0.04, 0.15, 0.5] {
                    let p = Point3::new(0.02, -0.03, 1.95) + t * off;
                    let d: Vec<f64> = loop_.iter().map(|x| (*x - p).dot(t)).collect();
                    let lo = d.iter().copied().fold(f64::INFINITY, f64::min);
                    let hi = d.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    if tube.misses(&supports[0], r, foot, c, (p, t), aim) {
                        missed += 1;
                        assert!(lo > aim || hi < -aim, "{t:?} {off}: [{lo}, {hi}]");
                    } else {
                        met += 1;
                    }
                }
            }
        }
        assert!(missed > 50 && met > 50, "{missed} {met}");
    }

    /// The ball outside the wall (`Side::Front`) has no tube: no radial section.
    #[test]
    fn a_ball_outside_its_cylinder_has_no_tube() {
        let (mut supports, _, _, _, r) = wall_and_floor();
        let wall = supports[1].surface().clone();
        let line = Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap());
        supports[1] = Support::new(Arc::new(wall), Side::Front, line);
        assert!(Tube::of(&supports, [Point2::ORIGIN, Point2::new(0.0, 1.0)], [r, r]).is_none());
    }

    /// A plane wall takes the radial plane only where its unit normal provably lies in it,
    /// within `aim / max(1, o)`: square to the plane, yes; tilted by just over that, no.
    #[test]
    fn a_plane_neighbour_takes_the_radial_plane_only_with_its_normal_proved_in_it() {
        let aim = 1e-6;
        let o = 1.9;
        let (p, n) = (Point3::new(-2.0, 0.0, 3.0), Vec3::new(0.0, 1.0, 0.0));
        let wall = |normal: Vec3| {
            let frame = Frame::new(Point3::new(3.0, 0.0, 0.0), normal, Vec3::new(0.0, 0.0, 1.0));
            Surface::from(Plane::new(frame.unwrap()))
        };
        assert!(axis_in_plane(
            &wall(Vec3::new(1.0, 0.0, 0.0)),
            (p, n),
            o,
            outside(p, o),
            aim
        ));
        assert!(axis_in_plane(
            &wall(Vec3::new(-1.0, 0.0, 0.0)),
            (p, n),
            o,
            outside(p, o),
            aim
        ));
        let tilt = 1.01 * aim / o;
        assert!(!axis_in_plane(
            &wall(Vec3::new(1.0, tilt, 0.0)),
            (p, n),
            o,
            outside(p, o),
            aim
        ));
        let within = 0.99 * aim / o;
        assert!(axis_in_plane(
            &wall(Vec3::new(1.0, within, 0.0)),
            (p, n),
            o,
            outside(p, o),
            aim
        ));
    }

    /// A neighbour's cylinder takes the radial plane only where its axis provably lies in it
    /// within the aim: exactly in it, yes; moved off it, or tilted out of it, by just over the
    /// aim at the joint's heights, no; and a cone or a NURBS wall, never.
    #[test]
    fn a_cylinder_neighbour_takes_the_radial_plane_only_with_its_axis_proved_in_it() {
        let aim = 1e-6;
        let (radius, o) = (7.5, 1.9);
        // the plane: through the joint p, normal y; the neighbour's axis along z at x = 9.4
        let (p, n) = (Point3::new(-2.0, 0.0, 3.0), Vec3::new(0.0, 1.0, 0.0));
        let wall = |origin: Point3, z: Vec3| {
            let frame = Frame::new(origin, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            Surface::from(Cylinder::new(frame, Length::from_mm(radius), Sense::Forward).unwrap())
        };
        let z = Vec3::new(0.0, 0.0, 1.0);
        assert!(axis_in_plane(
            &wall(Point3::new(5.5, 0.0, 0.0), z),
            (p, n),
            o,
            outside(p, o),
            aim
        ));
        // off the plane by just over the aim
        let off = Point3::new(5.5, 1.01 * aim, 0.0);
        assert!(!axis_in_plane(&wall(off, z), (p, n), o, outside(p, o), aim));
        // within it at the joint's height, tilted so the heights within the offset stray
        // over the aim: (o + 3) along the axis from its origin to the top of the range
        let tilt = 1.01 * aim / (3.0 + o);
        let tilted = Vec3::new(0.0, tilt, 1.0);
        assert!(!axis_in_plane(
            &wall(Point3::ORIGIN + Vec3::new(5.5, 0.0, 0.0), tilted),
            (p, n),
            o,
            outside(p, o),
            aim
        ));
        // a cone and a NURBS wall, whatever their pose
        let cone = Cone::new(Frame::WORLD, Length::from_mm(radius), 0.4, Sense::Forward).unwrap();
        assert!(!axis_in_plane(
            &Surface::from(cone),
            (p, n),
            o,
            outside(p, o),
            aim
        ));
        let knots = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        // the plane x = 3 as a bilinear patch, its normal in the radial plane
        let net = scx_nurbs_surface::Net::new(
            2,
            2,
            vec![
                [3.0, 0.0, 0.0],
                [3.0, 0.0, 9.0],
                [3.0, 5.0, 0.0],
                [3.0, 5.0, 9.0],
            ],
        )
        .unwrap();
        let patch = scx_nurbs_surface::NurbsSurface::new(knots(), knots(), net, None).unwrap();
        assert!(!axis_in_plane(
            &Surface::Nurbs(Arc::new(patch)),
            (p, n),
            o,
            outside(p, o),
            aim
        ));
    }

    /// A ball outside its wall whose feet lie within `o` of `p`'s height (along z).
    fn outside(p: Point3, o: f64) -> Wall {
        Wall {
            inside: false,
            feet: Vec3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::new(p.z - o, p.z + o)),
        }
    }

    /// Review counterexample (1): a ball inside its wall cylinder at an offset near the
    /// radius. With the axis 0.99 aim off the plane, a ball centred in it has its foot
    /// `d o / (R - o)` off it, 18.8 aim here: refused. Outside the same wall it stands
    /// `d o / (R + o)` off, under the aim: taken.
    #[test]
    fn an_inside_wall_near_its_offset_refuses_an_axis_the_aim_off() {
        let aim = 1e-6;
        let (radius, o) = (2.0, 1.9);
        let (p, n) = (Point3::new(0.5, 0.0, 3.0), Vec3::new(0.0, 1.0, 0.0));
        let d = 0.99 * aim;
        let frame = Frame::new(
            Point3::new(0.0, d, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let wall =
            Surface::from(Cylinder::new(frame, Length::from_mm(radius), Sense::Forward).unwrap());
        // the foot of the ball centred in the plane at `R - o` from the axis
        let rho = radius - o;
        let c = Point3::new((rho * rho - d * d).sqrt(), 0.0, 3.0);
        let a = Point3::new(0.0, d, 3.0);
        let foot = a + (c - a) * (radius / rho);
        assert!(foot.y.abs() > 10.0 * aim);
        let inside = Wall {
            inside: true,
            ..outside(p, o)
        };
        assert!(!axis_in_plane(&wall, (p, n), o, inside, aim));
        assert!(axis_in_plane(&wall, (p, n), o, outside(p, o), aim));
    }

    /// Review counterexample (2): in an acute wedge (30 degrees) the joint ball's foot sits
    /// `o cot(15 deg)` along the axis from the joint, past `o`. An axis tilted to stay within
    /// the aim over `p`'s height +- `o` strays past it there: with the feet over that reach,
    /// refused.
    #[test]
    fn a_tilted_axis_is_read_at_every_foot_height_not_only_within_the_offset() {
        let aim = 1e-6;
        let (radius, o) = (7.5, 1.9);
        let (p, n) = (Point3::new(-2.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let tilt = 0.99 * aim / o;
        let frame = Frame::new(
            Point3::new(5.5, 0.0, 0.0),
            Vec3::new(0.0, tilt, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let wall =
            Surface::from(Cylinder::new(frame, Length::from_mm(radius), Sense::Forward).unwrap());
        assert!(axis_in_plane(&wall, (p, n), o, outside(p, o), aim));
        let h = o / fmath::tan(15f64.to_radians());
        assert!(h * tilt > aim);
        assert!(!axis_in_plane(&wall, (p, n), o, outside(p, h), aim));
    }
}
