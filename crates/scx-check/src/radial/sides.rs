// Written for solidcorex. Apache-2.0.
//! A tie read by how the faces bend off their shared tangent plane (PF3355, PF7645; not the
//! pin's, which samples such an edge a step into its faces).
//!
//! **Why.** [`super::sections`] reads a tie past the tangent band only where every face is a
//! plane, a cylinder or an extrusion along the edge, whose sections square to the edge are
//! the same along it. A cone tangent to a cylinder along a ruling has neither: its section
//! square to the ruling grows along it. Two faces that leave the edge in one direction still
//! part in the order in which they bend off their shared tangent plane, to different sides of
//! it (a cylinder lying on a cone) or to one side by different curvatures (a rod inside it).
//!
//! **The section of a face.** `X = x + y d + z n` is the plane at the edge's point `x`, with `n`
//! the first fin's normal at the middle made square to the line and `d` the leaving direction.
//! A cylinder or a cone is `|w|^2 - h^2 - (r + k h)^2 = 0` with `w = X - o` and `h = a.w`, a
//! quadratic in `X`, so in the plane it is exactly
//!
//! `c0 + 2 cy y + 2 cz z + yy y^2 + 2 yz y z + zz z^2 = 0`,
//!
//! `yy`, `yz` and `zz` the same all along the line, `cy` and `cz` linear in the place on it and
//! `c0` a quadratic. A plane is the same form with only `c0`, `cy` and `cz`. On the ruling of
//! tangency `c0 = cy = yz = 0` and `cz` is `r` for a cylinder and the radius over the cosine of
//! the half angle for a cone: the reciprocal of the curvature across the ruling. Only
//! `|z| <= Z`, `|y| <= Y` is read, where the form has one root `z(y)` ([`Form::sheet`]).
//!
//! **The distance of two faces** along `n` at one `y` is then within `c + b y + r y^2` of
//! `N y^2 / (2 cz_a cz_b)`, `N = yy_b cz_a - yy_a cz_b` linear in the place on the line, so its
//! least and greatest over the edge are at the two ends. With `q` the least of the leading
//! term less `r`, the distance has the leading term's sign past `y*`, the root of
//! `q y^2 = b y + c`, up to `Y`, and nowhere the other sign by more than the band
//! `c + b^2 / 4 q`. The pair is ordered when `q > 0`, `y* < Y` and the band is within the
//! contact tolerance: near the edge the faces may pass each other by no more than it, as
//! [`super::sections`] allows, and past that they stand in that order. `Y` is the most at which the terms past the leading one are proved to
//! take no more than half of it. Every bound is outward interval arithmetic, with the frames'
//! own rounding added ([`slack`]).
//!
//! **An order that changes along the edge.** Where `N` has opposite signs at the two ends the
//! faces pass through each other along the line, and no one order is right all along it: the
//! edge is read at single places between its ends ([`STATIONS`]), and one that shows the fins
//! out of order is the answer.
//!
//! **A fault needs the faces there.** The above is about the surfaces: a face may end before
//! its section has parted from the other's. So an order found wrong is a fault only where a
//! tied pair has a witness ([`witness`]): at a place on the line, a width `y` such that both
//! sections, from the line to it, stay in the ball no other boundary of the edge's faces enters
//! ([`sections::clearance`]), `y` is past where the edge's own trims may lie
//! ([`sections::own_reach`]), and there they stand past the contact tolerance apart, that way
//! round. The two heights are the roots of the forms themselves ([`Form::root`]). A pair
//! without one is faint, and a fault that rests on it is not decided.
//!
//! **An end at the apex** (#656). No bound on the curvature there is needed against a
//! supporting plane. The whole cone face must stand to the side its regular section gives,
//! within the same contact tolerance ([`supported`]). A line through the apex, a plane
//! cutting into the cone beyond that band, other unresolved bends or surfaces, and a
//! tie among three or more fins in one direction stay
//! [`crate::findings::Why::Tangent`]. A closed form, no sampling for the order, no tolerance of
//! its own; a fixed amount of work per tied pair.

use scx_brep::Edge;
use scx_curve::Curve;
use scx_num::certified::gamma;
use scx_num::interval::Ivl;
use scx_num::tol::within_contact_tol;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::{Edgewise, may_turn_once, sections, turns_once};

/// Where along the edge a witness is looked for ([`witness`]), as shares of its length: inside
/// it, since next to an end the faces may stop at once.
const STATIONS: [f64; 5] = [0.5, 0.25, 0.75, 0.125, 0.875];

/// The widths a witness is looked for at, as shares of the radius of the ball that holds no
/// other boundary: from just inside it, each half the last.
const WIDTHS: [f64; 6] = [0.875, 0.4375, 0.21875, 0.109_375, 0.054_687_5, 0.027_343_75];

/// The largest absolute coordinate of `p`.
fn max_dimension(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// Whether `a < b` is shown: no for a NaN.
fn under(a: f64, b: f64) -> bool {
    a < b
}

/// `p - o`, enclosed.
fn from_to(o: Point3, p: Point3) -> Vec3<Ivl> {
    let d = |a: f64, b: f64| Ivl::from(b) - Ivl::from(a);
    Vec3::new(d(o.x, p.x), d(o.y, p.y), d(o.z, p.z))
}

/// The axis and radius law of a face that is a union of circles about an axis whose
/// meridian is a line: a cylinder (radius fixed) or a cone (radius `r + k v` at height `v`).
struct Revolved {
    o: Point3,
    z: Vec3,
    r: f64,
    k: f64,
}

impl Revolved {
    fn of(surface: &Surface) -> Option<Self> {
        match surface {
            Surface::Cylinder(c) => Some(Self {
                o: c.frame().origin(),
                z: c.frame().z().as_vec() * c.sense().sign(),
                r: c.radius().mm().abs(),
                k: 0.0,
            }),
            Surface::Cone(c) => Some(Self {
                o: c.frame().origin(),
                z: c.frame().z().as_vec() * c.sense().sign(),
                r: c.radius().mm(),
                k: c.slope(),
            }),
            _ => None,
        }
    }
}

/// How far a face may stand from its form for the rounding of its frame and its radius
/// (PF3412), given `size`, the largest coordinate met: the coordinates' share
/// `gamma(32) size`, and the radius' own, `rho = r + k along` cancelling where `r` and
/// `k along` are large against the coordinates, so its error is that of its terms.
fn slack(rev: &Revolved, along: f64, rho: f64, size: f64) -> f64 {
    let coord = gamma(32) * size;
    let rho_err = rev.k.abs() * coord + gamma(8) * (rev.r.abs() + (rev.k * along).abs());
    coord + rho_err + gamma(16) * rho
}

/// A face near the edge as the module doc's quadratic in `y` and `z`, over the stretch
/// between two points of the line (both the same for one point).
struct Form {
    c0: Ivl,
    cy: Ivl,
    /// `cz` at the two ends.
    cz: [Ivl; 2],
    yy: Ivl,
    yz: Ivl,
    zz: Ivl,
    /// The rounding of its frame, a length ([`slack`]).
    slack: f64,
    /// The least radius along the stretch, and how much a unit of `y` and of `z` may take off
    /// it: the form is the face's where the radius stays above 0 (a cone's other nappe).
    /// A plane has none.
    nappe: Option<(f64, [f64; 2])>,
}

/// A bound on a face's own root `z(y)`, `|y| <= Y`: `|z + yy y^2 / (2 cz)|` is at most
/// `p0 + p1 y + p2 y^2`.
struct Sheet {
    p0: Ivl,
    p1: Ivl,
    p2: Ivl,
}

impl Form {
    /// `surface` over the stretch `ends`, its section read along `d` and `n`; `size` is the
    /// largest coordinate met by the caller. `None` for any other kind of face, or a cone whose
    /// apex the stretch reaches.
    fn new(surface: &Surface, ends: [Point3; 2], [d, n]: [Vec3; 2], size: f64) -> Option<Self> {
        let [from, to] = ends;
        let (iv, zero) = (|v: Vec3| v.map(Ivl::from), Ivl::from(0.0));
        let (d, n, t) = (iv(d), iv(n), from_to(from, to));
        let unit = Ivl::new(0.0, 1.0);
        let two = Ivl::from(2.0);
        if let Surface::Plane(plane) = surface {
            let frame = plane.frame();
            let (o, m) = (frame.origin(), iv(frame.z().as_vec()));
            let w = from_to(o, from);
            let cz = m.dot(n);
            return Some(Self {
                c0: two * (m.dot(w) + unit * m.dot(t)),
                cy: m.dot(d),
                cz: [cz, cz],
                yy: zero,
                yz: zero,
                zz: zero,
                slack: gamma(32) * size.max(max_dimension(o)),
                nappe: None,
            });
        }
        let rev = Revolved::of(surface)?;
        let (a, k) = (iv(rev.z), Ivl::from(rev.k));
        let w = from_to(rev.o, from);
        let (h, ht, hd, hn) = (a.dot(w), a.dot(t), a.dot(d), a.dot(n));
        let rho = Ivl::from(rev.r) + k * h;
        let lean = Ivl::from(1.0) + k * k;
        // `x . w - (a . x) (h + k rho)`, the form's gradient along `x` at `from`, halved, and
        // how much it gains to `to`.
        let grad = |x: Vec3<Ivl>, hx: Ivl| x.dot(w) - hx * (h + k * rho);
        let gain = |x: Vec3<Ivl>, hx: Ivl| x.dot(t) - hx * ht * lean;
        let rho_to = rho + k * ht;
        let (low, high) = (rho.lo.min(rho_to.lo), rho.hi.max(rho_to.hi));
        if !(low > 0.0 && high.is_finite()) {
            return None;
        }
        let along = h.mag().max((h + ht).mag());
        let size = size.max(max_dimension(rev.o)).max(along).max(high);
        let cz = grad(n, hn);
        Some(Self {
            c0: w.dot(w) - h.square() - rho.square()
                + unit * (two * grad(t, ht))
                + unit * gain(t, ht),
            cy: grad(d, hd) + unit * gain(d, hd),
            cz: [cz, cz + gain(n, hn)],
            yy: d.dot(d) - hd.square() * lean,
            yz: d.dot(n) - hd * hn * lean,
            zz: n.dot(n) - hn.square() * lean,
            slack: slack(&rev, along, high, size),
            nappe: Some((low, [(k * hd).mag(), (k * hn).mag()])),
        })
    }

    /// The least and the greatest of `|cz|` over the stretch (it is linear there), and its sign;
    /// `None` where it is not proved to keep one.
    fn steep(&self) -> Option<(f64, f64, f64)> {
        let [a, b] = self.cz;
        let sign = if a.lo > 0.0 && b.lo > 0.0 {
            1.0
        } else if a.hi < 0.0 && b.hi < 0.0 {
            -1.0
        } else {
            return None;
        };
        Some((a.mig().min(b.mig()), a.mag().max(b.mag()), sign))
    }

    /// `[|yy|, |zz|] / (2 |cz|)` at most: the bend across the edge and off the plane.
    fn bends(&self) -> Option<[Ivl; 2]> {
        let twice = Ivl::from(2.0) * Ivl::from(self.steep()?.0);
        Some([self.yy, self.zz].map(|x| Ivl::from(x.mag()) / twice))
    }

    /// The widest `y` read on a cone's own nappe, `bend` its [`Form::bends`] across the edge:
    /// each of `ky y` and `kz z`, `z` at most `2 bend y^2`, takes under half of the least radius
    /// off it ([`Form::sheet`] asks it). It is what bounds `y` where `zz` is 0, on a cone as
    /// wide at its foot as it is high: its section square to a ruling is a parabola.
    fn room(&self, bend: Ivl) -> f64 {
        let Some((low, [ky, kz])) = self.nappe else {
            return f64::INFINITY;
        };
        (0.45 * low / ky).min(sqrt(0.45 * low / (2.0 * kz * bend.hi)))
    }

    /// The face's one root over `|y| <= reach`, bounded. The form reads
    /// `z = -(c0 + 2 cy y + yy y^2 + (2 yz y + zz z) z) / (2 cz)`; with `P(y)` the bound of the
    /// terms without `z` and `Z = 2 P(reach)`, the right side takes `|z| <= Z` into itself and
    /// draws points together where `e = |2 yz| reach + 2 |zz| Z`, over `2 |cz|`, is at most a
    /// half. So the root is one, `|z| <= 2 P(y)`, and the terms with `z` are at most `2 e P(y)`.
    fn sheet(&self, reach: f64) -> Option<Sheet> {
        let two = Ivl::from(2.0);
        let least = Ivl::from(self.steep()?.0);
        let over = |x: Ivl| Ivl::from(x.mag()) / (two * least);
        let y = Ivl::from(reach);
        let slack = Ivl::from(self.slack);
        let p0 = over(self.c0) + slack;
        let p1 = over(two * self.cy) + slack / least;
        let p2 = over(self.yy);
        let z = two * (p0 + p1 * y + p2 * y * y);
        let e = over(two * self.yz) * y + two * over(self.zz) * z;
        if !(e.hi <= 0.5 && z.is_finite()) {
            return None;
        }
        if let Some((low, [ky, kz])) = self.nappe {
            let off = Ivl::from(ky) * y + Ivl::from(kz) * z;
            if !under(off.hi, low) {
                return None;
            }
        }
        let more = two * e;
        Some(Sheet {
            p0: p0 * (Ivl::from(1.0) + more),
            p1: p1 * (Ivl::from(1.0) + more),
            p2: p2 * (more + Ivl::from(gamma(32))),
        })
    }

    /// The face's height `z` over the widths `y`, at one place on the line: the root that goes on
    /// from the line, `-C / (B + sign sqrt(B^2 - zz C))` with `B = cz + yz y` and
    /// `C = c0 + 2 cy y + yy y^2`, `sign` that of `cz`. `None` where `B` or the root under the
    /// sign is not proved to keep its sign over `y`, or the cone's other nappe may be met. The
    /// form's own rounding is added, by the slope of the section there.
    fn root(&self, y: Ivl) -> Option<Ivl> {
        let two = Ivl::from(2.0);
        let (_, _, sign) = self.steep()?;
        let b = (self.cz[0] + self.yz * y) * Ivl::from(sign);
        let c = (self.c0 + two * self.cy * y + self.yy * y.square()) * Ivl::from(sign);
        let under_root = b.square() - self.zz * c * Ivl::from(sign);
        if !(under(0.0, b.lo) && under(0.0, under_root.lo)) {
            return None;
        }
        let steep = under_root.sqrt();
        let z = -(c / (b + steep));
        if let Some((low, [ky, kz])) = self.nappe {
            let off = Ivl::from(ky) * Ivl::from(y.mag()) + Ivl::from(kz) * Ivl::from(z.mag());
            if !under(off.hi, low) {
                return None;
            }
        }
        let slope = (self.cy + self.yy * y + self.yz * z) / steep;
        let slack = (Ivl::from(self.slack) * (Ivl::from(1.0) + Ivl::from(slope.mag()))).hi;
        let z = z + Ivl::new(-slack, slack);
        z.is_finite().then_some(z)
    }
}

/// How far apart, that way round (`sign` as [`Parting::Ordered`]'s), the faces `a` and `b` are
/// proved to stand within `free` of the line's point both are read at, on their own sections all
/// the way, farther than `off` from the line: the most at the widths [`WIDTHS`], `0` where none shows them so.
fn parted(a: &Form, b: &Form, sign: f64, [off, free]: [f64; 2]) -> f64 {
    let at = |y: f64| {
        if !under(off, y) {
            return None;
        }
        let whole = Ivl::new(0.0, y);
        let inside = |f: &Form| {
            let z = f.root(whole)?;
            let far = Ivl::from(y).square() + Ivl::from(z.mag()).square();
            under(far.hi, Ivl::from(free).square().lo).then_some(())
        };
        inside(a)?;
        inside(b)?;
        let y = Ivl::from(y);
        Some(((a.root(y)? - b.root(y)?) * Ivl::from(sign)).lo)
    };
    (WIDTHS.iter())
        .filter_map(|share| at(share * free))
        .fold(0.0, f64::max)
}

/// How two tied faces part.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Parting {
    /// The first lies past the second along `n` (`1.0`) or before it (`-1.0`), past the band.
    Ordered {
        /// Which.
        sign: f64,
        /// How far they may stand the other way round before that.
        band: f64,
    },
    /// The one past the other at one end is before it at the other.
    Crosses,
    /// Not decided.
    Open,
}

/// How the faces `a` and `b` part over their stretch (see the module doc).
fn parting(a: &Form, b: &Form) -> Parting {
    part(a, b).unwrap_or(Parting::Open)
}

fn part(a: &Form, b: &Form) -> Option<Parting> {
    let ([a0, a1], [b0, b1]) = (a.cz, b.cz);
    let (m, n) = (b.yy * a0 - a.yy * b0, b.yy * a1 - a.yy * b1);
    let ((_, ga, sa), (_, gb, sb)) = (a.steep()?, b.steep()?);
    if (m.lo > 0.0 && n.hi < 0.0) || (m.hi < 0.0 && n.lo > 0.0) {
        return Some(Parting::Crosses);
    }
    let sign = if m.lo > 0.0 && n.lo > 0.0 {
        sa * sb
    } else if m.hi < 0.0 && n.hi < 0.0 {
        -sa * sb
    } else {
        return None;
    };
    let iv = Ivl::from;
    let two = iv(2.0);
    let least = iv(m.mig().min(n.mig())) / (two * iv(ga) * iv(gb));
    // `Y`: exactly tangent, `e` is `4 zz yy Y^2` over `(2 cz)^2` and the terms past the
    // leading one are `2 e yy Y^2` over `2 cz` for each face.
    let ([ya, za], [yb, zb]) = (a.bends()?, b.bends()?);
    let rest = iv(8.0) * (za * ya * ya + zb * yb * yb);
    let bend = (za * ya).hi.max((zb * yb).hi);
    let reach = (sqrt(0.5 * least.lo / rest.hi).min(sqrt(0.0625 / bend)))
        .min(a.room(ya))
        .min(b.room(yb));
    if !(reach > 0.0 && reach.is_finite()) {
        return None;
    }
    let (s, t) = (a.sheet(reach)?, b.sheet(reach)?);
    let (c, b, r) = (s.p0 + t.p0, s.p1 + t.p1, s.p2 + t.p2);
    let q = iv(least.lo) - r;
    if !under(0.0, q.lo) {
        return None;
    }
    let q = iv(q.lo);
    let from = (b + (b * b + iv(4.0) * q * c).sqrt()) / (two * q);
    if !under(from.hi, reach) {
        return None;
    }
    // `q y^2 - b y - c` is least at `b / 2 q`
    let band = (c + b * b / (iv(4.0) * q)).hi;
    Some(Parting::Ordered { sign, band })
}

/// A tie read ([`tie_angles`]).
#[derive(Debug, PartialEq)]
pub(super) struct Read {
    /// Each pair's angle, a tied pair's its spread with the sign of its order.
    pub(super) angles: Vec<f64>,
    /// Where the angles are out of order, whether the pair is tied and has no [`witness`]: its
    /// order proves no fault. Empty where they are in order.
    pub(super) faint: Vec<bool>,
    /// The place on the edge the angles are read at, where the order changes along it.
    pub(super) at: Option<f64>,
}

/// The angles of `w`'s pairs round `edge`, a tied pair's read from how its faces bend off
/// their shared tangent plane (see the module doc), the others' at the middle: `None` keeps
/// the tie undecided. `contact` is the body's contact tolerance, `zone` its resolution's zone.
pub(super) fn tie_angles(
    w: &Edgewise<'_>,
    edge: Edge<'_>,
    zone: f64,
    contact: Length,
) -> Option<Read> {
    if !matches!(w.curve, Curve::Line(_)) {
        return None;
    }
    let count = w.pairs.len();
    // A tie among three or more fins in one direction is not read.
    let tied = |k: usize| w.pairs.get(k).is_some_and(|q| q.tied());
    if (0..count).any(|k| tied(k) && tied((k + 1) % count)) {
        return None;
    }
    let faint_at = |s: f64| -> Vec<bool> {
        let free = sections::clearance(edge, w.curve.point(s), zone);
        (w.pairs.iter())
            .map(|q| q.tied() && !free.is_some_and(|free| witness(w, [q.a, q.b], s, free, contact)))
            .collect()
    };
    let places = STATIONS.map(|share| w.lo + share * (w.hi - w.lo));
    let ends = [w.curve.point(w.lo), w.curve.point(w.hi)];
    let order = match over(w, contact, ends) {
        Over::Open => Over::Read(supported(w, edge, ends, contact)?),
        other => other,
    };
    match order {
        Over::Read(angles) => {
            // one order all along the edge: each pair's witness may stand at its own place
            let mut faint = Vec::new();
            if !turns_once(&angles) {
                faint = (w.pairs.iter()).map(|q| q.tied()).collect();
                for s in places {
                    if !faint.contains(&true) {
                        break;
                    }
                    for (f, now) in faint.iter_mut().zip(faint_at(s)) {
                        *f &= now;
                    }
                }
            }
            Some(Read {
                angles,
                faint,
                at: None,
            })
        }
        Over::Open => None,
        Over::Crosses => {
            let mut wrong = None;
            for s in places {
                let x = w.curve.point(s);
                let Over::Read(angles) = over(w, contact, [x, x]) else {
                    continue;
                };
                if turns_once(&angles) {
                    continue;
                }
                let faint = faint_at(s);
                let shown = !may_turn_once(angles.iter().copied().zip(faint.iter().copied()));
                let read = Read {
                    angles,
                    faint,
                    at: Some(s),
                };
                if shown {
                    return Some(read);
                }
                wrong = wrong.or(Some(read));
            }
            wrong
        }
    }
}

/// The order at a regular section carried to an apex only when a supporting plane
/// proves it for the entire face. Keep the same witness requirement for a fault.
/// perf: on an unresolved line only, one read of the uses and a height range per tie.
fn supported(
    w: &Edgewise<'_>,
    edge: Edge<'_>,
    ends: [Point3; 2],
    contact: Length,
) -> Option<Vec<f64>> {
    let [first, last] = ends;
    let mid = w.curve.point(0.5 * (w.lo + w.hi));
    // The coordinates compared are the line's, as [`pair`]'s: a frame's origin may lie anywhere
    // on its plane or along its axis and allows nothing.
    let size = max_dimension(first).max(max_dimension(last));
    // Each tied cone's tip is at one end, the same for all.
    let mut tip_last = None;
    for q in w.pairs.iter().filter(|q| q.tied()) {
        let tip = [q.a, q.b]
            .iter()
            .find_map(|&k| match w.legs.get(k)?.surface {
                Surface::Cone(c) => Some(c),
                _ => None,
            })?;
        let [at_first, at_last] = ends.map(|p| within_contact_tol(off_tip(tip, p), contact, size));
        if at_first == at_last || tip_last.is_some_and(|l| l != at_last) {
            return None;
        }
        tip_last = Some(at_last);
    }
    // From the middle to the end away from the tip the bends settle the order and hold the line to
    // both faces; from there to the tip it is held to them by its two ends.
    let (away, end) = if tip_last? {
        (first, last)
    } else {
        (last, first)
    };
    let Over::Read(angles) = over(w, contact, [mid, away]) else {
        return None;
    };
    for (q, angle) in w.pairs.iter().zip(&angles).filter(|(q, _)| q.tied()) {
        let (a, b) = (w.legs.get(q.a)?, w.legs.get(q.b)?);
        let (cone, i, plane, turn) = match (a.surface, b.surface) {
            (Surface::Plane(p), Surface::Cone(c)) => (c, q.b, p, a.sense.lo),
            (Surface::Cone(c), Surface::Plane(p)) => (c, q.a, p, -b.sense.lo),
            _ => return None,
        };
        // The line's own end: the tip may stand off it and off the plane, each by the tolerance.
        let gap = off_plane(plane, end);
        if !(gap.is_finite() && within_contact_tol(gap.mag(), contact, size)) {
            return None;
        }
        let id = w.legs.get(i)?.fin.face;
        let mut faces = edge.uses().map(scx_brep::Use::face);
        let uv = faces.find(|f| f.id() == id)?.uv_cover()?;
        let side = support(cone, plane, [uv.y_min(), uv.y_max()], contact, size)?;
        // From the plane's leaving direction (normal cross tangent times sense),
        // a positive turn about the edge points along its normal times sense.
        if !under(0.0, turn * side * angle) {
            return None;
        }
    }
    Some(angles)
}

/// How far `p` stands from the cone's tip at most, enclosed: a tip far along the axis from the
/// frame's origin is no surer than its numbers. Not finite where nothing bounds it.
fn off_tip(c: &scx_surface::Cone, p: Point3) -> f64 {
    let f = c.frame();
    let up = -(Ivl::from(c.radius().mm()) / Ivl::from(c.slope())) * Ivl::from(c.sense().sign());
    let d = from_to(p, f.origin()) + f.z().as_vec().map(Ivl::from) * up;
    d.dot(d).sqrt().mag()
}

/// The signed distance of `p` from the plane along its normal, enclosed.
fn off_plane(plane: &scx_surface::Plane, p: Point3) -> Ivl {
    let g = plane.frame();
    let n = g.z().as_vec().map(Ivl::from);
    n.dot(from_to(g.origin(), p)) / n.dot(n).sqrt()
}

/// Which side of the plane holds the cone. At height v its centre has signed
/// height H(v) and its whole circle projects to H(v) ± |r + kv| A, with A the
/// length of the normal's two radial components. The least height on either
/// chosen side is concave in v. Its minimum over the face is at an end, even
/// where one end rounds past the apex. Require contact there at both ends and
/// a centre distinctly on the chosen side. A secant gives no order. `size` is the largest
/// coordinate of the places compared, never of a frame's origin: the rounding a far origin
/// brings is in the enclosure, and widens it until no side is given.
fn support(
    c: &scx_surface::Cone,
    p: &scx_surface::Plane,
    heights: [f64; 2],
    contact: Length,
    size: f64,
) -> Option<f64> {
    let (f, g) = (c.frame(), p.frame());
    let iv = |v: Vec3| v.map(Ivl::from);
    let n = iv(g.z().as_vec());
    let length = n.dot(n).sqrt();
    let radial = (n.dot(iv(f.x().as_vec())).square() + n.dot(iv(f.y().as_vec())).square()).sqrt();
    let origin = n.dot(from_to(g.origin(), f.origin()));
    let along = n.dot(iv(f.z().as_vec())) * Ivl::from(c.sense().sign());
    let k = Ivl::from(c.slope());
    let r = Ivl::from(c.radius().mm());
    let direction = along * k;
    if !direction.is_finite() || direction.mig() == 0.0 {
        return None;
    }
    let side = direction.lo.signum();
    let mut distinct = false;
    for v in heights.map(Ivl::from) {
        let centre = (origin + along * v) * Ivl::from(side) / length;
        let radius = r + k * v;
        let reach = radial * Ivl::new(radius.mig(), radius.mag()) / length;
        let height = centre - reach;
        if !height.is_finite() || !within_contact_tol(height.mag(), contact, size) {
            return None;
        }
        distinct |= !within_contact_tol(centre.lo, contact, size);
    }
    distinct.then_some(side)
}

/// Whether the fins `[a, b]` are proved past the contact tolerance apart, in the order their
/// bends give them, on both faces: at the place `s` of the line, within `free` of it, where no
/// other boundary of the edge's faces comes (see the module doc).
fn witness(w: &Edgewise<'_>, fins: [usize; 2], s: f64, free: f64, contact: Length) -> bool {
    let x = w.curve.point(s);
    let Some((a, b, _, size)) = pair(w, fins, [x, x]) else {
        return false;
    };
    let Parting::Ordered { sign, .. } = parting(&a, &b) else {
        return false;
    };
    let apart = parted(&a, &b, sign, [sections::own_reach(w), free]);
    under(0.0, apart) && !within_contact_tol(apart, contact, size)
}

/// What [`over`] reads.
enum Over {
    /// Every pair's angle, over the whole stretch.
    Read(Vec<f64>),
    /// Some pair's order changes along the stretch.
    Crosses,
    /// Some pair is not decided.
    Open,
}

/// [`tie_angles`] over the stretch `ends` of the line.
fn over(w: &Edgewise<'_>, contact: Length, ends: [Point3; 2]) -> Over {
    let mut angles = Vec::new();
    let mut crosses = false;
    for q in &w.pairs {
        if !q.tied() {
            angles.push(w.untied_theta(q));
            continue;
        }
        let Some((a, b, turn, size)) = pair(w, [q.a, q.b], ends) else {
            return Over::Open;
        };
        match parting(&a, &b) {
            Parting::Ordered { sign, band } if within_contact_tol(band, contact, size) => {
                angles.push(turn * sign * q.spread);
            }
            Parting::Crosses => crosses = true,
            Parting::Ordered { .. } | Parting::Open => return Over::Open,
        }
    }
    if crosses {
        return Over::Crosses;
    }
    Over::Read(angles)
}

/// The faces of the fins `[a, b]` of `w` over the stretch `ends`, the sign of the angle from `a` to
/// `b` about the edge where `a` lies past `b` along `n`, and the largest coordinate met.
fn pair(w: &Edgewise<'_>, [a, b]: [usize; 2], ends: [Point3; 2]) -> Option<(Form, Form, f64, f64)> {
    let (la, lb) = (w.legs.get(a)?, w.legs.get(b)?);
    let s = 0.5 * (w.lo + w.hi);
    let tan = w.curve.tangent_dir(s, Approach::Above)?.as_vec();
    let na = la
        .surface
        .normal(la.pc.point(s), [Approach::Above; 2])?
        .as_vec();
    let n = (na - tan * na.dot(tan)).normalized()?.as_vec();
    let d = n.cross(tan) * la.sense.lo;
    let [x, y] = ends;
    let size = max_dimension(x).max(max_dimension(y));
    let fa = Form::new(la.surface, ends, [d, n], size)?;
    let fb = Form::new(lb.surface, ends, [d, n], size)?;
    // `a` leaves at `d + e n` and `b` at `d - e n` where `a` lies past `b`: the angle from `a`
    // to `b` about the edge has the sign of `-(d x n) . t`.
    let turn = -(d.cross(n).dot(tan)).signum();
    Some((fa, fb, turn, size))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::frame::{Frame, Sense};
    use scx_surface::{Cone, Cylinder};

    use super::*;

    /// The test's cone (radius 4 to 1 over height 6 about `z`) and its ruling through
    /// `(0, 4, 0)`, with the outward normal along it.
    fn cone() -> (Surface, [Point3; 2], Point3, Vec3) {
        let f = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = Cone::new(
            f,
            Length::from_mm(4.0),
            -scx_num::fmath::atan(0.5),
            Sense::Forward,
        )
        .unwrap();
        let s5 = 5.0f64.sqrt();
        let d = Vec3::new(0.0, -1.0 / s5, 2.0 / s5);
        let n = Vec3::new(0.0, 2.0 / s5, 1.0 / s5);
        let x0 = Point3::new(0.0, 4.0, 0.0) + d * 1.5;
        (Surface::Cone(c), [x0, x0 + d * 3.0], x0 + d * 1.5, n)
    }

    /// The faces' forms on the stretch `ends` of the test's ruling, its plane turned by `w`
    /// about it.
    fn forms(a: &Surface, b: &Surface, ends: [Point3; 2], w: f64) -> (Form, Form, [Vec3; 2]) {
        let (_, [x, y], _, n) = cone();
        let t = (y - x).normalized().unwrap().as_vec();
        let n = (n + t.cross(n) * w).normalized().unwrap().as_vec();
        let d = n.cross(t);
        let form = |s: &Surface| Form::new(s, ends, [d, n], 10.0).unwrap();
        (form(a), form(b), [d, n])
    }

    /// The face's distance along `n` from the point `x + y d`, by Newton on its own equation.
    fn height(s: &Surface, x: Point3, [d, n]: [Vec3; 2], y: f64) -> f64 {
        let rev = Revolved::of(s).unwrap();
        let mut z = 0.0;
        for _ in 0..60 {
            let w = x + d * y + n * z - rev.o;
            let h = w.dot(rev.z);
            let rho = rev.r + rev.k * h;
            let f = w.dot(w) - h * h - rho * rho;
            z -= f / (2.0 * (n.dot(w) - n.dot(rev.z) * (h + rev.k * rho)));
        }
        z
    }

    /// A radius-`r` cylinder touching the test's cone along its ruling, its axis on the inner
    /// (`-1`) or the outer side, turned by `w` about the ruling.
    fn rod(r: f64, side: f64, w: f64) -> Surface {
        let (_, [x0, x1], _, n) = cone();
        let t = (x1 - x0).normalized().unwrap().as_vec();
        let n = n * scx_num::fmath::cos(w) + t.cross(n) * scx_num::fmath::sin(w);
        let f = Frame::new(x0 + n * (side * r), t, n).unwrap();
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// Along the ruling the cone's radius falls from 3.329 to 1.988, so its curvature across it
    /// is that of circles of 3.722 to 2.222 (the radius over the cosine of the half angle).
    #[test]
    fn a_rod_by_a_cones_ruling_is_ordered_by_side_and_by_curvature() {
        let (c, ends, ..) = cone();
        let mut asked = 0;
        for w in [0.0, 1e-6, -3e-5, 1e-4] {
            for (r, side, want) in [
                (1.0, 1.0, Some(-1.0)),
                (5.0, 1.0, Some(-1.0)),
                (1.0, -1.0, Some(1.0)),
                (2.1, -1.0, Some(1.0)),
                (3.9, -1.0, Some(-1.0)),
                (9.0, -1.0, Some(-1.0)),
                (3.0, -1.0, None),
            ] {
                let rod = rod(r, side, w);
                let (a, b, axes) = forms(&c, &rod, ends, 0.0);
                let (got, back) = (parting(&a, &b), parting(&b, &a));
                let Some(want) = want else {
                    assert_eq!((got, back), (Parting::Crosses, Parting::Crosses), "{r} {w}");
                    continue;
                };
                let Parting::Ordered { sign, band } = got else {
                    panic!("{r} {side} {w}: {got:?}");
                };
                assert_eq!(sign, want, "{r} {side} {w}");
                // the other way round the same, but for the order its sums are rounded in
                let Parting::Ordered {
                    sign: other,
                    band: band_back,
                } = back
                else {
                    panic!("{r} {side} {w}: {back:?}");
                };
                assert_eq!(other, -sign, "{r} {side} {w}");
                assert!(
                    (band_back - band).abs() <= 1e-12 * band,
                    "{r} {side} {w}: {got:?} {back:?}"
                );
                assert!(band < 1e-5, "{r} {side} {w}: {band}");
                // the sections themselves: past the band only that way
                for at in [0.0, 0.3, 1.0] {
                    let x = ends[0] + (ends[1] - ends[0]) * at;
                    for i in -400..=400 {
                        let y = f64::from(i) * 1e-3 * r.min(2.0);
                        let gap = sign * (height(&c, x, axes, y) - height(&rod, x, axes, y));
                        assert!(gap >= -band, "{r} {side} {w} {y}: {gap} past {band}");
                        asked += 1;
                    }
                }
            }
        }
        assert!(asked > 50_000);
    }

    /// A witness claims no more than the sections have within its ball, less than a hundredth
    /// under it, and in a narrow ball next to nothing.
    #[test]
    fn a_witness_is_within_the_ball_and_no_further_than_the_sections() {
        let (c, ends, ..) = cone();
        for (r, side, sign) in [(1.0, 1.0, -1.0), (2.1, -1.0, 1.0), (3.9, -1.0, -1.0)] {
            let rod = rod(r, side, 1e-6);
            let x = ends[0] + (ends[1] - ends[0]) * 0.75;
            let (a, b, axes) = forms(&c, &rod, [x, x], 0.0);
            for free in [0.5, 0.1, 1e-3] {
                let y = 0.875 * free;
                let truth = sign * (height(&c, x, axes, y) - height(&rod, x, axes, y));
                let got = parted(&a, &b, sign, [0.0, free]);
                assert!(parted(&a, &b, sign, [free, free]) <= 0.0);
                assert!(
                    got <= truth + 1e-13 && got >= 0.99 * truth - 1e-13,
                    "{r} {side} {free}: {got} of {truth}"
                );
                assert!(
                    parted(&a, &b, -sign, [0.0, free]) <= 1e-9,
                    "{r} {side} {free}"
                );
                assert!(free > 1e-3 || got < 1e-6, "{r} {side}: {got}");
            }
        }
    }

    /// Every face's root stays within its bound of the leading term, turned and moved off the
    /// line too.
    #[test]
    fn a_sheet_holds_the_section() {
        let (c, ends, ..) = cone();
        for (r, side, w) in [(1.0, 1.0, 1e-3), (1.0, -1.0, -2e-2), (3.0, -1.0, 1e-5)] {
            let rod = rod(r, side, 1e-2);
            let (a, b, axes) = forms(&c, &rod, ends, w);
            for (form, face) in [(a, &c), (b, &rod)] {
                let reach = 0.2 * r;
                let sheet = form.sheet(reach).unwrap();
                for (at, cz) in [(ends[0], form.cz[0]), (ends[1], form.cz[1])] {
                    for i in -50..=50 {
                        let y = f64::from(i) / 50.0 * reach;
                        let lead = form.yy.mid() * y * y / (2.0 * cz.mid());
                        let off = (height(face, at, axes, y) + lead).abs();
                        let most = sheet.p0.hi + sheet.p1.hi * y.abs() + sheet.p2.hi * y * y;
                        assert!(off <= most, "{r} {side} {y}: {off} over {most}");
                    }
                }
            }
        }
    }

    /// Curvatures that meet at an end, or are one all along (the cone against itself), order
    /// nothing.
    #[test]
    fn faces_of_one_curvature_are_not_ordered() {
        let (c, ends, ..) = cone();
        let (a, b, _) = forms(&c, &c, ends, 0.0);
        assert_eq!(parting(&a, &b), Parting::Open);
        let (rho, half) = (4.0 - 0.75 * 2.0 / 5.0f64.sqrt(), scx_num::fmath::atan(0.5));
        let rod = rod(rho / scx_num::fmath::cos(half), -1.0, 0.0);
        let (a, b, _) = forms(&c, &rod, ends, 0.0);
        assert_eq!(parting(&a, &b), Parting::Open);
    }

    #[test]
    fn a_cylinder_tilted_off_the_plane_has_a_band_past_the_tolerance() {
        // Turned 1e-2 about the ruling: the two cross again a few thousandths off it, about
        // 1e-5 apart between.
        let (c, ends, ..) = cone();
        let (a, b, _) = forms(&c, &rod(1.0, 1.0, 1e-2), ends, 0.0);
        let Parting::Ordered { band, .. } = parting(&a, &b) else {
            panic!("not ordered");
        };
        assert!(
            !within_contact_tol(band, Length::from_mm(1e-5), 10.0),
            "{band}"
        );
    }

    #[test]
    fn a_cone_leaves_its_tangent_plane_to_its_axis() {
        let (c, ends, p, n) = cone();
        let f = Frame::new(p, n, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let plane = Surface::Plane(scx_surface::Plane::new(f));
        let (a, b, _) = forms(&c, &plane, ends, 0.0);
        let Parting::Ordered { sign, band, .. } = parting(&a, &b) else {
            panic!("not ordered");
        };
        assert!(sign == -1.0 && band < 1e-12, "{sign} {band}");
    }

    #[test]
    fn both_sides_of_a_groove_support_the_cone_but_a_secant_through_the_ruling_does_not() {
        let (Surface::Cone(c), ..) = cone() else {
            panic!("cone")
        };
        let contact = Length::from_mm(1e-5);
        // Radius 4 - v/2. Both planes ±2 y + z = 8 contain a ruling ending at the tip.
        // Adding x to the normal leaves that ruling fixed but cuts into the cone.
        for y in [-2., 2.] {
            let at = |n| {
                let frame = Frame::new(c.pole().point, n, Vec3::X).unwrap();
                support(&c, &scx_surface::Plane::new(frame), [0., 8.], contact, 8.)
            };
            let n = Vec3::new(0., y, 1.);
            assert_eq!(at(n), Some(-1.));
            assert_eq!(at(n * -1.), Some(1.));
            assert_eq!(at(n + Vec3::X * 0.1), None);
        }
    }

    /// The side [`support`] gives holds on every circle of the face, against the circles read
    /// point by point: steep and flat cones, opening and closing, either sense, their heights
    /// ending at the tip, a rounding past it and well on the other nappe, the plane turned
    /// about the ruling and moved off it, near the origin and far from it.
    #[test]
    fn a_support_is_given_only_where_every_circle_stands_to_its_side() {
        let contact = Length::from_mm(1e-5);
        let (mut given, mut withheld) = (0, 0);
        for (angle, sense) in [
            (0.01, Sense::Forward),
            (-0.5, Sense::Forward),
            (0.5, Sense::Reversed),
            (-1.4, Sense::Reversed),
        ] {
            for far in [0.0, 1e5] {
                let f = Frame::new(
                    Point3::new(far, -far, 0.5 * far),
                    Vec3::new(1.0, 2.0, 3.0),
                    Vec3::X,
                );
                let c = Cone::new(f.unwrap(), Length::from_mm(2.0), angle, sense).unwrap();
                let (tip, away) = (c.pole(), angle.signum());
                let on = |u: f64, v: f64| c.point(scx_num::vector2d::Point2::new(u, v));
                let wide = tip.v + away * 6.0;
                let t = (on(0.3, wide) - tip.point).normalized().unwrap().as_vec();
                let round = on(0.3 + 1e-3, wide) - on(0.3 - 1e-3, wide);
                let n = t.cross(round).normalized().unwrap().as_vec();
                for turned in [0.0, 1e-6, -1e-4, 1e-2, -0.3] {
                    for off in [0.0, 5e-6, -5e-6, 3e-5, -3e-5] {
                        let m = n * scx_num::fmath::cos(turned)
                            + t.cross(n) * scx_num::fmath::sin(turned);
                        let frame = Frame::new(tip.point + m * off, m, t).unwrap();
                        let plane = scx_surface::Plane::new(frame);
                        for past in [0.0, 1e-9, 1e-3, 2.0] {
                            let near = tip.v - away * past;
                            let heights = [near.min(wide), near.max(wide)];
                            let got = support(
                                &c,
                                &plane,
                                heights,
                                contact,
                                max_dimension(tip.point) + 40.0,
                            );
                            let what = format!("{angle} {sense:?} {far} {turned} {off} {past}");
                            if turned == 0.0 && off == 0.0 && past <= 1e-9 {
                                assert!(got.is_some(), "{what}");
                            }
                            let Some(side) = got else {
                                withheld += 1;
                                continue;
                            };
                            given += 1;
                            let mut least = f64::INFINITY;
                            for i in 0..=24 {
                                let v = near + (wide - near) * f64::from(i) / 24.0;
                                for j in 0..=200 {
                                    // round the ruling, where the plane is nearest, and all round
                                    let x = f64::from(j - 100) / 100.0;
                                    for u in [0.3 + 0.5 * x, 0.3 + 0.5 * x * x * x] {
                                        let p = on(u.rem_euclid(1.0), v);
                                        least = least.min(side * (p - frame.origin()).dot(m));
                                    }
                                }
                            }
                            assert!(least >= -contact.mm() - 1e-9, "{what}: {least}");
                        }
                    }
                }
            }
        }
        assert!(given > 100 && withheld > 300, "{given} {withheld}");
    }

    /// One plane and one cone, each stored through a near and a far origin of its own: a plane
    /// through the ruling's middle that the cone's foot passes by 1.16e-5 is no support in any of
    /// them, though 1e-5 and the rounding of a coordinate of 2^30 would hold it. The plane that
    /// supports the cone is given its side, or none where the far origin's rounding hides the gap.
    #[test]
    fn a_support_does_not_depend_on_where_a_frame_has_its_origin() {
        let contact = Length::from_mm(1e-5);
        let far = |e: u32| f64::from(1_u32 << e);
        let mut given = 0;
        for down in [0.0, far(10), far(20), far(30), far(31)] {
            // radius 4 - v/2 over the heights 0 to 8, the frame `down` below them
            let f = Frame::new(Point3::new(0.0, 0.0, -down), Vec3::Z, Vec3::X).unwrap();
            let radius = Length::from_mm(4.0 + 0.5 * down);
            let c = Cone::new(f, radius, -scx_num::fmath::atan(0.5), Sense::Forward).unwrap();
            let read = |lean: f64, along: f64, flip: f64| {
                let n = Vec3::new(0.0, 2.0, 1.0 - lean);
                let slide = n.cross(Vec3::X).normalized().unwrap().as_vec();
                [Vec3::X, slide].map(|way| {
                    let at = Point3::new(0.0, 2.0, 4.0) + way * along;
                    let plane = scx_surface::Plane::new(Frame::new(at, n * flip, Vec3::X).unwrap());
                    support(&c, &plane, [down, down + 8.0], contact, 8.0)
                })
            };
            for along in [0.0, far(20), -far(30), far(30), far(31)] {
                for flip in [1.0, -1.0] {
                    let what = format!("{down} {along} {flip}");
                    assert_eq!(read(6.5e-6, along, flip), [None, None], "{what}");
                    for side in read(0.0, along, flip) {
                        let near = down <= far(20) && along.abs() <= far(20);
                        assert!(
                            side == Some(-flip) || (side.is_none() && !near),
                            "{what}: {side:?}"
                        );
                        given += usize::from(side.is_some());
                    }
                }
            }
        }
        assert!(given >= 24, "{given}");
    }

    /// PF3412: a steep cone (radius 1000, slope -1000) read near its apex, where the radius law
    /// `r + k v` cancels two terms of size 1000 against each other while every coordinate is
    /// about 1 (the plane's normal is nearly square to the radial direction there, so the radius
    /// error shows little in the distance). The band must cover the rounding of the ruling's
    /// points, checked against the exact distance of the same points (an expansion sum) from the plane.
    #[test]
    fn the_band_covers_the_rounding_of_a_radius_that_cancels() {
        use scx_num::expansion::Expansion;

        let f = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let cone = Cone::new(
            f,
            Length::from_mm(1000.0),
            -scx_num::fmath::atan(1000.0),
            Sense::Forward,
        )
        .unwrap();
        let (r, k) = (cone.radius().mm(), cone.slope());
        let surface = Surface::Cone(cone);
        let rho = |v: f64| r + k * v;
        let mut worst: f64 = 0.0;
        let mut checked = 0;
        for i in 0..400 {
            let (v0, v1) = (0.999 + 1e-7 * f64::from(i), 0.9992 + 1e-7 * f64::from(i));
            let ends = [Point3::new(rho(v0), 0.0, v0), Point3::new(rho(v1), 0.0, v1)];
            let p = Point3::new(0.5 * (ends[0].x + ends[1].x), 0.0, 0.5 * (v0 + v1));
            let d = (ends[1] - ends[0]).normalized().unwrap().as_vec();
            let n = Vec3::new(d.z, 0.0, -d.x);
            let y = Vec3::new(0.0, 1.0, 0.0);
            let Some(form) = Form::new(&surface, ends, [y, n], 0.0) else {
                continue;
            };
            let band = form.sheet(0.0).unwrap().p0.hi;
            checked += 1;
            // The exact distance of the ruling's true points `(r + k v, 0, v)` from the plane.
            let exact = |v: f64| {
                let radius = Expansion::of(r).add(&Expansion::of(k).mul(&Expansion::of(v)));
                let x = radius.sub(&Expansion::of(p.x)).mul(&Expansion::of(n.x));
                let z = Expansion::difference(v, p.z).mul(&Expansion::of(n.z));
                x.add(&z).enclosure().mag()
            };
            let truth = exact(v0).max(exact(v1));
            worst = worst.max(truth);
            assert!(
                band >= truth,
                "{i}: band {band} under the exact distance {truth}"
            );
        }
        assert!(checked > 100 && worst > 1e-17, "{checked} {worst}");
    }

    /// PF3412 review: the rounding is at least the coordinates' share `gamma(32) size`, on a
    /// cylinder (`k = 0`, small `r`, where the radius share is nearly nil) and on the cone.
    #[test]
    fn the_slack_keeps_the_coordinate_share() {
        for surface in [rod(1.0, 1.0, 0.0), cone().0] {
            let rev = Revolved::of(&surface).unwrap();
            for size in [1.0, 6.0, 1e3] {
                assert!(slack(&rev, 1.5, 2.0, size) >= gamma(32) * size);
            }
        }
    }
}
