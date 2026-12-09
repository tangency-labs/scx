// Written for solidcorex. Apache-2.0.
//! A touch on a knot corner of both nets (row PF2542): where two NURBS surfaces each have a
//! crease corner, knot lines of multiplicity at least the degree in both directions (C0 in
//! the parameters, a joint such as a face's ruled extension, row PF2409), and the two
//! corners meet, the touch is that corner pair, decided from the knots before any Newton
//! step. Newton reads one quadrant's polynomial per step and lands on a tangency of the
//! extension pieces; the tangency system is not smooth there, so no Krawczyk box proves it.
//!
//! Every certificate here is read from one-sided (per-quadrant) jets. Each net's four
//! quadrants about its corner are polynomial pieces; over a quadrant's uv box the height
//! of the surface over the common tangent plane has its Hessian enclosed
//! ([`height_hessian_over`]), and its gradient at the corner is the one-sided normal's
//! slope. In the plane's coordinates `x` (origin at the point between the corners), along
//! a segment from the origin, the two heights' difference `f` obeys
//!
//! `|f(x)| <= gap + 2 slope |x| + max |x^T (H_A - H_B) x| / 2 + sum k J |x|`,
//!
//! `gap` the corners' distance (with the rounding of the points), `slope` the largest
//! one-sided normal's slope against the frame's normal, the maximum over the pairs of
//! quadrants the segment may lie in (their `H` enclosed), and the sum over the knot lines
//! it may cross: each crossing jumps the height's slope by at most the normals' turn `J`
//! across the line there, enclosed from both pieces' own formulas ([`joint_jump`]), and a
//! segment from the corner crosses a line's half at most `k` times, its degree along the
//! line. An enclosed remainder, not a sampled one. A knot line whose iso-curve has no
//! curvature (a ruling, its second derivative enclosed as zero) is a straight line through
//! the origin, which no such segment crosses; a curved one bends at most `kappa r` (in
//! angle) from its tangent ray within `r`, so only a region within that of the ray may
//! cross it.
//!
//! The bound is anisotropic: the two nets may stay within the resolution of each other
//! along a null direction of `H_A - H_B` (the corner ruling of two tangent walls) far past
//! where they part across it. A region (an unresolved square) is covered by the corner
//! where the bound over all of it, for every pair of quadrants its segments may lie in,
//! is within the resolution. Where it is not proved, the caller keeps the touch's reach
//! cap (the square root of the resolution times the size).
//!
//! How the surfaces meet there: around the corner the plane is cut into sectors by the
//! knot lines' rays of both nets, in each of which one quadrant of each net lies. Along a
//! ray in a sector `f` grows as `d^T (H_A - H_B) d t^2 / 2` (the gap and slope terms
//! are within the resolution); along a knot line both of its quadrants restrict to the
//! same curve, so that leading form is continuous around the circle. Proved positive along
//! one direction and negative along another, `f` changes sign about the corner: branches
//! pass through it, a crossing ([`Contact::Crossing`]). Anything else is left undecided
//! (a definite form refuses as an undecided one does).
//!
//! The branches through a crossing corner run out of it along its arms ([`Arm`], row
//! PF2546): in each sector, the directions where the sector's leading form, read at the
//! corner from the two quadrants' one-sided jets, is zero, kept where they lie inside the
//! sector. An arc the march brings into the corner arrives along the arm nearest its way,
//! with that arm's quadrants' uv velocities: one quadrant's form read for every sector (the
//! smooth node's null directions) gives directions that no branch runs along in the other
//! sectors, and the last span bent to them misses the seeds beside the branch.

use scx_num::extent2d::Extent2d;
use scx_num::fmath::{atan2, hypot};
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::patch::Patch;

use super::{Contact, height_hessian_over};

/// The quadrants' sides about a corner, `u` then `v`.
const SIDES: [[Approach; 2]; 4] = [
    [Approach::Below, Approach::Below],
    [Approach::Below, Approach::Above],
    [Approach::Above, Approach::Below],
    [Approach::Above, Approach::Above],
];

/// The sign a side steps the parameter by.
const fn sign(a: Approach) -> f64 {
    match a {
        Approach::Below => -1.0,
        Approach::Above => 1.0,
    }
}

/// The crease knots of `s` along `axis`: knots of multiplicity at least the degree inside
/// the net's domain (a domain end is no crease).
fn creases(s: &Surface, axis: ParamAxis) -> Vec<f64> {
    let Surface::Nurbs(n) = s else {
        return Vec::new();
    };
    let kv = n.knot_vector(axis);
    let d = kv.domain();
    kv.breakpoints()
        .filter(|&(at, mult)| mult >= kv.degree() && at > d.min() && at < d.max())
        .map(|(at, _)| at)
        .collect()
}

/// The crease corner of `s` in the extent `e` nearest `at`, where its point lies within
/// `near` of `at`.
fn knot_corner(s: &Surface, e: &Extent2d, at: Point3, near: f64) -> Option<Point2> {
    let us = creases(s, ParamAxis::U);
    let vs = creases(s, ParamAxis::V);
    let mut best: Option<(f64, Point2)> = None;
    for &u in &us {
        for &v in &vs {
            let c = Point2::new(u, v);
            if !e.contains_point(c, 0.0) {
                continue;
            }
            let d = (s.point(c) - at).length();
            if d <= near && best.is_none_or(|(b, _)| d < b) {
                best = Some((d, c));
            }
        }
    }
    best.map(|(_, c)| c)
}

/// The corner pair the touch at the square of middle `at` and size `size` is, decided from
/// the knots (module docs): a crease corner of each net within the square (the resolution
/// past it), whose points lie within the resolution of each other.
pub(super) fn corner_pair(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    at: Point3,
    size: f64,
    res: f64,
) -> Option<[Point2; 2]> {
    let near = size + res;
    let ca = knot_corner(a, ae, at, near)?;
    let cb = knot_corner(b, be, at, near)?;
    let (pa, pb) = (a.point(ca), b.point(cb));
    ((pa - pb).length() + rounding(pa, pb) <= res).then_some([ca, cb])
}

/// `uv` is a crease corner of `s`: on a crease knot in both directions.
pub(super) fn is_corner(s: &Surface, uv: Point2) -> bool {
    creases(s, ParamAxis::U).contains(&uv.x) && creases(s, ParamAxis::V).contains(&uv.y)
}

/// The rounding of the points, the march's allowance of `1024 eps` of their size.
fn rounding(pa: Point3, pb: Point3) -> f64 {
    let scale = [pa, pb]
        .iter()
        .map(|q| q.x.abs().max(q.y.abs()).max(q.z.abs()))
        .fold(0.0_f64, f64::max);
    1024.0 * f64::EPSILON * scale
}

/// A direction a branch runs out of a crossing corner along (module docs).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Arm {
    /// Unit, in the common tangent plane, out of the corner.
    pub(crate) d: Vec3,
    /// The quadrant of each net the arm runs into: its sides about the corner, `u` then
    /// `v`, as [`Surface::jet`] reads them.
    pub(crate) sides: [[Approach; 2]; 2],
}

/// One quadrant of a net about its corner.
#[derive(Clone, Copy, Debug)]
struct Quadrant {
    sides: [Approach; 2],
    /// The one-sided partials at the corner.
    su: Vec3,
    sv: Vec3,
    /// The rays of its two knot lines in the plane: the `v`-line (along `su`, stepping `u`
    /// to this side) and the `u`-line (along `sv`).
    rays: [Vec2; 2],
}

/// A curved knot line's half from the corner that segments into a region may cross.
#[derive(Clone, Copy, Debug)]
struct Crossed {
    /// The line is one of constant `u` ([`ParamAxis::U`]) or `v`, at `at`.
    axis: ParamAxis,
    at: f64,
    /// The side of the corner the half runs to, along the line.
    half: Approach,
    /// The uv box of a quadrant beside the half, which holds its part within the reach.
    part: Extent2d,
    /// The most times a segment from the corner crosses it.
    crossings: usize,
}

/// One net about its corner.
#[derive(Clone, Debug)]
struct Net<'s> {
    s: &'s Surface,
    c: Point2,
    quads: Vec<Quadrant>,
}

/// Two nets touching at a corner pair, with the frame of the common tangent plane.
#[derive(Clone, Debug)]
pub(super) struct Corner<'s> {
    nets: [Net<'s>; 2],
    /// `e1, e2, n`.
    frame: [Vec3; 3],
    /// The point between the corners.
    pub(super) point: Point3,
    /// The corners' distance, with the rounding.
    gap: f64,
    /// The largest one-sided normal's slope against `n`.
    slope: f64,
}

impl<'s> Corner<'s> {
    /// The corner pair `c` of `a` and `b`; `None` where a quadrant's normal or partials
    /// cannot be read, or a one-sided normal is not within a right angle of the frame's.
    pub(super) fn new([a, b]: [&'s Surface; 2], [ca, cb]: [Point2; 2]) -> Option<Self> {
        let (pa, pb) = (a.point(ca), b.point(cb));
        let point = pa + (pb - pa) * 0.5;
        let gap = (pa - pb).length() + rounding(pa, pb);
        let j = a.jet::<2>(ca, [Approach::Above; 2]);
        let e1 = Vec3::from(j.get(1, 0)?.normalized()?);
        let n = a.normal(ca, [Approach::Above; 2])?.as_vec();
        let e2 = n.cross(e1);
        let frame = [e1, e2, n];
        let plane = |d: Vec3| Vec2::new(d.dot(e1), d.dot(e2));
        let mut slope = 0.0_f64;
        let mut net = |s: &'s Surface, c: Point2| -> Option<Net<'s>> {
            let mut quads = Vec::new();
            for sides in SIDES {
                let j = s.jet::<2>(c, sides);
                let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
                let nq = s.normal(c, sides)?.as_vec();
                let cos = nq.dot(n);
                if cos.is_nan() || cos <= 0.0 {
                    return None;
                }
                slope = slope.max(nq.cross(n).length() / cos + 16.0 * f64::EPSILON);
                quads.push(Quadrant {
                    sides,
                    su,
                    sv,
                    rays: [plane(su * sign(sides[0])), plane(sv * sign(sides[1]))],
                });
            }
            Some(Net { s, c, quads })
        };
        let nets = [net(a, ca)?, net(b, cb)?];
        Some(Self {
            nets,
            frame,
            point,
            gap,
            slope,
        })
    }

    /// The reach is within the cap of a touch (the square root of the resolution times the
    /// point's size, [`super::touch_end`]'s), and the tangent planes of every quadrant of
    /// both nets part by no more than `res` within it: the test a smooth touch passes, read
    /// one-sided, for a square the bound does not cover.
    pub(super) fn planes_within(&self, reach: f64, res: f64) -> bool {
        let p = self.point;
        let scale = p.x.abs().max(p.y.abs()).max(p.z.abs());
        reach <= (res * scale).sqrt() && self.gap + 2.0 * self.slope * reach <= res
    }

    /// The square of middle `at` and size `size` as a box of the plane's coordinates.
    fn footprint(&self, at: Point3, size: f64) -> [Ivl; 2] {
        let d = at - self.point;
        let [e1, e2, _] = self.frame;
        let (x, y) = (d.dot(e1), d.dot(e2));
        [Ivl::new(x - size, x + size), Ivl::new(y - size, y + size)]
    }

    /// The square of middle `at` and size `size` lies where the two nets are proved
    /// within `res` of each other (module docs).
    pub(super) fn covers(&self, at: Point3, size: f64, res: f64) -> bool {
        let x = self.footprint(at, size);
        self.bound(x, res).is_some_and(|b| b <= res)
    }

    /// The bound on `|f|` over the plane box `x` (module docs); `None` where it is not
    /// proved (a crossed knot line's turn or an enclosure cannot be had).
    fn bound(&self, x: [Ivl; 2], res: f64) -> Option<f64> {
        let r = hypot(x[0].mag(), x[1].mag());
        if !r.is_finite() || r <= 0.0 {
            return None;
        }
        let cone = Cone::of(x);
        let [ha, hb] = [&self.nets[0], &self.nets[1]].map(|net| self.held(net, &cone, r));
        let ((qa, la), (qb, lb)) = (ha?, hb?);
        let mut worst = 0.0_f64;
        for ha in &qa {
            for hb in &qb {
                let m = [ha[0] - hb[0], ha[1] - hb[1], ha[2] - hb[2]];
                let q = m[0] * sq(x[0]) + Ivl::from(2.0) * m[1] * x[0] * x[1] + m[2] * sq(x[1]);
                worst = worst.max(0.5 * q.mag());
            }
        }
        let mut b = self.gap + 2.0 * self.slope * r + worst;
        // Each crossing of a knot line jumps the height's slope by the normals' turn there,
        // which moves `f` by at most that times `|x|`. The turns are read as finely as
        // half the room left under the resolution needs (the bound holds either way).
        let crossings: usize = la.iter().chain(&lb).map(|l| l.crossings).sum();
        if crossings > 0 {
            let room = res - b;
            if room.is_nan() || room <= 0.0 {
                return None;
            }
            let want = room / (2.0 * crossings as f64 * r);
            for (net, lines) in [(&self.nets[0], &la), (&self.nets[1], &lb)] {
                for l in lines {
                    let turn = joint_jump(net.s, l.axis, l.at, l.part, want)?;
                    b += l.crossings as f64 * turn * r;
                }
            }
        }
        b.is_finite().then_some(b)
    }

    /// The Hessians of `net`'s quadrants that segments into `cone` may lie in, over their
    /// boxes of reach `r`, and the curved knot lines (halves from the corner) such a
    /// segment may cross; `None` where an enclosure fails.
    ///
    /// A segment from the corner crosses a half no more often than its degree along the
    /// line: the half's distance from the segment's line is a polynomial of that degree in
    /// the line's parameter (the net's homogeneous coordinates for a rational one), with a
    /// root at the corner.
    fn held(&self, net: &Net<'_>, cone: &Cone, r: f64) -> Option<(Vec<[Ivl; 3]>, Vec<Crossed>)> {
        let Surface::Nurbs(n) = net.s else {
            return None;
        };
        let mut near = [false; 4];
        let mut lines: Vec<Crossed> = Vec::new();
        for (q, held) in net.quads.iter().zip(near.iter_mut()) {
            *held = cone.meets_sector(q.rays);
            for (k, ray) in q.rays.iter().enumerate() {
                let bend = bend(net, q, k, r)?;
                if bend <= 0.0 || !cone.near(*ray, bend) {
                    continue;
                }
                *held = true;
                // Ray 0 is the line of constant `v` (stepping `u` to this quadrant's side),
                // ray 1 the line of constant `u`.
                let (axis, at, along, half) = if k == 0 {
                    (ParamAxis::V, net.c.y, ParamAxis::U, q.sides[0])
                } else {
                    (ParamAxis::U, net.c.x, ParamAxis::V, q.sides[1])
                };
                if lines.iter().any(|l| l.axis == axis && l.half == half) {
                    continue;
                }
                lines.push(Crossed {
                    axis,
                    at,
                    half,
                    part: quadrant_box(net, q, r)?,
                    crossings: n.knot_vector(along).degree(),
                });
            }
        }
        let mut out = Vec::new();
        for (q, held) in net.quads.iter().zip(near) {
            if held {
                out.push(height_hessian_over(
                    net.s,
                    quadrant_box(net, q, r)?,
                    self.frame,
                )?);
            }
        }
        (!out.is_empty()).then_some((out, lines))
    }

    /// The sectors the knot lines' rays of both nets cut the plane into, by angle: each
    /// with its bounding rays (unit), its angle from the first and its bisector. A sector
    /// of no width (two nets' rays along one line) or of a half turn or more is left out.
    fn sectors(&self) -> Vec<Sector> {
        let mut rays: Vec<Vec2> = self
            .nets
            .iter()
            .flat_map(|n| n.quads.iter().flat_map(|q| q.rays))
            .filter_map(|v| v.normalized().map(UnitVec2::as_vec))
            .collect();
        rays.sort_by(|p, q| atan2(p.y, p.x).total_cmp(&atan2(q.y, q.x)));
        let mut out = Vec::new();
        for (i, &lo) in rays.iter().enumerate() {
            let Some(&hi) = rays.get((i + 1) % rays.len()) else {
                continue;
            };
            let (t0, t1) = (atan2(lo.y, lo.x), atan2(hi.y, hi.x));
            let mut span = t1 - t0;
            if span <= 0.0 {
                span += 2.0 * core::f64::consts::PI;
            }
            if span <= 1e-9 || span >= core::f64::consts::PI {
                continue;
            }
            // The bisector, the sector being less than a half turn.
            let Some(mid) = (lo + hi).normalized().map(UnitVec2::as_vec) else {
                continue;
            };
            out.push(Sector {
                lo,
                hi,
                from: t0,
                span,
                mid,
            });
        }
        out
    }

    /// The quadrant of `net` the sector of bisector `mid` lies in.
    fn quadrant_in<'n>(net: &'n Net<'_>, mid: Vec2) -> Option<&'n Quadrant> {
        let sector = Cone::ray(mid);
        net.quads.iter().find(|q| sector.meets_sector(q.rays))
    }

    /// How the surfaces meet at the corner (module docs), over the quadrants' boxes of
    /// reach `r`.
    pub(super) fn contact(&self, r: f64) -> Contact {
        let (mut pos, mut neg) = (false, false);
        for sc in self.sectors() {
            let pick = |net: &Net<'_>| -> Option<[Ivl; 3]> {
                let q = Self::quadrant_in(net, sc.mid)?;
                height_hessian_over(net.s, quadrant_box(net, q, r)?, self.frame)
            };
            let (Some(ha), Some(hb)) = (pick(&self.nets[0]), pick(&self.nets[1])) else {
                return Contact::Undecided;
            };
            let mm = [ha[0] - hb[0], ha[1] - hb[1], ha[2] - hb[2]];
            for d in [sc.lo, sc.mid, sc.hi] {
                let (x, y) = (Ivl::from(d.x), Ivl::from(d.y));
                let q = mm[0] * x * x + Ivl::from(2.0) * mm[1] * x * y + mm[2] * y * y;
                pos |= q.lo > 0.0;
                neg |= q.hi < 0.0;
            }
        }
        if pos && neg {
            Contact::Crossing
        } else {
            Contact::Undecided
        }
    }

    /// The arms out of the corner (module docs): per sector, the zeros of its leading form
    /// `d^T (H_A - H_B) d` read at the corner from the sector's quadrants
    /// ([`hessian_at`]), kept where they lie inside the sector (to [`ARM_SLACK`] of its
    /// rays: a zero on a knot line's ray is the same arm read from the sectors either side),
    /// one arm per direction. An estimate, as the march's predictor is: the spans the arcs
    /// make along them are proved, not the directions.
    pub(super) fn arms(&self) -> Vec<Arm> {
        let [e1, e2, _] = self.frame;
        let mut out: Vec<Arm> = Vec::new();
        for sc in self.sectors() {
            let (Some(qa), Some(qb)) = (
                Self::quadrant_in(&self.nets[0], sc.mid),
                Self::quadrant_in(&self.nets[1], sc.mid),
            ) else {
                continue;
            };
            let (Some(ha), Some(hb)) = (
                hessian_at(self.nets[0].s, self.nets[0].c, qa.sides, self.frame),
                hessian_at(self.nets[1].s, self.nets[1].c, qb.sides, self.frame),
            ) else {
                continue;
            };
            let m = [ha[0] - hb[0], ha[1] - hb[1], ha[2] - hb[2]];
            for (x, y) in zeros(m) {
                let off = (atan2(y, x) - sc.from).rem_euclid(2.0 * core::f64::consts::PI);
                let inside =
                    off <= sc.span + ARM_SLACK || off >= 2.0 * core::f64::consts::PI - ARM_SLACK;
                let d = e1 * x + e2 * y;
                if inside
                    && !out
                        .iter()
                        .any(|a| a.d.dot(d) >= 1.0 - ARM_SLACK * ARM_SLACK)
                {
                    out.push(Arm {
                        d,
                        sides: [qa.sides, qb.sides],
                    });
                }
            }
        }
        out
    }
}

/// How far past a sector's rays, in angle, a zero of its form is still read as its arm
/// ([`Corner::arms`]): the rounding of the angles, where a zero lies on a ray.
const ARM_SLACK: f64 = 1e-9;

/// A sector about the corner ([`Corner::sectors`]).
#[derive(Clone, Copy, Debug)]
struct Sector {
    lo: Vec2,
    hi: Vec2,
    /// The angle of `lo`.
    from: f64,
    /// The angle from `lo` to `hi`.
    span: f64,
    /// The bisector.
    mid: Vec2,
}

/// The unit directions `(x, y)` where `m0 x^2 + 2 m1 x y + m2 y^2` is zero, each both ways;
/// none where the form is definite or zero.
fn zeros([m0, m1, m2]: [f64; 3]) -> Vec<(f64, f64)> {
    let disc = m1 * m1 - m0 * m2;
    if disc.is_nan() || disc <= 0.0 {
        return Vec::new();
    }
    let r = disc.sqrt();
    // The stable pair of roots: `q` and the product's quotient.
    let q = -(m1 + if m1 < 0.0 { -r } else { r });
    let dirs = if m0.abs() >= m2.abs() {
        // m0 x^2 + 2 m1 x + m2 = 0 with y = 1.
        [(q / m0, 1.0), (m2 / q, 1.0)]
    } else {
        // m0 + 2 m1 y + m2 y^2 = 0 with x = 1.
        [(1.0, q / m2), (1.0, m0 / q)]
    };
    let mut out = Vec::new();
    for (x, y) in dirs {
        let l = hypot(x, y);
        if l.is_finite() && l > 0.0 {
            out.push((x / l, y / l));
            out.push((-x / l, -y / l));
        }
    }
    out
}

/// The Hessian `[h_11, h_12, h_22]` of `s`'s height along `n` over the plane of `e1, e2`
/// at `c`, from the one-sided partials of the quadrant `sides` there (the point value of
/// [`height_hessian_over`]'s enclosure); `None` where the partials cannot be read or the
/// plane's coordinates are no chart there.
fn hessian_at(
    s: &Surface,
    c: Point2,
    sides: [Approach; 2],
    [e1, e2, n]: [Vec3; 3],
) -> Option<[f64; 3]> {
    let j = s.jet::<2>(c, sides);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let (suu, suv, svv) = (j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?);
    let (a11, a12, a21, a22) = (su.dot(e1), su.dot(e2), sv.dot(e1), sv.dot(e2));
    let det = a11 * a22 - a12 * a21;
    if det.is_nan() || det == 0.0 {
        return None;
    }
    let inv = [a22 / det, -a12 / det, -a21 / det, a11 / det];
    let (gu, gv) = (su.dot(n), sv.dot(n));
    let y1 = inv[0] * gu + inv[1] * gv;
    let y2 = inv[2] * gu + inv[3] * gv;
    let sec = |d: Vec3| d.dot(n) - y1 * d.dot(e1) - y2 * d.dot(e2);
    let (q11, q12, q22) = (sec(suu), sec(suv), sec(svv));
    let (b11, b12, b21, b22) = (inv[0], inv[1], inv[2], inv[3]);
    let row = |p: f64, q: f64| [p * q11 + q * q12, p * q12 + q * q22];
    let (r1, r2) = (row(b11, b12), row(b21, b22));
    let h = [
        r1[0] * b11 + r1[1] * b12,
        r1[0] * b21 + r1[1] * b22,
        r2[0] * b21 + r2[1] * b22,
    ];
    h.iter().all(|x| x.is_finite()).then_some(h)
}

/// How far, in angle, the knot line of ray `k` of quadrant `q` bends from its ray
/// within `r`: zero for a straight one (its iso-curve's second derivative enclosed as
/// zero), else `kappa r` from its curvature's enclosure; `None` where the enclosure
/// fails.
fn bend(net: &Net<'_>, q: &Quadrant, k: usize, r: f64) -> Option<f64> {
    let b = quadrant_box(net, q, r)?;
    let c = net.c;
    // Ray 0 runs along `u` (the `v`-line), ray 1 along `v`.
    let line = if k == 0 {
        Extent2d::from_bounds(b.x_min(), c.y, b.x_max(), c.y)?
    } else {
        Extent2d::from_bounds(c.x, b.y_min(), c.x, b.y_max())?
    };
    let j = net.s.jet_over(line)?;
    let (d1, d2) = if k == 0 { (j.su, j.suu) } else { (j.sv, j.svv) };
    let zero = |v: Ivl| v.lo == 0.0 && v.hi == 0.0;
    if zero(d2.x) && zero(d2.y) && zero(d2.z) {
        return Some(0.0);
    }
    let cross = d2.cross(d1);
    let num = len3(cross.x.mag(), cross.y.mag(), cross.z.mag());
    let speed = |v: Ivl| {
        if v.lo > 0.0 || v.hi < 0.0 {
            v.lo.abs().min(v.hi.abs())
        } else {
            0.0
        }
    };
    let lo = len3(speed(d1.x), speed(d1.y), speed(d1.z));
    if lo.is_nan() || lo <= 0.0 {
        return None;
    }
    let kappa = num / (lo * lo * lo);
    let bend = kappa * r;
    bend.is_finite().then_some(bend)
}

/// The most pieces [`joint_jump`] cuts a knot line's part into.
const JOINT_PIECES: usize = 1024;

/// The most the normal turns across the crease knot line `at` of `s` along `axis` (a line
/// of constant `u` for [`ParamAxis::U`]) over its part in the uv box `bx`, enclosed; `None`
/// where it cannot be. Over a piece of the line the normals of the pieces below and above
/// it, `S_u x S_v` from each one's own formula ([`Patch::at_from`]), are enclosed: the turn
/// is at most `|n- x n+| / (|n-| |n+|)` over the piece. A piece whose bound is above
/// `want` is halved, up to [`JOINT_PIECES`] pieces in all, so the answer is the largest
/// piece's bound then (`want` or below where it is met). A joint that is G1 to within the
/// resolution (a face's tangent extension, PF2409, fitted: its control legs need not be
/// collinear) turns by the enclosures' width. A part of the line that crosses a knot
/// across it is not enclosed (`None`).
fn joint_jump(s: &Surface, axis: ParamAxis, at: f64, bx: Extent2d, want: f64) -> Option<f64> {
    let Surface::Nurbs(n) = s else {
        return None;
    };
    let (lo, hi, other) = match axis {
        ParamAxis::U => (bx.y_min(), bx.y_max(), ParamAxis::V),
        ParamAxis::V => (bx.x_min(), bx.x_max(), ParamAxis::U),
    };
    if n.knot_vector(other)
        .breakpoints()
        .any(|(k, _)| lo < k && k < hi)
    {
        return None;
    }
    let low = |v: Ivl| {
        if v.lo > 0.0 || v.hi < 0.0 {
            v.lo.abs().min(v.hi.abs())
        } else {
            0.0
        }
    };
    let least = |x: Vec3<Ivl>| len3(low(x.x), low(x.y), low(x.z));
    let most = |x: Vec3<Ivl>| len3(x.x.mag(), x.y.mag(), x.z.mag());
    let turn = |t0: f64, t1: f64| -> Option<f64> {
        let (m, u, v, sides) = match axis {
            ParamAxis::U => (
                Point2::new(at, t0),
                Ivl::from(at),
                Ivl::new(t0, t1),
                [[Approach::Below, Approach::Above], [Approach::Above; 2]],
            ),
            ParamAxis::V => (
                Point2::new(t0, at),
                Ivl::new(t0, t1),
                Ivl::from(at),
                [[Approach::Above, Approach::Below], [Approach::Above; 2]],
            ),
        };
        let [below, above] = sides.map(|sd| {
            let j = Patch::at_from(s, m, sd)?.jet(u, v)?;
            Some(j.su.cross(j.sv))
        });
        let (nb, na) = (below?, above?);
        let den = least(nb) * least(na);
        let t = most(nb.cross(na)) / den;
        (den > 0.0 && t.is_finite()).then_some(t)
    };
    // Pieces still to read, and the count made: a piece over `want` is halved while the
    // count allows, else its bound stands.
    let mut stack = vec![(lo, hi)];
    let mut made = 1;
    let mut jump = 0.0_f64;
    while let Some((t0, t1)) = stack.pop() {
        let t = turn(t0, t1)?;
        let m = 0.5 * (t0 + t1);
        if t > want && made < JOINT_PIECES && t0 < m && m < t1 {
            stack.push((m, t1));
            stack.push((t0, m));
            made += 1;
        } else {
            jump = jump.max(t);
        }
    }
    Some(jump)
}

/// The length of `(a, b, c)`.
fn len3(a: f64, b: f64, c: f64) -> f64 {
    hypot(hypot(a, b), c)
}

/// The square of an interval, never below zero.
fn sq(x: Ivl) -> Ivl {
    if x.lo <= 0.0 && x.hi >= 0.0 {
        Ivl::new(0.0, x.mag() * x.mag())
    } else {
        x * x
    }
}

/// The uv box of quadrant `q` of `net` that holds every point of the surface within `r` of
/// the corner, as [`super::ball_box`] reads it but from the quadrant's one-sided first
/// form and on its side only, cut to the net's domain.
fn quadrant_box(net: &Net<'_>, q: &Quadrant, r: f64) -> Option<Extent2d> {
    let (g11, g12, g22) = (q.su.dot(q.su), q.su.dot(q.sv), q.sv.dot(q.sv));
    let det = g11 * g22 - g12 * g12;
    if det.is_nan() || det <= 0.0 {
        return None;
    }
    let (wu, wv) = (2.0 * r * (g22 / det).sqrt(), 2.0 * r * (g11 / det).sqrt());
    if !(wu.is_finite() && wv.is_finite()) {
        return None;
    }
    let c = net.c;
    let (u0, u1) = match q.sides[0] {
        Approach::Below => (c.x - wu, c.x),
        Approach::Above => (c.x, c.x + wu),
    };
    let (v0, v1) = match q.sides[1] {
        Approach::Below => (c.y - wv, c.y),
        Approach::Above => (c.y, c.y + wv),
    };
    let Surface::Nurbs(n) = net.s else {
        return None;
    };
    let (du, dv) = (
        n.knot_vector(ParamAxis::U).domain(),
        n.knot_vector(ParamAxis::V).domain(),
    );
    Extent2d::from_bounds(
        u0.max(du.min()),
        v0.max(dv.min()),
        u1.min(du.max()),
        v1.min(dv.max()),
    )
}

/// The directions of a plane box's points from the origin: all of them where the box holds
/// the origin, else the cone between its two extreme corners.
#[derive(Clone, Copy, Debug)]
enum Cone {
    All,
    Between(Vec2, Vec2),
}

impl Cone {
    fn of(x: [Ivl; 2]) -> Self {
        if x[0].lo <= 0.0 && x[0].hi >= 0.0 && x[1].lo <= 0.0 && x[1].hi >= 0.0 {
            return Self::All;
        }
        let m = Vec2::new(x[0].mid(), x[1].mid());
        let corners = [
            Vec2::new(x[0].lo, x[1].lo),
            Vec2::new(x[0].lo, x[1].hi),
            Vec2::new(x[0].hi, x[1].lo),
            Vec2::new(x[0].hi, x[1].hi),
        ];
        let angle = |c: Vec2| atan2(m.x * c.y - m.y * c.x, m.dot(c));
        let (mut lo, mut hi) = (corners[0], corners[0]);
        for c in corners {
            if angle(c) < angle(lo) {
                lo = c;
            }
            if angle(c) > angle(hi) {
                hi = c;
            }
        }
        Self::Between(lo, hi)
    }

    const fn ray(d: Vec2) -> Self {
        Self::Between(d, d)
    }

    /// The cone meets the closed sector between the rays `s` (less than a half turn).
    fn meets_sector(&self, s: [Vec2; 2]) -> bool {
        let Self::Between(c0, c1) = *self else {
            return true;
        };
        let inside = |a: Vec2, b: Vec2, v: Vec2| {
            let turn = cross(a, b);
            let tol = 1e-12 * a.length() * b.length() * v.length();
            // A sector of less than a half turn: its directions lie on its bisector's side.
            let (Some(ua), Some(ub)) = (a.normalized(), b.normalized()) else {
                return false;
            };
            if (ua.as_vec() + ub.as_vec()).dot(v) <= 0.0 {
                return false;
            }
            if turn >= 0.0 {
                cross(a, v) >= -tol && cross(v, b) >= -tol
            } else {
                cross(a, v) <= tol && cross(v, b) <= tol
            }
        };
        inside(s[0], s[1], c0)
            || inside(s[0], s[1], c1)
            || inside(c0, c1, s[0])
            || inside(c0, c1, s[1])
    }

    /// The ray `d` lies within the angle `bend` of the cone.
    fn near(&self, d: Vec2, bend: f64) -> bool {
        let Self::Between(c0, c1) = *self else {
            return true;
        };
        if bend >= 0.5 * core::f64::consts::PI {
            return true;
        }
        let angle = |a: Vec2, b: Vec2| atan2(cross(a, b), a.dot(b)).abs();
        let within = Self::Between(c0, c1).meets_sector([d, d]);
        within || angle(c0, d) <= bend || angle(c1, d) <= bend
    }
}

/// The plane cross product.
fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}
