// Written for solidcorex. Apache-2.0.
//! A lower bound on the gap between two parts of surfaces of revolution about one axis,
//! from their profiles (research 74, §48f).
//!
//! The map `p -> (rho, z)` that sends a point to its distance from a line and its height
//! along it is 1-Lipschitz (`|d rho|` is at most the move across the line, `|d z|` the move
//! along it), so two points are at least as far apart as their images in the half-plane.
//! A cone or cylinder cell, a circle's piece, and a plane cell square to the axis each map
//! into a segment of that half-plane (a sphere into a circle about a point of the axis), so
//! the gap between two parts sharing an axis is at least the gap between their profiles:
//! exactly the gap when the nearest points form a whole circle, as for a frustum standing
//! off its countersink, where the parts' boxes and ranges close only as the cells shrink.
//! Parts on two axes that nearly agree are mapped onto one of them, less how far the two
//! maps differ over the part's box. A line's piece maps about any axis to within its
//! distance from the plane through the axis parallel to it of a segment (exactly onto it
//! for a seam generator), and a circle's piece also lies on the sphere about its centre
//! through it, which pairs it with parts on other axes.
//!
//! A plane cell that may reach past its face's boundary maps no farther in or out than the
//! face itself does: the reach of the face's boundary from the axis's foot bounds it (the
//! nearest only when the foot is off the face). Without this a cell straddling a round edge
//! the nearest points run along, the rim of a countersink's seat, would close only as cells
//! shrink along the edge.

use scx_brep::{Face, UseGeom, UvSide};
use scx_curve::{Curve, Curve2};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Part, Piece, ROUND, off_line};

/// A point of the half-plane: distance from the axis, height along it.
type Rz = (f64, f64);

/// What a part maps to about an axis.
#[derive(Clone, Copy)]
enum Turn<'a> {
    /// A segment of the half-plane about the line through `o` along the unit `d`: a cone
    /// or cylinder cell (along a generator) or a circle's piece (a point).
    Axial { o: Point3, d: Vec3, seg: [Rz; 2] },
    /// A sphere cell about centre `c` of radius `r`: about any axis, the circle of radius
    /// `r` about the foot of `c`.
    Ball { c: Point3, r: f64 },
    /// A plane cell: the plane's origin `o`, its unit axes `x`, `y` and normal `n`, and the
    /// cell's uv box (the plane is `o + u x + v y`); `rim` its face when the cell may reach
    /// past the face's boundary.
    Flat {
        o: Point3,
        x: Vec3,
        y: Vec3,
        n: Vec3,
        uv: Extent2d,
        rim: Option<Face<'a>>,
    },
    /// A line's piece, from `p0` to `p1`.
    Line { p0: Point3, p1: Point3 },
}

/// The profiles of `part`: none for a node, a piece of a curve other than a line or a
/// circle, and a cell of another surface; two for a circle's piece (about its axis, and on
/// the sphere about its centre).
fn turns<'a>(part: &Part<'a>) -> [Option<Turn<'a>>; 2] {
    match part {
        Part::Piece(Piece {
            span: Some((Curve::Circle(k), _, _)),
            ..
        }) => {
            let (c, r) = (k.frame().origin(), k.radius().mm());
            [
                Some(Turn::Axial {
                    o: c,
                    d: k.frame().z().as_vec(),
                    seg: [(r, 0.0); 2],
                }),
                Some(Turn::Ball { c, r }),
            ]
        }
        Part::Piece(Piece {
            span: Some((Curve::Line(k), t0, t1)),
            ..
        }) => [
            Some(Turn::Line {
                p0: k.point(*t0),
                p1: k.point(*t1),
            }),
            None,
        ],
        _ => [turn(part), None],
    }
}

/// The one profile of a cell, `None` for a node, a piece and a cell of a surface other
/// than a plane, sphere, cylinder or cone (the cone's away from its apex).
fn turn<'a>(part: &Part<'a>) -> Option<Turn<'a>> {
    match part {
        Part::Node(_) | Part::Piece(_) => None,
        Part::Cell(c) => {
            let s = c.face.surface();
            let (lo, hi) = (c.uv.min(), c.uv.max());
            let ends = |o: Point3, d: Vec3| {
                // a generator at the cell's middle u: every u gives the same profile
                let u = 0.5 * (lo.x + hi.x);
                [lo.y, hi.y].map(|v| {
                    let p = s.point(Point2::new(u, v));
                    (off_line(p, o, d), d.dot(p - o))
                })
            };
            match s {
                Surface::Cylinder(k) => {
                    let (o, d) = (k.frame().origin(), k.frame().z().as_vec());
                    Some(Turn::Axial {
                        o,
                        d,
                        seg: ends(o, d),
                    })
                }
                Surface::Cone(k) => {
                    // the generator is straight in the half-plane while it keeps to one side
                    // of the apex: the radius `r + tan(half-angle) v` keeps its sign
                    let slope = fmath::tan(k.half_angle());
                    let r = k.radius().mm();
                    if r + slope * lo.y < 0.0 || r + slope * hi.y < 0.0 {
                        return None;
                    }
                    let (o, d) = (k.frame().origin(), k.frame().z().as_vec());
                    Some(Turn::Axial {
                        o,
                        d,
                        seg: ends(o, d),
                    })
                }
                Surface::Sphere(k) => Some(Turn::Ball {
                    c: k.frame().origin(),
                    r: k.radius().mm(),
                }),
                Surface::Plane(k) => {
                    let f = k.frame();
                    Some(Turn::Flat {
                        o: f.origin(),
                        x: f.x().as_vec(),
                        y: f.y().as_vec(),
                        n: f.z().as_vec(),
                        uv: c.uv,
                        rim: (c.side != UvSide::Inside).then_some(c.face),
                    })
                }
                _ => None,
            }
        }
    }
}

/// A lower bound on the gap between a point of `a` and one of `b` from their profiles
/// about a shared axis (see the module note), before rounding, `ba` and `bb` their boxes;
/// `None` when the parts have no profiles that pair.
pub(super) fn profile_gap(a: &Part<'_>, ba: &Extent3d, b: &Part<'_>, bb: &Extent3d) -> Option<f64> {
    let ta = turns(a);
    ta[0]?;
    let tb = turns(b);
    let mut best: Option<f64> = None;
    for x in ta.into_iter().flatten() {
        for y in tb.into_iter().flatten() {
            if let Some(g) = pair_gap(x, ba, y, bb) {
                best = Some(best.map_or(g, |m| m.max(g)));
            }
        }
    }
    best
}

/// The gap between profile `x` of a part in box `bx` and `y` of one in `by`.
fn pair_gap(x: Turn<'_>, bx: &Extent3d, y: Turn<'_>, by: &Extent3d) -> Option<f64> {
    match (x, y) {
        (Turn::Axial { .. }, Turn::Axial { .. }) => {
            let one = axial_gap(x, y, by);
            let other = axial_gap(y, x, bx);
            let shared = match (one, other) {
                (Some(p), Some(q)) => Some(p.max(q)),
                (p, q) => p.or(q),
            };
            max_of(shared, tube_gap(x, y))
        }
        (Turn::Axial { .. }, Turn::Ball { .. }) => max_of(axial_gap(x, y, by), tube_gap(x, y)),
        (Turn::Ball { .. }, Turn::Axial { .. }) => max_of(axial_gap(y, x, bx), tube_gap(x, y)),
        (Turn::Axial { .. }, Turn::Flat { o, n, .. }) => {
            max_of(axial_gap(x, y, by), flat_tube_gap(x, o, n))
        }
        (Turn::Flat { o, n, .. }, Turn::Axial { .. }) => {
            max_of(axial_gap(y, x, bx), flat_tube_gap(y, o, n))
        }
        (Turn::Axial { .. }, Turn::Line { p0, p1 }) => {
            max_of(axial_gap(x, y, by), line_tube_gap(x, p0, p1))
        }
        (Turn::Line { p0, p1 }, Turn::Axial { .. }) => {
            max_of(axial_gap(y, x, bx), line_tube_gap(y, p0, p1))
        }
        (Turn::Flat { n: na, o: oa, .. }, Turn::Flat { n: nb, o: ob, .. }) => {
            flat_gap(na, oa, nb, ob, by)
        }
        (Turn::Ball { c: ca, r: ra }, Turn::Ball { c: cb, r: rb }) => {
            // two points on spheres are at least the centres' distance less both radii
            // apart, and at least the radii's difference less it
            let d = (ca - cb).length();
            let mag = ca.to_vec().max_dimension() + cb.to_vec().max_dimension() + ra + rb;
            Some((d - ra - rb).max((ra - rb).abs() - d) - 16.0 * ROUND * mag)
        }
        (Turn::Ball { c, r }, Turn::Line { p0, p1 })
        | (Turn::Line { p0, p1 }, Turn::Ball { c, r }) => {
            let near = (c - closest_on(p0, p1, c)).length();
            let far = (p0 - c).length().max((p1 - c).length());
            let g = if near > r {
                near - r
            } else if far < r {
                r - far
            } else {
                0.0
            };
            let mag = c.to_vec().max_dimension() + seg3_mag(p0, p1) + r;
            Some(g - 16.0 * ROUND * mag)
        }
        (
            Turn::Ball { c, r },
            Turn::Flat {
                o,
                x,
                y,
                n,
                uv,
                rim,
            },
        )
        | (
            Turn::Flat {
                o,
                x,
                y,
                n,
                uv,
                rim,
            },
            Turn::Ball { c, r },
        ) => {
            // a point of the plane `w` across from the centre's foot is `sqrt(w^2 + h^2)`
            // from the centre, `h` the centre's height over the plane
            let h = n.dot(c - o);
            let (fu, fv) = (x.dot(c - o), y.dot(c - o));
            let (near, far) = flat_span(uv, rim, Point2::new(fu, fv));
            let g = (norm(near, h) - r).max(r - norm(far, h));
            let mag = c.to_vec().max_dimension() + o.to_vec().max_dimension() + r;
            Some(g - 16.0 * ROUND * (mag + fu.abs() + fv.abs() + far))
        }
        (Turn::Flat { o, n, .. }, Turn::Line { p0, p1 })
        | (Turn::Line { p0, p1 }, Turn::Flat { o, n, .. }) => {
            let (h0, h1) = (n.dot(p0 - o), n.dot(p1 - o));
            let g = if h0 * h1 > 0.0 {
                h0.abs().min(h1.abs())
            } else {
                0.0
            };
            let mag = o.to_vec().max_dimension() + seg3_mag(p0, p1);
            Some(g - 16.0 * ROUND * mag)
        }
        (Turn::Line { p0: a0, p1: a1 }, Turn::Line { p0: b0, p1: b1 }) => {
            let mag = seg3_mag(a0, a1) + seg3_mag(b0, b1);
            Some(seg3_gap(a0, a1, b0, b1) - 16.0 * ROUND * mag)
        }
    }
}

/// The larger of two optional bounds.
fn max_of(p: Option<f64>, q: Option<f64>) -> Option<f64> {
    match (p, q) {
        (Some(p), Some(q)) => Some(p.max(q)),
        (p, q) => p.or(q),
    }
}

/// The tube a profile lies in: a segment of its axis and a radius no point of the part is
/// farther from it. An axial profile `(rho, z)` from `(rho0, z0)` to `(rho1, z1)` is linear,
/// so each of its points is over the axis between heights `z0` and `z1` and at most the
/// larger `rho` from it; a ball is its centre and radius. `None` for other profiles.
fn tube(t: Turn<'_>) -> Option<(Point3, Point3, f64)> {
    match t {
        Turn::Axial {
            o,
            d,
            seg: [(r0, z0), (r1, z1)],
        } => Some((o + d * z0, o + d * z1, r0.max(r1))),
        Turn::Ball { c, r } => Some((c, c, r)),
        _ => None,
    }
}

/// A lower bound on the gap between two parts on round surfaces about different axes or
/// centres (PF2393): a point of each lies within its tube's radius of its axis segment
/// ([`tube`]), so the points are at least the segments' distance less both radii apart.
/// The segments' distance is bounded below by projecting both along one segment's
/// direction (a 1-Lipschitz map that takes that segment to a point), the larger of the two
/// ways. Exact, to rounding, for two parallel cylinders whose nearest points lie across
/// both axes, where a part's box and range close only in second order as cells shrink and
/// the nearest points form a whole line: two holes side by side.
fn tube_gap(x: Turn<'_>, y: Turn<'_>) -> Option<f64> {
    let (a0, a1, ra) = tube(x)?;
    let (b0, b1, rb) = tube(y)?;
    let g = flat_seg_gap(a0, a1, b0, b1).max(flat_seg_gap(b0, b1, a0, a1));
    let mag = seg3_mag(a0, a1) + seg3_mag(b0, b1) + ra + rb;
    Some(g - ra - rb - 16.0 * ROUND * mag)
}

/// A lower bound on the gap between a part on a round surface and the points of the plane
/// through `o` with unit normal `n` (PF2425): a point of the part lies within its tube's
/// radius of its axis segment ([`tube`]), whose height over the plane is linear along it,
/// so where both ends are on one side the part is at least the nearer end's height less the
/// radius from the plane. Exact, to rounding, for a cylinder whose axis is parallel to the
/// plane, the nearest points a whole line: a hole beside a plate's side, where the axial
/// bound ([`axial_gap`], for planes square to the axis) gives nothing and a part's box and
/// range close only in second order as cells shrink.
fn flat_tube_gap(t: Turn<'_>, o: Point3, n: Vec3) -> Option<f64> {
    let (a0, a1, r) = tube(t)?;
    let (h0, h1) = (n.dot(a0 - o), n.dot(a1 - o));
    // both ends strictly on one side (a NaN is neither)
    if (h0 * h1).partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let mag = o.to_vec().max_dimension() + seg3_mag(a0, a1) + r;
    Some(h0.abs().min(h1.abs()) - r - 16.0 * ROUND * mag)
}

/// A lower bound on the gap between a part on a round surface and the line's piece from
/// `p0` to `p1` (PF2425): the segments' distance less the tube's radius, as [`tube_gap`]
/// with a tube of no radius about the piece. Exact, to rounding, for a cylinder and a
/// straight edge square to its axis, as a plate's edge beside a hole, where the axial
/// bound keeps only the edge's chord in the half-plane.
fn line_tube_gap(t: Turn<'_>, p0: Point3, p1: Point3) -> Option<f64> {
    let (a0, a1, r) = tube(t)?;
    let g = flat_seg_gap(a0, a1, p0, p1).max(flat_seg_gap(p0, p1, a0, a1));
    let mag = seg3_mag(a0, a1) + seg3_mag(p0, p1) + r;
    Some(g - r - 16.0 * ROUND * mag)
}

/// A lower bound on the distance between the segments `a0 a1` and `b0 b1`: seen along
/// `a1 - a0` (the plane square to it), `a` is a point and `b` a segment; a point when the
/// first segment has no length.
fn flat_seg_gap(a0: Point3, a1: Point3, b0: Point3, b1: Point3) -> f64 {
    let u = a1 - a0;
    let len = u.length();
    if !(len > 0.0 && len.is_finite()) {
        return (a0 - closest_on(b0, b1, a0)).length();
    }
    let u = u * (1.0 / len);
    let flat = |p: Point3| p - u * u.dot(p - a0);
    let (q0, q1) = (flat(b0), flat(b1));
    (a0 - closest_on(q0, q1, a0)).length()
}

/// The gap from the profile `axial` (a [`Turn::Axial`]) to the part `other` in box `bx`,
/// seen about `axial`'s axis.
fn axial_gap(axial: Turn<'_>, other: Turn<'_>, bx: &Extent3d) -> Option<f64> {
    let Turn::Axial { o, d, seg } = axial else {
        return None;
    };
    let mag = o.to_vec().max_dimension() + scale(bx) + seg_mag(seg);
    let g = match other {
        Turn::Axial {
            o: o2,
            d: d2,
            seg: s2,
        } => {
            let sigma = sign(d.dot(d2))?;
            let tilt = (d - d2 * sigma).length();
            let off = d.dot(o2 - o);
            // across: the distance from a point to one axis differs from that to the other
            // by at most the distance from its foot on either axis to the other axis, which
            // is convex along the axis, so greatest at an end of the box's span
            let spread = |p: Point3, e: Vec3, q: Point3, f: Vec3| {
                let [t0, t1] = bx.span_along(p, e);
                off_line(p + e * t0, q, f).max(off_line(p + e * t1, q, f))
            };
            let across = spread(o2, d2, o, d).max(spread(o, d, o2, d2));
            // along: `d . (q - o)` less `sigma d2 . (q - o2) + off` is `(d - sigma d2) . (q - o2)`
            let along = tilt * bx.max_distance_to_point(o2);
            let mapped = s2.map(|(r, z)| (r, sigma * z + off));
            seg_gap(seg, mapped) - across - along
        }
        Turn::Ball { c, r } => {
            // the sphere moved onto the axis by the distance from its centre to the axis
            let zc = d.dot(c - o);
            circle_gap(seg, (0.0, zc), r) - off_line(c, o, d)
        }
        Turn::Flat {
            o: p,
            x,
            y,
            n,
            uv,
            rim,
        } => {
            let nd = n.dot(d);
            let sigma = sign(nd)?;
            if nd.abs() < 0.5 {
                return None;
            }
            let tilt = (d - n * sigma).length();
            // where the axis meets the plane, in its uv and along the axis
            let t = n.dot(p - o) / nd;
            let foot = o + d * t - p;
            let (fu, fv) = (foot.dot(x), foot.dot(y));
            let (near, far) = flat_span(uv, rim, Point2::new(fu, fv));
            // a point of the plane `w` from the foot is `w` across the plane's normal, which
            // is within `tilt` of the axis: from the axis `w` times at least `1 - tilt`, and
            // along the axis within `tilt w` of the foot's height
            let s2 = [((near * (1.0 - tilt)).max(0.0), t), (far, t)];
            // the uv's own rounding, which `mag` (the axis and the other part) may not cover
            seg_gap(seg, s2) - tilt * far - 16.0 * ROUND * (far + fu.abs() + fv.abs())
        }
        Turn::Line { p0, p1 } => {
            let (q0, q1) = (p0 - o, p1 - o);
            let (z0, z1) = (d.dot(q0), d.dot(q1));
            let w = (p1 - p0).cross(d);
            let wl = w.length();
            if wl <= 1e-9 * (p1 - p0).length() || !wl.is_finite() {
                // along the axis: its distance from the axis moves by at most how far it
                // moves across the axis, `wl`, from either end's
                let (r0, r1) = (off_line(p0, o, d), off_line(p1, o, d));
                seg_gap(seg, [(r0, z0), (r1, z1)]) - (r0 - r1).abs() - wl
            } else {
                // in the plane through the line parallel to the axis, `h` off it: a point
                // `s` across the axis's foot in it is `sqrt(s^2 + h^2)`, within `h` of `|s|`,
                // from the axis; `s` is linear along the line, so the profile is within `h`
                // of the chord while `s` keeps its sign
                let nv = w * (1.0 / wl);
                let h = nv.dot(q0).abs();
                let e = d.cross(nv);
                let (s0, s1) = (e.dot(q0), e.dot(q1));
                if s0 * s1 < 0.0 {
                    return None;
                }
                seg_gap(seg, [(s0.abs(), z0), (s1.abs(), z1)]) - h
            }
        }
    };
    Some(g - 16.0 * ROUND * mag)
}

/// The least and greatest distance from the point `w` of a plane's uv to the points of the
/// plane cell over `uv` (the uv being the plane's own lengths), narrowed for a cell that
/// may reach past its face's boundary (`rim`) to the face's own reach from `w`.
fn flat_span(uv: Extent2d, rim: Option<Face<'_>>, w: Point2) -> (f64, f64) {
    let (lo, hi) = (uv.min(), uv.max());
    let near = norm(w.x - w.x.clamp(lo.x, hi.x), w.y - w.y.clamp(lo.y, hi.y));
    let far = norm(
        (w.x - lo.x).abs().max((w.x - hi.x).abs()),
        (w.y - lo.y).abs().max((w.y - hi.y).abs()),
    );
    let Some(face) = rim else {
        return (near, far);
    };
    let (floor, ceil) = face_reach(face, w);
    // a cell and its face that the bounds leave apart: keep the cell's own
    if floor > ceil {
        return (near, far);
    }
    (near.max(floor), far.min(ceil).max(near.max(floor)))
}

/// How near and how far the point `w` of a plane face's uv comes to the face, the uv being
/// the plane's own lengths. The farthest point of a bounded region is on its boundary; the
/// nearest is too when the face's boundary proves `w` outside it, else the least is 0. The
/// boundary is each use's pcurve within its recorded bound: a circle's exactly, a line's
/// segment exactly, another curve's by its box over its interval. `(0, inf)` when a use
/// gives no finite answer.
fn face_reach(face: Face<'_>, w: Point2) -> (f64, f64) {
    let off = face.contains_uv(w) == Some(UvSide::Outside);
    let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
    for u in face.uses() {
        let (near, far) = match u.geom() {
            UseGeom::Point(p) => {
                let d = norm(w.x - p.x, w.y - p.y);
                (d, d)
            }
            UseGeom::Pcurve { curve, interval } => {
                let (t0, t1) = (interval.min(), interval.max());
                match curve {
                    Curve2::Circle(k) => {
                        let c = k.frame().origin();
                        let (d, r) = (norm(w.x - c.x, w.y - c.y), k.radius().mm());
                        ((d - r).abs(), d + r)
                    }
                    Curve2::Line(_) => {
                        let (a, b) = (curve.point(t0), curve.point(t1));
                        let near = point_seg((w.x, w.y), [(a.x, a.y), (b.x, b.y)]);
                        let far = norm(w.x - a.x, w.y - a.y).max(norm(w.x - b.x, w.y - b.y));
                        (near, far)
                    }
                    _ => {
                        let p = curve.point_over(Ivl::new(t0, t1));
                        let near = norm(
                            (p.x.lo - w.x).max(w.x - p.x.hi).max(0.0),
                            (p.y.lo - w.y).max(w.y - p.y.hi).max(0.0),
                        );
                        let far = norm(
                            (w.x - p.x.lo).abs().max((w.x - p.x.hi).abs()),
                            (w.y - p.y.lo).abs().max((w.y - p.y.hi).abs()),
                        );
                        (near, far)
                    }
                }
            }
        };
        let slack = u.bound().map_or(0.0, |r| r.acc.length().mm());
        if !(near.is_finite() && far.is_finite() && slack.is_finite()) {
            return (0.0, f64::INFINITY);
        }
        least = least.min(near - slack);
        most = most.max(far + slack);
    }
    if !(least.is_finite() && most > 0.0) {
        return (0.0, f64::INFINITY);
    }
    // the rounding of the distances above, in the uv's own lengths
    let round = 16.0 * ROUND * (w.x.abs() + w.y.abs() + most);
    let floor = if off { (least - round).max(0.0) } else { 0.0 };
    (floor, most + round)
}

/// The gap between the plane through `oa` with unit normal `na` and the points of the
/// plane through `ob` with unit normal `nb` in box `bx`: `|na . (q - oa)|` for such a
/// point `q`, which is `na . (ob - oa)` plus `(na - sigma nb) . (q - ob)`.
fn flat_gap(na: Vec3, oa: Point3, nb: Vec3, ob: Point3, bx: &Extent3d) -> Option<f64> {
    let sigma = sign(na.dot(nb))?;
    let tilt = (na - nb * sigma).length();
    let m = bx.mid();
    let at = na.dot(m - oa) - (na - nb * sigma).dot(m - ob);
    let mag = oa.to_vec().max_dimension() + ob.to_vec().max_dimension() + scale(bx);
    Some(at.abs() - tilt * bx.max_distance_to_point(m) - 16.0 * ROUND * mag)
}

/// The sign of `x` as `1` or `-1`; `None` for zero or a number that is not finite.
fn sign(x: f64) -> Option<f64> {
    if !x.is_finite() || x == 0.0 {
        None
    } else {
        Some(x.signum())
    }
}

/// The largest coordinate magnitude of a box's corners.
fn scale(b: &Extent3d) -> f64 {
    b.min()
        .to_vec()
        .max_dimension()
        .max(b.max().to_vec().max_dimension())
}

/// The largest coordinate magnitude of a segment's ends.
fn seg_mag(s: [Rz; 2]) -> f64 {
    s.iter().fold(0.0, |m, &(r, z)| m.max(r.abs()).max(z.abs()))
}

/// The largest coordinate magnitude of a 3D segment's ends.
fn seg3_mag(p0: Point3, p1: Point3) -> f64 {
    p0.to_vec().max_dimension().max(p1.to_vec().max_dimension())
}

/// The point of the segment from `p0` to `p1` nearest `q`.
fn closest_on(p0: Point3, p1: Point3, q: Point3) -> Point3 {
    let v = p1 - p0;
    let len2 = v.dot(v);
    let t = if len2 > 0.0 {
        (v.dot(q - p0) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    p0 + v * t
}

/// The distance between the segments `a0 a1` and `b0 b1`: the least over the pair of
/// nearest points of the lines when both fall inside, and each end against the other
/// segment.
fn seg3_gap(a0: Point3, a1: Point3, b0: Point3, b1: Point3) -> f64 {
    let ends = [
        (a0 - closest_on(b0, b1, a0)).length(),
        (a1 - closest_on(b0, b1, a1)).length(),
        (b0 - closest_on(a0, a1, b0)).length(),
        (b1 - closest_on(a0, a1, b1)).length(),
    ]
    .into_iter()
    .fold(f64::INFINITY, f64::min);
    let (u, v, w) = (a1 - a0, b1 - b0, a0 - b0);
    let (aa, bb, ab) = (u.dot(u), v.dot(v), u.dot(v));
    let den = aa * bb - ab * ab;
    if den <= 1e-12 * aa * bb {
        return ends;
    }
    let s = (ab * v.dot(w) - bb * u.dot(w)) / den;
    let t = (aa * v.dot(w) - ab * u.dot(w)) / den;
    if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t) {
        ends.min(((a0 + u * s) - (b0 + v * t)).length())
    } else {
        ends
    }
}

/// `sqrt(a^2 + b^2)`.
fn norm(a: f64, b: f64) -> f64 {
    (a * a + b * b).sqrt()
}

/// The distance from `p` to the segment `s`.
fn point_seg(p: Rz, s: [Rz; 2]) -> f64 {
    let [(ax, ay), (bx, by)] = s;
    let (dx, dy) = (bx - ax, by - ay);
    let len2 = dx * dx + dy * dy;
    let t = if len2 > 0.0 {
        (((p.0 - ax) * dx + (p.1 - ay) * dy) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    norm(p.0 - (ax + t * dx), p.1 - (ay + t * dy))
}

/// `(b - a) x (c - a)`.
fn orient(a: Rz, b: Rz, c: Rz) -> f64 {
    (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
}

/// The distance between segments `p` and `q`: zero when they cross, else the least of
/// their ends' distances to the other (a near-crossing the signs miss has an end near the
/// other segment).
fn seg_gap(p: [Rz; 2], q: [Rz; 2]) -> f64 {
    let crosses = orient(p[0], p[1], q[0]) * orient(p[0], p[1], q[1]) < 0.0
        && orient(q[0], q[1], p[0]) * orient(q[0], q[1], p[1]) < 0.0;
    if crosses {
        return 0.0;
    }
    point_seg(p[0], q)
        .min(point_seg(p[1], q))
        .min(point_seg(q[0], p))
        .min(point_seg(q[1], p))
}

/// The distance between segment `s` and the circle about `c` of radius `r`: from outside
/// it, the segment's least distance to `c` less `r`; from inside, `r` less its greatest;
/// zero when it crosses.
fn circle_gap(s: [Rz; 2], c: Rz, r: f64) -> f64 {
    let near = point_seg(c, s);
    let far = s
        .iter()
        .map(|&(x, y)| norm(x - c.0, y - c.1))
        .fold(0.0, f64::max);
    if near > r {
        near - r
    } else if far < r {
        r - far
    } else {
        0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn segments_apart_crossing_and_touching() {
        let a = [(0.0, 0.0), (1.0, 0.0)];
        assert!((seg_gap(a, [(0.0, 1.0), (1.0, 1.0)]) - 1.0).abs() < 1e-15);
        assert_eq!(seg_gap(a, [(0.5, -1.0), (0.5, 1.0)]), 0.0);
        assert!((seg_gap(a, [(2.0, 0.0), (3.0, 0.0)]) - 1.0).abs() < 1e-15);
        assert!((seg_gap(a, [(2.0, 1.0); 2]) - 2.0_f64.sqrt()).abs() < 1e-15);
        assert!(seg_gap(a, [(1.0, 0.0), (1.0, 2.0)]).abs() < 1e-15);
    }

    #[test]
    fn skew_and_parallel_segments() {
        let p = |x, y, z| Point3::new(x, y, z);
        let g = seg3_gap(
            p(0.0, 0.0, 0.0),
            p(2.0, 0.0, 0.0),
            p(1.0, -1.0, 1.0),
            p(1.0, 1.0, 1.0),
        );
        assert!((g - 1.0).abs() < 1e-15);
        let g = seg3_gap(
            p(0.0, 0.0, 0.0),
            p(2.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(3.0, 1.0, 0.0),
        );
        assert!((g - 1.0).abs() < 1e-15);
        let g = seg3_gap(
            p(0.0, 0.0, 0.0),
            p(1.0, 0.0, 0.0),
            p(2.0, 0.0, 1.0),
            p(2.0, 0.0, 3.0),
        );
        assert!((g - 2.0_f64.sqrt()).abs() < 1e-15);
    }

    #[test]
    fn tubes_about_parallel_and_skew_axes() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let c = Point3::new(30.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let hole = |o, r| Turn::Axial {
            o,
            d: z,
            seg: [(r, 0.0), (r, 10.0)],
        };
        // two parallel holes, radii 3 and 4, axes 30 apart: 23, to rounding
        let g = tube_gap(hole(o, 3.0), hole(c, 4.0)).unwrap();
        assert!(g <= 23.0 && 23.0 - g < 1e-11, "{g}");
        // a ball of radius 2 about a point 10 over the hole's top: 10 - 3 - 2 at most
        let ball = Turn::Ball {
            c: Point3::new(0.0, 0.0, 20.0),
            r: 2.0,
        };
        let g = tube_gap(hole(o, 3.0), ball).unwrap();
        assert!(g <= 10.0 - 3.0 - 2.0 + 1e-12, "{g}");
        // skew axes 5 apart (x along z at the origin, y along x at height 5 off y)
        let across = Turn::Axial {
            o: Point3::new(-10.0, 5.0, 4.0),
            d: Vec3::new(1.0, 0.0, 0.0),
            seg: [(1.0, 0.0), (1.0, 20.0)],
        };
        let g = tube_gap(hole(o, 3.0), across).unwrap();
        assert!(g <= 5.0 - 3.0 - 1.0 && 1.0 - g < 1e-11, "{g}");
        // a plane has no tube
        assert!(tube(Turn::Line { p0: o, p1: c }).is_none());
    }

    #[test]
    fn a_tube_beside_a_plane_or_an_edge_is_its_nearer_reach_less_its_radius() {
        let o = Point3::new(1.5, -2.0, 0.0);
        let hole = Turn::Axial {
            o,
            d: Vec3::new(0.0, 0.0, 1.0),
            seg: [(3.0, 0.0), (3.0, 10.0)],
        };
        // a side parallel to the axis, 12 from it: 9, to rounding
        let side = Point3::new(1.5, 10.0, 4.0);
        let g = flat_tube_gap(hole, side, Vec3::new(0.0, -1.0, 0.0)).unwrap();
        assert!(g <= 9.0 && 9.0 - g < 1e-11, "{g}");
        // a plane leaning over the axis: the nearer end is 4 under it, so 4 - 3 (the wall is
        // truly 2.2 from it)
        let n = Vec3::new(0.0, 0.6, 0.8);
        let g = flat_tube_gap(hole, o + n * 12.0, n).unwrap();
        assert!(g <= 1.0 && 1.0 - g < 1e-11, "{g}");
        // a straight edge square to the axis, 17 from it: 14
        let edge = line_tube_gap(
            hole,
            Point3::new(-20.0, 15.0, 4.0),
            Point3::new(20.0, 15.0, 4.0),
        );
        assert!(
            edge.is_some_and(|g| g <= 14.0 && 14.0 - g < 1e-11),
            "{edge:?}"
        );
        // a plane the axis crosses gives nothing
        assert!(
            flat_tube_gap(hole, o + Vec3::new(0.0, 0.0, 5.0), Vec3::new(0.0, 0.0, 1.0)).is_none()
        );
    }

    #[test]
    fn segments_against_circles() {
        let s = [(3.0, -1.0), (3.0, 1.0)];
        assert!((circle_gap(s, (0.0, 0.0), 1.0) - 2.0).abs() < 1e-15);
        assert!((circle_gap([(0.1, 0.0), (0.2, 0.0)], (0.0, 0.0), 1.0) - 0.8).abs() < 1e-15);
        assert_eq!(circle_gap([(0.0, 0.0), (3.0, 0.0)], (0.0, 0.0), 1.0), 0.0);
    }
}
