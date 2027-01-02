// Written for solidcorex. Apache-2.0.
//! The plane a face's own corners span, and whether the face's net stays on it (rows `PF7782`,
//! `PF7783`).
//!
//! A choice between two bodies must answer alike for a face stored as a plane and for the same
//! face written as a net, with geometry promotion disabled too (row `PF6194`): no surface is
//! looked for in the net. The plane is made here from the body's own points, a vertex or an
//! edge's line and the face's other vertices, and the net is only measured against it.

use scx_brep::{Brep, EdgeShape, Face, FaceId, Stage, UseGeom, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::hull::Hull;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

use crate::insert::{InsertError, spend_units};

/// The points of a curved edge taken with a face's vertices, as shares of its range.
const ON_CURVE: [f64; 3] = [0.25, 0.5, 0.75];

/// The points tried along each parameter for one of the face proved off the plane.
const TRIED: u32 = 8;

/// The most points of a face [`of_net`] tries, each against all the face's uses.
pub(crate) const PLACES: usize = 64;
const _: () = assert!(TRIED * TRIED == 64, "PLACES counts them");

/// How a net stands to the plane its face's corners span.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum OwnPlane {
    /// The whole face stays within the tolerance of the plane through `at` square to the unit
    /// `normal`. A bound of place alone, not of the net's normals.
    On { at: Point3, normal: Vec3 },
    /// A point of the face is proved farther than the tolerance from that plane.
    Off { at: Point3, normal: Vec3 },
    /// Neither is proved. `seen` where every point tried on the face lies within the tolerance
    /// and one was tried: a sample, no proof.
    Untold {
        at: Point3,
        normal: Vec3,
        seen: bool,
    },
}

impl OwnPlane {
    /// The plane: its point and unit normal.
    pub(crate) const fn plane(&self) -> (Point3, Vec3) {
        match *self {
            Self::On { at, normal }
            | Self::Off { at, normal }
            | Self::Untold { at, normal, .. } => (at, normal),
        }
    }
}

/// The plane through `at` that `face`'s vertices span, points of its curved edges with them (a
/// half disc has two vertices, both on its straight edge): with the direction `along` (a straight
/// edge of the face through `at`) and the point farthest from that line, or where it is `None`
/// with the farthest point and the one farthest from the line to it. Its normal is turned to
/// `toward`'s side. `None` where they span none.
fn spanned(
    body: &Brep,
    face: FaceId,
    at: Point3,
    along: Option<Vec3>,
    toward: Vec3,
) -> Option<Vec3> {
    let corners: Vec<Point3> = body
        .face(face)?
        .uses()
        .flat_map(|u| {
            let e = u.edge();
            let on = match e.shape() {
                EdgeShape::Curve { curve, interval } if !matches!(curve, Curve::Line(_)) => {
                    ON_CURVE.map(|k| Some(curve.point(interval.evaluate(k))))
                }
                _ => [None; 3],
            };
            let ends = [e.start().point(), e.end().point()];
            ends.into_iter().chain(on.into_iter().flatten())
        })
        .collect();
    let farthest = |by: &dyn Fn(Vec3) -> Vec3| {
        corners
            .iter()
            .map(|&c| by(c - at))
            .max_by(|a, b| a.length().total_cmp(&b.length()))
    };
    let along = match along {
        Some(d) => d,
        None => *farthest(&|d| d)?.normalized()?,
    };
    let n = *farthest(&|d| along.cross(d))?.normalized()?;
    let side = n.dot(toward);
    if side == 0.0 || side.is_nan() {
        return None;
    }
    Some(if side > 0.0 { n } else { -n })
}

/// How the net of `face` stands to the plane its own vertices span through `at` ([`spanned`]),
/// within `tol` ([`measured`]). `None` for a face that is no net, or whose corners span no plane.
pub(crate) fn of_net(
    body: &Brep,
    face: FaceId,
    at: Point3,
    along: Option<Vec3>,
    toward: Vec3,
    tol: f64,
) -> Option<OwnPlane> {
    let f = body.face(face)?;
    let Surface::Nurbs(net) = f.surface() else {
        return None;
    };
    let normal = spanned(body, face, at, along, toward)?;
    Some(measured(f, net, at, normal, tol))
}

/// The parts of `whole` past the open ends of its surface, `inside` being what of it is not: none
/// where the face ends within them.
pub(crate) fn past_ends(whole: &Extent2d, inside: Option<&Extent2d>) -> Vec<Extent2d> {
    let Some(i) = inside else {
        return vec![*whole];
    };
    let (w, mut out) = (whole, Vec::new());
    let mut add = |on: bool, [u0, v0, u1, v1]: [f64; 4]| {
        out.extend(on.then(|| Extent2d::from_bounds(u0, v0, u1, v1)).flatten());
    };
    let (w0, w1) = (w.y_min(), w.y_max());
    add(w.x_min() < i.x_min(), [w.x_min(), w0, i.x_min(), w1]);
    add(i.x_max() < w.x_max(), [i.x_max(), w0, w.x_max(), w1]);
    let (i0, i1) = (i.x_min(), i.x_max());
    add(w0 < i.y_min(), [i0, w0, i1, i.y_min()]);
    add(i.y_max() < w1, [i0, i.y_max(), i1, w1]);
    out
}

/// How the net `net` of the face `f` stands to the plane through `at` square to the unit
/// `normal`, within `tol`.
///
/// On it where the control points of the net's knot spans over the face's uv box are, by the
/// hull property, their rounding counted; along a direction the net repeats in, over the box
/// as the net is read there, past its cut on both sides of it
/// ([`scx_nurbs_surface::NurbsSurface::visit_hulls_over`]), however little the face passes it
/// ([`Face::uv_cover`]). A face not proved to end within the net's open ends
/// ([`scx_brep::Face::uv_whole`]) runs on over the end piece continued, which no hull holds: what of
/// the box lies there is enclosed as well ([`Surface::range_along`]), or the face is not
/// proved. Off it only where a point proved inside the face's
/// loops is, so a net that leaves the plane outside its face is not called curved: that is
/// [`OwnPlane::Untold`].
///
/// perf: one pass over a net's control points, 64 enclosures for each open end the face is not
/// proved within, and up to [`TRIED`] squared points of a face not held.
fn measured<S: Stage>(
    f: Face<'_, S>,
    net: &NurbsSurface<3>,
    at: Point3,
    normal: Vec3,
    tol: f64,
) -> OwnPlane {
    let s = f.surface();
    let Some(over) = f.uv_whole() else {
        let seen = false;
        return OwnPlane::Untold { at, normal, seen };
    };
    let base = height(normal, [at.x, at.y, at.z].map(Ivl::from));
    // the unit normal's own rounding
    let most = tol * (1.0 - 8.0 * f64::EPSILON);
    let within = |off: Ivl| -most <= off.lo && off.hi <= most;
    let inside = crate::flat::clipped(s, over);
    let held = inside.as_ref().is_none_or(|i| {
        let near = |hull: &Hull| within(hull.range_along(normal) - base).then_some(());
        net.visit_hulls_over(i, near).is_some()
    });
    let runs_on = |part: Extent2d| {
        crate::carried_end::cells(part).is_some_and(|cells| {
            let near = |c| s.range_along(normal, c).is_some_and(|h| within(h - base));
            cells.into_iter().all(near)
        })
    };
    if held && past_ends(&over, inside.as_ref()).into_iter().all(runs_on) {
        return OwnPlane::On { at, normal };
    }
    let least = tol * (1.0 + 8.0 * f64::EPSILON);
    let part = |i: u32, lo: f64, hi: f64| lo + (hi - lo) * (f64::from(i) + 0.5) / f64::from(TRIED);
    // the points of the face tried, and how many of them are within the tolerance
    let (mut tried, mut near) = (0_u32, 0_u32);
    for i in 0..TRIED {
        for j in 0..TRIED {
            let (u, v) = (
                part(i, over.x_min(), over.x_max()),
                part(j, over.y_min(), over.y_max()),
            );
            if f.contains_uv(Point2::new(u, v)) != Some(UvSide::Inside) {
                continue;
            }
            tried += 1;
            let Some(off) = Extent2d::from_bounds(u, v, u, v).and_then(|uv| rise(s, uv, normal))
            else {
                continue;
            };
            let off = off - base;
            if off.lo > least || off.hi < -least {
                return OwnPlane::Off { at, normal };
            }
            if within(off) {
                near += 1;
            }
        }
    }
    let seen = tried > 0 && near == tried;
    OwnPlane::Untold { at, normal, seen }
}

/// `p` along `n`.
fn height(n: Vec3, p: [Ivl; 3]) -> Ivl {
    let [x, y, z] = p;
    Ivl::from(n.x) * x + Ivl::from(n.y) * y + Ivl::from(n.z) * z
}

/// The box of `s` over `uv` along `n`; `None` where it is not enclosed.
fn rise(s: &Surface, uv: Extent2d, n: Vec3) -> Option<Ivl> {
    let b = s.box_over(uv)?;
    let (lo, hi) = (b.min(), b.max());
    let sides = [(lo.x, hi.x), (lo.y, hi.y), (lo.z, hi.z)];
    Some(height(n, sides.map(|(a, b)| Ivl::new(a, b))))
}

/// Whether a point of `f`'s own loops, an end or the middle of a use read on the surface, is proved
/// farther than `tol` from the plane through `at` square to `n`: a narrow face may hold none
/// of the points [`measured`] tries.
fn leaves(f: Face<'_>, at: Point3, n: Vec3, tol: f64) -> bool {
    let base = height(n, [at.x, at.y, at.z].map(Ivl::from));
    let least = tol * (1.0 + 8.0 * f64::EPSILON);
    let off = |uv: Extent2d| {
        rise(f.surface(), uv, n).is_some_and(|h| {
            let h = h - base;
            h.lo > least || h.hi < -least
        })
    };
    f.uses().any(|u| match u.geom() {
        UseGeom::Point(p) => Extent2d::from_bounds(p.x, p.y, p.x, p.y).is_some_and(off),
        UseGeom::Pcurve { curve, interval } => [0.0, 0.5, 1.0].into_iter().any(|k| {
            let t = interval.evaluate(k);
            let p = curve.enclose_over(t, t);
            Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi).is_some_and(off)
        }),
    })
}

/// How a face stands to a plane through one of its vertices ([`flush`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Flush {
    /// It lies on the plane.
    On,
    /// It does not.
    Not,
    /// A net whose corners span the plane, but the face is proved neither on it nor off it; `seen`
    /// as in [`OwnPlane::Untold`].
    Untold { seen: bool },
}

/// Whether `face` lies on the plane through its vertex `at` square to the unit `n`: a plane by its
/// normal ([`crate::corner::flush_with`]), a net by its distance from that very plane over the
/// whole face ([`measured`]). No normal of the net is compared: a turn no sine tells from rounding
/// takes a long face out of the zone, 2.5e-5 at the end of 50000 mm for 5e-10. No other surface
/// does.
pub(crate) fn flush(body: &Brep, face: FaceId, at: Point3, n: Vec3, tol: f64) -> Flush {
    let net = body.face(face).and_then(|f| match f.surface() {
        Surface::Nurbs(net) => Some((f, net)),
        _ => None,
    });
    let Some((f, net)) = net else {
        return if crate::corner::flush_with(body, face, n) {
            Flush::On
        } else {
            Flush::Not
        };
    };
    if leaves(f, at, n, tol) {
        return Flush::Not;
    }
    stands(measured(f, net, at, n, tol))
}

/// What [`measured`] found, as [`flush`] answers it.
const fn stands(own: OwnPlane) -> Flush {
    match own {
        OwnPlane::On { .. } => Flush::On,
        OwnPlane::Off { .. } => Flush::Not,
        OwnPlane::Untold { seen, .. } => Flush::Untold { seen },
    }
}

/// [`flush`] of `face` at `at` square to `n` within `tol`, a net's work paid for before each part of
/// it: its outline and region, the three points of each use, then the points of its hulls, the pieces
/// past its four open ends, and the places tried, each against every use. A plane is one read, the
/// caller's.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub(crate) fn flush_paid(
    body: &Brep,
    (face, at, n, tol): (FaceId, Point3, Vec3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Flush, InsertError> {
    let net = body.face(face).and_then(|f| match f.surface() {
        Surface::Nurbs(net) => Some((f, net)),
        _ => None,
    });
    let Some((f, net)) = net else {
        return Ok(flush(body, face, at, n, tol));
    };
    crate::crease::ceiling::pay_region(body, face, budget, stop)?;
    let uses = f.uses().count();
    spend_units(budget, stop, 3 * uses as u64)?;
    if leaves(f, at, n, tol) {
        return Ok(Flush::Not);
    }
    let rows = net.points().rows().len();
    let across = net.points().points().len() / rows.max(1);
    let [p, q] = [ParamAxis::U, ParamAxis::V].map(|axis| net.degree(axis));
    // a patch for each knot span at most, of as many points as its degrees give
    let patches = rows.saturating_sub(p) * across.saturating_sub(q);
    let work = patches * (p + 1) * (q + 1) + PLACES * (4 + uses);
    spend_units(budget, stop, work as u64)?;
    Ok(stands(measured(f, net, at, n, tol)))
}

/// The plane through `at` square to the unit `normal`, as a surface whose natural normal it is.
pub(crate) fn surface(at: Point3, normal: Vec3) -> Option<Surface> {
    let frame = Frame::toward_first(at, normal, &[Vec3::X, Vec3::Y, Vec3::Z])?;
    Some(Surface::Plane(Plane::new(frame)))
}

#[cfg(test)]
pub(crate) mod tests {
    use std::sync::Arc;

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_curve::{Curve2, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_testkit::bodies::made;

    use super::*;

    /// How near its plane a net is held by the outline: half the zone.
    fn tol() -> f64 {
        Document::default().resolution().approx().mm()
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// The face of `body` in the plane at height `z`.
    fn top(body: &Brep, z: f64) -> FaceId {
        body.faces()
            .find(|f| (f.surface().point(f.uv_box().unwrap().mid()).z - z).abs() < 1e-9)
            .unwrap()
            .id()
    }

    /// The top face of a block of this `size` on a net closed along `axis`: flat over the face and a tenth of its
    /// width past it, then round behind. The cut runs through the face's middle, the knots
    /// starting `turns` periods from there, so the face lies on both sides of it. `bow` raises
    /// the half before the cut (0) or past it (1) by so much at its middle, the half's border
    /// where it was.
    fn closed(
        size: [f64; 3],
        axis: ParamAxis,
        turns: f64,
        bow: Option<(usize, f64)>,
    ) -> (Brep, FaceId) {
        let doc = Document::default();
        let block = made::block(&Frame::WORLD, size.map(mm), &doc).unwrap().body;
        let body = scx_bodyq::nurbs_twin(&block, &[]).unwrap().body;
        let id = top(&body, size[2]);
        let f = body.face(id).unwrap();
        let (s, over) = (f.surface().clone(), f.uv_box().unwrap());
        let (x, y) = (over.x_interval(), over.y_interval());
        let (run, across) = match axis {
            ParamAxis::U => (x, y),
            ParamAxis::V => (y, x),
        };
        let (mid, w) = (run.evaluate(0.5), run.length());
        // the net's pieces from the cut, in widths of the face: the half past the cut, the flat
        // margin, the way round behind, the other margin, the half before the cut
        let lines = [0.0, 0.5, 0.6, 1.4, 1.5, 2.0];
        let start = mid + 2.0 * w * turns;
        let on = |k: f64, c: f64| {
            let t = if k < 1.0 {
                mid + w * k
            } else {
                mid + w * (k - 2.0)
            };
            let q = across.evaluate(c);
            s.point(match axis {
                ParamAxis::U => Point2::new(t, q),
                ParamAxis::V => Point2::new(q, t),
            })
        };
        let bow = bow.map(|(half, by)| ([4, 0][half], by));
        let net = rounded(axis, lines, lines.map(|k| start + w * k), across, on, bow);
        let mut d = body.into_draft();
        d.face_mut(id).unwrap().surface = net;
        (d.finish(&doc).unwrap().0, id)
    }

    /// A net closed along `axis`, its pieces quadratic, their ends at `lines` with the knots
    /// `knots`, its points `on` a line and a share of `across`; the third piece goes round
    /// behind, and `bow` raises a piece at its middle by so much, its border where it was.
    fn rounded(
        axis: ParamAxis,
        lines: [f64; 6],
        knots: [f64; 6],
        across: Extent1d,
        on: impl Fn(f64, f64) -> Point3,
        bow: Option<(usize, f64)>,
    ) -> Surface {
        let [first, inner @ .., last] = knots;
        let mut knots = vec![first; 3];
        knots.extend(inner.iter().flat_map(|&k| [k, k]));
        knots.extend([last; 3]);
        let on = |k: f64, c: f64| on(k, c).to_array();
        let mut rows: Vec<[[f64; 3]; 3]> = Vec::new();
        for (piece, ends) in lines.windows(2).enumerate() {
            let cs = [0.0, 0.5, 1.0];
            if piece == 0 {
                rows.push(cs.map(|c| on(ends[0], c)));
            }
            let mut middle = cs.map(|c| {
                let [a, b] = [on(ends[0], c), on(ends[1], c)];
                [0, 1, 2].map(|i| 0.5 * (a[i] + b[i]))
            });
            if piece == 2 {
                middle = middle.map(|[x, y, _]| [x, y, -30.0]);
            }
            if let Some((bowed, by)) = bow
                && piece == bowed
            {
                // the middle control point's share at the piece's middle is a quarter
                middle[1][2] += 4.0 * by;
            }
            rows.push(middle);
            rows.push(cs.map(|c| on(ends[1], c)));
        }
        let (e, n) = (across, rows.len());
        let cross = vec![e.min(), e.min(), e.min(), e.max(), e.max(), e.max()];
        let [knots, cross] = [knots, cross].map(|k| KnotVector::new(2, k).unwrap());
        let net = match axis {
            ParamAxis::U => {
                let net = Net::new(n, 3, rows.concat()).unwrap();
                NurbsSurface::new(knots, cross, net, None)
            }
            ParamAxis::V => {
                let points = (0..3)
                    .flat_map(|j| rows.iter().map(move |r| r[j]))
                    .collect();
                NurbsSurface::new(cross, knots, Net::new(3, n, points).unwrap(), None)
            }
        };
        Surface::Nurbs(Arc::new(net.unwrap().with_period(axis).unwrap()))
    }

    /// The top face of a block of this `size` on a net of period 1 along `axis` whose knots start at `base`, over
    /// `[base + 0.75, base + 1 + past]` of it, `past` 0 or 1/128: the last quarter flat, so is
    /// the net's first piece, `[base, base + 1/128]`, but for `bow` at its middle, then a flat
    /// margin and the way round behind. The trims are lines with the net's own numbers, all
    /// exact.
    pub(crate) fn passing(
        size: [f64; 3],
        axis: ParamAxis,
        base: f64,
        past: f64,
        bow: f64,
    ) -> (Brep, FaceId) {
        let doc = Document::default();
        let block = made::block(&Frame::WORLD, size.map(mm), &doc).unwrap().body;
        let body = scx_bodyq::nurbs_twin(&block, &[]).unwrap().body;
        let id = top(&body, size[2]);
        let f = body.face(id).unwrap();
        let (s, over) = (f.surface().clone(), f.uv_box().unwrap());
        let (x, y) = (over.x_interval(), over.y_interval());
        let (run, across) = match axis {
            ParamAxis::U => (x, y),
            ParamAxis::V => (y, x),
        };
        let lines = [0.0, 1.0 / 128.0, 3.0 / 128.0, 0.7, 0.75 - 1.0 / 128.0, 1.0];
        let on = |k: f64, c: f64| {
            let from = if k < 0.5 { k + 0.25 } else { k - 0.75 };
            let t = run.min() + run.length() * from / (0.25 + past);
            let q = across.evaluate(c);
            s.point(match axis {
                ParamAxis::U => Point2::new(t, q),
                ParamAxis::V => Point2::new(q, t),
            })
        };
        let net = rounded(
            axis,
            lines,
            lines.map(|k| base + k),
            across,
            on,
            Some((0, bow)),
        );
        let end = |x: f64, e: Extent1d, to: [f64; 2]| to[usize::from(x > e.evaluate(0.5))];
        let mut d = body.into_draft();
        let face = d.face_mut(id).unwrap();
        face.surface = net;
        for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
            let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                panic!("a side of the face");
            };
            let [a, b] = [interval.min(), interval.max()].map(|t| {
                let p = curve.point(t);
                let to = [base + 0.75, base + 1.0 + past];
                let same = |e: Extent1d| [e.min(), e.max()];
                match axis {
                    ParamAxis::U => Point2::new(end(p.x, x, to), end(p.y, y, same(y))),
                    ParamAxis::V => Point2::new(end(p.x, x, same(x)), end(p.y, y, to)),
                }
            });
            let by = interval.length();
            let along = Vec2::new((b.x - a.x) / by, (b.y - a.y) / by);
            let from = a - along * interval.min();
            *curve = Curve2::Line(Line2::new(from, along).unwrap());
        }
        (d.finish(&doc).unwrap().0, id)
    }

    /// A face that passes the cut of a closed net by a 128th of its period is read past the cut,
    /// with the knots from `2^34` too, and its uv box holds that strip there as well (t2 1246D: it
    /// was proved on its plane by the flat end before the cut; row PF9314: the box took the strip
    /// for a rounding). One whose trims end on the cut is not read past it.
    #[test]
    fn a_bow_a_little_past_the_cut_is_seen_however_far_the_knots_are() {
        let far = scx_num::fmath::powi(2.0, 34);
        let sides = |axis, b: Extent2d| match axis {
            ParamAxis::U => (b.x_min(), b.x_max()),
            ParamAxis::V => (b.y_min(), b.y_max()),
        };
        for axis in [ParamAxis::U, ParamAxis::V] {
            for base in [0.0, far, -far] {
                let past = 1.0 / 128.0;
                let what = format!("{axis:?} from {base}");
                let read = |past, bow| {
                    let (body, id) = passing([8.0; 3], axis, base, past, bow);
                    let f = body.face(id).unwrap();
                    let at = f.uses().next().unwrap().edge().start().point();
                    let own = of_net(&body, id, at, None, Vec3::Z, tol()).unwrap();
                    let [cut, cover] = [f.uv_box(), f.uv_cover()].map(|b| sides(axis, b.unwrap()));
                    (own, cut.1, cover)
                };
                let on = |own| matches!(own, OwnPlane::On { .. });
                let (own, cut, cover) = read(past, 1e-3);
                assert!(!on(own), "{what}: {own:?}");
                assert!(cut >= base + 1.0 + past, "{what}: the uv box's end, {cut}");
                assert!(cover.1 >= base + 1.0 + past, "{what}: {cover:?}");
                assert!(cover.0 <= base + 0.75, "{what}: {cover:?}");
                let (own, _, _) = read(past, 0.0);
                assert!(on(own), "{what}, flat: {own:?}");
                // its trims end on the cut: the bow past it is not the face's
                let (own, cut, cover) = read(0.0, 1e-3);
                assert!(on(own), "{what}, to the cut: {own:?}");
                assert_eq!((cut, cover.1), (base + 1.0, base + 1.0), "{what}");
            }
        }
    }

    /// Row `PF13504`: [`flush_paid`] answers as [`flush`] does, on the whole of its work and not on
    /// one unit less, read before or not; a stop set before it is seen.
    #[test]
    fn a_net_s_own_plane_is_paid_for_before_it_is_read() {
        for (bow, off) in [(0.0, 0.0), (0.0, 1.0), (1e-3, 0.0)] {
            let made = || passing([8.0; 3], ParamAxis::U, 0.0, 0.0, bow);
            let ask = |(b, id): &(Brep, FaceId), limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let at = Point3::new(0.0, 0.0, 8.0 + off);
                let got = flush_paid(b, (*id, at, Vec3::Z, tol()), &mut budget, stop);
                (got, budget.used())
            };
            let (read, go) = (made(), Stop::new());
            let (got, full) = ask(&read, u64::MAX, &go);
            let at = Point3::new(0.0, 0.0, 8.0 + off);
            assert_eq!(got.unwrap(), flush(&read.0, read.1, at, Vec3::Z, tol()));
            for b in [&read, &made()] {
                let (got, used) = ask(b, full, &go);
                assert!(got.is_ok() && used == full, "{got:?}: {used} of {full}");
            }
            for b in [&read, &made()] {
                let (got, _) = ask(b, full - 1, &go);
                assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
            }
            let stopped = Stop::new();
            stopped.set();
            let (got, _) = ask(&made(), u64::MAX, &stopped);
            assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
        }
    }

    /// Row `PF7720`: a flat net is flush with its own plane and with no other, one bowed across is
    /// not, and one bowed in a corner no point tried falls in is left untold, never called flush.
    #[test]
    fn a_net_is_flush_with_the_plane_it_is_measured_on() {
        let read = |(body, id): (Brep, FaceId), n| {
            let at = body.face(id).unwrap().uses().next().unwrap();
            let at = at.edge().start().point();
            flush(&body, id, at, n, tol())
        };
        let strip = |bow| passing([8.0; 3], ParamAxis::U, 0.0, 1.0 / 128.0, bow);
        assert_eq!(read(strip(0.0), Vec3::Z), Flush::On);
        assert_eq!(read(strip(0.0), -Vec3::Z), Flush::On);
        assert_eq!(read(strip(1e-3), Vec3::Z), Flush::Untold { seen: true });
        let tilted = Vec3::new(1e-6, 0.0, 1.0);
        assert_eq!(read(strip(0.0), tilted), Flush::Not);
        let bowed = closed([10.0; 3], ParamAxis::U, 0.0, Some((0, 1e-3)));
        assert_eq!(read(bowed, Vec3::Z), Flush::Not);
    }

    /// The top of a block `[0, 2] x [0, 1] x [0, 1]` on the one Bézier piece over `[0, 1]` squared of
    /// `(u, v, 1 + by u^8 (2 - u) v (1 - v))`, `u` along `axis`, the trims those of `u` to `to`:
    /// with 2 the face runs on as far past the piece's open end as it lies before it, all four of
    /// its sides on the plane. With 1 the block is as wide. A draft, for a finished body's uses keep
    /// within their own reach of an open end (`GeometryCause::OutsideDomain`).
    fn past_the_end(axis: ParamAxis, to: f64, by: f64) -> (scx_brep::Draft, FaceId) {
        let doc = Document::default();
        let size = match axis {
            ParamAxis::U => [to, 1.0, 1.0],
            ParamAxis::V => [1.0, to, 1.0],
        };
        let block = made::block(&Frame::WORLD, size.map(mm), &doc).unwrap().body;
        let body = scx_bodyq::nurbs_twin(&block, &[]).unwrap().body;
        let id = top(&body, 1.0);
        // the heights' factors in Bernstein form: u^8 (2 - u) is 2/9 B8 + B9, v (1 - v) is B1 / 2
        let along = |i: usize| (i as f64 / 9.0, [0.0, 2.0 / 9.0, 1.0][i.saturating_sub(7)]);
        let across = |j: usize| (j as f64 / 2.0, [0.0, 0.5, 0.0][j]);
        let point = |i, j| {
            let ((u, a), (v, b)) = (along(i), across(j));
            let z = 1.0 + by * a * b;
            match axis {
                ParamAxis::U => [u, v, z],
                ParamAxis::V => [v, u, z],
            }
        };
        let clamped = |p: usize| {
            let ends = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
            KnotVector::new(p, ends).unwrap()
        };
        let (long, short) = (clamped(9), clamped(2));
        let net = match axis {
            ParamAxis::U => {
                let points = (0..10).flat_map(|i| (0..3).map(move |j| point(i, j)));
                let net = Net::new(10, 3, points.collect()).unwrap();
                NurbsSurface::new(long, short, net, None)
            }
            ParamAxis::V => {
                let points = (0..3).flat_map(|j| (0..10).map(move |i| point(i, j)));
                let net = Net::new(3, 10, points.collect()).unwrap();
                NurbsSurface::new(short, long, net, None)
            }
        };
        let was = body.face(id).unwrap().surface().clone();
        let mut d = body.into_draft();
        let face = d.face_mut(id).unwrap();
        face.surface = Surface::Nurbs(Arc::new(net.unwrap()));
        for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
            let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                panic!("a side of the face");
            };
            // the corner's own x and y are its parameters
            let [a, b] = [interval.min(), interval.max()].map(|t| {
                let p = was.point(curve.point(t));
                Point2::new(p.x.round(), p.y.round())
            });
            let run = interval.length();
            let along = Vec2::new((b.x - a.x) / run, (b.y - a.y) / run);
            *curve = Curve2::Line(Line2::new(a - along * interval.min(), along).unwrap());
        }
        (d, id)
    }

    /// Row `PF7720` (t2 1288Z): a face that runs on past an open end of its net is read there too.
    /// The net's own piece has its control points 4e-6 off and the face is 4.4e-5 off past the end,
    /// at (1.75, 0.5), its four sides on the plane all the same. A face that ends with the net is
    /// not charged with what the net would do past it, and a flat net carried on is flat.
    #[test]
    fn a_face_past_the_open_end_of_its_net_is_read_there() {
        for axis in [ParamAxis::U, ParamAxis::V] {
            let read = |to, by| {
                let (draft, id) = past_the_end(axis, to, by);
                let f = draft.face(id).unwrap();
                let Surface::Nurbs(net) = f.surface() else {
                    panic!("a net");
                };
                let at = Point3::new(0.0, 0.0, 1.0);
                let own = measured(f, net, at, Vec3::Z, tol());
                (own, crate::carried_end::departs(f, at, Vec3::Z).unwrap())
            };
            let on = |own| matches!(own, OwnPlane::On { .. });
            let (own, off) = read(2.0, 8e-6);
            let what = format!("{axis:?}: {own:?} {off}");
            assert!(matches!(own, OwnPlane::Off { .. }), "{what}");
            assert!(off > 4.39e-5, "{what}");
            // the same net's face on the piece alone, one carried on flat, and one that stays
            // within the zone past the end, 1.7e-6 off at most
            for (to, by) in [(1.0, 8e-6), (2.0, 0.0), (2.0, 3e-7)] {
                let (own, off) = read(to, by);
                let what = format!("{axis:?} to {to} by {by}: {own:?} {off}");
                assert!(on(own) && off <= tol(), "{what}");
            }
        }
    }

    /// Row `PF7720` (t2 1288Z): a flat net is held against the plane asked for, not its normal
    /// against that plane's: a sine of 5e-10 is 2.5e-5 at the far end of 50000 mm, and one of
    /// 2e-8 is nothing over 8.
    #[test]
    fn a_nets_tilt_counts_over_its_reach() {
        let doc = Document::default();
        for (long, sine, on) in [
            (50_000.0, 5e-10, false),
            (50_000.0, 5e-11, true),
            (8.0, 2e-8, true),
            (8.0, 2e-6, false),
        ] {
            let block = made::block(&Frame::WORLD, [long, 8.0, 8.0].map(mm), &doc);
            let body = scx_bodyq::nurbs_twin(&block.unwrap().body, &[])
                .unwrap()
                .body;
            let id = top(&body, 8.0);
            for n in [Vec3::new(sine, 0.0, 1.0), Vec3::new(-sine, 0.0, -1.0)] {
                for u in body.face(id).unwrap().uses() {
                    let got = flush(&body, id, u.edge().start().point(), n, tol());
                    let want = if on { Flush::On } else { Flush::Not };
                    assert_eq!(got, want, "{long} {sine} {n:?}");
                }
            }
        }
    }

    /// A face over the cut of a closed net is read on both sides of the cut, along either
    /// parameter and whole periods away (t2 1241G: a face over `[0.75, 1.25]` of a net of
    /// period 1, bowed in `[0, 0.25]`, was proved on its plane by the net's flat end alone).
    #[test]
    fn a_bow_past_the_cut_of_a_closed_net_is_seen() {
        for axis in [ParamAxis::U, ParamAxis::V] {
            for turns in [-2.0, -1.0, 0.0, 1.0] {
                let read = |bow| {
                    let (body, id) = closed([10.0; 3], axis, turns, bow);
                    let at = body.face(id).unwrap().uses().next().unwrap();
                    let at = at.edge().start().point();
                    of_net(&body, id, at, None, Vec3::Z, tol()).unwrap()
                };
                let on = |own| matches!(own, OwnPlane::On { .. });
                let what = format!("{axis:?} {turns}");
                assert!(on(read(None)), "{what}: flat");
                for half in [0, 1] {
                    // its control point 4e-6 off, less than half the zone
                    assert!(on(read(Some((half, 1e-6)))), "{what}: half {half}, small");
                    let own = read(Some((half, 1e-3)));
                    assert!(
                        matches!(own, OwnPlane::Off { .. }),
                        "{what}: half {half}: {own:?}"
                    );
                }
            }
        }
    }

    /// Row `PF8354`: a round wider than the wall beside it, on a top edge that runs along the
    /// closed parameter of the top's net, keeps the wall's far edge as on planes, whether the
    /// top's trims end on the net's cut, run a little past it or lie half on either side.
    /// The strip the kept edge's Boolean finds on the cutter's top has two corners on the cut:
    /// the Boolean wrote them at the net's first knot, the face lying before the last, and read
    /// the strip's side at their middle, behind the block.
    ///
    /// The section taken is over the arc of the ball that touches the top and goes through the
    /// far edge, `c = sqrt(r^2 - (r - 2)^2)` in from the wall: `r c - (c (r - 2) + r^2 asin(c /
    /// r)) / 2`. The one finding is the top net's own, the block's before it: its crease at the same knot,
    /// which lies past the face's end.
    #[test]
    fn a_kept_edge_along_a_closed_nets_parameter_is_built() {
        use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
        use scx_check::{Finding, Scope};
        use scx_num::budget::{Budget, Stop};
        use scx_surface::Flaw;
        let doc = Document::default();
        let h = 2.0;
        let settings: Vec<(String, Settings)> = [Proofs::Prove, Proofs::Sample]
            .into_iter()
            .flat_map(|p| [false, true].map(|off| (p, off)))
            .map(|(p, off)| {
                let s = Settings::new()
                    .with_proofs(p)
                    .with_geometry_promotion_disabled(off);
                (format!("{p:?} promotion off {off}"), s)
            })
            .collect();
        let size = [8.0, 8.0, h];
        let mut bodies = Vec::new();
        for axis in [ParamAxis::U, ParamAxis::V] {
            for past in [0.0, 1.0 / 128.0] {
                let what = format!("{axis:?} past {past}");
                bodies.push((what, axis, passing(size, axis, 0.0, past, 0.0)));
            }
            // the cut through the middle of the strip, its corners on both sides
            for turns in [-1.0, 0.0] {
                let what = format!("{axis:?} across the cut, {turns} turns on");
                bodies.push((what, axis, closed(size, axis, turns, None)));
            }
        }
        let mut wrong = Vec::new();
        for (of, axis, (body, top)) in &bodies {
            let creases = |b: &Brep, cx: &mut Cx<'_>| {
                let check = scx_check::check(b, cx, Scope::Full).unwrap();
                assert!(check.undecided.is_empty(), "{of}: {check:?}");
                match check.list.as_slice() {
                    &[
                        Finding::SurfaceFlaw {
                            face,
                            flaw: Flaw::Crease { axis, knot },
                            ..
                        },
                    ] => (face, axis, knot),
                    other => panic!("{of}: {other:?}"),
                }
            };
            let net = body.face(*top).unwrap().surface();
            let crease = {
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let cx = &mut Cx::new(&doc, &settings[0].1, &mut scratch, &stop, &NoTrace);
                creases(body, cx)
            };
            assert_eq!((crease.0, crease.1), (*top, *axis), "{of}");
            // the crease's line crosses no part of the face: past its end along the closed way
            let past = net.point(match axis {
                ParamAxis::U => Point2::new(crease.2, 0.5),
                ParamAxis::V => Point2::new(0.5, crease.2),
            });
            let past = match axis {
                ParamAxis::U => past.x,
                ParamAxis::V => past.y,
            };
            assert!(!(-0.1..=8.1).contains(&past), "{of}: {crease:?} at {past}");
            let along = match axis {
                ParamAxis::U => Point3::new(4.0, 0.0, h),
                ParamAxis::V => Point3::new(0.0, 4.0, h),
            };
            let edge = body
                .edges()
                .find(|e| {
                    let m = e.start().point().lerp(e.end().point(), 0.5);
                    (m - along).length() < 1e-9
                })
                .unwrap()
                .id();
            for r in [2.2, 3.0, 4.7] {
                let c = (r * r - (r - h) * (r - h)).sqrt();
                let cut = r * c - 0.5 * (c * (r - h) + r * r * scx_num::fmath::asin(c / r));
                let want = 8.0 * (8.0 * h - cut);
                for (name, s) in &settings {
                    let what = format!("{of} r {r} {name}");
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let cx = &mut Cx::new(&doc, s, &mut scratch, &stop, &NoTrace);
                    let ask = crate::BlendAsk {
                        edges: vec![edge],
                        section: scx_surface::blend::Section::Circle,
                        size: crate::Size::Radius(mm(r)),
                    };
                    let built = match crate::blend(body, &[ask], cx) {
                        Ok(b) => b.done.body,
                        Err(e) => {
                            wrong.push(format!("{what}: {e:?}"));
                            continue;
                        }
                    };
                    let v = scx_mass::volume(
                        &built,
                        scx_mass::RelAccuracy::new(1e-12).unwrap(),
                        &mut Scratch::new(),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap()
                    .value;
                    let (at, way, knot) = creases(&built, cx);
                    let same = built.face(at).unwrap().surface() == net
                        && (way, knot) == (crease.1, crease.2);
                    if (v - want).abs() > 1e-9 * want || built.faces().count() != 6 || !same {
                        wrong.push(format!(
                            "{what}: {v} for {want}, {} faces, a crease at {way:?} {knot} of {at:?}",
                            built.faces().count()
                        ));
                    }
                }
            }
        }
        let some: Vec<String> = wrong
            .iter()
            .map(|w| w.chars().take(300).collect())
            .collect();
        assert!(wrong.is_empty(), "{} wrong: {some:#?}", wrong.len());
    }

    /// A half disc has two vertices, both on its straight edge: its arc gives the plane.
    #[test]
    fn a_half_disc_is_read_by_its_arc() {
        let doc = Document::default();
        let disc = made::cylinder(&Frame::WORLD, mm(5.0), mm(10.0), &doc)
            .unwrap()
            .body;
        let at = Frame::new(Point3::new(-10.0, -10.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let half = made::block(&at, [mm(10.0), mm(20.0), mm(12.0)], &doc)
            .unwrap()
            .body;
        let mut cx = PlainCx::new();
        let body = boolean(&disc, &half, BooleanOp::Subtract, &mut cx.cx(&doc))
            .unwrap()
            .body;
        let body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let (id, at) = (top(&body, 10.0), Point3::new(0.0, -5.0, 10.0));
        let own = of_net(&body, id, at, Some(Vec3::Y), Vec3::Z, tol());
        assert!(matches!(own, Some(OwnPlane::On { .. })), "{own:?}");
    }
}
