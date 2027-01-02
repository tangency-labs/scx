// Written for solidcorex. Apache-2.0.
//! A corner at a singular foot, proved by opposite half-spaces (row `PF2715`; the `corner`
//! module doc, "A singular foot").
//!
//! Face `A`'s chart is singular at the vertex `V` (a procedural revolution whose generator
//! meets its axis there: `S_u = 0`, no normal, no pole factor), so no plane is read at `V`
//! and no face is proved a graph over one. Where `A` and the other face `B` share an edge `E`
//! at `V` that lies in a plane `P` ([`scx_curve::plane_of::plane_of`], within the allowance),
//! the ball about `V` is proved from `P` instead. `d` is the signed distance from `P`, its
//! sign taken so that `A`'s point at the middle of its uv box is above. `P` is a choice of
//! method only: nothing below assumes `E` lies in it, and every claim is proved over cells.
//!
//! - **`B` below.** Every point of `B` within the ball has `d <= eps`: `B`'s uv box is cut
//!   into cells, each proved past the ball (its image's box) or `d`'s enclosure over it at
//!   most `eps`.
//! - **`A` above, or at its rim.** Every point of `A` within the ball has `d > eps` or lies
//!   within `x` of a point of `A`'s boundary in uv: `A`'s cells are each proved past the
//!   ball, `d`'s enclosure over them above `eps`, or their exit (below) at most `x`. `A`'s
//!   region is bounded (its outer loop runs counter-clockwise, so the region lies in its
//!   loops' hull, the uv box), so the path from any point of it along a parameter to the
//!   box's side leaves the region on its way, at a point of a use's pcurve: nothing past the
//!   side is in the box. The path's length in space is at most the partial's enclosure over
//!   the swept box times the parameter's run.
//!
//! A common point `p` in the ball lies on `B`, so `d(p) <= eps`, so on `A` within `x` of a
//! point `X` of a pcurve of `A`'s. `A` has no seam (a seam's pcurves are no boundary). `X` on
//! an edge with a curve lies within the use's allowance of it, the reach of the use's bound
//! the gaps prove, or the use's lift measured against it where smaller; the edge's record
//! only raises that (`gaps::trim_bound`, row `PF2744`: a record is no proof, and an edge with
//! none is within the zone of its curve, not on it); on an edge collapsed
//! to `V` (the apex side), within the use's allowance `rb + re + rv` of `V` (or its lift
//! measured against `V`), which is within the vertex's
//! gap of an end of a boundary edge of either face. So `p` scores at most `x` plus the larger
//! of those (`cross` module doc, "Depth" and "Shared corners"): the ball's bound, which must
//! be within the allowance. `eps` is a quarter of the room the allowance leaves past those
//! accuracies, and `x` at most half of it: a split of the allowance, not a tolerance, that
//! keeps the bound half the room inside it (with `x` at most the whole room the bound came
//! within a part in a thousand of the allowance on SolidCraft's cap, for a tenth fewer
//! cells).
//!
//! Each face is read as the intersector asks it (`cross` module doc, "Procedural faces as
//! their nets"): a procedural surface as its net, whose points lie within the net's bound
//! `pad` of the face's at the same parameters over the net's box, so every enclosure below is
//! widened by it (a path's ends by `pad` each). `d` over a cell is the image enclosure's and
//! the mean-value form's about the cell's middle, intersected.

use std::borrow::Cow;

use scx_brep::{EdgeShape, Face, VertexId};
use scx_curve::plane_of::plane_of;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, one_period};

use super::{Local, iv};
use crate::cross::{asked_within, box_lower, seam};
use crate::gaps::trim_bound;

/// The most cells either face is cut into before the corner is left open: a bound on the
/// work, not a tolerance.
const CELLS: usize = 1 << 14;

/// How many times a cell is halved at most: a choice of method (each cell is read by its
/// own enclosures, so this widens no bound).
const HALVINGS: u32 = 60;

/// What the half-space route proves at `vertex` (at `v`, edge-end gap `gap`) for `faces`
/// read as `surfaces`, face `k` the one singular at its foot, over a ball of radius `r`
/// (module doc): [`Local::Ball`] with the bound every common point in it scores within, else
/// [`Local::Open`]. `zone` is the body's resolution, which an edge with no record is within.
#[allow(clippy::too_many_arguments)]
pub(super) fn local(
    faces: [Face<'_>; 2],
    surfaces: [&Surface; 2],
    k: usize,
    vertex: VertexId,
    v: Point3,
    gap: f64,
    allowed: f64,
    r: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Local {
    proved(
        faces, surfaces, k, vertex, v, gap, allowed, r, zone, budget, stop,
    )
    .map_or(Local::Open, |inner| Local::Ball { at: v, r, inner })
}

/// [`local`]'s ball bound, `None` where it is not proved.
#[allow(clippy::too_many_arguments)]
fn proved(
    faces: [Face<'_>; 2],
    surfaces: [&Surface; 2],
    k: usize,
    vertex: VertexId,
    v: Point3,
    gap: f64,
    allowed: f64,
    r: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let (fa, fb) = (*faces.get(k)?, *faces.get(1 - k)?);
    let (sa, sb) = (*surfaces.get(k)?, *surfaces.get(1 - k)?);
    if !(r.is_finite() && r > 0.0) {
        return None;
    }
    // `A`'s region bounded by its loops, no seam, and each boundary point's reach from a
    // boundary edge (module doc); `E` the first edge at `V` both faces use.
    if fa.record().is_bounded_region() != Some(true) {
        return None;
    }
    let mut rim = 0.0_f64;
    let mut shared = None;
    for u in fa.loops().flat_map(scx_brep::Loop::uses) {
        let e = u.edge();
        if seam(e, fa) {
            return None;
        }
        // The trim's distance from the edge: what the gaps prove of it, or its lift measured
        // where smaller; the edge's record only raises it (row `PF2744`).
        let acc = trim_bound(u, [e.accuracy()], zone)?;
        match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                rim = rim.max(acc);
                let at_v = e.start().id() == vertex || e.end().id() == vertex;
                if shared.is_none() && at_v && e.fins().any(|fin| fin.face == fb.id()) {
                    shared = Some((curve, *interval));
                }
            }
            EdgeShape::Collapsed if e.start().id() == vertex => rim = rim.max(acc + gap),
            EdgeShape::Collapsed => return None,
        }
    }
    let (curve, interval) = shared?;
    let plane = plane_of(&[(curve, interval)], allowed).ok()??;
    let c = iv(plane.origin.to_vec());
    // Each box cut back to one period and the domain ([`scx_surface::one_period`]): a face
    // starting at its seam has a box a rounding past it, past its net's knots.
    let (ba, bb) = (one_period(sa, fa.uv_box()?), one_period(sb, fb.uv_box()?));
    let (ra, rb) = (
        Read::of(sa, ba, budget, stop)?,
        Read::of(sb, bb, budget, stop)?,
    );
    let above = (sa.point(ba.mid()) - plane.origin).dot(plane.normal.as_vec());
    if !(above.is_finite() && above != 0.0) {
        return None;
    }
    let n = iv(plane.normal.as_vec() * above.signum());
    let room = allowed / (1.0 + 16.0 * f64::EPSILON) - rim;
    if !(room.is_finite() && room > 0.0) {
        return None;
    }
    let eps = 0.25 * room;
    // `B` below: past the ball, or `d <= eps`.
    cells(&rb, bb, n, |cell, j| {
        let d = rb.height(cell, j, n, c)?;
        Some(if rb.past(&j, v, r) || d.hi <= eps {
            Cell::Done(0.0)
        } else {
            Cell::Halve { by_height: true }
        })
    })?;
    // `A` above or at its rim: past the ball, `d > eps`, or its exit within half the room.
    let rims = cells(&ra, ba, n, |cell, j| {
        let d = ra.height(cell, j, n, c)?;
        if ra.past(&j, v, r) || d.lo > eps {
            return Some(Cell::Done(0.0));
        }
        Some(match ra.exit(ba, cell) {
            Some(x) if x <= 0.5 * room => Cell::Done(x),
            // `d` past `eps` over part of the cell: halved to part them; else only the exit
            // settles it, halved to shorten it.
            _ => Cell::Halve {
                by_height: d.hi > eps,
            },
        })
    })?;
    let inner = (rims + rim) * (1.0 + 16.0 * f64::EPSILON);
    (inner <= allowed).then_some(inner)
}

/// A face's surface as the intersector asks it, within `pad` of the face's points at the same
/// parameters (module doc).
struct Read<'s> {
    s: Cow<'s, Surface>,
    pad: f64,
}

/// The point and first partials over a cell.
#[derive(Clone, Copy)]
struct Jet {
    p: Vec3<Ivl>,
    su: Vec3<Ivl>,
    sv: Vec3<Ivl>,
}

impl<'s> Read<'s> {
    /// `s` over `bx` as asked: `None` for a procedural surface with no net that holds its
    /// points within a bound over `bx` (proved where it states an estimate), or where the
    /// budget or the stop ends that proof, which the caller's next charge or check meets too.
    fn of(s: &'s Surface, bx: Extent2d, budget: &mut Budget, stop: &Stop) -> Option<Self> {
        if let Surface::Procedural(p) = s {
            p.net_over(&bx)?;
        }
        let (s, pad) = asked_within(s, budget, stop).ok()?;
        (!matches!(*s, Surface::Procedural(_)) && pad.is_finite()).then_some(Self { s, pad })
    }

    fn jet(&self, cell: Extent2d) -> Option<Jet> {
        self.s.jet1_over(cell).map(|j| Jet {
            p: j.p,
            su: j.su,
            sv: j.sv,
        })
    }

    /// Whether every point of the face over the cell `j` encloses lies past `r` of `v`.
    fn past(&self, j: &Jet, v: Point3, r: f64) -> bool {
        box_lower(v, &[j.p.x, j.p.y, j.p.z]) > r + self.pad * (1.0 + 4.0 * f64::EPSILON)
    }

    /// `d = n . (S - c)` over `cell` (`j` its jet), widened by the pad.
    fn height(&self, cell: Extent2d, j: Jet, n: Vec3<Ivl>, c: Vec3<Ivl>) -> Option<Ivl> {
        let mid = cell.mid();
        let m = self.jet(Extent2d::from_bounds(mid.x, mid.y, mid.x, mid.y)?)?;
        let (du, dv) = (
            Ivl::new(cell.x_min(), cell.x_max()) - Ivl::from(mid.x),
            Ivl::new(cell.y_min(), cell.y_max()) - Ivl::from(mid.y),
        );
        let whole = (j.p - c).dot(n);
        let form = (m.p - c).dot(n) + j.su.dot(n) * du + j.sv.dot(n) * dv;
        let (lo, hi) = (whole.lo.max(form.lo), whole.hi.min(form.hi));
        let d = if lo <= hi { Ivl::new(lo, hi) } else { whole };
        let pad = self.pad * (1.0 + 4.0 * f64::EPSILON);
        let d = d + Ivl::new(-pad, pad);
        (d.lo.is_finite() && d.hi.is_finite()).then_some(d)
    }

    /// The least of the four paths from `cell` along a parameter to the side of `bx` that
    /// way: the partial's enclosure over the swept box times the run, and the pad at each end
    /// (module doc). `None` where none is read.
    fn exit(&self, bx: Extent2d, cell: Extent2d) -> Option<f64> {
        let (lo, hi) = (cell.min(), cell.max());
        let (blo, bhi) = (bx.min(), bx.max());
        [
            (
                Point2::new(lo.x, lo.y),
                Point2::new(bhi.x, hi.y),
                true,
                bhi.x - lo.x,
            ),
            (
                Point2::new(blo.x, lo.y),
                Point2::new(hi.x, hi.y),
                true,
                hi.x - blo.x,
            ),
            (
                Point2::new(lo.x, lo.y),
                Point2::new(hi.x, bhi.y),
                false,
                bhi.y - lo.y,
            ),
            (
                Point2::new(lo.x, blo.y),
                Point2::new(hi.x, hi.y),
                false,
                hi.y - blo.y,
            ),
        ]
        .into_iter()
        .filter_map(|(a, b, along_u, run)| {
            let j = self.jet(Extent2d::from_bounds(a.x, a.y, b.x, b.y)?)?;
            let speed = length(if along_u { j.su } else { j.sv });
            let x = (speed * run + 2.0 * self.pad) * (1.0 + 8.0 * f64::EPSILON);
            x.is_finite().then_some(x)
        })
        .reduce(f64::min)
    }
}

/// The largest length of a vector in the enclosure.
fn length(x: Vec3<Ivl>) -> f64 {
    let q = |i: Ivl| i.mag() * i.mag();
    (q(x.x) + q(x.y) + q(x.z)).sqrt()
}

/// A cell's verdict in [`cells`].
enum Cell {
    /// Settled, with the bound it adds.
    Done(f64),
    /// To be halved: across the parameter whose term in `d`'s mean-value form is the wider
    /// where `d`'s enclosure decides it, else across the parameter whose image is the longer.
    Halve { by_height: bool },
}

/// Cuts `bx` into cells, each read by `verdict` with its jet and halved as it asks until
/// settled: the largest bound the settled cells add, or `None` past [`CELLS`] or
/// [`HALVINGS`], or where a cell is not read.
fn cells(
    read: &Read<'_>,
    bx: Extent2d,
    n: Vec3<Ivl>,
    verdict: impl Fn(Extent2d, Jet) -> Option<Cell>,
) -> Option<f64> {
    let mut out = 0.0_f64;
    let mut todo = vec![(bx, 0_u32)];
    let mut seen = 0_usize;
    while let Some((cell, depth)) = todo.pop() {
        seen += 1;
        if seen > CELLS {
            return None;
        }
        let j = read.jet(cell)?;
        match verdict(cell, j)? {
            Cell::Done(x) => out = out.max(x),
            Cell::Halve { by_height } if depth < HALVINGS => {
                let (wu, wv) = (cell.x_max() - cell.x_min(), cell.y_max() - cell.y_min());
                let (lu, lv) = if by_height {
                    (j.su.dot(n).mag() * wu, j.sv.dot(n).mag() * wv)
                } else {
                    (length(j.su) * wu, length(j.sv) * wv)
                };
                let (lo, hi, mid) = (cell.min(), cell.max(), cell.mid());
                let halves = if lv > lu {
                    [(lo.x, lo.y, hi.x, mid.y), (lo.x, mid.y, hi.x, hi.y)]
                } else {
                    [(lo.x, lo.y, mid.x, hi.y), (mid.x, lo.y, hi.x, hi.y)]
                };
                for (x0, y0, x1, y1) in halves {
                    todo.push((Extent2d::from_bounds(x0, y0, x1, y1)?, depth + 1));
                }
            }
            Cell::Halve { .. } => return None,
        }
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::sync::Arc;

    use scx_brep::{
        Brep, Document, Draft, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord,
        UseGeom, VertexRecord,
    };
    use scx_curve::{Curve, Curve2, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_nurbs_surface::{NurbsSurface, ParamAxis};
    use scx_testkit::bodies::{ROUNDED_LATE, ROUNDED_SHORT, quarter_arcs, round_net};

    use super::*;

    /// The plane `z = 0`, `u` along x and `v` along y: unit speeds.
    fn flat() -> Surface {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        Surface::Plane(scx_surface::Plane::new(f))
    }

    fn bx(x0: f64, y0: f64, x1: f64, y1: f64) -> Extent2d {
        Extent2d::from_bounds(x0, y0, x1, y1).unwrap()
    }

    /// A cell's exit is the shortest run across the cell to the box's side, times the speed:
    /// here 1, from the cell's `u = 3` to the box's `u = 4`; the other ways 2 or more.
    #[test]
    fn a_cell_s_exit_is_its_shortest_run_to_the_box_s_side() {
        let s = flat();
        let read = Read::of(
            &s,
            bx(0.0, 0.0, 4.0, 4.0),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let x = read
            .exit(bx(0.0, 0.0, 4.0, 4.0), bx(3.0, 1.0, 3.5, 2.0))
            .unwrap();
        assert!((1.0..=1.0 + 1e-12).contains(&x), "{x}");
    }

    /// `d` from a plane tilted 1 in 4 about the y axis over a cell of `z = 0`: held to the
    /// image of the cell's ends, `u / sqrt 17` for `u` in `[2, 4]`, within rounding.
    #[test]
    fn a_cell_s_height_holds_its_image_and_no_more_than_rounding() {
        let s = flat();
        let read = Read::of(
            &s,
            bx(0.0, 0.0, 4.0, 4.0),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let cell = bx(2.0, 0.0, 4.0, 1.0);
        let n = iv(Vec3::new(1.0, 0.0, 4.0).normalized().unwrap().as_vec());
        let c = iv(Vec3::new(0.0, 0.0, 0.0));
        let j = read.jet(cell).unwrap();
        let d = read.height(cell, j, n, c).unwrap();
        let n_x = 1.0 / 17.0_f64.sqrt();
        assert!(d.lo <= 2.0 * n_x && d.hi >= 4.0 * n_x, "{d:?}");
        assert!(
            d.lo >= 2.0 * n_x - 1e-12 && d.hi <= 4.0 * n_x + 1e-12,
            "{d:?}"
        );
    }

    /// Cells halve until the verdict settles them, and the largest bound is kept; a verdict
    /// that never settles runs into the cap and leaves the corner open.
    #[test]
    fn cells_halve_to_the_verdict_and_stop_at_the_cap() {
        let s = flat();
        let whole = bx(0.0, 0.0, 1.0, 1.0);
        let read = Read::of(&s, whole, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let n = iv(Vec3::Z);
        let out = cells(&read, whole, n, |cell, _| {
            let w = cell.x_max() - cell.x_min();
            Some(if w <= 0.25 {
                Cell::Done(w)
            } else {
                Cell::Halve { by_height: false }
            })
        });
        assert_eq!(out, Some(0.25));
        let never = cells(&read, whole, n, |_, _| {
            Some(Cell::Halve { by_height: false })
        });
        assert_eq!(never, None);
    }

    /// Two round walls of radius 12 that meet in the circle at `z = 0`: the first from there up to 10,
    /// the second down to -10. Both are on nets closed along `axis` with the knots `corners`, over the
    /// second half of the turn, or the first. The middle of the second's last quarter, or its first, is
    /// drawn to `bulge` halfway down. And the vertex the two end at there, at the last knot or the first.
    fn walls(
        axis: ParamAxis,
        corners: [f64; 5],
        (quarter, last): (usize, bool),
        bulge: f64,
    ) -> (Brep, VertexId) {
        // the first corner of that half, and the middle of the quarter at the net's end
        let (from, bent) = if last { (2, 7) } else { (0, 1) };
        let ring = quarter_arcs(12.0, quarter);
        let level = |z: f64| ring.map(|[x, y]| [x, y, z]);
        let mut middle = level(-5.0);
        middle[bent][2] = bulge;
        // the rim is at the end of the first across, and at the start of the second: so their normals agree
        let nets = [
            (vec![level(10.0), level(0.0)], 1_usize),
            (vec![level(0.0), middle, level(-10.0)], 0),
        ]
        .map(|(rows, rim)| (round_net(axis, corners, &rows).unwrap(), rim));
        let across = match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        // the place `t` along `axis` and `s` across
        let at = |t: f64, s: f64| match axis {
            ParamAxis::U => [t, s],
            ParamAxis::V => [s, t],
        };
        let (turn, unit) = ([corners[from], corners[from + 2]], [0.0, 1.0]);
        let span = |[a, b]: [f64; 2]| Extent1d::new(a, b).unwrap();
        // the line of a net where `fixed` is `x`
        let line = |net: &NurbsSurface<3>, fixed: ParamAxis, x: f64, over: [f64; 2]| {
            let curve = Curve::Nurbs(Arc::new(net.iso(fixed, x).unwrap()));
            EdgeShape::Curve {
                curve,
                interval: span(over),
            }
        };
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let [x, y] = [ring[2 * from], ring[2 * from + 4]].map(|[x, y]| Point3::new(x, y, 0.0));
        let ends = [x, y].map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
        let shape = line(&nets[1].0, across, 0.0, turn);
        let shared = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
        for (net, rim) in nets {
            let on = Surface::Nurbs(Arc::new(net.clone()));
            let far = turn.map(|t| {
                let [u, v] = at(t, unit[1 - rim]);
                let p = on.point(Point2::new(u, v));
                d.add_vertex(VertexRecord::new(p)).unwrap()
            });
            let shape = line(&net, across, unit[1 - rim], turn);
            let other = d.add_edge(EdgeGeom::new(shape, far)).unwrap();
            let sides = [0, 1].map(|k| {
                let ends = if rim == 0 {
                    [ends[k], far[k]]
                } else {
                    [far[k], ends[k]]
                };
                let shape = line(&net, axis, turn[k], unit);
                d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
            });
            let round = if rim == 0 {
                [shared, other]
            } else {
                [other, shared]
            };
            // each side runs by its own parameter, along `axis` or across it
            let trim = |o: [f64; 2], d: [f64; 2], over| UseGeom::Pcurve {
                curve: Curve2::Line(
                    Line2::new(
                        Point2::new(o[0], o[1]),
                        Point2::new(d[0], d[1]) - Point2::ORIGIN,
                    )
                    .unwrap(),
                ),
                interval: span(over),
            };
            let along = |k: usize, sense| {
                EdgeUse::new(round[k], sense, trim(at(0.0, unit[k]), at(1.0, 0.0), turn))
            };
            let over = |k: usize, sense| {
                EdgeUse::new(sides[k], sense, trim(at(turn[k], 0.0), at(0.0, 1.0), unit))
            };
            let (fwd, back) = (Sense::Forward, Sense::Reversed);
            // counter-clockwise in uv
            let uses = match axis {
                ParamAxis::U => [along(0, fwd), over(1, fwd), along(1, back), over(0, back)],
                ParamAxis::V => [over(0, fwd), along(1, fwd), over(1, back), along(0, back)],
            };
            let ring = LoopRecord::new(uses.to_vec());
            d.add_face(FaceRecord::new(on, [shell; 2], vec![ring]))
                .unwrap();
        }
        let (body, _) = d.finish(&Document::default()).map_err(|u| u.cause).unwrap();
        (body, ends[usize::from(last)])
    }

    /// A wall below the plane of its rim over the first of its two quarters, and above it over the last,
    /// beside the corner asked about: the two sides of the plane are not parted there, and no ball is
    /// proved. So too where the net's first knot and its period round to an end before that quarter, and
    /// with the corner and the bulge at the first knot instead. Without the bulge the ball is proved.
    #[test]
    fn a_bulge_past_the_rounded_period_is_seen() {
        for axis in [ParamAxis::U, ParamAxis::V] {
            for corners in [[0.0, 0.25, 0.5, 0.75, 1.0], ROUNDED_SHORT, ROUNDED_LATE] {
                for at in (0..4).flat_map(|quarter| [(quarter, true), (quarter, false)]) {
                    for (bulge, parted) in [(30.0, false), (-5.0, true)] {
                        let (body, vertex) = walls(axis, corners, at, bulge);
                        let faces: Vec<Face<'_>> = body.faces().collect();
                        let got = proved(
                            [faces[0], faces[1]],
                            [faces[0].surface(), faces[1].surface()],
                            0,
                            vertex,
                            body.vertex(vertex).unwrap().point(),
                            0.0,
                            1.0,
                            12.0,
                            body.resolution().zone().mm(),
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        );
                        let what = format!("{axis:?} {corners:?} {at:?}: {bulge}");
                        assert_eq!(got.is_some(), parted, "{what}: {got:?}");
                    }
                }
            }
        }
    }
}
