// Written for solidcorex. Apache-2.0.
//! The reads cells serve (research 63 §6.9): a face's accuracy, uv box, box and
//! point-in-face test, an edge's box. Every box is a certified enclosure, grown by the
//! entity's accuracy and the body's resolution, so it holds every point of the exact entity
//! and every place within the resolution of one.

use scx_curve::{AngleAxis, Curve2, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::domain::ParamDomain;
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, round_up};
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::boundary::{Boundary, Enclosed, UvSide};
use crate::cells::{FaceCell, SurfaceBox, UvExtent, curve_box, grown};
use crate::id::ShellId;
use crate::record::{EdgeGeom, EdgeShape, FaceRecord, FaceSide, LoopRecord, UseGeom, VertexRecord};
use crate::tables::Tables;
use crate::view::{Edge, Face, Finished, Stage, Vertex};

impl LoopRecord {
    /// Whether this loop alone bounds a region from outside on `surface`, proved:
    /// [`FaceRecord::is_bounded_region`] of a face of this one loop. `Some(true)` when the
    /// loop runs counter-clockwise in uv (an outer loop), `Some(false)` when it runs
    /// clockwise (a hole), and `None` when the sign does not show (a sliver whose area is
    /// within the enclosures' width, a loop that does not close in uv). The decision a loop
    /// sampled into a polygon would take from the polygon's area, which a chord's sag can
    /// turn (research 80, EC2). Each call encloses the loop afresh.
    #[must_use]
    pub fn is_outer(&self, surface: &Surface) -> Option<bool> {
        let sides = [ShellId::from_raw(0); 2]; // unread by the area
        FaceRecord::new(surface.clone(), sides, vec![self.clone()]).is_bounded_region()
    }
}

impl FaceRecord {
    /// Whether the loops bound the region from outside, proved: `Some(true)` when their
    /// signed area in uv is positive (the outer loop runs counter-clockwise about the
    /// natural normal, the region is the inside), `Some(false)` when it is negative or there
    /// are no loops (the region is holes in the whole domain), and `None` when the sign does
    /// not show. An importer reads it to tell a face whose `same_sense` disagrees with its
    /// loops, and, one loop at a time, which loop is the outer one. Filled on first read.
    #[must_use]
    pub fn is_bounded_region(&self) -> Option<bool> {
        let b = Boundary::of(self);
        b.is_decided().then(|| b.is_bounded_region())
    }

    /// Where `p` lies against the region the record's loops bound in uv, as
    /// [`Face::contains_uv`] answers it for a face of a body; for a record in no body, such
    /// as one loop being nested while a face is traced. The boundary tree is filled on
    /// first read.
    #[must_use]
    pub fn contains_uv(&self, p: Point2) -> Option<UvSide> {
        Boundary::of(self).side(self, p)
    }

    /// A box outside which [`Self::contains_uv`] answers [`UvSide::Outside`] for
    /// every finite point. Only for a region bounded by its loops, without periodic
    /// lifts. Use the same boxes as the ray test, before clipping to the domain.
    #[must_use]
    pub fn containment_box(&self) -> Option<Extent2d> {
        let d = self.surface.domain();
        if d.u.period().is_some() || d.v.period().is_some() {
            return None;
        }
        Boundary::of(self).outer_hull()
    }

    /// The extent the face's region actually reaches in uv, where its loops bound it from
    /// outside: the box of its loops' points and pcurves, each side a coordinate of a point
    /// on them, within a tolerance of `1e-12` times the uv box's largest coordinate (at
    /// least 1) of the true extreme ([`Curve2::extent_over`]: closed form for lines, circles
    /// and ellipses, a certified search otherwise). Unlike `Face::uv_box` it is not an
    /// enclosure (a side may fall short of the true extreme by that tolerance), and it is
    /// filled on first read (a face cell: it reads this record alone, so a write resets it). Where the region is not proved bounded by its loops (holes in
    /// the whole domain, an undecided sign), it is `Face::uv_box`; `None` where that is
    /// or a pcurve's extent cannot be found.
    ///
    /// [`Curve2::extent_over`]: scx_curve::Curve2::extent_over
    #[must_use]
    pub fn uv_extent(&self) -> Option<Extent2d> {
        UvExtent::of(self).0
    }

    /// [`FaceRecord::uv_extent`] grown by its tolerance on every side, within
    /// [`Face::uv_box`]: an enclosure of the face's region, as tight as the extent. The uv box
    /// holds the pcurves' enclosures, which may pass the region far (a circle charted on a
    /// cylinder through turned frames: 16 times the width of a 4e-3 strip, `PF2716`); this
    /// holds the region's own points. `None` where the extent is.
    #[must_use]
    pub fn uv_enclosure(&self) -> Option<Extent2d> {
        self.enclose_extent(self.uv_extent()?)
    }

    fn enclose_extent(&self, extent: Extent2d) -> Option<Extent2d> {
        let loose = Boundary::of(self).uv_box()?;
        extent.expanded(extent_tol(loose))?.intersect(loose)
    }

    /// A cache hit must fail at the same unit as a cold search, even
    /// when the remaining grant covers only part of the recorded work.
    fn extent_within(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Extent2d>, CurveError> {
        stop.check()?;
        let slot = UvExtent::slot(&self.cells);
        if let Some(value) = slot.get() {
            // Even charge(0) fails on an already overdrawn budget.
            // A closed-form cold read never charges it at all.
            if value.1 != 0 {
                budget.charge(value.1.min(budget.remaining().saturating_add(1)))?;
            }
            return Ok(value.0);
        }
        let before = budget.used();
        let extent = self.find_uv_extent(budget, stop)?;
        // A saturated counter cannot tell us the cost to replay.
        if budget.used() == u64::MAX {
            return Ok(extent);
        }
        // A concurrent reader can only have stored the same completed search.
        Ok(slot
            .get_or_init(|| Box::new(UvExtent(extent, budget.used() - before)))
            .0)
    }

    /// [`FaceRecord::uv_extent`]'s value, found from the record's boundary.
    pub(crate) fn find_uv_extent(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Extent2d>, CurveError> {
        let b = Boundary::of(self);
        let Some(loose) = b.uv_box() else {
            return Ok(None);
        };
        if !(b.is_decided() && b.is_bounded_region()) {
            return Ok(Some(loose));
        }
        let tol = extent_tol(loose);
        let mut out: Option<Extent2d> = None;
        for u in self.loops.iter().flat_map(|l| &l.uses) {
            let Some(e) = (match &u.geom {
                UseGeom::Pcurve { curve, interval } => {
                    curve.extent_over_within(interval.min(), interval.max(), tol, budget, stop)?
                }
                UseGeom::Point(p) => Extent2d::from_bounds(p.x, p.y, p.x, p.y),
            }) else {
                return Ok(None);
            };
            out = Some(out.map_or(e, |o| o.union(e)));
        }
        Ok(out.and_then(|o| o.intersect(loose)))
    }
}

impl UseGeom {
    /// Whether the whole of the use's image in uv is proved at `knot` or on one side of it along
    /// `axis`: `above` it or below. A line is read at its two ends and a NURBS curve by its
    /// control points (it lies in their hull), on the stored numbers with no rounding
    /// ([`Expansion`]); an angle line is read at its two ends too ([`scx_curve::AngleLine2::stays`]: exactly in
    /// its affine coordinate and at a break of its arcs); any other kind by its enclosure.
    ///
    /// A rational curve is `sum N_i q_i / sum N_i w_i` of its stored homogeneous points `q_i`, so
    /// with positive weights it stays where every `q_i - knot w_i` does. Its points `P_i` do not
    /// tell: `q_i = P_i w_i` and `P_i = q_i / w_i` are rounded, and a curve whose points are all
    /// on the knot can cross it.
    #[must_use]
    pub fn stays(&self, axis: ParamAxis, knot: f64, above: bool) -> bool {
        let along = |x: f64, y: f64| match axis {
            ParamAxis::U => x,
            ParamAxis::V => y,
        };
        let side = |s: i32| if above { s >= 0 } else { s <= 0 };
        let near = |x: &Expansion| side(x.sub(&Expansion::of(knot)).sign());
        let (curve, over) = match self {
            Self::Point(p) => return near(&Expansion::of(along(p.x, p.y))),
            Self::Pcurve { curve, interval } => (curve, *interval),
        };
        match curve {
            Curve2::Line(l) => {
                let (o, d) = (l.origin(), l.direction());
                let (o, d) = (
                    Expansion::of(along(o.x, o.y)),
                    Expansion::of(along(d.x, d.y)),
                );
                [over.min(), over.max()]
                    .iter()
                    .all(|t| near(&o.add(&d.mul(&Expansion::of(*t)))))
            }
            Curve2::Nurbs(c)
                if c.domain().min() <= over.min()
                    && over.max() <= c.domain().max()
                    && c.weights().is_none_or(|w| w.iter().all(|w| *w > 0.0)) =>
            {
                match c.weighted_points().zip(c.weights()) {
                    None => c
                        .points()
                        .iter()
                        .all(|p| near(&Expansion::of(along(p[0], p[1])))),
                    Some((q, w)) => q.iter().zip(w).all(|(q, w)| {
                        let on = Expansion::of(knot).mul(&Expansion::of(*w));
                        side(Expansion::of(along(q[0], q[1])).sub(&on).sign())
                    }),
                }
            }
            Curve2::AngleLine(l) => {
                let along = match axis {
                    ParamAxis::U => AngleAxis::U,
                    ParamAxis::V => AngleAxis::V,
                };
                l.stays(along, over, knot, above)
            }
            _ => {
                let p = curve.enclose_over(over.min(), over.max());
                let x = match axis {
                    ParamAxis::U => p.x,
                    ParamAxis::V => p.y,
                };
                if above { x.lo >= knot } else { x.hi <= knot }
            }
        }
    }

    /// How far at most the use's image in uv runs past `knot` along `axis` (it is asked to be `above` it, or
    /// below), where that is no more than `most`: zero where [`UseGeom::stays`] proves it, else the
    /// greatest excess of its enclosure over parts of its interval, halved where a part's is over `most`.
    /// `None` where a part runs further, or is not enclosed so close down to neighbouring parameters or
    /// in 512 parts. With `most` zero it is a proof that the use stays, finer than the whole's enclosure.
    #[must_use]
    pub fn overrun(&self, axis: ParamAxis, knot: f64, above: bool, most: f64) -> Option<f64> {
        if self.stays(axis, knot, above) {
            return Some(0.0);
        }
        // how far past the knot a stretch of the axis reaches, at least and at most
        let past = |x: Ivl| {
            let d = if above {
                Ivl::from(knot) - x
            } else {
                x - Ivl::from(knot)
            };
            (d.lo, d.hi)
        };
        let along = |p: Point2<Ivl>| match axis {
            ParamAxis::U => p.x,
            ParamAxis::V => p.y,
        };
        let (curve, over) = match self {
            Self::Point(p) => {
                let far = past(along(Point2::new(p.x.into(), p.y.into()))).1;
                return (far <= most).then_some(far.max(0.0));
            }
            Self::Pcurve { curve, interval } => (curve, *interval),
        };
        let (mut parts, mut worst) = (vec![(over.min(), over.max())], 0.0_f64);
        for _ in 0..512 {
            let Some((a, b)) = parts.pop() else {
                return Some(worst);
            };
            let (least, far) = past(along(curve.enclose_held_over(a, b)));
            if far <= most {
                worst = worst.max(far);
                continue;
            }
            let m = 0.5 * (a + b);
            if least > most || !(a < m && m < b) {
                return None;
            }
            parts.extend([(a, m), (m, b)]);
        }
        None
    }
}

/// How far a side of [`FaceRecord::uv_extent`] may fall short of the true extreme: `1e-12`
/// times the largest coordinate of the uv box `loose` (at least 1), the extent search's
/// tolerance ([`scx_curve::Curve2::extent_over`]).
fn extent_tol(loose: Extent2d) -> f64 {
    let scale = [loose.min().x, loose.min().y, loose.max().x, loose.max().y]
        .iter()
        .fold(1.0_f64, |m, c| m.max(c.abs()));
    1e-12 * scale
}

/// The part `[from, to]` of a net's direction as a stretch of the net's own parameters, along
/// `axis`, and how far its continuation past an open end leaves the control points' hull and the
/// net: see [`Face::net_cover_past`]. The second is `(1 + 2t)^p - 1` rounded up, `p` the degree and
/// `t` how far past in parts of the last span kept.
fn on_net(net: &NurbsSurface<3>, axis: ParamAxis, [from, to]: [f64; 2]) -> Option<([f64; 2], f64)> {
    let (domain, knots) = (net.domain(), net.knots(axis));
    let [lo, hi] = match axis {
        ParamAxis::U => [domain.x_min(), domain.x_max()],
        ParamAxis::V => [domain.y_min(), domain.y_max()],
    };
    if from >= lo && to <= hi {
        return Some(([from, to], 0.0));
    }
    if net.period(axis).is_some() {
        return Some(([lo, hi], 0.0));
    }
    let (a, b) = (from.max(lo), to.min(hi));
    let first = knots.iter().find(|&&k| k > lo)?.min(b) - lo;
    let last = hi - knots.iter().rev().find(|&&k| k < hi)?.max(a);
    // Finite knots can lie further apart than the number range. Over such a span any share would
    // read as nothing, so it is declined.
    let share = |over: f64, span: f64| {
        let over = over.max(0.0);
        let share = over / span;
        (span > 0.0 && span.is_finite() && over.is_finite() && share.is_finite()).then_some(share)
    };
    // It runs past, so this is over 0: a share that rounds to nothing or to a subnormal is
    // raised to the least normal number, which is over it.
    let t = share(lo - from, first)?
        .max(share(to - hi, last)?)
        .max(f64::MIN_POSITIVE);
    // the mean value of the power's slope, at most its last: no digits lost for a small `t`
    let p = net.degree(axis);
    #[allow(clippy::cast_precision_loss)]
    let slope = (1..p).fold(2.0 * p as f64, |x, _| x * (1.0 + 2.0 * t));
    Some(([a, b], slope * t * (1.0 + 1e-12)))
}

impl Face<'_> {
    /// Parameters of the face's net, inside its domain, over which the net holds the whole face:
    /// what a caller has to read the control points of to speak of the face (they enclose it
    /// where no weight is under zero). `None` for a face on no net, and for one that runs on past
    /// an open end of its net, however little: there the net goes on as its last span's
    /// polynomial, which leaves the hull ([`Face::net_cover_past`] bounds by how much). A face that
    /// crosses the cut of a direction with a period gets the whole of it.
    #[must_use]
    pub fn net_cover(self) -> Option<Extent2d> {
        let (uv, past) = self.net_cover_past()?;
        (past == 0.0).then_some(uv)
    }

    /// [`Face::net_cover`], cut to the net's domain where the face runs on past an open end, and
    /// how far the face is then from the net over it at most, as a share of the diameter of the
    /// control points there: 0 only where it does not run past, or past the cut of a direction with
    /// a period.
    ///
    /// The uv box and [`Face::uv_cover`] do not tell: both are cut to the domain's open ends. A
    /// loop written on an end passes it by a rounding, and a finished body may run on past one by
    /// as much as its use's bound, a zone where none is recorded, which can be many times the
    /// net's last span. A loop on the end whose box is only loose does not pass it
    /// ([`UseGeom::stays`]).
    ///
    /// Past the end by `t` of its last span a polynomial of degree `p` is its last span's control
    /// points weighed by Bernstein's polynomials at `1 + t`, which sum to 1 and in size to
    /// `(1 + 2t)^p`. The difference to the net's point at the end weighs them by numbers that sum
    /// to 0 and in size to at most `N = (1 + 2t)^p - 1` in all, so it is at most `N / 2` of their
    /// diameter; past ends of both directions `1 + N` is the two sizes' product. Over a net with
    /// weights, the largest `r` times the least, it is `N r / (1 - N r)`; `None` where that is over 1.
    ///
    /// perf: the loops' stored numbers read once for a side cut to an open end, and the weights
    /// where one is passed.
    #[must_use]
    pub fn net_cover_past(self) -> Option<(Extent2d, f64)> {
        let Surface::Nurbs(net) = self.surface() else {
            return None;
        };
        let reach = self.net_reach()?;
        let ([x0, x1], nu) = on_net(net, ParamAxis::U, [reach.x_min(), reach.x_max()])?;
        let ([y0, y1], nv) = on_net(net, ParamAxis::V, [reach.y_min(), reach.y_max()])?;
        let uv = Extent2d::from_bounds(x0, y0, x1, y1)?;
        let size = nu * (1.0 + nv) + nv;
        if size == 0.0 {
            return Some((uv, 0.0));
        }
        let past = match net.weights() {
            None => 0.5 * size,
            Some(w) => {
                let w = w.points().iter();
                let (least, most) =
                    w.fold((f64::INFINITY, 0.0_f64), |(a, b), &w| (a.min(w), b.max(w)));
                // The ratio first: it is 1 or more, whatever the weights' common scale. `size` times
                // a small weight can round to nothing.
                let share = size * ((most / least) * (1.0 + 1e-12));
                if !(least > 0.0 && share <= 0.5) {
                    return None;
                }
                share / (1.0 - share)
            }
        };
        past.is_finite().then_some((uv, past * (1.0 + 1e-12)))
    }

    /// The plane the face lies in, by a point of it and its unit normal out of the solid: its
    /// own, or the one its net lies in. A net with no weight under zero lies in the hull of its
    /// control points over its own parameters, and every one of them is read, as it is stored,
    /// within a thousandth of the zone of the plane, or so much nearer that the face is too where it
    /// runs on past its net ([`Face::net_cover_past`]); the normal is the net's own in the middle of
    /// the face. `None` for a face that is not flat so, or has solid on both sides or on neither.
    // perf: a net's control points, read once until one stands off.
    #[must_use]
    pub fn outward_flat(self) -> Option<(Point3, Vec3)> {
        let solid = |side| self.shell(side).region().is_solid();
        let sign = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => 1.0,
            (true, false) => -1.0,
            _ => return None,
        };
        let (at, n) = match self.surface() {
            Surface::Plane(p) => (p.frame().origin(), p.frame().z().as_vec()),
            s @ Surface::Nurbs(net) => {
                let (cover, past) = self.net_cover_past()?;
                let (lo, hi) = (cover.min(), cover.max());
                let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
                let (at, n) = (s.point(mid), s.normal(mid, [Approach::Above; 2])?.as_vec());
                // the points' heights are twice this apart at most
                let near = 1e-3 * self.at.body?.resolution.zone().mm() / (1.0 + 2.0 * past);
                let on = |[x, y, z]: [f64; 3], w: f64| {
                    w > 0.0 && (Vec3::new(x, y, z) - at.to_vec() * w).dot(n).abs() <= near * w
                };
                let flat = match (net.weighted_points(), net.weights()) {
                    (Some(p), Some(w)) => {
                        let mut both = p.points().iter().zip(w.points());
                        both.all(|(&p, &w)| on(p, w))
                    }
                    _ => net.points().points().iter().all(|&p| on(p, 1.0)),
                };
                if !flat {
                    return None;
                }
                (at, n)
            }
            _ => return None,
        };
        Some((at, n * sign))
    }
}

impl<S: Stage> Face<'_, S> {
    /// [`Face::uv_cover`] of a face on a net, not cut where the face runs on past an open end: a
    /// box holding all of the face, for a caller that reads the net's continuation there. `None`
    /// for a face on no net.
    ///
    /// perf: the loops' stored numbers read once for a side cut to an open end.
    #[must_use]
    pub fn net_reach(self) -> Option<Extent2d> {
        let Surface::Nurbs(net) = self.surface() else {
            return None;
        };
        let (c, whole) = (
            self.uv_cover()?,
            Boundary::of(self.rec).uncut_box(self.rec)?,
        );
        let side = |axis, cut: f64, whole: f64, above| {
            let kept = cut == whole
                || net.period(axis).is_some()
                || self.uses().all(|u| u.geom().stays(axis, cut, above));
            if kept { cut } else { whole }
        };
        let (u, v) = (ParamAxis::U, ParamAxis::V);
        Extent2d::from_bounds(
            side(u, c.x_min(), whole.x_min(), true),
            side(v, c.y_min(), whole.y_min(), true),
            side(u, c.x_max(), whole.x_max(), false),
            side(v, c.y_max(), whole.y_max(), false),
        )
    }

    /// A box holding the face's region in uv: the hull of its loops when it has an outer
    /// loop, one window of its surface's domain when it is holes in the whole domain, and
    /// `None` when that is unbounded or a pcurve cannot be enclosed. Filled on first read.
    #[must_use]
    pub fn uv_box(self) -> Option<Extent2d> {
        Boundary::of(self.rec).uv_box()
    }

    /// [`Face::uv_box`] for a caller that proves something of the whole face from it: nothing
    /// of the face is left out at the cut of a closed net. The uv box takes off what passes the
    /// cut by a rounding's bar, and that bar grows with the parameters: on a net of period 1
    /// whose knots stand about `2^45` it is 1/32, and a face that really runs that far past the
    /// cut lost its end there (row `PF7782`). Here a side is put on the cut only where every use
    /// is proved on the near side of it ([`UseGeom::stays`]; the joins between uses are then
    /// too), and is the loops' own enclosure otherwise.
    ///
    /// perf: the loops' stored numbers read once for a side the uv box took back, nothing for
    /// any other face.
    #[must_use]
    pub fn uv_cover(self) -> Option<Extent2d> {
        let b = Boundary::of(self.rec);
        let (cut, whole) = (b.uv_box()?, b.uncut_box(self.rec)?);
        let domain = self.rec.surface.domain();
        let side = |axis, d: ParamDomain, (cut, whole): (f64, f64), above| {
            let took = matches!(d, ParamDomain::Periodic { .. }) && cut != whole;
            if took && !self.uses().all(|u| u.geom().stays(axis, cut, above)) {
                whole
            } else {
                cut
            }
        };
        let (u, v) = (ParamAxis::U, ParamAxis::V);
        Extent2d::from_bounds(
            side(u, domain.u, (cut.x_min(), whole.x_min()), true),
            side(v, domain.v, (cut.y_min(), whole.y_min()), true),
            side(u, domain.u, (cut.x_max(), whole.x_max()), false),
            side(v, domain.v, (cut.y_max(), whole.y_max()), false),
        )
    }

    /// [`Face::uv_box`] before it is cut to the surface's domain: the loops' own enclosure, with
    /// what of it lies past an end or a cut, whether the loops pass it or only their rounding does.
    /// For a caller that charges a bound for the part past an end.
    #[must_use]
    pub fn uv_uncut(self) -> Option<Extent2d> {
        Boundary::of(self.rec).uncut_box(self.rec)
    }

    /// [`Face::uv_cover`] with nothing of the face left out past an open end of its surface
    /// either, where the surface runs on by its end piece: every other box of a face is cut to
    /// its surface's domain. A side is on an end only where every use is proved on the near side
    /// of it ([`UseGeom::stays`]; the face lies within its loops), and is the loops' own
    /// enclosure otherwise, so a box that passes an end is a face that may (rows `PF7720`,
    /// `PF8713`). `None` where there is no box or a loop is not enclosed.
    ///
    /// perf: at a face that reaches an open end its loops' stored numbers read once, and their
    /// enclosures once more where one is not proved to stay; nothing for any other face.
    #[must_use]
    pub fn uv_whole(self) -> Option<Extent2d> {
        let over = self.uv_cover()?;
        let domain = self.rec.surface.domain();
        let side = |axis: ParamAxis, d: ParamDomain, lo: f64, hi: f64| {
            let ParamDomain::Bounded(d) = d else {
                return Some((lo, hi));
            };
            let on = |k: f64, above: bool| self.uses().all(|u| u.geom().stays(axis, k, above));
            let below = lo <= d.min() && !on(d.min(), true);
            let above = hi >= d.max() && !on(d.max(), false);
            if !below && !above {
                return Some((lo, hi));
            }
            let reach = self.uses().try_fold(Ivl::new(lo, hi), |all, u| {
                let p = match u.geom() {
                    UseGeom::Point(p) => Point2::new(Ivl::from(p.x), Ivl::from(p.y)),
                    UseGeom::Pcurve { curve, interval } => {
                        curve.enclose_over(interval.min(), interval.max())
                    }
                };
                let x = match axis {
                    ParamAxis::U => p.x,
                    ParamAxis::V => p.y,
                };
                (x.lo.is_finite() && x.hi.is_finite()).then(|| all.hull(x))
            })?;
            Some((
                if below { reach.lo } else { lo },
                if above { reach.hi } else { hi },
            ))
        };
        let (u0, u1) = side(ParamAxis::U, domain.u, over.x_min(), over.x_max())?;
        let (v0, v1) = side(ParamAxis::V, domain.v, over.y_min(), over.y_max())?;
        Extent2d::from_bounds(u0, v0, u1, v1)
    }

    /// The extent the face's region actually reaches in uv: [`FaceRecord::uv_extent`].
    #[must_use]
    pub fn uv_extent(self) -> Option<Extent2d> {
        self.rec.uv_extent()
    }

    /// An enclosure of the face's region as tight as its extent: [`FaceRecord::uv_enclosure`].
    #[must_use]
    pub fn uv_enclosure(self) -> Option<Extent2d> {
        self.rec.uv_enclosure()
    }

    /// [`Face::uv_enclosure`] charging one unit per extent search cell,
    /// including on cache hits. An interrupted search is never cached.
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] or [`CurveError::Stopped`] if interrupted.
    pub fn uv_enclosure_within(
        self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Extent2d>, CurveError> {
        Ok(self
            .rec
            .extent_within(budget, stop)?
            .and_then(|e| self.rec.enclose_extent(e)))
    }

    /// Whether the face's region is proved: its loops' signed area (enclosed, refined
    /// until its sign shows) decides which side of them the face lies on. Unproved for a
    /// loop that does not close in uv or a sliver whose area the enclosures cannot sign;
    /// [`Face::contains_uv`] then answers `None` everywhere. Filled on first read.
    #[must_use]
    pub fn is_region_proved(self) -> bool {
        Boundary::of(self.rec).is_decided()
    }

    /// Where `p` lies against the face's region in uv: inside, outside, or near the
    /// boundary, as the pcurves' enclosures prove. `None` when they cannot tell (a loop
    /// whose orientation does not show, a point level with a vertex on every ray tried).
    /// The boundary tree is filled on first read.
    #[must_use]
    pub fn contains_uv(self, p: Point2) -> Option<UvSide> {
        Boundary::of(self.rec).side(self.rec, p)
    }
}

impl<'a, S: Stage> Face<'a, S> {
    /// Where the whole of the uv box `cell` lies against the face's region:
    /// [`UvSide::Outside`] or [`UvSide::Inside`] only when no piece of the boundary can
    /// reach the cell and the pcurves' enclosures show the side, else [`UvSide::Near`]
    /// (the cell may meet the boundary); `None` when they cannot tell (see
    /// [`Face::contains_uv`]). A cell proved `Outside` holds no point of the face.
    #[must_use]
    pub fn side_of_cell(self, cell: Extent2d) -> Option<UvSide> {
        Boundary::of(self.rec).side_cell(self.rec, cell)
    }

    /// [`Face::side_of_cell`] (and [`Face::contains_uv`]) for many cells and points, the
    /// pcurves' enclosures each query works out kept for the next ([`CellSides`]).
    #[must_use]
    pub fn cell_sides(self) -> CellSides<'a> {
        CellSides {
            rec: self.rec,
            kept: Enclosed::default(),
        }
    }
}

/// A face's [`Face::side_of_cell`] asked of many cells ([`Face::cell_sides`]): each answer
/// the same, bit for bit, as [`Face::side_of_cell`]'s, the pcurves' enclosures its halvings
/// work out kept for the next query (a quadtree's cells near one point halve the same
/// pieces down the same ranges). Memory grows with the distinct enclosures asked: drop it
/// with the batch of cells.
#[derive(Debug)]
pub struct CellSides<'a> {
    rec: &'a FaceRecord,
    kept: Enclosed,
}

impl CellSides<'_> {
    /// [`Face::side_of_cell`] of `cell`.
    pub fn side_of(&mut self, cell: Extent2d) -> Option<UvSide> {
        Boundary::of(self.rec).side_cell_kept(self.rec, cell, Some(&mut self.kept))
    }

    /// [`Face::contains_uv`] of `p`, the enclosures kept as for cells: points and cells
    /// asked near one stretch of the boundary halve the same pieces down the same ranges.
    pub fn side_of_point(&mut self, p: Point2) -> Option<UvSide> {
        Boundary::of(self.rec).side_kept(self.rec, p, Some(&mut self.kept))
    }

    /// Whether these are the queries of `face` (the same face record).
    #[must_use]
    pub fn is_of<S: Stage>(&self, face: Face<'_, S>) -> bool {
        core::ptr::eq(self.rec, face.rec)
    }
}

impl Face<'_, Finished> {
    /// The face's accuracy: the largest recorded pcurve bound of its uses (how far a
    /// boundary curve's image on the surface lies from the edge's curve) that its edge's own
    /// record does not already hold, which may be
    /// inside the body's resolution; `None` when none is recorded. An edge's or vertex's
    /// own record does not enter: a test at the boundary reads that entity's record
    /// (research 98). Derived on each read, in time linear in its uses.
    #[must_use]
    pub fn accuracy(self) -> Option<Accuracy> {
        face_accuracy(self.at.t, self.rec)
    }

    /// The largest record of the face's rim: its accuracy, its edges' and their end
    /// vertices' records. The reach of a test that places a point against the face as a
    /// whole, boundary included, without naming which boundary entity it is near (research
    /// 98 §5); a test at a named edge or vertex reads that entity's record instead.
    #[must_use]
    pub fn rim_accuracy(self) -> Option<Accuracy> {
        rim_accuracy(self.at.t, self.rec)
    }

    /// A box holding the face and its rim: grown by its accuracy, its edges' and their end
    /// vertices' records and the body's resolution, so a broad phase that finds boundary
    /// entities through face boxes finds each within its own record (research 98 §5 point 2);
    /// `None` for a face that reaches infinity or cannot be enclosed.
    #[must_use]
    pub fn bounding_box(self) -> Option<Extent3d> {
        face_box(self.at.t, self.rec, Finished::look(self.at.body).resolution)
    }

    /// A box holding every place a search for the face's nearest point can answer with: its
    /// surface over its uv box, its edges and their end vertices themselves. `None` where one
    /// of them has no box.
    ///
    /// [`Face::bounding_box`] is grown by the largest record of the rim. A finished body lets a
    /// vertex stand off a face by the face's, the edge's and its own record added up.
    #[must_use]
    pub fn box_with_rim(self) -> Option<Extent3d> {
        let mut all = self.bounding_box()?;
        for u in self.uses() {
            let edge = u.edge();
            all = all.union(edge.bounding_box()?);
            all = all.union(edge.start().bounding_box()?);
            all = all.union(edge.end().bounding_box()?);
        }
        Some(all)
    }

    /// A box holding the face's surface over its uv region, not grown by any accuracy or
    /// the resolution (the box [`Face::bounding_box`] grows); `None` for a face that reaches
    /// infinity or cannot be enclosed. For a test of the face's own size, as a rebase's
    /// preview reads it (row `PF2790`).
    #[must_use]
    pub fn surface_box(self) -> Option<Extent3d> {
        SurfaceBox::of(self.rec).get()
    }
}

impl Edge<'_, Finished> {
    /// A box holding the edge, grown by its accuracy and the body's resolution (for a
    /// collapsed edge, its vertex's box); `None` for a curve that cannot be enclosed.
    #[must_use]
    pub fn bounding_box(self) -> Option<Extent3d> {
        edge_box(
            self.at.t,
            self.geom,
            Finished::look(self.at.body).resolution,
        )
    }

    /// A box holding the edge's curve over its interval, not grown by any accuracy or the
    /// resolution (the box [`Edge::bounding_box`] grows); `None` for a collapsed edge or a
    /// curve that cannot be enclosed. For a test of the edge's own size, as a rebase's
    /// preview reads it (row `PF2790`).
    #[must_use]
    pub fn curve_box(self) -> Option<Extent3d> {
        curve_box(self.geom)
    }
}

impl Vertex<'_, Finished> {
    /// A box holding the vertex, grown by its accuracy and the body's resolution.
    #[must_use]
    pub fn bounding_box(self) -> Option<Extent3d> {
        vertex_box(self.record(), Finished::look(self.at.body).resolution)
    }
}

/// The larger of two recorded accuracies, either optional.
fn worse(a: Option<Accuracy>, r: Option<&Recorded>) -> Option<Accuracy> {
    match (a, r.map(|r| r.acc)) {
        (Some(a), Some(b)) => Some(if b > a { b } else { a }),
        (a, b) => a.or(b),
    }
}

/// The face's accuracy (see [`Face::accuracy`]).
///
/// The uses' pcurve bounds only, as the pin's face tolerance (`SmFace::GetTolerance`): a
/// face takes the gap of its boundary curves to its surface, never its edges' or vertices'
/// own records (an edge's miss, where its faces fail to meet or where it ends off its
/// vertex, stays on the edge; research 98, PF2329). A reader at the boundary reads that
/// edge's or vertex's record.
///
/// A use's bound that its edge's record already holds (the record at least as wide) is
/// skipped (research 98 (a1e)): the use's image on the surface then lies inside the edge's
/// own tube, so a reader at that edge reaches it through the edge's record, and the face
/// away from that edge is not loosened by it (a chamfer's 4e-5 pcurves on the wall above
/// it, PF2329 step (a1e)).
pub(crate) fn face_accuracy(t: &Tables, rec: &FaceRecord) -> Option<Accuracy> {
    rec.loops
        .iter()
        .flat_map(|l| &l.uses)
        .filter(|u| {
            let held = t
                .edges
                .get(u.edge)
                .and_then(|g| g.accuracy.as_deref())
                .map(|r| r.acc);
            match (held, u.bound.as_deref()) {
                (Some(e), Some(b)) => e < b.acc,
                _ => true,
            }
        })
        .fold(None, |acc, u| worse(acc, u.bound.as_deref()))
}

/// How far to grow a box for `acc` under `resolution`, rounded up.
fn margin(acc: Option<Accuracy>, resolution: Resolution) -> f64 {
    round_up(acc.map_or(0.0, |a| a.length().mm()) + resolution.zone().mm())
}

/// The largest record of the face's rim: its uses' bounds (its accuracy), its edges' and
/// their end vertices' records. Read only to grow the face's box.
fn rim_accuracy(t: &Tables, rec: &FaceRecord) -> Option<Accuracy> {
    let mut acc = face_accuracy(t, rec);
    for u in rec.loops.iter().flat_map(|l| &l.uses) {
        if let Some(g) = t.edges.get(u.edge) {
            acc = worse(acc, g.accuracy.as_deref());
            for v in g.ends {
                acc = worse(acc, t.vertices.get(v).and_then(|v| v.accuracy.as_deref()));
            }
        }
    }
    acc
}

/// The face's grown box (see [`Face::bounding_box`]).
pub(crate) fn face_box(t: &Tables, rec: &FaceRecord, resolution: Resolution) -> Option<Extent3d> {
    let bx = SurfaceBox::of(rec).get();
    grown(bx?, margin(rim_accuracy(t, rec), resolution))
}

/// The edge's grown box (see [`Edge::bounding_box`]).
pub(crate) fn edge_box(t: &Tables, g: &EdgeGeom, resolution: Resolution) -> Option<Extent3d> {
    let own = g.accuracy.as_deref().map(|r| r.acc);
    match g.shape {
        EdgeShape::Curve { .. } => grown(curve_box(g)?, margin(own, resolution)),
        EdgeShape::Collapsed => {
            let v = t.vertices.get(g.ends[0])?;
            let acc = worse(own, v.accuracy.as_deref());
            grown(Extent3d::from_point(v.point)?, margin(acc, resolution))
        }
    }
}

/// The vertex's grown box.
pub(crate) fn vertex_box(v: &VertexRecord, resolution: Resolution) -> Option<Extent3d> {
    let acc = v.accuracy.as_deref().map(|r| r.acc);
    grown(Extent3d::from_point(v.point)?, margin(acc, resolution))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::{AngleLine2, arcs::Arcs};
    use scx_num::{extent1d::Extent1d, frame::Sense, rational::scale_by_pow2};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    /// A flat net 16 by 1 whose first direction has the knots `[lo, lo, hi, hi]`.
    fn flat_net(lo: f64, hi: f64) -> NurbsSurface<3> {
        let points = vec![[0., 0., 0.], [0., 1., 0.], [16., 0., 0.], [16., 1., 0.]];
        NurbsSurface::new(
            KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap(),
            KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
            Net::new(2, 2, points).unwrap(),
            None,
        )
        .unwrap()
    }

    /// An eighth of the span past either end, over the widest span whose length is a number and
    /// over one twice as wide, whose length is not.
    #[test]
    fn a_span_longer_than_the_number_range_is_declined() {
        for (exp, answered) in [(1022, true), (1023, false)] {
            let h = scale_by_pow2(1., exp);
            let net = flat_net(-h, h);
            for asked in [[-1.25 * h, h], [-h, 1.25 * h]] {
                let got = on_net(&net, ParamAxis::U, asked);
                assert_eq!(got.is_some(), answered, "2^{exp}, {asked:?}");
                if let Some((kept, size)) = got {
                    assert_eq!(kept, [-h, h]);
                    assert!((0.25..=0.25 * (1. + 1e-11)).contains(&size), "{size:e}");
                }
            }
        }
    }

    /// The least number past either end of a span of 16: the share rounds to nothing, and what is
    /// told is still over it.
    #[test]
    fn a_share_that_rounds_to_nothing_is_told_as_a_positive_number() {
        let least = f64::from_bits(1);
        assert_eq!(least / 16., 0.);
        for (lo, hi, asked) in [(0., 16., [-least, 16.]), (-16., 0., [-16., least])] {
            let (kept, size) = on_net(&flat_net(lo, hi), ParamAxis::U, asked).unwrap();
            assert_eq!(kept, [lo, hi]);
            assert!((f64::MIN_POSITIVE..1e-300).contains(&size), "{size:e}");
        }
    }

    #[test]
    fn a_single_arc_inside_its_patch_and_one_reaching_beyond_it() {
        // For span 1 the arc parameter at angle 1/4 is
        // tan(1/8)/(2 tan(pi/8)) = 0.15167916745076236... .
        // These adjacent doubles bracket it for both the defining
        // formula and the stored rate. Ordinary intervals straddle both.
        let room = 0.151_679_167_450_762_38_f64;
        for (axis, along, fixed) in [
            (AngleAxis::U, ParamAxis::U, ParamAxis::V),
            (AngleAxis::V, ParamAxis::V, ParamAxis::U),
        ] {
            for sense in [Sense::Forward, Sense::Reversed] {
                for r in [room, room.next_down()] {
                    let line = AngleLine2::on_arc(
                        Arcs::mobius(1.).unwrap(),
                        r,
                        axis,
                        -0.25 * sense.sign(),
                        sense,
                        1.,
                    )
                    .unwrap();
                    let geom = UseGeom::Pcurve {
                        curve: Curve2::AngleLine(line),
                        interval: Extent1d::new(0., 0.5).unwrap(),
                    };
                    assert_eq!(geom.stays(along, 0., true), r == room);
                    assert_eq!(geom.stays(along, 2. * r, false), r == room);
                    assert!(geom.stays(fixed, 1., false));
                    assert!(!geom.stays(fixed, 1.0_f64.next_down(), false));
                }
            }
        }
    }
}
