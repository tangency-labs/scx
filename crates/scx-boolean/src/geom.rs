// Written for solidcorex. Apache-2.0.
//! The operands as sides, coincidence, and the two feet every test uses.

use core::convert::Infallible;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, Face, Operand, UvSide};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;
use scx_nurbs::span_tree::{SpanBox, span_box};
use scx_planar::{Region, Segment};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Closed, Surface};

use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported, NurbsSite};

/// Which operand.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum Side {
    /// Operand 0, `a`: the body the result is built in.
    A,
    /// Operand 1, `b`.
    B,
}

impl Side {
    /// Both, in order.
    pub(crate) const BOTH: [Self; 2] = [Self::A, Self::B];

    /// The operand number.
    pub(crate) const fn operand(self) -> Operand {
        match self {
            Self::A => Operand::from_raw(0),
            Self::B => Operand::from_raw(1),
        }
    }

    /// The other side.
    pub(crate) const fn other(self) -> Self {
        match self {
            Self::A => Self::B,
            Self::B => Self::A,
        }
    }
}

/// The two operands.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Operands<'a> {
    /// Operand 0.
    pub(crate) a: &'a Brep,
    /// Operand 1.
    pub(crate) b: &'a Brep,
}

impl<'a> Operands<'a> {
    /// The body on `side`.
    pub(crate) const fn of(self, side: Side) -> &'a Brep {
        match side {
            Side::A => self.a,
            Side::B => self.b,
        }
    }

    /// The coincidence reach of two entities of accuracies `p` and `q`, in mm: the largest
    /// of the operation's resolution and the two (one document, so one resolution), and the
    /// rounding of the copies past it ([`coincidence_reach_3d`], PF1179), so a distance at
    /// the tolerance that one site reads a few roundings past it (a boss exactly the contact
    /// tolerance over a block's edge) is within it at every site, as the pin's
    /// `within_coincidence_tol` and `within_contact_tol` read it.
    ///
    /// `size` is the largest coordinate either operand reaches ([`Self::size`]), one value
    /// for the whole operation rather than each site's own points: a bound on every place's
    /// coordinates, so the reach covers the rounding of any copy, and every site that reads
    /// one pair of accuracies reads the same reach, so a tie is decided once (a site
    /// measuring at its own points would read a reach of its own, a few roundings apart).
    pub(crate) fn coincidence(self, p: Option<Accuracy>, q: Option<Accuracy>) -> f64 {
        coincidence_reach_3d(
            self.a.resolution(),
            p.unwrap_or(Accuracy::ZERO),
            q.unwrap_or(Accuracy::ZERO),
            self.size(),
        )
        .mm()
    }

    /// The capture distance, in mm: the farthest a merged point holds a place off its own
    /// reach (the pin's `intersect_insert_relate` capture distance, upstream's [B669] note,
    /// read by `proto_vertex_contains_point` before every proto vertex lookup).
    /// [`Resolution::capture`](scx_num::units::Resolution::capture) (upstream's 0.01 mm, at
    /// least 2000 times the approximation tolerance, half the zone), and below
    /// half the smallest distance between two vertices of either operand, but never below the
    /// approximation tolerance: two vertices `d` apart are never both closer than `d / 2` to
    /// one point, so one point never holds two vertices of an operand. The vertices are swept
    /// along x, a pair compared only while its x gap is below the best distance so far (the
    /// pin's `nearest_vertex_pair_distance`).
    ///
    /// perf: a sort and sweep of both operands' vertices; read once per stage-4 pass, and
    /// only where a place off a point's reach is asked about.
    pub(crate) fn capture(self) -> f64 {
        match self.capture_by(&mut |_| Ok::<(), Infallible>(())) {
            Ok(c) => c,
            Err(never) => match never {},
        }
    }

    /// [`Self::capture`], paid for: a unit a vertex and what its sort takes before each is done, and one
    /// a pair compared, `stop` asked each time. Vertices of one x are all compared with each other.
    pub(crate) fn paid_capture(
        self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, BooleanError> {
        self.capture_by(&mut |units| pay(units, budget, stop))
    }

    /// The capture distance, `pay` told of the work before it is done.
    fn capture_by<E>(self, pay: &mut impl FnMut(u64) -> Result<(), E>) -> Result<f64, E> {
        let res = self.a.resolution();
        let approx = res.approx().mm();
        let mut nearest = f64::INFINITY;
        for b in [self.a, self.b] {
            pay(b.vertices().len() as u64)?;
            let points = b.vertices().map(scx_brep::Vertex::point).collect();
            nearest = nearest.min(nearest_two(points, nearest, pay)?);
        }
        let capture = res.capture().mm();
        Ok(if nearest.is_finite() {
            capture.min((0.5 * nearest).max(approx))
        } else {
            capture
        })
    }

    /// The largest coordinate either operand reaches: the size [`Self::coincidence`]'s
    /// rounding of copies is read at. Both bodies' boxes are cached on first read. An
    /// operand with no box (empty, or reaching infinity) adds nothing.
    pub(crate) fn size(self) -> f64 {
        [self.a, self.b]
            .iter()
            .filter_map(|b| b.bounding_box())
            .flat_map(|e| [e.min(), e.max()])
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(0.0, |m: f64, x| m.max(x.abs()))
    }

    /// The tolerance the closed form reads two faces at ([`Self::closed_form`]): the
    /// resolution joined with the pair's coincidence reach for accuracies `p` and `q`.
    ///
    /// # Errors
    ///
    /// [`Self::closed_form`]'s: a reach that is no accuracy (PF1657).
    pub(crate) fn closed_form_tol(
        self,
        p: Option<Accuracy>,
        q: Option<Accuracy>,
    ) -> Result<f64, BooleanError> {
        let reach = Accuracy::new(Length::from_mm(self.coincidence(p, q)))
            .ok_or_else(crate::imprint::unbounded)?;
        Ok(scx_num::units::coincident(self.a.resolution(), reach, reach).mm())
    }

    /// Where two faces' surfaces `a` over `ae` and `b` over `be` meet in closed form
    /// ([`analytic::intersect`]), read at the pair's coincidence reach ([`Self::coincidence`]
    /// of accuracies `p` and `q`, PF1179): the intersector's tolerance is the largest of the
    /// resolution and the two accuracies it is given, so both are given as that reach, and
    /// two walls a tie apart (two cylinders overlapping by exactly the contact tolerance) are
    /// read as the boolean's other sites read them.
    ///
    /// # Errors
    ///
    /// [`BooleanUnsupported::Unbounded`] where the
    /// reach is no accuracy (not finite): the pair is never read at the given accuracies in
    /// its place (PF1657, as PF1632 refuses a grown accuracy that is none).
    pub(crate) fn closed_form(
        self,
        [a, b]: [&Surface; 2],
        [ae, be]: [&Extent2d; 2],
        p: Option<Accuracy>,
        q: Option<Accuracy>,
        rims: analytic::Rims,
    ) -> Result<Closed<Intersection>, BooleanError> {
        self.closed_form_lens(
            [a, b],
            [ae, be],
            p,
            q,
            rims,
            (analytic::ThinLens::Touch, analytic::Places::AsStored),
            analytic::Beyond::default(),
        )
    }

    /// [`Self::closed_form`] for a caller that wants its curves of touch alone, and takes one surface as no answer
    /// ([`analytic::intersect_unless_one`]).
    ///
    /// # Errors
    ///
    /// As [`Self::closed_form`].
    pub(crate) fn closed_form_unless_one(
        self,
        [a, b]: [&Surface; 2],
        [ae, be]: [&Extent2d; 2],
        [p, q]: [Option<Accuracy>; 2],
    ) -> Result<Closed<Intersection>, BooleanError> {
        let reach = Accuracy::new(Length::from_mm(self.coincidence(p, q)))
            .ok_or_else(crate::imprint::unbounded)?;
        let res = self.a.resolution();
        Ok(analytic::intersect_unless_one(
            a,
            ae,
            b,
            be,
            [reach, reach],
            res,
        ))
    }

    /// [`Self::closed_form`], a lens under the tolerance between two leaning cylinders read
    /// as `lens` says ([`analytic::ThinLens`]: a union keeps it as their crossing), their places
    /// as `places` says ([`analytic::Places`]), and the surfaces going on over the faces' seams as `beyond` says ([`analytic::Beyond`]).
    ///
    /// # Errors
    ///
    /// As [`Self::closed_form`].
    #[expect(
        clippy::too_many_arguments,
        reason = "the pair, its extents, accuracies and how it is read"
    )]
    pub(crate) fn closed_form_lens(
        self,
        [a, b]: [&Surface; 2],
        [ae, be]: [&Extent2d; 2],
        p: Option<Accuracy>,
        q: Option<Accuracy>,
        rims: analytic::Rims,
        (lens, places): (analytic::ThinLens, analytic::Places),
        beyond: analytic::Beyond<'_>,
    ) -> Result<Closed<Intersection>, BooleanError> {
        let reach = Accuracy::new(Length::from_mm(self.coincidence(p, q)))
            .ok_or_else(crate::imprint::unbounded)?;
        Ok(analytic::intersect_lens(
            a,
            ae,
            b,
            be,
            [reach, reach],
            self.a.resolution(),
            rims,
            lens,
            places,
            beyond,
        ))
    }

    /// Whether the closed form of a ring torus and a cylinder rests on places asked of a thin lens
    /// ([`analytic::ring_rod_sides_sampled`]).
    ///
    /// # Errors
    ///
    /// As [`Self::closed_form`].
    pub(crate) fn ring_rod_sampled(
        self,
        [a, b]: [&Surface; 2],
        [ae, be]: [&Extent2d; 2],
        [p, q]: [Option<Accuracy>; 2],
        how: (analytic::ThinLens, analytic::Places),
    ) -> Result<bool, BooleanError> {
        let reach = Accuracy::new(Length::from_mm(self.coincidence(p, q)))
            .ok_or_else(crate::imprint::unbounded)?;
        let res = self.a.resolution();
        Ok(analytic::ring_rod_sides_sampled(
            a,
            ae,
            b,
            be,
            [reach, reach],
            res,
            how,
        ))
    }

    /// [`Self::closed_form_lens`] under `proofs`: two NURBS nets are certified one surface at
    /// the decision site `CoincideBudget` ([`analytic::intersect_lens_under`], PF4645), and walls a
    /// rounding off touching are read as `places` says ([`analytic::Places`]).
    ///
    /// # Errors
    ///
    /// As [`Self::closed_form`].
    #[expect(
        clippy::too_many_arguments,
        reason = "the pair, its extents, accuracies, how it is read and the mode"
    )]
    pub(crate) fn closed_form_under(
        self,
        proofs: scx_num::cert::Proofs,
        [a, b]: [&Surface; 2],
        [ae, be]: [&Extent2d; 2],
        p: Option<Accuracy>,
        q: Option<Accuracy>,
        rims: analytic::Rims,
        (lens, places): (analytic::ThinLens, analytic::Places),
        beyond: analytic::Beyond<'_>,
    ) -> Result<scx_num::cert::Decision<Closed<Intersection>>, BooleanError> {
        let reach = Accuracy::new(Length::from_mm(self.coincidence(p, q)))
            .ok_or_else(crate::imprint::unbounded)?;
        Ok(analytic::intersect_lens_under(
            proofs,
            a,
            ae,
            b,
            be,
            [reach, reach],
            self.a.resolution(),
            rims,
            lens,
            places,
            beyond,
        ))
    }
}

/// Two planar faces read by their boundaries ([`analytic::Rim`], PF3261, PF3262): each
/// face's boundary heights over the other's plane ([`crate::guard::plane_heights`], exact for
/// lines and arcs, widened by their rounding), the side its operand's material lies on, and,
/// where the planes cross under the band's angle bar with each face's boundary on both sides
/// of the other's plane, whether its whole region lies in the other face's region
/// ([`held_in`], holes included: cap-review-5 FIX 1, 2). None for a face of another surface,
/// or with a boundary of other curves (the closed form reads it by its uv box, as before).
///
/// perf: one boundary walk per face of a plane pair, where the closed form is asked for one;
/// where the pair may have a band, two planar region subtractions (each face's few loops).
pub(crate) fn rims([a, b]: [Face<'_>; 2], res: Resolution) -> analytic::Rims {
    let (Surface::Plane(pa), Surface::Plane(pb)) = (a.surface(), b.surface()) else {
        return analytic::Rims {
            facing: facing([a, b]),
            ..analytic::Rims::default()
        };
    };
    let rim = |face: Face<'_>, own: &scx_surface::Plane, over: &scx_surface::Plane| {
        let f = over.frame();
        let h = crate::guard::plane_heights(
            f.origin(),
            f.z().as_vec(),
            Some(own),
            crate::guard::face_edges(face),
        )?;
        let r = h.rounding();
        Some(analytic::Rim {
            heights: [h.lo - r, h.hi + r],
            solid_along_z: !face.shell(scx_brep::FaceSide::Back).region().is_solid(),
            within: false,
        })
    };
    let (mut ra, mut rb) = (rim(a, pa, pb), rim(b, pb, pa));
    // Whether the faces may have a band (under the closed form's bar, crossing in each face):
    // only then is where each lies in the other read.
    let straddles =
        |r: Option<analytic::Rim>| r.is_some_and(|r| r.heights[0] <= 0.0 && r.heights[1] >= 0.0);
    if analytic::plane_band_angle(pa, pb) && straddles(ra) && straddles(rb) {
        if let Some(r) = ra.as_mut() {
            r.within = held_in(a, b, res);
        }
        if let Some(r) = rb.as_mut() {
            r.within = held_in(b, a, res);
        }
    }
    analytic::Rims {
        planes: [ra, rb],
        facing: false,
    }
}

/// Whether two faces are cylinders whose material lies on opposite sides, one's towards its axis and
/// the other's away from it ([`analytic::Rims::facing`]). `false` for any other pair, and for a face
/// with material on both sides or neither.
///
/// perf: a normal of each cylinder; no boundary is read, since a cylinder's normal points
/// away from its axis everywhere or nowhere.
pub(crate) fn facing([a, b]: [Face<'_>; 2]) -> bool {
    let inward = |face: Face<'_>| {
        let Surface::Cylinder(c) = face.surface() else {
            return None;
        };
        let solid = |side| face.shell(side).region().is_solid();
        let back = solid(scx_brep::FaceSide::Back);
        if back == solid(scx_brep::FaceSide::Front) {
            return None;
        }
        let uv = Point2::new(0.0, 0.0);
        let normal = face.surface().normal(uv, [scx_nurbs::Approach::Above; 2])?;
        // (`u` counts from the frame's x axis, which is the way off the axis there)
        let away = normal.dot(c.frame().x().as_vec()) > 0.0;
        Some(away == back)
    };
    match (inward(a), inward(b)) {
        (Some(p), Some(q)) => p != q,
        _ => false,
    }
}

/// Whether the planar face `inner`'s region, carried onto `outer`'s plane along that plane's
/// normal, lies wholly in `outer`'s region, holes included, with no hole of its own
/// (cap-review-5 FIX 1, 2): a band is one place of the two faces only where both faces are
/// there, so it is built only where one face's whole region is held in the other's; a plate's
/// hole under a cap, or a disc face's rim across a cap inside the disc's uv box, is not.
/// Decided by the certified planar subtraction ([`scx_planar::boolean`]) at the resolution:
/// `inner` less `outer` is empty. `false` where that is not proved: a boundary not read as
/// lines, arcs and ellipse arcs, or a subtraction that does not settle. The band is then not
/// built and the plain crossing stands: a route decided up front from what is proved, not a
/// retry (nothing is tried again).
///
/// A hole of `outer` whose box is clear of `inner`'s takes nothing from it, and is left out
/// ([`near`], #2478): a plate's face may have thousands, and a tool's end one place.
///
/// perf: two face readings and one planar subtraction of their loops, `outer`'s only those near
/// `inner`, found by a box test each; for plane pairs under the band's angle bar crossing in both
/// faces, and none where `inner` has a hole. The work is bounded by the faces' loops, so it runs
/// on a budget of its own, not the caller's.
fn held_in(inner: Face<'_>, outer: Face<'_>, res: Resolution) -> bool {
    held_in_seen(inner, outer, res, &|_| ())
}

/// [`held_in`], which tells `seen` how many segments each box is made of as it is made.
fn held_in_seen(inner: Face<'_>, outer: Face<'_>, res: Resolution, seen: &dyn Fn(usize)) -> bool {
    use crate::planar::{Reads, face_region_keeping, face_region_reading};
    // A second loop is a hole, or the face is no region: not held either way.
    if inner.loops().len() > 1 {
        return false;
    }
    let (Surface::Plane(pi), Surface::Plane(po)) = (inner.surface(), outer.surface()) else {
        return false;
    };
    let (fi, fo) = (pi.frame(), po.frame());
    let reads = Reads::WithEllipses;
    let Ok(ri) = face_region_reading(inner, Side::A, fi, res, reads) else {
        return false;
    };
    if !ri.holes().is_empty() {
        return false;
    }
    let Some(ri) = carried(&ri, fi, fo, res) else {
        return false;
    };
    let keeps = near(&ri, res, seen);
    let Ok(ro) = face_region_keeping(outer, Side::A, fo, res, reads, &keeps) else {
        return false;
    };
    scx_planar::boolean(
        &[&ri],
        &[&ro],
        scx_planar::RegionOp::Subtract,
        res,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .is_ok_and(|left| left.is_empty())
}

/// Whether a hole of a region may bound it where `inner` is, asked of the hole's segments: the two's
/// boxes are not clear of each other. A hole round `inner` has it in its box. True where one has no box.
///
/// Both are boxed as the subtraction has them, by their segments: those run between the vertices, and
/// an edge may end off its vertex by all the two record, so its own box need not hold them.
///
/// perf: `inner`'s segments are read here, once, and each hole's once when it is asked for.
fn near(inner: &Region, res: Resolution, seen: &dyn Fn(usize)) -> impl Fn(&[Segment]) -> bool {
    let boxed = move |run: &[Segment]| {
        seen(run.len());
        (run.iter().map(Segment::bounds))
            .reduce(|a, b| Some(a?.union(b?)))
            .flatten()
            .map(|b| [b.min(), b.max()])
    };
    // Past what the subtraction reads as touching, and the rounding of a place on the plane.
    let clear = move |a: f64, b: f64| b - a > 16.0 * res.zone().mm() + 1e-12 * (a.abs() + b.abs());
    let apart = move |[lo, hi]: [Point2; 2], [from, to]: [Point2; 2]| {
        clear(hi.x, from.x) || clear(hi.y, from.y) || clear(to.x, lo.x) || clear(to.y, lo.y)
    };
    let inner = boxed(inner.outer().segments());
    move |hole| inner.zip(boxed(hole)).is_none_or(|(a, b)| !apart(a, b))
}

/// The region `r` of the plane `from` carried onto the plane `to` by the foot along `to`'s
/// normal: an affine map of the uv coordinates, so a line's ends are carried, and a circle's
/// arc becomes the arc of the ellipse its two radii are carried to (conjugate semi-diameters,
/// turned to the ellipse's axes). One carried to a circle within its coordinates' rounding
/// (planes parallel to rounding) stays a circle. `None` for a cubic, a conic or a Bezier, or
/// where the carried loops are no region.
fn carried(r: &Region, from: &Frame, to: &Frame, res: Resolution) -> Option<Region> {
    let o = crate::planar::local(to, from.origin()).0;
    let col = |v: scx_num::vector3d::Vec3| Vec2::new(v.dot(*to.x()), v.dot(*to.y()));
    let (mx, my) = (col(from.x().as_vec()), col(from.y().as_vec()));
    let map = |v: Vec2| mx * v.x + my * v.y;
    let at = |p: Point2| o + map(p - Point2::new(0.0, 0.0));
    let det = mx.x * my.y - mx.y * my.x;
    let turn = |s: Sense| if det < 0.0 { s.reversed() } else { s };
    // The ellipse `c + u cos phi + v sin phi` by its axes: its major semi-axis and ratio, and
    // its radius where it is a circle to its coordinates' rounding.
    let axes = |u: Vec2, v: Vec2, c: Point2| -> (Vec2, f64, Option<f64>) {
        let phi = 0.5 * fmath::atan2(2.0 * u.dot(v), u.dot(u) - v.dot(v));
        let (sp, cp) = fmath::sin_cos(phi);
        let a = u * cp + v * sp;
        let b = v * cp - u * sp;
        let (la, lb) = (a.length(), b.length());
        let round = 4.0 * f64::EPSILON * (la + c.x.abs().max(c.y.abs()));
        (
            a,
            lb / la,
            ((la - lb).abs() <= round).then_some(0.5 * (la + lb)),
        )
    };
    let seg = |s: &Segment| -> Option<Vec<Segment>> {
        Some(match *s {
            Segment::Line { start, end } => vec![Segment::line(at(start), at(end))],
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let r = (start - centre).length();
                let c = at(centre);
                let (major, ratio, circle) =
                    axes(map(Vec2::new(r, 0.0)), map(Vec2::new(0.0, r)), c);
                let ends = [at(start), at(end)];
                if circle.is_some() {
                    vec![Segment::arc(c, ends[0], ends[1], turn(sense))]
                } else {
                    vec![Segment::ellipse(c, major, ratio, ends, turn(sense))]
                }
            }
            Segment::Circle {
                centre,
                radius,
                seam,
                sense,
            } => {
                let c = at(centre);
                let seam = seam.as_vec() * radius;
                let (s0, s1) = (at(centre + seam), at(centre - seam));
                let (major, ratio, circle) =
                    axes(map(Vec2::new(radius, 0.0)), map(Vec2::new(0.0, radius)), c);
                match circle {
                    Some(rc) => vec![Segment::circle_seamed_at(c, rc, s0, turn(sense))?],
                    None => vec![
                        Segment::ellipse(c, major, ratio, [s0, s1], turn(sense)),
                        Segment::ellipse(c, major, ratio, [s1, s0], turn(sense)),
                    ],
                }
            }
            Segment::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                sense,
            } => {
                let c = at(centre);
                let (m, q, circle) = axes(map(major), map(major.perp() * ratio), c);
                let ends = [at(start), at(end)];
                if circle.is_some() {
                    vec![Segment::arc(c, ends[0], ends[1], turn(sense))]
                } else {
                    vec![Segment::ellipse(c, m, q, ends, turn(sense))]
                }
            }
            _ => return None,
        })
    };
    let lp = |l: &scx_planar::Loop| -> Option<Vec<Segment>> {
        let mut out = Vec::new();
        for s in l.segments() {
            out.extend(seg(s)?);
        }
        Some(out)
    };
    let outer = lp(r.outer())?;
    let holes = r.holes().iter().map(lp).collect::<Option<Vec<_>>>()?;
    Region::new(outer, holes, res).ok()
}

/// The accuracy of a recorded bound.
pub(crate) fn recorded(r: Option<&Recorded>) -> Option<Accuracy> {
    r.map(|r| r.acc)
}

/// The reach of a test over the region `bx` of `face`: the face's own accuracy joined with
/// the records of those of its rim edges and their end vertices whose boxes (grown by their
/// own records and the resolution) meet `bx`. A record counts where it is (research 98,
/// PF2329 S3; the cross check's pair reach, rulings 12-08 PF2329 S2): an edge's or vertex's
/// record reaches a test about that entity, never one across the face's middle or at the far
/// side of its rim. `None` where nothing is recorded there. An entity's box is built only
/// when its record would raise the reach, so a rim with no records costs a pass over its
/// uses.
pub(crate) fn accuracy_near(face: Face<'_>, bx: &Extent3d) -> Option<Accuracy> {
    match accuracy_near_paid(face, bx, || Ok::<(), Infallible>(())) {
        Ok(worst) => worst,
        Err(never) => match never {},
    }
}

/// [`accuracy_near`], `pay` asked before each use of the rim is read.
///
/// # Errors
///
/// Those of `pay`.
pub(crate) fn accuracy_near_paid<E>(
    face: Face<'_>,
    bx: &Extent3d,
    mut pay: impl FnMut() -> Result<(), E>,
) -> Result<Option<Accuracy>, E> {
    let mut worst = face.accuracy();
    let mut take = |r: Option<&Recorded>, at: &dyn Fn() -> Option<Extent3d>| {
        if let Some(r) = r
            && worst.is_none_or(|w| r.acc > w)
            && at().is_none_or(|b| !b.are_disjoint(bx, 0.0))
        {
            worst = Some(r.acc);
        }
    };
    let mut edges = std::collections::BTreeSet::new();
    let mut vertices = std::collections::BTreeSet::new();
    for u in face.uses() {
        pay()?;
        let e = u.edge();
        if !edges.insert(e.id()) {
            continue;
        }
        take(e.accuracy(), &|| e.bounding_box());
        for v in [e.start(), e.end()] {
            if vertices.insert(v.id()) {
                take(v.accuracy(), &|| v.bounding_box());
            }
        }
    }
    Ok(worst)
}

/// The nearest point of a face's surface to `p`, its uv placed in the face's uv box, and
/// where that uv lies against the face (`None` when the face's test cannot tell).
pub(crate) struct FaceFoot {
    /// The uv.
    pub(crate) uv: Point2,
    /// The point.
    pub(crate) point: Point3,
    /// The distance from `p`.
    pub(crate) distance: f64,
    /// Where the uv lies against the face.
    pub(crate) side: Option<UvSide>,
}

/// The foot of `p` on `face` of `side`: a closed form on every analytic kind, one unit.
pub(crate) fn face_foot(
    face: Face<'_>,
    side: Side,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceFoot, BooleanError> {
    let (uv, point, distance) = surface_foot(face, side, p, budget, stop)?;
    Ok(FaceFoot {
        uv,
        point,
        distance,
        side: face.contains_uv(uv),
    })
}

/// [`face_foot`] without where the uv lies against the face (its uv, point and distance),
/// for a caller that reads only the surface there: the face's boundary is not read.
pub(crate) fn surface_foot(
    face: Face<'_>,
    side: Side,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point2, Point3, f64), BooleanError> {
    moved_foot(face.surface(), face, side, p, budget, stop)
}

/// [`surface_foot`] on `surface`, the surface of `face` or that moved with `p`, its uv the same.
pub(crate) fn moved_foot(
    surface: &Surface,
    face: Face<'_>,
    side: Side,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point2, Point3, f64), BooleanError> {
    budget.charge(1)?;
    let operand = side.operand();
    let uv_box = face.uv_box().ok_or_else(|| {
        BooleanError::Defect(BooleanDefect::NoUvBox {
            operand,
            face: face.id(),
        })
    })?;
    let foot = surface
        .invert(p, None, Some(&uv_box), budget, stop)
        .map_err(|e| BooleanError::of_surface(e, operand, face.id(), NurbsSite::SurfaceFoot))?
        .into_foot();
    Ok((foot.at, foot.point, foot.distance))
}

/// A point's foot on an edge, inside its interval ([`edge_foot`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct EdgeFoot {
    /// The edge curve's parameter.
    pub(crate) t: f64,
    /// The point.
    pub(crate) point: Point3,
    /// The distance from the point it is the foot of.
    pub(crate) distance: f64,
    /// [`Owed::NurbsEdgeFoot`] for a foot within reach on a curved NURBS edge (degree 2 or
    /// more): the foot is certified, but what the Boolean builds from a point on such an
    /// edge follows the pin unproven (80 `BO23k` as built). `None` otherwise.
    pub(crate) owed: Option<Owed>,
}

impl EdgeFoot {
    /// The foot, refused as [`BooleanUnsupported::Nurbs`] at `edge` of `side` where it owes a
    /// proof: for a caller whose reading of a point on a curved NURBS edge is not ported yet.
    pub(crate) const fn certified(self, edge: EdgeId, side: Side) -> Result<Self, BooleanError> {
        match self.owed {
            None => Ok(self),
            Some(_) => Err(nurbs_at(edge, side, NurbsSite::EdgeFoot)),
        }
    }
}

/// [`BooleanUnsupported::Nurbs`] at `edge` of `side`, refused by `site`.
pub(crate) const fn nurbs_at(edge: EdgeId, side: Side, site: NurbsSite) -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::Nurbs {
        operand: side.operand(),
        at: Entity::Edge(edge),
        site,
    })
}

/// The foot of `p` on `edge` of `side` inside its interval; `None` for a collapsed edge or
/// a foot outside the interval (the nearest point is then an end, which the vertex tests
/// cover). One unit, and a NURBS edge's search.
///
/// A NURBS edge (a traced intersection, a lofted or swept rim) is `None` without a search
/// when its control hull over the interval lies farther than `reach` from `p`: the curve
/// lies in it, so no foot is within `reach`. A nearer one is inverted by the certified
/// search over its Bézier pieces ([`Curve::invert_within`], research 77 RY4), charged to
/// `budget` and polled against `stop`: a foot farther than `reach` is `None`, so `p` is
/// proved clear of the edge (80 `BO23h` as built). A foot within `reach` of a curved one
/// (degree 2 or more) is returned owing [`Owed::NurbsEdgeFoot`]: the pin drops the point on
/// the curve and builds on it, and what that builds (a contact, a boundary sample) is not
/// proved yet (80 `BO23k` as built). A foot at an end of the edge, within `reach` of `p`, is
/// that end vertex's own coincidence, which the vertex tests cover: `None`, as a foot
/// outside the interval (research 80 `BL15t`: a traced edge of a cut ending on the other
/// body's vertex). A polyline's foot (degree 1, a closed form) is answered as any other
/// curve's.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`] from the search;
/// [`BooleanUnsupported::Nurbs`] at the edge for a NURBS edge whose weights are not all
/// positive.
pub(crate) fn edge_foot(
    edge: Edge<'_>,
    side: Side,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeFoot>, BooleanError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    budget.charge(1)?;
    if let Curve::Nurbs(n) = curve
        && hull_beyond(n, *interval, p, reach)
    {
        return Ok(None);
    }
    foot_on((edge.id(), side), (curve, interval), p, reach, budget, stop)
}

/// [`edge_foot`] for a caller that pays for the hull test too: one unit a span, `stop` asked at each.
///
/// # Errors
///
/// As [`edge_foot`].
pub(crate) fn edge_foot_by_span(
    edge: Edge<'_>,
    side: Side,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeFoot>, BooleanError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    budget.charge(1)?;
    if let Curve::Nurbs(n) = curve
        && hull_beyond_by_span(n, *interval, p, reach, budget, stop)?
    {
        return Ok(None);
    }
    foot_on((edge.id(), side), (curve, interval), p, reach, budget, stop)
}

/// [`edge_foot`]'s search, past its hull test.
fn foot_on(
    (edge, side): (EdgeId, Side),
    (curve, interval): (&Curve, &Extent1d),
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeFoot>, BooleanError> {
    let inv = curve
        .invert_within(p, Some(interval), budget, stop)
        .map_err(|e| match e {
            CurveError::Exhausted(x) => BooleanError::of_budget(x),
            CurveError::Stopped => BooleanError::Cancelled,
            _ => nurbs_at(edge, side, NurbsSite::CurveSearch),
        })?;
    if !inv.is_inside() {
        return Ok(None);
    }
    let f = inv.foot();
    let mut owed = None;
    if let Curve::Nurbs(n) = curve
        && n.degree() > 1
    {
        // the foot at an end of the edge, `p` within reach of that end: the end vertex's
        // own coincidence, which the vertex tests cover (as a foot outside the interval)
        let at_end = [interval.min(), interval.max()].into_iter().any(|t| {
            let q = curve.point(t);
            (q - p).length() <= reach && (q - f.point).length() <= reach
        });
        if at_end || f.distance > reach {
            return Ok(None);
        }
        owed = Some(Owed::NurbsEdgeFoot);
    }
    Ok(Some(EdgeFoot {
        t: f.at,
        point: f.point,
        distance: f.distance,
        owed,
    }))
}

/// Charges `units`, `stop` asked first.
pub(crate) fn pay(units: u64, budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
    stop.check()?;
    budget.charge(units)?;
    Ok(())
}

/// The smallest distance between two of `points` under `nearest`, else that: swept along x, a pair
/// compared only while its x gap is below the best so far. `pay` is told of the work before it is done.
fn nearest_two<E>(
    mut points: Vec<Point3>,
    mut nearest: f64,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<f64, E> {
    let n = points.len() as u64;
    pay(n * u64::from(n.checked_ilog2().unwrap_or(0)))?;
    points.sort_by(|p, q| p.x.total_cmp(&q.x));
    for (i, p) in points.iter().enumerate() {
        for q in points.iter().skip(i + 1) {
            if q.x - p.x >= nearest {
                break;
            }
            pay(1)?;
            nearest = nearest.min(p.distance(*q));
        }
    }
    Ok(nearest)
}

/// Whether the curve over `interval` passes within `reach` of `p`, its ends included: the
/// foot of `p` on that piece ([`Curve::invert_within`], [`Curve::foot_within`]), a NURBS
/// curve's skipped without a search when its control hull lies farther ([`hull_beyond`]).
/// Unlike [`edge_foot`], a foot at an end counts. One unit, and one a span of the hull test, which
/// asks `stop` at each: a curve may have any number of knots.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`] from the search; a build
/// defect for a NURBS curve whose weights are not all positive (a draft edge's own curve).
pub(crate) fn passes_within(
    curve: &Curve,
    interval: Extent1d,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    budget.charge(1)?;
    if let Curve::Nurbs(n) = curve
        && hull_beyond_by_span(n, interval, p, reach, budget, stop)?
    {
        return Ok(false);
    }
    let inv = curve
        .invert_within(p, Some(&interval), budget, stop)
        .map_err(|e| match e {
            CurveError::Exhausted(x) => BooleanError::of_budget(x),
            CurveError::Stopped => BooleanError::Cancelled,
            _ => BooleanError::Defect(BooleanDefect::Build),
        })?;
    Ok(curve.foot_within(&interval, p, inv).distance <= reach)
}

/// How many branches of `curve` over `interval` leave the ball of radius `reach` about `p`: two
/// for each time it passes through, one where it ends inside. `None` where the curve's own
/// enclosures do not decide it. An edge wholly inside leaves by none.
///
/// Unlike [`passes_within`], whose rounded nearest point is one place and no proof, this walks
/// the whole edge and counts where it crosses the ball's surface. Each piece is halved until its
/// enclosure ([`Curve::enclose_jet_over`]) lies on one side, or the distance from `p` only grows
/// or only shrinks along it. Between two places proved on a side, one way all along, there is one
/// crossing where the sides differ and none where they agree. So a stretch outside between two
/// passages is never read over, however short, and at coordinates where `reach` is not told from
/// the rounding the answer is `None`.
///
/// A unit is charged, and `stop` read, for every knot span passed over and every piece.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
pub(crate) fn branches_within(
    curve: &Curve,
    interval: Extent1d,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<u32>, BooleanError> {
    let mut tick = || {
        budget.charge(1)?;
        stop.check().map_err(|_| BooleanError::Cancelled)
    };
    let (from, to) = (interval.min(), interval.max());
    let far = Ivl::from(reach).square();
    let away = |q: Point3<Ivl>| [(q.x, p.x), (q.y, p.y), (q.z, p.z)].map(|(q, p)| q - Ivl::from(p));
    let square = |[x, y, z]: [Ivl; 3]| x.square() + y.square() + z.square();
    let at = |t: f64| square(away(curve.point_over(Ivl::from(t))));
    // `Some(true)` in reach, `Some(false)` out of it.
    let settled = |d: Ivl| {
        if d.hi <= far.lo {
            Some(true)
        } else if d.lo > far.hi {
            Some(false)
        } else {
            None
        }
    };
    tick()?;
    let (Some(starts), Some(ends)) = (settled(at(from)), settled(at(to))) else {
        return Ok(None);
    };
    let mut branches = 0;
    // The side of the last place proved on one, and which way the distance has gone since:
    // `None` where nothing lies between.
    let mut side = starts;
    let mut way: Option<bool> = None;
    let mut lo = from;
    let knots = match curve {
        Curve::Nurbs(n) => n.knots(),
        _ => &[],
    };
    for &k in knots.iter().chain([&to]) {
        tick()?;
        let hi = k.min(to);
        if hi <= lo {
            continue;
        }
        // The pieces still to read, the earliest last, and how often each was halved.
        let mut pieces = vec![(lo, hi, 0)];
        lo = hi;
        while let Some((a, b, halved)) = pieces.pop() {
            tick()?;
            let jet = curve.enclose_jet_over(a, b);
            let off = away(jet.point);
            let proved = if let Some(here) = settled(square(off)) {
                Some(here)
            } else {
                let [d] = jet.d;
                let [x, y, z] = off;
                let slope = x * d.x + y * d.y + z * d.z;
                let mid = a + (b - a) / 2.0;
                if slope.lo > 0.0 || slope.hi < 0.0 {
                    let grows = slope.lo > 0.0;
                    if way.is_some_and(|w| w != grows) {
                        // It turned at a place on neither side: a graze.
                        return Ok(None);
                    }
                    way = Some(grows);
                    settled(at(b))
                } else if halved < HALVINGS && a < mid && mid < b {
                    pieces.extend([(mid, b, halved + 1), (a, mid, halved + 1)]);
                    continue;
                } else {
                    return Ok(None);
                }
            };
            if let Some(here) = proved {
                branches += u32::from(here != side);
                (side, way) = (here, None);
            }
        }
    }
    branches += u32::from(ends != side);
    Ok(Some(branches))
}

/// The most a piece of one knot span is halved in [`branches_within`]: a double's own digits.
const HALVINGS: u32 = 60;

/// Whether every span of `n` over `interval` has its box farther than `reach` from `p`
/// ([`span_box`]: a rational curve's weights are positive, so each span lies in its points'
/// hull, and the box holds the curve as it is stored too). `false` when `interval` runs past the knots' domain, where the end
/// pieces continue beyond the hull.
fn hull_beyond(n: &NurbsCurve<3>, interval: Extent1d, p: Point3, reach: f64) -> bool {
    inside_domain(n, interval)
        && (n.degree()..n.points().len()).all(|j| span_beyond(n, j, interval, p, reach))
}

/// [`hull_beyond`], one unit a span read, `stop` asked at each: a curve may have any number of knots.
pub(crate) fn hull_beyond_by_span(
    n: &NurbsCurve<3>,
    interval: Extent1d,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if !inside_domain(n, interval) {
        return Ok(false);
    }
    for j in n.degree()..n.points().len() {
        stop.check()?;
        budget.charge(1)?;
        if !span_beyond(n, j, interval, p, reach) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `interval` stays within the knots' domain of `n`.
fn inside_domain(n: &NurbsCurve<3>, interval: Extent1d) -> bool {
    let domain = n.domain();
    interval.min() >= domain.min() && interval.max() <= domain.max()
}

/// [`hull_beyond`] of the span from knot `j` alone: true where it holds nothing of `interval`.
fn span_beyond(n: &NurbsCurve<3>, j: usize, interval: Extent1d, p: Point3, reach: f64) -> bool {
    let knots = n.knots();
    let (Some(&k0), Some(&k1)) = (knots.get(j), knots.get(j + 1)) else {
        return false;
    };
    if k1 <= k0 || k1 < interval.min() || k0 > interval.max() {
        return true;
    }
    // the span as stored as well as its control points (row PF8573)
    let SpanBox { lo, hi } = span_box(n, j);
    let gap2: f64 = [p.x, p.y, p.z]
        .iter()
        .zip(lo.iter().zip(&hi))
        .map(|(&x, (&l, &h))| {
            let g = (l - x).max(x - h).max(0.0);
            g * g
        })
        .sum();
    gap2 > reach * reach
}

#[cfg(test)]
mod tests {
    use scx_brep::{Brep, Document};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::block;

    use scx_num::budget::{Budget, Stop};

    use super::{
        Operands, branches_within, held_in, hull_beyond, near, nearest_two, passes_within, pay,
    };
    use crate::error::BooleanError;

    /// A curve of degree one through `points`, its knots one apart.
    fn chain(points: Vec<[f64; 3]>) -> scx_curve::Curve {
        let last = (points.len() - 1) as f64;
        let mut k = vec![0.0];
        k.extend((0..points.len()).map(|i| i as f64));
        k.push(last);
        let k = scx_nurbs::KnotVector::new(1, k).unwrap();
        let n = scx_nurbs::NurbsCurve::new(k, points, None).unwrap();
        scx_curve::Curve::Nurbs(std::sync::Arc::new(n))
    }

    fn whole(c: &scx_curve::Curve) -> scx_num::extent1d::Extent1d {
        let scx_curve::Curve::Nurbs(n) = c else {
            panic!("a net")
        };
        n.domain()
    }

    /// The hull test of a long curve is paid for span by span, and stops at a stop: the curve's last
    /// span alone comes near the point.
    #[test]
    fn a_long_curves_hull_test_is_paid_for() {
        let mut points = vec![[1.0, 0.0, 0.0]; 1000];
        points.push([0.0; 3]);
        let c = chain(points);
        let scx_curve::Curve::Nurbs(n) = &c else {
            panic!("a net")
        };
        let read = |b: &mut Budget, s: &Stop| {
            super::hull_beyond_by_span(n, whole(&c), Point3::ORIGIN, 1e-5, b, s)
        };
        assert!(!read(&mut Budget::new(1000), &Stop::new()).unwrap());
        let short = read(&mut Budget::new(999), &Stop::new());
        assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
        let stop = Stop::new();
        stop.set();
        let stopped = read(&mut Budget::new(1000), &stop);
        assert!(matches!(stopped, Err(BooleanError::Cancelled)));
    }

    /// The branches at a point are counted run by run, and only on proof; a walk cut short by
    /// its budget or a stop is an error, never an answer.
    #[test]
    fn a_net_curves_unfinished_search_is_no_answer() {
        let k = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[0.0; 3], [1.0, 2.0, 0.0], [2.0, 0.0, 0.0]];
        let n = scx_nurbs::NurbsCurve::new(k, points, None).unwrap();
        let parabola = scx_curve::Curve::Nurbs(std::sync::Arc::new(n));
        // There and back through one point, and a turn at it.
        let twice = chain(vec![
            [-1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
        ]);
        let turn = chain(vec![[-1.0, 0.0, 0.0], [0.0; 3], [-1.0, 1.0, 0.0]]);
        let inside = chain(vec![[-1e-6, 0.0, 0.0], [1e-6, 0.0, 0.0]]);
        let top = |up: f64| Point3::new(1.0, 1.0 + up, 0.0);
        for (curve, p, branches) in [
            (&parabola, top(0.0), Some(2)),
            (&parabola, top(0.99e-5), Some(2)),
            (&parabola, top(1.01e-5), Some(0)),
            (&parabola, Point3::ORIGIN, Some(1)),
            (&parabola, Point3::new(2.0, 0.0, 0.0), Some(1)),
            (&twice, Point3::ORIGIN, Some(4)),
            (&turn, Point3::ORIGIN, Some(2)),
            (&inside, Point3::ORIGIN, Some(0)),
        ] {
            let read = |budget: &mut Budget, stop: &Stop| {
                branches_within(curve, whole(curve), p, 1e-5, budget, stop)
            };
            let mut budget = Budget::new(1 << 20);
            assert_eq!(read(&mut budget, &Stop::new()).unwrap(), branches);
            for short in 0..budget.used() {
                let got = read(&mut Budget::new(short), &Stop::new());
                assert!(
                    matches!(got, Err(BooleanError::Exhausted { .. })),
                    "{got:?}"
                );
            }
            let stop = Stop::new();
            stop.set();
            let got = read(&mut Budget::unlimited(), &stop);
            assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
        }
    }

    /// A curve that dips into the reach, out by a hundredth of it, and in again passes twice, not
    /// once, whole or in two spans, either way round (t2 1354V). One that stays in at the turn
    /// passes once, and one that turns on the reach itself is undecided.
    #[test]
    fn a_short_stretch_outside_parts_two_passages() {
        let r = 1e-5;
        let net = |knots: Vec<f64>, points: Vec<[f64; 3]>| {
            let points = points.iter().map(|p| p.map(|x| x * r)).collect();
            let k = scx_nurbs::KnotVector::new(2, knots).unwrap();
            let n = scx_nurbs::NurbsCurve::new(k, points, None).unwrap();
            scx_curve::Curve::Nurbs(std::sync::Arc::new(n))
        };
        for (h, branches) in [
            (0.9, Some(2)),
            (0.99, Some(2)),
            (1.0, None),
            (1.0001, Some(4)),
            (1.01, Some(4)),
            (1.02, Some(4)),
            (1.04, Some(4)),
            (1.06, Some(4)),
            (1.2, Some(4)),
        ] {
            let whole_ = vec![
                [h - 3.6, -0.8, 0.0],
                [h + 3.6, 0.0, 0.0],
                [h - 3.6, 0.8, 0.0],
            ];
            let halves = vec![whole_[0], [h, -0.4, 0.0], [h, 0.4, 0.0], whole_[2]];
            for (knots, mut points) in [
                (vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], whole_),
                (vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0], halves),
            ] {
                for _ in 0..2 {
                    points.reverse();
                    let c = net(knots.clone(), points.clone());
                    let mut budget = Budget::new(1 << 20);
                    let read = |budget: &mut Budget, stop: &Stop| {
                        branches_within(&c, whole(&c), Point3::ORIGIN, r, budget, stop)
                    };
                    let got = read(&mut budget, &Stop::new()).unwrap();
                    assert_eq!(got, branches, "h {h}, {} poles", points.len());
                    for short in 0..budget.used() {
                        let got = read(&mut Budget::new(short), &Stop::new());
                        assert!(
                            matches!(got, Err(BooleanError::Exhausted { .. })),
                            "{got:?}"
                        );
                    }
                }
            }
        }
    }

    /// Far out, a foot four parts in ten thousand past the reach and one as far inside it are
    /// both within the rounding: neither is a passage, neither is clear (t2 1349N).
    #[test]
    fn a_foot_not_told_from_the_reach_is_undecided() {
        for (x, off, reach) in [
            (67_108_864.0_f64, 687.0, 1.023_841_858_3e-5),
            (134_217_728.0, 351.0, 1.047_683_716_2e-5),
        ] {
            let u = x.next_up() - x;
            let a = x + off * u;
            let c = chain(vec![[a, 0.0, 0.0], [a + u, 1.0, 0.0]]);
            let p = Point3::new(x, 0.375, 0.0);
            let mut budget = Budget::new(1 << 20);
            let got = branches_within(&c, whole(&c), p, reach, &mut budget, &Stop::new());
            assert_eq!(got.unwrap(), None, "{x}");
        }
    }

    /// Every span passed over is charged and reads the stop, on the way to a clear answer too.
    #[test]
    fn a_long_nets_spans_are_charged_and_stopped() {
        let spans = 65_536_i32;
        let c = chain((0..=spans).map(|i| [f64::from(i), 0.0, 0.0]).collect());
        let end = f64::from(spans);
        for (y, branches) in [(0.0, 1), (1.0, 0)] {
            let p = Point3::new(end, y, 0.0);
            let mut budget = Budget::new(1 << 24);
            let got = branches_within(&c, whole(&c), p, 1e-5, &mut budget, &Stop::new());
            assert_eq!(got.unwrap(), Some(branches));
            assert!(budget.used() > u64::from(spans.unsigned_abs()));
            for short in [0, 1, 1_000, budget.used() - 1] {
                let mut short = Budget::new(short);
                let got = branches_within(&c, whole(&c), p, 1e-5, &mut short, &Stop::new());
                assert!(
                    matches!(got, Err(BooleanError::Exhausted { .. })),
                    "{got:?}"
                );
            }
            let stop = Stop::new();
            std::thread::scope(|s| {
                let walk = s.spawn(|| {
                    loop {
                        let mut all = Budget::unlimited();
                        let got = branches_within(&c, whole(&c), p, 1e-5, &mut all, &stop);
                        if got.is_err() {
                            return (got, all.used());
                        }
                    }
                });
                std::thread::sleep(std::time::Duration::from_millis(30));
                stop.set();
                let (got, _) = walk.join().unwrap();
                assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
            });
        }
    }

    /// A curve whose control points stand `2^-16` off the origin and whose stored numerators
    /// are zero there, at a weight of `2^-1060`: it passes through the origin, and no span of
    /// it is beyond a reach of `2^-18` (row PF8573).
    #[test]
    fn a_curve_whose_numerators_underflow_is_not_beyond() {
        use scx_nurbs::{Approach, KnotVector, NurbsCurve};
        let y = 1.0 / 65_536.0;
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[-1.0, y, 0.0], [0.0, y, 0.0], [1.0, y, 0.0]];
        let c = NurbsCurve::new(k, points, Some(vec![f64::from_bits(1 << 14); 3])).unwrap();
        assert_eq!(c.point(0.5, Approach::Above).unwrap(), [0.0; 3]);
        assert!(!hull_beyond(&c, c.domain(), Point3::ORIGIN, y / 4.0));
        assert!(hull_beyond(&c, c.domain(), Point3::new(0.0, 1.0, 0.0), 0.5));
    }

    /// A line of 1,000 spans: whether it passes near a point far from all of them is charged a
    /// unit each, and stops when told to.
    #[test]
    fn a_long_curve_is_charged_and_stops() {
        use scx_curve::Curve;
        use scx_nurbs::{KnotVector, NurbsCurve};
        let n = 1000_u32;
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(f64::from));
        knots.push(f64::from(n));
        let points = (0..=n).map(|i| [f64::from(i), 0.0, 0.0]).collect();
        let line = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        let (domain, curve) = (line.domain(), Curve::Nurbs(std::sync::Arc::new(line)));
        let far = Point3::new(0.0, 5.0, 0.0);
        let ask = |units: u64, stop: &Stop| {
            passes_within(&curve, domain, far, 1.0, &mut Budget::new(units), stop)
        };
        assert!(!ask(1001, &Stop::new()).unwrap());
        let short = ask(1000, &Stop::new());
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{short:?}"
        );
        let stop = Stop::new();
        stop.set();
        let cancelled = ask(1001, &stop);
        assert!(
            matches!(cancelled, Err(BooleanError::Cancelled)),
            "{cancelled:?}"
        );
    }

    /// 4,096 points of one x, which the sweep compares all with each other, 8,386,560 pairs: a short
    /// grant ends it, and so does a stop set while it runs.
    #[test]
    fn a_sweep_of_points_of_one_x_is_paid_for_and_stops() {
        let points: Vec<Point3> = (0..4096)
            .map(|i| Point3::new(0.0, f64::from(i), 1.0))
            .collect();
        let all = 4096 * 12 + 4096 * 4095 / 2;
        let run = |units: u64, stop_at: u64| {
            let (mut budget, stop, mut asked) = (Budget::new(units), Stop::new(), 0);
            let got = nearest_two(points.clone(), f64::INFINITY, &mut |n| {
                asked += 1;
                if asked == stop_at {
                    stop.set();
                }
                pay(n, &mut budget, &stop)
            });
            (got, asked)
        };
        let (got, _) = run(all, u64::MAX);
        assert_eq!(got.unwrap(), 1.0);
        let (got, _) = run(all - 1, u64::MAX);
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{got:?}"
        );
        let (got, asked) = run(60_000, u64::MAX);
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{got:?}"
        );
        assert!(asked < 60_000, "{asked}");
        let (got, asked) = run(all, 5_000);
        assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
        assert_eq!(asked, 5_000);
    }

    /// An axis block of side `s` with its low corner at `(x, 0, 0)`.
    fn cube(x: f64, s: f64, doc: Document) -> Brep {
        let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        block(&frame, [Length::from_mm(s); 3], &doc).unwrap().body
    }

    /// The pin's capture distance (`intersect_insert_relate`): upstream's 0.01 mm at the
    /// default zone (2000 approximation tolerances of 5e-6 are 0.01 too), held below half the
    /// nearest two vertices of either operand: two unit cubes give 0.01; a 0.004 cube beside
    /// a unit cube gives 0.002, whichever operand holds it.
    #[test]
    fn the_capture_distance_is_the_pins() {
        let doc = Document::default();
        let (big, far) = (cube(0.0, 1.0, doc), cube(5.0, 1.0, doc));
        assert_eq!(Operands { a: &big, b: &far }.capture(), 0.01);
        let small = cube(5.0, 0.004, doc);
        let got = Operands { a: &big, b: &small }.capture();
        assert!((got - 0.002).abs() < 1e-15, "{got}");
        let got = Operands { a: &small, b: &big }.capture();
        assert!((got - 0.002).abs() < 1e-15, "{got}");
        // Paid for it is the same, in either order, and a grant of a few units does not do.
        for ops in [
            Operands { a: &big, b: &small },
            Operands { a: &small, b: &big },
        ] {
            let paid = |units| ops.paid_capture(&mut Budget::new(units), &Stop::new());
            assert_eq!(paid(1000).unwrap(), ops.capture());
            let short = paid(10);
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{short:?}"
            );
        }
    }

    /// A plate's face with 25 holes and a disc over it (#2478): the holes whose boxes are clear of
    /// the disc are not read, however many there are, and whether the disc is held in the face is
    /// what it is with all of them read. So also for a disc over a hole's rim, one in a hole, one
    /// that takes a hole in, one past the plate's edge and one leaning by less than the band's bar.
    #[test]
    fn a_disc_over_a_plate_reads_the_holes_near_it() {
        use crate::planar::{Reads, face_region_keeping, face_region_reading};
        use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
        use scx_surface::Surface;
        use scx_testkit::bodies::made::cylinder;
        use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

        let doc = Document::default();
        let (settings, stop) = (Settings::new(), Stop::new());
        let rod = |[x, y, z]: [f64; 3], up: Vec3, r: f64| {
            let at = Frame::new(Point3::new(x, y, z), up, Vec3::X).unwrap();
            let [r, h] = [r, 9.0].map(Length::from_mm);
            cylinder(&at, r, h, &doc).unwrap().body
        };
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let mut plate = block(&at, [50.0, 50.0, 5.0].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        for k in 0..25 {
            let [x, y] = [k % 5, k / 5].map(|i| 5.0 + 10.0 * f64::from(i));
            let mut own = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut own, &stop, &NoTrace);
            plate = crate::boolean(
                &plate,
                &rod([x, y, -2.0], Vec3::Z, 2.0),
                crate::BooleanOp::Subtract,
                &mut cx,
            )
            .unwrap()
            .body;
        }
        // the end of least height: a rod's foot, the plate's bottom
        let foot = |b: &Brep| {
            let low = |f: &scx_brep::Face<'_>| match f.surface() {
                Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 0.9 => p.frame().origin().z,
                _ => f64::INFINITY,
            };
            (b.faces().min_by(|a, b| low(a).total_cmp(&low(b))))
                .unwrap()
                .id()
        };
        let res = doc.resolution();
        let under = plate.face(foot(&plate)).unwrap();
        assert_eq!(under.loops().len(), 26);
        let Surface::Plane(wall) = under.surface() else {
            panic!("a plane")
        };
        let lean = Vec3::new(1e-4, 0.0, 1.0);
        for (name, at, up, r, held, read) in [
            ("between four holes", [10.0, 10.0], Vec3::Z, 2.0, true, 1),
            ("leaning", [10.0, 10.0], lean, 2.0, true, 1),
            ("near four, boxes met", [10.0, 10.0], Vec3::Z, 4.0, true, 5),
            ("over a rim", [7.0, 5.0], Vec3::Z, 1.0, false, 2),
            ("in a hole", [5.0, 5.0], Vec3::Z, 1.0, false, 2),
            ("a hole in it", [25.0, 25.0], Vec3::Z, 2.5, false, 2),
            ("past the edge", [50.0, 10.0], Vec3::Z, 1.5, false, 1),
        ] {
            let tool = rod([at[0], at[1], 0.0], up, r);
            let disc = tool.face(foot(&tool)).unwrap();
            let boxed = AtomicUsize::new(0);
            let seen = |n| {
                boxed.fetch_add(n, Relaxed);
            };
            assert_eq!(super::held_in_seen(disc, under, res, &seen), held, "{name}");
            assert_eq!(held_in(disc, under, res), held, "{name}");
            // a face with holes is held in none
            assert!(!held_in(under, disc, res), "{name}");
            // every hole read, as the answer was made before
            let all = |f: scx_brep::Face<'_>, on: &Frame| {
                face_region_reading(f, super::Side::A, on, res, Reads::WithEllipses).unwrap()
            };
            let Surface::Plane(own) = disc.surface() else {
                panic!("a plane")
            };
            let mine = super::carried(&all(disc, own.frame()), own.frame(), wall.frame(), res);
            let mine = mine.unwrap();
            // the disc's segments are boxed once, not again for each hole, and so is each hole's
            let holes: usize = (all(under, wall.frame()).holes().iter())
                .map(|h| h.segments().len())
                .sum();
            assert_eq!(
                boxed.into_inner(),
                mine.outer().segments().len() + holes,
                "{name}"
            );
            let by = Reads::WithEllipses;
            let some = face_region_keeping(
                under,
                super::Side::A,
                wall.frame(),
                res,
                by,
                &near(&mine, res, &|_| ()),
            );
            assert_eq!(1 + some.unwrap().holes().len(), read, "{name}");
            let left = scx_planar::boolean(
                &[&mine],
                &[&all(under, wall.frame())],
                scx_planar::RegionOp::Subtract,
                res,
                &mut Budget::unlimited(),
                &stop,
            );
            assert_eq!(left.is_ok_and(|l| l.is_empty()), held, "{name}");
        }
    }

    /// An edge may end off its vertices by all they record, and a face is read by its vertices: a hole is
    /// near where those reach it. A block's top, 1e-3 short of a plate's square hole by its lines, whose
    /// two vertices there stand 2e-3 over it, is not held in the plate's top (#2512's review); nor is
    /// it with the two planes 1e-5 of a turn apart. Short of the hole by its vertices too, it is.
    #[test]
    fn a_block_whose_vertices_reach_a_hole_is_not_held_beside_it() {
        use scx_num::cert::{Basis, Recorded};
        use scx_num::units::Accuracy;
        use scx_surface::Surface;

        let doc = Document::default();
        let solid = |at: [f64; 3], up: Vec3, size: [f64; 3]| {
            let at = Frame::new(Point3::new(at[0], at[1], at[2]), up, Vec3::X).unwrap();
            block(&at, size.map(Length::from_mm), &doc).unwrap().body
        };
        let plate = {
            use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
            let (settings, stop, mut own) = (Settings::new(), Stop::new(), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut own, &stop, &NoTrace);
            let bare = solid([0.0; 3], Vec3::Z, [20.0, 20.0, 1.0]);
            let through = solid([8.0, 8.0, -1.0], Vec3::Z, [4.0, 4.0, 3.0]);
            crate::boolean(&bare, &through, crate::BooleanOp::Subtract, &mut cx)
                .unwrap()
                .body
        };
        let top = |b: &Brep| {
            let high = |f: &scx_brep::Face<'_>| match f.surface() {
                Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 0.9 => p.frame().origin().z,
                _ => f64::NEG_INFINITY,
            };
            (b.faces().max_by(|a, b| high(a).total_cmp(&high(b))))
                .unwrap()
                .id()
        };
        let res = doc.resolution();
        let over = plate.face(top(&plate)).unwrap();
        assert_eq!(over.loops().len(), 2);
        let lean = Vec3::new(0.0, -1e-5, 1.0);
        for (at, up) in [
            ([6.0, 9.0, 0.0], Vec3::Z),
            ([6.0, 9.000_01, -0.000_005], lean),
        ] {
            for (wide, by, held) in [
                (1.999, 0.0, true),
                (1.999, 0.003, false),
                (1.9, 0.003, true),
            ] {
                let made = solid(at, up, [wide, 2.0, 1.0]);
                let mut draft = made.edit();
                for v in made.vertices().filter(|v| v.point().x > 7.0) {
                    let rec = draft.vertex_mut(v.id()).unwrap();
                    rec.point.x += by;
                    rec.accuracy = Some(std::sync::Arc::new(Recorded {
                        acc: Accuracy::new(Length::from_mm(0.004)).unwrap(),
                        basis: Basis::Stated,
                    }));
                }
                let made = draft.finish(&doc).unwrap().0;
                let own = made.face(top(&made)).unwrap();
                assert_eq!(held_in(own, over, res), held, "{up:?} {wide} {by}");
            }
        }
    }
}
