// Written for solidcorex. Apache-2.0.
//! The operands as sides, coincidence, and the two feet every test uses.

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, Face, Operand, UvSide};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::tol::coincidence_reach_3d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;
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
    /// read by `proto_vertex_contains_point` before every proto vertex lookup). Upstream's
    /// 0.01 mm, at least 2000 times the approximation tolerance (half the zone), and below
    /// half the smallest distance between two vertices of either operand, but never below the
    /// approximation tolerance: two vertices `d` apart are never both closer than `d / 2` to
    /// one point, so one point never holds two vertices of an operand. The vertices are swept
    /// along x, a pair compared only while its x gap is below the best distance so far (the
    /// pin's `nearest_vertex_pair_distance`).
    ///
    /// perf: a sort and sweep of both operands' vertices; read once per stage-4 pass, and
    /// only where a place off a point's reach is asked about.
    pub(crate) fn capture(self) -> f64 {
        // upstream's [B669] constants: 0.01 mm, and 2000 approximation tolerances
        const CAPTURE: f64 = 0.01;
        const PER_APPROX: f64 = 2000.0;
        let approx = self.a.resolution().approx().mm();
        let mut nearest = f64::INFINITY;
        for b in [self.a, self.b] {
            let mut points: Vec<Point3> = b.vertices().map(scx_brep::Vertex::point).collect();
            points.sort_by(|p, q| p.x.total_cmp(&q.x));
            for (i, p) in points.iter().enumerate() {
                for q in points.iter().skip(i + 1) {
                    if q.x - p.x >= nearest {
                        break;
                    }
                    nearest = nearest.min(p.distance(*q));
                }
            }
        }
        let capture = CAPTURE.max(PER_APPROX * approx);
        if nearest.is_finite() {
            capture.min((0.5 * nearest).max(approx))
        } else {
            capture
        }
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
    ) -> Result<Closed<Intersection>, BooleanError> {
        let reach = Accuracy::new(Length::from_mm(self.coincidence(p, q)))
            .ok_or_else(crate::imprint::unbounded)?;
        Ok(analytic::intersect(
            a,
            ae,
            b,
            be,
            [reach, reach],
            self.a.resolution(),
        ))
    }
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
    worst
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
    budget.charge(1)?;
    let operand = side.operand();
    let uv_box = face.uv_box().ok_or_else(|| {
        BooleanError::Defect(BooleanDefect::NoUvBox {
            operand,
            face: face.id(),
        })
    })?;
    let foot = face
        .surface()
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
    let inv = curve
        .invert_within(p, Some(interval), budget, stop)
        .map_err(|e| match e {
            CurveError::Exhausted(x) => BooleanError::of_budget(x),
            CurveError::Stopped => BooleanError::Cancelled,
            _ => nurbs_at(edge.id(), side, NurbsSite::CurveSearch),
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

/// Whether the curve over `interval` passes within `reach` of `p`, its ends included: the
/// foot of `p` on that piece ([`Curve::invert_within`], [`Curve::foot_within`]), a NURBS
/// curve's skipped without a search when its control hull lies farther ([`hull_beyond`]).
/// Unlike [`edge_foot`], a foot at an end counts.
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
        && hull_beyond(n, interval, p, reach)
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

/// Whether every span of `n` over `interval` has its control points' box farther than
/// `reach` from `p` (a rational curve's weights are positive, so each span lies in its
/// points' hull). `false` when `interval` runs past the knots' domain, where the end
/// pieces continue beyond the hull.
fn hull_beyond(n: &NurbsCurve<3>, interval: Extent1d, p: Point3, reach: f64) -> bool {
    let domain = n.domain();
    if interval.min() < domain.min() || interval.max() > domain.max() {
        return false;
    }
    let (deg, knots, points) = (n.degree(), n.knots(), n.points());
    let q = [p.x, p.y, p.z];
    (deg..points.len()).all(|j| {
        let (Some(&k0), Some(&k1)) = (knots.get(j), knots.get(j + 1)) else {
            return false;
        };
        if k1 <= k0 || k1 < interval.min() || k0 > interval.max() {
            return true;
        }
        let Some(span) = points.get(j - deg..=j) else {
            return false;
        };
        let (lo, hi) = span.iter().fold(
            ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
            |(mut lo, mut hi), c| {
                for ((l, h), &x) in lo.iter_mut().zip(hi.iter_mut()).zip(c) {
                    *l = l.min(x);
                    *h = h.max(x);
                }
                (lo, hi)
            },
        );
        let gap2: f64 = q
            .iter()
            .zip(lo.iter().zip(&hi))
            .map(|(&x, (&l, &h))| {
                let g = (l - x).max(x - h).max(0.0);
                g * g
            })
            .sum();
        gap2 > reach * reach
    })
}

#[cfg(test)]
mod tests {
    use scx_brep::{Brep, Document};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::block;

    use super::Operands;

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
    }
}
