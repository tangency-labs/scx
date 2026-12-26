// Written for solidcorex. Apache-2.0.
//! Where a wall lies along a plane within the coincidence and the result has nothing there
//! (PF7300): [`WarningKind::TouchNotJoined`](scx_brep::op::WarningKind::TouchNotJoined).
//!
//! A long wall leaning a hair from a plane, a rod or a net's valley, is within the coincidence
//! of it over a part of its length only. The two have no section, so stage 4 answers the pair
//! as apart, and the Boolean builds the two solids as if they stood clear. That body stands; what
//! is found here is only said.
//!
//! The rulings are [`near_rulings`]'s. Each stretch is cut to both trimmed faces by halving: a
//! piece all of which is outside either face goes, and a place inside both, its distance enclosed
//! from the wall's own point there ([`Pair::enclosed`]), is a contact. A contact that a section, a
//! lying edge or a merged point holds already is none of these: one nearer the place than the wall
//! is wide within the coincidence.
//!
//! This names a representative of each contact it detects, on the pairs nothing else answers; it is
//! no list of every contact. Left out are
//!
//! - a second stretch of one ruling: a rod over a slot across it touches on both sides of the slot,
//!   and one place is named;
//! - every pair with a section, a shared region or a stated tangent anywhere, whose search is not
//!   run, wherever else the two come near;
//! - a stretch shorter than the wall is wide within the coincidence, measured before either face's
//!   trims are read;
//! - a place that a point, a section or a lying edge of any pair passes near.
//!
//! Beyond solidcore, which says nothing of such a contact either.

use std::collections::{BTreeSet, VecDeque};

use scx_brep::{EdgeShape, Entity, Face, FaceId, Stage, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{NearRuling, near_rulings};
use scx_surface::{Plane, Surface};

use crate::boolean::Interference;
use crate::error::{BooleanError, NurbsSite};
use crate::faceface::FaceFace;
use crate::geom::{FaceFoot, Operands, Side, face_foot, passes_within};

/// The most pieces one stretch is cut into.
const PIECES: usize = 64;

/// A contact along a ruling the result does not join.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct NearTouch {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// A place of it, on the wall.
    pub(crate) at: Point3,
    /// How far the other face is from there: an estimate where there is no `bound`.
    pub(crate) gap: f64,
    /// How far `gap` may be from the true distance, where that is enclosed.
    pub(crate) bound: Option<f64>,
    /// The coincidence the two were held to: the resolution, or a face's larger accuracy.
    pub(crate) reach: f64,
    /// Whether the place is proved inside both faces and within the coincidence; else neither
    /// that nor its being clear of either is.
    pub(crate) proved: bool,
    /// How far across the wall reaches from the ruling within the coincidence.
    pub(crate) width: f64,
}

/// What a place on a ruling is.
enum Met {
    /// Outside either face, or farther than the coincidence.
    Clear,
    /// Held by what stage 4 found.
    Held,
    /// A contact nothing holds.
    Open(NearTouch),
}

/// The distance from a place on the wall to the flat face, as far as [`Pair::enclosed`] tells it.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Enclosed {
    /// The distance to the face's surface there, certified. No point of the face is nearer than its
    /// low end, whatever the trim.
    d: Ivl,
    /// Whether the point of the surface it is read to is proved inside the face's trim, so that the
    /// face is no farther than the high end either.
    on_face: bool,
}

/// What is said of a place whose distance to the flat face was read as `read` and enclosed as
/// `enclosed`, `on_wall` where it is proved inside the wall's face: the gap, its bound and whether
/// the contact is proved; `None` where it is farther than `reach`.
///
/// The interval is given only with a proved point of the face at its high end: beside the trim the
/// face is farther than its surface, by an amount nothing here bounds, and the gap is the distance
/// read, an estimate.
fn told(
    read: f64,
    enclosed: Option<Enclosed>,
    on_wall: bool,
    reach: f64,
) -> Option<(f64, Option<f64>, bool)> {
    let enclosed = enclosed.filter(|e| e.d.is_finite());
    if enclosed.is_some_and(|e| e.d.lo > reach) {
        return None;
    }
    let Some(Enclosed { d, on_face: true }) = enclosed else {
        return (read <= reach).then_some((read, None, false));
    };
    let gap = d.mid();
    let off = Ivl::from(gap);
    let bound = (off - Ivl::from(d.lo)).hi.max((Ivl::from(d.hi) - off).hi);
    Some((gap, Some(bound), on_wall && d.hi <= reach))
}

/// The contacts along rulings of the pairs of a plane and a wall that `ff` gives no section and
/// no shared region of, a representative place each, the proved ones first (the module's
/// documentation says which are left out).
///
/// # Errors
///
/// The budget's and the stop flag's, and those of the feet read.
// perf: a few operations for a plane and a cylinder's wall; for a net's, its control points once,
// and its generator's turns only where those are not all farther than the coincidence and the plane
// is not square to the rulings, where the control points show there is no stretch (PF8793).
pub(crate) fn find(
    ops: Operands<'_>,
    found: &mut Interference,
    ff: &FaceFace,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<NearTouch>, BooleanError> {
    let answered: BTreeSet<[FaceId; 2]> = ff
        .sections
        .iter()
        .map(|s| s.faces)
        .chain(ff.coincident.iter().map(|c| c.faces))
        // stated tangent along an edge, which holds the contact
        .chain(found.tangent.iter().map(|t| [t.0, t.1]))
        .collect();
    let twins = crate::twin_faces::TwinFaces::of(ops, &found.pairs);
    let mut out: Vec<NearTouch> = Vec::new();
    for at in 0..found.pairs.len() {
        stop.check()?;
        let Some(&(fa, fb)) = found.pairs.get(at) else {
            break;
        };
        if answered.contains(&[fa, fb]) || twins.stand_in(fa, fb) {
            continue;
        }
        let (Some(a), Some(b)) = (ops.a.face(fa), ops.b.face(fb)) else {
            continue;
        };
        for (wall, on, plane_side) in [(a, b, Side::B), (b, a, Side::A)] {
            if !matches!(
                wall.surface(),
                Surface::Cylinder(_) | Surface::Nurbs(_) | Surface::Procedural(_)
            ) {
                continue;
            }
            let plane: Plane = match on.surface() {
                Surface::Plane(p) => *p,
                Surface::Nurbs(_) => {
                    let read = found.readings.of(ops, plane_side, on, budget, stop)?;
                    match read.map(crate::reading::Reading::surface) {
                        Some(Surface::Plane(p)) => *p,
                        _ => continue,
                    }
                }
                _ => continue,
            };
            let Some(over) = wall.uv_enclosure().or_else(|| wall.uv_box()) else {
                continue;
            };
            let reach = ops.coincidence(wall.accuracy(), on.accuracy());
            for ruling in near_rulings(wall.surface(), &over, &plane, reach) {
                let pair = Pair {
                    faces: [fa, fb],
                    wall,
                    on,
                    plane_side,
                    plane,
                    reach,
                };
                out.extend(pair.along(ops, found, ff, &ruling, budget, stop)?);
            }
        }
    }
    out.sort_by_key(|t| !t.proved);
    let mut one: Vec<NearTouch> = Vec::with_capacity(out.len());
    for t in out {
        // A wall's seam along the ruling gives the contact once for each side of it.
        let same = |o: &NearTouch| (o.at - t.at).length() <= o.width + t.width;
        if !one.iter().any(same) {
            one.push(t);
        }
    }
    Ok(one)
}

/// A wall and a plane face of one pair.
struct Pair<'a> {
    faces: [FaceId; 2],
    wall: Face<'a>,
    on: Face<'a>,
    plane_side: Side,
    /// The plane `on` is, or is read as.
    plane: Plane,
    reach: f64,
}

impl Pair<'_> {
    /// The contact along `ruling`: the first place found proved, else the first neither proved nor
    /// clear, else none.
    fn along(
        &self,
        ops: Operands<'_>,
        found: &Interference,
        ff: &FaceFace,
        ruling: &NearRuling,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<NearTouch>, BooleanError> {
        let point = |uv: Point2| self.wall.surface().point(uv);
        let [lo, hi] = ruling.strip;
        let mut may = None;
        let mut pieces = VecDeque::from([ruling.along]);
        for _ in 0..PIECES {
            let Some([a, b]) = pieces.pop_front() else {
                break;
            };
            stop.check()?;
            budget.charge(1)?;
            let corners = [(lo, a), (hi, a), (lo, b), (hi, b)].map(|(x, y)| ruling.uv(x, y));
            if Extent2d::hull(corners).and_then(|e| self.wall.side_of_cell(e))
                == Some(UvSide::Outside)
            {
                continue;
            }
            let mut feet = Vec::with_capacity(corners.len());
            for uv in corners {
                feet.push(face_foot(self.on, self.plane_side, point(uv), budget, stop)?.uv);
            }
            if Extent2d::hull(feet).and_then(|e| self.on.side_of_cell(e)) == Some(UvSide::Outside) {
                continue;
            }
            let middle = 0.5 * (a + b);
            let [low, side, other] = [1, 0, 2].map(|i: usize| ruling.across.get(i).copied());
            for across in [low, side, other].into_iter().flatten() {
                match self.met(ops, found, ff, (ruling, across, middle), budget, stop)? {
                    Met::Open(t) if t.proved => return Ok(Some(t)),
                    Met::Open(t) => may = may.or(Some(t)),
                    // the rulings beside it are nearer than what holds it reaches
                    Met::Held => break,
                    Met::Clear => {}
                }
            }
            let long = (point(ruling.uv(ruling.across[1], b))
                - point(ruling.uv(ruling.across[1], a)))
            .length();
            if long > 2.0 * ruling.width {
                pieces.extend([[a, middle], [middle, b]]);
            }
        }
        Ok(may)
    }

    /// What the wall's place `across` the rulings and `along` them is.
    fn met(
        &self,
        ops: Operands<'_>,
        found: &Interference,
        ff: &FaceFace,
        (ruling, across, along): (&NearRuling, f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Met, BooleanError> {
        let uv = ruling.uv(across, along);
        let at = self.wall.surface().point(uv);
        let foot = face_foot(self.on, self.plane_side, at, budget, stop)?;
        let sides = [self.wall.contains_uv(uv), foot.side];
        if sides.contains(&Some(UvSide::Outside)) {
            return Ok(Met::Clear);
        }
        let enclosed = self.enclosed(uv, at, &foot);
        // The foot on a net is the nearest point of its own patch: one well to the side of the place
        // is on the patch's end, and the face is not under it.
        let beside = enclosed.is_some_and(|Enclosed { d, .. }| {
            !matches!(self.on.surface(), Surface::Plane(_))
                && (Ivl::from(foot.distance).square() - Ivl::from(d.lo).square()).lo
                    > self.reach * self.reach
        });
        if beside {
            return Ok(Met::Clear);
        }
        let on_wall = sides[0] == Some(UvSide::Inside);
        let Some((gap, bound, proved)) = told(foot.distance, enclosed, on_wall, self.reach) else {
            return Ok(Met::Clear);
        };
        if held(ops, found, ff, at, ruling.width + self.reach, budget, stop)? {
            return Ok(Met::Held);
        }
        Ok(Met::Open(NearTouch {
            faces: self.faces,
            at,
            gap,
            bound,
            reach: self.reach,
            proved,
            width: ruling.width,
        }))
    }

    /// The distance to the flat face's surface of the wall's point at `uv`, and of `at`, that point
    /// rounded: certified, the evaluations' rounding included. With it whether the point of the
    /// surface that is read to is proved inside the flat face's trim. `None` where a surface cannot be
    /// enclosed.
    ///
    /// A plane's is the height over it, not the distance to the point its foot gives, whose `u` and
    /// `v` round as far as its origin is away. A net's lies between the wall's height over the whole
    /// of the net's face, which no point of it is nearer than, and the distance to its point at
    /// `foot`, which the nearest is no farther than, however short the search for it stopped.
    fn enclosed(&self, uv: Point2, at: Point3, foot: &FaceFoot) -> Option<Enclosed> {
        let p = self
            .wall
            .surface()
            .box_over(Extent2d::from_point(uv)?)?
            .union(Extent3d::from_point(at)?);
        let spans = |e: &Extent3d| {
            let (a, b) = (e.min(), e.max());
            Vec3::new(Ivl::new(a.x, b.x), Ivl::new(a.y, b.y), Ivl::new(a.z, b.z))
        };
        let length = |v: Vec3<Ivl>| (v.x.square() + v.y.square() + v.z.square()).sqrt();
        let lift = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
        let f = self.plane.frame();
        // the plane is what its two axes span, whatever its stored normal rounds to
        let n = match self.on.surface() {
            Surface::Plane(_) => lift(*f.x()).cross(lift(*f.y())),
            _ => lift(*f.z()),
        };
        let size = |h: Ivl| {
            let d = Ivl::new(h.mig(), h.mag()) / length(n);
            Ivl::new(d.lo.max(0.0), d.hi)
        };
        let o = f.origin();
        if matches!(self.on.surface(), Surface::Plane(_)) {
            let d = spans(&p) - lift(Vec3::new(o.x, o.y, o.z));
            let h = d.dot(n);
            // The perpendicular's foot solves the axes' Gram system: they are as long as 1 and as
            // square to each other as a frame is kept to, so the dot products the plane's own foot
            // is read from stand off it by that much of the way from the origin.
            let (x, y) = (lift(*f.x()), lift(*f.y()));
            let (xx, xy, yy) = (x.dot(x), x.dot(y), y.dot(y));
            let (dx, dy) = (d.dot(x), d.dot(y));
            let det = xx * yy - xy * xy;
            let foot = det
                .is_positive()
                .then(|| [(dx * yy - dy * xy) / det, (dy * xx - dx * xy) / det]);
            let side = foot
                .and_then(|[u, v]| Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi))
                .and_then(|cell| self.on.side_of_cell(cell));
            return Some(Enclosed {
                d: size(h),
                on_face: side == Some(UvSide::Inside),
            });
        }
        let q = self.on.surface().box_over(Extent2d::from_point(foot.uv)?)?;
        let most = length(spans(&p) - spans(&q)).hi;
        let over = self
            .on
            .surface()
            .range_along(*f.z(), self.on.uv_enclosure()?)?;
        let least = size(spans(&p).dot(n) - over).lo;
        Some(Enclosed {
            d: Ivl::new(least.min(most), most),
            on_face: foot.side == Some(UvSide::Inside),
        })
    }
}

/// Whether what stage 4 found, a section, an edge lying on a face or a merged point, passes
/// within `reach` of `p`.
fn held(
    ops: Operands<'_>,
    found: &Interference,
    ff: &FaceFace,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let points = found.points.iter().map(|q| q.at);
    if points
        .chain(ff.touches.iter().map(|t| t.at))
        .any(|q| (q - p).length() <= reach)
    {
        return Ok(true);
    }
    for s in &ff.sections {
        if passes_within(&s.curve, s.t, p, reach, budget, stop)? {
            return Ok(true);
        }
    }
    for l in &ff.lying {
        let body = match l.side {
            Side::A => ops.a,
            Side::B => ops.b,
        };
        if let Some(EdgeShape::Curve { curve, .. }) = body.edge(l.edge).map(scx_brep::Edge::shape)
            && passes_within(curve, l.t, p, reach, budget, stop)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

impl NearTouch {
    /// The face the warning names: a kept piece of one of the two faces that holds the place, of
    /// `pieces` (each live face, its side and the operand face it is of); `None` where neither
    /// face is in the result there.
    pub(crate) fn named<'f, S: Stage>(
        &self,
        pieces: impl Iterator<Item = (Face<'f, S>, Side, FaceId)>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Entity>, BooleanError> {
        let [fa, fb] = self.faces;
        for (face, side, of) in pieces {
            if (side, of) != (Side::A, fa) && (side, of) != (Side::B, fb) {
                continue;
            }
            let foot = face
                .surface()
                .invert(self.at, None, face.uv_box().as_ref(), budget, stop)
                .map_err(|e| {
                    BooleanError::of_surface(e, side.operand(), of, NurbsSite::SurfaceFoot)
                })?
                .into_foot();
            if face.contains_uv(foot.at) != Some(UvSide::Outside) {
                return Ok(Some(Entity::Face(face.id())));
            }
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use scx_brep::{Brep, Document, Face, UseGeom, UvSide};
    use scx_curve::{Curve2, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_num::extent3d::Extent3d;
    use scx_num::frame::Frame;
    use scx_num::interval::Ivl;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Plane, Surface};
    use scx_testkit::bodies::made::{block, cylinder};

    use super::{Enclosed, Pair, told};
    use crate::geom::{FaceFoot, Side, face_foot};

    fn on_face(d: Ivl) -> Enclosed {
        Enclosed { d, on_face: true }
    }

    /// Reach 1, distances exact in binary.
    #[test]
    fn a_distance_that_is_not_enclosed_is_told_as_an_estimate_with_no_bound() {
        let estimate = Some((0.5, None, false));
        assert_eq!(told(0.5, None, true, 1.0), estimate);
        assert_eq!(told(0.5, Some(on_face(Ivl::whole())), true, 1.0), estimate);
        assert_eq!(told(1.5, None, true, 1.0), None);
    }

    /// With no proved point of the face the interval is not told, but its low end still rules a
    /// place out.
    #[test]
    fn a_distance_to_no_proved_point_of_the_face_is_an_estimate() {
        let beside = |lo, hi| {
            Some(Enclosed {
                d: Ivl::new(lo, hi),
                on_face: false,
            })
        };
        assert_eq!(
            told(0.5, beside(0.25, 0.5), true, 1.0),
            Some((0.5, None, false))
        );
        assert_eq!(told(0.5, beside(1.25, 1.5), true, 1.0), None);
    }

    /// The bound reaches both ends, and only a distance all within the reach is proved.
    #[test]
    fn an_enclosed_distance_is_told_with_its_bound() {
        for (d, on_wall, proved) in [
            (Ivl::new(0.25, 0.75), true, true),
            (Ivl::new(0.25, 0.75), false, false),
            (Ivl::new(0.75, 1.25), true, false),
        ] {
            // the distance read is not what is told
            let (gap, bound, is) = told(7.0, Some(on_face(d)), on_wall, 1.0).unwrap();
            let bound = bound.unwrap();
            assert!(
                gap - bound <= d.lo && d.hi <= gap + bound,
                "{gap} +- {bound}"
            );
            assert!(bound < 0.25 + 1e-15, "{bound}");
            assert_eq!(is, proved);
        }
        assert_eq!(
            told(0.5, Some(on_face(Ivl::new(1.25, 1.5))), true, 1.0),
            None
        );
    }

    /// The block from `low` of `size`, its top at `z = 0` put on the plane of `frame`: `uv` gives that
    /// plane's parameters of a place of the top.
    fn topped(low: Point3, size: [f64; 3], frame: Frame, uv: impl Fn(Point3) -> Point2) -> Brep {
        let doc = Document::default();
        let at = Frame::new(low, Vec3::Z, Vec3::X).unwrap();
        let near = block(&at, size.map(Length::from_mm), &doc).unwrap().body;
        let mut d = near.edit();
        let face = d.face_mut(top(&near).id()).unwrap();
        let Surface::Plane(own) = face.surface.clone() else {
            panic!("a block's face is a plane")
        };
        assert_eq!((*own.frame().x(), *own.frame().z()), (Vec3::X, Vec3::Z));
        face.surface = Surface::Plane(Plane::new(frame));
        face.made_over = None;
        for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
            let UseGeom::Pcurve {
                curve: Curve2::Line(l),
                ..
            } = &mut u.geom
            else {
                panic!("a straight side's image is a line")
            };
            *l = Line2::new(uv(own.point(l.origin())), l.direction()).unwrap();
        }
        d.finish(&doc).unwrap().0
    }

    /// The block `-3 <= x <= 0` under `z = 0`, its top on the plane of origin `(-2^30, 0, 0)` with the
    /// world's x and y for axes.
    fn ends_at_zero() -> Brep {
        const FAR: f64 = 1_073_741_824.0;
        let frame = Frame::from_axes(Point3::new(-FAR, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap();
        let low = Point3::new(-3.0, -3.0, -1.0);
        topped(low, [3.0, 6.0, 1.0], frame, |p| Point2::new(p.x + FAR, p.y))
    }

    fn top(b: &Brep) -> Face<'_> {
        b.faces()
            .find(|f| {
                let p = f.surface().point(f.uv_box().unwrap().mid());
                p.z.abs() < 1e-9
            })
            .unwrap()
    }

    /// A place on the lowest ruling of a rod along y, [`GAP`] over `z = 0` at `at`'s x and y, as the
    /// search reads it against `b`'s top: how near it is enclosed, the foot read and what is told.
    fn asked(b: &Brep, [x, y]: [f64; 2]) -> (Point3, Enclosed, FaceFoot, Told) {
        let on = top(b);
        let at = Frame::new(Point3::new(x, -3.0, 2.0 + GAP), Vec3::Y, Vec3::X).unwrap();
        let [r, h] = [2.0, 6.0].map(Length::from_mm);
        let rod = cylinder(&at, r, h, &Document::default()).unwrap().body;
        let wall = rod
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let Surface::Plane(plane) = on.surface() else {
            panic!("the top is a plane")
        };
        let pair = Pair {
            faces: [wall.id(), on.id()],
            wall,
            on,
            plane_side: Side::B,
            plane: *plane,
            reach: 1e-5,
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let low = Point3::new(x, y, GAP);
        let uv = face_foot(wall, Side::A, low, &mut budget, &stop)
            .unwrap()
            .uv;
        let at = wall.surface().point(uv);
        assert!((at - low).length() < 1e-14, "{at:?}");
        let foot = face_foot(on, Side::B, at, &mut budget, &stop).unwrap();
        let e = pair.enclosed(uv, at, &foot).unwrap();
        assert!(e.d.lo <= at.z && at.z <= e.d.hi && e.d.hi - e.d.lo < 1e-12);
        let said = told(foot.distance, Some(e), true, pair.reach).unwrap();
        (at, e, foot, said)
    }

    const GAP: f64 = 5e-6;

    type Told = (f64, Option<f64>, bool);

    /// t2's control: 5e-6 over a face that ends at `x = 0`, on the side of it at `x = 2^-23`. The
    /// plane's `u` rounds to the side itself, `2^30`, and the height is the distance to the plane,
    /// 1.42e-9 short of the distance to the face: no bound is told. Over the middle of the face the
    /// height is the distance, and is told with its bound.
    #[test]
    fn beside_the_faces_side_the_height_is_not_told_as_the_distance() {
        let b = ends_at_zero();
        let (at, e, foot, said) = asked(&b, [1.0 / 8_388_608.0, 0.0]);
        assert_ne!(foot.side, Some(UvSide::Outside));
        assert!(!e.on_face && scx_num::fmath::hypot(at.x, at.z) > e.d.hi + 1e-9);
        assert_eq!(said, (foot.distance, None, false));
        let (_, e, _, said) = asked(&b, [-1.5, 0.0]);
        assert!(e.on_face && said.1.is_some() && said.2, "{said:?}");
    }

    /// t2's control for a stored frame: `X = (1 + 4e, 0, 0)`, `Z = (0, 0, 1 + 4e)` and so `Y = (0,
    /// 1 + 8e, 0)`, `e` the float's epsilon, its origin `D` back along y, where `D (8e)` is 11 of the
    /// float's steps `p`. The face starts at `v = D - 9p`, which is `y = 2p`. Asked at `y = 0`, the
    /// dot product `d . Y` is `D + 11p` with all its rounding inside the trim, and the true foot
    /// `D - 11p` outside it: no bound is told.
    #[test]
    fn a_foot_on_a_plane_of_long_axes_is_the_perpendiculars_not_the_dot_products() {
        const D: f64 = 738_197_504.0;
        const P: f64 = 1.0 / 8_388_608.0;
        let long = 1.0 + 4.0 * f64::EPSILON;
        let (x, z) = (Vec3::new(long, 0.0, 0.0), Vec3::new(0.0, 0.0, long));
        let frame = Frame::from_axes(Point3::new(0.0, -D, 0.0), x, z).unwrap();
        assert_eq!(*frame.y(), Vec3::new(0.0, 1.0 + 8.0 * f64::EPSILON, 0.0));
        let start = D - 9.0 * P;
        let low = Point3::new(-3.0, 2.0 * P, -1.0);
        let b = topped(low, [6.0, 5.0, 1.0], frame, |p| {
            Point2::new(p.x, start + (p.y - 2.0 * P))
        });
        let on = top(&b);
        // the trim's lower side, its box a step wider
        assert!((on.uv_box().unwrap().min().y - start).abs() <= P);

        let (at, e, foot, said) = asked(&b, [0.0, 0.0]);
        let Surface::Plane(plane) = on.surface() else {
            panic!("the top is a plane")
        };
        let [u, v] = plane.foot_over(&Extent3d::from_point(at).unwrap(), 0.0);
        let dots = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi).unwrap();
        assert_eq!(on.side_of_cell(dots), Some(UvSide::Inside));
        assert!(!e.on_face && scx_num::fmath::hypot(2.0 * P, at.z) > e.d.hi + 1e-9);
        assert_eq!(said, (foot.distance, None, false));
        let (_, e, _, said) = asked(&b, [0.0, 2.5]);
        assert!(e.on_face && said.1.is_some() && said.2, "{said:?}");
    }
}
