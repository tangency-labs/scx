// Written for solidcorex. Apache-2.0.
//! An open net read as a round: the cylinder it is, or the one an elliptic cylinder is drawn out
//! to (row `PF7671`).
//!
//! An elliptic cylinder stretched along its short axis until the two are equal is a cylinder, and
//! what [`super::across`] asks of a round is told by it there: a stretch takes planes to planes, a
//! tangent plane to one tangent along the same ruling, and leaves the order round the axis and
//! the heights along it alone. Only a square end has to be placed before it is stretched, as the
//! stretch keeps no right angle, and a distance is no longer than it reads: nothing is
//! drawn together.
//!
//! The stretch is a guess: the conic through five points of the net's section across the ruling. What
//! proves it is the stretched net, every point of which [`recognize_kinds`] must hold within the
//! zone of one cylinder, less what the stretched net's own rounding takes of it: the net itself is then
//! as near to the ellipse.

use std::sync::Arc;

use scx_brep::{Face, Stage};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{atan2, cos, sin};
use scx_num::math::Affine;
use scx_num::matrix::Matrix;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Cylinder, RecognizeKinds, Surface, SurfaceError, recognize_kinds};

/// An open net proved a round.
#[derive(Debug, Clone)]
pub(crate) struct OpenRound {
    /// The cylinder it is, once stretched where it is elliptic.
    pub(crate) cylinder: Cylinder,
    /// The stretch, where it is elliptic.
    pub(crate) oval: Option<Box<Oval>>,
}

/// The stretch that makes an elliptic cylinder round.
#[derive(Debug, Clone)]
pub(crate) struct Oval {
    /// The stretch, along the ellipse's short axis about its centre.
    map: Affine,
    /// What it does to a plane's normal, up to its length.
    normals: Affine,
    /// The most it draws a length out.
    pub(crate) widest: f64,
    /// The net, stretched, at its own parameters.
    pub(crate) net: Surface,
    /// How far, at most, `net` lies from the exact stretch of the face's own net.
    pub(crate) off: f64,
}

impl Oval {
    /// Where the stretch takes `p`.
    pub(crate) fn point(&self, p: Point3) -> Point3 {
        self.map.apply(p)
    }

    /// The plane through a point with a normal, stretched.
    pub(crate) fn plane(&self, (at, n): (Point3, Vec3)) -> (Point3, Vec3) {
        (self.map.apply(at), self.normals.apply_vec(n))
    }

    /// The elliptic round's own tangent plane at its point `p`, `c` the cylinder it is stretched to.
    pub(super) fn tangent(&self, c: &Cylinder, p: Point3) -> Option<(Point3, Vec3)> {
        let (o, z) = (c.frame().origin(), *c.frame().z());
        let q = self.point(p) - o;
        let out = *(q - z * q.dot(z)).normalized()? * c.sense().sign();
        // the stretch is its own transpose
        Some((p, *self.map.apply_vec(out).normalized()?))
    }
}

/// The open net face `face` as a round about `along`, the way a ruling of it runs; `None` where it
/// is not proved one.
///
/// It is read over all the face uses, what it runs past the cut of a closed net too, however little
/// ([`Face::uv_cover`], not the uv box, which takes that off for a rounding where the parameters are
/// large): as it is, by the restriction over the net's copies there ([`Surface::restrict`]); stretched,
/// only where every use keeps within the net's knots, as the bound on the stretched net's rounding
/// says nothing past them.
pub(super) fn read<S: Stage>(
    face: Face<'_, S>,
    along: Vec3,
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OpenRound>, SurfaceError> {
    let (Surface::Nurbs(net), Some(over)) = (face.surface(), face.uv_cover()) else {
        return Ok(None);
    };
    let knots = net.domain();
    let held = || {
        over.is_contained_by(&knots, 0.0)
            && face.uses().all(|u| {
                let (u, geom) = ((ParamAxis::U, knots.x_interval()), u.geom());
                [u, (ParamAxis::V, knots.y_interval())]
                    .into_iter()
                    .all(|(axis, k)| {
                        geom.stays(axis, k.min(), true) && geom.stays(axis, k.max(), false)
                    })
            })
    };
    match round_of(face.surface(), &over, held, along, accuracy, budget, stop) {
        // A sliver past the cut that the net cannot be cut to leaves the face unproved.
        Err(SurfaceError::Nurbs(_)) if !over.is_contained_by(&knots, 0.0) => Ok(None),
        found => found,
    }
}

/// `net` over `over` as a round about `along`, stretched only where `held` says that all that is
/// used of it lies on its knots.
fn round_of(
    net: &Surface,
    over: &Extent2d,
    held: impl FnOnce() -> bool,
    along: Vec3,
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OpenRound>, SurfaceError> {
    let mut cylinder =
        |s: &Surface, accuracy: Accuracy| -> Result<Option<Cylinder>, SurfaceError> {
            let kinds = RecognizeKinds::Cylinder;
            let found = recognize_kinds(s, over, accuracy, kinds, budget, stop)?;
            // What a stated exception left unread is no proof.
            Ok(found
                .filter(|found| found.owed.is_empty())
                .and_then(|found| match found.surface {
                    Surface::Cylinder(c) => Some(c),
                    _ => None,
                }))
        };
    if let Some(cylinder) = cylinder(net, accuracy)? {
        let oval = None;
        return Ok(Some(OpenRound { cylinder, oval }));
    }
    if !held() {
        return Ok(None);
    }
    let Some((map, normals, widest)) = stretch(net, over, along) else {
        return Ok(None);
    };
    // What the check reads is the stretched net as it is stored, rounded where it is made: how far
    // that is from the exact stretch is taken off what the cylinder may be apart by.
    let Surface::Nurbs(own) = net else {
        return Ok(None);
    };
    let Ok((net, Some(off))) = own.transformed_within(&map) else {
        return Ok(None);
    };
    let left = (accuracy.length().mm() - off).next_down();
    let Some(left) = Accuracy::new(Length::from_mm(left)).filter(|a| *a > Accuracy::ZERO) else {
        return Ok(None);
    };
    let net = Surface::Nurbs(Arc::new(net));
    Ok(cylinder(&net, left)?.map(|cylinder| OpenRound {
        cylinder,
        oval: Some(Box::new(Oval {
            map,
            normals,
            widest,
            net,
            off,
        })),
    }))
}

/// The stretch across `along` that makes the ellipse through five points of `net` round, what it
/// does to a normal, and by how much it stretches; `None` where the section is no ellipse.
fn stretch(net: &Surface, over: &Extent2d, along: Vec3) -> Option<(Affine, Affine, f64)> {
    let z = *along.normalized()?;
    let least = [Vec3::X, Vec3::Y, Vec3::Z]
        .into_iter()
        .min_by(|a, b| a.dot(z).abs().total_cmp(&b.dot(z).abs()))?;
    let x = *z.cross(least).normalized()?;
    let y = z.cross(x);
    // Across both parameters at once: one of them goes round, whichever it is.
    let at = [0.1, 0.3, 0.5, 0.7, 0.9].map(|s| net.point(over.evaluate(s, s)));
    let from = at[0];
    let mean = at.iter().fold(Vec3::ZERO, |m, p| m + (*p - from) * 0.2);
    let flat = at.map(|p| {
        let q = p - from - mean;
        [q.dot(x), q.dot(y)]
    });
    let size = flat
        .iter()
        .fold(0.0_f64, |m, [a, b]| m.max(a.abs()).max(b.abs()));
    if !(size > 0.0 && size.is_finite()) {
        return None;
    }
    // a x^2 + b x y + c y^2 + d x + e y = 1: the mean of points of an arc is not on it.
    let rows = flat
        .iter()
        .map(|[p, q]| [p / size, q / size])
        .flat_map(|[p, q]| [p * p, p * q, q * q, p, q])
        .collect();
    let rows = Matrix::from_row_major(5, 5, rows).ok()?;
    let conic = rows.solve_linear_system(&[1.0; 5]).ok()?.x;
    let [a, b, c, d, e] = conic[..] else {
        return None;
    };
    let det = 4.0 * a * c - b * b;
    if !(det > 0.0 && det.is_finite()) {
        return None;
    }
    let [m, n] = [(b * e - 2.0 * c * d) / det, (b * d - 2.0 * a * e) / det];
    let level = 1.0 + a * m * m + b * m * n + c * n * n;
    let [a, b, c] = [a, b, c].map(|q| q / level);
    let (half, off) = (0.5 * (a + c), 0.5 * (a - c));
    let spread = sqrt(off * off + 0.25 * b * b);
    // One over the squares of the two half axes, the long one's first.
    let (long, short) = (half - spread, half + spread);
    if !(long > 0.0 && short.is_finite()) {
        return None;
    }
    let widest = sqrt(short / long);
    let turn = 0.5 * atan2(b, a - c);
    let axis = x * cos(turn) + y * sin(turn);
    let o = from + mean + (x * m + y * n) * size;
    let by = |k: f64, at: Point3| {
        let of = |v: Vec3| v + axis * ((k - 1.0) * axis.dot(v));
        let moved = at.to_vec() - of(at.to_vec());
        Affine::from_axes(
            of(Vec3::X),
            of(Vec3::Y),
            of(Vec3::Z),
            Point3::ORIGIN + moved,
        )
    };
    let (map, normals) = (by(widest, o), by(1.0 / widest, Point3::ORIGIN));
    (map.is_finite() && normals.is_finite()).then_some((map, normals, widest))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::fmath::hypot;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// The arc `p` with the middle weight `w` drawn 30 along z, as a net over the unit box.
    fn drawn(p: [[f64; 2]; 3], w: f64) -> Surface {
        let points = p
            .iter()
            .flat_map(|[x, y]| [[*x, *y, 0.0], [*x, *y, 30.0]])
            .collect();
        let knots = |degree: usize| {
            let ends = [0.0, 1.0].iter();
            let all = ends.flat_map(|k| vec![*k; degree + 1]).collect();
            KnotVector::new(degree, all).unwrap()
        };
        let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
        let points = Net::new(3, 2, points).unwrap();
        let net = NurbsSurface::new(knots(2), knots(1), points, Some(weights)).unwrap();
        Surface::Nurbs(Arc::new(net))
    }

    fn read_as_round(net: &Surface) -> Option<OpenRound> {
        let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let near = Accuracy::new(Length::from_mm(1e-6)).unwrap();
        let mut budget = Budget::unlimited();
        round_of(
            net,
            &over,
            || true,
            Vec3::Z,
            near,
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
    }

    /// A quarter of an ellipse is drawn out along its short axis to a cylinder of its long one, a
    /// quarter circle is a cylinder as it is, and a parabola is neither.
    #[test]
    fn an_elliptic_round_is_drawn_out_to_a_cylinder() {
        let half = 0.5_f64.sqrt();
        for (a, b) in [(10.0, 5.0), (5.0, 10.0), (5.0, 5.0005)] {
            let net = drawn([[a, 0.0], [a, b], [0.0, b]], half);
            let round = read_as_round(&net).unwrap();
            let oval = round.oval.as_ref().unwrap();
            let (long, short) = (a.max(b), a.min(b));
            assert!((oval.widest - long / short).abs() < 1e-9, "{a} {b}");
            assert!((round.cylinder.radius().mm() - long).abs() < 1e-6);
            // the tangent plane at the middle of the arc is the ellipse's own there
            let p = net.point(scx_num::vector2d::Point2::new(0.5, 0.5));
            let (_, n) = oval.tangent(&round.cylinder, p).unwrap();
            let (x, y) = (p.x / (a * a), p.y / (b * b));
            let size = hypot(x, y);
            assert!((n.dot(Vec3::new(x / size, y / size, 0.0)).abs() - 1.0).abs() < 1e-9);
        }
        let circle = drawn([[5.0, 0.0], [5.0, 5.0], [0.0, 5.0]], half);
        assert!(read_as_round(&circle).unwrap().oval.is_none());
        // What the stretched net's rounding may be is taken off the cylinder's allowance.
        let near = |a: f64| {
            let net = drawn([[1.0e9, 0.0], [1.0e9, 5.0e8], [0.0, 5.0e8]], half);
            let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            let near = Accuracy::new(Length::from_mm(a)).unwrap();
            let budget = &mut Budget::unlimited();
            round_of(&net, &over, || true, Vec3::Z, near, budget, &Stop::new()).unwrap()
        };
        let off = near(1.0).unwrap().oval.unwrap().off;
        assert!((1e-8..1e-3).contains(&off), "{off}");
        assert!(near(0.9 * off).is_none());
        let parabola = drawn([[5.0, 0.0], [5.0, 5.0], [0.0, 5.0]], 1.0);
        assert!(read_as_round(&parabola).is_none());
    }

    /// A closed tube of period 1 around, its knots from `base`, 30 long: its last quarter, and a 128th
    /// before it, that of an ellipse with the half axes `a` and `b`, its first 64th the ellipse's next
    /// 0.1 of an angle, the middle control point of it `bow` further out, and some way round behind. A
    /// rounding either side of `base + 0.75` and `base + 1 + 1/128` is within one piece.
    fn tube([a, b]: [f64; 2], base: f64, bow: f64) -> NurbsSurface<3> {
        use scx_num::fmath::{cos, sin};
        let turn = 0.5 * core::f64::consts::PI;
        let on = |t: f64, k: f64| [a * k * cos(t), b * k * sin(t)];
        let half = 0.05;
        let mid = on(turn + half, 1.0 / cos(half));
        let row = [
            ([0.0, b], 1.0),
            ([mid[0], mid[1] + bow], cos(half)),
            (on(turn + 2.0 * half, 1.0), 1.0),
            ([-3.0 * a, -4.0 * b], 1.0),
            ([a, 0.0], 1.0),
            ([a, b], 0.5_f64.sqrt()),
            ([0.0, b], 1.0),
        ];
        let (first, last) = (1.0 / 64.0, 0.75 - 1.0 / 128.0);
        let at = [0.0, 0.0, 0.0, first, first, last, last, 1.0, 1.0, 1.0];
        let round = KnotVector::new(2, at.map(|k| base + k).to_vec()).unwrap();
        let along = KnotVector::new(1, vec![0.0, 0.0, 30.0, 30.0]).unwrap();
        let points = row
            .iter()
            .flat_map(|([x, y], _)| [[*x, *y, 0.0], [*x, *y, 30.0]])
            .collect();
        let weights = row.iter().flat_map(|(_, w)| [*w, *w]).collect();
        let (points, weights) = (Net::new(7, 2, points), Net::new(7, 2, weights));
        NurbsSurface::new(round, along, points.unwrap(), Some(weights.unwrap())).unwrap()
    }

    /// `net` read as a round where a face is on it from `base + 0.75` to `base + 1 + past`, and the
    /// end of that face's uv box.
    fn read_from_the_last_quarter(
        net: NurbsSurface<3>,
        base: f64,
        past: f64,
    ) -> (Option<OpenRound>, f64) {
        use scx_brep::UseGeom;
        use scx_curve::{Curve2, Line2};
        use scx_num::vector2d::{Point2, Vec2};
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        let block = scx_testkit::bodies::made::block(
            &scx_num::frame::Frame::WORLD,
            [mm(8.0), mm(8.0), mm(8.0)],
            &doc,
        )
        .unwrap()
        .body;
        let id = block.faces().next().unwrap().id();
        let was = block.face(id).unwrap().uv_box().unwrap();
        let mut draft = block.edit();
        let face = draft.face_mut(id).unwrap();
        face.surface = Surface::Nurbs(Arc::new(net));
        let to = [[base + 0.75, base + 1.0 + past], [0.0, 30.0]];
        for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
            let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                panic!("a side of the face");
            };
            let mid = was.mid();
            let [a, b] = [interval.min(), interval.max()].map(|t| {
                let p = curve.point(t);
                Point2::new(
                    to[0][usize::from(p.x > mid.x)],
                    to[1][usize::from(p.y > mid.y)],
                )
            });
            *interval = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
            *curve = Curve2::Line(Line2::new(a, Vec2::new(b.x - a.x, b.y - a.y)).unwrap());
        }
        let face = draft.face(id).unwrap();
        let near = Accuracy::new(mm(1e-5)).unwrap();
        let mut budget = Budget::unlimited();
        let found = read(face, Vec3::Z, near, &mut budget, &Stop::new()).unwrap();
        (found, face.uv_box().unwrap().x_max())
    }

    /// A face that runs a little past the cut of its closed net is read there too, though its uv box
    /// ends on the cut: with the knots from 2^34 a 128th of the period passes for a rounding there.
    /// A round bowed out past the cut is none, one that is not is one, and an elliptic one is not
    /// stretched past the net's knots, its cut or its end. Where the trims end on the cut, what lies
    /// past it is not the face's.
    #[test]
    fn a_round_is_read_as_far_as_its_face_runs_past_the_cut() {
        let (oval, circle, past) = ([10.0, 5.0], [5.0, 5.0], 1.0 / 128.0);
        for base in [0.0, scx_num::fmath::powi(2.0, 34)] {
            let closed = |half, bow| {
                let net = tube(half, base, bow).with_period(ParamAxis::U).unwrap();
                move |past| read_from_the_last_quarter(net.clone(), base, past)
            };
            for bow in [0.0, 1e-2] {
                let (to_the_cut, end) = closed(oval, bow)(0.0);
                assert!(to_the_cut.unwrap().oval.is_some(), "{base} {bow}");
                assert_eq!(end, base + 1.0);
                let (over_it, end) = closed(oval, bow)(past);
                assert!(over_it.is_none(), "{base} {bow}");
                assert_eq!(end == base + 1.0, base != 0.0, "the uv box's end");

                assert!(closed(circle, bow)(0.0).0.unwrap().oval.is_none());
                let over_it = closed(circle, bow)(past).0;
                assert_eq!(over_it.is_some(), bow == 0.0, "{base} {bow}");
            }
            // not closed: the face's trims run past the net's end, where its uv box ends
            let open = tube(oval, base, 0.0);
            assert!(
                read_from_the_last_quarter(open.clone(), base, 0.0)
                    .0
                    .is_some()
            );
            let (over_it, end) = read_from_the_last_quarter(open, base, past);
            assert!(over_it.is_none(), "{base}");
            assert_eq!(end, base + 1.0);
        }
    }
}
