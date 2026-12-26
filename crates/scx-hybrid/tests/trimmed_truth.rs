// Written for solidcorex. Apache-2.0.
//! Signed distances beside trimmed spheres and splines, against points of the true boundary.
//!
//! Each solid is a prism with a ball taken off or put on, so whether a point is inside, and which
//! places of the prism's sides and of the ball's sphere are left on the boundary, is read from the
//! two shapes' own formulas. An answer that missed a nearer interior minimum is larger than the
//! distance to the nearest of those places.
use scx_boolean::BooleanOp;
use scx_brep::{Document, op::PlainCx};
use scx_field::Error;
use scx_hybrid::native::{BrepSolid, DistanceReport};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    units::Length,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_nurbs_surface::ParamAxis::{U, V};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// The prism's side over the section's top: `y` of the graph over `x` in `[0, 4]`.
type Top = fn(f64) -> f64;

/// The curve of the section's top.
#[derive(Clone, Copy)]
enum Over {
    Flat,
    Wave,
    Arch,
}

impl Over {
    fn top(self) -> Top {
        match self {
            Self::Flat => flat,
            Self::Wave => wave,
            Self::Arch => arch,
        }
    }
}

const WIDE: f64 = 4.;
const HIGH: f64 = 4.;
/// Places along each side of a face.
const STEPS: u32 = 120;

struct Case {
    top: Top,
    ball: Option<(Point3, f64, BooleanOp)>,
    solid: BrepSolid,
    places: Vec<Point3>,
}

fn flat(_: f64) -> f64 {
    4.
}

/// The Bezier cubic with controls `(0, 3), (4/3, 6), (8/3, 0), (4, 3)`: `x = 4t`.
fn wave(x: f64) -> f64 {
    let (t, s) = (x / WIDE, 1. - x / WIDE);
    3. * s * s * s + 18. * s * s * t + 3. * t * t * t
}

/// The conic arc of controls `(0, 2), (2, 6), (4, 2)` and middle weight 2, a hyperbola's.
fn arch(x: f64) -> f64 {
    let at = |t: f64| {
        let (a, b, c) = ((1. - t) * (1. - t), 4. * t * (1. - t), t * t);
        let sum = a + b + c;
        ((2. * b + 4. * c) / sum, (2. * a + 6. * b + 2. * c) / sum)
    };
    let (mut lo, mut hi) = (0., 1.);
    for _ in 0..60 {
        let mid = f64::midpoint(lo, hi);
        if at(mid).0 < x {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    at(f64::midpoint(lo, hi)).1
}

fn in_prism(top: Top, p: Point3) -> bool {
    p.x >= 0. && p.x <= WIDE && p.z >= 0. && p.z <= HIGH && p.y >= 0. && p.y <= top(p.x)
}

impl Case {
    fn new(over: Over, ball: Option<([f64; 3], f64, Vec3, BooleanOp)>) -> Result<Self, String> {
        let top = over.top();
        let say = |e: &dyn std::fmt::Debug| format!("{e:?}");
        let doc = Document::default();
        let mut plain = PlainCx::with_budget(100_000_000);
        let mut cx = plain.cx(&doc);
        let at = Point2::new;
        let [a, b, c, d] = [
            at(0., 0.),
            at(WIDE, 0.),
            at(WIDE, top(WIDE)),
            at(0., top(0.)),
        ];
        let over = match over {
            Over::Flat => Segment::line(c, d),
            Over::Wave => Segment::Cubic {
                start: c,
                c1: at(8. / 3., 0.),
                c2: at(4. / 3., 6.),
                end: d,
            },
            Over::Arch => Segment::rational(c, at(2., 6.), d, 2.).ok_or("no conic")?,
        };
        let section = Region::new(
            vec![
                Segment::line(a, b),
                Segment::line(b, c),
                over,
                Segment::line(d, a),
            ],
            vec![],
            doc.resolution(),
        )
        .map_err(|e| say(&e))?;
        let span = scx_make::Span::new(Length::ZERO, Length::from_mm(HIGH));
        let mut body = scx_make::extrude(&section, &Frame::WORLD, span, &mut cx)
            .map_err(|e| say(&e))?
            .body;
        if let Some((centre, r, axis, op)) = ball {
            let across = if axis.x == 0. { Vec3::X } else { Vec3::Y };
            let frame = Frame::new(Point3::from(centre), axis, across).ok_or("no frame")?;
            let tool =
                scx_make::sphere(&frame, Length::from_mm(r), &mut cx).map_err(|e| say(&e))?;
            body = scx_boolean::boolean(&body, &tool.body, op, &mut cx)
                .map_err(|e| say(&e))?
                .body;
        }
        let ball = ball.map(|(c, r, _, op)| (Point3::from(c), r, op));
        let mut places = Vec::new();
        let grid = |i: u32| f64::from(i) / f64::from(STEPS);
        for i in 0..=STEPS {
            for j in 0..=STEPS {
                let (s, t) = (grid(i), grid(j));
                let (x, z) = (WIDE * s, HIGH * t);
                let sides = [
                    Point3::new(x, 0., z),
                    Point3::new(x, top(x), z),
                    Point3::new(0., top(0.) * s, z),
                    Point3::new(WIDE, top(WIDE) * s, z),
                    Point3::new(x, top(x) * t, 0.),
                    Point3::new(x, top(x) * t, HIGH),
                ];
                places.extend(
                    sides
                        .into_iter()
                        .filter(|q| ball.is_none_or(|(c, r, _)| q.distance(c) >= r)),
                );
                if let Some((c, r, op)) = ball {
                    let (sin, cos) = scx_num::fmath::sin_cos(core::f64::consts::TAU * s);
                    let h = 2. * t - 1.;
                    let w = (1. - h * h).sqrt();
                    let q = c + Vec3::new(w * cos, w * sin, h) * r;
                    if in_prism(top, q) == matches!(op, BooleanOp::Subtract) {
                        places.push(q);
                    }
                }
            }
        }
        Ok(Self {
            top,
            ball,
            solid: BrepSolid::metered_only(body).map_err(|e| say(&e))?,
            places,
        })
    }

    fn inside(&self, p: Point3) -> bool {
        let prism = in_prism(self.top, p);
        match self.ball {
            Some((c, r, BooleanOp::Subtract)) => prism && p.distance(c) > r,
            Some((c, r, _)) => prism || p.distance(c) < r,
            None => prism,
        }
    }

    /// The same solid, its spline wall's net cut `by` short in the parameter while the trims stay:
    /// the wall runs on past the net's end as the same polynomial. With it, the strip's middle in
    /// the parameter.
    fn cut_short(&self, by: f64) -> Result<(BrepSolid, f64), String> {
        let say = |e: &dyn std::fmt::Debug| format!("{e:?}");
        let mut draft = self.solid.body().edit();
        let mut wall = None;
        for face in self.solid.body().faces() {
            let Surface::Nurbs(net) = face.surface() else {
                continue;
            };
            let along = if net.degree(U) > 1 { U } else { V };
            let end = net.knot_vector(along).domain().max();
            let (short, _) = net.split_rounded(along, end - by).map_err(|e| say(&e))?;
            draft.face_mut(face.id()).ok_or("no face")?.surface = short.into();
            let mid = end - 0.5 * by;
            let at = if along == U {
                Point2::new(mid, 0.5)
            } else {
                Point2::new(0.5, mid)
            };
            wall = Some(face.surface().point(at).x);
        }
        let (body, _) = draft
            .finish(&Document::default())
            .map_err(|e| say(&e.cause))?;
        let solid = BrepSolid::metered_only(body).map_err(|e| say(&e))?;
        Ok((solid, wall.ok_or("no spline wall")?))
    }

    /// The bounds at `p`, with and without a limiting feature, hold the distance to within the
    /// places' spacing and never the wrong sign.
    fn bounded(&self, p: Point3, near: f64, slack: f64) -> Result<(), Error> {
        let stop = Stop::new();
        let (lo, hi) = if self.inside(p) {
            (-near, 0.06 - near)
        } else {
            (near - 0.06, near)
        };
        let mut ranges = vec![
            self.solid
                .distance_bounds_at(p, &mut Budget::unlimited(), &stop)?,
        ];
        if let DistanceReport::Undecided { range, .. } =
            self.solid
                .distance_report_at(p, &mut Budget::unlimited(), &stop)?
        {
            ranges.push(range);
        }
        for r in ranges {
            assert!(
                r.lo <= hi + slack && lo - slack <= r.hi,
                "{p:?}: {r:?}, a place is {near} away"
            );
            assert!(
                if self.inside(p) { r.lo < 0. } else { r.hi > 0. },
                "{p:?}: {r:?}"
            );
        }
        Ok(())
    }

    /// How many of `n` spread places, in the box round `about`, are answered: each answer has the
    /// right sign and is the distance to the nearest place, to within the places' spacing.
    fn answered(&self, [x, y, z]: [f64; 3], reach: f64, n: u32) -> Result<u32, Error> {
        let stop = Stop::new();
        let mut many = 0;
        for i in 1..=n {
            let along = |base: u32, middle: f64| {
                let (mut f, mut r, mut left) = (1., 0., i);
                while left > 0 {
                    f /= f64::from(base);
                    r += f * f64::from(left % base);
                    left /= base;
                }
                middle + reach * (2. * r - 1.)
            };
            let p = Point3::new(along(2, x), along(3, y), along(5, z));
            let near = self
                .places
                .iter()
                .fold(f64::INFINITY, |m, q| m.min(q.distance(p)));
            self.bounded(p, near, 1e-9)?;
            let d = match self
                .solid
                .query(p.to_array(), &mut Budget::unlimited(), &stop)
            {
                Ok(d) => d,
                Err(Error::Unknown) => continue,
                Err(e) => return Err(e),
            };
            many += 1;
            assert_eq!(d < 0., self.inside(p), "{p:?}: {d}");
            assert!(
                d.abs() <= near + 1e-9 + self.solid.body().resolution().zone().mm() / 1024.,
                "{p:?}: {d}, but a place is {near} away"
            );
            assert!(
                d.abs() >= near - 0.06,
                "{p:?}: {d}, the nearest place is {near} away"
            );
        }
        Ok(many)
    }
}

#[test]
fn a_trimmed_ball_is_measured_to_the_part_that_is_left() -> Result<(), String> {
    let tilted = Vec3::new(1., 2., 3.);
    for (name, centre, axis, op) in [
        ("open above", [2., 2., 3.4], Vec3::Z, BooleanOp::Subtract),
        ("open below", [2., 2., 0.6], Vec3::Z, BooleanOp::Subtract),
        ("poles across", [2., 2., 3.4], Vec3::X, BooleanOp::Subtract),
        ("tilted poles", [2., 2., 3.4], tilted, BooleanOp::Subtract),
        ("dome", [2., 2., 3.6], Vec3::Z, BooleanOp::Union),
        ("tilted dome", [2., 2., 3.6], tilted, BooleanOp::Union),
    ] {
        let case = Case::new(Over::Flat, Some((centre, 1., axis, op)))
            .map_err(|e| format!("{name}: {e}"))?;
        let many = case
            .answered(centre, 1.6, 200)
            .map_err(|e| format!("{name}: {e:?}"))?;
        assert_eq!(many, 200, "{name}");
    }
    Ok(())
}

#[test]
fn a_waved_wall_is_measured_to_its_nearer_hollow() -> Result<(), String> {
    for (name, ball) in [
        ("whole", None),
        (
            "cut through the wall",
            Some(([1.2, wave(1.2), 2.], 0.7, Vec3::Z, BooleanOp::Subtract)),
        ),
        (
            "ball on the wall",
            Some(([2.8, wave(2.8), 2.], 0.7, Vec3::Z, BooleanOp::Union)),
        ),
    ] {
        let case = Case::new(Over::Wave, ball).map_err(|e| format!("{name}: {e}"))?;
        let many = case
            .answered([2., 3., 2.], 2.4, 300)
            .map_err(|e| format!("{name}: {e:?}"))?;
        // Measured: 223 or 224 of 300. The rest are undecided, never wrong.
        assert!(many >= 200, "{name}: {many}");
    }
    Ok(())
}

#[test]
fn a_rational_wall_is_measured_beside_its_trims() -> Result<(), String> {
    let out = Vec3::new(1., 2., 3.);
    for (name, ball) in [
        ("whole", None),
        (
            "cut through the wall",
            Some(([1.2, arch(1.2), 2.], 0.7, out, BooleanOp::Subtract)),
        ),
        (
            "ball on the wall",
            Some(([2.8, arch(2.8), 2.], 0.7, out, BooleanOp::Union)),
        ),
    ] {
        let case = Case::new(Over::Arch, ball).map_err(|e| format!("{name}: {e}"))?;
        let many = case
            .answered([2., 3.5, 2.], 2.4, 300)
            .map_err(|e| format!("{name}: {e:?}"))?;
        assert_eq!(many, 300, "{name}");
    }
    Ok(())
}

/// A wall that runs on past its net's end by nearly all that is admitted. Answers are too large
/// by no more than that, no sign is lost, and a longer run past the end is refused.
#[test]
fn a_wall_a_little_past_its_nets_end_keeps_its_distances() -> Result<(), String> {
    for (name, over, at, least) in [
        ("wave", Over::Wave, [2., 3., 2.], 200),
        ("arch", Over::Arch, [2., 3.5, 2.], 270),
    ] {
        let mut case = Case::new(over, None)?;
        // The longest halving that is admitted.
        let mut by = 1e-6;
        while case.cut_short(by).is_err() {
            by *= 0.5;
            assert!(by > 1e-11, "{name}: nothing is admitted");
        }
        assert!(by < 1e-7, "{name}: {by} is admitted");
        let (solid, x) = case.cut_short(by)?;
        case.solid = solid;
        let zone = case.solid.body().resolution().zone().mm();
        let many = case
            .answered(at, 2.4, 300)
            .map_err(|e| format!("{name}: {e:?}"))?;
        println!("{name}: {by:e} short, {many} of 300 answered");
        assert!(many >= least, "{name}: {many}");
        // Square off the strip itself, out of the solid.
        let (top, h) = (case.top, 1e-4);
        let end = if x < 2. { [0., h] } else { [WIDE - h, WIDE] };
        let slope = (top(end[1]) - top(end[0])) / h;
        let out = Vec3::new(-slope, 1., 0.) * (1. / scx_num::fmath::hypot(slope, 1.));
        let stop = Stop::new();
        for (z, far) in [(0.7, 0.25), (2., 0.25), (2., 1e-3), (3.1, 0.01)] {
            let p = Point3::new(x, top(x), z) + out * far;
            for d in [
                case.solid
                    .query(p.to_array(), &mut Budget::unlimited(), &stop),
                case.solid
                    .closest_with(p, &mut Budget::unlimited(), &stop)
                    .map(|w| w.distance.mm()),
            ] {
                match d {
                    Ok(d) => assert!(
                        d >= far - 1e-7 && d <= far + 1e-7 + zone / 1024.,
                        "{name} {p:?}: {d}, not {far}"
                    ),
                    Err(Error::Unknown) => {}
                    Err(e) => return Err(format!("{name}: {e:?}")),
                }
            }
            case.bounded(p, far, 1e-7)
                .map_err(|e| format!("{name}: {e:?}"))?;
        }
    }
    Ok(())
}
