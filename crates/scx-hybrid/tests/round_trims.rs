// Written for solidcorex. Apache-2.0.
//! Signed distances beside trimmed cylinders, cones, spheres and tori, against points of the true
//! boundary.
//!
//! Each solid is a profile turned part of the way round, whole or with two blind bores through its
//! wall, so its round faces have an outer rim and holes. Whether a point is inside, and which
//! places are left on the boundary, is read from the profile's and the bores' own formulas. An
//! answer that missed a nearer interior minimum is larger than the distance to the nearest place.
use scx_boolean::BooleanOp;
use scx_brep::{Document, op::PlainCx};
use scx_field::Error;
use scx_hybrid::native::BrepSolid;
use scx_num::{
    budget::{Budget, Stop},
    fmath::{atan2, hypot, sin_cos},
    frame::{Frame, Sense},
    units::Length,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_planar::{Region, Segment};

/// Places along a profile piece, round the turn and along each side of a cap.
const STEPS: u32 = 160;
const BORE: f64 = 0.3;
const DEEP: f64 = 6.;
const RADIUS: f64 = 2.;

/// A profile in the half plane `x >= 0`, turned about `y`: `round`, closed by straight lines
/// through `rest`.
struct Shape {
    name: &'static str,
    round: Round,
    rest: &'static [(f64, f64)],
    /// Every query is answered.
    settled: bool,
}

/// An arc of [`RADIUS`] about `(major, 0)` between two angles in degrees, or a straight wall.
#[derive(Clone, Copy)]
enum Round {
    Arc { major: f64, from: f64, to: f64 },
    Line((f64, f64), (f64, f64)),
}

impl Round {
    fn at(self, t: f64) -> (f64, f64) {
        match self {
            Self::Arc { major, from, to } => {
                let (sin, cos) = sin_cos((from + (to - from) * t).to_radians());
                ((major + RADIUS * cos).max(0.), RADIUS * sin)
            }
            Self::Line(a, b) => (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t),
        }
    }
}

const fn arc(major: f64, from: f64, to: f64) -> Round {
    Round::Arc { major, from, to }
}

const fn shape(
    name: &'static str,
    round: Round,
    rest: &'static [(f64, f64)],
    settled: bool,
) -> Shape {
    Shape {
        name,
        round,
        rest,
        settled,
    }
}

const SHAPES: [Shape; 8] = [
    shape(
        "pipe",
        Round::Line((3., -2.), (3., 2.)),
        &[(1.5, 2.), (1.5, -2.)],
        true,
    ),
    shape(
        "cone",
        Round::Line((3., -2.), (2., 2.)),
        &[(1., 2.), (1.5, -2.)],
        true,
    ),
    shape(
        "cone to its apex",
        Round::Line((2.5, -1.), (0., 3.)),
        &[(0., -1.)],
        true,
    ),
    shape("ball", arc(0., -90., 90.), &[], true),
    shape(
        "ball between latitudes",
        arc(0., -50., 40.),
        &[(0.5, 1.), (0.5, -1.)],
        true,
    ),
    shape("ring", arc(5., -100., 120.), &[], true),
    shape("horn", arc(2., -140., 150.), &[], false),
    shape("spindle", arc(1., -100., 110.), &[], false),
];

impl Shape {
    /// The profile's corners, the round's start and end first.
    fn corners(&self) -> Vec<(f64, f64)> {
        let mut all = vec![self.round.at(0.), self.round.at(1.)];
        all.extend(self.rest);
        all
    }

    /// The straight sides after the round, one after another.
    fn sides(&self) -> Vec<((f64, f64), (f64, f64))> {
        let from = self.corners().into_iter().skip(1);
        from.zip(
            self.corners()
                .into_iter()
                .skip(2)
                .chain([self.round.at(0.)]),
        )
        .collect()
    }

    /// Whether `(x, y)` is in the profile: in the polygon of the corners, or in the cap between
    /// the arc and its chord.
    fn holds(&self, x: f64, y: f64) -> bool {
        let (a, b) = (self.round.at(0.), self.round.at(1.));
        let mut odd = false;
        for (a, b) in self.sides().into_iter().chain([(a, b)]) {
            if (a.1 > y) != (b.1 > y) && x < a.0 + (y - a.1) / (b.1 - a.1) * (b.0 - a.0) {
                odd = !odd;
            }
        }
        let Round::Arc { major, .. } = self.round else {
            return odd;
        };
        // The arc runs counter-clockwise, so its cap is right of the chord.
        let right = (b.0 - a.0) * (y - a.1) - (b.1 - a.1) * (x - a.0) < 0.;
        odd || (right && hypot(x - major, y) < RADIUS)
    }
}

/// A round hole from `start` along `way`, away from the axis.
#[derive(Clone, Copy)]
struct Bore {
    start: Point3,
    way: Vec3,
}

impl Bore {
    fn at(turn: f64, x: f64, y: f64) -> Self {
        let way = radial(turn);
        Self {
            start: Point3::new(0., y, 0.) + way * x,
            way,
        }
    }

    fn holds(&self, p: Point3) -> bool {
        let v = p - self.start;
        let along = v.dot(self.way);
        (0. ..=DEEP).contains(&along) && (v - self.way * along).length() < BORE
    }
}

/// The direction away from `y` at `turn`, which goes from `x` towards `-z`.
fn radial(turn: f64) -> Vec3 {
    let (sin, cos) = sin_cos(turn);
    Vec3::new(cos, 0., -sin)
}

fn share(i: u32) -> f64 {
    f64::from(i) / f64::from(STEPS)
}

struct Case<'a> {
    shape: &'a Shape,
    turn: f64,
    bores: Vec<Bore>,
    solid: BrepSolid,
    places: Vec<Point3>,
}

impl<'a> Case<'a> {
    fn new(shape: &'a Shape, turn: f64, bored: bool) -> Result<Self, String> {
        let say = |e: &dyn std::fmt::Debug| format!("{}: {e:?}", shape.name);
        let doc = Document::default();
        let mut plain = PlainCx::with_budget(1_000_000_000);
        let mut cx = plain.cx(&doc);
        let flat = |(x, y)| Point2::new(x, y);
        let (a, b) = (flat(shape.round.at(0.)), flat(shape.round.at(1.)));
        let mut edges = vec![match shape.round {
            Round::Arc { major, .. } => Segment::arc(Point2::new(major, 0.), a, b, Sense::Forward),
            Round::Line(..) => Segment::line(a, b),
        }];
        let sides = shape.sides().into_iter();
        edges.extend(sides.map(|(a, b)| Segment::line(flat(a), flat(b))));
        let region = Region::new(edges, vec![], doc.resolution()).map_err(|e| say(&e))?;
        let part = scx_make::Turn::Partial { from: 0., to: turn };
        let mut body = scx_make::revolve(&region, &Frame::WORLD, part, &mut cx)
            .map_err(|e| say(&e))?
            .body;
        let mut bores = Vec::new();
        if bored {
            let (x, y) = shape.round.at(0.45);
            bores = vec![
                Bore::at(turn * 0.3, x - 0.4, y),
                Bore::at(turn * 0.65, x - 0.3, y + 0.2),
            ];
        }
        for bore in &bores {
            let frame = Frame::new(bore.start, bore.way, Vec3::Y).ok_or("no frame")?;
            let [r, h] = [BORE, DEEP].map(Length::from_mm);
            let tool = scx_make::cylinder(&frame, r, h, &mut cx).map_err(|e| say(&e))?;
            body = scx_boolean::boolean(&body, &tool.body, BooleanOp::Subtract, &mut cx)
                .map_err(|e| say(&e))?
                .body;
        }
        let mut case = Self {
            shape,
            turn,
            bores,
            solid: BrepSolid::metered_only(body).map_err(|e| say(&e))?,
            places: vec![],
        };
        case.places = case.sample();
        Ok(case)
    }

    /// Places on the boundary: the walls, the two caps, and the bores' walls and floors.
    fn sample(&self) -> Vec<Point3> {
        let up = |(x, y), turn| Point3::new(0., y, 0.) + radial(turn) * x;
        let mut all = vec![];
        for i in 0..=STEPS {
            let sides = self.shape.sides().into_iter();
            let walls = sides.map(|(a, b)| Round::Line(a, b));
            for wall in walls.chain([self.shape.round]) {
                all.extend((0..=STEPS).map(|j| up(wall.at(share(i)), self.turn * share(j))));
            }
            for j in 0..=STEPS {
                let q = (8. * share(i), 6. * share(j) - 2.5);
                if self.shape.holds(q.0, q.1) {
                    all.extend([up(q, 0.), up(q, self.turn)]);
                }
            }
        }
        all.retain(|&q| !self.bores.iter().any(|b| b.holds(q)));
        for bore in &self.bores {
            let side = bore.way.cross(Vec3::Y);
            for i in 0..STEPS {
                let (sin, cos) = sin_cos(core::f64::consts::TAU * share(i));
                let out = side * cos + Vec3::Y * sin;
                for j in 0..=STEPS {
                    let floor = bore.start + out * (BORE * share(j));
                    let wall = bore.start + out * BORE + bore.way * (DEEP * share(j));
                    all.extend([floor, wall].into_iter().filter(|&q| self.stock(q)));
                }
            }
        }
        all
    }

    /// Whether `p` is in the solid before it is bored.
    fn stock(&self, p: Point3) -> bool {
        let turn = atan2(-p.z, p.x);
        let whole = if turn < 0. {
            core::f64::consts::TAU
        } else {
            0.
        };
        turn + whole < self.turn && self.shape.holds(hypot(p.x, p.z), p.y)
    }

    /// Whether `p` is answered: an answer has the right sign and is the distance to the nearest
    /// place, to within the places' spacing.
    fn answered(&self, p: Point3) -> Result<bool, Error> {
        let work = &mut Budget::unlimited();
        let d = match self.solid.query(p.to_array(), work, &Stop::new()) {
            Ok(d) => d,
            Err(Error::Unknown) => return Ok(false),
            Err(e) => return Err(e),
        };
        let places = self.places.iter();
        let near = places.fold(f64::INFINITY, |m, q| m.min(q.distance(p)));
        let inside = self.stock(p) && !self.bores.iter().any(|b| b.holds(p));
        let at = format!("{} by {}, {p:?}: {d}, {near}", self.shape.name, self.turn);
        assert!(d.abs() < 1e-6 || (d < 0.) == inside, "{at}");
        assert!(d.abs() <= near + 1e-9, "{at}");
        assert!(d.abs() >= near - 0.1, "{at}");
        Ok(true)
    }
}

/// `n` spread places about the solid.
fn spread(n: u32) -> impl Iterator<Item = Point3> {
    (1..=n).map(|i| {
        let along = |base: u32, reach: f64| {
            let (mut f, mut r, mut left) = (1., 0., i);
            while left > 0 {
                f /= f64::from(base);
                r += f * f64::from(left % base);
                left /= base;
            }
            reach * (2. * r - 1.)
        };
        Point3::new(along(2, 8.), along(3, 4.), along(5, 8.))
    })
}

#[test]
fn a_trimmed_round_face_is_measured_to_the_part_that_is_left() -> Result<(), String> {
    for shape in &SHAPES {
        for (turn, bored) in [(2., false), (4.5, false), (2., true), (4.5, true)] {
            let case = Case::new(shape, turn, bored)?;
            let mut many = 0;
            for p in spread(80) {
                many += u32::from(case.answered(p).map_err(|e| format!("{e:?}"))?);
            }
            let at = format!("{} by {turn}, bored {bored}: {many}", shape.name);
            eprintln!("{at}");
            assert!(!shape.settled || many == 80, "{at}");
        }
    }
    Ok(())
}
