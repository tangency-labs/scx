// Written for solidcorex. Apache-2.0.
//! Ball corners beside cylinders, cones and spheres (row `PF898`), against closed forms.
//!
//! **A convex body with every edge rounded** by `r` is its inner body, every face moved in by
//! `r`, grown by `r`: Steiner's volume `V + S r + M r² + 4/3 π r³` with the inner body's
//! volume, area and mean curvature, `M = Σ ½ (π − α) L` over its edges and half the sum of the
//! principal curvatures over its faces. The same body cut out of a block, its edges rounded, is
//! the block less that: every round and ball is concave.
//!
//! - the D prism (the pin's `d_prism_corners_are_balls_on_the_cylinder`): a disc of radius 10
//!   less `x > 4`, 10 high, `r = 2`;
//! - half a frustum of a cone, whose flat stands `r` beyond the axis: the inner body is half a
//!   frustum through its axis;
//! - a quarter of a sphere the same way, its two flats `r` beyond the centre.
//!
//! **The D pocket** (the pin's `d_pocket_corners_are_balls_on_the_concave_cylinder`): the same
//! section sunk in a block, open at its top, in closed form the same way.
//!
//! **The boss**: a cylinder of radius `R` on a floor, half in a wall, its three concave edges
//! rounded: the ball is outside the cylinder. At a height `z < r` the space left is the parallel
//! set at `w = √(r² − (r − z)²)` of the plane region a ball's centre has at `z = r`, whose
//! border is a line, an arc of `R + r` and a line, with no turning in all: its area is
//! `A + L w`.
//!
//! **The frustum on a drum** (the pin's `cone_frustum_corners_are_balls_some_certified`): a
//! cylinder under a cone less a flat; two of its six balls touch one plane only. Steiner's volume
//! again, the inner body's measures by Gauss's rule over its height. (The volume the pin's test
//! quotes from its fork, 2134.9123, is 2.5e-6 less; the test calls it a known failure and does
//! not check it.)

//! **The knife edge's other corner** (the pin's `three_edges_together_end_on_the_corner_ball`, the
//! fillets corpus's `851-fillet-three-edges-at-knife-edge-arc-corner`): the top, the front and a
//! concave wall of radius 21 that is tangent to the back. At a height the section is bounded by
//! a line, the ball's circle and the wall's, inset together, its area in closed form; the top
//! 2 mm by Gauss's rule.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{
    BlendAsk, BlendOptions, CornerEvent, CornerRoute, InsertError, SetbackWhy, Size, blend,
    classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Cert, Claim, Owed, Recorded};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::relations::{self as rel, Map};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(p(o), v(z), v(x)).unwrap()
}

/// The frame at `o` along z, its x axis towards the flats, which take the seams off.
fn up(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    with_cx(|cx| scx_make::block(&up(lo), size, cx))
        .unwrap()
        .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(&up(o), mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn cone(o: [f64; 3], radii: [f64; 2], h: f64) -> Brep {
    with_cx(|cx| scx_make::cone(&up(o), radii.map(mm), mm(h), cx))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}

/// `body` less x > `x`.
fn less(body: &Brep, x: f64) -> Brep {
    cut(body, &block([x, -50.0, -50.0], [x + 50.0, 50.0, 50.0]))
}

/// The edge whose curve passes nearest `at`.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=64)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 64.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

/// A part, what is asked of it, and the truth of its blend.
struct Case {
    name: &'static str,
    part: Brep,
    /// A point near each edge asked, and no nearer another.
    picks: Vec<Point3>,
    r: f64,
    volume: f64,
    /// The relative band of `volume`.
    within: f64,
    /// Where the build may be Sampled, the proof it owes and the band its volume then keeps
    /// (`None`: nothing in it may be).
    sampled: Option<(Owed, f64)>,
    /// The band its volume keeps where a rib from a tangent end is marched, its edge certified
    /// on both surfaces and nothing claimed of where they cross (`None`: none may be).
    marched: Option<f64>,
    /// Faces, edges and vertices.
    counts: (usize, usize, usize),
    balls: Vec<Point3>,
}

impl Case {
    /// The part cut out of a block, in the same place.
    fn cavity(self, name: &'static str) -> Self {
        let out = block([-20.0; 3], [20.0; 3]);
        let (f, e, v) = self.counts;
        Self {
            name,
            part: cut(&out, &self.part),
            volume: 64000.0 - self.volume,
            counts: (f + 6, e + 12, v + 8),
            ..self
        }
    }

    fn blended(&self, map: Option<&Map>, backwards: bool) -> Result<Brep, InsertError> {
        let part = map.map_or_else(|| self.part.clone(), |m| rel::moved(&self.part, m).unwrap());
        let at = |q: &Point3| map.map_or(*q, |m| m.point(*q));
        let mut edges: Vec<EdgeId> = self.picks.iter().map(|q| edge_at(&part, at(q))).collect();
        if backwards {
            edges.reverse();
        }
        with_cx(|cx| blend(&part, &asks(&edges, self.r), cx)).map(|b| b.done.body)
    }

    /// Blends the part and checks it all.
    fn judge(&self, map: Option<&Map>, backwards: bool) {
        let name = format!("{} {} {backwards}", self.name, map.is_some());
        if let Err(e) = self.judged(map, backwards) {
            panic!("{name}: {e}");
        }
    }

    /// Blends the part and checks all but the checker, whose verdict it gives.
    fn judged(&self, map: Option<&Map>, backwards: bool) -> Result<(), String> {
        let name = format!("{} {} {backwards}", self.name, map.is_some());
        let body = self
            .blended(map, backwards)
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let checked = rel::valid(&body);
        let got = (
            body.faces().count(),
            body.edges().count(),
            body.vertices().count(),
        );
        // the volume by itself: `rel::measure` stops at the checker's verdict, given below
        let v = scx_mass::volume(
            &body,
            scx_mass::RelAccuracy::new(1e-12).unwrap(),
            &mut scx_brep::op::Scratch::new(),
            &mut Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap()
        .value;
        let owed: Vec<Owed> = scx_brep::op::sampled_warnings(&body)
            .into_iter()
            .filter_map(|w| match w.kind {
                WarningKind::Sampled { owed } => Some(owed),
                _ => None,
            })
            .collect();
        println!(
            "{name}: {got:?} volume {v:.11} want {:.11} owed {owed:?}",
            self.volume
        );
        assert_eq!(got, self.counts, "{name}");
        let marched = body.edges().any(|e| {
            matches!(
                e.accuracy(),
                Some(Recorded {
                    basis: Basis::Certified(Cert {
                        claim: Claim::CurveOnSurfaces,
                        ..
                    }),
                    ..
                })
            )
        });
        let within = match self.sampled {
            _ if owed.is_empty() && marched => self
                .marched
                .unwrap_or_else(|| panic!("{name}: a rib marched")),
            _ if owed.is_empty() => self.within,
            Some((o, band)) if owed.iter().all(|&w| w == o) => band,
            _ => panic!("{name}: sampled, owing {owed:?}"),
        };
        assert!(
            (v - self.volume).abs() <= within * self.volume,
            "{name}: volume {v}, {}",
            self.volume
        );
        for c in &self.balls {
            let c = map.map_or(*c, |m| m.point(*c));
            let on = |s: &Surface| {
                matches!(s, Surface::Sphere(s)
                    if (s.frame().origin() - c).length() < 1e-9 && s.radius().mm() == self.r)
            };
            let n = body.faces().filter(|f| on(f.surface())).count();
            assert_eq!(n, 1, "{name}: balls about {c:?}");
        }
        checked
    }
}

fn asks(edges: &[EdgeId], r: f64) -> Vec<BlendAsk> {
    edges
        .iter()
        .map(|&e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect()
}

/// The volume of a convex body of volume `v`, area `s` and mean curvature `m` grown by `r`.
fn steiner(v: f64, s: f64, m: f64, r: f64) -> f64 {
    v + s * r + m * r * r + 4.0 / 3.0 * PI * r * r * r
}

/// The area and the border's length of a disc of radius `rho` less what is beyond `a`.
fn d_section(rho: f64, a: f64) -> (f64, f64) {
    let (h, al) = ((rho * rho - a * a).sqrt(), fmath::acos(a / rho));
    (
        rho * rho * (PI - al) + a * h,
        2.0 * rho * (PI - al) + 2.0 * h,
    )
}

/// The disc of radius `big` less x > `a`, `h` high.
fn d_prism(big: f64, a: f64, h: f64, r: f64) -> Case {
    let (area, around) = d_section(big - r, a - r);
    let tall = h - 2.0 * r;
    let y = (big * big - a * a).sqrt();
    let yc = ((big - r) * (big - r) - (a - r) * (a - r)).sqrt();
    Case {
        name: "D prism",
        part: less(&cylinder([0.0; 3], big, h), a),
        picks: [
            [a, 0.0, h],
            [a, 0.0, 0.0],
            [a, y, 0.5 * h],
            [a, -y, 0.5 * h],
            [-big, 0.0, h],
            [-big, 0.0, 0.0],
        ]
        .map(p)
        .to_vec(),
        r,
        volume: steiner(
            area * tall,
            2.0 * area + around * tall,
            PI * tall + 0.5 * PI * around,
            r,
        ),
        within: 1e-10,
        // two rounds' rails on one support read at the band test's samples (row PF1940),
        // where the plan's chains part them (the picks' order): the balls are unchanged
        sampled: Some((Owed::RailBand, 1e-10)),
        marched: None,
        counts: (14, 24, 12),
        balls: [yc, -yc]
            .iter()
            .flat_map(|&y| [p([a - r, y, r]), p([a - r, y, h - r])])
            .collect(),
    }
}

/// The frustum of radius 10 at z = 0 and half angle `beta`, `h` high, less x > `r`.
fn half_frustum(beta: f64, h: f64, r: f64) -> Case {
    let at = |z: f64| 10.0 - z * fmath::tan(beta);
    let inner = |z: f64| at(z) - r / fmath::cos(beta);
    let (b, t, tall) = (inner(r), inner(h - r), h - 2.0 * r);
    let slant = tall / fmath::cos(beta);
    let v = PI * tall * (b * b + b * t + t * t) / 6.0;
    let s = 0.5 * PI * (b * b + t * t) + 0.5 * PI * (b + t) * slant + (b + t) * tall;
    let m = 0.5 * PI * tall
        + 0.5
            * ((FRAC_PI_2 - beta) * PI * t
                + (FRAC_PI_2 + beta) * PI * b
                + PI * (b + t)
                + PI * slant);
    let side = |z: f64| (at(z) * at(z) - r * r).sqrt();
    Case {
        name: "half frustum",
        part: less(&cone([0.0; 3], [10.0, at(h)], h), r),
        picks: [
            [r, 0.0, h],
            [r, 0.0, 0.0],
            [r, side(0.5 * h), 0.5 * h],
            [r, -side(0.5 * h), 0.5 * h],
            [-at(h), 0.0, h],
            [-10.0, 0.0, 0.0],
        ]
        .map(p)
        .to_vec(),
        r,
        volume: steiner(v, s, m, r),
        within: 1e-10,
        sampled: None,
        marched: None,
        counts: (14, 24, 12),
        balls: [1.0, -1.0]
            .iter()
            .flat_map(|&y| [p([0.0, y * b, r]), p([0.0, y * t, h - r])])
            .collect(),
    }
}

/// The ball of radius 10 less x > `r` and z < -`r`.
fn quarter_sphere(r: f64) -> Case {
    let rho = 10.0 - r;
    // its poles and its seam are on what the flats take off
    let f = frame([0.0; 3], [1.0, 0.0, 1.0], [1.0, 0.0, -1.0]);
    let ball = with_cx(|cx| scx_make::sphere(&f, mm(10.0), cx))
        .unwrap()
        .body;
    let part = cut(
        &less(&ball, r),
        &block([-50.0, -50.0, -50.0], [50.0, 50.0, -r]),
    );
    let wide = (100.0 - r * r).sqrt();
    Case {
        name: "quarter sphere",
        part,
        picks: [[r, 0.0, -r], [r, 0.0, wide], [-wide, 0.0, -r]]
            .map(p)
            .to_vec(),
        r,
        volume: steiner(
            PI * rho * rho * rho / 3.0,
            2.0 * PI * rho * rho,
            PI * rho * (1.5 + FRAC_PI_2),
            r,
        ),
        within: 1e-10,
        sampled: None,
        marched: None,
        counts: (8, 12, 6),
        balls: vec![p([0.0, rho, 0.0]), p([0.0, -rho, 0.0])],
    }
}

/// A block 40 square and 20 high less the D of radius 8 about (20, 20) and flat x = 24, from
/// z = 10 up.
fn d_pocket() -> Case {
    let (big, a, r, floor, top) = (8.0_f64, 4.0_f64, 2.0, 10.0, 20.0);
    let tool = cut(
        &cylinder([20.0, 20.0, floor], big, 11.0),
        &block([20.0 + a, 0.0, 0.0], [40.0, 40.0, 40.0]),
    );
    let (area, around) = d_section(big - r, a - r);
    let void = (area + around * r + PI * r * r) * (top - floor - r)
        + area * r
        + around * PI * r * r / 4.0
        + 2.0 * PI * r * r * r / 3.0;
    let y = (big * big - a * a).sqrt();
    let yc = ((big - r) * (big - r) - (a - r) * (a - r)).sqrt();
    Case {
        name: "D pocket",
        part: cut(&block([0.0; 3], [40.0, 40.0, top]), &tool),
        picks: [
            [24.0, 20.0, floor],
            [12.0, 20.0, floor],
            [24.0, 20.0 + y, 15.0],
            [24.0, 20.0 - y, 15.0],
        ]
        .map(p)
        .to_vec(),
        r,
        volume: 32000.0 - void,
        within: 1e-10,
        sampled: None,
        marched: None,
        counts: (15, 30, 18),
        balls: [yc, -yc]
            .iter()
            .map(|y| p([20.0 + a - r, 20.0 + y, floor + r]))
            .collect(),
    }
}

/// The cylinder of radius `big` on a floor, in the wall at y = 1 (the module docs).
fn boss(big: f64, r: f64) -> Case {
    let (l, d, c, h) = (20.0, 20.0, 1.0, 12.0);
    let floor = block([-l, -d, -5.0], [l, c + 10.0, 0.0]);
    let wall = block([-l, c, -5.0], [l, c + 10.0, h]);
    let seam = frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let post = with_cx(|cx| scx_make::cylinder(&seam, mm(big), mm(h), cx))
        .unwrap()
        .body;
    let part = op(
        &op(&floor, &wall, BooleanOp::Union),
        &post,
        BooleanOp::Union,
    );
    let (rho, yc) = (big + r, c - r);
    let xc = (rho * rho - yc * yc).sqrt();
    let half = FRAC_PI_2 + fmath::asin(yc / rho);
    let area = 2.0 * l * (yc + d) - (rho * rho * half + yc * xc);
    let border = 2.0 * (l - xc) + 2.0 * half * rho;
    let left = (h - r) * (area + border * r) + r * area + border * PI * r * r / 4.0;
    let x = (big * big - c * c).sqrt();
    Case {
        name: "boss",
        part,
        picks: [
            [0.5 * (l + x), c, 0.0],
            [-0.5 * (l + x), c, 0.0],
            [x, c, 0.5 * h],
            [-x, c, 0.5 * h],
            [0.0, -big, 0.0],
        ]
        .map(p)
        .to_vec(),
        r,
        volume: 2.0 * l * ((d + c + 10.0) * 5.0 + 10.0 * h + (d + c) * h) - left,
        within: 1e-10,
        sampled: None,
        marched: None,
        counts: (17, 39, 24),
        balls: vec![p([xc, yc, r]), p([-xc, yc, r])],
    }
}

/// A cylinder of radius 10 and 6 high under a cone narrowing at 30 degrees to z = 10, less
/// x > 4.
fn drum() -> Case {
    let (big, z1, h, a, r) = (10.0_f64, 6.0, 10.0, 4.0_f64, 1.5);
    let beta = PI / 6.0;
    let tan = fmath::tan(beta);
    let whole = op(
        &cylinder([0.0; 3], big, z1),
        &cone([0.0, 0.0, z1], [big, big - (h - z1) * tan], h - z1),
        BooleanOp::Union,
    );
    let zs = z1 - r * fmath::tan(0.5 * beta);
    let rho = |z: f64| (big - r).min(big - (z - z1) * tan - r / fmath::cos(beta));
    let side = |rad: f64, x: f64| (rad * rad - x * x).sqrt();
    let y = side(big, a);
    let yc = side(big - 2.0 * tan, a);
    Case {
        name: "drum",
        part: less(&whole, a),
        picks: [
            [-big, 0.0, 0.0],
            [a, 0.0, 0.0],
            [a, y, 3.0],
            [a, -y, 3.0],
            [-big, 0.0, z1],
            [a, yc, 8.0],
            [a, -yc, 8.0],
            [-(big - 4.0 * tan), 0.0, h],
            [a, 0.0, h],
        ]
        .map(p)
        .to_vec(),
        r,
        volume: drum_volume(),
        within: 1e-10,
        // two rounds' rails on one support read at the band test's samples (row PF1940),
        // where the plan's chains part them (the picks' order): the balls are unchanged
        sampled: Some((Owed::RailBand, 1e-10)),
        marched: None,
        counts: (20, 36, 18),
        balls: [1.0, -1.0]
            .iter()
            .flat_map(|s| [r, zs, h - r].map(|z| p([a - r, s * side(rho(z), a - r), z])))
            .collect(),
    }
}

/// The integral of `f` by Gauss's rule of three points on 400 pieces.
fn integral(f: impl Fn(f64) -> f64, from: f64, to: f64) -> f64 {
    let half = 0.5 * (to - from) / 400.0;
    let x = 0.6_f64.sqrt() * half;
    (0..400)
        .map(|i| {
            let m = from + half * f64::from(2 * i + 1);
            half / 9.0 * (5.0 * f(m - x) + 8.0 * f(m) + 5.0 * f(m + x))
        })
        .sum()
}

/// [`drum`]'s volume (the module docs).
fn drum_volume() -> f64 {
    let (r, a, beta) = (1.5, 2.5_f64, PI / 6.0);
    let (tan, cos) = (fmath::tan(beta), fmath::cos(beta));
    // the inner radius, the arc's angle and half the chord
    let cone = |z: f64| 10.0 - (z - 6.0) * tan - r / cos;
    let arc = |rho: f64| 2.0 * (PI - fmath::acos(a / rho));
    let side = |rho: f64| (rho * rho - a * a).sqrt();
    let (low, mid, high) = (r, 6.0 - r * fmath::tan(0.5 * beta), 8.5);
    let drum = |_: f64| 8.5;
    let (mut v, mut s, mut m) = (0.0, 0.0, 0.0);
    let mut add = |rho: &dyn Fn(f64) -> f64, tan: f64, cos: f64, from: f64, to: f64| {
        v += integral(|z| d_section(rho(z), a).0, from, to);
        s += integral(
            |z| arc(rho(z)) * rho(z) / cos + 2.0 * side(rho(z)),
            from,
            to,
        );
        // the wall, and the two edges it has with the flat
        m += integral(
            |z| {
                let (rho, h) = (rho(z), side(rho(z)));
                0.5 * arc(rho) + fmath::acos(cos * a / rho) * fmath::hypot(1.0, rho * tan / h)
            },
            from,
            to,
        );
    };
    add(&drum, 0.0, 1.0, low, mid);
    add(&cone, tan, cos, mid, high);
    let (b, t) = (8.5, cone(high));
    s += d_section(b, a).0 + d_section(t, a).0;
    m += 0.5 * FRAC_PI_2 * d_section(b, a).1
        + 0.5 * ((FRAC_PI_2 - beta) * arc(t) * t + FRAC_PI_2 * 2.0 * side(t))
        + 0.5 * beta * arc(b) * b;
    steiner(v, s, m, r)
}

/// A plate 10 high whose corner is hollowed by a circle of radius 21 about (62 1/6, -21).
fn knife() -> Case {
    knife_at(2.0)
}

/// [`knife`] with its three edges rounded `r` (below the plate's height, 10). Past
/// `r = 21 (sqrt 2 - 1)` the arc round's foot on the top is past the back edge at the arc's
/// middle: the rail leaves the top onto the back partway (row `PF2602`), and the back's plane
/// cuts the round, as the sections below say.
fn knife_at(r: f64) -> Case {
    let (tip, big) = (62.0 + 1.0 / 6.0, 21.0_f64);
    let side = frame([tip, -big, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let disc = with_cx(|cx| scx_make::cylinder(&side, mm(big), mm(10.0), cx))
        .unwrap()
        .body;
    let part = cut(&block([0.0, -big, 0.0], [tip, 0.0, 10.0]), &disc);
    let cx = tip - ((big + r) * (big + r) - r * r).sqrt();
    // the area under a circle of radius `rho` to `u` from its centre
    let under = |rho: f64, u: f64| {
        0.5 * (u * (rho * rho - u * u).max(0.0).sqrt()
            + rho * rho * fmath::asin((u / rho).clamp(-1.0, 1.0)))
    };
    // the section where the ball's is of radius `w`, by y: the ball's circle, then the wall's
    let area = |w: f64| {
        let inset = r - w;
        let wall = big + inset;
        let foot = r * wall / (big + r);
        cx * (foot - inset) + under(w, foot - r) - under(w, -w) + tip * (big - foot)
            - (under(wall, big) - under(wall, foot))
    };
    let top = |t: f64| r * fmath::cos(t) * area(r * fmath::cos(t));
    Case {
        name: "knife",
        part,
        picks: [
            [20.0, -big, 10.0],
            [tip - big, -big, 5.0],
            [
                tip - big * core::f64::consts::FRAC_1_SQRT_2,
                -big + big * core::f64::consts::FRAC_1_SQRT_2,
                10.0,
            ],
        ]
        .map(p)
        .to_vec(),
        r,
        volume: (10.0 - r) * area(r) + integral(top, 0.0, FRAC_PI_2),
        within: 1e-10,
        sampled: None,
        // moved off the axes, the certified cut of the arc's round by the plate's end face
        // leaves its tangent end unresolved and the rib is marched, as in the import (88
        // PF898), certified on both surfaces (PF1001): 4.4e-10 of the volume mirrored
        marched: Some(1e-9),
        counts: (10, 21, 13),
        balls: vec![p([cx, r - big, 10.0 - r])],
    }
}

/// Every order of the three picks, moved and mirrored.
#[test]
fn the_knife_edge_plate_s_corner_is_a_ball() {
    let mut case = knife();
    assert!((case.volume - 9_524.343_805_690).abs() < 1e-8);
    // the checker leaves open the order of the sphere and the side's round at the end of their
    // seam where the front's round meets them, all three tangent there, for precision (one
    // undecided, no finding): see 88 PF898
    let open = |got: Result<(), String>| {
        if let Err(e) = got {
            assert!(
                e.starts_with("check: 0 findings")
                    && e.contains("1 undecided")
                    && e.contains("RadialOrder")
                    && e.contains("Precision"),
                "{e}"
            );
        }
    };
    for _ in 0..3 {
        case.picks.rotate_left(1);
        for backwards in [false, true] {
            open(case.judged(None, backwards));
        }
    }
    for m in [rel::mirrored(), rel::turned()] {
        open(case.judged(Some(&m), false));
    }
}

/// Row `PF2602`: past `r = 21 (sqrt 2 - 1)`, about 8.70, the arc round's foot on the top is
/// past the back edge at the arc's middle, which refused the round as off its face all across
/// (an `Off` overflow the corner's ball does not roll). The pin traces the edge from its end
/// sections and builds every `r` below the plate's height; so does the trace from a quarter
/// of the edge in (`lone_starts`): the rail leaves the top onto the back, the end face that
/// cuts the round. The closed form agrees with the pin's volumes (9: 8399.578387139165, 9.999:
/// 8141.966455196316) to 3e-15. From 10, the plate's height, the corner's ball takes the
/// whole upright (its centre is `r` below the top, square to the upright), so the blend is
/// refused as too large, naming the height less the fit margin; the pin refuses there too
/// (10: its code 4, failing inside its build; 12: its code 3).
#[test]
fn the_knife_edge_plate_s_corner_is_a_ball_past_the_back_edge() {
    for r in [9.0, 9.5, 9.9, 9.999] {
        let case = knife_at(r);
        case.judge(None, false);
        case.judge(None, true);
    }
    for r in [10.0, 10.001, 12.0] {
        let case = knife_at(r);
        for backwards in [false, true] {
            match case.blended(None, backwards) {
                // the upright's length, 10, less the fit margin (1000 of its accuracy, 1e-5)
                Err(InsertError::TooLarge { fits, .. }) => {
                    assert!((fits - 9.99).abs() < 1e-9, "r {r}: fits {fits}");
                }
                other => panic!("r {r}: {other:?}"),
            }
        }
    }
}

#[test]
fn corners_of_a_cylinder_and_two_planes_are_balls() {
    let d = d_prism(10.0, 4.0, 10.0, 2.0);
    d.judge(None, false);
    d.cavity("D cavity").judge(None, false);
    d_pocket().judge(None, false);
    boss(5.0, 2.0).judge(None, false);
}

#[test]
fn corners_of_a_cone_and_two_planes_are_balls() {
    for beta in [0.3, -0.3] {
        let c = half_frustum(beta, 8.0, 1.5);
        c.judge(None, false);
        c.cavity("half frustum cavity").judge(None, false);
    }
}

#[test]
fn corners_of_a_sphere_and_two_planes_are_balls() {
    let c = quarter_sphere(2.0);
    c.judge(None, false);
    c.cavity("quarter sphere cavity").judge(None, false);
}

#[test]
fn corners_of_one_plane_are_balls() {
    let d = drum();
    d.judge(None, false);
    d.cavity("drum cavity").judge(None, false);
}

#[test]
fn a_moved_part_and_the_picks_reversed_have_the_same_balls() {
    for case in [d_prism(10.0, 4.0, 10.0, 2.0), boss(5.0, 2.0), drum()] {
        case.judge(None, true);
        for m in [rel::mirrored(), rel::turned()] {
            case.judge(Some(&m), false);
            case.judge(Some(&m), true);
        }
    }
}

/// The boss as wide as the ball, to either side: the pin takes a ball beside a cylinder wider
/// than it only, also where it is outside the cylinder.
#[test]
fn a_cylinder_no_wider_than_the_ball_is_not_a_ball_corner() {
    let doc = Document::default();
    let tol = doc.resolution().approx();
    for (big, ball) in [
        (2.0 + 1.01 * tol.mm(), true),
        (2.01, true),
        (2.0 + 0.99 * tol.mm(), false),
        (2.0, false),
        (1.99, false),
    ] {
        let case = boss(big, 2.0);
        let edges: Vec<EdgeId> = case.picks.iter().map(|q| edge_at(&case.part, *q)).collect();
        let asks = asks(&edges, 2.0);
        let stop = scx_num::budget::Stop::new();
        let plan = plan(&case.part, &asks, tol, &mut Budget::unlimited(), &stop).unwrap();
        let routes: Vec<CornerRoute> = plan
            .corners()
            .iter()
            .filter(|c| c.blended().len() == 3)
            .map(|c| classify(&case.part, &plan, &asks, c, &BlendOptions::default()))
            .collect();
        assert_eq!(routes.len(), 2);
        for r in routes {
            let no = matches!(
                r,
                CornerRoute::ViaSetback {
                    event: CornerEvent::Ball,
                    why: SetbackWhy::NotPlanar,
                    ..
                }
            );
            assert_eq!(!no, ball, "{big}: {r:?}");
        }
        if ball {
            case.judge(None, false);
        } else {
            assert!(case.blended(None, false).is_err(), "{big}");
        }
    }
}
