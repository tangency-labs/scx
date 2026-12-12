// Written for solidcorex. Apache-2.0.
//! SolidCraft boolean and split tests whose operands are drawn (PF3018 batch B9): extrusions
//! of splines and arcs, an open extrusion as a split sheet, a revolve. Each is restated as the
//! scx makers and the boolean or split it calls, and judged against closed forms (quadrature
//! exact for the polynomials involved where named), the Full check and named refusals.
//!
//! - `crates/kernel-solidcore/src/outline_tests.rs`: a lip swept a quarter turn on a round rim;
//! - `planar_faces_tests.rs`: a cut of an extruded spline keeps its spline wall;
//! - `sphere_lens_tests.rs`: a lens cut from a quarter ball;
//! - `splitface.rs`: a box split by sheets of tangent spline spans, creased runs and a quarter
//!   cylinder.
#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, Sides, SplitRefusal, Tool, boolean, split,
};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, RegionId};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn, block, cylinder, extrude, extrude_sheet, revolve};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn res() -> scx_num::units::Resolution {
    Document::default().resolution()
}

fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn world() -> Frame {
    Frame::WORLD
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    block(
        &frame(lo, Vec3::Z, Vec3::X),
        size,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn within(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} vs {want}"
    );
}

/// `b` checks (Full) clean as solids; the number of shells of its solid regions.
fn clean_solid(b: &Brep, what: &str) -> usize {
    let doc = Document::default();
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(r.class, Class::Solid, "{what}: {r:?}");
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{what}: {r:?}");
    b.regions()
        .filter(|g| g.is_solid())
        .map(|g| g.shells().count())
        .sum()
}

/// Five-point Gauss-Legendre over `[a, b]` on `n` panels: exact for polynomials of degree 9
/// on each panel.
fn gauss(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let nodes = [
        (0.0, 128.0 / 225.0),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let h = (b - a) / f64::from(n);
    let mut sum = 0.0;
    for i in 0..n {
        let m = a + h * (f64::from(i) + 0.5);
        for (x, w) in nodes {
            sum += w * h / 2.0 * f(m + x * h / 2.0);
        }
    }
    sum
}

/// The cubic Bezier `c` at `t`, and its derivative.
fn bezier(c: [Point2; 4], t: f64) -> (Point2, Point2) {
    let s = 1.0 - t;
    let (b0, b1, b2, b3) = (s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t);
    let at = p(
        b0 * c[0].x + b1 * c[1].x + b2 * c[2].x + b3 * c[3].x,
        b0 * c[0].y + b1 * c[1].y + b2 * c[2].y + b3 * c[3].y,
    );
    let (d0, d1, d2) = (3.0 * s * s, 6.0 * s * t, 3.0 * t * t);
    let d = p(
        d0 * (c[1].x - c[0].x) + d1 * (c[2].x - c[1].x) + d2 * (c[3].x - c[2].x),
        d0 * (c[1].y - c[0].y) + d1 * (c[2].y - c[1].y) + d2 * (c[3].y - c[2].y),
    );
    (at, d)
}

// ---------------------------------------------------------------------------------------
// A lip swept on a round rim.

/// SolidCraft's `lip` (`outline_tests.rs`): a `1 x 1` lip on the top (`z = 10`) of a round body
/// of radius 10 about z, its outer side `inset` in from the body's side, swept a quarter turn
/// from the xz plane about z: the square revolved, here about the frame's y axis (world z).
fn lip(inset: f64) -> Brep {
    let (x0, x1) = (9.0 - inset, 10.0 - inset);
    let square = vec![
        Segment::line(p(x0, 10.0), p(x1, 10.0)),
        Segment::line(p(x1, 10.0), p(x1, 11.0)),
        Segment::line(p(x1, 11.0), p(x0, 11.0)),
        Segment::line(p(x0, 11.0), p(x0, 10.0)),
    ];
    let region = Region::new(square, vec![], res()).unwrap();
    // x along world x, y along world z: the frame's z is -y.
    let f = frame([0.0; 3], -Vec3::Y, Vec3::X);
    revolve(
        &region,
        &f,
        Turn::Partial {
            from: 0.0,
            to: FRAC_PI_2,
        },
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// SolidCraft's `a_lip_swept_on_a_round_rim_joins_it` (`crates/kernel-solidcore/src/
/// outline_tests.rs`): the lip flush with the body's side and set in 0.5, joined to the body
/// either way round: one solid of one shell, Full-clean, `1000 pi + pi (r1^2 - r0^2) / 4`.
#[test]
fn a_lip_swept_on_a_round_rim_joins_it() {
    let body = cylinder(
        &world(),
        mm(10.0),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    for inset in [0.0, 0.5] {
        let (r0, r1) = (9.0 - inset, 10.0 - inset);
        let want = PI * 1000.0 + PI * (r1 * r1 - r0 * r0) / 4.0;
        let l = lip(inset);
        within(volume(&l), PI * (r1 * r1 - r0 * r0) / 4.0, 1e-9, "the lip");
        for (a, b) in [(&body, &l), (&l, &body)] {
            let what = format!("inset {inset}");
            let r = run(a, b, BooleanOp::Union);
            assert_eq!(clean_solid(&r, &what), 1, "{what}: one shell");
            within(volume(&r), want, 1e-9, &what);
        }
    }
}

// ---------------------------------------------------------------------------------------
// A cut of an extruded spline.

/// SolidCraft's `a_cut_of_an_extruded_spline_keeps_its_spline_wall` (`crates/kernel-solidcore/
/// src/planar_faces_tests.rs`): a plate whose outline is three lines and a cubic, extruded 10,
/// less a hole of radius 3 at `(20, 10)`. The cut keeps the spline wall as the one free-form
/// face and stays under 12 faces; its volume is `10 A - 90 pi` for the outline's area `A`, the
/// rectangle under the cubic less the integral of `y dx` along it (five-point Gauss-Legendre,
/// exact for its degree-5 integrand). Full-clean.
#[test]
fn a_cut_of_an_extruded_spline_keeps_its_spline_wall() {
    let c = [p(40.0, 20.0), p(30.0, 35.0), p(10.0, 5.0), p(0.0, 20.0)];
    let outline = vec![
        Segment::line(p(0.0, 0.0), p(40.0, 0.0)),
        Segment::line(p(40.0, 0.0), p(40.0, 20.0)),
        Segment::cubic(c[0], c[1], c[2], c[3]),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    let region = Region::new(outline, vec![], res()).unwrap();
    let plate = extrude(
        &region,
        &world(),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let free = |b: &Brep| {
        b.faces()
            .filter(|f| !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
            .count()
    };
    assert_eq!(free(&plate), 1);
    // The area under the cubic, traversed from x = 40 to 0: minus the integral of y x' dt.
    let under = -gauss(
        |t| {
            let (at, d) = bezier(c, t);
            at.y * d.x
        },
        0.0,
        1.0,
        1,
    );
    within(volume(&plate), 10.0 * under, 1e-10, "the plate");
    let hole = cylinder(
        &frame([20.0, 10.0, -1.0], Vec3::Z, Vec3::X),
        mm(3.0),
        mm(12.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let cut = run(&plate, &hole, BooleanOp::Subtract);
    assert_eq!(free(&cut), 1);
    assert!(cut.faces().len() < 12, "{}", cut.faces().len());
    within(volume(&cut), 10.0 * under - 90.0 * PI, 1e-9, "the cut");
    clean_solid(&cut, "the cut");
}

// ---------------------------------------------------------------------------------------
// A lens cut from a quarter ball.

/// SolidCraft's `dome` (`sphere_lens_tests.rs`): the half disc of radius 25 (`z >= 0` in the xz
/// plane) revolved a quarter turn about x, right-handed: the quarter ball `y <= 0, z >= 0`.
/// The frame's x is world z and its y world x, the axis.
fn dome() -> Brep {
    let half = vec![
        Segment::arc(p(0.0, 0.0), p(0.0, -25.0), p(0.0, 25.0), Sense::Forward),
        Segment::line(p(0.0, 25.0), p(0.0, -25.0)),
    ];
    let region = Region::new(half, vec![], res()).unwrap();
    let f = frame([0.0; 3], Vec3::Y, Vec3::Z);
    revolve(
        &region,
        &f,
        Turn::Partial {
            from: 0.0,
            to: FRAC_PI_2,
        },
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// SolidCraft's `projected_spherical_outline_does_not_block_a_lens_cut` (`crates/
/// kernel-solidcore/src/sphere_lens_tests.rs`, #2750): the lens where the disc of radius 25
/// meets the disc of radius 15 about `(0, 20)` in the xz plane (they cross at `(+-15, 20)`),
/// extruded 30 along `-y`, cut from the quarter ball: the radius 25 cylinder holds the ball
/// and only touches it. The removed part is the integral of the ball's depth
/// `sqrt(625 - x^2 - z^2)` over the lens: below `z = 20` over the small disc's chord (the
/// depth's x-integral closed, the z-integral over `z = 20 - 15 cos t` by Gauss-Legendre),
/// above it over the ball's own section, `pi / 2 (625 * 5 - (25^3 - 20^3) / 3)`. SolidCraft's
/// recorded `8810.08973246` is checked against that. One solid, Full-clean, nothing above
/// `z = 20`.
#[test]
fn projected_spherical_outline_does_not_block_a_lens_cut() {
    let target = dome();
    let quarter = PI * 25.0 * 25.0 * 25.0 / 3.0;
    within(volume(&target), quarter, 1e-10, "the dome");
    let lens = vec![
        Segment::arc(p(0.0, 20.0), p(-15.0, 20.0), p(15.0, 20.0), Sense::Forward),
        Segment::arc(p(0.0, 0.0), p(15.0, 20.0), p(-15.0, 20.0), Sense::Forward),
    ];
    let region = Region::new(lens, vec![], res()).unwrap();
    // x along world x, y along world z: extruded along the frame's z, world -y.
    let f = frame([0.0; 3], -Vec3::Y, Vec3::X);
    let cutter = extrude(
        &region,
        &f,
        Span::new(mm(0.0), mm(30.0)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    // The x-integral of sqrt(a^2 - x^2) over [-w, w].
    let across = |a2: f64, w: f64| {
        let a = a2.sqrt();
        w * (a2 - w * w).max(0.0).sqrt() + a2 * fmath::asin((w / a).min(1.0))
    };
    let low = gauss(
        |t| {
            let (s, c) = fmath::sin_cos(t);
            let z = 20.0 - 15.0 * c;
            across(625.0 - z * z, 15.0 * s) * 15.0 * s
        },
        0.0,
        FRAC_PI_2,
        64,
    );
    let high = PI / 2.0 * (625.0 * 5.0 - (25.0 * 25.0 * 25.0 - 20.0 * 20.0 * 20.0) / 3.0);
    let want = quarter - low - high;
    assert!((want - 8_810.089_732_46).abs() < 1e-3, "{want}");
    let result = run(&target, &cutter, BooleanOp::Subtract);
    within(volume(&result), want, 1e-8, "the lens cut");
    assert_eq!(clean_solid(&result, "the lens cut"), 1);
    for v in result.vertices() {
        assert!(
            v.point().z < 20.0 + 1e-9,
            "a lid above the cut: {:?}",
            v.point()
        );
    }
}

// ---------------------------------------------------------------------------------------
// Bodies split by drawn sheets.

/// The open extrusion of `segments` (in the xy plane) from `z0` to `z1`.
fn sheet_of(segments: Vec<Segment>, z0: f64, z1: f64) -> (Brep, scx_brep::FaceId) {
    let chain = Polycurve::new(segments, res()).unwrap();
    let made = extrude_sheet(
        &chain,
        &world(),
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let first = made.faces.walls[0];
    (made.body, first)
}

fn split_by(body: &Brep, sheet: &Brep, facing: scx_brep::FaceId) -> Result<Sides, BooleanError> {
    split(
        body,
        &Tool::Sheet { sheet, facing },
        &mut PlainCx::new().cx(&Document::default()),
    )
}

/// A region's volume: the midpoints of its shells' enclosures, each at most `1e-6` wide.
fn region_volume(b: &Brep, r: RegionId) -> f64 {
    b.region(r)
        .unwrap()
        .shells()
        .map(|s| {
            let e =
                scx_mass::enclose_shell(b, s.id(), 1e-6, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
            0.5 * (e.lo + e.hi)
        })
        .sum()
}

/// The two sides' volumes, ascending; each side one region that, taken out, is a closed solid
/// checking clean.
fn sides(s: &Sides) -> [f64; 2] {
    assert_eq!((s.front.len(), s.back.len()), (1, 1));
    let doc = Document::default();
    for &r in s.front.iter().chain(&s.back) {
        let (part, _) = s.done.body.part(&[r], &doc).unwrap();
        let found = scx_check::check(&part, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(found.is_clean(), "region {r:?}: {found:?}");
        assert_eq!(found.class, Class::Solid, "region {r:?}");
    }
    let mut v = [
        region_volume(&s.done.body, s.front[0]),
        region_volume(&s.done.body, s.back[0]),
    ];
    v.sort_by(f64::total_cmp);
    v
}

/// Cubic spans along x from `x = -3`, 6 wide each with x controls evenly spaced (so x runs
/// linearly and y is a cubic in x), meeting tangent: the spans `ys`.
fn spans(ys: &[[f64; 4]]) -> Vec<Segment> {
    ys.iter()
        .enumerate()
        .map(|(i, y)| {
            let x0 = -3.0 + 6.0 * f64::from(u32::try_from(i).unwrap());
            Segment::cubic(
                p(x0, y[0]),
                p(x0 + 2.0, y[1]),
                p(x0 + 4.0, y[2]),
                p(x0 + 6.0, y[3]),
            )
        })
        .collect()
}

/// The integral of `y dx` over span `y`'s `t0..t1` (`dx = 6 dt`): Gauss-Legendre, exact.
fn span_integral(y: &[f64; 4], t0: f64, t1: f64) -> f64 {
    let bern = |t: f64| {
        let s = 1.0 - t;
        y[0] * s * s * s + 3.0 * y[1] * s * s * t + 3.0 * y[2] * s * t * t + y[3] * t * t * t
    };
    6.0 * gauss(bern, t0, t1, 1)
}

const YS: [[f64; 4]; 3] = [
    [5.0, 5.0, 4.0, 4.0],
    [4.0, 4.0, 6.0, 6.0],
    [6.0, 6.0, 5.0, 5.0],
];

/// SolidCraft's `a_face_of_a_smooth_sheet_splits_with_the_whole_sheet` (`crates/
/// kernel-solidcore/src/splitface.rs`, #3830): three cubic spans meeting tangent, extruded from
/// `z = -5` to 15, cross the cube `0..10`; the sheet (the first span's face picked, its smooth
/// run the whole sheet) splits it into `10` times the integral of `y dx` over `x` in `0..10`
/// under it and the rest. Two spans, which end inside the cube at `x = 9`, cut nothing: the
/// split is refused as not dividing (SolidCraft leaves the cube whole).
#[test]
fn a_face_of_a_smooth_sheet_splits_with_the_whole_sheet() {
    let under = 10.0
        * (span_integral(&YS[0], 0.5, 1.0)
            + span_integral(&YS[1], 0.0, 1.0)
            + span_integral(&YS[2], 0.0, 1.0 / 6.0));
    let cube = cuboid([0.0; 3], [10.0; 3]);
    let (sheet, first) = sheet_of(spans(&YS), -5.0, 15.0);
    assert_eq!(sheet.faces().len(), 3);
    let v = sides(&split_by(&cube, &sheet, first).unwrap());
    let (lo, hi) = (under.min(1000.0 - under), under.max(1000.0 - under));
    within(v[0], lo, 1e-6, "smaller");
    within(v[1], hi, 1e-6, "larger");
    let (short, first) = sheet_of(spans(&YS[..2]), -5.0, 15.0);
    assert_eq!(
        split_by(&cube, &short, first).unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::DoesNotDivide))
    );
}

/// SolidCraft's `a_face_that_ends_inside_the_body_leaves_it_whole` (`splitface.rs`, #17192): one
/// span over `x` in `-3..3` ends inside the cube `0..10`: it does not divide it, never a lamina
/// and a body with a slit (scx refuses it by name; SolidCraft gives the cube back whole).
#[test]
fn a_face_that_ends_inside_the_body_leaves_it_whole() {
    let cube = cuboid([0.0; 3], [10.0; 3]);
    let (sheet, first) = sheet_of(spans(&YS[..1]), -5.0, 15.0);
    assert_eq!(sheet.faces().len(), 1);
    assert_eq!(
        split_by(&cube, &sheet, first).unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::DoesNotDivide))
    );
}

/// SolidCraft's `a_face_of_a_creased_sheet_that_stops_short_splits_with_the_whole_sheet`
/// (`splitface.rs`, #17250): two spans meeting tangent from `x = -3` to 9, then a line rising
/// 1 in 50 to `x = 13` (a crease of about 1.15 degrees), from `z = -5` to 15. The spans alone
/// end inside the cube; the whole sheet splits it into two closed solids, the part under it
/// `10` times the spans' integral over `0..9` plus the line's over `9..10`, 6.01: 485.725.
#[test]
fn a_face_of_a_creased_sheet_that_stops_short_splits_with_the_whole_sheet() {
    let under = 10.0 * (span_integral(&YS[0], 0.5, 1.0) + span_integral(&YS[1], 0.0, 1.0) + 6.01);
    assert!((under - 485.725).abs() < 1e-9, "{under}");
    let mut chain = spans(&YS[..2]);
    chain.push(Segment::line(p(9.0, 6.0), p(13.0, 6.08)));
    let cube = cuboid([0.0; 3], [10.0; 3]);
    let (sheet, first) = sheet_of(chain, -5.0, 15.0);
    assert_eq!(sheet.faces().len(), 3);
    let v = sides(&split_by(&cube, &sheet, first).unwrap());
    within(v[0], under, 1e-6, "under");
    within(v[1], 1000.0 - under, 1e-6, "over");
}

/// SolidCraft's `a_bar_is_cut_where_it_crosses_the_cylinder_as_at_the_pick` (`splitface.rs`,
/// #20389): the bar `x` in `-10..60`, `y` in `22..28`, `z` in `0..4` split by a quarter of the
/// cylinder of radius 10 about `(30, 20)` along z (the quarter toward `+x +y`, from `z = -5` to
/// 10). The bar crosses the quarter once, at `x = 30 + sqrt(100 - (y - 20)^2)`, not where it
/// meets the cylinder extended: the piece toward `x = -10` holds
/// `4 (6 * 40 + integral of sqrt(100 - u^2) over 2..8)`, the piece toward `x = 60`
/// `4 (6 * 30 - that integral)`.
#[test]
fn a_bar_is_cut_where_it_crosses_the_cylinder_as_at_the_pick() {
    let quarter = vec![Segment::arc(
        p(30.0, 20.0),
        p(40.0, 20.0),
        p(30.0, 30.0),
        Sense::Forward,
    )];
    let (sheet, face) = sheet_of(quarter, -5.0, 10.0);
    let primitive = |u: f64| u / 2.0 * (100.0 - u * u).sqrt() + 50.0 * fmath::asin(u / 10.0);
    let segment = primitive(8.0) - primitive(2.0);
    let bar = cuboid([-10.0, 22.0, 0.0], [60.0, 28.0, 4.0]);
    let v = sides(&split_by(&bar, &sheet, face).unwrap());
    let (start, end) = (4.0 * (240.0 + segment), 4.0 * (180.0 - segment));
    within(v[0], end.min(start), 1e-6, "smaller");
    within(v[1], end.max(start), 1e-6, "larger");
}
