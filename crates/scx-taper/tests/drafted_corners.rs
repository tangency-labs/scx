// Written for solidcorex. Apache-2.0.
//! A curved wall that runs into a line's wall keeps the draft it is asked for (row `PF8846`):
//! every point of it leans by the angle and stands the angle's offset from the profile, the full
//! check finds nothing, and the volume is the sum of the profile's exact offset sections, each cut
//! where the moved curve crosses the moved line. Ruled between the profile and the cut top curve,
//! as solidcore builds it, the arch's wall leant 4.957 degrees for 5 and stood 0.0009 mm off, the
//! flat arch's 4.555 and 0.0092 mm.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, check};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_taper::{Corner, Span, Taper, extrude};

const HEIGHT: f64 = 5.0;
/// How far a wall may stand from the drafted one, and its lean from the angle: the wall's net is
/// fitted within a thousandth of the resolution.
const OFF: f64 = 1e-7;
const LEAN: f64 = 1e-5;

/// An arch over the base line from `(0, 0)` to `(8, 0)`, by the two middle control points.
type Arch = [Point2; 2];
const TALL: Arch = [Point2::new(0.0, 12.0), Point2::new(8.0, 12.0)];
const FLAT: Arch = [Point2::new(2.0, 4.0), Point2::new(6.0, 4.0)];

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn cubic([a, b]: Arch) -> Segment {
    Segment::cubic(p(0.0, 0.0), a, b, p(8.0, 0.0))
}

fn polygon(q: &[Point2]) -> Vec<Segment> {
    (0..q.len())
        .map(|i| Segment::line(q[i], q[(i + 1) % q.len()]))
        .collect()
}

fn arch(a: Arch) -> Vec<Segment> {
    vec![cubic(a), Segment::line(p(8.0, 0.0), p(0.0, 0.0))]
}

/// The arch standing on a block 32 by 15: two inner corners.
fn on_a_block(a: Arch) -> Vec<Segment> {
    let mut out = vec![cubic(a)];
    let q = [
        p(8.0, 0.0),
        p(20.0, 0.0),
        p(20.0, -15.0),
        p(-12.0, -15.0),
        p(-12.0, 0.0),
        p(0.0, 0.0),
    ];
    out.extend(q.windows(2).map(|w| Segment::line(w[0], w[1])));
    out
}

fn raised(
    [outer, hole]: [&[Segment]; 2],
    frame: &Frame,
    end: f64,
    degrees: f64,
) -> (Brep, scx_taper::TaperFaces) {
    let doc = Document::default();
    let holes = if hole.is_empty() {
        vec![]
    } else {
        vec![hole.to_vec()]
    };
    let drawn = Region::drawn(outer.to_vec(), holes, doc.resolution()).unwrap();
    let made = extrude(
        drawn.region(),
        frame,
        Span::new(Length::ZERO, Length::from_mm(end)),
        Taper::new(degrees.to_radians(), Corner::Tangent),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    (made.body, made.faces)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let m = mass(b, &spec, &mut scratch, &mut budget, &Stop::new());
    m.unwrap().volume
}

fn sound(b: &Brep) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let f = check(b, &mut cx, Scope::Full).unwrap();
        assert_eq!(f.class, Class::Solid);
        assert!(f.list.is_empty(), "{proofs:?}: {:?}", f.list);
        assert!(f.undecided.is_empty(), "{proofs:?}: {:?}", f.undecided);
    }
}

/// The distance from `x` to `s`.
fn distance(s: &Segment, x: Point2) -> f64 {
    let d = |t: f64| (s.point_at(t) - x).length();
    let k = (0..=400)
        .min_by(|a, b| d(f64::from(*a) / 400.0).total_cmp(&d(f64::from(*b) / 400.0)))
        .unwrap();
    let mid = f64::from(k) / 400.0;
    let (mut lo, mut hi) = ((mid - 0.0025).max(0.0), (mid + 0.0025).min(1.0));
    for _ in 0..60 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if d(a) < d(b) {
            hi = b;
        } else {
            lo = a;
        }
    }
    d(0.5 * (lo + hi))
}

/// How far the lean of `body`'s curved walls comes from `degrees`, and their distance from the
/// profile's curve `s` from the offset there, at the most over a grid, in `frame`. At least one
/// wall is read.
fn worst(body: &Brep, frame: &Frame, s: &Segment, degrees: f64) -> (f64, f64) {
    let t = fmath::tan(degrees.to_radians()).abs();
    let (mut lean, mut off, mut read) = (0.0_f64, 0.0_f64, 0);
    for f in body.faces() {
        let net = match f.surface() {
            Surface::Nurbs(n) => n.as_ref().clone(),
            Surface::Procedural(w) => w.net().clone(),
            _ => continue,
        };
        read += 1;
        let (du, dv) = (net.domain().x_interval(), net.domain().y_interval());
        let at = |i: f64, k: f64| {
            let uv = [du.min() + du.length() * i, dv.min() + dv.length() * k];
            let q = net.point(uv, [Approach::Above, Approach::Above]).unwrap();
            let d = Point3::new(q[0], q[1], q[2]) - frame.origin();
            Vec3::new(
                d.dot(frame.x().as_vec()),
                d.dot(frame.y().as_vec()),
                d.dot(frame.z().as_vec()),
            )
        };
        for i in 0..=40 {
            for k in 0..=10 {
                let (i, k) = (f64::from(i) / 40.0, f64::from(k) / 10.0);
                let e = 1e-5;
                let a = at((i + e).min(1.0), k) - at((i - e).max(0.0), k);
                let b = at(i, (k + e).min(1.0)) - at(i, (k - e).max(0.0));
                let n = a.cross(b);
                let leans = fmath::asin(n.z.abs() / n.length()).to_degrees();
                lean = lean.max((leans - degrees.abs()).abs());
                let q = at(i, k);
                off = off.max((distance(s, p(q.x, q.y)) - t * q.z.abs()).abs());
            }
        }
    }
    assert!(read > 0);
    (lean, off)
}

/// The area over the line `y = line` and under the arch moved `inward` along its normals.
fn section(s: &Segment, inward: f64, line: f64) -> f64 {
    let moved = |t: f64| {
        let (q, d): (Point2, Vec2) = (s.point_at(t), s.derivative_at(t));
        let l = d.length();
        p(q.x + inward * d.y / l, q.y - inward * d.x / l)
    };
    let (mut lo, mut hi) = (0.0, 0.45);
    for _ in 0..80 {
        let m = 0.5 * (lo + hi);
        if moved(m).y < line { lo = m } else { hi = m }
    }
    let of = |n: u32| {
        let q: Vec<Point2> = (0..=n)
            .map(|i| moved(lo + (1.0 - 2.0 * lo) * f64::from(i) / f64::from(n)))
            .collect();
        let twice: f64 = (0..q.len())
            .map(|i| {
                let (a, b) = (q[i], q[(i + 1) % q.len()]);
                b.x * a.y - a.x * b.y
            })
            .sum();
        0.5 * twice
    };
    // the chords' error falls with the square of their number
    let (a, b) = (of(1000), of(2000));
    b + (b - a) / 3.0
}

/// The integral of `f` over the height, by five-point Gauss-Legendre on two halves.
fn over_the_height(f: impl Fn(f64) -> f64) -> f64 {
    let (a, b) = (0.538_469_310_105_683_1, 0.906_179_845_938_664);
    let (wa, wb) = (0.478_628_670_499_366_47, 0.236_926_885_056_189_1);
    let rule = [(-b, wb), (-a, wa), (0.0, 128.0 / 225.0), (a, wa), (b, wb)];
    let half = HEIGHT / 2.0;
    (0..2)
        .flat_map(|k| rule.map(|(x, w)| (half * (f64::from(k) + 0.5 * (x + 1.0)), 0.5 * half * w)))
        .map(|(z, w)| w * f(z))
        .sum()
}

fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-8 * want,
        "{what}: {got}, want {want}"
    );
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(120.0, -40.0, 60.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

/// Narrowing, the arch's walls run into the base line's at both of its corners.
#[test]
fn a_narrowing_arch_keeps_its_lean_to_its_corners() {
    for (what, a, degrees) in [
        ("tall", TALL, 0.5_f64),
        ("tall", TALL, 5.0),
        ("tall", TALL, 10.0),
        ("flat", FLAT, 5.0),
    ] {
        let t = fmath::tan(degrees.to_radians());
        let want = over_the_height(|z| section(&cubic(a), t * z, t * z));
        for (frame, end) in [
            (Frame::WORLD, HEIGHT),
            (tilted(), HEIGHT),
            (tilted(), -HEIGHT),
        ] {
            let (body, faces) = raised([&arch(a), &[]], &frame, end, degrees);
            assert!(faces.corners.is_empty());
            close(volume(&body), want, what);
            let (lean, off) = worst(&body, &frame, &cubic(a), degrees);
            assert!(
                lean < LEAN && off < OFF,
                "{what} {degrees} {end}: {lean} {off}"
            );
            sound(&body);
        }
    }
}

/// Growing, they do so at the two inner corners of the arch on a block.
#[test]
fn a_growing_arch_keeps_its_lean_to_its_inner_corners() {
    for degrees in [5.0_f64, 10.0, 20.0] {
        let t = fmath::tan(degrees.to_radians());
        let want = over_the_height(|z| {
            let d = t * z;
            (32.0 + 2.0 * d) * (15.0 + 2.0 * d) + section(&cubic(TALL), -d, d)
        });
        let (body, _) = raised([&on_a_block(TALL), &[]], &Frame::WORLD, HEIGHT, -degrees);
        close(volume(&body), want, "on a block");
        let (lean, off) = worst(&body, &Frame::WORLD, &cubic(TALL), degrees);
        assert!(lean < LEAN && off < OFF, "{degrees}: {lean} {off}");
        sound(&body);
    }
}

/// A hole of the arch closes as the arch itself does.
#[test]
fn an_arch_shaped_hole_is_the_arch_it_leaves_out() {
    let square = polygon(&[
        p(-10.0, -10.0),
        p(20.0, -10.0),
        p(20.0, 20.0),
        p(-10.0, 20.0),
    ]);
    let t = fmath::tan(5.0_f64.to_radians());
    let want = over_the_height(|z| {
        let side = 30.0 + 2.0 * t * z;
        side * side - section(&cubic(TALL), t * z, t * z)
    });
    let (body, _) = raised([&square, &arch(TALL)], &Frame::WORLD, HEIGHT, -5.0);
    close(volume(&body), want, "hole");
    let (lean, off) = worst(&body, &Frame::WORLD, &cubic(TALL), 5.0);
    assert!(lean < LEAN && off < OFF, "{lean} {off}");
    sound(&body);
}

/// Beside an arc that is ruled itself, only the arc's wall owes its proof: the cubic's meets
/// the line's along their true curve.
#[test]
fn a_cubic_beside_a_ruled_arc_keeps_its_own_lean() {
    let last = Segment::cubic(p(4.0, 4.0), p(2.0, 4.0), p(0.0, 3.0), p(0.0, 0.0));
    let outer = [
        Segment::line(p(0.0, 0.0), p(8.0, 0.0)),
        Segment::arc(p(4.0, 0.0), p(8.0, 0.0), p(4.0, 4.0), Sense::Forward),
        last,
    ];
    let (body, faces) = raised([&outer, &[]], &Frame::WORLD, HEIGHT, 5.0);
    let drafted = |i: usize| {
        let f = body.face(faces.walls[0][i][0]).unwrap();
        matches!(f.surface(), Surface::Procedural(_))
    };
    assert_eq!([drafted(1), drafted(2)], [false, true]);
    sound(&body);
}

/// How many of `body`'s walls are drafted walls, not ruled ones.
fn drafted(body: &Brep) -> usize {
    let of = |f: &scx_brep::Face| matches!(f.surface(), Surface::Procedural(_));
    body.faces().filter(|f| of(f)).count()
}

/// The arch between two lines that leave its ends `turn` radians off its tangents there, inward,
/// down to a floor.
fn on_almost_tangent_legs(turn: f64) -> Vec<Segment> {
    // the flat arch's end tangents climb and fall 2 in 1
    let leg = |sign: f64| {
        let a = fmath::atan(2.0) - turn;
        p(-sign * 6.0 * fmath::cos(a), -6.0 * fmath::sin(a))
    };
    let (l, r) = (leg(1.0), leg(-1.0));
    let q = [p(8.0, 0.0), p(8.0 + r.x, r.y), p(l.x, l.y), p(0.0, 0.0)];
    let mut out = vec![cubic(FLAT)];
    out.extend(q.windows(2).map(|w| Segment::line(w[0], w[1])));
    out
}

/// Beside an almost tangent line how near a curve lies to both walls says little of where they
/// cross: a wall is trimmed only where its own crossing is proved within the tolerance, and ruled
/// at a shallower corner.
#[test]
fn an_arch_beside_almost_tangent_lines_is_trimmed_only_where_they_surely_cross() {
    for (turn, trimmed) in [(1e-1, 1), (1e-2, 1), (1e-3, 0), (1e-4, 0)] {
        let outer = on_almost_tangent_legs(-turn);
        let (body, _) = raised([&outer, &[]], &Frame::WORLD, HEIGHT, 5.0);
        assert_eq!(drafted(&body), trimmed, "{turn}");
        sound(&body);
    }
}

/// Far from the origin a line's plane is written from a rounded point: here its two ends round to
/// different lines, and the wall beside it is trimmed against the very plane that is written.
#[test]
fn a_diagonal_line_far_out_trims_by_the_plane_written() {
    // 1 + 2^-34: far out, x loses the step and y keeps it
    let e = 1.0 + 1.0 / 17_179_869_184.0;
    let outer = [
        Segment::line(p(0.0, 0.0), p(e, e)),
        Segment::cubic(p(e, e), p(e - 1.0, e + 2.0), p(-2.0, 2.0), p(0.0, 0.0)),
    ];
    let far = Frame::new(
        Point3::new(1_048_576.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let volumes = [Frame::WORLD, far].map(|frame| {
        let (body, _) = raised([&outer, &[]], &frame, 0.5, 5.0);
        assert_eq!(drafted(&body), 2);
        // the check holds the trimmed edges to the plane
        sound(&body);
        volume(&body)
    });
    close(volumes[1], volumes[0], "far out");
}

/// A wall between a line that starts 67 km away and one that runs back as far: the far start
/// rounds the line's plane by 1e-9 mm at the corner, which the crossing's proof counts. The wall
/// keeps its lean there as it does beside the same line 32 mm long, turned in space or not.
#[test]
fn a_line_from_far_away_cuts_as_a_short_one_does() {
    let far = p(67_108_864.0, 8_073_196.339_2);
    let bulge = Segment::cubic(p(0.0, 0.0), p(-4.0, -2.0), p(-4.0, -6.0), p(0.0, -8.0));
    for scale in [1.0, 1.0 / 2_097_152.0] {
        let start = p(far.x * scale, far.y * scale);
        let back = p(start.x, -8.0);
        let outer = [
            Segment::line(start, p(0.0, 0.0)),
            bulge,
            Segment::line(p(0.0, -8.0), back),
            Segment::line(back, start),
        ];
        for frame in [Frame::WORLD, tilted()] {
            let (body, _) = raised([&outer, &[]], &frame, HEIGHT, 5.0);
            assert_eq!(drafted(&body), 1, "{scale}");
            let (lean, off) = worst(&body, &frame, &bulge, 5.0);
            assert!(lean < LEAN && off < OFF, "{scale}: {lean} {off}");
            if scale < 1.0 {
                sound(&body);
            }
        }
    }
}
