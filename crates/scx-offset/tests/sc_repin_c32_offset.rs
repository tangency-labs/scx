// Written for solidcorex. Apache-2.0.
//! The pin's offset and thicken changes between d917cbe37f and 0b976da3bc (row PF8955), each on
//! plain bodies against a closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::Motion;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, asin, atan2, cos, hypot, powi, sin, tan};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{
    Join, OffsetError, PastEnd, Thicken, draft_faces, offset_faces, offset_faces_with, thicken,
};
use scx_planar::{Region, Segment};
use scx_surface::blend::{LawRound, Measure, Section};
use scx_surface::{Plane, Surface};

type P = [f64; 3];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn p3([x, y, z]: P) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: P, z: P, x: P) -> Frame {
    Frame::new(
        p3(o),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The upright plane y = 0, its second axis up.
fn upright() -> Frame {
    frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])
}

fn at(o: P) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn block(o: P, s: P) -> Brep {
    with_cx(|cx| scx_make::block(&at(o), s.map(mm), cx))
        .unwrap()
        .body
}

fn cylinder(o: P, r: f64, h: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(&at(o), mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn ball(o: P, r: f64) -> Brep {
    with_cx(|cx| scx_make::sphere(&at(o), mm(r), cx))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}

fn with(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Union)
}

fn pt(p: [f64; 2]) -> Point2 {
    Point2::new(p[0], p[1])
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| Segment::line(pt(pts[i]), pt(pts[(i + 1) % pts.len()])))
        .collect()
}

fn region(segs: Vec<Segment>) -> Region {
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

fn extruded(segs: Vec<Segment>, f: &Frame, z0: f64, z1: f64) -> Brep {
    with_cx(|cx| scx_make::extrude(&region(segs), f, scx_make::Span::new(mm(z0), mm(z1)), cx))
        .unwrap()
        .body
}

/// `segs` (radius, height) turned about the z axis by `turn` radians, or whole.
fn turned(segs: Vec<Segment>, turn: Option<f64>) -> Brep {
    let turn = turn.map_or(scx_make::Turn::Full, |to| scx_make::Turn::Partial {
        from: 0.0,
        to,
    });
    with_cx(|cx| scx_make::revolve(&region(segs), &upright(), turn, cx))
        .unwrap()
        .body
}

/// The centre of the circle through three points.
fn centre([p, q, e]: [[f64; 2]; 3]) -> [f64; 2] {
    let sq = |[x, y]: [f64; 2]| x * x + y * y;
    let twice = 2.0 * (p[0] * (q[1] - e[1]) + q[0] * (e[1] - p[1]) + e[0] * (p[1] - q[1]));
    [
        (sq(p) * (q[1] - e[1]) + sq(q) * (e[1] - p[1]) + sq(e) * (p[1] - q[1])) / twice,
        (sq(p) * (e[0] - q[0]) + sq(q) * (p[0] - e[0]) + sq(e) * (q[0] - p[0])) / twice,
    ]
}

/// The arc from `a` through `m` to `b`.
fn arc(a: [f64; 2], m: [f64; 2], b: [f64; 2]) -> Segment {
    let left = (m[0] - a[0]) * (b[1] - a[1]) - (m[1] - a[1]) * (b[0] - a[0]) > 0.0;
    let sense = if left {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Segment::arc(pt(centre([a, m, b])), pt(a), pt(b), sense)
}

/// How far `p` is from the surface `s`, for the closed forms picked here.
fn off(s: &Surface, p: Point3) -> f64 {
    let along = |f: &Frame| {
        let d = p - f.origin();
        let h = d.dot(f.z().as_vec());
        (h, (d.dot(d) - h * h).max(0.0).sqrt())
    };
    match s {
        Surface::Plane(s) => along(s.frame()).0.abs(),
        Surface::Cylinder(s) => (along(s.frame()).1 - s.radius().mm()).abs(),
        Surface::Sphere(s) => ((p - s.frame().origin()).length() - s.radius().mm()).abs(),
        _ => f64::INFINITY,
    }
}

/// The face through `p`: of the faces on a surface through it and with a box round it, the one
/// with the smallest box.
fn face(b: &Brep, p: P) -> FaceId {
    let p = p3(p);
    b.faces()
        .filter(|f| off(f.surface(), p) < 1e-6)
        .filter_map(|f| {
            let bx = f.bounding_box()?;
            let (lo, hi) = (bx.min(), bx.max());
            let inside = [(lo.x, p.x, hi.x), (lo.y, p.y, hi.y), (lo.z, p.z, hi.z)]
                .iter()
                .all(|(a, x, b)| a - 1e-6 <= *x && *x <= b + 1e-6);
            inside.then(|| (f.id(), (hi - lo).length()))
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .expect("a face there")
        .0
}

fn edge(b: &Brep, p: P) -> EdgeId {
    let away = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=400)
            .map(|i| {
                let t = interval.min() + f64::from(i) / 400.0 * interval.length();
                (curve.point(t) - p3(p)).length()
            })
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| away(a).total_cmp(&away(b)))
        .unwrap()
        .id()
}

fn blended(b: &Brep, asks: &[BlendAsk]) -> Brep {
    with_cx(|cx| blend_with(b, asks, &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

fn rounded(b: &Brep, at: &[P], r: f64) -> Brep {
    let edges = at.iter().map(|&p| edge(b, p)).collect();
    blended(
        b,
        &[BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }],
    )
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

type Made = Result<Brep, String>;

fn moved_by(b: &Brep, faces: &[FaceId], d: f64, join: Join) -> Made {
    let asks: Vec<_> = faces.iter().map(|&f| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, join, cx))
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}").chars().take(300).collect())
}

fn moved(b: &Brep, faces: &[FaceId], d: f64) -> Made {
    moved_by(b, faces, d, Join::Extend)
}

/// The faces shifted by `v`.
fn shifted(b: &Brep, faces: &[FaceId], v: P) -> Made {
    let by = Motion::Translate(Vec3::new(v[0], v[1], v[2]));
    with_cx(|cx| scx_offset::direct::move_faces(b, faces, by, cx))
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}").chars().take(300).collect())
}

/// Gathers what is wrong in a table's cases, all of them named at once.
#[derive(Default)]
struct Table {
    cases: usize,
    wrong: Vec<String>,
}

impl Table {
    /// `made` is a clean solid of volume `want`, within `tol` of it, with `faces` faces.
    fn near(&mut self, what: &str, made: &Made, want: f64, tol: f64, faces: Option<usize>) {
        self.cases += 1;
        let b = match made {
            Ok(b) => b,
            Err(e) => return self.wrong.push(format!("{what}: refused {e}")),
        };
        let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import))
            .unwrap()
            .class;
        let (v, n) = (vol(b), b.faces().count());
        let right = (v - want).abs() < tol * want.abs();
        if class != Class::Solid || !right || faces.is_some_and(|f| f != n) {
            let tag = if right { "" } else { "WRONG " };
            self.wrong.push(format!(
                "{what}: {tag}{class:?}, volume {v} for {want}, {n} faces for {faces:?}"
            ));
        }
    }

    fn case(&mut self, what: &str, made: &Made, want: f64, faces: Option<usize>) {
        self.near(what, made, want, 1e-8, faces);
    }

    /// As [`Table::case`], for a body the pin builds and scx refuses today (open in row PF8955): a
    /// refusal passes, a wrong body does not.
    fn open(&mut self, what: &str, made: &Made, want: f64, faces: Option<usize>) {
        if made.is_ok() {
            self.case(what, made, want, faces);
        }
    }

    fn done(self) {
        assert!(
            self.wrong.is_empty(),
            "{} of {}\n{}",
            self.wrong.len(),
            self.cases,
            self.wrong.join("\n")
        );
    }
}

// ---- #39690: a crease at an inside corner ------------------------------------------------

/// The corner's x and that of every crease; the part's far end and its back.
const S: f64 = 20.0;
const END: f64 = 40.0;
const BACK: f64 = 30.0;

/// The height over `base` at `x` of a face with the slope `left` before the crease and `right`
/// after it.
fn height(base: f64, [left, right]: [f64; 2], x: f64) -> f64 {
    base + (x - S) * if x < S { left } else { right }
}

/// Walls y = 0 (x < 20) and y = `slope` (x - 20) in front, y = 30 behind, between a lower face
/// through z = 0 and an upper one through z = 40 at x = 20 with the slopes `lower` and `upper`.
fn creased(slope: f64, lower: [f64; 2], upper: [f64; 2]) -> Brep {
    let far = slope * (END - S);
    let plan = [[0.0, 0.0], [S, 0.0], [END, far], [END, BACK], [0.0, BACK]];
    let mut side = Vec::new();
    for x in [-5.0, S, END + 5.0] {
        if x != S || lower[0] != lower[1] {
            side.push([x, height(0.0, lower, x)]);
        }
    }
    for x in [END + 5.0, S, -5.0] {
        if x != S || upper[0] != upper[1] {
            side.push([x, height(40.0, upper, x)]);
        }
    }
    op(
        &extruded(polygon(&plan), &at([0.0; 3]), -60.0, 100.0),
        &extruded(polygon(&side), &upright(), -100.0, 100.0),
        BooleanOp::Intersect,
    )
}

/// Simpson's rule, exact on each piece where `f` is a cubic.
fn simpson(f: impl Fn(f64) -> f64, cuts: &[f64]) -> f64 {
    cuts.windows(2)
        .map(|w| (w[1] - w[0]) / 6.0 * (f(w[0]) + 4.0 * f((w[0] + w[1]) / 2.0) + f(w[1])))
        .sum()
}

/// The volume of [`creased`] with its two front walls moved out by `out`.
fn creased_volume(slope: f64, lower: [f64; 2], upper: [f64; 2], out: [f64; 2]) -> f64 {
    let second = out[1] * hypot(1.0, slope);
    let front = |x: f64| {
        let (a, b) = (-out[0], slope * (x - S) - second);
        if slope < 0.0 { a.min(b) } else { a.max(b) }
    };
    let corner = S + (second - out[0]) / slope;
    let section = |x: f64| (BACK - front(x)) * (height(40.0, upper, x) - height(0.0, lower, x));
    simpson(section, &[0.0, S.min(corner), S.max(corner), END])
}

/// What `wall` of [`creased`], moved out by `d`, leaves or puts on where it goes past the crease, over the volume with the
/// creases kept. It stops on the planes of the end faces it was between, so past the crease it is as high as those run on.
/// Out, it puts on that height in place of the one there. In, it takes what the two heights share.
fn past_the_crease(slope: f64, lower: [f64; 2], upper: [f64; 2], (wall, d): (usize, f64)) -> f64 {
    let second = d * hypot(1.0, slope);
    let corner = S + if wall == 0 { -d } else { second } / slope;
    if (corner - S) * (if wall == 0 { 1.0 } else { -1.0 }) <= 0.0 {
        return 0.0;
    }
    let deep = |x: f64| {
        let line = slope * (x - S);
        (if wall == 0 { d + line } else { second - line }).abs()
    };
    let high = |k: usize, x: f64| {
        let run_on = |[a, b]: [f64; 2]| if k == 0 { [a, a] } else { [b, b] };
        [
            height(0.0, run_on(lower), x),
            height(40.0, run_on(upper), x),
        ]
    };
    let section = |x: f64| {
        let (own, there) = (high(wall, x), high(1 - wall, x));
        let tall = |h: [f64; 2]| h[1] - h[0];
        let shared = [own[0].max(there[0]), own[1].min(there[1])];
        deep(x)
            * if d > 0.0 {
                tall(own) - tall(there)
            } else {
                tall(there) - tall(shared)
            }
    };
    simpson(section, &[S.min(corner), S.max(corner)])
}

/// Each wall of a corner moved out and in, at an inside and an outside corner, under an upper
/// face that dips or peaks there and over a flat or a creased lower one: the creases stay in a saved feature. A new
/// move stops on the planes of the end faces it was between ([`past_the_crease`]).
#[test]
fn a_crease_at_a_corner_stays_when_a_wall_beside_it_moves() {
    let flat = [0.0, 0.0];
    let ends = [
        (flat, [-0.3, 0.4]),
        (flat, [0.0, 0.5]),
        (flat, [0.3, -0.4]),
        ([0.5, -0.25], flat),
        ([-0.5, 0.25], flat),
        ([1.0, -1.0], [0.6, 0.0]),
        ([0.4, -0.2], [-0.2, 0.7]),
    ];
    let mut table = Table::default();
    for slope in [-0.5, 0.5] {
        for (lower, upper) in ends {
            let b = creased(slope, lower, upper);
            for d in [-1.5, -0.3, 0.3, 1.5] {
                for (wall, out) in [[d, 0.0], [0.0, d]].into_iter().enumerate() {
                    let on = [[10.0, 0.0, 20.0], [30.0, 10.0 * slope, 20.0]][wall];
                    // open (`TopologyChanges`) where the crease and the walls' edge are both inside
                    // edges: inside and outside edges by turns at the corner
                    let by_turns = slope < 0.0 && (upper[1] > upper[0] || lower[1] < lower[0]);
                    let ask = if by_turns { Table::open } else { Table::case };
                    let name = format!("slope {slope}, {lower:?} {upper:?}, wall {wall} by {d}");
                    let kept = creased_volume(slope, lower, upper, out);
                    let faces = Some(b.faces().count());
                    let past = past_the_crease(slope, lower, upper, (wall, d));
                    let made = |choice: PastEnd| {
                        let asks = [(face(&b, on), mm(d))];
                        with_cx(|cx| offset_faces_with(&b, &asks, Join::Extend, choice, cx))
                            .map(|d| d.body)
                            .map_err(|e| format!("{e:?}").chars().take(300).collect())
                    };
                    ask(
                        &mut table,
                        &format!("saved, {name}"),
                        &made(PastEnd::AsBefore),
                        kept,
                        faces,
                    );
                    let faces = faces.filter(|_| past == 0.0);
                    ask(&mut table, &name, &made(PastEnd::Stop), kept + past, faces);
                }
            }
        }
    }
    // the upper face's steep half, carried on to the walls' new corner, lies below the lower face
    let (lower, upper) = (flat, [-2.9, 0.1]);
    let b = creased(-0.5, lower, upper);
    table.open(
        "steep, by 9",
        &moved(&b, &[face(&b, [10.0, 0.0, 20.0])], 9.0),
        creased_volume(-0.5, lower, upper, [9.0, 0.0]),
        None,
    );
    table.done();
}

/// The first wall drafted 3 degrees each way about z = 0 at an inside corner where both end
/// faces change slope. At (x, z) the front is the lower of `t z` and the other wall's
/// `w = -(x - 20) / 2`; its integral over the height at x is a square in x between the crease
/// and where their crossing passes an end face.
#[test]
fn a_crease_at_a_corner_stays_when_a_wall_beside_it_is_drafted() {
    let (slope, lower, upper) = (-0.5, [0.4, -0.2], [-0.2, 0.7]);
    let b = creased(slope, lower, upper);
    let mut table = Table::default();
    for angle in [3.0_f64.to_radians(), -3.0_f64.to_radians()] {
        let wall = face(&b, [10.0, 0.0, 20.0]);
        let neutral = Plane::new(at([0.0; 3]));
        let made = with_cx(|cx| {
            draft_faces(
                &b,
                &[wall],
                &neutral,
                UnitVec3::Z,
                scx_local::DraftAngle::FromPull(angle),
                cx,
            )
        })
        .map(|d| d.body)
        .map_err(|e| format!("{e:?}"));
        // whichever way the draft leans, the volume is one of the two; the sign is the draft's
        let want = |t: f64| {
            let section = |x: f64| {
                let (low, high) = (height(0.0, lower, x), height(40.0, upper, x));
                let w = slope * (x - S);
                let c = (w / t).clamp(low, high);
                let front = if t > 0.0 {
                    t * (c * c - low * low) / 2.0 + w * (high - c)
                } else {
                    w * (c - low) + t * (high * high - c * c) / 2.0
                };
                BACK * (high - low) - front
            };
            let mut cuts = vec![0.0, S, END];
            for (base, slopes) in [(0.0, lower), (40.0, upper)] {
                for (k, half) in slopes.into_iter().zip([0.0..S, S..END]) {
                    let x = S + t * base / (slope - t * k);
                    if half.contains(&x) {
                        cuts.push(x);
                    }
                }
            }
            cuts.sort_by(f64::total_cmp);
            simpson(section, &cuts)
        };
        table.open(
            &format!("drafted {angle}"),
            &made,
            want(tan(angle)),
            Some(b.faces().count()),
        );
    }
    table.done();
}

// ---- #37519: a round beside the moved face -----------------------------------------------

/// A 30 high block whose upright edge is a quarter of a cylinder of radius 5: moved at its end,
/// out, in and back, the round stays that cylinder.
#[test]
fn a_round_beside_the_moved_face_stays_a_cylinder() {
    let corner = cut(
        &block([0.0; 3], [5.0, 5.0, 30.0]),
        &cylinder([5.0, 5.0, 0.0], 5.0, 30.0),
    );
    let b = cut(&block([0.0; 3], [40.0, 20.0, 30.0]), &corner);
    let round = |b: &Brep| {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 5.0).abs() < 1e-9))
            .count()
    };
    let area = 800.0 - 25.0 * (1.0 - PI / 4.0);
    let mut table = Table::default();
    for d in [-5.0, -1.0, -0.1, 0.1, 1.0, 5.0, 40.0] {
        let up = moved(&b, &[face(&b, [20.0, 10.0, 30.0])], d);
        table.case(&format!("{d}"), &up, area * (30.0 + d), Some(7));
        if let Ok(up) = &up {
            assert_eq!(round(up), 1, "{d}");
            let back = moved(up, &[face(up, [20.0, 10.0, 30.0 + d])], -d);
            table.case(&format!("{d} and back"), &back, area * 30.0, Some(7));
            assert!(back.is_ok_and(|b| round(&b) == 1), "{d} and back");
        }
    }
    table.done();
}

// ---- #38255, #38280: an end moved in under a round wall ----------------------------------

/// Half the turn times the integral of x^2 dy along the arc through `arc`'s points from its foot
/// to the height `up`, met on the inside of the arc's top (`inner`) or outside it.
fn under_arc(arc: [[f64; 2]; 3], turn: f64, up: f64, inner: bool) -> f64 {
    let [a, b] = centre(arc);
    let r = hypot(arc[0][0] - a, arc[0][1] - b);
    let along = |[x, y]: [f64; 2]| {
        let (c, s) = ((x - a) / r, (y - b) / r);
        a * a * s + a * r * (atan2(s, c) + s * c) + r * r * (s - s * s * s / 3.0)
    };
    let half = (r * r - (up - b) * (up - b)).sqrt();
    let end = [if inner { a - half } else { a + half }, up];
    turn / 2.0 * r * (along(end) - along(arc[2]))
}

/// The part under the arc `[p, q, e]` (radius, height), solid to the axis.
fn under([p, q, e]: [[f64; 2]; 3], turn: Option<f64>) -> Brep {
    let segs = vec![
        arc(e, q, p),
        Segment::line(pt(p), Point2::new(0.0, p[1])),
        Segment::line(Point2::new(0.0, p[1]), Point2::new(0.0, e[1])),
        Segment::line(Point2::new(0.0, e[1]), pt(e)),
    ];
    turned(segs, turn)
}

/// A wall that is an arc of a little more than half a circle reaches past the flat end it stands
/// on: the end moved in, once or more, leaves the wall past it as a lip.
#[test]
fn an_end_moved_in_below_a_wall_that_reaches_past_it_keeps_the_lip() {
    let deg = PI / 180.0;
    let first = [[17.554, 0.0], [21.333, -3.648], [17.947, -7.296]];
    let twice = [[11.342, 0.0], [14.341, -2.23], [11.384, -4.46]];
    let tiny = [
        [2.445_617_143_3, 0.0],
        [4.886_290_612_5, -0.962_323_065_3],
        [2.861_723_312_1, -2.630_879_300_8],
    ];
    let hair = [
        [3.585_554_043, 0.0],
        [6.991_399_717, -1.645_692_833],
        [6.437_180_471, -4.772_323_881],
    ];
    let cases: [(_, _, &[f64]); 8] = [
        (first, None, &[0.1]),
        (first, None, &[1.106]),
        (first, None, &[0.1, 1.006]),
        (twice, Some(193.98 * deg), &[1.51]),
        (twice, Some(193.98 * deg), &[0.302, 1.208]),
        (tiny, Some(300.0 * deg), &[0.001_339_348_2, 0.001_291_531_1]),
        (
            hair,
            Some(300.0 * deg),
            &[0.002_182_150, 0.002_708_281, 0.006_381_765],
        ),
        (hair, None, &[0.002_182_150, 0.5]),
    ];
    let mut table = Table::default();
    for (part, turn, steps) in cases {
        for shift in [false, true] {
            let mut b = under(part, turn);
            let mut z = 0.0;
            for d in steps {
                let end = b
                    .faces()
                    .find(|f| off(f.surface(), p3([0.0, 0.0, -z])) < 1e-7 && matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 0.9))
                    .unwrap()
                    .id();
                let made = if shift {
                    shifted(&b, &[end], [0.0, 0.0, -d])
                } else {
                    moved(&b, &[end], -d)
                };
                z += d;
                let want = under_arc(part, turn.unwrap_or(2.0 * PI), -z, true);
                table.case(
                    &format!("{:?} {turn:?} {steps:?} at {z}, shift {shift}", part[0]),
                    &made,
                    want,
                    None,
                );
                let Ok(made) = made else { break };
                b = made;
            }
        }
    }
    table.done();
}

/// The end of a part turn under a waisted or a bulging wall moved in again and again.
#[test]
fn the_end_of_a_part_turn_moves_in_again() {
    let parts: [([f64; 4], f64, &[f64]); 3] = [
        (
            [5.840_798_454, 5.030_323_744, 5.207_719_546, 9.703_130_528],
            150.232,
            &[0.361_369, 0.203_067],
        ),
        (
            [10.093_459_6, 9.944_111_271, 8.752_384_146, 12.876_024_164],
            135.655,
            &[0.437_996, 0.022_075],
        ),
        ([8.0, 6.5, 8.0, 10.0], 90.0, &[0.3, 0.2, 0.4]),
    ];
    let mut table = Table::default();
    for ([r0, rm, r1, h], turn, steps) in parts {
        let turn = turn * PI / 180.0;
        let wall = [[r0, 0.0], [rm, -h / 2.0], [r1, -h]];
        let mut b = under(wall, Some(turn));
        let mut z = 0.0;
        for d in steps {
            let on = [3.0 * cos(turn / 2.0), 3.0 * sin(turn / 2.0), -z];
            let made = moved(&b, &[face(&b, on)], -d);
            z += d;
            // a waisted wall is on the inside of its circle
            let [a, _] = centre(wall);
            let want = if rm < a {
                let [a, c] = centre(wall);
                let r = hypot(r0 - a, c);
                let x = |y: f64| a - (r * r - (y - c) * (y - c)).sqrt();
                let n = 4000;
                let cuts: Vec<f64> = (0..=n)
                    .map(|i| -h + (h - z) * f64::from(i) / f64::from(n))
                    .collect();
                turn / 2.0 * simpson(|y| x(y) * x(y), &cuts)
            } else {
                under_arc(wall, turn, -z, false)
            };
            table.near(&format!("{r0} at {z}"), &made, want, 1e-8, Some(5));
            let Ok(made) = made else { break };
            b = made;
        }
    }
    table.done();
}

// ---- #37791, #38507: a face moved over a separate piece ----------------------------------

/// The six sides of the cube from `at` to `at + size`.
fn sides(at: f64, size: f64) -> Vec<P> {
    (0..6)
        .map(|i| {
            let mut p = [at + size / 2.0; 3];
            p[i / 2] = if i % 2 == 0 { at } else { at + size };
            p
        })
        .collect()
}

/// A face moved over a whole separate piece, or a hollow, leaves one block; a move that stops
/// short of it changes neither; and one that lands exactly on a face of it is the same.
#[test]
fn a_face_moved_over_a_whole_piece_or_hollow_leaves_one_block() {
    let cube = |at: f64, size: f64| block([at; 3], [size; 3]);
    let beside = with(&cube(0.0, 20.0), &block([25.0, 5.0, 5.0], [5.0; 3]));
    let nested = with(&cut(&cube(0.0, 40.0), &cube(10.0, 20.0)), &cube(15.0, 10.0));
    let long = cut(
        &block([0.0; 3], [40.0, 20.0, 20.0]),
        &block([25.0, 5.0, 5.0], [5.0; 3]),
    );
    let (side, end) = (vec![[20.0, 10.0, 10.0]], vec![[40.0, 10.0, 10.0]]);
    let inner = sides(15.0, 10.0);
    let mut table = Table::default();
    let mut ask = |what: &str, b: &Brep, on: &[P], d: f64, want: f64, faces| {
        let picked: Vec<_> = on.iter().map(|&p| face(b, p)).collect();
        table.case(what, &moved(b, &picked, d), want, faces);
    };
    ask("short of the piece", &beside, &side, 3.0, 9325.0, Some(12));
    ask("over the piece", &beside, &side, 15.0, 14_000.0, Some(6));
    ask(
        "inside the hollow",
        &nested,
        &inner,
        3.0,
        60_096.0,
        Some(18),
    );
    ask("past the hollow", &nested, &inner, 8.0, 64_000.0, Some(6));
    ask("past the outer", &nested, &inner, 20.0, 125_000.0, Some(6));
    ask("short of the hollow", &long, &end, -5.0, 13_875.0, Some(12));
    ask("back over the hollow", &long, &end, -20.0, 8000.0, Some(6));

    let slab = |x: f64, size: P| block([x, 5.0, 5.0], size);
    let long = |x: f64| block([0.0; 3], [x, 20.0, 20.0]);
    let small = [2.0, 5.0, 5.0];
    let two = with(&with(&long(20.0), &slab(22.0, small)), &slab(25.0, small));
    let hollowed = cut(&long(30.0), &slab(22.0, [4.0, 5.0, 5.0]));
    let narrow = cut(
        &block([0.0; 3], [35.0, 15.0, 15.0]),
        &block([15.0, 5.0, 5.0], [5.0; 3]),
    );
    let flush = with(&long(20.0), &block([22.0, 15.0, 5.0], [4.0, 5.0, 5.0]));
    for (what, b, x, by, want) in [
        ("near face of the second", &two, 20.0, 5.0, 10_050.0),
        ("far face of the second", &two, 20.0, 7.0, 10_800.0),
        ("inside the second", &two, 20.0, 6.0, 10_425.0),
        (
            "far face of one",
            &with(&long(20.0), &slab(22.0, small)),
            20.0,
            4.0,
            9600.0,
        ),
        ("far wall of a hollow", &hollowed, 30.0, -8.0, 8800.0),
        (
            "far face past a hollow",
            &with(&hollowed, &slab(32.0, small)),
            30.0,
            4.0,
            13_500.0,
        ),
        ("a flush piece whole", &flush, 20.0, 8.0, 11_200.0),
        ("a flush piece part way", &flush, 20.0, 4.0, 9650.0),
        ("far wall of a small hollow", &narrow, 35.0, -20.0, 3375.0),
    ] {
        ask(what, b, &[[x, 10.0, 10.0]], by, want, None);
    }
    table.done();
    let b = cut(&cube(0.0, 20.0), &cube(5.0, 10.0));
    let picked: Vec<_> = sides(5.0, 10.0).iter().map(|&p| face(&b, p)).collect();
    let gone = moved(&b, &picked, -10.0);
    assert!(gone.is_err(), "{}", vol(&gone.unwrap()));
}

/// The closed hollow of a ball stays when no face moved reaches it, whether the ball or a block
/// beside or round it is moved.
#[test]
fn a_balls_hollow_stays_unless_a_face_moves_over_it() {
    let shell = |c: P| cut(&ball(c, 3.0), &ball(c, 1.0));
    let cube = |at: f64, size: f64| block([at; 3], [size; 3]);
    let sphere = |r3: f64| 4.0 / 3.0 * PI * r3;
    let beside = with(&cube(0.0, 24.0), &shell([40.0, 12.0, 12.0]));
    let nested = with(&cut(&cube(0.0, 24.0), &cube(4.0, 16.0)), &shell([12.0; 3]));
    let grown = 24.0 * 24.0 * 26.0;
    let side = [24.0, 11.0, 13.0];
    let outer = |b: &Brep, c: P, r: f64| {
        b.faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(s) if (s.radius().mm() - r).abs() < 1e-9 && (s.frame().origin() - p3(c)).length() < 1e-9))
            .unwrap()
            .id()
    };
    let o = [0.0; 3];
    let mut table = Table::default();
    let mut ask = |what: &str, b: &Brep, f: FaceId, d: f64, want: f64, faces: usize| {
        table.case(what, &moved(b, &[f], d), want, Some(faces));
    };
    let alone = shell(o);
    ask("alone", &alone, outer(&alone, o, 3.0), 1.0, sphere(63.0), 2);
    let b = cut(&ball(o, 3.0), &ball([0.6, 0.0, 0.0], 1.0));
    ask(
        "off its centre",
        &b,
        outer(&b, o, 3.0),
        1.0,
        sphere(63.0),
        2,
    );
    let b = cut(&ball(o, 3.0), &cube(-1.0, 2.0));
    ask(
        "a cube in it",
        &b,
        outer(&b, o, 3.0),
        1.0,
        sphere(64.0) - 8.0,
        7,
    );
    let (near, far) = (face(&beside, side), face(&beside, [0.0, 11.0, 13.0]));
    ask("the block", &beside, near, 2.0, grown + sphere(26.0), 8);
    ask("the far side", &beside, far, 2.0, grown + sphere(26.0), 8);
    let f = outer(&beside, [40.0, 12.0, 12.0], 3.0);
    ask(
        "the ball beside",
        &beside,
        f,
        1.0,
        13_824.0 + sphere(63.0),
        8,
    );
    let f = face(&nested, side);
    ask(
        "round the ball",
        &nested,
        f,
        2.0,
        grown - 4096.0 + sphere(26.0),
        14,
    );
    let b = with(&alone, &block([4.0, -0.5, -0.5], [1.0; 3]));
    ask("over the ball", &beside, near, 30.0, 24.0 * 24.0 * 54.0, 6);
    let over = moved(&b, &[outer(&b, o, 3.0)], 4.0);
    table.open("the ball over a cube", &over, sphere(342.0), Some(2));
    table.done();
}

// ---- #38836, #38892: rounds beside the moved face ----------------------------------------

/// A block 30 x 20 x 10 with a slot 4 x 5 x 5 in its front's top edge, its top moved: only the
/// stretch of that edge that was round is round after. A round takes (1 - pi/4) r^2 per length;
/// two that meet in a mitre overlap by (5/3 - pi/2) r^3, and lack it at an inside corner.
#[test]
fn only_the_stretch_that_was_round_is_rounded_again_when_the_top_moves() {
    let slotted = cut(
        &block([0.0; 3], [30.0, 20.0, 10.0]),
        &block([12.0, -1.0, 5.0], [4.0, 6.0, 6.0]),
    );
    let (edge, mitre) = (1.0 - PI / 4.0, 5.0 / 3.0 - PI / 2.0);
    let left = [[6.0, 0.0, 10.0], [0.0, 10.0, 10.0]];
    let but_one = [
        [6.0, 0.0, 10.0],
        [0.0, 10.0, 10.0],
        [15.0, 20.0, 10.0],
        [30.0, 10.0, 10.0],
        [12.0, 2.5, 10.0],
        [14.0, 5.0, 10.0],
        [16.0, 2.5, 10.0],
    ];
    let one = rounded(&slotted, &left, 1.0);
    let two = rounded(&one, &[[23.0, 0.0, 10.0]], 1.5);
    let most = rounded(&slotted, &but_one, 0.5);
    let mut table = Table::default();
    for d in [2.0, -1.0] {
        let sharp = 600.0 * (10.0 + d) - 20.0 * (5.0 + d);
        let both = sharp - edge * 32.0 + mitre;
        let off = edge * 0.25 * 96.0 - 2.0 * mitre * 0.125;
        for (what, b, want, faces) in [
            ("one stretch", &one, both, 12),
            ("two radii", &two, both - edge * 2.25 * 14.0, 13),
            ("all but one", &most, sharp - off, 17),
        ] {
            let top = face(b, [20.0, 15.0, 10.0]);
            // open: seven rounds in one run past the slot (`Chain`)
            let ask = if faces == 17 {
                Table::open
            } else {
                Table::case
            };
            ask(
                &mut table,
                &format!("{what} by {d}"),
                &moved(b, &[top], d),
                want,
                Some(faces),
            );
        }
    }
    table.done();
}

/// A square boss on a block's side, the edge between the boss's top and that side rounded: the
/// block's top moved in part way down the round leaves the boss and the round whole.
#[test]
fn a_square_boss_keeps_its_round_where_the_moved_top_crosses_it() {
    let b = with(
        &block([0.0; 3], [40.0, 40.0, 20.0]),
        &block([40.0, 15.0, 8.0], [10.0, 10.0, 8.0]),
    );
    let b = rounded(&b, &[[40.0, 20.0, 16.0]], 2.0);
    let want = 32_800.0 + 40.0 * (1.0 - PI / 4.0) - 4800.0;
    let mut table = Table::default();
    let top = face(&b, [5.0, 5.0, 20.0]);
    table.case("by -3", &moved(&b, &[top], -3.0), want, None);
    table.done();
}

/// A ball cut flat with a leg on its side, the leg's foot rounded or sharp, the flat moved: the
/// ball's slice comes or goes, and where the flat's edge would cross the round's rail no wrong
/// body is made: the round is cut there, or the move refused.
#[test]
fn a_flat_moved_past_the_round_of_a_leg_beside_it_is_right_or_refused() {
    let (r, flat) = (38.22, 3.602);
    let slice = |d: f64| {
        let under = |z: f64| PI * (r * r * z - z * z * z / 3.0);
        under(flat + d) - under(flat)
    };
    let cup = cut(
        &ball([0.0; 3], r),
        &block([-76.44, -76.44, flat], [152.88; 3]),
    );
    let axis = frame(
        [0.0, 33.661_178_523_596_234, -6.480_624_863_934_073],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    );
    let leg = with_cx(|cx| scx_make::cylinder(&axis, mm(3.324), mm(40.483), cx))
        .unwrap()
        .body;
    let sharp = with(&cup, &leg);
    let round = rounded(
        &sharp,
        &[[0.0, 38.089_422_671_765_36, -3.156_624_863_934_073_5]],
        4.585,
    );
    let mut table = Table::default();
    for (b, d) in [
        (&round, 1.0),
        (&round, -2.0),
        (&sharp, -6.138),
        (&sharp, -8.0),
        (&sharp, -13.0),
    ] {
        let made = moved(b, &[face(b, [0.0, -7.644, flat])], d);
        table.case(&format!("by {d}"), &made, vol(b) + slice(d), None);
    }
    for d in [-3.6, -5.0, -6.138] {
        // a cut round is smaller than one left whole: the slice also takes some of it
        if let Ok(made) = moved(&round, &[face(&round, [0.0, -7.644, flat])], d) {
            let (got, whole) = (vol(&made), vol(&round) + slice(d));
            table
                .wrong
                .push(format!("round by {d}: built {got}, whole {whole}"));
        }
    }
    table.done();
}

// ---- #37601, #39565: a corner sheet whose seam is slanted --------------------------------

/// A floor and a wall at a right angle whose seam is not square to their side edges, `t` thick to
/// either side. Each face's part is the face slid along its normal up to the plane the two meet
/// in, so the solid holds the whole sheet: `t (floor + wall)`, less (into the corner) or more
/// (round it) a strip beside the seam, `z` wide at the height `z` over either face: `long t^2 / 2`
/// of the wall, and of the floor `long t^2 / 2 +- c t^3 / 6`, `c` being how much longer the strip
/// gets per unit of its width.
///
/// Solidcore cuts the wall's foot off with the floor's end into the corner, so its solid lacks a
/// corner of the sheet itself: 27668.525 for the first of these, 1.8 less.
/// (bug:pin-skewed-corner-thickened-without-the-walls-foot)
#[test]
fn a_skewed_corner_sheet_thickens_to_either_side() {
    let mut table = Table::default();
    for [w, d0, d1, k] in [
        [100.0, 40.0, 50.0, 0.0],
        [100.0, 50.0, 40.0, 0.0],
        [60.0, 20.0, 80.0, 0.0],
        [60.0, 80.0, 20.0, 0.0],
        [60.0, 40.0, 40.1, 0.0],
        [60.0, 40.0, 40.0, 0.0],
        [60.0, 40.0, 40.0, 15.0],
        [60.0, 40.0, 40.0, -15.0],
        [60.0, 30.0, 50.0, 20.0],
        [60.0, 30.0, 50.0, -10.0],
    ] {
        let far = w + k;
        let plan = [[0.0, 0.0], [w, 0.0], [far, d1], [0.0, d0]];
        let prism = extruded(polygon(&plan), &at([0.0; 3]), 0.0, 50.0);
        let keep = [
            face(&prism, [w / 2.0, 5.0, 0.0]),
            face(&prism, [far / 2.0, (d0 + d1) / 2.0, 25.0]),
        ];
        let drop: Vec<_> = prism
            .faces()
            .map(scx_brep::Face::id)
            .filter(|f| !keep.contains(f))
            .collect();
        let sheet = with_cx(|cx| scx_local::remove_faces(&prism, &drop, cx))
            .unwrap()
            .done
            .body;
        let long = hypot(far, d1 - d0);
        let floor = (w * d1 + far * d1 - far * (d1 - d0)) / 2.0;
        // down the right side and the left one from the seam: along it, and away from it
        let lean = |x: f64, y: f64| (x * far + y * (d1 - d0)) / (x * (d1 - d0) - y * far);
        let c = lean(-k, -d1) - lean(0.0, -d0);
        for (t, z) in [(3.0, 10.0), (0.5, 10.0), (3.0, -10.0), (0.5, -10.0)] {
            let how = Thicken::Toward {
                point: Point3::new(w / 2.0, 5.0, z),
                thickness: mm(t),
            };
            let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
                .map(|d| d.body)
                .map_err(|e| format!("{e:?}"));
            let strip = t * t * long + if z > 0.0 { c } else { -c } * t * t * t / 6.0;
            let want = t * (floor + 50.0 * long) + if z > 0.0 { -strip } else { strip };
            let what = format!("{w} {d0} {d1} {k}, {t} toward {z}");
            table.case(&what, &made, want, None);
        }
    }
    table.done();
}

// ---- #37484: a solid that comes to a point at both ends ----------------------------------

/// The segment of a circle of radius 10 above a chord of 10 turned about the chord, grown by `d`
/// with rounded corners: the arc's offset, and a cap of a ball of radius `d` at each point.
#[test]
fn a_pointed_solid_of_revolution_grows_with_rounded_points() {
    let h = 5.0 * 3.0_f64.sqrt();
    let lemon = turned(
        vec![
            Segment::arc(
                Point2::new(-h, 0.0),
                Point2::new(0.0, -5.0),
                Point2::new(0.0, 5.0),
                Sense::Forward,
            ),
            Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, -5.0)),
        ],
        None,
    );
    let all: Vec<_> = lemon.faces().map(scx_brep::Face::id).collect();
    let mut table = Table::default();
    for d in [0.1, 1.0, 3.0] {
        let r = 10.0 + d;
        let want = PI
            * (11.0 * r * r * r / 12.0 + 75.0 * r
                - 2.0 * h * r * r * (PI / 6.0 + 3.0_f64.sqrt() / 4.0))
            + 5.0 * PI * d * d * d / 12.0;
        table.open(
            &format!("by {d}"),
            &moved_by(&lemon, &all, d, Join::Round),
            want,
            None,
        );
    }
    table.done();
}

// ---- #38370: a bore's wall past the holes on its rim -------------------------------------

/// A bore of radius 8 through a 40 x 40 x 7 plate, and a boss of radius 8 and height 7 on one,
/// with holes of radius 1.75 centred on the rim, the wall left in arcs. All arcs moved together
/// by less than 1.75 still cross the holes; further, they pass them, and a hole stands whole or
/// is gone. The volume follows from the area two circles share.
#[test]
fn a_wall_cut_by_holes_on_its_rim_moves_past_them() {
    let (big, small) = (8.0_f64, 1.75_f64);
    let shared = |r: f64| {
        if r >= big + small {
            return PI * small * small;
        }
        if r <= big - small {
            return 0.0;
        }
        let a = acos((big * big + r * r - small * small) / (2.0 * big * r));
        let c = acos((big * big + small * small - r * r) / (2.0 * big * small));
        r * r * (a - 0.5 * sin(2.0 * a)) + small * small * (c - 0.5 * sin(2.0 * c))
    };
    let beside = 2.0 * asin(0.5 * small / big) + 0.02;
    let mut table = Table::default();
    for boss in [false, true] {
        for (holes, first) in [(1_u32, 0.3), (2, 0.0), (4, 0.3), (4, 0.0)] {
            let n = f64::from(holes);
            let step = 2.0 * PI / n;
            let low = if boss { 0.0 } else { -1.0 };
            let mut part = if boss {
                with(
                    &block([-20.0, -20.0, -5.0], [40.0, 40.0, 5.0]),
                    &cylinder([0.0; 3], big, 7.0),
                )
            } else {
                cut(
                    &block([-20.0, -20.0, 0.0], [40.0, 40.0, 7.0]),
                    &cylinder([0.0, 0.0, -1.0], big, 9.0),
                )
            };
            for i in 0..holes {
                let t = first + f64::from(i) * step;
                part = cut(
                    &part,
                    &cylinder([big * cos(t), big * sin(t), low], small, 9.0),
                );
            }
            let mut wall: Vec<FaceId> = (0..holes)
                .flat_map(|i| {
                    let hole = first + f64::from(i) * step;
                    [hole + beside, hole + step - beside]
                })
                .map(|t| face(&part, [big * cos(t), big * sin(t), 3.5]))
                .collect();
            wall.sort_unstable();
            wall.dedup();
            for d in [0.5, 1.76, 2.5, 5.0, -0.5, -1.76, -2.5] {
                let r = if boss { big + d } else { big - d };
                let want = if boss {
                    8000.0 + 7.0 * (PI * r * r - n * shared(r))
                } else {
                    7.0 * (1600.0 - PI * r * r - n * (PI * small * small - shared(r)))
                };
                table.case(
                    &format!("boss {boss}, {holes} holes from {first}, by {d}"),
                    &moved(&part, &wall, d),
                    want,
                    None,
                );
            }
        }
    }
    table.done();
}

/// A bore of radius 8 through a 60 x 60 x 7 plate with one hole on its rim, or two of unlike radii:
/// moved past the small one and still across the large one, and into a hole that holds its axis.
#[test]
fn a_wall_moves_past_one_hole_and_not_another() {
    let shared = |r: f64, q: f64, c: f64| {
        if r >= c + q {
            return PI * q * q;
        }
        if r <= (c - q).abs() {
            return PI * r.min(q) * r.min(q) * if c >= q { 0.0 } else { 1.0 };
        }
        let a = acos((c * c + r * r - q * q) / (2.0 * c * r));
        let b = acos((c * c + q * q - r * r) / (2.0 * c * q));
        r * r * (a - 0.5 * sin(2.0 * a)) + q * q * (b - 0.5 * sin(2.0 * b))
    };
    let wide = 8.0 * 3.0_f64.sqrt();
    let mut table = Table::default();
    for holes in [&[(8.0, 1.0), (-8.0, 3.0)][..], &[(8.0, wide)][..]] {
        let mut b = cut(
            &block([-30.0, -30.0, 0.0], [60.0, 60.0, 7.0]),
            &cylinder([0.0, 0.0, -1.0], 8.0, 9.0),
        );
        for &(x, q) in holes {
            b = cut(&b, &cylinder([x, 0.0, -1.0], q, 9.0));
        }
        let wall: Vec<_> = b
            .faces()
            .filter(|f| off(f.surface(), Point3::new(0.0, 8.0, 3.0)) < 1e-9)
            .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 8.0).abs() < 1e-9))
            .map(scx_brep::Face::id)
            .collect();
        for d in [0.5, 2.0, 2.5, -0.5, -2.0, -2.5] {
            let r = 8.0 - d;
            let gone = holes.iter().fold(PI * r * r, |a, &(x, q): &(f64, f64)| {
                a + PI * q * q - shared(r, q, x.abs())
            });
            let made = moved(&b, &wall, d);
            table.case(
                &format!("{holes:?} by {d}"),
                &made,
                7.0 * (3600.0 - gone),
                None,
            );
        }
        // one arc left out: the wall does not move past the holes
        if let [_, rest @ ..] = wall.as_slice()
            && !rest.is_empty()
        {
            assert!(moved(&b, rest, 2.5).is_err());
        }
    }
    table.done();
}

/// The faces of `b` on the cylinder of radius `r` about the z axis.
fn arcs_of(b: &Brep, r: f64) -> Vec<FaceId> {
    arcs_at(b, 0.0, r)
}

/// The faces of `b` on the cylinder of radius `r` about the upright line at (`x`, 0).
fn arcs_at(b: &Brep, x: f64, r: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| off(f.surface(), Point3::new(x, r, 3.0)) < 1e-9)
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect()
}

/// Review 1291R: a bore of radius 8 with four holes on its rim, each cutting 0.4 rad of it, the
/// first two 0.2 apart so that they overlap by as much as the short arc between the last two is
/// long. The three arcs move together both ways past the holes. Without the short one, in either
/// order, or with one arc asked for twice, nothing is built.
#[test]
fn a_wall_with_overlapping_holes_moves_only_when_every_arc_is_asked() {
    let q = 16.0 * sin(0.1);
    let mut part = cut(
        &block([-20.0, -20.0, 0.0], [40.0, 40.0, 7.0]),
        &cylinder([0.0, 0.0, -1.0], 8.0, 9.0),
    );
    for t in [-0.1, 0.1, 2.1, 2.7] {
        part = cut(&part, &cylinder([8.0 * cos(t), 8.0 * sin(t), -1.0], q, 9.0));
    }
    let on = |t: f64| face(&part, [8.0 * cos(t), 8.0 * sin(t), 3.5]);
    let (long, short, other) = (on(1.1), on(2.4), on(4.4));
    assert_eq!(arcs_of(&part, 8.0).len(), 3);
    for some in [vec![long, other], vec![other, long], vec![long, short]] {
        for d in [-2.5, 2.5] {
            assert!(moved(&part, &some, d).is_err(), "{some:?} by {d}");
        }
    }
    // the first two centres are q apart: their holes share a lens
    let lens = 2.0 * q * q * acos(0.5) - 0.5 * q * q * 3.0_f64.sqrt();
    let holes = 4.0 * PI * q * q - lens;
    let mut table = Table::default();
    for order in [[long, short, other], [other, long, short]] {
        table.case(
            "out",
            &moved(&part, &order, -2.5),
            7.0 * (1600.0 - PI * 10.5 * 10.5),
            None,
        );
        let want = 7.0 * (1600.0 - PI * 5.5 * 5.5 - holes);
        table.case("in", &moved(&part, &order, 2.5), want, None);
    }
    table.done();

    let two = cut(
        &cut(
            &block([-20.0, -20.0, 0.0], [40.0, 40.0, 7.0]),
            &cylinder([0.0, 0.0, -1.0], 8.0, 9.0),
        ),
        &cylinder([8.0, 0.0, -1.0], q, 9.0),
    );
    let two = cut(&two, &cylinder([-8.0, 0.0, -1.0], q, 9.0));
    for f in arcs_of(&two, 8.0) {
        assert!(moved(&two, &[f, f], -2.5).unwrap_err().contains("Repeated"));
    }
}

/// What opens into a rim's holes and has no edge on the bore. A slot out of one hole stays as it
/// is when the bore moves in. A third hole over two that overlap reaches into the bore between
/// them, so material added there is refused; the bore grown past all three takes them whole.
#[test]
fn a_slot_or_a_third_hole_behind_the_holes_of_a_rim_is_not_filled() {
    let q = 16.0 * sin(0.1);
    let bored = |holes: &[(f64, f64)]| {
        let plate = cut(
            &block([-20.0, -20.0, 0.0], [40.0, 40.0, 7.0]),
            &cylinder([0.0, 0.0, -1.0], 8.0, 9.0),
        );
        holes
            .iter()
            .fold(plate, |b, &(x, y)| cut(&b, &cylinder([x, y, -1.0], q, 9.0)))
    };
    let mut table = Table::default();
    let slotted = cut(
        &bored(&[(8.0, 0.0)]),
        &block([8.0, -0.5, -1.0], [3.0, 1.0, 9.0]),
    );
    let in_hole = 0.5 * (q * q - 0.25).sqrt() + q * q * asin(0.5 / q);
    let gone = PI * 5.5 * 5.5 + PI * q * q + 3.0 - in_hole;
    let made = moved(&slotted, &arcs_of(&slotted, 8.0), 2.5);
    table.case("slot, in", &made, 7.0 * (1600.0 - gone), None);

    let pair = [-0.1, 0.1].map(|t| (8.0 * cos(t), 8.0 * sin(t)));
    let three = cut(
        &bored(&pair),
        &cylinder([8.0 * cos(0.1), 0.0, -1.0], 1.5, 9.0),
    );
    let wall = arcs_of(&three, 8.0);
    assert_eq!(wall.len(), 1);
    assert!(moved(&three, &wall, 2.5).is_err());
    // the same body, the third hole's two sides stored as splines (review 1294I)
    let mut draft = three.edit();
    let mut swapped = 0;
    let third = arcs_at(&three, 8.0 * cos(0.1), 1.5);
    for u in third.iter().flat_map(|&f| three.face(f).unwrap().uses()) {
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("{e:?}")
        };
        if !matches!(curve, scx_curve::Curve::Line(_)) {
            continue;
        }
        let [a, b] = [interval.min(), interval.max()];
        let line = scx_nurbs::NurbsCurve::new(
            scx_nurbs::KnotVector::new(1, vec![a, a, b, b]).unwrap(),
            [a, b]
                .map(|t| curve.point(t))
                .map(|p| [p.x, p.y, p.z])
                .into(),
            None,
        );
        draft.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
            curve: scx_curve::Curve::Nurbs(std::sync::Arc::new(line.unwrap())),
            interval: *interval,
        };
        swapped += 1;
    }
    assert_eq!(swapped, 2);
    let splined = draft.finish(&Document::default()).unwrap().0;
    assert!((vol(&splined) - vol(&three)).abs() < 1e-6);
    assert!(moved(&splined, &arcs_of(&splined, 8.0), 2.5).is_err());
    // the third hole leaning by 0.05 rad: it meets the other two in curves
    let tilt = 0.05;
    let on = frame(
        [8.0 * cos(0.1) - 4.5 * tan(tilt), 0.0, -1.0],
        [sin(tilt), 0.0, cos(tilt)],
        [0.0, 1.0, 0.0],
    );
    let lean = with_cx(|cx| scx_make::cylinder(&on, mm(1.5), mm(9.0), cx)).unwrap();
    let leaning = cut(&bored(&pair), &lean.body);
    let wall_of_it = arcs_of(&leaning, 8.0);
    assert_eq!(wall_of_it.len(), 1);
    assert!(moved(&leaning, &wall_of_it, 2.5).is_err());
    let grown = 7.0 * (1600.0 - PI * 10.5 * 10.5);
    table.case("three, out", &moved(&three, &wall, -2.5), grown, None);
    table.done();
}

/// Review 1296Z: the third hole over two that overlap, one of them stored about an origin so far
/// below the plate that the third's axis, leaning by 4e-6 or more, crosses its axis there, a radius away in
/// the plate. It is no piece of that hole: nothing is built that fills it, at any scale.
#[test]
fn a_hole_whose_axis_crosses_anothers_far_outside_the_plate_is_not_taken_for_it() {
    for scale in [1.0, 0.1, 0.01] {
        let q = 16.0 * sin(0.1);
        let (x, y, lean) = (8.0 * cos(0.1), 0.5 * q, 4e-6);
        let lean = lean / scale;
        let far = y / lean - 3.5;
        let up = [0.0, 0.0, 1.0];
        let tilted = [0.0, -lean, 1.0];
        let mut b = block(
            [-20.0 * scale, -20.0 * scale, 0.0],
            [40.0 * scale, 40.0 * scale, 7.0 * scale],
        );
        for (o, z, r, h) in [
            ([0.0, 0.0, -1.0], up, 8.0, 9.0),
            ([x, -y, -1.0], up, q, 9.0),
            ([x, y, -far], up, q, far + 8.0),
            ([x, 4.5 * lean, -1.0], tilted, q, 9.0),
        ] {
            let on = frame(o.map(|c| c * scale), z, [1.0, 0.0, 0.0]);
            let tool = with_cx(|cx| scx_make::cylinder(&on, mm(r * scale), mm(h * scale), cx));
            b = cut(&b, &tool.unwrap().body);
        }
        let wall = arcs_of(&b, 8.0 * scale);
        assert_eq!(wall.len(), 1, "{scale}");
        let made = moved(&b, &wall, 2.5 * scale);
        assert!(made.is_err(), "{scale}: {}", vol(&made.unwrap()));
    }
}

/// `b` with its face `piece`, on the upright cylinder of radius `r` about `c`, stored about an origin
/// 1000 below.
fn stored_from_below(b: &Brep, piece: FaceId, c: [f64; 2], r: f64) -> Brep {
    let mut draft = b.edit();
    let x = [-1.0, 0.0, 0.0];
    let on = frame([c[0], c[1], -1000.0], [0.0, 0.0, 1.0], x);
    let below = scx_surface::Cylinder::new(on, mm(r), Sense::Forward).unwrap();
    draft.face_mut(piece).unwrap().surface = Surface::Cylinder(below);
    draft.write_pcurves(piece, &Document::default()).unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// A hole of radius 1 on the rim of a bore through a plate 0.002 thick, its wall stored on a
/// cylinder that leans by 5e-6: over the plate it is the upright hole. Where the bore's radius is
/// 1600, its axis falls on the leaning one 0.008 from the plate, further than the plate is thick: a
/// drill placed there misses it, above or below, and leaves half the hole filled.
#[test]
fn a_leaning_hole_through_a_thin_plate_is_drilled_all_the_way() {
    let thick = 0.002;
    let mut table = Table::default();
    let lean = 5e-6;
    for r in [1600.0, 160.0, 16.0] {
        let half = r + 10.0;
        let plate = cut(
            &block([-half, -half, 0.0], [2.0 * half, 2.0 * half, thick]),
            &cylinder([0.0, 0.0, -0.01], r, 0.022),
        );
        // its seam in the bore
        let on = frame([r, 0.0, -0.01], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]);
        let drill = with_cx(|cx| scx_make::cylinder(&on, mm(1.0), mm(0.022), cx));
        let part = cut(&plate, &drill.unwrap().body);
        let small = arcs_at(&part, r, 1.0);
        for m in [0.0, lean, -lean] {
            // through the hole's middle at the plate's
            let on = frame([r - 0.011 * m, 0.0, -0.01], [m, 0.0, 1.0], [-1.0, 0.0, 0.0]);
            let wall = scx_surface::Cylinder::new(on, mm(1.0), Sense::Forward).unwrap();
            let mut draft = part.edit();
            for &f in &small {
                draft.face_mut(f).unwrap().surface = Surface::Cylinder(wall);
            }
            let b = draft.finish(&Document::default()).unwrap().0;
            let bore = arcs_of(&b, r);
            let made = moved(&b, &bore, 2.5);
            let new = r - 2.5;
            let want = thick * (4.0 * half * half - PI * new * new - PI);
            table.case(&format!("bore {r}, lean {m}"), &made, want, None);
        }
    }
    table.done();
}

/// A hole on the rim whose wall is two faces, one of them stored about an origin 1000 below the
/// plate, is still one hole: alone, where each piece meets the bore, and beside a hole that overlaps
/// it, where one piece does not.
#[test]
fn a_hole_in_two_pieces_is_one_hole() {
    let q = 16.0 * sin(0.1);
    let bored = |turns: &[f64]| {
        let plate = cut(
            &block([-20.0, -20.0, 0.0], [40.0, 40.0, 7.0]),
            &cylinder([0.0, 0.0, -1.0], 8.0, 9.0),
        );
        turns.iter().fold(plate, |b, t| {
            // its seam in the bore
            let on = [8.0 * cos(*t), 8.0 * sin(*t), -1.0];
            let on = frame(on, [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]);
            let drill = with_cx(|cx| scx_make::cylinder(&on, mm(q), mm(9.0), cx));
            cut(&b, &drill.unwrap().body)
        })
    };
    // the wall of the hole at `t` cut along its length, its piece `far` stored anew
    let halved = |b: &Brep, t: f64, far: usize| {
        let c = [8.0 * cos(t), 8.0 * sin(t)];
        let wall = face(b, [c[0] + q * cos(0.4), c[1] + q * sin(0.4), 3.0]);
        // a whole turn is 2 pi q = 10.04 in u, and the wall is about its middle
        let lines = scx_local::KnotLines::At { u: &[6.0], v: &[] };
        let split = with_cx(|cx| scx_local::subdivide_face(b, wall, &lines, cx)).unwrap();
        assert_eq!(split.faces.len(), 2, "{:?} {t}", split.cut);
        stored_from_below(&split.done.body, split.faces[far], c, q)
    };
    let lens = 2.0 * q * q * acos(0.5) - 0.5 * q * q * 3.0_f64.sqrt();
    let mut table = Table::default();
    for (turns, holes) in [
        (&[0.0][..], PI * q * q),
        (&[0.1, -0.1][..], 2.0 * PI * q * q - lens),
    ] {
        let want = 7.0 * (1600.0 - PI * 5.5 * 5.5 - holes);
        let whole = bored(turns);
        for far in [0, 1] {
            let b = halved(&whole, turns[0], far);
            assert!((vol(&b) - vol(&whole)).abs() < 1e-6);
            let made = moved(&b, &arcs_of(&b, 8.0), 2.5);
            table.case(&format!("{turns:?}, piece {far}"), &made, want, None);
        }
    }
    // a slot out of the hole parts its wall too
    let slotted = cut(&bored(&[0.0]), &block([8.0, -0.5, -1.0], [3.0, 1.0, 9.0]));
    let in_hole = 0.5 * (q * q - 0.25).sqrt() + q * q * asin(0.5 / q);
    let gone = PI * 5.5 * 5.5 + PI * q * q + 3.0 - in_hole;
    let pieces = [1.0, -1.0].map(|y| face(&slotted, [8.0, y * q, 3.0]));
    assert_ne!(pieces[0], pieces[1]);
    for piece in pieces {
        let b = stored_from_below(&slotted, piece, [8.0, 0.0], q);
        let made = moved(&b, &arcs_of(&b, 8.0), 2.5);
        table.case("slotted", &made, 7.0 * (1600.0 - gone), None);
    }
    table.done();
}

/// A bore's wall moved in past a small hole and still cut by a large one: each old rim goes on as
/// circles at its own height, the new wall's sides along the large hole as none (review 1291R).
#[test]
fn a_rim_goes_on_as_rims_where_a_hole_still_cuts_the_moved_wall() {
    let mut b = cut(
        &block([-30.0, -30.0, 0.0], [60.0, 60.0, 7.0]),
        &cylinder([0.0, 0.0, -1.0], 8.0, 9.0),
    );
    for (x, q) in [(8.0, 1.0), (-8.0, 3.0)] {
        b = cut(&b, &cylinder([x, 0.0, -1.0], q, 9.0));
    }
    let wall = arcs_of(&b, 8.0);
    let asks: Vec<_> = wall.iter().map(|&f| (f, mm(2.5))).collect();
    let done = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
    let mut rims = 0;
    for u in wall.iter().flat_map(|&f| b.face(f).unwrap().uses()) {
        let old = u.edge();
        let [z, top] = [old.start().point().z, old.end().point().z];
        if (z - top).abs() > 1e-9 {
            continue;
        }
        rims += 1;
        let kept = done.changes.edges.kept(old.id());
        assert!(!kept.is_empty(), "the rim at {z} is gone");
        for e in kept {
            let e = done.body.edge(e).unwrap();
            assert!(matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(_),
                    ..
                }
            ));
            for p in [e.start().point(), e.end().point()] {
                assert!((p.z - z).abs() < 1e-9, "{p:?} for the rim at {z}");
            }
        }
    }
    assert_eq!(rims, 4);
}

// ---- #37631: the end of a prism of bluntly meeting arcs ----------------------------------

/// Three arcs of radius about 9.3 that meet at about 6 degrees, turned about the origin, the
/// prism's end moved: the same section at the new height.
#[test]
fn an_end_of_a_prism_of_bluntly_meeting_arcs_moves_both_ways() {
    let (a, b, c) = ([8.598, 2.66], [-6.602, 6.116], [-1.996, -8.776]);
    let arcs = [
        [a, [1.936, 8.515], b],
        [b, [-8.342, -2.58], c],
        [c, [6.406, -5.934], a],
    ];
    let mut table = Table::default();
    for turn in [0.0, 10.0, 90.0, 180.0] {
        let t = turn * PI / 180.0;
        let on = |[x, y]: [f64; 2]| [x * cos(t) - y * sin(t), x * sin(t) + y * cos(t)];
        let segs = arcs.map(|[s, m, e]| arc(on(s), on(m), on(e))).to_vec();
        let prism = extruded(segs, &at([0.0; 3]), 0.0, 12.0);
        for d in [1.0, -1.0, 0.1, -0.1] {
            let made = moved(&prism, &[face(&prism, [0.0, 0.0, 12.0])], d);
            table.case(
                &format!("turned {turn} by {d}"),
                &made,
                vol(&prism) * (12.0 + d) / 12.0,
                Some(5),
            );
        }
    }
    table.done();
}

// ---- #37621: a bent sheet with a hole through its bend -----------------------------------

/// A sheet `t` thick, 60 long, 50 wide and 30 high, bent square with the inside round `r` and the
/// outside one `r + t`, upright holes through the bend. Its top moved by `d` adds
/// `(50 (60 - t) - n pi q^2) d`, as if drilled after.
#[test]
fn a_bent_sheet_with_holes_through_its_bend_moves_as_if_drilled_after() {
    let cases: [(f64, f64, f64, &[[f64; 2]]); 5] = [
        (3.0, 3.0, 1.2, &[]),
        (3.0, 3.0, 1.2, &[[54.6, 20.0]]),
        (2.0, 6.0, 1.0, &[[55.0, 25.0]]),
        (2.5, 5.0, 1.5, &[[53.0, 12.0], [55.2, 31.0]]),
        (4.0, 1.0, 2.0, &[[53.9, 30.0]]),
    ];
    let mut table = Table::default();
    for (t, r, q, holes) in cases {
        let b = with(
            &block([0.0; 3], [60.0, 50.0, t]),
            &block([60.0 - t, 0.0, 0.0], [t, 50.0, 30.0]),
        );
        let b = rounded(&b, &[[60.0 - t, 25.0, t]], r);
        let mut b = rounded(&b, &[[60.0, 25.0, 0.0]], r + t);
        for &[x, y] in holes {
            b = cut(&b, &cylinder([x, y, -5.0], q, 60.0));
        }
        let faces = b.faces().count();
        for share in [-0.8, -0.3, 0.3] {
            let d = share * t;
            let n = holes.len() as f64;
            let added = (50.0 * (60.0 - t) - n * PI * q * q) * d;
            let ask = if holes.is_empty() {
                Table::case
            } else {
                Table::open
            };
            ask(
                &mut table,
                &format!("{t} {r} {q}, {n} holes, by {d}"),
                &moved(&b, &[face(&b, [10.0, 25.0, t])], d),
                vol(&b) + added,
                Some(faces),
            );
        }
    }
    table.done();
}

// ---- #39879: a round whose radius law has a corner ---------------------------------------

/// `b` with a round along its edge at `p`, its cross-section's radius a B-spline of `degree` along
/// the edge from its end of least x.
fn law_rounded(b: &Brep, p: P, degree: usize, knots: &[f64], radii: &[f64]) -> Brep {
    law_rounded_as(LawRound::CrossSection, b, p, (degree, knots, radii))
}

/// The same with the round's other reading of the law too.
fn law_rounded_as(
    round: LawRound,
    b: &Brep,
    p: P,
    (degree, knots, radii): (usize, &[f64], &[f64]),
) -> Brep {
    let e = edge(b, p);
    let [from, to] = {
        let e = b.edge(e).unwrap();
        [e.start(), e.end()]
    };
    let from = if from.point().x < to.point().x {
        from.id()
    } else {
        to.id()
    };
    let radii: Vec<_> = radii.iter().map(|&r| mm(r)).collect();
    let law = EdgeLaw::bspline(Measure::Radius, round, degree, knots, &radii, from).unwrap();
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::law(law),
        section: Section::Circle,
    };
    blended(b, &[ask])
}

/// A law's name, degree, knots and values, and the radius it gives at `x`.
type LawCase<'a> = (&'a str, usize, &'a [f64], &'a [f64], &'a dyn Fn(f64) -> f64);

/// The ends of a block 40 x 20 x 12 with a round of radius `r(x)` along a top edge moved, one or
/// both, past the corner of the law and out (row PF9350): the law runs on as it was, so each
/// section still lacks (1 - pi/4) r(x)^2.
/// The same with the round's law of the second degree.
#[test]
fn a_rounds_law_runs_on_as_it_was_where_an_end_beside_it_moves() {
    let (l, w, h) = (40.0, 20.0, 12.0);
    let bent = |x: f64| {
        let k = x / l;
        if k < 0.5 {
            6.0 * (1.0 - 2.0 * k) + 3.0 * 2.0 * k
        } else {
            3.0 * (2.0 - 2.0 * k) + 2.0 * (2.0 * k - 1.0)
        }
    };
    let bowed = |x: f64| {
        let k = x / l;
        3.0 * (1.0 - k) * (1.0 - k) + 5.0 * 2.0 * k * (1.0 - k) + 4.0 * k * k
    };
    let laws: [LawCase<'_>; 2] = [
        (
            "bent",
            1,
            &[0.0, 0.0, 0.5, 1.0, 1.0],
            &[6.0, 3.0, 2.0],
            &bent,
        ),
        (
            "bowed",
            2,
            &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            &[3.0, 5.0, 4.0],
            &bowed,
        ),
    ];
    let mut table = Table::default();
    for (name, degree, knots, radii, r) in laws {
        let b = law_rounded(
            &block([0.0; 3], [l, w, h]),
            [l / 2.0, 0.0, h],
            degree,
            knots,
            radii,
        );
        let volume = |x0: f64, x1: f64| {
            let cuts: Vec<f64> = (0..=200)
                .map(|i| x0 + (x1 - x0) * f64::from(i) / 200.0)
                .chain((x0 < l / 2.0 && x1 > l / 2.0).then_some(l / 2.0))
                .collect();
            let mut cuts = cuts;
            cuts.sort_by(f64::total_cmp);
            w * h * (x1 - x0) - (1.0 - PI / 4.0) * simpson(|x| r(x) * r(x), &cuts)
        };
        table.near(name, &Ok(b.clone()), volume(0.0, l), 1e-7, None);
        let ends = [[0.0, 0.8 * w, 0.4 * h], [l, 0.8 * w, 0.4 * h]];
        for [d0, d1] in [
            [0.0, 1.0],
            [0.0, 4.0],
            [0.0, -1.0],
            [0.0, -15.0],
            [0.0, -25.0],
            [1.5, 0.0],
            [-10.0, 0.0],
            [-23.0, 0.0],
            [2.0, 3.0],
            [-3.0, -4.0],
            [2.0, -21.0],
        ] {
            let asks: Vec<_> = ends
                .iter()
                .zip([d0, d1])
                .filter(|(_, d)| *d != 0.0)
                .map(|(&p, d)| (face(&b, p), mm(d)))
                .collect();
            let want = volume(-d0, l + d1);
            // the corner's faces go where the end passes it
            let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx))
                .map(|d| d.body)
                .map_err(|e| format!("{e:?}"));
            table.near(&format!("{name} by {d0}, {d1}"), &made, want, 1e-7, None);
            if d0 == 0.0 {
                let made = shifted(&b, &[asks[0].0], [d1, 0.0, 0.0]);
                table.near(&format!("{name} shifted by {d1}"), &made, want, 1e-7, None);
            }
        }
    }
    table.done();
}

/// An end moved together with a face of the round beside it, on either side of the corner of its
/// law, or the ball in that corner: the round comes off whole, so the other move has no place in it.
/// It was built as if only the end was asked.
#[test]
fn an_end_and_a_part_of_the_law_round_beside_it_are_not_moved_as_the_end_alone() {
    let law = (1, &[0.0, 0.0, 0.5, 1.0, 1.0][..], &[6.0, 3.0, 2.0][..]);
    let mut wrong = Vec::new();
    for round in [LawRound::CrossSection, LawRound::RollingBall] {
        let b = law_rounded_as(
            round,
            &block([0.0; 3], [40.0, 20.0, 12.0]),
            [20.0, 0.0, 12.0],
            law,
        );
        let run: Vec<_> = b
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert!(run.len() >= 2);
        for x in [0.0, 40.0] {
            let end = face(&b, [x, 16.0, 4.8]);
            for &part in &run {
                for d in [0.3, -0.5] {
                    let mut asks = [(end, mm(1.0)), (part, mm(d))];
                    for _ in 0..2 {
                        asks.reverse();
                        let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx));
                        match made {
                            Err(OffsetError::Unsupported(_)) => {}
                            other => wrong.push(format!(
                                "{round:?}, {x} and {part:?} by {d}: {:?}",
                                other.map(|d| vol(&d.body))
                            )),
                        }
                    }
                }
                if let Ok(b) = shifted(
                    &b,
                    &[end, part],
                    [if x > 0.0 { 1.0 } else { -1.0 }, 0.0, 0.0],
                ) {
                    wrong.push(format!("{round:?}, {x} and {part:?} shifted: {}", vol(&b)));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A straight law of the third degree, its values 2 + i 2^-36, run on by 65536 of its lengths:
/// straight still. It was wrong by 223.68, its polynomial split far outside its span.
#[test]
fn a_straight_law_stays_straight_however_far_its_end_moves() {
    let l = 0.125;
    let radii = [0.0, 1.0, 2.0, 3.0].map(|i| 2.0 + i * powi(2.0, -36));
    let b = law_rounded(
        &block([0.0; 3], [l, 8.0, 8.0]),
        [l / 2.0, 0.0, 8.0],
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &radii,
    );
    let mut table = Table::default();
    for d in [1.0, 64.0, 8192.0] {
        let (a, z) = (
            2.0 - 3.0 * d / l * powi(2.0, -36),
            2.0 + 3.0 * powi(2.0, -36),
        );
        let want = (l + d) * (64.0 - (1.0 - PI / 4.0) * (a * a + a * z + z * z) / 3.0);
        let made = moved(&b, &[face(&b, [0.0, 6.0, 4.0])], d);
        table.near(&format!("by {d}"), &made, want, 1e-9, None);
    }
    table.done();
}

/// The same beside a round along an arc: a quarter of a cylinder whose rim has the law, an end of
/// it moved. In, it is what a cut leaves; out, the part between its old ends stays as it was.
#[test]
fn a_rounds_law_round_an_arc_runs_on_where_an_end_beside_it_moves() {
    let quarter = op(
        &cylinder([0.0; 3], 20.0, 10.0),
        &block([0.0, 0.0, -1.0], [30.0, 30.0, 12.0]),
        BooleanOp::Intersect,
    );
    let mid = 20.0 * cos(PI / 4.0);
    let knots = [0.0, 0.0, 0.5, 1.0, 1.0];
    let b = law_rounded(&quarter, [mid, mid, 10.0], 1, &knots, &[4.0, 2.5, 2.0]);
    let above = |b: &Brep, y: f64| {
        let keep = block([-50.0, y, -50.0], [100.0; 3]);
        vol(&op(b, &keep, BooleanOp::Intersect))
    };
    let mut table = Table::default();
    let end = face(&b, [8.0, 0.0, 4.0]);
    for d in [-6.0, -1.0, 1.0, 3.0] {
        let made = moved(&b, &[end], d);
        if d < 0.0 {
            table.near(&format!("by {d}"), &made, above(&b, -d), 1e-7, None);
        } else {
            let whole = made.as_ref().map_or(1.0, vol);
            table.near(&format!("by {d}"), &made, whole, 1e-7, None);
            if let Ok(made) = &made {
                let (got, was) = (above(made, 0.0), vol(&b));
                if (got - was).abs() > 1e-7 * was {
                    table.wrong.push(format!("by {d}: WRONG {got} for {was}"));
                }
            }
        }
    }
    table.done();
}

/// Four boxes with a variable round along one top edge, its middle radius off the straight line
/// between its ends'. Each end moved in leaves what a cut leaves; moved out, the part between the
/// old ends stays as it was.
#[test]
fn an_end_beside_a_variable_round_with_a_corner_in_its_law_moves() {
    let mut table = Table::default();
    for (size, radii) in [
        ([55.48, 48.71, 22.73], [6.61, 4.19, 1.74]),
        ([38.2, 22.15, 25.14], [5.24, 3.49, 1.66]),
        ([61.74, 44.31, 11.06], [1.86, 1.19, 0.56]),
        ([39.92, 45.11, 21.9], [3.21, 2.057, 0.8]),
    ] {
        let [l, w, h] = size;
        let b = law_rounded(
            &block([0.0; 3], size),
            [l / 2.0, 0.0, h],
            1,
            &[0.0, 0.0, 0.5, 1.0, 1.0],
            &radii,
        );
        let between = |b: &Brep, x0: f64, x1: f64| {
            let keep = block([x0, -100.0, -100.0], [x1 - x0, 300.0, 300.0]);
            vol(&op(b, &keep, BooleanOp::Intersect))
        };
        for far in [false, true] {
            for d in [-2.0, -0.5, 0.5, 2.0] {
                let what = format!("{size:?}, far {far}, by {d}");
                let end = face(&b, [if far { l } else { 0.0 }, 0.8 * w, 0.4 * h]);
                let made = moved(&b, &[end], d);
                let faces = Some(b.faces().count());
                if d < 0.0 {
                    let [x0, x1] = if far { [0.0, l + d] } else { [-d, l] };
                    table.case(&what, &made, between(&b, x0, x1), faces);
                } else {
                    let want = made.as_ref().map_or(1.0, vol);
                    table.case(&what, &made, want, faces);
                    if let Ok(made) = &made {
                        let (got, was) = (between(made, 0.0, l), vol(&b));
                        if (got - was).abs() > 1e-8 * was {
                            table.wrong.push(format!("{what}: WRONG {got} for {was}"));
                        }
                    }
                }
            }
        }
    }
    table.done();
}
