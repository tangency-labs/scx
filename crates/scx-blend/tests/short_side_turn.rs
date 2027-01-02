// Written for solidcorex. Apache-2.0.
//! An upright edge and the top edge beside it, blended together by nearly the length of the short
//! side on the upright's other hand (issue #2997, row PF12081).
//!
//! **The part.** A prism 12 high. In plan its top side runs along y = 20 from (8, 20) to (30, 20);
//! at (8, 20) a side 2 long leaves along (-0.6, -0.8), and the next one turns on from it by a few
//! degrees. Chamfered by `k`, the upright's cut ends `k` along the short side, which is used up at
//! `k = 2`. The top's cut reaches 0.8 of a length down the same side, so from `k = 1.6` on it passes
//! the short side's far end and runs out on the next side, with some of the short side still there.
//!
//! **Truth.** The outline is convex, and so is each blend: the section at depth `d` under the top is
//! the outline less the upright's blend, cut off at `y = 20 - t(d)`. The volume is the upright
//! prism's less the integral over y of the section's width times the height the top's blend takes
//! there; worked out from the sides' lines alone, piece by piece between the corners.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Event, NoTrace, Proofs, Scratch, Settings, Trace};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const HEIGHT: f64 = 12.0;
/// The top side's line, the plan's right side and the corner's x.
const TOP: f64 = 20.0;
const RIGHT: f64 = 30.0;
const CORNER: f64 = 8.0;
/// The short side's length and its direction from the corner.
const SHORT: f64 = 2.0;
const ALONG: [f64; 2] = [-0.6, -0.8];
/// Where the next side ends and the plan goes straight down.
const KNEE: f64 = 6.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The part, its next side turned by `turn` degrees from the short one.
#[derive(Debug, Clone, Copy)]
struct Part {
    turn: f64,
    mirrored: bool,
    /// Every face as its spline copy.
    spline: bool,
}

impl Part {
    /// The next side's start and its dx for each dy.
    fn next(self) -> (Point2, f64) {
        let (s, c) = (
            fmath::sin(self.turn.to_radians()),
            fmath::cos(self.turn.to_radians()),
        );
        let [x, y] = ALONG;
        let at = Point2::new(CORNER + SHORT * x, TOP + SHORT * y);
        (at, (c * x - s * y) / (s * x + c * y))
    }

    fn body(self) -> Brep {
        let (at, slope) = self.next();
        let left = at.x + (KNEE - at.y) * slope;
        let mut plan = vec![
            Point2::new(left, 0.0),
            Point2::new(RIGHT, 0.0),
            Point2::new(RIGHT, TOP),
            Point2::new(CORNER, TOP),
            at,
            Point2::new(left, KNEE),
        ];
        if self.mirrored {
            plan = plan.iter().rev().map(|p| Point2::new(-p.x, p.y)).collect();
        }
        let ends = plan.iter().skip(1).chain(plan.first());
        let sides = plan
            .iter()
            .zip(ends)
            .map(|(a, b)| Segment::line(*a, *b))
            .collect();
        let doc = Document::default();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let span = Span::new(mm(0.0), mm(HEIGHT));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        if !self.spline {
            return body;
        }
        let mut draft = body.clone().into_draft();
        for f in body.faces() {
            let copy = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(copy));
        }
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// The upright at the corner and the top edge beside it.
    fn picks(self, body: &Brep) -> [EdgeId; 2] {
        let side = if self.mirrored { -1.0 } else { 1.0 };
        [
            Point3::new(side * CORNER, TOP, 0.5 * HEIGHT),
            Point3::new(side * 0.5 * (CORNER + RIGHT), TOP, HEIGHT),
        ]
        .map(|q| {
            let at = |e: &scx_brep::Edge<'_>| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-6
                }
                EdgeShape::Collapsed => false,
            };
            body.edges().find(at).unwrap().id()
        })
    }
}

#[derive(Debug, Clone, Copy)]
enum Blend {
    Chamfer(f64),
    Round(f64),
}

impl Blend {
    fn ask(self, edges: Vec<EdgeId>) -> BlendAsk {
        let (size, section) = match self {
            Self::Chamfer(k) => (Size::Chamfer(Chamfer::Equal(mm(k))), Section::Chord),
            Self::Round(r) => (Size::Radius(mm(r)), Section::Circle),
        };
        BlendAsk {
            edges,
            size,
            section,
        }
    }

    const fn size(self) -> f64 {
        match self {
            Self::Chamfer(k) | Self::Round(k) => k,
        }
    }
}

/// The volume left, and the faces.
fn truth(part: Part, by: Blend) -> (f64, usize) {
    let (at, slope) = part.next();
    let size = by.size();
    // how far the upright's blend runs along the short side, and its left bound at y
    let [x, y] = ALONG;
    let foot = match by {
        Blend::Chamfer(k) => k,
        // the sides meet with cos 0.6 between their directions, turning by 53.13 degrees: the
        // contact is r tan(26.565 degrees) from the corner
        Blend::Round(r) => 0.5 * r,
    };
    let sides = |h: f64| {
        let short = CORNER + (h - TOP) * x / y;
        short.max(at.x + (h - at.y) * slope)
    };
    let left = |h: f64| match by {
        Blend::Chamfer(k) => {
            let cut = CORNER + k + (h - TOP) * (k - k * x) / (-k * y);
            cut.max(sides(h))
        }
        Blend::Round(r) if h > TOP + foot * y => {
            let c = Point2::new(CORNER + foot, TOP - r);
            c.x - (r * r - (h - c.y) * (h - c.y)).max(0.0).sqrt()
        }
        Blend::Round(_) => sides(h),
    };
    // where the left side bends: the upright blend's foot, the short side's end, and past that
    // where the cut meets the next side
    let mut bends = vec![0.0, KNEE, TOP - size, TOP, at.y];
    if foot < SHORT {
        bends.push(TOP + foot * y);
    } else if let Blend::Chamfer(k) = by {
        let lean = (k - k * x) / (-k * y);
        bends.push((CORNER + k - TOP * lean - at.x + at.y * slope) / (slope - lean));
    }
    bends.sort_by(f64::total_cmp);
    let base = at.x + (KNEE - at.y) * slope;
    let width = |h: f64| RIGHT - if h < KNEE { base } else { left(h) };
    let taken = |h: f64| match by {
        Blend::Chamfer(k) => (h - (TOP - k)).max(0.0),
        Blend::Round(r) => {
            r - (r * r - fmath::powi((h - TOP + r).max(0.0), 2))
                .max(0.0)
                .sqrt()
        }
    };
    // over the angle of the round's own circle, where the integrand has no root: h = T - r + r sin
    let low = TOP - size;
    let sum = |a: f64, b: f64, f: &dyn Fn(f64) -> f64| {
        let n = 400;
        let step = (b - a) / f64::from(n);
        (0..=n)
            .map(|i| {
                let w = match i {
                    0 => 1.0,
                    i if i == n => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                w * f(a + step * f64::from(i))
            })
            .sum::<f64>()
            * step
            / 3.0
    };
    let mut v = 0.0;
    for (&a, &b) in bends.iter().zip(bends.iter().skip(1)) {
        if b - a < 1e-13 {
            continue;
        }
        let eps = 1e-13;
        if b <= low + eps {
            v += HEIGHT * sum(a + eps, b - eps, &|h| width(h));
            continue;
        }
        v += match by {
            Blend::Chamfer(_) => sum(a + eps, b - eps, &|h| width(h) * (HEIGHT - taken(h))),
            Blend::Round(r) => {
                let angle = |h: f64| fmath::asin(((h - low) / r).clamp(0.0, 1.0));
                sum(angle(a) + 1e-12, angle(b), &|t| {
                    let h = low + r * fmath::sin(t);
                    width(h) * (HEIGHT - r + r * fmath::cos(t)) * r * fmath::cos(t)
                })
            }
        };
    }
    (v, if foot < SHORT - 1e-5 { 10 } else { 9 })
}

fn built(part: Part, by: Blend, swapped: bool, proofs: Proofs) -> Result<Blended, InsertError> {
    let body = part.body();
    let mut edges = part.picks(&body).to_vec();
    if swapped {
        edges.reverse();
    }
    with(proofs, |cx| blend(&body, &[by.ask(edges)], cx))
}

fn vol(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::new(100_000_000),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What is wrong with `by` on `part`, if anything is.
fn fault(part: Part, by: Blend, swapped: bool, proofs: Proofs) -> Option<String> {
    let told = |what: String| Some(format!("{part:?} {by:?} {swapped} {proofs:?}: {what}"));
    let made = match built(part, by, swapped, proofs) {
        Ok(made) => made.done.body,
        Err(e) => return told(format!("{e}: {e:?}")),
    };
    let (right, faces) = truth(part, by);
    let got = vol(&made);
    if (got - right).abs() > 1e-7 || made.faces().count() != faces {
        return told(format!(
            "{got} with {} faces, {right} with {faces}",
            made.faces().count()
        ));
    }
    let report = with(proofs, |cx| {
        scx_check::check(&made, cx, Scope::Full).unwrap()
    });
    if report.class != Class::Solid || !report.list.is_empty() {
        return told(format!("{report:?}"));
    }
    None
}

/// The faults over `turns` and `blends`, both hands, both orders of the picks and both modes.
fn faults(turns: &[f64], blends: &[Blend], spline: bool) -> Vec<String> {
    let mut all = Vec::new();
    for &turn in turns {
        for &by in blends {
            for mirrored in [false, true] {
                for proofs in PROOFS {
                    let part = Part {
                        turn,
                        mirrored,
                        spline,
                    };
                    all.extend(fault(part, by, mirrored, proofs));
                }
            }
        }
    }
    all
}

/// The next side's turns, in degrees: the issue's 3.56 among them, both sides of the 10 within which
/// a turn is read as smooth elsewhere.
const TURNS: [f64; 6] = [3.0, 3.5601, 8.0, 9.99, 12.0, 40.0];

fn none(faults: &[String]) {
    assert!(
        faults.is_empty(),
        "{}:\n{}",
        faults.len(),
        faults.join("\n")
    );
}

#[test]
fn the_issues_volumes() {
    let part = Part {
        turn: 0.0,
        mirrored: false,
        spline: false,
    };
    // the issue's next side runs from (6.8, 18.4) to (0, 8)
    let turn = fmath::atan2(-10.4, -6.8) - fmath::atan2(-1.6, -1.2);
    let issue = Part {
        turn: turn.to_degrees(),
        ..part
    };
    // its left side stands at x = 0 up to y = 8, this part's at the next side's x at y = 6
    let (at, slope) = issue.next();
    let base = at.x + (KNEE - at.y) * slope;
    let more = HEIGHT * (-base * KNEE + 0.5 * 2.0 * -base);
    for (k, v) in [(1.9, 6577.7170), (1.98, 6572.9652)] {
        let (right, _) = truth(issue, Blend::Chamfer(k));
        assert!((right - more - v).abs() < 1e-4, "{k}: {}", right - more);
    }
}

#[test]
fn two_chamfers_up_to_the_short_side_and_past_it() {
    let sizes = [
        1.0, 1.5, 1.6, 1.60002, 1.7, 1.9, 1.98, 1.999, 1.99998, 2.05, 2.4,
    ];
    none(&faults(&TURNS, &sizes.map(Blend::Chamfer), false));
    // within the resolution of the short side's whole length. A turn of 12 degrees is not among these:
    // there the upright goes first and the top's own chamfer is cut with it, and that chamfer, asked
    // alone, stops square at the short side's far end instead of running out on the next side
    none(&faults(
        &[3.0, 3.5601, 8.0, 9.99, 40.0],
        &[1.99999, 2.0, 2.00001].map(Blend::Chamfer),
        false,
    ));
}

/// Past the short side's length by a few times the resolution, a strip that thin is between the cut and
/// the corner it has passed: the body is the right one or the blend is refused, never another body.
#[test]
fn a_hair_past_the_short_side_is_right_or_refused() {
    for turn in TURNS {
        for k in [2.00002, 2.00005, 2.0001] {
            for mirrored in [false, true] {
                for proofs in PROOFS {
                    let part = Part {
                        turn,
                        mirrored,
                        spline: false,
                    };
                    let by = Blend::Chamfer(k);
                    match built(part, by, mirrored, proofs) {
                        Ok(_) => none(&Vec::from_iter(fault(part, by, mirrored, proofs))),
                        Err(e) => {
                            assert!(matches!(e, InsertError::Crease { .. }), "{part:?} {k}: {e}");
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn two_rounds_past_the_short_sides_end() {
    let sizes = [1.0, 1.59, 2.0, 3.0, 3.9];
    none(&faults(&TURNS, &sizes.map(Blend::Round), false));
}

#[test]
fn spline_copies_are_blended_as_the_planes() {
    none(&faults(
        &[3.5601, 12.0],
        &[1.5, 1.7, 1.9, 1.98, 2.0, 2.05].map(Blend::Chamfer),
        true,
    ));
    none(&faults(&[3.5601], &[2.0, 3.0].map(Blend::Round), true));
}

/// The rim of a pocket rounded by the pocket's whole depth: the third edge at each corner is the
/// pocket's upright, concave, and as long as the rounds are wide. The round turns about it there, and
/// takes the spandrel turned a quarter about the upright, not the mitre the two rounds cut together
/// would leave.
#[test]
fn rim_rounds_as_wide_as_the_pocket_is_deep_turn_at_its_corners() {
    let doc = Document::default();
    let block = |at: [f64; 3], size: [f64; 3]| {
        let at = Point3::new(at[0], at[1], at[2]);
        let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        made::block(&frame, size.map(mm), &doc).unwrap().body
    };
    let depth = 5.0;
    let (plate, room) = (
        block([0.0; 3], [60.0, 40.0, 10.0]),
        block([15.0, 10.0, 10.0 - depth], [30.0, 20.0, 10.0]),
    );
    for proofs in PROOFS {
        let body = with(proofs, |cx| boolean(&plate, &room, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
        let rim = [[30.0, 10.0], [45.0, 20.0], [30.0, 30.0], [15.0, 20.0]].map(|[x, y]| {
            let q = Point3::new(x, y, 10.0);
            let at = |e: &scx_brep::Edge<'_>| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-6
                }
                EdgeShape::Collapsed => false,
            };
            body.edges().find(at).unwrap().id()
        });
        let ask = BlendAsk {
            edges: rim.to_vec(),
            size: Size::Radius(mm(depth)),
            section: Section::Circle,
        };
        let made = with(proofs, |cx| blend(&body, &[ask], cx))
            .unwrap()
            .done
            .body;
        let quarter = core::f64::consts::FRAC_PI_4;
        let right = 21000.0
            - 100.0 * (1.0 - quarter) * depth * depth
            - 4.0 * 2.0 * quarter * fmath::powi(depth, 3) * (5.0 / 6.0 - quarter);
        let got = vol(&made);
        assert!((got - right).abs() < 1e-6, "{proofs:?}: {got}, not {right}");
    }
}

/// The events a blend tells, and a stop set at the one of a place.
struct Told<'a> {
    told: AtomicUsize,
    stop: Option<(usize, &'a Stop)>,
}

impl Trace for Told<'_> {
    fn event(&self, _: Event) {
        let at = self.told.fetch_add(1, Ordering::Relaxed);
        if let Some((_, stop)) = self.stop.filter(|(when, _)| *when == at) {
            stop.set();
        }
    }
}

/// The blend on `grant` units, stopped as the event `halt` is told (0: before it starts): the volume or
/// the kind of refusal, the events told and the work charged.
fn granted(
    body: &Brep,
    ask: &BlendAsk,
    grant: u64,
    halt: Option<usize>,
) -> (Result<f64, ErrorKind>, usize, u64) {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_budget(grant);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    if halt == Some(0) {
        stop.set();
    }
    let told = Told {
        told: AtomicUsize::new(1),
        stop: halt.map(|at| (at, &stop)),
    };
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &told);
    let got = blend(body, core::slice::from_ref(ask), &mut cx);
    let got = got.map(|m| vol(&m.done.body)).map_err(|e| e.kind());
    (got, told.told.into_inner(), scratch.charged())
}

/// Whatever the grant, the same body or `Exhausted`, and a stop anywhere is `Cancelled`: neither is ever
/// told as a refusal of the blend.
fn paid_and_stopped(body: &Brep, ask: &BlendAsk, right: f64) {
    let (made, events, _) = granted(body, ask, u64::MAX, None);
    assert!((made.unwrap() - right).abs() < 1e-6);
    // the least grant that builds it
    let (mut low, mut high) = (0, 1 << 32);
    while high - low > 1 {
        let mid = low + (high - low) / 2;
        match granted(body, ask, mid, None).0 {
            Ok(_) => high = mid,
            Err(_) => low = mid,
        }
    }
    for grant in (0..=128).map(|k| high * k / 128).chain([high - 1]) {
        match granted(body, ask, grant, None).0 {
            Ok(v) => assert!(grant == high && (v - right).abs() < 1e-6, "{grant}: {v}"),
            Err(kind) => assert_eq!(kind, ErrorKind::Exhausted, "{grant} of {high}"),
        }
    }
    let step = (events / 40).max(1);
    for halt in (0..events).step_by(step) {
        let (got, ..) = granted(body, ask, u64::MAX, Some(halt));
        assert_eq!(got.unwrap_err(), ErrorKind::Cancelled, "{halt} of {events}");
    }
}

#[test]
fn a_spent_budget_and_a_stop_come_out_as_themselves() {
    for spline in [false, true] {
        let part = Part {
            turn: 3.5601,
            mirrored: false,
            spline,
        };
        let body = part.body();
        let by = Blend::Chamfer(1.9);
        let ask = by.ask(part.picks(&body).to_vec());
        paid_and_stopped(&body, &ask, truth(part, by).0);
    }
}
