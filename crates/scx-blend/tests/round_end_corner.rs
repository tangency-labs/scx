// Written for solidcorex. Apache-2.0.
//! A blend in an inside corner that starts where an older round ends (issue #2666, row PF12080).
//!
//! **The part.** A box 22 x 38 x 28, its edge along y = 0, z = 28 rounded (or chamfered) by 2, and
//! a tab 5 long out of the side x = 22, flush with the top, its front at `y = 2 + gap` and `thick`
//! from the top down. The upright inside corner between the tab's front and the side x = 22 is
//! blended by `size`. Its contact on that side stands `size` in front of the tab, where the side
//! ends on the older blend and not on the top.
//!
//! **Truth.** The blend fills the corner's section. What stands over the fill is the side's own
//! outline carried on, the top's plane and the older blend's surface, and what ends it below is the
//! tab's underside. So the volume added is the integral over y, from the contact (or the box's
//! front, where the blend is wider than what is before the tab) to the tab's front, of the section's
//! width there times the height of the older blend over the underside, where it is over it.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::sync::atomic::{AtomicUsize, Ordering};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Event, NoTrace, Proofs, Scratch, Settings, Trace};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const BOX: [f64; 3] = [22.0, 38.0, 28.0];
/// The tab's length out of the side and its width.
const TAB: [f64; 2] = [5.0, 11.0];
/// The older blend's size.
const OLD: f64 = 2.0;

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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Round,
    Chamfer,
}

impl Kind {
    fn ask(self, edges: Vec<EdgeId>, size: f64) -> BlendAsk {
        let (size, section) = match self {
            Self::Chamfer => (Size::Chamfer(Chamfer::Equal(mm(size))), Section::Chord),
            Self::Round => (Size::Radius(mm(size)), Section::Circle),
        };
        BlendAsk {
            edges,
            size,
            section,
        }
    }
}

/// How the box and its older blend are made.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Made {
    /// A box whose edge is blended.
    Blended,
    /// The outline drawn with its arc and pulled along x, as a part read from a file has it.
    Drawn,
    /// [`Made::Drawn`], every face and edge as its spline copy.
    Spline,
}

#[derive(Debug, Clone, Copy)]
struct Part {
    old: Kind,
    made: Made,
    gap: f64,
    thick: f64,
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let at = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length() < 1e-6,
        EdgeShape::Collapsed => false,
    };
    body.edges().find(at).unwrap().id()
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

impl Part {
    fn plate(self) -> Brep {
        let [x, y, z] = BOX;
        if self.made == Made::Blended {
            let doc = Document::default();
            let body = made::block(&Frame::WORLD, BOX.map(mm), &doc).unwrap().body;
            let edge = edge_at(&body, Point3::new(0.5 * x, 0.0, z));
            let ask = self.old.ask(vec![edge], OLD);
            return with(Proofs::Prove, |cx| blend(&body, &[ask], cx))
                .unwrap()
                .done
                .body;
        }
        // in the plane of y and z, pulled along x
        let p = Point2::new;
        let (foot, head) = (p(0.0, z - OLD), p(OLD, z));
        let over = match self.old {
            Kind::Chamfer => Segment::line(head, foot),
            Kind::Round => Segment::arc(p(OLD, z - OLD), head, foot, Sense::Forward),
        };
        let sides = vec![
            Segment::line(p(0.0, 0.0), p(y, 0.0)),
            Segment::line(p(y, 0.0), p(y, z)),
            Segment::line(p(y, z), head),
            over,
            Segment::line(foot, p(0.0, 0.0)),
        ];
        let doc = Document::default();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        made::extrude(&region, &frame, Span::new(mm(0.0), mm(x)), &doc)
            .unwrap()
            .body
    }

    fn front(self) -> f64 {
        OLD + self.gap
    }

    fn body(self) -> Brep {
        let doc = Document::default();
        let [x, _, z] = BOX;
        let at = Point3::new(x - 1.0, self.front(), z - self.thick);
        let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let size = [TAB[0] + 1.0, TAB[1], self.thick];
        let tab = made::block(&frame, size.map(mm), &doc).unwrap().body;
        let body = with(Proofs::Prove, |cx| {
            boolean(&self.plate(), &tab, BooleanOp::Union, cx)
        })
        .unwrap()
        .body;
        if self.made != Made::Spline {
            return body;
        }
        scx_bodyq::nurbs_twin(&body, &[]).unwrap().body
    }

    /// Whether a blend of `size` is wider than the side before the tab, beside an edge of the front.
    fn keeps_far_edge(self, size: f64) -> bool {
        size > self.front() && self.thick > OLD
    }

    /// The upright inside corner at the tab's front.
    fn pick(self, body: &Brep) -> EdgeId {
        let [x, _, z] = BOX;
        edge_at(body, Point3::new(x, self.front(), z - 0.5 * self.thick))
    }

    /// The volume with the corner blended.
    fn truth(self, new: Kind, size: f64) -> f64 {
        let [x, y, z] = BOX;
        let front = self.front();
        let contact = front - size;
        // the older blend's height over the underside, and where it is at the underside
        let over = |h: f64| {
            let under = match self.old {
                _ if h >= OLD => 0.0,
                Kind::Round => OLD - ((2.0 * OLD - h) * h).max(0.0).sqrt(),
                Kind::Chamfer => OLD - h,
            };
            (self.thick - under).max(0.0)
        };
        let meets = if self.thick >= OLD {
            0.0
        } else {
            let d = OLD - self.thick;
            match self.old {
                Kind::Round => OLD - (OLD * OLD - d * d).sqrt(),
                Kind::Chamfer => d,
            }
        };
        let wide = |h: f64| match new {
            Kind::Round => {
                size - (size * size - (h - contact) * (h - contact))
                    .max(0.0)
                    .sqrt()
            }
            Kind::Chamfer => h - contact,
        };
        let from = contact.max(meets);
        // over an angle that slows at both ends, where the two arcs stand upright
        let part = |a: f64, b: f64| {
            let n = 2000;
            let step = core::f64::consts::PI / f64::from(n);
            (1..n)
                .map(|i| {
                    let t = step * f64::from(i);
                    let h = a + (b - a) * 0.5 * (1.0 - fmath::cos(t));
                    let w = if i % 2 == 1 { 4.0 } else { 2.0 };
                    w * wide(h) * over(h) * 0.5 * (b - a) * fmath::sin(t)
                })
                .sum::<f64>()
                * step
                / 3.0
        };
        let knee = OLD.max(from);
        let cut = match self.old {
            Kind::Round => OLD * OLD * (1.0 - core::f64::consts::FRAC_PI_4),
            Kind::Chamfer => 0.5 * OLD * OLD,
        };
        x * y * z - x * cut + TAB[0] * TAB[1] * self.thick + part(from, knee) + part(knee, front)
    }
}

/// What is wrong with the corner of `part` blended by `size`, if anything is.
fn fault(part: Part, new: Kind, size: f64, proofs: Proofs) -> Option<String> {
    let told = |what: String| Some(format!("{part:?} {new:?} {size} {proofs:?}: {what}"));
    let body = part.body();
    let ask = new.ask(vec![part.pick(&body)], size);
    let made = match with(proofs, |cx| blend(&body, &[ask], cx)) {
        Ok(made) => made.done.body,
        Err(e) => return told(format!("{e}: {e:?}")),
    };
    let (got, right) = (vol(&made), part.truth(new, size));
    if (got - right).abs() > 1e-6 {
        return told(format!("{got}, not {right}"));
    }
    let report = with(proofs, |cx| {
        scx_check::check(&made, cx, Scope::Full).unwrap()
    });
    if report.class != Class::Solid || !report.list.is_empty() {
        return told(format!("{report:?}"));
    }
    None
}

/// Told where the corner of `part` is blended by `size` though it is to be refused.
fn built(part: Part, new: Kind, size: f64, proofs: Proofs) -> Option<String> {
    let body = part.body();
    let ask = new.ask(vec![part.pick(&body)], size);
    let made = with(proofs, |cx| blend(&body, &[ask], cx));
    made.ok()
        .map(|m| format!("{part:?} {new:?} {size} {proofs:?}: {}", vol(&m.done.body)))
}

fn none(faults: &[String]) {
    assert!(
        faults.is_empty(),
        "{}:\n{}",
        faults.len(),
        faults.join("\n")
    );
}

/// The gaps between the older blend's end and the tab, from none.
const GAPS: [f64; 9] = [0.0, 1e-6, 5e-6, 1e-5, 1.5e-5, 2e-5, 1e-3, 0.1, 0.5];

fn over(made: &[Made], gaps: &[f64], sizes: &[f64], kinds: [&[Kind]; 2]) -> Vec<String> {
    let mut all = Vec::new();
    for &made in made {
        for &gap in gaps {
            for thick in [1.0, 2.0, 4.0] {
                for (&old, &new) in kinds[0]
                    .iter()
                    .flat_map(|o| kinds[1].iter().map(move |n| (o, n)))
                {
                    for &size in sizes {
                        for proofs in PROOFS {
                            let part = Part {
                                old,
                                made,
                                gap,
                                thick,
                            };
                            // an older chamfer that ends level with the tab's underside, short of the
                            // tab: Sample refuses what Prove builds, whatever this route does
                            let level = old == Kind::Chamfer && gap > 0.0 && thick == OLD;
                            if level && proofs == Proofs::Sample && size <= OLD {
                                continue;
                            }
                            // wider than the side, with some of the side's far edge below the older
                            // blend's end beside the corner: that edge is to be kept, which this
                            // route does not do
                            if old == Kind::Round && part.keeps_far_edge(size) {
                                all.extend(built(part, new, size, proofs));
                                continue;
                            }
                            all.extend(fault(part, new, size, proofs));
                        }
                    }
                }
            }
        }
    }
    all
}

#[test]
fn the_issues_volume() {
    let part = Part {
        old: Kind::Round,
        made: Made::Blended,
        gap: 0.0,
        thick: 2.0,
    };
    assert!((part.truth(Kind::Round, 2.0) - 23500.752).abs() < 5e-4);
    none(
        &[fault(part, Kind::Round, 2.0, Proofs::Prove)]
            .into_iter()
            .flatten()
            .collect::<Vec<_>>(),
    );
}

#[test]
fn a_corner_at_an_older_rounds_end_is_blended() {
    none(&over(
        &[Made::Blended],
        &GAPS,
        &[1.0, 1.5, 1.8, 2.0, 2.2],
        [&[Kind::Round], &[Kind::Round, Kind::Chamfer]],
    ));
}

#[test]
fn a_part_drawn_with_the_round_is_blended_alike() {
    none(&over(
        &[Made::Drawn, Made::Spline],
        &[0.0, 2e-5, 0.1],
        &[1.5, 2.0],
        [&[Kind::Round], &[Kind::Round, Kind::Chamfer]],
    ));
}

/// An older chamfer in the round's place, a flat end: the same rule.
#[test]
fn a_corner_at_an_older_chamfers_end_is_blended() {
    none(&over(
        &[Made::Blended, Made::Drawn],
        &[0.0, 0.1],
        &[1.5, 2.0, 2.2],
        [&[Kind::Chamfer], &[Kind::Round, Kind::Chamfer]],
    ));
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
    for (gap, thick) in [(0.0, 2.0), (0.1, 1.0)] {
        let part = Part {
            old: Kind::Round,
            made: Made::Blended,
            gap,
            thick,
        };
        let body = part.body();
        let ask = Kind::Round.ask(vec![part.pick(&body)], 2.0);
        paid_and_stopped(&body, &ask, part.truth(Kind::Round, 2.0));
    }
}
