// Written for solidcorex. Apache-2.0.
//! A rail's end whose search did not finish, through the whole blend: it is declined by name
//! ([`GeomError::EndUnread`](crate::GeomError::EndUnread)), and no body is given that runs on past the end.
//!
//! No part is known whose search ends so by itself, so the tests cut it short: where a place is found, the search
//! for the first one says that it was not told. Nor is one known any more whose two rounds end beside each other at a
//! bore between them, so one of the two is moved.

use core::sync::atomic::{AtomicU32, AtomicUsize, Ordering};
use std::sync::{Mutex, PoisonError};

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use crate::{BlendAsk, Chamfer, InsertError, Size};

/// The one blend a test watches, known by its stop, so that no other test's blend beside it is touched.
struct Watched {
    /// Where that stop stands; 0 for none.
    stop: AtomicUsize,
    /// How often the place watched was come to.
    times: AtomicU32,
}

impl Watched {
    const fn new() -> Self {
        Self {
            stop: AtomicUsize::new(0),
            times: AtomicU32::new(0),
        }
    }

    /// Whether `stop` is the one watched: counted.
    fn comes(&self, stop: &Stop) -> bool {
        let own = self.stop.load(Ordering::SeqCst) == core::ptr::from_ref(stop).addr();
        if own {
            self.times.fetch_add(1, Ordering::SeqCst);
        }
        own
    }

    /// What `f` gives while the blends of `stop` are watched, and how often the place was come to.
    fn during<T>(&self, stop: &Stop, f: impl FnOnce() -> T) -> (T, u32) {
        self.times.store(0, Ordering::SeqCst);
        self.stop
            .store(core::ptr::from_ref(stop).addr(), Ordering::SeqCst);
        let got = f();
        self.stop.store(0, Ordering::SeqCst);
        (got, self.times.load(Ordering::SeqCst))
    }
}

/// The blend whose search for a rail's first end is cut short; one test uses it.
static CUT: Watched = Watched::new();
/// The blend one of whose passes has an end whose place is not told ([`with_unread_pass`]).
static PASS: Watched = Watched::new();
/// Which pass of it, counted from 0.
static UNREAD: AtomicU32 = AtomicU32::new(u32::MAX);
/// Held while [`PASS`] is in use: several tests use it.
static USED: Mutex<()> = Mutex::new(());

/// What `f` gives while pass `unread` of the blends of `stop`, in the order they are made, has an end whose
/// place is not told, and how many passes were made.
pub(crate) fn with_unread_pass<T>(
    stop: &Stop,
    unread: Option<u32>,
    f: impl FnOnce() -> T,
) -> (T, u32) {
    let _used = USED.lock().unwrap_or_else(PoisonError::into_inner);
    UNREAD.store(unread.unwrap_or(u32::MAX), Ordering::SeqCst);
    PASS.during(stop, f)
}

/// What a blend's pass gave, `made`, or where it is the one [`with_unread_pass`] names an end whose place was
/// not told: the start of its plan's first edge.
pub(crate) fn unread_pass<T>(
    made: Result<T, InsertError>,
    body: &Brep,
    plan: &crate::Plan,
    stop: &Stop,
) -> Result<T, InsertError> {
    if !PASS.comes(stop) || PASS.times.load(Ordering::SeqCst) - 1 != UNREAD.load(Ordering::SeqCst) {
        return made;
    }
    let edge = plan.chains()[0].chain().links()[0].lead();
    let on = body.edge(edge).unwrap();
    Err(InsertError::Geom {
        chain: 0,
        cause: crate::GeomError::EndUnread {
            edge,
            face: on.fins().next().unwrap().face,
            end: on.start().id(),
        },
    })
}

/// The blend whose readings of a support for being flat are counted; one test uses it.
static FLAT: Watched = Watched::new();

/// The blend whose rails that end at a crown at their start do so [`BESIDE`] off it; one test uses it.
static OFF: Watched = Watched::new();
/// In mm.
const BESIDE: f64 = 5e-8;
/// How long the foot is over one unit of its rail's parameter in that blend, in mm.
const FOOT: f64 = 42.0;

/// Where a rail that ends at a crown at `t` is taken to end, at its start where `end` is 0, in the blend of `stop`.
pub(crate) fn beside(t: f64, end: usize, stop: &Stop) -> f64 {
    if end == 0 && OFF.comes(stop) {
        t + BESIDE / FOOT
    } else {
        t
    }
}

/// Whether the search for the first end is cut short in the blend of `stop`.
pub(crate) fn cut_short(stop: &Stop) -> bool {
    CUT.comes(stop)
}

/// A support was asked whether it is flat in the blend of `stop`.
pub(crate) fn note_flat_read(stop: &Stop) {
    FLAT.comes(stop);
}

const LONG: f64 = 64.0;
const HIGH: f64 = 22.0;

/// A plate whose top edge along `y = 0` ends at a side 1 long that turns in, falls away by 3.4e-5 behind its first
/// crown and goes deeper after it; or its mirror image, its edges run the other way.
fn plate(mirrored: bool, nets: bool) -> Brep {
    let p = |x: f64, y: f64| Point2::new(if mirrored { -x } else { x }, y);
    let side = [0.0, 1.75, 0.5, 1.25, 1.0];
    let side: Vec<_> = (0_u8..)
        .zip(side)
        .map(|(i, y)| (0.25 * f64::from(i), y))
        .map(|(t, y)| p(LONG + t, y - 0.002 * t))
        .collect();
    let corners = [
        p(LONG + 1.0, 0.998),
        p(90.0, 0.998),
        p(90.0, 36.0),
        p(0.0, 36.0),
        p(0.0, 0.0),
        p(LONG, 0.0),
    ];
    let mut outline = vec![if mirrored {
        Segment::bezier(&side.iter().rev().copied().collect::<Vec<_>>()).unwrap()
    } else {
        Segment::bezier(&side).unwrap()
    }];
    let lines = corners.windows(2).map(|w| (w[0], w[1]));
    if mirrored {
        outline.extend(lines.rev().map(|(a, b)| Segment::line(b, a)));
    } else {
        outline.extend(lines.map(|(a, b)| Segment::line(a, b)));
    }
    made_of(outline, nets)
}

/// The prism of `outline`, every face of it a net where `nets`.
fn made_of(outline: Vec<Segment>, nets: bool) -> Brep {
    let doc = Document::default();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(HIGH));
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = extrude(&region, &Frame::WORLD, span, &mut cx).unwrap().body;
    if nets {
        scx_bodyq::nurbs_twin(&body, &[]).unwrap().body
    } else {
        body
    }
}

/// The edge along `y = 0` on the top.
fn front(b: &Brep, mirrored: bool) -> EdgeId {
    let x = if mirrored { -0.5 * LONG } else { 0.5 * LONG };
    crate::corner::missed_side_halts::nearest(b, Point3::new(x, 0.0, HIGH))
}

fn asked(edge: EdgeId, size: f64, chamfer: bool) -> BlendAsk {
    let mm = Length::from_mm(size);
    let (size, section) = if chamfer {
        (Size::Chamfer(Chamfer::Equal(mm)), Section::Chord)
    } else {
        (Size::Radius(mm), Section::Circle)
    };
    BlendAsk {
        edges: vec![edge],
        size,
        section,
    }
}

/// The blend of the whole call, what it says where it gives no body.
fn blended(b: &Brep, ask: &BlendAsk, proofs: Proofs, stop: &Stop) -> Result<Brep, &'static str> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    crate::blend(b, core::slice::from_ref(ask), &mut cx)
        .map(|made| made.done.body)
        .map_err(|e| match &e {
            InsertError::Geom { cause, .. } => cause.name(),
            e => e.name(),
        })
}

/// A round whose rail crosses the side again behind the crown (1.04), one whose rail passes it (2.4) and a chamfer:
/// each builds, and each is declined by name where the search for its end is cut short, on planes and on spline
/// copies, the side run either way, in either proof mode.
#[test]
fn an_end_whose_search_did_not_finish_declines_the_blend() {
    let mut wrong = Vec::new();
    for (mirrored, nets) in [(false, false), (true, false), (false, true), (true, true)] {
        let b = plate(mirrored, nets);
        let edge = front(&b, mirrored);
        for (size, chamfer) in [(1.04, false), (2.4, false), (2.4, true)] {
            let ask = asked(edge, size, chamfer);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let stop = Stop::new();
                let what = format!("{mirrored} {nets} {size} {chamfer} {proofs:?}");
                if let Err(e) = blended(&b, &ask, proofs, &stop) {
                    wrong.push(format!("{what}: {e}"));
                }
                let (got, cut) = CUT.during(&stop, || blended(&b, &ask, proofs, &stop).map(|_| ()));
                if cut == 0 || got != Err("geom_end_unread") {
                    wrong.push(format!("{what}: cut short {cut} times: {got:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A ledge's edge with a bore and the concave edge of the ledge and the wall behind it, rounded in two passes, the
/// second refused at first and made on the part with its two end faces in one plane joined: whichever pass has an end
/// whose place is not told, the blend is declined for it by the part's own names, and no pass is made after it.
#[test]
fn no_pass_is_made_after_one_with_an_unread_end() {
    let p = Point2::new;
    let corners = [
        p(0.0, 0.0),
        p(-24.0, 0.0),
        p(-24.0, 12.0),
        p(-30.0, 12.0),
        p(-30.0, -20.0),
        p(6.0, -20.0),
        p(6.0, 12.0),
        p(0.0, 12.0),
        p(0.0, 0.0),
    ];
    let mut outline = vec![Segment::arc(
        p(-12.0, 0.0),
        corners[0],
        corners[1],
        scx_planar::Sense::Reversed,
    )];
    outline.extend(corners[1..].windows(2).map(|w| Segment::line(w[0], w[1])));
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let mm = Length::from_mm;
    let on = Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let whole = extrude(&region, &on, Span::new(mm(-18.0), mm(9.0)), &mut cx).unwrap();
    let at = Frame::new(Point3::new(-40.0, -20.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let front = scx_make::block(&at, [60.0, 20.0, 30.0].map(mm), &mut cx).unwrap();
    let cut = scx_boolean::BooleanOp::Subtract;
    let b = scx_boolean::boolean(&whole.body, &front.body, cut, &mut cx)
        .unwrap()
        .body;
    let near = |x, y| crate::corner::missed_side_halts::nearest(&b, Point3::new(x, y, 0.0));
    let ask = BlendAsk {
        edges: vec![near(0.0, -4.5), near(3.0, 0.0)],
        size: Size::Radius(mm(0.5)),
        section: Section::Circle,
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let run = |unread| {
            let stop = Stop::new();
            with_unread_pass(&stop, unread, || {
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                crate::blend(&b, core::slice::from_ref(&ask), &mut cx).map(|_| ())
            })
        };
        let (got, passes) = run(None);
        assert_eq!(got, Ok(()));
        // the ledge's round, the wall's refused, and the wall's again on the part joined
        assert_eq!(passes, 3, "{proofs:?}");
        for k in 0..passes {
            let (got, came) = run(Some(k));
            let Err(InsertError::Geom {
                chain,
                cause: crate::GeomError::EndUnread { edge, face, end },
            }) = got
            else {
                panic!("{proofs:?} {k}: {got:?}");
            };
            assert_eq!(came, k + 1, "{proofs:?}");
            assert_eq!(edge, ask.edges[usize::from(k > 0)], "{proofs:?} {k}");
            assert!(chain < 2 && b.face(face).is_some() && b.vertex(end).is_some());
        }
    }
}

/// The walls of a round are read for being flat only where its rail's end has to be capped: never on a box, its
/// faces written as nets, nor on planes, and once each at a crown.
#[test]
fn a_blend_s_walls_are_read_for_being_flat_only_at_a_cap() {
    let p = Point2::new;
    let corners = [
        p(0.0, 0.0),
        p(LONG, 0.0),
        p(LONG, 36.0),
        p(0.0, 36.0),
        p(0.0, 0.0),
    ];
    let outline: Vec<_> = corners
        .windows(2)
        .map(|w| Segment::line(w[0], w[1]))
        .collect();
    let reads = |b: &Brep| {
        let stop = Stop::new();
        let ask = asked(front(b, false), 2.4, false);
        let (made, times) = FLAT.during(&stop, || blended(b, &ask, Proofs::Sample, &stop));
        assert!(made.is_ok(), "{:?}", made.err());
        times
    };
    assert_eq!(reads(&made_of(outline.clone(), false)), 0);
    assert_eq!(reads(&made_of(outline, true)), 0);
    assert_eq!(reads(&plate(false, false)), 0);
    assert_eq!(reads(&plate(false, true)), 2);
}

/// Whether a net is flat is paid for by its points, its exact cost is enough, one less ends as a spent budget, and a
/// stop ends as a stop with nothing charged.
#[test]
fn a_wall_read_for_being_flat_is_paid_for_and_stops() {
    use crate::GeomError;
    use crate::flat_end::is_flat_paid;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let at = f64::from;
    let costs = [1024_u32, 4096].map(|n| {
        let knots = [0.0].into_iter().chain((0..=n).map(at)).chain([at(n)]);
        let ku = KnotVector::new(1, knots.collect()).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = (0..=n).flat_map(|i| [[at(i), 0.0, 0.0], [at(i), 1.0, 0.0]]);
        let net = Net::new(n as usize + 1, 2, points.collect()).unwrap();
        let s = scx_surface::Surface::from(NurbsSurface::new(ku, kv, net, None).unwrap());
        let ask = |budget: &mut Budget, stop: &Stop| is_flat_paid(&s, 1e-5, budget, stop);
        let mut all = Budget::unlimited();
        assert_eq!(ask(&mut all, &Stop::new()), Ok(true));
        let cost = all.used();
        assert_eq!(ask(&mut Budget::new(cost), &Stop::new()), Ok(true));
        for short in [0, 1, 100, cost / 2, cost - 1] {
            let got = ask(&mut Budget::new(short), &Stop::new());
            assert!(matches!(got, Err(GeomError::Exhausted(_))), "{n} {short}");
        }
        let (stop, mut budget) = (Stop::new(), Budget::unlimited());
        stop.set();
        assert_eq!(ask(&mut budget, &stop), Err(GeomError::Stopped));
        assert_eq!(budget.used(), 0);
        cost
    });
    assert!(
        (3 * costs[0]..=4 * costs[0]).contains(&costs[1]),
        "{costs:?}"
    );
}

/// A control for what is stated of two rounds that meet on one section. Each finds the crown of the bore between
/// them by itself, and both find it so well now that there is nothing to state, so one of them is made to end 5e-8
/// beside it here: the section's use on the second round states no less than it stands off by, more than rounding, and
/// the volume is within what it states, far from the origin too.
#[test]
fn two_rounds_that_end_beside_each_other_state_their_gap() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::{EdgeShape, UseGeom};
    use scx_num::math::Affine;
    use scx_surface::Surface;

    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let block = |from: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
        let at = Point3::new(from[0], from[1], from[2]);
        let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&frame, size.map(Length::from_mm), cx)
            .unwrap()
            .body
    };
    // a shelf at z = 12 before a wall at x = 25, and a bore of radius 3, 30 degrees off upright, whose mouth on the
    // shelf reaches 1.35 past the foot at y = 20; a chip in it, without which the two rounds are one
    let whole = block([0.0; 3], [60.0, 40.0, 30.0], &mut cx);
    let notch = block([25.0, -1.0, 12.0], [36.0, 42.0, 19.0], &mut cx);
    let chip = block([25.0, 19.5, 12.0], [0.1, 1.0, 0.1], &mut cx);
    let (s, c) = (0.5, 0.75_f64.sqrt());
    let base = Point3::new(25.0 - 3.0 / c + 1.35 - 24.0 * s / c, 20.0, 36.0);
    let along = Frame::new(base, Vec3::new(s, 0.0, -c), Vec3::new(-c, 0.0, -s)).unwrap();
    let (r, h) = (Length::from_mm(3.0), Length::from_mm(75.0));
    let bore = scx_make::cylinder(&along, r, h, &mut cx).unwrap().body;
    let mut join = |a: &Brep, b: &Brep, op| boolean(a, b, op, &mut cx).unwrap().body;
    let step = join(&whole, &notch, BooleanOp::Subtract);
    let bored = join(&step, &bore, BooleanOp::Subtract);
    let part = join(&bored, &chip, BooleanOp::Union);

    let foot = |y| crate::corner::missed_side_halts::nearest(&part, Point3::new(25.0, y, 12.0));
    let ask = BlendAsk {
        edges: vec![foot(8.0), foot(32.0)],
        size: Size::Radius(Length::from_mm(1.5)),
        section: Section::Circle,
    };
    // how far each use of an edge at the bore's middle stands off it, and what it states
    let gaps = |b: &Brep| {
        let mut got = Vec::new();
        for e in b.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let at = |i: u8| interval.min() + interval.length() * f64::from(i) / 200.0;
            if (0..=200).any(|i| (curve.point(at(i)).y - 20.0).abs() > 1e-6) {
                continue;
            }
            for u in e.uses() {
                let surface = u.face().surface();
                let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                    continue;
                };
                if !matches!(surface, Surface::Cylinder(_)) {
                    continue;
                }
                let off = (0..=200)
                    .map(|i| (surface.point(pc.point(at(i))) - curve.point(at(i))).length())
                    .fold(0.0, f64::max);
                got.push((off, u.bound().map_or(0.0, |r| r.acc.length().mm())));
            }
        }
        got
    };
    let volume = |b: &Brep| {
        let accuracy = scx_mass::RelAccuracy::new(1e-12).unwrap();
        let mut budget = Budget::unlimited();
        scx_mass::volume(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new()).unwrap()
    };
    let plain = blended(&part, &ask, Proofs::Prove, &stop).unwrap();
    assert!(
        gaps(&plain).iter().all(|(off, _)| *off < 1e-9),
        "{:?}",
        gaps(&plain)
    );
    let (made, times) = OFF.during(&stop, || blended(&part, &ask, Proofs::Prove, &stop));
    let made = made.unwrap();
    assert!(times > 0);
    let found = gaps(&made);
    assert!(
        found.iter().any(|(off, _)| *off > 0.5 * BESIDE),
        "{found:?}"
    );
    assert!(
        found
            .iter()
            .all(|(off, stated)| *off < 1e-9 || off <= stated),
        "{found:?}"
    );
    // the round's section along 40 less what the bore keeps of it on either side of its middle
    let filled = 17.468_652_861_886;
    for by in [[0.0; 3], [1000.0; 3], [-1000.0, 1000.0, 300.0]] {
        let to = Affine::translation(Vec3::new(by[0], by[1], by[2]));
        let [before, after] = [&part, &made].map(|b| {
            let mut d = b.edit();
            d.transform(&to, &doc).unwrap();
            volume(&d.finish(&doc).unwrap().0)
        });
        let off = after.value - before.value - filled;
        let stated = after.error + before.error + 64.0 * f64::EPSILON * after.value;
        // the end moved takes its own share of the section with it
        assert!(
            off.abs() <= stated + BESIDE,
            "{by:?}: {off:e}, stated {stated:e}"
        );
    }
}
