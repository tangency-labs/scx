// Written for solidcorex. Apache-2.0.
//! Pins and holes at the foot of a wall that leans, under the blend that fills the foot (rows
//! `PF8695` and `PF8696`).
//!
//! The floor is z = 0 at y < 0, the wall goes up from its foot (the x axis) at the angle `lean`
//! to the floor, through the air. A blend adds its fill, less what stands in it: a pin's part, and all
//! that is straight over a hole's mouth, whether the hole goes through the floor or a pin's top.
//! The fill's height over the floor is a closed form of the distance from the foot, so the volume
//! added is one integral over each circle.
//!
//! What went wrong: a pin with a bore through it was not kept as a pin (the fill over its top was
//! lost, and later the blend was refused);
//! and a hole that nicks the wall over it was opened a second time, square to the wall, from
//! the nick.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EdgeOverflow, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use crate::keep_features;

/// The part's length along the foot.
const LONG: f64 = 30.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The floor and the wall at `lean` (radians) to it.
fn walled(lean: f64) -> Brep {
    walled_from(0.0, lean)
}

/// [`walled`], its foot from `x` on.
fn walled_from(x: f64, lean: f64) -> Brep {
    let doc = Document::default();
    let (c, s) = (fmath::cos(lean), fmath::sin(lean));
    let corners = [
        [-25.0, -10.0],
        [25.0, -10.0],
        [25.0, 12.0 * s],
        [-12.0 * c, 12.0 * s],
        [0.0, 0.0],
        [-25.0, 0.0],
    ]
    .map(|[y, z]| Point2::new(y, z));
    let ends = corners.iter().cycle().skip(1);
    let sides = corners
        .iter()
        .zip(ends)
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(x, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    made::extrude(&region, &frame, Span::new(mm(0.0), mm(LONG)), &doc)
        .unwrap()
        .body
}

/// `body` with the upright cylinder of radius `r` about `x` along the foot, `off` from it, from
/// `low` to `high`, joined or cut.
fn with(body: &Brep, op: BooleanOp, [x, off]: [f64; 2], r: f64, [low, high]: [f64; 2]) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(
        Point3::new(x, -off, low),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tool = made::cylinder(&frame, mm(r), mm(high - low), &doc)
        .unwrap()
        .body;
    boolean(body, &tool, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn volume_of(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn foot(b: &Brep) -> EdgeId {
    edge_at(b, Point3::new(LONG / 2.0, 0.0, 0.0))
}

/// The edge whose middle is `q`.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .find(|e| matches!(e.shape(), EdgeShape::Curve { curve, interval } if (curve.point(interval.mid()) - q).length() < 0.1))
        .unwrap()
        .id()
}

/// A round of a radius or an equal chamfer.
#[derive(Clone, Copy, Debug)]
enum Fill {
    Round(f64),
    Chamfer(f64),
}

impl Fill {
    fn ask(self, b: &Brep) -> BlendAsk {
        let (size, section) = match self {
            Self::Round(r) => (Size::Radius(mm(r)), Section::Circle),
            Self::Chamfer(c) => (Size::Chamfer(Chamfer::Equal(mm(c))), Section::Chord),
        };
        BlendAsk {
            edges: vec![foot(b)],
            size,
            section,
        }
    }

    /// The area of its section at the foot of a wall at `lean`.
    fn area(self, lean: f64) -> f64 {
        match self {
            Self::Round(r) => r * r * (1.0 / fmath::tan(lean / 2.0) - (PI - lean) / 2.0),
            Self::Chamfer(c) => c * c / 2.0 * fmath::sin(lean),
        }
    }

    /// How much of the height from the floor up to `cap` it fills at `d` from the foot.
    fn height(self, lean: f64, d: f64, cap: f64) -> f64 {
        let wall = if lean < FRAC_PI_2 {
            d * fmath::tan(lean)
        } else {
            f64::INFINITY
        };
        match self {
            Self::Chamfer(c) => {
                let lid = fmath::sin(lean) * (c - d) / (1.0 - fmath::cos(lean));
                lid.min(wall).min(cap).max(0.0)
            }
            Self::Round(r) => {
                let reach = r / fmath::tan(lean / 2.0);
                if d >= reach {
                    return 0.0;
                }
                let half = r * r - (reach - d) * (reach - d);
                // under the wall past the ball
                if half <= 0.0 {
                    return wall.min(cap);
                }
                let half = half.sqrt();
                let under = (r - half).min(wall).min(cap);
                // over the ball, up to a wall that leans over it, as far as the ball touches the wall
                let over = if d < reach * fmath::cos(lean) {
                    (wall.min(cap) - (r + half)).max(0.0)
                } else {
                    0.0
                };
                under + over
            }
        }
    }

    /// Its volume up to `cap` over the disc of radius `r`, `off` from the foot.
    fn over(self, lean: f64, off: f64, r: f64, cap: f64) -> f64 {
        let n = 20_000_u32;
        let step = PI / f64::from(n);
        (0..n)
            .map(|i| {
                let a = step * (f64::from(i) + 0.5);
                let w = r * fmath::sin(a);
                2.0 * w * w * step * self.height(lean, off - r * fmath::cos(a), cap)
            })
            .sum()
    }
}

/// What `fill` adds to `body` in the mode `proofs`: one solid that checks clean.
fn adds(body: &Brep, fill: Fill, proofs: Proofs) -> Result<f64, String> {
    adds_under(body, &fill.ask(body), EdgeOverflow::KeepEdges, proofs)
}

/// [`adds`] for an ask and either rule for a face's far edge.
fn adds_under(
    body: &Brep,
    ask: &BlendAsk,
    edge_overflow: EdgeOverflow,
    proofs: Proofs,
) -> Result<f64, String> {
    let opts = BlendOptions {
        edge_overflow,
        ..BlendOptions::default()
    };
    let settings = Settings::new().with_proofs(proofs);
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(body, core::slice::from_ref(ask), &opts, cx)
        .map_err(|e| format!("{e:?}"))?
        .done
        .body;
    let report = scx_check::check(&out, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    let solids = out.regions().filter(|r| r.is_solid()).count();
    if report.class != Class::Solid || solids != 1 {
        return Err(format!("{solids} solids, {report:?}"));
    }
    Ok(volume_of(&out) - volume_of(body))
}

/// How far an added volume may lie from its integral: the rule's own error over a rim, where the
/// height turns, is about 1e-8.
const NEAR: f64 = 2e-7;

/// Holds each named body to what `fill` should add to it, in both modes, its
/// round walls as they are and as NURBS (a floor or a wall in NURBS is no plane to
/// `keep_features`, which refuses there).
fn hold(cases: &[(String, Brep, Fill, f64)]) {
    hold_as(cases, true);
}

/// [`hold`], `twins` or without them.
fn hold_as(cases: &[(String, Brep, Fill, f64)], twins: bool) {
    let mut wrong = Vec::new();
    for (name, body, fill, want) in cases {
        let flat: Vec<_> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .map(scx_brep::Face::id)
            .collect();
        let twin = scx_bodyq::nurbs_twin(body, &flat).unwrap().body;
        for (kind, body) in [("", body), (" in NURBS", &twin)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                // a twin is held in the mode the lab runs, for the time it takes
                if !kind.is_empty() && (proofs == Proofs::Prove || !twins) {
                    continue;
                }
                match adds(body, *fill, proofs) {
                    Ok(v) if (v - want).abs() < NEAR => {}
                    Ok(v) => wrong.push(format!(
                        "{name}{kind}, {fill:?}, {proofs:?}: adds {v}, not {want}"
                    )),
                    Err(e) => wrong.push(format!(
                        "{name}{kind}, {fill:?}, {proofs:?}: {}",
                        &e[..e.len().min(300)]
                    )),
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// A wall leaning back from the floor, 12 up for 4.8 across.
fn back() -> f64 {
    PI - fmath::atan2(12.0, 4.8)
}

/// Where the pin stands: along the foot, and off it.
const PIN: [f64; 2] = [8.7405, 1.8487];
const PIN_R: f64 = 0.628;

/// The floor with the pin `high` on it and `bores` in its top (off its middle along the foot, of
/// a radius, down to a height), and what `fill` adds.
fn pinned(fill: Fill, high: f64, bores: &[(f64, f64, f64)]) -> (Brep, f64) {
    let lean = back();
    let mut body = with(&walled(lean), BooleanOp::Union, PIN, PIN_R, [-1.0, high]);
    let mut want = fill.area(lean) * LONG - fill.over(lean, PIN[1], PIN_R, high);
    for &(x, r, low) in bores {
        body = with(
            &body,
            BooleanOp::Subtract,
            [PIN[0] + x, PIN[1]],
            r,
            [low, high + 1.0],
        );
        want -= fill.over(lean, PIN[1], r, f64::INFINITY) - fill.over(lean, PIN[1], r, high);
    }
    (body, want)
}

/// Two bores either side of a pin's middle, down to `low`.
fn two(low: f64) -> Vec<(f64, f64, f64)> {
    vec![(-0.314, 0.1884, low), (0.314, 0.1884, low)]
}

/// The round covers a pin with bores in its top, and leaves the bores open (row `PF8695`), from a pin
/// all but level with the floor to one that stands out of the fill.
#[test]
fn a_bored_pin_stands_in_the_fill_with_its_bores_open() {
    let mut cases = Vec::new();
    for (high, bores) in [
        (0.0544, vec![]),
        (0.02, two(-11.0)),
        (0.0544, two(-11.0)),
        (0.0544, vec![(0.1, 0.3, -11.0)]),
        (1.0, two(-11.0)),
    ] {
        let fill = Fill::Round(3.672);
        let (body, want) = pinned(fill, high, &bores);
        let name = format!("pin {high}, {} bores", bores.len());
        cases.push((name, body, fill, want));
    }
    hold(&cases);
}

/// The same for bores that end over the floor and under it, and for a chamfer.
#[test]
fn a_pin_s_blind_bores_stay_open_in_the_fill() {
    let mut cases = Vec::new();
    for (fill, high, low) in [
        (Fill::Round(3.672), 0.0544, -3.0),
        (Fill::Round(3.672), 0.2, 0.1),
        (Fill::Chamfer(2.6), 0.0544, -11.0),
        (Fill::Chamfer(2.6), 0.2, 0.1),
    ] {
        let (body, want) = pinned(fill, high, &two(low));
        cases.push((format!("pin {high}, bores to {low}"), body, fill, want));
    }
    hold(&cases);
}

/// The part the row was found on: a floor and a wall 40 long on a slab 10 thick, a pin joined to it
/// from below the floor, and two bores cut through all, one after the other. The round adds
/// 44.11619 whichever rule a face's far edge takes, and with the wall's top edge rounded first,
/// far from it.
///
/// The application's tests of this part (#38336, #38410) ask for 44.07919, the fill less its whole
/// column over the pin. That leaves a pit in the round down to the pin's top. A concave round only adds
/// material and the pin is part of the body, so where the fill covers the pin the two are one: only the bores,
/// which are open, take fill away (docs/12 `carried-fill-pit-over-a-boss`).
#[test]
fn the_fill_over_a_bored_pin_s_top_is_not_lost() {
    let doc = Document::default();
    let corners = [
        [-30.0, 0.0],
        [0.0, 0.0],
        [0.0, 22.0],
        [-5.2, 22.0],
        [-10.0, 10.0],
        [-30.0, 10.0],
    ]
    .map(|[y, z]| Point2::new(y, z));
    let ends = corners.iter().cycle().skip(1);
    let sides = corners
        .iter()
        .zip(ends)
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let mut body = made::extrude(&region, &frame, Span::new(mm(0.0), mm(40.0)), &doc)
        .unwrap()
        .body;
    let at = |x: f64| [x, 11.8487];
    body = with(&body, BooleanOp::Union, at(8.7405), PIN_R, [9.0, 10.0544]);
    for x in [8.4265, 9.0545] {
        body = with(&body, BooleanOp::Subtract, at(x), 0.1884, [-5.0, 60.0]);
    }
    let round = |b: &Brep, [y, z]: [f64; 2], r: f64| BlendAsk {
        edges: vec![edge_at(b, Point3::new(20.0, y, z))],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let topped = blend_with(
        &body,
        &[round(&body, [-5.2, 22.0], 3.0)],
        &BlendOptions::default(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .done
    .body;
    for (name, body) in [("sharp", &body), ("round", &topped)] {
        let ask = round(body, [-10.0, 10.0], 3.672);
        for overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let v = adds_under(body, &ask, overflow, proofs);
                assert!(
                    v.as_ref().is_ok_and(|v| (v - 44.116_190_6).abs() < 1e-6),
                    "a {name} top, {overflow:?} {proofs:?}: {v:?}"
                );
            }
        }
    }
}

/// A hole beside the pin, and one through the pin that is wider at its top: open both, the shoulder
/// under the fill too.
#[test]
fn a_stepped_bore_and_a_hole_beside_the_pin_stay_open() {
    let lean = back();
    let mut cases = Vec::new();
    for fill in [Fill::Round(3.672), Fill::Chamfer(2.6)] {
        {
            let high = 0.0544;
            let (body, want) = pinned(fill, high, &[(0.0, 0.2, -11.0)]);
            let beside = [PIN[0] + 2.0, PIN[1]];
            let two = with(&body, BooleanOp::Subtract, beside, 0.3, [-11.0, high + 1.0]);
            let less = fill.over(lean, PIN[1], 0.3, f64::INFINITY);
            cases.push((format!("a hole beside, pin {high}"), two, fill, want - less));
            let step = with(&body, BooleanOp::Subtract, PIN, 0.4, [-0.3, high + 1.0]);
            let ring = |cap| fill.over(lean, PIN[1], 0.4, cap) - fill.over(lean, PIN[1], 0.2, cap);
            let want = want - ring(f64::INFINITY) + ring(high);
            cases.push((format!("a stepped bore, pin {high}"), step, fill, want));
        }
    }
    // a stepped bore of NURBS walls is not told to stay in its mouth's prism, and is refused
    hold_as(&cases, false);
}

/// A hole through the floor under a wall that leans over it at 50 degrees, near enough to
/// cut into the wall too: the fill is open straight over the hole and nowhere else (row `PF8696`).
/// The nick in the wall is a mouth of its own, whose prism square to the wall took fill on
/// the hole's far side.
#[test]
fn a_hole_that_nicks_the_wall_over_it_is_opened_once() {
    let lean = 50.0 * PI / 180.0;
    let bare = walled(lean);
    let mut cases = Vec::new();
    let (cut, round) = (Fill::Chamfer(2.0), Fill::Round(0.95));
    for (fill, off, r, low, high) in [
        (cut, 1.25, 0.5, -11.0, 1.0),
        // blind in the floor
        (cut, 1.25, 0.5, -4.0, 1.0),
        // on into the wall, the nick's mouth whole
        (cut, 1.25, 0.5, -11.0, 4.0),
        // clear of the wall
        (cut, 1.6, 0.5, -11.0, 1.0),
        (round, 1.25, 0.5, -11.0, 1.0),
        // the nick's mouth across the line the round ends on
        (round, 1.25, 0.5, -11.0, 4.0),
        (round, 0.8, 0.5, -11.0, 1.0),
    ] {
        let body = with(&bare, BooleanOp::Subtract, [12.0, off], r, [low, high]);
        let want = fill.area(lean) * LONG - fill.over(lean, off, r, f64::INFINITY);
        let name = format!("a hole r {r}, {off} off, from {low} to {high}");
        cases.push((name, body, fill, want));
    }
    hold(&cases);
    let first = Fill::Chamfer(2.0).area(lean) * LONG
        - Fill::Chamfer(2.0).over(lean, 1.25, 0.5, f64::INFINITY);
    assert!((first - 45.026_188_5).abs() < 1e-6, "{first}");
}

/// The same for a square hole, whose nick in the wall has only straight sides.
#[test]
fn a_square_hole_that_nicks_the_wall_is_opened_once() {
    let lean = 50.0 * PI / 180.0;
    let fill = Fill::Chamfer(2.0);
    let doc = Document::default();
    let mut cases = Vec::new();
    for top in [1.0, 4.0] {
        let place = Frame::new(
            Point3::new(12.0, -1.7, -11.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let tool = made::block(&place, [0.8, 1.0, 11.0 + top].map(mm), &doc)
            .unwrap()
            .body;
        let body = boolean(
            &walled(lean),
            &tool,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        // the fill's section from 0.7 to 1.7 off the foot, straight either side of where the lid
        // meets the wall
        let n = 100_000_u32;
        let part: f64 = (0..n)
            .map(|i| {
                fill.height(
                    lean,
                    0.7 + (f64::from(i) + 0.5) / f64::from(n),
                    f64::INFINITY,
                )
            })
            .sum::<f64>()
            / f64::from(n);
        let want = fill.area(lean) * LONG - 0.8 * part;
        cases.push((format!("a square hole up to {top}"), body, fill, want));
    }
    hold(&cases);
}

/// `body` with a round pocket of radius `r`, `deep` into the wall that leans at `lean`, its middle
/// `up` along the wall from the foot.
fn pocketed(body: &Brep, lean: f64, [x, up]: [f64; 2], r: f64, deep: f64) -> Brep {
    let doc = Document::default();
    let (c, s) = (fmath::cos(lean), fmath::sin(lean));
    // from the air, 0.5 off the wall, square into it
    let into = Vec3::new(0.0, s, c);
    let mouth = Point3::new(x, -up * c, up * s);
    let frame = Frame::new(mouth - into * 0.5, into, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let tool = made::cylinder(&frame, mm(r), mm(deep + 0.5), &doc)
        .unwrap()
        .body;
    boolean(
        body,
        &tool,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// Three blind holes in a row, each mouth in the next one's prism and the first not in the last's:
/// on the floor 4 from the foot, on the wall 2, on the floor 1. The middle one is opened by the
/// last, so its prism is not built and the first keeps its own. Cut in every order.
#[test]
fn a_hole_whose_opener_is_itself_opened_keeps_its_own_prism() {
    let lean = PI / 3.0;
    let fill = Fill::Chamfer(6.0);
    let cut = |b: &Brep, which: usize| match which {
        0 => with(b, BooleanOp::Subtract, [12.0, 4.0], 0.2, [-1.0, 0.5]),
        1 => pocketed(b, lean, [12.0, 2.0], 0.3, 0.5),
        _ => with(b, BooleanOp::Subtract, [12.0, 1.0], 0.4, [-1.0, 0.5]),
    };
    // the fill's height is straight over each hole: sqrt(3) (6 - 4) and sqrt(3) 1
    let holes = 3.0_f64.sqrt() * PI * (2.0 * 0.2 * 0.2 + 0.4 * 0.4);
    let want = fill.area(lean) * LONG - holes;
    let cases: Vec<_> = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ]
    .into_iter()
    .map(|order| {
        let body = order.iter().fold(walled(lean), |b, &i| cut(&b, i));
        (format!("cut in the order {order:?}"), body, fill, want)
    })
    .collect();
    hold(&cases);
}

/// One request over two solids: the foot whose hole nicks the wall, opened by the hole's prism, and a
/// step whose hole widens by a hair. What the deletion filled of the second goes before the
/// prisms and of the first after them: alone, each was refused at the other's time.
#[test]
fn a_nick_and_a_hole_that_widens_by_a_hair_in_one_request() {
    let lean = 50.0 * PI / 180.0;
    let doc = Document::default();
    let (nicked, r) = (Fill::Round(0.95), 3.0);
    let far = 100.0;
    let foot = walled_from(far, lean);
    let foot = with(
        &foot,
        BooleanOp::Subtract,
        [far + 12.0, 1.25],
        0.5,
        [-11.0, 4.0],
    );
    let step = keep_features::hole_widening_by_a_hair(1.0);
    let body = boolean(&foot, &step, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let ask = |at: Point3, r: f64| BlendAsk {
        edges: vec![edge_at(&body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [
        ask(Point3::new(far + LONG / 2.0, 0.0, 0.0), 0.95),
        ask(Point3::new(20.0, 10.0, 20.0), r),
    ];
    let want = nicked.area(lean) * LONG - nicked.over(lean, 1.25, 0.5, f64::INFINITY)
        + 40.0 * keep_features::spandrel(r)
        - keep_features::fill_over_disc();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = blend_with(&body, &asks, &BlendOptions::default(), cx)
            .unwrap()
            .done
            .body;
        let report = scx_check::check(&out, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{proofs:?}: {report:?}");
        let added = volume_of(&out) - volume_of(&body);
        // the step's integral reads its hole as a cylinder of 0.5 (its own test's 5e-5)
        assert!(
            (added - want).abs() < 5e-5,
            "{proofs:?}: {added}, not {want}"
        );
    }
}

/// The same row with a bore for its last two: up through the floor and on into the wall, where
/// its other mouth lies as the middle hole does. That mouth is opened by the bore's one prism, so it
/// opens nothing, and the first hole keeps its own; also with a chamber wider than the bore in the
/// wall, which goes out past that prism.
#[test]
fn a_bore_s_other_mouth_opens_no_hole() {
    let lean = PI / 3.0;
    let fill = Fill::Chamfer(6.0);
    let holes = 3.0_f64.sqrt() * PI * (2.0 * 0.2 * 0.2 + 0.4 * 0.4);
    let want = fill.area(lean) * LONG - holes;
    let mut cases = Vec::new();
    for first in [true, false] {
        for chamber in [false, true] {
            let small = |b: &Brep| with(b, BooleanOp::Subtract, [12.0, 4.0], 0.2, [-1.0, 0.5]);
            let bored = |b: &Brep| {
                let b = with(b, BooleanOp::Subtract, [12.0, 1.0], 0.4, [-11.0, 6.0]);
                if chamber {
                    with(&b, BooleanOp::Subtract, [12.0, 1.0], 0.7, [4.0, 5.0])
                } else {
                    b
                }
            };
            let bare = walled(lean);
            let body = if first {
                bored(&small(&bare))
            } else {
                small(&bored(&bare))
            };
            let name = format!("the small hole first {first}, a chamber {chamber}");
            cases.push((name, body, fill, want));
        }
    }
    hold(&cases);
}
