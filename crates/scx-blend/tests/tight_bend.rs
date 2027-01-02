// Written for solidcorex. Apache-2.0.
//! A rim rounded larger than its tightest bend (row `PF11513`; beyond the pin, which refuses the
//! size): the ball of the bend's own radius rolls on down the crease of the two rounds beside it, the
//! law of a corner rounded smaller (row `PF7558`).
//!
//! The lobe is one closed Bezier curve pulled up 10: a notch of 90 degrees at its ends and three smooth
//! bends, of radius 0.775946811244 on either side of the notch, at (0.502, -1.385) and its mirror, and 0.785674201318
//! at its middle, (8.75, 8.75). The volumes are integrals outside the kernel: the outline moved in by `d` at each
//! depth, with what crosses at each bend cut away, less the ball's part along the ridge.
//! Up to the bends' radius they are the closed form of the case lab.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, EndStyle, Size, blend, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const HEIGHT: f64 = 10.0;

/// The curve of `row`'s control points cut at its middle.
fn halves(mut row: Vec<[f64; 2]>) -> [Vec<[f64; 2]>; 2] {
    let (mut before, mut after) = (vec![row[0]], vec![row[row.len() - 1]]);
    while row.len() > 1 {
        row = (row.windows(2))
            .map(|w| [0.5 * (w[0][0] + w[1][0]), 0.5 * (w[0][1] + w[1][1])])
            .collect();
        before.push(row[0]);
        after.push(row[row.len() - 1]);
    }
    after.reverse();
    [before, after]
}

/// The lobe, its wall one face or, `split` at the bend, two.
fn lobe(split: bool) -> Brep {
    let whole = vec![
        [0.0, 0.0],
        [0.0, -10.0],
        [30.0, 30.0],
        [-10.0, 0.0],
        [0.0, 0.0],
    ];
    let quarters = (halves(whole).into_iter().flat_map(halves))
        .map(|c| {
            let pts: Vec<Point2> = c.iter().map(|q| Point2::new(q[0], q[1])).collect();
            Segment::bezier(&pts).unwrap()
        })
        .collect();
    body(quarters, &[vec![false, true, !split, true]])
}

fn body(segments: Vec<Segment>, joins: &[Vec<bool>]) -> Brep {
    let doc = Document::default();
    let region = Region::new(segments, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(HEIGHT));
    let cx = &mut PlainCx::new();
    extrude_joined(&region, joins, &Frame::WORLD, span, &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// The edges that lie at height `z` whole.
fn rim(b: &Brep, z: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.3, 0.7, 1.0]
                .iter()
                .all(|t| (curve.point(interval.min() + t * interval.length()).z - z).abs() < 1e-9),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-11).unwrap();
    volume(b, to, &mut s, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// `body` with `edges` rounded `r`: its volume, checked clean; or the refusal's name.
fn rounded(body: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Result<f64, String> {
    rounded_to(body, edges, r, proofs, EndStyle::AsBefore)
}

/// [`rounded`] with the ends' style.
fn rounded_to(
    body: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    proofs: Proofs,
    ends: EndStyle,
) -> Result<f64, String> {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let opts = BlendOptions {
        ends,
        ..BlendOptions::default()
    };
    let got = blend_with(body, &asks, &opts, &mut cx).map_err(|e| format!("{e:?}"))?;
    let out = &got.done.body;
    let report = scx_check::check(out, &mut cx, Scope::Full).unwrap();
    if report.class != Class::Solid || !(report.list.is_empty() && report.undecided.is_empty()) {
        let (list, undecided) = (&report.list, &report.undecided);
        return Err(format!("{:?} {list:?} {undecided:?}", report.class));
    }
    Ok(vol(out))
}

/// Each of `of` rounded under Sample: its volume within the last number of the one before it.
fn hold(of: Vec<(String, Brep, Vec<EdgeId>, f64, f64, f64)>) {
    let mut bad = Vec::new();
    for (name, body, edges, r, expected, near) in of {
        let got = rounded(&body, edges, r, Proofs::Sample);
        match got {
            Ok(v) if (v - expected).abs() < near => {}
            Ok(v) => bad.push(format!("{name} r {r}: {v}, not {expected}")),
            Err(e) => bad.push(format!("{name} r {r}: {e}")),
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The lobe's rims, its wall one face or two, from the bend's radius up: the volume runs on
/// through it without a jump. Past the sharp notch the two rounds run on by the wall's own curve and meet on
/// the notch's mitre. At 1.2 that takes 0.0093647 more than straight on, at 1.38 0.0165476, and a mitre in
/// the place of the ball at the bends another 0.002 or so.
#[test]
fn a_rim_rounded_past_its_tightest_bend_rolls_the_bends_ball_down_the_crease() {
    let mut of = Vec::new();
    for (r, one) in [
        (0.75, 567.718_967_567),
        // past the bends beside the notch and short of the far one, and past that too
        (0.78, 567.421_259_605),
        (0.79, 567.319_555_479),
        (0.9, 566.119_625_192),
        (1.0, 564.900_526_600),
        (1.2, 562.101_515_974),
        (1.38, 559.179_553_276),
    ] {
        let near = 1e-5;
        // a wall of two faces at the ends of the sizes, and once between
        for split in [false, true] {
            if split && ![0.75, 1.2].contains(&r) {
                continue;
            }
            let b = lobe(split);
            let top = rim(&b, HEIGHT);
            of.push((format!("top, split {split}"), b, top, r, one, near));
        }
        if r == 1.2 {
            let b = lobe(true);
            let both = [rim(&b, 0.0), rim(&b, HEIGHT)].concat();
            let two = 2.0 * one - 4000.0 / 7.0;
            of.push(("both".into(), b, both, r, two, 2.0 * near));
        }
    }
    hold(of);
}

/// The notch is no tip: past it the two rounds run on into the material, by the wall's own curve, under
/// every style of the ends (issue 3695, where a tip's walls go on straight). The volume is the one
/// each lobe rounded alone and then joined gives.
#[test]
fn a_notch_keeps_its_walls_own_curve_under_every_end_style() {
    for ends in [EndStyle::Square, EndStyle::RunOn] {
        for (r, want) in [(0.75, 567.718_967_567), (1.2, 562.101_515_974)] {
            let b = lobe(true);
            let got = rounded_to(&b, rim(&b, HEIGHT), r, Proofs::Sample, ends).unwrap();
            assert!((got - want).abs() < 1e-5, "{ends:?} {r}: {got} for {want}");
        }
    }
}

/// Within a few thousandths of a bend's own radius the round's edge on the cap would turn in a
/// few microns or less: refused by name, with a size below that builds, never a folded body.
#[test]
fn a_radius_almost_a_bend_s_own_is_refused() {
    let b = lobe(false);
    for r in [0.776, 0.777, 0.784, 0.785, 0.7857, 0.786] {
        let e = rounded(&b, rim(&b, HEIGHT), r, Proofs::Sample).unwrap_err();
        assert!(e.contains("bend: Some(BendRadius)"), "r {r}: {e}");
        assert!(!e.contains("fits: 0.0,"), "r {r}: {e}");
    }
}

/// The notch's upright edge rounded with a rim: the arc that fills the notch takes the wall up to
/// 0.02 of the outline, the corner at the bend beside it from 0.033 or less on. They meet at 1.055, and from there on
/// it is refused, never a folded body.
#[test]
fn a_bend_s_corner_beside_a_rounded_notch() {
    let b = lobe(false);
    // the upright edge at the notch, not the wall's own at the far bend
    let notch = |b: &Brep| {
        let found = (b.edges()).find(|e| {
            let [q, to] = [e.start(), e.end()].map(scx_brep::Vertex::point);
            (q.z - to.z).abs() > 9.0 && q.x.abs() < 1.0
        });
        vec![found.unwrap().id()]
    };
    let edges = [rim(&b, HEIGHT), notch(&b)].concat();
    let of = [
        (0.5, 570.146_896_517),
        (0.9, 567.075_725_576),
        (1.0, 566.008_956_927),
        (1.04, 565.548_645_983),
    ];
    let mut of =
        (of.map(|(r, v)| ("notch rounded".into(), b.clone(), edges.clone(), r, v, 2e-5))).to_vec();
    // the wall in two faces at the far bend, where the rounded notch leaves the rim one closed curve
    let two = lobe(true);
    let top = [rim(&two, HEIGHT), notch(&two)].concat();
    let all = [top.clone(), rim(&two, 0.0)].concat();
    of.push((
        "top of two".into(),
        two.clone(),
        top,
        1.0,
        566.008_956_927,
        2e-5,
    ));
    of.push(("all of two".into(), two, all, 0.9, 561.826_613_871, 3e-5));
    hold(of);
    for r in [1.06, 1.1, 1.2, 1.5] {
        let e = rounded(&b, edges.clone(), r, Proofs::Sample).unwrap_err();
        assert!(e.contains("below: Some(1.0555"), "r {r}: {e}");
        assert!(e.contains("bend: Some(RoundedCorner)"), "r {r}: {e}");
        assert!(!e.contains("fits: 0.0,"), "r {r}: {e}");
    }
}

/// From 1.3833 on the circle at the bends beside the notch reaches the notch itself, where the
/// corner would meet the rounds' own mitre: not built yet, and refused by name.
#[test]
fn a_bend_whose_corner_reaches_the_notch_is_refused() {
    let b = lobe(false);
    for r in [1.39, 1.5, 2.0, 3.2] {
        let e = rounded(&b, rim(&b, HEIGHT), r, Proofs::Sample).unwrap_err();
        assert!(e.contains("TooTight"), "r {r}: {e}");
        assert!(e.contains("below: Some(1.38330"), "r {r}: {e}");
        assert!(e.contains("bend: Some(Room)"), "r {r}: {e}");
    }
}

const fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

const fn line(start: Point2, end: Point2) -> Segment {
    Segment::Line { start, end }
}

/// A nose from `(0, -4)` out to `x = 6` and back to `(0, 4)`, one cubic of tip radius
/// `(3 + 0.75 tip)^2 / 12`, a sharp corner at `tip = -4`; `back` turns it about `(-10, 0)`.
fn nose(tip: f64, back: bool) -> Segment {
    let at = |x: f64, y: f64| if back { p(-20.0 - x, -y) } else { p(x, y) };
    Segment::Cubic {
        start: at(0.0, -4.0),
        c1: at(8.0, -tip),
        c2: at(8.0, tip),
        end: at(0.0, 4.0),
    }
}

/// A plate narrowing from the back at `x = -10` to 8 at `x = 0`, where the nose goes on smoothly: no
/// notch, so its rim's volume is the integral to rounding.
fn plate(tip: f64) -> Brep {
    let y = 4.0 + 1.25 * (4.0 - tip);
    let rows = halves(vec![[0.0, -4.0], [8.0, -tip], [8.0, tip], [0.0, 4.0]]);
    let [low, high] = rows.map(|c| Segment::Cubic {
        start: p(c[0][0], c[0][1]),
        c1: p(c[1][0], c[1][1]),
        c2: p(c[2][0], c[2][1]),
        end: p(c[3][0], c[3][1]),
    });
    let outline = vec![
        line(p(-10.0, y), p(-10.0, -y)),
        line(p(-10.0, -y), p(0.0, -4.0)),
        low,
        high,
        line(p(0.0, 4.0), p(-10.0, y)),
    ];
    body(outline, &[vec![false, false, false, true, false]])
}

/// The rounds beside a bend are held to the integral of the rolled ball, which a sharp ridge in its
/// place is 0.002 to 0.08 mm3 over.
#[test]
fn a_nose_rounded_past_its_tip_is_the_integral_of_the_rolled_ball() {
    let b = plate(0.8);
    assert!((vol(&b) - 1507.2).abs() < 1e-7);
    let of = [
        (0.5, 1_504.434_169_809),
        (1.0, 1_496.335_339_638),
        (1.5, 1_483.199_381_294),
        (2.0, 1_465.317_937_829),
        (2.5, 1_442.995_166_720),
        (3.0, 1_416.550_067_973),
    ];
    hold(
        of.map(|(r, v)| ("nose".into(), b.clone(), rim(&b, HEIGHT), r, v, 2e-5))
            .to_vec(),
    );
}

/// Past its nose the plate's rim is straight, and its curvature jumps there: the corner ends before it.
#[test]
fn a_bend_s_corner_does_not_run_over_a_jump_in_curvature() {
    let b = plate(0.8);
    let e = rounded(&b, rim(&b, HEIGHT), 4.5, Proofs::Sample).unwrap_err();
    // the circle that touches where the nose ends: 4 sqrt(1 + 0.4^2)
    assert!(e.contains("below: Some(4.3081"), "{e}");
    assert!(e.contains("bend: Some(Room)"), "{e}");
    assert!(!e.contains("fits: 0.0,"), "{e}");
}

/// One radius over a bend from 1.08 down to 0.0005: the volume runs on to the sharp corner's.
#[test]
fn a_bend_shrinking_to_a_corner_is_rounded_without_a_jump() {
    let of = [
        (0.0, 1_562.782_515_540),
        (-1.0, 1_662.162_050_618),
        (-2.0, 1_761.474_406_117),
        (-3.0, 1_860.788_620_331),
        (-3.6, 1_920.421_582_653),
        (-3.9, 1_950.263_935_686),
    ];
    hold(
        of.map(|(tip, v)| {
            let b = plate(tip);
            let top = rim(&b, HEIGHT);
            (format!("tip {tip}"), b, top, 1.5, v, 2e-5)
        })
        .to_vec(),
    );
}

/// Two bends on one outline, each with its own ball.
#[test]
fn two_bends_of_one_rim_each_roll_their_own_ball() {
    let b = body(
        vec![
            line(p(-10.0, -8.0), p(0.0, -4.0)),
            nose(0.8, false),
            line(p(0.0, 4.0), p(-10.0, 8.0)),
            line(p(-10.0, 8.0), p(-20.0, 4.0)),
            nose(0.8, true),
            line(p(-20.0, -4.0), p(-10.0, -8.0)),
        ],
        &[],
    );
    let of = [
        (0.9, 3_001.940_359_181),
        (1.5, 2_980.197_295_440),
        (2.5, 2_921.258_851_759),
    ];
    hold(
        of.map(|(r, v)| ("two".into(), b.clone(), rim(&b, HEIGHT), r, v, 4e-5))
            .to_vec(),
    );
}

/// The rim of a pocket with the nose standing into it: the same solid beside the bend, the cap
/// around the pocket.
#[test]
fn a_nose_into_a_pocket_is_rounded_past_its_tip() {
    let doc = Document::default();
    let square = |[x0, x1]: [f64; 2], y: f64| [p(x0, -y), p(x1, -y), p(x1, y), p(x0, y)];
    let [a, b, c, d] = square([-16.0, 22.0], 20.0);
    let outer = vec![line(a, b), line(b, c), line(c, d), line(d, a)];
    let [a, b, c, d] = square([-10.0, 16.0], 14.0);
    let hole = vec![
        line(a, b),
        line(b, c),
        line(c, d),
        line(d, p(-10.0, 8.0)),
        line(p(-10.0, 8.0), p(0.0, 4.0)),
        nose(0.8, false).reversed(),
        line(p(0.0, -4.0), p(-10.0, -8.0)),
        line(p(-10.0, -8.0), a),
    ];
    let region = Region::new(outer, vec![hole], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(HEIGHT));
    let cx = &mut PlainCx::new();
    let block = extrude_joined(&region, &[], &Frame::WORLD, span, &mut cx.cx(&doc))
        .unwrap()
        .body;
    let inside = |e: &EdgeId| {
        let at = block.edge(*e).unwrap().start().point();
        at.x.abs() < 16.5 && at.x > -15.0 && at.y.abs() < 15.0
    };
    let top: Vec<EdgeId> = rim(&block, HEIGHT).into_iter().filter(inside).collect();
    let of = [
        (0.9, 9_404.647_341_923),
        (1.5, 9_364.145_008_265),
        (2.5, 9_250.145_132_436),
    ];
    hold(
        of.map(|(r, v)| ("pocket".into(), block.clone(), top.clone(), r, v, 4e-5))
            .to_vec(),
    );
}

/// The body returned rests on the sampled bends, its rims cut and rounded on the cut body, and its report says so.
#[test]
fn a_rim_past_its_bend_owes_the_bend_s_proof() {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = Proofs::Sample;
    for (b, r) in [(lobe(true), 1.2), (plate(0.8), 1.5)] {
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: rim(&b, HEIGHT),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        let done = blend(&b, &asks, &mut cx).unwrap().done;
        let owed = |of: &Brep| {
            (scx_brep::op::decided(of).iter()).any(|(_, owed)| *owed == Owed::BendRolled)
        };
        assert!(owed(&done.body), "{:?}", scx_brep::op::decided(&done.body));
        assert!(!owed(&b));
        let told = format!("{:?}", done.report.warnings);
        assert!(told.contains("BendRolled"), "{told}");
    }
}

/// What it takes to read the rim, cut it and round it is on one budget and in the report once, on a rim that
/// is cut and on one read for a bend and left: just as much builds it, a unit less ends it. A refusal pays for its
/// search of a size.
#[test]
fn a_rim_past_its_bend_is_read_on_the_blend_s_budget() {
    let doc = Document::default();
    let b = lobe(false);
    let run = |r: f64, limit: u64| {
        let mut settings = Settings::new().with_budget(limit);
        settings.proofs = Proofs::Sample;
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: rim(&b, HEIGHT),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        let got = blend(&b, &asks, &mut cx).map(|b| b.done.report.work);
        (got, scratch.charged(), scratch.unreported())
    };
    for r in [0.5, 1.2] {
        let (work, charged, unreported) = run(r, u64::MAX);
        let work = work.unwrap();
        assert_eq!((charged, unreported), (work, 0), "r {r}");
        assert_eq!(run(r, work).0.unwrap(), work, "r {r}");
        for limit in [0, 1000, 10_000, work / 2, work - 1] {
            let e = run(r, limit).0.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "r {r}, {limit} of {work}");
        }
    }
    let (refused, charged, unreported) = run(1.5, u64::MAX);
    assert_eq!(refused.unwrap_err().kind(), ErrorKind::Refused);
    for limit in [1000, 10_000, (charged + unreported) / 4] {
        let e = run(1.5, limit).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}");
    }
}

/// Under Prove the rim past its bend is refused by name, as it was: nothing proves the corner yet.
#[test]
fn a_rim_past_its_bend_is_refused_proving() {
    let b = plate(0.8);
    let e = rounded(&b, rim(&b, HEIGHT), 1.5, Proofs::Prove).unwrap_err();
    assert!(e.contains("TooTight"), "{e}");
}
