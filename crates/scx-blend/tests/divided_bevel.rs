// Written for solidcorex. Apache-2.0.
//! A bevel whose face a line divides is the bevel it was (row `PF12093`): the two rounds or chamfers of its
//! long edges build what they build on the bevel in one piece, whatever the line's place and slant, also
//! where they use the bevel up. The part is the outline (0, 0), (40, 0), (40, 20), (6, 20), (0, 14), 30 long.
//! The volumes are worked out from the outline: two rounds `r` and `s` side by side leave the 45 degree
//! bevel and take `(r² + s²) (tan(π/8) - π/8)` more of each section; where their bands, `r tan(π/8)` and
//! `s tan(π/8)`, are wider than the bevel together, one round of the larger radius `R` takes
//! `R² (1 - π/4)` of the square corner.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, ChamfersMeet, EdgeOverflow, InsertError, Overflow,
    Size, blend_with,
};
use scx_bodyq::faces_at;
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, NotHonoured, PlainCx, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const LONG: f64 = 30.0;
/// How far the bevel is set back from the corner (0, 20) along both walls.
const BACK: f64 = 6.0;
const MODES: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The outline `at` pulled up.
fn pulled(at: &[[f64; 2]]) -> Brep {
    pulled_by(at, LONG)
}

/// The outline `at` pulled up by `long`.
fn pulled_by(at: &[[f64; 2]], long: f64) -> Brep {
    let doc = Document::default();
    let n = at.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (at[i], at[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(long)), &doc)
        .unwrap()
        .body
}

fn block() -> Brep {
    pulled(&[
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 20.0],
        [BACK, 20.0],
        [0.0, 20.0 - BACK],
    ])
}

/// `b` with the face at `on` divided by the plane through `at` square to `n`.
fn divided(b: &Brep, on: [f64; 3], at: [f64; 3], n: [f64; 3]) -> Brep {
    let [on, at] = [on, at].map(|p| Point3::new(p[0], p[1], p[2]));
    let n = Vec3::new(n[0], n[1], n[2]);
    let hint = if n.x.abs() < 0.9 * n.length() {
        Vec3::X
    } else {
        Vec3::Y
    };
    let faces = faces_at(b, on, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let tool = Surface::Plane(Plane::new(Frame::new(at, n, hint).unwrap()));
    split_faces(
        b,
        &[faces[0].1],
        &[Tool::Surface(&tool)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// A point of the bevel, `z` along it.
const fn on_bevel(z: f64) -> [f64; 3] {
    [2.5, 16.5, z]
}

/// How the bevel's face is divided.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Line {
    None,
    Across(f64),
    Slanted,
    Two,
    Along,
    /// From a corner of the bevel to its other long edge.
    FromCorner,
    /// Across the bevel and both faces beside it.
    AllRound,
}

const LINES: [Line; 8] = [
    Line::None,
    Line::Across(15.0),
    Line::Across(12.0),
    Line::Slanted,
    Line::Two,
    Line::Along,
    Line::FromCorner,
    Line::AllRound,
];

fn part(line: Line) -> Brep {
    with_line(block(), line)
}

/// The bevelled block `b`, wherever its outline starts, divided as `line` says.
fn with_line(b: Brep, line: Line) -> Brep {
    let z = [0.0, 0.0, 1.0];
    let mid = [BACK / 2.0, 20.0 - BACK / 2.0];
    match line {
        Line::None => b,
        Line::Across(at) => divided(&b, on_bevel(3.0), [0.0, 0.0, at], z),
        Line::Slanted => divided(&b, on_bevel(3.0), [mid[0], mid[1], 13.0], [0.3, 0.3, 1.0]),
        Line::Two => {
            let b = divided(&b, on_bevel(3.0), [0.0, 0.0, 8.0], z);
            divided(&b, on_bevel(25.0), [0.0, 0.0, 21.0], z)
        }
        Line::Along => divided(&b, on_bevel(3.0), [mid[0], mid[1], 0.0], [1.0, 1.0, 0.0]),
        Line::FromCorner => {
            // through (0, 14, 0) and (6, 20, 12)
            divided(&b, on_bevel(25.0), [0.0, 14.0, 0.0], [1.0, 1.0, -1.0])
        }
        Line::AllRound => {
            let at = [0.0, 0.0, 12.0];
            let b = divided(&b, on_bevel(3.0), at, z);
            let b = divided(&b, [20.0, 20.0, 3.0], at, z);
            divided(&b, [0.0, 7.0, 3.0], at, z)
        }
    }
}

/// Each face of `b` stored as its spline copy.
fn as_nets(b: &Brep) -> Brep {
    let mut draft = b.clone().into_draft();
    for f in b.faces() {
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    let made = draft.finish(&Document::default());
    made.map_err(|u| u.cause).unwrap().0
}

fn moved(b: &Brep, map: &Affine) -> Brep {
    let (doc, mut draft) = (Document::default(), b.clone().into_draft());
    draft.transform(map, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The pieces of the bevel's long edge through (`x`, `y`).
fn pieces(b: &Brep, [x, y]: [f64; 2]) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [0.1, 0.9].into_iter().all(|t| {
                let p = curve.point(interval.evaluate(t));
                (p.x - x).abs() < 1e-6 && (p.y - y).abs() < 1e-6
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn ask(edges: Vec<EdgeId>, size: Size) -> BlendAsk {
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    BlendAsk {
        edges,
        size,
        section,
    }
}

fn blended(
    b: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, asks, opts, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn clean(b: &Brep) -> bool {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(b, &mut plain.cx(&doc), Scope::Full).unwrap();
    report.is_clean() && report.class == Class::Solid
}

/// The bevelled block's volume with its bevel's edges rounded `r` and `s`.
fn rounded(r: f64, s: f64) -> f64 {
    let t = fmath::tan(PI / 8.0);
    let gone = if (r + s) * t > BACK * 2.0_f64.sqrt() {
        r.max(s) * r.max(s) * (1.0 - PI / 4.0)
    } else {
        BACK * BACK / 2.0 + (r * r + s * s) * (t - PI / 8.0)
    };
    (800.0 - gone) * LONG
}

const TOP: [f64; 2] = [BACK, 20.0];
const SIDE: [f64; 2] = [0.0, 20.0 - BACK];

/// The asks `r` on the top's edge and `s` on the side's: one where they are alike.
fn rounds(b: &Brep, r: f64, s: f64) -> Vec<BlendAsk> {
    let (top, side) = (pieces(b, TOP), pieces(b, SIDE));
    if r.to_bits() == s.to_bits() {
        vec![ask([top, side].concat(), Size::Radius(mm(r)))]
    } else {
        vec![
            ask(top, Size::Radius(mm(r))),
            ask(side, Size::Radius(mm(s))),
        ]
    }
}

/// The smaller radii the blend names as rounded at the larger.
fn smaller(got: &Blended) -> usize {
    let named = |w: &&scx_brep::op::Warning| {
        matches!(
            w.kind,
            WarningKind::PickNotHonoured {
                why: NotHonoured::CornerAtLarger { .. }
            }
        )
    };
    got.done.report.warnings.iter().filter(named).count()
}

/// `b` with its bevel's edges rounded `r` and `s` is the one round of the larger, in both modes.
fn one_round(b: &Brep, asks: &[BlendAsk], r: f64, s: f64, what: &str) {
    for proofs in MODES {
        let got = blended(b, asks, &BlendOptions::default(), proofs)
            .unwrap_or_else(|e| panic!("{what} {proofs:?}: {e}"));
        let out = &got.done.body;
        let (is, want) = (vol(out), rounded(r, s));
        assert!((is - want).abs() < 1e-6, "{what} {proofs:?}: {is} {want}");
        assert_eq!(out.faces().count(), 7, "{what} {proofs:?}");
        assert!(clean(out), "{what} {proofs:?}");
        let unlike = usize::from(r.to_bits() != s.to_bits());
        assert_eq!(smaller(&got), unlike, "{what} {proofs:?}");
        assert!(!got.made.is_empty(), "{what} {proofs:?}");
        assert!(got.made.iter().all(|m| m.ask() < asks.len()), "{what}");
    }
}

/// The radius at which two equal rounds just use the bevel up.
fn half() -> f64 {
    BACK * 2.0_f64.sqrt() / fmath::tan(PI / 8.0) / 2.0
}

/// Rounds wider than the bevel together are the one round of the corner, whatever divides the bevel: from
/// a hair past the size that uses it up, equal or not, on planes and on spline copies.
#[test]
fn two_rounds_that_use_up_a_divided_bevel_are_one() {
    for nets in [false, true] {
        for line in LINES {
            let b = part(line);
            let b = if nets { as_nets(&b) } else { b };
            for (r, s) in [
                (half() + 1e-3, half() + 1e-3),
                (12.0, 12.0),
                (17.0, 17.0),
                (12.0, 9.0),
                (9.0, 13.0),
            ] {
                let what = format!("nets {nets} {line:?} {r}/{s}");
                one_round(&b, &rounds(&b, r, s), r, s, &what);
            }
        }
    }
}

/// A block `wide` by `high`, `long` along its bevel, which goes `across` the top and `down` the side.
#[derive(Clone, Copy, Debug)]
struct Bevelled {
    wide: f64,
    high: f64,
    long: f64,
    across: f64,
    down: f64,
}

impl Bevelled {
    /// Where the bevel's edges stand in the section: on the top and on the side.
    const fn edges(&self) -> [[f64; 2]; 2] {
        [[self.across, self.high], [0.0, self.high - self.down]]
    }

    /// The block, its bevel cut by the planes through `mid` of the bevel at each height of `at`, square to
    /// its length but for `lean` of it across; `round`: the top and the side cut with it.
    fn cut(&self, at: &[f64], lean: f64, round: bool) -> Brep {
        let (w, h, a, d) = (self.wide, self.high, self.across, self.down);
        let [top, side] = self.edges();
        let mut b = pulled_by(&[[0.0, 0.0], [w, 0.0], [w, h], top, side], self.long);
        let slope = fmath::hypot(a, d);
        let n = [lean * a / slope, lean * d / slope, 1.0];
        let last = self.long - 1.0;
        for &z in at {
            let mid = [a / 2.0, h - d / 2.0, z];
            b = divided(&b, [a / 2.0, h - d / 2.0, last], mid, n);
            if round {
                b = divided(&b, [(a + w) / 2.0, h, last], mid, n);
                b = divided(&b, [0.0, (h - d) / 2.0, last], mid, n);
            }
        }
        b
    }

    /// The bevel cut lengthwise.
    fn cut_along(&self) -> Brep {
        let (h, a, d) = (self.high, self.across, self.down);
        let on = [a / 4.0, h - 0.75 * d, 1.0];
        divided(
            &self.cut(&[], 0.0, false),
            on,
            [a / 2.0, h - d / 2.0, 0.0],
            [a, d, 0.0],
        )
    }

    /// The volume with both edges of the bevel rounded `r` in one request: two rounds while the bevel holds
    /// both, then the one of the square corner; past the block's height that one touches the top and ends on
    /// the bottom edge (the ruling on rounds wider than a wall).
    fn rounded(&self, r: f64) -> f64 {
        let (h, a, d) = (self.high, self.across, self.down);
        // half of what the outline turns by at the top's edge and at the side's
        let halves = [fmath::atan2(d, a) / 2.0, fmath::atan2(a, d) / 2.0];
        let feet: f64 = halves.iter().map(|&t| r * fmath::tan(t)).sum();
        let gone = if feet < fmath::hypot(a, d) {
            a * d / 2.0
                + halves
                    .iter()
                    .map(|&t| r * r * (fmath::tan(t) - t))
                    .sum::<f64>()
        } else if r <= h {
            r * r * (1.0 - PI / 4.0)
        } else {
            // the axis is `r - h` under the bottom, `w` in from the side
            let w = (r * r - (r - h) * (r - h)).sqrt();
            r * w - (w * (r - h) + r * r * fmath::atan2(w, r - h)) / 2.0
        };
        (self.wide * h - gone) * self.long
    }
}

/// Bevels that are not at 45 degrees, and one that is, on other blocks: with no line, one, two and three,
/// square to the bevel or not, lengthwise and all round the part, as planes and as spline copies. Below the
/// size that uses the bevel up, past it, and past the block's height the body is the undivided one's.
#[test]
fn a_bevel_of_any_slope_is_rounded_as_if_no_line_were_there() {
    let low = Bevelled {
        wide: 26.0,
        high: 13.0,
        long: 24.0,
        across: 4.0,
        down: 6.0,
    };
    let even = Bevelled {
        wide: 50.0,
        high: 24.0,
        long: 36.0,
        across: 6.0,
        down: 6.0,
    };
    let steep = Bevelled {
        across: 5.0,
        down: 7.0,
        ..even
    };
    // worked out apart from `rounded`
    for (b, r, want) in [
        (low, 10.0, 7596.956),
        (low, 14.0, 7113.956),
        (low, 18.0, 6692.380),
        (low, 22.0, 6355.918),
        (even, 15.0, 41_461.725_124),
        (steep, 12.0, 42_087.504_079),
    ] {
        let is = b.rounded(r);
        assert!((is - want).abs() < 6e-4, "{b:?} {r}: {is} {want}");
    }
    let removed = |got: &Blended| {
        let named = |k: &WarningKind| matches!(k, WarningKind::FeatureRemoved { .. });
        got.done.report.warnings.iter().any(|w| named(&w.kind))
    };
    for (block, radii) in [
        (low, &[3.0_f64, 8.0, 10.0, 12.9, 13.2, 14.0, 18.0, 22.0][..]),
        (even, &[8.0, 15.0]),
        (steep, &[8.0, 12.0]),
    ] {
        let parts = [
            ("whole", block.cut(&[], 0.0, false)),
            ("one", block.cut(&[12.0], 0.0, false)),
            ("two", block.cut(&[6.0, 15.0], 0.0, false)),
            ("three", block.cut(&[6.0, 12.0, 18.0], 0.0, false)),
            ("one slanted", block.cut(&[12.0], 0.3, false)),
            ("three slanted", block.cut(&[6.0, 12.0, 18.0], 0.3, false)),
            ("along", block.cut_along()),
            ("round", block.cut(&[12.0], 0.0, true)),
        ];
        for nets in [false, true] {
            for &r in radii {
                for proofs in MODES {
                    let mut whole = None;
                    for (name, b) in &parts {
                        // the top's round goes past the line along the bevel and leaves some of it: as spline
                        // copies that is refused, a fault of its own (#4212)
                        if nets
                            && *name == "along"
                            && block.high < 14.0
                            && r.to_bits() == 8.0_f64.to_bits()
                        {
                            continue;
                        }
                        let b = if nets { as_nets(b) } else { b.clone() };
                        let what = format!("{block:?} {name} nets {nets} {r} {proofs:?}");
                        let [top, side] = block.edges().map(|at| pieces(&b, at));
                        let asks = [ask([side, top].concat(), Size::Radius(mm(r)))];
                        let got = blended(&b, &asks, &BlendOptions::default(), proofs)
                            .unwrap_or_else(|e| panic!("{what}: {e}"));
                        let out = &got.done.body;
                        let (is, want) = (vol(out), block.rounded(r));
                        assert!((is - want).abs() < 1e-6, "{what}: {is} {want}");
                        assert!(clean(out), "{what}");
                        let told = (out.faces().count(), removed(&got));
                        // where the bevel stays its pieces do too
                        if r > 9.0 {
                            assert_eq!(*whole.get_or_insert(told), told, "{what}");
                        }
                    }
                }
            }
        }
    }
}

/// The section left by one round of radius `r` tangent to both walls of the square corner, `r` at least
/// their 20 and 40: what of the block lies within `r` of the point (r, 20 - r).
fn within_one(r: f64) -> f64 {
    let n = 4000;
    let h = 40.0 / f64::from(n);
    let high = |x: f64| {
        let d = r * r - (x - r) * (x - r);
        (20.0 - r + d.max(0.0).sqrt()).clamp(0.0, 20.0)
    };
    (0..n).map(|i| high((f64::from(i) + 0.5) * h) * h).sum()
}

/// `e` is a refusal by name that speaks of `b`'s own edges and faces, an asked edge among them.
fn refused_on(b: &Brep, asks: &[BlendAsk], e: &InsertError, what: &str) {
    let InsertError::Unrolled { overflow, .. } = e else {
        panic!("{what}: {e:?}");
    };
    let Overflow::Off { edge, face, .. } = **overflow else {
        panic!("{what}: {e:?}");
    };
    assert!(b.face(face).is_some(), "{what}: {e:?}");
    assert!(
        asks.iter().any(|a| a.edges.contains(&edge)),
        "{what}: {e:?}"
    );
}

/// What is left of the section beside one round of radius `r` in the square corner, higher than the block
/// and no wider than its top, that rolls on past the bottom edge.
fn past_bottom(r: f64) -> f64 {
    let under = |u: f64| 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * fmath::asin(u / r));
    800.0 - (r * 20.0 - (under(r) - under(r - 20.0)))
}

/// Two rounds that use the bevel up, the larger higher than the block, are under `RollPast` the one round of
/// the larger size that rolls on past the bottom edge (row `PF14577`, issue #5212): cut one after the other
/// they left 22999.1662 at 22 and 16.5, and two of 22 were refused. So they are where the one asked on the
/// side's edge comes past the bottom by itself. Under `KeepEdges` the round rests on the edge as before.
#[test]
fn two_rounds_higher_than_the_block_roll_past_as_the_larger() {
    for line in [Line::None, Line::Across(12.0), Line::Along, Line::AllRound] {
        for nets in [false, true] {
            let b = part(line);
            let b = if nets { as_nets(&b) } else { b };
            for (r, s) in [
                (22.0, 16.5),
                (16.5, 22.0),
                (20.5, 12.0),
                (26.0, 20.0),
                (34.0, 9.0),
                (9.0, 34.0),
                (22.0, 22.0),
                (34.0, 34.0),
            ] {
                for proofs in MODES {
                    let mut asks = rounds(&b, r, s);
                    for _ in 0..2 {
                        let what = format!("{line:?} nets {nets} {r}/{s} {proofs:?}");
                        let roll = BlendOptions {
                            edge_overflow: EdgeOverflow::RollPast,
                            ..BlendOptions::default()
                        };
                        let got = blended(&b, &asks, &roll, proofs)
                            .unwrap_or_else(|e| panic!("{what}: {e}"));
                        let out = &got.done.body;
                        let (is, want) = (vol(out), past_bottom(r.max(s)) * LONG);
                        assert!((is - want).abs() < 1e-5, "{what}: {is} {want}");
                        assert!(clean(out), "{what}");
                        assert_eq!(out.faces().count(), 6, "{what}");
                        let unlike = usize::from(r.to_bits() != s.to_bits());
                        assert_eq!(smaller(&got), unlike, "{what}");
                        asks.reverse();
                    }
                }
            }
            let kept = blended(
                &b,
                &rounds(&b, 22.0, 16.5),
                &BlendOptions::default(),
                Proofs::Sample,
            );
            assert!(
                (vol(&kept.unwrap().done.body) - 20_940.460_4).abs() < 1e-3,
                "{line:?} {nets}"
            );
        }
    }
}

/// `e` says that the one round of the picks is not built, and names `b`'s own flat and both picks.
fn refused_past(b: &Brep, asks: &[BlendAsk], e: &InsertError, what: &str) {
    let InsertError::FlatPast { face, edges } = e else {
        panic!("{what}: {e:?}");
    };
    assert!(b.face(*face).is_some(), "{what}: {e:?}");
    for a in asks {
        assert!(a.edges.iter().any(|x| edges.contains(x)), "{what}: {e:?}");
    }
}

/// The block of #5048 and #5212, 13 high with a bevel 4 across and 6 down, by the volumes worked out there.
#[test]
fn two_equal_rounds_roll_past_on_a_bevel_of_another_slope() {
    let (top, side) = ([4.0, 13.0], [0.0, 7.0]);
    let b = pulled_by(&[[0.0, 0.0], [26.0, 0.0], [26.0, 13.0], top, side], 24.0);
    for nets in [false, true] {
        let b = if nets { as_nets(&b) } else { b.clone() };
        for (r, want) in [(14.0, 7_102.798_9), (18.0, 6_471.364_6)] {
            let asks = [ask(
                [pieces(&b, top), pieces(&b, side)].concat(),
                Size::Radius(mm(r)),
            )];
            for proofs in MODES {
                let what = format!("nets {nets} {r} {proofs:?}");
                let got = blended(&b, &asks, &rolling(), proofs)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                let is = vol(&got.done.body);
                assert!((is - want).abs() < 1e-3, "{what}: {is}");
                assert!(clean(&got.done.body), "{what}");
            }
        }
    }
}

/// A notch in the wall's foot leaves the wall no one width. Where a round does not fit it by itself, the one
/// round is refused by name.
#[test]
fn a_wall_with_a_notched_foot_is_refused_by_name() {
    let notch = pulled_by(&[[-5.0, -5.0], [5.0, -5.0], [5.0, 3.0], [-5.0, 3.0]], 10.0);
    let notch = moved(&notch, &Affine::translation(Vec3::new(0.0, 0.0, 10.0)));
    let doc = Document::default();
    let cut = boolean(
        &block(),
        &notch,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    );
    let b = cut.unwrap().body;
    for (r, s) in [(9.0, 34.0), (34.0, 34.0)] {
        let asks = rounds(&b, r, s);
        for proofs in MODES {
            let what = format!("{r}/{s} {proofs:?}");
            match blended(&b, &asks, &rolling(), proofs) {
                Err(e) => refused_past(&b, &asks, &e, &what),
                Ok(got) => panic!("{what}: built {}", vol(&got.done.body)),
            }
        }
    }
}

/// The options that roll past a far edge.
fn rolling() -> BlendOptions {
    BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    }
}

/// A side as wide as the bevel is no narrower one, whatever rounding says: three frames of one block whose
/// bevel and lower side are both 125/16 wide, every coordinate an exact binary fraction. The lower round is
/// wider than the side by itself, and the pair is the one round the block drawn without the bevel gets. A
/// side shown narrower keeps the two rounds built before.
#[test]
fn a_side_as_wide_as_the_bevel_is_not_called_narrower() {
    // the outline's corners, the bevel's top and side edge and the corner it cuts off, mapped
    let try_all = |map: &dyn Fn([f64; 2]) -> [f64; 2],
                   ([across, down], low): ([f64; 2], f64),
                   [r, s]: [f64; 2],
                   kept: Option<f64>,
                   what: &str| {
        let high = low + down;
        let foot = [[0.0, 0.0], [40.0, 0.0], [40.0, high]].map(map);
        let (top, side, corner) = (map([across, high]), map([0.0, low]), map([0.0, high]));
        let b = pulled(&[foot.as_slice(), &[top, side]].concat());
        let sharp = pulled(&[foot.as_slice(), &[corner]].concat());
        let one = [ask(pieces(&sharp, corner), Size::Radius(mm(r.max(s))))];
        let twin = blended(&sharp, &one, &rolling(), Proofs::Sample).unwrap();
        let want = kept.unwrap_or_else(|| vol(&twin.done.body));
        let within = if kept.is_some() { 1.0 } else { 1e-3 };
        let mut asks = vec![
            ask(pieces(&b, top), Size::Radius(mm(r))),
            ask(pieces(&b, side), Size::Radius(mm(s))),
        ];
        assert!(asks.iter().all(|a| a.edges.len() == 1), "{what}");
        for _ in 0..2 {
            for proofs in MODES {
                let what = format!("{what} {proofs:?}");
                let got = blended(&b, &asks, &rolling(), proofs)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                let is = vol(&got.done.body);
                assert!((is - want).abs() < within, "{what}: {is} {want}");
                assert!(clean(&got.done.body), "{what}");
                assert_eq!(smaller(&got), usize::from(kept.is_none()), "{what}");
            }
            asks.reverse();
        }
        want
    };
    for (a, b) in [(25.0, 0.0), (15.0, 20.0), (7.0, 24.0)] {
        for by in [-1e-4, 0.0, 1e-4] {
            let map = |[x, y]: [f64; 2]| [(a * x - b * y) / 16.0, (b * x + a * y) / 16.0];
            // the two rounds cut one after the other leave 25452.4122 at the tie itself
            let kept = (by < 0.0).then_some(25_452.412);
            let sizes = [225.0 / 16.0, 475.0 / 16.0];
            let what = format!("frame {a} {b} by {by}");
            let want = try_all(&map, ([3.0, 4.0], 5.0 + by), sizes, kept, &what);
            if by == 0.0 {
                assert!((want - 21_365.259_064).abs() < 1e-3, "{what}: {want}");
            }
        }
    }
    for off in [0.0, 1000.0] {
        let map = |[x, y]: [f64; 2]| [x + off, y + off];
        let what = format!("moved by {off}");
        try_all(
            &map,
            ([6.0, 6.0], 72.0_f64.sqrt()),
            [9.0, 22.0],
            None,
            &what,
        );
    }
}

/// The same wherever the outline starts, on a turned body, and on a bevel of another slope: the
/// body is the one the block drawn without the bevel gets from the larger round.
#[test]
fn an_unlike_pair_rolls_past_as_the_corner_drawn_without_the_bevel_does() {
    let roll = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    let both =
        |b: &Brep, [top, side]: [Vec<EdgeId>; 2], [r, s]: [f64; 2], want: f64, what: &str| {
            let asks = [
                ask(top, Size::Radius(mm(r))),
                ask(side, Size::Radius(mm(s))),
            ];
            let got = blended(b, &asks, &roll, Proofs::Sample);
            let got = got.unwrap_or_else(|e| panic!("{what}: {e}"));
            let is = vol(&got.done.body);
            assert!((is - want).abs() < 1e-5, "{what}: {is} {want}");
            assert!(clean(&got.done.body), "{what}");
            assert_eq!(smaller(&got), 1, "{what}");
        };
    let five = [[0.0, 0.0], [40.0, 0.0], [40.0, 20.0], TOP, SIDE];
    for k in 0..5 {
        let at: Vec<[f64; 2]> = (0..5).map(|i| five[(i + k) % 5]).collect();
        let b = pulled(&at);
        let on = [pieces(&b, TOP), pieces(&b, SIDE)];
        let want = past_bottom(22.0) * LONG;
        both(
            &b,
            on.clone(),
            [22.0, 16.5],
            want,
            &format!("started at {k}"),
        );
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
        let far = moved(&b, &turn);
        both(
            &far,
            on,
            [16.5, 22.0],
            want,
            &format!("turned, started at {k}"),
        );
    }
    let (w, h, long) = (50.0, 24.0, 36.0);
    let block = Bevelled {
        wide: w,
        high: h,
        long,
        across: 5.0,
        down: 7.0,
    };
    let sharp = pulled_by(&[[0.0, 0.0], [w, 0.0], [w, h], [0.0, h]], long);
    for [r, s] in [[26.0_f64, 20.0], [20.0, 26.0], [30.0, 12.0]] {
        let one = [ask(pieces(&sharp, [0.0, h]), Size::Radius(mm(r.max(s))))];
        let twin = blended(&sharp, &one, &roll, Proofs::Sample).unwrap();
        let want = vol(&twin.done.body);
        for b in [block.cut(&[], 0.0, false), block.cut(&[12.0], 0.0, false)] {
            let on = block.edges().map(|at| pieces(&b, at));
            both(&b, on, [r, s], want, &format!("slope {r}/{s}"));
        }
    }
}

/// Rounds wider than the walls too. At 50 the one round of the corner leaves a sliver of the block. From 80
/// on it is refused, and from 100 on it would leave nothing. Two rounds that each roll on the bevel the other
/// takes are no answer, whatever divides the bevel and whichever side the outline starts on: the faces'
/// order decided that before.
#[test]
fn two_rounds_wider_than_the_walls_never_stand_in_for_the_one() {
    let five = [[0.0, 0.0], [40.0, 0.0], [40.0, 20.0], TOP, SIDE];
    let parts = (0..5).flat_map(|k| {
        let at: Vec<[f64; 2]> = (0..5).map(|i| five[(i + k) % 5]).collect();
        let b = pulled(&at);
        [Line::None, Line::Across(12.0), Line::Along].map(|line| {
            let name = format!("started at {k}, {line:?}");
            (name, with_line(b.clone(), line))
        })
    });
    for (name, b) in parts {
        for nets in [false, true] {
            let b = if nets { as_nets(&b) } else { b.clone() };
            for (r, s) in [
                (50.0, 50.0),
                (80.0, 80.0),
                (90.0, 90.0),
                (99.0, 99.0),
                (100.0, 100.0),
                (110.0, 110.0),
                (100.0, 90.0),
            ] {
                for proofs in MODES {
                    let what = format!("{name} nets {nets} {r}/{s} {proofs:?}");
                    let mut asks = rounds(&b, r, s);
                    for _ in 0..2 {
                        let got = blended(&b, &asks, &BlendOptions::default(), proofs);
                        match got {
                            Ok(got) => {
                                let (is, want) = (vol(&got.done.body), within_one(r) * LONG);
                                assert!((is - want).abs() < 1e-2, "{what}: {is} {want}");
                                assert!(clean(&got.done.body), "{what}");
                            }
                            Err(e) if r > 50.0 => refused_on(&b, &asks, &e, &what),
                            Err(e) => panic!("{what}: {e}"),
                        }
                        asks.reverse();
                        for a in &mut asks {
                            a.edges.reverse();
                        }
                    }
                }
            }
        }
    }
}

/// A bore of radius 1 along Y through the bevel, on the line: the one round, less the bore under it.
#[test]
fn a_bore_through_the_line_is_cut_by_the_one_round() {
    let doc = Document::default();
    let at = Frame::new(Point3::new(3.0, -1.0, 12.0), Vec3::Y, Vec3::X).unwrap();
    let rod = (made::cylinder(&at, mm(1.0), mm(30.0), &doc).unwrap()).body;
    // the height of the round over the bore's strip at x = 3 + sin t, by the midpoint rule
    let n = 4000;
    let bore: f64 = (0..n)
        .map(|i| {
            let t = PI * ((f64::from(i) + 0.5) / f64::from(n) - 0.5);
            let x = 3.0 + fmath::sin(t);
            let high = 8.0 + (144.0 - (x - 12.0) * (x - 12.0)).sqrt();
            2.0 * fmath::cos(t) * fmath::cos(t) * high * PI / f64::from(n)
        })
        .sum();
    for line in [Line::None, Line::Across(12.0)] {
        let b = part(line);
        let b = boolean(&b, &rod, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc)).unwrap();
        for (r, s) in [(12.0, 12.0), (12.0, 9.0)] {
            let asks = rounds(&b.body, r, s);
            let got = blended(&b.body, &asks, &BlendOptions::default(), Proofs::Sample)
                .unwrap_or_else(|e| panic!("{line:?} {r}/{s}: {e}"));
            let (is, want) = (vol(&got.done.body), rounded(12.0, 12.0) - bore);
            assert!((is - want).abs() < 1e-6, "{line:?} {r}/{s}: {is} {want}");
            assert!(clean(&got.done.body), "{line:?} {r}/{s}");
        }
    }
}

/// A hair short of using the bevel up, and at it, the two rounds stand side by side, as right as on the whole bevel.
#[test]
fn two_rounds_that_leave_some_of_a_divided_bevel_stay_two() {
    for line in LINES {
        let b = part(line);
        for r in [8.0, half() - 1e-3, half()] {
            let got = blended(
                &b,
                &rounds(&b, r, r),
                &BlendOptions::default(),
                Proofs::Sample,
            )
            .unwrap_or_else(|e| panic!("{line:?} {r}: {e}"));
            let (is, want) = (vol(&got.done.body), rounded(r, r));
            assert!((is - want).abs() < 1e-6, "{line:?} {r}: {is} {want}");
            assert!(clean(&got.done.body), "{line:?} {r}");
        }
    }
}

/// Chamfers of 5 on the bevel 6 back, wider than it together: one plane through the two outer feet, 11 back
/// on both walls, or two that meet in a ridge, each through its own feet.
#[test]
fn two_chamfers_that_use_up_a_divided_bevel_are_those_of_the_whole_one() {
    let size = Size::Chamfer(Chamfer::Equal(mm(5.0)));
    // from the corner, each chamfer's plane goes through its foot 11 back on one wall and the bevel's
    // point 5 from its other edge, (x, f) and (f, x); the two cross where both are as far back
    let f = 5.0 / 2.0_f64.sqrt();
    let x = BACK - f;
    let ridge = x + (f - x) / ((11.0 - x) + f) * (11.0 - x);
    for (meet, gone) in [
        (ChamfersMeet::OnePlane, 11.0 * 11.0 / 2.0),
        (ChamfersMeet::Ridge, 11.0 * ridge),
    ] {
        let opts = BlendOptions {
            chamfers_meet: meet,
            ..BlendOptions::default()
        };
        for nets in [false, true] {
            for line in LINES {
                let b = part(line);
                let b = if nets { as_nets(&b) } else { b };
                let picks = [pieces(&b, TOP), pieces(&b, SIDE)].concat();
                let got = blended(&b, &[ask(picks, size.clone())], &opts, Proofs::Sample)
                    .unwrap_or_else(|e| panic!("{meet:?} {nets} {line:?}: {e}"));
                let (is, want) = (vol(&got.done.body), (800.0 - gone) * LONG);
                assert!(
                    (is - want).abs() < 1e-6,
                    "{meet:?} {nets} {line:?}: {is} {want}"
                );
                assert!(clean(&got.done.body), "{meet:?} {nets} {line:?}");
            }
        }
    }
}

/// Flats of other parts, each divided along, where no face is as wide as it looks, and across: the top of
/// a bar 10 wide, two flats in a row between the walls of a block, and a bevel beside a side too narrow for the
/// foot of its round.
#[test]
fn other_divided_flats_are_blended_as_whole_ones() {
    let bar = [[0.0, 0.0], [10.0, 0.0], [10.0, 20.0], [0.0, 20.0]];
    let two = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 20.0],
        [7.0, 20.0],
        [2.0, 18.0],
        [0.0, 13.0],
    ];
    // a bevel beside a top 3 wide: the round across it rests on the top's far edge
    let narrow = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 10.0],
        [9.0, 20.0],
        [6.0, 20.0],
        [0.0, 14.0],
    ];
    let round = |r: f64| Size::Radius(mm(r));
    let chamfer = |d: f64| Size::Chamfer(Chamfer::Equal(mm(d)));
    let corner = |r: f64| r * r * (1.0 - PI / 4.0);
    // (outline, the divided sides by where they start, the picked corners, size, the area left of the
    // section; where it is not worked out, the whole part's own answer is held to)
    for (at, flats, picks, size, left) in [
        (
            &bar[..],
            2..3,
            2..4,
            round(5.0),
            Some(200.0 - 2.0 * corner(5.0)),
        ),
        // two triangles of 5.5, which share one 1 wide and 0.5 high
        (
            &bar[..],
            2..3,
            2..4,
            chamfer(5.5),
            Some(200.0 - (5.5 * 5.5 - 0.25)),
        ),
        // the block's square corner, rounded as one
        (
            &two[..],
            3..5,
            3..6,
            round(12.0),
            Some(800.0 - corner(12.0)),
        ),
        (&two[..], 3..5, 3..6, chamfer(3.0), None),
        (&narrow[..], 4..5, 4..6, round(12.0), None),
    ] {
        let whole = pulled(at);
        let run = |b: &Brep, what: &str| {
            let edges = picks.clone().flat_map(|i| pieces(b, at[i])).collect();
            let got = blended(
                b,
                &[ask(edges, size.clone())],
                &BlendOptions::default(),
                Proofs::Sample,
            )
            .unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!(clean(&got.done.body), "{what}");
            vol(&got.done.body)
        };
        let want = run(&whole, &format!("{size:?} whole"));
        if let Some(left) = left {
            assert!((want - left * LONG).abs() < 1e-6, "{size:?}: {want}");
        }
        for along in [false, true] {
            let mut b = whole.clone();
            for i in flats.clone() {
                let (p, q) = (at[i], at[(i + 1) % at.len()]);
                let point =
                    |t: f64, z: f64| [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1]), z];
                let n = if along {
                    [q[0] - p[0], q[1] - p[1], 0.0]
                } else {
                    [0.0, 0.0, 1.0]
                };
                b = divided(&b, point(0.3, 1.0), point(0.5, 12.0), n);
            }
            let what = format!("{size:?} along {along}");
            let is = run(&b, &what);
            assert!((is - want).abs() < 1e-6, "{what}: {is} {want}");
        }
    }
}

/// The order of the picks, how they are shared out among requests and where the part stands say nothing.
#[test]
fn the_order_of_the_picks_says_nothing() {
    for line in [Line::Across(12.0), Line::Slanted, Line::Two, Line::AllRound] {
        let b = part(line);
        let mut each: Vec<EdgeId> = [pieces(&b, TOP), pieces(&b, SIDE)].concat();
        for turn in 0..2 {
            let size = Size::Radius(mm(12.0));
            let whole = [ask(each.clone(), size.clone())];
            one_round(&b, &whole, 12.0, 12.0, &format!("{line:?} {turn}"));
            let apart: Vec<BlendAsk> = (each.iter()).map(|&e| ask(vec![e], size.clone())).collect();
            let what = format!("{line:?} {turn}, a request each");
            one_round(&b, &apart, 12.0, 12.0, &what);
            each.reverse();
        }
        let mut unlike = rounds(&b, 9.0, 13.0);
        unlike.reverse();
        one_round(
            &b,
            &unlike,
            9.0,
            13.0,
            &format!("{line:?}, the larger first"),
        );
    }
}

/// Far from the origin and turned, where the two pieces' planes are records of their own.
#[test]
fn a_divided_bevel_far_out_and_turned_is_rounded_as_one() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, 0.5, 0.81), 0.7).unwrap();
    let shift = Affine::translation(Vec3::new(3000.0, -1700.0, 900.0));
    for line in LINES {
        for nets in [false, true] {
            let here = part(line);
            let here = if nets { as_nets(&here) } else { here };
            let picks = rounds(&here, 12.0, 12.0);
            let b = moved(&moved(&here, &turn), &shift);
            for proofs in MODES {
                let got = blended(&b, &picks, &BlendOptions::default(), proofs)
                    .unwrap_or_else(|e| panic!("{line:?} nets {nets}: {e}"));
                let (is, want) = (vol(&got.done.body), rounded(12.0, 12.0));
                assert!(
                    (is - want).abs() < 1e-5,
                    "{line:?} nets {nets}: {is} {want}"
                );
                assert!(clean(&got.done.body), "{line:?} nets {nets}");
            }
        }
    }
}

/// Where only one side of the line is picked, or its two sides at two sizes, the line parts what was asked:
/// no piece takes the other's size. Refused today; a body that comes out is each piece's own.
#[test]
fn a_line_that_parts_the_picks_is_kept() {
    let b = part(Line::Across(12.0));
    let (top, side) = (pieces(&b, TOP), pieces(&b, SIDE));
    let half = |i: usize, r: f64| ask(vec![top[i], side[i]], Size::Radius(mm(r)));
    let corner = |r: f64| r * r * (1.0 - PI / 4.0);
    let bevel = BACK * BACK / 2.0;
    // the area gone over the first 12 and over the rest
    for (what, asks, gone) in [
        (
            "one piece of each",
            vec![half(0, 12.0)],
            [corner(12.0), bevel],
        ),
        (
            "two sizes",
            vec![half(0, 12.0), half(1, 14.0)],
            [corner(12.0), corner(14.0)],
        ),
    ] {
        match blended(&b, &asks, &BlendOptions::default(), Proofs::Sample) {
            Err(e) => assert!(
                !matches!(e, InsertError::Exhausted(_) | InsertError::Stopped),
                "{what}: {e}"
            ),
            Ok(got) => {
                let is = vol(&got.done.body);
                // the pieces in the order of the line's two sides, or the other way round
                let want = [[gone[0], gone[1]], [gone[1], gone[0]]]
                    .map(|[a, b]| 800.0 * LONG - a * 12.0 - b * (LONG - 12.0));
                assert!(want.iter().any(|w| (is - w).abs() < 1e-6), "{what}: {is}");
                assert!(clean(&got.done.body), "{what}");
            }
        }
    }
}

/// A budget spent and a stop come out as themselves, and the work named is enough.
#[test]
fn the_joining_is_paid_for_and_stops() {
    let b = part(Line::Across(12.0));
    let asks = rounds(&b, 12.0, 12.0);
    let run = |units: u64, stop: &Stop| {
        let (doc, mut scratch) = (Document::default(), Scratch::new());
        let settings = Settings::new().with_budget(units);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        blend_with(&b, &asks, &BlendOptions::default(), &mut cx)
    };
    // the least grant that builds, by halving
    let (mut low, mut high) = (0, u64::from(u32::MAX));
    while high - low > 1 {
        let mid = low + (high - low) / 2;
        match run(mid, &Stop::new()) {
            Ok(_) => high = mid,
            Err(InsertError::Exhausted(_)) => low = mid,
            Err(e) => panic!("{mid}: {e}"),
        }
    }
    assert!(low > 0, "{low}");
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        run(u64::from(u32::MAX), &stop),
        Err(InsertError::Stopped)
    ));
}
