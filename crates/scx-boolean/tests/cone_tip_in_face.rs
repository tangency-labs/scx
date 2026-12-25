// Written for solidcorex. Apache-2.0.
//! The pin's #34763 (solidcraft#32208): a cone (base radius 15, height 20, apex up) whose apex
//! sits 2e-5 or 5e-5 inside a block's underside, joined to and met with the block, at sizes 1
//! and 1000. The underside cuts the cone in a circle of radius `r = 15/20 d`; the tip above it is
//! `pi/3 r^2 d`. Joined: the block and the cone less the tip, 8 faces,
//! 15 edges (the block's 12, two circles, the cone's seam) and 10 vertices. Met: the tip, 2 of
//! each, and in scx's records a third edge, the collapsed one that marks the cone's pole at the
//! apex.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use core::fmt::Write;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

/// `op`'s faces, edges with a curve, collapsed edges and vertices, its volume, and what is wrong with it: a finding of the
/// Full check, or a recorded accuracy over twice the body's resolution (the pin's bound on an
/// edge's tolerance; it gave the circle 9.79e-5).
fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<([usize; 4], f64, String), String> {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .body;
    let collapsed = body
        .edges()
        .filter(|e| *e.shape() == EdgeShape::Collapsed)
        .count();
    let counts = [
        body.faces().count(),
        body.edges().count() - collapsed,
        collapsed,
        body.vertices().count(),
    ];
    let mut wrong = String::new();
    let report = scx_check::check(&body, &mut cx, Scope::Full).map_err(|e| format!("{e:?}"))?;
    if !report.is_clean() || report.class != Class::Solid {
        wrong = format!("{report:?}").chars().take(600).collect();
    }
    // `None` is within the resolution
    let most = 2.0 * body.resolution().zone().mm();
    let edges = body.edges().filter_map(scx_brep::Edge::accuracy);
    let uses = body
        .faces()
        .flat_map(scx_brep::Face::uses)
        .filter_map(scx_brep::Use::bound);
    let vertices = body.vertices().filter_map(scx_brep::Vertex::accuracy);
    for r in edges.chain(uses).chain(vertices) {
        let acc = r.acc.length().mm();
        if acc > most {
            let _ = write!(wrong, " accuracy {acc:e} over {most:e}");
        }
    }
    let volume = scx_mass::volume(
        &body,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("volume: {e:?}"))?
    .value;
    Ok((counts, volume, wrong))
}

fn moved(b: &Brep, map: &Affine) -> Brep {
    let doc = Document::with_resolution(b.resolution());
    let mut d = b.edit();
    d.transform(map, &doc).unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

/// The issue's exact rotation, its axes' images, moved by `to`.
fn turned(to: [f64; 3]) -> Affine {
    let t = 1.0 / 3.0;
    Affine::from_axes(
        Vec3::new(t, 2.0 * t, -2.0 * t),
        Vec3::new(2.0 * t, t, 2.0 * t),
        Vec3::new(2.0 * t, -2.0 * t, -t),
        Point3::new(to[0], to[1], to[2]),
    )
}

#[test]
fn a_cones_tip_a_hair_inside_a_face_is_joined_and_met() {
    let doc = Document::default();
    let poses = [
        ("as built", None),
        ("turned", Some(turned([0.0; 3]))),
        ("turned far", Some(turned([1e5, -2e5, 5e4]))),
    ];
    let mut failures = Vec::new();
    for s in [1.0, 1000.0] {
        for d in [2e-5, 5e-5] {
            for (pose, map) in &poses {
                let (r0, h) = (15.0 * s, 20.0 * s);
                let mut c = cone(
                    &at([30.0 * s, 20.0 * s, 0.0]),
                    [mm(r0), mm(0.0)],
                    mm(h),
                    &doc,
                )
                .unwrap()
                .body;
                let size = [60.0 * s, 40.0 * s, 25.0 * s];
                let mut b = block(&at([0.0, 0.0, h - d]), size.map(mm), &doc)
                    .unwrap()
                    .body;
                if let Some(map) = map {
                    (c, b) = (moved(&c, map), moved(&b, map));
                }
                let r = r0 / h * d;
                let tip = PI / 3.0 * r * r * d;
                let whole = size.iter().product::<f64>() + PI / 3.0 * r0 * r0 * h - tip;
                for (op, counts, want) in [
                    (BooleanOp::Union, [8, 15, 0, 10], whole),
                    (BooleanOp::Intersect, [2, 2, 1, 2], tip),
                ] {
                    let got = run(&c, &b, op);
                    match got {
                        Ok((n, v, f))
                            if n == counts
                                && f.is_empty()
                                && v > 0.0
                                && (v - want).abs() <= 1e-6 * want => {}
                        got => failures
                            .push(format!("{s} {d:e} {pose} {op:?}: {got:?}, want {want:e}")),
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// PF9299: what a cone's tip `2e-5` inside a face leaves in common with the block is a cone two
/// resolutions high on a disc of radius `1.5e-5`: each ray passes within coincidence of the
/// disc's rim, so the Full check states that it did not settle which way the shell faces, and
/// finds nothing. The body is clean, and is not said to be proved.
#[test]
fn a_cone_s_tip_two_resolutions_deep_owes_its_side() {
    use scx_num::cert::Owed;
    let doc = Document::default();
    let c = cone(&at([30.0, 20.0, 0.0]), [mm(15.0), mm(0.0)], mm(20.0), &doc).unwrap();
    let b = block(
        &at([0.0, 0.0, 20.0 - 2e-5]),
        [60.0, 40.0, 25.0].map(mm),
        &doc,
    )
    .unwrap();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let tip = boolean(&c.body, &b.body, BooleanOp::Intersect, &mut cx).unwrap();
    let found = scx_check::check(&tip.body, &mut cx, Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert!(!found.is_proved(), "{found:?}");
    assert!(
        found.unchecked.iter().any(|(_, o)| *o == Owed::ShellFacing),
        "{found:?}"
    );
}

/// A cone 0.2 high and `r0` wide at its base whose tip stands `d` past a block's face, the
/// circle there of radius `r = d r0 / 0.2`, `op`ed with the block. The cone leans by `lean`
/// about its tip.
fn tip_past(
    r0: f64,
    d: f64,
    lean: f64,
    op: BooleanOp,
) -> Result<([usize; 4], f64, String), String> {
    let [c, b] = tip_and_block(r0, d, lean);
    run(&c, &b, op)
}

/// [`tip_past`]'s cone and block.
fn tip_and_block(r0: f64, d: f64, lean: f64) -> [Brep; 2] {
    tall_tip_and_block(r0, 0.2, d, (lean, -0.5 * PI))
}

/// A cone `h` high, `r0` wide at its base, leaning by `lean` about its tip towards the angle
/// `to` from its seam, and a block whose face its tip stands `d` past.
fn tall_tip_and_block(r0: f64, h: f64, d: f64, (lean, to): (f64, f64)) -> [Brep; 2] {
    let doc = Document::default();
    let c = cone(&at([0.0; 3]), [mm(r0), mm(0.0)], mm(h), &doc).unwrap();
    let half = 1.0 + 2.0 * d * fmath::tan(lean);
    let under = at([-half, -half, h - d]);
    let b = block(
        &under,
        [2.0 * half, 2.0 * half, (2.0 * d).max(1.0)].map(mm),
        &doc,
    )
    .unwrap();
    let about = Vec3::new(-fmath::sin(to), fmath::cos(to), 0.0);
    let turn = Affine::rotation(Point3::new(0.0, 0.0, h), about, lean).unwrap();
    [moved(&c.body, &turn), b.body]
}

/// The circle a face cuts from a slim cone's tip may be narrower than the tip is deep: where
/// its radius is under the resolution but its width is not, the tip is met, joined and cut off
/// there (the pin's #37237, whose depths are 1.01e-5 and more: within 1e-5 the two touch).
#[test]
fn a_slim_cones_tip_past_a_face_is_cut_off_there() {
    let whole = |r0: f64| PI / 3.0 * r0 * r0 * 0.2;
    let mut failures = Vec::new();
    for (r0, d) in [
        (0.15, 1.01e-5),
        (0.15, 1.3e-5),
        (0.075, 2e-5),
        (0.0075, 3e-4),
    ] {
        let r = r0 / 0.2 * d;
        let tip = PI / 3.0 * r * r * d;
        for (op, counts, want, tol) in [
            (
                BooleanOp::Union,
                [8, 15, 0, 10],
                4.0 + whole(r0) - tip,
                1e-9,
            ),
            (BooleanOp::Intersect, [2, 2, 1, 2], tip, 1e-6 * tip),
            (
                BooleanOp::Subtract,
                [3, 3, 0, 2],
                whole(r0) - tip,
                1e-9 * whole(r0),
            ),
        ] {
            match tip_past(r0, d, 0.0, op) {
                Ok((n, v, f)) if n == counts && f.is_empty() && (v - want).abs() <= tol => {}
                got => failures.push(format!("{r0} {d:e} {op:?}: {got:?}, want {want:e}")),
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// Where every point of that circle is within the resolution of the cone's seam no edge can
/// stand for it, and every operation says so. The cone less the block kept its tip, up to 1.3e-4 past the face, and
/// nothing told.
#[test]
fn a_tip_whose_circle_is_narrower_than_the_resolution_is_refused() {
    // the last's is an ellipse 1.02e-5 by 9.6e-6
    for (r0, d, lean) in [
        (0.0075, 1.1e-5, 0.0),
        (0.0075, 1.2e-4, 0.0),
        (0.075, 1.1e-5, 0.0),
        (0.03, 3e-5, 0.35),
    ] {
        for op in [BooleanOp::Union, BooleanOp::Intersect, BooleanOp::Subtract] {
            let got = tip_past(r0, d, lean, op);
            let want = Err("Refused(ShorterThanResolution)".to_owned());
            assert_eq!(got, want, "{r0} {d:e} {lean} {op:?}");
        }
    }
}

/// `op` under `proofs`, clean in Full: its faces, whether a vertex stands at the cone's `apex`,
/// and whether an edge runs round it within the resolution of the plane `z = face`.
fn tip_of(
    [a, b]: [&Brep; 2],
    op: BooleanOp,
    proofs: Proofs,
    (apex, face): (Point3, f64),
) -> Result<(usize, bool, bool), String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .body;
    let report = scx_check::check(&body, &mut cx, Scope::Full).map_err(|e| format!("{e:?}"))?;
    if !report.is_clean() || report.class != Class::Solid {
        return Err(format!("{report:?}").chars().take(300).collect());
    }
    // no corner of the block is as near
    let near = (0.5 * (apex.z - face)).min(0.1);
    let tip = (body.vertices()).any(|v| v.point().distance(apex) <= near);
    let cut = body.edges().any(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => [0.0, 0.3, 0.7].iter().all(|f| {
            let p = curve.point(interval.min() + interval.length() * f);
            (p.z - face).abs() <= 1e-5 && p.distance(apex) <= 3.0 * (apex.z - face) + 1e-3
        }),
        EdgeShape::Collapsed => false,
    });
    Ok((body.faces().count(), tip, cut))
}

/// Whether every operation cuts the tip off, with an edge round it and the apex gone from the
/// cone less the block and from the union (`true`), or every one is refused as shorter than the
/// resolution (`false`); else what each gave. In both orders, the apex `h` high and `d` past.
fn cut_or_refused(pair: &[Brep; 2], h: f64, d: f64, proofs: Proofs) -> Result<bool, String> {
    let asks = [
        (0, BooleanOp::Subtract, (3, false, true)),
        (1, BooleanOp::Subtract, (7, true, true)),
        (0, BooleanOp::Intersect, (2, true, true)),
        (1, BooleanOp::Intersect, (2, true, true)),
        (0, BooleanOp::Union, (8, false, true)),
        (1, BooleanOp::Union, (8, false, true)),
    ];
    let at = (Point3::new(0.0, 0.0, h), h - d);
    let got = asks.map(|(first, op, _)| tip_of([&pair[first], &pair[1 - first]], op, proofs, at));
    let short = Err("Refused(ShorterThanResolution)".to_owned());
    if got.iter().all(|g| *g == short) {
        Ok(false)
    } else if got.iter().zip(&asks).all(|(g, a)| *g == Ok(a.2)) {
        Ok(true)
    } else {
        Err(format!("{got:?}"))
    }
}

/// Through the width at which an edge can stand for the section, upright and leaning, in both
/// proof modes and both orders: either all six operations cut the tip there, with an edge round
/// it and the apex gone from the cone less the block and from the union, or all six are refused.
/// Between the two the cone less the block once kept its tip, clean in Full. The volume is not
/// asked: the whole tip is under any bound on it.
#[test]
fn a_tip_is_cut_off_or_refused_at_every_width() {
    let mut failures = Vec::new();
    for (lean, d) in [
        (0.0, 1.5e-5),
        (0.02, 1.05e-5),
        (0.35, 1.5e-5),
        (0.35, 1.2e-4),
        (0.65, 3e-5),
    ] {
        // 7e-6 to 1.45e-5 wide square to the axis; and one either side of the circle's own bound
        let mut radii: Vec<f64> = (0..16)
            .map(|i| 0.2 * 0.5 * (7e-6 + 5e-7 * f64::from(i)) / d)
            .collect();
        if (lean, d) == (0.35, 1.5e-5) {
            radii.extend([0.062_311_723_285_542_81, 0.062_937_971_760_774_4]);
        }
        let (mut cut, mut refused) = (0, 0);
        for r0 in radii {
            let pair = tip_and_block(r0, d, lean);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                match cut_or_refused(&pair, 0.2, d, proofs) {
                    Ok(true) => cut += 1,
                    Ok(false) => refused += 1,
                    Err(got) => failures.push(format!("{lean} {d:e} {r0} {proofs:?}: {got}")),
                }
            }
        }
        if cut == 0 || refused == 0 {
            failures.push(format!("{lean} {d:e}: {cut} cut, {refused} refused"));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// Cones so slim that the square of their half angle is lost beside one: a needle under the
/// resolution wide and 240 long is refused (it stayed on, clean in Full), and one several
/// times as wide is cut.
#[test]
fn a_very_slim_cones_tip_is_cut_off_or_refused() {
    for (r0, h, d, cut) in [
        (1e-4, 5e3, 240.0, false),
        (2e-5, 1e3, 240.0, false),
        (2e-3, 1e5, 240.0, false),
        (1e-4, 2e4, 900.0, false),
        (1e-4, 2e4, 5e3, true),
        (5e-4, 1e5, 1e4, true),
    ] {
        let pair = tall_tip_and_block(r0, h, d, (0.0, 0.0));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = cut_or_refused(&pair, h, d, proofs);
            assert_eq!(got, Ok(cut), "{r0:e} {h:e} {d:e} {proofs:?}");
        }
    }
}

/// An ellipse that passes the cone's axis 4.999e-6 off, inside half the resolution, has no
/// pcurve on the cone, wherever about the axis it passes: refused by name for every way the
/// cone leans.
#[test]
fn an_ellipse_beside_the_axis_is_refused_whichever_way_the_cone_leans() {
    let step = PI / 64.0;
    for to in [
        0.0,
        step,
        0.5 * PI - step,
        0.5 * PI,
        0.5 * PI + step,
        PI - step,
        PI,
        PI + step,
    ] {
        let d = 1.352_528_560_673_854_1e-5;
        let pair = tall_tip_and_block(0.05, 0.2, d, (1.1, to));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = cut_or_refused(&pair, 0.2, d, proofs);
            assert_eq!(got, Ok(false), "{to} {proofs:?}");
        }
    }
}

/// The slope, the lean, the way the cone leans from its seam and the depth of tips whose ellipse
/// passes the cone's axis 5.0e-6 to 9e-6 off.
const LEANING: [(f64, f64, f64, f64); 7] = [
    (0.766_391_317_110_994_8, 0.5, -0.5 * PI, 1.005e-5),
    (0.4, 0.9, 0.0, 1.198_801_707_760_320_5e-5),
    (0.25, 1.1, 0.0, 1.387_667_908_250_647_6e-5),
    (
        0.25,
        1.1,
        0.441_786_466_911_064_66,
        1.387_667_908_250_647_6e-5,
    ),
    (0.25, 0.8, PI, 1.977_419_614_137_139e-5),
    (0.1, 1.3, 0.5 * PI, 3e-5),
    (0.4, 0.9, PI, 1.7e-5),
];

/// A leaning cone cut so near its apex that the ellipse passes the axis at about the resolution
/// is cut there, though every edge is long enough for it. Two readings refused it with a defect:
/// the ellipse's end on the seam, within twice the resolution of the apex, was taken for an end at
/// the pole, where `u` may not turn (`Build`, the first two); and the seam and the ellipse for a
/// touch, by the ellipse's curvature alone (`Trace` or `pcurve_loop_winds`, the rest). The met tip
/// is a third of the ellipse times the depth.
#[test]
fn a_leaning_cones_tip_is_cut_where_its_ellipse_passes_just_off_the_axis() {
    let mut failures = Vec::new();
    for (k, lean, to, d) in LEANING {
        let pair = tall_tip_and_block(0.2 * k, 0.2, d, (lean, to));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            match cut_or_refused(&pair, 0.2, d, proofs) {
                Ok(true) => {}
                got => failures.push(format!("{k} {lean} {to} {d:e} {proofs:?}: {got:?}")),
            }
        }
        let (sin, cos) = fmath::sin_cos(lean);
        let e = cos * cos - k * k * sin * sin;
        let want = PI * k * k * d * d * d / (3.0 * e * e.sqrt());
        match run(&pair[0], &pair[1], BooleanOp::Intersect) {
            Ok(([2, 2, 1, 2], v, f)) if f.is_empty() && (v / want - 1.0).abs() <= 1e-6 => {}
            got => failures.push(format!("{k} {lean} {to} {d:e}: {got:?}, want {want:e}")),
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The block bored through where the tip is: the two are apart, whichever is first, and the
/// tip's size says nothing. The cone's seam runs by its apex, so the plane's hole is asked too.
#[test]
fn a_slim_cones_tip_in_a_plates_hole_misses_the_plate() {
    let doc = Document::default();
    let rod = cylinder(&at([0.0, 0.0, 0.1]), mm(0.25), mm(2.0), &doc).unwrap();
    for (r0, d, lean) in [
        (0.0075, 1.2e-4, 0.0),
        (0.062_311_723_285_542_81, 1.5e-5, 0.35),
        (0.075, 2e-5, 0.0),
    ] {
        let [c, b] = tip_and_block(r0, d, lean);
        let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let plate = boolean(&b, &rod.body, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let counts = |x: &Brep, y: &Brep, op| -> [usize; 4] {
            let doc = Document::default();
            let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = boolean(x, y, op, &mut cx).unwrap().body;
            if body.faces().count() == 0 {
                return [0; 4];
            }
            let (n, _, wrong) = run(x, y, op).unwrap();
            assert!(wrong.is_empty(), "{r0} {op:?}: {wrong}");
            n
        };
        for [x, y, less] in [[&c, &plate, &c], [&plate, &c, &plate]] {
            assert_eq!(counts(x, y, BooleanOp::Union), [9, 17, 1, 12], "{r0}");
            assert_eq!(counts(x, y, BooleanOp::Intersect), [0; 4], "{r0}");
            let whole = less.faces().count();
            assert_eq!(counts(x, y, BooleanOp::Subtract)[0], whole, "{r0}");
        }
    }
}
