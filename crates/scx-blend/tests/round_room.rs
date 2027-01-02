// Written for solidcorex. Apache-2.0.
//! A round with no room beside a rounded corner (#4170): where the ball is stuck between the wall it
//! stands on and the side beyond the corner before the end face, the round is refused, naming that side and
//! a size that builds.
//!
//! The rim: the block `[0, 60] x [0, 50] x [0, 30]`, its top edge at `x = 0` rounded 3, a hole of 2.5 about
//! `(7, -1.75)`. A ball `r` is `2.5 + r` from the hole's axis and at least `r` from the side `x = 0`. On the end
//! face `y = 0` both hold to `(7 - r)^2 = (2.5 + r)^2 - 1.75^2`, so `r = 45.8125 / 19`.
//!
//! From the corner's own radius up nothing rolls in it, and the two rounds trim each other (row `PF12262`).
//! What a round takes off there is integrated without a kernel: over the plan, how far the round alone goes
//! under the corner's.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, EdgeOverflow, FitSite, InsertError, RollWhy, Size, blend, blend_with,
};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, block, cylinder, extrude};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

/// The block's height.
const TOP: f64 = 30.0;

/// The resolution, which the named size is under the limit by.
const STEP: f64 = 1e-5;

/// The limit of the rim.
const RIM: f64 = 45.8125 / 19.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A frame at `o`, its z up and its x turned `turn` degrees from the body's.
fn up(o: [f64; 3], turn: f64) -> Frame {
    let (sin, cos) = fmath::sin_cos(turn.to_radians());
    let [x, y, z] = o;
    let axis = Vec3::new(0.0, 0.0, 1.0);
    Frame::new(Point3::new(x, y, z), axis, Vec3::new(cos, sin, 0.0)).unwrap()
}

fn bx(o: [f64; 3], sizes: [f64; 3]) -> Brep {
    let doc = Document::default();
    block(&up(o, 0.0), sizes.map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edges every sample of which `on` holds for.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4)
                .all(|k| on(curve.point(interval.min() + interval.length() * f64::from(k) / 4.0))),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// `edges` of `body` rounded `size`, the result fully checked.
fn rounded_by(
    body: &Brep,
    edges: &[EdgeId],
    size: f64,
    proofs: Proofs,
    opts: &BlendOptions,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(size)),
        section: Section::Circle,
    }];
    let out = blend_with(body, &asks, opts, &mut cx)?.done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{size}: {report:?}");
    assert!(report.is_clean(), "{size}: {report:?}");
    Ok(out)
}

/// `raw` with its top edge at `x = 0` rounded `big`.
fn cornered(raw: &Brep, big: f64) -> Brep {
    let corner = edges(raw, |q| q.x.abs() < 1e-9 && (q.z - TOP).abs() < 1e-9);
    rounded_by(raw, &corner, big, Proofs::Prove, &BlendOptions::default()).unwrap()
}

/// The block with its hole, the hole's seam `seam` degrees from `+x`.
fn holed(seam: f64) -> Brep {
    let block = cornered(&bx([0.0; 3], [60.0, 50.0, TOP]), 3.0);
    let doc = Document::default();
    let rod = cylinder(
        &up([7.0, -1.75, -1.0], seam),
        mm(2.5),
        mm(TOP + 2.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    joined(&block, &rod, BooleanOp::Subtract)
}

/// The edges of the hole's rim on the top.
fn rim(body: &Brep) -> Vec<EdgeId> {
    edges(body, |q| {
        (fmath::hypot(q.x - 7.0, q.y + 1.75) - 2.5).abs() < 1e-6 && (q.z - TOP).abs() < 1e-7
    })
}

/// A wall `50` long, `thin` thick at `y = 0` and `thick` at the other end, its top edge at `x = 0` rounded
/// `big`, and its other top edge.
fn wall(thin: f64, thick: f64, big: f64) -> (Brep, Vec<EdgeId>) {
    let p = Point2::new;
    let corners = [p(0.0, 0.0), p(thin, 0.0), p(thick, 50.0), p(0.0, 50.0)];
    let sides = (0..4)
        .map(|k| Segment::line(corners[k], corners[(k + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(TOP));
    let raw = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let body = cornered(&raw, big);
    let far = edges(&body, |q| {
        (q.x - thin - (thick - thin) * q.y / 50.0).abs() < 1e-7 && (q.z - TOP).abs() < 1e-7
    });
    (body, far)
}

/// The size named by the refusal `made` is, which names the side `x = 0`.
fn named(body: &Brep, made: Result<Brep, InsertError>, what: &str) -> f64 {
    told(body, made, what).0
}

/// [`named`], and the larger size told to build.
fn told(body: &Brep, made: Result<Brep, InsertError>, what: &str) -> (f64, Option<f64>) {
    let Err(InsertError::TooLarge { fits, site, .. }) = made else {
        panic!("{what}: {:?}", made.map(|_| "built"));
    };
    let site = site.unwrap_or_else(|| panic!("{what}: no place"));
    let at = site.at.unwrap();
    assert!(at.x.abs() < 1e-6 && at.y.abs() < 1e-6, "{what}: {at:?}");
    let side = body.face(site.face).unwrap().inner_point().unwrap();
    assert!(side.x.abs() < 1e-6, "{what}: {side:?}");
    (fits, site.from)
}

/// That `made` is built, `off` less than `body`.
fn takes(body: &Brep, made: Result<Brep, InsertError>, off: f64, what: &str) {
    let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let got = crate::sc::vol(body) - crate::sc::vol(&made);
    assert!((got - off).abs() < 2e-6, "{what}: {got} for {off}");
}

/// Every size from the limit to a step under the corner's radius is refused, wherever the hole's seam is,
/// with the corner's radius, which builds. No smaller size is told: the one a step under the limit, whose
/// foot changes to the corner's round a hair before the side, is refused by name (#2724). One of 2.4 builds.
#[test]
fn a_rims_round_stuck_beside_a_rounded_corner_is_refused() {
    for seam in [0.0, 35.13, 90.0, 130.0, 200.0] {
        let body = holed(seam);
        let ring = rim(&body);
        assert!(!ring.is_empty());
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let ask = |size| rounded_by(&body, &ring, size, proofs, &BlendOptions::default());
            for size in [RIM, RIM + STEP, 2.42, 2.7, 2.99, 3.0 - STEP] {
                let what = format!("seam {seam}, {size}, {proofs:?}");
                let (fits, from) = told(&body, ask(size), &what);
                assert!(fits.abs() < 1e-12, "{what}: {fits}");
                assert_eq!(from, Some(3.0), "{what}");
            }
            let what = format!("seam {seam}, {proofs:?}");
            let hair = ask(RIM - STEP);
            assert!(parted(&hair), "{what}: {hair:?}");
            takes(&body, ask(2.4), 7.218_775, &what);
            takes(&body, ask(3.0), 12.008_576, &what);
        }
        let back: Vec<EdgeId> = ring.iter().rev().copied().collect();
        let made = rounded_by(&body, &back, 2.7, Proofs::Prove, &BlendOptions::default());
        named(&body, made, "picked the other way round");
    }
}

/// Whether `made` is refused because the end face cuts the section its foot changes support at.
fn parted(made: &Result<Brep, InsertError>) -> bool {
    matches!(
        made,
        Err(InsertError::Unrolled {
            why: RollWhy::PartedEnd { .. },
            ..
        })
    )
}

/// The refusal's words tell the larger size, and that no smaller one was shown to build.
#[test]
fn the_refusal_tells_the_corners_radius_and_that_no_smaller_size_is_named() {
    let body = holed(35.13);
    let made = rounded_by(
        &body,
        &rim(&body),
        2.7,
        Proofs::Prove,
        &BlendOptions::default(),
    );
    let said = made.unwrap_err().to_string();
    assert!(
        said.contains("no smaller size shown to build is named"),
        "{said}"
    );
    assert!(said.contains("it builds at 3 mm"), "{said}");
}

/// The size named builds, and so does one a step under it; one a step over is refused.
#[test]
fn the_size_named_beside_a_rounded_corner_builds() {
    let (body, picks) = wall(4.5, 4.5, 3.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let ask = |size: f64| rounded_by(&body, &picks, size, proofs, &BlendOptions::default());
        let fits = named(&body, ask(2.7), "even wall");
        assert!(fits > 2.0, "{fits}");
        for size in [fits, fits - STEP] {
            let made = ask(size);
            assert!(made.is_ok(), "{proofs:?} {size}: {made:?}");
        }
        named(&body, ask(fits + STEP), "even wall");
    }
}

/// Both sizes are tried on the one budget: the work told is enough, one unit less is not, and on a grant
/// that ends within the trials the second is given no more than the first left. So too where the first is
/// not built (the even wall, where no round of the corner's radius is).
#[test]
fn the_two_sizes_are_tried_on_one_budget() {
    let body = holed(35.13);
    let ring = rim(&body);
    let (even, far) = wall(4.5, 4.5, 3.0);
    for (what, body, picks, fitting, from) in [
        ("rim", &body, &ring, false, Some(3.0)),
        ("even wall", &even, &far, true, None),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let on = |grant: Option<u64>| {
                let doc = Document::default();
                let settings = Settings::new().with_proofs(proofs);
                let settings = match grant {
                    Some(units) => settings.with_budget(units),
                    None => settings,
                };
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let asks = [BlendAsk {
                    edges: picks.clone(),
                    size: Size::Radius(mm(2.7)),
                    section: Section::Circle,
                }];
                let made = blend_with(body, &asks, &BlendOptions::default(), &mut cx);
                let refused = made.map(|_| ()).unwrap_err();
                (refused, scratch.charged() + scratch.unreported())
            };
            let what = format!("{what} {proofs:?}");
            let (refused, all) = on(None);
            let InsertError::TooLarge { fits, site, .. } = refused else {
                panic!("{what}: {refused:?}");
            };
            assert_eq!(fits > 2.0, fitting, "{what}: {fits}");
            assert_eq!(site.unwrap().from, from, "{what}");
            assert_eq!(on(Some(all)), (refused, all), "{what}");
            // the last two end in the second trial, the others before it. A blend alone goes up to a
            // seventh past a short grant here, by steps that share one inside it (the even wall under
            // Sample, where the look at the judged rails' feet is in what it tells)
            for (grant, past) in [
                (all / 4, all / 12),
                (all / 2, all / 12),
                (all * 3 / 4, all / 7),
                (all * 19 / 20, all / 100),
                (all - 1, 1),
            ] {
                let (short, work) = on(Some(grant));
                assert!(
                    matches!(short, InsertError::Exhausted(_)),
                    "{what} {grant}: {short:?}"
                );
                assert!(work <= grant + past, "{what}: {work} of {all} on {grant}");
            }
        }
    }
}

/// The straight edge of a wall is judged as a rim is: half of a wall of one thickness, and refused too
/// where it gets thicker away from the end, up to the corner's radius.
#[test]
fn a_straight_round_has_the_same_limit() {
    let (body, far) = wall(4.5, 4.5, 3.0);
    for size in [2.25, 2.3, 2.7, 2.99] {
        let made = rounded_by(&body, &far, size, Proofs::Prove, &BlendOptions::default());
        let (fits, from) = told(&body, made, "even");
        assert!((fits - (2.25 - STEP)).abs() < 1e-9, "{fits}");
        // a round of 3 leaves nothing of the flat along the whole wall, and is refused too
        assert_eq!(from, None);
    }
    // 4.5 thick at the end face and thicker away from it: the limit is 2.198. The rounds under it are not
    // all built yet, so the rule tells no smaller size
    let (body, far) = wall(4.5, 20.0, 3.0);
    let ask = |size: f64| rounded_by(&body, &far, size, Proofs::Prove, &BlendOptions::default());
    for size in [2.7, 3.0 - STEP] {
        match ask(size) {
            made @ Err(InsertError::TooLarge {
                site: Some(FitSite { from: Some(_), .. }),
                ..
            }) => {
                assert_eq!(told(&body, made, "tapered").1, Some(3.0));
            }
            // the trace stalls on the corner's round first: the size whose foot, square to the
            // edge from its end, stays on the flat is told and builds
            Err(InsertError::TooLarge { fits, .. }) => {
                let flat = 1.5 * fmath::hypot(50.0, 15.5) / 50.0;
                assert!(
                    flat - 0.02 < fits && fits < flat,
                    "{size}: {fits} of {flat}"
                );
                assert!(ask(fits).is_ok(), "{size}: {fits}");
            }
            made => panic!("tapered {size}: {made:?}"),
        }
    }
    takes(&body, ask(3.0), 101.026_553, "tapered");
    takes(&body, ask(3.5), 137.395_755, "tapered");
    // beside a small round the foot stays on the flat up to 4.5 - 0.5
    let (body, far) = wall(4.5, 4.5, 0.5);
    for size in [2.7, 4.0 - STEP, 4.0] {
        let made = rounded_by(&body, &far, size, Proofs::Prove, &BlendOptions::default());
        assert!(made.is_ok(), "{size}: {made:?}");
    }
}

/// Asking to roll past far edges gives the round no more room: there is no edge to roll past.
#[test]
fn a_round_with_no_room_is_refused_in_both_styles() {
    let body = holed(35.13);
    for edge_overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        let opts = BlendOptions {
            edge_overflow,
            ..BlendOptions::default()
        };
        let made = rounded_by(&body, &rim(&body), 2.7, Proofs::Prove, &opts);
        named(&body, made, &format!("{edge_overflow:?}"));
    }
}

/// No silent body past the limit where the faces are splines, one kind at a time and all of them.
#[test]
fn a_round_with_no_room_is_refused_on_spline_copies() {
    let drawn = holed(35.13);
    let is = |s: &Surface, up: bool| match s {
        Surface::Plane(p) => !up && p.frame().z().as_vec().z.abs() > 0.5,
        Surface::Cylinder(c) => up == (c.frame().z().as_vec().z.abs() > 0.5),
        _ => false,
    };
    let some = |up: bool| -> Vec<FaceId> {
        let faces = drawn.faces().filter(|f| is(f.surface(), up));
        faces.map(scx_brep::Face::id).collect()
    };
    for body in [
        scx_bodyq::nurbs_twin(&drawn, &[]).unwrap().body,
        scx_bodyq::nurbs_twin_of(&drawn, &some(true)).unwrap().body,
        scx_bodyq::nurbs_twin_of(&drawn, &some(false)).unwrap().body,
    ] {
        for size in [2.42, 2.7] {
            let made = rounded_by(
                &body,
                &rim(&body),
                size,
                Proofs::Prove,
                &BlendOptions::default(),
            );
            // a copy whose trace ends on the corner's round first is refused by that
            match made {
                Err(InsertError::TooLarge { site, .. }) => {
                    assert!(site.unwrap().at.unwrap().x.abs() < 1e-5);
                }
                Err(InsertError::Plan(_)) => {}
                made => panic!("{size}: {made:?}"),
            }
        }
    }
}

/// Beside a sharp corner the wide round of the same rim is built as before: its foot stays on the flat.
#[test]
fn the_same_round_beside_a_sharp_corner_is_built() {
    let doc = Document::default();
    let rod = cylinder(
        &up([7.0, -1.75, -1.0], 35.13),
        mm(2.5),
        mm(TOP + 2.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let body = joined(&bx([0.0; 3], [60.0, 50.0, TOP]), &rod, BooleanOp::Subtract);
    let asks = [BlendAsk {
        edges: rim(&body),
        size: Size::Radius(mm(2.7)),
        section: Section::Circle,
    }];
    assert!(blend(&body, &asks, &mut PlainCx::new().cx(&doc)).is_ok());
}

/// How the edges and the corner's round are divided changes nothing: each edge the end is read along in two,
/// and the round in two along itself.
#[test]
fn a_round_with_no_room_is_refused_beside_split_edges_and_a_split_corner() {
    let whole = holed(35.13);
    let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
    let on_arc = |q: Point3| near(fmath::hypot(q.x - 3.0, q.z - 27.0), 3.0) && q.x < 3.0 + 1e-6;
    let mut split = whole.clone();
    let mut done = 0;
    for on in [
        &(|q: Point3| near(q.y, 0.0) && near(q.z, TOP) && q.x < 6.0) as &dyn Fn(Point3) -> bool,
        &|q: Point3| near(q.y, 0.0) && on_arc(q) && q.z > 27.0 - 1e-6,
        &|q: Point3| near(q.x, 3.0) && near(q.z, TOP),
        &|q: Point3| near(q.x, 0.0) && near(q.z, 27.0),
    ] {
        for e in edges(&whole, on) {
            let edge = whole.edge(e).unwrap();
            let EdgeShape::Curve { interval, .. } = edge.shape() else {
                panic!("no curve")
            };
            let t = 0.5 * (interval.min() + interval.max());
            let doc = Document::default();
            split = scx_local::split_edge(&split, e, t, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .done
                .body;
            done += 1;
        }
    }
    assert_eq!(done, 4);
    let corner = whole.faces().find(
        |f| matches!(f.surface(), Surface::Cylinder(c) if c.frame().z().as_vec().z.abs() < 0.5),
    );
    let frame = Frame::new(
        Point3::new(3.0, 0.0, 27.0),
        Vec3::new(1.0, 0.0, 1.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let half = Surface::Plane(Plane::new(frame.unwrap()));
    let doc = Document::default();
    let two = split_faces(
        &whole,
        &[corner.unwrap().id()],
        &[Tool::Surface(&half)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    assert_eq!(two.faces().count(), whole.faces().count() + 1);
    for (what, body) in [("edges", &split), ("corner", &two)] {
        for size in [2.42, 2.7, 2.99] {
            let ask = rounded_by(
                body,
                &rim(body),
                size,
                Proofs::Prove,
                &BlendOptions::default(),
            );
            named(body, ask, what);
        }
    }
}
