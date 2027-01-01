// Written for solidcorex. Apache-2.0.
//! Inward shells of bodies whose ridges are split where nothing else ends (row `PF13947`, #4667):
//! a tapered frame that closes to ridges, which the extrusion splits at each height where another
//! part of it closes, and a hipped roof with a split hip. The wall moves the top of such an edge
//! past the split.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, SQRT_2};
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope, check};
use scx_local::Offsetting;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, Shelled, shell};
use scx_planar::{Corner, Region, Segment};
use scx_surface::{Plane, Surface};
use scx_taper::{Span, Taper, extrude};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The rectangle `a` x `b` about the origin, its corners rounded by `r` (sharp at 0),
/// counter-clockwise, or the other way round as a hole.
fn rectangle([a, b, r]: [f64; 3], hole: bool) -> Vec<Segment> {
    let (x, y) = (0.5 * a, 0.5 * b);
    let corners = [[-x, -y], [x, -y], [x, y], [-x, y]];
    let along = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]];
    let at = |i: usize, back: f64, on: f64| {
        let (c, e, f) = (corners[i % 4], along[(i + 3) % 4], along[i % 4]);
        let p = |k: usize| c[k] - e[k] * back + f[k] * on;
        Point2::new(p(0), p(1))
    };
    let mut sides = Vec::new();
    for i in 0..4 {
        let (from, to, centre) = (at(i, r, 0.0), at(i, 0.0, r), at(i, r, r));
        let next = at(i + 1, r, 0.0);
        if r > 0.0 {
            sides.push(if hole {
                Segment::arc(centre, to, from, Sense::Reversed)
            } else {
                Segment::arc(centre, from, to, Sense::Forward)
            });
        }
        sides.push(if hole {
            Segment::line(next, to)
        } else {
            Segment::line(to, next)
        });
    }
    if hole {
        sides.reverse();
    }
    sides
}

/// `outer` with the hole `hole`, extruded 29 along `frame`, its walls leaning together by `degrees`
/// until they close.
fn closing(
    outer: [f64; 3],
    hole: Option<[f64; 3]>,
    degrees: f64,
    frame: &Frame,
    cx: &mut Cx<'_>,
) -> Brep {
    let holes = hole.map(|h| rectangle(h, true)).into_iter().collect();
    let res = Document::default().resolution();
    let region = Region::new(rectangle(outer, false), holes, res).unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(29.0));
    let taper = Taper::new(degrees * (PI / 180.0), Corner::Extend);
    extrude(&region, frame, span, taper, cx).unwrap().body
}

/// The face of `body` all of whose corners lie in the plane of `frame`: the drawn end.
fn drawn_end(body: &Brep, frame: &Frame) -> FaceId {
    let on = |p: Point3| (p - frame.origin()).dot(frame.z().into()).abs() < 1e-9;
    body.faces()
        .find(|f| f.loops().all(|l| l.uses().all(|u| on(u.start().point()))))
        .unwrap()
        .id()
}

fn inward(
    body: &Brep,
    open: &[FaceId],
    wall: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    shell(body, open, Length::from_mm(-wall), Join::Extend, cx)
}

fn volume_of(body: &Brep) -> f64 {
    let (acc, stop) = (RelAccuracy::new(1e-11).unwrap(), Stop::new());
    let mut budget = Budget::unlimited();
    volume(body, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// `done` is a clean solid of volume `want`, with no warning.
fn holds(case: &str, done: Result<Done<Shelled>, OffsetError>, want: f64, cx: &mut Cx<'_>) -> Brep {
    let done = done.unwrap_or_else(|e| panic!("{case}: {e:?}"));
    assert!(done.report.warnings.is_empty(), "{case}: {:?}", done.report);
    let report = check(&done.body, cx, Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
    let got = volume_of(&done.body);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{case}: {got} for {want}"
    );
    done.body
}

fn upright() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// Frames that close to ridges, open at the drawn end and closed all round. The volumes are
/// integrals over the height with no kernel in them: at a height `z` the body's section is the
/// outline moved in by `z tan a` less the hole moved out by it, the hollow's by `wall / cos a` more.
/// The corners of the outline shrink to sharp ones, those of the hole grow. Open, the hollow begins
/// at the drawn end, closed a wall above it. The integral is cut at each height where a corner, a
/// side or a ridge runs out.
#[test]
fn a_frame_that_closes_to_ridges_is_shelled() {
    let (outline, hole) = ([40.0, 34.0, 3.0], [10.0, 10.0, 2.0]);
    for (outer, degrees, wall, open, shut) in [
        // the issue's
        (
            outline,
            25.0,
            1.5,
            3_929.912_824_768,
            Some(5_273.935_835_351),
        ),
        (
            outline,
            20.0,
            1.5,
            4_879.143_030_866,
            Some(6_259.646_669_497),
        ),
        (
            [40.0, 34.0, 0.0],
            25.0,
            1.5,
            3_944.987_769_003,
            Some(5_290.338_561_886),
        ),
        // all four sides close at one height; closed, the wall uses the corners up at the hollow's floor,
        // which is refused as before
        ([36.0, 36.0, 3.0], 25.0, 2.0, 4_723.685_622_020, None),
        (
            [36.0, 36.0, 3.0],
            20.0,
            2.0,
            5_877.047_027_334,
            Some(7_386.075_682_288),
        ),
    ] {
        let tilted = Frame::new(
            Point3::new(31.0, -12.0, 7.0),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(0.7, 0.6, 0.1),
        );
        for (frame, proofs) in [
            (upright(), MODES[0]),
            (upright(), MODES[1]),
            (tilted.unwrap(), MODES[0]),
        ] {
            with_cx(proofs, |cx| {
                let body = closing(outer, Some(hole), degrees, &frame, cx);
                let end = drawn_end(&body, &frame);
                let shut = shut.map(|want| (Vec::new(), want));
                for (picks, want) in [(vec![end], open)].into_iter().chain(shut) {
                    let case = format!("{outer:?}, {degrees}, {proofs:?}, open {picks:?}");
                    let done = inward(&body, &picks, wall, cx);
                    let made = holds(&case, done, want, cx);
                    // each wall once outside and once inside; open, the rim besides
                    assert_eq!(made.faces().count(), 2 * body.faces().count(), "{case}");
                }
            });
        }
    }
}

/// The roof over 60 x 40 at 45 degrees, its hip from `(30, 20, 0)` to `(10, 0, 20)` split 0.3 below
/// the top, its faces, and that hip's upper piece.
fn split_roof(cx: &mut Cx<'_>) -> (Brep, FaceId, EdgeId) {
    let body = closing([60.0, 40.0, 0.0], None, 45.0, &upright(), cx);
    let end = drawn_end(&body, &upright());
    let at = Point3::new(10.3, 0.3, 19.7);
    let (hip, t) = body
        .edges()
        .find_map(|e| {
            let [a, b] = [e.start().point(), e.end().point()];
            let (along, to) = (b - a, at - a);
            let t = to.dot(along) / along.dot(along);
            let off = (to - along * t).length();
            let EdgeShape::Curve { interval: run, .. } = e.shape() else {
                return None;
            };
            (off < 1e-9 && (0.0..1.0).contains(&t)).then(|| (e.id(), run.min() + t * run.length()))
        })
        .unwrap();
    let mut draft = body.edit();
    let (v, new) = draft.split_edge(hip, t).unwrap();
    let (body, _) = draft.finish(cx.doc).unwrap();
    assert!(body.vertex(v).unwrap().point().distance(at) < 1e-9);
    let high = |e: EdgeId| {
        let e = body.edge(e).unwrap();
        e.start().point().z + e.end().point().z
    };
    let upper = if high(hip) > high(new) { hip } else { new };
    (body, end, upper)
}

/// Inside a roof `a` x `b` at 45 degrees: `a b^2 / 4 - b^3 / 12`. A wall `t` moves each eave in by
/// `t sqrt 2`, and the hollow's top down past the split.
#[test]
fn a_roof_with_a_split_hip_is_shelled() {
    let under = |a: f64, b: f64| a * b * b / 4.0 - b * b * b / 12.0;
    let w = 1.5 * SQRT_2;
    let want = under(60.0, 40.0) - under(60.0 - 2.0 * w, 40.0 - 2.0 * w);
    for proofs in MODES {
        with_cx(proofs, |cx| {
            let (body, end, _) = split_roof(cx);
            let done = inward(&body, &[end], 1.5, cx);
            let made = holds(&format!("{proofs:?}"), done, want, cx);
            // 9 edges out of 10 inside: the hip is whole there
            assert_eq!(made.edges().count(), 10 + 9, "{proofs:?}");
        });
    }
}

/// The same roof's sides moved in with the split kept: the hip's upper piece would run back over the
/// lower one, and the move is refused naming it.
#[test]
fn a_piece_that_would_run_back_over_its_edge_is_refused() {
    with_cx(Proofs::Prove, |cx| {
        let (body, end, upper) = split_roof(cx);
        let moved: Vec<(FaceId, Surface)> = body
            .faces()
            .filter(|f| f.id() != end)
            .map(|f| {
                let Surface::Plane(p) = f.surface() else {
                    panic!("a plane")
                };
                let f0 = p.frame();
                // outwards is the way off the roof's middle
                let out: Vec3 = f0.z().into();
                let side = (f0.origin() - Point3::new(0.0, 0.0, 1.0)).dot(out).signum();
                let origin = f0.origin() - out * (1.5 * side);
                let frame = Frame::new(origin, out, f0.x().into()).unwrap();
                (f.id(), Surface::Plane(Plane::new(frame)))
            })
            .collect();
        let none = (
            BTreeMap::new(),
            Vec::new(),
            BTreeMap::new(),
            BTreeMap::new(),
        );
        let how = Offsetting::Body {
            open: &BTreeSet::from([end]),
            inset: true,
        };
        let curves = (BTreeMap::new(), BTreeMap::new());
        let refused =
            scx_local::replace_faces_opened(&body, &moved, curves, none, BTreeMap::new(), how, cx)
                .unwrap_err();
        let said = format!("{refused:?}");
        assert!(
            said.contains(&format!("EdgeVanishes {{ edge: {upper:?} }}")),
            "{said}"
        );
    });
}
