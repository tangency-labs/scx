// Written for solidcorex. Apache-2.0.
//! Some edges of a convex part rounded at the size where the ball they meet in stands on a face
//! they do not round, or fills those they do (rows `PF8803`, `PF8908`): a cube's three edges at one
//! corner rounded by its side are an eighth of a ball, its uprights and its top's edges at half
//! its side a pin with a half ball on it.
//!
//! **Truth.** The ball of radius `r` rolls inside the faces that are rounded. In a block, along
//! an axis with `k` of them (0, 1 or 2) over its extent `a` the ball's centres run `a - k r`, and a
//! part of the body is `r` past them at each rounded side. So with `F` the three runs and `k` the
//! three counts the volume is the sum over the axes chosen to be past: 1 for none, `r` for one, the
//! quarter disc `pi r^2 / 4` for two, the eighth ball `pi r^3 / 6` for three, times their `k` and
//! the other axes' `F`. The literals are that, worked out.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Blended, EdgeOverflow, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Origin};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{extrude_xy, line, mm, vol, with_cx};

/// Where a block stands: at the origin along the axes, or leaning, away from it.
fn places() -> [Frame; 2] {
    let leaning = Frame::new(
        Point3::new(13.0, -7.0, 31.0),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.4, 0.1),
    );
    [Frame::WORLD, leaning.unwrap()]
}

/// The edges of the block `size` on `f` between two of the faces `rounded`: the characters of
/// `xXyYzZ`, a small letter the side at 0.
fn between(b: &Brep, f: &Frame, size: [f64; 3], rounded: &str) -> Vec<EdgeId> {
    let on = |e: &scx_brep::Edge<'_>, c: char| {
        let i = "xXyYzZ".find(c).unwrap();
        let axis: Vec3 = [*f.x(), *f.y(), *f.z()][i / 2];
        let at = if i % 2 == 1 { size[i / 2] } else { 0.0 };
        [e.start(), e.end()]
            .iter()
            .all(|v| ((v.point() - f.origin()).dot(axis) - at).abs() < 1e-6)
    };
    b.edges()
        .filter(|e| rounded.chars().filter(|&c| on(e, c)).count() == 2)
        .map(scx_brep::Edge::id)
        .collect()
}

/// The block `size` on `f` and those edges of it.
fn part(f: &Frame, size: [f64; 3], rounded: &str) -> (Brep, Vec<EdgeId>) {
    let b = with_cx(|cx| scx_make::block(f, size.map(mm), cx).unwrap().body);
    let edges = between(&b, f, size, rounded);
    (b, edges)
}

fn round(b: &Brep, edges: &[EdgeId], r: f64, proofs: Proofs) -> Result<Blended, InsertError> {
    round_as(EdgeOverflow::KeepEdges, b, edges, r, proofs)
}

fn round_as(
    edge_overflow: EdgeOverflow,
    b: &Brep,
    edges: &[EdgeId],
    r: f64,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let options = BlendOptions {
        edge_overflow,
        ..BlendOptions::default()
    };
    blend_with(b, &[ask], &options, &mut cx)
}

/// `edges` of `b` rounded `r` leave `want` in volume, of `faces` faces, in both modes, and each
/// edge is a chain of its own.
fn is(case: &str, b: &Brep, edges: &[EdgeId], r: f64, want: (f64, usize)) {
    for done in leaves(case, b, edges, r, want) {
        for (i, e) in edges.iter().enumerate() {
            let mine = done.made.iter().filter(|m| m.edge() == *e);
            for m in mine {
                assert_eq!((m.ask(), m.chain()), (0, i), "{case}");
            }
        }
    }
}

/// `edges` of `b` rounded `r` leave `want` in volume, of `faces` faces, in both modes: the bodies.
fn leaves(
    case: &str,
    b: &Brep,
    edges: &[EdgeId],
    r: f64,
    (want, faces): (f64, usize),
) -> [Blended; 2] {
    [Proofs::Sample, Proofs::Prove].map(|proofs| {
        let done = round(b, edges, r, proofs).unwrap_or_else(|e| panic!("{case}: {e}"));
        let out = &done.done.body;
        assert!(
            (vol(out) - want).abs() < 1e-6,
            "{case}: {} {want}",
            vol(out)
        );
        assert_eq!(out.faces().count(), faces, "{case}");
        let report = with_cx(|cx| scx_check::check(out, cx, Scope::Full).unwrap());
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{case}: {report:?}"
        );
        // the rounds name their faces under the asked edges (row PF9473), none only where they take
        // a corner face whole, which is said; an edge whose round has no length left has none
        let gone = |w: &scx_brep::op::Warning| {
            matches!(w.kind, scx_brep::op::WarningKind::FeatureRemoved { .. })
        };
        assert!(
            !done.made.is_empty() || done.done.report.warnings.iter().any(gone),
            "{case}: no face named"
        );
        for m in &done.made {
            assert!(edges.contains(&m.edge()), "{case}");
            let on = out.face(m.face()).unwrap().surface();
            assert!(!matches!(on, Surface::Plane(_)), "{case}: {:?}", m.edge());
        }
        done
    })
}

/// Three edges at one corner rounded by the length one, two or all three of them have.
#[test]
fn a_corner_rounded_by_its_edges_length() {
    for f in places() {
        for (size, want, faces) in [
            // the ball's eighth and the three flats it ends on
            ([20.0, 20.0, 20.0], 4_188.790_204_786_391, 4),
            // 10 of a quarter cylinder more, and the flat it ends on
            ([20.0, 20.0, 30.0], 7_330.382_858_376_184, 5),
        ] {
            let (b, edges) = part(&f, size, "xyz");
            is(&format!("{size:?}"), &b, &edges, 20.0, (want, faces));
        }
    }
}

/// A block's uprights and its top's edges rounded by half its width: a pin with a half ball on it,
/// `pi r^2 (h - r) + 2 pi r^3 / 3`: side, ball and floor.
#[test]
fn uprights_and_top_rounded_by_half_the_width() {
    for f in places() {
        for (h, want) in [
            (20.0, 5_235.987_755_982_989),
            (30.0, 8_377.580_409_572_782),
            // the ball stands on the floor: a half ball
            (10.0, 2_094.395_102_393_196),
        ] {
            let (b, edges) = part(&f, [20.0, 20.0, h], "xXyYZ");
            let faces = if h > 10.0 { 3 } else { 2 };
            is(&format!("{h}"), &b, &edges, 10.0, (want, faces));
        }
    }
}

/// The same on a part that is no block: a prism on the 3-4-5 triangle, 5 high, by the radius 1 of
/// its inscribed circle: `pi (5 - 1) + 2 pi / 3`.
#[test]
fn a_triangular_post_rounded_by_its_inscribed_circle() {
    let post = extrude_xy(
        vec![
            line([0.0, 0.0], [4.0, 0.0]),
            line([4.0, 0.0], [0.0, 3.0]),
            line([0.0, 3.0], [0.0, 0.0]),
        ],
        vec![],
        0.0,
        5.0,
    );
    let floor = |e: &scx_brep::Edge<'_>| e.start().point().z.max(e.end().point().z) < 1e-6;
    let edges: Vec<EdgeId> = post
        .edges()
        .filter(|e| !floor(e))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 6);
    is("post", &post, &edges, 1.0, (PI * 4.0 + 2.0 * PI / 3.0, 3));
}

/// A wedge whose slanted face runs through the ball's centre: over the corner at the origin the
/// quarter ball `y < 20` about `(20, 20, 20)` is cut by the walls to `x < 20` and by the slope
/// `z = 20 + (x - 20) tan a` through the centre. Rising toward the corner it adds the quarter
/// cylinder under it, `r^3 tan a / 3`.
#[test]
fn a_corner_whose_ball_stands_on_a_slope() {
    let rise = 20.0 * 0.5;
    let wedge = extrude_xz([[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0 + rise]]);
    let near = |e: &scx_brep::Edge<'_>| {
        let mid = e.start().point() + (e.end().point() - e.start().point()) * 0.5;
        [mid.x, mid.y, mid.z]
            .iter()
            .filter(|c| c.abs() < 1e-6)
            .count()
            == 2
    };
    let edges: Vec<EdgeId> = wedge.edges().filter(near).map(scx_brep::Edge::id).collect();
    assert_eq!(edges.len(), 3);
    let want = PI * 8000.0 / 6.0 + 8000.0 * 0.5 / 3.0;
    is("slope", &wedge, &edges, 20.0, (want, 5));
    // and the usual rounds, on the wedge itself, come to it from below
    let v = vol(&round(&wedge, &edges, 19.99, Proofs::Sample)
        .unwrap()
        .done
        .body);
    assert!(v > want && v < want + 10.0, "{v} {want}");
}

/// A slope the ball's centre comes to slowly, 0.0007 of a length for a length of radius: it is within
/// the tolerance of the slope at sizes well off the limit 10. Each is rounded by its own radius. The
/// volumes are the usual rounds', from before this blend, rolled past the edge of the end face 0.01 high,
/// which each would keep (PF7336).
#[test]
fn a_slope_come_to_slowly_leaves_the_size_as_asked() {
    let wedge = extrude_xz([[0.0, 0.0], [40.0, 0.0], [40.0, 39.97], [0.0, 0.01]]);
    let near = |e: &scx_brep::Edge<'_>| {
        [e.start(), e.end()]
            .iter()
            .any(|v| v.point().to_vec().length() < 1e-6)
    };
    let edges: Vec<EdgeId> = wedge.edges().filter(near).map(scx_brep::Edge::id).collect();
    assert_eq!(edges.len(), 3);
    for (r, want) in [
        (9.995, 15_003.057_342),
        (10.0, 15_002.109_835),
        (10.005, 15_001.161_917),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let out = round_as(EdgeOverflow::RollPast, &wedge, &edges, r, proofs)
                .unwrap()
                .done
                .body;
            let v = vol(&out);
            assert!((v - want).abs() < 2e-6, "{r} {proofs:?}: {v} {want}");
            let radii: Vec<f64> = out
                .faces()
                .filter_map(|f| match f.surface() {
                    Surface::Cylinder(c) => Some(c.radius().mm()),
                    Surface::Sphere(s) => Some(s.radius().mm()),
                    _ => None,
                })
                .collect();
            assert!(!radii.is_empty());
            assert!(radii.iter().all(|x| (x - r).abs() < 1e-8), "{r}: {radii:?}");
        }
    }
}

/// A cube less a small corner (row `PF8547`), its cut's edges asked with the others: at the corner
/// alone by the cube's side, and with the uprights and the top by half of it. The cut is used up and
/// the rest is the ball standing on the faces not rounded, as on the whole cube. The last cut is
/// the one its own ball at that size just touches.
#[test]
fn a_corner_face_used_up_under_a_ball_that_stands_on_a_face() {
    for (cut, rounded, r, want, faces) in [
        (4.0, "XYZ", 20.0, 4_188.790_204_786_391, 4),
        (4.0, "xXyYZ", 10.0, 5_235.987_755_982_989, 3),
        (
            30.0 - 300f64.sqrt(),
            "xXyYZ",
            10.0,
            5_235.987_755_982_989,
            3,
        ),
    ] {
        let b = crate::ball_filled::less_corner([20.0; 3], cut);
        let on = |p: Point3| (60.0 - cut - p.x - p.y - p.z).abs() < 1e-6;
        let mut edges = between(&b, &Frame::WORLD, [20.0; 3], rounded);
        edges.extend(
            b.edges()
                .filter(|e| on(e.start().point()) && on(e.end().point()))
                .map(scx_brep::Edge::id),
        );
        is(&format!("{cut} {rounded}"), &b, &edges, r, (want, faces));
    }
}

/// The outline `at` in the plane `y = 0`, 20 deep along `y`.
fn extrude_xz(at: [[f64; 2]; 4]) -> Brep {
    let f = Frame::new(
        Point3::new(0.0, 20.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    let sides = (0..4).map(|i| line(at[i], at[(i + 1) % 4])).collect();
    crate::sc::extrude_in(&f, sides, vec![], 0.0, 20.0)
}

/// A size within the edges' own accuracy of the limit is the limit, one a tenth under it leaves
/// strips of the faces, and past it the rounds are refused naming it.
#[test]
fn a_hair_off_the_limit_and_past_it() {
    for (rounded, limit, want, faces) in [
        ("xyz", 20.0, 4_188.790_204_786_391, 4),
        ("xXyYZ", 10.0, 5_235.987_755_982_989, 3),
    ] {
        let (b, edges) = part(&Frame::WORLD, [20.0; 3], rounded);
        for r in [limit - 1e-9, limit + 1e-9] {
            is(rounded, &b, &edges, r, (want, faces));
        }
        for r in [limit + 1e-3, limit + 0.1, limit * 1.5] {
            match round(&b, &edges, r, Proofs::Sample) {
                Err(e @ InsertError::TooLarge { fits, .. }) => {
                    assert_eq!(e.kind(), ErrorKind::Refused);
                    assert!((fits - limit).abs() < 1e-9, "{rounded} {r}: {fits}");
                }
                other => panic!("{rounded} {r}: {:?}", other.map(|b| vol(&b.done.body))),
            }
        }
    }
    // the module's sum
    for (rounded, r, want) in [
        ("xyz", 19.9, 4_220.177_645_387_286),
        ("xXyYZ", 9.9, 5_284.428_682_033_872),
    ] {
        let (b, edges) = part(&Frame::WORLD, [20.0; 3], rounded);
        let faces = if rounded == "xyz" { 10 } else { 18 };
        is(rounded, &b, &edges, r, (want, faces));
    }
}

/// A block written as nets is rounded the same.
#[test]
fn a_block_of_nets_is_rounded_the_same() {
    for (rounded, r, want, faces) in [
        ("xyz", 20.0, 4_188.790_204_786_391, 4),
        ("xXyYZ", 10.0, 5_235.987_755_982_989, 3),
    ] {
        let (b, _) = part(&Frame::WORLD, [20.0; 3], rounded);
        let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let edges = between(&net, &Frame::WORLD, [20.0; 3], rounded);
        is(rounded, &net, &edges, r, (want, faces));
    }
}

/// One edge at the corner left sharp is no such ball: the other two meet in a mitre.
#[test]
fn a_corner_with_an_edge_left_sharp_is_no_ball() {
    let (b, edges) = part(&Frame::WORLD, [20.0; 3], "xyz");
    // at `w` from the ball's centre along the third edge the section is a square of side
    // `sqrt(400 - w^2)`: `8000 - 8000 / 3` in all
    let two = &edges[..2];
    if let Ok(out) = round(&b, two, 20.0, Proofs::Sample) {
        let v = vol(&out.done.body);
        assert!((v - 16_000.0 / 3.0).abs() < 1e-6, "{v}");
    }
}

/// Each face that ends the rounds comes from the face it was, and every other from the edges and
/// corners rounded.
#[test]
fn every_face_says_what_it_came_from() {
    for (rounded, size, r, ends) in [
        ("xyz", [20.0, 20.0, 20.0], 20.0, 3),
        ("xyz", [20.0, 20.0, 30.0], 20.0, 3),
        ("xXyYZ", [20.0, 20.0, 20.0], 10.0, 1),
    ] {
        let (b, edges) = part(&Frame::WORLD, size, rounded);
        let done = round(&b, &edges, r, Proofs::Sample).unwrap().done;
        let (mut flats, mut balls) = (Vec::new(), 0);
        for f in done.body.faces() {
            let from = done.changes.faces.origins(f.id());
            let from: Vec<Origin> = from.unwrap().iter().copied().collect();
            if let [Origin::Face(f)] = from[..] {
                flats.push(f);
            } else {
                let rounds = |o: &Origin| matches!(o, Origin::Edge(_) | Origin::Vertex(_));
                assert!(from.iter().any(rounds), "{rounded} {size:?}: {from:?}");
                balls += 1;
            }
        }
        flats.sort_unstable();
        flats.dedup();
        assert_eq!(
            (flats.len(), balls),
            (ends, done.body.faces().count() - ends)
        );
        let asked = |f: scx_brep::FaceId| {
            let uses = b.face(f).unwrap().uses();
            uses.filter(|u| edges.contains(&u.edge().id())).count()
        };
        assert!(flats.iter().all(|&f| asked(f) == 0), "{rounded} {size:?}");
    }
}

/// One edge at the corner used up, the others longer: a hair under its length, at it, and a hair
/// past it, where the ball's centre is outside the part and the rounds run on past the face.
#[test]
fn a_corner_with_one_edge_used_up() {
    for f in places() {
        let (b, edges) = part(&f, [20.0, 30.0, 40.0], "xyz");
        for r in [20.0 - 1e-7, 20.0] {
            is("one", &b, &edges, r, (17_613.568_165_555_77, 7));
        }
        let past = round(&b, &edges, 20.0 + 1e-6, Proofs::Sample).unwrap();
        // the volume falls by less than 1000 a length of radius
        assert!((vol(&past.done.body) - 17_613.568_165_555_77).abs() < 1e-3);
    }
}

/// The uprights of a block whose top and bottom edges are rounded already, by unlike radii, rounded
/// by the larger of the two, each with the two mitre edges it runs on into: a ball at the larger
/// rim, a ring at the smaller one.
///
/// **Truth.** At a height where a rim has moved the walls in by `d` the outline's corner is a round
/// of `t - d`, which takes `(1 - pi / 4) (t - d)^2`. Over the height that is `t^2 (h - t - b)`
/// between the rims, `2 t^3 / 3` at the rim of `t` and
/// `b (t - b)^2 + (t - b) pi b^2 / 2 + 2 b^3 / 3` at the rim of `b`, each times `1 - pi / 4`. A rim
/// of `r` takes `(1 - pi / 4) r^2` along the outline, 100 long, less `4 r^3 (5 / 3 - pi / 2)` at its
/// four corners.
#[test]
fn uprights_between_two_unlike_rims() {
    let [l, w, h] = [30.0, 20.0, 12.0];
    let quarter = 1.0 - PI / 4.0;
    for f in places() {
        for (t, b) in [(5.0, 2.5), (4.0, 2.0)] {
            let mut body = part(&f, [l, w, h], "").0;
            for (rim, r) in [("xXyYZ", t), ("xXyYz", b)] {
                let level = |e: &EdgeId| {
                    let e = body.edge(*e).unwrap();
                    (e.end().point() - e.start().point()).dot(*f.z()).abs() < 1e-6
                };
                let mut edges = between(&body, &f, [l, w, h], rim);
                edges.retain(level);
                assert_eq!(edges.len(), 4);
                body = round(&body, &edges, r, Proofs::Sample).unwrap().done.body;
            }
            let rim = |r: f64| quarter * r * r * 100.0 - 4.0 * r * r * r * (5.0 / 3.0 - PI / 2.0);
            let ring = b * (t - b) * (t - b) + (t - b) * PI * b * b / 2.0 + 2.0 * b * b * b / 3.0;
            let upright = quarter * (t * t * (h - t - b) + 2.0 * t * t * t / 3.0 + ring);
            // the edges that stay at one corner, on the plane that halves it: the upright and two mitres
            let at_corner = |[right, back]: [bool; 2]| {
                let [cx, cy] = [if right { l } else { 0.0 }, if back { w } else { 0.0 }];
                let halved = |v: scx_brep::Vertex<'_>| {
                    let d = v.point() - f.origin();
                    let [x, y] = [(d.dot(*f.x()) - cx).abs(), (d.dot(*f.y()) - cy).abs()];
                    (x - y).abs() < 1e-6 && x < 6.0
                };
                body.edges()
                    .filter(|e| halved(e.start()) && halved(e.end()))
                    .map(scx_brep::Edge::id)
                    .collect::<Vec<_>>()
            };
            let all = [[false; 2], [true, false], [true; 2], [false, true]];
            for (corners, faces) in [(1, 17), (4, 26)] {
                let edges: Vec<EdgeId> =
                    all.into_iter().take(corners).flat_map(at_corner).collect();
                assert_eq!(edges.len(), 3 * corners);
                let taken = if corners == 1 { upright } else { 4.0 * upright };
                let want = l * w * h - rim(t) - rim(b) - taken;
                leaves(
                    &format!("{t} {b} {corners}"),
                    &body,
                    &edges,
                    t,
                    (want, faces),
                );
            }
        }
    }
}
