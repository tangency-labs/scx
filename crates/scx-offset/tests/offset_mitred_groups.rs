// Written for solidcorex. Apache-2.0.
//! `offset_faces` with mitred rounds (row `PF1381`, the pin's `offset_faces.rs` mitred groups):
//! rounds that meet each other at their ends come off together and are made again on the moved
//! body, even those that do not lie on a moved face.
//!
//! Ported from the pin's `issue_1060_offset_mitred_rounded_box_top`,
//! `issue_1060_offset_mitred_moved_down` and `issue_2020_offset_mitred_below_depth` (a 40 x 30
//! x 10 box, its four top edges rounded r 3, the top moved), each held to the closed form; plus
//! an open mitred pair on a 10 cube (two top edges rounded r 2 meeting at a sharp vertical
//! edge), the pin probed at 303f928276: it builds every move, at the closed form
//! `W D H - (1 - pi/4) r^2 (L1 + L2) + (5/3 - pi/2) r^3`. Three rounds at a corner (a vertex
//! blend) stay refused, as the pin refuses them (`NotExact`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::asin;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// The edge whose middle is `q`.
fn edge(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// The plane face square to axis `axis` (0, 1, 2) at `at`.
fn plane(b: &Brep, axis: usize, at: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let (n, o) = (s.frame().z().as_vec(), s.frame().origin());
                [n.x, n.y, n.z][axis].abs() > 1.0 - 1e-12
                    && ([o.x, o.y, o.z][axis] - at).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// A block of `size` at the origin with the edges through `mids` rounded at `r` (one ask).
fn rounded(size: [f64; 3], mids: &[Point3], r: f64) -> Brep {
    let body = scx_make::block(
        &Frame::WORLD,
        size.map(Length::from_mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let ask = BlendAsk {
        edges: mids.iter().map(|&q| edge(&body, q)).collect(),
        size: AskSize::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body
}

/// `face` moved by `d`: checked as a solid, its volume and face count.
fn moved(b: &Brep, face: FaceId, d: f64) -> (f64, usize) {
    let done = with_cx(|cx| offset_faces(b, &[(face, Length::from_mm(d))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("d {d}: {e:?}"));
    let class = with_cx(|cx| {
        scx_check::check(&done.body, cx, Scope::Import)
            .unwrap()
            .class
    });
    assert_eq!(class, Class::Solid, "d {d}");
    (vol(&done.body), done.body.faces().count())
}

fn close(v: f64, want: f64, what: &str) {
    assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} != {want}");
}

/// The pin's rig 4492 box: 40 x 30 x 10, its four top edges rounded r 3.
fn rounded_top() -> Brep {
    let p = Point3::new;
    rounded(
        [40.0, 30.0, 10.0],
        &[
            p(20.0, 0.0, 10.0),
            p(20.0, 30.0, 10.0),
            p(0.0, 15.0, 10.0),
            p(40.0, 15.0, 10.0),
        ],
        3.0,
    )
}

/// The rounded top box with its top moved by `d` (the pin's #2020 closed form): each section
/// at height `z` is the 34 x 24 top moved out by `w(z) = sqrt(9 - (z - axis)^2)`, 3 below the
/// rounds' axis, its corners mitred.
fn rounded_top_moved(d: f64) -> f64 {
    let top = 10.0 + d;
    let axis = top - 3.0;
    let below = axis.max(0.0);
    let (u0, u1) = (below - axis, top - axis);
    let w = |u: f64| 0.5 * (u * (9.0 - u * u).max(0.0).sqrt() + 9.0 * asin(u / 3.0));
    let w2 = |u: f64| 9.0 * u - u * u * u / 3.0;
    40.0 * 30.0 * below + 816.0 * (u1 - u0) + 116.0 * (w(u1) - w(u0)) + 4.0 * (w2(u1) - w2(u0))
}

/// #1060: the top raised 19 and lowered 6, the four rounds following it (10 faces), at the box
/// less each top edge's spandrel plus what two spandrels share at each corner.
#[test]
fn mitred_rounds_follow_the_moved_top() {
    let b = rounded_top();
    let top = plane(&b, 2, 10.0);
    let r = 3.0_f64;
    for d in [19.0, -6.0] {
        let want = 40.0 * 30.0 * (10.0 + d) - (1.0 - PI / 4.0) * r * r * 140.0
            + 4.0 * (5.0 / 3.0 - PI / 2.0) * r * r * r;
        let (v, faces) = moved(&b, top, d);
        assert_eq!(faces, 10, "d {d}");
        close(v, want, &format!("d {d}"));
        close(v, rounded_top_moved(d), &format!("d {d} (#2020 form)"));
    }
}

/// #2020: the top moved below the rounds' depth, the rounds meeting the floor (6 faces).
#[test]
fn mitred_rounds_follow_the_top_below_their_depth() {
    let b = rounded_top();
    let top = plane(&b, 2, 10.0);
    for d in [-7.5, -8.0, -9.0, -9.5] {
        let (v, faces) = moved(&b, top, d);
        assert_eq!(faces, 6, "d {d}");
        close(v, rounded_top_moved(d), &format!("d {d}"));
    }
}

/// Two top rounds of a 10 cube meeting in a mitre over a sharp vertical edge: the pair comes
/// off whole and is made again on the moved body, whether the moved face carries both rounds
/// (the top) or one (the right side), as the pin's mitred group does.
#[test]
fn an_open_mitred_pair_is_made_again_on_the_moved_body() {
    let p = Point3::new;
    let b = rounded([10.0; 3], &[p(5.0, 0.0, 10.0), p(10.0, 5.0, 10.0)], 2.0);
    let r = 2.0_f64;
    let form = |w: f64, h: f64, l: f64| {
        w * 10.0 * h - (1.0 - PI / 4.0) * r * r * l + (5.0 / 3.0 - PI / 2.0) * r * r * r
    };
    let (top, right) = (plane(&b, 2, 10.0), plane(&b, 0, 10.0));
    for d in [2.0, -2.0] {
        let (v, faces) = moved(&b, top, d);
        assert_eq!(faces, 8, "top d {d}");
        close(v, form(10.0, 10.0 + d, 20.0), &format!("top d {d}"));
        let (v, faces) = moved(&b, right, d);
        assert_eq!(faces, 8, "right d {d}");
        close(v, form(10.0 + d, 10.0, 20.0 + d), &format!("right d {d}"));
    }
}

/// Three rounds at a corner meet in a ball. The moved top takes its two rounds and the ball with it
/// (row PF7800): the body grows by its section below the ball, the square less the upright round's
/// corner, times the move. The pin refuses both moves (c72e97cac7: the blend "could not be taken off").
#[test]
fn three_rounds_at_a_corner_follow_the_moved_top() {
    let p = Point3::new;
    let b = rounded(
        [10.0; 3],
        &[p(5.0, 0.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 0.0, 5.0)],
        2.0,
    );
    let (top, n) = (plane(&b, 2, 10.0), b.faces().count());
    // each round cuts (1 - pi/4) r^2 off its edge, the ball (1 - pi/6) r^3 off its corner
    let r = 2.0_f64;
    let form = |h: f64| {
        100.0 * h
            - (1.0 - PI / 4.0) * r * r * (2.0 * (10.0 - r) + (h - r))
            - (1.0 - PI / 6.0) * r * r * r
    };
    for d in [2.0, -2.0] {
        let (v, faces) = moved(&b, top, d);
        assert_eq!(faces, n, "d {d}");
        close(v, form(10.0 + d), &format!("d {d}"));
    }
}
