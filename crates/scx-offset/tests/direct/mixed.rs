// Written for solidcorex. Apache-2.0.
//! Moved corners between two rounds of opposite convexity, against solidcore's volumes.
use super::{Affine, mm};
use crate::in_plane as direct;
use scx_blend::{BlendAsk, BlendOptions, Chamfer, MixedPatch, Size, TurnChoice, blend_with};
use scx_brep::{
    Brep, Document, EdgeId, FaceId,
    op::{Cx, Event, NoTrace, PlainCx, Scratch, Settings, Trace},
};
use scx_local::Motion;
use scx_num::{
    budget::{Budget, Stop},
    cert::Proofs,
    error::ErrorKind,
    frame::Frame,
    vector3d::{Point3, Vec3},
};
use scx_surface::{Surface, blend::Section};

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A face, how far it moves and the volume then.
type Move = (u32, f64, f64);
/// The sharp solid, its rounded edges, their radius, how near the volumes lie and the moves.
type Case = (&'static str, [u32; 2], f64, f64, &'static [Move]);

/// solidcore refuses each of these moves on the rounded solid. The volumes are its own: the
/// sharp solid's face moved, then its two edges rounded. On the landing the two kernels agree
/// to 1e-8. On the post solidcore's rolling round is a fit, and the solid before any move
/// already differs by 2.8e-4, so the moves are held to that.
#[test]
fn moved_mixed_corners_enclose_the_volume_of_a_fresh_blend() {
    let landing = include_str!("../../../scx-blend/tests/data/mixed_landing.txt");
    let post = include_str!("../data/round_on_post.scx.txt");
    let cases: [Case; 2] = [
        (
            landing,
            [25, 12],
            0.25,
            1e-6,
            &[
                (0, 0.7, 11_825.566_205_268_4),
                (6, -0.1, 11_525.371_289_973_0),
                (11, 0.2, 11_547.367_464_814_0),
            ],
        ),
        (
            post,
            [18, 22],
            0.35,
            4e-4,
            &[
                (2, 0.2, 9_893.584_697_694_1),
                (8, -0.1, 9_812.004_122_438_6),
            ],
        ),
    ];
    let turned = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap();
    for (text, edges, radius, within, moves) in cases {
        for (proofs, place) in [
            (Proofs::Prove, Affine::translation(Vec3::ZERO)),
            (Proofs::Sample, turned),
        ] {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let read = scx_record::read_text(text, &doc, scx_record::Limits::default()).unwrap();
            let mut draft = read.edit();
            draft.transform(&place, &doc).unwrap();
            let sharp = draft.finish(&doc).unwrap().0;
            let ask = BlendAsk {
                edges: edges.map(EdgeId::from_raw).to_vec(),
                size: Size::Radius(mm(radius)),
                section: Section::Circle,
            };
            let options = BlendOptions {
                turn: TurnChoice::Mitre,
                ..BlendOptions::default()
            };
            let body = blend_with(&sharp, &[ask], &options, cx).unwrap().done.body;
            for &(face, by, truth) in moves {
                let pick = [FaceId::from_raw(face)];
                let by = Motion::Offset(mm(by));
                let once = direct::move_faces(&body, &pick, by, cx).unwrap().body;
                let drag = direct::prepare(&body, &pick, cx).unwrap();
                let dragged = drag.apply(by, cx).unwrap().body;
                for b in [&once, &dragged] {
                    let v = volume(b);
                    assert!((v - truth).abs() < within, "{proofs:?} {face}: {v} {truth}");
                    let full = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
                    assert!(full.is_clean(), "{proofs:?} {face}: {full:?}");
                }
            }
        }
    }
}

/// The landing with its corner's two edges rounded, and `size` on the long upper edge at
/// x = -11, a side of the stock that touches neither round of the corner. `by` moves that side
/// out before any blend.
fn landing(size: Option<&Size>, by: f64, cx: &mut Cx<'_>) -> Brep {
    let text = include_str!("../../../scx-blend/tests/data/mixed_landing.txt");
    let mut body = scx_record::read_text(text, cx.doc, scx_record::Limits::default()).unwrap();
    if by != 0. {
        let by = Motion::Offset(mm(by));
        body = scx_local::move_faces(&body, &[side(&body)], by, cx)
            .unwrap()
            .body;
    }
    let ask = BlendAsk {
        edges: [25, 12].map(EdgeId::from_raw).to_vec(),
        size: Size::Radius(mm(0.25)),
        section: Section::Circle,
    };
    let options = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    body = blend_with(&body, &[ask], &options, cx).unwrap().done.body;
    let Some(size) = size else { return body };
    let far = |p: Point3| (p.x + 11. + by).abs() < 1e-7 && (p.z - 9.5).abs() < 1e-7;
    let edge = body
        .edges()
        .find(|e| far(e.start().point()) && far(e.end().point()))
        .unwrap()
        .id();
    let section = if matches!(size, Size::Radius(_)) {
        Section::Circle
    } else {
        Section::Chord
    };
    let ask = BlendAsk {
        edges: vec![edge],
        size: size.clone(),
        section,
    };
    blend_with(&body, &[ask], &BlendOptions::default(), cx)
        .unwrap()
        .done
        .body
}

/// The stock's side at the least x.
fn side(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            f.bounding_box()
                .is_some_and(|b| b.max().x < -10.99 && b.max().y - b.min().y > 20.)
        })
        .unwrap()
        .id()
}

/// Rounds that meet in one mixed corner go one way, every other set of carried blends the way it
/// went before there were such corners. Here the moved side carries a named chamfer, or a plain
/// round, on an edge whose other support touches the corner: the corner itself must stay as it
/// is and the blend must follow, as modelled afresh.
#[test]
fn a_blend_beside_a_mixed_corner_follows_without_it() {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    for size in [
        Size::Chamfer(Chamfer::Equal(mm(0.5))),
        Size::Radius(mm(0.5)),
    ] {
        let body = landing(Some(&size), 0., cx);
        let plain = landing(None, 0., cx);
        assert_eq!(body.faces().count(), plain.faces().count() + 1);
        let blend = body
            .faces()
            .find(|f| {
                let b = f.bounding_box().unwrap();
                b.max().x < -10.49 && b.min().z > 8.99 && b.max().y - b.min().y > 20.
            })
            .unwrap()
            .id();
        let named: &[FaceId] = if matches!(size, Size::Radius(_)) {
            &[]
        } else {
            &[blend]
        };
        for by in [0.3, -0.2] {
            let want = landing(Some(&size), by, cx);
            let drag = direct::prepare_with_chamfers(&body, &[side(&body)], named, cx).unwrap();
            let got = drag.apply(Motion::Offset(mm(by)), cx).unwrap().body;
            let full = scx_check::check(&got, cx, scx_check::Scope::Full).unwrap();
            assert!(full.is_clean(), "{size:?} {by}: {full:?}");
            assert_eq!(got.faces().count(), want.faces().count());
            let (v, w) = (volume(&got), volume(&want));
            assert!((v - w).abs() < 1e-6, "{size:?} {by}: {v} {w}");
        }
    }
}

/// A block 20 by 30 by 10 (its side at `x = x0`, its top at `z1`) with a post of radius 7 up its
/// side about the origin, the post's seam `seam` round from x; the block's top edge along that
/// side and the post's foot are rounded together at 0.5.
fn block_and_post([x0, y0, z1]: [f64; 3], seam: f64, cx: &mut Cx<'_>) -> Brep {
    let at = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let size = [20. - x0, 15. - y0, z1].map(mm);
    let block = scx_make::block(&at(x0, y0, 0.), size, cx).unwrap().body;
    let way = Vec3::new(scx_num::fmath::cos(seam), scx_num::fmath::sin(seam), 0.);
    let axis = Frame::new(Point3::new(0., 0., 3.), Vec3::Z, way).unwrap();
    let post = scx_make::cylinder(&axis, mm(7.), mm(11.), cx).unwrap().body;
    let sharp = scx_boolean::boolean(&block, &post, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    // The foot of the post on the top, and the stretch of the side's edge at the least y.
    let edges = sharp
        .edges()
        .filter(|e| {
            let b = e.bounding_box().unwrap();
            let top = b.min().z > z1 - 0.01 && b.max().z < z1 + 0.01;
            let foot = b.max().x > x0 + 0.1 && b.min().y > -7.01 && b.max().y < 7.01;
            top && (foot || (b.max().x < x0 + 0.01 && b.max().y < 0.))
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(0.5)),
        section: Section::Circle,
    };
    let options = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    blend_with(&sharp, &[ask], &options, cx).unwrap().done.body
}

/// PF8238: planes beside a corner of two rounds whose bent one runs about a post, replaced one at
/// a time and together, in either order. The post's seam stands off the round, or cuts it in two.
/// solidcore refuses every move of the side or the top here (`BlendsNotFollowed`); the volumes are
/// its own, of the moved block rounded afresh, whose rolling round is a fit to 5e-5.
#[test]
fn planes_beside_a_round_about_a_post_move_with_their_corner() {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let whole = [0., -15., 10.];
    for seam in [core::f64::consts::PI, 0.] {
        let body = block_and_post(whole, seam, cx);
        let plane = |n: Vec3, d: f64| {
            body.faces()
                .find(|f| {
                    matches!(f.surface(), Surface::Plane(p)
                        if p.frame().z().as_vec().dot(n).abs() > 0.999
                            && ((p.frame().origin() - Point3::ORIGIN).dot(n) - d).abs() < 1e-6)
                })
                .unwrap()
                .id()
        };
        let side = (plane(Vec3::X, 0.), Vec3::X * 0.5);
        let end = (plane(Vec3::Y, -15.), Vec3::Y * 0.5);
        let top = (plane(Vec3::Z, 10.), Vec3::Z * 0.5);
        for (moves, to, truth) in [
            (vec![side], [0.5, -15., 10.], 7_054.207_706),
            (vec![end], [0., -14.5, 10.], 7_055.331_264),
            (vec![top], [0., -15., 10.5], 7_416.819_929),
            (vec![side, end], [0.5, -14.5, 10.], 6_956.734_531),
            (vec![end, side], [0.5, -14.5, 10.], 6_956.734_531),
        ] {
            let with: Vec<_> = moves
                .iter()
                .map(|&(id, by)| {
                    let s = body.face(id).unwrap().surface();
                    (id, s.transformed(&Affine::translation(by)).unwrap().0)
                })
                .collect();
            let moved = direct::replace_faces(&body, &with, cx).unwrap();
            let v = volume(&moved.body);
            assert!((v - truth).abs() < 1e-4, "{seam} {to:?}: {v} {truth}");
            let fresh = block_and_post(to, seam, cx);
            assert!((v - volume(&fresh)).abs() < 1e-6, "{seam} {to:?}");
            assert_eq!(moved.body.faces().len(), fresh.faces().len());
            assert_eq!(moved.body.edges().len(), fresh.edges().len());
            let full = scx_check::check(&moved.body, cx, scx_check::Scope::Full).unwrap();
            assert!(full.is_clean(), "{seam} {to:?}: {full:?}");
            // The rounds of the corner go on under their own names.
            for f in body.faces() {
                assert!(!moved.changes.faces.kept(f.id()).is_empty(), "{:?}", f.id());
            }
        }
    }
}

/// The block whose side and top lean, `side` and `end` moved in by so much, with an upright post
/// out of the side; the top's edges with the post and with the side below it rounded at 0.5, the
/// patch where the two rounds meet laid by the construction `by`.
fn leaning_block_and_post([side, end]: [f64; 2], by: MixedPatch, cx: &mut Cx<'_>) -> Brep {
    let lean_side = Vec3::new(-0.999_775_7, 0., -0.021_178_5);
    let lean_top = Vec3::new(0., 0.011_506_7, 0.999_933_8);
    let make = |f: &Frame, c: [f64; 3], cx: &mut Cx<'_>| scx_make::block(f, c.map(mm), cx).unwrap();
    let base = Frame::new(Point3::new(-14., -11. + end, -6.), Vec3::Z, Vec3::X).unwrap();
    let mut body = make(&base, [22., 23. - end, 20.], cx).body;
    // Both cuts are blocks standing on their plane, large enough to take all beyond it.
    for (at, n) in [
        (Point3::new(-10.54, 0., 9.87) - lean_side * side, lean_side),
        (Point3::new(0., 0., 9.87), lean_top),
    ] {
        let x = Vec3::Y.cross(n);
        let corner = at - x * 40. - n.cross(x) * 40.;
        let cut = make(&Frame::new(corner, n, x).unwrap(), [80., 80., 30.], cx).body;
        body = scx_boolean::boolean(&body, &cut, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
    }
    let foot = Point3::new(-10.556_562_5, 3.083_025, -1.4625);
    let axis = Frame::new(foot, Vec3::Z, Vec3::X).unwrap();
    let post = scx_make::cylinder(&axis, mm(6.944_437_5), mm(12.9625), cx).unwrap();
    let sharp = scx_boolean::boolean(&body, &post.body, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let on = |e: &scx_brep::Edge<'_>, n: Vec3| {
        e.fins().any(|g| {
            matches!(sharp.face(g.face).unwrap().surface(), Surface::Plane(p)
                if p.frame().z().as_vec().dot(n).abs() > 1. - 1e-6)
        })
    };
    let round = |e: &scx_brep::Edge<'_>| {
        e.fins()
            .any(|g| matches!(sharp.face(g.face).unwrap().surface(), Surface::Cylinder(_)))
    };
    let edges: Vec<_> = sharp
        .edges()
        .filter(|e| {
            on(e, lean_top)
                && (round(e) || (on(e, lean_side) && e.bounding_box().unwrap().max().y < 0.))
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 3);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(0.5)),
        section: Section::Circle,
    };
    let options = BlendOptions {
        mixed_patch: by,
        ..BlendOptions::default()
    };
    blend_with(&sharp, &[ask], &options, cx).unwrap().done.body
}

/// PF8238, the walls of outside PR #387's reproduction: the top leans against the post, so the bent
/// round is a rolling blend, one face past the post's seam (row PF7705). Each move gives the moved block
/// rounded afresh.
#[test]
fn planes_beside_a_rolling_round_past_a_seam_move_with_their_corner() {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = leaning_block_and_post([0., 0.], MixedPatch::Current, cx);
    let bent = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Procedural(_));
    assert_eq!(body.faces().filter(bent).count(), 1);
    let plane = |n: Vec3, at: Point3| {
        body.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().as_vec().dot(n).abs() > 1. - 1e-6
                        && (p.frame().origin() - at).dot(n).abs() < 1e-6)
            })
            .unwrap()
            .id()
    };
    let lean = Vec3::new(-0.999_775_7, 0., -0.021_178_5);
    let side = (plane(lean, Point3::new(-10.54, 0., 9.87)), lean * -0.5);
    let end = (plane(Vec3::Y, Point3::new(0., -11., 0.)), Vec3::Y * 0.5);
    for (moves, to) in [
        (vec![side], [0.5, 0.]),
        (vec![end], [0., 0.5]),
        (vec![side, end], [0.5, 0.5]),
        (vec![end, side], [0.5, 0.5]),
    ] {
        let with: Vec<_> = moves
            .iter()
            .map(|&(id, by)| {
                let s = body.face(id).unwrap().surface();
                (id, s.transformed(&Affine::translation(by)).unwrap().0)
            })
            .collect();
        let moved = direct::replace_faces(&body, &with, cx).unwrap();
        let fresh = leaning_block_and_post(to, MixedPatch::Current, cx);
        let (v, truth) = (volume(&moved.body), volume(&fresh));
        assert!((v - truth).abs() < 1e-6, "{to:?}: {v} {truth}");
        assert_eq!(moved.body.faces().len(), fresh.faces().len());
        assert_eq!(moved.body.edges().len(), fresh.edges().len());
        let full = scx_check::check(&moved.body, cx, scx_check::Scope::Full).unwrap();
        assert!(full.is_clean(), "{to:?}: {full:?}");
    }
}

/// PF8439: the same body as a version before PF7352 left it, the patch between the two rounds
/// up to 0.025 mm from today's. It is the kernel's own, so the side beside the corner moves, and
/// the corner is laid as today's: the moved block rounded afresh. The end moves too; it does not
/// reach the corner, whose patch stays as recorded.
#[test]
fn a_corner_an_older_version_made_moves_as_today_s() {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let today = volume(&leaning_block_and_post([0., 0.], MixedPatch::Current, cx));
    let body = leaning_block_and_post([0., 0.], MixedPatch::PlaneRib, cx);
    // The two patches do differ, or the test shows nothing.
    let apart = (volume(&body) - today).abs();
    assert!(apart > 1e-6 && apart < 1e-2, "{apart}");
    for (n, at, by, to, then) in [
        (
            Vec3::new(-0.999_775_7, 0., -0.021_178_5),
            Point3::new(-10.54, 0., 9.87),
            -0.5,
            [0.5, 0.],
            MixedPatch::Current,
        ),
        (
            Vec3::Y,
            Point3::new(0., -11., 0.),
            0.5,
            [0., 0.5],
            MixedPatch::PlaneRib,
        ),
    ] {
        let face = body
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().as_vec().dot(n).abs() > 1. - 1e-6
                        && (p.frame().origin() - at).dot(n).abs() < 1e-6)
            })
            .unwrap();
        let (surface, _) = face
            .surface()
            .transformed(&Affine::translation(n * by))
            .unwrap();
        let moved = direct::replace_faces(&body, &[(face.id(), surface)], cx).unwrap();
        let truth = volume(&leaning_block_and_post(to, then, cx));
        let v = volume(&moved.body);
        assert!((v - truth).abs() < 1e-6, "{to:?}: {v} {truth}");
        let full = scx_check::check(&moved.body, cx, scx_check::Scope::Full).unwrap();
        assert!(full.is_clean(), "{to:?}: {full:?}");
    }
}

/// Cancels the operation where it goes on to the older construction of a corner.
struct StopAtOlder<'a>(&'a Stop);

impl Trace for StopAtOlder<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase("older corner") {
            self.0.set();
        }
    }
}

/// PF8439: a cancel, or a budget that runs out, while the older construction is laid beside the
/// recorded patch comes back as that, not as a patch that could not be reproduced.
#[test]
fn a_stop_or_a_limit_inside_the_older_construction_is_itself() {
    let doc = Document::default();
    let body = |by| leaning_block_and_post([0., 0.], by, &mut PlainCx::new().cx(&doc));
    let (today, older) = (body(MixedPatch::Current), body(MixedPatch::PlaneRib));
    let side = |b: &Brep| {
        let lean = Vec3::new(-0.999_775_7, 0., -0.021_178_5);
        let at = Point3::new(-10.54, 0., 9.87);
        b.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().as_vec().dot(lean).abs() > 1. - 1e-6
                        && (p.frame().origin() - at).dot(lean).abs() < 1e-6)
            })
            .unwrap()
            .id()
    };
    let kind = |cx: &mut Cx<'_>| {
        direct::prepare(&older, &[side(&older)], cx)
            .err()
            .map(|e| e.kind())
    };

    // Today's body needs the one construction, the older body both.
    let (mut one, mut both) = (PlainCx::new(), PlainCx::new());
    direct::prepare(&today, &[side(&today)], &mut one.cx(&doc)).unwrap();
    assert_eq!(kind(&mut both.cx(&doc)), None);
    let (one, both) = (one.charged(), both.charged());
    assert!(both > one + 1000, "{one} {both}");
    for eighth in [1, 3, 5, 7] {
        let limit = one + (both - one) * eighth / 8;
        let short = kind(&mut PlainCx::with_budget(limit).cx(&doc));
        assert_eq!(
            short,
            Some(ErrorKind::Exhausted),
            "{limit} of {one}..{both}"
        );
    }

    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let sink = StopAtOlder(&stop);
    let stopped = kind(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &sink));
    assert!(stop.is_set());
    assert_eq!(stopped, Some(ErrorKind::Cancelled));
}
