// Written for solidcorex. Apache-2.0.
//! A shell open at a cylinder round (row PF7356): whole, split into pieces, at one piece only,
//! and with the flats beside it. Where the two walls' insets meet each other
//! before either reaches the round, each wall ends square where the round begins; where one
//! reaches it, it runs on to it. Each against its closed form. A face asked open is opened or
//! the shell is refused: a closed shell is never given back for it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeShape, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, Shelled, shell};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Cylinder, Plane, Surface};

/// Seams at +X, and where an app puts them.
const SEAMS: [f64; 2] = [0.0, 0.6131];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn p3([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        p3(o),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The frame at `o` about +Z with its x axis `seam` radians off +X.
fn about(o: [f64; 3], seam: f64) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [cos(seam), sin(seam), 0.0])
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&about(o, 0.0), s.map(mm), cx))
        .unwrap()
        .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(&about(o, seam), mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The edges whose middles lie where `at` says rounded by `r`.
fn rounded(body: &Brep, r: f64, at: impl Fn(Point3) -> bool) -> Result<Brep, String> {
    let edges: Vec<_> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.1, 0.5, 0.8]
                .iter()
                .all(|s| at(curve.point(interval.min() + s * interval.length()))),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!edges.is_empty());
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx))
        .map(|b| b.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn on(b: &Brep, f: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|x| f(x.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

fn domes(b: &Brep) -> Vec<FaceId> {
    on(b, |s| matches!(s, Surface::Sphere(_)))
}

fn rounds(b: &Brep) -> Vec<FaceId> {
    on(b, |s| matches!(s, Surface::Cylinder(_)))
}

/// The faces on the plane through `p` with the normal `n`, either way.
fn flat(b: &Brep, p: [f64; 3], n: [f64; 3]) -> Vec<FaceId> {
    let n = Vec3::new(n[0], n[1], n[2]);
    on(b, |s| {
        matches!(s, Surface::Plane(s) if s.frame().z().as_vec().cross(n).length() < 1e-9
            && (s.frame().origin() - p3(p)).dot(n).abs() < 1e-7)
    })
}

/// `faces` of `b` split by the plane through `p` with the normal `n`.
fn split(b: &Brep, faces: &[FaceId], p: [f64; 3], n: [f64; 3]) -> Brep {
    let plane = Surface::Plane(Plane::new(frame(p, n, [0.3, 1.0, 0.1])));
    with_cx(|cx| split_faces(b, faces, &[Tool::Surface(&plane)], cx))
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What is wrong with `made` as a clean solid of volume `want`, `faces` faces where given.
fn wrong<E: core::fmt::Debug>(
    made: &Result<Brep, E>,
    want: f64,
    faces: Option<usize>,
) -> Option<String> {
    let b = match made {
        Ok(b) => b,
        Err(e) => return Some(format!("{e:?}")),
    };
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import))
        .unwrap()
        .class;
    let (v, n) = (vol(b), b.faces().count());
    let good = class == Class::Solid
        && (v - want).abs() < 1e-9 * want.abs()
        && faces.is_none_or(|f| f == n);
    (!good).then(|| format!("{class:?}, volume {v} for {want}, {n} faces for {faces:?}"))
}

/// Gathers what is wrong in a table's cases, all of them named at once.
#[derive(Default)]
struct Table(Vec<String>);

impl Table {
    fn case<E: core::fmt::Debug>(
        &mut self,
        what: &str,
        made: &Result<Brep, E>,
        want: f64,
        faces: Option<usize>,
    ) {
        if let Some(why) = wrong(made, want, faces) {
            self.0.push(format!("{what}: {why}"));
        }
    }

    fn done(self) {
        assert!(self.0.is_empty(), "{}", self.0.join("\n"));
    }
}

fn shelled(b: &Brep, open: &[FaceId], t: f64) -> Result<Brep, OffsetError> {
    with_cx(|cx| shell(b, open, mm(-t), Join::Extend, cx)).map(|d| d.body)
}

/// The pin's `a_block_open_at_a_split_round_shells_with_its_walls_cut_square`: a 30 x 16 x 14
/// block with a long top edge rounded 5, open at the round, whole and split lengthwise. The two
/// walls' insets meet before either reaches the round, so each wall ends square where it begins.
#[test]
fn a_block_open_at_a_round_whole_or_split_cuts_its_walls_square() {
    let quarter = 25.0 * PI / 4.0;
    let whole = rounded_block();
    let mut table = Table::default();
    for at in [None, Some(9.0 + 5.0 * 0.5_f64.sqrt()), Some(11.0)] {
        let b = at.map_or_else(
            || whole.clone(),
            |z| split(&whole, &rounds(&whole), [0.0, 0.0, z], [0.0, 0.0, 1.0]),
        );
        assert_eq!(rounds(&b).len(), if at.is_some() { 2 } else { 1 });
        for t in [1.5, 2.0, 3.0, 4.0] {
            let inside = (16.0 - 2.0 * t) * (14.0 - 2.0 * t) + quarter - (5.0 - t) * (5.0 - t);
            let want = 30.0 * (16.0 * 14.0 - 25.0 + quarter) - (30.0 - 2.0 * t) * inside;
            table.case(
                &format!("split {at:?}, wall {t}"),
                &shelled(&b, &rounds(&b), t),
                want,
                // Six sides outside, six in the cavity, where the two walls end square two, and
                // what is left of the round over each end wall, in the pieces it was split into.
                Some(if at.is_some() { 18 } else { 16 }),
            );
        }
    }
    table.done();
}

/// The pin's `a_slot_shelled_open_at_a_split_round_end_keeps_the_round_up_to_its_inner_walls`:
/// the round end split by x = 22, short of the inner walls' crossing at x = 23.
#[test]
fn a_slot_open_at_its_split_round_end_opens_as_at_a_whole_one() {
    let mut table = Table::default();
    for seam in SEAMS {
        let b = op(
            &block([0.0, -5.0, 0.0], [20.0, 10.0, 10.0]),
            &cylinder([20.0, 0.0, 0.0], 5.0, 10.0, seam),
            BooleanOp::Union,
        );
        let b = split(&b, &rounds(&b), [22.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        assert!(rounds(&b).len() >= 3);
        let want = 10.0 * (200.0 + 12.5 * PI) - 8.0 * (164.0 + 25.0 * asin(0.8));
        table.case(
            &format!("seam {seam}"),
            &shelled(&b, &rounds(&b), 1.0),
            want,
            None,
        );
    }
    table.done();
}

/// The rounded block's section less the wall `t` all round, and its length inside the walls.
fn rounded_block() -> Brep {
    rounded(&block([-15.0, -8.0, 0.0], [30.0, 16.0, 14.0]), 5.0, |p| {
        (p.y + 8.0).abs() < 1e-9 && (p.z - 14.0).abs() < 1e-9
    })
    .unwrap()
}

/// A block with the three edges at one corner rounded 5: three rounds and a ball.
fn rounded_corner() -> Brep {
    let cube = block([0.0; 3], [30.0, 16.0, 14.0]);
    rounded(&cube, 5.0, |p| {
        [p.x, p.y, p.z - 14.0]
            .iter()
            .filter(|c| c.abs() < 1e-9)
            .count()
            == 2
    })
    .unwrap()
}

/// The volume of the rounded block's wall round a cavity of section `inside`.
fn walls(t: f64, inside: f64) -> f64 {
    30.0 * (16.0 * 14.0 - 25.0 + 25.0 * PI / 4.0) - (30.0 - 2.0 * t) * inside
}

/// Open at one of the round's two halves: the other half keeps its wall, a round of `5 - t`,
/// and the cavity runs out to the open one over its 45 degrees, square at both its sides.
#[test]
fn a_block_open_at_half_its_round_opens_that_half() {
    let whole = rounded_block();
    let b = split(
        &whole,
        &rounds(&whole),
        [0.0, 0.0, 9.0 + 5.0 * 0.5_f64.sqrt()],
        [0.0, 0.0, 1.0],
    );
    assert_eq!(rounds(&b).len(), 2);
    let mut table = Table::default();
    for f in rounds(&b) {
        for t in [1.5, 2.0, 3.0, 4.0] {
            let r = 5.0 - t;
            let inside = (16.0 - 2.0 * t) * (14.0 - 2.0 * t) - (1.0 - PI / 4.0) * r * r
                + PI / 8.0 * (25.0 - r * r);
            table.case(
                &format!("at {f:?}, wall {t}"),
                &shelled(&b, &[f], t),
                walls(t, inside),
                None,
            );
        }
    }
    table.done();
}

/// Open at the round and the flats beside it: the wall left beside the round runs on to it.
#[test]
fn a_block_open_at_its_round_and_the_flats_beside_it_opens_at_each() {
    let b = rounded_block();
    let (top, front) = (
        flat(&b, [0.0, 0.0, 14.0], [0.0, 0.0, 1.0]),
        flat(&b, [0.0, -8.0, 0.0], [0.0, 1.0, 0.0]),
    );
    assert_eq!((top.len(), front.len()), (1, 1));
    let mut table = Table::default();
    for t in [1.0, 1.5, 2.0, 3.0, 4.0] {
        // the corner outside the round over the first 5 - t from its axis
        let r: f64 = 5.0 - t;
        let corner = 5.0 * r - 0.5 * (r * (25.0 - r * r).sqrt() + 25.0 * asin(r / 5.0));
        for (what, faces, inside) in [
            ("top", vec![&top], (16.0 - 2.0 * t) * (14.0 - t) - corner),
            (
                "front",
                vec![&front],
                (16.0 - t) * (14.0 - 2.0 * t) - corner,
            ),
            (
                "both",
                vec![&top, &front],
                (16.0 - t) * (14.0 - t) - 25.0 * (1.0 - PI / 4.0),
            ),
        ] {
            let mut open = rounds(&b);
            open.extend(faces.into_iter().flatten());
            table.case(
                &format!("with {what}, wall {t}"),
                &shelled(&b, &open, t),
                walls(t, inside),
                None,
            );
        }
    }
    table.done();
}

/// Walls thin enough to reach the round (under `5 (1 - sqrt(1 / 2))`, 1.464) run on to it, and
/// the round keeps the strip between: the cavity is the box inside the walls less the corner
/// outside the round.
#[test]
fn a_block_open_at_its_round_under_thin_walls_keeps_the_strips_beside_it() {
    let b = rounded_block();
    let mut table = Table::default();
    for t in [0.5, 1.0, 1.4] {
        // the box's corner outside the round: a square of 5 - t less the disc's part of it
        let r: f64 = 5.0 - t;
        let h = (25.0 - r * r).sqrt();
        let disc = |x: f64| 0.5 * (x * (25.0 - x * x).sqrt() + 25.0 * asin(x / 5.0));
        let corner = r * (r - h) - (disc(r) - disc(h));
        let inside = (16.0 - 2.0 * t) * (14.0 - 2.0 * t) - corner;
        table.case(
            &format!("wall {t}"),
            &shelled(&b, &rounds(&b), t),
            walls(t, inside),
            None,
        );
    }
    table.done();
}

/// Whatever a shell cannot open it refuses (a corner's ball with its rounds, and a net's round under
/// walls that meet before it, among them): a corner's ball, alone and with its rounds, and the
/// round as a net, are opened (less volume than the closed shell leaves) or refused.
#[test]
fn an_opening_not_made_is_never_given_back_closed() {
    let corner = rounded_corner();
    assert_eq!((domes(&corner).len(), rounds(&corner).len()), (1, 3));
    let round = rounded_block();
    let at = rounds(&round)[0];
    let face = round.face(at).unwrap();
    let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
    let (doc, mut draft) = (Document::default(), round.edit());
    draft.face_mut(at).unwrap().surface = Surface::Nurbs(net.into());
    draft
        .write_pcurves_fitting(
            at,
            &doc,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let as_net = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let mut both = domes(&corner);
    both.extend(rounds(&corner));
    let mut wrong = Vec::new();
    for (what, b, open) in [
        ("ball", &corner, domes(&corner)),
        ("ball and rounds", &corner, both),
        ("net", &as_net, vec![at]),
    ] {
        for t in [1.0, 1.5, 2.0, 3.0, 4.0] {
            let made = shelled(b, &open, t);
            println!("{what}, wall {t}: {:?}", made.as_ref().map(vol));
            let Ok(made) = made else { continue };
            let closed = vol(&shelled(b, &[], t).unwrap());
            if vol(&made) > closed - 1.0 {
                wrong.push(format!("{what}, wall {t}: {} of {closed}", vol(&made)));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A prism 30 high on a section with one round of `r = 5` turning by `turn`: the bottom along
/// +x, the round, a side `long` on, and back. Its sides' corners have the turns the inset's area
/// needs, all convex. `seam` turns the round's own frame.
fn wedge(turn: f64, long: f64, seam: f64) -> (Brep, FaceId) {
    let (c, s) = (cos(turn), sin(turn));
    let at = |a: f64, b: f64| Point2::new(a, b);
    let (centre, end) = (at(16.0, 5.0), at(16.0 + 5.0 * s, 5.0 - 5.0 * c));
    let tip = at(end.x + long * c, end.y + long * s);
    let sides = vec![
        Segment::line(at(0.0, 0.0), at(16.0, 0.0)),
        Segment::arc(centre, at(16.0, 0.0), end, Sense::Forward),
        Segment::line(end, tip),
        Segment::line(tip, at(0.0, tip.y)),
        Segment::line(at(0.0, tip.y), at(0.0, 0.0)),
    ];
    let b = prism(sides);
    let f = rounds(&b)[0];
    (reseamed(&b, f, seam), f)
}

fn prism(sides: Vec<Segment>) -> Brep {
    let doc = Document::default();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    with_cx(|cx| {
        scx_make::extrude(
            &region,
            &about([0.0; 3], 0.0),
            scx_make::Span::new(mm(0.0), mm(30.0)),
            cx,
        )
    })
    .unwrap()
    .body
}

/// `b` with the cylinder of its face `f` on a frame whose x axis is `seam` radians on.
fn reseamed(b: &Brep, f: FaceId, seam: f64) -> Brep {
    let Surface::Cylinder(c) = b.face(f).unwrap().surface() else {
        panic!("{f:?} is no cylinder");
    };
    let (x, y) = (c.frame().x().as_vec(), c.frame().y().as_vec());
    let to = Frame::new(
        c.frame().origin(),
        c.frame().z().as_vec(),
        x * cos(seam) + y * sin(seam),
    )
    .unwrap();
    let (doc, mut draft) = (Document::default(), b.edit());
    draft.face_mut(f).unwrap().surface =
        Surface::Cylinder(Cylinder::new(to, c.radius(), c.sense()).unwrap());
    draft.write_pcurves(f, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The faces of `done`'s warnings that a round went all the way across.
fn across(done: &Done<Shelled>) -> Vec<FaceId> {
    done.report
        .warnings
        .iter()
        .filter(|w| w.kind == WarningKind::RoundOpenedAcross)
        .filter_map(|w| match w.entity {
            Entity::Face(f) => Some(f),
            _ => None,
        })
        .collect()
}

fn told(b: &Brep, open: &[FaceId], t: f64) -> Result<Done<Shelled>, OffsetError> {
    with_cx(|cx| shell(b, open, mm(-t), Join::Extend, cx))
}

/// A round of 30, 60 and 90 degrees, its walls just under and just over the thickness where they
/// meet before it, `5 (1 - cos(turn / 2))`, wherever its seam stands: at either ruling, short of
/// them, and inside the round. Under it the round keeps a strip at each wall; over it the
/// opening is the whole round, and said to be.
#[test]
fn a_round_opens_across_from_the_same_wall_wherever_its_seam_is() {
    let mut table = Table::default();
    for (degrees, long) in [(30.0_f64, 24.0), (60.0, 16.0), (90.0, 12.0)] {
        let turn = degrees.to_radians();
        let half = scx_num::fmath::tan(0.5 * turn);
        let limit = 5.0 * (1.0 - cos(0.5 * turn));
        // The section with its corner sharp: area, girth, and the sum of tan(turn / 2).
        let corner = 16.0 + 5.0 * half;
        let side = long + 5.0 * half;
        let (x, y) = (corner + side * cos(turn), side * sin(turn));
        let area = 0.5 * (corner + x) * y;
        let girth = corner + side + x + y;
        let turns = half + scx_num::fmath::tan(0.5 * (PI - turn)) + 2.0;
        let solid = 30.0 * (area - 25.0 * (half - 0.5 * turn));
        for seam in [0.0, 0.5 * turn, turn, -0.4, 0.3 * turn, 2.0] {
            let (b, f) = wedge(turn, long, seam);
            for t in [0.985 * limit, 1.015 * limit, 2.0] {
                let d = 5.0 - t;
                let sharp = area - girth * t + turns * t * t;
                let way = scx_num::fmath::acos(d / 5.0);
                let inside = if t > limit {
                    sharp + 12.5 * turn - d * d * half
                } else {
                    sharp - d * d * (half - scx_num::fmath::tan(way)) + 12.5 * (turn - 2.0 * way)
                };
                let what = format!("{degrees} degrees, seam {seam}, wall {t}");
                let made = told(&b, &[f], t);
                if let Ok(done) = &made {
                    let said = across(done);
                    if said != if t > limit { vec![f] } else { vec![] } {
                        table.0.push(format!("{what}: said of {said:?}"));
                    }
                }
                let want = solid - (30.0 - 2.0 * t) * inside;
                table.case(&what, &made.map(|d| d.body), want, None);
            }
        }
    }
    table.done();
}

/// Each piece asked open of a split round is said to be open all the way across, and none under
/// the thickness or where no wall is left beside the round.
#[test]
fn a_round_open_across_is_said_of_each_piece() {
    let whole = rounded_block();
    let at = 9.0 + 5.0 * 0.5_f64.sqrt();
    let b = split(&whole, &rounds(&whole), [0.0, 0.0, at], [0.0, 0.0, 1.0]);
    let halves = rounds(&b);
    assert_eq!(halves.len(), 2);
    assert_eq!(across(&told(&b, &halves, 1.4).unwrap()), []);
    assert_eq!(across(&told(&b, &halves, 1.5).unwrap()), halves);
    let round = rounds(&whole);
    let mut open = round.clone();
    open.extend(flat(&whole, [0.0, 0.0, 14.0], [0.0, 0.0, 1.0]));
    open.extend(flat(&whole, [0.0, -8.0, 0.0], [0.0, 1.0, 0.0]));
    assert_eq!(open.len(), 3);
    assert_eq!(across(&told(&whole, &open, 2.0).unwrap()), []);
}

/// Where the walls across the round do not face each other over its whole length, or one of them
/// is curved and moves, nothing is proved of them. Thin walls run on to the round as ever; past
/// that the shell is refused, never given back shut or half open.
#[test]
fn a_round_whose_walls_do_not_face_each_other_all_along_is_never_wrong() {
    let (quarter, f) = wedge(0.5 * PI, 12.0, 0.0);
    let z = 0.5 * 30.0;
    // The far wall set back 1 over half the length: the round is cut there, at an angle.
    let cut = op(
        &quarter,
        &block([20.0, -1.0, -1.0], [5.0, 30.0, z + 1.0]),
        BooleanOp::Subtract,
    );
    // The far wall in two faces, one of them open too.
    let far = flat(&quarter, [21.0, 10.0, 0.0], [1.0, 0.0, 0.0]);
    let parted = split(&quarter, &far, [0.0, 0.0, z], [0.0, 0.0, 1.0]);
    let part = flat(&parted, [21.0, 10.0, 0.0], [1.0, 0.0, 0.0]);
    assert_eq!(part.len(), 2);
    // The round running on into a rod's wall of 20 through 30 degrees.
    let (c, s) = (cos(PI / 3.0), sin(PI / 3.0));
    let at = |a: f64, b: f64| Point2::new(a, b);
    let meet = at(16.0 + 5.0 * s, 5.0 - 5.0 * c);
    let big = at(meet.x - 20.0 * s, meet.y + 20.0 * c);
    let high = at(big.x + 20.0, big.y);
    let curved = prism(vec![
        Segment::line(at(0.0, 0.0), at(16.0, 0.0)),
        Segment::arc(at(16.0, 5.0), at(16.0, 0.0), meet, Sense::Forward),
        Segment::arc(big, meet, high, Sense::Forward),
        Segment::line(high, at(0.0, high.y)),
        Segment::line(at(0.0, high.y), at(0.0, 0.0)),
    ]);
    let small = on(
        &curved,
        |s| matches!(s, Surface::Cylinder(c) if c.radius().mm() < 6.0),
    );
    assert_eq!(small.len(), 1);
    // Under the thickness the walls run on to the round. The cavity then holds, over the closed
    // one, the part of the ring from 4.5 to 5 about the round's axis inside both walls: here as
    // a sum over the angle from the bottom's ruling, `wall` giving the far wall's distance.
    let ring = |turn: f64, wall: &dyn Fn(f64) -> f64| {
        let n = 200_000;
        let step = turn / f64::from(n);
        let part = |i: i32| {
            let a = (f64::from(i) + 0.5) * step;
            let out = wall(a).min(4.5 / cos(a)).min(5.0);
            0.5 * (out * out - 4.5 * 4.5).max(0.0)
        };
        (0..n).map(part).sum::<f64>() * step
    };
    let past = ring(PI / 3.0, &|a| {
        let b = PI / 3.0 - a;
        (19.5 * 19.5 - 225.0 * sin(b) * sin(b)).sqrt() - 15.0 * cos(b)
    });
    let upper = ring(0.5 * PI, &|a| 4.5 / sin(a));
    // The set back half's wall stands 3.5 from the axis.
    let lower = ring(0.5 * PI, &|a| 3.5 / sin(a));
    assert_eq!(rounds(&quarter), [f]);
    let round = |b: &Brep| rounds(b)[0];
    let mut table = Table::default();
    for (what, b, open, more) in [
        // the set back half's cavity reaches 0.5 up past the ledge between the two
        (
            "cut",
            &cut,
            vec![round(&cut)],
            Some(15.0 * lower + 14.0 * upper),
        ),
        ("parted", &parted, vec![round(&parted), part[0]], None),
        ("curved", &curved, small, Some(29.0 * past)),
    ] {
        for t in [0.5, 1.0, 1.4, 1.5, 2.0, 3.0, 4.0, 5.0] {
            let made = shelled(b, &open, t);
            match more {
                Some(more) if t < 1.0 => {
                    let closed = vol(&shelled(b, &[], t).unwrap());
                    table.case(&format!("{what}, wall {t}"), &made, closed - more, None);
                }
                _ if made.is_ok() => table.0.push(format!("{what}, wall {t}: built")),
                _ => {}
            }
        }
    }
    table.done();
}

/// A block with its top in two parts opened at one of them alone: the cavity comes up under that
/// part, square at the line between, and nothing is said of an opening not made.
#[test]
fn a_block_open_at_one_part_of_its_split_top_opens_that_part() {
    let whole = block([0.0; 3], [20.0, 10.0, 10.0]);
    let top = flat(&whole, [0.0, 0.0, 10.0], [0.0, 0.0, 1.0]);
    let b = split(&whole, &top, [7.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let parts = flat(&b, [0.0, 0.0, 10.0], [0.0, 0.0, 1.0]);
    assert_eq!(parts.len(), 2);
    let mut table = Table::default();
    for part in parts {
        let low = b.face(part).unwrap().bounding_box().unwrap().min().x < 1.0;
        let long = if low { 6.0 } else { 12.0 };
        let made = told(&b, &[part], 1.0);
        if let Ok(done) = &made {
            assert_eq!(done.report.warnings, []);
        }
        table.case(
            &format!("part low {low}"),
            &made.map(|d| d.body),
            2000.0 - 18.0 * 8.0 * 8.0 - long * 8.0,
            None,
        );
    }
    table.done();
}

fn class(b: &Brep, scope: Scope) -> Class {
    with_cx(|cx| scx_check::check(b, cx, scope)).unwrap().class
}

/// A block with a corner rounded by a conic tangent to both sides, off the circle of 5 by
/// `delta` at its middle.
fn conic_block(delta: f64) -> Brep {
    let at = |x: f64, y: f64| Point2::new(x, y);
    // the middle at the distance `5 + delta` from the centre: (5 + 10 w) / (2 + 2 w) root 2
    let m = (5.0 + delta) / 2.0_f64.sqrt();
    let w = (5.0 - 2.0 * m) / (2.0 * m - 10.0);
    prism(vec![
        Segment::line(at(0.0, 0.0), at(16.0, 0.0)),
        Segment::line(at(16.0, 0.0), at(16.0, 9.0)),
        Segment::Conic {
            start: at(16.0, 9.0),
            apex: at(16.0, 14.0),
            end: at(11.0, 14.0),
            weight: w,
        },
        Segment::line(at(11.0, 14.0), at(0.0, 14.0)),
        Segment::line(at(0.0, 14.0), at(0.0, 0.0)),
    ])
}

/// The part of that round's corner square the cavity reaches inside walls of `t`, and the whole.
fn conic_corner(delta: f64, t: f64) -> (f64, f64) {
    let m = (5.0 + delta) / 2.0_f64.sqrt();
    let w = (5.0 - 2.0 * m) / (2.0 * m - 10.0);
    let p = |s: f64| {
        let r = 1.0 - s;
        let d = r * r + 2.0 * w * r * s + s * s;
        (
            5.0 * (r * r + 2.0 * w * r * s) / d,
            5.0 * (s * s + 2.0 * w * r * s) / d,
        )
    };
    // half of the sector from the axis between two parameters
    let sector = |a: f64, b: f64| {
        let n = 20_000;
        let mut sum = 0.0;
        for k in 0..n {
            let q = |i: i32| p(a + (b - a) * f64::from(i) / f64::from(n));
            let ((x0, y0), (x1, y1)) = (q(k), q(k + 1));
            sum += 0.5 * (x0 * y1 - x1 * y0);
        }
        sum
    };
    let whole = sector(0.0, 1.0);
    let d = 5.0 - t;
    if d <= m {
        return (whole, whole);
    }
    let (mut lo, mut hi) = (0.0, 0.5);
    for _ in 0..200 {
        let s = 0.5 * (lo + hi);
        if p(s).0 > d { lo = s } else { hi = s }
    }
    let (x, y) = p(lo);
    (x * y + 2.0 * sector(lo, 0.5), whole)
}

/// The areas of the corner square of 5 inside a round of radius `r` about `(c, c)` from its inner
/// corner: the whole, and, inside one wall of `t` and inside both, what the cavity reaches. The walls
/// that pass each other before the round end square where it begins, so the cavity reaches it all.
fn held_corner(c: f64, r: f64, t: f64) -> [f64; 3] {
    let run = |u: f64| c * u + 0.5 * (u * (r * r - u * u).sqrt() + r * r * asin(u / r));
    let one = |x: f64| 5.0 * c + run(x - c);
    let (d, whole) = (5.0 - t, one(5.0));
    let square = d <= c + r / 2.0_f64.sqrt();
    let both = if square { whole } else { 2.0 * one(d) - whole };
    [whole, one(d), both]
}

/// The block of [`conic_block`] shelled by `t` with its round open: alone, with the cap and with the
/// flat it runs into, from the areas of [`held_corner`].
fn open_volumes([whole, one, both]: [f64; 3], t: f64) -> [f64; 3] {
    let (d, w, h) = (5.0 - t, 16.0 - 2.0 * t, 14.0 - 2.0 * t);
    let block = 30.0 * (16.0 * 14.0 - 25.0 + whole);
    let inside = w * h - d * d + both;
    let to_side = w * (14.0 - t) - 5.0 * d + one;
    [
        block - (30.0 - 2.0 * t) * inside,
        block - (30.0 - t) * inside,
        block - (30.0 - 2.0 * t) * to_side,
    ]
}

/// `b` open at its round alone, with its cap and with the flat the round runs into, against `want`:
/// a sound solid of that volume each, or, where `may_refuse`, none.
fn opened_three_ways(
    table: &mut Table,
    (b, what): (&Brep, &str),
    t: f64,
    want: [f64; 3],
    may_refuse: bool,
) {
    let round = on(b, |s| !matches!(s, Surface::Plane(_)));
    let cap = flat(b, [0.0, 0.0, 30.0], [0.0, 0.0, 1.0]);
    let side = flat(b, [0.0, 14.0, 0.0], [0.0, 1.0, 0.0]);
    assert_eq!([round.len(), cap.len(), side.len()], [1, 1, 1]);
    let sets = [
        ("alone", round.clone()),
        ("and the cap", [round.clone(), cap].concat()),
        ("and the flat", [round, side].concat()),
    ];
    for ((with, open), want) in sets.into_iter().zip(want) {
        match shelled(b, &open, t) {
            Ok(made) => {
                let (v, c) = (vol(&made), class(&made, Scope::Full));
                if c != Class::Solid || (v - want).abs() > 1e-5 {
                    let line = format!("{what}, wall {t}, {with}: {c:?} {v} for {want}");
                    table.0.push(line);
                }
            }
            Err(_) if may_refuse => {}
            Err(e) => table.0.push(format!("{what}, wall {t}, {with}: {e:?}")),
        }
    }
}

/// The round far enough off a circle's to be a net: right or refused.
#[test]
fn a_round_off_its_cylinder_opens_right_or_not_at_all() {
    let mut table = Table::default();
    for delta in [1e-4, -1e-3, 1e-3] {
        let b = conic_block(delta);
        let open = on(&b, |s| !matches!(s, Surface::Plane(_)));
        assert_eq!(open.len(), 1);
        for t in [1.0, 1.46, 1.47, 1.5, 2.0, 3.0, 4.0, 4.5] {
            let (part, whole) = conic_corner(delta, t);
            let [want, ..] = open_volumes([whole, 0.0, part], t);
            if let Ok(made) = shelled(&b, &open, t) {
                let v = vol(&made);
                // the sums over 20000 chords
                if class(&made, Scope::Full) != Class::Solid || (v - want).abs() > 1e-4 {
                    let line = format!("off {delta}, wall {t}: {v} for {want}");
                    table.0.push(line);
                }
            }
        }
    }
    table.done();
}

/// Rows PF8490 and PF8594: the round nearer a circle's, held as a cylinder that touches both sides
/// `delta / (root 2 - 1)` past the round's ends. A wall moved in meets it on both sides of the old
/// edge, and the nearer crossing is the one off the round: the cavity ran on past the edge to it, a
/// sound solid of 1463.10 for 1700.17 at wall 1 with the cap open, 1.2e-5 off. Past 1.4645 the walls
/// meet before the round and end square. Every shell is that of the cylinder, in closed form.
#[test]
fn a_round_a_hair_off_its_ends_opens_as_its_cylinder() {
    let mut table = Table::default();
    for delta in [-2e-5, -5e-6, -1e-6, 1e-6, 3e-6, 5e-6, 1e-5, 1.2e-5, 3e-5] {
        let b = conic_block(delta);
        let c = delta / (2.0_f64.sqrt() - 1.0);
        for t in [0.5, 1.0, 1.4, 1.46, 1.47, 2.0, 4.5] {
            let want = open_volumes(held_corner(c, 5.0 - c, t), t);
            opened_three_ways(&mut table, (&b, &format!("off {delta}")), t, want, false);
        }
    }
    table.done();
}

/// The walls of that block about where they meet on the round, `5 - (c + r / root 2)`: whether they
/// pass is told by the lines they touch the cylinder along, not by the round's edges.
#[test]
fn walls_that_just_pass_or_just_miss_on_such_a_round_are_never_wrong() {
    let mut table = Table::default();
    for delta in [-2e-5, 3e-5] {
        let b = conic_block(delta);
        let c = delta / (2.0_f64.sqrt() - 1.0);
        let meet = 5.0 - (c + (5.0 - c) / 2.0_f64.sqrt());
        for by in [-1e-3, -4e-5, -1e-5, 1e-5, 4e-5, 1e-3] {
            let t = meet + by;
            let want = open_volumes(held_corner(c, 5.0 - c, t), t);
            let what = format!("off {delta}, {by} past the meeting");
            opened_three_ways(&mut table, (&b, &what), t, want, true);
        }
    }
    table.done();
}

/// A corner rounded by a circle of 5 that crosses its sides 5e-7 deep, from the first crossing or
/// from the second, 0.0045 on: tangent by the tolerance, and the face stands on one side of each
/// edge whichever crossing it is.
#[test]
fn a_round_that_crosses_its_sides_under_the_tolerance_opens_as_its_circle() {
    let mut table = Table::default();
    let deep = 5e-7_f64;
    let half = (10.0 * deep).sqrt();
    for on in [-half, half] {
        let at = |x: f64, y: f64| Point2::new(x, y);
        let b = prism(vec![
            Segment::line(at(0.0, 0.0), at(16.0, 0.0)),
            Segment::line(at(16.0, 0.0), at(16.0, 9.0 + deep + on)),
            Segment::arc(
                at(11.0 + deep, 9.0 + deep),
                at(16.0, 9.0 + deep + on),
                at(11.0 + deep + on, 14.0),
                Sense::Forward,
            ),
            Segment::line(at(11.0 + deep + on, 14.0), at(0.0, 14.0)),
            Segment::line(at(0.0, 14.0), at(0.0, 0.0)),
        ]);
        for t in [0.5, 1.0, 1.4, 2.0, 4.0] {
            let [whole, one, both] = held_corner(deep, 5.0, t);
            // The square ends stand where the round's edges do.
            let ends = if t > 1.4645 {
                2.0 * (deep + on) * t
            } else {
                0.0
            };
            let want = open_volumes([whole, one, both - ends], t);
            opened_three_ways(&mut table, (&b, &format!("from {on}")), t, want, false);
        }
    }
    table.done();
}

/// A corner with its three edges rounded 5, open at the ball alone: the rounds keep their walls,
/// each ending in the plane of the ball's arc, and the ball's octant is open. Closed form; the
/// pin 0711cd35e3 gives the same five volumes (1857.7854 at wall 1 to 5305.6548 at 4).
#[test]
fn a_rounded_corner_opens_at_its_ball_alone() {
    let b = rounded_corner();
    let ball = domes(&b);
    assert_eq!(ball.len(), 1);
    // A box with the three edges at one corner rounded r.
    let rounded_box = |[x, y, z]: [f64; 3], r: f64| {
        x * y * z - (1.0 - PI / 4.0) * r * r * (x + y + z - 3.0 * r) - (1.0 - PI / 6.0) * r * r * r
    };
    let mut table = Table::default();
    for t in [0.5, 1.0, 1.5, 2.0, 3.0, 4.0] {
        let r: f64 = 5.0 - t;
        let within = rounded_box([30.0, 16.0, 14.0].map(|s| s - 2.0 * t), r);
        let want = rounded_box([30.0, 16.0, 14.0], 5.0) - within - PI / 6.0 * (125.0 - r * r * r);
        let made = shelled(&b, &ball, t);
        if let Ok(b) = &made {
            // The body written with a hole of the ball's own edges was left undecided by it.
            let full = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
            if full.class != Class::Solid || !full.is_clean() {
                table.0.push(format!("wall {t}: {:?}", full.class));
            }
        }
        table.case(&format!("wall {t}"), &made, want, Some(6 + 3 + 6 + 3 + 3));
    }
    table.done();
}

/// `b` stretched by `by` along the world's axes, then turned by `turn` about a slanted axis. Its
/// cylinders become nets where the stretch is not the same all ways.
fn stretched(b: &Brep, by: [f64; 3], turn: f64) -> Brep {
    let doc = Document::default();
    let mut draft = b.edit();
    let axis = frame([1.0, 2.0, 3.0], [1.0, 2.0, 2.0], [2.0, 1.0, -2.0]);
    let spun = |v: Vec3| {
        let k = *axis.z();
        v * cos(turn) + k.cross(v) * sin(turn) + k * (k.dot(v) * (1.0 - cos(turn)))
    };
    let map = scx_num::math::Affine::from_axes(
        spun(Vec3::X) * by[0],
        spun(Vec3::Y) * by[1],
        spun(Vec3::Z) * by[2],
        Point3::ORIGIN,
    );
    draft.transform(&map, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The rounded block, whole and with its round split at two places.
fn whole_and_split() -> Vec<(&'static str, Brep)> {
    let whole = rounded_block();
    let at = |z: f64| split(&whole, &rounds(&whole), [0.0, 0.0, z], [0.0, 0.0, 1.0]);
    vec![
        ("whole", whole.clone()),
        ("split in halves", at(9.0 + 5.0 * 0.5_f64.sqrt())),
        ("split at 11", at(11.0)),
    ]
}

/// The rounded block's section inside walls of `t`, open at its round.
fn section_inside(t: f64) -> f64 {
    let d = 5.0 - t;
    let sharp = (16.0 - 2.0 * t) * (14.0 - 2.0 * t);
    if t > 5.0 * (1.0 - 0.5_f64.sqrt()) {
        return sharp + 6.25 * PI - d * d;
    }
    // up to the round between the two planes' crossings with it
    let up = (25.0 - d * d).sqrt();
    sharp - d * d + d * up + 12.5 * (0.5 * PI - 2.0 * asin(up / 5.0))
}

/// PF7518. The block stretched to twice its length holds its round as a net, still the same
/// cylinder, and opens at it as the block of that length does: the walls that pass each other
/// before the round end square where it begins, and it is said. Lying along the axes and turned.
#[test]
fn a_block_stretched_along_its_round_opens_at_it() {
    let mut table = Table::default();
    for (what, b) in whole_and_split() {
        let faces = rounds(&b);
        for turn in [0.0, 0.7] {
            let long = stretched(&b, [2.0, 1.0, 1.0], turn);
            assert!(
                faces
                    .iter()
                    .all(|&f| matches!(long.face(f).unwrap().surface(), Surface::Nurbs(_)))
            );
            for t in [1.0, 1.4, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5] {
                let what = format!("{what}, turned {turn}, wall {t}");
                let solid = 60.0 * (16.0 * 14.0 - 25.0 + 6.25 * PI);
                let want = solid - (60.0 - 2.0 * t) * section_inside(t);
                let done = told(&long, &faces, t);
                if let Ok(d) = &done {
                    let said = if t < 1.45 { vec![] } else { faces.clone() };
                    if across(d) != said || class(&d.body, Scope::Full) != Class::Solid {
                        table.0.push(format!("{what}: {:?}", d.report.warnings));
                    }
                }
                // Split off its middle, a thin wall's plane meets the round on the other piece's net.
                if what.starts_with("split at 11") && t < 1.45 && done.is_err() {
                    continue;
                }
                table.case(&what, &done.map(|d| d.body), want, None);
            }
        }
    }
    table.done();
}

/// A net proved a cylinder, its walls facing each other over part of its length only, so they are
/// not proved to pass. In two parts with one open the far wall is refused. Set back 1 over half the
/// length, the body is refused or is the shell of the block before it was cut, less the cut
/// grown by the wall: never closed on the net past its tangent lines.
#[test]
fn a_net_round_whose_walls_face_each_other_in_part_is_never_wrong() {
    let (quarter, _) = wedge(0.5 * PI, 12.0, 0.0);
    let cut = op(
        &quarter,
        &block([20.0, -1.0, -1.0], [5.0, 30.0, 16.0]),
        BooleanOp::Subtract,
    );
    let far = flat(&quarter, [21.0, 10.0, 0.0], [1.0, 0.0, 0.0]);
    let parted = split(&quarter, &far, [0.0, 0.0, 15.0], [0.0, 0.0, 1.0]);
    let part = flat(&parted, [21.0, 10.0, 0.0], [1.0, 0.0, 0.0]);
    assert_eq!(part.len(), 2);
    // Under y = 5 - sqrt(25 - x^2), from 0 to `w`.
    let under = |w: f64| 5.0 * w - 0.5 * w * (25.0 - w * w).sqrt() - 12.5 * asin(w / 5.0);
    let quarter_section = 21.0 * 17.0 - 25.0 + 6.25 * PI;
    let solid = 60.0 * quarter_section - 30.0 * (17.0 - (under(5.0) - under(4.0)));
    let mut table = Table::default();
    for (what, b, open) in [
        ("cut", &cut, rounds(&cut)),
        ("parted", &parted, vec![rounds(&parted)[0], part[0]]),
    ] {
        let long = stretched(b, [1.0, 1.0, 2.0], 0.0);
        let held = long.face(open[0]).unwrap().surface();
        assert!(matches!(held, Surface::Nurbs(_)), "{held:?}");
        for t in [1.0, 1.4, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0] {
            let made = shelled(&long, &open, t);
            if made.is_err() {
                continue;
            }
            let (d, w) = (5.0 - t, (4.0 - t).max(0.0));
            let passed = t > 5.0 * (1.0 - 0.5_f64.sqrt());
            let up = (25.0 - d * d).sqrt();
            let open_part = if passed {
                6.25 * PI - d * d
            } else {
                d * up - d * d + 12.5 * (0.5 * PI - 2.0 * asin(up / 5.0))
            };
            let tall = (21.0 - 2.0 * t) * (17.0 - 2.0 * t) + open_part;
            let back = (20.0 - 2.0 * t) * (17.0 - 2.0 * t);
            let back = back + if passed { t * w - under(w) } else { 0.0 };
            let want = solid - 30.0 * back - (30.0 - 2.0 * t) * tall;
            // the parted wall's shell has no closed form here: none is built
            let want = if what == "cut" { want } else { f64::NAN };
            table.case(&format!("{what}, wall {t}"), &made, want, None);
        }
    }
    table.done();
}

/// Outward too, the stretched block's walls stand as those of the block of that length.
#[test]
fn a_stretched_block_grown_open_at_its_round_is_as_the_long_one() {
    let long = rounded(&block([-30.0, -8.0, 0.0], [60.0, 16.0, 14.0]), 5.0, |p| {
        (p.y + 8.0).abs() < 1e-9 && (p.z - 14.0).abs() < 1e-9
    })
    .unwrap();
    let whole = rounded_block();
    let net = stretched(&whole, [2.0, 1.0, 1.0], 0.0);
    let mut table = Table::default();
    for t in [0.5, 2.0, 6.0] {
        let want = vol(&shelled(&long, &rounds(&long), -t).unwrap());
        table.case(
            &format!("wall {t}"),
            &shelled(&net, &rounds(&whole), -t),
            want,
            None,
        );
    }
    table.done();
}
