// Written for solidcorex. Apache-2.0.
//! A block one of whose walls is held as a net that turns back over itself past the wall, as a
//! wall is left where a round beside it was deleted: the net passes a point of the wall twice,
//! the second time facing the other way. Shells, offsets and thickenings of it read the wall
//! where its own edges lie, and are held to their closed-form volumes and to the check.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_4;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, OffsetError, Thicken, offset_faces, shell, thicken};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Surface};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

/// Holds a result to its volume and the check.
fn held(made: Result<Brep, OffsetError>, want: f64, what: &str) {
    let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let got = volume(
        &made,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - want).abs() <= 1e-7 * want, "{what}: {got} != {want}");
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid, "{what}");
}

/// A 26 x 19 x 8 block, its edge at (26, 19) rounded by 3 where `round`. Its wall `turned` (1
/// the one at x = 26, 2 the round) is a net whose pace along the outline goes as
/// `(u + FOLD)^2`: below `u = -FOLD` it turns back. It runs on `past` folds below the wall's
/// own start, along the outline or against it (`back`), and has that end at its low or `high` `u`.
#[derive(Clone, Copy, Debug)]
struct Turn {
    round: bool,
    turned: usize,
    past: f64,
    back: bool,
    high: bool,
}

const FOLD: f64 = 0.35;

/// How far the flat wall's net goes past the wall's ends at the least.
const OVER: f64 = 2.3;

/// Every way the net of wall `turned` runs, turning back over an end of it or over all of it.
fn turns(round: bool, turned: usize) -> impl Iterator<Item = Turn> {
    [2.3, 2.8, 4.86].into_iter().flat_map(move |past| {
        [(false, false), (true, false), (false, true), (true, true)].map(|(back, high)| Turn {
            round,
            turned,
            past,
            back,
            high,
        })
    })
}

impl Turn {
    /// The block and its faces: the walls in turn, the bottom, the top.
    fn made(self) -> (Brep, Vec<FaceId>) {
        let p = Point2::new;
        let line = |a, b| Segment::line(a, b);
        let mut outline = vec![line(p(0.0, 0.0), p(26.0, 0.0))];
        if self.round {
            outline.push(line(p(26.0, 0.0), p(26.0, 16.0)));
            let (c, a, b) = (p(23.0, 16.0), p(26.0, 16.0), p(23.0, 19.0));
            outline.push(Segment::arc(c, a, b, Sense::Forward));
            outline.push(line(p(23.0, 19.0), p(0.0, 19.0)));
        } else {
            outline.push(line(p(26.0, 0.0), p(26.0, 19.0)));
            outline.push(line(p(26.0, 19.0), p(0.0, 19.0)));
        }
        outline.push(line(p(0.0, 19.0), p(0.0, 0.0)));
        let region = Region::new(outline, vec![], doc().resolution()).unwrap();
        let m = scx_make::extrude(
            &region,
            &Frame::WORLD,
            scx_make::Span::new(mm(0.0), mm(8.0)),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let mut faces = m.faces.walls[0].clone();
        faces.extend([m.faces.start, m.faces.end]);
        let body = m.body;
        let wall = faces[self.turned];
        let mut d = body.edit();
        d.face_mut(wall).unwrap().surface = Surface::Nurbs(Arc::new(self.net(0.0)));
        let (doc, stop) = (doc(), Stop::new());
        d.write_pcurves_fitting(wall, &doc, Proofs::Prove, &mut Budget::unlimited(), &stop)
            .unwrap();
        d.face_mut(wall).unwrap().surface = Surface::Nurbs(Arc::new(self.net(-self.past * FOLD)));
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, faces)
    }

    /// The wall's net over `[a, 1]`: its outline, a quadratic, at the pace `q`, by blossoms.
    fn net(self, a: f64) -> NurbsSurface<3> {
        let half = 0.5_f64.sqrt();
        let (lo, hi) = (-OVER, 19.0 + OVER);
        let mut run = if self.turned == 2 {
            [
                [26.0, 16.0, 1.0],
                [26.0 * half, 19.0 * half, half],
                [23.0, 19.0, 1.0],
            ]
        } else {
            [
                [26.0, lo, 1.0],
                [26.0, 0.5 * (lo + hi), 1.0],
                [26.0, hi, 1.0],
            ]
        };
        let mut z = [0.0, 8.0];
        if self.back {
            run.reverse();
            z.reverse();
        }
        let q = |s: f64, t: f64| (s * t + FOLD * (s + t)) / (1.0 + 2.0 * FOLD);
        let at = |s: f64, t: f64| -> [f64; 3] {
            let c = [(1.0 - s) * (1.0 - t), (1.0 - s) * t + s * (1.0 - t), s * t];
            [0, 1, 2].map(|k| (0..3).map(|i| c[i] * run[i][k]).sum())
        };
        let mut rows: Vec<_> = (0..5)
            .map(|i| {
                let u = [0, 1, 2, 3].map(|k| if k < i { 1.0 } else { a });
                let three = [
                    at(q(u[0], u[1]), q(u[2], u[3])),
                    at(q(u[0], u[2]), q(u[1], u[3])),
                    at(q(u[0], u[3]), q(u[1], u[2])),
                ];
                [0, 1, 2].map(|k| three.iter().map(|x| x[k]).sum::<f64>() / 3.0)
            })
            .collect();
        let mut ends = [a, 1.0];
        if self.high {
            rows.reverse();
            z.reverse();
            ends = [0.0, 1.0 - a];
        }
        let points = rows
            .iter()
            .flat_map(|[x, y, w]| z.map(|z| [x / w, y / w, z]))
            .collect();
        let weights = rows.iter().flat_map(|r| [r[2]; 2]).collect();
        let clamped = |[a, b]: [f64; 2], p: usize| {
            KnotVector::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
        };
        NurbsSurface::new(
            clamped(ends, 4),
            clamped([0.0, 1.0], 1),
            Net::new(5, 2, points).unwrap(),
            (self.turned == 2).then(|| Net::new(5, 2, weights).unwrap()),
        )
        .unwrap()
    }
}

/// What is left of a rounded corner's square: `r^2 (1 - pi / 4)`.
fn corner(r: f64) -> f64 {
    r * r * (1.0 - FRAC_PI_4)
}

#[test]
fn a_block_with_a_wall_that_turns_back_is_shelled() {
    for turn in turns(false, 1) {
        let (body, faces) = turn.made();
        // the front, the back, the side across, the bottom and the top
        for (open, [x, y, z]) in [
            (0, [2.0, 1.0, 2.0]),
            (2, [2.0, 1.0, 2.0]),
            (3, [1.0, 2.0, 2.0]),
            (4, [2.0, 2.0, 1.0]),
            (5, [2.0, 2.0, 1.0]),
        ] {
            for t in [1.1, -0.9] {
                let other = (26.0 + x * t) * (19.0 + y * t) * (8.0 + z * t);
                let want = f64::abs(other - 26.0 * 19.0 * 8.0);
                let made = with_cx(|cx| shell(&body, &[faces[open]], mm(t), Join::Extend, cx));
                held(
                    made.map(|d| d.body),
                    want,
                    &format!("{turn:?}, {open} open, {t}"),
                );
            }
        }
    }
}

#[test]
fn a_wall_that_turns_back_is_offset() {
    for turn in turns(false, 1) {
        let (body, faces) = turn.made();
        for t in [0.7, -0.6] {
            let made = with_cx(|cx| offset_faces(&body, &[(faces[1], mm(t))], Join::Extend, cx));
            let want = (26.0 + t) * 19.0 * 8.0;
            held(made.map(|d| d.body), want, &format!("{turn:?}, {t}"));
        }
    }
}

/// The wall stays: its old edge and its new one are read on the same part of it.
#[test]
fn a_face_beside_a_wall_that_turns_back_is_offset() {
    for turn in turns(false, 1).filter(|t| t.past < 3.0) {
        let (body, faces) = turn.made();
        for (side, t) in [(0, 0.7), (0, -0.6), (2, 0.7), (2, -0.6)] {
            let made = with_cx(|cx| offset_faces(&body, &[(faces[side], mm(t))], Join::Extend, cx));
            let want = 26.0 * (19.0 + t) * 8.0;
            held(
                made.map(|d| d.body),
                want,
                &format!("{turn:?}, {side}, {t}"),
            );
        }
    }
}

#[test]
fn a_rounded_block_with_a_wall_or_the_round_turned_back_is_offset_whole() {
    for turn in turns(true, 1).chain(turns(true, 2)) {
        let (body, faces) = turn.made();
        for t in [0.7, -0.6] {
            let all: Vec<_> = faces.iter().map(|&f| (f, mm(t))).collect();
            let made = with_cx(|cx| offset_faces(&body, &all, Join::Extend, cx));
            let plan = (26.0 + 2.0 * t) * (19.0 + 2.0 * t) - corner(3.0 + t);
            let want = plan * (8.0 + 2.0 * t);
            held(made.map(|d| d.body), want, &format!("{turn:?}, {t}"));
        }
    }
}

/// The wall alone, and with the round: the corners of the sheet, and the crease or the smooth
/// edge between the two, are read on each face.
#[test]
fn a_sheet_that_turns_back_past_its_edges_is_thickened() {
    for turn in turns(false, 1).chain(turns(true, 2)) {
        let (body, faces) = turn.made();
        let kept = if turn.round { 2 } else { 1 };
        let away: Vec<_> = (0..faces.len())
            .filter(|i| !(1..=kept).contains(i))
            .collect();
        let away: Vec<_> = away.into_iter().map(|i| faces[i]).collect();
        let sheet = with_cx(|cx| scx_local::remove_faces(&body, &away, cx)).unwrap();
        let sheet = sheet.done.body;
        let t = 0.8;
        for (how, r) in [
            (Thicken::Out(mm(t)), 3.0 + t),
            (Thicken::In(mm(t)), 3.0 - t),
        ] {
            let ring = FRAC_PI_4 * (r * r - 9.0).abs();
            let plan = if turn.round {
                16.0 * t + ring
            } else {
                19.0 * t
            };
            let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx));
            held(
                made.map(|d| d.body),
                plan * 8.0,
                &format!("{turn:?}, {how:?}"),
            );
        }
    }
}

/// Such a sheet on every budget up to the least it is thickened on. The images of its rims are fitted: a fit that
/// runs out of budget is told, and not as an edge that cannot be done.
#[test]
fn a_sheet_that_turns_back_short_of_budget_says_so() {
    let turn = turns(false, 1).next().unwrap();
    let (body, faces) = turn.made();
    let away: Vec<_> = (faces.iter().enumerate())
        .filter(|(i, _)| *i != 1)
        .map(|(_, &f)| f)
        .collect();
    let sheet = with_cx(|cx| scx_local::remove_faces(&body, &away, cx)).unwrap();
    let (sheet, t) = (sheet.done.body, 0.8);
    let (doc, mut limit, mut wrong) = (doc(), 0, Vec::new());
    let made = loop {
        let mut short = PlainCx::with_budget(limit);
        match thicken(
            &sheet,
            Thicken::Out(mm(t)),
            Join::Extend,
            &mut short.cx(&doc),
        ) {
            Ok(done) => break done.body,
            Err(e) if e.kind() == ErrorKind::Exhausted => {}
            Err(e) => wrong.push((limit, e)),
        }
        limit += 1;
        assert!(limit < 4_000);
    };
    let (first, last) = (wrong.first(), wrong.last());
    assert!(
        wrong.is_empty(),
        "{} of {limit}, {first:?} to {last:?}",
        wrong.len()
    );
    assert!(limit > 50, "{limit}");
    held(Ok(made), 19.0 * t * 8.0, "short of budget");
}

/// A drum's wall in two halves, the frame of one turned about the axis by less than the resolution
/// is wide: its trims lie off its edges by that, as an imported file's may, and the check finds
/// nothing. The halves' normals are read where the edge is, so they are one along it.
#[test]
fn a_sheet_whose_trims_lie_a_little_off_its_edges_is_thickened() {
    let p = Point2::new;
    let (c, a, b) = (p(0.0, 0.0), p(10.0, 0.0), p(-10.0, 0.0));
    let outline = vec![
        Segment::arc(c, a, b, Sense::Forward),
        Segment::arc(c, b, a, Sense::Forward),
    ];
    let region = Region::new(outline, vec![], doc().resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(8.0));
    let m =
        scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc())).unwrap();
    let wall = m.faces.walls[0][1];
    let Surface::Cylinder(own) = m.body.face(wall).unwrap().surface().clone() else {
        panic!("a wall that is no cylinder");
    };
    let (z, x) = (own.frame().z().as_vec(), own.frame().x().as_vec());
    for turn in [2e-8, -9e-8] {
        let x = x + z.cross(x) * turn;
        let frame = Frame::new(own.frame().origin(), z, x).unwrap();
        let mut d = m.body.edit();
        d.face_mut(wall).unwrap().surface =
            Surface::from(Cylinder::new(frame, own.radius(), own.sense()).unwrap());
        let body = d.finish(&doc()).map_err(|u| u.cause).unwrap().0;
        let class = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid);
        let caps = [m.faces.start, m.faces.end];
        let sheet = with_cx(|cx| scx_local::remove_faces(&body, &caps, cx)).unwrap();
        let sheet = sheet.done.body;
        for (how, r) in [
            (Thicken::Out(mm(0.8)), 10.8_f64),
            (Thicken::In(mm(0.8)), 9.2),
        ] {
            let want = core::f64::consts::PI * (r * r - 100.0).abs() * 8.0;
            let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx));
            held(made.map(|d| d.body), want, &format!("{turn}, {how:?}"));
        }
    }
}

/// The nearest point of the net to an edge may face the other way; the edge's own place never
/// does.
#[test]
fn an_edge_and_a_corner_of_a_wall_that_turns_back_have_their_own_place_on_it() {
    let zone = doc().resolution().zone();
    let mut elsewhere = 0;
    for turn in turns(false, 1).chain(turns(true, 2)) {
        let (body, faces) = turn.made();
        let wall = body.face(faces[turn.turned]).unwrap();
        let net = wall.surface();
        let out = net
            .normal(wall.inner_uv().unwrap(), [Approach::Above; 2])
            .unwrap();
        let faces_out = |uv| {
            let n = net.normal(uv, [Approach::Above; 2]).unwrap();
            n.as_vec().dot(out.as_vec()) > 0.0
        };
        for u in wall.uses() {
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                panic!("{turn:?}: a collapsed edge");
            };
            let mut places = vec![(
                u.start().point(),
                wall.uv_at_corner(u.start().id()).unwrap(),
            )];
            for t in [interval.min(), interval.mid(), interval.max()] {
                let at = wall.uv_on_edge(u.edge().id(), t).unwrap();
                places.push((curve.point(t), at));
            }
            for (p, at) in places {
                assert!((net.point(at) - p).length() <= zone.mm(), "{turn:?}");
                assert!(faces_out(at), "{turn:?}");
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let known = net.known_foot(p, (at, zone), &mut budget, &stop).unwrap();
                assert!(faces_out(known.unwrap()), "{turn:?}");
                let nearest = net.invert(p, None, None, &mut budget, &stop).unwrap();
                elsewhere += usize::from(!faces_out(nearest.foot().at));
            }
        }
    }
    assert!(elsewhere > 0);
}
