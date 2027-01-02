// Written for solidcorex. Apache-2.0.
//! Two parallel rods sunk a hair into each other (PF6253): each end of their lens is cut once,
//! and a pair of walls parted into many faces is decided within its budget. A chamfer's edge that
//! crosses the other wall on its seam meets that seam (PF7021).

use core::f64::consts::PI;

use scx_brep::FaceId;
use scx_curve::{Circle, Curve, Line};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{cone, cylinder};
use scx_testkit::relations::{seams_from_afar, walls_from_afar};

use super::*;
use crate::contact::{Contact, interferences};
use crate::faceface::face_face;
use crate::given::Given;
use crate::own_crossing::{OwnCrossings, at_line};
use crate::pairs::face_pairs;
use crate::{Tool, split_faces};

const R: f64 = 5.0;
const DEPTH: f64 = 1e-5;

/// A rod of radius [`R`] standing at `(x, 0)` over `z`, its seam at `turn`, with its wall and its
/// caps, bottom then top.
struct Rod {
    body: Brep,
    wall: FaceId,
    caps: [(f64, FaceId); 2],
}

fn rod(x: f64, z: [f64; 2], turn: f64, doc: Document) -> Rod {
    let frame = Frame::new(
        pt([x, 0.0, z[0]]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap();
    let r = Length::from_mm(R);
    let made = cylinder(&frame, r, Length::from_mm(z[1] - z[0]), &doc).unwrap();
    Rod {
        wall: made.faces.wall,
        caps: [(z[0], made.faces.bottom), (z[1], made.faces.top)],
        body: made.body,
    }
}

/// Where a cap of one rod stands between the ends of the other, the lens ends there on one arc of
/// the other's wall: stage 4 gives that arc once (in two pieces where a seam runs through the cap),
/// and no stretch of the cap's rim on the wall beside it, which would be a second curve for it.
#[test]
fn each_end_of_the_lens_is_cut_once() {
    let doc = Document::default();
    let d = 2.0 * R - DEPTH;
    let arc = 2.0 * R * fmath::asin((R * R - d * d / 4.0).sqrt() / R);
    for (za, zb, turns, pieces) in [
        ([-30.0, 30.0], [-10.0, 10.0], [1.0, 1.0], 1),
        ([-30.0, 30.0], [-10.0, 10.0], [0.0, 1.0], 2),
        (
            [-30.0, 30.0],
            [-50.0, 30.0],
            [1.0, 2.828_427_360_332_161e-4],
            2,
        ),
        ([-30.0, 30.0], [0.0, 60.0], [0.0, 0.0], 2),
    ] {
        let a = rod(0.0, za, turns[0], doc);
        let b = rod(d, zb, PI + turns[1], doc);
        for (x, y) in [(&a, &b), (&b, &a)] {
            let ops = Operands {
                a: &x.body,
                b: &y.body,
            };
            let mut found = run(&x.body, &y.body).unwrap();
            let ff = face_face(ops, &mut found, &mut Budget::unlimited(), &Stop::new()).unwrap();
            for (side, own, other) in [(Side::A, x, y), (Side::B, y, x)] {
                let [lo, hi] = other.caps.map(|c| c.0);
                for (z, cap) in own.caps {
                    if z <= lo || z >= hi {
                        continue;
                    }
                    let at = format!("z {z} of {side:?}, turns {turns:?}");
                    let along = ff.lying.iter().filter(|l| {
                        l.side == side
                            && l.face == other.wall
                            && own
                                .body
                                .edge(l.edge)
                                .is_some_and(|e| e.fins().any(|fin| fin.face == cap))
                    });
                    assert_eq!(along.count(), 0, "{at}: the rim on the wall");
                    let faces = match side {
                        Side::A => [cap, other.wall],
                        Side::B => [other.wall, cap],
                    };
                    let cut: Vec<f64> = ff
                        .sections
                        .iter()
                        .filter(|s| s.faces == faces)
                        .map(|s| {
                            let [p, q] = [s.t.min(), s.t.max()].map(|t| s.curve.point(t));
                            p.distance(q)
                        })
                        .collect();
                    assert_eq!(cut.len(), pieces, "{at}: {cut:?}");
                    // the chords are the arc to a part in 1e6
                    assert!(
                        (cut.iter().sum::<f64>() - arc).abs() < 1e-6 * arc,
                        "{at}: {cut:?} for {arc}"
                    );
                }
            }
        }
    }
}

/// The rod's wall parted into `2 n` strips by planes through its axis, none through its seam or
/// a line of the lens.
fn parted(r: &Rod, x: f64, n: u32, doc: Document) -> Brep {
    let planes: Vec<Surface> = (0..n)
        .map(|k| {
            let turn = 0.05 + PI * f64::from(k) / f64::from(n);
            let frame = Frame::new(
                pt([x, 0.0, 0.0]),
                Vec3::new(-fmath::sin(turn), fmath::cos(turn), 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap();
            Surface::Plane(Plane::new(frame))
        })
        .collect();
    let tools: Vec<Tool<'_>> = planes.iter().map(Tool::Surface).collect();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    split_faces(&r.body, &[r.wall], &tools, &mut cx)
        .unwrap()
        .body
}

/// The walls of a pair parted into many faces are asked once: a unit a pair of faces for the
/// closed form, three a pair within reach for its necks, and a few scans. Every pair of their faces then
/// answers with the two lines, one unit less is refused, and a stop is heard.
#[test]
fn walls_in_many_faces_are_decided_once_within_the_budget() {
    let doc = Document::default();
    let d = 2.0 * R - DEPTH;
    let (a, b) = (
        rod(0.0, [-30.0, 30.0], 0.0, doc),
        rod(d, [-30.0, 30.0], PI + 1.0, doc),
    );
    let (a, b) = (parted(&a, 0.0, 12, doc), parted(&b, d, 12, doc));
    let ops = Operands { a: &a, b: &b };
    let walls = |r: &Brep| -> Vec<FaceId> {
        r.faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect()
    };
    let (wa, wb) = (walls(&a), walls(&b));
    assert!(wa.len() >= 24 && wb.len() >= 24);
    let pairs = face_pairs(ops, &Stop::new()).unwrap();
    let mut budget = Budget::unlimited();
    let got = OwnCrossings::of(ops, &pairs, true, &mut budget, &Stop::new()).unwrap();
    for &f in &wa {
        for &g in &wb {
            assert!(got.lines(Side::A, f, g).is_some());
            assert_eq!(got.lines(Side::A, f, g), got.lines(Side::B, g, f));
        }
    }
    assert!(!got.is_empty());
    let scan = a.faces().count() + b.faces().count();
    let used = budget.used();
    // Three units a pair of wall faces before its box, and before each of the two closed forms that say how
    // near a node its branches pass, whether or not the walls were asked already.
    let each = pairs
        .iter()
        .filter(|(f, g)| wa.contains(f) && wb.contains(g))
        .count();
    assert_eq!(used, (1 + 2 * scan + wa.len() * wb.len() + 3 * each) as u64);
    for limit in [0, 1, used / 2, used - 1] {
        assert_eq!(
            OwnCrossings::of(ops, &pairs, true, &mut Budget::new(limit), &Stop::new()).unwrap_err(),
            BooleanError::Exhausted { limit }
        );
    }
    OwnCrossings::of(ops, &pairs, true, &mut Budget::new(used), &Stop::new()).unwrap();
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        OwnCrossings::of(ops, &pairs, true, &mut Budget::unlimited(), &stop).unwrap_err(),
        BooleanError::Cancelled
    );
}

/// A rim that starts or ends on a line of the other wall has the line at that end, whichever side of the
/// end its angle rounds to: from 12, 26 and 27 degrees the start's angle read back is a bit before it. An end
/// half the reach from the line has it too, and one twice the reach past it has not.
#[test]
fn a_rim_from_a_line_has_it_at_every_angle() {
    let radius = 2.0;
    let circle = Circle::new(
        Frame::WORLD,
        Length::from_mm(radius),
        scx_num::frame::Sense::Forward,
    );
    let circle = circle.unwrap();
    let rim = Curve::Circle(circle);
    let reach = 1e-5;
    for deg in 1..=360 {
        let a = f64::from(deg).to_radians();
        let line = Line::new(rim.point(a), Vec3::Z).unwrap();
        for off in [0.0, 0.5 * reach / radius, -0.5 * reach / radius] {
            for (lo, hi) in [(a + off, a + 0.2), (a - 0.2, a + off)] {
                let t = at_line(&rim, Extent1d::new(lo, hi).unwrap(), &line, reach).unwrap();
                assert!(
                    lo <= t && t <= hi && (t - a).abs() < 0.51 * reach / radius,
                    "{deg} degrees, {lo} to {hi}: {t}"
                );
            }
        }
        let past = 2.0 * reach / radius;
        for (lo, hi) in [(a + past, a + 0.2), (a - 0.2, a - past)] {
            let over = Extent1d::new(lo, hi).unwrap();
            assert_eq!(at_line(&rim, over, &line, reach), None, "{deg} degrees");
        }
    }
}

/// The one straight edge of `body` between two faces, or two sides of one, that `on` says yes to.
fn ruling(body: &Brep, on: fn(&Surface) -> bool) -> scx_brep::EdgeId {
    let mut found = body.edges().filter(|e| {
        matches!(
            e.shape(),
            scx_brep::EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) && e
            .fins()
            .all(|fin| body.face(fin.face).is_some_and(|f| on(f.surface())))
    });
    let e = found.next().unwrap().id();
    assert!(found.next().is_none());
    e
}

/// A rod with a 45 degree chamfer on its end, and a longer one sunk 1.2e-5 into it, their seams in the
/// plane of the two axes: the chamfer's seam crosses the other wall on that wall's seam, 1.2e-5 over
/// the rim. Both readings of the two edges, each against the face the other bounds, hold the meeting of
/// the two, in either order of the operands: the chamfer's edge passes the far end of the wall, 20 off,
/// and nothing else of it. Where the wall ends at that very place, the chamfer's edge meets the end of
/// the seam, and one point holds all of it. The corner on the rim stays a place of its own.
#[test]
fn a_chamfer_s_seam_meets_the_other_wall_s_seam() {
    let doc = Document::default();
    let depth = 1.2e-5;
    let at = pt([R - depth, 0.0, 30.0 + depth]);
    let frame = Frame::new(
        pt([0.0, 0.0, 30.0]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let radii = [R, 4.0].map(Length::from_mm);
    let top = cone(&frame, radii, Length::from_mm(1.0), &doc).unwrap();
    let plain = rod(0.0, [-30.0, 30.0], 0.0, doc);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let chamfered = boolean(&plain.body, &top.body, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let leaves = ruling(&chamfered, |s| matches!(s, Surface::Cone(_)));
    for (end, at_end) in [(50.0, false), (30.0 + depth, true)] {
        let other = rod(2.0 * R - depth, [-30.0, end], PI, doc);
        let seam = ruling(&other.body, |s| matches!(s, Surface::Cylinder(_)));
        let corner = other
            .body
            .edge(seam)
            .unwrap()
            .ends()
            .into_iter()
            .find(|&v| other.body.vertex(v).unwrap().point().z > 0.0)
            .unwrap();
        for swapped in [false, true] {
            let (a, b) = if swapped {
                (&other.body, &chamfered)
            } else {
                (&chamfered, &other.body)
            };
            let ops = Operands { a, b };
            let pairs = face_pairs(ops, &stop).unwrap();
            let found = interferences(
                ops,
                &pairs,
                &Given::NONE,
                &mut crate::contact::Sampling::new(Proofs::Prove),
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
            let (mine, theirs) = if swapped { (1, 0) } else { (0, 1) };
            let on = |c: &Contact, i: usize, e| {
                let member: Option<&crate::contact::Member> = c.members.get(i);
                matches!(member, Some(m) if matches!(m.on, On::Edge { edge, .. } if edge == e))
            };
            let tag = format!("wall to {end}, swapped {swapped}");
            let both: Vec<_> = found
                .contacts
                .iter()
                .filter(|c| on(c, mine, leaves) && on(c, theirs, seam))
                .collect();
            let near = |p: Point3| p.distance(at) < 1e-12;
            assert!(
                both.iter()
                    .all(|c| c.members.iter().all(|m| near(m.point)) && !c.tangent),
                "{tag}: {both:?}"
            );
            let ended = found.contacts.iter().any(|c| {
                on(c, mine, leaves)
                    && c.members
                        .get(theirs)
                        .is_some_and(|m| m.on == On::Vertex(corner))
            });
            assert_eq!(
                (both.len(), ended),
                (if at_end { 0 } else { 2 }, at_end),
                "{tag}"
            );
            // merged, one point holds them, and not the corner the chamfer's edge starts at
            let met = run(a, b).unwrap();
            let holds: Vec<_> = met
                .points
                .iter()
                .filter(|p| p.at.distance(at) < 1e-5)
                .collect();
            let [p] = holds.as_slice() else {
                panic!("{tag}: {holds:?}");
            };
            assert!(near(p.at), "{tag}: {p:?}");
            let has = |i: usize, x: On| {
                p.on.get(i)
                    .is_some_and(|on| on.iter().any(|o| o.key() == x.key()))
            };
            assert!(
                has(
                    mine,
                    On::Edge {
                        edge: leaves,
                        t: 0.0
                    }
                ),
                "{tag}: {p:?}"
            );
            let theirs_on = if at_end {
                On::Vertex(corner)
            } else {
                On::Edge { edge: seam, t: 0.0 }
            };
            assert!(has(theirs, theirs_on), "{tag}: {p:?}");
            assert!(
                p.on.get(mine)
                    .is_some_and(|on| on.iter().all(|o| !matches!(o, On::Vertex(_)))),
                "{tag}: {p:?}"
            );
        }
    }
}

/// A rod of radius `r` standing at `(x, 0)` over `z`, its seam at `turn`, less what is over the plane
/// through `at` that climbs `slope` a unit against x; and its wall.
fn slanted(
    r: f64,
    z: [f64; 2],
    turn: f64,
    (at, slope): (Point3, f64),
    doc: Document,
) -> (Brep, FaceId) {
    let seam = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    let frame = Frame::new(pt([0.0, 0.0, z[0]]), Vec3::Z, seam).unwrap();
    let whole = cylinder(
        &frame,
        Length::from_mm(r),
        Length::from_mm(z[1] - z[0]),
        &doc,
    )
    .unwrap();
    let l = fmath::hypot(slope, 1.0);
    let up = Vec3::new(slope / l, 0.0, 1.0 / l);
    let along = Vec3::new(1.0 / l, 0.0, -slope / l);
    let half = 300.0;
    let corner = at - along * half - up.cross(along) * half;
    let over = block(
        &Frame::new(corner, up, along).unwrap(),
        [Length::from_mm(2.0 * half); 3],
        &doc,
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&whole.body, &over, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let wall = wall_of(&body);
    (body, wall)
}

fn wall_of(body: &Brep) -> FaceId {
    let on = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    body.faces().find(on).unwrap().id()
}

fn decided(a: &Brep, b: &Brep) -> OwnCrossings {
    let ops = Operands { a, b };
    let pairs = face_pairs(ops, &Stop::new()).unwrap();
    OwnCrossings::of(ops, &pairs, true, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// Radii 10 and 9, their axes 1.00003 apart: the crescent between the walls is 3e-5 thick, but its two lines stand at
/// x 9.99973, 2.7e-4 behind the larger wall and 3e-4 behind the smaller. The larger rod's 45 degree cap is 1.7e-4
/// over the other's level top at the lines and 1e-4 under it at x 10. Which of the two ends the crescent changes
/// inside it, so the walls are not decided; with the level top clear of the cap all over the crescent, either way,
/// they are (PF7777, review 1304N).
#[test]
fn a_crescent_whose_two_ends_cross_is_not_decided() {
    let doc = Document::default();
    // a seam at 0.007 stands 2.8e-6 off the other wall
    let (a, wa) = slanted(
        10.0,
        [-5.0, 30.0],
        0.007,
        (pt([0.0, 0.0, 12.9999]), 1.0),
        doc,
    );
    for (top, is) in [(3.0, false), (2.99, true), (3.01, true)] {
        let frame = Frame::new(pt([1.000_03, 0.0, 0.0]), Vec3::Z, Vec3::X).unwrap();
        let b = cylinder(&frame, Length::from_mm(9.0), Length::from_mm(top), &doc).unwrap();
        let (b, wb) = (b.body, b.faces.wall);
        assert_eq!(
            decided(&a, &b).lines(Side::A, wa, wb).is_some(),
            is,
            "{top}"
        );
        assert_eq!(
            decided(&b, &a).lines(Side::A, wb, wa).is_some(),
            is,
            "{top}, turned"
        );
    }
}

/// A line ends at the other wall's rim within the resolution square to the plane that ends the wall there: 5e-5
/// past an 85 degree cap is 4.4e-6 from it, 5e-5 past the level foot of the same wall is past it.
#[test]
fn a_line_is_read_against_each_end_by_that_end_s_own_slant() {
    let doc = Document::default();
    let slope = fmath::tan(85.0_f64.to_radians());
    let (a, wa) = slanted(R, [0.0, 200.0], 1.0, (pt([R, 0.0, 20.0]), slope), doc);
    let b = rod(2.0 * R - DEPTH, [-10.0, 40.0], 1.0, doc);
    let got = decided(&a, &b.body);
    let i = got.parting(Side::A, [wa; 2]).next().unwrap();
    for (z, is) in [
        ([-5e-6, 10.0], true),
        ([-5e-5, 10.0], false),
        ([1.0, 20.0 + 5e-5], true),
        ([1.0, 20.0 + 2e-4], false),
    ] {
        assert_eq!(got.beside(i, z.map(|z| pt([R, 0.0, z]))), is, "{z:?}");
    }
}

/// Two rods of radius 2 square to each other, the upright one's seam 2.5e-6 inside the other's wall
/// where it is deepest: it crosses the wall at `sqrt(d (4 - d))` either side of there, wherever along
/// their axes the walls' frames stand. The same seam 2.5e-6 outside at its nearest crosses nowhere, and
/// is told so. Frames so far off that the rounding hides which it is get no answer.
#[test]
fn a_seam_between_two_branches_is_read_wherever_the_frames_stand() {
    let doc = Document::default();
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let made = |o: [f64; 3], z: Vec3, x: Vec3, h: f64| {
        let f = Frame::new(pt(o), z, x).unwrap();
        cylinder(&f, Length::from_mm(2.0), Length::from_mm(h), &doc).unwrap()
    };
    let d = 2.5e-6_f64;
    let deep = (d * (4.0 - d)).sqrt();
    for (off, want) in [(d, vec![-deep, deep]), (-d, vec![])] {
        let up = made([0.0, 0.0, -5.0], z, Vec3::new(0.0, 1.0, 0.0), 10.0);
        let level = made([-10.0, off, 0.0], x, z, 20.0);
        let on = |s: &Surface| matches!(s, Surface::Cylinder(_));
        for by in [0.0, -131_072.0, -262_144.0, -524_288.0, 1e9] {
            for afar in [[by, 0.0], [0.0, by], [by, by]] {
                let a = walls_from_afar(&up.body, afar[0]).unwrap();
                let b = walls_from_afar(&level.body, afar[1]).unwrap();
                let seam = ruling(&a, on);
                for swapped in [false, true] {
                    let (ops, side) = if swapped {
                        (Operands { a: &b, b: &a }, Side::B)
                    } else {
                        (Operands { a: &a, b: &b }, Side::A)
                    };
                    let pairs = face_pairs(ops, &Stop::new()).unwrap();
                    let mut budget = Budget::unlimited();
                    let got =
                        OwnCrossings::of(ops, &pairs, true, &mut budget, &Stop::new()).unwrap();
                    let at = format!("{off:e} {afar:?} {swapped}");
                    let ts = got.pierced(side, seam, level.faces.wall);
                    if by > 1e8 {
                        assert_eq!(ts, None, "{at}");
                        continue;
                    }
                    let scx_brep::EdgeShape::Curve { curve, .. } = a.edge(seam).unwrap().shape()
                    else {
                        panic!("{at}");
                    };
                    let ts = ts.unwrap_or_else(|| panic!("{at}: not read"));
                    let mut z: Vec<f64> = ts.iter().map(|&t| curve.point(t).z).collect();
                    z.sort_by(f64::total_cmp);
                    assert_eq!(z.len(), want.len(), "{at}: {z:?}");
                    // a rounding of the frames of 4e-9 moves a crossing by 1.3e-6 at the most
                    for (z, want) in z.iter().zip(&want) {
                        assert!((z - want).abs() < 2e-6, "{at}: {z} for {want}");
                    }
                }
            }
        }
    }
}

/// The same two rods with their frames at home and the upright one's seam written from further and
/// further down its own line. A place on it is told by a parameter as large as that: read where the
/// parameters are fine enough, and not at all where they are not, whether the seam dips into the other
/// wall or passes outside it.
#[test]
fn a_seam_told_by_coarse_parameters_is_not_read() {
    let doc = Document::default();
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let made = |o: [f64; 3], z: Vec3, x: Vec3, h: f64| {
        let f = Frame::new(pt(o), z, x).unwrap();
        cylinder(&f, Length::from_mm(2.0), Length::from_mm(h), &doc).unwrap()
    };
    let d = 2.5e-6_f64;
    let deep = (d * (4.0 - d)).sqrt();
    let (fine, coarse) = (
        [5.0, 1_048_576.0],
        [1.0, 8.0].map(|x| x * 274_877_906_944.0),
    );
    for (off, want) in [(d, vec![-deep, deep]), (-d, vec![])] {
        let up = made([0.0, 0.0, -5.0], z, Vec3::new(0.0, 1.0, 0.0), 10.0);
        let level = made([-10.0, off, 0.0], x, z, 20.0);
        for h in fine.into_iter().chain(coarse) {
            let a = seams_from_afar(&up.body, h - 5.0).unwrap();
            let seam = ruling(&a, |s| matches!(s, Surface::Cylinder(_)));
            let scx_brep::EdgeShape::Curve { curve, interval } = a.edge(seam).unwrap().shape()
            else {
                panic!("{h}");
            };
            assert_eq!([interval.min(), interval.max()], [h - 5.0, h + 5.0]);
            for swapped in [false, true] {
                let (ops, side) = if swapped {
                    (
                        Operands {
                            a: &level.body,
                            b: &a,
                        },
                        Side::B,
                    )
                } else {
                    (
                        Operands {
                            a: &a,
                            b: &level.body,
                        },
                        Side::A,
                    )
                };
                let pairs = face_pairs(ops, &Stop::new()).unwrap();
                let mut budget = Budget::unlimited();
                let got = OwnCrossings::of(ops, &pairs, true, &mut budget, &Stop::new()).unwrap();
                let at = format!("{off:e} {h} {swapped}");
                let ts = got.pierced(side, seam, level.faces.wall);
                if coarse.contains(&h) {
                    assert_eq!(ts, None, "{at}");
                    continue;
                }
                let ts = ts.unwrap_or_else(|| panic!("{at}: not read"));
                let mut z: Vec<f64> = ts.iter().map(|&t| curve.point(t).z).collect();
                z.sort_by(f64::total_cmp);
                assert_eq!(z.len(), want.len(), "{at}: {z:?}");
                for (z, want) in z.iter().zip(&want) {
                    assert!((z - want).abs() < 1e-6, "{at}: {z} for {want}");
                }
            }
        }
    }
}

/// Two rods of radius 2 through one point, their axes 0.008 apart in direction, the upright one's seam
/// 0.008 to the side of their common normal: it dips 1.6e-5 into the other's wall, past the reach, and
/// crosses it at heights of -3.2e-5 and 2. That is for the ordinary reading, and stays so when the seam
/// is written from so far that its own rounding is as large as the dip. At 0.0069 the dip is 1.2e-5, and
/// a rounding of 4e-6, under half the reach, would do.
#[test]
fn a_seam_dipping_past_the_reach_is_not_let_in_by_coarse_parameters() {
    let doc = Document::default();
    let mut read = Vec::new();
    let far: [(f64, f64); 5] = [
        (0.008, 16.0),
        (0.008, 274_877_906_944.0),
        (0.008, 2_199_023_255_552.0),
        (0.0069, 16.0),
        (0.0069, 2_147_483_648.0),
    ];
    for (s, h) in far {
        let c = (1.0 - s * s).sqrt();
        let made = |o: [f64; 3], z: Vec3, x: Vec3, h: f64| {
            let f = Frame::new(pt(o), z, x).unwrap();
            cylinder(&f, Length::from_mm(2.0), Length::from_mm(h), &doc).unwrap()
        };
        let to_seam = Vec3::new(s, (4.0 - s * s).sqrt(), 0.0);
        let up = made(
            [0.0, 0.0, -16.0],
            Vec3::new(0.0, 0.0, 1.0),
            to_seam / 2.0,
            32.0,
        );
        let leaning = made(
            [-20.0 * s, 0.0, -20.0 * c],
            Vec3::new(s, 0.0, c),
            Vec3::new(1.0, 0.0, 0.0),
            40.0,
        );
        let seam = ruling(&up.body, |s| matches!(s, Surface::Cylinder(_)));
        let a = seams_from_afar(&up.body, h - 16.0).unwrap();
        for (ops, side) in [
            (
                Operands {
                    a: &a,
                    b: &leaning.body,
                },
                Side::A,
            ),
            (
                Operands {
                    a: &leaning.body,
                    b: &a,
                },
                Side::B,
            ),
        ] {
            let pairs = face_pairs(ops, &Stop::new()).unwrap();
            let mut budget = Budget::unlimited();
            let got = OwnCrossings::of(ops, &pairs, true, &mut budget, &Stop::new()).unwrap();
            if let Some(ts) = got.pierced(side, seam, leaning.faces.wall) {
                read.push((s, h, side, ts.to_vec()));
            }
        }
    }
    assert!(read.is_empty(), "{read:?}");
}

/// Where the wall of `tilted` meets the seam of `up`, told from the seam's start, with the seam's line
/// written from 0, 5 and 16 before it; `up` is the second operand where `second`.
fn read_from_afar(up: &Brep, tilted: &Rod, second: bool) -> Vec<Option<Vec<f64>>> {
    [0.0, 5.0, 16.0]
        .into_iter()
        .map(|by| {
            let up = seams_from_afar(up, by).unwrap();
            let seam = ruling(&up, |s| matches!(s, Surface::Cylinder(_)));
            let (a, b, side) = if second {
                (&tilted.body, &up, Side::B)
            } else {
                (&up, &tilted.body, Side::A)
            };
            let ops = Operands { a, b };
            let pairs = face_pairs(ops, &Stop::new()).unwrap();
            let mut budget = Budget::unlimited();
            let got = OwnCrossings::of(ops, &pairs, true, &mut budget, &Stop::new()).unwrap();
            let ts = got.pierced(side, seam, tilted.wall)?;
            Some(ts.iter().map(|t| t - by).collect())
        })
        .collect()
}

/// A rod of radius 2 from `o` along `z`, its seam towards `x`.
fn thin_rod(o: [f64; 3], z: Vec3, x: Vec3, h: f64) -> Rod {
    let frame = Frame::new(pt(o), z, x).unwrap();
    let two = Length::from_mm(2.0);
    let made = cylinder(&frame, two, Length::from_mm(h), &Document::default()).unwrap();
    Rod {
        wall: made.faces.wall,
        caps: [(0.0, made.faces.bottom), (h, made.faces.top)],
        body: made.body,
    }
}

/// Two rods of radius 2 through one point, their axes 0.008 apart in direction, the upright one's seam
/// `x` to the side of their common normal: it crosses the other's wall at heights of `x (c - 1) / s` and
/// `x (c + 1) / s`, and the section stays by it all the way between. The upright one starts half way
/// between the two, so the nearer crossing is the end, and rounding alone says which that is: no
/// answer, however the seam is written. 1e-6 lower the upper crossing is a place of its own, and 1e-6
/// higher it is the end and the other is outside. With the leaning rod first the shared heights are its own,
/// and start `x s / c` further down the seam.
#[test]
fn the_nearer_of_two_crossings_as_far_from_an_end_is_not_told_by_rounding() {
    let (s, x) = (0.008_f64, 1.02e-5_f64);
    let c = (1.0 - s * s).sqrt();
    let leaning = thin_rod(
        [-20.0 * s, 0.0, -20.0 * c],
        Vec3::new(s, 0.0, c),
        Vec3::new(1.0, 0.0, 0.0),
        40.0,
    );
    let to_seam = Vec3::new(x, (4.0 - x * x).sqrt(), 0.0) / 2.0;
    for (second, shift) in [(false, 0.0), (true, x * s / c)] {
        for (off, inside) in [
            (1e-15, false),
            (-1e-15, false),
            (-1e-6, true),
            (1e-6, false),
        ] {
            let start = [0.0, 0.0, x * c / s + shift + off];
            let up = thin_rod(start, Vec3::new(0.0, 0.0, 1.0), to_seam, 16.0);
            for (i, got) in read_from_afar(&up.body, &leaning, second)
                .iter()
                .enumerate()
            {
                let at = format!("{second} {off:e} {i}: {got:?}");
                if !inside {
                    assert!(got.is_none(), "{at}");
                    continue;
                }
                let Some([t]) = got.as_deref() else {
                    panic!("{at}");
                };
                assert!((t - (x / s - shift - off)).abs() < 1e-9, "{at}");
            }
        }
    }
}

/// Two rods of radius 2 square to each other, the upright one's seam 2.5e-6 inside the other's wall where
/// it is deepest, and starting there but for a rounding: whether the deepest place is on the seam is
/// not told, and the pair gets no answer however the seam is written. Started 1e-6 lower it is read, and
/// crosses the wall `sqrt(d (4 - d))` above the deepest place.
#[test]
fn a_seam_starting_where_it_is_deepest_is_not_read_by_rounding() {
    let d = 2.5e-6_f64;
    let up = Vec3::new(0.0, 0.0, 1.0);
    let level = thin_rod([-10.0, d, 0.0], Vec3::new(1.0, 0.0, 0.0), up, 20.0);
    for second in [false, true] {
        for off in [-1e-15, 1e-15, -1e-6] {
            let rod = thin_rod([0.0, 0.0, off], up, Vec3::new(0.0, 1.0, 0.0), 16.0);
            for (i, got) in read_from_afar(&rod.body, &level, second).iter().enumerate() {
                let at = format!("{second} {off:e} {i}: {got:?}");
                if off > -1e-9 {
                    assert!(got.is_none(), "{at}");
                    continue;
                }
                let Some([t]) = got.as_deref() else {
                    panic!("{at}");
                };
                assert!((t - ((d * (4.0 - d)).sqrt() - off)).abs() < 1e-9, "{at}");
            }
        }
    }
}
