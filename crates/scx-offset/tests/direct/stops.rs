// Written for solidcorex. Apache-2.0.
//! Which three-sided faces are read as the end of a named chamfer, and which are the user's own.
use super::*;
use scx_brep::op::{NoTrace, Proofs, Settings};
use scx_offset::OffsetError;

type Pick<'a> = &'a dyn Fn(Point3) -> bool;

fn cut(a: &Brep, b: &Brep, op: scx_boolean::BooleanOp, cx: &mut Cx<'_>) -> Brep {
    scx_boolean::boolean(a, b, op, cx).unwrap().body
}

fn boxed(on: &Frame, size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    scx_make::block(on, size.map(mm), cx).unwrap().body
}

/// One blend on every edge with both ends on one of `picks`.
fn blended(b: &Brep, picks: &[Pick<'_>], size: Size, cx: &mut Cx<'_>) -> Result<Brep, String> {
    let edges = picks
        .iter()
        .map(|on| {
            b.edges()
                .find(|e| on(e.start().point()) && on(e.end().point()))
                .unwrap()
                .id()
        })
        .collect();
    let section = if matches!(size, Size::Radius(_)) {
        Section::Circle
    } else {
        Section::Chord
    };
    scx_blend::blend(
        b,
        &[BlendAsk {
            edges,
            section,
            size,
        }],
        cx,
    )
    .map(|m| m.done.body)
    .map_err(|e| format!("{e:?}"))
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-7
}

fn equal(d: f64) -> Size {
    Size::Chamfer(scx_blend::Chamfer::Equal(mm(d)))
}

/// Which of the wall's other edges are rounded.
#[derive(Clone, Copy, Default)]
struct Rounds {
    bottom: bool,
    top: bool,
    /// The upright where the wall leaves the block at x = 10.
    far: bool,
}

/// The block [-10, 10]^3 less x > 2 + dx + z tan, y > 1 + dy: one upright crease.
fn corner(
    lean: f64,
    dx: f64,
    dy: f64,
    r: Rounds,
    bevel: Option<Size>,
    cx: &mut Cx<'_>,
) -> Result<Brep, String> {
    let c = (1. - lean * lean).sqrt();
    let (x, z) = (Vec3::new(c, 0., lean), Vec3::new(-lean, 0., c));
    let block = boxed(&frame(-10., -10., -10.), [20.; 3], cx);
    let at = Point3::new(2. + dx, 1. + dy, 0.) - z * 14.;
    let tool = boxed(&Frame::new(at, z, x).unwrap(), [14., 14., 28.], cx);
    let mut b = cut(&block, &tool, scx_boolean::BooleanOp::Subtract, cx);
    let wall = |p: Point3| near(p.y, 1. + dy);
    for (on, height) in [(r.bottom, -10.), (r.top, 10.)] {
        if on {
            b = blended(
                &b,
                &[&|p| wall(p) && near(p.z, height)],
                Size::Radius(mm(0.35)),
                cx,
            )?;
        }
    }
    if r.far {
        b = blended(
            &b,
            &[&|p| wall(p) && near(p.x, 10.)],
            Size::Radius(mm(0.35)),
            cx,
        )?;
    }
    if let Some(size) = bevel {
        let crease = |p: Point3| wall(p) && near((p.x - 2. - dx) * c + p.z * lean, 0.);
        b = blended(&b, &[&crease], size, cx)?;
    }
    Ok(b)
}

/// The block less a slot |x| < 3 + dx, y > 1 + dy: two upright creases on one round.
fn slot(dx: f64, dy: f64, round: bool, cx: &mut Cx<'_>) -> Result<Brep, String> {
    let block = boxed(&frame(-10., -10., -10.), [20.; 3], cx);
    let tool = boxed(&frame(-3. - dx, 1. + dy, -14.), [6. + dx, 14., 28.], cx);
    let mut b = cut(&block, &tool, scx_boolean::BooleanOp::Subtract, cx);
    let wall = |p: Point3| near(p.y, 1. + dy);
    if round {
        b = blended(
            &b,
            &[&|p| wall(p) && near(p.z, -10.)],
            Size::Radius(mm(0.35)),
            cx,
        )?;
    }
    blended(
        &b,
        &[&|p| wall(p) && near(p.x, -3. - dx), &|p| {
            wall(p) && near(p.x, 3.)
        }],
        equal(0.4),
        cx,
    )
}

/// The planar face whose outward or inward normal is `n`, through `p`.
fn plane(b: &Brep, n: Vec3, p: Point3) -> FaceId {
    b.faces()
        .find(|f| {
            let Surface::Plane(s) = f.surface() else {
                return false;
            };
            s.frame().z().as_vec().cross(n).length() < 1e-7
                && ((p - s.frame().origin()).dot(n)).abs() < 1e-6
        })
        .unwrap()
        .id()
}

fn bevels(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            let Surface::Plane(s) = f.surface() else {
                return false;
            };
            let n = s.frame().z().as_vec();
            n.x.abs() > 0.3 && n.y.abs() > 0.3 && n.z.abs() < 0.2
        })
        .map(scx_brep::Face::id)
        .collect()
}

fn caps(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| f.uses().count() == 3 && matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect()
}

fn moved(
    b: &Brep,
    faces: &[FaceId],
    named: &[FaceId],
    by: Motion,
    proofs: Proofs,
) -> Result<(Brep, Changes), OffsetError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let plan = direct::prepare_with_chamfers(b, faces, named, cx)?;
    plan.apply(by, cx).map(|d| (d.body, d.changes))
}

/// The corner of `corner` with a hole whose highest point on the crease is at z = 0 and the
/// user's own three-sided rib standing in the crease from there up.
fn rib(dx: f64, hole: bool, cx: &mut Cx<'_>) -> Brep {
    let b = corner(0., dx, 0., Rounds::default(), None, cx).unwrap();
    let on = Frame::new(
        Point3::new(2.4 + dx, 1., 0.),
        Vec3::Z,
        Vec3::new(-1., 1., 0.),
    )
    .unwrap();
    let w = 0.4 * 2_f64.sqrt();
    let mut b = cut(
        &b,
        &boxed(&on, [w, 1., 10.], cx),
        scx_boolean::BooleanOp::Union,
        cx,
    );
    if hole {
        let k = Vec3::new(1., 1., -0.6).normalized().unwrap();
        let down = k.as_vec().z;
        let sine = (1. - down * down).sqrt();
        let axis = Point3::new(2., 1., -1.5 / sine) - k.as_vec() * 4.;
        let tool = scx_make::cylinder(
            &Frame::new(axis, k.as_vec(), Vec3::new(1., -1., 0.)).unwrap(),
            mm(1.5),
            mm(12.),
            cx,
        )
        .unwrap()
        .body;
        b = cut(&b, &tool, scx_boolean::BooleanOp::Subtract, cx);
    }
    b
}

const ONE: Rounds = Rounds {
    bottom: true,
    top: false,
    far: false,
};
const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn off(d: f64) -> Motion {
    Motion::Offset(mm(d))
}

/// The upright wall of `corner`, whose outward normal leans with it.
fn upright(b: &Brep, lean: f64, x: f64) -> FaceId {
    plane(
        b,
        Vec3::new((1. - lean * lean).sqrt(), 0., lean),
        Point3::new(x, 5., 0.),
    )
}

fn rounded_wall(b: &Brep) -> FaceId {
    plane(b, Vec3::Y, Point3::new(0., 1., 0.))
}

/// `out` is the body `want` modelled afresh: same volume, counts and corners, and each named
/// chamfer and each end of `b` is one face of it.
fn is_fresh(b: &Brep, named: &[FaceId], got: &(Brep, Changes), want: &Brep, cx: &mut Cx<'_>) {
    let (out, changes) = got;
    assert!((valid(out, cx) - valid(want, cx)).abs() < 1e-7);
    assert_eq!(out.faces().count(), want.faces().count());
    assert_eq!(out.edges().count(), want.edges().count());
    for v in want.vertices() {
        assert!(
            out.vertices()
                .any(|w| (v.point() - w.point()).length() < 1e-7),
            "{:?}",
            v.point()
        );
    }
    let mut seen = Vec::new();
    for f in named.iter().copied().chain(caps(b)) {
        let kept = changes.faces.kept(f);
        assert_eq!(kept.len(), 1, "{f:?}");
        assert!(!seen.contains(&kept), "{f:?} shares its descendant");
        seen.push(kept);
    }
    no_tool(changes);
}

/// The chamfer and its end follow a wall of the notch, moved or turned, exactly as if the notch
/// had been modelled there, whichever proofs are asked.
#[test]
fn a_stopped_chamfer_follows_as_modelled_afresh() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let bevel = || Some(equal(0.4));
    for lean in [0_f64, 0.06] {
        let c = (1. - lean * lean).sqrt();
        let b = corner(lean, 0., 0., ONE, bevel(), cx).unwrap();
        assert_eq!(caps(&b).len(), 1);
        let (x, y, named) = (upright(&b, lean, 2.), rounded_wall(&b), bevels(&b));
        for d in [0.45, -0.45, 4.] {
            let wx = corner(lean, d / c, 0., ONE, bevel(), cx).unwrap();
            let wy = corner(lean, 0., d, ONE, bevel(), cx).unwrap();
            let wxy = corner(lean, d / c, d, ONE, bevel(), cx).unwrap();
            for proofs in BOTH {
                for (faces, want) in [(vec![x], &wx), (vec![y], &wy), (vec![x, y], &wxy)] {
                    let got = moved(&b, &faces, &named, off(d), proofs).unwrap();
                    is_fresh(&b, &named, &got, want, cx);
                }
            }
        }
    }
    // Square to leaning: the end leaves the rail and touches it at its tip alone.
    let b = corner(0., 0., 0., ONE, bevel(), cx).unwrap();
    let want = corner(0.06, 0., 0., ONE, bevel(), cx).unwrap();
    let by = Motion::Rotate {
        point: Point3::new(2., 1., 0.),
        axis: Vec3::Y.normalized().unwrap(),
        angle: -scx_num::fmath::asin(0.06),
    };
    for proofs in BOTH {
        let got = moved(&b, &[upright(&b, 0., 2.)], &bevels(&b), by, proofs).unwrap();
        is_fresh(&b, &bevels(&b), &got, &want, cx);
    }
}

/// A chamfer stopped at both ends, and one of two chamfers on one round, follow the wall that
/// carries no round.
#[test]
fn each_of_several_stops_keeps_its_own_end() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let two = Rounds { top: true, ..ONE };
    let b = corner(0., 0., 0., two, Some(equal(0.4)), cx).unwrap();
    assert_eq!(caps(&b).len(), 2);
    let s = slot(0., 0., true, cx).unwrap();
    assert_eq!(caps(&s).len(), 2);
    let left = plane(&s, Vec3::X, Point3::new(-3., 5., 0.));
    let own: Vec<_> = bevels(&s)
        .into_iter()
        .filter(|&n| touches(&s, n, left))
        .collect();
    for d in [0.45, -0.45] {
        let want = corner(0., d, 0., two, Some(equal(0.4)), cx).unwrap();
        let other = slot(-d, 0., true, cx).unwrap();
        for proofs in BOTH {
            let got = moved(&b, &[upright(&b, 0., 2.)], &bevels(&b), off(d), proofs).unwrap();
            is_fresh(&b, &bevels(&b), &got, &want, cx);
            let got = moved(&s, &[left], &own, off(d), proofs).unwrap();
            is_fresh(&s, &own, &got, &other, cx);
        }
    }
}

fn touches(b: &Brep, f: FaceId, g: FaceId) -> bool {
    b.face(f)
        .unwrap()
        .uses()
        .any(|u| u.edge().fins().any(|n| n.face == g))
}

/// Where more than one round or chamfer would have to follow with it, the move is refused or
/// right: the round is never left behind at the old wall.
#[test]
fn a_round_the_stops_hide_is_never_left_behind() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let two = Rounds { top: true, ..ONE };
    let far = Rounds { far: true, ..ONE };
    for d in [0.45, -0.45] {
        let mut cases = Vec::new();
        for r in [two, far] {
            let b = corner(0., 0., 0., r, Some(equal(0.4)), cx).unwrap();
            let want = corner(0., 0., d, r, Some(equal(0.4)), cx).unwrap();
            cases.push((bevels(&b), b, want));
        }
        cases.push({
            let b = slot(0., 0., true, cx).unwrap();
            (bevels(&b), b, slot(0., d, true, cx).unwrap())
        });
        for (named, b, want) in cases {
            for proofs in BOTH {
                let r = moved(&b, &[rounded_wall(&b)], &named, off(d), proofs);
                if let Ok(got) = r {
                    is_fresh(&b, &named, &got, &want, cx);
                }
            }
        }
    }
}

/// A three-sided face the user picked, one that ends a rib part way up the crease, and one
/// beside an uneven chamfer are not taken for a stop.
#[test]
fn a_three_sided_face_that_is_no_stop_is_not_removed() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    // picked itself: asked for, not a consequence of the chamfer
    let b = corner(0.06, 0., 0., ONE, Some(equal(0.4)), cx).unwrap();
    let x = upright(&b, 0.06, 2.);
    for cap in caps(&b) {
        let e = moved(
            &b,
            &[x, cap],
            &bevels(&b),
            Motion::Translate(Vec3::X * 0.3),
            Proofs::Prove,
        );
        assert!(
            matches!(
                e,
                Err(OffsetError::Unsupported(
                    scx_offset::OffsetUnsupported::Blend {
                        why: scx_offset::BlendWhy::Supports,
                        ..
                    }
                ))
            ),
            "{:?}",
            e.err()
        );
    }
    // an uneven chamfer ends in such a face too, and has no one setback to put back
    let sharp = corner(0.06, 0., 0., ONE, None, cx).unwrap();
    let uneven = Size::Chamfer(scx_blend::Chamfer::Distances {
        first: mm(0.4),
        second: mm(0.6),
        along: rounded_wall(&sharp),
    });
    let c = (1. - 0.06_f64 * 0.06).sqrt();
    let crease = |p: Point3| near(p.y, 1.) && near((p.x - 2.) * c + p.z * 0.06, 0.);
    let b = blended(&sharp, &[&crease], uneven, cx).unwrap();
    assert_eq!(caps(&b).len(), 1);
    assert!(matches!(
        moved(
            &b,
            &[upright(&b, 0.06, 2.)],
            &bevels(&b),
            off(0.45),
            Proofs::Prove
        ),
        Err(OffsetError::Unsupported(
            scx_offset::OffsetUnsupported::Blend {
                why: scx_offset::BlendWhy::Size,
                ..
            }
        ))
    ));
    // a rib whose foot stands on the open crease, and one whose foot stands over a hole
    for hole in [false, true] {
        let b = rib(0., hole, cx);
        assert_eq!((caps(&b).len(), bevels(&b).len()), (1, 1));
        for d in [0.2, -0.2] {
            let r = moved(
                &b,
                &[upright(&b, 0., 2.)],
                &bevels(&b),
                off(d),
                Proofs::Prove,
            );
            assert!(r.is_err());
        }
    }
}

/// The same body with its round, or every face, held as NURBS: refused or right.
#[test]
fn a_nurbs_twin_of_a_stop_is_refused_or_right() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = corner(0.06, 0., 0., ONE, Some(equal(0.4)), cx).unwrap();
    let want = corner(0.06, 0., 0.45, ONE, Some(equal(0.4)), cx).unwrap();
    let flat: Vec<_> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    let (y, named) = (rounded_wall(&b), bevels(&b));
    for keep in [flat, Vec::new()] {
        let twin = scx_bodyq::nurbs_twin(&b, &keep).unwrap().body;
        for proofs in BOTH {
            if let Ok(got) = moved(&twin, &[y], &named, off(0.45), proofs) {
                is_fresh(&b, &named, &got, &want, cx);
            }
        }
    }
}

/// The top round must come off before the named bevel. Its triangular
/// stop on the bottom round has to come off with the bevel itself.
#[test]
fn a_stopped_bevel_between_two_rounds_keeps_its_end() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    for lean in [0., 0.06] {
        let make = |dy: f64, cx: &mut Cx<'_>| {
            let b = corner(lean, 0., dy, ONE, Some(equal(0.4)), cx).unwrap();
            let f = b.face(bevels(&b)[0]).unwrap();
            let id = f
                .uses()
                .map(scx_brep::Use::edge)
                .find(|e| [e.start(), e.end()].iter().all(|v| near(v.point().z, 10.)))
                .unwrap()
                .id();
            let ask = BlendAsk {
                edges: vec![id],
                size: Size::Radius(mm(0.1)),
                section: Section::Circle,
            };
            scx_blend::blend(&b, &[ask], cx).unwrap().done.body
        };
        let b = make(0., cx);
        let top = plane(&b, Vec3::Z, Point3::new(0., 0., 10.));
        let wall = rounded_wall(&b);
        let named = bevels(&b);
        let ends = caps(&b);
        assert_eq!(ends.len(), 1);
        assert!(direct::prepare_with_chamfers(&b, &[wall, top, ends[0]], &named, cx).is_err());
        let want = make(0.1, cx);
        for proofs in BOTH {
            let got = moved(
                &b,
                &[wall, top],
                &named,
                Motion::Translate(Vec3::Y * 0.1),
                proofs,
            )
            .unwrap();
            is_fresh(&b, &named, &got, &want, cx);
            assert_eq!(got.1.faces.kept(ends[0]), caps(&got.0));
        }
    }
}
