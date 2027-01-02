// Written for solidcorex. Apache-2.0.
//! `shell`, `thicken` and `offset_sheet` (research 80 `OF5`): shelled blocks, cylinders and a
//! stepped turned part, and thickened plates, discs and holed plates, each held to its
//! closed-form volume, the check (`Solid`) and equal record bytes on a second run; a wall
//! that does not fit is `WallTooThin` with its room; a pin thinner than the wall left solid; the lineage of a shell and a thicken.
//!
//! Ported from the pin's `offset/tests.rs` (the block and cylinder shells, the wall with no
//! room, the thin pin, the plate thickened each way and with round corners) and
//! `offset_history.rs` (the shelled cube's and the thickened sheet's lineage), every
//! expectation derived here in closed form.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId, Origin, Touch};
use scx_check::{Class, Scope};
use scx_make::{Turn, Wall};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{
    Join, OffsetError, OffsetFacesError, OffsetUnsupported, SheetWhy, Thicken, WallLimit,
    offset_sheet, shell, thicken,
};
use scx_planar::{Region, Segment};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn bytes(b: &Brep) -> Vec<u8> {
    scx_record::encode(b).unwrap()
}

/// Holds a result to its volume, the check and a second run's bytes.
fn held(run: impl Fn() -> Brep, want: f64) -> Brep {
    let b = run();
    close(vol(&b), want);
    assert_eq!(class(&b), Class::Solid);
    assert_eq!(bytes(&b), bytes(&run()));
    b
}

fn shelled(
    b: &Brep,
    open: &[FaceId],
    t: f64,
) -> Result<scx_brep::op::Done<scx_offset::Shelled>, OffsetError> {
    with_cx(|cx| shell(b, open, mm(t), Join::Extend, cx))
}

/// Whether `b` owes scx's own retry (`Owed::ScxRetry`, RD54, PF1221).
fn owes_retry(b: &Brep) -> bool {
    scx_brep::op::sampled_warnings(b).iter().any(|w| {
        matches!(
            w.kind,
            WarningKind::Sampled {
                owed: scx_num::cert::Owed::ScxRetry
            }
        )
    })
}

fn thick(b: &Brep, how: Thicken) -> Result<scx_brep::op::Done<scx_offset::Thickened>, OffsetError> {
    with_cx(|cx| thicken(b, how, Join::Extend, cx))
}

fn block(a: f64, b: f64, c: f64) -> scx_make::Made<scx_make::BlockFaces> {
    scx_make::block(
        &plain(),
        [mm(a), mm(b), mm(c)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

fn cylinder(r: f64, h: f64) -> scx_make::Made<scx_make::CylinderFaces> {
    scx_make::cylinder(&plain(), mm(r), mm(h), &mut PlainCx::new().cx(&doc())).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect()
}

fn sheet_of(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Brep {
    let region = Region::new(outer, holes, doc().resolution()).unwrap();
    scx_make::sheet(&[region], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn plate(a: f64, b: f64) -> Brep {
    sheet_of(polygon(&[[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]]), vec![])
}

/// The rounded rectangle `l x h` with corners of radius `r`, counter-clockwise.
fn rounded(l: f64, h: f64, r: f64) -> Vec<Segment> {
    let ccw = Sense::Forward;
    vec![
        Segment::line(p(r, 0.0), p(l - r, 0.0)),
        Segment::arc(p(l - r, r), p(l - r, 0.0), p(l, r), ccw),
        Segment::line(p(l, r), p(l, h - r)),
        Segment::arc(p(l - r, h - r), p(l, h - r), p(l - r, h), ccw),
        Segment::line(p(l - r, h), p(r, h)),
        Segment::arc(p(r, h - r), p(r, h), p(0.0, h - r), ccw),
        Segment::line(p(0.0, h - r), p(0.0, r)),
        Segment::arc(p(r, r), p(0.0, r), p(r, 0.0), ccw),
    ]
}

/// The least and greatest height of a body's vertices.
fn heights(b: &Brep) -> [f64; 2] {
    b.vertices()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], v| {
            let z = v.point().z;
            [lo.min(z), hi.max(z)]
        })
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

// ---- shell ----

#[test]
fn a_block_shells_to_its_closed_forms() {
    let (a, b, c) = (30.0, 20.0, 10.0);
    let m = block(a, b, c);
    let top = [m.faces.top];
    // The faces' offset builds the cavity on its first read: no retry is owed (RD54).
    assert!(!owes_retry(&shelled(&m.body, &top, -2.0).unwrap().body));
    for t in [2.0, 1.0, 3.5] {
        // Inward, open at the top: the cavity loses t on the four sides and the bottom.
        held(
            || shelled(&m.body, &top, -t).unwrap().body,
            a * b * c - (a - 2.0 * t) * (b - 2.0 * t) * (c - t),
        );
        // Inward and closed: a void t in from every face.
        held(
            || shelled(&m.body, &[], -t).unwrap().body,
            a * b * c - (a - 2.0 * t) * (b - 2.0 * t) * (c - 2.0 * t),
        );
        // Outward, open at the top: the block is the cavity.
        held(
            || shelled(&m.body, &top, t).unwrap().body,
            (a + 2.0 * t) * (b + 2.0 * t) * (c + t) - a * b * c,
        );
        // Outward and closed.
        held(
            || shelled(&m.body, &[], t).unwrap().body,
            (a + 2.0 * t) * (b + 2.0 * t) * (c + 2.0 * t) - a * b * c,
        );
    }
}

#[test]
fn a_closed_shell_has_a_void_region() {
    let m = block(30.0, 20.0, 10.0);
    let b = shelled(&m.body, &[], -2.0).unwrap().body;
    assert_eq!(b.regions().filter(|r| !r.is_solid()).count(), 2);
    assert_eq!(counts(&b), [12, 24, 16]);
    let open = shelled(&m.body, &[m.faces.top], -2.0).unwrap().body;
    // The open top is the rim: a hole in it, one face fewer than the closed shell.
    assert_eq!(counts(&open), [11, 24, 16]);
    assert_eq!(open.face(m.faces.top).unwrap().loops().len(), 2);
}

/// PF1051, PF4579: a body already hollow (a 20 block shelled closed 7 in: a cube void of 6 at
/// its centre), shelled again inward, open at its top, keeps its void: 2140 at 1 in (the
/// outer wall, 20^3 - 18^2 x 19 = 1844, and the void's wall, 8^3 - 6^3 = 296), 23 faces (the
/// open block's 11, the skin's 6 and the void's 6). The pin filled the void in before #32578,
/// and outward before #33688; scx refused by name. Outward the body's shells are still refused by
/// name ([`ShellWhy::Shells`](scx_offset::ShellWhy::Shells)).
#[test]
fn a_hollow_body_shelled_again_keeps_its_cavity() {
    let m = block(20.0, 20.0, 20.0);
    let hollow = shelled(&m.body, &[], -7.0).unwrap().body;
    close(vol(&hollow), 8000.0 - 216.0);
    // Inward, shell by shell (row `PF4579`, the pin's `shell_by_shell`): the outer solid
    // shelled open at the top, 8000 - (20 - 2t)^2 (20 - t), and the cavity [7, 13]^3 grown by
    // t less itself, (6 + 2t)^3 - 216: t 1, 1844 + 296 = 2140; t 2, 3392 + 784 = 4176.
    for (t, want) in [(1.0, 2140.0), (2.0, 4176.0)] {
        let s = held(|| shelled(&hollow, &[m.faces.top], -t).unwrap().body, want);
        assert_eq!(counts(&s)[0], 23, "t {t}");
    }
    // Outward the body's shells are still refused by name.
    let made = shelled(&hollow, &[m.faces.top], 1.0);
    assert!(
        matches!(
            made,
            Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                scx_offset::ShellWhy::Shells
            )))
        ),
        "{:?}",
        made.map(|d| vol(&d.body))
    );
}

#[test]
fn a_block_open_at_two_opposite_faces_is_a_tube() {
    let (a, b, c) = (30.0, 20.0, 10.0);
    let m = block(a, b, c);
    let open = [m.faces.top, m.faces.bottom];
    held(
        || shelled(&m.body, &open, -2.0).unwrap().body,
        a * b * c - (a - 4.0) * (b - 4.0) * c,
    );
}

/// The L of arms 10 wide in a 20 x 20 square, `h` tall.
fn ell(h: f64) -> Brep {
    let outer = polygon(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [10.0, 10.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ]);
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &plain(),
        scx_make::Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn top_of(b: &Brep, h: f64) -> FaceId {
    b.faces()
        .find(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| (u.start().point().z - h).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

#[test]
fn an_ell_shells_round_its_inside_corner() {
    let b = ell(10.0);
    let top = top_of(&b, 10.0);
    // The cavity is the L inset by 2: 16 x 6 and 6 x 10, 8 deep.
    held(
        || shelled(&b, &[top], -2.0).unwrap().body,
        300.0 * 10.0 - (16.0 * 6.0 + 6.0 * 10.0) * 8.0,
    );
    // Nearer the limit, the inset L of `t` is the square [t, 20 - t]^2 less the part beyond
    // (10 - t, 10 - t): area (20 - 2t)^2 - 10^2, depth 10 - t.
    let (t, w) = (4.5, 20.0 - 2.0 * 4.5);
    held(
        || shelled(&b, &[top], -t).unwrap().body,
        300.0 * 10.0 - (w * w - 100.0) * (10.0 - t),
    );
    // The faces extend (no round), so the inset L is empty from half an arm (5) on: both arms'
    // walls meet together there. The whole extended cavity is measured (the union of the arms'
    // moved sides, row PF6299, zzRG): past the meeting by the zone or more the shell is refused
    // naming the room, two zones short of the meeting thickness 5. Before PF6299 the room test
    // named it (`NoRoom`, deepest the rounded corner's ball, 10 sqrt(2) / (1 + sqrt(2)) =
    // 5.858, as the pin's `WallLeavesNoRoom`), which is not the extended walls' room.
    let zone = doc().resolution().zone().mm();
    let e = shelled(&b, &[top], -6.0).unwrap_err();
    let OffsetError::WallTooThin {
        face: None,
        room,
        asked,
        limit: WallLimit::Room,
    } = e
    else {
        panic!("{e:?}");
    };
    assert_eq!(asked.mm(), 6.0);
    assert!((room.mm() - (5.0 - 2.0 * zone)).abs() <= 1e-12, "{room:?}");
    // the room offered builds (zzJN Q2): the inset L four zones wide
    let r = room.mm();
    held(
        || shelled(&b, &[top], -r).unwrap().body,
        300.0 * 10.0 - ((20.0 - 2.0 * r) * (20.0 - 2.0 * r) - 100.0) * (10.0 - r),
    );
}

#[test]
fn a_cylinder_shells_open_at_its_top() {
    let (r, h) = (5.0, 10.0);
    let m = cylinder(r, h);
    let top = [m.faces.top];
    for t in [1.0, 2.5] {
        held(
            || shelled(&m.body, &top, -t).unwrap().body,
            PI * r * r * h - PI * (r - t) * (r - t) * (h - t),
        );
        held(
            || shelled(&m.body, &[], -t).unwrap().body,
            PI * r * r * h - PI * (r - t) * (r - t) * (h - 2.0 * t),
        );
        held(
            || shelled(&m.body, &top, t).unwrap().body,
            PI * (r + t) * (r + t) * (h + t) - PI * r * r * h,
        );
    }
}

/// Issue #35: the inward parallel of an ellipse is regular below the tip radius b²/a = 1.96, so
/// a wall of 1.95 fits. The cavity's section is Steiner's `A - P t + pi t²`, `P` the ellipse's
/// perimeter, and only the bottom shortens it. The inner wall is a net held within half the
/// resolution's zone of the parallel (`meets`), so the volume is within that times its area.
#[test]
fn an_elliptic_prism_shells_just_below_the_tip_radius() {
    let (a, b, h, t) = (100.0, 14.0, 40.0, 1.95);
    let half = |x| {
        Segment::ellipse(
            p(0.0, 0.0),
            Vec2::new(a, 0.0),
            b / a,
            [p(x, 0.0), p(-x, 0.0)],
            Sense::Forward,
        )
    };
    let region = Region::new(vec![half(a), half(-a)], vec![], doc().resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(h));
    let m = scx_make::extrude(&region, &plain(), span, &mut PlainCx::new().cx(&doc())).unwrap();
    let body = shelled(&m.body, &[m.faces.end], -t).unwrap().body;
    let check = with_cx(|cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
    assert!(
        check.class == Class::Solid && check.is_proved(),
        "{check:?}"
    );
    assert_eq!(body.face(m.faces.end).unwrap().loops().len(), 2);
    let area = PI * a * b;
    let perimeter = 4.0 * a * scx_testkit::ssi_truth::ellip_e(1.0 - b * b / (a * a));
    let want = area * h - (area - perimeter * t + PI * t * t) * (h - t);
    let fit = doc().resolution().approx().mm();
    let inner = (perimeter - 2.0 * PI * t) * (h - t);
    let got = vol(&body);
    assert!((got - want).abs() <= fit * inner, "{got} != {want}");
}

/// The turned pin of the pin's thin-feature case: a base of radius 1.5 and height 1 under a
/// pin of radius `pin` and height 2, about the frame's y axis; its bottom disc and pin wall.
fn turned(pin: f64) -> (Brep, FaceId, FaceId) {
    let outer = polygon(&[
        [0.0, 0.0],
        [1.5, 0.0],
        [1.5, 1.0],
        [pin, 1.0],
        [pin, 3.0],
        [0.0, 3.0],
    ]);
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let m = scx_make::revolve(
        &region,
        &plain(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let face = |i: usize| match m.faces.walls[0][i] {
        Wall::Face(f) => f,
        ref w => panic!("{w:?}"),
    };
    (m.body, face(0), face(3))
}

#[test]
fn a_turned_pin_shells_while_the_wall_fits() {
    let (b, bottom, _) = turned(0.15);
    let t = 0.1;
    // The cavity: the base t in from its wall and its top, the pin t in from its wall and
    // its top, open at the bottom.
    let cavity = PI * (1.5 - t) * (1.5 - t) * (1.0 - t) + PI * (0.15 - t) * (0.15 - t) * 2.0;
    held(
        || shelled(&b, &[bottom], -t).unwrap().body,
        PI * 1.5 * 1.5 + PI * 0.15 * 0.15 * 2.0 - cavity,
    );
}

#[test]
fn a_pin_thinner_than_the_wall_stays_solid() {
    // The pin's thin-feature case: a wall of 0.18 on a pin of radius 0.15. The pin holds no
    // cavity: it is left solid, and the cavity is the base's, r 1.32 from the open bottom to
    // 0.18 under the base's top (research 80 `OF8`; until 11-30 this was `WallTooThin`).
    let (b, bottom, _) = turned(0.15);
    held(
        || shelled(&b, &[bottom], -0.18).unwrap().body,
        PI * 1.5 * 1.5 + PI * 0.15 * 0.15 * 2.0 - PI * 1.32 * 1.32 * 0.82,
    );
}

#[test]
fn a_wall_with_no_room() {
    // A 30 x 20 x 10 block open at the top holds walls up to 10 (half its least width, and
    // its height from the bottom alone): 15 does not fit. The room named is a wall that
    // builds, two zones short of 10, where the walls meet and the cavity is gone, read from the
    // walls that move (the open top stays; PF6010, zzJN Q2: it named 10 before, the meeting
    // wall itself, as a face's collapse no longer does, PF3061), and that wall builds.
    let m = block(30.0, 20.0, 10.0);
    let zone = m.body.resolution().zone().mm();
    let e = shelled(&m.body, &[m.faces.top], -15.0).unwrap_err();
    let OffsetError::WallTooThin {
        face,
        room,
        asked,
        limit,
    } = e
    else {
        panic!("{e:?}")
    };
    assert_eq!(face, None);
    assert_eq!(limit, WallLimit::Room);
    close(room.mm(), 10.0 - 2.0 * zone);
    close(asked.mm(), 15.0);
    let r = room.mm();
    let built = shelled(&m.body, &[m.faces.top], -r).unwrap();
    close(
        vol(&built.body),
        6000.0 - (30.0 - 2.0 * r) * (20.0 - 2.0 * r) * (10.0 - r),
    );
    // A cylinder's wall names the wall face and its radius less two zones.
    let c = cylinder(5.0, 30.0);
    let e = shelled(&c.body, &[c.faces.top], -6.0).unwrap_err();
    let OffsetError::WallTooThin { face, room, .. } = e else {
        panic!("{e:?}")
    };
    assert_eq!(face, Some(c.faces.wall));
    // the radius less two zones: a cavity within the zone of its axis is gone (PF3061)
    close(room.mm(), 5.0 - 2.0 * c.body.resolution().zone().mm());
    // and that wall builds a cavity (4 zones across)
    let built = shelled(&c.body, &[c.faces.top], -room.mm()).unwrap();
    assert!(built.body.faces().count() > c.body.faces().count());
}

#[test]
fn shell_refusals_are_typed() {
    let m = block(30.0, 20.0, 10.0);
    let all: Vec<FaceId> = m.body.faces().map(scx_brep::Face::id).collect();
    assert!(matches!(
        shelled(&m.body, &all, -1.0),
        Err(OffsetError::AllOpen)
    ));
    for t in [0.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            shelled(&m.body, &[], t),
            Err(OffsetError::Thickness { .. })
        ));
    }
    assert!(matches!(
        shelled(&plate(3.0, 2.0), &[], -1.0),
        Err(OffsetError::NotSolid)
    ));
    assert!(matches!(
        shelled(&m.body, &[m.faces.top, m.faces.top], -1.0),
        Err(OffsetError::Faces(OffsetFacesError::Repeated { .. }))
    ));
}

#[test]
fn a_shelled_cube_carries_its_lineage() {
    // The pin's `offset_history.rs` case: a 10 cube shelled 1 in, open at the top.
    let m = block(10.0, 10.0, 10.0);
    let done = shelled(&m.body, &[m.faces.top], -1.0).unwrap();
    close(vol(&done.body), 1000.0 - 8.0 * 8.0 * 9.0);
    let closed: Vec<FaceId> = m
        .body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| f != m.faces.top)
        .collect();
    // Every face of the cube is kept; the open top's boundary changed.
    for f in m.body.faces() {
        assert!(done.body.face(f.id()).is_some());
    }
    assert_eq!(done.changes.faces.touch(m.faces.top), Some(Touch::Boundary));
    // Each new face is the offset of one closed face, each closed face offset once.
    let mut of: Vec<FaceId> = done
        .changes
        .faces
        .created
        .iter()
        .map(|(_, o)| match o.as_slice() {
            [Origin::Offset(Entity::Face(f))] => *f,
            other => panic!("{other:?}"),
        })
        .collect();
    of.sort_unstable();
    assert_eq!(of, closed);
    // All 12 edges of the cube are kept; each new edge offsets one of them.
    for e in m.body.edges() {
        assert!(done.body.edge(e.id()).is_some());
    }
    assert_eq!(done.changes.edges.created.len(), 12);
    assert!(
        done.changes
            .edges
            .created
            .iter()
            .all(|(_, o)| matches!(o.as_slice(), [Origin::Offset(Entity::Edge(_))]))
    );
}

// ---- thicken ----

#[test]
fn a_plate_thickens_each_way() {
    let s = plate(30.0, 20.0);
    let area = 600.0;
    for (how, want, span) in [
        (Thicken::Out(mm(2.0)), 2.0, [0.0, 2.0]),
        (Thicken::In(mm(2.0)), 2.0, [-2.0, 0.0]),
        (
            Thicken::Both {
                out: mm(1.0),
                inside: mm(1.0),
            },
            2.0,
            [-1.0, 1.0],
        ),
        (
            Thicken::Both {
                out: mm(3.0),
                inside: mm(0.5),
            },
            3.5,
            [-0.5, 3.0],
        ),
    ] {
        let b = held(|| thick(&s, how).unwrap().body, area * want);
        assert_eq!(counts(&b), [6, 12, 8]);
        let [lo, hi] = heights(&b);
        close(lo, span[0]);
        close(hi, span[1]);
    }
}

#[test]
fn a_thicken_toward_a_point_takes_that_side() {
    let s = plate(30.0, 20.0);
    for (z, span) in [(4.0, [0.0, 2.0]), (-4.0, [-2.0, 0.0])] {
        let how = Thicken::Toward {
            point: Point3::new(1.0, 1.0, z),
            thickness: mm(2.0),
        };
        let b = held(|| thick(&s, how).unwrap().body, 600.0 * 2.0);
        let [lo, hi] = heights(&b);
        close(lo, span[0]);
        close(hi, span[1]);
    }
    let on = Thicken::Toward {
        point: Point3::new(1.0, 1.0, 0.0),
        thickness: mm(2.0),
    };
    assert!(matches!(
        thick(&s, on),
        Err(OffsetError::SideOnPlane { .. })
    ));
}

#[test]
fn a_rounded_plate_thickens_to_its_prism() {
    let (l, h) = (30.0, 40.0);
    for r in [2.0, 6.0, 14.0] {
        let s = sheet_of(rounded(l, h, r), vec![]);
        let area = l * h - (4.0 - PI) * r * r;
        for t in [2.0, 104.0] {
            let b = held(|| thick(&s, Thicken::Out(mm(t))).unwrap().body, area * t);
            assert_eq!(counts(&b), [10, 24, 16]);
        }
    }
}

#[test]
fn a_disc_and_a_holed_plate_thicken() {
    let disc = sheet_of(
        vec![Segment::circle(p(0.0, 0.0), 4.0, Sense::Forward)],
        vec![],
    );
    let b = held(
        || thick(&disc, Thicken::In(mm(3.0))).unwrap().body,
        PI * 16.0 * 3.0,
    );
    assert_eq!(counts(&b), [3, 3, 2]);
    let holed = sheet_of(
        polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [0.0, 10.0]]),
        vec![vec![Segment::circle(p(10.0, 5.0), 3.0, Sense::Reversed)]],
    );
    held(
        || {
            thick(
                &holed,
                Thicken::Both {
                    out: mm(1.5),
                    inside: mm(1.5),
                },
            )
            .unwrap()
            .body
        },
        (200.0 - PI * 9.0) * 3.0,
    );
}

#[test]
fn a_thickened_sheet_carries_its_lineage() {
    // The pin's `offset_history.rs` case: a 10 x 10 sheet thickened 1.
    let s = plate(10.0, 10.0);
    let f = s.faces().next().unwrap().id();
    let done = thick(&s, Thicken::Out(mm(1.0))).unwrap();
    close(vol(&done.body), 100.0);
    assert!(done.body.face(f).is_some());
    let created = &done.changes.faces.created;
    assert_eq!(created.len(), 5);
    let copies = created
        .iter()
        .filter(|(_, o)| o.as_slice() == [Origin::Offset(Entity::Face(f))])
        .count();
    assert_eq!(copies, 1);
    let mut walls: Vec<_> = created
        .iter()
        .filter_map(|(_, o)| match o.as_slice() {
            [Origin::Edge(e)] => Some(*e),
            _ => None,
        })
        .collect();
    walls.sort_unstable();
    let edges: Vec<_> = s.edges().map(scx_brep::Edge::id).collect();
    assert_eq!(walls, edges);
    // Both ways: the sheet's face moves back and is kept.
    let both = thick(
        &s,
        Thicken::Both {
            out: mm(0.5),
            inside: mm(0.5),
        },
    )
    .unwrap();
    assert_eq!(both.changes.faces.touch(f), Some(Touch::Geometry));
}

#[test]
fn thicken_refusals_are_typed() {
    let s = plate(3.0, 2.0);
    for how in [
        Thicken::Out(mm(0.0)),
        Thicken::In(mm(-1.0)),
        Thicken::Out(mm(f64::NAN)),
        Thicken::Both {
            out: mm(1.0),
            inside: mm(-0.5),
        },
    ] {
        assert!(matches!(thick(&s, how), Err(OffsetError::Thickness { .. })));
    }
    let m = block(3.0, 2.0, 1.0);
    assert!(matches!(
        thick(&m.body, Thicken::Out(mm(1.0))),
        Err(OffsetError::NotSheet)
    ));
    let two = {
        let a = Region::new(
            polygon(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]),
            vec![],
            doc().resolution(),
        )
        .unwrap();
        let b = Region::new(
            polygon(&[[2.0, 0.0], [3.0, 0.0], [3.0, 1.0], [2.0, 1.0]]),
            vec![],
            doc().resolution(),
        )
        .unwrap();
        scx_make::sheet(&[a, b], &plain(), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    assert!(matches!(
        thick(&two, Thicken::Out(mm(1.0))),
        Err(OffsetError::Unsupported(OffsetUnsupported::Sheet(
            SheetWhy::Pieces { count: 2 }
        )))
    ));
}

// ---- offset_sheet ----

#[test]
fn offset_sheet_grows_a_solid_and_moves_a_sheet() {
    let m = block(30.0, 20.0, 10.0);
    held(
        || {
            with_cx(|cx| offset_sheet(&m.body, mm(1.5), Join::Extend, cx))
                .unwrap()
                .body
        },
        33.0 * 23.0 * 13.0,
    );
    let s = plate(30.0, 20.0);
    let moved = with_cx(|cx| offset_sheet(&s, mm(-1.5), Join::Extend, cx)).unwrap();
    let [lo, hi] = heights(&moved.body);
    close(lo, -1.5);
    close(hi, -1.5);
    assert_eq!(counts(&moved.body), counts(&s));
}

// ---- open faces whose rim is not one face gaining one hole (research 74 §93, CO14) ----

#[test]
fn a_cube_open_at_two_faces_that_meet() {
    // Replaces the `OpenFacesMeet` refusal this file asserted before CO14 (on purpose): the
    // cavity runs 9 through each open face and 8 across: 1000 - 9 * 8 * 9.
    let m = block(10.0, 10.0, 10.0);
    held(
        || {
            shelled(&m.body, &[m.faces.top, m.faces.sides[0]], -1.0)
                .unwrap()
                .body
        },
        352.0,
    );
}

#[test]
fn a_cylinder_open_at_its_side() {
    // The open side is a closed face with a seam: the cavity is the whole disc between the
    // moved ends, pi 25 (10 - 2); the shell is the two end walls.
    let m = cylinder(5.0, 10.0);
    held(
        || shelled(&m.body, &[m.faces.wall], -1.0).unwrap().body,
        50.0 * PI,
    );
}

#[test]
fn a_rounded_tray_shells_round_its_corners() {
    // 20 x 14 x 10 with corners of radius 2, open at the top, wall 1: the outside
    // 10 (280 - 16 + 4 pi) less the cavity 9 (216 - 4 + pi), corners of radius 1.
    let region = Region::new(rounded(20.0, 14.0, 2.0), vec![], doc().resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(10.0));
    let m = scx_make::extrude(&region, &plain(), span, &mut PlainCx::new().cx(&doc())).unwrap();
    held(
        || shelled(&m.body, &[m.faces.end], -1.0).unwrap().body,
        732.0 + 31.0 * PI,
    );
}

/// A full turn of `profile` about the frame's y axis.
fn revolved(profile: Vec<Segment>) -> Brep {
    let region = Region::new(profile, vec![], doc().resolution()).unwrap();
    scx_make::revolve(
        &region,
        &plain(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

#[test]
fn a_cone_open_at_its_base_runs_to_its_moved_apex() {
    // Radius 6, height 8 (sin of the half angle 3/5): the side moved 1 in is the cone whose
    // apex is 5/3 lower, radius 19/4 at the base, 19/3 high; 96 pi less 6859 pi / 144.
    let b = revolved(polygon(&[[0.0, 0.0], [6.0, 0.0], [0.0, 8.0]]));
    let base: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(base.len(), 1);
    held(
        || shelled(&b, &base, -1.0).unwrap().body,
        6965.0 * PI / 144.0,
    );
}

/// The pin's WR-342 vase (`wr_342_vase_bottom_clipped_right_side_out`): the profile (0, 0) -
/// (15, 5) - (15, 30) - (0, 30) turned about the axis, shelled 2 inward with its top open.
/// The bottom cone's inward offset passes its apex, where the pin's offset surface is cut
/// and the face is clipped to its domain by a 2D Boolean (`build_boolean_offset_faces`);
/// here the moved cone is the closed form, its apex 2 / cos a higher. The cavity is the
/// cylinder of radius 13 from y1 up and the moved cone below it:
/// `pi R^2 (h / 3 + H - h) - pi (R - 2)^2 ((H - y1) + (y1 - y0) / 3)`.
#[test]
fn the_pin_vase_with_a_cone_bottom_shells_closed() {
    let (r, h, top) = (15.0_f64, 5.0_f64, 30.0_f64);
    let b = revolved(polygon(&[[0.0, 0.0], [r, h], [r, top], [0.0, top]]));
    let open: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(open.len(), 1);
    let cos_a = r / scx_num::fmath::hypot(r, h);
    let y0 = 2.0 / cos_a;
    let y1 = h / r * (r - 2.0) + y0;
    let want = PI * r * r * (h / 3.0 + top - h)
        - PI * (r - 2.0) * (r - 2.0) * ((top - y1) + (y1 - y0) / 3.0);
    held(|| shelled(&b, &open, -2.0).unwrap().body, want);
}

/// The pin bridges the split dome (`bug:capsule-shell-bridges-split-dome`).
#[test]
fn a_capsule_open_at_its_dome() {
    // A cylinder of radius 5 and height 10 under a half ball: the dome open, wall 1. The
    // cavity is radius 4 from 1 up to 10 and the dome's ball, radius 5, above it, which the
    // cylinder of radius 4 meets at 13: 250 pi + 250 pi / 3 less the cavity.
    let ccw = Sense::Forward;
    let b = revolved(vec![
        Segment::line(p(0.0, 0.0), p(5.0, 0.0)),
        Segment::line(p(5.0, 0.0), p(5.0, 10.0)),
        Segment::arc(p(0.0, 10.0), p(5.0, 10.0), p(0.0, 15.0), ccw),
        Segment::line(p(0.0, 15.0), p(0.0, 0.0)),
    ]);
    let dome: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Sphere(_)))
        .map(scx_brep::Face::id)
        .collect();
    held(|| shelled(&b, &dome, -1.0).unwrap().body, 124.0 * PI);
}

#[test]
fn walls_that_just_meet_leave_the_body() {
    // 10 x 8 x 6 open at the top, wall 4: the walls at y = 0 and 8 meet in y = 4, the cavity
    // is flat and the body less it is the body. The top, asked open, is not opened: named by
    // a `PickNotHonoured` warning (row PF3129, 07 §12 rule 4), never dropped in silence.
    let m = block(10.0, 8.0, 6.0);
    let b = held(
        || shelled(&m.body, &[m.faces.top], -4.0).unwrap().body,
        480.0,
    );
    assert_eq!(counts(&b), [6, 12, 8]);
    let done = shelled(&m.body, &[m.faces.top], -4.0).unwrap();
    assert_eq!(
        done.report.warnings,
        [scx_brep::op::Warning {
            entity: Entity::Face(m.faces.top),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::ShellWallsMeet,
            },
        }]
    );
    let full = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full)).unwrap();
    assert!(full.is_clean(), "{full:?}");
}

// ---- a dome open across its seam and pole, written directly (research 74 §94, CO14b) ----

/// The upper half of the ball of radius 5, turned about the frame's y axis, and its dome.
fn half_ball() -> (Brep, Vec<FaceId>) {
    let b = revolved(vec![
        Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(0.0, 5.0), Sense::Forward),
        Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
        Segment::line(p(0.0, 0.0), p(5.0, 0.0)),
    ]);
    let dome = b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Sphere(_)))
        .map(scx_brep::Face::id)
        .collect();
    (b, dome)
}

#[test]
fn a_half_ball_shelled_outward_open_at_its_dome() {
    // The flat face moves t out and the dome stays: the shell is the slice of the ball of
    // radius 5 between the flat face and its offset, pi (25 t - t^3 / 3). The dome's rim is
    // the band between the two circles: the result keeps three faces, the seam narrowed to
    // the band and no pole.
    let (b, dome) = half_ball();
    for t in [0.5, 1.0, 2.0] {
        let s = held(
            || shelled(&b, &dome, t).unwrap().body,
            PI * (25.0 * t - t * t * t / 3.0),
        );
        assert_eq!(counts(&s), [3, 3, 2], "t = {t}");
        assert!(
            s.edges()
                .all(|e| !matches!(e.shape(), scx_brep::EdgeShape::Collapsed)),
            "t = {t}"
        );
    }
}

#[test]
fn a_half_ball_shelled_inward_open_at_its_dome_keeps_its_band() {
    // Inward the flat face moves 1 up, the dome stays: the shell is the slice 0 <= y <= 1,
    // pi (25 - 1 / 3), the dome's rim the band above the moved face's circle.
    let (b, dome) = half_ball();
    let s = held(
        || shelled(&b, &dome, -1.0).unwrap().body,
        PI * (25.0 - 1.0 / 3.0),
    );
    assert_eq!(counts(&s), [3, 3, 2]);
}

// ---- offsets that change the topology (research 74 §94, CO13) ----

/// The faces of `b` on a plane through `q` with its normal along an axis.
fn plane_faces(b: &Brep, q: [f64; 3]) -> Vec<FaceId> {
    let q = Point3::new(q[0], q[1], q[2]);
    b.faces()
        .filter(|f| match f.surface() {
            scx_surface::Surface::Plane(pl) => {
                (q - pl.frame().origin()).dot(pl.frame().z().as_vec()).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The turned frustum, radius 6 at y = 0 to 3 at y = 4, bored by `bore` (zero: solid), every
/// length times `s`.
fn frustum(bore: f64, s: f64) -> Brep {
    revolved(polygon(&[
        [bore * s, 0.0],
        [6.0 * s, 0.0],
        [3.0 * s, 4.0 * s],
        [bore * s, 4.0 * s],
    ]))
}

#[test]
fn a_bored_frustum_sealed_below_its_opening() {
    // 80 pi of material. The cavity's meridian is the bore moved out to 2, the base up to 1
    // and the cone in by 1 ((4 rho + 3 y) / 5 <= 19 / 5): the triangle (2, 1), (4, 1),
    // (2, 11/3), below the open top. Area 8/3 about rho 8/3: 128 pi / 9 by Pappus. The top is covered and gets its
    // own wall (row PF11994): above y = 3 the triangle (2, 3), (5/2, 3), (2, 11/3) is stock, 1/6 about 13/6.
    for s in [1.0, 3.1] {
        let b = frustum(1.0, s);
        let top = plane_faces(&b, [0.0, 4.0 * s, 0.0]);
        held(
            || shelled(&b, &top, -s).unwrap().body,
            (80.0 - 128.0 / 9.0 + 13.0 / 18.0) * PI * s * s * s,
        );
    }
}

#[test]
fn a_frustum_whose_cavity_closes_past_its_apex() {
    // 84 pi of material; the cone moved in by d is rho <= (24 - 5 d - 3 y) / 4.
    let b = frustum(0.0, 1.0);
    let top = plane_faces(&b, [0.0, 4.0, 0.0]);
    let base = plane_faces(&b, [0.0, 0.0, 0.0]);
    // Wall 2.7: the cone's apex is at 3.5, below the top, which is covered and gets its own wall, down to 1.3 (row
    // PF11994). The base's goes up to 2.7: no room, as with the top not picked.
    for open in [&top[..], &[]] {
        let e = shelled(&b, open, -2.7).unwrap_err();
        assert!(matches!(e, OffsetError::NoRoom { .. }), "{e:?}");
    }
    // The base open too: the cavity runs from the base up to the top's wall, short of the cone's apex.
    let cone = |r: f64, h: f64| PI * r * r * h / 3.0;
    let both: Vec<FaceId> = top.iter().chain(&base).copied().collect();
    held(
        || shelled(&b, &both, -2.7).unwrap().body,
        84.0 * PI - cone(2.625, 3.5) + cone(1.65, 2.2),
    );
    // Wall 3.5: the moved cone's apex (y = (24 - 5 d) / 3 = 2.17) is below the moved base
    // (y = 3.5): the walls cross by far more than the zone, no cavity, so the shell is refused
    // naming the room (row PF6010; the body came back whole with no warning before).
    let e = shelled(&b, &top, -3.5).unwrap_err();
    assert!(matches!(e, OffsetError::NoRoom { .. }), "{e:?}");
}

#[test]
fn a_ball_whose_wall_seals_its_opening() {
    // The ball of radius 5 below y = 4.5, open there: the cavity, the ball of radius 4,
    // stays below the opening, which is covered and gets its own wall (row PF11994): the cavity ends at 3.5. The
    // caps above 4.5 of the one and above 3.5 of the other are pi h^2 (3 r - h) / 3 with h = 1/2.
    let x = (25.0f64 - 4.5 * 4.5).sqrt();
    let b = revolved(vec![
        Segment::arc(p(0.0, 0.0), p(0.0, -5.0), p(x, 4.5), Sense::Forward),
        Segment::line(p(x, 4.5), p(0.0, 4.5)),
        Segment::line(p(0.0, 4.5), p(0.0, -5.0)),
    ]);
    let top = plane_faces(&b, [1.0, 4.5, 0.0]);
    held(
        || shelled(&b, &top, -1.0).unwrap().body,
        500.0 * PI / 3.0 - PI * 0.25 * 14.5 / 3.0 - 256.0 * PI / 3.0 + PI * 0.25 * 11.5 / 3.0,
    );
    // The shell with nothing open, which needs no retry.
    let done = shelled(&b, &top, -1.0).unwrap();
    assert!(!owes_retry(&done.body));
    // The flat asked open stays whole, and says so (row PF7356).
    let sealed: Vec<_> = done
        .report
        .warnings
        .iter()
        .filter(|w| {
            matches!(
                w.kind,
                WarningKind::PickNotHonoured {
                    why: NotHonoured::ShellSealed
                }
            )
        })
        .map(|w| w.entity)
        .collect();
    assert_eq!(sealed, [Entity::Face(top[0])]);
}

#[test]
fn a_half_torus_open_at_its_ends() {
    // Tube radius 2 about the circle of radius 6, half a turn, both ends open, wall 1/2:
    // half of 2 pi 6 times pi (4 - 9/4). The tube profiled as one circle or as two arcs
    // (each arc's own seam and start: research 74 MR1r) gives the same body.
    let one = vec![Segment::circle(p(6.0, 0.0), 2.0, Sense::Forward)];
    let two = vec![
        Segment::arc(p(6.0, 0.0), p(8.0, 0.0), p(4.0, 0.0), Sense::Forward),
        Segment::arc(p(6.0, 0.0), p(4.0, 0.0), p(8.0, 0.0), Sense::Forward),
    ];
    let mut shapes = Vec::new();
    for profile in [one, two] {
        let region = Region::new(profile, vec![], doc().resolution()).unwrap();
        let b = scx_make::revolve(
            &region,
            &plain(),
            Turn::Partial { from: 0.0, to: PI },
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        let ends: Vec<FaceId> = b
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(ends.len(), 2);
        let r = held(
            || shelled(&b, &ends, -0.5).unwrap().body,
            6.0 * PI * PI * 1.75,
        );
        shapes.push([r.faces().len(), r.edges().len(), r.vertices().count()]);
    }
    assert_eq!(shapes[0], shapes[1]);
}

#[test]
fn a_hole_whose_skin_merges_with_the_wall() {
    // 20 x 20 x 10 bored along z by radius 3 at (15.5, 10), open at the top, wall 1: the
    // cavity is [1, 19]^2 less the disc of radius 4, from z = 1 up. The disc reaches past
    // x = 19 by the segment at distance 3.5: 16 acos(7/8) - 7 sqrt(15) / 4.
    let m = block(20.0, 20.0, 10.0);
    let tool = scx_make::cylinder(
        &Frame::new(
            Point3::new(15.5, 10.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(3.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let b =
        with_cx(|cx| scx_boolean::boolean(&m.body, &tool, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    let top = plane_faces(&b, [2.0, 2.0, 10.0]);
    let seg = 16.0 * scx_num::fmath::acos(7.0 / 8.0) - 7.0 * 15.0f64.sqrt() / 4.0;
    let cavity = 9.0 * (324.0 - (16.0 * PI - seg));
    held(
        || shelled(&b, &top, -1.0).unwrap().body,
        4000.0 - 90.0 * PI - cavity,
    );
}

/// The L prism, z from 0 to 20, and its face at y = 5 (the step).
fn l_step() -> (Brep, Vec<FaceId>) {
    let region = Region::new(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 20.0],
            [15.0, 20.0],
            [15.0, 5.0],
            [0.0, 5.0],
        ]),
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let b = scx_make::extrude(
        &region,
        &plain(),
        scx_make::Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let step = plane_faces(&b, [7.0, 5.0, 10.0]);
    (b, step)
}

#[test]
fn an_l_block_open_at_its_step() {
    // 175 x 20 of material, the step (y = 5, x <= 15) open. Inward, wall 1: the cavity is
    // the bar's [1, 19] x [1, 5] and the arm's [16, 19] x [5, 19], area 114, from z = 1 to
    // 19, reaching through the step; the direct write's faces cross there and the Boolean
    // gives the shell.
    let (b, step) = l_step();
    held(
        || shelled(&b, &step, -1.0).unwrap().body,
        3500.0 - 18.0 * (18.0 * 4.0 + 3.0 * 14.0),
    );
    // Outward, wall 1: the grown L, [-1, 21] x [-1, 5] and [14, 21] x [5, 21] (the step
    // stays at y = 5), z from -1 to 21, less the body.
    held(
        || shelled(&b, &step, 1.0).unwrap().body,
        22.0 * (22.0 * 6.0 + 7.0 * 16.0) - 3500.0,
    );
}

// ---- convex rounds the wall turns inside out (research 74 §95, CO12b) ----

/// The puck of radius 6 and height 4 turned about the frame's y axis, its outer bottom
/// edge rounded by 1 and, with `top`, its outer top edge too.
fn rounded_puck(top: bool) -> Brep {
    let ccw = Sense::Forward;
    let mut profile = vec![
        Segment::line(p(0.0, 0.0), p(5.0, 0.0)),
        Segment::arc(p(5.0, 1.0), p(5.0, 0.0), p(6.0, 1.0), ccw),
    ];
    if top {
        profile.extend([
            Segment::line(p(6.0, 1.0), p(6.0, 3.0)),
            Segment::arc(p(5.0, 3.0), p(6.0, 3.0), p(5.0, 4.0), ccw),
            Segment::line(p(5.0, 4.0), p(0.0, 4.0)),
        ]);
    } else {
        profile.extend([
            Segment::line(p(6.0, 1.0), p(6.0, 4.0)),
            Segment::line(p(6.0, 4.0), p(0.0, 4.0)),
        ]);
    }
    profile.push(Segment::line(p(0.0, 4.0), p(0.0, 0.0)));
    revolved(profile)
}

/// The volume the unit round takes off a corner at radius 5 to 6: the unit square turned
/// (centroid 5.5) less the quarter disc turned (centroid `5 + 4 / (3 pi)`), by Pappus.
fn round_cut() -> f64 {
    2.0 * PI * 5.5 - 2.0 * PI * (PI / 4.0) * (5.0 + 4.0 / (3.0 * PI))
}

#[test]
fn a_rounded_puck_hollowed_past_its_rounds() {
    // Wall 1.5, past both rounds of radius 1: they drop out and the cavity is the sharp
    // cylinder rho <= 4.5, 1.5 <= y <= 2.5.
    let b = rounded_puck(true);
    let body = 144.0 * PI - 2.0 * round_cut();
    held(
        || {
            with_cx(|cx| shell(&b, &[], mm(-1.5), Join::Extend, cx))
                .unwrap()
                .body
        },
        body - PI * 4.5 * 4.5,
    );
}

#[test]
fn a_puck_shelled_open_past_its_bottom_round() {
    // Open at its top, wall 1.5: the cavity is rho <= 4.5 from y = 1.5 out through the top.
    let b = rounded_puck(false);
    let top = plane_faces(&b, [1.0, 4.0, 0.0]);
    held(
        || shelled(&b, &top, -1.5).unwrap().body,
        144.0 * PI - round_cut() - PI * 4.5 * 4.5 * 2.5,
    );
}

#[test]
fn a_round_ending_on_the_opening_drops_out_past_the_wall() {
    // Open at its top with the top edge rounded, wall 1.5 past both rounds: the top round's
    // line on the opening is the opening's own side and drops with it, its other line moves
    // with the wall (research 80 `OF8`; until 11-30 this was refused). The cavity is
    // r 4.5 from 1.5 up through the opening.
    let b = rounded_puck(true);
    let top = plane_faces(&b, [1.0, 4.0, 0.0]);
    held(
        || shelled(&b, &top, -1.5).unwrap().body,
        PI * 36.0 * 4.0 - 2.0 * round_cut() - PI * 4.5 * 4.5 * 2.5,
    );
    // A wall short of the round leaves it standing across the opening: refused by name.
    let e = shelled(&b, &top, -0.5).map(|d| d.body);
    if let Err(e) = &e {
        assert!(
            matches!(
                e,
                OffsetError::WallTooThin { .. } | OffsetError::Unsupported(_)
            ),
            "{e:?}"
        );
    }
    // A wall past the whole puck has no cavity: refused, not the body. Both rounds drop
    // (the `drop` module), and the sharp puck (radius 6, height 4) is a rod with square ends
    // whose end walls meet at 2: the wall is refused naming that room less two zones, no face
    // (rows PF3415, PF3417; until 12-12 the sharp puck's offset refused `TopologyChanges`).
    // The room builds: a cavity of radius 4 + 2 zones and height 4 zones.
    let zone = b.resolution().zone().mm();
    let e = with_cx(|cx| shell(&b, &[], mm(-2.5), Join::Extend, cx)).unwrap_err();
    let OffsetError::WallTooThin {
        face: None, room, ..
    } = e
    else {
        panic!("{e:?}")
    };
    let w = room.mm();
    assert_eq!(w, 2.0 - 2.0 * zone);
    held(
        || shelled(&b, &[], -w).unwrap().body,
        PI * 36.0 * 4.0 - 2.0 * round_cut() - PI * (6.0 - w) * (6.0 - w) * (4.0 - 2.0 * w),
    );
}

/// The work it says is the least limit that makes it: whether the rounds drop out is read from it too.
#[test]
fn a_round_drops_out_on_the_work_the_shell_says() {
    let b = rounded_puck(true);
    let top = plane_faces(&b, [1.0, 4.0, 0.0]);
    let doc = doc();
    let run = |grant: u64| {
        let mut own = PlainCx::with_budget(grant);
        let made = shell(&b, &top, mm(-1.5), Join::Extend, &mut own.cx(&doc));
        // counted only: nothing is made of the report here
        made.map(|scx_brep::op::Done { body, report, .. }| (vol(&body).to_bits(), report.work))
            .map_err(|e| e.kind())
    };
    let (whole, work) = run(u64::MAX).unwrap();
    assert_eq!(run(work), Ok((whole, work)));
    assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
}

// ---- the rounded wall (research 74 §95, CO17) ----

fn rounded_shell(b: &Brep, open: &[FaceId], t: f64) -> Brep {
    with_cx(|cx| shell(b, open, mm(t), Join::Round, cx))
        .unwrap()
        .body
}

#[test]
fn a_block_shelled_round_inward_is_its_sharp_shell() {
    // Convex: the rounded offset inward meets at every edge, the cavity 28 x 18 x 8.
    let m = block(30.0, 20.0, 10.0);
    held(
        || rounded_shell(&m.body, &[], -1.0),
        6000.0 - 28.0 * 18.0 * 8.0,
    );
}

#[test]
fn a_box_shelled_round_outward_open_at_its_top() {
    // 10 x 8 x 6 grown by 1 below its top: the ball's sum with the box, less the slab, the
    // half cylinders and the balls above the top; 2 (ab + bc + ca) + pi (a + b + c) +
    // 4 pi / 3, less ab + pi (a + b) / 2 + 2 pi / 3.
    let m = block(10.0, 8.0, 6.0);
    held(
        || rounded_shell(&m.body, &[m.faces.top], 1.0),
        296.0 + 15.0 * PI + 2.0 * PI / 3.0,
    );
}

/// The L of legs 20 x 5 and 5 x 15, 8 high, and its top.
fn l_prism() -> (Brep, Vec<FaceId>) {
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 5.0],
        [5.0, 5.0],
        [5.0, 15.0],
        [0.0, 15.0],
    ];
    let region = Region::new(polygon(&pts), vec![], doc().resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(8.0));
    let m = scx_make::extrude(&region, &plain(), span, &mut PlainCx::new().cx(&doc())).unwrap();
    (m.body, vec![m.faces.end])
}

#[test]
fn an_l_block_shelled_round_open_at_its_top() {
    // Wall 1: the cavity's section is the L moved in (84), its inner corner filled round
    // about the L's (1 - pi / 4), from 1 up through the top: 1200 - 7 (85 - pi / 4).
    let (b, top) = l_prism();
    held(
        || rounded_shell(&b, &top, -1.0),
        1200.0 - 7.0 * (85.0 - PI / 4.0),
    );
}

#[test]
fn a_dumbbell_whose_neck_the_wall_fills() {
    // Two 6 x 6 lobes joined by a neck 4 long and 2 wide, 6 high, open at the top, wall 1.5:
    // the neck is narrower than the two walls, so the cavity is one pocket per lobe, each the
    // square 3 x 3 and a bulge into the neck's mouth, outside the circles of radius 1.5 about
    // the mouth's corners (below y = 2 the lobe's wall holds it to x <= 4.5): twice the
    // integral over u in [0, 1] of 1.5 - sqrt(2.25 - u^2).
    let pts = [
        [0.0, 0.0],
        [6.0, 0.0],
        [6.0, 2.0],
        [10.0, 2.0],
        [10.0, 0.0],
        [16.0, 0.0],
        [16.0, 6.0],
        [10.0, 6.0],
        [10.0, 4.0],
        [6.0, 4.0],
        [6.0, 6.0],
        [0.0, 6.0],
    ];
    let region = Region::new(polygon(&pts), vec![], doc().resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(6.0));
    let m = scx_make::extrude(&region, &plain(), span, &mut PlainCx::new().cx(&doc())).unwrap();
    let prim = |u: f64| 0.5 * (u * (2.25 - u * u).sqrt() + 2.25 * scx_num::fmath::asin(u / 1.5));
    let bulge = 2.0 * (1.5 - (prim(1.0) - prim(0.0)));
    held(
        || rounded_shell(&m.body, &[m.faces.end], -1.5),
        80.0 * 6.0 - 2.0 * (9.0 + bulge) * 4.5,
    );
}

#[test]
fn two_perpendicular_bars_shell_outward() {
    // Two cylinders of radius 13, length 80 starting at the origin along +Z and +X, shelled
    // outward by 2 mm with both far ends open: at (0, ±13, 0) four faces meet and the outward
    // offset keeps the topology.
    let r = 13.0;
    let d = 2.0;
    let len = 80.0;
    let f1 = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let f2 = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let joined = with_cx(|cx| {
        let b1 = scx_make::cylinder(&f1, mm(r), mm(len), cx).unwrap().body;
        let b2 = scx_make::cylinder(&f2, mm(r), mm(len), cx).unwrap().body;
        scx_boolean::boolean(&b1, &b2, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let mut open = Vec::new();
    for f in joined.faces() {
        if let scx_surface::Surface::Plane(pl) = f.surface() {
            let o = pl.frame().origin();
            if (o.z - len).abs() < 1e-4 || (o.x - len).abs() < 1e-4 {
                open.push(f.id());
            }
        }
    }
    assert_eq!(open.len(), 2);

    let rr = r + d;
    let y = (rr * rr - d * d).sqrt();
    let outer = 2.0
        * (PI * rr * rr * len + d * (rr * rr * scx_num::fmath::acos(d / rr) - d * y)
            - (2.0 / 3.0) * y * y * y);
    let inner = 2.0 * PI * r * r * len - (4.0 / 3.0) * r * r * r;
    held(|| shelled(&joined, &open, d).unwrap().body, outer - inner);
}

/// Two bars of radius `r` and length 80 from the origin, one along +Z, one at `turn` from it
/// towards +X, joined, with their far ends. `seam` is where each bar's seam runs, about its axis
/// from the plane of the two: at a quarter turn it ends at a corner of the two bars.
fn elbow(r: f64, turn: f64, seam: f64) -> (Brep, Vec<FaceId>) {
    let way = |t: f64| Vec3::new(scx_num::fmath::sin(t), 0.0, scx_num::fmath::cos(t));
    let bar = |t: f64| {
        let side =
            way(t + PI / 2.0) * scx_num::fmath::cos(seam) + Vec3::Y * scx_num::fmath::sin(seam);
        let f = Frame::new(Point3::ORIGIN, way(t), side).unwrap();
        with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(80.0), cx).unwrap().body)
    };
    let (a, b) = (bar(0.0), bar(turn));
    let joined = with_cx(|cx| {
        let op = scx_boolean::BooleanOp::Union;
        scx_boolean::boolean(&a, &b, op, cx).unwrap().body
    });
    let far = |f: &scx_brep::Face<'_>| {
        matches!(f.surface(), scx_surface::Surface::Plane(p)
            if p.frame().origin().distance(Point3::ORIGIN) > 40.0)
    };
    let ends: Vec<FaceId> = joined.faces().filter(far).map(scx_brep::Face::id).collect();
    assert_eq!(ends.len(), 2);
    (joined, ends)
}

/// The volume of [`elbow`], its bars of radius `r` begun `a` before the origin: each is cut at the
/// plane halfway between the two, which stands `k s` along it at `s` across, `k = cot(turn / 2)`.
fn elbow_volume(r: f64, turn: f64, a: f64) -> f64 {
    let k = scx_num::fmath::cos(turn / 2.0) / scx_num::fmath::sin(turn / 2.0);
    let s = -a / k;
    let w = (r * r - s * s).sqrt();
    let below = r * r * scx_num::fmath::acos(-s / r) + s * w;
    2.0 * (PI * r * r * 80.0 + a * below - 2.0 / 3.0 * k * w * w * w)
}

#[test]
fn an_elbow_shells_both_ways_wherever_its_seams_run() {
    // The corners at (0, 13, 0) and (0, -13, 0) are of four faces. Outward one bar's end circle
    // crosses the other bar twice, as near the old corner each time (#906). With the seams at a
    // quarter turn both end at the first corner, which the move takes off them.
    for turn in [60.0_f64, 90.0, 120.0] {
        let turn = turn.to_radians();
        for seam in [0.0, 0.7, PI / 2.0] {
            let (joined, ends) = elbow(13.0, turn, seam);
            let solid = elbow_volume(13.0, turn, 0.0);
            close(vol(&joined), solid);
            for d in [2.0, -2.0, 5.0] {
                let wall = (elbow_volume(13.0 + d, turn, d) - solid).abs();
                held(|| shelled(&joined, &ends, d).unwrap().body, wall);
            }
            // the near ends alone, drawn in: the walls stay, and the corners leave their seams
            let near: Vec<(FaceId, Length)> = joined
                .faces()
                .filter(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
                .map(|f| (f.id(), mm(-2.0)))
                .filter(|(f, _)| !ends.contains(f))
                .collect();
            assert_eq!(near.len(), 2);
            let drawn = || {
                with_cx(|cx| scx_offset::offset_faces(&joined, &near, Join::Extend, cx))
                    .unwrap()
                    .body
            };
            held(drawn, elbow_volume(13.0, turn, -2.0));
        }
    }
}

#[test]
fn a_vault_of_five_sides_shells_at_its_apex() {
    // Round sides of radius 13, their axes 3 past the middle on the far side, meet at one apex:
    // each two cross on a curve through it, and only the apex is on all five. Stood askew, the
    // crossings that should be one place are so only within rounding.
    let e = 3.0_f64;
    // 5 tan(pi / 5) times the integral of (sqrt(r^2 - z^2) - e)^2 over the height
    let volume = |r: f64| {
        let top = (r * r - e * e).sqrt();
        let tan = scx_num::fmath::sin(PI / 5.0) / scx_num::fmath::cos(PI / 5.0);
        let round = top * e + r * r * scx_num::fmath::asin(top / r);
        5.0 * tan * (r * r * top - top * top * top / 3.0 + e * e * top - e * round)
    };
    let up: Vec3 = Vec3::new(0.3, -0.5, 0.8).normalized().unwrap().into();
    let side = Vec3::new(0.7, 0.2, 0.1);
    let side: Vec3 = (side - up * side.dot(up)).normalized().unwrap().into();
    let middle = Point3::new(3.1, -7.7, 11.3);
    let foot = Frame::new(middle, up, side).unwrap();
    let mut body = with_cx(|cx| {
        scx_make::cylinder(&foot, mm(40.0), mm(30.0), cx)
            .unwrap()
            .body
    });
    for i in 0..5 {
        let t = 2.0 * PI * f64::from(i) / 5.0 + 0.2;
        let out = side * scx_num::fmath::cos(t) + up.cross(side) * scx_num::fmath::sin(t);
        let along = up.cross(out);
        let f = Frame::new(middle - out * e - along * 60.0, along, up).unwrap();
        body = with_cx(|cx| {
            let round = scx_make::cylinder(&f, mm(13.0), mm(120.0), cx)
                .unwrap()
                .body;
            let op = scx_boolean::BooleanOp::Intersect;
            scx_boolean::boolean(&body, &round, op, cx).unwrap().body
        });
    }
    close(vol(&body), volume(13.0));
    let flat = |f: &scx_brep::Face<'_>| matches!(f.surface(), scx_surface::Surface::Plane(_));
    let foot: Vec<FaceId> = body.faces().filter(flat).map(scx_brep::Face::id).collect();
    let wall = volume(13.0) - volume(11.0);
    held(|| shelled(&body, &foot, -2.0).unwrap().body, wall);
}

/// The part of the convex `poly` where `n . p <= d`.
fn clipped(poly: &[Vec2], n: Vec2, d: f64) -> Vec<Vec2> {
    let mut out = Vec::new();
    for (i, &p) in poly.iter().enumerate() {
        let q = poly[(i + 1) % poly.len()];
        let (a, b) = (n.dot(p) - d, n.dot(q) - d);
        if a <= 0.0 {
            out.push(p);
        }
        if a * b < 0.0 {
            out.push(p + (q - p) * (a / (a - b)));
        }
    }
    out
}

/// The volume of the shell of [`overlapping_bars`] of the lengths `long`, without the kernel: that
/// of two joined bars of radius 13 less that of two of radius `13 - wall` from the wall on. A slice
/// square to y meets each bar in a rectangle, and the two overlap in a convex polygon; the slices
/// are summed by Simpson's rule over the angle whose sine is `y / r`.
fn hollow_y(deg: f64, wall: f64, long: [f64; 2]) -> f64 {
    let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
    let (along, across) = (Vec2::new(s, c), Vec2::new(c, -s));
    let slice = |w: f64, from: f64| {
        let mut both = vec![
            Vec2::new(-w, from),
            Vec2::new(w, from),
            Vec2::new(w, long[0]),
            Vec2::new(-w, long[0]),
        ];
        for (n, d) in [(across, w), (-across, w), (along, long[1]), (-along, -from)] {
            both = clipped(&both, n, d);
        }
        let twice: f64 = (0..both.len())
            .map(|i| both[i].cross(both[(i + 1) % both.len()]))
            .sum();
        2.0 * w * (long[0] + long[1] - 2.0 * from) - 0.5 * twice.abs()
    };
    let n = 2000_u32;
    let h = 0.5 * PI / f64::from(n);
    let joined = |r: f64, from: f64| {
        let at = |i: u32| {
            let w = r * scx_num::fmath::cos(f64::from(i) * h);
            slice(w, from) * w
        };
        let inner: f64 = (1..n)
            .map(|i| at(i) * if i % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        // both halves, y above and below 0
        2.0 * h / 3.0 * (at(0) + inner + at(n))
    };
    joined(13.0, 0.0) - joined(13.0 - wall, wall)
}

/// Two bars of radius 13 and the lengths `long` starting at the origin, one along +Z and the other
/// tilted by `deg` degrees in the XZ plane, with cylinder seams turned by `seam0` and `seam1`
/// degrees; the faces at their far ends; and the volume of the shell by the inward wall `wall`
/// with all of those open, as the Boolean of the bars and the smaller ones makes it, which is held
/// to [`hollow_y`].
fn overlapping_bars(
    deg: f64,
    [seam0, seam1]: [f64; 2],
    long: [f64; 2],
    wall: f64,
    cx: &mut Cx<'_>,
) -> (Brep, Vec<FaceId>, f64) {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::fmath;
    let rad = deg.to_radians();
    let (s, c) = fmath::sin_cos(rad);
    let a1 = Vec3::new(s, 0.0, c);
    let u1 = Vec3::new(c, 0.0, -s);
    let v1 = Vec3::Y;
    let turned = |axis: Vec3, x: Vec3, y: Vec3, at: Point3, turn_deg: f64| {
        let (ts, tc) = fmath::sin_cos(turn_deg.to_radians());
        Frame::new(at, axis, x * tc + y * ts).unwrap()
    };
    let f0 = turned(Vec3::Z, Vec3::X, Vec3::Y, Point3::ORIGIN, seam0);
    let f1 = turned(a1, u1, v1, Point3::ORIGIN, seam1);
    let b0 = scx_make::cylinder(&f0, mm(13.0), mm(long[0]), cx)
        .unwrap()
        .body;
    let b1 = scx_make::cylinder(&f1, mm(13.0), mm(long[1]), cx)
        .unwrap()
        .body;
    let joined = boolean(&b0, &b1, BooleanOp::Union, cx).unwrap().body;

    let r_in = 13.0 - wall;
    let c0 = scx_make::cylinder(
        &turned(Vec3::Z, Vec3::X, Vec3::Y, Point3::new(0.0, 0.0, wall), 0.0),
        mm(r_in),
        mm(long[0] - wall),
        cx,
    )
    .unwrap()
    .body;
    let c1 = scx_make::cylinder(
        &turned(a1, u1, v1, Point3::new(wall * s, 0.0, wall * c), 0.0),
        mm(r_in),
        mm(long[1] - wall),
        cx,
    )
    .unwrap()
    .body;
    let cavity = boolean(&c0, &c1, BooleanOp::Union, cx).unwrap().body;
    let truth = vol(&boolean(&joined, &cavity, BooleanOp::Subtract, cx)
        .unwrap()
        .body);

    let want = hollow_y(deg, wall, long);
    assert!(
        (truth - want).abs() < 1e-8 * want,
        "{deg} degrees, wall {wall}: the Boolean {truth}, by slices {want}"
    );

    let mut far = Vec::new();
    for f in joined.faces() {
        if let scx_surface::Surface::Plane(p) = f.surface() {
            let n = Vec3::from(p.frame().z());
            let o = p.frame().origin();
            let end0 = n.cross(Vec3::Z).length() < 1e-6 && (o.z - long[0]).abs() < 1e-4;
            let end1 = n.cross(a1).length() < 1e-6 && (o.to_vec().dot(a1) - long[1]).abs() < 1e-4;
            if end0 || end1 {
                far.push(f.id());
            }
        }
    }
    (joined, far, truth)
}

/// Issue #905: two joined bars shelled inward with all far-end faces open build across the
/// full overlap range including 16°–18.4°, where the outer bars still overlap at the far end
/// while the inner offset bores separate below it.
#[test]
fn overlapping_bars_shell_inward_across_overlap_angles() {
    use scx_brep::op::Proofs;
    for &(deg, wall, expect_sealed) in &[
        (5.0, 2.0, false),
        (12.7, 0.5, false),
        (12.7, 2.0, false),
        (15.0, 2.0, false),
        (15.6, 2.0, false),
        (15.7, 2.0, true),
        (16.0, 2.0, true),
        (17.0, 2.0, true),
        (18.0, 0.5, true),
        (18.0, 2.0, true),
        (18.4, 2.0, true),
        (18.5, 2.0, false),
        (20.0, 2.0, false),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let d = doc();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let (body, far, truth) = overlapping_bars(deg, [0.0; 2], [80.0; 2], wall, cx);
            let done = shell(&body, &far, mm(-wall), Join::Extend, cx)
                .unwrap_or_else(|e| panic!("deg={deg} wall={wall} {proofs:?}: {e:?}"));
            let chk = scx_check::check(&done.body, cx, Scope::Full).unwrap();
            assert_eq!(
                chk.class,
                Class::Solid,
                "deg={deg} wall={wall} {proofs:?}: {chk:?}"
            );
            assert!(
                chk.is_clean(),
                "deg={deg} wall={wall} {proofs:?}: {:?}",
                chk.list
            );
            let got = vol(&done.body);
            assert!(
                (got - truth).abs() <= 1e-5 * truth.abs().max(1.0),
                "deg={deg} wall={wall} {proofs:?}: {got} vs {truth}"
            );
            // each end's segment in the V, narrower than its crescent, is walled up behind
            let sealed: Vec<Entity> = done
                .report
                .warnings
                .iter()
                .filter(|w| {
                    matches!(
                        w.kind,
                        WarningKind::PickNotHonoured {
                            why: NotHonoured::ShellSealed
                        }
                    )
                })
                .map(|w| w.entity)
                .collect();
            let across = |f: FaceId| {
                let b = body.face(f).unwrap().bounding_box().unwrap();
                b.max().y - b.min().y
            };
            let segments: Vec<Entity> = far
                .iter()
                .filter(|&&f| across(f) < 25.0)
                .map(|&f| Entity::Face(f))
                .collect();
            let case = format!("deg={deg} wall={wall} {proofs:?}: {sealed:?}");
            if expect_sealed {
                assert_eq!((sealed.len(), segments.len()), (2, 2), "{case}");
                assert!(segments.iter().all(|f| sealed.contains(f)), "{case}");
            } else {
                assert!(sealed.is_empty(), "{case}");
            }
        }
    }
    // Negative control: wall thicker than the bar radius is refused.
    with_cx(|cx| {
        let (body, far, _) = overlapping_bars(17.0, [0.0; 2], [80.0; 2], 2.0, cx);
        assert!(shell(&body, &far, mm(-14.0), Join::Extend, cx).is_err());
    });
}

/// The segment of a bar's end in the V between two bars can't open, and a shell with a whole wall behind it is not built: the cavities stay up under it,
/// and each segment is said to have a wall of at least so much behind it (row PF11994; Brett, D203). By hand, in the plane of the axes: the least distance is
/// from the segment, on z = 80 from the V to the bar's rim at 13, to the rim of the other bar's cavity, 11 off its axis at 80 along it.
#[test]
fn overlapping_bars_say_how_thick_the_wall_is_behind_a_segment_at_least() {
    for deg in [15.7_f64, 16.0, 17.0, 18.0, 18.4] {
        let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
        let (x, z) = (80.0 * s - 11.0 * c, 80.0 * c + 11.0 * s);
        let want = scx_num::fmath::hypot(x - x.clamp(80.0 * (1.0 - c) / s, 13.0), z - 80.0);
        with_cx(|cx| {
            let (body, far, _) = overlapping_bars(deg, [0.0; 2], [80.0; 2], 2.0, cx);
            let done = shell(&body, &far, mm(-2.0), Join::Extend, cx).unwrap();
            let shut = |f: Entity| {
                done.report
                    .warnings
                    .iter()
                    .any(|w| w.entity == f && matches!(w.kind, WarningKind::PickNotHonoured { .. }))
            };
            let mut told = 0;
            for w in &done.report.warnings {
                if let WarningKind::ThinBehindPick { at_least, asked } = w.kind {
                    let least = at_least.unwrap().mm();
                    assert!(
                        least <= want + 1e-9 && least > want - 1e-5,
                        "{deg}: {least} for {want}"
                    );
                    assert!(
                        (asked.mm() - 2.0).abs() < 1e-12 && shut(w.entity),
                        "{deg}: {w:?}"
                    );
                    told += 1;
                }
            }
            assert_eq!(told, 2, "{deg}: {:?}", done.report.warnings);
        });
    }
}

/// The same bars on just the work they take, and on less, down to one unit: at both angles the search for the wall behind the second segment
/// has a bound in hand before it ends.
#[test]
fn overlapping_bars_say_how_thick_the_wall_is_only_where_the_look_is_paid_in_full() {
    for deg in [17.0, 17.25] {
        let (body, far, _) = with_cx(|cx| overlapping_bars(deg, [0.0; 2], [80.0; 2], 2.0, cx));
        crate::shell_covered_pick::only_paid_in_full(&body, &far);
    }
}

/// A shell only the last route builds, with less and less work allowed: it is built, or it says that
/// its budget is spent, and never that the shape is refused.
#[test]
fn overlapping_bars_out_of_budget_say_so() {
    use scx_num::error::ErrorKind;
    let (body, far, want) = with_cx(|cx| overlapping_bars(17.0, [0.0; 2], [80.0; 2], 2.0, cx));
    let (mut built, mut spent) = (0, 0);
    // and with little less than all it takes, which ends while the walls behind the segments are measured
    let mut p = PlainCx::new();
    let whole = shell(&body, &far, mm(-2.0), Join::Extend, &mut p.cx(&doc())).unwrap();
    let whole = whole.report.work;
    let near = [0, 1, 10, 100, 250, 1000, 3000, 6000, 9000, 11_000].map(|less| whole - less);
    for limit in (0..28).map(|power| 1_u64 << power).chain(near) {
        let mut p = PlainCx::with_budget(limit);
        match shell(&body, &far, mm(-2.0), Join::Extend, &mut p.cx(&doc())) {
            Ok(done) => {
                let got = vol(&done.body);
                assert!((got - want).abs() < 1e-8 * want, "{limit}: {got} vs {want}");
                assert!(limit >= whole && done.report.work <= limit, "{limit}");
                assert_eq!(p.cx(&doc()).scratch.overruns(), 0, "{limit}");
                built += 1;
            }
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
                spent += 1;
            }
        }
    }
    assert!(built > 0 && spent > 0, "{built} built, {spent} spent");
}

/// Bars of different lengths, whose ends lie in planes at their own heights, and the open faces
/// named in either order. Below about 16 degrees another route shells these, not held here.
#[test]
fn overlapping_bars_of_two_lengths_shell_in_either_order() {
    for deg in [16.0, 17.0, 18.0, 20.0] {
        for long in [[80.0, 83.0], [83.0, 80.0], [80.0, 81.0], [80.0, 100.0]] {
            with_cx(|cx| {
                let (body, mut far, want) = overlapping_bars(deg, [0.0; 2], long, 2.0, cx);
                for _ in 0..2 {
                    far.reverse();
                    let case = format!("{deg} degrees, {long:?}, open {far:?}");
                    let done = shell(&body, &far, mm(-2.0), Join::Extend, cx)
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    let chk = scx_check::check(&done.body, cx, Scope::Full).unwrap();
                    assert_eq!(chk.class, Class::Solid, "{case}");
                    assert!(chk.is_clean(), "{case}: {:?}", chk.list);
                    let got = vol(&done.body);
                    assert!((got - want).abs() < 1e-8 * want, "{case}: {got} vs {want}");
                }
            });
        }
    }
}

/// Issue #905 seam invariance and rigid-motion invariance at 17° (inside the 16°–18.4° range)
/// plus a three-bar overlapping join exercising multi-term minimal vertex covers.
#[test]
fn overlapping_bars_shell_inward_for_seams_and_far_from_origin_and_three_are_refused() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::fmath;
    // Seam placements on both cylinders at 17°.
    let truth = with_cx(|cx| overlapping_bars(17.0, [0.0; 2], [80.0; 2], 2.0, cx).2);
    for (s0, s1) in [(0.0, 0.0), (35.0, 0.0), (90.0, 45.0), (180.0, 180.0)] {
        with_cx(|cx| {
            let (body, far, _) = overlapping_bars(17.0, [s0, s1], [80.0; 2], 2.0, cx);
            let done = shell(&body, &far, mm(-2.0), Join::Extend, cx)
                .unwrap_or_else(|e| panic!("seams ({s0},{s1}): {e:?}"));
            let chk = scx_check::check(&done.body, cx, Scope::Full).unwrap();
            assert_eq!(chk.class, Class::Solid);
            assert!(chk.is_clean(), "seams ({s0},{s1}): {:?}", chk.list);
            let got = vol(&done.body);
            assert!(
                (got - truth).abs() <= 1e-5 * truth,
                "seams ({s0},{s1}): {got} vs {truth}"
            );
        });
    }
    // Rotated and translated far from the origin.
    with_cx(|cx| {
        let (body, far, _) = overlapping_bars(17.0, [35.0, 90.0], [80.0; 2], 2.0, cx);
        let turn =
            scx_num::math::Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
        let xf = scx_num::math::Affine::translation(Vec3::new(1000.0, -2000.0, 500.0)) * turn;
        let moved = scx_testkit::relations::moved(
            &body,
            &scx_testkit::relations::Map {
                name: "far",
                affine: xf,
                scale: 1.0,
            },
        )
        .unwrap();
        let inv = xf.inverse().unwrap();
        let (s, c) = fmath::sin_cos(17.0_f64.to_radians());
        let a1 = Vec3::new(s, 0.0, c);
        let moved_far: Vec<FaceId> = moved
            .faces()
            .filter(|f| {
                let scx_surface::Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let o = inv.apply(p.frame().origin());
                let n = inv.apply_vec(Vec3::from(p.frame().z()));
                (n.cross(Vec3::Z).length() < 1e-5 && (o.z - 80.0).abs() < 1e-3)
                    || (n.cross(a1).length() < 1e-5 && (o.to_vec().dot(a1) - 80.0).abs() < 1e-3)
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(moved_far.len(), far.len());
        let done = shell(&moved, &moved_far, mm(-2.0), Join::Extend, cx).unwrap();
        let chk = scx_check::check(&done.body, cx, Scope::Full).unwrap();
        assert_eq!(chk.class, Class::Solid);
        assert!(chk.is_clean(), "far: {:?}", chk.list);
        assert!((vol(&done.body) - truth).abs() <= 1e-4 * truth);
    });
    // Three overlapping bars meeting at the origin (17° tilt in XZ and YZ).
    with_cx(|cx| {
        let (s, c) = fmath::sin_cos(17.0_f64.to_radians());
        let axes = [
            (Vec3::Z, Vec3::X),
            (Vec3::new(s, 0.0, c), Vec3::new(c, 0.0, -s)),
            (Vec3::new(0.0, s, c), Vec3::new(1.0, 0.0, 0.0)),
        ];
        let bar = |r: f64, start: f64, len: f64, (a, x): (Vec3, Vec3), cx: &mut Cx<'_>| {
            let f = Frame::new(Point3::ORIGIN + a * start, a, x).unwrap();
            scx_make::cylinder(&f, mm(r), mm(len), cx).unwrap().body
        };
        let b0 = bar(13.0, 0.0, 80.0, axes[0], cx);
        let b1 = bar(13.0, 0.0, 80.0, axes[1], cx);
        let b2 = bar(13.0, 0.0, 80.0, axes[2], cx);
        let j01 = boolean(&b0, &b1, BooleanOp::Union, cx).unwrap().body;
        let joined = boolean(&j01, &b2, BooleanOp::Union, cx).unwrap().body;
        let far3: Vec<FaceId> = joined
            .faces()
            .filter(|f| {
                let scx_surface::Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let n = Vec3::from(p.frame().z());
                let o = p.frame().origin().to_vec();
                axes.iter()
                    .any(|&(a, _)| n.cross(a).length() < 1e-6 && (o.dot(a) - 80.0).abs() < 1e-4)
            })
            .map(scx_brep::Face::id)
            .collect();
        // Three terms: the reading by terms is shown to leave nothing out for two only.
        assert!(shell(&joined, &far3, mm(-2.0), Join::Extend, cx).is_err());
    });
}
