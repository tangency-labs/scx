// Written for solidcorex. Apache-2.0.
//! The pin's offset, shell and draft changes between 6fc7c8262c and 0711cd35e3 (row PF7214):
//! SolidCraft #34154 (shells open at a dome split into several faces), #35912 (a thin
//! cavity in a cylinder away from the origin), #35270 (a draft of walls whose corner or ledge
//! was drawn in the profile), #36928 (the end of a prism whose rounds meet at a blunt edge) and
//! #36806 (a plate's top beside two close bosses); #34118 is in `ball_strip.rs`. Each on the pin's own cases, against its closed forms.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, asin, cos, hypot, sin, tan};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::{Join, OffsetError, draft_faces, offset_faces, shell};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

const DEG: f64 = PI / 180.0;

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

fn sphere(f: &Frame, r: f64) -> Brep {
    with_cx(|cx| scx_make::sphere(f, mm(r), cx)).unwrap().body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The cylinder r 5, 10 high, under the half ball r 5.
fn capsule(seam: f64) -> Brep {
    op(
        &cylinder([0.0; 3], 5.0, 10.0, seam),
        &sphere(&about([0.0, 0.0, 10.0], seam), 5.0),
        BooleanOp::Union,
    )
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

fn moved(b: &Brep, faces: &[FaceId], d: f64) -> Result<Brep, OffsetError> {
    let asks: Vec<_> = faces.iter().map(|&f| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).map(|d| d.body)
}

/// The region of `segs` extruded over `z0..z1` along `f`'s z.
fn extruded(segs: Vec<Segment>, f: &Frame, z0: f64, z1: f64) -> Brep {
    let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    with_cx(|cx| scx_make::extrude(&region, f, scx_make::Span::new(mm(z0), mm(z1)), cx))
        .unwrap()
        .body
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

// ---- #34154: open faces split on one surface ---------------------------------------------

/// The volume of the capsule's shell by `t` open at its dome: the side's offset r 5 - t meets
/// the dome's sphere `h = sqrt(25 - (5 - t)^2)` above the dome's base.
fn capsule_shell(t: f64) -> f64 {
    let r = 5.0 - t;
    let h = (25.0 - r * r).sqrt();
    let cap = 5.0 - h;
    1000.0 * PI / 3.0 - PI * r * r * (10.0 - t + h) - PI * cap * cap * (15.0 - cap) / 3.0
}

/// The pin's `a_capsule_open_at_a_split_dome_keeps_the_dome_up_to_the_inner_wall`: the wall's rim
/// is where the whole dome's is, and what is left of the dome keeps its split (row PF7489).
#[test]
fn a_capsule_open_at_a_dome_split_any_way_opens_as_one_does() {
    let flat = |z: f64| ([0.0, 0.0, z], [0.0, 0.0, 1.0]);
    let halves = ([0.3, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let mut table = Table::default();
    // the splits, and the faces the dome is then, and those left of it, for a wall of 1: the rim
    // stands at z 13
    for (what, splits, pieces, left) in [
        ("just past the crossing", vec![flat(13.1)], 2, 1),
        ("twice", vec![flat(11.0), flat(12.5)], 3, 3),
        ("on both sides", vec![flat(14.0), flat(12.0)], 3, 2),
        ("leaning", vec![([0.0, 0.0, 12.5], [-0.3, 0.0, 1.0])], 2, 2),
        ("halves", vec![halves], 2, 2),
        ("halves, then across", vec![halves, flat(12.5)], 4, 4),
        ("across, then halves", vec![flat(12.5), halves], 4, 4),
        (
            "across at both ends of the wall",
            vec![halves, flat(13.0)],
            4,
            2,
        ),
        (
            "quarters",
            vec![halves, ([0.0, 0.2, 0.0], [0.0, 1.0, 0.0])],
            4,
            4,
        ),
    ] {
        for seam in SEAMS {
            for t in [1.0, 2.0] {
                let b = splits
                    .iter()
                    .fold(capsule(seam), |b, (p, n)| split(&b, &domes(&b), *p, *n));
                assert!(domes(&b).len() >= pieces, "{what}");
                let made = shelled(&b, &domes(&b), t);
                let what = format!("{what}, wall {t}, seam {seam}");
                // a sphere's seam can split a piece once more
                if let Ok(made) = &made
                    && t == 1.0
                    && domes(made).len() < left
                {
                    let kept = domes(made).len();
                    table
                        .0
                        .push(format!("{what}: {kept} faces left of the dome"));
                }
                table.case(&what, &made, capsule_shell(t), None);
            }
        }
    }
    table.done();
}

/// The pin's `a_split_dome_with_a_pole_beside_its_rim_shells_like_the_whole_one`: the ball
/// turned 70 degrees, its pole 1.7 from the dome's base, the dome split across and upright.
#[test]
fn a_split_dome_with_a_pole_beside_its_rim_opens_as_one_does() {
    let (s, c) = (sin(70.0 * DEG), cos(70.0 * DEG));
    let ball = sphere(&frame([0.0, 0.0, 10.0], [0.0, -s, c], [1.0, 0.0, 0.0]), 5.0);
    let b = op(&cylinder([0.0; 3], 5.0, 10.0, 0.0), &ball, BooleanOp::Union);
    let mut table = Table::default();
    table.case("whole", &shelled(&b, &domes(&b), 1.0), 124.0 * PI, None);
    let b = split(&b, &domes(&b), [0.0, 0.0, 12.0], [0.0, 0.0, 1.0]);
    let b = split(&b, &domes(&b), [0.7, 0.0, 0.0], [1.0, 0.0, 0.0]);
    assert!(domes(&b).len() >= 4);
    table.case("split", &shelled(&b, &domes(&b), 1.0), 124.0 * PI, None);
    table.done();
}

// ---- #37405: a dome split through its axis, its pieces picked in any order --------------

/// The pin's `a_dome_split_through_its_axis_shells_the_same_in_any_pick_order`: a cylinder of
/// radius 4 and height 10 under a half ball, split upright through the axis at 30 and 45 degrees
/// (also along the ball's own seam and square to it), shelled 2 inward and open at the dome. The
/// inner side of the wall meets the ball `sqrt 12` over the edge: `pi (128 + 16 sqrt 3)`.
#[test]
fn a_dome_split_through_its_axis_opens_the_same_in_any_pick_order() {
    let want = PI * (128.0 + 16.0 * 3.0_f64.sqrt());
    let mut table = Table::default();
    for degrees in [0.0, 30.0, 45.0, 90.0] {
        let (s, c) = (sin(degrees * DEG), cos(degrees * DEG));
        let ball = sphere(&about([0.0, 0.0, 10.0], 0.0), 4.0);
        let b = op(&cylinder([0.0; 3], 4.0, 10.0, 0.0), &ball, BooleanOp::Union);
        let b = split(&b, &domes(&b), [0.0; 3], [-s, c, 0.0]);
        let mut open = domes(&b);
        assert!(open.len() >= 2, "{degrees}");
        for first in 0..open.len() {
            let what = format!("{degrees} degrees, piece {first} first");
            table.case(&what, &shelled(&b, &open, 2.0), want, None);
            open.rotate_left(1);
        }
    }
    table.done();
}

// ---- #35912: a thin cavity in a cylinder -------------------------------------------------

/// The pin's `a_closed_cylinder_shell_keeps_a_cavity_two_tolerances_high`: r 30, 25 high,
/// shelled closed by 12.49999 keeps its cavity r 17.50001, 2e-5 high, wherever it stands. The
/// cavity is 1.9e-2 of 7.1e4 cubic millimetres, so its faces are asserted, not only the volume.
#[test]
fn a_closed_cylinder_shell_keeps_a_cavity_two_zones_high() {
    let (r, h, wall) = (30.0, 25.0, 12.49999);
    let inner = r - wall;
    let want = PI * r * r * h - PI * inner * inner * 0.00002;
    let mut table = Table::default();
    for o in [[0.0; 3], [100.0, -70.0, 30.0], [1.0e5, -2.0e5, 5.0e4]] {
        for seam in SEAMS {
            let what = format!("at {o:?}, seam {seam}");
            let made = shelled(&cylinder(o, r, h, seam), &[], wall);
            table.case(&what, &made, want, Some(6));
            let Ok(made) = made else { continue };
            for z in [0.0, h, wall, h - wall] {
                if flat(&made, [o[0], o[1], o[2] + z], [0.0, 0.0, 1.0]).is_empty() {
                    table.0.push(format!("{what}: no cap at {z}"));
                }
            }
        }
    }
    table.done();
}

// ---- #35270: walls whose corner was drawn in the profile ----------------------------------

/// The half x >= 0 of a 40 x 30 profile extruded from z = -10 to 10 at `at`, its corner at
/// (20, 15) rounded 3: drawn as the profile's arc, or by a blend.
fn corner_half(drawn: bool, at: [f64; 3]) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = if drawn {
        vec![
            Segment::line(p(0.0, -15.0), p(20.0, -15.0)),
            Segment::line(p(20.0, -15.0), p(20.0, 12.0)),
            Segment::arc(p(17.0, 12.0), p(20.0, 12.0), p(17.0, 15.0), Sense::Forward),
            Segment::line(p(17.0, 15.0), p(0.0, 15.0)),
            Segment::line(p(0.0, 15.0), p(0.0, -15.0)),
        ]
    } else {
        polygon(&[[0.0, -15.0], [20.0, -15.0], [20.0, 15.0], [0.0, 15.0]])
    };
    let b = extruded(segs, &about(at, 0.0), -10.0, 10.0);
    if drawn {
        return b;
    }
    rounded(&b, 3.0, |p| {
        (p.x - at[0] - 20.0).abs() < 1e-6 && (p.y - at[1] - 15.0).abs() < 1e-6
    })
    .unwrap()
}

/// The pin's `a_corner_drawn_in_the_profile_follows_its_drafted_wall_as_a_fillet_does`: the
/// walls y = +-15 and z = +-10 drafted along +x about x = n. The volumes are the pin's closed
/// forms (`CORNER_HALF_DRAFTED`): the section (30 - 2 s)(20 - 2 s), s = (x - n) tan a, less the
/// round's kite and sector over the height at its centroid.
#[test]
fn a_corner_drawn_in_the_profile_follows_its_drafted_wall() {
    let mut table = Table::default();
    for at in [[0.0; 3], [1.0e4, -2.0e4, 5.0e3]] {
        for (deg, n, want) in [
            (1.5, 0.0, 11_449.103_931_279_513),
            (1.5, 20.0, 12_494.637_980_342_884),
            (3.0, 0.0, 10_950.453_969_360_347),
            (3.0, 20.0, 13_043.185_234_292_092),
        ] {
            for drawn in [false, true] {
                let b = corner_half(drawn, at);
                let mut walls = Vec::new();
                for (q, m) in [
                    ([0.0, 15.0, 0.0], [0.0, 1.0, 0.0]),
                    ([0.0, -15.0, 0.0], [0.0, 1.0, 0.0]),
                    ([0.0, 0.0, 10.0], [0.0, 0.0, 1.0]),
                    ([0.0, 0.0, -10.0], [0.0, 0.0, 1.0]),
                ] {
                    walls.extend(flat(&b, [at[0], at[1] + q[1], at[2] + q[2]], m));
                }
                assert_eq!(walls.len(), 4);
                let neutral = Plane::new(frame(
                    [at[0] + n, at[1], at[2]],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                ));
                let pull = UnitVec3::checked(Vec3::X).unwrap();
                let made = with_cx(|cx| {
                    draft_faces(
                        &b,
                        &walls,
                        &neutral,
                        pull,
                        scx_local::DraftAngle::FromPull(deg * DEG),
                        cx,
                    )
                })
                .map(|d| d.body);
                table.case(
                    &format!("drawn {drawn}, {deg} about x = {n}, at {at:?}"),
                    &made,
                    want,
                    Some(7),
                );
            }
        }
    }
    table.done();
}

/// The pin's `a_side_drafted_past_a_ledge_drawn_in_its_profile_builds_as_past_a_cut_ledge`: the
/// 30 x 20 x 10 block less a 0.02 ledge along its top edge at x = 30, that side drafted 3
/// degrees about z = 0, past the ledge: `6000 - 1000 tan 3`.
#[test]
fn a_side_drafted_past_a_ledge_drawn_in_its_profile_takes_the_ledge_off() {
    let section = polygon(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 9.98],
        [29.98, 9.98],
        [29.98, 10.0],
        [0.0, 10.0],
    ]);
    // the profile's plane is xz (its y along z), extruded from y = 0 to 20
    let xz = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let drawn = extruded(section, &xz, -20.0, 0.0);
    let cut = op(
        &block([0.0; 3], [30.0, 20.0, 10.0]),
        &block([29.98, -1.0, 9.98], [1.0, 22.0, 1.0]),
        BooleanOp::Subtract,
    );
    let floor = Plane::new(about([0.0; 3], 0.0));
    let mut table = Table::default();
    for (what, b) in [("drawn", drawn), ("cut", cut)] {
        let side = flat(&b, [30.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        assert_eq!(side.len(), 1);
        let made = with_cx(|cx| {
            draft_faces(
                &b,
                &side,
                &floor,
                UnitVec3::Z,
                scx_local::DraftAngle::FromPull(3.0 * DEG),
                cx,
            )
        })
        .map(|d| d.body);
        table.case(what, &made, 6000.0 - 1000.0 * tan(3.0 * DEG), Some(6));
    }
    table.done();
}

// ---- #36928: large rounds that meet at a blunt edge ---------------------------------------

/// SolidCraft's `a_prism_whose_large_rounds_meet_is_offset_at_every_height`: a pentagon 7.7 from
/// its centre, its uprights rounded 6.3, past the circle that fits (6.229), so that no flat is
/// left and neighbouring rounds meet at about 1 degree; the end moved out 1. A round's centre
/// lies `c` past the axis from its corner, and its sector less the two triangles to the axis is
/// `r^2 b - c r sin b`. The outline is drawn as its five arcs: a blend of 6.3 is refused as too large
/// for the pentagon.
#[test]
fn a_prism_whose_large_rounds_meet_is_offset_at_every_height() {
    let (r, big, a) = (6.3_f64, 7.7, PI / 5.0);
    let c = r / cos(a) - big;
    let b = a - asin(c * sin(a) / r);
    let outline = 5.0 * (r * r * b - c * r * sin(b));
    let at = |t: f64, d: f64| [d * cos(t), d * sin(t)];
    // where neighbouring arcs meet: on the ray to the middle of the side between them
    let off = c * sin(a);
    let reach = (r * r - off * off).sqrt() - c * cos(a);
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let arcs: Vec<Segment> = (0..5)
        .map(|i| {
            let t = 0.3 + 2.0 * a * f64::from(i);
            Segment::arc(
                p(at(t, -c)),
                p(at(t - a, reach)),
                p(at(t + a, reach)),
                Sense::Forward,
            )
        })
        .collect();
    let mut table = Table::default();
    for h in [
        5.0, 10.0, 12.0, 20.0, 25.0, 30.0, 31.0, 35.0, 40.0, 50.0, 80.0,
    ] {
        let drawn = extruded(arcs.clone(), &about([0.0; 3], 0.0), 0.0, h);
        let top = flat(&drawn, [0.0, 0.0, h], [0.0, 0.0, 1.0]);
        for d in [1.0, -1.0] {
            let made = moved(&drawn, &top, d);
            table.case(
                &format!("{h} high, by {d}"),
                &made,
                outline * (h + d),
                Some(7),
            );
        }
    }
    table.done();
}

// ---- #36806: a plate's top beside two close bosses ----------------------------------------

/// Whether `b` is `a` moved along z: a plane facing the same way, or a cylinder or torus of the
/// same radii about the same upright axis.
fn same_part(a: &scx_brep::Face<'_>, b: &scx_brep::Face<'_>) -> bool {
    let over = |a: &Frame, b: &Frame| {
        let off = a.origin() - b.origin();
        hypot(off.x, off.y) < 1e-9
    };
    let near = |a: Length, b: Length| (a.mm() - b.mm()).abs() < 1e-9;
    match (a.surface(), b.surface()) {
        (Surface::Plane(a), Surface::Plane(b)) => {
            let turn = a.frame().z().as_vec().cross(b.frame().z().as_vec());
            turn.length() < 1e-9
        }
        (Surface::Cylinder(a), Surface::Cylinder(b)) => {
            over(a.frame(), b.frame()) && near(a.radius(), b.radius())
        }
        (Surface::Torus(a), Surface::Torus(b)) => {
            over(a.frame(), b.frame()) && near(a.major(), b.major()) && near(a.minor(), b.minor())
        }
        _ => false,
    }
}

/// SolidCraft's `a_plates_top_beside_two_close_bosses_moves_with_both_rounds`: an 80 x 80 x 20
/// plate, a boss r 8 and a boss r 3 six away, both 10 high, their feet rounded 0.9; the plate's
/// top moved with the rounds following gains the top's area outside both bosses times `d`. Every
/// face goes to one face of the result and no two to the same (`Changes::kept`, on which names
/// follow): each round, made again under a new id, to the round of its own boss.
#[test]
fn a_plates_top_beside_two_close_bosses_moves_with_both_rounds() {
    let (a, b, apart) = (8.0_f64, 3.0_f64, 6.0_f64);
    let half = |r: f64, q: f64| acos((apart * apart + r * r - q * q) / (2.0 * apart * r));
    let (u, v) = (half(a, b), half(b, a));
    let discs =
        PI * (a * a + b * b) - a * a * (u - sin(u) * cos(u)) - b * b * (v - sin(v) * cos(v));
    let mut table = Table::default();
    for at in [[0.0, 6.0], [6.0, 0.0]] {
        for seam in SEAMS {
            let plate = block([-40.0, -40.0, 0.0], [80.0, 80.0, 20.0]);
            let plate = op(
                &plate,
                &cylinder([0.0, 0.0, 20.0], a, 10.0, seam),
                BooleanOp::Union,
            );
            let plate = op(
                &plate,
                &cylinder([at[0], at[1], 20.0], b, 10.0, seam),
                BooleanOp::Union,
            );
            let body = rounded(&plate, 0.9, |q| {
                let far = q.x.abs() < 39.0 && q.y.abs() < 39.0;
                far && (q.z - 20.0).abs() < 1e-9
            })
            .unwrap();
            let (before, faces) = (vol(&body), body.faces().count());
            let top = flat(&body, [0.0, 0.0, 20.0], [0.0, 0.0, 1.0]);
            assert_eq!(top.len(), 1);
            for d in [0.5, -0.5, 2.0] {
                let what = format!("{at:?} by {d}, seam {seam}");
                let asks = [(top[0], mm(d))];
                let done = with_cx(|cx| offset_faces(&body, &asks, Join::Extend, cx));
                if let Ok(done) = &done {
                    let mut taken = BTreeSet::new();
                    for f in body.faces() {
                        let to = done.changes.faces.kept(f.id());
                        let own = to.len() == 1
                            && taken.insert(to[0])
                            && done.body.face(to[0]).is_some_and(|g| same_part(&f, &g));
                        if !own {
                            table.0.push(format!("{what}: {:?} went to {to:?}", f.id()));
                        }
                    }
                }
                let made = done.map(|d| d.body);
                table.case(&what, &made, before + d * (6400.0 - discs), Some(faces));
            }
        }
    }
    table.done();
}
