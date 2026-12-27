// Written for solidcorex. Apache-2.0.
//! Sphere faces that are the outside of their rims, as the assembler has them (the pin's
//! `assembly_tests.rs`, #34324).

use core::f64::consts::{PI, TAU};
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{Document, EdgeId};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface};

use super::super::{Work, poles};
use crate::assemble::{Assembler, BoundSpec, Corner, EdgeSpec, FaceSpec, ShellSpec};
use crate::import::{BuildError, Note, Waits};
use crate::{ProvedTo, ShellRole, SolidOrSheet, Uncertainty};

const O: Point3 = Point3::new(0.0, 0.0, 0.0);

pub(in crate::assemble::seam) fn assembler(doc: &Document) -> Assembler<'_> {
    let shell = ShellSpec {
        entity: 1,
        role: ShellRole::Outer,
        reversed: false,
    };
    Assembler::new(
        doc,
        SolidOrSheet::Solid,
        Uncertainty::Stated(1e-6),
        ProvedTo::Document,
        vec![shell],
        None,
    )
}

/// The edge `key` on `curve` from `start` to `end`, run the curve's way.
pub(in crate::assemble::seam) fn edge(
    asm: &mut Assembler<'_>,
    key: u64,
    curve: Curve,
    [start, end]: [Corner; 2],
) -> EdgeId {
    let spec = EdgeSpec {
        entity: key,
        curve_entity: key + 1000,
        curve,
        start,
        end,
        same_sense: true,
    };
    let (e, s) = asm
        .add_edge(spec, &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    assert_eq!(s, Sense::Forward);
    e
}

pub(in crate::assemble::seam) fn circle(frame: Frame, r: f64) -> Curve {
    Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
}

/// The straight line from `a` towards `b`.
fn line(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::new(a, b - a).unwrap())
}

/// A face on `surface` bounded by `loops`, each a list of edges and whether it runs them their
/// own way, none marked as the outer one.
pub(in crate::assemble::seam) fn face(
    asm: &mut Assembler<'_>,
    entity: u64,
    surface: Surface,
    natural: bool,
    loops: Vec<Vec<(EdgeId, bool)>>,
) {
    let bounds = loops
        .into_iter()
        .map(|l| BoundSpec {
            uses: l
                .into_iter()
                .map(|(e, along)| {
                    let way = if along {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    (e, way)
                })
                .collect(),
            outer: false,
            pcurves: Vec::new(),
        })
        .collect();
    asm.add_face(FaceSpec {
        entity,
        shell: 0,
        surface,
        natural,
        bounds,
        points: Vec::new(),
    });
}

/// The sphere of radius 5 about the origin, its axis `z`.
fn ball(z: Vec3, x: Vec3) -> Surface {
    let frame = Frame::new(O, z, x).unwrap();
    Surface::Sphere(Sphere::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap())
}

/// Runs the seam pass on the first face alone, the sphere's, once what is beside it is read.
fn seam_first(asm: &mut Assembler<'_>, case: &str) {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = Work::new(&mut budget, &stop);
    asm.read_neighbours(BTreeMap::default(), &mut work).unwrap();
    asm.seam_face(0, &mut work)
        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
}

/// The way to the upper pole of the first face's sphere.
fn upper_pole(asm: &Assembler<'_>) -> Vec3 {
    let [_, north] = poles(&asm.faces[0].surface)[..] else {
        panic!("{:?}", asm.faces[0].surface)
    };
    (north.point - O) * (1.0 / 5.0)
}

/// SolidCraft's
/// `assembly_tests.rs::a_sphere_face_between_rims_alone_is_the_sphere_less_their_patches`: a
/// sphere face bounded by two rims or more, and by nothing else, is the sphere less what they
/// enclose where each has the others on its left, whatever lies beside it: its sphere is turned
/// to have its axis through the first rim, and the seam joins that to the lower pole, or to the
/// rim round it. Left as read are a rim alone with nothing beside it (it bounds both sides
/// alike), a rim that runs anticlockwise, and one inside another's patch: the zone between the
/// two, its outer rim the wrong way round.
#[test]
fn a_sphere_face_between_rims_alone_is_the_sphere_less_their_patches() {
    let unit = |x: f64, y: f64, z: f64| {
        let v = Vec3::new(x, y, z);
        v * (1.0 / v.length())
    };
    // Each rim about its direction, that far from the centre, and whether it runs clockwise.
    let ball_between = |asm: &mut Assembler<'_>, rims: &[(Vec3, f64, bool)]| {
        let mut loops = Vec::new();
        for (k, &(d, h, hole)) in (10..).zip(rims) {
            let hint = if d.x.abs() < 0.5 { Vec3::X } else { Vec3::Z };
            let frame = Frame::new(O + d * h, d, hint).unwrap();
            let r = (25.0 - h * h).sqrt();
            let v = asm
                .add_vertex(k, frame.origin() + frame.x().as_vec() * r)
                .unwrap();
            loops.push(vec![(edge(asm, k, circle(frame, r), [v, v]), !hole)]);
        }
        face(asm, 1, ball(Vec3::Z, Vec3::X), true, loops);
    };
    let (y, left, down) = (Vec3::Y, -Vec3::X, -Vec3::Y);
    // Three directions square to each other, +z outside each one's rim at 4.4 (28.4 degrees).
    let (a, b, c) = (
        unit(1.0, 1.0, 1.0),
        unit(1.0, -1.0, 0.0),
        unit(1.0, 1.0, -2.0),
    );
    // Each with the loops left once the seam has joined the first rim to the lower pole, or to
    // the rim round it.
    for (case, rims, kept) in [
        ("two rims", vec![(y, 4.0, true), (left, 4.0, true)], 2),
        (
            "two rims, the second round the first one's axis",
            vec![(unit(0.1, 1.0, 0.0), 4.0, true), (down, 3.5, true)],
            1,
        ),
        (
            "six rims",
            [a, b, c, -a, -b, -c].map(|d| (d, 4.4, true)).to_vec(),
            5,
        ),
    ] {
        let doc = Document::default();
        let mut asm = assembler(&doc);
        ball_between(&mut asm, &rims);
        seam_first(&mut asm, case);
        let up = upper_pole(&asm);
        assert!((up - rims[0].0).length() < 1e-12, "{case}: {up:?}");
        assert_eq!(asm.faces[0].loops.len(), kept, "{case}");
        assert!(asm.notes.is_empty(), "{case}: {:?}", asm.notes);
    }
    for (case, rims) in [
        ("one rim", vec![(y, 4.0, true)]),
        (
            "a rim that runs the other way",
            vec![(y, 4.0, true), (left, 4.0, false)],
        ),
        (
            "a rim in another's patch",
            vec![(y, 1.0, true), (unit(0.0, 1.0, 0.3), 4.5, true)],
        ),
        (
            "a rim in another's patch, the other way",
            vec![(y, 1.0, false), (unit(0.0, 1.0, 0.3), 4.5, true)],
        ),
    ] {
        let doc = Document::default();
        let mut asm = assembler(&doc);
        ball_between(&mut asm, &rims);
        let before = asm.faces[0].loops.clone();
        seam_first(&mut asm, case);
        assert_eq!(asm.faces[0].loops, before, "{case}: left as read");
        let up = upper_pole(&asm);
        assert!((up - Vec3::Z).length() < 1e-12, "{case}: {up:?}");
    }
}

/// A sphere face's one rim, at y = 4 on the sphere of radius 5, with the cap beyond it on a
/// sphere of its own: the cap says the rim is the right way round where the two faces look the
/// same way, out of the ball. That is the surface's normal and the face's flag together: both
/// turned it is the same cap, either alone turned it looks inwards and says nothing. And the
/// cap's sphere is the face's where their centres' distance and their radii's difference are
/// within the allowance together.
#[test]
fn a_cap_beside_a_rim_settles_it_where_it_looks_the_same_way() {
    let (f, r) = (Sense::Forward, Sense::Reversed);
    // The cap's sphere's sense, its flag, and how far its centre and its radius are off, in
    // allowances.
    for (sense, natural, [moved, grown], settled) in [
        (f, true, [0.0, 0.0], true),
        (r, false, [0.0, 0.0], true),
        (r, true, [0.0, 0.0], false),
        (f, false, [0.0, 0.0], false),
        (f, true, [0.4, 0.4], true),
        (f, true, [0.4, -0.4], true),
        (f, true, [0.6, 0.6], false),
        (f, true, [0.6, -0.6], false),
    ] {
        let case = format!("{sense:?} {natural} {moved} {grown}");
        let doc = Document::default();
        let mut asm = assembler(&doc);
        let reach = asm.allowance();
        let frame = Frame::new(O + Vec3::Y * 4.0, Vec3::Y, Vec3::X).unwrap();
        let v = asm.add_vertex(10, Point3::new(3.0, 4.0, 0.0)).unwrap();
        let rim = edge(&mut asm, 10, circle(frame, 3.0), [v, v]);
        face(
            &mut asm,
            1,
            ball(Vec3::Z, Vec3::X),
            true,
            vec![vec![(rim, false)]],
        );
        let own = Frame::new(O + Vec3::X * (moved * reach), Vec3::Z, Vec3::X).unwrap();
        let cap = Sphere::new(own, Length::from_mm(5.0 + grown * reach), sense).unwrap();
        face(
            &mut asm,
            2,
            Surface::Sphere(cap),
            natural,
            vec![vec![(rim, true)]],
        );
        let before = asm.faces[0].loops.clone();
        seam_first(&mut asm, &case);
        let up = upper_pole(&asm);
        let want = if settled { Vec3::Y } else { Vec3::Z };
        assert!((up - want).length() < 1e-12, "{case}: {up:?}");
        assert_eq!(asm.faces[0].loops != before, settled, "{case}");
        assert!(asm.notes.is_empty(), "{case}: {:?}", asm.notes);
    }
}

/// A face's rim is turned once, whatever asks for it again: so no pass that turns a rim and reads
/// the face anew can go on for ever.
#[test]
fn a_rim_is_turned_once() {
    let doc = Document::default();
    let mut asm = assembler(&doc);
    let frame = Frame::new(O + Vec3::Y * 4.0, Vec3::Y, Vec3::X).unwrap();
    let v = asm.add_vertex(10, Point3::new(3.0, 4.0, 0.0)).unwrap();
    let rim = edge(&mut asm, 10, circle(frame, 3.0), [v, v]);
    let surface = ball(Vec3::Z, Vec3::X);
    face(&mut asm, 1, surface, true, vec![vec![(rim, false)]]);
    let before = asm.faces[0].loops.clone();
    assert!(asm.turn_rim(0));
    let turned = asm.faces[0].loops.clone();
    assert_ne!(turned, before);
    assert!(!asm.turn_rim(0));
    assert_eq!(asm.faces[0].loops, turned);
    assert_eq!(asm.notes, [Note::TurnedFace { face: 1 }]);
}

/// The faces beside the sphere's, each its bounds, each its edges by number, minus for an edge
/// run backwards.
type Walls<'a> = &'a [&'a [&'a [i64]]];

/// Its name, whether the circles are written in halves, the walls' surface, the radius at x = 0,
/// whether the walls face the surface's natural way, the walls, and what it comes to.
type Case<'a> = (&'a str, bool, Surface, f64, bool, Walls<'a>, Comes);

/// What the sphere's face comes to beside a wall.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Comes {
    /// The sphere less the rim's patch, its upper pole in the rim.
    Outside,
    /// The rim's patch: the wall is right and says the rim is written backwards.
    Turned,
    /// As read.
    Read,
}

/// SolidCraft's
/// `assembly_tests.rs::a_wall_the_right_way_round_settles_the_rim_of_the_sphere_face_beside_it`:
/// the face beside a sphere face's one rim settles the rim's way round where its own loops prove
/// to run the right way round. The sphere of radius 5 has a rim at x = 4, radius 3, clockwise
/// about its outward normal: the edge of a hole bored along x. The hole's wall is a cylinder or a
/// cone facing its axis, down to a circle at x = 0 or to a tip at x = 1. About a wall's natural
/// normal, away from its axis, the circle at the lower end runs anticlockwise about +x and the
/// rim clockwise; a seam line joins them in one loop or is not written. Rulings may also cut the
/// wall in two, and the seam line may be a bound of its own. A flat with the rim for a hole in it
/// (a ball on a plate) has it clockwise.
///
/// Nothing is settled, and the face is left as read, by a wall that has both circles the wrong
/// way round, or only the rim, and by a flat whose outline is right but whose hole is not. A
/// right wall that runs the rim the same way as the sphere's face does has the rim turned, which
/// the pin does in a pass after the one its test runs.
#[test]
fn a_wall_the_right_way_round_settles_the_rim_of_the_sphere_face_beside_it() {
    // Angles about +x from +y.
    let round = |h: f64| Frame::new(Point3::new(h, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let cylinder =
        Surface::Cylinder(Cylinder::new(round(0.0), Length::from_mm(3.0), Sense::Forward).unwrap());
    let cone = |at: f64, r: f64| {
        let half = fmath::atan2(3.0 - r, 4.0 - at);
        Surface::Cone(Cone::new(round(at), Length::from_mm(r), half, Sense::Forward).unwrap())
    };
    let flat = Surface::Plane(Plane::new(round(4.0)));
    // The sphere's face, its rim in one edge or two, and the walls, whose bounds are written as
    // the edges' numbers: 1 the rim (and 2, its second half), 3 the circle of radius `r` at x = 0
    // (and 4), 5 the line from it to the rim at +y, 6 the one at -y, 7 the line from the tip to
    // the rim, 8 an outline round the rim; minus for an edge run backwards.
    let build = |asm: &mut Assembler<'_>,
                 halves: bool,
                 surface: &Surface,
                 r: f64,
                 natural: bool,
                 walls: Walls<'_>| {
        let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let mut corner = |k: u64, p: Point3| asm.add_vertex(k, p).unwrap();
        let top = [corner(21, at(4.0, 3.0)), corner(22, at(4.0, -3.0))];
        let low = [corner(23, at(0.0, r)), corner(24, at(0.0, -r))];
        let (tip, out) = (corner(25, at(1.0, 0.0)), corner(26, at(4.0, 7.0)));
        let mut edges: BTreeMap<i64, EdgeId> = BTreeMap::new();
        let mut add = |k: i64, curve: Curve, ends: [Corner; 2]| {
            edges.insert(k, edge(asm, k.unsigned_abs(), curve, ends));
        };
        for (k, h, radius, [a, b]) in [(1, 4.0, 3.0, top), (3, 0.0, r, low)] {
            if halves {
                add(k, circle(round(h), radius), [a, b]);
                add(k + 1, circle(round(h), radius), [b, a]);
            } else {
                add(k, circle(round(h), radius), [a, a]);
            }
        }
        add(5, line(at(0.0, r), at(4.0, 3.0)), [low[0], top[0]]);
        add(6, line(at(0.0, -r), at(4.0, -3.0)), [low[1], top[1]]);
        add(7, line(at(1.0, 0.0), at(4.0, 3.0)), [tip, top[0]]);
        add(8, circle(round(4.0), 7.0), [out, out]);
        let uses = |l: &[i64]| -> Vec<(EdgeId, bool)> {
            l.iter().map(|k| (edges[&k.abs()], *k > 0)).collect()
        };
        let rim: &[i64] = if halves { &[-2, -1] } else { &[-1] };
        face(asm, 1, ball(Vec3::Z, Vec3::X), true, vec![uses(rim)]);
        for loops in walls {
            // Written about the surface's natural normal; a bound runs about the face's own.
            let loops = loops
                .iter()
                .map(|l| {
                    let mut l: Vec<(EdgeId, bool)> = uses(l);
                    if !natural {
                        l.reverse();
                        for u in &mut l {
                            u.1 = !u.1;
                        }
                    }
                    l
                })
                .collect();
            face(asm, 2, surface.clone(), natural, loops);
        }
    };
    let cases: [Case<'_>; 16] = [
        (
            "a cylinder between its rims",
            false,
            cylinder.clone(),
            3.0,
            false,
            &[&[&[-1], &[3]]],
            Comes::Outside,
        ),
        (
            "a cylinder with its seam",
            false,
            cylinder.clone(),
            3.0,
            false,
            &[&[&[3, 5, -1, -5]]],
            Comes::Outside,
        ),
        (
            "a cylinder with its seam a bound of its own",
            false,
            cylinder.clone(),
            3.0,
            false,
            &[&[&[-1], &[3], &[5, -5]]],
            Comes::Outside,
        ),
        (
            "a cylinder in two halves",
            true,
            cylinder.clone(),
            3.0,
            false,
            &[&[&[3, 6, -1, -5]], &[&[4, 5, -2, -6]]],
            Comes::Outside,
        ),
        (
            "a narrowing cone between its rims",
            false,
            cone(0.0, 1.0),
            1.0,
            false,
            &[&[&[3], &[-1]]],
            Comes::Outside,
        ),
        (
            "a narrowing cone with its seam",
            false,
            cone(0.0, 1.0),
            1.0,
            false,
            &[&[&[3, 5, -1, -5]]],
            Comes::Outside,
        ),
        (
            "a cone to its tip",
            false,
            cone(1.0, 0.0),
            1.0,
            false,
            &[&[&[-1]]],
            Comes::Outside,
        ),
        (
            "a cone to its tip with its seam",
            false,
            cone(1.0, 0.0),
            1.0,
            false,
            &[&[&[-1, -7, 7]]],
            Comes::Outside,
        ),
        (
            "a flat with the rim a hole in it",
            false,
            flat.clone(),
            1.0,
            false,
            &[&[&[8], &[-1]]],
            Comes::Outside,
        ),
        (
            "a cylinder that runs the rim with the sphere",
            false,
            cylinder.clone(),
            3.0,
            true,
            &[&[&[-1], &[3]]],
            Comes::Turned,
        ),
        (
            "a cylinder the wrong way round",
            false,
            cylinder.clone(),
            3.0,
            true,
            &[&[&[1], &[-3]]],
            Comes::Read,
        ),
        (
            "a cylinder with its seam, the wrong way round",
            false,
            cylinder.clone(),
            3.0,
            true,
            &[&[&[5, 1, -5, -3]]],
            Comes::Read,
        ),
        (
            "a cylinder in two halves, the wrong way round",
            true,
            cylinder.clone(),
            3.0,
            true,
            &[&[&[5, 1, -6, -3]], &[&[6, 2, -5, -4]]],
            Comes::Read,
        ),
        (
            "a cylinder with its rim the wrong way round",
            false,
            cylinder,
            3.0,
            true,
            &[&[&[1], &[3]]],
            Comes::Read,
        ),
        (
            "a cone to its tip, the wrong way round",
            false,
            cone(1.0, 0.0),
            1.0,
            true,
            &[&[&[1]]],
            Comes::Read,
        ),
        (
            "a flat with its hole the wrong way round",
            false,
            flat,
            1.0,
            true,
            &[&[&[8], &[1]]],
            Comes::Read,
        ),
    ];
    let mut failed = Vec::new();
    for (case, halves, surface, r, natural, walls, want) in cases {
        let doc = Document::default();
        let mut asm = assembler(&doc);
        build(&mut asm, halves, &surface, r, natural, walls);
        let before = asm.faces[0].loops.clone();
        seam_first(&mut asm, case);
        let (after, up) = (&asm.faces[0].loops, upper_pole(&asm));
        let seated = (up - Vec3::X).length() < 1e-12;
        let turned = asm
            .notes
            .iter()
            .any(|n| matches!(n, Note::TurnedFace { .. }));
        // Seated, the rim and the seam to the lower pole are one loop.
        let got = if seated && !turned && after.len() == 1 && after[0].len() > before[0].len() {
            Comes::Outside
        } else if !seated && turned && *after == [crate::assemble::reversed(&before[0])] {
            Comes::Turned
        } else if !seated && !turned && *after == before {
            Comes::Read
        } else {
            failed.push(format!("{case}: turned {turned}, up {up:?}, {after:?}"));
            continue;
        };
        if got != want {
            failed.push(format!("{case}: {got:?}, not {want:?}"));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// SolidCraft's `assembly_tests.rs::a_sphere_face_round_a_c_shaped_rim_gets_the_spheres_seam`: a
/// C-shaped rim's mean point lies outside its patch, so no pole can be put there. The sphere of
/// radius 5 has one rim, 30 to 50 degrees from +x and all round it but for the quarter turn
/// towards +y, clockwise about the outward normal, beside a flat along one of its ends. Both of
/// the sphere's own poles are on the face, 90 degrees from +x, so the axis stays and the face
/// gets the sphere's seam for its outer bound, clear of the longitudes the rim reaches, 50
/// degrees either side of +x at most.
#[test]
fn a_sphere_face_round_a_c_shaped_rim_gets_the_spheres_seam() {
    let doc = Document::default();
    let mut asm = assembler(&doc);
    let (inner, outer) = (PI / 6.0, 5.0 * PI / 18.0);
    let ends = [PI / 4.0, TAU - PI / 4.0];
    let out = |angle: f64| {
        let (s, c) = fmath::sin_cos(angle);
        Vec3::new(0.0, c, s)
    };
    let at = |from: f64, angle: f64| {
        let (s, c) = fmath::sin_cos(from);
        O + Vec3::X * (5.0 * c) + out(angle) * (5.0 * s)
    };
    let mut corner = |k: u64, from: f64, angle: f64| asm.add_vertex(k, at(from, angle)).unwrap();
    let (a, b) = (corner(11, inner, ends[0]), corner(12, inner, ends[1]));
    let (c, d) = (corner(13, outer, ends[0]), corner(14, outer, ends[1]));
    let round = |from: f64| {
        let (s, c) = fmath::sin_cos(from);
        let frame = Frame::new(O + Vec3::X * (5.0 * c), Vec3::X, Vec3::Y).unwrap();
        circle(frame, 5.0 * s)
    };
    // A great circle from +x towards `out(angle)`.
    let across = |angle: f64| {
        circle(
            Frame::new(O, Vec3::X.cross(out(angle)), Vec3::X).unwrap(),
            5.0,
        )
    };
    let near = edge(&mut asm, 1, round(inner), [a, b]);
    let far = edge(&mut asm, 2, round(outer), [c, d]);
    let first = edge(&mut asm, 3, across(ends[0]), [a, c]);
    let last = edge(&mut asm, 4, across(ends[1]), [b, d]);
    let chord = line(at(outer, ends[0]), at(inner, ends[0]));
    let chord = edge(&mut asm, 5, chord, [c, a]);
    let rim = vec![(near, true), (last, true), (far, false), (first, false)];
    face(&mut asm, 1, ball(Vec3::Z, Vec3::X), true, vec![rim]);
    let flat = Frame::new(O, Vec3::X.cross(out(ends[0])), Vec3::X).unwrap();
    face(
        &mut asm,
        2,
        Surface::Plane(Plane::new(flat)),
        true,
        vec![vec![(first, true), (chord, true)]],
    );
    let rim = asm.faces[0].loops[0].clone();
    seam_first(&mut asm, "a C-shaped rim");
    assert!((upper_pole(&asm) - Vec3::Z).length() < 1e-12);
    let loops = &asm.faces[0].loops;
    assert_eq!(loops.len(), 2, "{loops:?}");
    assert!(
        loops.contains(&rim),
        "the rim is kept as written: {loops:?}"
    );
    let seam = loops.iter().find(|l| **l != rim).unwrap();
    // The seam out and back, with an edge collapsed at each pole between.
    let runs: Vec<_> = seam.iter().filter_map(|&(e, _)| asm.edge_run(e)).collect();
    let [(there, over), (back, _)] = runs[..] else {
        panic!("{seam:?}")
    };
    assert_eq!(there, back);
    let mut poles = [over.min(), over.max()].map(|t| there.point(t).z);
    poles.sort_by(f64::total_cmp);
    assert!((poles[0] + 5.0).abs() < 1e-12 && (poles[1] - 5.0).abs() < 1e-12);
    let middle = there.point(over.mid());
    assert!(middle.x < 5.0 * fmath::sin_cos(outer).1, "{middle:?}");
}

/// An open square spindle of straight sides, 2 mm across at height `h` and 0.0005 at 1 mm above and
/// below, as a patch in one side and the rest of it round the patch. The rest is left as read wherever
/// the spline stands: high up the reach a pole is read with takes both its openings for points, which
/// makes nothing closed (row PF9292, t2 1304S).
#[test]
fn the_rest_of_an_open_spline_gets_no_seam_wherever_it_stands() {
    for (h, taken) in [(0.0, 0), (1e6, 2)] {
        let round = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)];
        let mut points = Vec::new();
        for (x, y) in round {
            for (r, z) in [(0.00025, -1.0), (1.0, 0.0), (0.00025, 1.0)] {
                points.push([r * x, r * y, h + z]);
            }
        }
        let knots = |k: &[f64]| KnotVector::new(1, k.to_vec()).unwrap();
        let n = NurbsSurface::new(
            knots(&[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]),
            knots(&[0.0, 0.0, 1.0, 2.0, 2.0]),
            Net::new(5, 3, points).unwrap(),
            None,
        )
        .unwrap();
        let sheet = Surface::Nurbs(Arc::new(n.with_period(ParamAxis::U).unwrap()));
        assert_eq!(poles(&sheet).len(), taken, "{h}");
        let doc = Document::default();
        let mut asm = assembler(&doc);
        // Each side is a flat trapezium: its iso lines are straight.
        let corners = [(0.3, 0.5), (0.7, 0.5), (0.7, 0.8), (0.3, 0.8)]
            .map(|(u, v)| sheet.point(Point2::new(u, v)));
        let ends: Vec<Corner> = (10..)
            .zip(corners)
            .map(|(k, p)| asm.add_vertex(k, p).unwrap())
            .collect();
        let edges: Vec<EdgeId> = (20..)
            .zip(0..4)
            .map(|(key, i)| {
                let j = (i + 1) % 4;
                let curve = line(corners[i], corners[j]);
                edge(&mut asm, key, curve, [ends[i], ends[j]])
            })
            .collect();
        let rest = edges.iter().rev().map(|&e| (e, false)).collect();
        let patch = edges.iter().map(|&e| (e, true)).collect();
        face(&mut asm, 1, sheet.clone(), true, vec![rest]);
        face(&mut asm, 2, sheet, true, vec![patch]);
        let before = asm.faces[0].loops.clone();
        seam_first(&mut asm, "the rest");
        assert_eq!(asm.faces[0].loops, before, "{h}: left as read");
    }
}

/// A rod of radius 3 with a pocket in its side, domed by a ball about the origin at one end and
/// standing on another at the other, the pocket's floor turned over as a whole, and its `ceiling`. The
/// faces are the dome (1), the ball (2), the rod (3), the floor (4) and the ceiling (5), in the order
/// of `list`, with the rims of the two balls written backwards where `wrong` says so.
fn pocketed_rod(asm: &mut Assembler<'_>, list: [u64; 5], wrong: [bool; 2], turned: bool) {
    let round = |h: f64| Frame::new(Point3::new(0.0, 0.0, h), Vec3::Z, Vec3::X).unwrap();
    let (s, c) = fmath::sin_cos(0.5);
    let at = |side: f64, h: f64| Point3::new(3.0 * c, side * 3.0 * s, h);
    let mut corner = |k: u64, p: Point3| asm.add_vertex(k, p).unwrap();
    let [dome, foot] = [4.0, -11.0].map(|h| Point3::new(3.0, 0.0, h));
    let [dome, foot] = [corner(21, dome), corner(22, foot)];
    let floor = [-1.0, 1.0].map(|side| corner(if side < 0.0 { 23 } else { 24 }, at(side, -7.0)));
    let ceiling = [-1.0, 1.0].map(|side| corner(if side < 0.0 { 25 } else { 26 }, at(side, -6.0)));
    let rims = [
        edge(asm, 31, circle(round(4.0), 3.0), [dome; 2]),
        edge(asm, 32, circle(round(-11.0), 3.0), [foot; 2]),
    ];
    let level = |asm: &mut Assembler<'_>, k: u64, h: f64, ends: [Corner; 2]| {
        [
            edge(asm, k, circle(round(h), 3.0), ends),
            edge(
                asm,
                k + 1,
                line(ends[1].point(), ends[0].point()),
                [ends[1], ends[0]],
            ),
        ]
    };
    let low = level(asm, 33, -7.0, floor);
    let high = level(asm, 35, -6.0, ceiling);
    let sides = [0, 1].map(|i| {
        let ends = [floor[i], ceiling[i]];
        let curve = line(ends[0].point(), ends[1].point());
        edge(asm, 37 + u64::try_from(i).unwrap(), curve, ends)
    });
    let sphere = |h: f64| {
        let r = Length::from_mm(5.0);
        Surface::Sphere(Sphere::new(round(h), r, Sense::Forward).unwrap())
    };
    let wall = Cylinder::new(round(0.0), Length::from_mm(3.0), Sense::Forward).unwrap();
    for entity in list {
        let (surface, natural, loops) = match entity {
            1 => (sphere(0.0), true, vec![vec![(rims[0], !wrong[0])]]),
            2 => (sphere(-15.0), true, vec![vec![(rims[1], wrong[1])]]),
            3 => {
                let pocket = vec![
                    (low[0], false),
                    (sides[0], true),
                    (high[0], true),
                    (sides[1], false),
                ];
                let rims = [vec![(rims[1], true)], vec![(rims[0], false)]];
                let [foot, dome] = rims;
                (Surface::Cylinder(wall), true, vec![foot, dome, pocket])
            }
            // Right, the floor looks up and runs its arc the other way from the rod.
            4 => {
                let l = vec![(low[1], false), (low[0], false)];
                (Surface::Plane(Plane::new(round(-7.0))), false, vec![l])
            }
            _ => {
                let l = vec![(high[0], turned), (high[1], turned)];
                (Surface::Plane(Plane::new(round(-6.0))), turned, vec![l])
            }
        };
        face(asm, entity, surface, natural, loops);
    }
}

/// Two rims of one wall that two flats beside it say is turned over. The
/// dome's rim turned alone is read so that the wall is right, since the rod would come out through
/// the rest of the dome's ball, and the ball's so that it is not. Both wrong, the two take the
/// opposite of one wall for granted, and the file is refused in whatever order its faces are.
#[test]
fn two_rims_that_take_the_opposite_of_one_wall_for_granted_are_refused() {
    let doc = Document::default();
    let read = |list, wrong, ceiling, limit, stop: &Stop| {
        let mut asm = assembler(&doc);
        pocketed_rod(&mut asm, list, wrong, ceiling);
        let mut budget = Budget::new(limit);
        let mut work = Work::new(&mut budget, stop);
        let got = asm.read_neighbours(BTreeMap::default(), &mut work);
        (got, asm.notes.clone())
    };
    let by_count = |face| Note::SideInDoubt { face, beside: 3 };
    let turned = |face| Note::TurnedFace { face };
    for list in [
        [1, 2, 3, 4, 5],
        [5, 4, 3, 2, 1],
        [2, 1, 3, 4, 5],
        [3, 5, 1, 4, 2],
    ] {
        let all = |wrong, ceiling| read(list, wrong, ceiling, u64::MAX, &Stop::new());
        // The dome's rim and the floor turned: one flat for the rod and one against it.
        let (got, notes) = all([true, false], false);
        assert!(got.is_ok(), "{list:?}: {got:?}");
        assert!(notes.contains(&turned(1)), "{list:?}: {notes:?}");
        assert!(notes.contains(&by_count(1)), "{list:?}: {notes:?}");
        let (got, _) = all([true, true], true);
        let refused = |e: &BuildError| {
            let BuildError::Pending { waits, .. } = e else {
                return false;
            };
            *waits == Waits::Contradicted { beside: Some(3) }
        };
        assert!(got.as_ref().is_err_and(refused), "{list:?}: {got:?}");
        // The reading is charged and stops.
        let (got, _) = read(list, [true, false], false, 60, &Stop::new());
        assert!(matches!(got, Err(BuildError::Exhausted(_))), "{got:?}");
        let stop = Stop::new();
        stop.set();
        let (got, _) = read(list, [true, false], false, u64::MAX, &stop);
        assert!(matches!(got, Err(BuildError::Cancelled)), "{got:?}");
    }
}
