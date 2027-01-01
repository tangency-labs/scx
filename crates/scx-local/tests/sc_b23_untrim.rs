// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel `surface_untrim.rs` tests (PF3018, batch B23), restated on [`untrim`]:
//! SolidCraft's `restore_outer` is [`Untrim::Outer`], its holes picked by point are the
//! [`LoopId`]s kept. Faces are cut as SolidCraft cuts them (a plane through the face, one
//! piece dropped) with [`split_faces`] and [`remove_faces`]. Every expected value is a closed
//! form or the face as it was before the cut. (Its plate tests are `tp_kernel_untrim`'s
//! `a_plate_top_loses_all_its_holes_or_one_of_three` and its cylinder
//! `a_cylinder_face_cut_aslant_is_restored_to_its_span`; the refusals they leave out are here.)
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use common::{class, doc, mm, one_area, plain, rel, total_area, with_cx};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{
    Holes, LocalCause, LocalError, LocalRefusal, LoopId, Untrim, Untrimmed, remove_faces, untrim,
};
use scx_make::{Bound, Span, extrude, face};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

fn run(b: &Brep, f: FaceId, what: Untrim) -> Result<Untrimmed, LocalError> {
    with_cx(|cx| untrim(b, f, what, cx))
}

fn outer() -> Untrim {
    Untrim::Outer { holes: Holes::All }
}

/// The plane through `at` with normal `n`.
fn plane(at: [f64; 3], n: [f64; 3]) -> Surface {
    let n = Vec3::new(n[0], n[1], n[2]);
    let x = if n.z.abs() > 0.5 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let x = x - n * (x.dot(n) / n.dot(n));
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(at[0], at[1], at[2]), n, x).unwrap(),
    ))
}

/// The box of the vertices, `[x0, y0, z0, x1, y1, z1]`.
fn vbox(b: &Brep) -> [f64; 6] {
    let mut o = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for v in b.vertices() {
        let q = v.point();
        for (i, c) in [q.x, q.y, q.z].into_iter().enumerate() {
            o[i] = o[i].min(c);
            o[i + 3] = o[i + 3].max(c);
        }
    }
    o
}

/// `body`'s face `f` cut by the plane through `at` with normal `n` into pieces, the piece for
/// which `keep` holds of the sheet left kept and the others removed: the sheet and the kept
/// piece.
fn cut(
    body: &Brep,
    f: FaceId,
    at: [f64; 3],
    n: [f64; 3],
    keep: impl Fn(&Brep) -> bool,
) -> (Brep, FaceId) {
    let tool = plane(at, n);
    let done = with_cx(|cx| split_faces(body, &[f], &[Tool::Surface(&tool)], cx)).unwrap();
    let pieces = done.changes.faces.split_of(f).unwrap().pieces.clone();
    assert!(pieces.len() >= 2);
    for &k in &pieces {
        let gone: Vec<FaceId> = pieces.iter().copied().filter(|&p| p != k).collect();
        let sheet = with_cx(|cx| remove_faces(&done.body, &gone, cx))
            .unwrap()
            .done
            .body;
        if keep(&sheet) {
            return (sheet, k);
        }
    }
    panic!("no piece kept")
}

/// SolidCraft's `a_trimmed_cone_face_is_restored_to_its_span`
/// (`crates/kernel-solidcore/src/surface_untrim.rs`): the cone narrowing from radius 10 at
/// z = -10 to 5 at z = 0 (slant sqrt(5/4) per unit of z), one face over a quarter turn (SolidCraft
/// takes angles 0..1; a quarter is the span `tp_kernel_untrim` builds exactly), cut by the plane
/// z = -8 + y / 2 and its upper piece kept. The cut is lowest (z = -8) at angle 0, so the
/// piece's span is the quarter by z -8..0: restored, pi/2 sqrt(5/4) int (5 - z/2) dz over
/// -8..0 = 28 pi sqrt(5/4), still the cone, z -8..0.
#[test]
fn a_trimmed_cone_face_is_restored_to_its_span() {
    let cone =
        Surface::Cone(Cone::new(plain(), mm(5.0), -fmath::atan(0.5), Sense::Forward).unwrap());
    // u in turns: a quarter.
    let bound = Bound::Box(Extent2d::from_bounds(0.0, -10.0, 0.25, 0.0).unwrap());
    let m = face(&cone, &bound, &mut PlainCx::new().cx(&doc())).unwrap();
    let slant = 1.25_f64.sqrt();
    let whole = FRAC_PI_2 * slant * (5.0 * 10.0 + 0.25 * 100.0);
    assert!(
        rel(total_area(&m.body), whole) < 1e-9,
        "{} vs {whole}: {:?}",
        total_area(&m.body),
        m.body
            .vertices()
            .map(scx_brep::Vertex::point)
            .collect::<Vec<_>>()
    );
    let (upper, f) = cut(&m.body, m.faces, [0.0, 0.0, -8.0], [0.0, -0.5, 1.0], |s| {
        vbox(s)[5].abs() < 1e-9
    });
    let back = run(&upper, f, outer()).unwrap();
    let want = FRAC_PI_2 * slant * 56.0;
    let got = total_area(&back.done.body);
    assert!(rel(got, want) < 1e-9, "{got} vs {want}");
    let bb = vbox(&back.done.body);
    assert!((bb[2] + 8.0).abs() < 1e-9 && bb[5].abs() < 1e-9, "{bb:?}");
    assert!(matches!(
        back.done.body.face(f).unwrap().surface(),
        Surface::Cone(_)
    ));
}

/// SolidCraft's `a_torus_face_cut_at_one_side_is_restored_whole` (`surface_untrim.rs`): the
/// torus (major 10, minor 3) cut by the plane x = 12 and its cap past x = 12 dropped; the cut
/// is a hole in the face's own span, so the face restored is the whole torus again, 4 pi^2 10 3
/// = 120 pi^2, a torus of the same radii.
#[test]
fn a_torus_face_cut_at_one_side_is_restored_whole() {
    // The torus's vertex (on its frame's x axis) away from the cut, at x = -13.
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(-1.0, 0.0, 0.0),
    )
    .unwrap();
    let t = scx_make::torus(&f, mm(10.0), mm(3.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let whole = 120.0 * PI * PI;
    assert!(rel(total_area(&t.body), whole) < 1e-9);
    let (cut_, face) = cut(
        &t.body,
        t.faces.face,
        [12.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        |s| vbox(s)[0] < -12.0,
    );
    let trimmed = total_area(&cut_);
    assert!(trimmed < whole * 0.99, "{trimmed}");
    let back = run(&cut_, face, outer()).unwrap();
    let got = total_area(&back.done.body);
    assert!(rel(got, whole) < 1e-9, "{got} vs {whole}");
    assert!(matches!(
        back.done.body.face(face).unwrap().surface(),
        Surface::Torus(t) if (t.major().mm() - 10.0).abs() < 1e-12 && (t.minor().mm() - 3.0).abs() < 1e-12
    ));
}

/// A piece of a turned surface becomes all of it, wherever round the axis it starts, across the seam
/// too: a quarter of a cylinder, a strip of a cone's side, less than a quarter of a ball between two
/// heights and a patch of a torus. What does not close keeps its own length. The areas are the
/// closed forms, `2 pi r h`, `pi (r + R) s`, `4 pi r^2` and `4 pi^2 R r`.
#[test]
fn a_piece_of_a_turned_surface_becomes_the_whole_of_it() {
    let r: Length = mm(10.0);
    let cylinder = Surface::Cylinder(Cylinder::new(plain(), r, Sense::Forward).unwrap());
    let cone =
        Surface::Cone(Cone::new(plain(), mm(10.0), -fmath::atan(0.5), Sense::Forward).unwrap());
    let ball = Surface::Sphere(Sphere::new(plain(), r, Sense::Forward).unwrap());
    let torus = Surface::Torus(Torus::new(plain(), r, mm(3.0), Sense::Forward).unwrap());
    let whole = Untrim::Whole { holes: Holes::All };
    for start in [0.0, 0.1, 0.9, -0.3] {
        for (what, s, v, area) in [
            ("cylinder", &cylinder, [0.0, 20.0], 400.0 * PI),
            ("cone", &cone, [0.0, 10.0], 15.0 * PI * 125.0_f64.sqrt()),
            ("ball", &ball, [0.3, 0.6], 400.0 * PI),
            ("torus", &torus, [0.2, 0.55], 120.0 * PI * PI),
        ] {
            let what = format!("{what} from {start}");
            let period = s.domain().u.period().unwrap();
            let u = [start * period, (start + 0.25) * period];
            let bound = Bound::Box(Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap());
            let m = face(s, &bound, &mut PlainCx::new().cx(&doc())).unwrap();
            let piece = total_area(&m.body);
            assert!(piece < 0.3 * area, "{what}: {piece}");
            // to its own span, as ever
            let span = run(&m.body, m.faces, outer()).unwrap();
            assert!(rel(total_area(&span.done.body), piece) < 1e-9, "{what}");
            let back =
                run(&m.body, m.faces, whole.clone()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let got = total_area(&back.done.body);
            assert!(rel(got, area) < 1e-9, "{what}: {got} vs {area}");
            assert_eq!(class(&back.done.body), Class::Sheet, "{what}");
            // once more, and the whole stays the whole
            let again = run(&back.done.body, m.faces, whole.clone())
                .unwrap_or_else(|e| panic!("{what}, again: {e:?}"));
            assert!(rel(total_area(&again.done.body), area) < 1e-9, "{what}");
        }
    }
}

/// All of a torus whose tube touches its axis is refused by name: its one face would run through that point. To its own
/// span it goes back. (One whose tube reaches past the axis isn't made: `Torus::new` refuses it.)
#[test]
fn all_of_a_torus_that_touches_its_axis_is_refused() {
    let horn = Surface::Torus(Torus::horn(plain(), mm(10.0), Sense::Forward).unwrap());
    let bound = Bound::Box(Extent2d::from_bounds(0.1, 0.1, 0.35, 0.3).unwrap());
    let m = face(&horn, &bound, &mut PlainCx::new().cx(&doc())).unwrap();
    let whole = run(&m.body, m.faces, Untrim::Whole { holes: Holes::All });
    let e = whole.map(|_| ()).unwrap_err();
    assert_eq!(
        e,
        LocalError::Unsupported(LocalCause::WholeThroughPole(m.faces))
    );
    let back = run(&m.body, m.faces, Untrim::Outer { holes: Holes::All }).unwrap();
    let (got, was) = (total_area(&back.done.body), total_area(&m.body));
    assert!(rel(got, was) < 1e-9, "{got} {was}");
}

/// The shapes of issue 1540, a quarter of a ball and a piece of a cone's side: to their own span, and whole.
#[test]
fn a_quarter_of_a_ball_and_of_a_cones_side_go_to_their_span_or_whole() {
    let ball = Surface::Sphere(Sphere::new(plain(), mm(10.0), Sense::Forward).unwrap());
    let cone =
        Surface::Cone(Cone::new(plain(), mm(10.0), -fmath::atan(0.5), Sense::Forward).unwrap());
    let slant = 125.0_f64.sqrt();
    for (what, s, v, area) in [
        ("ball", &ball, [0.0, 1.0], 400.0 * PI),
        ("cone", &cone, [0.0, 10.0], 15.0 * PI * slant),
    ] {
        let bound = Bound::Box(Extent2d::from_bounds(0.0, v[0], 0.25, v[1]).unwrap());
        let m = face(s, &bound, &mut PlainCx::new().cx(&doc())).unwrap();
        let of = |how: Untrim| total_area(&run(&m.body, m.faces, how).unwrap().done.body);
        let (span, whole) = (of(outer()), of(Untrim::Whole { holes: Holes::All }));
        assert!(rel(span, area / 4.0) < 1e-9, "{what}: {span}");
        assert!(rel(whole, area) < 1e-9, "{what}: {whole}");
    }
}

/// A solid's face is copied out and then whole: the round wall of half a bar. The solid stays as it was. A
/// sheet's face whose border another face shares is not torn off it.
#[test]
fn a_solids_wall_is_copied_out_whole_and_a_shared_border_is_kept() {
    let half = vec![
        Segment::arc(
            Point2::new(0.0, 0.0),
            Point2::new(10.0, 0.0),
            Point2::new(-10.0, 0.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(-10.0, 0.0), Point2::new(10.0, 0.0)),
    ];
    let region = Region::new(half, vec![], doc().resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(20.0));
    let bar = extrude(&region, &plain(), span, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let round = |b: &Brep| {
        let mut all = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
        all.next().unwrap().id()
    };
    let whole = Untrim::Whole { holes: Holes::All };
    let back = run(&bar, round(&bar), whole.clone()).unwrap();
    assert!(back.copied_out);
    assert_eq!(class(&back.done.body), Class::Sheet);
    assert!(rel(total_area(&back.done.body), 400.0 * PI) < 1e-9);
    assert_eq!((class(&bar), bar.faces().len()), (Class::Solid, 4));

    let flat = bar
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .next()
        .unwrap();
    let open = with_cx(|cx| remove_faces(&bar, &[flat], cx))
        .unwrap()
        .done
        .body;
    let e = run(&open, round(&open), whole).unwrap_err();
    assert!(
        matches!(
            e,
            LocalError::Unsupported(LocalCause::SharedBoundary { .. })
        ),
        "{e:?}"
    );
}

/// A hole that stays is where it was in the whole face, and a flat face, which closes nowhere, goes back to
/// its own box.
#[test]
fn a_hole_stays_in_the_whole_cylinder_and_a_flat_face_keeps_its_box() {
    let r = 10.0;
    let cylinder = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let turn = cylinder.domain().u.period().unwrap();
    let rect = |[u0, u1]: [f64; 2], [v0, v1]: [f64; 2]| {
        let at = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]].map(|[u, v]| Point2::new(u, v));
        (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let window = [0.875 * turn, 1.125 * turn];
    let region = Region::new(
        rect([0.75 * turn, 1.25 * turn], [0.0, 20.0]),
        vec![rect(window, [5.0, 12.0])],
        doc().resolution(),
    )
    .unwrap();
    let m = face(
        &cylinder,
        &Bound::Region(region),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let hole = 200.0 * PI - total_area(&m.body);
    assert!(hole > 100.0, "{hole}");
    let kept = Holes::Kept(LoopId::holes_of(&m.body, m.faces).unwrap());
    let back = run(&m.body, m.faces, Untrim::Whole { holes: kept }).unwrap();
    let got = total_area(&back.done.body);
    assert!(rel(got, 400.0 * PI - hole) < 1e-9, "{got}, {hole}");
    assert_eq!((back.kept.len(), holes(&back.done.body)), (1, 1));

    // the same on a ball, away from its poles
    let ball = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let region = Region::new(
        rect([0.75, 1.25], [0.2, 0.8]),
        vec![rect([0.9, 1.1], [0.4, 0.6])],
        doc().resolution(),
    )
    .unwrap();
    let m = face(
        &ball,
        &Bound::Region(region),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let span = Extent2d::from_bounds(0.75, 0.2, 1.25, 0.8).unwrap();
    let full = face(&ball, &Bound::Box(span), &mut PlainCx::new().cx(&doc())).unwrap();
    let hole = total_area(&full.body) - total_area(&m.body);
    assert!(hole > 10.0, "{hole}");
    let kept = Holes::Kept(LoopId::holes_of(&m.body, m.faces).unwrap());
    let back = run(&m.body, m.faces, Untrim::Whole { holes: kept }).unwrap();
    let got = total_area(&back.done.body);
    assert!(rel(got, 400.0 * PI - hole) < 1e-9, "{got}, {hole}");
    assert_eq!(class(&back.done.body), Class::Sheet);

    let (b, top, _) = plate();
    let back = run(&b, top, Untrim::Whole { holes: Holes::All }).unwrap();
    assert!(rel(total_area(&back.done.body), 800.0) < 1e-12);
}

/// `radius` round `at`'s z axis, `height` high.
fn rod(at: &Frame, radius: f64, height: f64) -> Brep {
    let made = with_cx(|cx| scx_make::cylinder(at, mm(radius), mm(height), cx));
    made.unwrap().body
}

fn less(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The frame at `o` with the axis `z`, its x turned by `turn` from the world's (or from z).
fn turned(o: [f64; 3], z: Vec3, turn: f64) -> Frame {
    let x = if z.z.abs() > 0.5 { Vec3::X } else { Vec3::Z };
    let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
    let (s, c) = fmath::sin_cos(turn);
    Frame::new(f.origin(), z, *f.x() * c + *f.y() * s).unwrap()
}

/// `body` without what is between the turns `a` round z and the heights `h`, out to 40.
fn without(body: &Brep, a: [f64; 2], h: [f64; 2]) -> Brep {
    let mut at = vec![Point2::new(0.0, 0.0)];
    at.extend((0_u8..=8).map(|i| {
        let t = 2.0 * PI * (a[0] + (a[1] - a[0]) * f64::from(i) / 8.0);
        Point2::new(40.0 * fmath::cos(t), 40.0 * fmath::sin(t))
    }));
    let sides = (0..at.len()).map(|i| Segment::line(at[i], at[(i + 1) % at.len()]));
    let region = Region::new(sides.collect(), vec![], doc().resolution()).unwrap();
    let span = Span::new(mm(h[0]), mm(h[1]));
    let tool = with_cx(|cx| extrude(&region, &plain(), span, cx)).unwrap();
    less(body, &tool.body)
}

/// The round face of `body` of radius 10, whole with the holes kept: the Full check finds nothing, and
/// what it lacks of `area` is `hole`.
fn whole_lacks(body: &Brep, area: f64, hole: f64, what: &str) {
    let round = body.faces().find(|f| match f.surface() {
        Surface::Cylinder(c) => (c.radius().mm() - 10.0).abs() < 1e-9,
        Surface::Plane(_) => false,
        _ => true,
    });
    let f = round.unwrap().id();
    for (keep, lacks) in [(false, 0.0), (true, hole)] {
        let holes = if keep {
            Holes::Kept(LoopId::holes_of(body, f).unwrap())
        } else {
            Holes::All
        };
        let back =
            run(body, f, Untrim::Whole { holes }).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let b = &back.done.body;
        let found = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Import)).unwrap();
        assert!(found.is_clean(), "{what}: {:?}", found.list);
        let got = area - total_area(b);
        assert!(
            (got - lacks).abs() < 1e-5,
            "{what}: lacks {got}, not {lacks}"
        );
    }
}

/// What a bore of radius `r` square to its axis takes of a cylinder of radius `big`:
/// `r^2 int_0^2pi sin^2 t / sqrt(1 - (r cos t / big)^2) dt`, by the trapezoid rule, which closes in on a
/// smooth periodic function faster than any power of the step.
fn bored(r: f64, big: f64) -> f64 {
    let n = 64_u8;
    let sum: f64 = (0..n)
        .map(|i| {
            let (sin, cos) = fmath::sin_cos(2.0 * PI * f64::from(i) / f64::from(n));
            let across = r * cos / big;
            sin * sin / (1.0 - across * across).sqrt()
        })
        .sum();
    r * r * sum * 2.0 * PI / f64::from(n)
}

/// The seam of `body`'s one face, the edge it uses twice, stays more than `radius` from the line through
/// `axis`'s origin along its z, on the side z points to: it doesn't run through the bore there. Neither the
/// area nor the check tells: the loops enclose the same area with the seam across the hole.
fn seam_clear_of(body: &Brep, axis: &Frame, radius: f64, what: &str) {
    let mut seams = 0;
    for e in body.edges().filter(|e| e.fins().len() == 2) {
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        seams += 1;
        for i in 0_u16..=1000 {
            let t = interval.min() + interval.length() * f64::from(i) / 1000.0;
            let from = curve.point(t) - axis.origin();
            let along = from.dot(axis.z().as_vec());
            let off = (from - axis.z().as_vec() * along).length();
            assert!(
                along < 0.0 || off > radius,
                "{what}: seam {off} from the bore's axis"
            );
        }
    }
    assert_eq!(seams, 1, "{what}");
}

/// Pieces of solids, cut by Booleans, with a bore that stays: half a rod, and a wall in three steps that
/// winds round by 1.3 turns. The bore can then be over the place where the old box starts, a turn on. It
/// is in the whole face either way, wherever the surface's own seam is, and the new seam runs clear of it.
/// The same on a ball, where the bore takes a cap of `2 pi R (R - sqrt(R^2 - r^2))`.
#[test]
fn a_bore_stays_in_the_whole_face_of_a_piece_that_winds_round() {
    let area = 400.0 * PI;
    let steps = [
        ([0.5, 1.0], [-1.0, 7.0]),
        ([0.9, 1.4], [7.0, 14.0]),
        ([1.3, 1.8], [14.0, 21.0]),
    ];
    let cap = 20.0 * PI * (10.0 - 99.0_f64.sqrt());
    for seam in [0.0, 0.6131, 4.0] {
        let axis = turned([0.0; 3], Vec3::Z, seam);
        let half = without(&rod(&axis, 10.0, 20.0), [0.25, 0.75], [-1.0, 21.0]);
        let bore = |a: f64, z: f64| {
            let (s, c) = fmath::sin_cos(2.0 * PI * a);
            rod(
                &turned([4.0 * c, 4.0 * s, z], Vec3::new(c, s, 0.0), 0.3),
                1.0,
                10.0,
            )
        };
        let what = format!("seam {seam}");
        whole_lacks(
            &less(&half, &bore(0.0, 10.0)),
            area,
            bored(1.0, 10.0),
            &what,
        );

        let ball =
            with_cx(|cx| scx_make::sphere(&turned([0.0, 0.0, 10.0], Vec3::Z, seam), mm(10.0), cx));
        for (shape, lacks, round) in [
            (rod(&axis, 10.0, 20.0), bored(1.0, 10.0), false),
            (ball.unwrap().body, cap, true),
        ] {
            let stairs = (steps.iter()).fold(shape, |b, &(a, h)| without(&b, a, h));
            for (a, z) in [(0.25, 3.0), (0.05, 4.0), (1.0, 16.0), (1.2, 16.0)] {
                // on the ball the bore points at the centre, so it takes a cap
                let (sin, cos) = fmath::sin_cos(2.0 * PI * a);
                let out = Vec3::new(cos, sin, 0.0);
                let along = if round {
                    let to = Vec3::new(cos, sin, (z - 10.0) / 10.0);
                    let to = *to.normalized().unwrap();
                    frame_along(Point3::new(0.0, 0.0, 10.0) + to * 4.0, to)
                } else {
                    turned([4.0 * cos, 4.0 * sin, z], out, 0.3)
                };
                let body = less(&stairs, &rod(&along, 1.0, 10.0));
                let what = format!("{what}, ball {round}, bore at {a}, {z}");
                whole_lacks(&body, area, lacks, &what);
                let f = body.faces().find(|f| match f.surface() {
                    Surface::Cylinder(c) => (c.radius().mm() - 10.0).abs() < 1e-9,
                    s => matches!(s, Surface::Sphere(_)),
                });
                let f = f.unwrap().id();
                let holes = Holes::Kept(LoopId::holes_of(&body, f).unwrap());
                let back = run(&body, f, Untrim::Whole { holes }).unwrap();
                seam_clear_of(&back.done.body, &along, 1.0, &what);
            }
        }
    }
}

/// Reading where the holes lie is paid for: the exact work is enough, a unit less is not, and a stop is
/// seen.
#[test]
fn the_holes_of_a_piece_that_winds_round_are_paid_for() {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::error::ErrorKind;
    let cut = [
        ([0.5, 1.0], [-1.0, 7.0]),
        ([0.9, 1.4], [7.0, 14.0]),
        ([1.3, 1.8], [14.0, 21.0]),
    ];
    let stairs = (cut.iter()).fold(rod(&plain(), 10.0, 20.0), |b, &(a, h)| without(&b, a, h));
    let body = less(
        &stairs,
        &rod(&turned([4.0, 0.0, 16.0], Vec3::X, 0.3), 1.0, 10.0),
    );
    let mut round = body.faces().filter(
        |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 10.0).abs() < 1e-9),
    );
    let f = round.next().unwrap().id();
    let on = |limit: u64, stop: &Stop| {
        let (d, settings, mut scratch) =
            (doc(), Settings::new().with_budget(limit), Scratch::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, stop, &NoTrace);
        let holes = Holes::Kept(LoopId::holes_of(&body, f).unwrap());
        let made = untrim(&body, f, Untrim::Whole { holes }, &mut cx);
        made.map(|u| u.done.report.work).map_err(|e| e.kind())
    };
    let work = on(u64::MAX, &Stop::new()).unwrap();
    assert!(work > 0);
    assert_eq!(on(work, &Stop::new()), Ok(work));
    assert_eq!(on(work - 1, &Stop::new()), Err(ErrorKind::Exhausted));
    let stop = Stop::new();
    stop.set();
    assert_eq!(on(u64::MAX, &stop), Err(ErrorKind::Cancelled));
}

fn frame_along(o: Point3, z: Vec3) -> Frame {
    let x = Vec3::Z - z * z.z;
    Frame::new(o, z, x).unwrap()
}

/// A cone up to its tip, a ring, a ball on its side and the wall of a bore, each a piece of a solid with a
/// seam of its own: the whole faces are clean and have the closed forms' areas.
#[test]
fn pieces_of_a_tip_a_ring_a_leaning_ball_and_a_bore_become_whole() {
    let quarter = |b: &Brep| without(b, [0.3, 1.1], [-30.0, 30.0]);
    for seam in [0.0, 0.6131, 2.0] {
        let up = turned([0.0; 3], Vec3::Z, seam);
        let tip = with_cx(|cx| scx_make::cone(&up, [mm(10.0), mm(0.0)], mm(10.0), cx)).unwrap();
        whole_lacks(&quarter(&tip.body), 100.0 * PI * 2.0_f64.sqrt(), 0.0, "tip");
        let ring = with_cx(|cx| scx_make::torus(&up, mm(10.0), mm(3.0), cx)).unwrap();
        whole_lacks(&quarter(&ring.body), 120.0 * PI * PI, 0.0, "ring");
        for z in [Vec3::X, Vec3::Y, Vec3::new(0.6, 0.0, 0.8)] {
            let at = frame_along(Point3::ORIGIN, z);
            let ball = with_cx(|cx| scx_make::sphere(&at, mm(10.0), cx)).unwrap();
            whole_lacks(&quarter(&ball.body), 400.0 * PI, 0.0, "ball");
        }
        let pipe = less(
            &rod(&plain(), 20.0, 20.0),
            &rod(&turned([0.0, 0.0, -1.0], Vec3::Z, seam), 10.0, 22.0),
        );
        whole_lacks(&quarter(&pipe), 400.0 * PI, 0.0, "bore");
    }
}

/// The saddle z = x y / 10 over 0..10 x 0..10, `x = 10 u`, `y = 10 v`: a bilinear patch.
fn saddle() -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 10.0],
        ],
    )
    .unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

/// SolidCraft's `a_free_form_face_is_restored_to_its_surfaces_bounds` (`surface_untrim.rs`):
/// the saddle cut by the plane x = 5, its half x < 5 kept, goes back to its surface's own
/// parameter box: x and y 0..10, z 0..10, an outer loop of four edges.
#[test]
fn a_free_form_face_is_restored_to_its_surfaces_bounds() {
    let whole = Bound::Box(Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap());
    let m = face(&saddle(), &whole, &mut PlainCx::new().cx(&doc())).unwrap();
    let (half, f) = cut(&m.body, m.faces, [5.0, 0.0, 0.0], [1.0, 0.0, 0.0], |s| {
        vbox(s)[3] < 5.0 + 1e-9
    });
    assert!(matches!(half.face(f).unwrap().surface(), Surface::Nurbs(_)));
    assert!((vbox(&half)[3] - 5.0).abs() < 1e-9);
    let back = run(&half, f, outer()).unwrap();
    let bb = vbox(&back.done.body);
    assert!(bb[..3].iter().all(|c| c.abs() < 1e-9), "{bb:?}");
    assert!(bb[3..].iter().all(|c| (c - 10.0).abs() < 1e-9), "{bb:?}");
    let rec = back.done.body.face(f).unwrap().record();
    assert_eq!(rec.loops.len(), 1);
    assert_eq!(back.done.body.edges().count(), 4);
}

fn circle(x: f64, y: f64, r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(x, y), r, Sense::Reversed)]
}

/// SolidCraft's plate: 40 x 20, 2 thick, three holes of radius 2 at x = 10, 20, 30 on y = 10;
/// the body, its top and its bottom.
fn plate() -> (Brep, FaceId, FaceId) {
    let corners = [[0.0, 0.0], [40.0, 0.0], [40.0, 20.0], [0.0, 20.0]];
    let outer = (0..4)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let holes = [10.0, 20.0, 30.0]
        .iter()
        .map(|&x| circle(x, 10.0, 2.0))
        .collect();
    let r = Region::new(outer, holes, doc().resolution()).unwrap();
    let m = extrude(
        &r,
        &plain(),
        Span::new(mm(0.0), mm(2.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    (m.body, m.faces.end, m.faces.start)
}

fn holes(b: &Brep) -> usize {
    b.faces().map(|f| f.record().loops.len() - 1).sum()
}

/// SolidCraft's `in_place_untrims_a_surface_and_copies_a_solids_face` (`surface_untrim.rs`):
/// the plate's top, a solid's face, is copied out as a one-face sheet. A sheet of the plate's
/// top and bottom (six holes) is untrimmed in place: the bottom keeps its three holes, the top
/// is the whole rectangle, 800 + 800 - 3 4 pi, two faces and three holes.
#[test]
fn in_place_untrims_a_surface_and_copies_a_solids_face() {
    let (b, top, bottom) = plate();
    let copied = run(&b, top, outer()).unwrap();
    assert!(copied.copied_out);
    assert_eq!(copied.done.body.faces().count(), 1);
    let others: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| f != top && f != bottom)
        .collect();
    let sheet = with_cx(|cx| remove_faces(&b, &others, cx))
        .unwrap()
        .done
        .body;
    assert_eq!(class(&sheet), Class::Sheet);
    assert_eq!((sheet.faces().count(), holes(&sheet)), (2, 6));
    let whole = run(&sheet, top, Untrim::Holes(Holes::All)).unwrap();
    assert!(!whole.copied_out);
    assert_eq!(class(&whole.done.body), Class::Sheet);
    assert_eq!(
        (whole.done.body.faces().count(), holes(&whole.done.body)),
        (2, 3)
    );
    let want = 1600.0 - 12.0 * PI;
    let got = total_area(&whole.done.body);
    assert!(rel(got, want) < 1e-12, "{got} vs {want}");
    assert_eq!(
        whole.done.body.face(bottom).unwrap().record(),
        sheet.face(bottom).unwrap().record()
    );
}

/// SolidCraft's `hostile_inputs_are_refused` and the refusals of
/// `plate_with_three_holes_untrimmed_to_its_rectangle` (`surface_untrim.rs`): a face without
/// holes, or with its outer loop as it is and no hole to take away, has nothing to untrim; a
/// hole that is not one of the face's (SolidCraft's pick on no hole), or the outer loop, is
/// refused; a face the body lacks too. (SolidCraft's other checks are of its picks: points not
/// finite and too many of them.)
#[test]
fn hostile_inputs_are_refused() {
    let (b, top, _) = plate();
    let side = b
        .faces()
        .find(|f| f.record().loops.len() == 1 && matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    assert_eq!(
        run(&b, side, Untrim::Holes(Holes::All)).unwrap_err(),
        LocalError::Refused(LocalRefusal::NothingToUntrim(side))
    );
    let ids = LoopId::holes_of(&b, top).unwrap();
    assert_eq!(
        run(&b, top, Untrim::Holes(Holes::Kept(ids.clone()))).unwrap_err(),
        LocalError::Refused(LocalRefusal::NothingToUntrim(top))
    );
    for hole in [LoopId::new(0), LoopId::new(9)] {
        let err = run(&b, top, Untrim::Holes(Holes::Kept(vec![hole]))).unwrap_err();
        assert_eq!(
            err,
            LocalError::Refused(LocalRefusal::NotAHole { face: top, hole })
        );
    }
    let nine = FaceId::from_raw(99);
    assert_eq!(
        run(&b, nine, Untrim::Holes(Holes::All)).unwrap_err(),
        LocalError::Refused(LocalRefusal::NoFace(nine))
    );
    // The cylinder face of `tp_kernel_untrim`, whole: nothing to restore, nothing to untrim.
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(10.0), Sense::Forward).unwrap());
    let bound = Bound::Box(Extent2d::from_bounds(0.0, 0.0, 10.0 * PI, 20.0).unwrap());
    let m = face(&cyl, &bound, &mut PlainCx::new().cx(&doc())).unwrap();
    assert!(rel(one_area(&m.body, m.faces), 200.0 * PI) < 1e-12);
    assert_eq!(
        run(&m.body, m.faces, Untrim::Holes(Holes::All)).unwrap_err(),
        LocalError::Refused(LocalRefusal::NothingToUntrim(m.faces))
    );
}
