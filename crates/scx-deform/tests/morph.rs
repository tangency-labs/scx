// Written for solidcorex. Apache-2.0.
//! The surface-to-surface morph (PF26, the pin's #22231 tests) against closed forms: the
//! identity keeps a block's volume and its exact kinds; a plane-to-plane map is the exact
//! translation or rotation it is, vertex by vertex; a shear onto a dome keeps the volume by
//! Cavalieri's principle within the fits' reach of it; the dome's centre rises to its peak; a
//! bump inside the first grid cell is caught by the midpoint checks; zero scale and an
//! identical base and control keep a cylinder's exact wall; the directional projection hits
//! and misses; and the refusals are typed. The contract holds on every result.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, FaceSide};
use scx_check::{Contacts, contract};
use scx_deform::morph::direction;
use scx_deform::{
    Carry, Faces, MorphError, MorphRefusal, Projection, Reference, SurfaceMorph, UvMatch, morph,
};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn plane_at(origin: Point3, x: Vec3) -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), x).unwrap(),
    ))
}

fn xy() -> Surface {
    plane_at(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0))
}

fn square(a: f64, b: f64) -> Extent2d {
    Extent2d::from_bounds(a, a, b, b).unwrap()
}

fn reference(s: Surface, d: Extent2d) -> Reference {
    Reference::new(s, d, true).unwrap()
}

fn map(base: Reference, control: Reference, p: Projection, c: Carry, scale: f64) -> SurfaceMorph {
    SurfaceMorph::new(base, control, p, c, UvMatch::SAME, scale).unwrap()
}

/// The B-spline over `[0, 1]^2` with `n x n` poles on `knots` (both ways), the pole at
/// `(i, j)` from `pole`.
fn nurbs(degree: usize, knots: &[f64], pole: impl Fn(usize, usize) -> [f64; 3]) -> NurbsSurface<3> {
    let n = knots.len() - degree - 1;
    let pts = (0..n)
        .flat_map(|i| (0..n).map(move |j| (i, j)))
        .map(|(i, j)| pole(i, j))
        .collect();
    let k = || KnotVector::new(degree, knots.to_vec()).unwrap();
    NurbsSurface::new(k(), k(), Net::new(n, n, pts).unwrap(), None).unwrap()
}

/// The bilinear sheet `[0, w] x [0, w]` on `z = 0`, over `[0, 1]^2`.
fn flat(w: f64) -> NurbsSurface<3> {
    nurbs(1, &[0.0, 0.0, 1.0, 1.0], |i, j| {
        [i as f64 * w, j as f64 * w, 0.0]
    })
}

/// The quadratic dome over `[0, w]^2`, peak `h` at the centre.
fn dome(w: f64, h: f64) -> NurbsSurface<3> {
    nurbs(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], |i, j| {
        let z = if i == 1 && j == 1 { 4.0 * h } else { 0.0 };
        [i as f64 * w / 2.0, j as f64 * w / 2.0, z]
    })
}

fn sheet(s: NurbsSurface<3>) -> (Brep, FaceId) {
    let m = scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default())).unwrap();
    (m.body, m.faces)
}

fn block(size: [f64; 3]) -> Brep {
    made::block(&Frame::WORLD, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn run(body: &Brep, m: &SurfaceMorph, faces: Faces<'_>, aim: f64) -> Result<Brep, MorphError> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = morph(body, m, faces, mm(aim), &mut cx)?;
    // The contract judges solids; a sheet's faces bound no material.
    let solid = body.faces().all(|f| {
        let s = |side| f.shell(side).region().is_solid();
        s(FaceSide::Front) != s(FaceSide::Back)
    });
    if solid {
        contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("contract: {e:?}"));
    }
    Ok(done.body)
}

/// How many of the body's use and edge records are certified, and how many are not.
fn certified(b: &Brep) -> (usize, usize) {
    let uses = b.faces().flat_map(|f| {
        f.uses()
            .map(|u| u.record().bound.as_deref().copied())
            .collect::<Vec<_>>()
    });
    let edges = b.edges().map(|e| e.accuracy().copied());
    let (mut yes, mut no) = (0, 0);
    for r in uses.chain(edges).flatten() {
        if matches!(r.basis, Basis::Certified(_)) {
            yes += 1;
        } else {
            no += 1;
        }
    }
    (yes, no)
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    let mut budget = Budget::unlimited();
    volume(b, acc, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn surface_area(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    let mut budget = Budget::unlimited();
    area(b, acc, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

fn at(m: &SurfaceMorph, p: Point3) -> Result<Point3, MorphError> {
    m.map(p, &mut Budget::unlimited(), &Stop::new())
}

fn kinds(b: &Brep) -> Vec<&'static str> {
    b.faces()
        .map(|f| match f.surface() {
            Surface::Plane(_) => "plane",
            Surface::Cylinder(_) => "cylinder",
            Surface::Nurbs(_) => "nurbs",
            _ => "other",
        })
        .collect()
}

fn points(b: &Brep) -> Vec<Point3> {
    b.vertices().map(scx_brep::Vertex::point).collect()
}

#[track_caller]
fn near(a: Point3, b: Point3, tol: f64) {
    assert!(a.distance(b) <= tol, "{a:?} vs {b:?}");
}

/// The pin's `identity_surface_map_preserves_box_volume`, held to the closed form and to
/// the exact kinds.
#[test]
fn identity_keeps_the_block() {
    let d = square(0.0, 10.0);
    let m = map(
        reference(xy(), d),
        reference(xy(), d),
        Projection::Normal,
        Carry::NormalToNormal,
        1.0,
    );
    let b = block([10.0, 10.0, 4.0]);
    let out = run(&b, &m, Faces::All, 1e-2).unwrap();
    assert!((vol(&out) - 400.0).abs() <= 1e-9);
    assert!(kinds(&out).iter().all(|k| *k == "plane"));
    assert_eq!(points(&out), points(&b));
}

/// A plane carried to a parallel plane 5 above is the translation by 5: the volume, the
/// kinds and every vertex exactly so, and the pointwise map agrees.
#[test]
fn parallel_planes_translate() {
    let d = square(0.0, 10.0);
    let up = plane_at(Point3::new(0.0, 0.0, 5.0), Vec3::new(1.0, 0.0, 0.0));
    let m = map(
        reference(xy(), d),
        reference(up, d),
        Projection::Normal,
        Carry::NormalToNormal,
        1.0,
    );
    let b = block([10.0, 10.0, 4.0]);
    let out = run(&b, &m, Faces::All, 1e-2).unwrap();
    assert!((vol(&out) - 400.0).abs() <= 1e-9);
    assert!(kinds(&out).iter().all(|k| *k == "plane"));
    for (p, q) in points(&b).into_iter().zip(points(&out)) {
        near(q, p + Vec3::new(0.0, 0.0, 5.0), 1e-12);
        near(at(&m, p).unwrap(), q, 1e-12);
    }
}

/// PF2329 (research 98): a body flush with the base's domain whose top edge along `y = 0`
/// is recorded 1e-3 still reads as inside it, so the parallel planes move it by the exact
/// translation: the box taken back off each face is its rim's growth, not the faces'
/// accuracies (which no longer hold an edge's record).
#[test]
fn a_recorded_edge_keeps_a_flush_body_inside_the_domain() {
    let d = square(0.0, 10.0);
    let up = plane_at(Point3::new(0.0, 0.0, 5.0), Vec3::new(1.0, 0.0, 0.0));
    let m = map(
        reference(xy(), d),
        reference(up, d),
        Projection::Normal,
        Carry::NormalToNormal,
        1.0,
    );
    let plain = block([10.0, 10.0, 4.0]);
    let top = plain
        .edges()
        .find(|e| {
            e.bounding_box().is_some_and(|b| {
                let m = b.mid();
                m.y.abs() < 1e-2 && (m.z - 4.0).abs() < 1e-2
            })
        })
        .unwrap();
    let mut e = plain.edit();
    e.edge_mut(top.id()).unwrap().accuracy = Some(std::sync::Arc::new(scx_num::cert::Recorded {
        acc: scx_num::units::Accuracy::new(mm(1e-3)).unwrap(),
        basis: Basis::Measured,
    }));
    let (b, _) = e.finish(&Document::default()).unwrap();
    assert!(
        b.bounding_box().is_some_and(|x| x.min().y < -1e-3),
        "the body's box holds the edge's record"
    );
    let out = run(&b, &m, Faces::All, 1e-2).unwrap();
    assert!((vol(&out) - 400.0).abs() <= 1e-9);
    assert!(kinds(&out).iter().all(|k| *k == "plane"));
    for (p, q) in points(&b).into_iter().zip(points(&out)) {
        near(q, p + Vec3::new(0.0, 0.0, 5.0), 1e-12);
    }
}

/// A plane carried to a congruent plane turned a quarter about `z` and moved to `x = 20` is
/// that rotation: every vertex lands where the pointwise map sends it.
#[test]
fn turned_plane_rotates() {
    let d = square(0.0, 10.0);
    let turned = plane_at(Point3::new(20.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let m = map(
        reference(xy(), d),
        reference(turned, d),
        Projection::Normal,
        Carry::NormalToNormal,
        1.0,
    );
    let b = block([10.0, 10.0, 4.0]);
    let out = run(&b, &m, Faces::All, 1e-2).unwrap();
    assert!((vol(&out) - 400.0).abs() <= 1e-9);
    assert!(kinds(&out).iter().all(|k| *k == "plane"));
    for (p, q) in points(&b).into_iter().zip(points(&out)) {
        near(q, Point3::new(20.0 - p.y, p.x, p.z), 1e-12);
        near(at(&m, p).unwrap(), q, 1e-12);
    }
}

/// Every way to read the control: swapped or not, each coordinate flipped or not.
fn matches() -> [UvMatch; 8] {
    core::array::from_fn(|i| UvMatch {
        swap: i & 1 != 0,
        flip_u: i & 2 != 0,
        flip_v: i & 4 != 0,
    })
}

/// Where the share `(a, b)` of the base's domain lies on the control's: swapped, then flipped.
fn read(m: UvMatch, (a, b): (f64, f64)) -> (f64, f64) {
    let (a, b) = if m.swap { (b, a) } else { (a, b) };
    (
        if m.flip_u { 1.0 - a } else { a },
        if m.flip_v { 1.0 - b } else { b },
    )
}

/// The map between two squares, with every match and either side of the control up: each
/// point's image, and the block's. A match that turns the square is a rotation, and the block
/// stays exact; one that mirrors it turns the block inside out, and is refused.
#[test]
fn every_match_between_planes_is_its_closed_form() {
    let d = square(0.0, 10.0);
    for m in matches() {
        for up in [true, false] {
            let side = if up { 1.0 } else { -1.0 };
            let control = Reference::new(
                plane_at(Point3::new(30.0, 0.0, 5.0), Vec3::new(1.0, 0.0, 0.0)),
                d,
                up,
            )
            .unwrap();
            let map = SurfaceMorph::new(
                reference(xy(), d),
                control,
                Projection::Normal,
                Carry::NormalToNormal,
                m,
                1.0,
            )
            .unwrap();
            let image = |p: Point3| {
                let (a, b) = read(m, (p.x / 10.0, p.y / 10.0));
                Point3::new(30.0 + 10.0 * a, 10.0 * b, 5.0 + side * p.z)
            };
            for p in [
                Point3::new(1.0, 2.0, 0.0),
                Point3::new(7.0, 3.0, 2.0),
                Point3::new(0.0, 10.0, -1.0),
            ] {
                near(at(&map, p).unwrap(), image(p), 1e-12);
            }
            let body = made::block(
                &Frame::new(
                    Point3::new(1.0, 2.0, 0.0),
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
                [6.0, 3.0, 2.0].map(mm),
                &Document::default(),
            )
            .unwrap()
            .body;
            let mirrored = (m.swap != (m.flip_u != m.flip_v)) == up;
            let got = run(&body, &map, Faces::All, 1e-3);
            if mirrored {
                let e = got.map(|b| (vol(&b), kinds(&b))).unwrap_err();
                assert!(
                    matches!(e, MorphError::Refused(MorphRefusal::Inverted { .. })),
                    "{m:?}, {up}: {e}"
                );
                continue;
            }
            let out = got.unwrap_or_else(|e| panic!("{m:?}, {up}: {e}"));
            assert!(kinds(&out).iter().all(|k| *k == "plane"), "{m:?}, {up}");
            assert!((vol(&out) - 36.0).abs() <= 1e-9, "{m:?}, {up}");
            assert_eq!(points(&body).len(), points(&out).len());
            for (p, q) in points(&body).into_iter().zip(points(&out)) {
                near(q, image(p), 1e-12);
            }
        }
    }
}

/// A sheet carried onto a hill that is not the same any two ways round, with every match, whole
/// and by half: its corners, and points all over its new surface, lie where the closed form puts
/// them, and every record of the fit is certified. The certificate reads the match for itself.
#[test]
fn every_match_onto_a_hill_is_its_closed_form() {
    let d = square(0.0, 1.0);
    // z = 6 a^2 b (1 - b) at (10 a, 10 b)
    let hill = nurbs(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], |i, j| {
        let z = if i == 2 && j == 1 { 3.0 } else { 0.0 };
        [i as f64 * 5.0, j as f64 * 5.0, z]
    });
    // [1, 5] x [2, 4]
    let (body, _) = sheet(nurbs(1, &[0.0, 0.0, 1.0, 1.0], |i, j| {
        [1.0 + i as f64 * 4.0, 2.0 + j as f64 * 2.0, 0.0]
    }));
    for m in matches() {
        for scale in [1.0, 0.5] {
            let map = SurfaceMorph::new(
                reference(Surface::Nurbs(flat(10.0).into()), d),
                reference(Surface::Nurbs(hill.clone().into()), d),
                Projection::Normal,
                Carry::Translate,
                m,
                scale,
            )
            .unwrap();
            let image = |x: f64, y: f64| {
                let (a, b) = read(m, (x / 10.0, y / 10.0));
                let full = Point3::new(10.0 * a, 10.0 * b, 6.0 * a * a * b * (1.0 - b));
                let from = Point3::new(x, y, 0.0);
                from + (full - from) * scale
            };
            let out = run(&body, &map, Faces::All, 1e-3)
                .unwrap_or_else(|e| panic!("{m:?}, {scale}: {e}"));
            assert!(certified(&out).0 > 0, "{m:?}, {scale}");
            assert_eq!(certified(&out).1, 0, "{m:?}, {scale}");
            assert_eq!(points(&body).len(), points(&out).len());
            for (p, q) in points(&body).into_iter().zip(points(&out)) {
                near(at(&map, p).unwrap(), image(p.x, p.y), 1e-9);
                near(q, image(p.x, p.y), 1e-3);
            }
            let face = out.faces().next().unwrap();
            for i in 0..=8 {
                for j in 0..=8 {
                    let (u, v) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
                    let q = face.surface().point(Point2::new(u, v));
                    near(q, image(1.0 + 4.0 * u, 2.0 + 2.0 * v), 2e-3);
                }
            }
        }
    }
}

/// The pin's `dome_control_surface_shapes_box_and_sheet`: the centre rises to the peak; the
/// normal carry grows the block (Steiner); the shear keeps its volume by Cavalieri's
/// principle, to the fits' reach (each face within a quarter of the aim of the true sheared
/// face, so the volume within area times that); and a flat sheet takes the dome's shape.
#[test]
fn dome_shapes_block_and_sheet() {
    let (base, bf) = sheet(flat(10.0));
    let (control, cf) = sheet(dome(10.0, 3.0));
    let base = Reference::of_face(&base, bf).unwrap();
    let control = Reference::of_face(&control, cf).unwrap();
    let normal = map(
        base.clone(),
        control.clone(),
        Projection::Normal,
        Carry::NormalToNormal,
        1.0,
    );
    let mid = at(&normal, Point3::new(5.0, 5.0, 0.0)).unwrap();
    near(mid, Point3::new(5.0, 5.0, 3.0), 1e-9);

    let aim = 1e-2;
    let b = block([10.0, 10.0, 2.0]);
    let grown = run(&b, &normal, Faces::All, aim).unwrap();
    let v = vol(&grown);
    assert!(v > 220.0 && v < 360.0, "normal carry volume {v}");

    let shear = map(base, control, Projection::Normal, Carry::Translate, 1.0);
    let sheared = run(&b, &shear, Faces::All, aim).unwrap();
    let reach = surface_area(&sheared) * aim / 4.0;
    let v = vol(&sheared);
    assert!(
        (v - 200.0).abs() <= reach,
        "Cavalieri volume {v}, reach {reach}"
    );

    let (s, _) = sheet(flat(10.0));
    let domed = run(&s, &normal, Faces::All, aim).unwrap();
    let f = domed.faces().next().unwrap();
    let top = f.surface().point(Point2::new(0.5, 0.5));
    assert!((top.z - 3.0).abs() <= aim, "sheet centre {top:?}");
}

/// `PF26b`: on a curved-kind base wider than the body (every foot inside its domain, proved
/// by Krawczyk), the shear onto the dome is certified: every use and edge record of the
/// moved block certified, the volume Cavalieri's 200 within the fits' reach.
#[test]
fn shear_over_a_wide_base_is_certified() {
    let wide = nurbs(1, &[0.0, 0.0, 1.0, 1.0], |i, j| {
        [i as f64 * 20.0 - 5.0, j as f64 * 20.0 - 5.0, 0.0]
    });
    let (base, bf) = sheet(wide);
    let (control, cf) = sheet(dome(20.0, 3.0));
    let m = map(
        Reference::of_face(&base, bf).unwrap(),
        Reference::of_face(&control, cf).unwrap(),
        Projection::Normal,
        Carry::Translate,
        1.0,
    );
    let aim = 1e-2;
    let out = run(&block([10.0, 10.0, 2.0]), &m, Faces::All, aim).unwrap();
    let (yes, no) = certified(&out);
    assert!(yes > 0 && no == 0, "certified {yes}, not {no}");
    let reach = surface_area(&out) * aim / 4.0;
    let v = vol(&out);
    assert!(
        (v - 200.0).abs() <= reach,
        "Cavalieri volume {v}, reach {reach}"
    );
}

/// The pin's `cell_interior_bump_vanishing_on_initial_grid_lines_is_captured`: a bump
/// strictly inside the first cell of the `5 x 5` grid, zero on every grid line, is caught.
#[test]
fn bump_inside_a_cell_is_caught() {
    let knots = [
        0.0, 0.0, 0.0, 0.0, 0.0625, 0.125, 0.1875, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0,
    ];
    let greville: Vec<f64> = (0..10)
        .map(|i| (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0)
        .collect();
    let bump = nurbs(3, &knots, |i, j| {
        let z = if i == 3 && j == 3 { 4.0 } else { 0.0 };
        [greville[i] * 10.0, greville[j] * 10.0, z]
    });
    let m = map(
        reference(xy(), square(0.0, 10.0)),
        reference(Surface::Nurbs(bump.into()), square(0.0, 1.0)),
        Projection::Normal,
        Carry::Translate,
        1.0,
    );
    let peak = at(&m, Point3::new(1.25, 1.25, 0.0)).unwrap();
    assert!(peak.z > 0.5, "bump {}", peak.z);
    assert!(at(&m, Point3::new(2.5, 2.5, 0.0)).unwrap().z.abs() <= 1e-12);

    let aim = 1e-2;
    let (s, _) = sheet(flat(10.0));
    let out = run(&s, &m, Faces::All, aim).unwrap();
    assert_eq!(certified(&out).1, 0, "a plane base's records are certified");
    let got = out
        .faces()
        .next()
        .unwrap()
        .surface()
        .point(Point2::new(0.125, 0.125));
    assert!(
        (got.z - peak.z).abs() <= aim,
        "got {}, want {}",
        got.z,
        peak.z
    );
}

/// The pin's `zero_scale_and_identity_preserve_exact_cylinder_analytics`.
#[test]
fn zero_scale_and_identity_keep_the_cylinder() {
    let doc = Document::default();
    let frame = Frame::new(
        Point3::new(5.0, 5.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl = made::cylinder(&frame, mm(3.0), mm(4.0), &doc).unwrap().body;
    let (b, bf) = sheet(flat(10.0));
    let (d, df) = sheet(dome(10.0, 3.0));
    let (b2, bf2) = sheet(flat(10.0));
    let base = Reference::of_face(&b, bf).unwrap();
    let zero = SurfaceMorph::new(
        base.clone(),
        Reference::of_face(&d, df).unwrap(),
        Projection::Normal,
        Carry::NormalToNormal,
        UvMatch::SAME,
        0.0,
    )
    .unwrap();
    let out = run(&cyl, &zero, Faces::All, 1e-2).unwrap();
    assert!(kinds(&out).contains(&"cylinder"));
    assert_eq!(points(&out), points(&cyl));

    let same = map(
        base,
        Reference::of_face(&b2, bf2).unwrap(),
        Projection::Normal,
        Carry::NormalToNormal,
        1.0,
    );
    let out = run(&cyl, &same, Faces::All, 1e-2).unwrap();
    assert!(kinds(&out).contains(&"cylinder"));
    assert!((vol(&out) - core::f64::consts::PI * 36.0).abs() <= 1e-9);
}

/// The map of an identical base and control (two copies of the flat sheet `[0, 10]^2`)
/// projected along +z, and the cylinder of radius 2 and height 4 about `(x, 5)`.
fn directional_identity(x: f64) -> (SurfaceMorph, Brep) {
    let doc = Document::default();
    let along = Projection::Along {
        direction: direction(Vec3::new(0.0, 0.0, 1.0)).unwrap(),
        within: mm(1e-6),
    };
    let (b, bf) = sheet(flat(10.0));
    let (b2, bf2) = sheet(flat(10.0));
    let same = map(
        Reference::of_face(&b, bf).unwrap(),
        Reference::of_face(&b2, bf2).unwrap(),
        along,
        Carry::Translate,
        1.0,
    );
    let frame = Frame::new(
        Point3::new(x, 5.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    (
        same,
        made::cylinder(&frame, mm(2.0), mm(4.0), &doc).unwrap().body,
    )
}

/// An identical base and control under a direction (the pin's `exact_rigid_matrix` with a
/// directional projection): every point of the body's box is proved to project onto the
/// base, so the body is the identity image, its exact wall and vertices kept.
#[test]
fn directional_identity_keeps_the_cylinder() {
    let (same, inside) = directional_identity(5.0);
    let out = run(&inside, &same, Faces::All, 1e-2).unwrap();
    assert!(kinds(&out).contains(&"cylinder"));
    assert_eq!(points(&out), points(&inside));
    assert!((vol(&out) - core::f64::consts::PI * 16.0).abs() <= 1e-9);
}

/// The same map on a cylinder reaching past the base's side: no identity, and its points
/// that miss the base refuse.
#[test]
fn directional_identity_needs_the_body_over_the_base() {
    let (same, past) = directional_identity(8.5);
    assert_eq!(
        run(&past, &same, Faces::All, 1e-2).err(),
        Some(MorphError::Refused(MorphRefusal::Miss))
    );
}

/// The pin's `directional_projection_encloses_a_box_inside_the_domain` (#27527): along `+z`
/// from a plane onto itself, a box inside the domain is the identity image, its volume kept
/// to the closed form and its exact planes kept.
#[test]
fn directional_projection_keeps_a_block_inside_the_domain() {
    let d = square(0.0, 10.0);
    let along = Projection::Along {
        direction: direction(Vec3::new(0.0, 0.0, 1.0)).unwrap(),
        within: mm(1e-4),
    };
    let m = map(
        reference(xy(), d),
        reference(xy(), d),
        along,
        Carry::Translate,
        1.0,
    );
    let frame = Frame::new(
        Point3::new(2.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = made::block(&frame, [6.0, 6.0, 1.0].map(mm), &Document::default())
        .unwrap()
        .body;
    let out = run(&b, &m, Faces::All, 1e-4).unwrap();
    assert!(kinds(&out).iter().all(|k| *k == "plane"));
    assert_eq!(points(&out), points(&b));
    assert!((vol(&out) - 36.0).abs() <= 1e-9, "volume {}", vol(&out));
}

/// The pin's `oblique_direction_normal_to_normal_on_one_plane_is_not_the_identity`
/// (#27527): along `d = (1, 0, 1)/sqrt 2` onto `z = 0` and back up the normal,
/// `(x, y, z)` goes to `(x - z, y, sqrt 2 z)`, a shear that scales volumes by `sqrt 2`; an
/// identical base and control are not the identity under it.
#[test]
fn oblique_normal_to_normal_on_one_plane_is_not_the_identity() {
    let d = square(0.0, 10.0);
    let along = Projection::Along {
        direction: direction(Vec3::new(1.0, 0.0, 1.0)).unwrap(),
        within: mm(1e-4),
    };
    let m = map(
        reference(xy(), d),
        reference(xy(), d),
        along,
        Carry::NormalToNormal,
        1.0,
    );
    let root2 = core::f64::consts::SQRT_2;
    near(
        at(&m, Point3::new(5.0, 5.0, 1.0)).unwrap(),
        Point3::new(4.0, 5.0, root2),
        1e-9,
    );
    let frame = Frame::new(
        Point3::new(4.0, 4.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = made::block(&frame, [2.0, 2.0, 1.0].map(mm), &Document::default())
        .unwrap()
        .body;
    let out = run(&b, &m, Faces::All, 1e-4).unwrap();
    assert!(
        (vol(&out) - 4.0 * root2).abs() <= 1e-6,
        "volume {}",
        vol(&out)
    );
}

/// The pin's `directional_projection_rejects_misses_and_accepts_tiny_scale_directions`.
#[test]
fn direction_hits_and_misses() {
    assert!(direction(Vec3::new(0.0, 0.0, 1e-13)).is_some());
    assert!(direction(Vec3::new(0.0, 0.0, 1e200)).is_some());
    assert!(direction(Vec3::new(0.0, 0.0, 0.0)).is_none());
    assert!(direction(Vec3::new(f64::NAN, 0.0, 1.0)).is_none());

    let d = square(0.0, 1.0);
    let along = Projection::Along {
        direction: direction(Vec3::new(0.0, 0.0, 1e-13)).unwrap(),
        within: mm(1e-4),
    };
    let m = map(
        reference(xy(), d),
        reference(xy(), d),
        along,
        Carry::Translate,
        1.0,
    );
    near(
        at(&m, Point3::new(0.5, 0.5, 1.0)).unwrap(),
        Point3::new(0.5, 0.5, 1.0),
        1e-9,
    );
    assert_eq!(
        at(&m, Point3::new(2.0, 0.5, 1.0)),
        Err(MorphError::Refused(MorphRefusal::Miss))
    );
}

/// A slanted direction onto a plane lands where the line meets it: the shear along it.
#[test]
fn slanted_direction_meets_the_plane() {
    let d = square(-10.0, 10.0);
    let up = plane_at(Point3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let along = Projection::Along {
        direction: direction(Vec3::new(1.0, 0.0, 1.0)).unwrap(),
        within: mm(1e-6),
    };
    let m = map(
        reference(xy(), d),
        reference(up, d),
        along,
        Carry::NormalToNormal,
        1.0,
    );
    // The line through (1, 2, 3) along (1, 0, 1) meets z = 0 at (-2, 2, 0); h = 3 sqrt 2 along
    // the direction goes along +z on the control at (-2, 2, 1), and nothing is left across.
    let q = at(&m, Point3::new(1.0, 2.0, 3.0)).unwrap();
    near(q, Point3::new(-2.0, 2.0, 1.0 + 3.0 * 2f64.sqrt()), 1e-9);
}

/// Half the way: the image is the midpoint of the point and its full image.
#[test]
fn scale_interpolates() {
    let (b, bf) = sheet(flat(10.0));
    let (c, cf) = sheet(dome(10.0, 3.0));
    let base = Reference::of_face(&b, bf).unwrap();
    let control = Reference::of_face(&c, cf).unwrap();
    let full = map(
        base.clone(),
        control.clone(),
        Projection::Normal,
        Carry::Translate,
        1.0,
    );
    let half = map(base, control, Projection::Normal, Carry::Translate, 0.5);
    let p = Point3::new(3.0, 4.0, 1.0);
    let f = at(&full, p).unwrap();
    near(at(&half, p).unwrap(), p + (f - p) * 0.5, 1e-12);
}

/// Only the top of a block moving 5 tears its four side edges: refused, naming one.
#[test]
fn partial_motion_that_tears_is_refused() {
    let doc = Document::default();
    let m = made::block(&Frame::WORLD, [10.0, 10.0, 4.0].map(mm), &doc).unwrap();
    let d = square(0.0, 10.0);
    let up = plane_at(Point3::new(0.0, 0.0, 5.0), Vec3::new(1.0, 0.0, 0.0));
    let shift = map(
        reference(xy(), d),
        reference(up, d),
        Projection::Normal,
        Carry::NormalToNormal,
        1.0,
    );
    let top = [m.faces.top];
    assert!(matches!(
        run(&m.body, &shift, Faces::Only(&top), 1e-2),
        Err(MorphError::Refused(MorphRefusal::Tears { .. }))
    ));
    // The identity on the top alone is the body.
    let same = map(
        reference(xy(), d),
        reference(xy(), d),
        Projection::Normal,
        Carry::NormalToNormal,
        1.0,
    );
    let out = run(&m.body, &same, Faces::Only(&top), 1e-2).unwrap();
    assert_eq!(points(&out), points(&m.body));
}

/// A partial morph whose motion vanishes on the chosen face's boundary moves only that
/// face: a bump in the middle of a block's top, zero at its rim.
#[test]
fn partial_bump_on_the_top() {
    let doc = Document::default();
    let m = made::block(&Frame::WORLD, [10.0, 10.0, 4.0].map(mm), &doc).unwrap();
    // The bump: the quadratic dome on [0, 10]^2, zero on the rim, peak 1 at the centre.
    let m2 = map(
        reference(xy(), square(0.0, 10.0)),
        reference(Surface::Nurbs(dome(10.0, 1.0).into()), square(0.0, 1.0)),
        Projection::Normal,
        Carry::Translate,
        1.0,
    );
    let top = [m.faces.top];
    let aim = 1e-2;
    let out = run(&m.body, &m2, Faces::Only(&top), aim).unwrap();
    assert_eq!(points(&out), points(&m.body));
    assert_eq!(
        certified(&out).1,
        0,
        "the kept edges and the fit are proved"
    );
    // The dome's volume over the square: the mean of the biquadratic Bezier patch's heights,
    // (1/3)^2 of the centre pole's 4, times 100.
    let gain = 100.0 * 4.0 / 9.0;
    let reach = surface_area(&out) * aim / 4.0;
    let v = vol(&out);
    assert!(
        (v - 400.0 - gain).abs() <= reach,
        "volume {v}, want {}",
        400.0 + gain
    );
}

#[test]
fn refusals_are_typed() {
    let d = square(0.0, 10.0);
    assert_eq!(
        Reference::new(
            xy(),
            Extent2d::from_bounds(0.0, 0.0, 0.0, 1.0).unwrap(),
            true
        ),
        Err(MorphRefusal::DegenerateDomain)
    );
    assert_eq!(
        SurfaceMorph::new(
            reference(xy(), d),
            reference(xy(), d),
            Projection::Normal,
            Carry::Translate,
            UvMatch::SAME,
            f64::NAN
        )
        .err(),
        Some(MorphRefusal::Scale)
    );
    let along = Projection::Along {
        direction: direction(Vec3::new(0.0, 0.0, 1.0)).unwrap(),
        within: mm(0.0),
    };
    assert_eq!(
        SurfaceMorph::new(
            reference(xy(), d),
            reference(xy(), d),
            along,
            Carry::Translate,
            UvMatch::SAME,
            1.0
        )
        .err(),
        Some(MorphRefusal::Within)
    );
    let m = map(
        reference(xy(), d),
        reference(xy(), d),
        Projection::Normal,
        Carry::Translate,
        1.0,
    );
    assert_eq!(
        run(&block([1.0, 1.0, 1.0]), &m, Faces::All, 0.0).err(),
        Some(MorphError::Refused(MorphRefusal::Aim))
    );
    assert_eq!(
        at(&m, Point3::new(f64::INFINITY, 0.0, 0.0)),
        Err(MorphError::Refused(MorphRefusal::NotFinite))
    );
}
