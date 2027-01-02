// Written for solidcorex. Apache-2.0.
//! `sweep_selected` truth: a body's own faces, edges and vertices swept one dimension higher
//! and kept in the body (the pin's `non_manifold_sweep` and
//! `non_manifold_rotational_sweep`). Counts are the pin's `issue_1462_sweep_attributes.rs`
//! (11 faces and 20 edges for a box with one face swept out of it, either way). Each size is
//! the closed form:
//!
//! - a face of area `A` slid by `v` across its plane fills `A |v . n|`;
//! - a `w x l` face turned a quarter turn about a line in its plane, at distances `r0..r1`,
//!   fills `pi / 4 (r1^2 - r0^2) l`;
//! - an edge of length `L` slid by `v` sweeps the parallelogram `|L x v|`;
//! - a vertex slid by `v` sweeps `|v|`, and one at distance `r` turned by `a` sweeps `r a`.
//!
//! The pin's refusals (not upstream) are typed: a face slid into its body, one kept in its
//! plane, an edge slid onto the body; and so are what this build does not sweep.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_4, PI, SQRT_2, TAU};

use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_make::{
    Motion, Selection, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, block, cone,
    cylinder, sweep_selected, torus,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

fn doc() -> Document {
    Document::default()
}

fn cube(side: f64) -> Brep {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let s = Length::from_mm(side);
    block(&frame, [s, s, s], &mut cx).unwrap().body
}

fn run(body: &Brep, sel: &Selection<'_>, motion: &Motion) -> Result<Brep, SweepSolidError> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = sweep_selected(body, sel, motion, &mut cx)?;
    // The body's own faces and edges keep their identity (live, not removed nor split).
    let changes = done.changes();
    for f in body.faces() {
        let id = f.id();
        assert!(done.body.face(id).is_some(), "face {id:?} lost");
        assert!(!changes.faces.removed.contains(&id) && changes.faces.split_of(id).is_none());
    }
    for e in body.edges() {
        let id = e.id();
        assert!(done.body.edge(id).is_some(), "edge {id:?} lost");
        assert!(!changes.edges.removed.contains(&id) && changes.edges.split_of(id).is_none());
    }
    Ok(done.into_body())
}

fn accuracy() -> scx_mass::RelAccuracy {
    scx_mass::RelAccuracy::new(1e-10).unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        accuracy(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn face_areas(b: &Brep) -> f64 {
    b.faces()
        .map(|f| {
            scx_mass::face_area(
                f,
                accuracy(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

fn wire_lengths(b: &Brep) -> Vec<f64> {
    b.edges()
        .filter(|e| e.is_wire())
        .map(|e| {
            scx_mass::edge_length(e, accuracy(), &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .value
        })
        .collect()
}

fn solid_regions(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

#[track_caller]
fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-8 * want.abs().max(1.0),
        "got {got}, closed form {want}"
    );
}

/// The face whose plane has normal `±n` and holds the point at `d` along `n`.
fn face_on(b: &Brep, n: Vec3, d: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                let o = p.frame().origin();
                z.cross(n).length() < 1e-12 && (Vec3::new(o.x, o.y, o.z).dot(n) - d).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// The edge whose midpoint is `m`.
fn edge_at(b: &Brep, m: Point3) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            curve
                .point(0.5 * (interval.min() + interval.max()))
                .distance(m)
                < 1e-9
        })
        .unwrap()
        .id()
}

fn vertex_at(b: &Brep, p: Point3) -> VertexId {
    b.vertices()
        .find(|v| v.point().distance(p) < 1e-9)
        .unwrap()
        .id()
}

fn faces(f: &[FaceId]) -> Selection<'_> {
    Selection {
        faces: f,
        ..Selection::default()
    }
}

fn refusal(r: Result<Brep, SweepSolidError>) -> SweepSolidRefusal {
    match r {
        Err(SweepSolidError::Refused(why)) => why,
        other => panic!("not refused: {other:?}"),
    }
}

fn unsupported(r: Result<Brep, SweepSolidError>) -> SweepSolidUnsupported {
    match r {
        Err(SweepSolidError::Unsupported(why)) => why,
        other => panic!("not unsupported: {other:?}"),
    }
}

/// The pin's `linear_sweep_of_a_tagged_face_carries_its_origins`: a box's bottom face slid
/// out of it along its outward normal, 5 down: the box and the block as two solids sharing
/// the face, 11 faces and 20 edges.
#[test]
fn a_face_slid_out_of_its_box_is_a_block_beside_it() {
    let b = cube(10.0);
    let bottom = [face_on(&b, Vec3::Z, 0.0)];
    let out = run(
        &b,
        &faces(&bottom),
        &Motion::Translate(Vec3::new(0.0, 0.0, -5.0)),
    )
    .unwrap();
    assert_eq!(out.faces().len(), 11);
    assert_eq!(out.edges().len(), 20);
    assert_eq!(out.vertices().len(), 12);
    assert_eq!(solid_regions(&out), 2);
    close(volume(&out), 1000.0 + 500.0);
}

/// An oblique slide fills the oblique prism: area times the slide's part across the face.
#[test]
fn a_face_slid_obliquely_fills_its_oblique_prism() {
    let b = cube(10.0);
    let top = [face_on(&b, Vec3::Z, 10.0)];
    let out = run(
        &b,
        &faces(&top),
        &Motion::Translate(Vec3::new(3.0, -2.0, 4.0)),
    )
    .unwrap();
    assert_eq!(solid_regions(&out), 2);
    close(volume(&out), 1000.0 + 100.0 * 4.0);
}

/// The pin's `revolve_of_a_tagged_face_carries_its_origins`: a 5-box's bottom face turned a
/// quarter turn out of the box about the line `y = -1, z = 0` (in the face's plane): the
/// quarter annulus `r` in `[1, 6]` over the face's 5 along the axis.
#[test]
fn a_face_turned_about_a_line_in_its_plane_is_a_quarter_ring() {
    let b = cube(5.0);
    let bottom = [face_on(&b, Vec3::Z, 0.0)];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, -1.0, 0.0),
        axis: Vec3::X,
        angle: -FRAC_PI_2,
    };
    let out = run(&b, &faces(&bottom), &turn).unwrap();
    assert_eq!(out.faces().len(), 11);
    assert_eq!(out.edges().len(), 20);
    assert_eq!(solid_regions(&out), 2);
    close(volume(&out), 125.0 + PI / 4.0 * (36.0 - 1.0) * 5.0);
}

/// An edge slid out of the box sweeps a parallelogram sheet hung on the box.
#[test]
fn an_edge_slid_out_of_its_box_hangs_a_face_on_it() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let sel = Selection {
        edges: &e,
        ..Selection::default()
    };
    let out = run(&b, &sel, &Motion::Translate(Vec3::new(0.0, -3.0, 4.0))).unwrap();
    assert_eq!(out.faces().len(), 7);
    assert_eq!(out.edges().len(), 15);
    assert_eq!(solid_regions(&out), 1);
    close(volume(&out), 1000.0);
    close(face_areas(&out), 600.0 + 10.0 * 5.0);
}

/// A vertex slid sweeps a wire segment as long as the slide.
#[test]
fn a_vertex_slid_is_a_wire_of_the_slide() {
    let b = cube(10.0);
    let v = [vertex_at(&b, Point3::new(10.0, 10.0, 10.0))];
    let sel = Selection {
        vertices: &v,
        ..Selection::default()
    };
    let out = run(&b, &sel, &Motion::Translate(Vec3::new(2.0, 3.0, 6.0))).unwrap();
    assert_eq!(out.faces().len(), 6);
    assert_eq!(out.vertices().len(), 9);
    let wires = wire_lengths(&out);
    assert_eq!(wires.len(), 1);
    close(wires[0], 7.0);
}

/// A vertex turned sweeps a wire arc: its distance from the axis times the angle.
#[test]
fn a_vertex_turned_is_a_wire_arc() {
    let b = cube(10.0);
    let v = [vertex_at(&b, Point3::new(10.0, 10.0, 10.0))];
    let sel = Selection {
        vertices: &v,
        ..Selection::default()
    };
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: FRAC_PI_3,
    };
    let out = run(&b, &sel, &turn).unwrap();
    let wires = wire_lengths(&out);
    assert_eq!(wires.len(), 1);
    close(wires[0], 200.0_f64.sqrt() * FRAC_PI_3);
}

#[test]
fn nothing_selected_is_refused_by_name() {
    let b = cube(10.0);
    let r = run(&b, &Selection::default(), &Motion::Translate(Vec3::Z));
    assert_eq!(refusal(r), SweepSolidRefusal::NothingSelected);
}

#[test]
fn a_face_not_in_the_body_is_refused_by_name() {
    let b = cube(10.0);
    let bottom = [face_on(&b, Vec3::Z, 0.0)];
    let grown = run(
        &b,
        &faces(&bottom),
        &Motion::Translate(Vec3::new(0.0, 0.0, -5.0)),
    )
    .unwrap();
    let foreign: Vec<FaceId> = grown
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| b.face(f).is_none())
        .collect();
    let r = run(&b, &faces(&foreign[..1]), &Motion::Translate(Vec3::Z));
    assert!(matches!(refusal(r), SweepSolidRefusal::NotInBody { .. }));
}

/// The pin's `FaceSweptIntoBody`: the top face slid down into its box.
#[test]
fn a_face_slid_into_its_body_is_refused() {
    let b = cube(10.0);
    let top = face_on(&b, Vec3::Z, 10.0);
    let r = run(
        &b,
        &faces(&[top]),
        &Motion::Translate(Vec3::new(0.0, 0.0, -1.0)),
    );
    match refusal(r) {
        SweepSolidRefusal::IntoBody { face, depth } => {
            assert_eq!(face, top);
            close(depth, 1.0);
        }
        other => panic!("{other:?}"),
    }
}

/// A face slid along its plane, and the pin's `FaceTurnedInItsPlane`: a face turned about
/// its normal.
#[test]
fn a_face_kept_in_its_plane_is_refused() {
    let b = cube(10.0);
    let top = [face_on(&b, Vec3::Z, 10.0)];
    let slid = run(
        &b,
        &faces(&top),
        &Motion::Translate(Vec3::new(1.0, 2.0, 0.0)),
    );
    assert!(matches!(
        refusal(slid),
        SweepSolidRefusal::InItsPlane { .. }
    ));
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: 0.5,
    };
    assert!(matches!(
        refusal(run(&b, &faces(&top), &turn)),
        SweepSolidRefusal::InItsPlane { .. }
    ));
}

/// The pin's `EdgeSweptOntoBody`: an edge slid into the box.
#[test]
fn an_edge_slid_onto_its_body_is_refused() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let sel = Selection {
        edges: &e,
        ..Selection::default()
    };
    let r = run(&b, &sel, &Motion::Translate(Vec3::new(0.0, 1.0, -1.0)));
    assert!(matches!(refusal(r), SweepSolidRefusal::OntoBody { .. }));
}

#[test]
fn a_vertex_on_the_axis_is_refused() {
    let b = cube(10.0);
    let v = [vertex_at(&b, Point3::new(0.0, 0.0, 0.0))];
    let sel = Selection {
        vertices: &v,
        ..Selection::default()
    };
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, -3.0),
        axis: Vec3::Z,
        angle: 1.0,
    };
    assert!(matches!(
        refusal(run(&b, &sel, &turn)),
        SweepSolidRefusal::OnAxis { .. }
    ));
}

/// A face turned about an axis off its plane that carries every point of it across the
/// plane one way: the solid between the face and its turned copy, walled by its edges'
/// surfaces of revolution (cylinders and planes for a square's sides). A point `p`
/// crosses at `f(p) = (p - o) . (n x a)` per radian, linear in `p`, so the solid fills
/// `|angle| |f(c)| A` (`c` the face's centre). Counts as the pin's quarter ring's: 11 faces
/// and 20 edges. A side square to the axis but off a plane through it sweeps a plane.
#[test]
fn a_face_turned_about_an_axis_off_its_plane_fills_its_sweep() {
    let b = cube(10.0);
    let bottom = [face_on(&b, Vec3::Z, 0.0)];
    let top = [face_on(&b, Vec3::Z, 10.0)];
    // The bottom down and out about the line `y = -1, z = -3` along x: `|f(c)| = 6`.
    let below = Motion::Turn {
        origin: Point3::new(0.0, -1.0, -3.0),
        axis: Vec3::X,
        angle: -1.0,
    };
    let out = run(&b, &faces(&bottom), &below).unwrap();
    assert_eq!(out.faces().len(), 11);
    assert_eq!(out.edges().len(), 20);
    assert_eq!(solid_regions(&out), 2);
    close(volume(&out), 1000.0 + 1.0 * 6.0 * 100.0);
    // The top up and over about the line `y = -5, z = 0` along x: `|f(c)| = 10`.
    let over = Motion::Turn {
        origin: Point3::new(0.0, -5.0, 0.0),
        axis: Vec3::X,
        angle: FRAC_PI_4,
    };
    let out = run(&b, &faces(&top), &over).unwrap();
    assert_eq!(out.faces().len(), 11);
    assert_eq!(solid_regions(&out), 2);
    close(volume(&out), 1000.0 + FRAC_PI_4 * 10.0 * 100.0);
    // About a line leaning out of the plane the sides along x turn to hyperboloids, which
    // the box's faces cut in closed form (each along the edge it leaves them by, a ruling
    // of the hyperboloid). The flux of the turn through the face is still linear in the
    // point: `|angle| A (a x (c - o)) . n` for the unit axis `a`, `20 / sqrt(5)` here.
    let leaning = Motion::Turn {
        origin: Point3::new(0.0, -5.0, 0.0),
        axis: Vec3::new(1.0, 0.0, 0.5),
        angle: FRAC_PI_4,
    };
    let out = run(&b, &faces(&top), &leaning).unwrap();
    let bad = scx_testkit::bodies::check::violations(
        &out.edit(),
        scx_testkit::bodies::check::Tolerance::default(),
    );
    assert!(bad.is_empty(), "{bad:?}");
    assert_eq!(out.faces().len(), 11);
    assert_eq!(out.edges().len(), 20);
    assert_eq!(solid_regions(&out), 2);
    close(
        volume(&out),
        1000.0 + FRAC_PI_4 * 100.0 * 20.0 / 5.0_f64.sqrt(),
    );
}

/// A frustum about z from `radii[0]` at `z = 0` to `radii[1]` at `z = 10`, and its wall.
fn frustum(radii: [f64; 2]) -> (Brep, FaceId) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let made = cone(
        &frame,
        radii.map(Length::from_mm),
        Length::from_mm(10.0),
        &mut cx,
    )
    .unwrap();
    let wall = made.faces.wall;
    (made.body, wall)
}

/// A frustum's conical wall slid up its axis: every point of it rises out of the body (its
/// normal leans up), so it sweeps the solid between the wall and its slid copy, walled by
/// the cylinders its rims slide along; its seam sweeps inside the piece and adds no face.
/// The pin gives the same solid (8 edges, the same volume) with a seventh face, its seam's
/// slid plane inside the piece (the piece on both sides). The volume is the frustum's,
/// `pi h (R^2 + R r + r^2) / 3`, and the piece's, `5` times the annulus the wall covers seen
/// along z, `pi (10^2 - 5^2)`.
#[test]
fn a_cone_wall_slid_up_its_axis_fills_the_sweep_beside_it() {
    let (b, wall) = frustum([10.0, 5.0]);
    let up = Motion::Translate(Vec3::new(0.0, 0.0, 5.0));
    let out = run(&b, &faces(&[wall]), &up).unwrap();
    let bad = scx_testkit::bodies::check::violations(
        &out.edit(),
        scx_testkit::bodies::check::Tolerance::default(),
    );
    assert!(bad.is_empty(), "{bad:?}");
    assert_eq!(out.faces().len(), 6);
    assert_eq!(out.edges().len(), 8);
    assert_eq!(solid_regions(&out), 2);
    close(volume(&out), PI * 10.0 * 175.0 / 3.0 + 5.0 * PI * 75.0);
}

/// PF1489: the proof that a curved face slid crosses itself one way spends the context's
/// budget, not one of its own.
#[test]
fn a_curved_slide_ends_by_the_contexts_budget() {
    let (b, wall) = frustum([10.0, 5.0]);
    let up = Motion::Translate(Vec3::new(0.0, 0.0, 5.0));
    let doc = doc();
    let (mut scratch, stop, settings) =
        (Scratch::new(), Stop::new(), Settings::new().with_budget(0));
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let err = sweep_selected(&b, &faces(&[wall]), &up, &mut cx).unwrap_err();
    assert_eq!(err.kind(), scx_num::error::ErrorKind::Exhausted, "{err:?}");
}

/// [`run`] for a curved face the slide carries across itself both ways: the body's face is
/// cut on its characteristic where the pieces' solids stand on it, so its own faces may be
/// split (into pieces one of which keeps the id); none is removed. Also the full check's
/// undecided list.
fn run_cut(body: &Brep, sel: &Selection<'_>, motion: &Motion) -> (Brep, Vec<scx_check::Undecided>) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = sweep_selected(body, sel, motion, &mut cx).unwrap();
    let changes = done.changes();
    for f in body.faces() {
        let id = f.id();
        assert!(done.body.face(id).is_some(), "face {id:?} lost");
        assert!(!changes.faces.removed.contains(&id));
    }
    let out = done.into_body();
    // The full check (the testkit's radial order reads first-order normals only, and the
    // silhouette wall is tangent to the face's pieces on their cut edge): every finding is
    // a face between two solid cells, which a cellular body has by design.
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        found
            .list
            .iter()
            .all(|f| matches!(f, scx_check::Finding::NotSolid { .. })),
        "{found:?}"
    );
    (out, found.undecided)
}

/// The cylinder of radius 2 and height 4 about z (the pin's probe `create_cylinder`), its
/// wall slid aslant by `(3, 1, 2)`. The pin builds 17 faces whose own Level2 check fails 18
/// times (docs/12 `curved-face-slid-both-ways-unchecked`). Here the wall is cut on its
/// silhouette and each piece sweeps its solid; the pieces' rim walls are oblique extrusions
/// of arcs, met with the cylinder, its slid copy and each other in closed form (PF2021). The
/// truth (docs/12): the union `U` of the cylinder `C` and what its wall `W` sweeps lies in
/// `C + [0, 1] v`, which fills `|C| + |v| A`, `A` the cylinder's shadow along `v`:
/// `16 pi + 2 (4 pi) + 2 R h sqrt(10)` (its ends `pi R^2` times `v_z`, its side `2 R h` times
/// `v`'s part across the axis). A point of the sum outside `U` reaches `C` back along the
/// slide only through the top (a point below the top meets the wall first): it lies at height
/// `z` in `(4, 6]`, crossing the top at `t = (z - 4) / 2`, and both that crossing and its start
/// `x - v` lie over the disc, so it lies over the lens of two discs `(1 - t) sqrt(10)` apart.
/// Integrated, that is `(2 / sqrt(10)) int_0^sqrt(10) L(s) ds` with
/// `L(s) = 2 R^2 acos(s / 2R) - (s / 2) sqrt(4 R^2 - s^2)`, whose antiderivative is closed.
#[test]
fn a_cylinder_wall_slid_aslant_is_its_closed_form() {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let made = cylinder(&frame, Length::from_mm(2.0), Length::from_mm(4.0), &mut cx).unwrap();
    let wall = made.faces.wall;
    let aslant = Motion::Translate(Vec3::new(3.0, 1.0, 2.0));
    let done = sweep_selected(&made.body, &faces(&[wall]), &aslant, &mut cx).unwrap();
    let changes = done.changes();
    for f in made.body.faces() {
        assert!(done.body.face(f.id()).is_some() && !changes.faces.removed.contains(&f.id()));
    }
    let out = done.into_body();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    // Every finding is a face between two solid cells, which a cellular body has by design.
    // The silhouette ruling's slid wall, a plane tangent to the cylinder along that ruling,
    // meets the top disc's rim tangentially at their shared vertex: the rim lies within the
    // allowance of the plane for about `sqrt(2 R allowed)` from it, which the check holds at
    // the vertex (row PF2062), so it is no touch.
    assert!(
        found
            .list
            .iter()
            .all(|f| matches!(f, scx_check::Finding::NotSolid { .. })),
        "{found:?}"
    );
    // Row PF2077: the slid plane of each silhouette ruling and the slid bottom rim's wall are
    // tangent along the slide of the bottom silhouette vertex, met in closed form (the rim
    // arc's extrusion cut by a plane along it, on its exact arcs), so the four plane and rim
    // wall pairs are decided rather than refused as procedural; that line leaves the rim
    // wall's corner at the vertex at about 19 degrees and is held there (the wedge hold), no
    // touch. At the silhouette vertices, where the cylinder, the plane and the rim walls are
    // all tangent, each pair's angle goes to zero at the edge's end; its order there is
    // proved by its certified first-order term (row PF2437), so nothing is left undecided.
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
    // `24 pi + 16 sqrt(10)` less the lens integral: about 112.80.
    let (r, h, a) = (2.0_f64, 4.0_f64, 10.0_f64.sqrt());
    let sum = PI * r * r * h + PI * r * r * 2.0 + 2.0 * r * h * a;
    let k = 4.0 * r * r;
    let cube = |x: f64| x * x.sqrt();
    let lens =
        2.0 * r * r * (a * scx_num::fmath::acos(a / (2.0 * r)) - (k - a * a).sqrt() + 2.0 * r)
            + (cube(k - a * a) - cube(k)) / 6.0;
    let truth = sum - 2.0 / a * lens;
    assert!((truth - 112.8).abs() < 0.01);
    assert!(solid_regions(&out) >= 3);
    close(volume(&out), truth);
}

/// A curved face slid across itself both ways (the pin's `non_manifold_sweep` gives no
/// solid there, docs/12 `curved-face-slid-both-ways-unchecked`, or refuses where an edge's
/// tangent runs along the slide): the face is cut on its characteristic, the plane where
/// `n . v` changes sign, and each piece sweeps the solid between it and its slid copy; the
/// pieces' solids overlap, and the cells keep their union with the body. A slide square to
/// the axis keeps every point at its height, so each cross-section of the union at height
/// `z` is the section of the body (a disc of radius `r(z)`) united with what its rim circle
/// sweeps: the disc's stadium, `pi r^2 + 2 r d` for a slide of length `d` (the rim sweeps the
/// stadium less the lens where the disc and its slid copy overlap, inside the disc). So a
/// cylinder of radius `R` and height `h` fills `h (pi R^2 + 2 R d)`, and a frustum of radii
/// `R` and `r` the frustum's own volume plus `2 d` times `h (R + r) / 2`.
#[test]
fn a_curved_face_slid_across_its_axis_is_cut_on_its_silhouette() {
    let (c, side) = frustum([5.0, 5.0]);
    for d in [4.0, 12.0] {
        let across = Motion::Translate(Vec3::new(d, 0.0, 0.0));
        let (out, undecided) = run_cut(&c, &faces(&[side]), &across);
        assert!(undecided.is_empty(), "{undecided:?}");
        assert!(solid_regions(&out) >= 3);
        close(volume(&out), 10.0 * (25.0 * PI + 10.0 * d));
    }
    let (b, wall) = frustum([10.0, 5.0]);
    let across = Motion::Translate(Vec3::new(5.0, 0.0, 0.0));
    let (out, undecided) = run_cut(&b, &faces(&[wall]), &across);
    // The plane wall leaves each silhouette ruling (and its slid copy) tangent to the cone's
    // pieces, so fins leave those edges in one direction: the full check orders them by how
    // the cone bends off the plane (row PF7645), and `run_cut` holds that it finds none wrong.
    assert!(undecided.is_empty(), "{undecided:?}");
    close(
        volume(&out),
        PI * 10.0 * 175.0 / 3.0 + 2.0 * 5.0 * 10.0 * 15.0 / 2.0,
    );
}

/// Curved faces not slid yet, by name: a cylinder's wall slid along its axis (the slide runs
/// along it), and a torus slid aslant (no tool cuts it into pieces each line along the slide
/// meets once).
#[test]
fn a_curved_face_slid_not_one_way_is_named() {
    let (c, side) = frustum([5.0, 5.0]);
    let up = Motion::Translate(Vec3::new(0.0, 0.0, 5.0));
    assert_eq!(
        unsupported(run(&c, &faces(&[side]), &up)),
        SweepSolidUnsupported::CurvedSlide { face: side }
    );
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let t = torus(&frame, Length::from_mm(10.0), Length::from_mm(2.0), &mut cx).unwrap();
    let ring = t.faces.face;
    let aslant = Motion::Translate(Vec3::new(1.0, 0.0, 5.0));
    assert_eq!(
        unsupported(run(&t.body, &faces(&[ring]), &aslant)),
        SweepSolidUnsupported::Surface { face: ring }
    );
}

/// Asserts that every finding of the Full check of a cellular sweep is `NotSolid`.
fn only_not_solid(out: &Brep) {
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let doc = doc();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(out, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        found
            .list
            .iter()
            .all(|f| matches!(f, scx_check::Finding::NotSolid { .. })),
        "{found:?}"
    );
}

/// A ring torus (`R = 10`, `r = 2`) slid along its axis by `h` both ways across it: the face
/// is cut on its equators' plane, where `n . z` changes sign, and each half (a graph over
/// the annulus `8 <= rho <= 12`) sweeps the solid between it and its slid copy. Each line
/// along the axis through the annulus meets the torus's solid in one segment and the union
/// in that segment lengthened by `h`: `2 pi^2 R r^2 + 4 pi R r h` (Pappus, and the annulus's
/// area times `h`). The body's face is cut where the pieces stand on it ([`run_cut`]).
#[test]
fn a_torus_slid_along_its_axis_is_cut_on_its_equators() {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let t = torus(&frame, Length::from_mm(10.0), Length::from_mm(2.0), &mut cx).unwrap();
    let ring = t.faces.face;
    for h in [5.0, -3.0] {
        let (out, _) = run_cut(
            &t.body,
            &faces(&[ring]),
            &Motion::Translate(Vec3::new(0.0, 0.0, h)),
        );
        close(
            volume(&out),
            2.0 * PI * PI * 10.0 * 4.0 + 4.0 * PI * 10.0 * 2.0 * h.abs(),
        );
    }
}

/// A ring torus (`R = 10`, `r = 2`) slid square to its axis by `h` both ways across it: the
/// face is cut on the meridian plane square to the slide and on the cylinder of radius `R`
/// (the top and bottom circles), and each of the four parts (met once by each line along
/// the slide) sweeps its own solid.
///
/// Truth: a line along x at height `z` and offset `y` meets the torus where `R - s <= rho <=
/// R + s`, `s = sqrt(r^2 - z^2)`: in one segment where `|y| >= a = R - s`, which the slide
/// lengthens by `|h|`, and in two segments a gap `2 sqrt(a^2 - y^2)` apart where `|y| < a`,
/// which it lengthens by `|h| + min(|h|, gap)`. So the union is the torus, `2 pi^2 R r^2`,
/// plus `|h|` times the shadow, `4 R r + pi r^2`, plus `int I(s) dz` with `I = int min(|h|,
/// gap) dy = |h| y0 + pi a^2 - 2 a^2 asin(y0 / a)`, `y0 = sqrt(max(0, a^2 - h^2 / 4))`,
/// taken over `z = r sin t` by Gauss-Legendre.
fn torus_slid_square(h: f64) -> (Brep, FaceId, f64) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let (big_r, r) = (10.0, 2.0);
    let t = torus(&frame, Length::from_mm(big_r), Length::from_mm(r), &mut cx).unwrap();
    let l = h.abs();
    let gap = |t: f64| {
        let s = r * scx_num::fmath::cos(t);
        let a = big_r - s;
        let y0 = (a * a - l * l / 4.0).max(0.0).sqrt();
        (l * y0 + PI * a * a - 2.0 * a * a * scx_num::fmath::asin(y0 / a)) * s
    };
    let want = 2.0 * PI * PI * big_r * r * r
        + l * (4.0 * big_r * r + PI * r * r)
        + gauss(gap, -FRAC_PI_2, FRAC_PI_2, 64);
    (t.body, t.faces.face, want)
}

/// [`torus_slid_square`] past the hole (`h = 30`): the four parts' solids meet the closed
/// form. The Full check of the result runs in the slow tier
/// ([`a_torus_slid_square_to_its_axis_checks_clean`]).
#[test]
fn a_torus_slid_square_to_its_axis_is_cut_into_four() {
    let (body, ring, want) = torus_slid_square(30.0);
    let slide = Motion::Translate(Vec3::new(30.0, 0.0, 0.0));
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = sweep_selected(&body, &faces(&[ring]), &slide, &mut cx).unwrap();
    // The ring face is cut into its four parts (split), never removed.
    assert!(done.body.face(ring).is_some());
    assert!(!done.changes().faces.removed.contains(&ring));
    close(volume(&done.into_body()), want);
}

/// [`torus_slid_square`] both ways (`h = 30`, `-26`) through the Full check: every finding
/// is a face between two solid cells, the pieces' contacts at the top and bottom circles'
/// points over the slide held at those vertices (row `PF2206`). About 30 s an `h`.
#[test]
#[ignore = "Full check of the slid torus, 30 s an h: CI's slow tier"]
fn a_torus_slid_square_to_its_axis_checks_clean() {
    for h in [30.0_f64, -26.0] {
        let (body, ring, want) = torus_slid_square(h);
        let (out, _) = run_cut(
            &body,
            &faces(&[ring]),
            &Motion::Translate(Vec3::new(h, 0.0, 0.0)),
        );
        close(volume(&out), want);
    }
}

/// [`torus_slid_square`] by less than the hole (`h = 5`): the parts' solids overlap in two
/// tori of one size side by side, met in closed form (row `PF2205`), each branch a cubic
/// (row `PF2246`: the polyline's sag put its crossing with the slid meridian's cylinder past
/// coincidence of the meridian, and the boolean refused the span there as undecided). The
/// union meets the closed form.
#[test]
fn a_torus_slid_square_by_less_than_its_hole_fills_its_sweep() {
    let (body, ring, want) = torus_slid_square(5.0);
    let slide = Motion::Translate(Vec3::new(5.0, 0.0, 0.0));
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = sweep_selected(&body, &faces(&[ring]), &slide, &mut cx).unwrap();
    assert!(done.body.face(ring).is_some());
    assert!(!done.changes().faces.removed.contains(&ring));
    close(volume(&done.into_body()), want);
}

/// [`a_torus_slid_square_by_less_than_its_hole_fills_its_sweep`] through the Full check:
/// every finding is a face between two solid cells. The faces tangent at the two tori's
/// nodes and at the slid cylinder's walls, whose rims leave the shared vertex at angles, are
/// held by the fan's transversal rims (row `PF2506`). KNOWN `ShellsTouch` findings remain
/// where a branch crosses a meridian the slid cylinder touches a torus along (`x = 0` and
/// `x = 5`): there two rims leave the vertex along one ray, which needs the second-order
/// route (`PF2506`, next slice). Each lies within 2e-2 of such a vertex. About three minutes.
#[test]
#[ignore = "Full check of the slid torus, about two and a half minutes: CI's slow tier"]
fn a_torus_slid_square_by_less_than_its_hole_checks() {
    let (body, ring, want) = torus_slid_square(5.0);
    let slide = Motion::Translate(Vec3::new(5.0, 0.0, 0.0));
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = sweep_selected(&body, &faces(&[ring]), &slide, &mut cx)
        .unwrap()
        .into_body();
    close(volume(&out), want);
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    let corners = |f: FaceId| -> Vec<(VertexId, Point3)> {
        out.face(f)
            .unwrap()
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .flat_map(|u| {
                let e = u.edge();
                [e.start(), e.end()]
            })
            .map(|v| (v.id(), v.point()))
            .collect()
    };
    for f in &found.list {
        match f {
            scx_check::Finding::NotSolid { .. } => {}
            // KNOWN (PF2506): a contact a shared vertex on a meridian holds, two rims along
            // one ray.
            scx_check::Finding::ShellsTouch { a, b, witness, .. } => {
                let of_b = corners(*b);
                let meridian = |p: &Point3| p.x.abs() < 1e-6 || (p.x - 5.0).abs() < 1e-6;
                assert!(
                    corners(*a)
                        .iter()
                        .any(|(v, p)| of_b.iter().any(|(w, _)| w == v)
                            && meridian(p)
                            && p.distance(*witness) <= 2e-2),
                    "{f:?}"
                );
            }
            _ => panic!("{f:?}"),
        }
    }
}

/// The upper half of a ring torus's tube (`R = 10`, `r = 2`, over the plane annulus `y = 0`,
/// `8 <= rho <= 12`) turned about y. Every point of its torus face has `n . y >= 0`, zero
/// only on its rims.
fn half_torus() -> (Brep, FaceId) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let p = scx_num::vector2d::Point2::new;
    let region = scx_planar::Region::new(
        vec![
            scx_planar::Segment::line(p(8.0, 0.0), p(12.0, 0.0)),
            scx_planar::Segment::arc(
                p(10.0, 0.0),
                p(12.0, 0.0),
                p(8.0, 0.0),
                scx_num::frame::Sense::Forward,
            ),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let body = scx_make::revolve(&region, &Frame::WORLD, scx_make::Turn::Full, &mut cx)
        .unwrap()
        .body;
    let face = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap()
        .id();
    (body, face)
}

/// The half torus's face slid one way along its axis, up and down by more than its height:
/// a graph over the annulus, met once by each line along the slide, it sweeps the solid
/// between it and its slid copy. Up, the union is the half tube, `pi^2 R r^2`, and the
/// annulus's prism, `4 pi R r h`; down by `h > r` the sweep holds the half tube, so the
/// union is the prism alone.
#[test]
fn a_half_torus_slid_along_its_axis_fills_its_sweep() {
    let (b, face) = half_torus();
    let annulus = 4.0 * PI * 10.0 * 2.0;
    for (h, want) in [
        (3.0, PI * PI * 10.0 * 4.0 + annulus * 3.0),
        (-3.0, annulus * 3.0),
    ] {
        let out = run(
            &b,
            &faces(&[face]),
            &Motion::Translate(Vec3::new(0.0, h, 0.0)),
        )
        .unwrap();
        only_not_solid(&out);
        close(volume(&out), want);
    }
}

/// A face turned about an axis off its plane that carries part of it across one way and
/// part the other (the pin's `non_manifold_rotational_sweep` refuses each of these turns of
/// the bottom, `NotOneFoot` in its point classification, probed at 303f928276): the face is
/// cut on the plane through the axis where the crossing rate `f(p) = (p - o) . (n x a)`
/// changes sign, and each piece sweeps the solid between it and its turned copy, kept as
/// overlapping cells with the body.
///
/// The cube's bottom turned by `t` about the line `y = 5, z = -3` along x is cut on `y = 5`,
/// whose wall is the cylinder of radius `d = 3` about the axis. In the section square to x,
/// about the axis, a point of the bottom at radius `r` (from `d` to `R = sqrt(34)`) lies at
/// the angle `s = asin(d / r)` from the bottom's line on the near half (`y > 5`) and `pi - s`
/// on the far half; the two halves sweep the arcs `[s - t, s]` and `[pi - s - t, pi - s]` at
/// that radius (for `t` negative; the mirror for `t` positive), the far half's reaching into
/// the cube exactly where it passes above the line, `(s, pi - s)`. Their union outside the
/// cube is an arc of length `|t|` at every radius (`2 |t|` less the overlap `max(0, 2 s + |t| -
/// pi)` less the part inside, `min(pi - 2 s, |t|)`), while `|t| <= 2`: so the union fills
/// `1000 + 10 |t| (R^2 - d^2) / 2 = 1000 + 125 |t|`, an annular sector's prism.
#[test]
fn a_face_turned_both_ways_about_an_axis_off_its_plane_is_cut_where_it_changes_way() {
    let b = cube(10.0);
    let bottom = [face_on(&b, Vec3::Z, 0.0)];
    for t in [-1.0, 1.5, -2.0] {
        let straddling = Motion::Turn {
            origin: Point3::new(0.0, 5.0, -3.0),
            axis: Vec3::X,
            angle: t,
        };
        let (out, undecided) = run_cut(&b, &faces(&bottom), &straddling);
        assert!(undecided.is_empty(), "{undecided:?}");
        assert!(solid_regions(&out) >= 3);
        close(volume(&out), 1000.0 + 125.0 * f64::abs(t));
    }
}

/// The cube's side wall `y = 10` turned one way about the line `y = 5, z = -3` along x (docs/12
/// `turned-side-wall-left-unswept`: the pin keeps the cube's own volume and fails its own
/// check). About the axis the wall is the segment `dy = 5`, `dz` from 3 to 13, at radii from
/// `sqrt(34)` to `sqrt(194)`; a negative turn lowers each point's angle, away from the cube, and
/// every point crosses the wall's plane the same way, so each radius sweeps an arc of `|t| r`
/// once: the union fills `1000 + 10 |t| (194 - 34) / 2 = 1000 + 800 |t|`.
#[test]
fn a_side_wall_turned_one_way_away_from_the_cube_fills_its_annular_sector() {
    let b = cube(10.0);
    let side = [face_on(&b, Vec3::Y, 10.0)];
    for t in [-1.0, -2.0] {
        let away = Motion::Turn {
            origin: Point3::new(0.0, 5.0, -3.0),
            axis: Vec3::X,
            angle: t,
        };
        let out = run(&b, &faces(&side), &away).unwrap();
        close(volume(&out), 1000.0 + 800.0 * f64::abs(t));
    }
}

/// Not built yet, by name: a face turned about an axis off its plane that meets it, or by a
/// whole turn, a curve turned about an axis no plane through which holds it, and a screw.
#[test]
fn what_is_not_swept_yet_is_named() {
    let b = cube(10.0);
    let bottom = [face_on(&b, Vec3::Z, 0.0)];
    // the axis meets the bottom at (8, 5, 0)
    let through = Motion::Turn {
        origin: Point3::new(5.0, 5.0, -3.0),
        axis: Vec3::new(1.0, 0.0, 1.0),
        angle: -1.0,
    };
    assert!(matches!(
        unsupported(run(&b, &faces(&bottom), &through)),
        SweepSolidUnsupported::OffMeridian { .. }
    ));
    let whole = Motion::Turn {
        origin: Point3::new(0.0, -1.0, -3.0),
        axis: Vec3::X,
        angle: TAU,
    };
    assert!(matches!(
        unsupported(run(&b, &faces(&bottom), &whole)),
        SweepSolidUnsupported::OffMeridian { .. }
    ));
    // A half ellipse turned about an upright line beside it: it lies in a plane square to
    // the axis, but its distance from the axis rises and falls, so the turned copy would
    // cross it (its wall not one to one: not built).
    let p = half_ellipse_prism();
    let e = [top_arc(&p)];
    let upright = Motion::Turn {
        origin: Point3::new(0.0, -5.0, 0.0),
        axis: Vec3::Z,
        angle: 1.0,
    };
    assert!(matches!(
        unsupported(run(&p, &edges(&e), &upright)),
        SweepSolidUnsupported::TurnedEdge { .. }
    ));
    let screw = Motion::Screw {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: 1.0,
        pitch: 2.0,
    };
    assert_eq!(
        unsupported(run(&b, &faces(&bottom), &screw)),
        SweepSolidUnsupported::SelectionMotion
    );
}

fn edges(e: &[EdgeId]) -> Selection<'_> {
    Selection {
        edges: e,
        ..Selection::default()
    }
}

/// The faces' surfaces by kind, sorted, for the sheets' kinds.
fn kinds(b: &Brep) -> Vec<&'static str> {
    let mut k: Vec<_> = b
        .faces()
        .map(|f| match f.surface() {
            Surface::Plane(_) => "plane",
            Surface::Cylinder(_) => "cylinder",
            Surface::Cone(_) => "cone",
            Surface::Sphere(_) => "sphere",
            Surface::Torus(_) => "torus",
            _ => "other",
        })
        .collect();
    k.sort_unstable();
    k
}

/// Two edges of the top face meeting at a corner, slid out together: one segment from the
/// corner bounds both sheets, and the corner selected too adds no wire (the pin sweeps each
/// vertex once).
#[test]
fn edges_slid_together_share_their_corners_path() {
    let b = cube(10.0);
    let e = [
        edge_at(&b, Point3::new(5.0, 0.0, 10.0)),
        edge_at(&b, Point3::new(0.0, 5.0, 10.0)),
    ];
    let v = [vertex_at(&b, Point3::new(0.0, 0.0, 10.0))];
    let sel = Selection {
        edges: &e,
        vertices: &v,
        ..Selection::default()
    };
    let out = run(&b, &sel, &Motion::Translate(Vec3::new(-3.0, -3.0, 4.0))).unwrap();
    assert_eq!(out.faces().len(), 8);
    assert_eq!(out.edges().len(), 12 + 3 + 2);
    assert_eq!(out.vertices().len(), 8 + 3);
    assert!(wire_lengths(&out).is_empty());
    close(volume(&out), 1000.0);
    // `|L x v|` each: `10 |(0, -4, -3)|` and `10 |(4, 0, 3)|`.
    close(face_areas(&out), 600.0 + 50.0 + 50.0);
}

/// A face and one of its edges slid together: the edge sweeps with the face, once.
#[test]
fn a_faces_own_edge_sweeps_with_it_once() {
    let b = cube(10.0);
    let bottom = [face_on(&b, Vec3::Z, 0.0)];
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 0.0))];
    let sel = Selection {
        faces: &bottom,
        edges: &e,
        ..Selection::default()
    };
    let out = run(&b, &sel, &Motion::Translate(Vec3::new(0.0, 0.0, -5.0))).unwrap();
    assert_eq!(out.faces().len(), 11);
    assert_eq!(out.edges().len(), 20);
    close(volume(&out), 1500.0);
}

/// An edge turned about a parallel axis sweeps a strip of a cylinder: its length times the
/// arc, `10 * 5 * pi / 2`.
#[test]
fn an_edge_turned_about_a_parallel_axis_hangs_a_cylinder_strip() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, -5.0, 10.0),
        axis: Vec3::X,
        angle: FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), 7);
    assert_eq!(out.edges().len(), 12 + 3);
    assert_eq!(out.vertices().len(), 8 + 2);
    assert_eq!(kinds(&out).iter().filter(|k| **k == "cylinder").count(), 1);
    close(volume(&out), 1000.0);
    close(face_areas(&out), 600.0 + 25.0 * PI);
}

/// A whole turn sweeps the whole tube, its seam the edge itself: `2 pi r L` with
/// `r = 5 sqrt 2`, clear of the box.
#[test]
fn an_edge_turned_whole_is_a_tube_seamed_on_it() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, -5.0, 15.0),
        axis: Vec3::X,
        angle: TAU,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), 7);
    assert_eq!(out.edges().len(), 12 + 2);
    assert_eq!(out.vertices().len(), 8);
    close(face_areas(&out), 600.0 + TAU * 5.0 * SQRT_2 * 10.0);
}

/// An edge from a point of the axis, square to it, sweeps a sector of a plane through its
/// pole: a quarter disc of radius 10 beside the top face.
#[test]
fn an_edge_square_to_the_axis_sweeps_a_sector() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: -FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), 7);
    assert_eq!(out.edges().len(), 12 + 2);
    assert_eq!(out.vertices().len(), 8 + 1);
    close(face_areas(&out), 600.0 + 25.0 * PI);
}

/// An edge from a point of the axis, at 45 degrees to it, sweeps a sector of a cone from its
/// apex: a quarter of `pi r s` with `r = 5 sqrt 2`, `s = 10`.
#[test]
fn an_edge_leaning_from_the_axis_sweeps_a_cone_sector() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 10.0),
        axis: Vec3::new(1.0, 0.0, 1.0),
        angle: -FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), 7);
    assert_eq!(kinds(&out).iter().filter(|k| **k == "cone").count(), 1);
    close(face_areas(&out), 600.0 + PI * 5.0 * SQRT_2 * 10.0 / 4.0);
}

/// A cylinder's rim turned about a line in its plane, 6 from its centre, sweeps a quarter
/// of a ring torus: `2 pi r` carried `R pi / 2` (Pappus), `12 pi^2`.
#[test]
fn a_rim_turned_about_a_line_in_its_plane_sweeps_a_torus_patch() {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    // Along y from y = 0, the rim at y = 0 in the xz plane.
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let b = cylinder(&frame, Length::from_mm(2.0), Length::from_mm(8.0), &mut cx)
        .unwrap()
        .body;
    let rim = b
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => c.frame().origin().distance(Point3::new(0.0, 0.0, 0.0)) < 1e-9,
            _ => false,
        })
        .unwrap()
        .id();
    let before = face_areas(&b);
    let turn = Motion::Turn {
        origin: Point3::new(6.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: FRAC_PI_2,
    };
    let out = run(&b, &edges(&[rim]), &turn).unwrap();
    assert_eq!(out.faces().len(), 4);
    assert_eq!(out.edges().len(), 3 + 2);
    assert_eq!(out.vertices().len(), 2 + 1);
    assert_eq!(kinds(&out).iter().filter(|k| **k == "torus").count(), 1);
    close(face_areas(&out), before + 12.0 * PI * PI);
}

/// The pin's `RotOnCurve`: an edge along the axis, and a rim the axis crosses.
#[test]
fn an_edge_the_axis_meets_is_refused() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let along = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 10.0),
        axis: Vec3::X,
        angle: 1.0,
    };
    assert!(matches!(
        refusal(run(&b, &edges(&e), &along)),
        SweepSolidRefusal::MeetsAxis { .. }
    ));
    let across = Motion::Turn {
        origin: Point3::new(5.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: 1.0,
    };
    assert!(matches!(
        refusal(run(&b, &edges(&e), &across)),
        SweepSolidRefusal::MeetsAxis { .. }
    ));
}

/// A whole turn of an edge square to the axis from a point on it sweeps the whole disc, the
/// edge a slit in it: `pi 10^2`. The disc's plane leans out of the box at the edge.
#[test]
fn an_edge_square_to_the_axis_turned_whole_is_a_disc() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(5.0, 0.0, 10.0))];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 10.0),
        axis: Vec3::new(0.0, 1.0, -1.0),
        angle: TAU,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), 7);
    close(face_areas(&out), 600.0 + 100.0 * PI);
}

/// The pin's `precise_area_holds_its_accuracy` turns box 5's bottom edges a quarter about z:
/// the edge along x from the axis sweeps the quarter disc that lies over the bottom face, in
/// its plane. The pin writes the two faces overlapping (`bug:edge-sweep-overlaps-its-own-face`);
/// here the sector cannot be ordered against the face it lies on, by name.
#[test]
fn an_edge_turned_over_its_own_face_is_refused() {
    let b = cube(5.0);
    let e = [edge_at(&b, Point3::new(2.5, 0.0, 0.0))];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: FRAC_PI_2,
    };
    let r = run(&b, &edges(&e), &turn);
    assert!(
        matches!(
            r,
            Err(SweepSolidError::Boolean(
                scx_boolean::BooleanError::Unsupported(
                    scx_boolean::BooleanUnsupported::NonManifold { .. }
                )
            ))
        ),
        "{r:?}"
    );
}

/// A prism 4 high on half an ellipse of semi-axes 3 (along x) and 2 (along y) above the
/// x axis, closed by the diameter: its top rim's arc lies in the plane z = 4.
fn half_ellipse_prism() -> Brep {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let p = scx_num::vector2d::Point2::new;
    let region = scx_planar::Region::new(
        vec![
            scx_planar::Segment::ellipse(
                p(0.0, 0.0),
                scx_num::vector2d::Vec2::new(3.0, 0.0),
                2.0 / 3.0,
                [p(3.0, 0.0), p(-3.0, 0.0)],
                scx_num::frame::Sense::Forward,
            ),
            scx_planar::Segment::line(p(-3.0, 0.0), p(3.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
    scx_make::prism(&[region], &frame, span, &mut cx)
        .unwrap()
        .body
}

/// The top rim's half ellipse of [`half_ellipse_prism`]: an exact ellipse, or its rational
/// NURBS form (a prism's ellipse is written as NURBS), every control point at the top.
fn top_arc(b: &Brep) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Ellipse(c),
                ..
            } => (c.frame().origin().z - 4.0).abs() < 1e-9,
            EdgeShape::Curve {
                curve: Curve::Nurbs(c),
                ..
            } => c.points().iter().all(|q| (q[2] - 4.0).abs() < 1e-9),
            _ => false,
        })
        .unwrap()
        .id()
}

/// `f` integrated over `[a, b]` by Simpson's rule on `n` (even) steps.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + f(b) + inner) * h / 3.0
}

/// The pin's `edge_sweep_higher` for a curve other than a line or a circle: the top rim's
/// half ellipse turned a quarter turn about the line y = -1 of its plane, upward away from
/// the prism, sweeps its surface of revolution. Its area is the angle times the integral of
/// the distance from the axis along the arc, `(1 + 2 sin t) |c'(t)|` (Pappus, by
/// quadrature to well past the check).
#[test]
fn an_ellipse_turned_about_a_line_in_its_plane_sweeps_its_revolution() {
    let b = half_ellipse_prism();
    let e = [top_arc(&b)];
    let before = face_areas(&b);
    let turn = Motion::Turn {
        origin: Point3::new(0.0, -1.0, 4.0),
        axis: Vec3::X,
        angle: FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    // One face more of a kind other than the analytic ones: the revolution (the prism's
    // elliptic wall is NURBS already).
    let others = |x: &Brep| kinds(x).iter().filter(|k| **k == "other").count();
    assert_eq!(others(&out), others(&b) + 1);
    let speed = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        (9.0 * s * s + 4.0 * c * c).sqrt()
    };
    let swept = FRAC_PI_2
        * simpson(
            |t| (1.0 + 2.0 * scx_num::fmath::sin_cos(t).0) * speed(t),
            0.0,
            PI,
            20_000,
        );
    close(face_areas(&out), before + swept);
    close(volume(&out), volume(&b));
}

/// The pin's `edge_sweep_higher` for a B-spline edge with its ends on the axis: the top
/// rim's half ellipse turned a quarter turn about its own major axis (the line y = 0 of its
/// plane, upward away from the prism) sweeps a quarter of the prolate spheroid of semi-axes 3
/// along the axis and 2 across, a pole at each end. Closed form: the whole spheroid's area
/// is `2 pi b^2 (1 + a asin(e) / (b e))`, `e = sqrt(1 - b^2 / a^2)`.
#[test]
fn an_ellipse_turned_about_its_own_axis_sweeps_a_spheroid_with_two_poles() {
    let b = half_ellipse_prism();
    let e = [top_arc(&b)];
    let before = face_areas(&b);
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 4.0),
        axis: Vec3::X,
        angle: FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    let others = |x: &Brep| kinds(x).iter().filter(|k| **k == "other").count();
    assert_eq!(others(&out), others(&b) + 1);
    let (a, r) = (3.0_f64, 2.0_f64);
    let ecc = (1.0 - r * r / (a * a)).sqrt();
    let whole = 2.0 * PI * r * r * (1.0 + a * scx_num::fmath::asin(ecc) / (r * ecc));
    close(face_areas(&out), before + whole / 4.0);
    close(volume(&out), volume(&b));
}

/// The same edge turned about a line of its plane through one end, `(3, 0, 4)` along
/// `(1, 1, 0)`, leaning away from the arc: one pole, at that end. The point `(3 cos t,
/// 2 sin t)` lies `(2 sin t - 3 cos t + 3) / sqrt 2` from the axis, so the face's area is
/// the angle times the integral of that times `|c'(t)|` (Pappus, by quadrature).
#[test]
fn an_ellipse_turned_about_a_line_through_its_end_sweeps_a_revolution_with_a_pole() {
    let b = half_ellipse_prism();
    let e = [top_arc(&b)];
    let before = face_areas(&b);
    let turn = Motion::Turn {
        origin: Point3::new(3.0, 0.0, 4.0),
        axis: Vec3::new(1.0, 1.0, 0.0) * (0.5 * SQRT_2),
        angle: FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    let speed = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        (9.0 * s * s + 4.0 * c * c).sqrt()
    };
    let swept = FRAC_PI_2
        * simpson(
            |t| {
                let (s, c) = scx_num::fmath::sin_cos(t);
                (2.0 * s - 3.0 * c + 3.0) / SQRT_2 * speed(t)
            },
            0.0,
            PI,
            20_000,
        );
    close(face_areas(&out), before + swept);
    close(volume(&out), volume(&b));
}

/// The pin's `edge_sweep_higher` turns any curve the axis meets at most at its ends
/// (`check_curve_sweep`): the top rim's half ellipse `(3 cos t, 2 sin t)` turned a quarter turn
/// about the line `x / 3 + y / 2 = 1.7` of its plane, which passes inside the control polygon
/// (its corner `(3, 2)` lies past it) but clear of the curve (`cos t + sin t <= sqrt 2 < 1.7`).
/// The curve's Bezier pieces, halved, prove it clear, so it sweeps its revolution. The point
/// at `t` lies `(1.7 - cos t - sin t) / |n|` from the axis, `|n| = sqrt(1/9 + 1/4)`; the area
/// is the angle times the integral of that times `|c'(t)|` (Pappus, by quadrature).
#[test]
fn an_ellipse_whose_control_polygon_reaches_the_axis_turns_where_the_curve_keeps_clear() {
    let b = half_ellipse_prism();
    let e = [top_arc(&b)];
    let before = face_areas(&b);
    let n = (1.0_f64 / 9.0 + 0.25).sqrt();
    let turn = Motion::Turn {
        origin: Point3::new(5.1, 0.0, 4.0),
        axis: Vec3::new(-3.0, 2.0, 0.0) * (1.0 / 13.0_f64.sqrt()),
        angle: FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    let speed = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        (9.0 * s * s + 4.0 * c * c).sqrt()
    };
    let swept = FRAC_PI_2
        * simpson(
            |t| {
                let (s, c) = scx_num::fmath::sin_cos(t);
                (1.7 - c - s) / n * speed(t)
            },
            0.0,
            PI,
            20_000,
        );
    close(face_areas(&out), before + swept);
    close(volume(&out), volume(&b));
}

/// The same edge turned about `x / 3 + y / 2 = 1.2`, which crosses the arc inside (near
/// `t = pi / 4`, where `cos t + sin t = sqrt 2 > 1.2`) while its ends and middle lie on the
/// arc's side: the pin's `RotOnCurve`, refused (it was named not built while only the hull
/// was read).
#[test]
fn an_ellipse_the_axis_crosses_inside_is_refused() {
    let b = half_ellipse_prism();
    let e = [top_arc(&b)];
    let turn = Motion::Turn {
        origin: Point3::new(3.6, 0.0, 4.0),
        axis: Vec3::new(-3.0, 2.0, 0.0) * (1.0 / 13.0_f64.sqrt()),
        angle: FRAC_PI_2,
    };
    assert!(matches!(
        refusal(run(&b, &edges(&e), &turn)),
        SweepSolidRefusal::MeetsAxis { .. }
    ));
}

/// The same edge turned about the line x = 3 of its plane, which it leaves tangent at its
/// end `(3, 0, 4)`: the pin's `edge_sweep_higher` turns it as any end on the axis
/// (`check_curve_sweep` finds the axis only at that end), a pole where the face closes to a
/// spike. The point at `t` lies `3 - 3 cos t` from the axis, so the face's area is the angle
/// times the integral of that times `|c'(t)|` (Pappus, by quadrature).
#[test]
fn an_ellipse_tangent_to_the_axis_at_its_end_turns_to_a_pole() {
    let b = half_ellipse_prism();
    let e = [top_arc(&b)];
    let before = face_areas(&b);
    let turn = Motion::Turn {
        origin: Point3::new(3.0, 0.0, 4.0),
        axis: Vec3::Y,
        angle: FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    let bad = scx_testkit::bodies::check::violations(
        &out.edit(),
        scx_testkit::bodies::check::Tolerance::default(),
    );
    assert!(bad.is_empty(), "{bad:?}");
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    let speed = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        (9.0 * s * s + 4.0 * c * c).sqrt()
    };
    let swept = FRAC_PI_2
        * simpson(
            |t| (3.0 - 3.0 * scx_num::fmath::sin_cos(t).1) * speed(t),
            0.0,
            PI,
            20_000,
        );
    close(face_areas(&out), before + swept);
    close(volume(&out), volume(&b));
}

/// A line skew to the axis sweeps a patch of a hyperboloid: the box's upright edge at
/// `(10, 0)` turned a quarter turn about the line through `(0, -20, 0)` along `(0, 1, 1)`,
/// away from the box. Its point at height `s` lies `rho = sqrt(100 + 2 (10 - s/2)^2)` from
/// the axis. The line is not in a plane through the axis, so Pappus does not hold: the area
/// element is `rho |D_perp| ds dphi`, `D_perp` the line's direction less its part along the
/// turn (`(D . Z x r)^2 = 50`), which is `sqrt(rho^2 - 50) = sqrt(50 + 2 w^2)` for
/// `w = 10 - s/2`, so the patch is `pi/2 * 2 * int_5^10 sqrt(50 + 2 w^2) dw` (closed form;
/// a midpoint quadrature of `|S_u x S_v|` agrees to 2e-8).
#[test]
fn an_edge_skew_to_the_axis_sweeps_a_hyperboloid_patch() {
    let b = cube(10.0);
    let e = [edge_at(&b, Point3::new(10.0, 0.0, 5.0))];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, -20.0, 0.0),
        axis: Vec3::new(0.0, 1.0, 1.0),
        angle: -FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), 7);
    assert_eq!(kinds(&out).iter().filter(|k| **k == "other").count(), 1);
    // int sqrt(50 + 2 w^2) dw = sqrt 2 [w/2 sqrt(w^2 + 25) + 25/2 asinh(w / 5)],
    // asinh x = ln(x + sqrt(x^2 + 1))
    let prim = |w: f64| {
        SQRT_2
            * (0.5 * w * (w * w + 25.0).sqrt()
                + 12.5 * scx_num::fmath::ln(w / 5.0 + (w * w / 25.0 + 1.0).sqrt()))
    };
    close(
        face_areas(&out),
        600.0 + FRAC_PI_2 * 2.0 * (prim(10.0) - prim(5.0)),
    );
    close(volume(&out), 1000.0);
}

/// A prism 4 high on a quarter of an ellipse of semi-axes 3 (along x) and 2 (along y),
/// closed by the two half axes: its top rim's arc runs from `(3, 0, 4)` to `(0, 2, 4)`.
fn quarter_ellipse_prism() -> Brep {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let p = scx_num::vector2d::Point2::new;
    let region = scx_planar::Region::new(
        vec![
            scx_planar::Segment::ellipse(
                p(0.0, 0.0),
                scx_num::vector2d::Vec2::new(3.0, 0.0),
                2.0 / 3.0,
                [p(3.0, 0.0), p(0.0, 2.0)],
                scx_num::frame::Sense::Forward,
            ),
            scx_planar::Segment::line(p(0.0, 2.0), p(0.0, 0.0)),
            scx_planar::Segment::line(p(0.0, 0.0), p(3.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
    scx_make::prism(&[region], &frame, span, &mut cx)
        .unwrap()
        .body
}

/// The pin's `edge_sweep_higher` for a curve no plane through the axis holds: the quarter
/// ellipse `(3 cos t, 2 sin t, 4)` turned half a radian about the line through `(0, 0, 20)`
/// along `a = (1, -1, 1) / sqrt 3`. Its height along `a`, `(3 cos t - 2 sin t) / sqrt 3`
/// plus a constant, falls strictly over `[0, pi/2]`, so the surface passes each parallel
/// once and is built. The turn moves the arc out and up, away from the prism. Pappus does
/// not hold off a meridian plane: the area element of `rot(u) r(t)` is
/// `|(a x r) x r'| du dt`, `r` from the axis's origin (by quadrature, to well past the check).
#[test]
fn a_curve_off_every_meridian_plane_turns_where_its_height_is_monotone() {
    let b = quarter_ellipse_prism();
    let e = [top_arc(&b)];
    let before = face_areas(&b);
    let s3 = 3.0_f64.sqrt();
    let a = Vec3::new(1.0 / s3, -1.0 / s3, 1.0 / s3);
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 20.0),
        axis: a,
        angle: 0.5,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    let others = |x: &Brep| kinds(x).iter().filter(|k| **k == "other").count();
    assert_eq!(others(&out), others(&b) + 1);
    let element = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        let r = Vec3::new(3.0 * c, 2.0 * s, -16.0);
        let dr = Vec3::new(-3.0 * s, 2.0 * c, 0.0);
        a.cross(r).cross(dr).length()
    };
    let swept = 0.5 * simpson(element, 0.0, FRAC_PI_2, 20_000);
    close(face_areas(&out), before + swept);
    close(volume(&out), volume(&b));
}

/// The same arc turned about the line along `a = (1, 1, 1) / sqrt 3` through `(0, -20, 0)`:
/// its height `(3 cos t + 2 sin t) / sqrt 3` turns back at `tan t = 2/3`, while its
/// distance from the axis grows strictly, so the meridian image is a graph over the
/// distance and the surface passes each parallel once; it is built (the curve split at the
/// certified turning point, each piece and the pair proved). Area by quadrature of
/// `|(a x r) x r'|`, `r` from the axis's origin.
#[test]
fn a_curve_off_every_meridian_plane_whose_height_turns_back_turns_where_its_image_is_one_to_one() {
    let b = quarter_ellipse_prism();
    let e = [top_arc(&b)];
    let before = face_areas(&b);
    let s3 = 3.0_f64.sqrt();
    let a = Vec3::new(1.0 / s3, 1.0 / s3, 1.0 / s3);
    let turn = Motion::Turn {
        origin: Point3::new(0.0, -20.0, 0.0),
        axis: a,
        angle: 0.5,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    let element = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        let r = Vec3::new(3.0 * c, 2.0 * s + 20.0, 4.0);
        let dr = Vec3::new(-3.0 * s, 2.0 * c, 0.0);
        a.cross(r).cross(dr).length()
    };
    let swept = 0.5 * simpson(element, 0.0, FRAC_PI_2, 20_000);
    close(face_areas(&out), before + swept);
    close(volume(&out), volume(&b));
}

/// The pin's `edge_sweep_higher` for a curve no plane through the axis holds with an end on
/// the axis (`check_curve_sweep` refuses only a crossing inside the curve): the quarter
/// ellipse `(3 cos t, 2 sin t, 4)` turned half a radian about the line through its end
/// `(3, 0, 4)` along `a = (1, -1, 1) / sqrt 3`. That end is a pole; the curve leaves it with
/// its height `(3 cos t - 3 - 2 sin t) / sqrt 3` falling (not square to the axis), and the
/// height falls strictly over `[0, pi/2]`, so the surface passes each parallel once. Area by
/// quadrature of `|(a x r) x r'|`, `r` from the axis's point at the pole.
#[test]
fn a_curve_off_every_meridian_plane_with_an_end_on_the_axis_turns_to_a_pole() {
    let b = quarter_ellipse_prism();
    let e = [top_arc(&b)];
    let before = face_areas(&b);
    let s3 = 3.0_f64.sqrt();
    let a = Vec3::new(1.0 / s3, -1.0 / s3, 1.0 / s3);
    let element = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        let r = Vec3::new(3.0 * c - 3.0, 2.0 * s, 0.0);
        let dr = Vec3::new(-3.0 * s, 2.0 * c, 0.0);
        a.cross(r).cross(dr).length()
    };
    for angle in [0.5, -0.5] {
        let turn = Motion::Turn {
            origin: Point3::new(3.0, 0.0, 4.0),
            axis: a,
            angle,
        };
        let out = match run(&b, &edges(&e), &turn) {
            Ok(out) => out,
            Err(err) => panic!("{angle}: {err:?}"),
        };
        let bad = scx_testkit::bodies::check::violations(
            &out.edit(),
            scx_testkit::bodies::check::Tolerance::default(),
        );
        assert!(bad.is_empty(), "{angle}: {bad:?}");
        assert_eq!(out.faces().len(), b.faces().len() + 1);
        let swept = 0.5 * simpson(element, 0.0, FRAC_PI_2, 20_000);
        close(face_areas(&out), before + swept);
        close(volume(&out), volume(&b));
    }
}

/// The pin's `edge_sweep_higher` for a curve no plane through the axis holds that leaves its
/// pole square to the axis (`check_curve_sweep` refuses only a crossing inside the curve): the
/// quarter ellipse `(3 cos t, 2 sin t, 4)` turned about the line through its end `(3, 0, 4)`
/// along `a = (1, 0, 1) / sqrt 2`, square to the arc's tangent `(0, 2, 0)` there. Its height
/// `(3 cos t - 3) / sqrt 2` has no slope at the pole, but its distance from the axis grows
/// strictly (`rho^2 = (3 cos t - 3)^2 / 2 + 4 sin^2 t`, whose slope is `sin t (9 - cos t)`), so
/// the meridian image is a graph over the distance and the surface closes to a smooth cap at
/// the pole. Before, the pole was read as a singular point and the edge named `TurnedEdge`.
/// Area by quadrature of `|(a x r) x r'|`, `r` from the pole; checked clean.
#[test]
fn a_curve_off_every_meridian_plane_leaving_its_pole_square_to_the_axis_turns_to_a_cap() {
    let b = quarter_ellipse_prism();
    let e = [top_arc(&b)];
    let before = face_areas(&b);
    let a = Vec3::new(1.0, 0.0, 1.0) * (1.0 / SQRT_2);
    let element = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        let r = Vec3::new(3.0 * c - 3.0, 2.0 * s, 0.0);
        let dr = Vec3::new(-3.0 * s, 2.0 * c, 0.0);
        a.cross(r).cross(dr).length()
    };
    for angle in [0.5, -0.5] {
        let turn = Motion::Turn {
            origin: Point3::new(3.0, 0.0, 4.0),
            axis: a,
            angle,
        };
        let out = match run(&b, &edges(&e), &turn) {
            Ok(out) => out,
            Err(err) => panic!("{angle}: {err:?}"),
        };
        let bad = scx_testkit::bodies::check::violations(
            &out.edit(),
            scx_testkit::bodies::check::Tolerance::default(),
        );
        assert!(bad.is_empty(), "{angle}: {bad:?}");
        assert_eq!(out.faces().len(), b.faces().len() + 1);
        let swept = 0.5 * simpson(element, 0.0, FRAC_PI_2, 20_000);
        close(face_areas(&out), before + swept);
        close(volume(&out), volume(&b));
    }
}

/// The pin's `edge_sweep_higher` for a curve no plane through the axis holds that touches the
/// axis tangentially at its end: the cubic Bezier with control points `(0, 0, 0)`,
/// `(0, 0, 1)`, `(1, 0, 2)`, `(1, 1, 3)` (not planar), the top edge of a NURBS sheet hanging 2
/// below it, turned about the z axis. It leaves the pole along the axis, so the surface closes
/// to a spike there; its height `3t` rises strictly, so the meridian image is a graph over it.
/// Before, the control point next to the pole, on the axis, was read as the curve meeting the
/// axis and the edge named `TurnedEdge`. Area by quadrature of `|(a x r) x r'|`; checked clean.
#[test]
fn a_curve_off_every_meridian_plane_touching_the_axis_at_its_end_turns_to_a_spike() {
    let cps = [
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 2.0],
        [1.0, 1.0, 3.0],
    ];
    let u = scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net: Vec<[f64; 3]> = cps
        .iter()
        .flat_map(|c| [*c, [c[0], c[1], c[2] - 2.0]])
        .collect();
    let surface = scx_nurbs_surface::NurbsSurface::new(
        u,
        v,
        scx_nurbs_surface::Net::new(4, 2, net).unwrap(),
        None,
    )
    .unwrap();
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = scx_make::nurbs_sheet(surface, None, &mut cx).unwrap().body;
    let e = [b
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(0.5 * (interval.min() + interval.max()));
                (m - Point3::new(0.5, 0.125, 1.5)).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()];
    let before = face_areas(&b);
    // Bernstein form of the cubic and its derivative.
    let point = |t: f64| {
        let u = 1.0 - t;
        let w = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
        let mut p = Vec3::ZERO;
        for (c, w) in cps.iter().zip(w) {
            p += Vec3::new(c[0], c[1], c[2]) * w;
        }
        p
    };
    let tangent = |t: f64| {
        let u = 1.0 - t;
        let w = [u * u, 2.0 * u * t, t * t];
        let mut d = Vec3::ZERO;
        for (i, w) in w.into_iter().enumerate() {
            let (c0, c1) = (cps[i], cps[i + 1]);
            d += Vec3::new(c1[0] - c0[0], c1[1] - c0[1], c1[2] - c0[2]) * (3.0 * w);
        }
        d
    };
    let element = |t: f64| Vec3::Z.cross(point(t)).cross(tangent(t)).length();
    for angle in [FRAC_PI_2, -FRAC_PI_3] {
        let turn = Motion::Turn {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::Z,
            angle,
        };
        let out = match run(&b, &edges(&e), &turn) {
            Ok(out) => out,
            Err(err) => panic!("{angle}: {err:?}"),
        };
        let bad = scx_testkit::bodies::check::violations(
            &out.edit(),
            scx_testkit::bodies::check::Tolerance::default(),
        );
        assert!(bad.is_empty(), "{angle}: {bad:?}");
        assert_eq!(out.faces().len(), 2);
        let swept = angle.abs() * simpson(element, 0.0, 1.0, 20_000);
        close(face_areas(&out), before + swept);
    }
}

/// The pin's `VertexSweepSame` (`SweepTooShort`): a turn that carries a vertex of the
/// selection, off the axis, no farther than the resolution is refused before any work, for
/// a selected vertex, an edge's end and a face's corner, either way round, and for a turn
/// short of a whole one by as little. Before, the tiny turns failed late at the finish
/// (`EdgeTooShort`), and the nearly whole ones built a body with the turned copy of each
/// vertex 1.4e-8 from it.
#[test]
fn a_turn_that_moves_a_vertex_less_than_the_resolution_is_refused() {
    let b = cube(10.0);
    let v = [vertex_at(&b, Point3::new(10.0, 10.0, 10.0))];
    let e = [edge_at(&b, Point3::new(10.0, 5.0, 10.0))];
    let f = [face_on(&b, Vec3::X, 0.0)];
    let vertices = Selection {
        vertices: &v,
        ..Selection::default()
    };
    for angle in [1e-9, -1e-9, 1e-7, TAU - 1e-9, 1e-9 - TAU] {
        let turn = Motion::Turn {
            origin: Point3::new(0.0, 0.0, 0.0),
            axis: Vec3::Y,
            angle,
        };
        for sel in [&vertices, &edges(&e), &faces(&f)] {
            match refusal(run(&b, sel, &turn)) {
                SweepSolidRefusal::TurnTooShort { moved, .. } => {
                    assert!(moved <= 1e-5, "{angle}: {moved}");
                }
                r => panic!("{angle}: {r:?}"),
            }
        }
    }
}

/// The pin's `edge_sweep_higher` of a slid curve other than a line or a circle along its
/// axis: the quarter ellipse `(3 cos t, 2 sin t, 4)` slid by `v` sweeps the exact NURBS
/// surface `C(t) + s v` (its form extruded). Seen along `v` the arc runs one way across its
/// chord, so the surface is built; its area is `int |C'(t) x v| dt` (by quadrature, to well
/// past the check), the volume unchanged. Straight up, the sheet continues the prism's
/// elliptic wall; slanted out and up, it leaves it.
#[test]
fn a_curve_slid_one_way_across_its_chord_sweeps_its_extrusion() {
    let b = quarter_ellipse_prism();
    let e = [top_arc(&b)];
    let before = face_areas(&b);
    let others = |x: &Brep| kinds(x).iter().filter(|k| **k == "other").count();
    for v in [Vec3::new(0.0, 0.0, 3.0), Vec3::new(1.0, 1.5, 2.0)] {
        let out = run(&b, &edges(&e), &Motion::Translate(v)).unwrap();
        assert_eq!(out.faces().len(), b.faces().len() + 1, "{v:?}");
        assert_eq!(others(&out), others(&b) + 1, "{v:?}");
        let element = |t: f64| {
            let (s, c) = scx_num::fmath::sin_cos(t);
            Vec3::new(-3.0 * s, 2.0 * c, 0.0).cross(v).length()
        };
        close(
            face_areas(&out),
            before + simpson(element, 0.0, FRAC_PI_2, 20_000),
        );
        close(volume(&out), volume(&b));
    }
}

/// Not built: the quarter ellipse slid along its own chord, in the top's plane (seen along
/// the slide the arc's ends coincide, so it turns back; the pin refuses it too, a tangent
/// lying along the slide, `check_curve_sweep`).
#[test]
fn a_curve_slid_where_it_turns_back_across_the_slide_is_named() {
    let b = quarter_ellipse_prism();
    let e = [top_arc(&b)];
    assert!(matches!(
        unsupported(run(
            &b,
            &edges(&e),
            &Motion::Translate(Vec3::new(-3.0, 2.0, 0.0))
        )),
        SweepSolidUnsupported::SlidEdge { .. }
    ));
}

/// The pin's `edge_sweep_higher` of a curve no line along the slide meets twice, though it
/// does not run one way across its chord: the half ellipse `(3 cos t, 2 sin t, 4)`, `t` in
/// `[0, pi]` (a prism's rational form), slid straight up and aslant. Seen along the slide it
/// is a convex chain of conic arcs turning once (`convex_across`), so its exact extrusion is
/// built; its area is `int |C'(t) x v| dt` (by quadrature), the volume unchanged. Before,
/// `SlidEdge`. Both check clean (full check).
#[test]
fn a_half_ellipse_slid_out_of_its_plane_sweeps_its_extrusion() {
    let h = half_ellipse_prism();
    let e = [top_arc(&h)];
    let before = face_areas(&h);
    for v in [Vec3::new(0.0, 0.0, 3.0), Vec3::new(1.0, -1.5, 2.0)] {
        let out = run(&h, &edges(&e), &Motion::Translate(v)).unwrap();
        assert_eq!(out.faces().len(), h.faces().len() + 1, "{v:?}");
        let element = |t: f64| {
            let (s, c) = scx_num::fmath::sin_cos(t);
            Vec3::new(-3.0 * s, 2.0 * c, 0.0).cross(v).length()
        };
        close(face_areas(&out), before + simpson(element, 0.0, PI, 20_000));
        close(volume(&out), volume(&h));
        // The sheet stands on the prism's top rim, an edge of three fins; the wall and the
        // sheet are read on their own two fins there and banded (PF1963: straight up they
        // are one translational surface parted at the rim, 292 s before, searched along it).
        assert_checked_clean(&out);
    }
}

/// An arc past a half turn (the radius 2 circle's arc above `y = -1`, `t` from `-pi/6` to
/// `7 pi / 6`) slid aslant: no direction is crossed one way by it, but seen along the slide it
/// is a convex arc closed by its chord, so its extrusion is built, its area
/// `int |C'(t) x v| dt`. Before, `SlidEdge`.
#[test]
fn an_arc_past_a_half_turn_slid_aslant_sweeps_its_extrusion() {
    let b = disc_cap_prism(-1.0);
    let e = [top_circle(&b)];
    let before = face_areas(&b);
    let v = Vec3::new(1.0, 1.5, 2.0);
    let out = run(&b, &edges(&e), &Motion::Translate(v)).unwrap();
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    let element = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        Vec3::new(-2.0 * s, 2.0 * c, 0.0).cross(v).length()
    };
    let lo = -PI / 6.0;
    close(
        face_areas(&out),
        before + simpson(element, lo, PI - lo, 20_000),
    );
    close(volume(&out), volume(&b));
    assert_checked_clean(&out);
}

/// A prism 4 high on a hook: the cubic from `(0, 0)` with controls `(6, 0)` and `(6, 1.5)`
/// to `(5, 2.1)` (it runs right, curls up and comes back left), closed by lines back by
/// `(0, 2.1)`.
fn hook_prism() -> Brep {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let p = scx_num::vector2d::Point2::new;
    let region = scx_planar::Region::new(
        vec![
            scx_planar::Segment::cubic(p(0.0, 0.0), p(6.0, 0.0), p(6.0, 1.5), p(5.0, 2.1)),
            scx_planar::Segment::line(p(5.0, 2.1), p(0.0, 2.1)),
            scx_planar::Segment::line(p(0.0, 2.1), p(0.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
    scx_make::prism(&[region], &frame, span, &mut cx)
        .unwrap()
        .body
}

/// Row PF1962: the pin's `edge_sweep_higher` of a cubic that turns back across its chord
/// seen along the slide (its end tangent `(-1, 0.6)` points back against the chord
/// `(5, 2.1)`), not a chain of conics: the hook prism's top edge slid aslant. Its one span
/// is regular and runs one way along a direction of its own, so it meets itself nowhere
/// (`simple_across`) and its exact extrusion is built; the area is `int |C'(t) x v| dt` (by
/// quadrature), the volume unchanged. Before, `SlidEdge`.
#[test]
fn a_cubic_that_turns_back_across_its_chord_sweeps_its_extrusion() {
    let b = hook_prism();
    let e = [top_arc(&b)];
    let before = face_areas(&b);
    let v = Vec3::new(0.5, -0.25, 2.0);
    let out = run(&b, &edges(&e), &Motion::Translate(v)).unwrap();
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    let (a, m, c) = (
        Vec3::new(6.0, 0.0, 0.0),
        Vec3::new(0.0, 1.5, 0.0),
        Vec3::new(-1.0, 0.6, 0.0),
    );
    let element = |t: f64| {
        let d = (a * ((1.0 - t) * (1.0 - t)) + m * (2.0 * t * (1.0 - t)) + c * (t * t)) * 3.0;
        d.cross(v).length()
    };
    close(
        face_areas(&out),
        before + simpson(element, 0.0, 1.0, 20_000),
    );
    close(volume(&out), volume(&b));
}

/// A rod: the disc of radius 2 about the origin, 4 high.
fn rod() -> Brep {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let region = scx_planar::Region::new(
        vec![scx_planar::Segment::circle(
            scx_num::vector2d::Point2::new(0.0, 0.0),
            2.0,
            scx_num::frame::Sense::Forward,
        )],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
    scx_make::prism(&[region], &frame, span, &mut cx)
        .unwrap()
        .body
}

/// A whole circle slid aslant (the rod's top rim): seen along the slide it is an ellipse,
/// a closed convex chain turning once, so it sweeps its oblique tube, closed on the rim's
/// vertex's path (its seam). The area is `int |C'(t) x v| dt` over the whole turn, the volume
/// unchanged. The pin builds it as its linear sweep. Before, `SlidEdge`.
#[test]
fn a_whole_circle_slid_aslant_sweeps_its_oblique_tube() {
    let b = rod();
    let top = b
        .edges()
        .find(|e| e.start().point().z > 3.0 && e.ends()[0] == e.ends()[1])
        .unwrap()
        .id();
    let before = face_areas(&b);
    let v = Vec3::new(1.0, 1.5, 2.0);
    let out = run(&b, &edges(&[top]), &Motion::Translate(v)).unwrap();
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    let element = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        Vec3::new(-2.0 * s, 2.0 * c, 0.0).cross(v).length()
    };
    close(
        face_areas(&out),
        before + simpson(element, 0.0, TAU, 20_000),
    );
    close(volume(&out), volume(&b));
    assert_checked_clean(&out);
}

/// A prism 4 high on the part of the disc of radius 2 about the origin that lies above the
/// line `y = cut`, closed by that chord: its top arc lies in the plane `z = 4`.
fn disc_cap_prism(cut: f64) -> Brep {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let p = scx_num::vector2d::Point2::new;
    let x = (4.0 - cut * cut).sqrt();
    let region = scx_planar::Region::new(
        vec![
            scx_planar::Segment::arc(
                p(0.0, 0.0),
                p(x, cut),
                p(-x, cut),
                scx_num::frame::Sense::Forward,
            ),
            scx_planar::Segment::line(p(-x, cut), p(x, cut)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
    scx_make::prism(&[region], &frame, span, &mut cx)
        .unwrap()
        .body
}

/// The top arc of [`disc_cap_prism`], a circle.
fn top_circle(b: &Brep) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => (c.frame().origin().z - 4.0).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id()
}

/// The ring that an edge 0.01 long leaves 5 off its axis is `sqrt(25 + 1e-4) - 5` wide, 1e-11 less than the
/// resolution. Owed: the full check cannot tell that width from the resolution yet. It says so, and finds nothing.
/// Not where the ring is `far` out: there the corners are rounded by more than that 1e-11, and it may be wider.
fn assert_ring_open(b: &Brep, far: bool, what: &str) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, scx_check::Scope::Full).unwrap();
    let ring = |u: &scx_check::Undecided| {
        matches!(
            u,
            scx_check::Undecided::LoopsCross {
                why: scx_check::Why::Precision,
                ..
            }
        )
    };
    assert!(
        found.list.is_empty() && found.undecided.iter().all(ring),
        "{what}: {found:?}"
    );
    assert!(far || !found.undecided.is_empty(), "{what}: {found:?}");
    assert_eq!(found.class, scx_check::Class::Mixed, "{what}");
}

/// The full check finds nothing and leaves nothing undecided (row PF1620: a revolution
/// face's rims are certified on its definition and its crossings asked of its net). The body
/// is the solid and the swept sheet, so its class is mixed.
fn assert_checked_clean(b: &Brep) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
    assert_eq!(found.class, scx_check::Class::Mixed);
}

/// Row PF1180: an arc whose circle crosses the axis outside the arc (a spindle torus's
/// outer arc) turns to the Revolution of its exact NURBS form, its own pcurve the angle
/// line at the form's parameter: the upper half of the radius 2 circle about `(0, 0, 4)`
/// turned a quarter about the line `y = -0.5` of its plane. The face's area is Pappus's,
/// the turn times the arc's moment about the axis, `(pi / 2) (8 + pi)` (the arc's point at
/// `t` is `0.5 + 2 sin t` from the axis, over a length `2 dt`); the volume is unchanged.
/// Before, `TurnedEdge`.
#[test]
fn an_arc_whose_circle_crosses_the_axis_outside_it_turns_to_a_spindle_face() {
    let b = disc_cap_prism(0.0);
    let e = [top_circle(&b)];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, -0.5, 4.0),
        axis: Vec3::X,
        angle: FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    close(face_areas(&out), face_areas(&b) + FRAC_PI_2 * (8.0 + PI));
    close(volume(&out), volume(&b));
    assert_checked_clean(&out);
}

/// A spindle arc with both ends on the axis (a lemon): the cap of the radius 2 disc above
/// `y = 1` turned a quarter about that chord's line `y = 1` of its plane, a pole at each end.
/// The arc's point at angle `phi` lies `2 sin phi - 1` from the axis over `2 dphi`, `phi` in
/// `[pi/6, 5 pi/6]`, so Pappus gives `(pi / 2) (4 sqrt 3 - 4 pi / 3)`; the volume is
/// unchanged. Before, `TurnedEdge`.
#[test]
fn a_spindle_arc_with_its_ends_on_the_axis_turns_to_a_lemon_face() {
    let b = disc_cap_prism(1.0);
    let e = [top_circle(&b)];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 1.0, 4.0),
        axis: Vec3::X,
        angle: FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    let moment = 4.0 * 3.0_f64.sqrt() - 4.0 * PI / 3.0;
    close(face_areas(&out), face_areas(&b) + FRAC_PI_2 * moment);
    close(volume(&out), volume(&b));
    assert_checked_clean(&out);
}

/// An arc whose circle crosses the axis inside the arc is refused, the pin's `RotOnCurve`:
/// the cap above `y = 0` about the line `y = 1.5`.
#[test]
fn an_arc_the_axis_crosses_inside_is_refused() {
    let b = disc_cap_prism(0.0);
    let e = [top_circle(&b)];
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 1.5, 4.0),
        axis: Vec3::X,
        angle: FRAC_PI_2,
    };
    assert!(matches!(
        refusal(run(&b, &edges(&e), &turn)),
        SweepSolidRefusal::MeetsAxis { .. }
    ));
}

/// The pin's `edge_sweep_higher` for a circular arc no plane through the axis holds (it
/// turns any curve the axis meets at most at its ends, `CreateSurfOfRevolution` of its
/// B-spline): the top arc of the radius 2 disc above `y = 0.5`, `(2 cos t, 2 sin t, 4)` for
/// `t` in `[asin 0.25, pi - asin 0.25]`, turned half a radian about the line through
/// `(0, 0, 20)` along `a = (1, 0, 1) / sqrt 2`. Its height along `a`, `sqrt 2 cos t` plus a
/// constant, falls strictly, so the surface passes each parallel once and is built (the
/// arc's exact form turned). The circle's own axis, the z axis, meets the turn's at
/// `(0, 0, 20)`, so its wall is the sphere about that point (ledger-sweep-3), not a general
/// Revolution.
/// Pappus does not hold off a meridian plane: the area element of `rot(u) r(t)` is
/// `|(a x r) x r'| du dt`, `r` from the axis's origin (by quadrature). Before,
/// `TurnedEdge`.
#[test]
fn an_arc_off_every_meridian_plane_turns_where_its_height_is_monotone() {
    let b = disc_cap_prism(0.5);
    let e = [top_circle(&b)];
    let before = face_areas(&b);
    let a = Vec3::new(1.0, 0.0, 1.0) * (0.5 * SQRT_2);
    let lo = scx_num::fmath::asin(0.25);
    let element = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        let r = Vec3::new(2.0 * c, 2.0 * s, -16.0);
        let dr = Vec3::new(-2.0 * s, 2.0 * c, 0.0);
        a.cross(r).cross(dr).length()
    };
    let swept = 0.5 * simpson(element, lo, PI - lo, 20_000);
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 20.0),
        axis: a,
        angle: 0.5,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    let spheres = |x: &Brep| kinds(x).iter().filter(|k| **k == "sphere").count();
    assert_eq!(spheres(&out), spheres(&b) + 1);
    close(face_areas(&out), before + swept);
    close(volume(&out), volume(&b));
    let bad = scx_testkit::bodies::check::violations(
        &out.edit(),
        scx_testkit::bodies::check::Tolerance::default(),
    );
    assert!(bad.is_empty(), "{bad:?}");
}

/// An arc in a plane parallel to the axis but not through it: the same top arc turned a
/// quarter turn about the line `y = -5` of the plane `z = 10`, along x. The arc's height
/// along the axis, `2 cos t`, falls strictly over the arc, so it is built as above; the
/// element is `|(a x r) x r'|`, `r = (2 cos t, 2 sin t + 5, -6)` from the axis's origin.
/// Before, `TurnedEdge`.
#[test]
fn an_arc_in_a_plane_beside_the_axis_turns_to_its_revolution() {
    let b = disc_cap_prism(0.5);
    let e = [top_circle(&b)];
    let before = face_areas(&b);
    let a = Vec3::X;
    let lo = scx_num::fmath::asin(0.25);
    let element = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        let r = Vec3::new(2.0 * c, 2.0 * s + 5.0, -6.0);
        let dr = Vec3::new(-2.0 * s, 2.0 * c, 0.0);
        a.cross(r).cross(dr).length()
    };
    let swept = FRAC_PI_2 * simpson(element, lo, PI - lo, 20_000);
    let turn = Motion::Turn {
        origin: Point3::new(0.0, -5.0, 10.0),
        axis: a,
        angle: FRAC_PI_2,
    };
    let out = run(&b, &edges(&e), &turn).unwrap();
    assert_eq!(out.faces().len(), b.faces().len() + 1);
    close(face_areas(&out), before + swept);
    close(volume(&out), volume(&b));
    assert_checked_clean(&out);
}

/// A slid edge that crosses itself seen along the slide (`bug:slid-edge-self-crossing-unchecked`):
/// the looped cubic Bezier `(0, 0), (3, 3), (-1, 3), (2, 0)` in `z = 0`, a wire, slid 3 up. Its
/// `y = 9 t (1 - t)` and `x = 9 t - 21 t^2 + 14 t^3` meet themselves where `t (1 - t) = 1 / 7`, at
/// `(1, 9 / 7)` (`t = (1 -+ sqrt(3 / 7)) / 2`), so the extrusion would be a sheet crossing itself
/// along the ruling there. No tangent lies along the slide, so the pin builds it, one face, and
/// its own full check passes it; scx refuses it by name.
#[test]
fn a_wire_that_crosses_itself_seen_along_the_slide_is_named() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let looped = NurbsCurve::new(
        knots,
        vec![[0.0; 3], [3.0, 3.0, 0.0], [-1.0, 3.0, 0.0], [2.0, 0.0, 0.0]],
        None,
    )
    .unwrap();
    let curve = Curve::Nurbs(looped.into());
    let w = scx_testkit::bodies::made::wire(
        &curve,
        scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
        &doc(),
    )
    .unwrap();
    let e: Vec<EdgeId> = w.edges().map(scx_brep::Edge::id).collect();
    assert!(matches!(
        unsupported(run(
            &w,
            &edges(&e),
            &Motion::Translate(Vec3::new(0.0, 0.0, 3.0))
        )),
        SweepSolidUnsupported::SlidEdge { .. }
    ));
}

/// A frustum's wall slid aslant (radii 4 and 2, height 10, slid by `(3, 1, 2)`): the wall is
/// cut on its silhouette and its rims' extrusions meet the cone in two plane conics each
/// (scx-ssi's own-circle arm). With `w` the slide's length across the axis, `e` along it and
/// `k` the cone's slope, the union of the frustum `K` and its swept wall fills `vol(K)`, the
/// wall's silhouette band `h (R0 + R1) (w sqrt(1 - l^2) - k e acos(l))` for `l = k e / w`, the
/// top disc's prism `pi R1^2 e`, less `e` times the integral over `t` in `[0, 1]` of the lens
/// where the top disc meets the wall's section at height `h + t e` (radius `R1 + k t e`, centre
/// `t w` across). For `k = 0` this is the cylinder's closed form above to the last digit; the
/// lens integral is smooth, taken here by Gauss-Legendre to rounding.
#[test]
fn a_cone_wall_slid_aslant_is_its_closed_form() {
    let (b, wall) = frustum([4.0, 2.0]);
    let aslant = Motion::Translate(Vec3::new(3.0, 1.0, 2.0));
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = sweep_selected(&b, &faces(&[wall]), &aslant, &mut cx)
        .unwrap()
        .into_body();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
    // Every finding is a face between two solid cells, which a cellular body has by design.
    assert!(
        found
            .list
            .iter()
            .all(|f| matches!(f, scx_check::Finding::NotSolid { .. })),
        "{found:?}"
    );
    let (r0, r1, h, e, w) = (4.0_f64, 2.0_f64, 10.0_f64, 2.0_f64, 10.0_f64.sqrt());
    let k = (r1 - r0) / h;
    let l = k * e / w;
    let acos = scx_num::fmath::acos;
    let lens = |a: f64, b: f64, d: f64| {
        let (p, q) = (
            (d * d + a * a - b * b) / (2.0 * d * a),
            (d * d + b * b - a * a) / (2.0 * d * b),
        );
        let s = (-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b);
        a * a * acos(p) + b * b * acos(q) - s.max(0.0).sqrt() / 2.0
    };
    // Five-point Gauss-Legendre on 400 panels.
    let nodes = [
        (0.0, 128.0 / 225.0),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let n = 400;
    let integral: f64 = (0..n)
        .map(|i| {
            let c = (f64::from(i) + 0.5) / f64::from(n);
            nodes
                .iter()
                .map(|&(x, wt)| {
                    let t = c + x / (2.0 * f64::from(n));
                    wt * lens(r1, r1 - k * e * t, t * w)
                })
                .sum::<f64>()
                / (2.0 * f64::from(n))
        })
        .sum();
    let truth = PI * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0
        + h * (r0 + r1) * (w * (1.0 - l * l).sqrt() - k * e * acos(l))
        + PI * r1 * r1 * e
        - e * integral;
    assert!((truth - 532.457_648_833_894).abs() < 1e-9, "{truth}");
    assert!(solid_regions(&out) >= 3);
    close(volume(&out), truth);
}

/// The belt of the ball of radius `R = 2` between `y = -1` and `y = 1` (a sphere face with
/// two rim circles and no pole, revolved about y), and its sphere face.
fn sphere_belt() -> (Brep, FaceId) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let p = scx_num::vector2d::Point2::new;
    let rho = 3.0_f64.sqrt();
    let region = scx_planar::Region::new(
        vec![
            scx_planar::Segment::line(p(0.0, -1.0), p(rho, -1.0)),
            scx_planar::Segment::arc(
                p(0.0, 0.0),
                p(rho, -1.0),
                p(rho, 1.0),
                scx_num::frame::Sense::Forward,
            ),
            scx_planar::Segment::line(p(rho, 1.0), p(0.0, 1.0)),
            scx_planar::Segment::line(p(0.0, 1.0), p(0.0, -1.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let body = scx_make::revolve(&region, &Frame::WORLD, scx_make::Turn::Full, &mut cx)
        .unwrap()
        .body;
    let face = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    (body, face)
}

/// Five-point Gauss-Legendre of `f` over `[a, b]` on `n` panels.
fn gauss(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let nodes = [
        (0.0, 128.0 / 225.0),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let w = (b - a) / f64::from(n);
    (0..n)
        .map(|i| {
            let c = a + (f64::from(i) + 0.5) * w;
            nodes
                .iter()
                .map(|&(x, wt)| wt * f(c + x * w / 2.0))
                .sum::<f64>()
                * w
                / 2.0
        })
        .sum()
}

/// A sphere face cut on its silhouette and slid aslant (the pin builds the sweep unchecked,
/// docs/12 `curved-face-slid-both-ways-unchecked`): the belt [`sphere_belt`] (`R = 2`, rims
/// at `y = +-h`, `h = 1`, radius `rho = sqrt 3`) slid by `v = (6, 2, 2)`. Its face is cut on
/// the great circle square to `v`, whose slid wall is the cylinder of radius `R` along `v`;
/// each rim arc sweeps the oblique extrusion of its circle, which meets the sphere (and its
/// slid copy) in the circle and its mirror image in the plane through the centre square to
/// `v`, crossing at the silhouette (scx-ssi `oblique`, "A sphere").
///
/// The truth, line by line along `v` (`L = |v|`, `cos a = v_y / L`): the belt meets each
/// line in one chord, entered at `s0` and left at `s1`; the sweep adds `[s0, s0 + L]` where
/// it enters through the sphere face and `[s1, s1 + L]` where it leaves through it. Here
/// `L > 2 R` (every chord is shorter than the slide) and `tan a > rho / h` (no line meets
/// both discs), so a line adds `L` where it leaves through the sphere face, and where it
/// leaves through the top disc it holds `L` in all (it entered through the sphere face). So
/// `vol = vol(B) + L A - V`, `A` the belt's shadow along `v` and `V` the part of the belt
/// that leaves through the top disc: `vol(B) = pi (2 R^2 h - 2 h^3 / 3)`;
/// `A = pi rho^2 cos a + int R^2 sin t F(t) dt` over the face's polar angles `t`, with
/// `F = 2 sqrt(P^2 - Q^2) + 2 Q acos(-Q / P)`, `P = sin a sin t`, `Q = cos a cos t` (the front
/// half's shadow, `P > |Q|` over the face); and
/// `V = cos a (pi rho^2 h cos a + int (Y |c| + (c^2 + Y^2) atan2(Y, |c|)) dx)` over the top
/// disc's `x` along `v`'s part across the axis, `c = x sin a + h cos a`, `Y = sqrt(rho^2 -
/// x^2)` (the chord back from the disc to the sphere, integrated across `x` in closed form).
/// A Monte Carlo of the line lengths (10^6 lines) agrees to its noise (85.52 +- 0.06).
#[test]
fn a_sphere_belt_slid_aslant_is_its_closed_form() {
    let (b, face) = sphere_belt();
    let v = Vec3::new(6.0, 2.0, 2.0);
    // Every finding is a face between two solid cells ([`run_cut`]): the cylinder wall's
    // plane section touches the top disc's rim at the silhouette vertices, held there
    // (row PF2062, an ellipse item).
    let (out, undecided) = run_cut(&b, &faces(&[face]), &Motion::Translate(v));
    // Rims tangent to the slid face at a vertex the shells share are proved to leave it (PF6988).
    let touch = |u: &scx_check::Undecided| matches!(u, scx_check::Undecided::ShellsTouch { .. });
    assert!(!undecided.iter().any(touch), "{undecided:?}");
    let (r, h) = (2.0_f64, 1.0_f64);
    let rho = (r * r - h * h).sqrt();
    let l = v.length();
    let (ca, sa) = (v.y / l, (1.0 - (v.y / l) * (v.y / l)).sqrt());
    let vol_b = PI * (2.0 * r * r * h - 2.0 * h * h * h / 3.0);
    let t0 = scx_num::fmath::acos(h / r);
    let front = |t: f64| {
        let (p, q) = (sa * scx_num::fmath::sin(t), ca * scx_num::fmath::cos(t));
        r * r
            * scx_num::fmath::sin(t)
            * (2.0 * (p * p - q * q).sqrt() + 2.0 * q * scx_num::fmath::acos(-q / p))
    };
    let shadow = PI * rho * rho * ca + gauss(front, t0, PI - t0, 200);
    // `x = rho sin s`, split where `c` changes sign.
    let across = |s: f64| {
        let x = rho * scx_num::fmath::sin(s);
        let c = x * sa + h * ca;
        let y = (rho * rho - x * x).max(0.0).sqrt();
        (y * c.abs() + (c * c + y * y) * scx_num::fmath::atan2(y, c.abs()))
            * rho
            * scx_num::fmath::cos(s)
    };
    let s0 = scx_num::fmath::asin(-h * ca / sa / rho);
    let chords = gauss(across, -FRAC_PI_2, s0, 200) + gauss(across, s0, FRAC_PI_2, 200);
    let top = ca * (PI * rho * rho * h * ca + chords);
    let truth = vol_b + l * shadow - top;
    assert!((truth - 85.483_086_927_8).abs() < 1e-8, "{truth}");
    assert!(solid_regions(&out) >= 3);
    close(volume(&out), truth);
}

/// The cap of the ball of radius `R = 2` above `y = 1` (rim radius `sqrt 3`, height 1),
/// revolved about y: its sphere face has a pole at `(0, 2, 0)`.
fn sphere_cap() -> (Brep, FaceId) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let p = scx_num::vector2d::Point2::new;
    let rho = 3.0_f64.sqrt();
    let region = scx_planar::Region::new(
        vec![
            scx_planar::Segment::line(p(0.0, 1.0), p(rho, 1.0)),
            scx_planar::Segment::arc(
                p(0.0, 0.0),
                p(rho, 1.0),
                p(0.0, 2.0),
                scx_num::frame::Sense::Forward,
            ),
            scx_planar::Segment::line(p(0.0, 2.0), p(0.0, 1.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let body = scx_make::revolve(&region, &Frame::WORLD, scx_make::Turn::Full, &mut cx)
        .unwrap()
        .body;
    let face = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    (body, face)
}

/// A sphere face with a pole slid one way (every point's normal within 60 degrees of the
/// axis, the slide within 30 of it): the pole is a point of the face's inside the slide
/// carries off it, so its path lies inside the piece and stands no wall. Each line along
/// `v` that meets the cap enters through its disc and leaves through its sphere face, so
/// the sweep adds `L` along it: the union fills the cap, `pi H^2 (3 R - H) / 3 = 5 pi / 3`,
/// and `L` times the disc's shadow `pi rho^2 cos a`, that is `3 pi v_y`.
#[test]
fn a_sphere_cap_with_a_pole_slid_one_way_fills_its_sweep() {
    let (b, face) = sphere_cap();
    for v in [Vec3::new(0.0, 3.0, 0.0), Vec3::new(1.0, 4.0, 0.5)] {
        let out = run(&b, &faces(&[face]), &Motion::Translate(v)).unwrap();
        let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
        let doc = doc();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(
            found
                .list
                .iter()
                .all(|f| matches!(f, scx_check::Finding::NotSolid { .. })),
            "{found:?}"
        );
        assert_eq!(solid_regions(&out), 2);
        close(volume(&out), 5.0 * PI / 3.0 + 3.0 * PI * v.y);
    }
    // Slid across the axis the face is cut on its silhouette, which a pole is refused by
    // name.
    let across = Motion::Translate(Vec3::new(3.0, 0.0, 0.0));
    assert_eq!(
        unsupported(run(&b, &faces(&[face]), &across)),
        SweepSolidUnsupported::CurvedSlide { face }
    );
}

/// The top edge of a body turned in its own plane `z`, about the upright line through `at`.
fn turned_flat(
    b: &Brep,
    e: EdgeId,
    z: f64,
    at: [f64; 2],
    angle: f64,
) -> Result<Brep, SweepSolidError> {
    let turn = Motion::Turn {
        origin: Point3::new(at[0], at[1], z),
        axis: Vec3::Z,
        angle,
    };
    run(b, &edges(&[e]), &turn)
}

/// An edge turned in its own plane sweeps the part of a ring between its ends' distances from
/// the axis, `a / 2 (r1^2 - r0^2)`, where its distance runs one way: each circle about the axis
/// meets it once. Where the distance turns back the edge and its turned copy cross, and there is
/// no such face: refused. A straight edge, an arc and a quarter ellipse, about axes all round
/// them; the distance is read off closely set points of each. (Many are refused for another
/// reason, the wall lying over the body's own top; none is refused as unsupported that turns.)
#[test]
fn an_edge_turned_in_its_own_plane_is_a_ring_where_its_distance_runs_one_way() {
    type Shape = (&'static str, Brep, EdgeId, f64, fn(f64) -> [f64; 2]);
    let (c, d, q) = (cube(10.0), disc_cap_prism(0.5), quarter_ellipse_prism());
    let shapes: [Shape; 3] = [
        (
            "line",
            c.clone(),
            edge_at(&c, Point3::new(5.0, 0.0, 10.0)),
            10.0,
            |s| [10.0 * s, 0.0],
        ),
        ("arc", d.clone(), top_circle(&d), 4.0, |s| {
            let end = scx_num::fmath::asin(0.25);
            let (y, x) = scx_num::fmath::sin_cos(end + (PI - 2.0 * end) * s);
            [2.0 * x, 2.0 * y]
        }),
        ("ellipse", q.clone(), top_arc(&q), 4.0, |s| {
            let (y, x) = scx_num::fmath::sin_cos(FRAC_PI_2 * s);
            [3.0 * x, 2.0 * y]
        }),
    ];
    for (name, b, e, z, point) in shapes {
        let before = face_areas(&b);
        let (mut built, mut back) = (0, 0);
        for i in 0..11 {
            for j in 0..7 {
                // off the shapes' own symmetries, so that no distance is only just one way
                let at = [-3.17 + 1.31 * f64::from(i), -4.23 + 1.37 * f64::from(j)];
                let r: Vec<f64> = (0..=2000)
                    .map(|k| {
                        let [x, y] = point(f64::from(k) / 2000.0);
                        scx_num::fmath::hypot(x - at[0], y - at[1])
                    })
                    .collect();
                let up = r.windows(2).all(|w| w[1] > w[0]);
                let down = r.windows(2).all(|w| w[1] < w[0]);
                for angle in [0.3, -0.3] {
                    let got = turned_flat(&b, e, z, at, angle);
                    let what = format!("{name} about {at:?} by {angle}");
                    if up || down {
                        let out = match got {
                            Ok(out) => out,
                            // the wall over the top it hangs from
                            Err(SweepSolidError::Boolean(_)) => continue,
                            Err(e) => panic!("{what}: {e:?}"),
                        };
                        built += 1;
                        assert_eq!(out.faces().len(), b.faces().len() + 1, "{what}");
                        let ring = 0.15 * (r[0] * r[0] - r[2000] * r[2000]).abs();
                        close(face_areas(&out), before + ring);
                        assert!(solid_regions(&out) == 1, "{what}");
                    } else {
                        back += 1;
                        assert_eq!(
                            got.map(|o| face_areas(&o) - before),
                            Err(SweepSolidError::Unsupported(
                                SweepSolidUnsupported::TurnedEdge { edge: e }
                            )),
                            "{what}"
                        );
                    }
                }
            }
        }
        assert!(
            built >= 10 && back >= 10,
            "{name}: {built} built, {back} turn back"
        );
    }
}

/// The nearest point of a straight edge at its very end: the distance runs one way still, up to
/// the resolution, and a little past the end it does not.
#[test]
fn a_straight_edge_square_to_the_axis_may_begin_at_its_nearest_point() {
    let b = cube(10.0);
    let e = edge_at(&b, Point3::new(5.0, 0.0, 10.0));
    for (x, r1) in [(0.0, 109.0), (-1.0, 130.0)] {
        for angle in [-0.3, -1.5, -3.0] {
            let out = turned_flat(&b, e, 10.0, [x, -3.0], angle).unwrap();
            let ring = -0.5 * angle * (r1 - (9.0 + x * x));
            close(face_areas(&out), 600.0 + ring);
        }
    }
    for x in [0.01, 5.0, 9.99] {
        let got = unsupported(turned_flat(&b, e, 10.0, [x, -3.0], -0.3));
        assert_eq!(got, SweepSolidUnsupported::TurnedEdge { edge: e }, "{x}");
    }
}

/// A whole circle turned in its plane, about its own axis or another: every circle about the
/// axis meets it twice, or it lies on one of them and sweeps nothing.
#[test]
fn a_whole_circle_turned_in_its_plane_is_named() {
    let b = rod();
    let e = top_circle(&b);
    for at in [[0.0, 0.0], [0.5, 0.0], [5.0, 0.0], [-3.0, 4.0]] {
        for angle in [0.3, 2.0, TAU] {
            let got = unsupported(turned_flat(&b, e, 4.0, at, angle));
            assert_eq!(got, SweepSolidUnsupported::TurnedEdge { edge: e }, "{at:?}");
        }
    }
    let d = disc_cap_prism(0.5);
    let arc = top_circle(&d);
    let got = unsupported(turned_flat(&d, arc, 4.0, [0.0, 0.0], 0.3));
    assert_eq!(
        got,
        SweepSolidUnsupported::TurnedEdge { edge: arc },
        "along itself"
    );
}

/// An axis that goes through the turned curve is refused as that, at an end and inside; one
/// through the rest of an arc's circle is not.
#[test]
fn an_axis_through_an_edge_turned_in_its_plane_is_refused() {
    let (rod, cap, quarter) = (rod(), disc_cap_prism(0.5), quarter_ellipse_prism());
    let (ring, arc, bend) = (top_circle(&rod), top_circle(&cap), top_arc(&quarter));
    let lo = scx_num::fmath::asin(0.25);
    let on = |t: f64, a: f64, b: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        [a * c, b * s]
    };
    for (b, e, at) in [
        (&rod, ring, on(0.0, 2.0, 2.0)),
        (&rod, ring, on(2.5, 2.0, 2.0)),
        (&cap, arc, on(lo, 2.0, 2.0)),
        (&cap, arc, on(PI - lo, 2.0, 2.0)),
        (&cap, arc, on(1.0, 2.0, 2.0)),
        (&quarter, bend, on(FRAC_PI_4, 3.0, 2.0)),
    ] {
        let got = refusal(turned_flat(b, e, 4.0, at, 0.3));
        assert_eq!(got, SweepSolidRefusal::MeetsAxis { edge: e }, "{at:?}");
    }
    // (2, 0), below the arc's end: the arc runs from it all the way
    let out = turned_flat(&cap, arc, 4.0, [2.0, 0.0], -0.3).unwrap();
    // the squares of the ends' distances from it: 8 (1 - cos t)
    let ring = 0.15 * 16.0 * scx_num::fmath::cos(lo);
    close(face_areas(&out), face_areas(&cap) + ring);
}

/// An arc whose circle touches the axis outside the arc sweeps a part of a horn torus. Its area
/// is Pappus's: the turn times `integral (2 + 2 sin t) 2 dt` over the arc.
#[test]
fn an_arc_whose_circle_touches_the_axis_sweeps_a_horn_torus() {
    let b = disc_cap_prism(0.5);
    let e = top_circle(&b);
    let lo = scx_num::fmath::asin(0.25);
    let moment = 4.0 * (PI - 2.0 * lo) + 8.0 * scx_num::fmath::cos(lo);
    for angle in [0.4, FRAC_PI_2, 3.0] {
        let turn = Motion::Turn {
            origin: Point3::new(0.0, -2.0, 4.0),
            axis: Vec3::X,
            angle,
        };
        let out = run(&b, &edges(&[e]), &turn).unwrap();
        assert_eq!(out.faces().len(), b.faces().len() + 1);
        let tori = kinds(&out).iter().filter(|k| **k == "torus").count();
        assert_eq!(tori, 1);
        close(face_areas(&out), face_areas(&b) + angle * moment);
        close(volume(&out), volume(&b));
    }
}

/// A straight edge turned about the upright line through one of its ends sweeps a sector of a
/// disc, its end on the axis the sector's point.
#[test]
fn a_straight_edge_turned_about_its_own_end_sweeps_a_sector() {
    let b = cube(10.0);
    let e = edge_at(&b, Point3::new(5.0, 0.0, 10.0));
    for (x, angle) in [(0.0, -0.3), (0.0, -2.0), (10.0, 0.3), (10.0, 2.0)] {
        let out = turned_flat(&b, e, 10.0, [x, 0.0], angle).unwrap();
        close(face_areas(&out), 600.0 + 50.0 * angle.abs());
    }
}

/// A block whose top edge starts at `(f, f, 10)` and runs `len` along `(3, 4) / 5`, or against
/// it (`back`), the body on its left; that edge.
fn edge_far_out(f: f64, len: f64, back: bool) -> (Brep, EdgeId) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let along = if back { -1.0 } else { 1.0 };
    let x = Vec3::new(3.0 * along, 4.0 * along, 0.0);
    let frame = Frame::new(Point3::new(f, f, 0.0), Vec3::Z, x).unwrap();
    let mm = Length::from_mm;
    let b = block(&frame, [mm(len), mm(10.0), mm(10.0)], &mut cx)
        .unwrap()
        .body;
    let ends = [
        Point3::new(f, f, 10.0),
        Point3::new(f, f, 10.0) + x * (0.2 * len),
    ];
    let near = |p: Point3| ends.iter().any(|q| q.distance(p) < 1e-6);
    let e = b
        .edges()
        .find(|e| near(e.start().point()) && near(e.end().point()))
        .unwrap()
        .id();
    (b, e)
}

/// The point nearest the axis is read off the edge's stored line about a local origin. Far out
/// the ends of a short edge are rounded to 2.4e-7 (at 2^30), so their chord leans, and 5 away
/// it would put the nearest point 1.2e-5 inside. The edge that starts (or ends) at its nearest
/// point sweeps its thin ring there as it does at the origin, whichever way it runs; one that
/// has it inside is refused in both places.
#[test]
fn a_short_edge_far_out_turns_as_it_does_at_the_origin() {
    for f in [0.0, 1_073_741_824.0] {
        for back in [false, true] {
            for len in [0.01, 0.012, 0.02] {
                let (b, e) = edge_far_out(f, len, back);
                let along = if back { -1.0 } else { 1.0 };
                // `at` along the edge, 5 off it on the side away from the body
                let about = |at: f64| {
                    let (x, y) = (0.6 * along, 0.8 * along);
                    [f + at * x + 5.0 * y, f + at * y - 5.0 * x]
                };
                for (at, angle) in [(0.0, -0.3), (len, 0.3)] {
                    let what = format!("{f} {len} {back} {at}");
                    let out = turned_flat(&b, e, 10.0, about(at), angle)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert_eq!(out.faces().len(), b.faces().len() + 1, "{what}");
                    if len == 0.01 {
                        assert_ring_open(&out, f > 0.0, &what);
                    } else {
                        assert_checked_clean(&out);
                    }
                }
                for angle in [0.3, -0.3] {
                    let got = unsupported(turned_flat(&b, e, 10.0, about(0.5 * len), angle));
                    assert_eq!(got, SweepSolidUnsupported::TurnedEdge { edge: e }, "{f}");
                }
            }
        }
    }
}

/// The nearest point counts as an edge's end within the resolution, 1e-5 along the edge: of a
/// line and of an arc, whose nearest and farthest points are read off its own circle, near its
/// centre and far from it.
#[test]
fn a_nearest_point_within_the_resolution_of_an_end_is_the_end() {
    let b = cube(10.0);
    let e = edge_at(&b, Point3::new(5.0, 0.0, 10.0));
    let out = turned_flat(&b, e, 10.0, [9e-6, -3.0], -0.3).unwrap();
    close(face_areas(&out), 600.0 + 15.0 - 3.0 * 9e-6);
    let got = unsupported(turned_flat(&b, e, 10.0, [11e-6, -3.0], -0.3));
    assert_eq!(got, SweepSolidUnsupported::TurnedEdge { edge: e });

    // the arc of radius 2 from the angle `lo` up; its end there is its nearest point to an
    // axis at that angle
    let b = disc_cap_prism(0.5);
    let e = top_circle(&b);
    let lo = scx_num::fmath::asin(0.25);
    for d in [3.0, 10.0] {
        let about = |along: f64| {
            let (s, c) = scx_num::fmath::sin_cos(lo + along / 2.0);
            [d * c, d * s]
        };
        let out = turned_flat(&b, e, 4.0, about(9e-6), -0.3).unwrap();
        // the squares of the ends' distances are apart by 4 d (cos 0 - cos of the arc)
        let ring = 0.15 * 4.0 * d * (1.0 + scx_num::fmath::cos(2.0 * lo));
        assert!(
            (face_areas(&out) - face_areas(&b) - ring).abs() < 1e-4,
            "{d}"
        );
        let got = unsupported(turned_flat(&b, e, 4.0, about(11e-6), -0.3));
        assert_eq!(got, SweepSolidUnsupported::TurnedEdge { edge: e }, "{d}");
    }
}

/// An arc whose circle is about the axis but for `d` sweeps a wall that widens to `2 d`. It is
/// one where that is the resolution or more, exactly 1e-5 with it; below, it is refused.
#[test]
fn an_arc_nearly_about_the_axis_sweeps_a_wall_wider_than_the_resolution() {
    // from the angle 0 to a half turn, its nearest and farthest points its ends
    let b = disc_cap_prism(0.0);
    let e = top_circle(&b);
    for d in [9e-6, 5e-6_f64.next_up(), 5e-6] {
        let out = turned_flat(&b, e, 4.0, [d, 0.0], -0.3).unwrap();
        // the squares of the ends' distances are apart by 4 * 2 * d
        let ring = face_areas(&out) - face_areas(&b);
        assert!((ring - 0.15 * 8.0 * d).abs() < 1e-8, "{d}: {ring}");
    }
    for d in [5e-6_f64.next_down(), 4e-6] {
        let got = unsupported(turned_flat(&b, e, 4.0, [d, 0.0], -0.3));
        assert_eq!(got, SweepSolidUnsupported::TurnedEdge { edge: e }, "{d}");
    }
}

/// [`turned_flat`] with `limit` units of work: the outcome.
fn turned_flat_within(
    limit: u64,
    b: &Brep,
    e: EdgeId,
    at: [f64; 2],
) -> Result<Brep, SweepSolidError> {
    let doc = doc();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new().with_budget(limit);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let turn = Motion::Turn {
        origin: Point3::new(at[0], at[1], 4.0),
        axis: Vec3::Z,
        angle: 0.3,
    };
    sweep_selected(b, &edges(&[e]), &turn, &mut cx).map(|d| d.body)
}

/// A circle about the axis, or nearly, is told from its radius and centre: no work, however
/// long it is. (Halved down to the resolution it took a million steps.) A curve that is not a
/// circle is halved, on the caller's budget: with none left it says so.
#[test]
fn a_circle_near_the_axis_costs_no_search_and_a_spline_is_charged() {
    let b = rod();
    let e = top_circle(&b);
    for d in [0.0, 1e-6, 1e-5, 1e-3] {
        let got = unsupported(turned_flat_within(0, &b, e, [d, 0.0]));
        assert_eq!(got, SweepSolidUnsupported::TurnedEdge { edge: e }, "{d}");
    }
    let b = quarter_ellipse_prism();
    let e = top_arc(&b);
    // nearest and farthest inside it: refused by name with work to spare
    let at = [0.7, 0.4];
    let got = unsupported(turned_flat_within(1000, &b, e, at));
    assert_eq!(got, SweepSolidUnsupported::TurnedEdge { edge: e });
    let err = turned_flat_within(0, &b, e, at).unwrap_err();
    assert_eq!(err.kind(), scx_num::error::ErrorKind::Exhausted, "{err:?}");
}

/// A curve that no plane through the axis holds is cut into pieces until its surface is proved to
/// pass each parallel once, on the caller's budget: what the sweep tells is enough, and with less
/// it says that the budget ran out, not that the edge can't be turned. The cubic
/// `(2 + t^2, 1, t^3 - t)` over `[-0.9, 0.9]`, turned about the z axis: its distance turns at
/// `t = 0` and its height at `t = +-1 / sqrt 3`, so it is cut into four pieces at least.
#[test]
fn a_curve_off_every_meridian_plane_is_proved_on_the_callers_budget() {
    let (x, z) = ([2.81, 1.73, 1.73, 2.81], [0.171, 1.029, -1.029, -0.171]);
    let u = scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net: Vec<[f64; 3]> = x
        .iter()
        .zip(z)
        .flat_map(|(&x, z)| [[x, 1.0, z], [x, -1.0, z]])
        .collect();
    let net = scx_nurbs_surface::Net::new(4, 2, net).unwrap();
    let surface = scx_nurbs_surface::NurbsSurface::new(u, v, net, None).unwrap();
    let doc = doc();
    let free = Stop::new();
    let (mut scratch, settings) = (Scratch::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &free, &NoTrace);
    let b = scx_make::nurbs_sheet(surface, None, &mut cx).unwrap().body;
    let e = b
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(0.5 * (interval.min() + interval.max()));
                (m - Point3::new(2.0, 1.0, 0.0)).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let turn = Motion::Turn {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: 0.3,
    };
    let sweep = |limit: u64| {
        let mut scratch = Scratch::new();
        let settings = Settings::new().with_budget(limit);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &free, &NoTrace);
        let made = sweep_selected(&b, &edges(&[e]), &turn, &mut cx);
        (
            made.map(|d| (d.report.work, d.body.faces().len())),
            scratch.charged(),
        )
    };
    let (made, charged) = sweep(1 << 20);
    let (told, count) = made.unwrap();
    assert_eq!((told, count), (charged, 2));
    // the curve's four control points, and those of one piece, its halves and theirs
    assert!(told >= 4 + 7 * 4, "{told}");
    let (exact, _) = sweep(told);
    assert_eq!(exact.unwrap(), (told, 2));
    for short in [0, 4, told / 2, told - 1] {
        let (made, spent) = sweep(short);
        let err = made.unwrap_err();
        assert_eq!(
            err.kind(),
            scx_num::error::ErrorKind::Exhausted,
            "{short} of {told}: {err:?}"
        );
        assert!(spent > short && spent <= told, "{short} of {told}: {spent}");
    }
}

/// The walls of one call share one budget, and what their proofs spent is counted whether the
/// edge is swept or refused: two edges need twice what one does, and a grant between the two
/// runs out on the second.
#[test]
fn the_walls_of_a_sweep_share_one_budget() {
    let b = quarter_ellipse_prism();
    let bottom = b
        .edges()
        .find(|e| {
            e.start().point().z < 1.0
                && matches!(e.shape(), EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_)))
        })
        .unwrap()
        .id();
    let top = top_arc(&b);
    let sweep = |which: &[EdgeId], at: [f64; 2], limit: u64| {
        let doc = doc();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let settings = Settings::new().with_budget(limit);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let turn = Motion::Turn {
            origin: Point3::new(at[0], at[1], 0.0),
            axis: Vec3::Z,
            angle: 0.3,
        };
        let made = sweep_selected(&b, &edges(which), &turn, &mut cx);
        (made.map(|d| d.report.work), scratch.charged())
    };
    // both ends' distances run one way about the origin
    let (one, charged) = sweep(&[top], [0.0, 0.0], u64::MAX);
    let one = one.unwrap();
    assert!(one > 0 && one == charged, "{one} {charged}");
    let (both, _) = sweep(&[top, bottom], [0.0, 0.0], u64::MAX);
    assert_eq!(both.unwrap(), 2 * one);
    let (short, spent) = sweep(&[top, bottom], [0.0, 0.0], one + one / 2);
    assert_eq!(
        short.unwrap_err().kind(),
        scx_num::error::ErrorKind::Exhausted
    );
    assert!(spent > one, "{spent}");
    // refused: the work is counted all the same
    let (refused, spent) = sweep(&[top], [0.7, 0.4], 100_000);
    assert_eq!(
        refused,
        Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::TurnedEdge { edge: top }
        ))
    );
    assert!(spent > 0);
}
