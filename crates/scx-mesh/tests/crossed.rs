// Written for solidcorex. Apache-2.0.
//! Reconstruction of a block cut through along several axes (`scx_mesh::crossed`, the pin's
//! `mesh_reconstruction::crossed`, #23546), made by Booleans of the makers' bodies,
//! tessellated, welded and reconstructed through [`reconstruct`], checked against closed forms.
//!
//! - The truth row: a block `60 x 40 x 30` bored through along X and along Y by equal bores of
//!   radius 6 whose axes meet (`60*40*30 - pi*36*(60 + 40) + 16*216/3`: the bores, less their
//!   common part, the Steinmetz solid), in a plain frame and a tilted one: the form is
//!   [`Form::Crossed`], the volume the closed form to a millionth, the proof within the fit.
//! - Declines: a block bored along X only is one prism (not crossed); a bore whose far end is
//!   blind leaves the caps unmatched and the form is not crossed; the standalone recogniser
//!   names why.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_mesh::stl::{self, Format};
use scx_mesh::{
    Fit, Form, MeshError, NotCrossed, Proof, Recognised, Reconstructed, Short, TriMesh, Weld,
    crossed, reconstruct, weld,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{TessSpec, tessellate};

const FIT: f64 = 0.05;
const CHORD: f64 = 0.01;
const R: f64 = 6.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

fn frames() -> [Frame; 2] {
    [
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Frame::new(
            Point3::new(125.0, -212.5, 60.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(-3.0, 0.5, 1.0),
        )
        .unwrap(),
    ]
}

/// A frame at the point `(x, y, z)` of `frame`, its z axis along `frame`'s `axis` ('x', 'y', 'z').
fn along(frame: &Frame, (x, y, z): (f64, f64, f64), axis: char) -> Frame {
    let o =
        frame.origin() + frame.x().as_vec() * x + frame.y().as_vec() * y + frame.z().as_vec() * z;
    let (zv, hint) = match axis {
        'x' => (frame.x().as_vec(), frame.y().as_vec()),
        'y' => (frame.y().as_vec(), frame.z().as_vec()),
        _ => (frame.z().as_vec(), frame.x().as_vec()),
    };
    Frame::new(o, zv, hint).unwrap()
}

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    cx_run(|cx| boolean(a, b, BooleanOp::Subtract, cx).unwrap().body)
}

/// The block `[0, 60] x [0, 40] x [0, 30]` in `frame`, bored along X at `(y, z) = (20, 15)`
/// and, when `y_bore`, along Y at `(x, z) = (30, 15)`, each through and `R` in radius.
fn bored(frame: &Frame, x_bore: bool, y_bore: bool) -> Brep {
    let mut body = block(
        &along(frame, (0.0, 0.0, 0.0), 'z'),
        [mm(60.0), mm(40.0), mm(30.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    // the frame of `along(.., 'z')` has the block's own axes: x along frame x
    if x_bore {
        let tool = cylinder(
            &along(frame, (-5.0, 20.0, 15.0), 'x'),
            mm(R),
            mm(70.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        body = minus(&body, &tool);
    }
    if y_bore {
        let tool = cylinder(
            &along(frame, (30.0, -5.0, 15.0), 'y'),
            mm(R),
            mm(50.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        body = minus(&body, &tool);
    }
    body
}

fn tessellated(body: &Brep) -> TriMesh {
    let doc = doc();
    let spec = TessSpec::new(mm(CHORD), doc.resolution()).unwrap();
    let t = tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let soup: Vec<[Point3; 3]> = t
        .triangles
        .iter()
        .map(|c| c.map(|i| t.positions[i as usize]))
        .collect();
    weld(&soup, Weld::Exact, &doc).unwrap()
}

fn run(mesh: &TriMesh) -> Reconstructed {
    cx_run(|cx| reconstruct(mesh, Fit { deviation: mm(FIT) }, cx).unwrap())
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_block_bored_on_two_axes_is_the_intersection_of_its_extrusions() {
    let truth = 60.0 * 40.0 * 30.0 - PI * R * R * (60.0 + 40.0) + 16.0 * R * R * R / 3.0;
    for frame in frames() {
        let made = bored(&frame, true, true);
        assert!((volume_of(&made) - truth).abs() <= 1e-9 * truth);
        let mesh = tessellated(&made);
        let r = run(&mesh);
        let Form::Crossed { axes, .. } = r.form else {
            panic!("form {:?}", r.form);
        };
        assert_eq!(axes, 3);
        // accepted by the certificates and the volume, not the distance proof
        assert_eq!(
            r.proof,
            Proof::Unproven {
                why: Short::Certified
            }
        );
        let v = volume_of(&r.body);
        assert!(
            (v - truth).abs() <= 1e-6 * truth,
            "volume {v}, truth {truth}"
        );
        // a second run is the same to the bit
        let again = run(&mesh);
        assert_eq!(volume_of(&again.body).to_bits(), v.to_bits());
    }
}

#[test]
fn a_block_bored_on_one_axis_is_not_crossed() {
    let [frame, _] = frames();
    let mesh = tessellated(&bored(&frame, true, false));
    let why = cx_run(|cx| crossed(&mesh, Fit { deviation: mm(FIT) }, cx).unwrap());
    // the block's own axes: the bore's section is a circle in a rectangle on X, the other two
    // sections are rectangles: the three extrusions intersect to the block less the bore,
    // which is the same solid, so it is recognised as crossed or as a prism first by
    // `reconstruct`; the standalone recogniser accepts it, naming nothing against it.
    assert!(matches!(
        why,
        Recognised::Found(_)
            | Recognised::NotRecognised {
                why: NotCrossed::TooFewAxes
            }
    ));
    let r = run(&mesh);
    assert!(matches!(r.form, Form::Extrusion { .. }), "{:?}", r.form);
}

/// A bore blind at one end: the two caps along its axis differ, and the other axes' caps are
/// whole, so nothing holds the bore's wall: the wall's triangles lie on no extrusion's boundary.
#[test]
fn a_blind_bore_is_declined_by_name() {
    let [frame, _] = frames();
    let block = bored(&frame, false, false);
    let tool = cylinder(
        &along(&frame, (-5.0, 20.0, 15.0), 'x'),
        mm(R),
        mm(35.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let mesh = tessellated(&minus(&block, &tool));
    let why = cx_run(|cx| crossed(&mesh, Fit { deviation: mm(FIT) }, cx).unwrap());
    assert!(
        matches!(
            why,
            Recognised::NotRecognised {
                why: NotCrossed::OffBoundary { .. }
            }
        ),
        "{why:?}"
    );
    let r = run(&mesh);
    assert!(!matches!(r.form, Form::Crossed { .. }));
}

/// A run that spends its budget says so wherever it was, also while the solid it has built is measured. It does not
/// say that the mesh is no intersection of extrusions.
#[test]
fn a_spent_budget_is_not_told_as_a_mesh_that_is_not_crossed() {
    let [frame, _] = frames();
    let mesh = tessellated(&bored(&frame, true, true));
    let fit = Fit { deviation: mm(FIT) };
    let doc = doc();
    let within = |limit: u64| {
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        crossed(&mesh, fit, &mut cx)
    };
    let (mut short, mut enough) = (0, 1 << 25);
    assert!(matches!(within(enough), Ok(Recognised::Found(_))));
    while enough - short > 1 {
        let limit = short + (enough - short) / 2;
        match within(limit) {
            Ok(Recognised::Found(_)) => enough = limit,
            Err(MeshError::Exhausted(e)) => {
                assert_eq!(e.limit, limit);
                short = limit;
            }
            other => panic!("{limit}: {other:?}"),
        }
    }
}

/// The block `[0, 60] x [0, 40] x [0, 30]` in `frame`, bored along X at `(y, z) = (20, x_z)`
/// and along `axis` ('y' at `(x, z) = (30, y_z)`, 'z' at `(x, y) = (30, 20)`), each through
/// and `R` in radius.
fn bored_at(frame: &Frame, x_z: f64, axis: char, y_z: f64) -> Brep {
    let doc = doc();
    let block = block(
        &along(frame, (0.0, 0.0, 0.0), 'z'),
        [mm(60.0), mm(40.0), mm(30.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (at, len) = if axis == 'y' {
        ((30.0, -5.0, y_z), 50.0)
    } else {
        ((30.0, 20.0, -5.0), 40.0)
    };
    let x_tool = cylinder(
        &along(frame, (-5.0, 20.0, x_z), 'x'),
        mm(R),
        mm(70.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let y_tool = cylinder(
        &along(frame, at, axis),
        mm(R),
        mm(len),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    minus(&minus(&block, &x_tool), &y_tool)
}

/// One bored block through `f32` (see [`crossing_bores_stay_crossed_through_f32`]): the body
/// of `bored_at`, tessellated, written as binary STL, read back (every coordinate rounded to
/// `f32`), welded and reconstructed. Returns its form, its volume and the pin's bound on the
/// volume's distance from the closed form `truth`: `f32` moves a vertex by at most
/// `sqrt 3 M 2^-24` (`M` the largest coordinate), a circle fitted through three of them three
/// times that, and that over the boundary's area bounds the volume (never less than a
/// millionth of it).
fn through_f32(frame: &Frame, x_z: f64, axis: char, y_z: f64, truth: f64) -> (Form, f64, f64) {
    let (read, bound) = read_f32(frame, x_z, axis, y_z, truth);
    let r = run(&read.weld(Weld::Within(mm(FIT)), &doc()).unwrap());
    (r.form, volume_of(&r.body), bound)
}

/// The facets of [`through_f32`]'s body read back from binary STL, and the volume bound.
fn read_f32(frame: &Frame, x_z: f64, axis: char, y_z: f64, truth: f64) -> (stl::Facets, f64) {
    let made = bored_at(frame, x_z, axis, y_z);
    assert!((volume_of(&made) - truth).abs() <= 1e-9 * truth);
    let doc = doc();
    let spec = TessSpec::new(mm(CHORD), doc.resolution()).unwrap();
    let t = tessellate(&made, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let soup: Vec<[Point3; 3]> = t
        .triangles
        .iter()
        .map(|c| c.map(|i| t.positions[i as usize]))
        .collect();
    let bytes = stl::write(&soup, Format::Binary).unwrap();
    let read = stl::read(&bytes).unwrap();
    let rounded = &read.facets;
    // f32 does round: the soup read back is not the soup written, so it is welded as the
    // pin welds (within the fit, 0.05), not exactly.
    assert_ne!(*rounded, soup);
    let biggest = rounded
        .iter()
        .flatten()
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    // The boundary's area, over-counted: the six sides and the two bores' walls.
    let area = 2.0 * (60.0 * 40.0 + 60.0 * 30.0 + 40.0 * 30.0) + 2.0 * PI * R * (60.0 + 40.0);
    let bound =
        (3.0 * 3f64.sqrt() * biggest * f64::from(f32::EPSILON) / 2.0 * area).max(1e-6 * truth);
    // The file carries its rounding: half an f32 ulp of the largest coordinate.
    assert!(
        read.accuracy.mm() > 0.0 && read.accuracy.mm() <= biggest * f64::from(f32::EPSILON) / 2.0
    );
    (read, bound)
}

/// The pin's bored-block cases through `f32` (tangency-labs/solidcore#3405,
/// `a_block_bored_on_two_axes_gets_exact_cylinders_and_planes` and
/// `a_block_bored_along_x_and_z_...`, whose meshes the pin rounds to `f32` as STL stores
/// them), the bores crossing: along X and Y with their axes meeting, and along X and Z, in a
/// plain frame and a tilted one. The form is still [`Form::Crossed`] with its three axes and
/// the volume the closed form's (the block less the bores, `pi R^2` per unit of length, plus
/// the Steinmetz solid `16 R^3 / 3` where they cross) within the `f32` bound.
fn assert_crossing_through_f32(frame: &Frame) {
    let block = 60.0 * 40.0 * 30.0;
    let bore = |len: f64| PI * R * R * len;
    let steinmetz = 16.0 * R * R * R / 3.0;
    for (axis, y_z, len) in [('y', 15.0, 40.0), ('z', 0.0, 30.0)] {
        let truth = block - bore(60.0 + len) + steinmetz;
        let what = format!("{axis}, origin {:?}", frame.origin());
        let (form, v, bound) = through_f32(frame, 15.0, axis, y_z, truth);
        let Form::Crossed { axes, .. } = form else {
            panic!("{what}: form {form:?}");
        };
        assert_eq!(axes, 3, "{what}");
        assert!(
            (v - truth).abs() <= bound,
            "{what}: volume {v}, truth {truth}, bound {bound}"
        );
    }
}

#[test]
fn crossing_bores_stay_crossed_through_f32() {
    let [plain, _] = frames();
    assert_crossing_through_f32(&plain);
}

/// As [`crossing_bores_stay_crossed_through_f32`] in the tilted frame (beyond the pin, which
/// tests only the plain one). PF1831: the `f32` rounding of coordinates near 300 turns a cap
/// triangle's normal by far more than the axis key, so the votes for one axis split and no
/// axis had triangles facing both ways; the mesh was read as faceted. The mesh now carries
/// the rounding its file stored ([`scx_mesh::TriMesh::accuracy`]), and recognition joins the
/// votes and reads the caps within it.
#[test]
fn tilted_crossing_bores_stay_crossed_through_f32() {
    let [_, tilted] = frames();
    assert_crossing_through_f32(&tilted);
}

/// The same tilted `f32` facets welded as an exact soup (accuracy 0, what the mesh declares
/// decides, not a guess from its coordinates): recognition is exact as before, so the
/// rounded votes stay split and the crossed reader finds too few axes, as main did.
#[test]
fn tilted_f32_facets_declared_exact_are_not_crossed() {
    let [_, tilted] = frames();
    let truth = 60.0 * 40.0 * 30.0 - PI * R * R * (60.0 + 40.0) + 16.0 * R * R * R / 3.0;
    let (read, _) = read_f32(&tilted, 15.0, 'y', 15.0, truth);
    let mesh = weld(&read.facets, Weld::Within(mm(FIT)), &doc()).unwrap();
    assert_eq!(mesh.accuracy().mm(), 0.0);
    let got = cx_run(|cx| crossed(&mesh, Fit { deviation: mm(FIT) }, cx).unwrap());
    assert!(
        matches!(
            got,
            Recognised::NotRecognised {
                why: NotCrossed::TooFewAxes
            }
        ),
        "{got:?}"
    );
    let welded = read.weld(Weld::Within(mm(FIT)), &doc()).unwrap();
    assert_eq!(welded.accuracy(), read.accuracy);
    let got = cx_run(|cx| crossed(&welded, Fit { deviation: mm(FIT) }, cx).unwrap());
    assert!(matches!(got, Recognised::Found(_)), "{got:?}");
}

/// As [`crossing_bores_stay_crossed_through_f32`], the bores apart (the pin's `crossing =
/// false`: one 8 up and one 22, their axes 14 apart): the form is [`Form::Crossed`], the
/// pin's route for this body, and the volume is the block less the two bores
/// (`pi R^2 (60 + 40)`) within the `f32` bound.
///
/// PF1830: the tessellation lays a chord facet flat along each bore's wall where its chords
/// fall symmetric about the wall's extreme (`y = 14.0098`, `z = 16.0098`, `0.0098` inside the
/// circle). Shoulder parts used to cut there and its union filled the circle's segment under
/// each chord: `0.385` too much volume, within the fit of the mesh, which holds it too. Such a
/// cut is now a wall facet ([`scx_mesh::NotParts::WallFacet`]), not a shoulder; the pin's own
/// mesh has no such facet and takes the crossed route. The form asserted was `Parts` before
/// PF1830 and is `Crossed` on purpose.
#[test]
fn apart_bores_keep_their_volume_through_f32() {
    let truth = 60.0 * 40.0 * 30.0 - PI * R * R * (60.0 + 40.0);
    let [frame, _] = frames();
    let (form, v, bound) = through_f32(&frame, 8.0, 'y', 22.0, truth);
    assert!(matches!(form, Form::Crossed { axes: 3, .. }), "{form:?}");
    assert!(
        (v - truth).abs() <= bound,
        "volume {v}, truth {truth}, bound {bound}"
    );
}

/// PF1830 unrounded: the apart bores' mesh straight from the tessellation, no `f32`. Shoulder
/// parts declines it (its only flats are the bores' chord facets, wall facets, not shoulders)
/// and the crossed form's volume is the closed form's to a millionth, as the pin asserts
/// (`a_block_bored_on_two_axes_gets_exact_cylinders_and_planes`, `crossing = false`).
#[test]
fn apart_bores_are_not_cut_at_their_wall_facets() {
    let truth = 60.0 * 40.0 * 30.0 - PI * R * R * (60.0 + 40.0);
    let [frame, _] = frames();
    let made = bored_at(&frame, 8.0, 'y', 22.0);
    let mesh = tessellated(&made);
    let why = cx_run(|cx| scx_mesh::parts(&mesh, Fit { deviation: mm(FIT) }, cx).unwrap());
    assert!(
        matches!(why, Recognised::NotRecognised { .. }),
        "parts found"
    );
    let r = run(&mesh);
    assert!(
        matches!(r.form, Form::Crossed { axes: 3, .. }),
        "{:?}",
        r.form
    );
    let v = volume_of(&r.body);
    assert!(
        (v - truth).abs() <= 1e-6 * truth,
        "volume {v}, truth {truth}"
    );
}

fn solid_block(frame: &Frame, at: (f64, f64, f64), size: [f64; 3]) -> Brep {
    block(
        &along(frame, at, 'z'),
        size.map(mm),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// Why the standalone recogniser declines `body`'s mesh.
fn declined(body: &Brep) -> NotCrossed {
    let mesh = tessellated(body);
    match cx_run(|cx| crossed(&mesh, Fit { deviation: mm(FIT) }, cx).unwrap()) {
        Recognised::NotRecognised { why } => why,
        Recognised::Found(c) => panic!("found on {} axes", c.axes),
    }
}

/// `body` drilled from the frame's point `at` along its `axis`, `r` in radius and `depth` deep.
fn drilled(
    body: &Brep,
    frame: &Frame,
    at: (f64, f64, f64),
    axis: char,
    r: f64,
    depth: f64,
) -> Brep {
    let tool = cylinder(
        &along(frame, at, axis),
        mm(r),
        mm(depth),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    minus(body, &tool)
}

/// The proof holds for a convex first section in one piece and round holes only: a square hole through a
/// round bore, a channel whose largest section is a U, and two blocks apart in one mesh are declined for
/// their sections.
#[test]
fn a_square_hole_a_channel_or_two_blocks_are_declined_for_their_sections() {
    for frame in frames() {
        let square = solid_block(&frame, (-5.0, 15.0, 10.0), [70.0, 10.0, 10.0]);
        let body = minus(&bored(&frame, false, true), &square);
        assert_eq!(declined(&body), NotCrossed::Sections);
        let groove = solid_block(&frame, (20.0, 25.0, -5.0), [20.0, 20.0, 40.0]);
        let body = minus(&bored(&frame, false, false), &groove);
        assert_eq!(declined(&body), NotCrossed::Sections);
        let apart = [0.0, 45.0].map(|x| solid_block(&frame, (x, 0.0, 0.0), [40.0, 40.0, 30.0]));
        let body = cx_run(|cx| {
            boolean(&apart[0], &apart[1], BooleanOp::Union, cx)
                .unwrap()
                .body
        });
        assert_eq!(declined(&body), NotCrossed::Sections);
    }
}

/// A boss on the top: the block's sections along X and Y still match end to end, and the boss stands out
/// of them.
#[test]
fn a_boss_beyond_the_sections_is_declined_as_outside() {
    for frame in frames() {
        let boss = solid_block(&frame, (20.0, 10.0, 20.0), [20.0, 20.0, 15.0]);
        let body = cx_run(|cx| {
            boolean(&bored(&frame, false, false), &boss, BooleanOp::Union, cx)
                .unwrap()
                .body
        });
        let mesh = tessellated(&body);
        let NotCrossed::Outside { vertex } = declined(&body) else {
            panic!("{:?}", declined(&body));
        };
        let p = mesh.positions()[vertex as usize];
        let height = (p - frame.origin()).dot(frame.z().as_vec());
        assert!((height - 35.0).abs() < 1e-9, "{height}");
    }
}

/// Bored through along X, and along Y from both sides but not through: the ends along Y show a hole, and
/// the wall of the bore along X runs across it with no vertex in it. A triangle of that wall is named,
/// before the floors of the bores along Y are looked at.
#[test]
fn a_wall_across_a_hole_that_is_not_through_is_declined() {
    for frame in frames() {
        let mut body = bored(&frame, true, false);
        for from in [-5.0, 35.0] {
            body = drilled(&body, &frame, (30.0, from, 15.0), 'y', R, 10.0);
        }
        let why = declined(&body);
        assert!(matches!(why, NotCrossed::InHole { .. }), "{why:?}");
    }
}
