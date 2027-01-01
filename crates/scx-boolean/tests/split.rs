// Written for solidcorex. Apache-2.0.
//! [`split`] (BO15) judged against closed forms: each side's volume, the two sides adding
//! to the body, every vertex of a side on its side of the plane (the half-space oracle),
//! a sheet's sides named from either of its faces, and the typed refusals. No answer is
//! read from the pin; its `body_by_a_plane`, `body_missed_by_the_tool`,
//! `a_sheet_is_not_split_into_two_bodies`, `body_by_a_tool_ending_inside_is_refused`,
//! `the_body_stays_as_it_was`, `body_by_an_l_sheet` and `by_a_sheet_refuses` are ported,
//! and corpus 4654's body split by its own face extended. Quadric tools (the pin's
//! `by_closed_tool`, #14214): its `a_sheet_is_not_split_by_a_whole_sphere` and the kernel's
//! `a_cylinder_through_a_sphere_splits_by_its_face_into_core_and_ends` (on the axis and across
//! it) are ported, each side against its closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::collections::BTreeMap;

use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, Sides, SplitRefusal, Tool, boolean, section, split,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};
use scx_testkit::bodies::made::{block, cylinder, sphere, torus};

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(x[0], x[1], x[2]);
    let x = x - z * (x.dot(z) / z.dot(z));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn plane(o: [f64; 3], n: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, n)))
}

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame(lo, [0.0, 0.0, 1.0]), size, &doc).unwrap().body
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn cut(body: &Brep, tool: &Tool<'_>) -> Result<Sides, BooleanError> {
    run(|cx| split(body, tool, cx))
}

fn by_plane(body: &Brep, o: [f64; 3], n: [f64; 3]) -> Sides {
    let s = plane(o, n);
    cut(body, &Tool::Surface(&s)).unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A region's volume: the midpoints of its shells' enclosures, each at most `1e-4` wide.
fn region_volume(b: &Brep, r: RegionId) -> f64 {
    let region = b.region(r).unwrap();
    let mut v = 0.0;
    for s in region.shells() {
        let e = scx_mass::enclose_shell(b, s.id(), 1e-4, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        v += 0.5 * (e.lo + e.hi);
    }
    v
}

fn side_volume(b: &Brep, regions: &[RegionId]) -> f64 {
    regions.iter().map(|&r| region_volume(b, r)).sum()
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-6 * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

/// Every vertex of the regions' faces at signed distance `>= -tol` along `n` from `o`
/// (`sign` +1), or `<= tol` (`sign` -1).
fn on_side(b: &Brep, regions: &[RegionId], o: [f64; 3], n: [f64; 3], sign: f64) {
    let o = Point3::new(o[0], o[1], o[2]);
    let n = Vec3::new(n[0], n[1], n[2]);
    let n = n * (1.0 / n.dot(n).sqrt());
    for &r in regions {
        for s in b.region(r).unwrap().shells() {
            for (f, _) in s.faces() {
                for l in f.loops() {
                    for u in l.uses() {
                        let d = (u.start().point() - o).dot(n) * sign;
                        assert!(
                            d >= -1e-9,
                            "a vertex of region {r:?} is {d} on the wrong side"
                        );
                    }
                }
            }
        }
    }
}

/// The checks every split answers: front, back and clear disjoint and covering the solid
/// regions, the three adding to the body's volume.
fn sound(body: &Brep, s: &Sides) {
    let b = &s.done.body;
    let solid: Vec<RegionId> = b
        .regions()
        .filter(|r| r.is_solid())
        .map(scx_brep::Region::id)
        .collect();
    let mut all: Vec<RegionId> = [&s.front, &s.back, &s.clear]
        .into_iter()
        .flatten()
        .copied()
        .collect();
    all.sort_unstable();
    assert_eq!(all, solid, "the lists are the solid regions, each once");
    close(
        side_volume(b, &s.front) + side_volume(b, &s.back) + side_volume(b, &s.clear),
        volume(body),
    );
    close(volume(b), volume(body));
}

/// Each side, taken out as its own body, is a closed solid that checks clean: the pin's
/// #20838 failure was a sheet edge in a body face leaving neither part closed.
fn closed_parts(s: &Sides) {
    let doc = Document::default();
    for &r in [&s.front, &s.back, &s.clear].into_iter().flatten() {
        let (part, _) = s.done.body.part(&[r], &doc).unwrap();
        let found = run(|cx| scx_check::check(&part, cx, scx_check::Scope::Import)).unwrap();
        assert!(found.is_clean(), "region {r:?}: {:?}", found.list);
        assert_eq!(found.class, scx_check::Class::Solid, "region {r:?}");
    }
}

#[test]
fn a_box_by_a_plane() {
    // The pin's `body_by_a_plane`: a 10 mm cube cut at x = 3.
    let body = cuboid([0.0; 3], [10.0; 3], Document::default());
    let s = by_plane(&body, [3.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    sound(&body, &s);
    assert_eq!((s.front.len(), s.back.len()), (1, 1));
    close(side_volume(&s.done.body, &s.back), 300.0);
    close(side_volume(&s.done.body, &s.front), 700.0);
    on_side(
        &s.done.body,
        &s.front,
        [3.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        1.0,
    );
    on_side(
        &s.done.body,
        &s.back,
        [3.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        -1.0,
    );
    let b = &s.done.body;
    assert_eq!(b.faces().len(), 11, "six faces a side, the wall shared");
    for &r in s.front.iter().chain(&s.back) {
        let faces: usize = b
            .region(r)
            .unwrap()
            .shells()
            .map(|sh| sh.faces().count())
            .sum();
        assert_eq!(faces, 6);
    }
    let walls = b
        .faces()
        .filter(|f| {
            f.shell(scx_brep::FaceSide::Front).region().is_solid()
                && f.shell(scx_brep::FaceSide::Back).region().is_solid()
        })
        .count();
    assert_eq!(walls, 1);
}

#[test]
fn a_box_by_tilted_planes() {
    let body = cuboid([0.0; 3], [10.0; 3], Document::default());
    let n = [1.0, 1.0, 1.0];
    let s = by_plane(&body, [5.0; 3], n);
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.front), 500.0);
    on_side(&s.done.body, &s.front, [5.0; 3], n, 1.0);
    on_side(&s.done.body, &s.back, [5.0; 3], n, -1.0);
    // The corner x + y + z < 3: a tetrahedron of legs 3.
    let s = by_plane(&body, [1.0; 3], n);
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.back), 4.5);
    on_side(&s.done.body, &s.back, [1.0; 3], n, -1.0);
    let n = [0.3, -0.5, 0.8];
    let s = by_plane(&body, [4.0, 6.0, 5.0], n);
    sound(&body, &s);
    on_side(&s.done.body, &s.front, [4.0, 6.0, 5.0], n, 1.0);
    on_side(&s.done.body, &s.back, [4.0, 6.0, 5.0], n, -1.0);
}

#[test]
fn curved_bodies_by_planes() {
    let doc = Document::default();
    let cyl = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &doc,
    )
    .unwrap()
    .body;
    let s = by_plane(&cyl, [0.0, 0.0, 4.0], [0.0, 0.0, 1.0]);
    sound(&cyl, &s);
    close(side_volume(&s.done.body, &s.back), 25.0 * PI * 4.0);
    // Along the axis: two halves.
    let s = by_plane(&cyl, [0.0; 3], [1.0, 0.0, 0.0]);
    sound(&cyl, &s);
    close(side_volume(&s.done.body, &s.front), 125.0 * PI);
    on_side(&s.done.body, &s.front, [0.0; 3], [1.0, 0.0, 0.0], 1.0);
    let ball = sphere(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(5.0),
        &doc,
    )
    .unwrap()
    .body;
    // A cap of height h = 3 above z = 2: pi h^2 (3r - h) / 3.
    let s = by_plane(&ball, [0.0, 0.0, 2.0], [0.0, 0.0, 1.0]);
    sound(&ball, &s);
    close(side_volume(&s.done.body, &s.front), PI * 9.0 * 12.0 / 3.0);
}

#[test]
fn bodies_bounded_only_by_curved_faces() {
    // The outside's shell of these splits has no planar face: its sign is read off the
    // others of its connected set of faces, not measured.
    let doc = Document::default();
    let ring = torus(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(6.0),
        Length::from_mm(2.0),
        &doc,
    )
    .unwrap()
    .body;
    let s = by_plane(&ring, [0.0; 3], [0.0, 0.0, 1.0]);
    sound(&ring, &s);
    close(side_volume(&s.done.body, &s.front), PI * PI * 6.0 * 4.0);
    // Across the hole: one C-shaped piece a side.
    let s = by_plane(&ring, [0.0; 3], [1.0, 0.0, 0.0]);
    sound(&ring, &s);
    assert_eq!((s.front.len(), s.back.len()), (1, 1));
    close(side_volume(&s.done.body, &s.front), PI * PI * 6.0 * 4.0);
    // A hollow ball, radii 5 and 3: each half holds half the shell.
    let outer = sphere(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(5.0),
        &doc,
    )
    .unwrap()
    .body;
    let inner = sphere(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(3.0),
        &doc,
    )
    .unwrap()
    .body;
    let hollow = run(|cx| boolean(&outer, &inner, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let s = by_plane(&hollow, [0.0, 0.0, 1.0], [0.0, 0.0, 1.0]);
    sound(&hollow, &s);
    // Above z = 1: the outer cap (h = 4) less the inner cap (h = 2).
    let cap = |r: f64, h: f64| PI * h * h * (3.0 * r - h) / 3.0;
    close(
        side_volume(&s.done.body, &s.front),
        cap(5.0, 4.0) - cap(3.0, 2.0),
    );
    // A plane missing the cavity: the cavity stays a void inside the back.
    let s = by_plane(&hollow, [0.0, 0.0, 4.0], [0.0, 0.0, 1.0]);
    sound(&hollow, &s);
    close(side_volume(&s.done.body, &s.front), cap(5.0, 1.0));
}

#[test]
fn a_side_of_two_regions() {
    // A slab with a slot across its top: the plane through the slot leaves two prongs in
    // front, one base behind.
    let doc = Document::default();
    let slab = cuboid([0.0; 3], [30.0, 10.0, 10.0], doc);
    let slot = cuboid([10.0, -1.0, 5.0], [20.0, 11.0, 11.0], doc);
    let body = run(|cx| boolean(&slab, &slot, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    close(volume(&body), 2500.0);
    let s = by_plane(&body, [0.0, 0.0, 7.0], [0.0, 0.0, 1.0]);
    sound(&body, &s);
    assert_eq!((s.front.len(), s.back.len()), (2, 1));
    for &r in &s.front {
        close(region_volume(&s.done.body, r), 300.0);
    }
    close(side_volume(&s.done.body, &s.back), 1900.0);
}

#[test]
fn an_l_body_by_its_own_face_extended() {
    // Corpus 4654's shape: an L whose inner face's plane cuts it into 9000 and 5000.
    let doc = Document::default();
    let leg = cuboid([0.0; 3], [30.0, 30.0, 10.0], doc);
    let foot = cuboid([0.0; 3], [10.0, 30.0, 25.0], doc);
    let body = run(|cx| boolean(&leg, &foot, BooleanOp::Union, cx))
        .unwrap()
        .body;
    close(volume(&body), 9000.0 + 4500.0);
    let s = by_plane(&body, [0.0, 0.0, 10.0], [0.0, 0.0, 1.0]);
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.back), 9000.0);
    close(side_volume(&s.done.body, &s.front), 4500.0);
}

#[test]
fn a_plane_that_misses_leaves_the_body_whole_on_one_side() {
    // The pin's `body_missed_by_the_tool`.
    let body = cuboid([0.0; 3], [10.0; 3], Document::default());
    let s = by_plane(&body, [20.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    assert_eq!((s.front.len(), s.back.len()), (0, 1));
    sound(&body, &s);
    let s = by_plane(&body, [20.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
    assert_eq!((s.front.len(), s.back.len()), (1, 0));
    // A plane on a face: the body lies wholly on one side.
    let s = by_plane(&body, [10.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    sound(&body, &s);
    assert_eq!(s.front.len(), 0);
}

#[test]
fn the_body_stays_as_it_was() {
    let body = cuboid([0.0; 3], [10.0; 3], Document::default());
    let before = (body.faces().len(), body.edges().len(), volume(&body));
    let _ = by_plane(&body, [3.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    assert_eq!(
        (body.faces().len(), body.edges().len(), volume(&body)),
        before
    );
}

#[test]
fn refusals() {
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    // A sheet is not split (the pin's `a_sheet_is_not_split_into_two_bodies`).
    let s = plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]);
    let sheet = run(|cx| section(&body, &s, cx)).unwrap().body;
    let x = plane([3.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    assert_eq!(
        cut(&sheet, &Tool::Surface(&x)).unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::NotSolid))
    );
    // A solid is no sheet; a face the sheet lacks.
    let other = cuboid([20.0; 3], [30.0; 3], doc);
    let f = other.faces().next().unwrap().id();
    assert_eq!(
        cut(
            &body,
            &Tool::Sheet {
                sheet: &other,
                facing: f
            }
        )
        .unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::NotSheet))
    );
    let missing = FaceId::from_raw(999);
    assert_eq!(
        cut(
            &body,
            &Tool::Sheet {
                sheet: &sheet,
                facing: missing
            }
        )
        .unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::NoFace(missing)))
    );
}

// ---------------------------------------------------------------------------------------
// Sheets.

/// A sheet of planar polygons, each listed anticlockwise about its normal; corners at the
/// same point are one vertex and sides between the same corners one edge.
fn sheet(polys: &[(&[[f64; 3]], [f64; 3])], doc: Document) -> (Brep, Vec<FaceId>) {
    let mut draft = Draft::new();
    let mut vertices: BTreeMap<[u64; 3], VertexId> = BTreeMap::new();
    let mut edges: BTreeMap<([u64; 3], [u64; 3]), EdgeId> = BTreeMap::new();
    let key = |p: [f64; 3]| p.map(f64::to_bits);
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let mut faces = Vec::new();
    for &(corners, n) in polys {
        let mut uses = Vec::new();
        for i in 0..corners.len() {
            let (p, q) = (corners[i], corners[(i + 1) % corners.len()]);
            for c in [p, q] {
                if let std::collections::btree_map::Entry::Vacant(slot) = vertices.entry(key(c)) {
                    let v = draft
                        .add_vertex(VertexRecord::new(Point3::new(c[0], c[1], c[2])))
                        .unwrap();
                    slot.insert(v);
                }
            }
            if let Some(&e) = edges.get(&(key(q), key(p))) {
                uses.push((e, Sense::Reversed));
                continue;
            }
            if let Some(&e) = edges.get(&(key(p), key(q))) {
                uses.push((e, Sense::Forward));
                continue;
            }
            let (a, b) = (Point3::new(p[0], p[1], p[2]), Point3::new(q[0], q[1], q[2]));
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(a, b - a).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let e = draft
                .add_edge(EdgeGeom::new(shape, [vertices[&key(p)], vertices[&key(q)]]))
                .unwrap();
            edges.insert((key(p), key(q)), e);
            uses.push((e, Sense::Forward));
        }
        let surface = plane(corners[0], n);
        let loops = draft.exact_loops(&surface, &[uses], &doc).unwrap();
        let f = draft
            .add_face(FaceRecord::new(surface, [outside, outside], loops))
            .unwrap();
        faces.push(f);
    }
    let (body, _) = draft.finish(&doc).unwrap();
    (body, faces)
}

const TOP: [[f64; 3]; 4] = [
    [-20.0, -20.0, 5.0],
    [5.0, -20.0, 5.0],
    [5.0, 20.0, 5.0],
    [-20.0, 20.0, 5.0],
];
const SIDE: [[f64; 3]; 4] = [
    [5.0, -20.0, -20.0],
    [5.0, 20.0, -20.0],
    [5.0, 20.0, 5.0],
    [5.0, -20.0, 5.0],
];

#[test]
fn a_box_by_an_l_sheet_read_from_either_face() {
    // The pin's `body_by_an_l_sheet`: the top and the +x side of the slab
    // [-20, 5] x [-20, 20] x [-20, 5] cut the corner x < 5, z < 5 from the cube 0..10.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let (l, faces) = sheet(&[(&TOP, [0.0, 0.0, 1.0]), (&SIDE, [1.0, 0.0, 0.0])], doc);
    for &facing in &faces {
        let s = cut(&body, &Tool::Sheet { sheet: &l, facing }).unwrap();
        sound(&body, &s);
        close(side_volume(&s.done.body, &s.back), 250.0);
        close(side_volume(&s.done.body, &s.front), 750.0);
    }
    // The side face turned: read from it, the sides swap; from the top, they do not.
    let mut side = SIDE;
    side.reverse();
    let (l, faces) = sheet(&[(&TOP, [0.0, 0.0, 1.0]), (&side, [-1.0, 0.0, 0.0])], doc);
    let s = cut(
        &body,
        &Tool::Sheet {
            sheet: &l,
            facing: faces[0],
        },
    )
    .unwrap();
    close(side_volume(&s.done.body, &s.front), 750.0);
    let s = cut(
        &body,
        &Tool::Sheet {
            sheet: &l,
            facing: faces[1],
        },
    )
    .unwrap();
    close(side_volume(&s.done.body, &s.front), 250.0);
}

#[test]
fn a_sheet_that_ends_inside_or_misses_does_not_divide() {
    // The pin's `body_by_a_tool_ending_inside_is_refused` and `by_a_sheet_refuses`.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let nick: [[f64; 3]; 4] = [
        [-5.0, -5.0, 5.0],
        [5.0, -5.0, 5.0],
        [5.0, 15.0, 5.0],
        [-5.0, 15.0, 5.0],
    ];
    let (s, faces) = sheet(&[(&nick, [0.0, 0.0, 1.0])], doc);
    let got = cut(
        &body,
        &Tool::Sheet {
            sheet: &s,
            facing: faces[0],
        },
    );
    assert_eq!(
        got.unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::DoesNotDivide))
    );
    let away: [[f64; 3]; 4] = [
        [20.0, 0.0, 5.0],
        [30.0, 0.0, 5.0],
        [30.0, 10.0, 5.0],
        [20.0, 10.0, 5.0],
    ];
    let (s, faces) = sheet(&[(&away, [0.0, 0.0, 1.0])], doc);
    let got = cut(
        &body,
        &Tool::Sheet {
            sheet: &s,
            facing: faces[0],
        },
    );
    assert_eq!(
        got.unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::DoesNotDivide))
    );
    // A sheet across the whole body divides it.
    let across: [[f64; 3]; 4] = [
        [-5.0, -5.0, 4.0],
        [15.0, -5.0, 4.0],
        [15.0, 15.0, 4.0],
        [-5.0, 15.0, 4.0],
    ];
    let (s, faces) = sheet(&[(&across, [0.0, 0.0, 1.0])], doc);
    let s = cut(
        &body,
        &Tool::Sheet {
            sheet: &s,
            facing: faces[0],
        },
    )
    .unwrap();
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.back), 400.0);
    on_side(
        &s.done.body,
        &s.front,
        [0.0, 0.0, 4.0],
        [0.0, 0.0, 1.0],
        1.0,
    );
}

/// `parts` in one body.
fn joined(parts: &[Brep]) -> Brep {
    let (first, rest) = parts.split_first().unwrap();
    rest.iter().fold(first.clone(), |all, part| {
        run(|cx| boolean(&all, part, BooleanOp::Union, cx))
            .unwrap()
            .body
    })
}

#[test]
fn the_parts_a_sheet_does_not_reach_are_given_apart() {
    // Issue 3140: a box of 10 at the origin and more of them along x, cut by the plane x = 5 as a
    // sheet round the first alone.
    let doc = Document::default();
    let at = |x: f64| cuboid([x, 0.0, 0.0], [x + 10.0, 10.0, 10.0], doc);
    let across = rectangle(
        [5.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [-5.0, 15.0],
        [-5.0, 15.0],
        doc,
    );
    for far in [vec![30.0], vec![30.0, 60.0]] {
        let parts: Vec<Brep> = [0.0].iter().chain(&far).map(|&x| at(x)).collect();
        let body = joined(&parts);
        let s = by_rectangle(&body, &across).unwrap();
        sound(&body, &s);
        closed_parts(&s);
        assert_eq!(
            [s.front.len(), s.back.len(), s.clear.len()],
            [1, 1, far.len()]
        );
        close(side_volume(&s.done.body, &s.front), 500.0);
        close(side_volume(&s.done.body, &s.back), 500.0);
        for &part in &s.clear {
            close(region_volume(&s.done.body, part), 1000.0);
        }
        assert_eq!(
            s.all_on_a_side().unwrap_err(),
            BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::DoesNotDivide))
        );
    }
    // The first box alone has nothing apart, and a plane has every part on a side.
    let alone = by_rectangle(&at(0.0), &across).unwrap();
    assert!(alone.clear.is_empty() && alone.all_on_a_side().is_ok());
    let both = by_plane(
        &joined(&[at(0.0), at(30.0)]),
        [5.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
    );
    assert_eq!(
        [both.front.len(), both.back.len(), both.clear.len()],
        [2, 1, 0]
    );
    close(side_volume(&both.done.body, &both.front), 1500.0);
}

#[test]
fn a_line_and_a_ring_leave_the_other_box_whole() {
    // Issue 3140, SolidCraft's rows: a 20 x 10 x 10 box and one of 5 x 10 x 10 apart from it. The
    // sheet is the line x = 12, or the circle of radius 2 about (13, 5), swept along z. A ball of
    // radius 2 is cut out of either box as well: a hollow part comes whole too.
    let doc = Document::default();
    let body = joined(&[
        cuboid([0.0; 3], [20.0, 10.0, 10.0], doc),
        cuboid([0.0, 30.0, 0.0], [5.0, 40.0, 10.0], doc),
    ]);
    let line = rectangle(
        [12.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [-5.0, 15.0],
        [-5.0, 15.0],
        doc,
    );
    let round = cylinder_along([13.0, 5.0, 0.0], [0.0, 0.0, 1.0], 2.0, Sense::Forward);
    let Surface::Cylinder(c) = &round else {
        unreachable!()
    };
    let over = scx_num::extent2d::Extent2d::from_bounds(0.0, -5.0, 4.0 * PI, 15.0).unwrap();
    let net = c.to_nurbs(&over).unwrap();
    let ring = Surface::Nurbs(std::sync::Arc::new(net));
    let core = 40.0 * PI;
    let ball = 32.0 * PI / 3.0;
    let hollow = |at: [f64; 3]| {
        let tool = sphere(&frame(at, [0.0, 0.0, 1.0]), Length::from_mm(2.0), &doc)
            .unwrap()
            .body;
        run(|cx| boolean(&body, &tool, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    for (body, near, far) in [
        (body.clone(), 0.0, 0.0),
        (hollow([5.0, 5.0, 5.0]), ball, 0.0),
        (hollow([2.5, 35.0, 5.0]), 0.0, ball),
    ] {
        // The line's normal points to +x, the ring's out of it.
        for (s, front, back) in [
            (by_rectangle(&body, &line).unwrap(), 800.0, 1200.0 - near),
            (
                cut(&body, &Tool::Surface(&ring)).unwrap(),
                2000.0 - core - near,
                core,
            ),
        ] {
            sound(&body, &s);
            closed_parts(&s);
            assert_eq!([s.front.len(), s.back.len(), s.clear.len()], [1, 1, 1]);
            close(side_volume(&s.done.body, &s.front), front);
            close(side_volume(&s.done.body, &s.back), back);
            close(side_volume(&s.done.body, &s.clear), 500.0 - far);
        }
    }
}

#[test]
fn a_sheet_that_reaches_no_part_or_ends_in_one_is_still_refused() {
    // Two boxes of 10, 20 apart along x, and the plane y = 5 between `us` along x.
    let doc = Document::default();
    let body = joined(&[
        cuboid([0.0; 3], [10.0; 3], doc),
        cuboid([30.0, 0.0, 0.0], [40.0, 10.0, 10.0], doc),
    ]);
    let along = |us: [f64; 2]| {
        let tool = rectangle(
            [0.0, 5.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            us,
            [-5.0, 15.0],
            doc,
        );
        by_rectangle(&body, &tool)
    };
    let refused = BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::DoesNotDivide));
    // Between the boxes; touching both from outside; ending inside one; through one and ending
    // inside the other.
    for us in [[15.0, 25.0], [10.0, 30.0], [-5.0, 5.0], [-5.0, 35.0]] {
        assert_eq!(along(us).unwrap_err(), refused, "{us:?}");
    }
    // Through one, and up to the other's face or short of it: that one is whole.
    for us in [[-5.0, 30.0], [-5.0, 29.0]] {
        let s = along(us).unwrap();
        sound(&body, &s);
        closed_parts(&s);
        assert_eq!(
            [s.front.len(), s.back.len(), s.clear.len()],
            [1, 1, 1],
            "{us:?}"
        );
        close(side_volume(&s.done.body, &s.clear), 1000.0);
    }
    // Through both, no part is apart.
    let s = along([-5.0, 45.0]).unwrap();
    sound(&body, &s);
    assert_eq!([s.front.len(), s.back.len(), s.clear.len()], [2, 2, 0]);
}

#[test]
fn a_loose_block_in_a_hollow_one_is_clear_where_the_sheet_passes_it() {
    // A box of 30 with a void of 20 in it, and a box of 10 loose in the void, cut by x = const.
    // The void belongs to the outer part, and the loose box is a part of its own.
    let doc = Document::default();
    let less = |a: &Brep, b: &Brep| {
        run(|cx| boolean(a, b, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let shell = less(
        &cuboid([0.0; 3], [30.0; 3], doc),
        &cuboid([5.0; 3], [25.0; 3], doc),
    );
    let loose = cuboid([10.0; 3], [20.0; 3], doc);
    let hollow = less(&loose, &cuboid([13.0; 3], [17.0; 3], doc));
    // Through the wall alone, through the void beside the loose box, and through both parts:
    // the shell's volume behind x is 900 x, less 400 a millimetre of void past x = 5.
    for (x, behind, cuts_loose) in [
        (2.0, 1800.0, false),
        (7.0, 5500.0, false),
        (15.0, 9500.0, true),
    ] {
        let across = rectangle(
            [x, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [-5.0, 35.0],
            [-5.0, 35.0],
            doc,
        );
        for (part, size) in [(&loose, 1000.0), (&hollow, 936.0)] {
            for body in [
                joined(&[shell.clone(), part.clone()]),
                joined(&[part.clone(), shell.clone()]),
            ] {
                let s = by_rectangle(&body, &across).unwrap();
                sound(&body, &s);
                closed_parts(&s);
                let half = if cuts_loose { size / 2.0 } else { 0.0 };
                close(side_volume(&s.done.body, &s.back), behind + half);
                close(side_volume(&s.done.body, &s.front), 19000.0 - behind + half);
                close(side_volume(&s.done.body, &s.clear), size - 2.0 * half);
                assert_eq!(s.clear.is_empty(), cuts_loose, "x = {x}");
            }
        }
    }
}

#[test]
fn a_part_the_sheet_touches_or_nearly_touches_is_clear() {
    // The plane y = 5 through a box of 10 at the origin and on past x = 30, where the second part
    // starts at y = 5 + gap: apart, touching and into it by less than the resolution it is clear;
    // 2e-5 into it, the sheet cuts a slab of that thickness off it.
    let doc = Document::default();
    let near = cuboid([0.0; 3], [10.0; 3], doc);
    let along = rectangle(
        [0.0, 5.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [-5.0, 60.0],
        [-5.0, 15.0],
        doc,
    );
    let split_with = |far: &Brep, swap: bool| {
        let parts = if swap {
            [far.clone(), near.clone()]
        } else {
            [near.clone(), far.clone()]
        };
        let body = joined(&parts);
        let s = by_rectangle(&body, &along).unwrap();
        sound(&body, &s);
        closed_parts(&s);
        [s.front.len(), s.back.len(), s.clear.len()]
    };
    for swap in [false, true] {
        for gap in [2e-5, 5e-6, 0.0, -5e-6] {
            let far = cuboid([30.0, 5.0 + gap, 0.0], [40.0, 15.0, 10.0], doc);
            assert_eq!(split_with(&far, swap), [1, 1, 1], "{gap:e}");
        }
        let far = cuboid([30.0, 5.0 - 2e-5, 0.0], [40.0, 15.0, 10.0], doc);
        assert_eq!(split_with(&far, swap), [2, 2, 0]);
        // Touched along one edge: a box turned by 45 degrees that stands on the sheet.
        let r = 0.5_f64.sqrt();
        let turned =
            Frame::new(Point3::new(35.0, 5.0, 0.0), Vec3::Z, Vec3::new(r, r, 0.0)).unwrap();
        let far = block(&turned, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        assert_eq!(split_with(&far, swap), [1, 1, 1]);
    }
}

#[test]
fn a_split_with_a_clear_part_needs_its_exact_work_and_sees_the_stop() {
    let doc = Document::default();
    let body = joined(&[
        cuboid([0.0; 3], [10.0; 3], doc),
        cuboid([30.0, 0.0, 0.0], [40.0, 10.0, 10.0], doc),
    ]);
    let (sheet, facing) = rectangle(
        [5.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [-5.0, 15.0],
        [-5.0, 15.0],
        doc,
    );
    let tool = Tool::Sheet {
        sheet: &sheet,
        facing,
    };
    let on = |limit: u64, stop: &Stop| {
        let (settings, mut scratch) = (Settings::new().with_budget(limit), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        split(&body, &tool, &mut cx).map(|s| (s.clear.len(), s.done.report.work))
    };
    let (clear, work) = on(u64::MAX, &Stop::new()).unwrap();
    assert_eq!(clear, 1);
    assert_eq!(on(work, &Stop::new()), Ok((1, work)));
    assert_eq!(
        on(work - 1, &Stop::new()),
        Err(BooleanError::Exhausted { limit: work - 1 })
    );
    let stop = Stop::new();
    stop.set();
    assert_eq!(on(u64::MAX, &stop), Err(BooleanError::Cancelled));
}

// ---------------------------------------------------------------------------------------
// Quadric tools: the solid the surface bounds, its cells behind or in front.

fn sphere_at(o: [f64; 3], r: f64, sense: Sense) -> Surface {
    Surface::Sphere(Sphere::new(frame(o, [0.0, 0.0, 1.0]), Length::from_mm(r), sense).unwrap())
}

fn cylinder_along(o: [f64; 3], z: [f64; 3], r: f64, sense: Sense) -> Surface {
    Surface::Cylinder(Cylinder::new(frame(o, z), Length::from_mm(r), sense).unwrap())
}

/// The part of a rod of radius `r` inside a ball of radius `big` on its axis:
/// `4 pi / 3 (big^3 - (big^2 - r^2)^(3/2))`.
fn core_in_ball(r: f64, big: f64) -> f64 {
    let rest = big * big - r * r;
    4.0 * PI / 3.0 * (big * big * big - rest * rest.sqrt())
}

#[test]
fn a_rod_through_a_sphere_splits_into_core_and_ends() {
    // The kernel's `a_cylinder_through_a_sphere_splits_by_its_face_into_core_and_ends`
    // (#14214): a rod r 5 along z, z in [-30, 30], through a ball r 15 on its axis; and the
    // same rod across the ball's axis, its poles outside the rod.
    let doc = Document::default();
    let core = core_in_ball(5.0, 15.0);
    let rod_volume = PI * 25.0 * 60.0;
    for axis in [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]] {
        let o = [-30.0 * axis[0], -30.0 * axis[1], -30.0 * axis[2]];
        let rod = cylinder(
            &frame(o, axis),
            Length::from_mm(5.0),
            Length::from_mm(60.0),
            &doc,
        )
        .unwrap()
        .body;
        let ball = sphere_at([0.0; 3], 15.0, Sense::Forward);
        let s = cut(&rod, &Tool::Surface(&ball)).unwrap();
        sound(&rod, &s);
        // The normal points out of the ball: the core is behind, the two ends in front.
        assert_eq!((s.back.len(), s.front.len()), (1, 2), "axis {axis:?}");
        close(side_volume(&s.done.body, &s.back), core);
        close(side_volume(&s.done.body, &s.front), rod_volume - core);
        // The sphere turned inside out: the sides swap.
        let inward = sphere_at([0.0; 3], 15.0, Sense::Reversed);
        let t = cut(&rod, &Tool::Surface(&inward)).unwrap();
        sound(&rod, &t);
        close(side_volume(&t.done.body, &t.front), core);
    }
}

#[test]
fn a_sheet_is_not_split_by_a_whole_sphere() {
    // The pin's test of the same name (#14214): the body is checked first.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let s = plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]);
    let sheet = run(|cx| section(&body, &s, cx)).unwrap().body;
    let ball = sphere_at([5.0, 5.0, 5.0], 3.0, Sense::Forward);
    assert_eq!(
        cut(&sheet, &Tool::Surface(&ball)).unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::NotSolid))
    );
}

#[test]
fn a_closed_tool_wholly_inside_or_outside_the_body() {
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    // A ball inside the box: a void of the front, the ball the back.
    let ball = sphere_at([5.0; 3], 3.0, Sense::Forward);
    let s = cut(&body, &Tool::Surface(&ball)).unwrap();
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.back), 36.0 * PI);
    close(side_volume(&s.done.body, &s.front), 1000.0 - 36.0 * PI);
    // A ball holding the box, or clear of it: the body whole on one side.
    let around = sphere_at([5.0; 3], 20.0, Sense::Forward);
    let s = cut(&body, &Tool::Surface(&around)).unwrap();
    sound(&body, &s);
    assert_eq!((s.front.len(), s.back.len()), (0, 1));
    let clear = sphere_at([40.0; 3], 3.0, Sense::Forward);
    let s = cut(&body, &Tool::Surface(&clear)).unwrap();
    sound(&body, &s);
    assert_eq!((s.front.len(), s.back.len()), (1, 0));
}

#[test]
fn a_box_by_a_cylinder_and_a_cone() {
    let doc = Document::default();
    let body = cuboid([0.0, 0.0, -2.0], [10.0, 10.0, 10.0], doc);
    let whole = 1200.0;
    // A cylinder r 3 along z through the box: the core behind, the rest in front.
    let wall = cylinder_along([5.0, 5.0, 0.0], [0.0, 0.0, 1.0], 3.0, Sense::Forward);
    let s = cut(&body, &Tool::Surface(&wall)).unwrap();
    sound(&body, &s);
    assert_eq!((s.back.len(), s.front.len()), (1, 1));
    close(side_volume(&s.done.body, &s.back), 9.0 * PI * 12.0);
    // Its axis reversed and the normal turned in: the core in front.
    let turned = cylinder_along([5.0, 5.0, 0.0], [0.0, 0.0, -1.0], 3.0, Sense::Reversed);
    let s = cut(&body, &Tool::Surface(&turned)).unwrap();
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.front), 9.0 * PI * 12.0);
    // A cone, apex (5, 5, 0) inside the box, opening up at slope 1/4: the nappe out to the top
    // z = 10, radius 2.5, holds pi (1/4)^2 10^3 / 3.
    let cone = Surface::Cone(
        Cone::new(
            frame([5.0, 5.0, 0.0], [0.0, 0.0, 1.0]),
            Length::from_mm(0.0),
            scx_num::fmath::atan(0.25),
            Sense::Forward,
        )
        .unwrap(),
    );
    let s = cut(&body, &Tool::Surface(&cone)).unwrap();
    sound(&body, &s);
    assert_eq!((s.back.len(), s.front.len()), (1, 1));
    close(
        side_volume(&s.done.body, &s.back),
        PI * 0.0625 * 1000.0 / 3.0,
    );
    close(
        side_volume(&s.done.body, &s.front),
        whole - PI * 0.0625 * 1000.0 / 3.0,
    );
}

#[test]
fn a_box_by_a_ring_torus() {
    let doc = Document::default();
    let ring = |o: [f64; 3]| {
        Surface::Torus(
            Torus::new(
                frame(o, [0.0, 0.0, 1.0]),
                Length::from_mm(6.0),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        )
    };
    let full = 2.0 * PI * PI * 6.0 * 4.0;
    // Wholly inside: the ring behind, a void of the front.
    let body = cuboid([-10.0; 3], [10.0; 3], doc);
    let s = cut(&body, &Tool::Surface(&ring([0.0; 3]))).unwrap();
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.back), full);
    // Cut at its equator by the box's top: half the ring behind.
    let body = cuboid([-10.0, -10.0, -10.0], [10.0, 10.0, 0.0], doc);
    let s = cut(&body, &Tool::Surface(&ring([0.0; 3]))).unwrap();
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.back), full / 2.0);
}

// ---------------------------------------------------------------------------------------
// NURBS and procedural tools: the sheet of the tool's whole domain, its one face naming the
// sides (the pin's `split_body` on a tool's `sheet_on`, `O/split.rs:423`).

/// The flat degree-1 NURBS patch at height `z` over `x0..x1` by `-5..15` in y, its normal
/// `+z` (`S_u` along x, `S_v` along y).
fn flat_patch(z: f64, x0: f64, x1: f64) -> Surface {
    let k = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = scx_nurbs_surface::Net::new(
        2,
        2,
        vec![[x0, -5.0, z], [x0, 15.0, z], [x1, -5.0, z], [x1, 15.0, z]],
    )
    .unwrap();
    Surface::Nurbs(std::sync::Arc::new(
        scx_nurbs_surface::NurbsSurface::new(k.clone(), k, net, None).unwrap(),
    ))
}

/// The cylinder of radius 3 about the vertical through (5, 5) as its exact NURBS image over
/// a whole turn and z in `-20..20`: a tube closed in u, so its sheet is seamed.
fn nurbs_tube() -> Surface {
    let Surface::Cylinder(c) =
        cylinder_along([5.0, 5.0, 0.0], [0.0, 0.0, 1.0], 3.0, Sense::Forward)
    else {
        unreachable!()
    };
    let over = scx_num::extent2d::Extent2d::from_bounds(0.0, -20.0, 6.0 * PI, 20.0).unwrap();
    Surface::Nurbs(std::sync::Arc::new(c.to_nurbs(&over).unwrap()))
}

/// The circle of radius 3 about (5, 5) in z = -20, extruded 40 up: a procedural tube.
fn extruded_tube() -> Surface {
    let circle = scx_curve::Circle::new(
        frame([5.0, 5.0, -20.0], [0.0, 0.0, 1.0]),
        Length::from_mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let e = scx_surface::Extrusion::new(
        &Curve::Circle(circle),
        Extent1d::new(0.0, 2.0 * PI).unwrap(),
        Vec3::new(0.0, 0.0, 1.0),
        Extent1d::new(0.0, 40.0).unwrap(),
    )
    .unwrap();
    Surface::Procedural(std::sync::Arc::new(
        scx_surface::Procedural::new(e).unwrap(),
    ))
}

#[test]
fn a_box_by_a_flat_nurbs_patch() {
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let s = cut(&body, &Tool::Surface(&flat_patch(4.0, -5.0, 15.0))).unwrap();
    sound(&body, &s);
    // In front is above, the side of the patch's normal.
    close(side_volume(&s.done.body, &s.front), 600.0);
    close(side_volume(&s.done.body, &s.back), 400.0);
    on_side(
        &s.done.body,
        &s.front,
        [0.0, 0.0, 4.0],
        [0.0, 0.0, 1.0],
        1.0,
    );
    on_side(
        &s.done.body,
        &s.back,
        [0.0, 0.0, 4.0],
        [0.0, 0.0, 1.0],
        -1.0,
    );
}

#[test]
fn a_nurbs_patch_ending_inside_does_not_divide() {
    // The patch covers its own domain only, as the pin's sheet on the tool does: ending at
    // x = 5 inside the box, it divides nothing.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    assert_eq!(
        cut(&body, &Tool::Surface(&flat_patch(4.0, -5.0, 5.0))).unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::DoesNotDivide))
    );
}

/// The line y = 4, z = -20 from x = -5 to 15, extruded 40 up: a procedural wall.
fn extruded_wall() -> Surface {
    let line = Line::new(Point3::new(-5.0, 4.0, -20.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let e = scx_surface::Extrusion::new(
        &Curve::Line(line),
        Extent1d::new(0.0, 20.0).unwrap(),
        Vec3::new(0.0, 0.0, 1.0),
        Extent1d::new(0.0, 40.0).unwrap(),
    )
    .unwrap();
    Surface::Procedural(std::sync::Arc::new(
        scx_surface::Procedural::new(e).unwrap(),
    ))
}

#[test]
fn a_box_by_a_procedural_wall() {
    // The wall's normal is x cross z = -y: the front is y < 4, 400 of the box.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let s = cut(&body, &Tool::Surface(&extruded_wall())).unwrap();
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.front), 400.0);
    close(side_volume(&s.done.body, &s.back), 600.0);
}

/// The edges of `b` whose record owes `owed`.
fn owing(b: &Brep, owed: scx_num::cert::Owed) -> usize {
    b.edges()
        .filter(|e| e.accuracy().and_then(|r| r.basis.owed()) == Some(owed))
        .count()
}

/// The one-face sheet of `on` over its domain's box, written on `net` (its exact NURBS image
/// in the same uv), in `doc`.
fn wall_sheet(
    on: &Surface,
    net: &scx_nurbs_surface::NurbsSurface<3>,
    doc: Document,
) -> (Brep, FaceId) {
    let loops = scx_brep::iso_face::box_loops(&net.domain()).unwrap();
    scx_brep::iso_face::iso_sheet(on, net, loops, true, &mut Budget::unlimited(), doc).unwrap()
}

#[test]
fn a_procedural_walls_sections_owe_the_net_gap_and_a_planes_do_not() {
    // PF2656: a sheet on the procedural wall y = 4 is traced through its net, and the sections'
    // records state their bounds against the net only, so each of the four (on the bottom, the
    // top and the ends x = 0 and x = 10) owes NetGap, its accuracy kept. The same wall as a
    // NURBS sheet, and the plane y = 4 in closed form, cut the box along the same four lines,
    // and nothing owes it.
    use scx_num::cert::Owed;
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let wall = extruded_wall();
    let over = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, 20.0, 40.0).unwrap();
    let net = wall.to_nurbs(&over).unwrap();
    let mut cuts = Vec::new();
    for on in [wall, Surface::Nurbs(std::sync::Arc::new(net.clone()))] {
        let (sheet, facing) = wall_sheet(&on, &net, doc);
        let s = cut(
            &body,
            &Tool::Sheet {
                sheet: &sheet,
                facing,
            },
        )
        .unwrap();
        sound(&body, &s);
        cuts.push((
            owing(&s.done.body, Owed::NetGap),
            side_volume(&s.done.body, &s.front),
        ));
    }
    let p = by_plane(&body, [0.0, 4.0, 0.0], [0.0, -1.0, 0.0]);
    cuts.push((
        owing(&p.done.body, Owed::NetGap),
        side_volume(&p.done.body, &p.front),
    ));
    assert_eq!(cuts.iter().map(|c| c.0).collect::<Vec<_>>(), [4, 0, 0]);
    for (_, front) in cuts {
        close(front, 400.0);
    }
}

#[test]
fn a_box_by_half_a_nurbs_cylinder_is_split_as_by_the_cylinder() {
    // The cylinder of radius 8 about the vertical through (5, -5): its NURBS image over half a
    // turn (u is arc length, 8 pi) runs in through x = 0 and out through x = 10 at
    // y = -5 + sqrt(39), as the whole cylinder does, so it cuts the box as the quadric does.
    let full = cylinder_along([5.0, -5.0, 0.0], [0.0, 0.0, 1.0], 8.0, Sense::Forward);
    let Surface::Cylinder(c) = full.clone() else {
        unreachable!()
    };
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let q = cut(&body, &Tool::Surface(&full)).unwrap();
    let over = scx_num::extent2d::Extent2d::from_bounds(0.0, -20.0, 8.0 * PI, 20.0).unwrap();
    let half = Surface::Nurbs(std::sync::Arc::new(c.to_nurbs(&over).unwrap()));
    let s = cut(&body, &Tool::Surface(&half)).unwrap();
    sound(&body, &s);
    close(
        side_volume(&s.done.body, &s.back),
        side_volume(&q.done.body, &q.back),
    );
    close(
        side_volume(&s.done.body, &s.front),
        side_volume(&q.done.body, &q.front),
    );
}

#[test]
fn a_curved_nurbs_tool_ending_inside_does_not_divide() {
    // PF1191: the r 3 cylinder about the vertical through (5, 5) as its NURBS image over a
    // third and over half a turn (u is arc length): each runs through the top and the bottom
    // but ends inside the box, so its piece is a lamina in the box's material, both its
    // sides one region.
    let Surface::Cylinder(c) =
        cylinder_along([5.0, 5.0, 0.0], [0.0, 0.0, 1.0], 3.0, Sense::Forward)
    else {
        unreachable!()
    };
    let body = cuboid([0.0; 3], [10.0; 3], Document::default());
    for hi in [2.0 * PI, 3.0 * PI] {
        let over = scx_num::extent2d::Extent2d::from_bounds(0.0, -20.0, hi, 20.0).unwrap();
        let tool = Surface::Nurbs(std::sync::Arc::new(c.to_nurbs(&over).unwrap()));
        assert_eq!(
            cut(&body, &Tool::Surface(&tool)).unwrap_err(),
            BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::DoesNotDivide)),
            "u to {hi}"
        );
    }
}

#[test]
fn a_box_by_a_closed_tube_tool_is_split_into_core_and_rest() {
    // A tube closed round its seam, as a NURBS image or a procedural extrusion (written on
    // its exact image): the sheet of its whole domain is seamed, one edge used twice, as a
    // cylinder's face is, and it splits the box as the quadric cylinder does: the core
    // (90 pi, behind the outward normal) and the rest in front.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let core = 90.0 * PI;
    for tool in [nurbs_tube(), extruded_tube()] {
        let s = cut(&body, &Tool::Surface(&tool)).unwrap();
        sound(&body, &s);
        assert_eq!((s.back.len(), s.front.len()), (1, 1));
        close(side_volume(&s.done.body, &s.back), core);
        close(side_volume(&s.done.body, &s.front), 1000.0 - core);
    }
}

#[test]
fn a_closed_tube_ending_inside_does_not_divide() {
    // The r3 tube about (5, 5) over z in 5..20: it runs out through the top but its lower
    // ring stands inside the box, so it nicks the body and divides nothing.
    let Surface::Cylinder(c) =
        cylinder_along([5.0, 5.0, 0.0], [0.0, 0.0, 1.0], 3.0, Sense::Forward)
    else {
        unreachable!()
    };
    let over = scx_num::extent2d::Extent2d::from_bounds(0.0, 5.0, 6.0 * PI, 20.0).unwrap();
    let tube = Surface::Nurbs(std::sync::Arc::new(c.to_nurbs(&over).unwrap()));
    let body = cuboid([0.0; 3], [10.0; 3], Document::default());
    assert_eq!(
        cut(&body, &Tool::Surface(&tube)).unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::DoesNotDivide))
    );
}

#[test]
fn a_box_by_a_whole_nurbs_torus() {
    // A ring torus R 6, r 2 about z as its NURBS image over its whole domain, closed both
    // ways: a sheet with two seams, each one edge used twice, that bounds the ring. Inside
    // the box it is the ring behind and the rest in front; cut at its equator by the box's
    // top, half the ring behind.
    let ring = |o: [f64; 3]| {
        let t = Torus::new(
            frame(o, [0.0, 0.0, 1.0]),
            Length::from_mm(6.0),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap();
        let d = Surface::Torus(t).domain();
        let span = |p: &scx_num::domain::ParamDomain| match *p {
            scx_num::domain::ParamDomain::Periodic { period, base, .. } => (base, base + period),
            _ => unreachable!(),
        };
        let ((u0, u1), (v0, v1)) = (span(&d.u), span(&d.v));
        let over = scx_num::extent2d::Extent2d::from_bounds(u0, v0, u1, v1).unwrap();
        Surface::Nurbs(std::sync::Arc::new(t.to_nurbs(&over).unwrap()))
    };
    let full = 2.0 * PI * PI * 6.0 * 4.0;
    let body = cuboid([-10.0; 3], [10.0; 3], Document::default());
    let s = cut(&body, &Tool::Surface(&ring([0.0; 3]))).unwrap();
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.back), full);
    let body = cuboid(
        [-10.0, -10.0, -10.0],
        [10.0, 10.0, 0.0],
        Document::default(),
    );
    let s = cut(&body, &Tool::Surface(&ring([0.0; 3]))).unwrap();
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.back), full / 2.0);
}

#[test]
fn a_box_by_a_horn_torus() {
    // The horn torus of radius r = 5 about z, its pole at the origin, as a tool: the solid it
    // bounds, two faces from the outer equator to the pole, above and below it.
    // Wholly inside the box, the solid it bounds is behind (2 pi^2 r^3); with the box's top
    // at z = 1, the part of it below: each strip of the tube's section has its centroid at
    // r from the axis (Pappus), so 2 pi r times the disc's area below z = 1.
    let horn = Surface::Torus(
        Torus::horn(
            frame([0.0; 3], [0.0, 0.0, 1.0]),
            Length::from_mm(5.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let body = cuboid([-20.0; 3], [20.0; 3], Document::default());
    let s = cut(&body, &Tool::Surface(&horn)).unwrap();
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.back), 2.0 * PI * PI * 125.0);
    let body = cuboid(
        [-20.0, -20.0, -20.0],
        [20.0, 20.0, 1.0],
        Document::default(),
    );
    let s = cut(&body, &Tool::Surface(&horn)).unwrap();
    sound(&body, &s);
    let below = 12.5 * PI + 24f64.sqrt() + 25.0 * scx_num::fmath::asin(0.2);
    close(side_volume(&s.done.body, &s.back), 10.0 * PI * below);
}

#[test]
fn a_box_by_a_horn_torus_whose_pole_is_on_its_top() {
    // PF1249: the box's top at z = 0 runs through the horn torus's pole and along its equator
    // (radius 2r): the plane meets the tube in the equator circle and the lone pole point. The
    // tool still divides the box: behind it the lower half of the solid it bounds, pi^2 r^3.
    let horn = Surface::Torus(
        Torus::horn(
            frame([0.0; 3], [0.0, 0.0, 1.0]),
            Length::from_mm(5.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let body = cuboid(
        [-20.0, -20.0, -20.0],
        [20.0, 20.0, 0.0],
        Document::default(),
    );
    let s = cut(&body, &Tool::Surface(&horn)).unwrap();
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.back), PI * PI * 125.0);
    // Reversed, its normal points into the solid it bounds, which is then in front.
    let inward = Surface::Torus(
        Torus::horn(
            frame([0.0; 3], [0.0, 0.0, 1.0]),
            Length::from_mm(5.0),
            Sense::Reversed,
        )
        .unwrap(),
    );
    let s = cut(&body, &Tool::Surface(&inward)).unwrap();
    sound(&body, &s);
    close(side_volume(&s.done.body, &s.front), PI * PI * 125.0);
}

#[test]
fn a_box_by_a_fitted_offset_tool_is_split_within_its_nets_bound() {
    // PF1455: the half turn of the cylinder of radius 7 about the vertical through (5, -5),
    // offset 1 outward, is a procedural offset with no exact NURBS image: its net is a fit
    // within `Procedural::bound`. The pin's `cut_face` intersects such a tool as its net;
    // here the sheet is written on the net, so each side is within the bound of the split by
    // the radius 8 cylinder the offset stands for (its cut on the box is under 200 mm^2), and
    // the result owes FitNetRead.
    let base = cylinder_along([5.0, -5.0, 0.0], [0.0, 0.0, 1.0], 7.0, Sense::Forward);
    // u is the base's arc length: half a turn is 7 pi.
    let over = scx_num::extent2d::Extent2d::from_bounds(0.0, -1.0, 7.0 * PI, 11.0).unwrap();
    let off = scx_surface::Offset::new(
        base,
        Length::from_mm(1.0),
        over,
        1e-4,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let p = scx_surface::Procedural::new(off).unwrap();
    let bound = p.bound();
    assert!(bound <= 1e-4, "{bound}");
    let tool = Surface::Procedural(std::sync::Arc::new(p));
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let q = cut(
        &body,
        &Tool::Surface(&cylinder_along(
            [5.0, -5.0, 0.0],
            [0.0, 0.0, 1.0],
            8.0,
            Sense::Forward,
        )),
    )
    .unwrap();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mark = cx.scratch.owed_mark();
    let s = split(&body, &Tool::Surface(&tool), &mut cx).unwrap();
    let owed: Vec<_> = cx
        .scratch
        .take_owed(mark)
        .into_iter()
        .map(|o| o.owed)
        .collect();
    assert_eq!(owed, vec![scx_num::cert::Owed::FitNetRead]);
    sound(&body, &s);
    let slack = 200.0 * bound + 1e-6 * 1000.0;
    for (got, want) in [
        (
            side_volume(&s.done.body, &s.back),
            side_volume(&q.done.body, &q.back),
        ),
        (
            side_volume(&s.done.body, &s.front),
            side_volume(&q.done.body, &q.front),
        ),
    ] {
        assert!((got - want).abs() <= slack, "got {got}, want {want}");
    }
}

// ---------------------------------------------------------------------------------------
// Sheets ending in a face or on an edge of the body (the pin's #20838 split tests).

/// The rectangle `o + u U + v V`, `u` in `us`, `v` in `vs`, as one sheet face whose normal
/// is `U x V` (the pin's split tests' `plane`).
fn rectangle(
    o: [f64; 3],
    u: [f64; 3],
    v: [f64; 3],
    us: [f64; 2],
    vs: [f64; 2],
    doc: Document,
) -> (Brep, FaceId) {
    let at = |a: f64, b: f64| [0, 1, 2].map(|i| o[i] + a * u[i] + b * v[i]);
    let corners = [
        at(us[0], vs[0]),
        at(us[1], vs[0]),
        at(us[1], vs[1]),
        at(us[0], vs[1]),
    ];
    let n = [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ];
    let (s, faces) = sheet(&[(&corners, n)], doc);
    (s, faces[0])
}

fn by_rectangle(body: &Brep, tool: &(Brep, FaceId)) -> Result<Sides, BooleanError> {
    cut(
        body,
        &Tool::Sheet {
            sheet: &tool.0,
            facing: tool.1,
        },
    )
}

#[test]
fn a_box_by_a_sheet_ending_in_a_face() {
    // The pin's `body_by_a_tool_ending_in_a_face` (#20838): the plane x = 3 with one edge in
    // the cube's bottom, its top, its side y = 0 or its side y = 10, reaching over the cube
    // elsewhere, then with all four edges in those faces (the cube's own section). An edge
    // of the sheet lying in a face of the body leaves it on one side of the sheet only.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    for (us, vs) in [
        ([-1.0, 11.0], [0.0, 11.0]),
        ([-1.0, 11.0], [-1.0, 10.0]),
        ([0.0, 11.0], [-1.0, 11.0]),
        ([-1.0, 10.0], [-1.0, 11.0]),
        ([0.0, 10.0], [0.0, 10.0]),
    ] {
        let tool = rectangle(
            [3.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            us,
            vs,
            doc,
        );
        let s = by_rectangle(&body, &tool)
            .unwrap_or_else(|e| panic!("y in {us:?}, z in {vs:?}: {e:?}"));
        sound(&body, &s);
        closed_parts(&s);
        assert_eq!((s.front.len(), s.back.len()), (1, 1), "{us:?} {vs:?}");
        // the sheet's normal is +x: behind it x < 3
        close(side_volume(&s.done.body, &s.back), 300.0);
        close(side_volume(&s.done.body, &s.front), 700.0);
        on_side(
            &s.done.body,
            &s.front,
            [3.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            1.0,
        );
        on_side(
            &s.done.body,
            &s.back,
            [3.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            -1.0,
        );
    }
}

#[test]
fn a_box_by_a_sheet_ending_on_edges() {
    // The pin's `body_by_a_tool_ending_on_edges`: the plane through two opposite upright
    // edges of the 3 x 4 x 10 box, as wide as its diagonal (5). Each half is a prism on a
    // 3-4-5 triangle, 60.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [3.0, 4.0, 10.0], doc);
    let tool = rectangle(
        [0.0; 3],
        [0.6, 0.8, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 5.0],
        [-1.0, 11.0],
        doc,
    );
    let s = by_rectangle(&body, &tool).unwrap();
    sound(&body, &s);
    closed_parts(&s);
    assert_eq!((s.front.len(), s.back.len()), (1, 1));
    close(side_volume(&s.done.body, &s.back), 60.0);
    close(side_volume(&s.done.body, &s.front), 60.0);
    // the normal is (0.8, -0.6, 0): the corner (3, 0) is in front
    on_side(&s.done.body, &s.front, [0.0; 3], [0.8, -0.6, 0.0], 1.0);
}

#[test]
fn a_box_by_a_leaning_sheet_ending_in_a_face() {
    // The pin's `body_by_a_leaning_tool_ending_in_a_face`: a sheet leaning 60 degrees on the
    // cube's bottom and ending in it, at x = 3 leaning towards +x and at x = 7 towards -x.
    // It leaves through the top 10/sqrt(3) further on, so the cube's section on the foot's
    // side is a trapezium of area 30 + 50/sqrt(3).
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let h = 3.0_f64.sqrt() / 2.0;
    let foot_side = 300.0 + 500.0 / 3.0_f64.sqrt();
    for (at, lean, behind) in [(3.0, 0.5, foot_side), (7.0, -0.5, 1000.0 - foot_side)] {
        let tool = rectangle(
            [at, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [lean, 0.0, h],
            [-1.0, 11.0],
            [0.0, 12.0],
            doc,
        );
        let s = by_rectangle(&body, &tool).unwrap_or_else(|e| panic!("from x = {at}: {e:?}"));
        sound(&body, &s);
        closed_parts(&s);
        close(side_volume(&s.done.body, &s.back), behind);
        close(side_volume(&s.done.body, &s.front), 1000.0 - behind);
    }
}

#[test]
fn a_cylinder_by_a_sheet_ending_in_its_wall() {
    // The pin's `body_by_a_tool_ending_in_a_curved_face`: a sheet as wide as the chord it
    // cuts in the cylinder of radius 5 and height 10, ending in the wall on both sides.
    // Through the axis each half is 125 pi; at x = 3 (the chord from y = -4 to 4) the
    // segment in front is 10 (25 acos(3/5) - 12).
    let doc = Document::default();
    let body = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &doc,
    )
    .unwrap()
    .body;
    let whole = 250.0 * PI;
    let segment = 10.0 * (25.0 * scx_num::fmath::acos(0.6) - 12.0);
    for (at, half_width, in_front) in [(0.0, 5.0, whole / 2.0), (3.0, 4.0, segment)] {
        let tool = rectangle(
            [at, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [-half_width, half_width],
            [-1.0, 11.0],
            doc,
        );
        let s = by_rectangle(&body, &tool).unwrap_or_else(|e| panic!("at x = {at}: {e:?}"));
        sound(&body, &s);
        closed_parts(&s);
        close(side_volume(&s.done.body, &s.back), whole - in_front);
        close(side_volume(&s.done.body, &s.front), in_front);
    }
}

#[test]
fn a_sheet_touching_the_body_from_outside_does_not_divide() {
    // The pin's `body_touched_by_a_tool_from_outside_is_refused`: the plane x = 3 below the
    // cube with its edge in the bottom (right across it, or over a part of it) or above it
    // with its edge in the top; and a slab, a roof over it and a pillar between them cut by
    // the plane x = 7 through the slab and the pillar up to the roof's underside, the roof
    // still joining the two sides.
    let doc = Document::default();
    let refused = BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::DoesNotDivide));
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    for (us, vs) in [
        ([-1.0, 11.0], [-5.0, 0.0]),
        ([2.0, 8.0], [-5.0, 0.0]),
        ([-1.0, 11.0], [10.0, 15.0]),
    ] {
        let tool = rectangle(
            [3.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            us,
            vs,
            doc,
        );
        assert_eq!(
            by_rectangle(&body, &tool).unwrap_err(),
            refused,
            "y in {us:?}, z in {vs:?}"
        );
    }
    let slab = cuboid([0.0; 3], [10.0, 10.0, 4.0], doc);
    let pillar = cuboid([5.0, 0.0, 4.0], [10.0, 2.0, 6.0], doc);
    let roof = cuboid([0.0, 0.0, 6.0], [10.0, 10.0, 8.0], doc);
    let roofed = run(|cx| {
        let lower = boolean(&slab, &pillar, BooleanOp::Union, cx)?.body;
        boolean(&lower, &roof, BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    close(volume(&roofed), 400.0 + 20.0 + 200.0);
    let tool = rectangle(
        [7.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [-1.0, 11.0],
        [-1.0, 6.0],
        doc,
    );
    assert_eq!(by_rectangle(&roofed, &tool).unwrap_err(), refused);
}

// ---------------------------------------------------------------------------------------
// SolidCraft's Split Body tests (PF3018 batch B9), from `crates/kernel-solidcore/src/
// splitface.rs` and `split_cone_tests.rs`: the kernel's part of each, a body split by a
// surface or by a sheet, judged against closed forms. Which faces of a picked sheet SolidCraft
// cuts with (the face extended, the smooth run, the whole sheet) is its own rule: here each
// candidate is cut by and judged.

/// The wall over the segment `a` to `b` (in x, y) from `z0` to `z1`, anticlockwise about its
/// normal `(b - a) x z`, or about the opposite when `turned`.
fn wall(a: [f64; 2], b: [f64; 2], [z0, z1]: [f64; 2], turned: bool) -> ([[f64; 3]; 4], [f64; 3]) {
    let mut c = [
        [a[0], a[1], z0],
        [b[0], b[1], z0],
        [b[0], b[1], z1],
        [a[0], a[1], z1],
    ];
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let mut n = [dy, -dx, 0.0];
    if turned {
        c.reverse();
        n = n.map(|x| -x);
    }
    (c, n)
}

/// A sheet of walls along the polyline `pts` from `z0` to `z1`, and its faces in order.
fn walls(pts: &[[f64; 2]], z: [f64; 2], turned: bool) -> (Brep, Vec<FaceId>) {
    let polys: Vec<([[f64; 3]; 4], [f64; 3])> = pts
        .windows(2)
        .map(|w| wall(w[0], w[1], z, turned))
        .collect();
    let refs: Vec<(&[[f64; 3]], [f64; 3])> = polys.iter().map(|(c, n)| (&c[..], *n)).collect();
    sheet(&refs, Document::default())
}

/// SolidCraft's `split_body_by_plane_and_by_a_face` (`splitface.rs`): a `10 x 20 x 30` box by
/// the plane `x = 4` (2400 and 3600); a `40 x 30 x 10` plate with a hole of radius 5 through
/// its middle by the plane through the hole (two halves of `(12000 - 250 pi) / 2`); the box by
/// the side of a cylinder of radius 4 about `(5, 10)` along z (the core `16 pi 30` and the
/// rest); and a plane that misses gives the body back whole on one side. Every side a closed
/// solid that checks clean.
#[test]
fn sc_split_body_by_plane_and_by_a_face() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [10.0, 20.0, 30.0], doc);
    let s = by_plane(&b, [4.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    sound(&b, &s);
    closed_parts(&s);
    close(side_volume(&s.done.body, &s.back), 2400.0);
    close(side_volume(&s.done.body, &s.front), 3600.0);

    let plate = cuboid([0.0; 3], [40.0, 30.0, 10.0], doc);
    let pin = cylinder(
        &frame([20.0, 15.0, -1.0], [0.0, 0.0, 1.0]),
        Length::from_mm(5.0),
        Length::from_mm(12.0),
        &doc,
    )
    .unwrap()
    .body;
    let holed = run(|cx| boolean(&plate, &pin, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let s = by_plane(&holed, [20.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    sound(&holed, &s);
    closed_parts(&s);
    let half = (12000.0 - PI * 250.0) / 2.0;
    assert_eq!((s.front.len(), s.back.len()), (1, 1));
    close(side_volume(&s.done.body, &s.back), half);
    close(side_volume(&s.done.body, &s.front), half);

    let side = cylinder_along([5.0, 10.0, -5.0], [0.0, 0.0, 1.0], 4.0, Sense::Forward);
    let s = cut(&b, &Tool::Surface(&side)).unwrap();
    sound(&b, &s);
    closed_parts(&s);
    let core = PI * 16.0 * 30.0;
    close(side_volume(&s.done.body, &s.back), core);
    close(side_volume(&s.done.body, &s.front), 6000.0 - core);

    let s = by_plane(&b, [50.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    sound(&b, &s);
    assert_eq!((s.front.len(), s.back.len()), (0, 1), "the body back whole");
}

/// SolidCraft's `a_turned_tool_sheet_splits_a_body_with_its_sides_swapped` (`splitface.rs`,
/// #13640): the `10 x 20 x 30` box split by a wall at `x = 4` reaching past it on every side
/// comes apart into 2400 behind the wall's face and 3600 in front; by the same wall turned
/// over, the sides swap.
#[test]
fn sc_a_turned_tool_sheet_splits_a_body_with_its_sides_swapped() {
    let b = cuboid([0.0; 3], [10.0, 20.0, 30.0], Document::default());
    for (turned, front, back) in [(false, 2400.0, 3600.0), (true, 3600.0, 2400.0)] {
        let (w, faces) = walls(&[[4.0, 25.0], [4.0, -5.0]], [-5.0, 35.0], turned);
        let s = cut(
            &b,
            &Tool::Sheet {
                sheet: &w,
                facing: faces[0],
            },
        )
        .unwrap();
        sound(&b, &s);
        closed_parts(&s);
        close(side_volume(&s.done.body, &s.front), front);
        close(side_volume(&s.done.body, &s.back), back);
    }
}

/// SolidCraft's `a_whole_surface_body_splits_where_it_cuts_and_leaves_what_it_misses`
/// (`splitface.rs`, #13303): a sheet bent along `x = 5` (the line `y = 5` from `x = -3`, then
/// rising 1 in 2 to `(13, 9)`, from `z = -5` to 15) cuts the cube `0..10` into
/// `10 (25 + 25 + 6.25) = 562.5` under it and 437.5 over it, closed solids. A flat sheet at
/// `y = 5` ending at `x = 5` inside the cube only nicks it, and one at `y = 20` misses it: both
/// are refused as not dividing (SolidCraft leaves the body alone on either). A solid is no
/// sheet.
#[test]
fn sc_a_whole_surface_body_splits_where_it_cuts_and_leaves_what_it_misses() {
    let doc = Document::default();
    let cube = cuboid([0.0; 3], [10.0; 3], doc);
    let (bent, faces) = walls(&[[-3.0, 5.0], [5.0, 5.0], [13.0, 9.0]], [-5.0, 15.0], false);
    for &facing in &faces {
        let s = cut(
            &cube,
            &Tool::Sheet {
                sheet: &bent,
                facing,
            },
        )
        .unwrap();
        sound(&cube, &s);
        closed_parts(&s);
        // The walls' normals point to -y: under the sheet is in front.
        close(side_volume(&s.done.body, &s.front), 562.5);
        close(side_volume(&s.done.body, &s.back), 437.5);
    }
    let refused = BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::DoesNotDivide));
    for line in [[[-3.0, 5.0], [5.0, 5.0]], [[-3.0, 20.0], [13.0, 20.0]]] {
        let (s, faces) = walls(&line, [-5.0, 15.0], false);
        let got = cut(
            &cube,
            &Tool::Sheet {
                sheet: &s,
                facing: faces[0],
            },
        );
        assert_eq!(got.unwrap_err(), refused, "{line:?}");
    }
    let other = cuboid([0.0; 3], [10.0; 3], doc);
    let f = other.faces().next().unwrap().id();
    assert_eq!(
        cut(
            &cube,
            &Tool::Sheet {
                sheet: &other,
                facing: f
            }
        )
        .unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::NotSheet))
    );
}

/// SolidCraft's `a_face_of_a_creased_sheet_that_cuts_through_alone_keeps_its_cut`
/// (`splitface.rs`, #17250): a sheet along `y = 5` from `x = -3` to 5, then rising 1 in 50
/// (a crease of about 1.15 degrees) to `x = 13`, from `z = -5` to 15. The first face's plane
/// extended (what SolidCraft cuts with) halves the cube `0..10`: 500 and 500. The whole sheet
/// leaves `10 (25 + 25 + 0.25) = 502.5` under it.
#[test]
fn sc_a_face_of_a_creased_sheet_that_cuts_through_alone_keeps_its_cut() {
    let cube = cuboid([0.0; 3], [10.0; 3], Document::default());
    let s = by_plane(&cube, [0.0, 5.0, 0.0], [0.0, -1.0, 0.0]);
    sound(&cube, &s);
    closed_parts(&s);
    close(side_volume(&s.done.body, &s.front), 500.0);
    close(side_volume(&s.done.body, &s.back), 500.0);
    let (creased, faces) = walls(
        &[[-3.0, 5.0], [5.0, 5.0], [13.0, 5.16]],
        [-5.0, 15.0],
        false,
    );
    assert_eq!(faces.len(), 2);
    let s = cut(
        &cube,
        &Tool::Sheet {
            sheet: &creased,
            facing: faces[0],
        },
    )
    .unwrap();
    sound(&cube, &s);
    closed_parts(&s);
    close(side_volume(&s.done.body, &s.front), 502.5);
    close(side_volume(&s.done.body, &s.back), 497.5);
}

/// SolidCraft's `a_box_splits_by_a_cone_narrowing_along_its_axis` (`crates/kernel-solidcore/
/// src/split_cone_tests.rs`, #13917): the box `[-20, 20]^2 x [0, 30]` split by the side of a
/// circle of radius 10 at `z = -5` extruded 40 up with a taper of 0.15 radians, widening and
/// narrowing (a negative half-angle, which SMLib's split tool refused). The part inside is
/// the frustum over `z` in `[0, 30]`: `pi / (3k) ((10 + 35k)^3 - (10 + 5k)^3)` for
/// `k = tan(taper)`, the rest the box less it; both closed solids.
#[test]
fn sc_a_box_splits_by_a_cone_narrowing_along_its_axis() {
    let b = cuboid([-20.0, -20.0, 0.0], [20.0, 20.0, 30.0], Document::default());
    for taper in [0.15f64, -0.15] {
        let cone = Surface::Cone(
            Cone::new(
                frame([0.0, 0.0, -5.0], [0.0, 0.0, 1.0]),
                Length::from_mm(10.0),
                taper,
                Sense::Forward,
            )
            .unwrap(),
        );
        let s = cut(&b, &Tool::Surface(&cone)).unwrap_or_else(|e| panic!("taper {taper}: {e:?}"));
        sound(&b, &s);
        closed_parts(&s);
        assert_eq!((s.back.len(), s.front.len()), (1, 1), "taper {taper}");
        let k = scx_num::fmath::tan(taper);
        let cube = |x: f64| x * x * x;
        let inside = PI / (3.0 * k) * (cube(10.0 + 35.0 * k) - cube(10.0 + 5.0 * k));
        close(side_volume(&s.done.body, &s.back), inside);
        close(side_volume(&s.done.body, &s.front), 48000.0 - inside);
    }
}

/// The high rim touches the cutter at the wall seam. The wall
/// section must reach that vertex from both directions, even after
/// the rim and the tool have been placed separately far from zero.
#[test]
fn a_tangent_rim_does_not_clip_the_wall_section_short() {
    use scx_num::math::Affine;
    let doc = Document::default();
    let mm = Length::from_mm;
    let body = cylinder(&frame([0.; 3], [0., 0., 1.]), mm(10.), mm(17.), &doc)
        .unwrap()
        .body;
    let cone = Surface::Cone(
        Cone::new(
            frame([0., 0., 16.25], [0., 0., 1.]),
            mm(10.),
            -PI / 4.,
            Sense::Forward,
        )
        .unwrap(),
    );
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.7).unwrap();
    for distance in [0., 630_000.] {
        let shift = Affine::translation(Vec3::new(distance, -0.35 * distance, 1.1 * distance));
        let mut draft = body.edit();
        draft.transform(&turn, &doc).unwrap();
        draft.transform(&shift, &doc).unwrap();
        let input = draft.finish(&doc).unwrap().0;
        let tool = cone
            .transformed(&turn)
            .unwrap()
            .0
            .transformed(&shift)
            .unwrap()
            .0;
        let Surface::Cone(c) = &tool else {
            unreachable!()
        };
        for (offset, expected) in [
            (0.75, (4, 4, 2)),
            (0.74998, (4, 5, 3)),
            (0.75002, (4, 6, 4)),
        ] {
            let by = Affine::translation(c.frame().x().as_vec() * offset);
            let cutter = tool.transformed(&by).unwrap().0;
            let sides = cut(&input, &Tool::Surface(&cutter)).unwrap();
            let part = sides.done.body.part(&sides.back, &doc).unwrap().0;
            assert_eq!(
                (
                    part.faces().len(),
                    part.edges().len(),
                    part.vertices().len()
                ),
                expected,
                "{distance} {offset}"
            );
            // At first touch the discarded ring pinches to zero thickness.
            // The portion inside the cone is a manifold at all three positions.
            let check = run(|cx| scx_check::check(&part, cx, scx_check::Scope::Import)).unwrap();
            assert!(check.is_clean(), "{:?}", check.list);
            assert_eq!(check.class, scx_check::Class::Solid);
            if offset != 0.75 {
                closed_parts(&sides);
            }
            if offset == 0.75 {
                close(volume(&part), 5_314.645_217_324);
            }
        }
    }
}

/// The same at every wall whose `v` is a height, whatever touches its rim: a rod or a horn
/// (radius 4 at its foot, 10 at its top), 17 high, and a tool whose circle in the top plane has
/// radius 9.25 and touches the rim from inside at x = 10 (the leaning rod's is an ellipse, 8 / cos
/// 0.3 by 8). Both volumes are the integral over the height of the common area of the two
/// sections, taken outside the kernel.
#[test]
fn a_tangent_rim_of_any_wall_does_not_clip_its_section_short() {
    use scx_num::math::Affine;
    let doc = Document::default();
    let mm = Length::from_mm;
    let up = [0., 0., 1.];
    let rod = cylinder(&frame([0.; 3], up), mm(10.), mm(17.), &doc)
        .unwrap()
        .body;
    let horn =
        scx_testkit::bodies::made::cone(&frame([0.; 3], up), [mm(4.), mm(10.)], mm(17.), &doc)
            .unwrap()
            .body;
    let ball = Surface::Sphere(
        Sphere::new(
            frame([0.75, 0., 12.], up),
            mm(110.5625_f64.sqrt()),
            Sense::Forward,
        )
        .unwrap(),
    );
    let cone = Surface::Cone(
        Cone::new(
            frame([0.75, 0., 16.25], up),
            mm(10.),
            -PI / 4.,
            Sense::Forward,
        )
        .unwrap(),
    );
    let post = Surface::Cylinder(
        Cylinder::new(frame([0.75, 0., 0.], up), mm(9.25), Sense::Forward).unwrap(),
    );
    let (sin, cos) = (scx_num::fmath::sin(0.3), scx_num::fmath::cos(0.3));
    let leaning = Surface::Cylinder(
        Cylinder::new(
            frame([10. - 8. / cos, 0., 17.], [-sin, 0., cos]),
            mm(8.),
            Sense::Forward,
        )
        .unwrap(),
    );
    let turns = [
        Affine::rotation(Point3::ORIGIN, Vec3::new(0., 0., 1.), 0.).unwrap(),
        Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.7).unwrap(),
    ];
    let [still, turned] = &turns;
    for (name, body, tool, turn, far, counts, inside, outside) in [
        (
            "rod, ball",
            &rod,
            &ball,
            turned,
            63_000.,
            (3, 5, 3),
            3_833.854_159_393,
            1_506.853_351_710,
        ),
        (
            "horn, ball",
            &horn,
            &ball,
            turned,
            63_000.,
            (4, 6, 3),
            2_619.461_101_352,
            157.706_804_421,
        ),
        (
            "horn, cone",
            &horn,
            &cone,
            turned,
            63_000.,
            (4, 4, 2),
            2_758.117_476_133,
            19.050_429_640,
        ),
        (
            "horn, post",
            &horn,
            &post,
            turned,
            63_000.,
            (4, 4, 2),
            2_706.454_775_576,
            70.713_130_197,
        ),
        (
            "rod, leaning rod",
            &rod,
            &leaning,
            still,
            63_000.,
            (4, 5, 3),
            3_000.282_967_491,
            2_340.424_543_612,
        ),
    ] {
        for distance in [0., far] {
            let shift = Affine::translation(Vec3::new(distance, -0.35 * distance, 1.1 * distance));
            let mut draft = body.edit();
            draft.transform(turn, &doc).unwrap();
            draft.transform(&shift, &doc).unwrap();
            let input = draft.finish(&doc).unwrap().0;
            let tool = tool.transformed(turn).unwrap().0;
            let tool = tool.transformed(&shift).unwrap().0;
            let sides = cut(&input, &Tool::Surface(&tool)).unwrap();
            let part = sides.done.body.part(&sides.back, &doc).unwrap().0;
            assert_eq!(
                (
                    part.faces().len(),
                    part.edges().len(),
                    part.vertices().len()
                ),
                counts,
                "{name} at {distance}"
            );
            let check = run(|cx| scx_check::check(&part, cx, scx_check::Scope::Import)).unwrap();
            assert!(check.is_clean(), "{name} at {distance}: {:?}", check.list);
            close(volume(&part), inside);
            // What is left outside the tool pinches to nothing at the touch.
            close(side_volume(&sides.done.body, &sides.front), outside);
        }
    }
}

/// A rod (radius 10, 17 high) and a cone standing about it from `z = -1` to `top`, its radius
/// `26.25 - z`, its axis 0.75 off: they touch at the seam of both, on the rod's top rim. Both
/// moved by `(1000, -350, 1100)`: each operation in either order against closed forms, the common
/// volume an integral over the height taken outside the kernel.
fn rod_and_cone_touching(top: f64) {
    use scx_num::math::Affine;
    const COMMON: f64 = 5_314.645_217_324;
    let doc = Document::default();
    let mm = Length::from_mm;
    let up = [0., 0., 1.];
    let shift = Affine::translation(Vec3::new(1000., -350., 1100.));
    let placed = |b: Brep| {
        let mut draft = b.edit();
        draft.transform(&shift, &doc).unwrap();
        draft.finish(&doc).unwrap().0
    };
    let rod = placed(
        cylinder(&frame([0.; 3], up), mm(10.), mm(17.), &doc)
            .unwrap()
            .body,
    );
    let ends = [27.25, 26.25 - top];
    let cone = placed(
        scx_testkit::bodies::made::cone(
            &frame([0.75, 0., -1.], up),
            ends.map(mm),
            mm(top + 1.),
            &doc,
        )
        .unwrap()
        .body,
    );
    let of_rod = PI * 1700.;
    let of_cone =
        PI * (top + 1.) / 3. * (ends[0] * ends[0] + ends[0] * ends[1] + ends[1] * ends[1]);
    for (name, a, b, op, expected) in [
        ("rod and cone", &rod, &cone, BooleanOp::Intersect, COMMON),
        ("cone and rod", &cone, &rod, BooleanOp::Intersect, COMMON),
        (
            "rod or cone",
            &rod,
            &cone,
            BooleanOp::Union,
            of_rod + of_cone - COMMON,
        ),
        (
            "cone or rod",
            &cone,
            &rod,
            BooleanOp::Union,
            of_rod + of_cone - COMMON,
        ),
        (
            "rod less cone",
            &rod,
            &cone,
            BooleanOp::Subtract,
            of_rod - COMMON,
        ),
        (
            "cone less rod",
            &cone,
            &rod,
            BooleanOp::Subtract,
            of_cone - COMMON,
        ),
    ] {
        let got = run(|cx| boolean(a, b, op, cx)).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let v = volume(&got.body);
        assert!((v - expected).abs() <= 1e-6, "{name}: {v} for {expected}");
        if op == BooleanOp::Intersect {
            let check =
                run(|cx| scx_check::check(&got.body, cx, scx_check::Scope::Import)).unwrap();
            assert!(check.is_clean(), "{name}: {:?}", check.list);
        }
    }
}

/// The cone runs on past the rod's rim, and its seam goes through the touch: a seam is no rim, so
/// the rod's window is still moved by the rounding. Without that the cone's wall was refused (`Trace`).
#[test]
fn a_touch_on_the_tool_s_seam_builds_in_either_order() {
    rod_and_cone_touching(18.);
}

/// The cone ends in the plane of the rod's top, the touch on both rims.
#[test]
fn two_rims_touching_in_one_plane_build_in_either_order() {
    rod_and_cone_touching(17.);
}

/// A plane 2e-5 inside a face of a 60 x 40 x 25 m block takes off a slab there, 1e9 or 2.4e9
/// mm2 of it: its volume, tens of thousands of mm3, is under the rounding of the whole body's
/// in its last few digits, but its thickness is over the resolution, so it is a piece (the
/// pin's #38699). A plane 5e-6 inside is the face.
#[test]
fn a_slab_thicker_than_the_resolution_is_taken_off_a_block_of_sixty_metres() {
    let size = [6e4, 4e4, 2.5e4];
    let doc = Document::default();
    for at in [[0.0; 3], [1e5, -2e5, 5e4]] {
        let hi = [0, 1, 2].map(|i| at[i] + size[i]);
        let b = cuboid(at, hi, doc);
        for (k, area) in [(0, 1e9), (2, 2.4e9)] {
            let mut n = [0.0; 3];
            n[k] = 1.0;
            let inside = |depth: f64| {
                let mut o = at;
                o[k] = hi[k] - depth;
                o
            };
            let s = by_plane(&b, inside(2e-5), n);
            assert_eq!((s.front.len(), s.back.len()), (1, 1), "{at:?} {k}");
            // the height as it rounds at this place, read back from the slab's own corners
            let body = &s.done.body;
            let mut heights: Vec<f64> = body.vertices().map(|v| v.point().to_array()[k]).collect();
            heights.sort_by(f64::total_cmp);
            heights.dedup();
            let thick = heights[heights.len() - 1] - heights[heights.len() - 2];
            assert!((thick - 2e-5).abs() < 1e-10, "{at:?} {k}: {thick:e}");
            assert!(area * thick > 1.9e4);
            let s = by_plane(&b, inside(5e-6), n);
            assert_eq!((s.front.len(), s.back.len()), (0, 1), "{at:?} {k}, a touch");
        }
    }
}

/// #3828: a cube split by a sheet of five walls, on budgets from none to more than enough, and on
/// each of the last hundred that are too short, among them those that end in the walk over the
/// sheet: out of budget, or the split it is with all it asks for.
#[test]
fn a_split_by_a_folded_sheet_on_a_short_budget_is_out_of_budget() {
    let doc = Document::default();
    let cube = cuboid([0.0; 3], [10.0; 3], doc);
    let line = [
        [-3.0, 5.0],
        [2.0, 5.0],
        [4.0, 6.0],
        [6.0, 4.0],
        [8.0, 5.0],
        [13.0, 5.0],
    ];
    let (sheet, faces) = walls(&line, [-5.0, 15.0], false);
    let facing = faces[2];
    let sheet = &sheet;
    let on = |limit: u64| {
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let settings = Settings::new().with_budget(limit);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        split(&cube, &Tool::Sheet { sheet, facing }, &mut cx)
    };
    let whole = cut(&cube, &Tool::Sheet { sheet, facing }).unwrap();
    sound(&cube, &whole);
    closed_parts(&whole);
    // Under the line 2 x 5 + 11 + 10 + 9 + 2 x 5 = 50.
    close(side_volume(&whole.done.body, &whole.front), 500.0);
    close(side_volume(&whole.done.body, &whole.back), 500.0);
    let fits = |limit: u64| match on(limit) {
        Ok(s) => {
            assert_eq!((&s.front, &s.back), (&whole.front, &whole.back), "{limit}");
            assert_eq!(s.done.body.faces().len(), whole.done.body.faces().len());
            true
        }
        Err(BooleanError::Exhausted { .. }) => false,
        Err(e) => panic!("{limit}: {e:?}"),
    };
    let step = whole.done.report.work / 200;
    let enough = (0..=1_000).map(|k| k * step).find(|&l| fits(l)).unwrap();
    // The least that is enough is within the last step.
    let (mut low, mut high) = (enough - step, enough);
    while high - low > 1 {
        let mid = low.midpoint(high);
        *(if fits(mid) { &mut high } else { &mut low }) = mid;
    }
    assert!((1..=100).all(|short| !fits(high - short)));
}
