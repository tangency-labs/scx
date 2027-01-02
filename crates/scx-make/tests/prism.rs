// Written for solidcorex. Apache-2.0.
//! `prism` and `sheet` (research 75 MK14): the pin's compound-extrusion truths
//! (`compound_planar_extrusion_normalizes_overlap_and_retains_islands`) and sheet truths
//! (`sheets_combined_read_back_as_their_regions`), judged against closed forms: volume
//! `sum A h`, area `sum (2 A + P h)`, and the faces, edges and vertices counted from the
//! segments (a prism has `2 + n` faces, `3 n` edges and `2 n` vertices for each region of
//! `n` segments in all its loops; a sheet `1`, `n` and `n`).
//!
//! `compound_planar_extrusion_normalizes_overlap_and_retains_islands` is ported whole (ops
//! slice 12): a prism unites regions that meet in the plane first, as the pin does, and
//! refuses pieces of the union that touch (`RegionsTouch`). A sheet still refuses regions
//! that meet (`RegionsMeet`), tested below.
//!
//! Removed on purpose, from the pin's tests:
//! - `sheets_combined_read_back_as_their_regions` (reading a sheet back as regions) is the
//!   reader's (`scx-bodyq`, step 6), and the unions it combines are the planar Boolean's
//!   (BO17); what is kept here is the sheet's construction and its areas.
//! - `a_sheet_seen_from_below_starts_its_arcs_in_range` and `a_box_is_a_prism_along_each_of_its_axes`
//!   test the reader and the prism recogniser (`scx-bodyq`).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use scx_base::error::ErrorKind;
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, FaceSide};
use scx_make::{
    ExtrudeFaces, MakeError, PrismFaces, Refusal, Span, Unsupported, extrude, prism, sheet,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{PlanarError, Region, Segment};
use scx_testkit::profile::Seg;
use scx_testkit::solid;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn doc() -> Document {
    Document::default()
}

/// A region as truth data (loops of `Seg`, outer counter-clockwise, holes clockwise) and
/// the same as the planar layer's.
#[derive(Clone)]
struct Shape {
    loops: Vec<Vec<Seg>>,
}

impl Shape {
    fn segments(&self) -> usize {
        self.loops.iter().map(Vec::len).sum()
    }

    fn region(&self) -> Region {
        let seg = |s: &Seg| match *s {
            Seg::Line { start, end } => Segment::line(Point2::from(start), Point2::from(end)),
            Seg::Arc {
                centre,
                start,
                end,
                ccw,
            } => {
                let sense = if ccw { Sense::Forward } else { Sense::Reversed };
                if start == end {
                    let r = scx_num::fmath::hypot(start[0] - centre[0], start[1] - centre[1]);
                    Segment::circle(Point2::from(centre), r, sense)
                } else {
                    Segment::arc(
                        Point2::from(centre),
                        Point2::from(start),
                        Point2::from(end),
                        sense,
                    )
                }
            }
        };
        Region::new(
            self.loops[0].iter().map(seg).collect(),
            self.loops[1..]
                .iter()
                .map(|h| h.iter().map(seg).collect())
                .collect(),
            doc().resolution(),
        )
        .unwrap()
    }
}

fn disc(c: [f64; 2], r: f64) -> Vec<Seg> {
    let s = [c[0] + r, c[1]];
    vec![Seg::Arc {
        centre: c,
        start: s,
        end: s,
        ccw: true,
    }]
}

fn hole(c: [f64; 2], r: f64) -> Vec<Seg> {
    let s = [c[0] + r, c[1]];
    vec![Seg::Arc {
        centre: c,
        start: s,
        end: s,
        ccw: false,
    }]
}

fn rect(a: [f64; 2], b: [f64; 2]) -> Vec<Seg> {
    let pts = [a, [b[0], a[1]], b, [a[0], b[1]]];
    pts.iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&s, &e)| Seg::Line { start: s, end: e })
        .collect()
}

fn square(a: [f64; 2], b: [f64; 2]) -> Shape {
    Shape {
        loops: vec![rect(a, b)],
    }
}

fn circle_shape(c: [f64; 2], r: f64) -> Shape {
    Shape {
        loops: vec![disc(c, r)],
    }
}

fn regions(shapes: &[Shape]) -> Vec<Region> {
    shapes.iter().map(Shape::region).collect()
}

/// A plate with a round hole, a disc island in the hole, a disc beside the plate and a
/// triangle with a slot hole far off.
fn field() -> Vec<Shape> {
    let triangle = vec![
        Seg::Line {
            start: [30.0, 0.0],
            end: [40.0, 0.0],
        },
        Seg::Line {
            start: [40.0, 0.0],
            end: [30.0, 8.0],
        },
        Seg::Line {
            start: [30.0, 8.0],
            end: [30.0, 0.0],
        },
    ];
    vec![
        Shape {
            loops: vec![rect([0.0, 0.0], [10.0, 10.0]), hole([5.0, 5.0], 3.0)],
        },
        circle_shape([5.0, 5.0], 2.0),
        circle_shape([20.0, 5.0], 4.0),
        Shape {
            loops: vec![triangle],
        },
    ]
}

fn closed_form(shapes: &[Shape], h: f64) -> (f64, f64) {
    shapes.iter().fold((0.0, 0.0), |(v, a), s| {
        let t = solid::extrusion(&s.loops, h).unwrap();
        (v + t.volume(), a + t.area)
    })
}

fn volume_area(b: &Brep, about: Point3) -> (f64, f64) {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(about);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (m.volume, m.area)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// Every edge has two fins of opposite senses, every face is outside in front and solid
/// behind, and there is one solid per region, each in a shell of its own.
fn assert_solids(b: &Brep, n: usize) {
    // The outside region, and a solid region with its own shell for each region, each solid
    // with a shell of its own in the outside.
    assert_eq!(b.regions().len(), 1 + n);
    assert_eq!(b.shells().len(), 2 * n);
    for e in b.edges() {
        let f: Vec<_> = e.fins().collect();
        assert_eq!(f.len(), 2, "{:?}", e.id());
        assert_ne!(f[0].sense, f[1].sense, "{:?}", e.id());
    }
    for face in b.faces() {
        assert!(face.shell(FaceSide::Front).region().is_outside());
        assert!(face.shell(FaceSide::Back).region().is_solid());
    }
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().len(), b.edges().len(), b.vertices().len())
}

#[test]
fn a_prism_of_several_regions_is_the_sum_of_theirs_in_closed_form() {
    let shapes = field();
    for frame in [plain(), tilted()] {
        for span in [[0.0_f64, 2.0], [3.0, -1.5]] {
            let h = (span[1] - span[0]).abs();
            let m = prism(
                &regions(&shapes),
                &frame,
                Span::new(mm(span[0]), mm(span[1])),
                &mut PlainCx::new().cx(&doc()),
            )
            .unwrap();
            assert_solids(&m.body, shapes.len());
            let (v, a) = closed_form(&shapes, h);
            let (gv, ga) = volume_area(&m.body, frame.origin());
            assert!(
                rel(gv, v) < 1e-12 && rel(ga, a) < 1e-12,
                "{gv} {v} {ga} {a}"
            );
            let n: usize = shapes.iter().map(Shape::segments).sum();
            assert_eq!(
                counts(&m.body),
                (2 * shapes.len() + n, 3 * n, 2 * n),
                "faces, edges, vertices"
            );
        }
    }
}

#[test]
fn the_volume_is_the_pins_island_arithmetic() {
    // The pin's island case: a 10 x 10 x 2 plate with a r3 hole and an r2 disc in the hole
    // (the plate's rectangle 10 x 10; the disc's own pi 4 x 2); its two solids.
    let shapes = vec![
        Shape {
            loops: vec![rect([0.0, 0.0], [10.0, 10.0]), hole([5.0, 5.0], 3.0)],
        },
        circle_shape([5.0, 5.0], 2.0),
    ];
    let m = prism(
        &regions(&shapes),
        &plain(),
        Span::new(mm(0.0), mm(2.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let want = (100.0 - 9.0 * PI) * 2.0 + 4.0 * PI * 2.0;
    let (v, _) = volume_area(&m.body, Point3::ORIGIN);
    assert!(rel(v, want) < 1e-12, "{v} {want}");
    assert_eq!(m.body.regions().len(), 3);
}

#[test]
fn each_solid_is_what_extrude_makes_of_its_region() {
    let shapes = field();
    let d = doc();
    let frame = tilted();
    let span = Span::new(mm(-1.0), mm(2.5));
    let all = prism(&regions(&shapes), &frame, span, &mut PlainCx::new().cx(&d)).unwrap();
    assert_eq!(all.faces.solids.len(), shapes.len());
    for (s, solid_faces) in shapes.iter().zip(&all.faces.solids) {
        let one = extrude(&s.region(), &frame, span, &mut PlainCx::new().cx(&d)).unwrap();
        // The same record shape: loops and segments as given, and the caps.
        let shape = |f: &ExtrudeFaces| f.walls.iter().map(Vec::len).collect::<Vec<_>>();
        assert_eq!(shape(solid_faces), shape(&one.faces));
        // Each wall is on the same surface as the lone extrusion's.
        for (w, v) in solid_faces
            .walls
            .iter()
            .flatten()
            .zip(one.faces.walls.iter().flatten())
        {
            let a = all.body.face(*w).unwrap();
            let b = one.body.face(*v).unwrap();
            assert_eq!(a.surface(), b.surface());
        }
        assert_eq!(
            all.body.face(solid_faces.start).unwrap().surface(),
            one.body.face(one.faces.start).unwrap().surface()
        );
    }
}

#[test]
fn one_region_is_the_extrusion_and_the_order_does_not_change_the_body_s_measure() {
    let d = doc();
    let shapes = field();
    let span = Span::new(mm(0.0), mm(3.0));
    let one = prism(
        &regions(&shapes[2..3]),
        &plain(),
        span,
        &mut PlainCx::new().cx(&d),
    )
    .unwrap();
    let lone = extrude(
        &shapes[2].region(),
        &plain(),
        span,
        &mut PlainCx::new().cx(&d),
    )
    .unwrap();
    assert_eq!(counts(&one.body), counts(&lone.body));
    assert_eq!(
        volume_area(&one.body, Point3::ORIGIN),
        volume_area(&lone.body, Point3::ORIGIN)
    );
    let mut flipped = regions(&shapes);
    flipped.reverse();
    let a = prism(
        &regions(&shapes),
        &plain(),
        span,
        &mut PlainCx::new().cx(&d),
    )
    .unwrap();
    let b = prism(&flipped, &plain(), span, &mut PlainCx::new().cx(&d)).unwrap();
    assert_eq!(counts(&a.body), counts(&b.body));
    let (va, aa) = volume_area(&a.body, Point3::ORIGIN);
    let (vb, ab) = volume_area(&b.body, Point3::ORIGIN);
    assert!(rel(va, vb) < 1e-13 && rel(aa, ab) < 1e-13);
}

fn meets(a: &Shape, b: &Shape) -> Option<(usize, usize)> {
    let s = sheet(
        &regions(&[a.clone(), b.clone()]),
        &plain(),
        &mut PlainCx::new().cx(&doc()),
    );
    match s {
        Ok(_) => None,
        Err(MakeError::Unsupported(Unsupported::RegionsMeet { first, second })) => {
            Some((first, second))
        }
        Err(e) => panic!("{e}"),
    }
}

#[test]
fn sheet_regions_that_overlap_touch_or_cross_are_refused_by_index() {
    let a = square([0.0, 0.0], [10.0, 10.0]);
    // The pin's overlap case: a prism unites them (below); a sheet refuses them.
    assert_eq!(meets(&a, &square([5.0, 0.0], [15.0, 10.0])), Some((0, 1)));
    // The pin's touching corner (refused there too), along an edge, and at a vertex on an edge.
    assert_eq!(meets(&a, &square([10.0, 10.0], [20.0, 20.0])), Some((0, 1)));
    assert_eq!(meets(&a, &square([10.0, 2.0], [20.0, 6.0])), Some((0, 1)));
    assert_eq!(meets(&a, &square([10.0, -5.0], [20.0, 5.0])), Some((0, 1)));
    // One inside the other's material, either way round.
    let inner = circle_shape([5.0, 5.0], 2.0);
    assert_eq!(meets(&a, &inner), Some((0, 1)));
    assert_eq!(meets(&inner, &a), Some((0, 1)));
    // The pin's two overlapping circles, and two circles touching at a point.
    assert_eq!(
        meets(
            &circle_shape([0.0, 0.0], 5.0),
            &circle_shape([8.0, 0.0], 5.0)
        ),
        Some((0, 1))
    );
    assert_eq!(
        meets(
            &circle_shape([0.0, 0.0], 5.0),
            &circle_shape([10.0, 0.0], 5.0)
        ),
        Some((0, 1))
    );
    // The first pair, by index, of three.
    let three = [
        square([0.0, 0.0], [1.0, 1.0]),
        square([5.0, 0.0], [6.0, 1.0]),
        square([5.5, 0.5], [7.0, 2.0]),
    ];
    let e = sheet(&regions(&three), &plain(), &mut PlainCx::new().cx(&doc())).unwrap_err();
    assert_eq!(
        e,
        MakeError::Unsupported(Unsupported::RegionsMeet {
            first: 1,
            second: 2
        })
    );
    assert_eq!(e.name(), "regions_meet");
}

#[test]
fn regions_apart_are_kept_beside_and_in_holes() {
    let a = square([0.0, 0.0], [10.0, 10.0]);
    // A gap of a tenth of a millimetre is apart; one a thousandth of the resolution is not.
    assert_eq!(meets(&a, &square([10.1, 0.0], [20.0, 10.0])), None);
    let zone = doc().resolution().zone().mm();
    assert_eq!(
        meets(&a, &square([10.0 + zone / 1000.0, 0.0], [20.0, 10.0])),
        Some((0, 1))
    );
    // In a hole, with room, either order.
    let ring = Shape {
        loops: vec![rect([0.0, 0.0], [10.0, 10.0]), hole([5.0, 5.0], 3.0)],
    };
    let island = circle_shape([5.0, 5.0], 2.0);
    assert_eq!(meets(&ring, &island), None);
    assert_eq!(meets(&island, &ring), None);
    // Touching the hole's wall is still touching.
    assert_eq!(meets(&ring, &circle_shape([5.0, 5.0], 3.0)), Some((0, 1)));
}

/// Many regions, near and far: a grid of discs 3 apart is a sheet of a face each. One disc more
/// that touches the grid's last by its rim, or lies in it, is refused with that pair's
/// indices, wherever it comes in the list; at a gap past the resolution it is apart.
#[test]
fn a_grid_of_regions_meets_only_where_two_do() {
    let n = 20;
    let mut grid: Vec<Shape> = (0..n * n)
        .map(|i| circle_shape([3.0 * f64::from(i % n), 3.0 * f64::from(i / n)], 1.0))
        .collect();
    let last = grid.len() - 1;
    let far = 3.0 * f64::from(n - 1);
    let zone = doc().resolution().zone().mm();
    let built =
        |shapes: &[Shape]| sheet(&regions(shapes), &plain(), &mut PlainCx::new().cx(&doc()));
    assert_eq!(built(&grid).unwrap().body.faces().len(), grid.len());
    // (its centre from the last disc's, and whether the two meet)
    for (off, meets) in [(2.0, true), (0.25, true), (2.0 + 20.0 * zone, false)] {
        let more = circle_shape([far + off, far], if off < 1.0 { 0.5 } else { 1.0 });
        for at in [0, last + 1] {
            grid.insert(at, more.clone());
            let want = if at == 0 {
                (0, last + 1)
            } else {
                (last, last + 1)
            };
            match built(&grid) {
                Ok(made) => {
                    assert!(!meets, "{off} at {at}");
                    assert_eq!(made.body.faces().len(), grid.len());
                }
                Err(MakeError::Unsupported(Unsupported::RegionsMeet { first, second })) => {
                    assert!(meets, "{off} at {at}");
                    assert_eq!((first, second), want);
                }
                Err(e) => panic!("{e}"),
            }
            grid.remove(at);
        }
    }
}

/// Regions that all lie on one another are refused by the first two, without the other pairs
/// (two thousand discs have two million) being looked for.
#[test]
fn regions_all_on_one_another_are_refused_by_the_first_two() {
    let mut discs = vec![circle_shape([0.0, 0.0], 1.0); 2000];
    discs[1] = circle_shape([2.0, 0.0], 1.0);
    let e = sheet(&regions(&discs), &plain(), &mut PlainCx::new().cx(&doc())).unwrap_err();
    let want = Unsupported::RegionsMeet {
        first: 0,
        second: 1,
    };
    assert_eq!(e, MakeError::Unsupported(want));
}

/// A plate 10 by 10 whose triangular hole touches its side in one point, (10, 5).
fn pinched_plate() -> Region {
    let ring = |q: &[[f64; 2]]| -> Vec<Segment> {
        q.iter()
            .zip(q.iter().cycle().skip(1))
            .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
            .collect()
    };
    let plate = ring(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 5.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]);
    let hole = ring(&[[10.0, 5.0], [6.0, 3.0], [6.0, 7.0]]);
    Region::with_pinches(plate, vec![hole], doc().resolution()).unwrap()
}

/// A square 20 away from the pinched plate: the pinch is the plate's own and no meeting of the
/// two, whichever comes first.
#[test]
fn a_region_with_a_pinch_does_not_meet_one_far_off() {
    let (pinched, far) = (pinched_plate(), square([30.0, 0.0], [35.0, 5.0]).region());
    for list in [[pinched.clone(), far.clone()], [far, pinched]] {
        let made = prism(
            &list,
            &plain(),
            Span::new(mm(0.0), mm(2.0)),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_eq!(made.faces.solids.len(), 2);
        let mut cx = PlainCx::new();
        let found = scx_check::check(&made.body, &mut cx.cx(&doc()), scx_check::Scope::Full);
        assert!(found.unwrap().is_clean());
        // (100 - 8 + 25) 2
        let (v, _) = volume_area(&made.body, Point3::ORIGIN);
        assert!(rel(v, 234.0) < 1e-9, "{v}");
    }
}

/// A sheet would hold the pinch as two vertices at one place, so it says where the pinch is
/// instead, for the plate alone and beside another region. The other region alone builds.
#[test]
fn a_sheet_refuses_a_region_with_a_pinch() {
    let (pinched, far) = (pinched_plate(), square([30.0, 0.0], [35.0, 5.0]).region());
    let build = |list: &[Region]| sheet(list, &plain(), &mut PlainCx::new().cx(&doc()));
    let at = Point2::new(10.0, 5.0);
    let want = MakeError::Unsupported(Unsupported::Profile(PlanarError::Pinched { at }));
    for list in [
        vec![pinched.clone()],
        vec![pinched.clone(), far.clone()],
        vec![far.clone(), pinched],
    ] {
        assert_eq!(build(&list).unwrap_err(), want);
    }
    let made = build(&[far]).unwrap();
    let mut cx = PlainCx::new();
    let found = scx_check::check(&made.body, &mut cx.cx(&doc()), scx_check::Scope::Full);
    assert!(found.unwrap().is_clean());
}

#[test]
fn a_prism_refuses_what_extrude_refuses_and_no_regions() {
    let d = doc();
    let span = Span::new(mm(0.0), mm(1.0));
    let e = prism(&[], &plain(), span, &mut PlainCx::new().cx(&d)).unwrap_err();
    assert_eq!(e, MakeError::Refused(Refusal::NoRegions));
    assert_eq!(e.name(), "no_regions");
    let e = sheet(&[], &plain(), &mut PlainCx::new().cx(&d)).unwrap_err();
    assert_eq!(e, MakeError::Refused(Refusal::NoRegions));
    let r = regions(&field());
    for bad in [
        Span::new(mm(0.0), mm(0.0)),
        Span::new(mm(0.0), mm(f64::NAN)),
        Span::new(mm(f64::INFINITY), mm(1.0)),
    ] {
        assert!(matches!(
            prism(&r, &plain(), bad, &mut PlainCx::new().cx(&d)),
            Err(MakeError::Refused(Refusal::Span { .. }))
        ));
    }
    // A region at another resolution, wherever it stands in the list.
    let fine = Document::with_resolution(Resolution::new(mm(1e-6)).unwrap());
    let other = field()[0].region();
    let mixed = [
        other.clone(),
        Shape::region(&circle_shape([50.0, 0.0], 1.0)),
    ];
    let odd = Region::new(mixed_segments(&mixed[1]), vec![], fine.resolution()).unwrap();
    for list in [vec![other.clone(), odd.clone()], vec![odd.clone(), other]] {
        assert!(matches!(
            prism(&list, &plain(), span, &mut PlainCx::new().cx(&d)),
            Err(MakeError::Refused(Refusal::Resolution { .. }))
        ));
        assert!(matches!(
            sheet(&list, &plain(), &mut PlainCx::new().cx(&d)),
            Err(MakeError::Refused(Refusal::Resolution { .. }))
        ));
    }
}

fn mixed_segments(r: &Region) -> Vec<Segment> {
    r.outer().segments().to_vec()
}

#[test]
fn a_sheet_has_a_face_for_each_region_and_the_area_of_their_sum() {
    let shapes = field();
    for frame in [plain(), tilted()] {
        let m = sheet(&regions(&shapes), &frame, &mut PlainCx::new().cx(&doc())).unwrap();
        let b = &m.body;
        let area: f64 = shapes
            .iter()
            .map(|s| solid::profile_area(&s.loops).unwrap())
            .sum();
        let (v, a) = volume_area(b, frame.origin());
        // A sheet's face counts once, so its area is the regions' area; it holds no volume.
        assert!(v.abs() < 1e-12 && rel(a, area) < 1e-12, "{v} {a} {area}");
        let n: usize = shapes.iter().map(Shape::segments).sum();
        assert_eq!(counts(b), (shapes.len(), n, n));
        assert_eq!(m.faces.faces.len(), shapes.len());
        // The outside region alone, a shell for each face with both sides in it.
        assert_eq!(b.regions().len(), 1);
        assert_eq!(b.shells().len(), shapes.len());
        for e in b.edges() {
            assert_eq!(
                e.fins().count(),
                1,
                "a sheet edge is a border: {:?}",
                e.id()
            );
        }
        for (f, region) in m.faces.faces.iter().zip(&shapes) {
            let face = b.face(*f).unwrap();
            assert!(face.shell(FaceSide::Front).region().is_outside());
            assert_eq!(
                face.shell(FaceSide::Front).id(),
                face.shell(FaceSide::Back).id()
            );
            assert_eq!(face.loops().count(), region.loops.len());
        }
    }
}

#[test]
fn a_sheet_s_front_is_the_frame_s_z_side() {
    let frame = tilted();
    let m = sheet(&regions(&field()), &frame, &mut PlainCx::new().cx(&doc())).unwrap();
    for f in &m.faces.faces {
        let scx_surface::Surface::Plane(pl) = m.body.face(*f).unwrap().surface() else {
            panic!("not a plane");
        };
        let (n, z) = (*pl.frame().z(), *frame.z());
        assert!((n - z).length() < 1e-15, "{n:?} {z:?}");
        // The plane passes through the frame's origin.
        assert!(((frame.origin() - pl.frame().origin()).dot(z)).abs() < 1e-9);
    }
}

#[test]
fn a_sheet_of_one_region_matches_a_prism_s_cap() {
    let d = doc();
    let s = Shape {
        loops: vec![rect([0.0, 0.0], [10.0, 10.0]), hole([5.0, 5.0], 3.0)],
    };
    let sh = sheet(&[s.region()], &plain(), &mut PlainCx::new().cx(&d)).unwrap();
    let (_, a) = volume_area(&sh.body, Point3::ORIGIN);
    assert!(rel(a, 100.0 - 9.0 * PI) < 1e-12);
    // 2 loops: 4 + 1 segments; 5 edges, 5 vertices.
    assert_eq!(counts(&sh.body), (1, 5, 5));
}

#[test]
fn prism_faces_record_is_by_region() {
    let shapes = field();
    let m = prism(
        &regions(&shapes),
        &plain(),
        Span::new(mm(0.0), mm(1.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let PrismFaces {
        solids,
        regions: from,
        basis,
    } = &m.faces;
    assert_eq!(basis, &None);
    assert_eq!(
        from,
        &(0..shapes.len()).map(|i| vec![i]).collect::<Vec<_>>()
    );
    for (s, f) in shapes.iter().zip(solids) {
        assert_eq!(f.walls.len(), s.loops.len());
        for (w, l) in f.walls.iter().zip(&s.loops) {
            assert_eq!(w.len(), l.len());
        }
        // Each solid's faces are in the solid region of that region alone.
        let shell = m.body.face(f.start).unwrap().shell(FaceSide::Back).id();
        for id in f.walls.iter().flatten().chain([&f.end]) {
            assert_eq!(m.body.face(*id).unwrap().shell(FaceSide::Back).id(), shell);
        }
    }
    let shells: std::collections::BTreeSet<_> = solids
        .iter()
        .map(|f| m.body.face(f.start).unwrap().shell(FaceSide::Back).id())
        .collect();
    assert_eq!(shells.len(), shapes.len());
}

/// The closed polygon through `pts`.
fn polygon(pts: &[[f64; 2]]) -> Vec<Seg> {
    pts.iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&s, &e)| Seg::Line { start: s, end: e })
        .collect()
}

/// From the pin's `a_step_shorter_than_the_loop_tolerance_keeps_its_loop_whole` and
/// `a_curve_is_a_short_segment_only_where_all_of_it_lies_near_its_start` (#24346): a step of
/// 2e-4 in an edge, and a corner rounded by an arc of radius 2e-5, keep their loop whole, one
/// solid whose volume and area are the closed form's. Here a loop is never split at a point it
/// passes twice, so there is no short run to keep together; segments past the resolution are
/// the region's own.
#[test]
fn a_short_step_or_a_tiny_round_keeps_its_loop_whole() {
    let h = 2e-4;
    let stepped = Shape {
        loops: vec![polygon(&[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, h],
            [60.0, h],
            [60.0, 20.0],
            [0.0, 20.0],
        ])],
    };
    let r = 2e-5;
    let mut round = polygon(&[[r, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0], [0.0, r]]);
    round.pop();
    round.push(Seg::Arc {
        centre: [r, r],
        start: [0.0, r],
        end: [r, 0.0],
        ccw: true,
    });
    let rounded = Shape { loops: vec![round] };
    for (shape, n) in [(stepped, 6), (rounded, 5)] {
        let m = prism(
            &regions(core::slice::from_ref(&shape)),
            &plain(),
            Span::new(mm(0.0), mm(2.0)),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_solids(&m.body, 1);
        assert_eq!(counts(&m.body), (2 + n, 3 * n, 2 * n));
        let (v, a) = closed_form(core::slice::from_ref(&shape), 2.0);
        let (gv, ga) = volume_area(&m.body, Point3::ORIGIN);
        assert!(
            rel(gv, v) < 1e-12 && rel(ga, a) < 1e-12,
            "{gv} {v} {ga} {a}"
        );
    }
}

fn prism_of(shapes: &[Shape], h: f64) -> Result<scx_make::Made<PrismFaces>, MakeError> {
    prism(
        &regions(shapes),
        &plain(),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
}

/// A union of the regions that ends on a spent budget, a set stop or its own fault is of that
/// kind, and not an unsupported input: a caller that goes on past an unsupported input would go
/// on past a stop.
#[test]
fn a_unions_limit_keeps_its_kind() {
    use scx_num::error::ErrorKind;
    use scx_planar::RegionBooleanError as Union;
    let square = |d: f64| {
        let q = [[d, d], [d + 2.0, d], [d + 2.0, d + 2.0], [d, d + 2.0]]
            .map(|[x, y]| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
            .collect();
        Region::new(sides, Vec::new(), doc().resolution()).unwrap()
    };
    let doc = doc();
    let settings = scx_brep::op::Settings::new().with_budget(0);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx =
        scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
    let span = Span::new(mm(0.0), mm(1.0));
    let spent = prism(&[square(0.0), square(1.0)], &plain(), span, &mut cx).unwrap_err();
    assert!(
        matches!(
            spent,
            MakeError::Unsupported(Unsupported::RegionUnion(Union::Exhausted(_)))
        ),
        "{spent:?}"
    );
    assert_eq!(spent.kind(), ErrorKind::Exhausted);
    for (cause, kind) in [
        (Union::Stopped, ErrorKind::Cancelled),
        (Union::Defect, ErrorKind::Defect),
        (Union::Undecided, ErrorKind::Unsupported),
    ] {
        let e = MakeError::Unsupported(Unsupported::RegionUnion(cause));
        assert_eq!(e.kind(), kind, "{e:?}");
    }
}

/// The pin's `compound_planar_extrusion_normalizes_overlap_and_retains_islands`, whole:
/// regions that meet are united in the plane before they are extruded, islands in a hole
/// are kept as solids of their own, and pieces that touch are refused. Judged by closed-form
/// volumes and areas.
#[test]
fn a_prism_unites_regions_that_meet_and_keeps_islands() {
    let a = square([0.0, 0.0], [10.0, 10.0]);
    // Two overlapping rectangles: the union 15 x 10, height 2: 300; area 2 * 150 + 50 * 2.
    let m = prism_of(&[a.clone(), square([5.0, 0.0], [15.0, 10.0])], 2.0).unwrap();
    let (v, ar) = volume_area(&m.body, Point3::ORIGIN);
    assert!(rel(v, 300.0) < 1e-12 && rel(ar, 400.0) < 1e-12, "{v} {ar}");
    assert_eq!(m.faces.regions, vec![vec![0, 1]]);
    assert_eq!(m.faces.solids.len(), 1);
    assert_eq!(m.faces.basis, None);
    // A disc in the plate's material is taken into it: 200.
    let inner = circle_shape([5.0, 5.0], 2.0);
    let m = prism_of(&[a.clone(), inner.clone()], 2.0).unwrap();
    let (v, _) = volume_area(&m.body, Point3::ORIGIN);
    assert!(rel(v, 200.0) < 1e-12, "{v}");
    assert_eq!(m.faces.regions, vec![vec![0, 1]]);
    // A disc in an annulus's hole is an island: two solids, (100 - 9 pi + 4 pi) * 2.
    let ring = Shape {
        loops: vec![rect([0.0, 0.0], [10.0, 10.0]), hole([5.0, 5.0], 3.0)],
    };
    let m = prism_of(&[ring.clone(), inner.clone()], 2.0).unwrap();
    let (v, _) = volume_area(&m.body, Point3::ORIGIN);
    assert!(rel(v, (100.0 - 5.0 * PI) * 2.0) < 1e-12, "{v}");
    assert_eq!(m.faces.solids.len(), 2);
    // ... and with a third region overlapping the ring, still two solids: the ring and the
    // overlap united, the island alone.
    let m = prism_of(&[ring, inner, square([8.0, 0.0], [12.0, 4.0])], 2.0).unwrap();
    let (v, _) = volume_area(&m.body, Point3::ORIGIN);
    assert!(rel(v, (100.0 - 5.0 * PI + 8.0) * 2.0) < 1e-12, "{v}");
    let mut from = m.faces.regions.clone();
    from.sort();
    assert_eq!(from, vec![vec![0, 2], vec![1]]);
    // Two squares sharing an edge unite to one: 20 x 10 ... here 2 x 1 at height 1.
    let m = prism_of(
        &[
            square([0.0, 0.0], [1.0, 1.0]),
            square([1.0, 0.0], [2.0, 1.0]),
        ],
        1.0,
    )
    .unwrap();
    let (v, ar) = volume_area(&m.body, Point3::ORIGIN);
    assert!(rel(v, 2.0) < 1e-12 && rel(ar, 10.0) < 1e-12, "{v} {ar}");
    assert_eq!(m.faces.solids.len(), 1);
}

/// The pin's touching corner: the union keeps two pieces that touch, which one solid each
/// would share at a vertex. Refused, naming the input regions; an overlapping third region
/// changes nothing. The pin's two circles touching at a point are refused too.
#[test]
fn a_prism_refuses_pieces_that_touch_after_the_union() {
    let touch = |shapes: &[Shape]| match prism_of(shapes, 2.0) {
        Err(MakeError::Unsupported(Unsupported::RegionsTouch { first, second })) => {
            Some((first.min(second), first.max(second)))
        }
        other => panic!("{:?}", other.map(|m| m.faces.regions)),
    };
    let a = square([0.0, 0.0], [10.0, 10.0]);
    assert_eq!(
        touch(&[a.clone(), square([10.0, 10.0], [20.0, 20.0])]),
        Some((0, 1))
    );
    // Two circles tangent at a point touch as the squares do. The pin refuses it too (`is_err`).
    assert_eq!(
        touch(&[
            circle_shape([0.0, 0.0], 5.0),
            circle_shape([10.0, 0.0], 5.0)
        ]),
        Some((0, 1))
    );
    // An overlapping third region joins the first; the corner touch remains.
    assert_eq!(
        touch(&[
            a,
            square([10.0, 10.0], [20.0, 20.0]),
            square([-5.0, 0.0], [5.0, 5.0]),
        ]),
        Some((0, 1))
    );
    let e = prism_of(
        &[
            square([0.0, 0.0], [1.0, 1.0]),
            square([1.0, 1.0], [2.0, 2.0]),
        ],
        1.0,
    )
    .unwrap_err();
    assert_eq!(e.name(), "regions_touch");
}

/// A short grant for the union of two squares that overlap is exhausted. The union of a narrow tip
/// with the region it ends beside is not decided, and that is unsupported whatever the budget.
#[test]
fn a_budget_spent_in_the_union_of_a_prisms_regions_is_told_as_itself() {
    let kind = |shapes: &[Shape], limit: u64| {
        let span = Span::new(mm(0.0), mm(1.0));
        let (frame, mut cx) = (plain(), PlainCx::with_budget(limit));
        let e = prism(&regions(shapes), &frame, span, &mut cx.cx(&doc())).unwrap_err();
        assert_eq!(e.name(), "region_union", "{e:?}");
        e.kind()
    };
    let squares = [0.0, 1.0].map(|at| square([at, at], [at + 2.0, at + 2.0]));
    assert_eq!(kind(&squares, 0), ErrorKind::Exhausted);
    // A tip 1.5e-5 past a side of the other region: where it stands is undecided at the resolution,
    // as in scx-planar's `a_tip_past_a_line_under_twice_the_zone_is_cut_at_the_finer_band`.
    let e = 1.5e-5;
    let pts = [
        [e - 6.0, -3.0],
        [e, 0.0],
        [e - 6.0, 3.0],
        [e - 10.0, 3.0],
        [e - 10.0, -3.0],
    ];
    let side = |i: usize| Seg::Line {
        start: pts[i],
        end: pts[(i + 1) % 5],
    };
    let tip = Shape {
        loops: vec![(0..5).map(side).collect()],
    };
    let beside = [tip, square([0.0, -100.0], [100.0, 100.0])];
    assert_eq!(kind(&beside, u64::MAX), ErrorKind::Unsupported);
}
