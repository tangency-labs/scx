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
use scx_local::{Holes, LocalError, LocalRefusal, LoopId, Untrim, Untrimmed, remove_faces, untrim};
use scx_make::{Bound, Span, extrude, face};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::{Cone, Cylinder, Plane, Surface};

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
