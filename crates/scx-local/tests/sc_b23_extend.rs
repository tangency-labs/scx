// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel `surface_extend.rs` and `surfaces.rs` extension tests (PF3018, batch B23),
//! restated on [`extend_sheet`] and [`mate_sheet_edge`] (SolidCraft's `extend_surface` by a
//! distance and up to a plane), with [`stop_at_bodies`] for its extension up to a whole body,
//! and the mutual trim of two sheets that first have to meet (`surface_trim.rs`) on
//! [`extend_sheet`] and [`trim`]. SolidCraft's picks are points; here they are the edges
//! through those points. Every expected value is a closed form (a rectangle's or a cylinder
//! strip's area, a box), never a number read from SolidCraft.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used,
    clippy::indexing_slicing
)]

use crate::common;

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use common::{class, doc, edge_through, mm, plain, rel, total_area, with_cx};
use scx_boolean::stop::{Reach, Start, Stop, stop_at_bodies};
use scx_boolean::trim;
use scx_brep::op::{Done, PlainCx};
use scx_brep::{Brep, EdgeId};
use scx_check::Class;
use scx_local::{
    Continuation, ExtendRefusal, Extended, Holes, LocalError, LocalRefusal, Untrim, extend_sheet,
    mate_sheet_edge, untrim,
};
use scx_make::{Bound, Span, extrude_sheet, face, sheet};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::{Plane, Surface};

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

/// The one-face sheet of the rectangle `[x0, x1] x [y0, y1]` in `frame`'s x, y plane.
fn rect_in(frame: &Frame, x0: f64, y0: f64, x1: f64, y1: f64) -> Brep {
    let r = Region::new(
        polygon(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]]),
        vec![],
        doc().resolution(),
    )
    .unwrap();
    sheet(&[r], frame, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// SolidCraft's `square()`: the sheet 0..10 x 0..10 in z = 0.
fn square() -> Brep {
    rect_in(&plain(), 0.0, 0.0, 10.0, 10.0)
}

/// `chain` in the plane z = 0, extruded along z from `z0` to `z1` (SolidCraft's
/// `extrude_sheet(&Plane::XY, ..)`).
fn walls(chain: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let profile = Polycurve::new(chain, doc().resolution()).unwrap();
    extrude_sheet(
        &profile,
        &plain(),
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// SolidCraft's `cylinder_strip(pi/2)`: the quarter cylinder of radius 10 about z, from the x
/// axis to the y axis, heights 0..20 (area 100 pi), the arc extruded.
fn cylinder_strip() -> Brep {
    let arc = Segment::arc(p2(0.0, 0.0), p2(10.0, 0.0), p2(0.0, 10.0), Sense::Forward);
    walls(vec![arc], 0.0, 20.0)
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

fn run(b: &Brep, edges: &[EdgeId], d: f64) -> Result<Done<Extended>, LocalError> {
    with_cx(|cx| extend_sheet(b, edges, mm(d), Continuation::Natural, cx))
}

fn natural(b: &Brep, through: &[[f64; 3]], d: f64) -> Brep {
    let edges: Vec<EdgeId> = through.iter().map(|&p| edge_through(b, p)).collect();
    run(b, &edges, d)
        .unwrap_or_else(|e| panic!("{through:?}: {e}"))
        .body
}

fn mated(b: &Brep, through: [f64; 3], s: &Surface) -> Result<Done<Extended>, LocalError> {
    let e = edge_through(b, through);
    with_cx(|cx| mate_sheet_edge(b, e, s, cx))
}

/// The box of the vertices, `[x0, y0, z0, x1, y1, z1]`.
fn vbox(b: &Brep) -> [f64; 6] {
    let mut out = [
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
            out[i] = out[i].min(c);
            out[i + 3] = out[i + 3].max(c);
        }
    }
    out
}

fn counts(b: &Brep) -> (usize, usize) {
    (b.faces().count(), b.edges().count())
}

fn refusal(e: LocalError) -> ExtendRefusal {
    match e {
        LocalError::Refused(LocalRefusal::Extend(r)) => r,
        other => panic!("not an extend refusal: {other:?}"),
    }
}

/// SolidCraft's `faces_apart_extend_without_taking_each_other_in`
/// (`crates/kernel-solidcore/src/surface_extend.rs`): two faces of one sheet in the plane
/// y = 0, x 1.5..10 and -10..-1.5 by z 1.5..10, 3 apart (144.5). The first face's two corner
/// edges grown 1.5 (it is 10 x 10: 100 + 72.25), then the second's (200); each corner extended
/// lands on x = 0 where the other reaches too, and they stay two faces of four edges each. The
/// one edge that reaches the other face leaves two faces as well.
#[test]
fn faces_apart_extend_without_taking_each_other_in() {
    // The frame's x along x and its y along z: its plane is y = 0.
    let xz = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let regions = [
        Region::new(
            polygon(&[[1.5, 1.5], [10.0, 1.5], [10.0, 10.0], [1.5, 10.0]]),
            vec![],
            doc().resolution(),
        )
        .unwrap(),
        Region::new(
            polygon(&[[-10.0, 1.5], [-1.5, 1.5], [-1.5, 10.0], [-10.0, 10.0]]),
            vec![],
            doc().resolution(),
        )
        .unwrap(),
    ];
    let two = sheet(&regions, &xz, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    assert!(rel(total_area(&two), 144.5) < 1e-12, "{}", total_area(&two));
    let first = natural(&two, &[[1.5, 0.0, 5.0], [5.0, 0.0, 1.5]], 1.5);
    assert!(
        rel(total_area(&first), 172.25) < 1e-12,
        "{}",
        total_area(&first)
    );
    assert_eq!(counts(&first), (2, 8));
    let both = natural(&first, &[[-1.5, 0.0, 5.0], [-5.0, 0.0, 1.5]], 1.5);
    assert!(
        rel(total_area(&both), 200.0) < 1e-12,
        "{}",
        total_area(&both)
    );
    assert_eq!(counts(&both), (2, 8));
    assert_eq!(class(&both), Class::Sheet);
    let inner = natural(&first, &[[-1.5, 0.0, 5.0]], 1.5);
    assert_eq!(counts(&inner), (2, 8));
    assert!(rel(total_area(&inner), 172.25 + 8.5 * 1.5) < 1e-12);
}

/// SolidCraft's `a_planar_extension_is_unchanged` (`surface_extend.rs`): the square's edge
/// x = 10 grown 5 is the 15 x 10 (150, four edges); up to the plane x = 15 it is the same 15 x
/// 10 with its lengthened sides one edge each; up to x = 17, 170 reaching x = 17. (SolidCraft
/// compares its old planar route with its general one; scx has one route.)
#[test]
fn a_planar_extension_is_unchanged() {
    let s = square();
    let by = natural(&s, &[[10.0, 5.0, 0.0]], 5.0);
    assert!(rel(total_area(&by), 150.0) < 1e-12);
    assert_eq!(counts(&by), (1, 4));
    let up = mated(
        &s,
        [10.0, 5.0, 0.0],
        &plane([15.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
    )
    .unwrap()
    .body;
    assert!(rel(total_area(&up), 150.0) < 1e-12, "{}", total_area(&up));
    assert_eq!(counts(&up), (1, 4));
    assert_eq!(vbox(&up), vbox(&by));
    let up = mated(
        &s,
        [10.0, 5.0, 0.0],
        &plane([17.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
    )
    .unwrap()
    .body;
    assert!(rel(total_area(&up), 170.0) < 1e-12, "{}", total_area(&up));
    assert!((vbox(&up)[3] - 17.0).abs() < 1e-9, "{:?}", vbox(&up));
}

/// SolidCraft's `extend_a_planar_surface` (`crates/kernel-solidcore/src/surfaces.rs`): the
/// square's edge x = 10 out 5 is 150; with the edge y = 10 too the two meet at the corner,
/// 15 x 15 = 225; a negative distance is refused.
#[test]
fn extend_a_planar_surface() {
    let s = square();
    assert!(rel(total_area(&natural(&s, &[[10.0, 5.0, 0.0]], 5.0)), 150.0) < 1e-12);
    let two = natural(&s, &[[10.0, 5.0, 0.0], [5.0, 10.0, 0.0]], 5.0);
    assert!(rel(total_area(&two), 225.0) < 1e-12, "{}", total_area(&two));
    let e = edge_through(&s, [10.0, 5.0, 0.0]);
    assert_eq!(
        refusal(run(&s, &[e], -1.0).unwrap_err()),
        ExtendRefusal::NotPositive
    );
}

/// The top arc of [`cylinder_strip`] and its straight side at angle pi/2.
const TOP: [f64; 3] = [7.071_067_811_865_475, 7.071_067_811_865_475, 20.0];
const SIDE: [f64; 3] = [0.0, 10.0, 10.0];

/// SolidCraft's `a_cylinder_strip_extended_along_its_axis_and_around` (`surface_extend.rs`):
/// the quarter cylinder (radius 10, heights 0..20) grown 5 along its axis, 10 (pi/2) 25; 5
/// round its circumference (5 mm of arc, the side at angle pi/2 + 1/2, x = -10 sin 1/2),
/// 10 (pi/2 + 1/2) 20; both, meeting at the box's corner, 10 (pi/2 + 1/2) 25; up to the plane
/// z = 30, 10 (pi/2) 30. Each stays one cylindrical face of four edges, its face the one it
/// was (replaced, not made).
#[test]
fn a_cylinder_strip_extended_along_its_axis_and_around() {
    let c = cylinder_strip();
    assert!(rel(total_area(&c), 100.0 * PI) < 1e-12);
    let cylinder = |b: &Brep| {
        b.faces().count() == 1
            && b.faces()
                .all(|f| matches!(f.surface(), Surface::Cylinder(_)))
    };
    let up = run(&c, &[edge_through(&c, TOP)], 5.0).unwrap();
    let want = 10.0 * FRAC_PI_2 * 25.0;
    assert!(
        rel(total_area(&up.body), want) < 1e-12,
        "{}",
        total_area(&up.body)
    );
    assert!((vbox(&up.body)[5] - 25.0).abs() < 1e-9);
    assert!(cylinder(&up.body) && counts(&up.body) == (1, 4));
    let f = c.faces().next().unwrap().id();
    assert!(up.changes.faces.created.is_empty() && up.changes.faces.removed.is_empty());
    assert!(up.body.face(f).is_some(), "the face keeps its id");

    let round = natural(&c, &[SIDE], 5.0);
    let want = 10.0 * (FRAC_PI_2 + 0.5) * 20.0;
    assert!(
        rel(total_area(&round), want) < 1e-12,
        "{}",
        total_area(&round)
    );
    assert!(cylinder(&round) && counts(&round) == (1, 4));
    assert!(
        (vbox(&round)[0] + 10.0 * fmath::sin(0.5)).abs() < 1e-9,
        "{:?}",
        vbox(&round)
    );

    let both = natural(&c, &[TOP, SIDE], 5.0);
    let want = 10.0 * (FRAC_PI_2 + 0.5) * 25.0;
    assert!(
        rel(total_area(&both), want) < 1e-12,
        "{}",
        total_area(&both)
    );

    let to = mated(&c, TOP, &plane([0.0, 0.0, 30.0], [0.0, 0.0, 1.0]))
        .unwrap()
        .body;
    let want = 10.0 * FRAC_PI_2 * 30.0;
    assert!(rel(total_area(&to), want) < 1e-12, "{}", total_area(&to));
    assert!((vbox(&to)[5] - 30.0).abs() < 1e-9);
}

/// The same quarter strip as one rational B-spline face: the arc from (10, 0) to (0, 10)
/// (controls (10, 0), (10, 10), (0, 10), weights 1, 1/sqrt 2, 1) in u, heights 0..20 in v
/// (SolidCraft's `cylinder_strip` swept as a B-spline sheet).
fn rational_strip() -> Brep {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        3,
        2,
        vec![
            [10.0, 0.0, 0.0],
            [10.0, 0.0, 20.0],
            [10.0, 10.0, 0.0],
            [10.0, 10.0, 20.0],
            [0.0, 10.0, 0.0],
            [0.0, 10.0, 20.0],
        ],
    )
    .unwrap();
    let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(ku, kv, net, Some(weights)).unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// SolidCraft's `an_extruded_cylinder_strip_continues_on_its_cylinder` (`surface_extend.rs`):
/// the strip as a rational B-spline face ([`rational_strip`]): its end spans continue as
/// themselves, so grown 5 up it is 10 (pi/2) 25 and grown 5 round (5 of arc), 10 (pi/2 + 1/2)
/// 20, every corner still at radius 10.
#[test]
fn an_extruded_cylinder_strip_continues_on_its_cylinder() {
    let sheet = rational_strip();
    assert!(
        sheet
            .faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    assert!(rel(total_area(&sheet), 100.0 * PI) < 1e-9);
    let on_cylinder = |b: &Brep| {
        b.vertices().all(|v| {
            let q = v.point();
            (fmath::hypot(q.x, q.y) - 10.0).abs() < 1e-9
        })
    };
    let up = natural(&sheet, &[TOP], 5.0);
    let want = 10.0 * FRAC_PI_2 * 25.0;
    assert!(
        rel(total_area(&up), want) < 1e-9,
        "{} vs {want}",
        total_area(&up)
    );
    assert!((vbox(&up)[5] - 25.0).abs() < 1e-9 && on_cylinder(&up));
    let round = natural(&sheet, &[SIDE], 5.0);
    let want = 10.0 * (FRAC_PI_2 + 0.5) * 20.0;
    assert!(
        rel(total_area(&round), want) < 1e-9,
        "{} vs {want}",
        total_area(&round)
    );
    assert!(on_cylinder(&round), "{:?}", vbox(&round));
}

/// SolidCraft's saddle (`extended_back_to_the_surfaces_bounds`): the bilinear patch
/// z = x y / 10 over 0..10 x 0..10, `x = 10 u`, `y = 10 v`.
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

/// SolidCraft's `extended_back_to_the_surfaces_bounds` (`surface_extend.rs`, natural "back to
/// the bounds", which is the face untrimmed to its surface's box): the saddle's half x 0..5
/// goes back to the whole patch, x and z up to 10. A face already its surface's whole box has
/// nothing to restore: its outer loop is put back as it was. (The second half, the half
/// cylinder trimmed by a slanted plane restored to 150 pi, is `tp_kernel_untrim`'s
/// `a_cylinder_face_cut_aslant_is_restored_to_its_span`.)
#[test]
fn extended_back_to_the_surfaces_bounds() {
    let half = Region::new(
        polygon(&[[0.0, 0.0], [0.5, 0.0], [0.5, 1.0], [0.0, 1.0]]),
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let m = face(
        &saddle(),
        &Bound::Region(half),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert!((vbox(&m.body)[3] - 5.0).abs() < 1e-9);
    let whole = with_cx(|cx| untrim(&m.body, m.faces, Untrim::Outer { holes: Holes::All }, cx))
        .unwrap()
        .done
        .body;
    let bb = vbox(&whole);
    assert!(
        bb[..3].iter().all(|c| c.abs() < 1e-9)
            && (bb[3] - 10.0).abs() < 1e-9
            && (bb[4] - 10.0).abs() < 1e-9
            && (bb[5] - 10.0).abs() < 1e-9,
        "{bb:?}"
    );
    assert_eq!(counts(&whole), (1, 4));
    let again = with_cx(|cx| untrim(&whole, m.faces, Untrim::Outer { holes: Holes::All }, cx))
        .unwrap()
        .done
        .body;
    assert_eq!(vbox(&again), bb);
    assert!(rel(total_area(&again), total_area(&whole)) < 1e-12);
}

/// Three cubic spans of a spline meeting tangent, extruded 0..20 along z: a sheet of three
/// faces (SolidCraft's `spline_spans`, #3830).
fn spline_spans() -> Brep {
    let c = |a: [f64; 2], b: [f64; 2], d: [f64; 2], e: [f64; 2]| {
        Segment::cubic(
            p2(a[0], a[1]),
            p2(b[0], b[1]),
            p2(d[0], d[1]),
            p2(e[0], e[1]),
        )
    };
    walls(
        vec![
            c([0.0, 0.0], [5.0, 0.0], [10.0, 5.0], [15.0, 5.0]),
            c([15.0, 5.0], [20.0, 5.0], [25.0, 0.0], [30.0, 0.0]),
            c([30.0, 0.0], [35.0, 0.0], [40.0, 5.0], [45.0, 5.0]),
        ],
        0.0,
        20.0,
    )
}

/// SolidCraft's `a_sheet_of_tangent_faces_grows_face_by_face` (`surface_extend.rs`, #3830):
/// the end generator (x = 45) grown 10, the last span continued as itself: 10 x 20 more, past
/// x = 50, the faces and edges as many as before; the middle span's top edge grown 5 takes its
/// tangent neighbours with it: the whole spline 25 tall, the area 25/20 of the sheet's.
#[test]
#[ignore = "PF3217: extend_sheet refuses tangent NURBS faces that are not pieces of one surface (NotPieces)"]
fn a_sheet_of_tangent_faces_grows_face_by_face() {
    let s = spline_spans();
    assert_eq!(s.faces().count(), 3);
    let base = total_area(&s);
    let end = natural(&s, &[[45.0, 5.0, 10.0]], 10.0);
    assert!(
        rel(total_area(&end), base + 200.0) < 1e-9,
        "{} vs {}",
        total_area(&end),
        base + 200.0
    );
    assert_eq!(counts(&end), counts(&s));
    assert!(vbox(&end)[3] > 50.0, "{:?}", vbox(&end));
    let up = natural(&s, &[[22.5, 2.5, 20.0]], 5.0);
    assert!(
        rel(total_area(&up), base * 1.25) < 1e-9,
        "{} vs {}",
        total_area(&up),
        base * 1.25
    );
    assert_eq!(counts(&up), counts(&s));
    assert!((vbox(&up)[5] - 25.0).abs() < 1e-9);
}

/// SolidCraft's `a_crease_grows_only_when_both_edges_are_picked` (`surface_extend.rs`): an L of
/// two planes (x 0..10 on y = 0, then y 0..10 on x = 10, 20 tall), both top edges grown 5: 25
/// x 20 = 500, the counts kept. SolidCraft refuses one top edge alone ("it would run past the
/// other wall"); scx raises the whole top from either edge, the seam running on (its design,
/// `extend.rs`'s `an_l_of_walls_rises_whole`), the same 500.
#[test]
fn a_crease_grows_only_when_both_edges_are_picked() {
    let s = walls(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 10.0]),
        ],
        0.0,
        20.0,
    );
    assert_eq!(s.faces().count(), 2);
    let both = natural(&s, &[[5.0, 0.0, 20.0], [10.0, 5.0, 20.0]], 5.0);
    assert!(
        rel(total_area(&both), 500.0) < 1e-12,
        "{}",
        total_area(&both)
    );
    assert_eq!(counts(&both), counts(&s));
    let one = natural(&s, &[[5.0, 0.0, 20.0]], 5.0);
    assert!(rel(total_area(&one), 500.0) < 1e-12, "{}", total_area(&one));
    assert_eq!(counts(&one), counts(&s));
}

/// The walls of `points` (a chain in z = 0) from z -5 to 5.
fn upright(points: &[[f64; 2]]) -> Brep {
    let chain = points.windows(2).map(|w| line(w[0], w[1])).collect();
    walls(chain, -5.0, 5.0)
}

/// SolidCraft's `extends_up_to_every_face_of_a_whole_body` (`surface_extend.rs`): its natural
/// extension up to a whole body is the extension run on and cut where it first meets the body
/// (SolidCraft's `stop_extension`; here [`extend_sheet`] then [`stop_at_bodies`] with
/// [`Reach::Extension`]). The square grown in x under a stair of two risers, x = 15 for y < 5
/// and x = 18 for y > 5, stops on each: 5 15 + 5 18 = 165, from x = 0 to 18. A wall at x = 1000
/// (past 50 times the sheet's size) is reached too: 10 x 1000. A wall over half the edge
/// leaves part of the extension that never meets it ([`Stop::Clear`]); a wall through the
/// square itself is refused.
#[test]
fn extends_up_to_every_face_of_a_whole_body() {
    let s = square();
    let long = natural(&s, &[[10.0, 5.0, 0.0]], 1100.0);
    let start = [edge_through(&long, [0.0, 5.0, 0.0])];
    let to = |body: &Brep| {
        with_cx(|cx| {
            stop_at_bodies(
                &long,
                Start {
                    edges: &start,
                    along: Vec3::new(1.0, 0.0, 0.0),
                },
                Reach::Extension { original: &s },
                &[body],
                cx,
            )
        })
    };
    let stopped = |r| match r {
        Ok(Stop::Stopped(done)) => done.body,
        other => panic!("not stopped: {other:?}"),
    };
    let stair = upright(&[[15.0, -1.0], [15.0, 5.0], [18.0, 5.0], [18.0, 11.0]]);
    let out = stopped(to(&stair));
    assert!(rel(total_area(&out), 165.0) < 1e-12, "{}", total_area(&out));
    let bb = vbox(&out);
    assert!(bb[0].abs() < 1e-9 && (bb[3] - 18.0).abs() < 1e-9, "{bb:?}");
    let distant = upright(&[[1000.0, -1.0], [1000.0, 11.0]]);
    let out = stopped(to(&distant));
    assert!(
        rel(total_area(&out), 10_000.0) < 1e-12,
        "{}",
        total_area(&out)
    );
    let half = upright(&[[15.0, -1.0], [15.0, 5.0]]);
    assert!(matches!(to(&half), Ok(Stop::Clear { .. })));
    let through = upright(&[[5.0, -1.0], [5.0, 11.0]]);
    assert!(to(&through).is_err());
}

/// SolidCraft's `hostile_requests_are_refused` (`surface_extend.rs`), the kernel's part: a
/// distance of 0, negative, NaN or infinite, no edge, and a solid's edge (between two faces)
/// are refused; up to a plane behind the edge (x = -5, past the sheet's far side) the
/// neighbours run back past each other, refused. SolidCraft's other checks are of its picks
/// (points not finite, too many, on no edge) and of its 1e6 mm distance cap and mode table:
/// scx takes edges and has no such cap; scx also grows a hole's edge (`extend.rs`'s
/// `circles_grow_and_holes_shrink`), which SolidCraft refuses.
#[test]
fn hostile_requests_are_refused() {
    let s = square();
    let e = edge_through(&s, [10.0, 5.0, 0.0]);
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            refusal(run(&s, &[e], d).unwrap_err()),
            ExtendRefusal::NotPositive,
            "{d}"
        );
    }
    assert_eq!(
        refusal(run(&s, &[], 1.0).unwrap_err()),
        ExtendRefusal::NoEdges
    );
    let b = scx_make::block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let top = edge_through(&b, [10.0, 5.0, 10.0]);
    assert_eq!(
        refusal(run(&b, &[top], 1.0).unwrap_err()),
        ExtendRefusal::NotBoundary(top)
    );
    assert!(
        mated(
            &s,
            [10.0, 5.0, 0.0],
            &plane([-5.0, 0.0, 0.0], [1.0, 0.0, 0.0])
        )
        .is_err()
    );
}

/// SolidCraft's `a_short_sheet_is_extended_to_meet` (`surface_trim.rs`): the sheet on x = 0
/// (y 0..10, z 3..10) stops 3 short of the sheet on z = 0 (x -10..10, y 0..10), so a trim of
/// one by the other cuts nothing and is refused. Its edge z = 3 grown 5 (to z = -2, past the
/// other: SolidCraft's extension to meet), each trims the other: the flat sheet to its x > 0
/// half and the grown one to its z > 0 part, 100 each; the two stitch into the L of two faces
/// sharing one edge, 200.
#[test]
fn a_short_sheet_is_extended_to_meet() {
    let a = rect_in(&plain(), -10.0, 0.0, 10.0, 10.0);
    // x along y, y along z: the plane x = 0.
    let yz = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let b = rect_in(&yz, 0.0, 3.0, 10.0, 10.0);
    let (ka, kb) = ([Point3::new(5.0, 5.0, 0.0)], [Point3::new(0.0, 5.0, 5.0)]);
    assert!(with_cx(|cx| trim(&a, &b, &ka, cx)).is_err());
    assert!(with_cx(|cx| trim(&b, &a, &kb, cx)).is_err());
    let long = natural(&b, &[[0.0, 5.0, 3.0]], 5.0);
    assert!(
        rel(total_area(&long), 120.0) < 1e-12,
        "{}",
        total_area(&long)
    );
    let ta = with_cx(|cx| trim(&a, &long, &ka, cx)).unwrap().body;
    let tb = with_cx(|cx| trim(&long, &a, &kb, cx)).unwrap().body;
    assert!(rel(total_area(&ta), 100.0) < 1e-12, "{}", total_area(&ta));
    assert!(rel(total_area(&tb), 100.0) < 1e-12, "{}", total_area(&tb));
    let l = with_cx(|cx| scx_stitch::stitch(&[&ta, &tb], scx_stitch::Want::Sheets, cx))
        .unwrap()
        .done
        .body;
    assert_eq!(counts(&l), (2, 7));
    assert!(rel(total_area(&l), 200.0) < 1e-12);
    assert_eq!(class(&l), Class::Sheet);
}

/// SolidCraft's `crossing_sheets_trim_each_other_into_an_l` (`surface_trim.rs`): two 20 x 10
/// sheets crossing at right angles (z = 0 and x = 0, both y 0..10) trimmed by each other, each
/// keeping its x > 0 / z > 0 half (100 each), stitched: an L of two faces sharing their edge,
/// 200, a sheet in the box x 0..10, z 0..10.
#[test]
fn crossing_sheets_trim_each_other_into_an_l() {
    let a = rect_in(&plain(), -10.0, 0.0, 10.0, 10.0);
    let yz = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let b = rect_in(&yz, 0.0, -10.0, 10.0, 10.0);
    let ta = with_cx(|cx| trim(&a, &b, &[Point3::new(5.0, 5.0, 0.0)], cx))
        .unwrap()
        .body;
    let tb = with_cx(|cx| trim(&b, &a, &[Point3::new(0.0, 5.0, 5.0)], cx))
        .unwrap()
        .body;
    assert!(rel(total_area(&ta), 100.0) < 1e-12 && rel(total_area(&tb), 100.0) < 1e-12);
    let l = with_cx(|cx| scx_stitch::stitch(&[&ta, &tb], scx_stitch::Want::Sheets, cx))
        .unwrap()
        .done
        .body;
    assert_eq!(counts(&l), (2, 7), "one shared edge");
    assert!(rel(total_area(&l), 200.0) < 1e-12);
    assert_eq!(class(&l), Class::Sheet);
    let bb = vbox(&l);
    assert!(
        bb[0].abs() < 1e-9
            && bb[2].abs() < 1e-9
            && (bb[3] - 10.0).abs() < 1e-9
            && (bb[5] - 10.0).abs() < 1e-9,
        "{bb:?}"
    );
}
