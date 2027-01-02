// Written for solidcorex. Apache-2.0.
//! A ring or a ball whose one face is cut in pieces, every piece moved out together (issue #1252): the pieces
//! go by one surface, so the edges between them stay on it. The direct move gives what the offset gives,
//! whose volume is the whole ring's or ball's.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_base::error::ErrorKind;
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, UseGeom};
use scx_curve::{AngleAxis, AngleLine2, Chart, ChartKind, Curve2};
use scx_local::Motion;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::powi;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_offset::{Join, direct, offset_faces};
use scx_surface::{Plane, Surface, UvMap};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let mut p = PlainCx::new();
    f(&mut p.cx(&d))
}

fn all(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// Every face of `b` cut by the plane through the origin square to `n`.
fn split(b: &Brep, n: Vec3) -> Brep {
    split_at(b, Point3::ORIGIN, n)
}

/// Every face of `b` cut by the plane through `at` square to `n`.
fn split_at(b: &Brep, at: Point3, n: Vec3) -> Brep {
    let x = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let s = Surface::Plane(Plane::new(Frame::new(at, n, x).unwrap()));
    run(|cx| split_faces(b, &all(b), &[Tool::Surface(&s)], cx))
        .unwrap()
        .body
}

/// `b` passes the full check, has the faces of `was` and the volume `want`.
fn is(b: &Brep, was: &Brep, want: f64, name: &str) {
    let checked = run(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(checked.list.is_empty(), "{name}: {:?}", checked.list);
    whole(b, was, want, name);
}

/// `b` has the faces of `was` and the volume `want`.
fn whole(b: &Brep, was: &Brep, want: f64, name: &str) {
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let v = scx_mass::volume(b, acc, &mut scratch, &mut budget, &Stop::new());
    let v = v.unwrap().value;
    assert!((v - want).abs() < 1e-5, "{name}: {v} not {want}");
    assert_eq!(all(b), all(was), "{name}");
}

/// Every face of `b` moved out by `by`, by the offset and by the direct move, to the volume `want`.
fn moved(b: &Brep, by: f64, want: f64, name: &str) {
    for promoted in [true, false] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            moved_in(b, by, want, (promoted, proofs), name);
        }
    }
}

/// [`moved`] with nets read as what they are or not, and in one proof mode.
fn moved_in(b: &Brep, by: f64, want: f64, (promoted, proofs): (bool, Proofs), name: &str) {
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promoted);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let name = format!("{name} by {by}, promoted {promoted}, {proofs:?}");
    let asks: Vec<_> = all(b).into_iter().map(|f| (f, mm(by))).collect();
    let offset = offset_faces(b, &asks, Join::Extend, cx);
    let offset = offset.unwrap_or_else(|e| panic!("offset {name}: {e:?}"));
    is(&offset.body, b, want, &format!("offset {name}"));
    let moved = direct::move_faces(b, &all(b), Motion::Offset(mm(by)), cx);
    let moved = moved.unwrap_or_else(|e| panic!("move {name}: {e:?}"));
    // the same way as the offset's, whose body is checked
    whole(&moved.body, b, want, &format!("move {name}"));
}

fn ring() -> Brep {
    run(|cx| scx_make::torus(&Frame::WORLD, mm(10.), mm(3.), cx))
        .unwrap()
        .body
}

/// The volume of a ring of tube radius `r` about a circle of radius 10 (Pappus).
fn of_ring(r: f64) -> f64 {
    2. * PI * PI * 10. * r * r
}

/// The tube cut across, its seam on the cut and beside it, and the ring cut round its middle.
#[test]
fn a_ring_in_pieces_is_moved_as_the_whole_ring() {
    let ring = ring();
    let turned = Vec3::new(0.8, 0.6, 0.);
    for (n, name) in [
        (Vec3::X, "across"),
        (Vec3::Y, "along the seam"),
        (turned, "turned"),
        (Vec3::Z, "round"),
    ] {
        let b = split(&ring, n);
        assert!(b.faces().len() > 1, "{name}");
        for by in [0.5, -0.5] {
            moved(&b, by, of_ring(3. + by), name);
        }
    }
}

/// The ring turned about its axis by `a`, its seam with it.
fn turned_ring(a: f64) -> Brep {
    let x = Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
    run(|cx| scx_make::torus(&frame, mm(10.), mm(3.), cx))
        .unwrap()
        .body
}

/// The ring, its seam turned by `seam`, cut by the plane through `at` square to `n` and moved out by `by`.
fn cut_beside(at: Point3, n: Vec3, seam: f64, by: f64) {
    let b = split_at(&turned_ring(seam), at, n);
    assert!(b.faces().len() > 1);
    for settings in [(true, Proofs::Prove), (false, Proofs::Sample)] {
        moved_in(
            &b,
            by,
            of_ring(3. + by),
            settings,
            &format!("cut at {at:?}, seam {seam}"),
        );
    }
}

/// Planes beside the axis cut the tube on curves that are no circles: twice through the tube, through its
/// inside alone, and aslant. The seam runs through the cut (at 1.3 the first, at 0 the second, at both the
/// third) and away from it.
mod beside_the_axis {
    use super::{Point3, Vec3, cut_beside};

    macro_rules! cuts {
        ($($name:ident: $at:expr, $n:expr, $seam:expr, $by:expr;)*) => {
            $(#[test]
            fn $name() {
                cut_beside($at, $n, $seam, $by);
            })*
        };
    }

    const TUBE: Point3 = Point3::new(2., 0., 0.);
    const INSIDE: Point3 = Point3::new(8., 0., 0.);
    const ASLANT: Vec3 = Vec3::new(0.1, 0., 1.);

    cuts! {
        through_the_tube_out: TUBE, Vec3::X, 0., 0.5;
        through_the_tube_in: TUBE, Vec3::X, 0., -0.5;
        through_the_tube_and_the_seam_out: TUBE, Vec3::X, 1.3, 0.5;
        through_the_tube_and_the_seam_in: TUBE, Vec3::X, 1.3, -0.5;
        in_the_tube_out: INSIDE, Vec3::X, 1.3, 0.5;
        in_the_tube_in: INSIDE, Vec3::X, 1.3, -0.5;
        in_the_tube_and_the_seam_out: INSIDE, Vec3::X, 0., 0.5;
        in_the_tube_and_the_seam_in: INSIDE, Vec3::X, 0., -0.5;
        aslant_out: Point3::ORIGIN, ASLANT, 0., 0.5;
        aslant_in: Point3::ORIGIN, ASLANT, 0., -0.5;
        aslant_with_the_seam_turned_out: Point3::ORIGIN, ASLANT, 1.3, 0.5;
        aslant_with_the_seam_turned_in: Point3::ORIGIN, ASLANT, 1.3, -0.5;
    }
}

/// The ring on one spline surface, its seam turned.
#[test]
fn a_ring_on_one_spline_is_moved_as_the_ring() {
    for seam in [0., 1.3] {
        let b = scx_bodyq::nurbs_twin(&turned_ring(seam), &[]).unwrap().body;
        assert_eq!(b.faces().len(), 1);
        for by in [0.5, -0.5] {
            moved(&b, by, of_ring(3. + by), &format!("spline, seam {seam}"));
        }
    }
}

/// The ring on one spline grown beside a loose cube 1 away: short of the cube both stand, each in its place. Into
/// it, and past its corners where the cube is inside the ring, the offset is refused: never a ring with the cube
/// left in it.
#[test]
fn a_ring_on_one_spline_grows_beside_a_loose_cube() {
    let at = Frame::new(Point3::new(14., -0.5, -0.5), Vec3::Z, Vec3::X).unwrap();
    let cube = run(|cx| scx_make::block(&at, [mm(1.); 3], cx))
        .unwrap()
        .body;
    let both = |cx: &mut Cx<'_>| boolean(&ring(), &cube, BooleanOp::Union, cx);
    let b = scx_bodyq::nurbs_twin(&run(both).unwrap().body, &[])
        .unwrap()
        .body;
    assert_eq!(b.faces().len(), 7);
    let alone = |f: &scx_brep::Face<'_>| {
        (f.uses()).all(|u| u.edge().fins().all(|other| other.face == f.id()))
    };
    let face = b.faces().find(alone).unwrap().id();
    let grown = |by: f64| run(|cx| offset_faces(&b, &[(face, mm(by))], Join::Extend, cx));
    is(&grown(0.5).unwrap().body, &b, of_ring(3.5) + 1., "short");
    // the cube's far corners are 5.033 from the middle of the tube
    for by in [1.5, 2.5] {
        let e = grown(by).unwrap_err();
        let kind = e.kind();
        assert!(
            matches!(kind, ErrorKind::Refused | ErrorKind::Unsupported),
            "{by}: {e:?}"
        );
    }
}

/// Two rings on one spline each, 2 apart, grown together: each keeps to its own up to where they would meet.
/// There they are no longer two rings, and no body with both running through each other comes out. One of them
/// grown alone reaches further.
#[test]
fn two_rings_on_splines_grow_beside_each_other() {
    let far = Frame::new(Point3::new(28., 0., 0.), Vec3::Z, Vec3::X).unwrap();
    let far = run(|cx| scx_make::torus(&far, mm(10.), mm(3.), cx)).unwrap();
    let both = run(|cx| boolean(&ring(), &far.body, BooleanOp::Union, cx)).unwrap();
    let b = scx_bodyq::nurbs_twin(&both.body, &[]).unwrap().body;
    assert_eq!(b.faces().len(), 2);
    let grown = |fs: &[FaceId], by: f64| {
        let asks: Vec<_> = fs.iter().map(|&f| (f, mm(by))).collect();
        run(|cx| offset_faces(&b, &asks, Join::Extend, cx))
    };
    let fs = all(&b);
    let made = grown(&fs, 0.5).unwrap().body;
    is(&made, &b, 2. * of_ring(3.5), "both");
    for f in &fs {
        let made = grown(&[*f], 1.5).unwrap().body;
        is(&made, &b, of_ring(3.) + of_ring(4.5), "one");
    }
    assert!(grown(&fs, 1.5).is_err());
}

/// The ring cut by the plane through `at` square to `n`, every piece on a spline of its own.
fn on_splines(at: Point3, n: Vec3, seam: f64) -> Brep {
    let b = split_at(&turned_ring(seam), at, n);
    scx_bodyq::nurbs_twin(&b, &[]).unwrap().body
}

/// The pieces of the ring on splines, cut across and round its middle.
#[test]
fn a_spline_ring_in_pieces_is_moved_as_the_whole_ring() {
    for (n, name) in [(Vec3::X, "across"), (Vec3::Z, "round")] {
        let b = on_splines(Point3::ORIGIN, n, 1.3);
        for by in [0.5, -0.5] {
            moved(&b, by, of_ring(3. + by), &format!("splines, {name}"));
        }
    }
}

/// The pieces on splines, cut beside the axis, moved out.
#[test]
fn a_spline_ring_cut_beside_its_axis_is_moved_out() {
    let b = on_splines(Point3::new(2., 0., 0.), Vec3::X, 0.);
    let settings = (true, Proofs::Prove);
    moved_in(&b, 0.5, of_ring(3.5), settings, "splines, beside");
}

/// The pieces on splines, cut beside the axis through the seam, moved in: one is so short that its axis is
/// read a little off the others'.
#[test]
fn a_spline_ring_cut_beside_its_axis_through_the_seam_is_moved_in() {
    let b = on_splines(Point3::new(2., 0., 0.), Vec3::X, 1.3);
    let settings = (false, Proofs::Sample);
    moved_in(&b, -0.5, of_ring(2.5), settings, "splines, beside");
}

/// On splines the pieces come out on the tori they come out on without, clean, however the ring is cut and
/// wherever its seam is: so does the direct move.
#[test]
fn a_ring_on_splines_comes_out_on_tori() {
    let ts = |b: &Brep| {
        let torus = |s: &Surface| match s {
            Surface::Torus(t) => t.minor().mm(),
            s => panic!("{s:?}"),
        };
        b.faces().map(|f| torus(f.surface())).collect::<Vec<_>>()
    };
    for (at, n, seam) in [
        (Point3::ORIGIN, Vec3::X, 0.6131),
        (Point3::ORIGIN, Vec3::Z, 0.6131),
        (Point3::ORIGIN, Vec3::new(0.5, 0., 1.), 0.6131),
        (Point3::ORIGIN, Vec3::new(0.5, 0., 1.), 1.3),
        (Point3::new(2., 0., 0.), Vec3::X, 0.6131),
        (Point3::new(8., 0., 0.), Vec3::X, PI / 2.),
    ] {
        let own = split_at(&turned_ring(seam), at, n);
        let b = on_splines(at, n, seam);
        for by in [-0.51, 0.51] {
            let name = format!("{at:?} {n:?} by {by}");
            let asks = |b: &Brep| all(b).into_iter().map(|f| (f, mm(by))).collect::<Vec<_>>();
            let want = run(|cx| offset_faces(&own, &asks(&own), Join::Extend, cx)).unwrap();
            let made = run(|cx| offset_faces(&b, &asks(&b), Join::Extend, cx)).unwrap();
            is(&made.body, &b, of_ring(3. + by), &name);
            assert_eq!(ts(&made.body).len(), ts(&want.body).len(), "{name}");
            for r in ts(&made.body) {
                assert!((r - 3. - by).abs() < 1e-9, "{name}: {r}");
            }
            let made = run(|cx| direct::move_faces(&b, &all(&b), Motion::Offset(mm(by)), cx));
            let made = made.unwrap().body;
            whole(&made, &b, of_ring(3. + by), &name);
            assert_eq!(ts(&made).len(), all(&b).len());
        }
    }
}

/// The ring on splines, cut across, with a loose cube 1 away: its pieces are grown by 0.5 to tori, the cube
/// left where it is, with nets read as what they are and not. Asked in the other order it is the same. Cut
/// beside the axis its pieces stay on splines.
#[test]
fn a_cut_ring_on_splines_grows_beside_a_loose_cube() {
    let at = Frame::new(Point3::new(14., -0.5, -0.5), Vec3::Z, Vec3::X).unwrap();
    let cube = run(|cx| scx_make::block(&at, [mm(1.); 3], cx))
        .unwrap()
        .body;
    for (x, tori) in [(0., 3), (2., 0)] {
        let cut = split_at(&turned_ring(0.6131), Point3::new(x, 0., 0.), Vec3::X);
        beside_a_cube(&cut, &cube, tori);
    }
}

fn beside_a_cube(cut: &Brep, cube: &Brep, tori: usize) {
    let b = run(|cx| boolean(cut, cube, BooleanOp::Union, cx)).unwrap();
    let b = scx_bodyq::nurbs_twin(&b.body, &[]).unwrap().body;
    let ring = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().x < 13.5);
    let mut asks: Vec<_> = (b.faces().filter(ring))
        .map(|f| (f.id(), mm(0.5)))
        .collect();
    assert_eq!((asks.len(), b.faces().len()), (3, 9));
    for promoted in [true, false] {
        asks.reverse();
        let settings = Settings::new().with_geometry_promotion_disabled(!promoted);
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = offset_faces(&b, &asks, Join::Extend, cx).unwrap().body;
        let held = if tori > 0 { is } else { whole };
        held(&made, &b, of_ring(3.5) + 1., "beside a cube");
        let torus = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Torus(_));
        assert_eq!(made.faces().filter(torus).count(), tori);
    }
}

/// The image of `c` under `map`, which runs `u` the other way, on `to`.
fn along_back(c: &Curve2, map: &UvMap, to: &Surface) -> Curve2 {
    let zero = map.apply(Point2::new(0., 0.)).x;
    match c {
        Curve2::AngleLine(l) => {
            let (start, sense, other, rate) = match l.axis() {
                AngleAxis::U => (zero - l.start(), l.sense().reversed(), l.other(), l.rate()),
                AngleAxis::V => (l.start(), l.sense(), zero - l.other(), -l.rate()),
            };
            let made = AngleLine2::new(l.arcs(), l.axis(), start, sense, other, rate);
            Curve2::AngleLine(made.unwrap())
        }
        Curve2::OnChart(o) => {
            let Surface::Torus(t) = to else {
                panic!("a chart of {to:?}")
            };
            let kind = ChartKind::Torus { major: t.major() };
            let chart = Chart::new(*t.frame(), t.sense(), kind).unwrap();
            let made = o.carried(o.curve().clone(), chart, |p| map.apply(p));
            Curve2::OnChart(Arc::new(made.unwrap()))
        }
        c => map.carried(c).unwrap_or_else(|| panic!("{c:?}")),
    }
}

/// `b` with the face `f` on its surface drawn the other way along `u`: another chart of the same face, the solid
/// on the side it was.
fn drawn_back(b: &Brep, f: FaceId) -> Brep {
    let (surface, map) = b.face(f).unwrap().surface().reversed(ParamAxis::U);
    let mut edit = b.edit();
    edit.edit_face(f, |r| {
        r.surface = surface.clone();
        r.sides.swap(0, 1);
        for l in &mut r.loops {
            l.uses.reverse();
            for u in &mut l.uses {
                u.sense = u.sense.reversed();
                if let UseGeom::Pcurve { curve, .. } = &mut u.geom {
                    *curve = along_back(curve, &map, &surface);
                }
            }
        }
    })
    .unwrap();
    edit.finish(&Document::default()).unwrap().0
}

/// One piece of the ring drawn the other way round, on its torus and on a spline, cut across and beside the
/// axis: the body grows and shrinks as before, by both calls.
#[test]
fn a_piece_on_a_reversed_chart_moves_with_the_ring() {
    for x in [0., 2.] {
        let own = split_at(&turned_ring(0.6131), Point3::new(x, 0., 0.), Vec3::X);
        for f in all(&own) {
            let back = drawn_back(&own, f);
            let splines = scx_bodyq::nurbs_twin(&back, &[]).unwrap().body;
            for b in [back, splines] {
                whole(&b, &b, of_ring(3.), "drawn back");
                for by in [0.51, -0.51] {
                    let name = format!("cut at {x}, {f:?} drawn back, by {by}");
                    let asks: Vec<_> = all(&b).into_iter().map(|f| (f, mm(by))).collect();
                    let made = run(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
                    whole(&made.body, &b, of_ring(3. + by), &name);
                    let made =
                        run(|cx| direct::move_faces(&b, &all(&b), Motion::Offset(mm(by)), cx));
                    whole(&made.unwrap().body, &b, of_ring(3. + by), &name);
                }
            }
        }
    }
}

/// A ring cut beside its axis is offset the way its body tells, not after a refusal: it owes no retry. On less
/// than it takes the grant runs out, and a stop is a stop.
#[test]
fn a_ring_cut_beside_its_axis_owes_no_retry() {
    let b = split_at(&turned_ring(0.6131), Point3::new(2., 0., 0.), Vec3::X);
    let asks: Vec<_> = all(&b).into_iter().map(|f| (f, mm(0.51))).collect();
    let grown = |grant: u64, stop: bool| {
        let mut plain = PlainCx::with_budget(grant);
        let doc = Document::default();
        let cx = &mut plain.cx(&doc);
        if stop {
            cx.stop.set();
        }
        offset_faces(&b, &asks, Join::Extend, cx)
    };
    let made = grown(u64::MAX, false).unwrap();
    let retried = |w: &scx_brep::op::Warning| format!("{w:?}").contains("Retry");
    assert!(
        !made.report.warnings.iter().any(retried),
        "{:?}",
        made.report.warnings
    );
    for grant in [0, 1, 10, 30, 100, 300, 1000, 3000, 10_000] {
        match grown(grant, false) {
            Ok(m) => assert_eq!(all(&m.body), all(&b)),
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}"),
        }
    }
    assert!(grown(0, false).is_err());
    assert_eq!(
        grown(u64::MAX, true).unwrap_err().kind(),
        ErrorKind::Cancelled
    );
}

/// Rings cut beside the axis and aslant, all pieces moved in and out: the whole ring's volume (Pappus), a clean
/// full check, and little work. Each cut's new edge is proved once, on pieces about as long as its own spans
/// (issue #4160: each proved twice, on thousands of pieces).
#[test]
fn a_ring_cut_beside_its_axis_takes_little_work() {
    let beside = |x: f64| (Point3::new(x, 0., 0.), Vec3::X);
    let aslant = (Point3::ORIGIN, Vec3::new(0.5, 0., 1.));
    for (major, minor, (at, n), most) in [
        (10., 3., beside(2.), 125_000),
        (10., 3., aslant, 330_000),
        (2000., 300., beside(400.), 550_000),
    ] {
        let ring = run(|cx| scx_make::torus(&Frame::WORLD, mm(major), mm(minor), cx));
        let b = split_at(&ring.unwrap().body, at, n);
        for by in [-0.17 * minor, 0.17 * minor] {
            let asks: Vec<_> = all(&b).into_iter().map(|f| (f, mm(by))).collect();
            let made = run(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
            let name = format!("{major} {minor} {n:?} by {by}");
            let checked = run(|cx| scx_check::check(&made.body, cx, scx_check::Scope::Full));
            assert!(checked.unwrap().list.is_empty(), "{name}");
            assert_eq!(all(&made.body), all(&b), "{name}");
            let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
            let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
            let v = scx_mass::volume(&made.body, acc, &mut scratch, &mut budget, &Stop::new());
            let want = 2. * PI * PI * major * powi(minor + by, 2);
            let v = v.unwrap().value;
            assert!((v - want).abs() < 1e-9 * want, "{name}: {v} not {want}");
            let work = made.report.work;
            assert!(work <= most, "{name}: {work}");
        }
    }
}

/// The looks at a cut ring and the way they choose are on one balance: the report tells all that was charged and
/// nothing is left untold, and one unit less is spent.
#[test]
fn a_cut_ring_is_paid_for_once() {
    let beside = split_at(&turned_ring(0.6131), Point3::new(2., 0., 0.), Vec3::X);
    let across = split(&turned_ring(0.6131), Vec3::X);
    let nets = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    for (b, promoted, name) in [
        (&beside, true, "tori beside"),
        (&across, true, "tori across"),
        (&nets(&beside), true, "nets beside"),
        (&nets(&across), false, "nets across"),
    ] {
        let asks: Vec<_> = all(b).into_iter().map(|f| (f, mm(0.51))).collect();
        let spent = |grant: u64| {
            let settings = Settings::new()
                .with_budget(grant)
                .with_geometry_promotion_disabled(!promoted);
            let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = offset_faces(b, &asks, Join::Extend, cx).map(|m| m.report.work);
            (made, scratch.charged(), scratch.unreported())
        };
        let (made, charged, untold) = spent(u64::MAX);
        let whole = made.unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!((charged, untold), (whole, 0), "{name}");
        // A step of the join sets aside more than it spends, under a thousand here.
        assert_eq!(spent(whole + 1000).0, Ok(whole), "{name}");
        match spent(whole).0 {
            Ok(work) => assert_eq!(work, whole, "{name}"),
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{name}: {e:?}"),
        }
        for grant in [whole - 1, whole / 2, 3] {
            let (made, charged, untold) = spent(grant);
            let e = made.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{name} {grant}: {e:?}");
            assert!(
                untold > 0 && charged <= untold,
                "{name} {grant}: {charged} {untold}"
            );
        }
    }
}

/// Two nets about one axis that meet in a sharp edge are no pieces of one ring: the lens two balls share, each
/// face offset by 0.2, is the lens of the two balls grown so. The direct move has no such edge between nets.
#[test]
fn a_lens_of_two_nets_keeps_its_sharp_edge() {
    let ball = |z| {
        let frame = Frame::new(Point3::new(0., 0., z), Vec3::Z, Vec3::X).unwrap();
        run(|cx| scx_make::sphere(&frame, mm(5.), cx)).unwrap().body
    };
    let lens = run(|cx| boolean(&ball(3.), &ball(-3.), BooleanOp::Intersect, cx));
    let b = scx_bodyq::nurbs_twin(&lens.unwrap().body, &[])
        .unwrap()
        .body;
    assert_eq!(b.faces().len(), 2);
    // two caps, each as high as the radius less 3
    let of_lens = |r: f64| 2. / 3. * PI * powi(r - 3., 2) * (2. * r + 3.);
    whole(&b, &b, of_lens(5.), "lens");
    let asks: Vec<_> = all(&b).into_iter().map(|f| (f, mm(0.2))).collect();
    let made = run(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
    is(&made.body, &b, of_lens(5.2), "lens");
    let made = run(|cx| direct::move_faces(&b, &all(&b), Motion::Offset(mm(0.2)), cx));
    assert!(made.is_err());
}

/// A ball in two halves, cut through its poles and round its middle.
#[test]
fn a_ball_in_pieces_is_moved_as_the_whole_ball() {
    let ball = run(|cx| scx_make::sphere(&Frame::WORLD, mm(5.), cx))
        .unwrap()
        .body;
    for (n, name) in [(Vec3::X, "through the poles"), (Vec3::Z, "round")] {
        let b = split(&ball, n);
        assert!(b.faces().len() > 1, "{name}");
        for by in [0.5, -0.5] {
            moved(&b, by, 4. / 3. * PI * powi(5. + by, 3), name);
        }
    }
}

/// Beside the ring, a block whose top is cut in two: one half moved alone builds a step between flat faces.
#[test]
fn one_half_of_a_cut_top_steps() {
    let block = run(|cx| scx_make::block(&Frame::WORLD, [mm(10.); 3], cx));
    let b = split_at(&block.unwrap().body, Point3::new(4., 0., 0.), Vec3::X);
    let on_top = |f: &scx_brep::Face<'_>| {
        let far = |p: Point3| p.x < 4. + 1e-9 && (p.z - 10.).abs() < 1e-9;
        f.uses().all(|u| far(u.start().point()))
    };
    let top = b.faces().find(on_top).unwrap().id();
    let made = run(|cx| direct::move_faces(&b, &[top], Motion::Offset(mm(0.5)), cx)).unwrap();
    let checked = run(|cx| scx_check::check(&made.body, cx, scx_check::Scope::Full)).unwrap();
    assert!(checked.list.is_empty(), "{:?}", checked.list);
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let v = scx_mass::volume(&made.body, acc, &mut scratch, &mut budget, &Stop::new());
    let v = v.unwrap().value;
    assert!((v - 1020.).abs() < 1e-9, "{v}");
}

mod step;
