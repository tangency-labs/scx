// Written for solidcorex. Apache-2.0.
//! The flat of a round bar moved out to exactly where the bar's side ends (issue #1252): the flat is gone
//! and the bar is whole, by the offset as by the direct move, whichever way the bar's end leans. Past that
//! end the offset names how far it goes.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::sin_cos;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, direct, offset_faces};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let mut p = PlainCx::new();
    f(&mut p.cx(&d))
}

fn less(a: &Brep, b: &Brep) -> Brep {
    run(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// `b` less all of it past the plane square to `n`, `h` from the origin.
fn cut(b: &Brep, n: Vec3, h: f64) -> Brep {
    let x = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let x = (x - n * x.dot(n)).normalized().unwrap().as_vec();
    let at = Point3::ORIGIN + n * h - x * 40. - n.cross(x) * 40.;
    let f = Frame::new(at, n, x).unwrap();
    let tool = run(|cx| scx_make::block(&f, [mm(80.), mm(80.), mm(40.)], cx)).unwrap();
    less(b, &tool.body)
}

/// `b` in a document whose resolution is `zone`.
fn in_zone(b: &Brep, zone: f64) -> (Brep, Document) {
    let doc = Document::with_resolution(Resolution::new(mm(zone)).unwrap());
    (b.edit().finish(&doc).unwrap().0, doc)
}

/// The bar of radius 11 from z = -8.5 up by 17, its seam toward `seam`.
fn bar(seam: Vec3) -> Brep {
    let f = Frame::new(Point3::new(0., 0., -8.5), Vec3::Z, seam).unwrap();
    run(|cx| scx_make::cylinder(&f, mm(11.), mm(17.), cx))
        .unwrap()
        .body
}

/// The flat face square to X.
fn flat(b: &Brep) -> FaceId {
    let square = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(p) if p.frame().z().x.abs() > 0.9999);
    b.faces().find(square).unwrap().id()
}

/// `f` of `b` moved by `by` as an offset, sampled and proved, with promotion and without.
fn offsets(b: &Brep, f: FaceId, by: f64) -> Vec<Result<Brep, OffsetError>> {
    offsets_in(Document::default(), b, f, by)
}

/// [`offsets`] in `doc`.
fn offsets_in(doc: Document, b: &Brep, f: FaceId, by: f64) -> Vec<Result<Brep, OffsetError>> {
    let mut all = Vec::new();
    for promoted in [true, false] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(!promoted);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            all.push(offset_faces(b, &[(f, mm(by))], Join::Extend, cx).map(|d| d.body));
        }
    }
    all
}

/// `b` passes the full check, has `faces` faces and the volume `want`.
fn is(b: &Brep, faces: usize, want: f64, name: &str) {
    let checked = run(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(checked.list.is_empty(), "{name}: {:?}", checked.list);
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let v = scx_mass::volume(b, acc, &mut scratch, &mut budget, &Stop::new());
    let v = v.unwrap().value;
    assert!((v - want).abs() < 1e-5, "{name}: {v} not {want}");
    assert_eq!(b.faces().len(), faces, "{name}");
}

/// A bar of radius 11 from z = -8.5 up to a plane through z = 4 / cos(lean) on its axis, a flat 10.5 from the
/// axis. A plane across a bar cuts it at the height it has on the axis, on the average.
#[test]
fn a_bars_flat_is_moved_out_to_its_side_beside_a_leaning_end() {
    for lean in [0_f64, 6., 20.] {
        let (sin, cos) = sin_cos(lean.to_radians());
        let whole = PI * 121. * (8.5 + 4. / cos);
        let ways = [Vec3::X, -Vec3::X, Vec3::Y];
        // The seam under the flat, across from it and beside it.
        for (way, seam) in ways.into_iter().flat_map(|w| ways.map(|s| (w, s))) {
            let bar = cut(&bar(seam), way * sin + Vec3::Z * cos, 4.);
            let b = cut(&bar, Vec3::X, 10.5);
            let f = flat(&b);
            let name = format!("lean {lean} toward {way:?}, seam {seam:?}");
            for made in offsets(&b, f, 0.5) {
                is(&made.unwrap(), 3, whole, &name);
            }
            let moved = run(|cx| direct::move_faces(&b, &[f], Motion::Offset(mm(0.5)), cx));
            is(&moved.unwrap().body, 3, whole, &name);
            // Short of it the flat stands, and past it the offset says how far it goes.
            for made in offsets(&b, f, 0.49) {
                assert_eq!(made.unwrap().faces().len(), 4, "{name}");
            }
            for made in offsets(&b, f, 0.6) {
                let Err(OffsetError::PastSide { face, largest, .. }) = made else {
                    panic!("{name}: {made:?}");
                };
                assert!(face == f && (largest.mm() - 0.5).abs() < 1e-9, "{name}");
            }
        }
    }
}

/// The same with every face of a square-ended bar on a net. Read as a cylinder the wall closes up. A net of
/// the wall as it was ends at the flat and goes no farther round, so where nets are to stay nets the flat is
/// refused as before.
#[test]
fn a_flat_of_a_bar_on_nets_goes_where_the_nets_may_be_read() {
    let b = cut(&bar(Vec3::X), Vec3::X, 10.5);
    let f = flat(&b);
    let b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let made = offsets(&b, f, 0.5);
    let [read @ .., _, _] = made.as_slice() else {
        panic!("{made:?}");
    };
    for made in read {
        is(made.as_ref().unwrap(), 3, PI * 121. * 17., "nets read");
    }
    for made in made.iter().skip(read.len()) {
        let named = matches!(
            made,
            Err(OffsetError::Unsupported(
                OffsetUnsupported::TopologyChanges { .. }
            ))
        );
        assert!(named, "nets kept: {made:?}");
    }
}

/// Less of the flat left than the resolution is none, and more is a flat.
#[test]
fn a_flat_thinner_than_the_resolution_is_taken_off() {
    let b = cut(&bar(Vec3::X), Vec3::X, 10.5);
    let f = flat(&b);
    for (left, faces) in [(2e-5, 4), (1.1e-5, 4), (9e-6, 3), (-9e-6, 3)] {
        for made in offsets(&b, f, 0.5 - left) {
            is(
                &made.unwrap(),
                faces,
                PI * 121. * 17.,
                &format!("{left} left"),
            );
        }
    }
}

/// The flat ends at the bar's side to less than the resolution either way. The resolution here is a power of two, so
/// that each amount, the plane it goes to and what it leaves are exact: at the resolution short the flat stands, at
/// the resolution past the move is past the side, and 1e-12 inside either the flat is gone.
#[test]
fn a_flat_ends_at_its_side_to_less_than_the_resolution_either_way() {
    let zone = 1.0 / 65536.0;
    // Well over the rounding of a place 11 from the axis, 2e-15, which the reading of the flat allows for.
    let next = 1.0 / 1_099_511_627_776.0;
    let (b, doc) = in_zone(&cut(&bar(Vec3::X), Vec3::X, 10.5), zone);
    let f = flat(&b);
    let whole = PI * 121. * 17.;
    for (by, faces) in [
        (0.5 - zone - next, 4),
        (0.5 - zone, 4),
        (0.5 - zone + next, 3),
        (0.5 + zone - next, 3),
    ] {
        for made in offsets_in(doc, &b, f, by) {
            is(&made.unwrap(), faces, whole, &format!("by {by:e}"));
        }
    }
    for by in [0.5 + zone, 0.5 + zone + next] {
        for made in offsets_in(doc, &b, f, by) {
            let past = matches!(made, Err(OffsetError::PastSide { face, .. }) if face == f);
            assert!(past, "by {by:e}: {made:?}");
        }
    }
}
