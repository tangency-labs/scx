// Written for solidcorex. Apache-2.0.
//! `faceface::seams` (PF956): a direction of a face's box keeps its period when the box spans
//! a whole period there and no seam edge of the face (an edge it uses twice) lies along the
//! box's rim in that direction; a seam edge on the rim cuts the curves there as any edge does.
//! The made torus (major 2, minor 0.5) has its two seams at u = 0 (a meridian) and v = 0 (a
//! latitude), in turns; its half kept by the box x > 0 spans u 0.75..1.25 and keeps only the
//! latitude.

use scx_bodyq::nurbs_twin;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, FaceRecord, RegionId, ShellRecord, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};
use scx_testkit::bodies::made::{cone, torus};

use super::whole::{INTERSECT, checked};
use super::{cuboid, pt};
use crate::error::BooleanError;
use crate::faceface::seams;

fn ring(doc: Document) -> Brep {
    let frame = Frame::new(pt([0.0; 3]), Vec3::Z, Vec3::X).unwrap();
    torus(&frame, Length::from_mm(2.0), Length::from_mm(0.5), &doc)
        .unwrap()
        .body
}

/// `seams` of `body`'s one torus face over the box from `lo` to `hi` (turns).
fn of(body: &Brep, lo: [f64; 2], hi: [f64; 2]) -> [Option<f64>; 2] {
    let face = body
        .faces()
        .find(|f| matches!(f.surface().domain().u, ParamDomain::Periodic { .. }))
        .unwrap();
    seams(
        face,
        Extent2d::from_bounds(lo[0], lo[1], hi[0], hi[1]).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// A rod of radius 1 and height 8 whose straight seam is in `n` edges, bottom to top.
fn rod_in(n: u32) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let at = |i: u32| Point3::new(1.0, 0.0, 8.0 * f64::from(i) / f64::from(n));
    let ends: Vec<_> = (0..=n)
        .map(|i| d.add_vertex(VertexRecord::new(at(i))).unwrap())
        .collect();
    let level = |z: f64, up| Frame::new(pt([0.0, 0.0, z]), up, Vec3::X).unwrap();
    let mut edge = |curve, to: f64, ends| {
        let interval = Extent1d::new(0.0, to).unwrap();
        d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
            .unwrap()
    };
    let (f, r) = (Sense::Forward, Sense::Reversed);
    let mut rim = |z, v| {
        let circle = Circle::new(level(z, Vec3::Z), Length::from_mm(1.0), f).unwrap();
        edge(Curve::Circle(circle), core::f64::consts::TAU, [v, v])
    };
    let foot = rim(0.0, ends[0]);
    let head = rim(8.0, ends[n as usize]);
    let seam: Vec<_> = (0..n)
        .map(|i| {
            let line = Line::new(at(i), at(i + 1) - at(i)).unwrap();
            let [a, b] = [i, i + 1].map(|i| ends[i as usize]);
            edge(Curve::Line(line), 1.0, [a, b])
        })
        .collect();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
    let mut around = vec![(foot, f)];
    around.extend(seam.iter().map(|&e| (e, f)));
    around.push((head, r));
    around.extend(seam.iter().rev().map(|&e| (e, r)));
    let wall = Cylinder::new(level(0.0, Vec3::Z), Length::from_mm(1.0), f).unwrap();
    let flat = |z, up| Surface::Plane(Plane::new(level(z, up)));
    for (surface, uses) in [
        (Surface::Cylinder(wall), around),
        (flat(0.0, -Vec3::Z), vec![(foot, r)]),
        (flat(8.0, Vec3::Z), vec![(head, f)]),
    ] {
        let loops = d.exact_loops(&surface, &[uses], &doc).unwrap();
        d.add_face(FaceRecord::new(surface, [outer, inner], loops))
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The read of a wall's seam edges is paid before it is done: the exact grant answers, any less ends
/// in `Exhausted` and a stop in `Cancelled`; four times the edges cost at most six times the work, and a
/// box short of a turn none.
#[test]
fn reading_the_seams_is_paid() {
    let read = |body: &Brep, turn: f64, budget: &mut Budget, stop: &Stop| {
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let period = face.surface().domain().u.period().unwrap();
        let uv = Extent2d::from_bounds(0.0, 0.0, turn * period, 8.0).unwrap();
        seams(face, uv, budget, stop)
    };
    let stopped = Stop::new();
    stopped.set();
    let works = [50, 200].map(|n| {
        let body = rod_in(n);
        let mut all = Budget::unlimited();
        assert_eq!(
            read(&body, 1.0, &mut all, &Stop::new()).unwrap(),
            [None, None]
        );
        let work = all.used();
        assert!(work >= 8 * u64::from(n), "{n}: {work}");
        assert!(read(&body, 1.0, &mut Budget::new(work), &Stop::new()).is_ok());
        for limit in (0..work).step_by(37).chain([work - 1]) {
            let short = read(&body, 1.0, &mut Budget::new(limit), &Stop::new());
            assert!(
                matches!(short, Err(BooleanError::Exhausted { limit: l }) if l == limit),
                "{n}, {limit}: {short:?}"
            );
        }
        let cancelled = read(&body, 1.0, &mut Budget::unlimited(), &stopped);
        assert!(
            matches!(cancelled, Err(BooleanError::Cancelled)),
            "{cancelled:?}"
        );
        let mut none = Budget::new(0);
        assert_eq!(
            read(&body, 0.75, &mut none, &Stop::new()).unwrap(),
            [None, None]
        );
        work
    });
    assert!(works[1] <= 6 * works[0], "{works:?}");
}

/// Whole, a seam on the rim cuts there; moved half a turn off a seam, that direction keeps
/// its period although the face still holds the seam (a slit inside the box).
#[test]
fn a_seam_off_the_box_rim_keeps_the_period() {
    let a = ring(Document::default());
    assert_eq!(of(&a, [0.0, 0.0], [1.0, 1.0]), [None, None]);
    assert_eq!(of(&a, [0.5, 0.0], [1.5, 1.0]), [Some(1.0), None]);
    assert_eq!(of(&a, [0.0, 0.5], [1.0, 1.5]), [None, Some(1.0)]);
    assert_eq!(of(&a, [0.5, 0.25], [1.5, 1.25]), [Some(1.0), Some(1.0)]);
    // short of a whole turn there is no period to keep
    assert_eq!(of(&a, [0.5, 0.0], [1.25, 1.0]), [None, None]);
}

/// A face that keeps a seam along only its first direction (the latitude): the other
/// direction has no seam edge at all, so its period stands wherever the box starts.
#[test]
fn a_torus_with_one_seam_keeps_the_other_period() {
    let doc = Document::default();
    let half = checked(
        &ring(doc),
        &cuboid([0.0, -3.0, -1.0], [3.0, 3.0, 1.0], doc),
        INTERSECT,
        doc,
    )
    .body;
    assert_eq!(of(&half, [0.75, 0.0], [1.75, 1.0]), [Some(1.0), None]);
    assert_eq!(of(&half, [0.0, 0.0], [1.0, 1.0]), [Some(1.0), None]);
    assert_eq!(of(&half, [0.75, 0.5], [1.75, 1.5]), [Some(1.0), Some(1.0)]);
    assert_eq!(of(&half, [0.75, 0.0], [1.25, 1.0]), [None, None]);
}

/// Row PF14082: what one seam holds of a rim, another beside it need not.
#[test]
fn a_stretch_is_held_by_runs_that_meet() {
    use crate::faceface::{held, run_together};
    let runs = run_together(vec![(2.0, 5.0), (0.0, 2.0), (1.0, 1.5), (7.0, 9.0)], 0.0);
    assert_eq!(runs, [(0.0, 5.0), (7.0, 9.0)]);
    assert!(held((0.0, 5.0), &runs, 0.0));
    assert!(held((7.5, 8.0), &runs, 0.0));
    assert!(!held((0.0, 6.0), &runs, 0.0));
    assert!(!held((4.0, 8.0), &runs, 0.0));
    assert!(!held((5.5, 6.5), &runs, 0.0));
    assert!(held((0.0, 5.1), &runs, 0.2));
    assert!(!held((5.0, 7.0), &[], 0.0));
}

/// Row PF9751: a block 10 x 10 x 4 in two parts, each drilled 1 in radius at (8.9, 5), lapping by less
/// than the resolution. Their partitions are one plane, but where the bore meets them at a slant
/// their edges in it stand farther apart than the resolution, up to twice the lap. United they were
/// refused (`UndecidedSpan`). The union is the drilled block, whichever comes first, near and far;
/// written as nets it holds the same volume.
#[test]
fn drilled_parts_lapped_under_the_resolution_are_the_drilled_block() {
    use super::face_face::{X, Z, cyl};
    use super::whole::{SUBTRACT, UNION, near, volume};
    let doc = Document::default();
    let twin = |b: &Brep| nurbs_twin(b, &[]).unwrap().body;
    for [x, y, z] in [[0.0; 3], [630_000.0, -220_500.0, 693_000.0]] {
        for (cut, lap) in [
            (9.75, 5e-6),
            (9.75, 5.5e-6),
            (9.75, 7e-6),
            (9.75, 9e-6),
            (9.75, 9.9e-6),
            (9.5, 9e-6),
            (8.9, 9e-6),
            (9.75, 1.1e-5),
        ] {
            let drill = cyl([x + 8.9, y + 5.0, z - 1.0], Z, X, 1.0, 6.0, doc);
            let part = |a: f64, b: f64| {
                let block = cuboid([x + a, y, z], [x + b, y + 10.0, z + 4.0], doc);
                checked(&block, &drill, SUBTRACT, doc).body
            };
            let (left, right) = (part(0.0, cut + lap), part(cut, 10.0));
            for (a, b) in [(&left, &right), (&right, &left)] {
                let body = checked(a, b, UNION, doc).body;
                assert_eq!(body.faces().len(), 7, "{x} {cut} {lap:e}");
                near(volume(&body), 400.0 - 4.0 * core::f64::consts::PI, 1e-7);
            }
            if (cut, lap) == (9.75, 9e-6) {
                let (left, right) = (twin(&left), twin(&right));
                for (a, b) in [(&left, &right), (&right, &left)] {
                    let body = checked(a, b, UNION, doc).body;
                    near(volume(&body), 400.0 - 4.0 * core::f64::consts::PI, 1e-7);
                }
            }
        }
    }
}

/// Row PF9751 on arcs: a block 10 x 10 x 4 in two layers lapped by 9e-6 at z = 2, with a conical hole
/// through the joint, a slot through its rim. Its wall leans, so the layers' rims on it stand
/// 1.3e-5 apart. With the slot in both layers the union is the layers' own sum less the lap. With
/// the slot in one, the other's closed rim runs on past the ends of the cut one and the two leave a
/// lens under the resolution at each: such a union is refused, or a clean body, never one that fails
/// its check.
#[test]
fn lapped_layers_of_a_leaning_hole_with_a_slot_are_right_or_refused() {
    use super::whole::{SUBTRACT, UNION, op, volume};
    let doc = Document::default();
    let mm = Length::from_mm;
    let frame = |p| Frame::new(p, Vec3::Z, Vec3::X).unwrap();
    // radius 1 at z = 1 to 3 at z = 3, 2 at the joint
    let hole = cone(
        &frame(pt([5.0, 5.0, 1.0])),
        [mm(1.0), mm(3.0)],
        mm(2.0),
        &doc,
    )
    .unwrap();
    let slot = cuboid([6.2, 4.0, -1.0], [9.0, 5.5, 5.0], doc);
    let layer = |from: f64, to: f64, slotted: bool| {
        let block = cuboid([0.0, 0.0, from], [10.0, 10.0, to], doc);
        let holed = checked(&block, &hole.body, SUBTRACT, doc).body;
        if slotted {
            checked(&holed, &slot, SUBTRACT, doc).body
        } else {
            holed
        }
    };
    let mut built = 0;
    for lap in [6e-6, 7.5e-6, 9e-6] {
        for (low, up) in [(true, true), (true, false), (false, true)] {
            let (a, b) = (layer(0.0, 2.0 + lap, low), layer(2.0, 4.0, up));
            let sum = volume(&layer(0.0, 2.0, low)) + volume(&b);
            for (a, b) in [(&a, &b), (&b, &a)] {
                match op(a, b, UNION, doc) {
                    Ok(_) => {
                        // the lap stands proud where the other layer is slotted, at most 100 across
                        let off = volume(&checked(a, b, UNION, doc).body) - sum;
                        assert!(off.abs() <= 100.0 * lap, "{lap:e}: {off:e}");
                        built += usize::from(low && up);
                    }
                    Err(e) => assert!(low != up, "{lap:e}: {e:?}"),
                }
            }
        }
    }
    assert_eq!(built, 6);
}

/// Row PF9751, the lens itself: the lower layer keeps the leaning hole's whole rim, the upper one's is
/// cut by a slot. Read as the cut rim's edge, the piece between them left both rims in the union as
/// slits closer than the resolution. The union is refused, whichever comes first, proved or sampled;
/// and so it is where the whole rim is stored as two arcs, or the cut one is: the vertex between two
/// arcs of one circle is no end of the rim, wherever it stands.
#[test]
fn a_whole_rim_beside_a_slotted_one_is_never_kept_twice() {
    use super::whole::{SUBTRACT, UNION, op_under};
    use scx_num::cert::Proofs;
    let doc = Document::default();
    let mm = Length::from_mm;
    let frame = |p| Frame::new(p, Vec3::Z, Vec3::X).unwrap();
    let hole = cone(
        &frame(pt([3.8753, 5.0, 1.0544])),
        [mm(0.5739), mm(2.1288)],
        mm(2.18),
        &doc,
    )
    .unwrap();
    let slot = cuboid([3.4626, 4.2165, -1.0], [5.0865, 5.6814, 5.0], doc);
    let drilled = |from: f64, to: f64| {
        let block = cuboid([0.0, 0.0, from], [10.0, 10.0, to], doc);
        checked(&block, &hole.body, SUBTRACT, doc).body
    };
    // the body with each circle at the height z cut in two at the fraction f of its run
    let split = |body: &Brep, z: f64, f: f64| {
        let rims: Vec<_> = body
            .edges()
            .filter_map(|e| match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    interval,
                } if (c.frame().origin().z - z).abs() < 1e-7 => {
                    Some((e.id(), interval.min() + f * interval.length()))
                }
                _ => None,
            })
            .collect();
        assert!(!rims.is_empty());
        let mut draft = body.edit();
        for (e, t) in rims {
            draft.split_edge(e, t).unwrap();
        }
        draft.finish(&doc).unwrap().0
    };
    let up = checked(&drilled(2.1444, 4.0), &slot, SUBTRACT, doc).body;
    let mut ups = vec![up.clone()];
    ups.extend([0.08, 0.5].map(|f| split(&up, 2.1444, f)));
    let mut built = Vec::new();
    for lap in [8.2e-6, 8.46e-6, 8.7e-6, 9e-6, 9.3e-6] {
        let low = drilled(0.0, 2.1444 + lap);
        let mut lows = vec![low.clone()];
        lows.extend([0.08, 0.25, 0.5, 0.75, 0.98].map(|f| split(&low, 2.1444 + lap, f)));
        for (i, low) in lows.iter().enumerate() {
            for (j, up) in ups.iter().enumerate() {
                for (order, (a, b)) in [(low, up), (up, low)].into_iter().enumerate() {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        if op_under(a, b, UNION, doc, proofs).is_ok() {
                            built.push((lap, i, j, order, proofs));
                        }
                    }
                }
            }
        }
    }
    assert_eq!(built, []);
}
