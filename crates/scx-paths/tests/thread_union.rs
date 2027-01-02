// Written for solidcorex. Apache-2.0.
//! A modelled M100 thread (research 80, PF34): a pitch-6 trapezoid, 0.8 to 5 mm across,
//! swept `turns` turns about a 47.5 shaft by `sweep_helix` and united with it, then checked
//! at import scope. The union and the check grew faster than the turns (a face's joins each
//! rewrote all its uses; each edge read its whole helix curve; a reversed iso row went to the
//! search): the check's work is held here, since it is counted in units, not time.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::{Curve2, Line2};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed, Proofs, Recorded};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use std::sync::Arc;

/// The thread of `turns` turns and the shaft, united, and the import check's findings.
fn thread(turns: f64) -> (Brep, scx_check::Findings) {
    thread_under(turns, Proofs::Prove)
}

/// [`thread`] united under `proofs`; the check proves whatever that left.
fn thread_under(turns: f64, proofs: Proofs) -> (Brep, scx_check::Findings) {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let c = [p(47.0, -2.5), p(50.0, -0.4), p(50.0, 0.4), p(47.0, 2.5)];
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let o = Point3::new(0.0, 0.0, 0.0);
    let plane = Frame::new(o, Vec3::new(0.0, -1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let h = Helix {
        pitch: 6.0,
        turns,
        law: &[],
    };
    let z = Vec3::new(0.0, 0.0, 1.0);
    let thread = sweep_helix(&region, &plane, o, z, &h, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let base = Frame::new(Point3::new(0.0, 0.0, -6.0), z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let height = Length::from_mm(6.0 * turns + 12.0);
    let shaft = scx_make::cylinder(
        &base,
        Length::from_mm(47.5),
        height,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let u = boolean(&shaft, &thread, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let plain = Settings::new();
    let mut cx = Cx::new(&doc, &plain, &mut scratch, &stop, &NoTrace);
    let f = scx_check::check(&u, &mut cx, Scope::Import).unwrap();
    (u, f)
}

#[test]
fn a_two_turn_thread_on_its_shaft_is_one_clean_solid_checked_in_little_work() {
    let (u, f) = thread(2.0);
    assert_eq!(u.faces().count(), 8);
    assert_eq!(f.class, Class::Solid);
    assert!(f.list.is_empty(), "{:?}", f.list);
    // PF523: every radial order at the fins' meeting edges is decided (the screw walls'
    // interval normals); main left 8 undecided at 2 turns.
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    // 2512 units here; main before PF34 spent 11922 (each wall's intersection edge searched).
    assert!(f.spent.work <= 3000, "{:?}", f.spent);
}

/// The uses of `b` by whether their bound is certified, and those whose gap was read at the
/// pin's samples.
fn bounds(b: &Brep) -> (usize, usize) {
    let sampled = Basis::Deferred {
        owed: Owed::PcurveEdgeGap,
    };
    let uses: Vec<_> = b
        .edges()
        .flat_map(|e| e.uses().collect::<Vec<_>>())
        .collect();
    let count = |f: &dyn Fn(Basis) -> bool| {
        let bases = uses.iter().filter_map(|u| u.bound().map(|r| r.basis));
        bases.filter(|&b| f(b)).count()
    };
    (
        count(&|b| matches!(b, Basis::Certified(_))),
        count(&|b| b == sampled),
    )
}

/// Under `Proofs::Sample` the thread's edges, joined where the shaft's seam cut them, take their
/// gaps from their faces at the pin's samples as every other trim the Boolean sets does: the
/// join resolved the uses of each face it rewrote under Prove, and the certified search of a
/// helix's gap from its screw wall was over two thirds of the whole union.
#[test]
fn a_thread_joined_under_sample_reads_its_edges_gaps_at_samples() {
    let ((p, fp), (s, fs)) = (
        thread_under(2.0, Proofs::Prove),
        thread_under(2.0, Proofs::Sample),
    );
    let counts = |b: &Brep| [b.faces().len(), b.edges().len(), b.vertices().len()];
    assert_eq!(counts(&p), counts(&s));
    for f in [&fp, &fs] {
        assert!(f.is_clean(), "{:?} {:?}", f.list, f.undecided);
    }
    // Fewer certified than under Prove: with the join proving, as many (4 each).
    let (p, s) = (bounds(&p), bounds(&s));
    assert_eq!(p.1, 0, "a gap left to samples under Prove");
    assert!(s.0 < p.0 && s.1 > 0, "searched under Sample: {s:?}, {p:?}");
}

#[test]
#[ignore = "slow tier: a 16-turn thread; cargo test -p scx-paths -- --ignored"]
fn a_sixteen_turn_thread_is_checked_in_work_linear_in_the_turns() {
    let (u, f) = thread(16.0);
    assert_eq!(u.faces().count(), 8);
    assert_eq!(f.class, Class::Solid);
    assert!(f.list.is_empty(), "{:?}", f.list);
    // PF523: every radial order at the fins' meeting edges is decided (the screw walls'
    // interval normals); main left 8 undecided at 2 turns. The thread's helices run all 16
    // turns as one edge each (`PF1713`); the radial certificate's runs follow the edge's
    // turning, half a turn each (`PF1727`), so their orders are decided as at 2 turns.
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    // 18296 units here (about 1150 a turn, as at 2 turns); main before PF34 spent 93596.
    assert!(f.spent.work <= 21_000, "{:?}", f.spent);
}

/// A coil of round wire (radius 2.5, its centre at 75.5, pitch 10, two turns) joined through the
/// wall of a cylinder of radius 76 under `Proofs::Sample`. The coil's wall lies 3.2e-6 off its
/// edges and its net as far off the wall, which leaves the check room; the gaps are recorded at
/// twice that, which leaves none, so it refused the wall against both bands of the cylinder
/// without asking. It searches such gaps first. The truth: beyond the cylinder the join adds the
/// screw sweep of the wire's segment past the wall, `turns * 2 pi * integral of r dA`.
#[test]
fn a_coil_joined_through_a_wall_under_sample_is_decided() {
    use scx_mass::{MassSpec, RelAccuracy, mass};
    let u = coil_through_a_wall();
    let f = full(&u);
    assert_eq!(f.class, Class::Solid);
    assert!(f.is_clean(), "{:?} {:?}", f.list, f.undecided);

    let (wire, at, wall, turns, height) = COIL;
    let chord = wall - at;
    let half = (wire * wire - chord * chord).sqrt();
    let area = wire * wire * scx_num::fmath::acos(chord / wire) - chord * half;
    let moment = at * area + 2.0 / 3.0 * half * half * half;
    let tau = std::f64::consts::TAU;
    let truth = 0.5 * tau * wall * wall * height + turns * tau * moment;
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let mut budget = scx_num::budget::Budget::unlimited();
    let volume = mass(&u, &spec, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .volume;
    assert!((volume - truth).abs() < 1e-7 * truth, "{volume} vs {truth}");
}

/// The wire's radius, its centre's distance from the axis, the cylinder's radius, the turns and
/// the cylinder's height of [`coil_through_a_wall`].
const COIL: (f64, f64, f64, f64, f64) = (2.5, 75.5, 76.0, 2.0, 40.0);

/// The body of [`a_coil_joined_through_a_wall_under_sample_is_decided`].
fn coil_through_a_wall() -> Brep {
    let doc = Document::default();
    let (wire, at, wall, turns, height) = COIL;
    let mm = Length::from_mm;
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let circle = Segment::circle(Point2::new(at, 0.0), wire, Sense::Forward);
    let region = Region::new(vec![circle], vec![], doc.resolution()).unwrap();
    let o = Point3::new(0.0, 0.0, 10.0);
    let plane = Frame::new(o, Vec3::new(0.0, -1.0, 0.0), x).unwrap();
    let h = Helix {
        pitch: 10.0,
        turns,
        law: &[],
    };
    let coil = sweep_helix(&region, &plane, o, z, &h, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let rod = scx_make::cylinder(
        &Frame::WORLD,
        mm(wall),
        mm(height),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&rod, &coil, BooleanOp::Union, &mut cx)
        .unwrap()
        .body
}

/// The full check of `b`, every proof asked.
fn full(b: &Brep) -> scx_check::Findings {
    let doc = Document::default();
    scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap()
}

/// `b` with each gap its coil's wall left to samples recorded as `acc`, and the pcurves that run
/// along the coil moved `off` mm across it on the wall.
fn with_sampled_gaps(b: &Brep, acc: f64, off: f64) -> Brep {
    let sampled = Basis::Deferred {
        owed: Owed::PcurveEdgeGap,
    };
    let mut d = b.edit();
    let walls: Vec<_> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .collect();
    let mut changed = 0;
    for f in walls {
        let rec = d.face_mut(f.id()).unwrap();
        for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if u.bound.as_ref().is_none_or(|r| r.basis != sampled) {
                continue;
            }
            u.bound = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
                basis: sampled,
            }));
            changed += 1;
            // Along the coil the pcurve is a line at one place of the wire's section.
            if let UseGeom::Pcurve {
                curve: Curve2::Line(l),
                ..
            } = &mut u.geom
                && l.direction().y == 0.0
            {
                let (at, h) = (l.origin(), 1e-6);
                let mm =
                    (f.surface().point(at + Vec2::new(0.0, h)) - f.surface().point(at)).length();
                *l = Line2::new(at + Vec2::new(0.0, off * h / mm), l.direction()).unwrap();
            }
        }
    }
    assert!(changed > 0, "no gap left to samples");
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The coil's body with its sampled gaps recorded past the zone: such a record widens what the
/// check allows the pair, so the gap found smaller must not be judged by it. Refused as before.
#[test]
fn a_sampled_gap_recorded_past_the_zone_is_not_searched_away() {
    let f = full(&with_sampled_gaps(&coil_through_a_wall(), 1.2e-5, 0.0));
    assert!(!f.undecided.is_empty(), "{f:?}");
}

/// The coil's wall has 3.6e-6 of room for its trims beside what its net takes. With the same
/// record on both bodies, the one whose trims stand 3.2e-6 off is decided, and the one whose trims
/// were moved 4e-6 further is refused: the search finds the gap that is there.
#[test]
fn a_sampled_gap_that_fills_the_room_by_itself_is_still_refused() {
    let coil = coil_through_a_wall();
    let near = full(&with_sampled_gaps(&coil, 9.9e-6, 0.0));
    assert!(near.is_clean(), "{:?} {:?}", near.list, near.undecided);
    for off in [4e-6, -4e-6] {
        let f = full(&with_sampled_gaps(&coil, 9.9e-6, off));
        assert!(!f.undecided.is_empty(), "{off}: {f:?}");
    }
}

/// `b` with its coil's records at 9.9e-6, each owing as `basis` gives it by its place among them.
fn with_records(b: &Brep, basis: impl Fn(usize) -> Owed) -> Brep {
    let mut d = b.edit();
    let walls = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)));
    for f in walls {
        let rec = d.face_mut(f.id()).unwrap();
        for (i, u) in rec.loops.iter_mut().flat_map(|l| &mut l.uses).enumerate() {
            u.bound = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(9.9e-6)).unwrap(),
                basis: Basis::Deferred { owed: basis(i) },
            }));
        }
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A record the search does not touch fills the coil's room by itself, so no gap is searched
/// for the pairs that are refused either way: the check takes a unit a use more, not a search.
#[test]
fn no_gap_is_searched_beside_a_record_that_fills_the_room() {
    let coil = coil_through_a_wall();
    let other = full(&with_records(&coil, |_| Owed::CurveOnSurface));
    let mixed = full(&with_records(&coil, |i| match i {
        0 => Owed::CurveOnSurface,
        _ => Owed::PcurveEdgeGap,
    }));
    assert_eq!(other.undecided.len(), mixed.undecided.len(), "{mixed:?}");
    let more = mixed.spent.work.saturating_sub(other.spent.work);
    assert!(more <= 100, "{more} units more");
}
