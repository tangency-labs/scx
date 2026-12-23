// Written for solidcorex. Apache-2.0.
//! SolidCraft's least distance between two frame members (row `PF4730`, from
//! `cmd::frame::tests::a_coped_t_with_a_gap_stands_off`): `H`, a round tube of diameter 40 and
//! wall 3 along x from 0 to 400, and `V`, the same tube along y from H's middle, coped to H's
//! tube grown by the gap 2 (cut by the cylinder of radius 22 about H's axis). V's whole cope
//! face lies on that cylinder, so every point of it is exactly 2 from H's outer face: the least
//! distance is 2 (derived: two coaxial cylinders of radii 22 and 20), reached along a continuum.
//! Under `Proofs::Sample` the distance is SolidCraft's own route, settled from mesh seeds
//! ([`scx_bodyq::faces_nearest`]). The certified search ([`scx_bodyq::faces_contact`]) of the
//! same bodies is in `near_pairs.rs`: it spent 2^28 units on that continuum, 437 s, ending at
//! [1.99808, 1.9999999], until PF6170.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    missing_docs
)]

use scx_bodyq::{NearSeed, Seeds, faces_nearest};
use scx_brep::{Brep, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Proofs, Site};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::{Aim, Surface};

use crate::sc_b26::{cuboid, cut, cyl, res};

/// The mesh chord the seeds are read at (mm): a display chord.
const CHORD: f64 = 0.1;

/// A tube of radii 20 and 17 from `base` along `axis`, `len` long.
fn tube(base: [f64; 3], axis: [f64; 3], len: f64) -> Brep {
    cut(&cyl(base, axis, 20.0, len), &cyl(base, axis, 17.0, len))
}

/// H and V as the frame makes them.
fn coped_t() -> (Brep, Brep) {
    let h = tube([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], 400.0);
    let v = tube([200.0, 0.0, 0.0], [0.0, 1.0, 0.0], 100.0);
    let v = cut(&v, &cyl([150.0, 0.0, 0.0], [1.0, 0.0, 0.0], 22.0, 100.0));
    (h, v)
}

/// Each triangle corner of `body`'s display mesh with its face.
fn corners(body: &Brep) -> Vec<(FaceId, Point3)> {
    let spec = scx_tess::TessSpec::new(Length::from_mm(CHORD), res()).unwrap();
    let m = scx_tess::tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let mut out = Vec::new();
    for (t, f) in m.triangles.iter().zip(&m.face_of) {
        for &i in t {
            out.push((scx_tess::face_id(*f), m.positions[i as usize]));
        }
    }
    out
}

/// The seeds SolidCraft's adapter gives: the mesh point pairs within the nearest pair's
/// distance and the slack `2 (chord_a + chord_b)` (its `within` walk, here over triangle
/// corners).
fn seeds(a: &Brep, b: &Brep) -> Vec<NearSeed> {
    let (ca, cb) = (corners(a), corners(b));
    let d = |x: &(FaceId, Point3), y: &(FaceId, Point3)| x.1.distance(y.1);
    let least = ca
        .iter()
        .flat_map(|x| cb.iter().map(move |y| d(x, y)))
        .fold(f64::INFINITY, f64::min);
    let within = least + 4.0 * CHORD;
    let mut out = Vec::new();
    for x in &ca {
        for y in &cb {
            if d(x, y) <= within {
                out.push(NearSeed { a: *x, b: *y });
            }
        }
    }
    out
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// Under `Proofs::Sample` the coped T's distance is the gap, 2, to well within the test's 1e-6,
/// witnessed on V's cope (the r 22 cylinder or its rims) and H's outer tube, marked as the
/// site's sampled decision, in a small share of the certified search's budget.
#[test]
fn a_coped_t_stands_off_its_tube_by_the_gap_under_sample() {
    let (h, v) = coped_t();
    let pairs = seeds(&v, &h);
    assert!(!pairs.is_empty());
    let seeds = Seeds {
        pairs: &pairs,
        chord: [CHORD, CHORD],
    };
    let mut budget = Budget::new(1 << 28);
    let d = faces_nearest(
        &v,
        &faces(&v),
        &h,
        &faces(&h),
        &seeds,
        Aim::Width(1e-7),
        Proofs::Sample,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(
        d.mark().map(|m| m.site()),
        Some(Site::Decision(DecisionSite::SeededNearest))
    );
    let gap = d.settle_with(|_| {});
    let w = gap.witness.unwrap();
    let dist = w.a.point.distance(w.b.point);
    assert!((dist - 2.0).abs() < 1e-9, "{gap:?}");
    assert_eq!(gap.gap.lower(), 0.0);
    assert!(
        gap.gap.upper() >= dist && gap.gap.upper() - dist < 1e-12,
        "{gap:?}"
    );
    // V's point is 22 from H's axis, H's 20.
    let off_axis = |p: Point3| (p.y * p.y + p.z * p.z).sqrt();
    assert!((off_axis(w.a.point) - 22.0).abs() < 1e-9, "{w:?}");
    assert!((off_axis(w.b.point) - 20.0).abs() < 1e-9, "{w:?}");
    // Every point is as near, so H's may be on its outer side's seam or rim.
    let outer = h
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 20.0).abs() < 1e-12))
        .unwrap();
    let on_outer = match w.b.entity {
        Entity::Face(f) => f == outer.id(),
        Entity::Edge(e) => outer.uses().any(|u| u.edge().id() == e),
        _ => false,
    };
    assert!(on_outer, "{w:?}");
    assert!(budget.used() < 1 << 20, "{}", budget.used());
}

/// Both arms of the site agree on two blocks 3 apart across a face: the Prove arm's certified
/// bracket holds the sampled arm's witnessed distance, and only the sampled arm is marked.
#[test]
fn both_arms_of_the_seeded_nearest_agree_on_two_blocks() {
    let a = cuboid([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let b = cuboid([13.0, 2.0, 1.0], [20.0, 7.0, 6.0]);
    let pairs = seeds(&a, &b);
    let seeds = Seeds {
        pairs: &pairs,
        chord: [CHORD, CHORD],
    };
    let run = |proofs: Proofs| {
        faces_nearest(
            &a,
            &faces(&a),
            &b,
            &faces(&b),
            &seeds,
            Aim::Width(1e-9),
            proofs,
            &mut Budget::new(1 << 24),
            &Stop::new(),
        )
        .unwrap()
    };
    let (prove, sample) = (run(Proofs::Prove), run(Proofs::Sample));
    assert!(!prove.is_sampled() && sample.is_sampled());
    let (prove, sample) = (prove.settle_with(|_| {}), sample.settle_with(|_| {}));
    let w = sample.witness.unwrap();
    let d = w.a.point.distance(w.b.point);
    assert!((d - 3.0).abs() < 1e-12, "{sample:?}");
    assert!(
        prove.gap.lower() <= d + 1e-9 && d - 1e-9 <= prove.gap.upper(),
        "{prove:?}"
    );
    assert!((prove.gap.upper() - 3.0).abs() < 1e-8, "{prove:?}");
}

/// The class of SolidCraft's `cmd::shaft_spline::tests::
/// a_new_part_takes_its_own_chamfer_on_every_tooth_at_both_ends` (its clearance check between
/// the shaft and its hub, over 200 s in the certified search on the coaxial tooth tips and the
/// hub's major clearance): a rod of radius 14 in a hub's bore of radius 14.3, coaxial, both 20
/// long. Every point of the rod's side is 0.3 from the bore (derived: coaxial cylinders), a
/// continuum; under `Proofs::Sample` the seeded settle gives 0.3 at once.
#[test]
fn a_rod_in_a_coaxial_bore_stands_off_by_the_clearance_under_sample() {
    let rod = cyl([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 14.0, 20.0);
    let hub = cut(
        &cyl([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 25.0, 20.0),
        &cyl([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 14.3, 22.0),
    );
    let pairs = seeds(&rod, &hub);
    let seeds = Seeds {
        pairs: &pairs,
        chord: [CHORD, CHORD],
    };
    let mut budget = Budget::new(1 << 28);
    let d = faces_nearest(
        &rod,
        &faces(&rod),
        &hub,
        &faces(&hub),
        &seeds,
        Aim::Width(1e-7),
        Proofs::Sample,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(d.is_sampled());
    let gap = d.settle_with(|_| {});
    let w = gap.witness.unwrap();
    let dist = w.a.point.distance(w.b.point);
    assert!((dist - 0.3).abs() < 1e-9, "{gap:?}");
    assert!(budget.used() < 1 << 20, "{}", budget.used());
}

/// The sampled arm's distance from `a` to `b` from `pairs`, with its witness points: marked as
/// sampled, nothing proved below it, its upper end the witness's own distance.
fn sampled(a: &Brep, b: &Brep, pairs: &[NearSeed], what: &str) -> (f64, Point3, Point3) {
    let seeds = Seeds {
        pairs,
        chord: [CHORD, CHORD],
    };
    let mut budget = Budget::new(1 << 20);
    let d = faces_nearest(
        a,
        &faces(a),
        b,
        &faces(b),
        &seeds,
        Aim::Width(1e-7),
        Proofs::Sample,
        &mut budget,
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(d.is_sampled(), "{what}");
    let gap = d.settle_with(|_| {});
    let w = gap.witness.unwrap();
    let dist = w.a.point.distance(w.b.point);
    assert_eq!(gap.gap.lower(), 0.0, "{what}");
    assert!(
        gap.gap.upper() >= dist && gap.gap.upper() - dist < 1e-11,
        "{what}: {gap:?}"
    );
    (dist, w.a.point, w.b.point)
}

/// Row PF7091: V's cope leans, so its gap to H runs from 2 - 5e-4 to 2 + 5e-4 along the 40 of
/// the end, less than the display chord: the nearest mesh points say nothing of where it is
/// least, and a round of projections moves 5e-5. The cope's cylinder, of radius 22 about an axis
/// of slope `lean` through H's axis at V's middle, stands `22 sqrt(1 + lean^2) - 20 lean` over
/// H's axis at the end's low side, 20 from V's axis: the least. From all the seeds, and from any
/// one of the end's four sides alone.
#[test]
fn a_leaning_cope_is_nearest_at_its_low_side_from_any_seed() {
    let lean = 2.5e-5_f64;
    let long = (1.0 + lean * lean).sqrt();
    let want = 22.0 * long - 20.0 * lean - 20.0;
    for x in [0.0, 1800.0] {
        let h = tube([x, 0.0, 0.0], [1.0, 0.0, 0.0], 400.0);
        let v = tube([x + 200.0, 0.0, 0.0], [0.0, 1.0, 0.0], 100.0);
        let cutter = cyl(
            [x + 150.0, -50.0 * lean, 0.0],
            [1.0 / long, lean / long, 0.0],
            22.0,
            100.0,
        );
        let v = cut(&v, &cutter);
        let all = seeds(&v, &h);
        let nearest_to = |at: Point3| {
            let far = |s: &NearSeed| s.a.1.distance(at);
            *all.iter().min_by(|s, t| far(s).total_cmp(&far(t))).unwrap()
        };
        let sides = [(-20.0, 0.0), (20.0, 0.0), (0.0, 20.0), (0.0, -20.0)];
        let alone = sides.map(|(dx, z)| {
            let y = (22.0_f64 * 22.0 - z * z).sqrt();
            vec![nearest_to(Point3::new(x + 200.0 + dx, y, z))]
        });
        for (k, pairs) in alone.iter().chain([&all]).enumerate() {
            let turned: Vec<NearSeed> = pairs.iter().map(|s| NearSeed { a: s.b, b: s.a }).collect();
            let what = format!("from {x}, seeds {k}");
            let (d, p, _) = sampled(&v, &h, pairs, &what);
            let (e, _, q) = sampled(&h, &v, &turned, &what);
            for (d, p) in [(d, p), (e, q)] {
                // to the resolution of the body's own rim: the place is where the outer wall
                // and the cope were met, a slope of `lean` away from the distance
                assert!((d - want).abs() < 1e-9, "{what}: {d} against {want}");
                assert!((p.x - (x + 180.0)).abs() < 1e-3, "{what}: {p:?}");
            }
        }
    }
}

/// A rod of radius 5 leaning 1e-5 over a plate, seeded at its high end: nearest at its low end,
/// and where the plate ends first, at the plate's edge. Its axis stands 35 + `gap` over the
/// plate's foot at its low end, so the lowest point of the end's circle is `5 cos` of the lean
/// below that; over the plate's edge, 10 on, the axis is `10 slope` higher, and the edge's
/// distance from the axis is that height times the lean's cosine.
#[test]
fn a_leaning_rod_is_nearest_a_plate_at_its_low_end_or_the_plates_edge() {
    let (gap, slope) = (0.5, 1e-5_f64);
    let long = (1.0 + slope * slope).sqrt();
    let rod = cyl(
        [15.0, 20.0, 35.0 + gap],
        [1.0 / long, 0.0, slope / long],
        5.0,
        30.0,
    );
    let under = |b: &Brep, n: Point3| {
        let near = |s: &(FaceId, Point3)| s.1.distance(n);
        corners(b)
            .into_iter()
            .min_by(|s, t| near(s).total_cmp(&near(t)))
            .unwrap()
    };
    for (from, at, want) in [
        (0.0, 15.0, gap + 5.0 - 5.0 / long),
        (25.0, 25.0, (5.0 + gap + 10.0 * slope) / long - 5.0),
    ] {
        let plate = cuboid([from, 0.0, 0.0], [60.0, 40.0, 30.0]);
        let side = |b: &Brep, want: &dyn Fn(&Surface, Point3) -> bool, p: Point3| {
            let face = b
                .faces()
                .find(|f| want(f.surface(), f.bounding_box().unwrap().mid()))
                .unwrap();
            (face.id(), p)
        };
        let round = side(
            &rod,
            &|s, _| matches!(s, Surface::Cylinder(_)),
            under(&rod, Point3::new(44.0, 20.0, 30.0)).1,
        );
        let top = side(
            &plate,
            &|_, c| (c.z - 30.0).abs() < 1e-3,
            Point3::new(44.0, 20.0, 30.0),
        );
        let what = format!("a plate from {from}");
        let (d, _, p) = sampled(&rod, &plate, &[NearSeed { a: round, b: top }], &what);
        assert!((d - want).abs() < 1e-11, "{what}: {d} against {want}");
        assert!((p.x - at).abs() < 1e-3, "{what}: {p:?}");
        let (d, p, _) = sampled(&plate, &rod, &[NearSeed { a: top, b: round }], &what);
        assert!((d - want).abs() < 1e-11, "{what}: {d} against {want}");
        assert!((p.x - at).abs() < 1e-3, "{what}: {p:?}");
    }
}

/// A rod leaning over a plate, its low end's rim nearest the plate's top: the end's centre is
/// 6 up, and the rim comes down by the radius times the cosine of the axis's lean. The rounds
/// find the far end or the side; only the walk along the rim gives the low point, a place where
/// rounding decides whether a point is inside the end's own face.
#[test]
fn a_rod_leaning_over_a_plate_is_nearest_at_its_ends_rim() {
    let axis = [1.0, 0.2, 0.05_f64];
    let long = axis.iter().map(|x| x * x).sum::<f64>().sqrt();
    let want = 6.0 - 5.0 * (1.0 + 0.2 * 0.2_f64).sqrt() / long;
    let plate = cuboid([0.0; 3], [60.0, 40.0, 25.0]);
    let rod = cyl([15.0, 20.0, 31.0], axis.map(|x| x / long), 5.0, 30.0);
    for (a, b, what) in [
        (&plate, &rod, "plate to rod"),
        (&rod, &plate, "rod to plate"),
    ] {
        let (d, ..) = sampled(a, b, &seeds(a, b), what);
        assert!((d - want).abs() < 1e-9, "{what}: {d} against {want}");
    }
}

/// The coped tube asked by one face, its outer wall or its cope: the pair found is a point of that
/// face, also where it is on the rim the two share, not one of the neighbour nobody asked about.
#[test]
fn a_rim_point_is_on_the_face_that_was_asked() {
    let (h, v) = coped_t();
    let cylinder = |b: &Brep, r: f64, along: usize| -> FaceId {
        let on = |f: &scx_brep::Face<'_>| match f.surface() {
            Surface::Cylinder(c) => {
                let z = c.frame().z();
                let z = [z.x, z.y, z.z];
                (c.radius().mm() - r).abs() < 1e-12 && z[along].abs() > 0.5
            }
            _ => false,
        };
        b.faces().find(on).unwrap().id()
    };
    let to = cylinder(&h, 20.0, 0);
    let all = seeds(&v, &h);
    let chord = [CHORD, CHORD];
    for (face, about, r) in [
        (cylinder(&v, 20.0, 1), 1, 20.0),
        (cylinder(&v, 22.0, 0), 0, 22.0),
    ] {
        let pairs: Vec<NearSeed> = all.iter().copied().filter(|s| s.a.0 == face).collect();
        assert!(!pairs.is_empty());
        let turned: Vec<NearSeed> = pairs.iter().map(|s| NearSeed { a: s.b, b: s.a }).collect();
        let run = |a: &Brep, fa, b: &Brep, fb, pairs: &[NearSeed]| {
            let mut budget = Budget::new(1 << 20);
            let seeds = Seeds { pairs, chord };
            let aim = Aim::Width(1e-7);
            faces_nearest(
                a,
                &[fa],
                b,
                &[fb],
                &seeds,
                aim,
                Proofs::Sample,
                &mut budget,
                &Stop::new(),
            )
            .unwrap()
            .settle_with(|_| {})
            .witness
            .unwrap()
        };
        let there = run(&v, face, &h, to, &pairs);
        let back = run(&h, to, &v, face, &turned);
        for (p, q) in [(there.a.point, there.b.point), (back.b.point, back.a.point)] {
            // within the rim's record of the gap, and on the asked wall to rounding
            assert!((p.distance(q) - 2.0).abs() < 1e-6, "{p:?} {q:?}");
            let from = if about == 1 {
                scx_num::fmath::hypot(p.x - 200.0, p.z)
            } else {
                scx_num::fmath::hypot(p.y, p.z)
            };
            assert!((from - r).abs() < 1e-11, "{p:?} on {r}: {from}");
        }
    }
}

/// The witness a rim's walk gives is on a face, and says so: the rim is a spline fitted to the
/// two walls that meet there, and its own curve passes the point by the fit's error. V's cope leans
/// toward no plane of symmetry, so its low place is at no point the fit was made to pass. The least
/// gap is read off the exact rim, V's outer wall on the leaning cylinder, a hundred thousand
/// points round it, and the image may slide along V's wall by the bound its use records. Seeded
/// at the end's high side the rounds stay there; the walk finds the low one.
#[test]
fn a_rim_s_witness_is_on_the_face_it_names() {
    use scx_num::fmath::{hypot, sin_cos};
    let lean = 2.5e-5_f64;
    let h = tube([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], 400.0);
    let mut apart = 0.0_f64;
    for turn in [0.4, 1.1, 2.0, -0.7] {
        let (s, c) = sin_cos(turn);
        let long = (1.0 + lean * lean).sqrt();
        let d = [1.0 / long, lean * c / long, lean * s / long];
        let v = tube([200.0, 0.0, 0.0], [0.0, 1.0, 0.0], 100.0);
        let base = [200.0 - 50.0 * d[0], -50.0 * d[1], -50.0 * d[2]];
        let v = cut(&v, &cyl(base, d, 22.0, 100.0));
        // a point (x, y, z) of V's outer wall, from V's foot, is 22 from the leaning axis
        let want = (0..100_000)
            .map(|k| {
                let (z, x) = sin_cos(f64::from(k) * core::f64::consts::TAU / 1e5);
                let (x, z) = (20.0 * x, 20.0 * z);
                let mut y = 0.0;
                for _ in 0..20 {
                    let along = x * d[0] + y * d[1] + z * d[2];
                    y = (22.0 * 22.0 + along * along - x * x - z * z).sqrt();
                }
                hypot(y, z) - 20.0
            })
            .fold(f64::INFINITY, f64::min);
        // V's outer wall and H's, and the point of V's rim highest over H with the one below it
        let wall = |b: &Brep, along: usize| {
            let f = b.faces().find(|f| match f.surface() {
                Surface::Cylinder(c) => {
                    let z = c.frame().z().as_vec();
                    (c.radius().mm() - 20.0).abs() < 1e-12 && [z.x, z.y][along].abs() > 0.5
                }
                _ => false,
            });
            f.unwrap().id()
        };
        let (outer, under) = (wall(&v, 1), wall(&h, 0));
        let over = |p: Point3| hypot(p.y, p.z);
        let high = corners(&v)
            .into_iter()
            .filter(|(f, p)| *f == outer && over(*p) < 22.1)
            .map(|(_, p)| p)
            .max_by(|p, q| over(*p).total_cmp(&over(*q)))
            .unwrap();
        let below = 20.0 / over(high);
        let pairs = [NearSeed {
            a: (outer, high),
            b: (under, Point3::new(high.x, high.y * below, high.z * below)),
        }];
        let seeds = Seeds {
            pairs: &pairs,
            chord: [CHORD, CHORD],
        };
        let (fv, fh) = (faces(&v), faces(&h));
        let (budget, stop) = (|| Budget::new(1 << 20), Stop::new());
        let rounds = scx_bodyq::faces_nearest_by_rounds(
            &v,
            &fv,
            &h,
            &fh,
            &seeds,
            Proofs::Sample,
            &mut budget(),
            &stop,
        );
        let far = rounds.unwrap().settle_with(|_| {}).gap.upper();
        let found = faces_nearest(
            &v,
            &fv,
            &h,
            &fh,
            &seeds,
            Aim::Width(1e-7),
            Proofs::Sample,
            &mut budget(),
            &stop,
        );
        let w = found.unwrap().settle_with(|_| {}).witness.unwrap();
        let (p, dist) = (w.a.point, w.a.point.distance(w.b.point));
        let slides = v
            .face(outer)
            .unwrap()
            .uses()
            .filter_map(|u| u.bound().map(|b| b.acc.length().mm()))
            .fold(1e-9, f64::max);
        assert!(slides < 1e-5, "{turn}: {slides}");
        assert!(
            (dist - want).abs() < slides,
            "{turn}: {dist}, exactly {want}, to {slides}"
        );
        assert!(far > want + 1e-5, "{turn}: the rounds alone {far}");
        let Entity::Face(on) = w.a.entity else {
            panic!("{turn}: {w:?}");
        };
        let on = v.face(on).unwrap();
        let Surface::Cylinder(wall) = on.surface() else {
            panic!("{turn}: {w:?}");
        };
        let (from, axis) = (p - wall.frame().origin(), wall.frame().z().as_vec());
        let off = (from - axis * from.dot(axis)).length() - wall.radius().mm();
        assert!(off.abs() < 1e-11, "{turn}: {off} off its face");
        // how near that face's edges' own curves pass
        let curve = on
            .uses()
            .filter_map(|u| match u.edge().shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    let at = |k: u32| {
                        interval.min() + (interval.max() - interval.min()) * f64::from(k) / 1e3
                    };
                    let near = |t: f64| curve.point(t).distance(p);
                    let start = (0..=1000)
                        .map(at)
                        .min_by(|a, b| near(*a).total_cmp(&near(*b)))?;
                    let foot = curve.point_near(p, interval, start, &mut budget(), &stop);
                    foot.unwrap().map(near)
                }
                scx_brep::EdgeShape::Collapsed => None,
            })
            .fold(f64::INFINITY, f64::min);
        assert!(curve < 5e-6, "{turn}: {curve} from the face's edges");
        apart = apart.max(curve);
    }
    assert!(
        apart > 1e-10,
        "the edges' curves pass through every witness: {apart}"
    );
}
