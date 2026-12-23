// Written for solidcorex. Apache-2.0.
//! PF33's checks of the patch index (research 88): a patch blossomed alone is bit for bit
//! the one blossomed with the rest, and on a surface of 16384 patches the search reaches a
//! handful of them yet no point of any patch is nearer than its foot (brute force over
//! every patch).

use super::*;
use scx_num::fmath;
use scx_num::hash::Rng;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::Net;
use scx_nurbs_surface::bezier::patch_at;
use scx_nurbs_surface::patch_tree::patch_box;
use scx_testkit::sample::{self, Knots, Spec, Weights};

/// Random surfaces of every knot and weight kind.
fn randoms(seed: u64) -> Vec<NurbsSurface<3>> {
    let mut rng = Rng::new(seed);
    let mut out = Vec::new();
    for (pu, pv) in [(1, 1), (2, 2), (3, 3), (2, 4), (5, 1)] {
        for knots in [
            Knots::Uniform,
            Knots::Random,
            Knots::Clustered,
            Knots::Multiple,
        ] {
            for weights in [Weights::Unit, Weights::Moderate, Weights::NearZero] {
                let spec = |degree| Spec {
                    degree,
                    count: degree + 4,
                    knots,
                };
                let d = sample::surface::<3>(&mut rng, (spec(pu), spec(pv)), weights);
                let u = KnotVector::new(d.degrees.0, d.knots_u.clone());
                let v = KnotVector::new(d.degrees.1, d.knots_v.clone());
                let (Ok(u), Ok(v)) = (u, v) else { continue };
                let (rows, cols) = (u.point_count(), v.point_count());
                let w = d.weights.clone().map(|w| Net::new(rows, cols, w).unwrap());
                let points = Net::new(rows, cols, d.points.clone()).unwrap();
                if let Ok(n) = NurbsSurface::new(u, v, points, w) {
                    out.push(n);
                }
            }
        }
    }
    assert!(out.len() > 40, "{}", out.len());
    out
}

/// A bicubic of `m` x `m` uniform spans over the unit square, with low bumps; rational
/// with weights between 1 and 2 when `rational`.
fn many_spans(m: usize, rational: bool) -> NurbsSurface<3> {
    let mut knots = vec![0.0; 4];
    knots.extend((1..m).map(|i| i as f64));
    knots.extend([m as f64; 4]);
    let k = m + 3;
    let mut points = Vec::with_capacity(k * k);
    let mut weights = Vec::with_capacity(k * k);
    for i in 0..k {
        for j in 0..k {
            let (x, y) = (i as f64 / (k - 1) as f64, j as f64 / (k - 1) as f64);
            points.push([x, y, 0.05 * fmath::sin(7.0 * x) * fmath::cos(5.0 * y)]);
            weights.push(1.0 + 0.5 * (1.0 + fmath::sin(3.0 * x + 2.0 * y)));
        }
    }
    let u = KnotVector::new(3, knots.clone()).unwrap();
    let v = KnotVector::new(3, knots).unwrap();
    let w = rational.then(|| Net::new(k, k, weights).unwrap());
    NurbsSurface::new(u, v, Net::new(k, k, points).unwrap(), w).unwrap()
}

fn bits(net: &[Hb]) -> Vec<u64> {
    net.iter()
        .flat_map(|(h, e)| h.iter().chain(e).map(|x| x.to_bits()).collect::<Vec<_>>())
        .collect()
}

#[test]
fn a_patch_blossomed_alone_is_the_one_blossomed_with_the_rest() {
    let mut surfaces = randoms(0x33);
    surfaces.push(many_spans(9, true));
    for n in &surfaces {
        let all = patches(n);
        let tree = n.patch_tree();
        assert_eq!(tree.patches().len(), all.len(), "{n:?}");
        assert_eq!(tree.patch_boxes().len(), all.len(), "{n:?}");
        for (at, (patch, &[su, sv])) in all.iter().zip(tree.patches()).enumerate() {
            let alone = patch_at(n, su, sv).unwrap();
            assert_eq!((alone.lo, alone.hi), (patch.lo, patch.hi));
            assert_eq!(alone.degrees, patch.degrees);
            assert_eq!(bits(&alone.net), bits(&patch.net));
            // The kept patch at the tree's position is the same patch, bit for bit, and is
            // shared by a later call and by a clone made after it (PF1931).
            let kept = n.kept_patch(at).unwrap();
            assert_eq!((kept.lo, kept.hi), (patch.lo, patch.hi));
            assert_eq!(bits(&kept.net), bits(&patch.net));
            assert!(std::sync::Arc::ptr_eq(&kept, &n.kept_patch(at).unwrap()));
            assert!(std::sync::Arc::ptr_eq(
                &kept,
                &n.clone().kept_patch(at).unwrap()
            ));
            assert_eq!(tree.patch_boxes()[at], patch_box(n, su, sv));
        }
        assert!(n.kept_patch(all.len()).is_none());
    }
}

/// Whether some point of some patch of `n` is nearer `p` than `d`: each patch's pieces
/// are split until their bounds pass `d` or a corner is within it.
fn any_nearer(n: &NurbsSurface<3>, p: Point3, d: f64) -> bool {
    let mut work: Vec<Piece> = patches(n)
        .iter()
        .map(|patch| Piece::of_patch(patch, p).unwrap())
        .collect();
    let mut steps = 0;
    while let Some(piece) = work.pop() {
        steps += 1;
        assert!(steps < 4_000_000, "the brute force does not end");
        if piece.lb_sq >= d * d {
            continue;
        }
        if piece.corners().iter().any(|(sq, _)| *sq < d * d) {
            return true;
        }
        work.extend(piece.split().unwrap());
    }
    false
}

#[test]
fn a_query_on_16384_patches_reaches_a_handful_and_no_patch_is_nearer() {
    for rational in [false, true] {
        let n = many_spans(128, rational);
        assert_eq!(n.patch_tree().patches().len(), 16384);
        let mut rng = Rng::new(0x16384);
        for _ in 0..4 {
            let mut r = |lo: f64, hi: f64| lo + (hi - lo) * rng.next_f64();
            let p = Point3::new(r(-0.2, 1.2), r(-0.2, 1.2), r(-0.3, 0.3));
            let mut budget = Budget::unlimited();
            let (uv, _) = nearest(&n, p, None, 0.0, &mut budget, &Stop::new()).unwrap();
            let [x, y, z] = n.point(uv.to_array(), ABOVE).unwrap();
            let d = (Point3::new(x, y, z) - p).length();
            // A few hundred units: a handful of patches, not 16384.
            assert!(budget.used() < 2000, "{rational} {p:?}: {}", budget.used());
            // Certified to the gap: nothing nearer by more than 1e-12 of the size.
            assert!(!any_nearer(&n, p, d - 1e-11), "{rational} {p:?} {d}");
        }
    }
}

/// Proved farther than a distance just under the certified nearest one, never than one just
/// over it, on every kind of net.
#[test]
fn a_point_is_farther_than_just_under_its_distance_and_not_than_just_over() {
    let stop = Stop::new();
    let mut rng = Rng::new(0x7134);
    let mut proved = 0;
    for n in randoms(0x7134) {
        for _ in 0..4 {
            let p = Point3::new(
                3.0 * rng.next_signed_unit(),
                3.0 * rng.next_signed_unit(),
                3.0 * rng.next_signed_unit(),
            );
            let budget = &mut Budget::unlimited();
            let (inv, gap) = invert_gapped(&n, p, None, None, 0.0, budget, &stop).unwrap();
            let d = inv.foot().distance;
            if d < 1e-3 {
                continue;
            }
            let near = (d - gap) * (1.0 - 1e-6);
            proved += usize::from(all_farther_than(&n, p, near, budget, &stop).unwrap());
            assert!(!all_farther_than(&n, p, d * (1.0 + 1e-9), budget, &stop).unwrap());
        }
    }
    assert!(proved > 200, "{proved}");
}

/// Row SD157: a search asked to a wider gap (as a gap bracket searched to a width asks)
/// certifies that gap and no less: nothing of the surface is nearer than its foot less the
/// gap, its foot is within that gap of the exact search's, and it spends no more units.
#[test]
fn a_query_asked_to_a_wider_gap_is_certified_to_it_in_no_more_units() {
    for rational in [false, true] {
        let n = many_spans(32, rational);
        let mut rng = Rng::new(0x5d157);
        let (mut exact_units, mut wide_units) = (0, 0);
        for _ in 0..8 {
            let mut r = |lo: f64, hi: f64| lo + (hi - lo) * rng.next_f64();
            let p = Point3::new(r(-0.2, 1.2), r(-0.2, 1.2), r(-0.3, 0.3));
            let dist = |uv: Point2| {
                let [x, y, z] = n.point(uv.to_array(), ABOVE).unwrap();
                (Point3::new(x, y, z) - p).length()
            };
            let mut budget = Budget::unlimited();
            let (uv0, _) = nearest(&n, p, None, 0.0, &mut budget, &Stop::new()).unwrap();
            exact_units += budget.used();
            let wide = 1e-4;
            let mut budget = Budget::unlimited();
            let (uv, gap) = nearest(&n, p, None, wide, &mut budget, &Stop::new()).unwrap();
            wide_units += budget.used();
            assert!(gap >= wide, "{rational} {p:?}: {gap}");
            let (d0, d) = (dist(uv0), dist(uv));
            assert!(d <= d0 + gap, "{rational} {p:?}: {d} {d0} {gap}");
            assert!(!any_nearer(&n, p, d - gap), "{rational} {p:?} {d}");
        }
        assert!(
            wide_units <= exact_units,
            "{rational}: {wide_units} {exact_units}"
        );
    }
}

/// A bicubic of `m` x `m` uniform spans, half a millimetre across and gently curved, its
/// corner at `origin`.
fn far_patch(m: usize, origin: Point3) -> NurbsSurface<3> {
    let mut knots = vec![0.0; 4];
    knots.extend((1..m).map(|i| i as f64));
    knots.extend([m as f64; 4]);
    let k = m + 3;
    let mut points = Vec::with_capacity(k * k);
    for i in 0..k {
        for j in 0..k {
            let (x, y) = (
                0.5 * i as f64 / (k - 1) as f64,
                0.5 * j as f64 / (k - 1) as f64,
            );
            let z = 0.05 * fmath::sin(5.0 * x + 0.3) * fmath::cos(4.0 * y - 0.2);
            points.push([origin.x + x, origin.y + y, origin.z + z]);
        }
    }
    let u = KnotVector::new(3, knots.clone()).unwrap();
    let v = KnotVector::new(3, knots).unwrap();
    NurbsSurface::new(u, v, Net::new(k, k, points).unwrap(), None).unwrap()
}

/// Row PF1836: a query 1.5e-5 mm off a small bicubic net 356 mm from the origin. The gap
/// relative to the size (about 1e-12) is below the rounding the blossomed and shifted net
/// carries into every bound, so a search held to it kept every piece around the foot open
/// down to the ulp, millions of them. Closing a piece at its rounding ([`Piece::rounding`])
/// ends it in a few hundred units, and nothing of the surface is nearer than the foot less
/// the gap the search reports.
#[test]
fn a_query_just_off_a_net_far_from_the_origin_closes_its_pieces_at_their_rounding() {
    let origin = Point3::new(9.7, 16.4, 356.0);
    for m in [1, 4] {
        let n = far_patch(m, origin);
        for (s, t) in [(0.31, 0.62), (0.5, 0.5), (0.77, 0.18)] {
            let uv = [s * m as f64, t * m as f64];
            let j = n.jet::<1>(uv, ABOVE).unwrap();
            let at = |i, k| j.get(i, k).map(|a| Vec3::new(a[0], a[1], a[2])).unwrap();
            let c = at(1, 0).cross(at(0, 1));
            let k = 1.5e-5 / c.length();
            let s0 = at(0, 0);
            let p = Point3::new(s0.x + k * c.x, s0.y + k * c.y, s0.z + k * c.z);
            let mut budget = Budget::new(1 << 20);
            let found = nearest(&n, p, None, 0.0, &mut budget, &Stop::new());
            let (found, gap) = found.unwrap_or_else(|e| panic!("{m} {uv:?}: {e:?}"));
            assert!(gap < 1e-10, "{m} {uv:?}: {gap}");
            let [x, y, z] = n.point(found.to_array(), ABOVE).unwrap();
            let d = (Point3::new(x, y, z) - p).length();
            assert!((d - 1.5e-5).abs() < 1e-9, "{m} {uv:?}: {d}");
            assert!(budget.used() < 20_000, "{m} {uv:?}: {}", budget.used());
            assert!(!any_nearer(&n, p, d - gap), "{m} {uv:?} {d}");
        }
    }
}

/// De Casteljau's two parts of a Bezier line made level by level, each level a new vector:
/// the reference [`split_net`]'s in-place levels must match bit for bit (row SD157).
fn parts_whole(c: &[Hb], step: impl Fn(&Hb, &Hb) -> Hb) -> (Vec<Hb>, Vec<Hb>) {
    let mut level = c.to_vec();
    let (mut lower, mut upper) = (Vec::new(), Vec::new());
    while let (Some(&first), Some(&last)) = (level.first(), level.last()) {
        lower.push(first);
        upper.push(last);
        level = level.windows(2).map(|w| step(&w[0], &w[1])).collect();
    }
    upper.reverse();
    (lower, upper)
}

/// `net` split along `u` or `v` line by line by [`parts_whole`].
fn split_whole(
    net: &[Hb],
    (du, dv): (usize, usize),
    along_u: bool,
    step: impl Fn(&Hb, &Hb) -> Hb + Copy,
) -> (Vec<Hb>, Vec<Hb>) {
    let (mut lower, mut upper) = (net.to_vec(), net.to_vec());
    let (lines, len) = if along_u {
        (dv + 1, du + 1)
    } else {
        (du + 1, dv + 1)
    };
    for line in 0..lines {
        let idx = |t: usize| {
            if along_u {
                t * (dv + 1) + line
            } else {
                line * (dv + 1) + t
            }
        };
        let c: Vec<Hb> = (0..len).map(|t| net[idx(t)]).collect();
        let (a, b) = parts_whole(&c, step);
        for (t, (x, y)) in a.into_iter().zip(b).enumerate() {
            lower[idx(t)] = x;
            upper[idx(t)] = y;
        }
    }
    (lower, upper)
}

/// Row SD157: the nets halved, and split at a fraction, in place are the levels made whole,
/// bit for bit, along either parameter, on every knot and weight kind.
#[test]
fn a_net_split_in_place_is_de_casteljaus_levels_made_whole() {
    for n in &randoms(0x157) {
        for patch in patches(n) {
            let (net, degrees) = (&patch.net, patch.degrees);
            for along_u in [true, false] {
                let (a, b) = halved(net, degrees, along_u);
                let (x, y) = split_whole(net, degrees, along_u, mid);
                assert_eq!((bits(&a), bits(&b)), (bits(&x), bits(&y)), "{n:?}");
                let s = 0.3125;
                let (a, b) = split_at(net, degrees, along_u, s);
                let (x, y) = split_whole(net, degrees, along_u, |p, q| lerp(p, q, s, 0.0, 1.0));
                assert_eq!((bits(&a), bits(&b)), (bits(&x), bits(&y)), "{n:?}");
            }
        }
    }
}

/// Row SD157: a piece split below a target keeps every part whose bound is below it, each
/// with the bound [`Piece::split`] gives it, bit for bit, and drops only parts whose bound
/// is not below it (those whose hull bound alone reached it).
#[test]
fn a_split_below_a_target_keeps_the_parts_whose_bound_is_below_it() {
    let mut rng = Rng::new(0x5d157);
    let (mut kept, mut dropped) = (0_usize, 0_usize);
    for n in &randoms(0x157) {
        let p = {
            let mut r = |lo: f64, hi: f64| lo + (hi - lo) * rng.next_f64();
            Point3::new(r(-2.0, 2.0), r(-2.0, 2.0), r(-2.0, 2.0))
        };
        for patch in patches(n) {
            let mut work = vec![Piece::of_patch(&patch, p).unwrap()];
            for _ in 0..3 {
                let mut next = Vec::new();
                for piece in &work {
                    let all = piece.split().unwrap();
                    let mut sq: Vec<f64> = all.iter().map(|c| c.lb_sq).collect();
                    sq.extend(piece.corners().iter().map(|c| c.0));
                    for &t in &sq {
                        let below = piece.split_below(Some(t)).unwrap();
                        // Each part kept is a part of the whole split, in order, the same.
                        let mut rest = all.iter();
                        for a in &below {
                            let b = rest
                                .find(|b| (b.lo, b.hi) == (a.lo, a.hi))
                                .unwrap_or_else(|| panic!("{n:?} {p:?} {t}"));
                            assert_eq!(a.lb_sq.to_bits(), b.lb_sq.to_bits());
                            assert_eq!(a.flat, b.flat);
                            assert_eq!(bits(&a.net), bits(&b.net));
                        }
                        // Every part below the target is kept.
                        let open = |v: &[Piece]| v.iter().filter(|c| c.lb_sq < t).count();
                        assert_eq!(open(&below), open(&all), "{n:?} {p:?} {t}");
                        kept += below.len();
                        dropped += all.len() - below.len();
                    }
                    next.extend(all);
                }
                work = next;
            }
        }
    }
    // Both arms are reached.
    assert!(kept > 1000 && dropped > 1000, "{kept} {dropped}");
}

/// Row PF2338: a start that is only a local minimum moves nothing. Two ridges run across a
/// bicubic net, one lower than the other; a point above the middle has a foot on each, the
/// higher ridge's the nearest. Newton alone from the lower ridge stays there; the search given that
/// start still searches the whole net, and its foot and gap are the bits it finds with no
/// start, and nothing of the net is nearer than that foot less the gap.
#[test]
fn a_start_at_a_local_minimum_changes_nothing() {
    let m = 12;
    let mut knots = vec![0.0; 4];
    knots.extend((1..m).map(|i| i as f64));
    knots.extend([m as f64; 4]);
    let k = m + 3;
    let ridge = |x: f64, at: f64| fmath::exp(-((x - at) / 0.12) * ((x - at) / 0.12));
    let mut points = Vec::with_capacity(k * k);
    for i in 0..k {
        for j in 0..k {
            let (x, y) = (i as f64 / (k - 1) as f64, j as f64 / (k - 1) as f64);
            points.push([x, y, 0.3 * ridge(x, 0.2) + 0.5 * ridge(x, 0.8)]);
        }
    }
    let u = KnotVector::new(3, knots.clone()).unwrap();
    let v = KnotVector::new(3, knots).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(k, k, points).unwrap(), None).unwrap();
    let p = Point3::new(0.5, 0.5, 2.0);
    let dist = |uv: Point2| {
        let [x, y, z] = n.point(uv.to_array(), ABOVE).unwrap();
        (Point3::new(x, y, z) - p).length()
    };
    let stop = Stop::new();
    let mut budget = Budget::new(1 << 22);
    let low = Point2::new(0.2 * m as f64, 0.5 * m as f64);
    let (local, d_local) = local_foot(&n, p, low, &mut budget, &stop).unwrap().unwrap();
    let (none, gap) = invert_gapped(&n, p, None, None, 0.0, &mut budget, &stop).unwrap();
    let (seeded, gap_seeded) =
        invert_gapped(&n, p, Some(local), None, 0.0, &mut budget, &stop).unwrap();
    let (none, seeded) = (none.foot().at, seeded.foot().at);
    // The start is a foot of the lower ridge, not the nearest.
    assert!(local.x < 0.5 * m as f64, "{local:?}");
    assert!(d_local > dist(none) + 0.05, "{d_local} {}", dist(none));
    // The seeded search is the unseeded one, bit for bit, and certified.
    assert_eq!(
        (seeded.x.to_bits(), seeded.y.to_bits()),
        (none.x.to_bits(), none.y.to_bits())
    );
    assert_eq!(gap_seeded.to_bits(), gap.to_bits());
    assert!(none.x > 0.5 * m as f64, "{none:?}");
    assert!(!any_nearer(&n, p, dist(none) - gap - 1e-12), "{none:?}");
}

/// [`sampled_invert`] of `p` on `n` (no domain) in the sampled arm of a `SurfaceFoot` fork
/// under `Proofs::Sample`, whose licence it takes.
fn sampled_foot(
    n: &NurbsSurface<3>,
    p: Point3,
    near: Option<Point2>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Inversion<Point2>, SurfaceError> {
    use scx_num::cert::{DecisionSite, Proofs};
    let d = Proofs::Sample.fork_decision(
        DecisionSite::SurfaceFoot,
        &mut (budget, stop),
        (),
        |_, ()| -> Result<_, core::convert::Infallible> { unreachable!("Sample runs its arm") },
        |run, licence, ()| {
            let found = sampled_invert(licence, n, p, near, None, tol, run.0, run.1);
            Ok(licence.unproved(found))
        },
    );
    let d = d.unwrap_or_else(|e| match e {});
    assert!(d.is_sampled());
    d.settle_with(|_| {})
}

/// Row PF3627: the pin's global point solve in scx's form (`sampled_invert`, the pin's
/// guesses on the control net, row PF3677, and Newton) finds the certified foot of a point near a bumpy surface of 16384
/// patches, in a few thousand units (a handful of patches, as the certified search), and
/// its foot is placed against the domain as `invert` places it.
#[test]
fn a_sampled_foot_near_the_surface_is_the_certified_one() {
    for rational in [false, true] {
        let n = many_spans(128, rational);
        let mut rng = Rng::new(0x3627);
        let stop = Stop::new();
        let (mut certified_units, mut sampled_units) = (0, 0);
        for _ in 0..8 {
            let mut r = |lo: f64, hi: f64| lo + (hi - lo) * rng.next_f64();
            let (x, y) = (r(0.05, 0.95), r(0.05, 0.95));
            let p = Point3::new(x, y, r(-0.01, 0.01));
            let mut budget = Budget::unlimited();
            let certified = invert(&n, p, None, None, &mut budget, &stop).unwrap();
            certified_units += budget.used();
            let mut budget = Budget::unlimited();
            let sampled = sampled_foot(&n, p, None, 1e-3, &mut budget, &stop).unwrap();
            sampled_units += budget.used();
            assert_eq!(
                matches!(sampled, Inversion::Inside(_)),
                matches!(certified, Inversion::Inside(_))
            );
            let (c, s) = (certified.foot(), sampled.foot());
            assert!(
                (s.distance - c.distance).abs() < 1e-9,
                "{rational} {p:?}: {} {}",
                s.distance,
                c.distance
            );
        }
        assert!(
            sampled_units < 8 * 4000 && certified_units > 0,
            "{rational}: {sampled_units} {certified_units}"
        );
    }
}

/// Rows PF3627, PF3677: the sampled foot takes further starts from the control net's local
/// minima, nearest first, so a query above two ridges, started on the lower one, still finds
/// the higher ridge's foot; and a foot within `tol` of the query takes none.
#[test]
fn a_sampled_foot_takes_further_starts_only_off_the_surface() {
    let m = 16;
    let mut knots = vec![0.0; 4];
    knots.extend((1..m).map(|i| i as f64));
    knots.extend([m as f64; 4]);
    let k = m + 3;
    let ridge = |x: f64, at: f64| fmath::exp(-((x - at) / 0.12) * ((x - at) / 0.12));
    let mut points = Vec::with_capacity(k * k);
    for i in 0..k {
        for j in 0..k {
            let (x, y) = (i as f64 / (k - 1) as f64, j as f64 / (k - 1) as f64);
            points.push([x, y, 0.3 * ridge(x, 0.2) + 0.5 * ridge(x, 0.8)]);
        }
    }
    let u = KnotVector::new(3, knots.clone()).unwrap();
    let v = KnotVector::new(3, knots).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(k, k, points).unwrap(), None).unwrap();
    let stop = Stop::new();
    let p = Point3::new(0.5, 0.5, 2.0);
    let mut budget = Budget::unlimited();
    let certified = *invert(&n, p, None, None, &mut budget, &stop)
        .unwrap()
        .foot();
    let low = Point2::new(0.2 * m as f64, 0.5 * m as f64);
    let mut budget = Budget::unlimited();
    let sampled = *sampled_foot(&n, p, Some(low), 1e-3, &mut budget, &stop)
        .unwrap()
        .foot();
    assert!(
        (sampled.distance - certified.distance).abs() < 1e-9,
        "{} {}",
        sampled.distance,
        certified.distance
    );
    // On the surface: the first foot is within the tolerance and no further start is taken.
    let on = Point3::new(certified.point.x, certified.point.y, certified.point.z);
    let mut budget = Budget::unlimited();
    let foot = *sampled_foot(&n, on, None, 1e-3, &mut budget, &stop)
        .unwrap()
        .foot();
    assert!(foot.distance < 1e-9, "{}", foot.distance);
}

/// Row PF3677 (foot-review-1 N1): points on random surfaces of every degree, knot and
/// weight kind (105 surfaces, 40 points each), and the sampled foot in the pin's start order
/// (the net's nearest triangle, the grid where the net may lie far from its surface, the
/// retry and the net's local minima). Off the surface by more than `tol` for 279 of the 4200,
/// where the pin's global point solve on the same surfaces and points is off for 290 (264
/// of them the same points) and scx's earlier start order (the first leaf's best corner and
/// the leaves after it) for 2532.
#[test]
fn a_sampled_foot_of_a_point_on_a_random_surface_misses_no_more_than_the_pins() {
    let stop = Stop::new();
    let tol = 1e-5;
    let mut surfaces = randoms(0xf00d);
    surfaces.extend(randoms(0xbeef));
    let mut rng = Rng::new(0x3677);
    let (mut total, mut off) = (0, 0);
    for n in &surfaces {
        let d = n.domain();
        for _ in 0..40 {
            let (u, v) = (
                d.x_interval().min() + d.x_interval().length() * rng.next_f64(),
                d.y_interval().min() + d.y_interval().length() * rng.next_f64(),
            );
            let s = n.point([u, v], ABOVE).unwrap();
            let p = Point3::new(s[0], s[1], s[2]);
            let mut budget = Budget::unlimited();
            let found = sampled_foot(n, p, None, tol, &mut budget, &stop).unwrap();
            total += 1;
            if found.foot().distance > tol {
                off += 1;
            }
        }
    }
    assert_eq!(total, 4200);
    assert!(off <= 290, "{off} of {total} off the surface");
}

/// [`all_farther_than`] says yes only of points whose nearest is farther, says it of the plainly
/// far ones, and on a point of the surface stops at the first point within reach: it costs far
/// less than the nearest point does.
#[test]
fn a_surface_is_told_farther_than_a_distance_at_less_than_its_foots_cost() {
    let stop = Stop::new();
    let mut rng = Rng::new(0x7134);
    let (mut asked, mut far, mut told, mut dear) = (0, 0, 0, [0_u64; 2]);
    for n in randoms(0x7134) {
        let (lo, hi) = (n.domain().min(), n.domain().max());
        for off in [0.0, 0.0, 1e-3, 0.3] {
            let uv = [
                lo.x + (hi.x - lo.x) * rng.next_f64(),
                lo.y + (hi.y - lo.y) * rng.next_f64(),
            ];
            let p = Point3::from(n.point(uv, ABOVE).unwrap()) + Vec3::splat(off);
            let d = 1e-5;
            let (mut a, mut b) = (Budget::unlimited(), Budget::unlimited());
            let said = all_farther_than(&n, p, d, &mut a, &stop).unwrap();
            let (inv, gap) = invert_gapped(&n, p, None, None, 1e-9, &mut b, &stop).unwrap();
            let nearest = inv.foot().distance;
            assert!(!said || nearest > d, "{nearest}");
            if off == 0.0 {
                assert!(!said);
                asked += 1;
                dear = [dear[0] + a.used(), dear[1] + b.used()];
            } else if nearest - gap > 3.0 * d {
                far += 1;
                told += usize::from(said);
            }
        }
    }
    assert!(asked > 80 && far > 80, "{asked} {far}");
    assert!(10 * told >= 9 * far, "{told} of {far}");
    assert!(2 * dear[0] < dear[1], "{dear:?}");
}
