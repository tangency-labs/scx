// Written for solidcorex. Apache-2.0.
//! PF33's checks of the patch index (research 88): a patch blossomed alone is bit for bit
//! the one blossomed with the rest, and on a surface of 16384 patches the search reaches a
//! handful of them yet no point of any patch is nearer than its foot (brute force over
//! every patch).

use super::*;
use scx_base::hash::Rng;
use scx_num::fmath;
use scx_nurbs::KnotVector;
use scx_nurbs::bezier_net::{lerp, mid};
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
            let Nearest { uv, .. } = nearest(&n, p, None, 0.0, &mut budget, &Stop::new()).unwrap();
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
            let Nearest { uv: uv0, .. } =
                nearest(&n, p, None, 0.0, &mut budget, &Stop::new()).unwrap();
            exact_units += budget.used();
            let wide = 1e-4;
            let mut budget = Budget::unlimited();
            let Nearest { uv, gap, .. } =
                nearest(&n, p, None, wide, &mut budget, &Stop::new()).unwrap();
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
            let Nearest { uv: found, gap, .. } =
                found.unwrap_or_else(|e| panic!("{m} {uv:?}: {e:?}"));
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

/// Row SD157: the nets halved, and split at a parameter, in place are the levels made whole,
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
                let off = -0.03125;
                let (a, b) = halved_at(net, degrees, along_u, off);
                let (x, y) = split_whole(net, degrees, along_u, |p, q| near_mid(p, q, off));
                assert_eq!((bits(&a), bits(&b)), (bits(&x), bits(&y)), "{n:?}");
                let (t, lo, hi) = (0.9, 0.1, 3.0);
                let (a, b) = split_at(net, degrees, along_u, t, (lo, hi));
                let (x, y) = split_whole(net, degrees, along_u, |p, q| lerp(p, q, t, lo, hi));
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

/// A foot [`proved_foot`] gives is the search's, from any start, on every kind of net; and it
/// gives one for most points beside the last. The search is asked only where there is one to
/// judge, and to a hundredth of the points' height over the surface: a foot on another
/// sheet of the surface is off by more.
#[test]
fn a_foot_proved_alone_is_the_searched_one() {
    let stop = Stop::new();
    let mut rng = Rng::new(0x7135);
    let (mut near, mut asked) = (0, 0);
    for n in randoms(0x7135) {
        let (lo, hi) = (n.domain().min(), n.domain().max());
        for _ in 0..4 {
            let budget = &mut Budget::unlimited();
            let mut at = || {
                Point2::new(
                    lo.x + (hi.x - lo.x) * rng.next_f64(),
                    lo.y + (hi.y - lo.y) * rng.next_f64(),
                )
            };
            let (uv, far) = (at(), at());
            let on = n.point(uv.to_array(), ABOVE).unwrap();
            let p = Point3::from(on) + Vec3::splat(1e-7 * rng.next_signed_unit());
            let close = Point2::new(
                (uv.x + 1e-3 * (hi.x - lo.x)).min(hi.x),
                (uv.y - 1e-3 * (hi.y - lo.y)).max(lo.y),
            );
            asked += 1;
            let found = [close, far].map(|from| proved_foot(&n, p, from, budget, &stop).unwrap());
            near += usize::from(found[0].is_some());
            if found == [None; 2] {
                continue;
            }
            let (inv, gap) = invert_gapped(&n, p, None, None, 1e-9, budget, &stop).unwrap();
            let (d, size) = (inv.foot().distance, 1.0 + p.to_vec().length());
            for got in found.into_iter().flatten() {
                let q = Point3::from(n.point(got.to_array(), ABOVE).unwrap());
                let off = (q - p).length();
                assert!(off <= d + gap + 1e-14 * size, "{off} for {d}");
            }
        }
    }
    assert!(4 * near > asked, "{near} of {asked}");
}

/// `(u, v / 2^50, (u - 1/2)^2)` over `[0, 1] x [0, long]`, `2^50` or 1 long in `v`.
fn long_trough(long: f64) -> NurbsSurface<3> {
    let around = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let across = KnotVector::new(1, vec![0.0, 0.0, long, long]).unwrap();
    let points = [[0.0, 0.25], [0.5, -0.25], [1.0, 0.25]]
        .iter()
        .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    NurbsSurface::new(around, across, Net::new(3, 2, points).unwrap(), None).unwrap()
}

/// Newton that stops short of the foot is no proof of it: a long `v` hid the step still to go
/// in `u`, and the foot came 4.96e-4 off a point ON the surface, its normal turned by 9.7e-4.
#[test]
fn a_foot_newton_stopped_short_of_is_not_proved() {
    let stop = Stop::new();
    let p = Point3::new(9.0 / 16.0, 0.5, 1.0 / 256.0);
    for long in [1.0, 1_125_899_906_842_624.0] {
        let n = long_trough(long);
        let budget = &mut Budget::unlimited();
        let truth = Point2::new(9.0 / 16.0, 0.5 * long);
        let whole = invert(&n, p, None, None, budget, &stop).unwrap().foot().at;
        assert!((whole.x - truth.x).abs() < 1e-9, "{long}: {whole:?}");
        for from in [0.5, 9.0 / 16.0] {
            let from = Point2::new(from, 0.5 * long);
            let got = proved_foot(&n, p, from, budget, &stop).unwrap();
            // Short of the foot beside a long `v` there is no answer, and the search is asked.
            assert!(got.is_some() || (long > 1.0 && from != truth), "{long}");
            if let Some(at) = got {
                assert!((at.x - truth.x).abs() < 1e-9, "{long}: {at:?}");
            }
        }
        // the check itself, whatever Newton does: its first step alone, and the foot
        let short = Point2::new(0.5 + 8.0 / 127.0, 0.5 * long);
        assert!(!sole_foot(&n, p, short, budget, &stop).unwrap(), "{long}");
        assert!(sole_foot(&n, p, truth, budget, &stop).unwrap(), "{long}");
    }
}

/// Three flat strips, `y` along `v`, through `(-2, 1/16)`, `(second, 1/16)`, `(1, 1/32)`
/// and `(-2, -1/16)` in `(x, z)`, over the `u` spans `[0, 1, 2, 2 + last]`; with `back`, over their
/// negatives, the strips in the other order.
fn strips(second: f64, last: f64, back: bool) -> NurbsSurface<3> {
    let end = 2.0 + last;
    let mut knots = vec![0.0, 0.0, 1.0, 2.0, end, end];
    let mut rows = [
        [-2.0, 0.0625],
        [second, 0.0625],
        [1.0, 0.03125],
        [-2.0, -0.0625],
    ];
    if back {
        knots = knots.iter().rev().map(|t| -t).collect();
        rows.reverse();
    }
    let along = KnotVector::new(1, knots).unwrap();
    let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = rows
        .iter()
        .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    NurbsSurface::new(along, across, Net::new(4, 2, points).unwrap(), None).unwrap()
}

/// The foot of `(0, 1/2, 0)` is on the last strip, a third along it, and the first strip has a
/// local one 1/16 off. Over a span three floating point values long the halving comes down to a
/// piece with none inside, whose edges are both farther than 1/16: the first strip's was taken
/// for the only one, with the wrong normal. The foot is the same from either start, whichever
/// way `u` runs, and over a last span 1 long.
#[test]
fn a_foot_between_the_last_two_parameters_of_a_piece_is_not_missed() {
    let stop = Stop::new();
    let p = Point3::new(0.0, 0.5, 0.0);
    let h = 2.0 * f64::EPSILON;
    for (last, at) in [(3.0 * h, h), (1.0, 1.0 / 3.0)] {
        for back in [false, true] {
            let what = format!("{last:e} long, back {back}");
            let n = strips(2.0, last, back);
            let put = |t: f64| Point2::new(if back { -t } else { t }, 0.5);
            let (local, truth) = (put(0.5), put(2.0 + at));
            let budget = &mut Budget::unlimited();
            let off =
                |uv: Point2| (Point3::from(n.point(uv.to_array(), ABOVE).unwrap()) - p).length();
            assert!(off(truth) < 1e-14, "{what}: {}", off(truth));
            assert_eq!(off(local), 0.0625, "{what}");
            assert!(!sole_foot(&n, p, local, budget, &stop).unwrap(), "{what}");
            // Over the short span not even the true foot is proved alone.
            let alone = sole_foot(&n, p, truth, budget, &stop).unwrap();
            assert_eq!(alone, last == 1.0, "{what}");
            let surface = crate::Surface::from(n.clone());
            for from in [None, Some(local), Some(truth)] {
                let got = surface.invert_along(p, from, budget, &stop).unwrap();
                assert!(off(got) < 1e-12, "{what}, {from:?}: {got:?}");
                assert!((got.x - truth.x).abs() < 1e-9, "{what}, {from:?}: {got:?}");
            }
        }
    }
}

/// Over a knot span three floating point values long after two of 1, the corner nearest
/// `(0, 1/2, 0)` leads Newton to a foot 1/16 off, and the point itself is on the last strip: the
/// search finds it, from no start given, and proves nothing farther than it is.
#[test]
fn a_search_misses_no_foot_between_the_values_of_a_short_span() {
    let stop = Stop::new();
    let p = Point3::new(0.0, 0.5, 0.0);
    let h = 2.0 * f64::EPSILON;
    for (last, at) in [(3.0 * h, h), (1.0, 1.0 / 3.0)] {
        for back in [false, true] {
            let what = format!("{last:e} long, back {back}");
            let n = strips(0.5, last, back);
            let x = if back { -2.0 - at } else { 2.0 + at };
            let budget = &mut Budget::unlimited();
            let (inv, gap) = invert_gapped(&n, p, None, None, 0.0, budget, &stop).unwrap();
            let foot = inv.foot();
            assert!(foot.distance < 1e-12, "{what}: {foot:?}");
            assert!((foot.at.x - x).abs() < 1e-9, "{what}: {foot:?}");
            assert!(gap < 1e-10, "{what}: {gap}");
            let far = all_farther_than(&n, p, 0.03, budget, &stop).unwrap();
            assert!(!far, "{what}");
            let far = farther_than(&patches(&n), p, 0.03, budget, &stop).unwrap();
            assert_ne!(far, Some(true), "{what}");
        }
    }
}

/// Over a span one floating point value long the surface between its two edges is at no `uv`:
/// the foot is another strip's, the gap certified reaches the nearer points between, and
/// nothing is proved farther than they are.
#[test]
fn a_gap_holds_what_lies_between_two_neighbouring_parameters() {
    let stop = Stop::new();
    let p = Point3::new(0.0, 0.5, 0.0);
    for back in [false, true] {
        let n = strips(0.5, 2.0 * f64::EPSILON, back);
        let budget = &mut Budget::unlimited();
        let (inv, gap) = invert_gapped(&n, p, None, None, 0.0, budget, &stop).unwrap();
        let d = inv.foot().distance;
        assert!((d - 0.0625).abs() < 1e-12, "{d}");
        assert!(gap >= d && gap < d + 1e-12, "{gap}");
        assert!(!all_farther_than(&n, p, 0.03, budget, &stop).unwrap());
        let far = farther_than(&patches(&n), p, 0.03, budget, &stop).unwrap();
        assert_eq!(far, None);
    }
}

/// Row PF7831 (review 1240X): the gap of a search that met a span one floating point value long
/// is as wide as what that span may hold, and moves no foot into a domain. Over `u` in `[0, 25/32]`
/// the nearest point is 5/64 off, and the foot, 1/16 off at `u = 0.8`, is outside; `invert_gapped`
/// says that a nearer point is not excluded.
#[test]
fn a_wide_gap_moves_no_foot_into_a_domain() {
    let stop = Stop::new();
    let p = Point3::new(0.0, 0.5, 0.0);
    for back in [false, true] {
        let s = crate::Surface::from(strips(0.5, 2.0 * f64::EPSILON, back));
        let put = |t: f64| if back { -t } else { t };
        let end = put(25.0 / 32.0);
        let domain = Extent2d::from_bounds(end.min(0.0), 0.0, end.max(0.0), 1.0).unwrap();
        // The domain's nearest point: x = -2 + 2.5 u = -3/64 there, at z = 1/16.
        let held = (s.point(Point2::new(end, 0.5)) - p).length();
        assert!((held - 5.0 / 64.0).abs() < 1e-15, "{held}");
        let budget = &mut Budget::unlimited();
        let inv = s.invert(p, None, Some(&domain), budget, &stop).unwrap();
        let (same, gap) = s
            .invert_gapped(p, None, Some(&domain), budget, &stop)
            .unwrap()
            .unwrap();
        for inv in [inv, same] {
            assert!(!inv.is_inside(), "back {back}: {inv:?}");
            let foot = inv.into_foot();
            assert!((foot.distance - 0.0625).abs() < 1e-12, "{foot:?}");
            assert!((foot.at.x - put(0.8)).abs() < 1e-9, "{foot:?}");
        }
        assert!((0.0625..0.0625 + 1e-12).contains(&gap), "{gap}");
    }
}

/// Row PF7831 (review 1242Y): a foot at the corner of a unit square, 2^-16 from the domain, is
/// outside it wherever the square lies. Every number is dyadic and every evaluation exact, but a
/// bound of the evaluations' rounding at a coordinate of 2^30 is more than 2^-16.
#[test]
fn a_net_far_out_moves_no_foot_into_a_domain() {
    let stop = Stop::new();
    let far = f64::from(1_u32 << 30);
    let off = 1.0 / 65536.0;
    for [x, y, z] in [[0.0; 3], [0.0, 0.0, far], [far; 3]] {
        for back in [false, true] {
            let what = format!("at {x} {y} {z}, back {back}");
            let mut rows = [0.0, 1.0].map(|u| [[x + u, y, z], [x + u, y + 1.0, z]]);
            let mut ends = [0.0, 1.0];
            let mut kept = [off, 1.0];
            if back {
                rows.reverse();
                ends = [-1.0, 0.0];
                kept = [-1.0, -off];
            }
            let along = KnotVector::new(1, vec![ends[0], ends[0], ends[1], ends[1]]).unwrap();
            let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = Net::new(2, 2, rows.as_flattened().to_vec()).unwrap();
            let s = crate::Surface::from(NurbsSurface::new(along, across, net, None).unwrap());
            let domain = Extent2d::from_bounds(kept[0], 0.0, kept[1], 1.0).unwrap();
            let p = Point3::new(x, y, z);
            let start = if back { -off } else { off };
            let held = (s.point(Point2::new(start, 0.0)) - p).length();
            assert_eq!(held.to_bits(), off.to_bits(), "{what}: {held}");
            let budget = &mut Budget::unlimited();
            let inv = s.invert(p, None, Some(&domain), budget, &stop).unwrap();
            let (same, _) = s
                .invert_gapped(p, None, Some(&domain), budget, &stop)
                .unwrap()
                .unwrap();
            for inv in [inv, same] {
                assert!(!inv.is_inside(), "{what}: {inv:?}");
                let foot = inv.into_foot();
                assert!(foot.distance < 1e-12, "{what}: {foot:?}");
                assert!(foot.at.x.abs() < 1e-12, "{what}: {foot:?}");
            }
        }
    }
}

/// A side that is one point, 1/16 from the query, is a tie for every parameter along it: a foot
/// found there past a domain that holds part of the side is inside, at the same distance, near
/// the origin and where the coordinates' rounding is past the search's relative gap. A span one
/// floating point value long passes through the query, so the gap is wide; the tie does not
/// rest on it.
#[test]
fn a_foot_on_a_collapsed_side_is_held_in_a_domain_beside_a_short_span() {
    let stop = Stop::new();
    let end = 2.0 + 2.0 * f64::EPSILON;
    for shift in [0.0, 1e5 + 0.3] {
        for back in [false, true] {
            let what = format!("shift {shift}, back {back}");
            let mut knots = vec![0.0, 0.0, 1.0, 2.0, end, end];
            let mut rows = [
                [[0.0625, 0.5, 0.0]; 2],
                [[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
                [[1.0, 0.0, 1.0], [1.0, 1.0, 1.0]],
                [[-1.0, 0.0, -1.0], [-1.0, 1.0, -1.0]],
            ];
            if back {
                knots = knots.iter().rev().map(|t| -t).collect();
                rows.reverse();
            }
            let along = KnotVector::new(1, knots).unwrap();
            let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = rows.as_flattened().iter().map(|q| q.map(|x| x + shift));
            let net = Net::new(4, 2, points.collect()).unwrap();
            let n = NurbsSurface::new(along, across, net, None).unwrap();
            let p = Point3::new(shift, 0.5 + shift, shift);
            let near = 1e-15 + 8.0 * f64::EPSILON * shift;
            let budget = &mut Budget::unlimited();
            let (free, gap) = invert_gapped(&n, p, None, None, 0.0, budget, &stop).unwrap();
            let free = free.into_foot();
            assert!(free.at.x.abs() < 1e-9, "{what}: {free:?}");
            assert!((free.distance - 0.0625).abs() <= near, "{what}: {free:?}");
            assert!(gap >= 0.0625 - near, "{what}: {gap}");
            // The part of the side the foot is not on.
            let (lo, hi) = if free.at.y < 0.7 {
                (0.7, 1.0)
            } else {
                (0.0, 0.3)
            };
            let (from, to) = if back { (-1.0, 0.0) } else { (0.0, 1.0) };
            let domain = Extent2d::from_bounds(from, lo, to, hi).unwrap();
            assert!(!domain.contains_point(free.at, 0.0), "{what}: {free:?}");
            let inv = invert(&n, p, None, Some(&domain), budget, &stop).unwrap();
            assert!(inv.is_inside(), "{what}: {inv:?}");
            let foot = inv.into_foot();
            assert!(domain.contains_point(foot.at, 0.0), "{what}: {foot:?}");
            assert!((foot.distance - 0.0625).abs() <= near, "{what}: {foot:?}");
        }
    }
}

/// Each part of a split holds the surface at its own ends, to its coefficients' errors, on a
/// span three floating point values long, whose midpoints are a sixth of it off its middles.
#[test]
fn a_parts_net_ends_at_its_own_parameters() {
    let h = 2.0 * f64::EPSILON;
    let n = strips(2.0, 3.0 * h, false);
    let patch = n.kept_patch(2).unwrap();
    let mut work = vec![Piece::of_patch(&patch, Point3::new(0.0, 0.0, 0.0)).unwrap()];
    let mut ends = Vec::new();
    while let Some(b) = work.pop() {
        if !b.collapses() {
            work.extend(b.split().unwrap());
            continue;
        }
        for (t, k) in [(b.lo.x, b.index(0, 0)), (b.hi.x, b.index(1, 0))] {
            // x runs from 1 to -2 over the three steps of the span.
            let (step, c) = ((t - 2.0) / h, b.net[k]);
            assert!((c.0[0] - (1.0 - step)).abs() <= c.1[0], "{step}: {c:?}");
            assert!(c.1[0] < 1e-14, "{c:?}");
            ends.push(step);
        }
    }
    for step in [0.0, 1.0, 2.0, 3.0] {
        assert!(ends.contains(&step), "{step}: {ends:?}");
    }
}

/// The midpoint's offset from the middle, where the sum is rounded, where its half is (three of
/// the least subnormals long), and where neither is.
#[test]
fn a_midpoint_is_told_from_the_middle() {
    let h = 2.0 * f64::EPSILON;
    let sixth = 1.0 / 6.0;
    assert!((off_half(2.0, 2.0 + 3.0 * h) - sixth).abs() < 1e-15);
    assert!((off_half(-2.0 - 3.0 * h, -2.0) + sixth).abs() < 1e-15);
    let least = f64::from_bits(1);
    assert!((off_half(0.0, 3.0 * least) - sixth).abs() < 1e-15);
    assert_eq!(off_half(2.0, 2.0 + 2.0 * h), 0.0);
    assert_eq!(off_half(0.0, 1.0), 0.0);
    // Ends further apart than the largest number: the sum loses 2^970, a 2^-54 of the range,
    // and the middle half of that. A share of the range too small for a number is not none.
    let two_to = |n: i64| f64::from_bits(u64::try_from(1023 + n).unwrap() << 52);
    let far = off_half(-(two_to(970) + two_to(918)), f64::MAX);
    assert!((far / two_to(-55) + 1.0).abs() < 1e-9, "{far:e}");
    assert_eq!(off_half(least, two_to(1000)), -f64::MIN_POSITIVE);
}

/// A flat 2^-16 over the origin at a weight so small that its height is stored as zero: it passes
/// through the origin, and is not told to be farther than 2^-17. The control points' box alone
/// said it was (row PF8613).
#[test]
fn a_patch_whose_numerators_underflow_is_not_told_farther() {
    let high = 1.0 / 65_536.0;
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = Net::new(
        2,
        2,
        vec![
            [-1.0, -1.0, high],
            [-1.0, 1.0, high],
            [1.0, -1.0, high],
            [1.0, 1.0, high],
        ],
    )
    .unwrap();
    let far = |w: f64| {
        let weights = Net::new(2, 2, vec![w; 4]).unwrap();
        let n = NurbsSurface::new(k(), k(), points.clone(), Some(weights)).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        all_farther_than(
            &n,
            Point3::new(0.0, 0.0, 0.0),
            high / 2.0,
            &mut budget,
            &stop,
        )
        .unwrap()
    };
    assert!(!far(f64::from_bits(1 << 14)));
    assert!(far(0.7));
}

/// Row `PF6060`: on a net that repeats, the line where one copy meets the next holds no foot back. A
/// rod of radius 10 as a net over its whole turn, with its period: Newton from one side of that
/// line finds the foot of a point beside it on the other, either way over, from a start on the line
/// at either end, and from one a turn or two off. With no period the same net ends there, and
/// so does the search.
#[test]
fn a_foot_over_the_line_a_net_repeats_at_is_found() {
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs_surface::ParamAxis;

    let turn = 10.0 * core::f64::consts::TAU;
    let rod = crate::Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
    let open = rod
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, turn, 20.0).unwrap())
        .unwrap();
    let round = open.clone().with_period(ParamAxis::U).unwrap();
    let from = |n: &NurbsSurface<3>, p: Point3, u: f64| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        local_foot(n, p, Point2::new(u, 9.0), &mut budget, &stop)
            .unwrap()
            .unwrap()
    };
    // the points 0.3 rad either side of the line, 2 off the rod, and starts on the other side
    for (angle, starts) in [
        (
            0.3_f64,
            [turn - 2.0, turn, 0.0, 2.0 - turn, 3.0 * turn - 2.0],
        ),
        (-0.3, [2.0, 0.0, turn, turn + 2.0, 2.0 - 2.0 * turn]),
    ] {
        let p = Point3::new(12.0 * fmath::cos(angle), 12.0 * fmath::sin(angle), 10.0);
        for u in starts {
            let (uv, d) = from(&round, p, u);
            assert!(
                (d - 2.0).abs() < 1e-9 && uv.x >= 0.0 && uv.x <= turn,
                "{angle} from {u}: {uv:?} at {d}"
            );
        }
        let (uv, d) = from(&open, p, starts[0]);
        assert!(d > 2.1 && (uv.x == 0.0 || uv.x == turn), "{uv:?} at {d}");
    }
}

/// Row `PF6060`: a foot on the line a net repeats at is given at the end it was looked for from, on the
/// wall and off it: which side of the line rounding puts it on throws it to neither end.
#[test]
fn a_foot_on_the_line_a_net_repeats_at_keeps_its_end() {
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs_surface::ParamAxis;

    for (r, tilt) in [(10.0, 0.0), (0.7, 0.3), (33.3, 1.1), (4.1, 2.0)] {
        let axis = Vec3::new(fmath::sin(tilt), 0.3, fmath::cos(tilt));
        let frame = Frame::new(Point3::new(17.0, -3.1, 0.7), axis, Vec3::Y).unwrap();
        let rod = crate::Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
        let turn = r * core::f64::consts::TAU;
        let round = rod
            .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, turn, 20.0).unwrap())
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap();
        for v in [1.7, 9.3, 14.9] {
            for off in [0.8, 1.0, 1.3] {
                let p = frame.origin() + frame.x().as_vec() * (r * off) + frame.z().as_vec() * v;
                for (from, end) in [
                    (0.01 * r, 0.0),
                    (0.0, 0.0),
                    (turn, turn),
                    (turn - 0.01 * r, turn),
                ] {
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let start = Point2::new(from, v + 0.1);
                    let (uv, d) = local_foot(&round, p, start, &mut budget, &stop)
                        .unwrap()
                        .unwrap();
                    assert!(
                        (uv.x - end).abs() < 1e-6 * r && (d - r * (off - 1.0).abs()).abs() < 1e-9,
                        "r {r} v {v} off {off} from {from}: {uv:?} at {d}"
                    );
                }
            }
        }
    }
}

/// The part of a net asked how far it is from a point pays and polls before it reads: a tube of six
/// flat walls, 5,000 spans up it, a point 0.03 off the first wall. Of one span the knots are searched and one
/// patch is cut; of all none is, for they are too many; and nothing is read past the grant or a stop.
#[test]
fn a_clip_is_read_only_as_it_is_paid_for() {
    const SPANS: u32 = 5000;
    let ring = [
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [0.0, 0.0],
    ];
    let up_it = |j: u32| f64::from(j) / f64::from(SPANS);
    let points = (ring.iter())
        .flat_map(|&[x, z]| (0..=SPANS).map(move |j| [x, x + up_it(j), z]))
        .collect();
    let u = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 6.0];
    let v = [0.0].into_iter().chain((0..=SPANS).map(up_it)).chain([1.0]);
    let n = NurbsSurface::new(
        KnotVector::new(1, u.to_vec()).unwrap(),
        KnotVector::new(1, v.collect()).unwrap(),
        Net::new(7, SPANS as usize + 1, points).unwrap(),
        None,
    )
    .unwrap();
    let p = Point3::new(0.0, 0.50005, 0.03);
    let ask = |spans: [u32; 2], d: f64, grant: u64, stop: &Stop| {
        let [from, to] = spans.map(up_it);
        let clip = Extent2d::from_bounds(0.0, from, 0.9, to).unwrap();
        let (mut knots, mut patches) = (0_u64, 0_u64);
        let mut seen = |read| match read {
            Read::Knot => knots += 1,
            Read::Patch => patches += 1,
        };
        let mut budget = Budget::new(grant);
        let told = clip_farther_than(&n, &clip, (p, d), &mut budget, stop, &mut seen);
        (told, knots, patches, budget.used())
    };
    let (run, stopped) = (Stop::new(), Stop::new());
    stopped.set();
    // a search over 5,003 knots reads 14 of them at most
    let one = [2500, 2501];
    for (d, far) in [(0.02, true), (0.031, false)] {
        let (told, knots, patches, _) = ask(one, d, 1 << 20, &run);
        assert_eq!(told.unwrap(), Some(far), "{d}");
        assert!(knots <= 2 * 14 && patches == 1, "{d}: {knots} {patches}");
    }
    // sixteen spans: as many patches, each cut in its turn
    let (told, knots, patches, whole) = ask([2492, 2508], 0.02, 1 << 20, &run);
    assert_eq!(told.unwrap(), Some(true));
    assert!(knots <= 17 * 14 && patches == 16, "{knots} {patches}");
    // of all the spans: declined at the most, no patch cut
    let all = [0, SPANS];
    let (told, knots, patches, paid) = ask(all, 0.02, 1 << 20, &run);
    assert_eq!(told.unwrap(), None);
    assert!(
        knots <= 258 * 14 && patches == 0 && paid <= 258,
        "{knots} {patches} {paid}"
    );
    for spans in [one, [2492, 2508], all] {
        let (told, knots, patches, used) = ask(spans, 0.02, 1 << 20, &stopped);
        assert!(matches!(told, Err(SurfaceError::Stopped)));
        assert!(
            (knots, patches) == (0, 0) && used <= 1,
            "{spans:?}: {knots} {patches}"
        );
        let (told, knots, patches, _) = ask(spans, 0.02, 0, &run);
        assert!(matches!(told, Err(SurfaceError::Exhausted(_))));
        assert_eq!((knots, patches), (0, 0), "{spans:?}");
    }
    for grant in 0..whole {
        let (told, knots, patches, _) = ask([2492, 2508], 0.02, grant, &run);
        assert!(matches!(told, Err(SurfaceError::Exhausted(_))), "{grant}");
        assert!(
            knots <= 14 * grant && patches <= grant,
            "{grant}: {knots} {patches}"
        );
    }
}
