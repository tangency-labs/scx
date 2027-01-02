// Written for solidcorex. Apache-2.0.
//! The pin's `srf_deviation` tests, on the patch form (knots that differ both ways) as well as
//! on paired lines, and rational surfaces.

use super::*;

type S = NurbsSurface<3>;

fn clamped_uniform(n: usize, p: usize) -> Vec<f64> {
    let inner = n - p;
    let mut k = vec![0.0; p + 1];
    k.extend((1..inner).map(|j| j as f64 / inner as f64));
    k.extend(vec![1.0; p + 1]);
    k
}

/// A bicubic on a 5 x 4 net over [0, 1]², a gentle hill (the pin's).
fn hill_points() -> Vec<[f64; 3]> {
    let mut pts = Vec::new();
    for i in 0..5_u32 {
        for j in 0..4_u32 {
            let (x, y) = (f64::from(i) * 2.0, f64::from(j) * 3.0);
            let z = f64::from((i * j) % 3) - 0.5 * f64::from(j);
            pts.push([x, y, z]);
        }
    }
    pts
}

fn surface(points: Vec<[f64; 3]>, weights: Option<Vec<f64>>, u_end: f64) -> S {
    let u: Vec<f64> = clamped_uniform(5, 3).iter().map(|t| t * u_end).collect();
    let u = KnotVector::new(3, u).unwrap();
    let v = KnotVector::new(3, clamped_uniform(4, 3)).unwrap();
    let w = weights.map(|w| Net::new(5, 4, w).unwrap());
    NurbsSurface::new(u, v, Net::new(5, 4, points).unwrap(), w).unwrap()
}

fn hill() -> S {
    surface(hill_points(), None, 1.0)
}

/// `s` with knots inserted along u and its degree raised along v: knots that differ both ways
/// from `s`'s, so the patch form is taken.
fn refined(s: &S) -> S {
    s.insert_knot(ParamAxis::U, 0.3, 1)
        .unwrap()
        .insert_knot(ParamAxis::U, 0.7, 2)
        .unwrap()
        .elevate(ParamAxis::V, 2)
        .unwrap()
}

/// The largest sampled distance over a 41 x 41 grid.
fn sampled(a: &S, b: &S) -> f64 {
    let mut most = 0.0_f64;
    for i in 0..=40 {
        for j in 0..=40 {
            let uv = [f64::from(i) / 40.0, f64::from(j) / 40.0];
            let p = a.point(uv, [Approach::Below; 2]).unwrap();
            let q = b.point(uv, [Approach::Below; 2]).unwrap();
            let d = p
                .iter()
                .zip(q)
                .map(|(x, y)| (x - y) * (x - y))
                .sum::<f64>()
                .sqrt();
            most = most.max(d);
        }
    }
    most
}

#[test]
fn a_surface_is_no_distance_from_itself_or_its_refinements() {
    let s = hill();
    assert!(s.distance(&s).unwrap() < 1e-12);
    let more = s.insert_knot(ParamAxis::U, 0.3, 1).unwrap();
    let higher = s.elevate(ParamAxis::V, 2).unwrap();
    let both = refined(&s);
    for other in [&more, &higher, &both] {
        let d = s.distance(other).unwrap();
        assert!(d < 1e-12, "{d}");
        let d = other.distance(&s).unwrap();
        assert!(d < 1e-12, "{d}");
    }
}

#[test]
fn a_moved_control_point_is_bounded_by_its_move_and_holds_every_sampled_gap() {
    let s = hill();
    let mut pts = hill_points();
    pts[2 * 4 + 1][2] += 1.0;
    let m = surface(pts, None, 1.0);
    // paired lines, then the patch form against a refinement of the moved surface
    for other in [m.clone(), refined(&m)] {
        let d = s.distance(&other).unwrap();
        assert!(d <= 1.0 + 1e-12, "{d}");
        let seen = sampled(&s, &other);
        assert!(seen <= d, "{seen} past {d}");
        assert!(seen > 0.1, "{seen}");
    }
}

#[test]
fn the_bound_follows_the_surfaces_size_not_their_place() {
    let far_points: Vec<[f64; 3]> = hill_points()
        .into_iter()
        .map(|[x, y, z]| [x + 1e9, y, z])
        .collect();
    let far = surface(far_points, None, 1.0);
    let d = far.distance(&far).unwrap();
    assert!(d < 1e-9, "{d}");
    // a refinement rounds at the place's magnitude, and the bound is of that rounding's size,
    // not the place's (a sampled gap there is the evaluation's own rounding, not a truth)
    let r = refined(&far);
    let d = far.distance(&r).unwrap();
    assert!(d < 1e-5, "{d}");
}

#[test]
fn rational_surfaces_are_bounded_through_their_homogeneous_forms() {
    let s = hill();
    let unit = surface(hill_points(), Some(vec![1.0; 20]), 1.0);
    // within the rounding of the cross form's products (it counts more steps than the
    // homogeneous form did)
    let d = s.distance(&refined(&unit)).unwrap();
    assert!(d < 1e-11, "{d}");
    let mut w = vec![1.0; 20];
    w[2 * 4 + 1] = 2.0;
    let heavy = surface(hill_points(), Some(w), 1.0);
    let other = refined(&heavy);
    let d = s.distance(&other).unwrap();
    let seen = sampled(&s, &other);
    assert!(seen > 0.1 && seen <= d, "{seen} against {d}");
    let d = other.distance(&s).unwrap();
    assert!(seen <= d, "{seen} against {d}");
}

#[test]
fn surfaces_on_different_domains_are_refused_by_direction() {
    let s = hill();
    let wide = surface(hill_points(), None, 2.0);
    let e = s.distance(&wide).unwrap_err();
    assert!(
        matches!(
            e,
            NurbsSurfaceError::Deviation {
                axis: ParamAxis::U,
                cause: DeviationError::Domains { .. }
            }
        ),
        "{e:?}"
    );
}

/// A quarter cylinder of radius 5 and height 10 (rational quadratic across, a line along).
fn quarter() -> S {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(
            3,
            2,
            vec![
                [5.0, 0.0, 0.0],
                [5.0, 0.0, 10.0],
                [5.0, 5.0, 0.0],
                [5.0, 5.0, 10.0],
                [0.0, 5.0, 0.0],
                [0.0, 5.0, 10.0],
            ],
        )
        .unwrap(),
        Some(Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap()),
    )
    .unwrap()
}

/// The quarter cylinder fitted by a polynomial cubic on `spans` uniform spans across (the
/// line along kept), by least squares through 4 samples a control point plus one.
fn cubic_refit(spans: usize) -> S {
    let q = quarter();
    let n = spans + 3;
    let m = 4 * n + 1;
    let ku = KnotVector::new(3, clamped_uniform(n, 3)).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let u: Vec<f64> = (0..m).map(|i| i as f64 / (m - 1) as f64).collect();
    let v = vec![0.0, 0.5, 1.0];
    let mut grid = Vec::new();
    for &s in &u {
        for &t in &v {
            let a = if s == 0.0 {
                Approach::Above
            } else {
                Approach::Below
            };
            let b = if t == 0.0 {
                Approach::Above
            } else {
                Approach::Below
            };
            grid.push(q.point([s, t], [a, b]).unwrap());
        }
    }
    let grid = Net::new(m, 3, grid).unwrap();
    crate::fit::least_squares_on(&grid, &ku, &kv, &u, &v).unwrap()
}

/// A polynomial refit of a rational surface is bounded near its true gap through the cross
/// form, where the homogeneous bound (the weights' difference over the least weight) is
/// many times the gap; the bound holds every sampled gap, either way round.
#[test]
fn a_polynomial_refit_of_a_rational_surface_is_bounded_near_its_gap() {
    let q = quarter();
    for spans in [1, 4] {
        let fit = cubic_refit(spans);
        let seen = sampled(&q, &fit);
        let d = fit.distance(&q).unwrap();
        let back = q.distance(&fit).unwrap();
        assert!(seen <= d && seen <= back, "{seen} past {d} or {back}");
        assert!(
            d <= 10.0 * seen && back <= 10.0 * seen,
            "{spans}: {d} {back} against {seen}"
        );
        // the homogeneous bound for the same pair, as distance_along gives it
        let loose = fit.distance_along(&q, ParamAxis::U).unwrap();
        assert!(loose > 10.0 * d, "{spans}: {loose} against {d}");
    }
}

/// One rational surface with its weights scaled is the same surface: the cross form is zero
/// there up to rounding, where the homogeneous bound sees the weights' difference.
#[test]
fn a_rational_surface_with_its_weights_scaled_is_no_distance_from_itself() {
    let q = quarter();
    let w = q.weights().unwrap().map(|x| 3.0 * x);
    let scaled = NurbsSurface::new(
        q.knot_vector(ParamAxis::U).clone(),
        q.knot_vector(ParamAxis::V).clone(),
        q.points().clone(),
        Some(w),
    )
    .unwrap();
    let d = q.distance(&scaled).unwrap();
    assert!(d < 1e-10, "{d}");
    let loose = q.distance_along(&scaled, ParamAxis::U).unwrap();
    assert!(loose > 1.0, "{loose}");
    let r = refined(&scaled);
    let d = q.distance(&r).unwrap();
    assert!(d < 1e-10, "{d}");
}

/// `s` moved by `by` along x.
fn moved_x(s: &S, by: f64) -> S {
    let net = s.points().map(|&[x, y, z]| [x + by, y, z]);
    NurbsSurface::new(
        s.knot_vector(ParamAxis::U).clone(),
        s.knot_vector(ParamAxis::V).clone(),
        net,
        s.weights().cloned(),
    )
    .unwrap()
}

/// A quarter cylinder of radius `rho`, 2 high, and the polynomial surface on its own points: a
/// parabola carried up. Halfway round the circle is at `rho (1/√2, 1/√2)` and the parabola at
/// `rho (3/4, 3/4)`, `(3√2/4 - 1) rho` apart.
fn arc_and_parabola(rho: f64) -> (S, S, f64) {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts: Vec<[f64; 3]> = [[rho, 0.0], [rho, rho], [0.0, rho]]
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 2.0]])
        .collect();
    let net = Net::new(3, 2, pts).unwrap();
    let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
    let arc = NurbsSurface::new(ku.clone(), kv.clone(), net.clone(), Some(weights)).unwrap();
    let parabola = NurbsSurface::new(ku, kv, net, None).unwrap();
    (
        arc,
        parabola,
        (0.75 * core::f64::consts::SQRT_2 - 1.0) * rho,
    )
}

/// The pin's `a_quarter_cylinder_is_bounded_from_its_parabola_and_refined_towards_the_gap`
/// (#34756): refined to the deepest the bound is within a tenth of the largest sampled gap; a
/// `want` between that and the whole patch's bound is reached; and no bound is under the gap.
#[test]
fn a_quarter_cylinder_is_bounded_from_its_parabola_and_refined_towards_the_gap() {
    let (arc, parabola, halfway) = arc_and_parabola(10.0);
    let seen = sampled(&arc, &parabola);
    assert!(seen >= halfway - 1e-12, "{seen} {halfway}");
    let whole = arc.distance(&parabola).unwrap();
    let refined = arc.distance_within(&parabola, 0.0).unwrap();
    for d in [whole, refined] {
        assert!(d >= seen && d >= halfway, "{d} {seen} {halfway}");
    }
    assert!(refined < whole, "{refined} {whole}");
    assert!(refined <= 1.1 * seen, "{refined} {seen}");
    let want = 0.5 * (refined + whole);
    let reached = arc.distance_within(&parabola, want).unwrap();
    assert!(refined <= reached && reached <= want, "{reached} {want}");
    let back = parabola.distance_within(&arc, 0.0).unwrap();
    assert!(back >= halfway && back <= 1.1 * seen, "{back}");
}

/// The pin's `a_rational_surface_of_equal_weights_is_no_distance_from_its_net` and
/// `a_far_surface_carries_no_rounding_of_its_place` (#34756): weights all 2 are the unweighted
/// net, to the rounding of its size, at the origin and `1e9` from it.
#[test]
fn a_rational_surface_of_equal_weights_is_no_distance_from_its_net() {
    let s = hill();
    let r = surface(hill_points(), Some(vec![2.0; 20]), 1.0);
    for by in [0.0, 1e9] {
        for want in [0.0, f64::INFINITY] {
            let d = moved_x(&r, by)
                .distance_within(&moved_x(&s, by), want)
                .unwrap();
            assert!(d < 1e-11, "{by}, {want}: {d}");
        }
    }
}

/// The pin's `far_apart_weights_are_bounded_soundly` (#34756): one weight of 1e4 or 1e-6 among
/// ones still gives a finite bound of at least every sampled gap.
#[test]
fn far_apart_weights_are_bounded_soundly() {
    let s = hill();
    for heavy in [1e4, 1e-6] {
        let mut w = vec![1.0; 20];
        w[2 * 4 + 1] = heavy;
        let r = surface(hill_points(), Some(w), 1.0);
        let seen = sampled(&r, &s);
        for want in [0.0, 0.01, f64::INFINITY] {
            let d = r.distance_within(&s, want).unwrap();
            assert!(d.is_finite() && d >= seen, "{heavy}, {want}: {d} {seen}");
        }
    }
}

/// The pin's `a_subnormal_surface_is_bounded_soundly` (#34756): the absolute rounding of a
/// radius of 1e-310 is counted.
#[test]
fn a_subnormal_surface_is_bounded_soundly() {
    let (arc, parabola, halfway) = arc_and_parabola(1e-310);
    for want in [0.0, f64::INFINITY] {
        let d = arc.distance_within(&parabola, want).unwrap();
        assert!(d >= halfway, "{d} {halfway}");
    }
}

/// The pin's `the_rational_bound_follows_the_size_not_the_place` (#34756).
#[test]
fn the_rational_bound_follows_the_size_not_the_place() {
    let (arc, parabola, _) = arc_and_parabola(10.0);
    let near = arc.distance(&parabola).unwrap();
    let far = moved_x(&arc, 1e6)
        .distance(&moved_x(&parabola, 1e6))
        .unwrap();
    assert!((far - near).abs() <= 1e-6 * near, "{far} {near}");
}

/// `2^26`.
const TWO_26: f64 = 67_108_864.0;

/// The unit bilinear patch `(u, y, v)` moved by `by`, its corners by rows of u.
fn flat(y: f64, by: [f64; 3]) -> Net<[f64; 3]> {
    let at = |u: f64, v: f64| [u + by[0], y + by[1], v + by[2]];
    let corners = vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)];
    Net::new(2, 2, corners).unwrap()
}

/// The bilinear surface on `net`, on its points or, weighted, on both.
fn bilinear(net: Net<[f64; 3]>, weights: Option<[f64; 4]>) -> S {
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let w = weights.map(|w| Net::new(2, 2, w.to_vec()).unwrap());
    NurbsSurface::new(k.clone(), k, net, w).unwrap()
}

/// The largest coordinate gap at a corner between the surface `r` is, `H / w` on its stored
/// homogeneous points, and the polynomial patch on `net`: `(H - w P) / w`, the difference of
/// two nearby numbers exact.
fn corner_gap(r: &S, net: &Net<[f64; 3]>) -> f64 {
    let (h, w) = (r.weighted_points().unwrap(), r.weights().unwrap());
    let mut most = 0.0_f64;
    for ((h, &w), p) in h.points().iter().zip(w.points()).zip(net.points()) {
        for (&h, &p) in h.iter().zip(p) {
            let (product, rest) = two_prod(w, p);
            most = most.max((((h - product) - rest) / w).abs());
        }
    }
    most
}

/// The stored homogeneous points are the surface. At `y = 3 2^26` the stored `1.3 y` is above
/// the product by exactly `2^-26`, so the patch weighted 1.3 lies `2^-26 / 1.3 = 1.14624e-8`
/// off its own points everywhere: a bound under that is false, and `want = 1e-9` is not met.
#[test]
fn the_rounding_of_the_stored_homogeneous_points_is_in_the_bound() {
    let net = flat(3.0 * TWO_26, [0.0; 3]);
    let r = bilinear(net.clone(), Some([1.3; 4]));
    let p = bilinear(net.clone(), None);
    let gap = 1.0 / TWO_26 / 1.3;
    assert_eq!(corner_gap(&r, &net), gap);
    for want in [0.0, 1e-9, f64::INFINITY] {
        for d in [r.distance_within(&p, want), p.distance_within(&r, want)] {
            let d = d.unwrap();
            assert!(d >= gap && d <= 1.001 * gap, "{want}: {d} {gap}");
        }
    }
}

/// The same from homogeneous points: `1.3 y` one step up is `3 2^-26` above the product, and the
/// point read back from it, `y + 2^-25`, is `3 2^-26 / 1.3 - 2^-25 = 4.58497e-9` short of it.
#[test]
fn a_surface_from_homogeneous_points_is_bounded_from_them() {
    let y = 3.0 * TWO_26;
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let weighted = flat(y, [0.0; 3]).map(|&[x, _, z]| [1.3 * x, (1.3 * y).next_up(), 1.3 * z]);
    let weights = Net::new(2, 2, vec![1.3; 4]).unwrap();
    let r = NurbsSurface::from_homogeneous(k(), k(), weighted, weights).unwrap();
    let net = r.points().clone();
    assert_eq!(net, flat(y + 2.0 / TWO_26, [0.0; 3]));
    let gap = corner_gap(&r, &net);
    assert!((gap - 4.584_972_675e-9).abs() < 1e-17, "{gap}");
    let p = bilinear(net, None);
    for want in [0.0, 1e-9, f64::INFINITY] {
        let d = r.distance_within(&p, want).unwrap();
        assert!(d >= gap && d <= 1.001 * gap, "{want}: {d} {gap}");
    }
}

/// One patch at the origin and moved far off, its weights equal and not: at the origin the
/// weighted patch is within 1e-9 of its points' (equal weights), moved it is not, and the bound
/// says so. Between two weighted patches the gap of both nets is counted.
#[test]
fn a_moved_rational_patch_is_not_within_a_tolerance_its_place_rounds_past() {
    let want = 1e-9;
    let near = flat(0.0, [0.0; 3]);
    let d = bilinear(near.clone(), Some([1.3; 4]))
        .distance_within(&bilinear(near, None), want)
        .unwrap();
    assert!(d <= want, "{d}");
    let y = 3.0 * TWO_26;
    let far = flat(0.0, [y, y, -y]);
    let plain = bilinear(far.clone(), None);
    let even = bilinear(far.clone(), Some([1.3; 4]));
    let d = even.distance_within(&plain, want).unwrap();
    let gap = corner_gap(&even, &far);
    assert!(gap > 1e-8 && d >= gap && d <= 4.0 * gap, "{d} {gap}");
    // one surface but for rounding: its weights as they are and times 1.1
    let w = [1.3, 0.7, 1.1, 1.9];
    let (a, b) = (
        bilinear(far.clone(), Some(w)),
        bilinear(far, Some(w.map(|x| 1.1 * x))),
    );
    // the largest gap of the two stored nets, at a corner, by exact rational arithmetic; points
    // evaluated here round by more than it
    let gap = 3.162_168_571e-8;
    for want in [want, f64::INFINITY] {
        let d = a.distance_within(&b, want).unwrap();
        assert!(d >= gap && d <= 1.001 * gap, "{want}: {d} {gap}");
    }
}

/// The moved numerators' error is carried into every quarter: `n` within `e_n` of a zero
/// numerator is a gap of up to `e_n / w`, however deep the piece is cut.
#[test]
fn a_piece_s_own_error_is_kept_by_its_quarters() {
    let piece = Piece {
        degrees: (2, 2),
        n: vec![[0.0; 3]; 9],
        w: vec![[1.0]; 9],
        e_n: 1e-8,
        e_w: 0.0,
    };
    let mut splits = RATIONAL_SPLITS;
    let d = piece_bound(&piece, 1e-9, 0, &mut splits, &mut |_| Ok(()))
        .unwrap()
        .unwrap();
    assert!(d >= 1e-8, "{d}");
    assert!(splits < RATIONAL_SPLITS, "it was quartered");
}

/// Two unit squares 2^-20 apart are that far apart at any common size of their weights, each
/// surface's its own: at 2^-530 the product of two weights is a floating number and its product
/// with the gap is not. Powers of two scale exactly, so the bound is the same to the bit.
#[test]
fn a_common_size_of_the_weights_is_no_part_of_the_bound() {
    let gap = 1.0 / f64::from(1 << 20);
    for shape in [[1.0; 4], [1.3, 0.7, 1.1, 1.9]] {
        let square = |z: f64, e: i32| {
            let k = scx_num::fmath::powi(2.0, e);
            bilinear(flat(0.0, [0.0, 0.0, z]), Some(shape.map(|w| w * k)))
        };
        for want in [0.0, 1e-9, f64::INFINITY] {
            let at = |ea: i32, eb: i32| square(0.0, ea).distance_within(&square(gap, eb), want);
            let near = at(0, 0).unwrap();
            assert!(near >= gap && near <= 1.001 * gap, "{want}: {near}");
            for e in [-1000, -530, -528, -300, 300, 528, 530, 1000] {
                for (ea, eb) in [(e, e), (e, 0), (0, e), (e, -e)] {
                    assert_eq!(at(ea, eb).unwrap(), near, "{want}: 2^{ea}, 2^{eb}");
                }
                // and one surface at two sizes is as far from itself as at one
                let (own, same) = (square(gap, 0), square(gap, e));
                assert_eq!(
                    same.distance_within(&own, want).unwrap(),
                    own.distance_within(&own, want).unwrap(),
                    "{want}: 2^{e}"
                );
            }
        }
    }
}

/// Weights too far apart for their products to stay in the floating range, in one patch or past
/// any exact scaling: the bound is a coarser one or a refusal, never under the gap.
#[test]
fn products_of_weights_lost_below_the_range_are_no_bound() {
    let gap = 1.0 / f64::from(1 << 20);
    for low in [
        scx_num::fmath::powi(2.0, -530),
        scx_num::fmath::powi(2.0, -1000),
        f64::from_bits(1),
    ] {
        for weights in [[1.0, 1.0, low, low], [low, 1.0, low, low], [low; 4]] {
            let a = bilinear(flat(0.0, [0.0; 3]), Some(weights));
            let b = bilinear(flat(0.0, [0.0, 0.0, gap]), Some(weights));
            // the stored numerators may themselves have lost the gap
            let gap = corner_gap(&b, a.points());
            for want in [0.0, 1e-9, f64::INFINITY] {
                if let Ok(d) = a.distance_within(&b, want) {
                    assert!(d >= gap, "{weights:?} {want}: {d} {gap}");
                }
            }
        }
    }
}

/// Weights 1 and 1e308 have no exact common scaling, and the homogeneous bound of so large a
/// weight overflows; a weight of 1.9 times a frame at 1.5e308 has no moved net. Both are refused,
/// though the surfaces' own numbers are finite.
#[test]
fn a_frame_past_the_floating_range_is_refused() {
    let far = bilinear(flat(0.0, [1.5e308, 0.0, 0.0]), None);
    let heavy = bilinear(flat(0.0, [0.0; 3]), Some([1.9; 4]));
    let e = far.distance_within(&heavy, 1e-9).unwrap_err();
    assert!(
        matches!(
            e,
            NurbsSurfaceError::Deviation {
                cause: DeviationError::BoundOverflows,
                ..
            }
        ),
        "{e:?}"
    );
    let mut net = flat(0.0, [0.0; 3]);
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    net = net.map(|&[x, y, z]| [if x == 0.0 { 10.0 } else { 0.0 }, y, z]);
    let w = Net::new(2, 2, vec![1.0, 1.0, 1e308, 1e308]).unwrap();
    let r = NurbsSurface::new(k.clone(), k, net.clone(), Some(w)).unwrap();
    let e = r.distance_within(&bilinear(net, None), 1e-9).unwrap_err();
    assert!(
        matches!(
            e,
            NurbsSurfaceError::Deviation {
                cause: DeviationError::BoundOverflows,
                ..
            }
        ),
        "{e:?}"
    );
}

/// The pin's `weights_past_the_floating_range_are_refused_not_read` (#34756): a bilinear patch
/// weighted 1e308 at u = 0 and 9e307 at u = 1 is `x = 0.009 u / (1 - 0.1 u)`, at most 2.6334e-4
/// from `0.01 u`: a bound given is at least that, or the bound overflows (here the weights are
/// brought near 1 first, so it is given).
#[test]
fn weights_past_the_floating_range_are_refused_not_read() {
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.01, 0.0, 0.0],
            [0.01, 1.0, 0.0],
        ],
    )
    .unwrap();
    let w = Net::new(2, 2, vec![1e308, 1e308, 9e307, 9e307]).unwrap();
    let r = NurbsSurface::new(k.clone(), k.clone(), net.clone(), Some(w)).unwrap();
    let p = NurbsSurface::new(k.clone(), k, net, None).unwrap();
    for want in [0.0, 1e-6, f64::INFINITY] {
        match r.distance_within(&p, want) {
            Ok(d) => assert!(d >= 2.6334e-4, "{d}"),
            Err(e) => assert!(
                matches!(
                    e,
                    NurbsSurfaceError::Deviation {
                        cause: DeviationError::BoundOverflows,
                        ..
                    }
                ),
                "{e:?}"
            ),
        }
    }
}

/// The pin's `a_quarter_without_a_bound_leaves_its_piece_s` (#34756): a piece whose denominator
/// runs from 1 to 1e-300 has a bound of its own; the quarter at the light end, its error above
/// its least denominator, has none, and the piece's stands.
#[test]
fn a_quarter_without_a_bound_leaves_its_piece_s() {
    let piece = Piece {
        degrees: (1, 0),
        n: vec![[1.0; 3]; 2],
        w: vec![[1.0], [1e-300]],
        e_n: 0.0,
        e_w: 0.0,
    };
    let own = piece.hull_bound().unwrap().unwrap();
    let mut splits = RATIONAL_SPLITS;
    let got = piece_bound(&piece, 0.0, 0, &mut splits, &mut |_| Ok(())).unwrap();
    assert_eq!(got, Some(own));
    assert!(splits < RATIONAL_SPLITS, "it was quartered");
}

/// The quarters of `x = i`, `y = j` (coefficients at their own places, a map linear each way) are
/// the same map over each quarter of the square, the first at the origin.
#[test]
fn a_piece_is_quartered_at_its_middle() {
    let grid = |u0: f64, v0: f64, step: f64| -> Vec<[f64; 2]> {
        (0..3_u8)
            .flat_map(|i| {
                (0..5_u8).map(move |j| [u0 + step * f64::from(i), v0 + step * f64::from(j)])
            })
            .collect()
    };
    let got = quartered(&grid(0.0, 0.0, 1.0), (2, 4));
    assert_eq!(
        got,
        [
            grid(0.0, 0.0, 0.5),
            grid(0.0, 2.0, 0.5),
            grid(1.0, 0.0, 0.5),
            grid(1.0, 2.0, 0.5)
        ]
    );
}

/// The curves' `knots_further_apart_than_the_floating_range_are_refused`, extruded: a knot
/// difference past the floating range gives no mixing factor.
#[test]
fn knots_further_apart_than_the_floating_range_are_refused() {
    let extruded = |l: f64, x: f64| {
        let u = KnotVector::new(3, vec![-l, -l, -l, 0.0, 1.0, l, l, l]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rows = [[0.0, 0.0], [0.0, 1.0], [x, 2.0], [0.0, 3.0]];
        let points = rows.iter().flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]]);
        let points = Net::new(4, 2, points.collect()).unwrap();
        let weights = vec![1.0, 1.0, 1.0, 1.0, 1.5, 1.5, 1.0, 1.0];
        NurbsSurface::new(u, v, points, Some(Net::new(4, 2, weights).unwrap())).unwrap()
    };
    let far = [extruded(1e308, 2e4), extruded(1e308, 0.0)];
    let near = [extruded(8e307, 2e4), extruded(8e307, 0.0)];
    for (i, j) in [(0, 1), (1, 0)] {
        assert!(matches!(
            far[i].distance(&far[j]),
            Err(NurbsSurfaceError::Deviation {
                cause: DeviationError::BoundOverflows,
                ..
            })
        ));
        // the length just inside the range: the bound holds the gap
        let d = near[i].distance(&near[j]).unwrap();
        assert!((11_999.999..6e4).contains(&d), "{d}");
    }
}

/// The distance is paid for cell by cell: the exact grant gives the distance, one short is exhausted, and a stop set between
/// two cells ends it there.
#[test]
fn a_distance_is_paid_for_and_stopped_between_cells() {
    let (a, b) = (quarter(), cubic_refit(12));
    let (mut budget, clear) = (Budget::unlimited(), Stop::new());
    let far = a.distance_paid(&b, &mut budget, &clear).unwrap();
    assert_eq!(far, a.distance(&b).unwrap());
    let work = budget.used();
    assert_eq!(a.distance_paid(&b, &mut Budget::new(work), &clear), Ok(far));
    for grant in [0, 1, work / 2, work - 1] {
        let short = a.distance_paid(&b, &mut Budget::new(grant), &clear);
        assert!(
            matches!(short, Err(NurbsSurfaceError::Exhausted(_))),
            "{grant} of {work}"
        );
    }
    let walk = |at: usize| {
        let (stop, mut asked) = (Stop::new(), 0);
        let told = a.distance_by(&b, f64::INFINITY, &mut |_| {
            asked += 1;
            if asked == at {
                stop.set();
            }
            stop.check().map_err(NurbsSurfaceError::Stopped)
        });
        (told, asked)
    };
    let (told, whole) = walk(usize::MAX);
    assert_eq!(told, Ok(far));
    assert!(whole > 12, "{whole}");
    for at in [1, 2, whole / 2, whole] {
        let (told, asked) = walk(at);
        assert!(
            matches!(told, Err(NurbsSurfaceError::Stopped(_))),
            "{at} of {whole}"
        );
        assert_eq!(asked, at);
    }
}

/// The unit square over itself, `nu` by `nv` uniform spans of degree one, with the weights given at its first and
/// last corner and one elsewhere; no weights, polynomial.
fn square(nu: usize, nv: usize, corners: Option<[f64; 2]>) -> S {
    let knots = |n: usize| KnotVector::new(1, clamped_uniform(n + 1, 1)).unwrap();
    let at = |i: usize, n: usize| i as f64 / n as f64;
    let points = (0..=nu).flat_map(|i| (0..=nv).map(move |j| [at(i, nu), at(j, nv), 0.0]));
    let points = Net::new(nu + 1, nv + 1, points.collect()).unwrap();
    let weights = corners.map(|[first, last]| {
        let mut w = vec![1.0; (nu + 1) * (nv + 1)];
        w[0] = first;
        *w.last_mut().unwrap() = last;
        Net::new(nu + 1, nv + 1, w).unwrap()
    });
    NurbsSurface::new(knots(nu), knots(nv), points, weights).unwrap()
}

/// Two nets whose knots differ both ways have as many common cells as the product of their spans: each is paid for
/// before it is read, on every pass, and the stop is asked there. The work is counted by hand for each route.
#[test]
fn every_cell_of_two_nets_with_other_knots_both_ways_is_paid_for() {
    let clear = Stop::new();
    for m in [16_usize, 64] {
        let cells = (m * m) as u64;
        // both nets' points, and their knots
        let input = (2 * 2 * (m + 1) + 2 * (m + 3 + 4)) as u64;
        for (corners, cost) in [
            // four points a patch
            (None, 4 * cells),
            // the product form: nine coefficients
            (Some([2.0, 1.0]), 9 * cells),
            // the product form has no bound at the last corner, quartered four times over; then points and weights
            (Some([1.0, 1e-17]), 9 * cells + 4 * 4 * 9 + 2 * 4 * cells),
            // no exact scaling of the weights (half the last is subnormal), so points and weights at once; the nets
            // are about one apart, and one over that weight is still finite
            (Some([2.0, 4e-308]), 2 * 4 * cells),
        ] {
            let (a, b) = (square(m, 1, corners), square(1, m, corners));
            let mut budget = Budget::unlimited();
            let far = a.distance_paid(&b, &mut budget, &clear).unwrap();
            let work = budget.used();
            assert_eq!(work, input + cost, "{m} {corners:?}");
            assert_eq!(a.distance(&b), Ok(far));
            if corners.is_none() {
                assert!(far < 1e-12, "{far}");
            }
            assert_eq!(a.distance_paid(&b, &mut Budget::new(work), &clear), Ok(far));
            for grant in [input, input + 1, input + cost / 2, work - 1] {
                let short = a.distance_paid(&b, &mut Budget::new(grant), &clear);
                assert!(
                    matches!(short, Err(NurbsSurfaceError::Exhausted(_))),
                    "{grant} of {work}, {corners:?}"
                );
            }
            let walk = |at: usize| {
                let (stop, mut asked) = (Stop::new(), 0);
                let told = a.distance_by(&b, f64::INFINITY, &mut |_| {
                    asked += 1;
                    if asked == at {
                        stop.set();
                    }
                    stop.check().map_err(NurbsSurfaceError::Stopped)
                });
                (told, asked)
            };
            let (told, whole) = walk(usize::MAX);
            assert_eq!(told, Ok(far));
            assert!(whole > m * m, "{whole}");
            for at in [1, 4, whole / 2, whole - 1, whole] {
                let (told, asked) = walk(at);
                assert!(
                    matches!(told, Err(NurbsSurfaceError::Stopped(_))),
                    "{at} of {whole}, {corners:?}"
                );
                assert_eq!(asked, at);
            }
        }
    }
}

/// Nets with one knot vector across are compared line by line: the input's payment is all, and the stop is asked
/// before each line.
#[test]
fn a_distance_by_lines_asks_the_stop_before_each() {
    for (a, b) in [
        (square(4, 3, None), square(8, 3, None)),
        (square(3, 4, None), square(3, 8, None)),
    ] {
        let mut budget = Budget::unlimited();
        let far = a.distance_paid(&b, &mut budget, &Stop::new()).unwrap();
        assert!(far < 1e-12, "{far}");
        // 5 by 4 and 9 by 4 points, 7 + 6 and 11 + 6 knots
        assert_eq!(budget.used(), 20 + 36 + 13 + 17);
        for at in 1..=5 {
            let (stop, mut asked) = (Stop::new(), 0);
            let told = a.distance_by(&b, f64::INFINITY, &mut |_| {
                asked += 1;
                if asked == at {
                    stop.set();
                }
                stop.check().map_err(NurbsSurfaceError::Stopped)
            });
            assert!(matches!(told, Err(NurbsSurfaceError::Stopped(_))), "{at}");
            assert_eq!(asked, at);
        }
    }
}
