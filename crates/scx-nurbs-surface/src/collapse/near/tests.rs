// Written for solidcorex. Apache-2.0.
//! The pin's off-range tests (`eval/collapse/tests.rs`, from "Off the knot range") through
//! [`NurbsSurface::collapse_near`], [`NurbsSurface::pcurve_onto_knots`],
//! [`NurbsSurface::strip_shift_bound`] and the private bounds, against closed forms and the
//! surfaces' own continuations measured.

use scx_nurbs::{KnotVector, NurbsCurve};

use super::*;
use crate::Net;

/// The surface of degree `degree` on `knots` whose net is `rows[i][j]` (i along u), Euclidean
/// points with weights; polynomial when every weight is 1.
fn net(
    degree: [usize; 2],
    knots: &[Vec<f64>; 2],
    rows: &[Vec<([f64; 3], f64)>],
) -> NurbsSurface<3> {
    let (nu, nv) = (rows.len(), rows[0].len());
    let points: Vec<[f64; 3]> = rows.iter().flatten().map(|(p, _)| *p).collect();
    let weights: Vec<f64> = rows.iter().flatten().map(|(_, w)| *w).collect();
    let rational = weights.iter().any(|w| *w != 1.0);
    NurbsSurface::new(
        KnotVector::new(degree[0], knots[0].clone()).unwrap(),
        KnotVector::new(degree[1], knots[1].clone()).unwrap(),
        Net::new(nu, nv, points).unwrap(),
        rational.then(|| Net::new(nu, nv, weights).unwrap()),
    )
    .unwrap()
}

/// [`net`] on clamped knots with evenly spaced inner knots on [0, 1].
fn spline(degree: [usize; 2], rows: &[Vec<([f64; 3], f64)>]) -> NurbsSurface<3> {
    let clamped = |p: usize, n: usize| {
        let inner = n - p - 1;
        let mut k = vec![0.0; p + 1];
        k.extend((1..=inner).map(|i| count(i) / count(inner + 1)));
        k.extend(vec![1.0; p + 1]);
        k
    };
    let (nu, nv) = (rows.len(), rows[0].len());
    net(
        degree,
        &[clamped(degree[0], nu), clamped(degree[1], nv)],
        rows,
    )
}

/// The degree (1, 1) polynomial patch over `u` × `v` with corners `p00, p10, p01, p11`.
fn bilinear(u: (f64, f64), v: (f64, f64), c: [[f64; 3]; 4]) -> NurbsSurface<3> {
    net(
        [1, 1],
        &[vec![u.0, u.0, u.1, u.1], vec![v.0, v.0, v.1, v.1]],
        &[
            vec![(c[0], 1.0), (c[2], 1.0)],
            vec![(c[1], 1.0), (c[3], 1.0)],
        ],
    )
}

/// The patch `scale (u, v, 0)` over `u` × `v`: speed `scale` along both, no pole.
fn flat(u: (f64, f64), v: (f64, f64), scale: f64) -> NurbsSurface<3> {
    let p = |a: f64, b: f64| [scale * a, scale * b, 0.0];
    bilinear(u, v, [p(u.0, v.0), p(u.1, v.0), p(u.0, v.1), p(u.1, v.1)])
}

/// The shift a point off the range carries: [`NurbsSurface::collapse_near`] at reach 0
/// refuses it by name with the bound.
fn shift(s: &NurbsSurface<3>, uv: [f64; 2]) -> f64 {
    match s.collapse_near(uv, 0.0) {
        Err(NurbsSurfaceError::Collapse(CollapseCause::OffRange { shift, .. })) => shift,
        other => panic!("{other:?}"),
    }
}

fn off_range(r: Result<Collapse>) -> bool {
    matches!(
        r,
        Err(NurbsSurfaceError::Collapse(CollapseCause::OffRange { .. }))
    )
}

fn cause(r: Result<Option<OntoKnots>>) -> CollapseCause {
    match r {
        Err(NurbsSurfaceError::Collapse(c)) => c,
        other => panic!("{other:?}"),
    }
}

fn segment(a: [f64; 2], b: [f64; 2]) -> NurbsCurve<2> {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![a, b],
        None,
    )
    .unwrap()
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(&minus(a, b))
}

/// The rational spline of `deg` on `knots` whose net is `rows[i][j]` at `uv`, each
/// direction's end spans continued past its range: de Boor on the span the parameter is in,
/// or the end span (the pin's `continued_at`).
fn continued_at(
    deg: [usize; 2],
    knots: &[Vec<f64>; 2],
    rows: &[Vec<([f64; 3], f64)>],
    uv: [f64; 2],
) -> [f64; 3] {
    let curve = |p: usize, k: &[f64], pts: &[[f64; 4]], t: f64| -> [f64; 4] {
        let n = pts.len();
        let mut s = p;
        while s + 1 < n && k[s + 1] <= t {
            s += 1;
        }
        let mut d = pts[s - p..=s].to_vec();
        for r in 1..=p {
            for j in (r..=p).rev() {
                let i = s - p + j;
                let a = (t - k[i]) / (k[i + p + 1 - r] - k[i]);
                let prev = d[j - 1];
                for (x, y) in d[j].iter_mut().zip(prev) {
                    *x = (1.0 - a) * y + a * *x;
                }
            }
        }
        d[p]
    };
    let columns: Vec<[f64; 4]> = (0..rows[0].len())
        .map(|j| {
            let pts: Vec<[f64; 4]> = rows
                .iter()
                .map(|r| {
                    let ([x, y, z], w) = r[j];
                    [w * x, w * y, w * z, w]
                })
                .collect();
            curve(deg[0], &knots[0], &pts, uv[0])
        })
        .collect();
    let h = curve(deg[1], &knots[1], &columns, uv[1]);
    [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
}

#[test]
fn a_point_past_the_range_is_asked_at_the_range_with_the_reach_less_its_shift() {
    // Speed 10 along u: 1e-5 past u = 1 shifts the surface by 1e-4, so δ = 2e-4.
    let s = flat((0.0, 1.0), (0.0, 1.0), 10.0);
    let uv = [1.0 + 1e-5, 0.5];
    let (near, delta) = s.onto_range(uv).unwrap().unwrap();
    assert_eq!(near, [1.0, 0.5]);
    let want = 2.0 * (uv[0] - 1.0) * 10.0;
    assert!(
        (want..=want * (1.0 + 1e-9)).contains(&delta),
        "{delta} {want}"
    );
    assert!(
        s.collapse(uv, 1e-3).is_err(),
        "collapse itself still refuses it"
    );
    // Under the reach: answered, as at the range's end.
    assert_eq!(s.collapse_near(uv, 1e-3).unwrap(), Collapse::Neither);
    // At or over it, and at no reach: refused by name, never answered.
    assert!(off_range(s.collapse_near(uv, 2e-4)));
    assert!(off_range(s.collapse_near(uv, 1e-4)));
    assert_eq!(shift(&s, uv), delta);
    // On the range, and past it by rounding only: collapse's own answer at the end.
    for (q, at) in [([0.5, 0.5], [0.5, 0.5]), ([1.0 + 1e-12, 0.5], [1.0, 0.5])] {
        assert_eq!(s.onto_range(q).unwrap(), None);
        assert_eq!(s.collapse_near(q, 1e-3), s.collapse(at, 1e-3));
    }
    // Below the range too, and off both ways at once (each partial's bound grown by the
    // other direction's continuation).
    let (near, delta) = s.onto_range([-1e-5, 0.5]).unwrap().unwrap();
    assert_eq!(near, [0.0, 0.5]);
    assert!((2e-4..=2e-4 * (1.0 + 1e-9)).contains(&delta), "{delta}");
    let (near, delta) = s.onto_range([1.0 + 1e-6, 1.0 + 1e-6]).unwrap().unwrap();
    assert_eq!(near, [1.0, 1.0]);
    let o = (1.0 + 1e-6) - 1.0;
    let want = 2.0 * 2.0 * o * 10.0 * (1.0 + 2.0 * o);
    assert!(
        (want..=want * (1.0 + 1e-9)).contains(&delta),
        "{delta} {want}"
    );
}

/// The side u = 1 is one point (10, 5, 0), collapsed along v; the u partial's coefficients
/// are (10, 5, 0) and (10, −5, 0), of length √125.
fn pinched() -> NurbsSurface<3> {
    bilinear(
        (0.0, 1.0),
        (0.0, 1.0),
        [
            [0.0, 0.0, 0.0],
            [10.0, 5.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 5.0, 0.0],
        ],
    )
}

#[test]
fn a_pole_past_the_range_is_a_pole_within_the_reach() {
    let s = pinched();
    let uv = [1.0 + 1e-6, 0.3];
    let delta = shift(&s, uv);
    let want = 2.0 * (uv[0] - 1.0) * 125f64.sqrt();
    assert!(
        (want..=want * (1.0 + 1e-9)).contains(&delta),
        "{delta} {want}"
    );
    assert_eq!(s.collapse_near(uv, 1e-3).unwrap(), Collapse::V);
    assert!(off_range(s.collapse_near(uv, 2e-6)));
}

#[test]
fn a_rational_net_a_little_past_one_range_is_answered_and_past_both_or_far_past_refused() {
    let rows = vec![
        vec![([0.0, 0.0, 0.0], 1.0), ([0.0, 1.0, 0.0], 1.0)],
        vec![([1.0, 0.0, 0.0], 1.0), ([1.0, 1.0, 0.0], 2.0)],
    ];
    let s = spline([1, 1], &rows);
    assert_eq!(
        s.collapse_near([1.0 + 1e-3, 0.5], 1.0).unwrap(),
        Collapse::Neither
    );
    // A hair past, as a file's trims end on a rational patch: a shift of its order.
    let (near, delta) = s.onto_range([0.5, 1.0 + 1e-7]).unwrap().unwrap();
    assert_eq!(near, [0.5, 1.0]);
    assert!(delta > 0.0 && delta < 1e-5, "{delta}");
    // Past both ranges the strip across is off its range too.
    assert!(matches!(
        s.collapse_near([1.0 + 1e-3, 1.0 + 1e-3], 1.0),
        Err(NurbsSurfaceError::Collapse(CollapseCause::RationalPastBoth))
    ));
    assert!(matches!(
        s.collapse_near_certified([1.0 + 1e-3, 1.0 + 1e-3], 1.0),
        Err(NurbsSurfaceError::Collapse(CollapseCause::RationalPastBoth))
    ));
    // Far past, the shift is not under the reach.
    assert!(s.collapse_near([3.0, 0.5], 1.0).is_err());
}

/// A quarter of the cylinder of radius 3 about z, height 2, as a rational quadratic along u:
/// its speed along u at the end is `2 w 3 ≈ 4.24`.
fn quarter_cylinder() -> NurbsSurface<3> {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    spline(
        [2, 1],
        &[
            vec![([3.0, 0.0, 0.0], 1.0), ([3.0, 0.0, 2.0], 1.0)],
            vec![([3.0, 3.0, 0.0], w), ([3.0, 3.0, 2.0], w)],
            vec![([0.0, 3.0, 0.0], 1.0), ([0.0, 3.0, 2.0], 1.0)],
        ],
    )
}

#[test]
fn a_rational_overrun_shift_covers_a_circles_speed() {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let o = 1e-4;
    let (near, delta) = quarter_cylinder()
        .onto_range([1.0 + o, 0.5])
        .unwrap()
        .unwrap();
    assert_eq!(near, [1.0, 0.5]);
    // At least twice the overrun times the circle's speed at its end, and not loose by much.
    assert!(delta >= 2.0 * o * 2.0 * w * 3.0, "{delta}");
    assert!(delta < 2.0 * o * 20.0, "{delta}");
}

#[test]
fn the_step_faces_whose_pcurves_end_past_their_patch_are_answered() {
    // The pin's 278_moon_buggy faces #6105 and #6165: speed 25.4, v 1.8087e-5 past its
    // range, at a vertex reach of 2.54e-3 (δ ≈ 9.2e-4).
    let moon = flat(
        (0.076579574233648, 14.393741175797247),
        (2.314966172279155, 7.627145784997975),
        25.4,
    );
    for uv in [
        [2.080136380739515, 7.62716387189905],
        [2.0801363807395163, 7.627163871899048],
    ] {
        assert!(shift(&moon, uv) < 1e-3);
        assert_eq!(moon.collapse_near(uv, 2.54e-3).unwrap(), Collapse::Neither);
    }
    // 291_tork faces #22815, #24450, #24132 and #25564: speed 10, u 9.765e-8 past ±0.3556
    // on either side, at a reach of 1e-3.
    let r = 0.355599999999977;
    let tork = flat((-r, r), (-r, r), 10.0);
    for uv in [
        [0.35560009764949707, 2.8421709430403982e-14],
        [0.35560009764920997, -3.552713678800497e-14],
        [-0.35560009764949985, -2.0605739337042883e-14],
        [-0.3556000976491943, 3.339550858072468e-14],
    ] {
        assert!(tork.collapse(uv, 1e-3).is_err());
        assert_eq!(tork.collapse_near(uv, 1e-3).unwrap(), Collapse::Neither);
    }
}

#[test]
fn a_point_past_the_range_in_the_upper_half_of_the_reach_is_no_pole_not_a_refusal() {
    // 1e-6 past the pole side the certified bound on the move is 1.118e-5 (√125), the
    // certificate's shift, twice that, 2.236e-5.
    let s = pinched();
    let uv = [1.0 + 1e-6, 0.3];
    assert!(off_range(s.collapse_near(uv, 1.5e-5)));
    assert_eq!(
        s.collapse_near_certified(uv, 1.5e-5).unwrap(),
        Collapse::Neither
    );
    // Where the reach covers the shift the answer is collapse_near's: a pole.
    assert_eq!(s.collapse_near(uv, 1e-4).unwrap(), Collapse::V);
    assert_eq!(s.collapse_near_certified(uv, 1e-4).unwrap(), Collapse::V);
    assert_eq!(
        s.collapse_near_certified([0.5, 0.3], 1e-4),
        s.collapse_near([0.5, 0.3], 1e-4)
    );
    // Any other refusal stays one, and so does a point far past the range.
    assert!(s.collapse_near_certified(uv, f64::NAN).is_err());
    assert!(off_range(
        s.collapse_near_certified([1.0 + 1e-4, 0.3], 1.5e-5)
    ));
    let flat10 = flat((0.0, 1.0), (0.0, 1.0), 10.0);
    assert!(off_range(
        flat10.collapse_near_certified([1.0 + 1e-5, 0.5], 5e-5)
    ));
}

#[test]
fn a_periodic_direction_is_wrapped_before_it_is_asked() {
    let s = flat((0.0, 1.0), (0.0, 1.0), 10.0).with_periods_of([Some(1.0), None]);
    assert_eq!(
        s.collapse_near([1.25, 0.5], 0.0),
        s.collapse([0.25, 0.5], 0.0)
    );
    assert!(matches!(
        cause(s.pcurve_onto_knots(&segment([0.5, -0.1], [0.5, 0.5]), 1.0)),
        CollapseCause::Periodic { axis: ParamAxis::U }
    ));
}

#[test]
fn an_iso_line_piece_within_reach_of_a_point_is_certified() {
    let rows: Vec<Vec<([f64; 3], f64)>> = [0.0, 10.0]
        .iter()
        .map(|&x| (0..4).map(|j| ([x, count(j) / 3.0, 0.0], 1.0)).collect())
        .collect();
    let s = spline([1, 3], &rows);
    let (at, v) = ([1.0, 0.3], ParamAxis::V);
    let centre = [10.0, 0.5, 0.0];
    assert!(s.iso_within(v, at, [0.1, 0.9], centre, 0.45).unwrap());
    assert!(
        s.iso_within(v, at, [0.9, 0.1], centre, 0.45).unwrap(),
        "either order"
    );
    assert!(s.iso_within(v, at, [0.0, 1.0], centre, 0.5 + 1e-9).unwrap());
    assert!(!s.iso_within(v, at, [0.0, 1.0], centre, 0.45).unwrap());
    let above = [10.0, 0.5, 0.3];
    assert!(!s.iso_within(v, at, [0.1, 0.9], above, 0.45).unwrap());
    assert!(s.iso_within(v, at, [0.1, 0.9], above, 0.5 + 1e-9).unwrap());
    assert!(!s.collapsed(v, at, 0.45, Some([0.1, 0.9])).unwrap());
    // One point of it: the piece is that point.
    assert!(s.iso_within(v, at, [0.5, 0.5], centre, 1e-9).unwrap());
    assert!(matches!(
        s.iso_within(v, at, [-0.1, 0.5], centre, 1.0),
        Err(NurbsSurfaceError::Collapse(CollapseCause::Range { .. }))
    ));
    assert!(matches!(
        s.iso_within(v, at, [0.1, 0.5], [f64::NAN; 3], 1.0),
        Err(NurbsSurfaceError::Collapse(CollapseCause::Strip))
    ));
    // On a rational quarter circle the piece's Bézier hull is tight: the arc's quarter is
    // within the radius of its centre, a hair less is not.
    let c = quarter_cylinder();
    let axis = [0.0, 0.0, 1.0];
    assert!(
        c.iso_within(
            ParamAxis::U,
            [0.5, 0.5],
            [0.0, 1.0],
            axis,
            3.0 * (1.0 + 1e-9) * 1.5
        )
        .unwrap()
    );
    assert!(
        !c.iso_within(ParamAxis::U, [0.5, 0.5], [0.0, 1.0], axis, 2.9)
            .unwrap()
    );
}

/// The plane `(u, v, 0)` on [0, 1]² as a bilinear spline.
fn unit_square() -> NurbsSurface<3> {
    flat((0.0, 1.0), (0.0, 1.0), 1.0)
}

#[test]
fn a_pcurve_past_both_knot_ranges_is_put_on_both() {
    let s = unit_square();
    let pc = segment([-1e-6, -1e-6], [0.5, 0.5]);
    let onto = s.pcurve_onto_knots(&pc, 1e-3).unwrap().unwrap();
    assert_eq!(onto.pcurve, segment([0.0, 0.0], [0.5, 0.5]));
    assert!(
        (2e-6..2.0001e-6).contains(&onto.displacement),
        "{}",
        onto.displacement
    );
    // A tolerance under the move refuses it; a pcurve on the range is not moved.
    assert!(matches!(
        cause(s.pcurve_onto_knots(&pc, 1e-6)),
        CollapseCause::Displacement { .. }
    ));
    assert_eq!(s.pcurve_onto_knots(&onto.pcurve, 1e-3).unwrap(), None);
    assert!(matches!(
        cause(s.pcurve_onto_knots(&pc, f64::NAN)),
        CollapseCause::Tolerance { .. }
    ));
}

/// A rounded corner of a STEP part (the pin's #15999): a rational patch of degree 3 along u
/// (knots `u[0]` ×4, `u[1]`, `u[2]` ×4) and 2 along v (one span on [0, 1], a quadratic
/// arc), its five rows in metres as the file writes them, here in mm, with their weights.
struct Corner {
    u: [f64; 3],
    rows: [[[f64; 3]; 3]; 5],
    weights: [[f64; 3]; 5],
}

impl Corner {
    fn knots(&self) -> [Vec<f64>; 2] {
        let [a, b, c] = self.u;
        [
            vec![a, a, a, a, b, c, c, c, c],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        ]
    }

    fn rows(&self) -> Vec<Vec<([f64; 3], f64)>> {
        self.rows
            .iter()
            .zip(&self.weights)
            .map(|(row, w)| (0..3).map(|j| (row[j].map(|x| 1000.0 * x), w[j])).collect())
            .collect()
    }

    fn surface(&self) -> NurbsSurface<3> {
        net([3, 2], &self.knots(), &self.rows())
    }

    /// The point at `(u, v)`, the patch's end spans continued past the range.
    fn continued(&self, u: f64, v: f64) -> [f64; 3] {
        continued_at([3, 2], &self.knots(), &self.rows(), [u, v])
    }
}

/// Faces #1492 and #1527 of the part in the pin's #15999.
fn corners() -> [Corner; 2] {
    [
        Corner {
            u: [
                4.11996825544492e-18,
                0.00251056122308457,
                0.00502112244616914,
            ],
            rows: [
                [
                    [0.0095184968375232, -0.00986179878491862, 0.0134614064833007],
                    [0.00984547792923133, -0.0105042605347972, 0.0134871606368189],
                    [0.00993553687231624, -0.0105705161938981, 0.0127745340970221],
                ],
                [
                    [0.00897867388977568, -0.0102463642058592, 0.0134188881743844],
                    [0.00936996294472618, -0.0107379916504237, 0.0133681247951212],
                    [0.00927460906300522, -0.0109053022311392, 0.0127460470296204],
                ],
                [
                    [0.0080222599860908, -0.0112868486692588, 0.0137696671002265],
                    [0.00825309201170418, -0.0114502503599108, 0.0134946237875554],
                    [0.00809036813975832, -0.0117513433342993, 0.0132894503045143],
                ],
                [
                    [0.00721215723437218, -0.0125213092646158, 0.0144252957625912],
                    [0.00721049190656136, -0.0125934604247244, 0.0143424012975383],
                    [0.00720882656029216, -0.0126656116150791, 0.0142595068556948],
                ],
                [
                    [0.00683262629400762, -0.0131389917691748, 0.0147602487171921],
                    [0.00683262629400761, -0.0131389917691748, 0.0147602487171921],
                    [0.00683262629400761, -0.0131389917691748, 0.0147602487171921],
                ],
            ],
            weights: [
                [1.0, 0.742673477355744, 1.0],
                [1.0, 0.792863107677938, 1.0],
                [1.0, 0.940123873307597, 1.0],
                [1.0, 0.999999999980117, 1.0],
                [1.0, 1.0, 1.0],
            ],
        },
        Corner {
            u: [0.0260020748241999, 0.0289898331189168, 0.0319775914136337],
            rows: [
                [
                    [0.00964600585684235, 0.0141999999999938, 0.0134707936396788],
                    [0.00934382669159065, 0.0133434884416167, 0.01345010055111],
                    [0.00925313175592443, 0.0132615384615327, 0.0143503289281726],
                ],
                [
                    [0.0105235219186991, 0.0138640752829399, 0.0135308855311016],
                    [0.0101604417047262, 0.0130699498274284, 0.0135269754561354],
                    [0.0101348711266899, 0.0129514541077582, 0.0143912141505575],
                ],
                [
                    [0.0122359098322075, 0.0129963238459051, 0.0134577370854064],
                    [0.011783139391092, 0.0123590672770896, 0.0135169243785278],
                    [0.0118605844965322, 0.0121504527806829, 0.0142672032412564],
                ],
                [
                    [0.0137210539020434, 0.0118849769714294, 0.013100487137082],
                    [0.0133258875385779, 0.0113457831363959, 0.0132066760081018],
                    [0.0133651304708384, 0.0111245941273494, 0.013845191154838],
                ],
                [
                    [0.0144232612793709, 0.0112683970776079, 0.0128683621841344],
                    [0.0140589970531455, 0.0107713989527169, 0.0129887750694204],
                    [0.014078199200318, 0.0105554434562535, 0.0135780028069607],
                ],
            ],
            weights: [
                [1.0, 0.740161731980124, 1.0],
                [1.0, 0.754618828405926, 1.0],
                [1.0, 0.790554928957286, 1.0],
                [1.0, 0.828478792294795, 1.0],
                [1.0, 0.846911961456441, 1.0],
            ],
        },
    ]
}

const PAST: [f64; 2] = [0.007903823091784556, 0.006605362236920265];

/// The trims start 0.0079 and 0.0066 past v = 0 (about 9 µm on the part, inside the file's
/// 0.02 mm): each is put on the patch with a bound no smaller than the move measured along
/// the trim, and within twice it.
#[test]
fn a_pcurve_past_a_rational_net_is_put_on_it_within_the_tolerance() {
    for (corner, past) in corners().iter().zip(PAST) {
        let s = corner.surface();
        let [a, _, c] = corner.u;
        let pc = segment([a, -past], [c, 0.0]);
        let onto = s.pcurve_onto_knots(&pc, 0.02).unwrap().unwrap();
        assert_eq!(onto.pcurve, segment([a, 0.0], [c, 0.0]));
        let moved = (0..=200)
            .map(|k| {
                let t = count(k) / 200.0;
                let (u, v) = (a + t * (c - a), -past * (1.0 - t));
                dist(corner.continued(u, v), corner.continued(u, 0.0))
            })
            .fold(0.0, f64::max);
        assert!(moved > 0.008, "{moved}");
        assert!(
            moved <= onto.displacement && onto.displacement <= 2.0 * moved,
            "measured {moved}, bound {}",
            onto.displacement
        );
    }
}

/// A trim along a corner's rounded edge from v = 1 to past v = 0 moves points all along v:
/// the bound over the whole range in one piece is too wide, and tight enough once the piece
/// is cut into parts.
#[test]
fn a_pcurve_along_a_rational_net_past_its_range_is_bounded_in_parts() {
    for (corner, past) in corners().iter().zip(PAST) {
        let s = corner.surface();
        let a = corner.u[0];
        let along = [-past, 1.0];
        let (one, _) = s
            .rational_partial_bound(ParamAxis::V, along, [a, a], f64::INFINITY)
            .unwrap();
        let (parts, _) = s
            .rational_partial_bound(ParamAxis::V, along, [a, a], 0.0)
            .unwrap();
        assert!(past * one > 0.02 && parts < one, "{one} {parts}");
        let pc = segment([a, 1.0], [a, -past]);
        let onto = s.pcurve_onto_knots(&pc, 0.02).unwrap().unwrap();
        let moved = (0..=400)
            .map(|k| {
                let t = count(k) / 400.0;
                let (v, w) = (1.0 - t * (1.0 + past), 1.0 - t);
                dist(corner.continued(a, v), corner.continued(a, w))
            })
            .fold(0.0, f64::max);
        assert!(
            moved <= onto.displacement && onto.displacement <= 0.02,
            "measured {moved}, bound {}",
            onto.displacement
        );
    }
}

#[test]
fn a_pcurve_past_both_ranges_of_a_rational_net_is_refused() {
    let corner = &corners()[0];
    let [a, _, c] = corner.u;
    let pc = segment([a - 1e-6, -1e-3], [c, 0.5]);
    assert_eq!(
        cause(corner.surface().pcurve_onto_knots(&pc, 0.02)),
        CollapseCause::RationalPastBoth
    );
}

/// The bound against `|∂S/∂x_d|` sampled over the whole strip, on a net of two spans along
/// `d` with weights from 0.2 to 4.5 that the strip runs past at both ends: at the first level
/// and at the finest, never below what is sampled; and the strip shift bound over it at least
/// the move it bounds.
#[test]
fn a_rational_partial_bound_holds_over_its_strip() {
    let pts = [[0.0, 0.0], [1.0, 2.0], [3.0, 2.5], [4.0, 0.0]];
    let weights = [1.0, 0.2, 3.0, 1.0];
    let rows: Vec<Vec<([f64; 3], f64)>> = (0..4)
        .map(|i| {
            let [x, y] = pts[i];
            (0..2)
                .map(|j| {
                    let j = count(j);
                    (
                        [x, y + 0.3 * j, 2.0 * j + 0.5 * x],
                        weights[i] * (1.0 + 0.5 * j),
                    )
                })
                .collect()
        })
        .collect();
    let two = vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
    let one = vec![0.0, 0.0, 1.0, 1.0];
    let (along, across) = ([-0.04, 1.04], [0.1, 0.9]);
    let transposed: Vec<Vec<([f64; 3], f64)>> = (0..2)
        .map(|j| rows.iter().map(|r| r[j]).collect())
        .collect();
    for axis in [ParamAxis::U, ParamAxis::V] {
        let (deg, knots, net_rows) = match axis {
            ParamAxis::U => ([2, 1], [two.clone(), one.clone()], &rows),
            ParamAxis::V => ([1, 2], [one.clone(), two.clone()], &transposed),
        };
        let s = net(deg, &knots, net_rows);
        let at = |x: f64, y: f64| {
            let uv = match axis {
                ParamAxis::U => [x, y],
                ParamAxis::V => [y, x],
            };
            continued_at(deg, &knots, net_rows, uv)
        };
        let h = 1e-6;
        let mut sampled = 0.0f64;
        for a in 0..=400 {
            let x = along[0] + (along[1] - along[0]) * count(a) / 400.0;
            for b in 0..=40 {
                let y = across[0] + (across[1] - across[0]) * count(b) / 40.0;
                sampled = sampled.max(dist(at(x + h, y), at(x - h, y)) / (2.0 * h));
            }
        }
        for target in [f64::INFINITY, 0.0] {
            let (bound, eps) = s
                .rational_partial_bound(axis, along, across, target)
                .unwrap();
            assert!(
                bound >= sampled * (1.0 - 1e-6),
                "{axis}: {bound} < {sampled}"
            );
            assert!(eps < 1e-12, "{eps}");
        }
        let o = 0.01;
        let b = s.strip_shift_bound(axis, along, across, o).unwrap();
        assert!(b >= o * sampled * (1.0 - 1e-6), "{b}");
    }
}

#[test]
fn a_rational_pcurve_past_a_rational_net_is_put_on_it() {
    let corner = &corners()[0];
    let s = corner.surface();
    let [a, _, c] = corner.u;
    let past = PAST[0];
    let (m, w) = (0.5 * (a + c), 0.5);
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pc = NurbsCurve::new(
        knots.clone(),
        vec![[a, -past], [m, 0.0], [c, 0.0]],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap();
    let onto = s.pcurve_onto_knots(&pc, 0.02).unwrap().unwrap();
    assert_eq!(onto.pcurve.points(), &[[a, 0.0], [m, 0.0], [c, 0.0]]);
    assert_eq!(onto.pcurve.weights(), Some(&[1.0, w, 1.0][..]));
    let moved = (0..=200)
        .map(|k| {
            let t = count(k) / 200.0;
            let side = scx_nurbs::Approach::Above;
            let ([u0, v0], [u1, v1]) = (
                pc.point(t, side).unwrap(),
                onto.pcurve.point(t, side).unwrap(),
            );
            dist(corner.continued(u0, v0), corner.continued(u1, v1))
        })
        .fold(0.0, f64::max);
    assert!(
        moved > 0.008 && moved <= onto.displacement && onto.displacement <= 0.02,
        "{moved} {}",
        onto.displacement
    );
}

/// The corner moved 1e5 mm from the origin is put on its patch as at home: the bound's
/// rounding follows the net's size, not its distance from the origin.
#[test]
fn a_pcurve_past_a_rational_net_far_from_the_origin_is_put_on_it() {
    let [mut corner, _] = corners();
    for row in &mut corner.rows {
        for p in row.iter_mut() {
            p[0] += 100.0;
        }
    }
    let [a, _, c] = corner.u;
    let pc = segment([a, -PAST[0]], [c, 0.0]);
    let far = corner
        .surface()
        .pcurve_onto_knots(&pc, 0.02)
        .unwrap()
        .unwrap();
    let home = corners()[0]
        .surface()
        .pcurve_onto_knots(&pc, 0.02)
        .unwrap()
        .unwrap();
    assert!(far.displacement <= 0.02);
    assert!(
        (far.displacement - home.displacement).abs() < 1e-6 * home.displacement,
        "{} {}",
        far.displacement,
        home.displacement
    );
}

/// The pcurve from u = −0.1 to 0.9 at v = 0.5, moved 0.1 along u onto [0, 1].
fn past_u() -> NurbsCurve<2> {
    segment([-0.1, 0.5], [0.9, 0.5])
}

/// A degree-(1, 1) rational patch is bounded; the same surface with every weight times
/// 1e-200 or 1e-160 is refused, its weight products underflowing, and times 1e200, its
/// products overflowing: never accepted with a bound that leaves them out.
#[test]
fn a_rational_net_whose_weight_products_underflow_or_overflow_is_refused() {
    let linear = vec![0.0, 0.0, 1.0, 1.0];
    let patch = |scale: f64| {
        let row = |u: f64, w: f64| vec![([u, 0.0, u], w * scale), ([u, 1.0, 2.0 * u], w * scale)];
        net(
            [1, 1],
            &[linear.clone(), linear.clone()],
            &[row(0.0, 1.0), row(1.0, 2.0)],
        )
    };
    let home = patch(1.0)
        .pcurve_onto_knots(&past_u(), 1.0)
        .unwrap()
        .unwrap();
    assert!(home.displacement > 0.1, "{}", home.displacement);
    for (scale, why) in [
        (1e-200, CollapseCause::WeightProducts),
        (1e-160, CollapseCause::WeightProducts),
        (1e200, CollapseCause::BoundNotFinite),
    ] {
        assert_eq!(
            cause(patch(scale).pcurve_onto_knots(&past_u(), 1.0)),
            why,
            "{scale:e}"
        );
    }
}

/// A patch whose points do not change along u moves along u only through its weights: at
/// v = 0.5, x = 1e-20 / (2 + u), and the move from u = −0.1 to 0 is 2.6e-22. With weights
/// near 2e-154 the weights' part is never dropped, so the bound still covers the move.
#[test]
fn a_rational_net_moved_only_by_its_tiny_weights_is_bounded_over_its_move() {
    let linear = vec![0.0, 0.0, 1.0, 1.0];
    let patch = |scale: f64| {
        let row = |w: f64| vec![([0.0, 0.0, 0.0], w * scale), ([1e-20, 0.0, 0.0], scale)];
        net(
            [1, 1],
            &[linear.clone(), linear.clone()],
            &[row(1.0), row(2.0)],
        )
    };
    let moved = 1e-20 * (1.0 / 1.9 - 1.0 / 2.0);
    for scale in [1.0, 2e-154] {
        let onto = patch(scale).pcurve_onto_knots(&past_u(), 1e-18);
        assert!(
            matches!(&onto, Ok(Some(o)) if o.displacement >= moved),
            "{scale:e}: {onto:?}"
        );
    }
}

/// Knots 0 to 1e300 with weights 1e10 and 2e10: the piece's length times its least weight
/// overflows, and the bound is never taken as zero for it.
#[test]
fn a_rational_net_whose_span_times_its_weight_overflows_is_not_bounded_by_zero() {
    let (l, w) = (1e300, 1e10);
    let row = |u: f64, k: f64| vec![([u, 0.0, u], k * w), ([u, 1.0, 2.0 * u], k * w)];
    let s = net(
        [1, 1],
        &[vec![0.0, 0.0, l, l], vec![0.0, 0.0, 1.0, 1.0]],
        &[row(0.0, 1.0), row(1.0, 2.0)],
    );
    let onto = s.pcurve_onto_knots(&segment([-0.1 * l, 0.5], [0.9 * l, 0.5]), 1.0);
    assert!(
        !matches!(&onto, Ok(Some(o)) if o.displacement < 0.1),
        "{onto:?}"
    );
}

/// A weight that turns negative past the range and a move past the tolerance are refused.
#[test]
fn what_a_rational_net_cannot_bound_is_refused() {
    // Weights 1, 10, 1 along v: continued 0.1 past v = 0 the weight is about −0.98.
    let at = |u: f64, v: f64, w: f64| ([u, v, u * v], w);
    let s = net(
        [1, 2],
        &[vec![0.0, 0.0, 1.0, 1.0], vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]],
        &[
            vec![at(0.0, 0.0, 1.0), at(0.0, 0.5, 10.0), at(0.0, 1.0, 1.0)],
            vec![at(1.0, 0.0, 1.0), at(1.0, 0.5, 10.0), at(1.0, 1.0, 1.0)],
        ],
    );
    assert!(matches!(
        cause(s.pcurve_onto_knots(&segment([0.5, -0.1], [0.5, 0.5]), 1.0)),
        CollapseCause::ContinuedWeight {
            axis: ParamAxis::V,
            ..
        }
    ));
    let corner = &corners()[0];
    let [a, _, c] = corner.u;
    assert!(matches!(
        cause(
            corner
                .surface()
                .pcurve_onto_knots(&segment([a, -PAST[0]], [c, 0.0]), 1e-4)
        ),
        CollapseCause::Displacement { .. }
    ));
}

/// A move along a direction within a strip is bounded by the surface's speed over it: at
/// least the overrun times that speed, not loose by much, on a polynomial patch (speed 2) and
/// a rational quarter cylinder (about 4.24 at its end); a rational strip off its range across
/// and a move that is not finite are refused.
#[test]
fn a_strip_shift_bound_covers_the_speed_over_the_strip() {
    let o = 1e-3;
    let s = flat((0.0, 1.0), (0.0, 1.0), 2.0);
    let b = s
        .strip_shift_bound(ParamAxis::U, [1.0, 1.0 + o], [0.2, 0.8], o)
        .unwrap();
    assert!(b >= 2.0 * o && b < 2.5 * o, "{b}");
    let b = s
        .strip_shift_bound(ParamAxis::V, [-o, 0.0], [0.0, 1.0], o)
        .unwrap();
    assert!(b >= 2.0 * o && b < 2.5 * o, "{b}");
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let c = quarter_cylinder();
    let b = c
        .strip_shift_bound(ParamAxis::U, [1.0 - o, 1.0], [0.0, 1.0], o)
        .unwrap();
    assert!(b >= o * 2.0 * w * 3.0 && b < o * 20.0, "{b}");
    assert!(
        c.strip_shift_bound(ParamAxis::U, [1.0 - o, 1.0], [0.0, 1.5], o)
            .is_err()
    );
    assert!(matches!(
        c.strip_shift_bound(ParamAxis::U, [1.0 - o, 1.0], [0.0, 1.0], f64::NAN),
        Err(NurbsSurfaceError::Collapse(CollapseCause::Strip))
    ));
    // A partial bound is a polynomial net's only.
    assert!(matches!(
        c.partial_bound(ParamAxis::U, [0.0, 1.0], 0.0, 0.0),
        Err(NurbsSurfaceError::Collapse(CollapseCause::RationalNet))
    ));
    // At one parameter across it is that iso-line's own: speed 2 on the flat patch.
    let b = s.partial_bound(ParamAxis::U, [0.5, 0.5], 0.0, 0.0).unwrap();
    assert!((2.0..2.0 * (1.0 + 1e-12)).contains(&b), "{b}");
}

/// The pin's `iso_reach` (#26121): a whole clamped side is read from its own control row. A
/// degree-one row's controls are points of the side, so one outside is a certified excursion
/// (`Some(false)`); a degree-two row with a control outside is open (`None`), not an
/// excursion; a piece short of the whole side takes the hull and answers `None` where
/// [`NurbsSurface::iso_within`] is false.
#[test]
fn a_whole_clamped_side_is_read_from_its_control_row() {
    let knots = |p: usize, n: usize| {
        let mut k = vec![0.0; p + 1];
        k.extend((1..n - p).map(|i| count(i) / count(n - p)));
        k.extend(vec![1.0; p + 1]);
        k
    };
    let side = |p: usize, n: usize, out: f64| {
        let rows: Vec<Vec<([f64; 3], f64)>> = (0..n)
            .map(|i| {
                let x = if i == n / 2 { out } else { 0.0 };
                vec![([x, 0.0, 0.0], 1.0), ([count(i), 1.0, 1.0], 1.0)]
            })
            .collect();
        net([p, 1], &[knots(p, n), knots(1, 2)], &rows)
    };
    let (u, at, whole) = (ParamAxis::U, [0.0, 0.0], [0.0, 1.0]);
    let o = [0.0; 3];
    assert_eq!(
        side(1, 5, 0.0).iso_reach(u, at, whole, o, 1e-9),
        Ok(Some(true))
    );
    assert_eq!(
        side(1, 5, 1e-4).iso_reach(u, at, whole, o, 1e-9),
        Ok(Some(false))
    );
    assert_eq!(side(2, 5, 1e-4).iso_reach(u, at, whole, o, 1e-9), Ok(None));
    assert_eq!(
        side(1, 5, 1e-4).iso_reach(u, at, [0.0, 0.9], o, 1e-9),
        Ok(None)
    );
    assert!(!side(1, 5, 1e-4).iso_within(u, at, whole, o, 1e-9).unwrap());
}

/// A side is within reach where the stored products over their weights are, which is where the surface
/// is read, and its points too. With a weight of `1e-320` the product of `0.1` keeps three digits.
#[test]
fn a_side_read_off_its_points_by_a_light_weight_is_not_within_reach() {
    let round = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
    let row = |light: f64, every: bool, degree: usize| {
        let rows: Vec<Vec<([f64; 3], f64)>> = round
            .iter()
            .enumerate()
            .map(|(i, [x, y])| {
                let w = if every || i == 1 { light } else { 1.0 };
                let above = if every { light } else { 1.0 };
                vec![([0.1, 0.0, -1.0], w), ([*x, *y, 0.0], above)]
            })
            .collect();
        let around = match degree {
            1 => vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0],
            _ => vec![0.0, 0.0, 0.0, 1.0, 3.0, 4.0, 4.0, 4.0],
        };
        net([degree, 1], &[around, vec![0.0, 0.0, 1.0, 1.0]], &rows)
    };
    let (u, at, whole, end) = (ParamAxis::U, [0.0, 0.0], [0.0, 4.0], [0.1, 0.0, -1.0]);
    let from = |s: &NurbsSurface<3>, t: f64| {
        let p = s.point([t, 0.0], [scx_nurbs::Approach::Above; 2]).unwrap();
        norm(&minus(p, end))
    };
    let light = row(1e-320, false, 1);
    assert!((1.9e-4..2.0e-4).contains(&from(&light, 1.0)));
    assert_eq!(light.iso_reach(u, at, whole, end, 1e-9), Ok(Some(false)));
    // Scaled up, the weights are ordinary and the digits still lost.
    let scaled = light.with_weights_scaled(200).unwrap();
    assert_eq!(scaled.iso_reach(u, at, whole, end, 1e-9), Ok(Some(false)));
    let all = row(1e-320, true, 1).with_weights_scaled(1000).unwrap();
    assert!(!all.iso_within(u, at, [0.0, 3.5], end, 1e-9).unwrap());
    // Not a point of the side where the degree is two: open, no excursion.
    let bent = row(1e-320, false, 2);
    assert_eq!(bent.iso_reach(u, at, whole, end, 1e-9), Ok(None));
    // Weights that keep the products' digits, light or heavy, one or all of them.
    for w in [1.0, 1e-12, 1e-290, 1e290] {
        for (every, degree) in [(false, 1), (false, 2), (true, 1), (true, 2)] {
            let s = row(w, every, degree);
            let got = s.iso_reach(u, at, whole, end, 1e-9);
            assert_eq!(got, Ok(Some(true)), "{w}, {every}, {degree}");
            // Part of the side is read by its hull. Its rounding is a part of the largest weight
            // there, so it holds for even ones alone.
            let part = s.iso_within(u, at, [0.0, 3.5], end, 1e-9).unwrap();
            assert_eq!(part, every || w == 1.0, "{w}, {every}, {degree}");
        }
    }
    // Neither a hull nor a net of one such weight is proved within it.
    for every in [false, true] {
        for s in [row(1e-320, every, 1), row(1e-320, every, 2)] {
            assert_ne!(s.iso_reach(u, at, [0.0, 3.5], end, 1e-9), Ok(Some(true)));
            assert_ne!(s.iso_reach(u, at, whole, end, 1e-9), Ok(Some(true)));
        }
    }
}

/// Products under the normal range are rounded by an amount that is no part of them: on the weight
/// `2^-1060` a point between two controls is up to `6e-5` off, and the bound says so. At a control it is
/// exact, so an end is still proved a point, or no point, whatever the weight.
#[test]
fn the_rounding_under_the_normal_range_is_in_the_bound() {
    let weights = [f64::from_bits(1 << 14), 1e-310, 1e-300, 1.0];
    let ends = [[0.0, 3.0, 1.0], [7.0, -5.0, 0.0]];
    let mut worst = 0.0f64;
    for w in weights {
        let at = |i: usize| {
            let x = ends.get(i)?.map(|c: f64| c * w);
            Some(Hom {
                x,
                w,
                ex: 0.0,
                ew: 0.0,
            })
        };
        let knots = [0.0, 0.0, 1.0, 1.0];
        for t in [0.0, 0.1, 1.0 / 3.0, 0.7, 1.0] {
            let want: [f64; 3] = core::array::from_fn(|k| ends[0][k] * (1.0 - t) + ends[1][k] * t);
            let line = de_boor(1, &knots, 2, at, t).unwrap();
            let piece = bezier_piece(1, &knots, 1, at, [t, 1.0]).unwrap()[0];
            for h in [line, piece] {
                let (p, says) = h.euclid().unwrap();
                let off = norm(&minus(p, want));
                assert!(off <= says + 1e-13, "{w} at {t}: {off}, {says} stated");
                if t == 0.0 || t == 1.0 {
                    assert!(says < 1e-13, "{w} at {t}: {says}");
                }
                worst = worst.max(off);
            }
        }
    }
    assert!(worst > 1e-6, "{worst}");
}
