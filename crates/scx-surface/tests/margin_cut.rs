// Written for solidcorex. Apache-2.0.
//! Row PF9058: a net's unused margin is cut off only where the part kept stays as it is, bit for
//! bit ([`cut_margin`]). The first two nets are the review's controls: a cut at the box of the
//! trims itself moved points inside it.

#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{
    Flaw, MarginCut, MarginKept, OtherSides, Surface, cut_margin, cut_margin_at_part,
    net_turns_back, nurbs_health, run_on_past_sliver,
};

/// The surface of degree `p` along u on `knots` and one along v, its row for each `x` running from
/// `(x, 0, 0)` to `(x, 1, 0)`, with `weights` row by row.
fn strip(p: usize, knots: &[f64], xs: &[f64], weights: Option<Vec<f64>>) -> NurbsSurface<3> {
    let points = xs
        .iter()
        .flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]])
        .collect();
    NurbsSurface::new(
        KnotVector::new(p, knots.to_vec()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(xs.len(), 2, points).unwrap(),
        weights.map(|w| Net::new(xs.len(), 2, w).unwrap()),
    )
    .unwrap()
}

fn keep(u0: f64, u1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, 0.0, u1, 1.0).unwrap()
}

fn folds(n: &NurbsSurface<3>) -> bool {
    net_turns_back(n) && nurbs_health(n).flaws.contains(&Flaw::Folds)
}

/// The same point, to the bit, at places all over `u0..=u1`, both ends included.
fn same_over(n: &NurbsSurface<3>, cut: &NurbsSurface<3>, u0: f64, u1: f64) {
    for i in 0..=64 {
        let u = if i == 64 {
            u1
        } else {
            u0 + (u1 - u0) * f64::from(i) / 64.0
        };
        for v in [0.0, 0.3, 0.5, 1.0] {
            for side in [Approach::Above, Approach::Below] {
                let at = |s: &NurbsSurface<3>| s.point([u, v], [side; 2]).unwrap();
                assert_eq!(at(n), at(cut), "{u} {v} {side:?}");
            }
        }
    }
}

const LINEAR: [f64; 6] = [0.0, 0.0, 1.0, 2.0, 3.0, 3.0];

/// The part kept runs 2e-8 past a knot, onto a span 200 times as steep: a cut at the knot would
/// put the end at 10.0000002, 3.98e-5 from where it is.
#[test]
fn a_part_kept_just_past_a_knot_keeps_the_span_it_reaches() {
    let n = strip(1, &LINEAR, &[0.0, 10.0, 2010.0, 11.0], None);
    assert!(folds(&n));
    let end = 1.000_000_02;
    let MarginCut { net: cut, moved } = cut_margin(&n, keep(0.0, end), OtherSides::Whole).unwrap();
    assert_eq!(moved, 0.0);
    assert!(!folds(&cut));
    assert_eq!(cut.knot_vector(ParamAxis::U).ends(), (0.0, 2.0));
    same_over(&n, &cut, 0.0, end);
    let x = cut.point([end, 0.5], [Approach::Above; 2]).unwrap()[0];
    assert!((x - 10.000_04).abs() < 1e-9, "{x}");
}

/// Row PF12647: the place past the part kept where nothing changes is a span on, and the net folds
/// before it. Cut at the part's own end as every other side may be, it does not.
#[test]
fn a_net_that_folds_short_of_the_next_place_is_cut_at_the_part() {
    let knots = [0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0];
    let n = strip(2, &knots, &[0.0, 1.0, 2.0, -5.0, -9.0], None);
    let part = keep(0.0, 0.5);
    let near = cut_margin(&n, part, OtherSides::Inside);
    for (cut, end) in [(near, 2.0), (cut_margin_at_part(&n, part), 0.5)] {
        let MarginCut { net: cut, moved } = cut.unwrap();
        assert_eq!(cut.knot_vector(ParamAxis::U).ends(), (0.0, end));
        assert_eq!(folds(&cut), end > 0.5);
        assert!(moved < 1e-14, "{moved}");
    }
}

/// Far from the origin a new row at 0.02 is rounded, and moves a straight use inside the part kept
/// by 1.8e-8: the end stays where the net has its own row.
#[test]
fn a_cut_writes_no_new_row_where_the_part_kept_reads_it() {
    let h = f64::from(1_u32 << 30);
    let n = strip(1, &LINEAR, &[h, h + 1.0, h + 2.0, h + 0.5], None);
    assert!(folds(&n));
    let MarginCut { net: cut, moved } = cut_margin(&n, keep(0.02, 1.0), OtherSides::Whole).unwrap();
    assert_eq!(moved, 0.0);
    assert!(!folds(&cut));
    assert_eq!(cut.knot_vector(ParamAxis::U).ends(), (0.0, 1.0));
    let row = |i| cut.points().row(i).unwrap().to_vec();
    assert_eq!(row(0), n.points().row(0).unwrap());
    assert_eq!(row(1), n.points().row(1).unwrap());
    same_over(&n, &cut, 0.02, 1.0);
}

/// A cubic on simple knots, weighted or not, is cut two knots past the end of the last span kept,
/// on either side; at a knot of multiplicity three, there.
#[test]
fn a_cubic_is_cut_where_its_last_span_reads_no_new_point() {
    let inner = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0];
    let mut knots = vec![0.0; 4];
    knots.extend(inner);
    knots.extend([10.0; 4]);
    let xs: Vec<f64> = (0..13)
        .map(|i| fmath::sin(f64::from(i) * 0.7) / 3.0)
        .collect();
    let heavy: Vec<f64> = (0..26).map(|i| 1.0 + f64::from(i) / 7.0).collect();
    for weights in [None, Some(heavy)] {
        let n = strip(3, &knots, &xs, weights);
        let MarginCut { net: cut, moved } =
            cut_margin(&n, keep(4.3, 5.6), OtherSides::Whole).unwrap();
        assert_eq!(moved, 0.0);
        assert_eq!(cut.knot_vector(ParamAxis::U).ends(), (2.0, 8.0));
        same_over(&n, &cut, 4.3, 5.6);
        // a point on an inner knot may be read from the span past it
        let MarginCut { net: cut, moved } =
            cut_margin(&n, keep(4.0, 5.0), OtherSides::Whole).unwrap();
        assert_eq!(moved, 0.0);
        assert_eq!(cut.knot_vector(ParamAxis::U).ends(), (1.0, 8.0));
        same_over(&n, &cut, 4.0, 5.0);
        let held = n.insert_knot(ParamAxis::U, 5.0, 2).unwrap();
        let MarginCut { net: cut, moved } =
            cut_margin(&held, keep(4.3, 5.0), OtherSides::Whole).unwrap();
        assert_eq!(moved, 0.0);
        assert_eq!(cut.knot_vector(ParamAxis::U).ends(), (2.0, 5.0));
        same_over(&held, &cut, 4.3, 5.0);
    }
}

/// A part that runs past an end of the net keeps the end; with nothing to cut on the other side
/// either the net is left, and why is said.
#[test]
fn a_net_with_no_place_to_cut_is_left() {
    let n = strip(1, &LINEAR, &[0.0, 10.0, 2010.0, 11.0], None);
    let MarginCut { net: cut, moved } = cut_margin(&n, keep(2.5, 3.25), OtherSides::Whole).unwrap();
    assert_eq!(moved, 0.0);
    assert_eq!(cut.knot_vector(ParamAxis::U).ends(), (2.0, 3.0));
    let past = cut_margin(&n, keep(-0.25, 2.0 + 1e-9), OtherSides::Whole);
    assert_eq!(past, Err(MarginKept::NoRoom));
}

/// One span across the net: there is no knot to cut at, the piece ends at the part kept, and how
/// far that lies from the net is bounded. Not where the part kept runs on past an end.
#[test]
fn a_cut_inside_a_span_states_how_far_it_moves() {
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let xs = [1000.1, 1000.4, 1000.7, 1000.2];
    for weights in [None, Some(vec![1.0, 1.5, 0.7, 1.1, 2.0, 1.3, 0.9, 1.7])] {
        let n = strip(3, &knots, &xs, weights);
        let MarginCut { net: cut, moved } =
            cut_margin(&n, keep(0.3, 0.6), OtherSides::Inside).unwrap();
        assert_eq!(cut.knot_vector(ParamAxis::U).ends(), (0.3, 0.6));
        assert!(moved > 0.0 && moved < 1e-10, "{moved}");
        for i in 0..=64 {
            let u = (0.3 + 0.3 * f64::from(i) / 64.0).min(0.6);
            let at = |s: &NurbsSurface<3>| s.point([u, 0.4], [Approach::Above; 2]).unwrap();
            let off = (Point3::from(at(&n)) - Point3::from(at(&cut))).length();
            // the two evaluations round too
            assert!(off <= moved + 1e-11, "{u}: {off}, {moved}");
        }
        assert_eq!(
            cut_margin(&n, keep(0.3, 0.6), OtherSides::Whole),
            Err(MarginKept::NoRoom)
        );
        // within a thousandth of the box of the net's own end, that end
        let MarginCut { net: cut, .. } =
            cut_margin(&n, keep(0.3, 0.999_5), OtherSides::Inside).unwrap();
        assert_eq!(cut.knot_vector(ParamAxis::U).ends(), (0.3, 1.0));
        assert_eq!(
            cut_margin(&n, keep(0.3, 1.01), OtherSides::Inside),
            Err(MarginKept::Changed)
        );
    }
}

/// A piece of a closed net is read on that net's formula, and a cut of it would be read on its own
/// numbers: 1e-9 off here, with nothing in the stored rows to show it. It is left whole.
#[test]
fn a_piece_read_on_another_net_s_formula_is_left() {
    let rows = [[0.0, 5.0], [0.0, 0.0], [10.0, 0.0], [0.0, 5.0 + 1e-9]];
    let points = rows
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let whole = NurbsSurface::new(
        KnotVector::new(1, LINEAR.to_vec()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(4, 2, points).unwrap(),
        None,
    )
    .unwrap()
    .with_stated_period(ParamAxis::U)
    .unwrap();
    let copies = whole.copies_about(ParamAxis::U, 0..=1, 1).unwrap();
    let (piece, _) = copies.split(ParamAxis::U, 4.0).unwrap();
    let part = keep(2.0, 3.0);
    // the same rows with no formula but their own are cut
    let own = cut_margin(&piece, part, OtherSides::Whole).unwrap();
    let piece = piece.as_piece_of(Arc::new(whole));
    for other in [OtherSides::Whole, OtherSides::Inside] {
        assert_eq!(cut_margin(&piece, part, other), Err(MarginKept::Piece));
    }
    let u = 3.0 - 1e-11;
    let spot = Extent2d::from_bounds(u, 0.5, u, 0.5).unwrap();
    let y = |n: NurbsSurface<3>| Surface::Nurbs(Arc::new(n)).jet1_over(spot).unwrap().p.y;
    let (before, after) = (y(piece), y(own.net));
    assert!(before.lo > after.hi, "{before:?} {after:?}");
}

/// Where the net turns a corner at the cut the slope from inside stays, 1 here; the one from outside
/// was 2 and is the inside's now.
#[test]
fn a_cut_at_a_corner_keeps_the_slope_from_inside() {
    let n = strip(1, &LINEAR, &[0.0, 1.0, 3.0, 0.5], None);
    let part = keep(0.02, 1.0);
    let MarginCut { net: cut, moved } = cut_margin(&n, part, OtherSides::Whole).unwrap();
    assert_eq!(moved, 0.0);
    let slope = |n: &NurbsSurface<3>, side| {
        let jet = n.jet::<1>([1.0, 0.5], [side; 2]).unwrap();
        jet.get(1, 0).unwrap()[0]
    };
    assert_eq!(
        (slope(&n, Approach::Below), slope(&cut, Approach::Below)),
        (1.0, 1.0)
    );
    assert_eq!(
        (slope(&n, Approach::Above), slope(&cut, Approach::Above)),
        (2.0, 1.0)
    );
    assert_eq!(cut.knot_vector(ParamAxis::U).ends(), (0.0, 1.0));
}

/// Row PF13824: a span 2e-8 wide at the net's end, whose points stand 1e-7 apart in no order, turns
/// back there and no cut may leave it out. The span before it runs on instead, over the whole domain,
/// by no more than is stated; a part that stops short of the sliver, and a last span of some length,
/// are left.
#[test]
fn a_sliver_at_the_end_is_run_over_by_the_span_before_it() {
    let end = 1.0 + 2.0e-8;
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, end, end, end];
    // a sheet that bends up to a slope of one: a flat one that turns back within the zone is no fold
    let bent = |knots: &[f64], across: &[[f64; 2]]| {
        let points = across
            .iter()
            .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        NurbsSurface::new(
            KnotVector::new(2, knots.to_vec()).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(across.len(), 2, points).unwrap(),
            None,
        )
        .unwrap()
    };
    let (out, back) = (1.0e-7, -1.0e-7);
    let mut across = [
        [0.0, 0.0],
        [1.0, 0.0],
        [2.0, 1.0],
        [2.0 + out, 1.0 + out],
        [2.0 + back, 1.0 + back],
    ];
    let n = bent(&knots, &across);
    // the same with the far end first
    let turned: Vec<f64> = knots.iter().rev().map(|k| end - k).collect();
    across.reverse();
    let turned = bent(&turned, &across);
    assert!(folds(&n) && folds(&turned));
    for n in [&n, &turned] {
        assert!(cut_margin(n, keep(0.0, end), OtherSides::Inside).is_err());
        let MarginCut { net, moved } = run_on_past_sliver(n, keep(0.0, end)).unwrap();
        assert!(!folds(&net));
        assert_eq!(net.domain(), n.domain());
        assert!(moved > 0.0 && moved < 4.0e-7, "{moved}");
        for i in 0..=64 {
            // evenly over the domain, and over each end's own 2e-8
            let f = f64::from(i) / 64.0;
            for u in [end * f, 2.0e-8 * f, end - 2.0e-8 * f] {
                let at = |s: &NurbsSurface<3>| {
                    Point3::from_array(s.point([u.min(end), 0.3], [Approach::Above; 2]).unwrap())
                };
                let off = at(n).distance(at(&net));
                assert!(off <= moved, "{u}: {off} past {moved}");
            }
        }
    }
    // a part that goes on past the net's ends, along u and v: there each net is its end piece's own
    // polynomial, and over the sliver's length once more the two part several times as far
    for (n, past) in [(&n, [0.0, end + 2.0e-8]), (&turned, [-2.0e-8, end])] {
        let within = run_on_past_sliver(n, keep(0.0, end)).unwrap();
        for (kept, least) in [
            (keep(past[0], past[1]), 1.2445e-6),
            // what a turned copy's face holds: a rounding past the end
            (keep(-1.2e-15, end + 1.2e-15), 0.0),
            (
                Extent2d::from_bounds(past[0], -0.5, past[1], 1.5).unwrap(),
                1.2445e-6,
            ),
        ] {
            let MarginCut { net, moved } = run_on_past_sliver(n, kept).unwrap();
            assert_eq!(net, within.net);
            assert!(moved >= least && moved < 4.0e-6, "{moved}");
            let mut most = 0.0_f64;
            for i in 0..=64 {
                let f = f64::from(i) / 64.0;
                let (lo, hi) = (kept.x_min(), kept.x_max());
                for u in [lo + (hi - lo) * f, lo + 4.0e-8 * f, hi - 4.0e-8 * f] {
                    for v in [kept.y_min(), 0.3, kept.y_max()] {
                        let at = |s: &NurbsSurface<3>| {
                            Point3::from_array(s.point([u, v], [Approach::Above; 2]).unwrap())
                        };
                        most = most.max(at(n).distance(at(&net)));
                    }
                }
            }
            assert!(most >= least && most <= moved, "{most} past {moved}");
        }
    }
    // a weight that falls from 1 to a half over the sliver is gone before its length twice more:
    // nothing bounds what the net does there
    let weights = [1.0, 1.0, 1.0, 1.0, 0.5];
    let weights = weights.iter().flat_map(|&w| [w, w]).collect();
    let falls = strip(2, &knots, &[0.0, 1.0, 2.0, 2.0, 2.0], Some(weights));
    assert!(run_on_past_sliver(&falls, keep(0.0, end)).is_ok());
    assert_eq!(
        run_on_past_sliver(&falls, keep(0.0, end + 4.0e-8)).unwrap_err(),
        MarginKept::Changed
    );
    assert_eq!(
        run_on_past_sliver(&n, keep(0.0, 1.0)).unwrap_err(),
        MarginKept::NoRoom
    );
    let wide = strip(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.5, 1.5, 1.5],
        &[0.0, 1.0, 2.0, 2.5, 3.0],
        None,
    );
    assert_eq!(
        run_on_past_sliver(&wide, keep(0.0, 1.5)).unwrap_err(),
        MarginKept::NoRoom
    );
}
