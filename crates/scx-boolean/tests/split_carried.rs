// Written for solidcorex. Apache-2.0.
//! [`split_carried`]: a body split by a spline surface that ends inside it, run on straight across
//! the body. Every volume is a closed form: the area under the curve (exact by Gauss's rule, a
//! polynomial's) and the straight parts beside it, times the height.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, Sides, SplitRefusal, Tool, boolean, split,
    split_carried,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EntityKind, FaceId, RegionId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::blend::{Blend, NetFit, Section, Side, Size, Support};
use scx_surface::{
    BlendSurface, CarryError, Definition, Extrusion, NotCarried, Plane, Procedural, Revolution,
    Screw, Surface, Sweep,
};
use scx_testkit::bodies::made;

/// Where a case stands: its sizes times `scale`, in `frame`.
#[derive(Clone, Copy)]
struct Place {
    frame: Frame,
    scale: f64,
}

fn at_origin() -> Place {
    turned([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 1.0)
}

fn turned(o: [f64; 3], z: [f64; 3], x: [f64; 3], scale: f64) -> Place {
    let [z, x] = [z, x].map(|[a, b, c]| Vec3::new(a, b, c));
    let x = x - z * (x.dot(z) / z.dot(z));
    let frame = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
    Place { frame, scale }
}

impl Place {
    fn point(&self, [x, y, z]: [f64; 3]) -> Point3 {
        let f = &self.frame;
        let along = f.x().as_vec() * x + f.y().as_vec() * y + f.z().as_vec() * z;
        f.origin() + along * self.scale
    }

    fn block(&self, from: [f64; 3], size: [f64; 3]) -> Brep {
        let f = Frame::new(
            self.point(from),
            self.frame.z().as_vec(),
            self.frame.x().as_vec(),
        );
        let size = size.map(|s| Length::from_mm(s * self.scale));
        made::block(&f.unwrap(), size, &Document::default())
            .unwrap()
            .body
    }

    /// The Bézier net of `rows`, along `u`, each a list of points along `v`.
    fn net(&self, rows: &[Vec<[f64; 3]>], weights: Option<Vec<f64>>) -> Surface {
        let knots = |n: usize| {
            let ends = [vec![0.0; n], vec![1.0; n]].concat();
            KnotVector::new(n - 1, ends).unwrap()
        };
        let (r, c) = (rows.len(), rows[0].len());
        let points = rows
            .concat()
            .iter()
            .map(|p| self.point(*p).to_array())
            .collect();
        let weights = weights.map(|w| Net::new(r, c, w).unwrap());
        let s = NurbsSurface::new(knots(r), knots(c), Net::new(r, c, points).unwrap(), weights);
        Surface::Nurbs(Arc::new(s.unwrap()))
    }

    /// The curve of `poles` in the plane, from `z` to `z`.
    fn wall(&self, poles: &[[f64; 2]], z: [f64; 2]) -> Surface {
        let row = |&[x, y]: &[f64; 2]| z.map(|z| [x, y, z]).to_vec();
        self.net(&poles.iter().map(row).collect::<Vec<_>>(), None)
    }
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// Both sides' volumes, `[front, back]`, in units of the case; each region, taken out
/// as its own body, is a solid that is clean under the full check.
fn volumes(sides: &Sides, scale: f64) -> [f64; 2] {
    let b = &sides.done.body;
    for &r in sides.front.iter().chain(&sides.back) {
        let (part, _) = b.part(&[r], &Document::default()).unwrap();
        let found = under(Proofs::Prove, |cx| {
            scx_check::check(&part, cx, scx_check::Scope::Full).unwrap()
        });
        assert!(found.is_clean(), "{r:?}: {found:?}");
        assert_eq!(found.class, scx_check::Class::Solid, "{r:?}");
    }
    let of = |regions: &[RegionId]| {
        let mut v = 0.0;
        for s in regions.iter().flat_map(|&r| b.region(r).unwrap().shells()) {
            let (width, mut budget) = (1e-6 * (scale * scale * scale), Budget::unlimited());
            let e = scx_mass::enclose_shell(b, s.id(), width, &mut budget, &Stop::new()).unwrap();
            v += 0.5 * (e.lo + e.hi);
        }
        v / (scale * scale * scale)
    };
    [of(&sides.front), of(&sides.back)]
}

/// The two volumes are `want` in either order, in both modes.
fn splits(place: Place, body: &Brep, by: &Surface, want: [f64; 2]) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let sides = under(proofs, |cx| split_carried(body, by, cx)).unwrap();
        assert!(sides.clear.is_empty(), "{proofs:?}: {:?}", sides.clear);
        let mut got = volumes(&sides, place.scale);
        got.sort_by(f64::total_cmp);
        let mut want = want;
        want.sort_by(f64::total_cmp);
        for (g, w) in got.iter().zip(want) {
            assert!(
                (g - w).abs() < 1e-5 * w,
                "{proofs:?}: got {got:?}, want {want:?}"
            );
        }
    }
}

fn refuses(body: &Brep, by: &Surface, why: NotCarried) {
    let want = BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::NotCarried(why)));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let got = under(proofs, |cx| split_carried(body, by, cx)).map(|_| ());
        assert_eq!(got, Err(want), "{proofs:?}");
    }
}

/// `y dx` along the cubic of `poles`: a polynomial of degree 5, exact by three points.
fn area_under(poles: [[f64; 2]; 4]) -> f64 {
    area_to(poles, 1.0)
}

/// [`area_under`] from the start to the parameter `end`.
fn area_to(poles: [[f64; 2]; 4], end: f64) -> f64 {
    let g = 0.5 * 0.6_f64.sqrt();
    [(0.5 - g, 5.0), (0.5, 8.0), (0.5 + g, 5.0)]
        .iter()
        .map(|&(t, w)| {
            let (t, w) = (end * t, end * w);
            let s = 1.0 - t;
            let y = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
            let y: f64 = y.iter().zip(poles).map(|(b, p)| b * p[1]).sum();
            let d = [s * s, 2.0 * s * t, t * t];
            let dx: f64 = (0..3)
                .map(|i| 3.0 * d[i] * (poles[i + 1][0] - poles[i][0]))
                .sum();
            y * dx * w / 18.0
        })
        .sum()
}

const STEP: [[f64; 2]; 4] = [[6.0, 8.0], [10.0, 8.0], [14.0, 11.0], [18.0, 11.0]];

#[test]
fn a_block_is_split_by_a_spline_wall_that_ends_inside_it() {
    let places = [
        at_origin(),
        turned([310.0, -75.0, 42.0], [0.3, -0.5, 0.8], [1.0, 0.2, 0.1], 1.0),
        turned([1.0, 2.0, 3.0], [1.0, 2.0, 2.0], [0.0, 1.0, 0.3], 0.01),
        turned([1.0, 2.0, 3.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 100.0),
    ];
    for place in places {
        let block = place.block([0.0; 3], [24.0, 18.0, 10.0]);
        // out through the top and floor; inside on all four sides; one side out, one on the top
        for z in [[-2.0, 12.0], [3.0, 7.0], [-1.0, 10.0]] {
            splits(place, &block, &place.wall(&STEP, z), [2280.0, 2040.0]);
        }
    }
}

#[test]
fn a_box_the_carried_wall_does_not_reach_is_given_apart() {
    // The block and the wall above, carried on along y = 8 and y = 11, and a box from y = 30 on.
    let place = at_origin();
    let block = place.block([0.0; 3], [24.0, 18.0, 10.0]);
    let far = place.block([0.0, 30.0, 0.0], [5.0, 10.0, 10.0]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let body = under(proofs, |cx| boolean(&block, &far, BooleanOp::Union, cx)).unwrap();
        let by = place.wall(&STEP, [3.0, 7.0]);
        let mut sides = under(proofs, |cx| split_carried(&body.body, &by, cx)).unwrap();
        let counts = [&sides.front, &sides.back, &sides.clear].map(Vec::len);
        assert_eq!(counts, [1, 1, 1], "{proofs:?}");
        assert!(sides.all_on_a_side().is_err());
        let mut got = volumes(&sides, 1.0).to_vec();
        got.sort_by(f64::total_cmp);
        // the box alone, as a side of its own
        sides.front = core::mem::take(&mut sides.clear);
        got.push(volumes(&sides, 1.0)[0]);
        for (g, w) in got.iter().zip([2040.0, 2280.0, 500.0]) {
            assert!((g - w).abs() < 1e-5 * w, "{proofs:?}: {got:?}");
        }
    }
}

#[test]
fn a_slanted_end_runs_on_along_its_tangent() {
    // The tangents: from (5, 7) with slope 0.5 back to y = 4.5 at x = 0, and from (15, 6) with
    // slope -0.25 on to y = 4 at x = 23.
    let poles = [[5.0, 7.0], [9.0, 9.0], [11.0, 7.0], [15.0, 6.0]];
    let area = 5.0 * (4.5 + 7.0) / 2.0 + area_under(poles) + 8.0 * (6.0 + 4.0) / 2.0;
    let place = at_origin();
    let block = place.block([0.0; 3], [23.0, 14.0, 9.0]);
    let below = 9.0 * area;
    let want = [below, 23.0 * 14.0 * 9.0 - below];
    splits(place, &block, &place.wall(&poles, [2.0, 5.0]), want);
}

#[test]
fn an_arc_written_as_a_rational_net_runs_on_straight() {
    // A quarter arc of 6 about (6, 12), from (6, 6) along x to (12, 12) along y.
    let place = at_origin();
    let block = place.block([0.0; 3], [24.0, 18.0, 10.0]);
    let arc = [[6.0, 6.0], [12.0, 6.0], [12.0, 12.0]];
    let rows = arc.map(|[x, y]| vec![[x, y, 3.0], [x, y, 7.0]]);
    let w = 0.5_f64.sqrt();
    let by = place.net(&rows, Some(vec![1.0, 1.0, w, w, 1.0, 1.0]));
    let corner = 10.0 * (12.0 * 12.0 - (36.0 - 9.0 * PI));
    splits(place, &block, &by, [corner, 4320.0 - corner]);
}

#[test]
fn a_surface_past_the_body_gives_what_it_gives_by_itself() {
    let place = at_origin();
    let block = place.block([0.0; 3], [24.0, 18.0, 10.0]);
    let poles = [[-3.0, 8.0], [8.0, 6.0], [16.0, 13.0], [27.0, 11.0]];
    let by = place.wall(&poles, [-2.0, 12.0]);
    let [alone, carried] = [
        under(Proofs::Prove, |cx| split(&block, &Tool::Surface(&by), cx)).unwrap(),
        under(Proofs::Prove, |cx| split_carried(&block, &by, cx)).unwrap(),
    ];
    assert_eq!((&alone.front, &alone.back), (&carried.front, &carried.back));
    let [a, b] = [&alone, &carried].map(|s| volumes(s, 1.0).map(f64::to_bits));
    assert_eq!(a, b);
}

/// A loop open below: its two ends run down towards each other and cross at (12, 2.4).
const HOOK: [[f64; 2]; 4] = [[9.0, 6.0], [4.0, 12.0], [20.0, 12.0], [15.0, 6.0]];

#[test]
fn ends_that_run_into_each_other_inside_the_body_are_refused() {
    let place = at_origin();
    let by = place.wall(&HOOK, [-2.0, 12.0]);
    refuses(
        &place.block([0.0; 3], [24.0, 18.0, 10.0]),
        &by,
        NotCarried::RunsIntoItself,
    );
    // Above the crossing the same ends stay apart: at y = 3 they are at 11.5 and 12.5.
    let below_the_curve = area_under(HOOK) - 6.0 * 3.0;
    let ends = 3.0 * (6.0 + 1.0) / 2.0;
    let inside = 10.0 * (below_the_curve - 6.0 * 3.0 + ends);
    let block = place.block([0.0, 3.0, 0.0], [24.0, 15.0, 10.0]);
    splits(place, &block, &by, [inside, 3600.0 - inside]);
}

#[test]
fn a_flat_face_that_narrows_folds_where_its_sides_would_meet() {
    // Its rows meet at x = 12.
    let place = at_origin();
    let block = place.block([0.0; 3], [24.0, 18.0, 10.0]);
    let rows = [
        vec![[-1.0, 9.0, -3.125], [-1.0, 9.0, 13.125]],
        vec![[8.0, 9.0, 2.5], [8.0, 9.0, 7.5]],
    ];
    refuses(&block, &place.net(&rows, None), NotCarried::Folds);
}

#[test]
fn a_side_that_is_a_point_is_refused() {
    let place = at_origin();
    let block = place.block([0.0; 3], [24.0, 18.0, 10.0]);
    let rows = [
        vec![[-1.0, 9.0, -2.0], [-1.0, 9.0, 12.0]],
        vec![[8.0, 9.0, 5.0], [8.0, 9.0, 5.0]],
    ];
    refuses(
        &block,
        &place.net(&rows, None),
        NotCarried::ClosesToPoint(scx_nurbs_surface::Boundary::UMax),
    );
}

#[test]
fn the_carry_is_paid_for_and_stops() {
    let place = at_origin();
    let block = place.block([0.0; 3], [24.0, 18.0, 10.0]);
    let by = place.wall(&STEP, [3.0, 7.0]);
    let across = block.bounding_box().unwrap();
    let run = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let made = scx_surface::carry_across(
            &by,
            [true; 4],
            &across,
            1e-5,
            Proofs::Prove,
            &mut budget,
            stop,
        );
        (made, budget.used())
    };
    let (made, used) = run(u64::MAX, &Stop::new());
    assert!(made.unwrap().past.iter().all(Option::is_some));
    assert!(run(used, &Stop::new()).0.is_ok());
    assert!(run(used - 1, &Stop::new()).0.is_err());
    let stop = Stop::new();
    stop.set();
    let (doc, settings) = (Document::default(), Settings::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let stopped = split_carried(&block, &by, &mut cx).map(|_| ());
    assert_eq!(stopped, Err(BooleanError::Cancelled));
    assert!(matches!(
        run(u64::MAX, &stop),
        (
            Err(CarryError::Halted(scx_surface::one_to_one::Halted::Stopped)),
            0
        )
    ));
}

#[test]
fn a_rational_net_with_uneven_weights_moves_no_farther_than_it_says() {
    // The middle row's weight is 0.9 at z = 3 and 1.1 at z = 7: the ratio to the end rows changes
    // along the side. Its rows are conics, each from (6, 6) along x to (12, 12) along y.
    let place = at_origin();
    let block = place.block([0.0; 3], [24.0, 18.0, 10.0]);
    let rows = [[6.0, 6.0], [12.0, 6.0], [12.0, 12.0]].map(|[x, y]| vec![[x, y, 3.0], [x, y, 7.0]]);
    let weighted = |low, high| place.net(&rows, Some(vec![1.0, 1.0, low, high, 1.0, 1.0]));
    // Weights of 0.5 and 1.5 come to 0 at z = 1, where the corner between two carried sides folds.
    refuses(&block, &weighted(0.5, 1.5), NotCarried::Folds);
    let by = weighted(0.9, 1.1);
    let across = block.bounding_box().unwrap();
    let made = scx_surface::carry_across(
        &by,
        [true; 4],
        &across,
        1e-5,
        Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(made.source <= 0.25e-5, "{}", made.source);
    for i in 0..=8 {
        for j in 0..=8 {
            let at = Point2::new(f64::from(i) / 8.0, f64::from(j) / 8.0);
            let moved = by.point(at).distance(made.surface.point(at));
            assert!(
                moved <= made.source + 1e-12,
                "{at:?}: {moved} past {}",
                made.source
            );
        }
    }
    let sides = under(Proofs::Prove, |cx| split_carried(&block, &by, cx)).unwrap();
    let [front, back] = volumes(&sides, 1.0);
    assert!(
        (front + back - 4320.0).abs() < 1e-5 * 4320.0,
        "{front} and {back}"
    );
}

/// The block of 24 x 18 x 10 less the box from `from` of `size`.
fn block_less(from: [f64; 3], size: [f64; 3]) -> Brep {
    let place = at_origin();
    let [block, off] = [
        place.block([0.0; 3], [24.0, 18.0, 10.0]),
        place.block(from, size),
    ];
    under(Proofs::Prove, |cx| {
        boolean(&block, &off, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body
}

#[test]
fn a_surface_through_one_leg_of_an_l_leaves_the_other_whole() {
    // One leg x 0 to 12 and y 0 to 18, the other x 12 to 24 and y 0 to 6: 2880. The surface leaves
    // the first at x = 12 and ends in the empty corner, at (13, 8.5), falling by 1 in 2: carried on
    // it would come into the other leg at x = 18.
    let body = block_less([12.0, 6.0, -1.0], [13.0, 13.0, 12.0]);
    let poles = [[4.0, 12.0], [7.0, 12.0], [10.0, 10.0], [13.0, 8.5]];
    let above = 10.0 * (12.0 * 18.0 - 4.0 * 12.0 - area_to(poles, 8.0 / 9.0));
    for z in [[-2.0, 12.0], [3.0, 7.0]] {
        let by = at_origin().wall(&poles, z);
        splits(at_origin(), &body, &by, [above, 2880.0 - above]);
    }
    // All of it in the empty corner: nothing is carried on, and nothing is cut.
    let clear = [[14.0, 12.0], [16.0, 12.0], [18.0, 10.0], [20.0, 9.0]];
    let by = at_origin().wall(&clear, [3.0, 7.0]);
    let got = under(Proofs::Prove, |cx| split_carried(&body, &by, cx)).map(|_| ());
    let want = BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::DoesNotDivide));
    assert_eq!(got, Err(want));
}

#[test]
fn a_side_that_ends_in_a_gap_stays_there() {
    // A slot, x 14 to 17 and y from 4 up: 3900 in two legs. The surface ends at x = 15.
    let body = block_less([14.0, 4.0, -1.0], [3.0, 15.0, 12.0]);
    let poles = [[6.0, 8.0], [9.0, 8.0], [12.0, 11.0], [15.0, 11.0]];
    let above = 10.0 * (14.0 * 18.0 - 6.0 * 8.0 - area_to(poles, 8.0 / 9.0));
    for z in [[-2.0, 12.0], [3.0, 7.0]] {
        let by = at_origin().wall(&poles, z);
        splits(at_origin(), &body, &by, [above, 3900.0 - above]);
    }
}

#[test]
fn a_side_that_ends_before_a_gap_goes_on_through_the_material_past_it() {
    // The same slot; the surface ends at x = 12, in the first leg, and goes on level at y = 11.
    let body = block_less([14.0, 4.0, -1.0], [3.0, 15.0, 12.0]);
    let poles = [[3.0, 8.0], [6.0, 8.0], [9.0, 11.0], [12.0, 11.0]];
    let below = 10.0 * (3.0 * 8.0 + area_under(poles) + 12.0 * 11.0 - 3.0 * 7.0);
    for z in [[-2.0, 12.0], [3.0, 7.0]] {
        let by = at_origin().wall(&poles, z);
        splits(at_origin(), &body, &by, [below, 3900.0 - below]);
    }
}

#[test]
fn a_side_in_a_pocket_is_asked_again_when_it_grows_past_the_floor() {
    // A pocket from the top down to z = 4, x 14 to 17 and y 6 to 13: 4194. The surface ends in it at
    // x = 15, over z 5 to 7. Its low side is carried on down through the block, and the end at x = 15,
    // longer now, is in the material under the floor.
    let body = block_less([14.0, 6.0, 4.0], [3.0, 7.0, 7.0]);
    let poles = [[6.0, 8.0], [9.0, 8.0], [12.0, 11.0], [15.0, 11.0]];
    let all = area_under(poles);
    let in_pocket = all - area_to(poles, 8.0 / 9.0) + 2.0 * 11.0 - 3.0 * 6.0;
    let below = 10.0 * (6.0 * 8.0 + all + 9.0 * 11.0) - 6.0 * in_pocket;
    let by = at_origin().wall(&poles, [5.0, 7.0]);
    splits(at_origin(), &body, &by, [below, 4194.0 - below]);
}

/// The cubic of `poles`, and its range.
fn cubic(poles: [[f64; 3]; 4]) -> (Curve, Extent1d) {
    let knots = KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
    let c = NurbsCurve::new(knots, poles.to_vec(), None).unwrap();
    (Curve::Nurbs(Arc::new(c)), Extent1d::new(0.0, 1.0).unwrap())
}

#[test]
fn an_extrusion_and_a_revolution_that_end_inside_the_block_split_it() {
    let block = at_origin().block([0.0; 3], [24.0, 18.0, 10.0]);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let of = |p: Result<Procedural, _>| Surface::Procedural(Arc::new(p.unwrap()));

    let (c, range) = cubic(STEP.map(|[x, y]| [x, y, 0.0]));
    let e = Extrusion::new(&c, range, up, Extent1d::new(3.0, 7.0).unwrap()).unwrap();
    splits(
        at_origin(),
        &block,
        &of(Procedural::new(e)),
        [2280.0, 2040.0],
    );

    // Round the axis at (12, 9): radius r = 4 + 3 t^2 - 2 t^3 at z = 3 + 4 t, upright at both ends, so
    // 4 below it and 5 above. The integral of r^2 dz is 4 (16 + 8 / 2 + 13 / 35).
    let r = [[4.0, 3.0], [4.0, 13.0 / 3.0], [5.0, 17.0 / 3.0], [5.0, 7.0]];
    let (c, range) = cubic(r.map(|[r, z]| [12.0 + r, 9.0, z]));
    let r = Revolution::new(&c, range, Point3::new(12.0, 9.0, 0.0), up).unwrap();
    let inside = PI * (3.0 * 16.0 + 4.0 * (20.0 + 13.0 / 35.0) + 3.0 * 25.0);
    splits(
        at_origin(),
        &block,
        &of(Procedural::new(r)),
        [inside, 4320.0 - inside],
    );
}

/// [`splits`], and what the split owes.
fn splits_owing(body: &Brep, by: &Surface, want: [f64; 2], owing: &[Owed]) {
    splits(at_origin(), body, by, want);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let owed: Vec<Owed> = under(proofs, |cx| {
            let mark = cx.scratch.owed_mark();
            split_carried(body, by, cx).unwrap();
            let owed = cx.scratch.take_owed(mark);
            owed.into_iter().map(|o| o.owed).collect()
        });
        assert_eq!(owed, owing, "{proofs:?}");
    }
}

/// The round of radius 6 between the planes x = 0 and y = 0, its ball about (6, 6), over `z`.
fn round(z: [f64; 2]) -> Surface {
    let plane = |x: Vec3, n: Vec3| {
        let frame = Frame::new(Point3::ORIGIN, n, x).unwrap();
        Arc::new(Surface::Plane(Plane::new(frame)))
    };
    let (x, y, up) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    // on each plane, its foot 6 from the edge and along z
    let rail = |at: [f64; 2], along: [f64; 2]| {
        let (at, along) = (Point2::new(at[0], at[1]), Vec2::new(along[0], along[1]));
        Curve2::Line(Line2::new(at, along).unwrap())
    };
    let blend = Blend::new(
        [
            // u = y, v = z
            Support::new(plane(y, x), Side::Front, rail([6.0, 0.0], [0.0, 1.0])),
            // u = x, v = -z
            Support::new(plane(x, y), Side::Front, rail([6.0, 0.0], [0.0, -1.0])),
        ],
        Curve::Line(Line::new(Point3::new(6.0, 6.0, 0.0), up).unwrap()),
        Size::Constant(Length::from_mm(6.0)),
        Section::Circle,
    )
    .unwrap();
    let over = Extent1d::new(z[0], z[1]).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let net = blend.to_nurbs(over, 1e-6, NetFit::Exact, &mut budget, &stop);
    let def = Definition::Blend(BlendSurface::from(net.unwrap()));
    Surface::Procedural(Arc::new(Procedural::new(def).unwrap()))
}

#[test]
fn a_round_past_the_body_splits_it_and_one_that_ends_in_it_is_refused() {
    // The block x and y 1 to 9: the quarter circle about (6, 6) leaves it at (1, 6 - sqrt 11) and
    // (6 - sqrt 11, 1), and cuts off the corner at (1, 1).
    let block = at_origin().block([1.0, 1.0, 0.0], [8.0, 8.0, 10.0]);
    let root = 11.0_f64.sqrt();
    let turn = fmath::asin(5.0 / 6.0) - fmath::asin(root / 6.0);
    let corner = 10.0 * (25.0 - 5.0 * root - 18.0 * turn);
    let want = [corner, 640.0 - corner];
    splits_owing(&block, &round([-2.0, 12.0]), want, &[]);
    refuses(&block, &round([3.0, 7.0]), NotCarried::HeldByDefinition);
}

/// The winding ramp z = 5 + 8 a / (2 pi) over the angles `a` from `-turn` to `turn` (radians) about
/// the z axis, from 9 to 16 off it.
fn ramp(turn: f64) -> Surface {
    let screw = Screw::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        8.0,
        Extent1d::new(-turn, turn).unwrap(),
        None,
        Resolution::default(),
    )
    .unwrap();
    let out = Line::new(Point3::new(0.0, 0.0, 5.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let from = Extent1d::new(9.0, 16.0).unwrap();
    let sweep = Sweep::new(&Curve::Line(out), from, screw).unwrap();
    let made = Procedural::new(Definition::Sweep(sweep)).unwrap();
    Surface::Procedural(Arc::new(made))
}

#[test]
fn a_swept_ramp_past_the_body_splits_it_and_one_that_ends_in_it_is_refused() {
    // The block x 10 to 14, y -3 to 3, z 0 to 12 reaches 0.3 radians either way. What the ramp
    // rises above z = 5 on one side of y = 0 it falls below on the other: 24 x 5 under it.
    let block = at_origin().block([10.0, -3.0, 0.0], [4.0, 6.0, 12.0]);
    splits_owing(&block, &ramp(0.6), [120.0, 168.0], &[Owed::FitNetRead]);
    refuses(&block, &ramp(0.1), NotCarried::HeldByDefinition);
}

#[test]
fn a_long_extrusion_or_revolution_is_paid_for_before_it_is_worked_out() {
    let across = at_origin()
        .block([0.0; 3], [24.0, 18.0, 10.0])
        .bounding_box()
        .unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    // A flat or a round wall whose generator has `n` points.
    let walls = |n: u32| {
        let (last, count) = (f64::from(n - 1), n as usize);
        let inner = (1..n - 3).map(|i| f64::from(i) / f64::from(n - 3));
        let knots = [0.0; 4].into_iter().chain(inner).chain([1.0; 4]).collect();
        let line = |p: &dyn Fn(f64) -> [f64; 3]| {
            let poles: Vec<_> = (0..n).map(|i| p(f64::from(i) / last)).collect();
            assert_eq!(poles.len(), count);
            let c = NurbsCurve::new(
                KnotVector::new(3, Clone::clone(&knots)).unwrap(),
                poles,
                None,
            );
            Curve::Nurbs(Arc::new(c.unwrap()))
        };
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        let flat = line(&|t| [6.0 + 12.0 * t, 9.0, 0.0]);
        let turned = line(&|t| [16.0, 9.0, 3.0 + 4.0 * t]);
        let e = Extrusion::new(&flat, whole, up, Extent1d::new(3.0, 7.0).unwrap()).unwrap();
        let r = Revolution::new(&turned, whole, Point3::new(12.0, 9.0, 0.0), up).unwrap();
        [Procedural::new(e).unwrap(), Procedural::new(r).unwrap()]
    };
    let run = |s: &Surface, limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let proofs = Proofs::Sample;
        // no side is named: the conversion and the reading of its net alone
        let made =
            scx_surface::carry_across(s, [false; 4], &across, 1e-5, proofs, &mut budget, stop);
        (made.map(|c| c.past), budget.used())
    };
    let used = |p: Procedural| {
        let points = p.net().points().points().len() as u64;
        let s = Surface::Procedural(Arc::new(p));
        let (made, used) = run(&s, u64::MAX, &Stop::new());
        assert_eq!(made, Ok([None; 4]));
        assert!(used >= 2 * points, "{used} for {points}");
        assert_eq!(run(&s, used, &Stop::new()), (Ok([None; 4]), used));
        // one short of the net held it ends before the conversion, one short of all of it after
        for limit in [0, points - 1, used - 1] {
            let (made, _) = run(&s, limit, &Stop::new());
            assert!(
                matches!(
                    made,
                    Err(CarryError::Halted(
                        scx_surface::one_to_one::Halted::Exhausted(_)
                    ))
                ),
                "{limit} of {used}: {made:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let stopped = Err(CarryError::Halted(scx_surface::one_to_one::Halted::Stopped));
        assert_eq!(run(&s, u64::MAX, &stop), (stopped, 0));
        used
    };
    let ([e, r], [long_e, long_r]) = (walls(100), walls(400));
    assert_eq!(4 * used(e), used(long_e));
    assert_eq!(4 * used(r), used(long_r));
}

#[test]
fn a_split_given_less_than_it_needs_runs_out_as_itself() {
    let block = at_origin().block([0.0; 3], [24.0, 18.0, 10.0]);
    let by = at_origin().wall(&STEP, [3.0, 7.0]);
    let run = |limit: u64| {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        split_carried(&block, &by, &mut cx).map(|s| s.done.report.work)
    };
    let used = run(u64::MAX).unwrap();
    assert_eq!(run(used), Ok(used));
    let parts = (0..32).map(|i| used * i / 32);
    for limit in parts.chain([1, used - 1]) {
        // a stage given what is left names that as its limit
        let got = run(limit);
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{limit} of {used}: {got:?}"
        );
    }
}

/// `parts` in one body, with `empty` slots of deleted faces before each and `after` the last.
fn sparse(parts: &[&Brep], empty: u32, after: u32) -> Brep {
    let mut d = Draft::new();
    for part in parts {
        d.skip(EntityKind::Face, empty).unwrap();
        d.append(part).unwrap();
    }
    d.skip(EntityKind::Face, after).unwrap();
    d.finish(&Document::default()).unwrap().0
}

#[test]
fn a_body_with_many_deleted_faces_is_paid_for_by_its_slots() {
    let place = at_origin();
    let block = place.block([0.0; 3], [24.0, 18.0, 10.0]);
    let by = place.wall(&STEP, [3.0, 7.0]);
    let run = |body: &Brep, limit: u64, stop: &Stop| {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        split_carried(body, &by, &mut cx).map(|s| s.done.report.work)
    };
    let (free, set) = (Stop::new(), Stop::new());
    set.set();
    let not_solid = BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::NotSolid));
    let whole = run(&block, u64::MAX, &free).unwrap();
    assert_eq!(run(&sparse(&[], 0, 0), 0, &free), Err(not_solid));
    for n in [32_768, 262_144] {
        // no face at all: a unit for 16 slots, before they are looked at
        let none = sparse(&[], 0, n);
        let price = u64::from(n) / 16;
        for limit in [0, 6, price - 1] {
            let got = run(&none, limit, &free);
            assert_eq!(got, Err(BooleanError::Exhausted { limit }), "{n}");
        }
        assert_eq!(run(&none, price, &free), Err(not_solid));
        assert_eq!(run(&none, u64::MAX, &set), Err(BooleanError::Cancelled));
        // the block with the hole after its six faces, and before them
        for (body, live_last) in [
            (sparse(&[&block], 0, n), false),
            (sparse(&[&block], n, 0), true),
        ] {
            assert_eq!(body.faces().len(), 6);
            let last = FaceId::from_raw(u32::try_from(body.face_slots() - 1).unwrap());
            assert_eq!(body.face(last).is_some(), live_last);
            for limit in [0, 6, price - 1] {
                let got = run(&body, limit, &free);
                assert_eq!(got, Err(BooleanError::Exhausted { limit }), "{n}");
            }
            assert_eq!(run(&body, u64::MAX, &set), Err(BooleanError::Cancelled));
            let work = run(&body, u64::MAX, &free).unwrap();
            assert!(work >= whole + price, "{work}, {whole} and {n}");
        }
    }
    for body in [sparse(&[&block], 0, 5_000), sparse(&[&block], 5_000, 0)] {
        splits(place, &body, &by, [2280.0, 2040.0]);
    }
}
