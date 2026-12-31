// Written for solidcorex. Apache-2.0.
//! The pin's `form_clearance/tests.rs` (#32523) on the test kit's made bodies, and the two tests of
//! the pin's `solidcore-ops` `form_clearance.rs`; a transformed body is made on a turned frame. The
//! pin's tests on bodies made by booleans or on sheets are in `scx-surfacing/tests/
//! forms_clearance.rs` (`scx-boolean` and `scx-make` are later layers than this crate).

use super::*;
use scx_brep::Document;
use scx_forms_model::Crease;
use scx_forms_model::cage::{Primitive, build};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_testkit::bodies::made::{block, cylinder, sphere};

const T: f64 = 0.005;

fn want(offset: f64) -> Want {
    Want {
        offset,
        tolerance: T,
    }
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A frame at `o` with the world's axes.
fn at(o: Vec3) -> Frame {
    Frame::new(Point3::ORIGIN + o, Vec3::Z, Vec3::X).unwrap()
}

/// A cage and the bound on its coordinates' rounding (the pin's `ControlCage`).
#[derive(Clone)]
struct Form {
    cage: Cage,
    error: f64,
}

impl Form {
    fn of(points: Vec<Point3>, faces: Vec<Vec<usize>>) -> Self {
        Self {
            cage: Cage::new(points, faces),
            error: 0.0,
        }
    }

    fn points(&mut self) -> &mut Vec<Point3> {
        &mut self.cage.points
    }

    fn map(mut self, f: impl Fn(Point3) -> Point3) -> Self {
        for q in self.points() {
            *q = f(*q);
        }
        self
    }
}

/// A flat square panel of `spans` x `spans` faces at height `z`, `size` across.
fn panel(size: f64, spans: usize, z: f64) -> Form {
    let made = build(Primitive::Plane, [size; 3], [spans; 3], [0.0; 2], &[]).unwrap();
    Form::of(made.points, made.faces).map(|q| p(q.x, q.y, z))
}

fn ball(size: f64, spans: usize) -> Form {
    let made = build(Primitive::Quadball, [size; 3], [spans; 3], [0.0; 2], &[]).unwrap();
    Form::of(made.points, made.faces)
}

/// An open tube about Z whose surface has radius `r` at its `n` control rows.
fn tube(n: usize, r: f64, length: f64) -> Form {
    let step = std::f64::consts::TAU / n as f64;
    // a uniform cubic B-spline through a circle's points: controls at r / k
    let k = (4.0 + 2.0 * fmath::cos(step)) / 6.0;
    let rows = 8;
    let (mut points, mut faces) = (Vec::new(), Vec::new());
    for j in 0..=rows {
        for i in 0..n {
            let a = step * i as f64;
            let z = length * (j as f64 / rows as f64 - 0.5);
            points.push(p(r / k * fmath::cos(a), r / k * fmath::sin(a), z));
        }
    }
    for j in 0..rows {
        for i in 0..n {
            let next = (i + 1) % n;
            faces.push(vec![
                j * n + i,
                j * n + next,
                (j + 1) * n + next,
                (j + 1) * n + i,
            ]);
        }
    }
    Form::of(points, faces)
}

fn on(body: &Brep, form: &Form, faces: &[usize], offset: f64, looks: &mut usize) -> Clearance {
    let stop = Stop::new();
    clearance(
        body,
        (&form.cage, form.error),
        faces,
        want(offset),
        looks,
        &stop,
    )
    .unwrap()
}

fn ask(body: &Brep, form: &Form, offset: f64) -> Clearance {
    let faces: Vec<usize> = (0..form.cage.faces.len()).collect();
    on(body, form, &faces, offset, &mut { MAX_LOOKS })
}

fn doc() -> Document {
    Document::default()
}

/// A block from `corner` along `frame`'s axes (the world's for [`at`]).
fn cuboid(frame: &Frame, size: [f64; 3]) -> Brep {
    block(frame, size.map(mm), &doc()).unwrap().body
}

fn rod(base: Vec3, radius: f64, height: f64) -> Brep {
    cylinder(&at(base), mm(radius), mm(height), &doc())
        .unwrap()
        .body
}

/// A 300 mm plate whose top is z = 0.
fn plate() -> Brep {
    cuboid(&at(v(-150.0, -150.0, -20.0)), [300.0, 300.0, 20.0])
}

/// A turn about Y: `x` to `(c, 0, -s)` and `z` to `(s, 0, c)`.
fn about_y(angle: f64, q: Vec3) -> Vec3 {
    let (c, s) = (fmath::cos(angle), fmath::sin(angle));
    v(c * q.x + s * q.z, q.y, -s * q.x + c * q.z)
}

/// A frame at `o` turned with [`about_y`].
fn turned_frame(angle: f64, o: Vec3) -> Frame {
    Frame::new(
        Point3::ORIGIN + about_y(angle, o),
        about_y(angle, Vec3::Z),
        about_y(angle, Vec3::X),
    )
    .unwrap()
}

/// The pin's `turned`: by 0.3 rad the other way about Y.
fn turned(q: Point3) -> Point3 {
    Point3::ORIGIN + about_y(-0.3, q - Point3::ORIGIN)
}

#[test]
fn a_flat_fit_exactly_at_its_offset_is_kept_on_few_cells() {
    let b = plate();
    let found = ask(&b, &panel(200.0, 4, 0.5), 0.5);
    assert_eq!(found.answer, Answer::Kept);
    assert!(found.cells <= 64, "{found:?}");
    let (distance, _) = found.least.unwrap();
    assert!((distance - 0.5).abs() < 1e-9, "{distance}");
    // a hundredth of a millimetre lower it is not, and the place measured says so
    let found = ask(&b, &panel(200.0, 4, 0.49), 0.5);
    assert_eq!(found.answer, Answer::Broken);
    assert!((found.least.unwrap().0 - 0.49).abs() < 1e-9);
}

#[test]
fn a_tilted_flat_fit_is_kept_as_a_level_one_is() {
    // Plate and panel turned together by 0.3 rad about Y: no box of either is thin any more, and
    // the fit is the same.
    let b = cuboid(
        &turned_frame(-0.3, v(-150.0, -150.0, -20.0)),
        [300.0, 300.0, 20.0],
    );
    for (z, answer) in [(0.5, Answer::Kept), (0.49, Answer::Broken)] {
        let cage = panel(200.0, 4, z).map(turned);
        let found = ask(&b, &cage, 0.5);
        assert_eq!(found.answer, answer, "{found:?}");
        assert!((found.least.unwrap().0 - z).abs() < 1e-9, "{found:?}");
        assert!(answer == Answer::Broken || found.cells <= 64, "{found:?}");
    }
}

#[test]
fn a_concentric_fit_is_kept_and_a_coarser_one_that_dips_is_not() {
    let b = rod(v(0.0, 0.0, -50.0), 25.0, 100.0);
    // Half way between two control rows the spline's radius is r (23 cos(a/2) + cos(3a/2)) / (24 k)
    // with k = (2 + cos a) / 3: for 24 rows it dips 0.0003 mm below 26, for 10 rows 0.0118.
    let dip = |n: f64| {
        let a = std::f64::consts::TAU / n;
        let k = (2.0 + fmath::cos(a)) / 3.0;
        26.0 * (1.0 - (23.0 * fmath::cos(a / 2.0) + fmath::cos(1.5 * a)) / (24.0 * k))
    };
    assert!(
        dip(24.0) < 5e-4 && dip(10.0) > 0.01,
        "{} {}",
        dip(24.0),
        dip(10.0)
    );
    let found = ask(&b, &tube(24, 26.0, 96.0), 1.0);
    assert_eq!(found.answer, Answer::Kept, "{found:?}");
    let found = ask(&b, &tube(10, 26.0, 96.0), 1.0);
    assert_eq!(found.answer, Answer::Broken, "{found:?}");
    let (least, at) = found.least.unwrap();
    assert!((least - (1.0 - dip(10.0))).abs() < 2e-3, "{least}");
    assert!((fmath::hypot(at.x, at.y) - 25.0 - least).abs() < 1e-6);
}

#[test]
fn a_form_beside_the_rim_of_a_round_end_is_kept() {
    // The end of a cylinder is a disc: its plane goes on past the rim, the face does not. A
    // panel standing 1 mm beside the rim, from below the end to above it, crosses that plane.
    let b = rod(Vec3::ZERO, 25.0, 40.0);
    let cage = panel(60.0, 4, 0.0).map(|q| p(26.0, q.x, 40.0 + q.y));
    let found = ask(&b, &cage, 1.0);
    assert_eq!(found.answer, Answer::Kept, "{found:?}");
    assert!(found.cells < 3_000, "{found:?}");
    // and half a millimetre nearer it is not
    let found = ask(&b, &cage.map(|q| p(25.5, q.y, q.z)), 1.0);
    assert_eq!(found.answer, Answer::Broken);
}

/// A stop reaches the walks of the target's tree where no solve would ask for it: a look at a
/// cell half a metre from a plate (its box alone proves every node clear) and the nearest point
/// seen from there both end as cancelled, and so does making the tree.
#[test]
fn the_walks_of_the_targets_tree_end_when_stopped() {
    let b = plate();
    let stop = Stop::new();
    let ask = || || Ok::<(), ClearanceError>(stop.check()?);
    let mut target = Target::new(&b, Point3::ORIGIN, &mut ask())
        .unwrap()
        .unwrap();
    let all = target.all();
    let far = [v(0.0, 0.0, 500.0), v(1.0, 0.0, 500.0), v(0.0, 1.0, 501.0)];
    let clear = target.not_clear(&b, (&far, 0.0, 0.0), &all, (1.0, 0.01), &mut ask());
    assert!(clear.unwrap().is_empty());
    assert!(target.seen(&b, far[0], 1e-6, &mut ask()).unwrap().is_some());
    stop.set();
    let stopped = target.not_clear(&b, (&far, 0.0, 0.0), &all, (1.0, 0.01), &mut ask());
    assert_eq!(stopped.unwrap_err(), ClearanceError::Cancelled);
    let stopped = target.seen(&b, far[0], 1e-6, &mut ask());
    assert_eq!(stopped.unwrap_err(), ClearanceError::Cancelled);
    let made = Target::new(&b, Point3::ORIGIN, &mut ask());
    assert_eq!(made.unwrap_err(), ClearanceError::Cancelled);
}

#[test]
fn a_negative_offset_is_kept_only_deep_enough_inside() {
    let b = plate();
    for (z, offset, answer) in [
        (-5.0, -5.0, Answer::Kept),
        (-5.0, -5.01, Answer::Broken),
        (-5.0, 5.0, Answer::Broken),
        (5.0, -5.0, Answer::Broken),
        (-16.0, -5.0, Answer::Broken),
        (-0.001, -0.001, Answer::Kept),
        (0.006, -0.0, Answer::Kept),
    ] {
        let found = ask(&b, &panel(200.0, 4, z), offset);
        assert_eq!(found.answer, answer, "z {z} offset {offset}: {found:?}");
    }
}

#[test]
fn at_no_offset_a_form_may_touch_and_not_cut_in() {
    let b = plate();
    for (z, answer) in [
        (0.0, Answer::Kept),
        (-0.004, Answer::Kept),
        (-0.006, Answer::Broken),
        (3.0, Answer::Kept),
        (-9.0, Answer::Broken),
    ] {
        let found = ask(&b, &panel(200.0, 4, z), 0.0);
        assert_eq!(found.answer, answer, "z {z}: {found:?}");
    }
    let b = rod(v(0.0, 0.0, -50.0), 25.0, 100.0);
    let found = ask(&b, &tube(24, 25.0, 96.0), 0.0);
    assert_eq!(found.answer, Answer::Kept, "{found:?}");
    let found = ask(&b, &tube(10, 25.0, 96.0), 0.0);
    assert_eq!(found.answer, Answer::Broken, "{found:?}");
}

/// The surface's smallest distance from a body by the body's own formula, on the limits of the
/// middles of every cell down to `halvings` halvings of each face.
fn densest(form: &Form, halvings: usize, distance: impl Fn(Point3) -> f64) -> f64 {
    let inc = form.cage.incidence().unwrap();
    let mut cells: Vec<Cell> = (0..form.cage.faces.len())
        .map(|f| Cell::of_face(&form.cage, form.error, &inc, f).unwrap())
        .collect();
    let mut least = f64::INFINITY;
    for _ in 0..halvings {
        for cell in &cells {
            least = least.min(distance(cell.centre().unwrap()));
        }
        cells = cells
            .iter()
            .flat_map(|c| c.split(1e-9).unwrap())
            .map(|(_, c)| c)
            .collect();
    }
    least
}

#[test]
fn round_a_sphere_extraordinary_points_are_decided_to_a_hair() {
    let b = sphere(&Frame::WORLD, mm(20.0), &doc()).unwrap().body;
    let cage = ball(50.0, 3);
    let least = densest(&cage, 7, |x| (x - Point3::ORIGIN).length() - 20.0);
    assert!(least > 1.0);
    let found = ask(&b, &cage, least + T - 0.003);
    assert_eq!(found.answer, Answer::Kept, "{least} {found:?}");
    let found = ask(&b, &cage, least + T + 1e-4);
    assert_eq!(found.answer, Answer::Broken, "{least} {found:?}");
}

fn box_distance(q: Point3, half: f64) -> f64 {
    let over = q.to_array().map(|x| x.abs() - half);
    let outside: f64 = over.iter().map(|o| o.max(0.0) * o.max(0.0)).sum();
    if outside > 0.0 {
        outside.sqrt()
    } else {
        over.into_iter().fold(f64::NEG_INFINITY, f64::max)
    }
}

/// Bumpy Forms round a box, with and without creases: asked for a hair more than the smallest
/// distance a dense look finds, none is kept; asked for a little less, most are.
#[test]
fn whatever_is_kept_holds_on_a_dense_look_at_the_form() {
    let b = cuboid(&at(v(-10.0, -10.0, -10.0)), [20.0; 3]);
    let mut state = 12345_u64;
    let mut random = move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as f64 / f64::from(1_u32 << 31) - 0.5
    };
    let (mut kept, mut asked) = (0, 0);
    for round in 0..24 {
        let mut cage = ball(52.0, 2 + round % 2);
        for q in cage.points() {
            *q += v(random(), random(), random()) * 3.0;
        }
        if round % 3 == 0 {
            let edges: Vec<[usize; 2]> = cage
                .cage
                .faces
                .iter()
                .map(|f| [f[0].min(f[1]), f[0].max(f[1])])
                .collect();
            // (the pin's map keeps an edge once: the last sharpness given)
            let mut creased = std::collections::BTreeMap::new();
            for (edge, sharpness) in edges.into_iter().zip([10.0, 2.5, 0.6, 10.0]) {
                creased.insert(edge, sharpness);
            }
            cage.cage.creases = creased
                .into_iter()
                .map(|(edge, sharpness)| Crease { edge, sharpness })
                .collect();
            cage.cage.corners = vec![scx_forms_model::Corner {
                vertex: 1,
                sharpness: 10.0,
            }];
        }
        let least = densest(&cage, 6, |x| box_distance(x, 10.0));
        if least < 0.1 {
            continue;
        }
        let more = ask(&b, &cage, least + T + 1e-4);
        assert_ne!(more.answer, Answer::Kept, "round {round}: {least} {more:?}");
        let less = ask(&b, &cage, least + T - 0.02);
        asked += 1;
        kept += usize::from(less.answer == Answer::Kept);
    }
    assert!(asked >= 12 && kept * 10 >= asked * 8, "{kept} of {asked}");
}

#[test]
fn what_the_controls_and_the_body_may_be_off_is_taken_off_the_proof() {
    let b = plate();
    let mut cage = panel(200.0, 4, 0.5);
    // control points known to 0.004 mm leave the fit within its 0.005, to 0.006 they do not
    for (error, kept) in [(0.004, true), (0.006, false)] {
        cage.error = error;
        let found = ask(&b, &cage, 0.5);
        assert_eq!(found.answer == Answer::Kept, kept, "{error}: {found:?}");
        assert_ne!(found.answer, Answer::Broken);
    }
}

/// The pin's second half of the test above: two faces may be parted by twice an edge's
/// tolerance, so a body whose tolerance leaves a gap wider than the distance proved is not
/// judged. scx's made plate carries no edge tolerance to set, so the goal is asked directly of a
/// target whose tolerance is 0.2 and 0.3 mm: a gap of 0.6 is wider than the 0.495 proved, 0.4 is
/// not.
#[test]
fn a_body_tolerance_wider_than_the_proof_leaves_it_unproved() {
    let b = plate();
    let mut target = Target::new(&b, Point3::ORIGIN, &mut || Ok::<(), ClearanceError>(()))
        .unwrap()
        .unwrap();
    for (tolerance, kept) in [(0.2, true), (0.3, false)] {
        target.tolerance = tolerance;
        let goal = Goal::new(want(0.5), &target);
        assert_eq!(goal.is_ok(), kept, "{tolerance}: {goal:?}");
        if !kept {
            assert_eq!(goal.unwrap_err(), Why::TargetTolerance);
        }
    }
}

/// What is proved of a shadow is at least what is asked of the surface: the distance proved less
/// the farthest a point of it was moved is the offset less the tolerance or more.
#[test]
fn a_shadow_is_held_to_the_offset_it_stands_for() {
    let b = plate();
    let target = Target::new(&b, Point3::ORIGIN, &mut || Ok::<(), ClearanceError>(()))
        .unwrap()
        .unwrap();
    for offset in [0.0, 0.001, 0.004, 0.005, 0.00501, 1.0, -0.001, -0.004, -2.0] {
        let goal = Goal::new(want(offset), &target).unwrap();
        assert!(
            goal.floor - goal.shift >= f64::abs(offset) - T - 1e-15,
            "{offset} {goal:?}"
        );
        assert!(
            goal.floor > 2.0 * target.tolerance && goal.shift < T,
            "{offset} {goal:?}"
        );
        assert!(goal.aim > goal.floor, "{offset} {goal:?}");
        assert_eq!(
            goal.shift > 0.0,
            f64::abs(offset) < 0.00502,
            "{offset} {goal:?}"
        );
        assert_eq!(goal.side, if offset < 0.0 { -1.0 } else { 1.0 });
    }
}

#[test]
fn far_from_every_face_the_side_still_decides() {
    // (asked of the last step alone: before it a look at each face's middle has told the same)
    let b = plate();
    for (z, offset, right) in [
        (5.0, 2.0, true),
        (-10.0, 2.0, false),
        (-10.0, -2.0, true),
        (5.0, -2.0, false),
    ] {
        let mut cage = panel(40.0, 2, 5.0);
        let second = panel(40.0, 2, z);
        // two panels apart from each other: one above the plate, one at z
        let first = cage.cage.points.len();
        cage.points()
            .extend(second.cage.points.iter().map(|&q| q + Vec3::X * 60.0));
        cage.cage.faces.extend(
            second
                .cage
                .faces
                .iter()
                .map(|f| f.iter().map(|i| i + first).collect()),
        );
        let faces: Vec<usize> = if offset < 0.0 {
            (4..8).collect()
        } else {
            (0..8).collect()
        };
        let stop = Stop::new();
        let target = Target::new(&b, Point3::ORIGIN, &mut Work::ask(&stop))
            .unwrap()
            .unwrap();
        let goal = Goal::new(want(offset), &target).unwrap();
        let inc = cage.cage.incidence().unwrap();
        assert_eq!(inc.parts(&faces).len(), if offset < 0.0 { 1 } else { 2 });
        let looks = &mut { MAX_LOOKS };
        let mut work = Work::new(&b, target, goal, looks, &stop);
        let form = super::Form {
            cage: &cage.cage,
            error: 0.0,
            inc: &inc,
        };
        let found = work.on_its_side(form, &faces).unwrap();
        assert_eq!(found, Some(right), "z {z} offset {offset}");
    }
}

#[test]
fn the_answers_about_an_edit_share_one_number_of_looks() {
    // A panel exactly at its offset needs a look at each of its 16 faces. An answer takes at most
    // half of the looks left, and is unproven where that is too few.
    let b = plate();
    let cage = panel(200.0, 4, 0.5);
    let all: Vec<usize> = (0..cage.cage.faces.len()).collect();
    let mut looks = 20;
    for left in [10, 5, 3, 2, 1, 1] {
        let found = on(&b, &cage, &all, 0.5, &mut looks);
        assert_eq!(found.answer, Answer::Unproven(Why::WorkLimit), "{found:?}");
        assert_eq!(looks, left, "{found:?}");
    }
    // where it is enough, what is left over is for the next answer
    looks = 2_000;
    let found = on(&b, &cage, &all, 0.5, &mut looks);
    assert_eq!(found.answer, Answer::Kept, "{found:?}");
    assert!((1_000..=1_984).contains(&looks), "{looks}");
}

#[test]
fn a_coarse_look_leaves_half_of_the_works_looks() {
    // A panel of 64 faces exactly at its offset, a look a face. Of 40 looks 20 are this work's; a
    // coarse look takes 10 of them, the next 5 of the 10 left, and a full one what is there.
    let b = plate();
    let cage = panel(200.0, 8, 0.5);
    let all: Vec<usize> = (0..cage.cage.faces.len()).collect();
    let inc = cage.cage.incidence().unwrap();
    let stop = Stop::new();
    let target = Target::new(&b, Point3::ORIGIN, &mut Work::ask(&stop))
        .unwrap()
        .unwrap();
    let goal = Goal::new(want(0.5), &target).unwrap();
    let mut looks = 40;
    let mut work = Work::new(&b, target, goal, &mut looks, &stop);
    let form = super::Form {
        cage: &cage.cage,
        error: 0.0,
        inc: &inc,
    };
    for (depth, left) in [(Depth::Coarse, 30), (Depth::Coarse, 25), (Depth::Full, 20)] {
        let exam = work.examine(form, &all, depth, None).unwrap();
        assert!(!exam.clear && *work.looks == left, "{left}: {}", work.looks);
    }
}

#[test]
fn a_cancelled_look_and_hostile_input_are_errors() {
    let b = plate();
    let cage = panel(200.0, 4, 1.0);
    let looks = &mut { MAX_LOOKS };
    let go = Stop::new();
    let of = (&cage.cage, 0.0);
    for bad in [
        Want {
            offset: f64::NAN,
            ..want(1.0)
        },
        Want {
            tolerance: 0.0,
            ..want(1.0)
        },
    ] {
        let found = clearance(&b, of, &[0], bad, looks, &go);
        assert!(
            matches!(found, Err(ClearanceError::Invalid { .. })),
            "{bad:?}"
        );
    }
    assert!(clearance(&b, of, &[999], want(1.0), looks, &go).is_err());
    let stop = Stop::new();
    stop.set();
    let stopped = clearance(&b, of, &[0], want(1.0), looks, &stop);
    assert_eq!(stopped.unwrap_err(), ClearanceError::Cancelled);
}

#[test]
fn the_lowest_places_of_a_coarse_look_leave_the_full_look_its_looks() {
    // The panel of 16 faces exactly at its offset, a look a face, on 20 looks: 10 are this
    // answer's. The coarse look takes 5 of them and compares 5 cells. Cutting round its lowest
    // places then takes 2 of the 5 left (it took all 5), and the full look compares 3 cells more
    // (it compared none): 8 cells in all.
    let b = plate();
    let cage = panel(200.0, 4, 0.5);
    let all: Vec<usize> = (0..cage.cage.faces.len()).collect();
    let mut looks = 20;
    let found = on(&b, &cage, &all, 0.5, &mut looks);
    assert_eq!(found.answer, Answer::Unproven(Why::WorkLimit), "{found:?}");
    assert_eq!((found.cells, looks), (8, 10), "{found:?}");
}

#[test]
fn a_place_within_the_control_points_error_of_the_offset_is_not_broken() {
    // 0.5 mm less the tolerance is 0.495. A panel stored at 0.494 whose control points are known
    // to 0.002 mm may be at 0.496: nothing measured says that it is too low, and nothing proves
    // that it is not. Stored at 0.49 it is at most at 0.49 + sqrt(3) 0.002 = 0.4935: broken.
    let b = plate();
    for (z, broken) in [(0.494, false), (0.49, true)] {
        let mut cage = panel(200.0, 4, z);
        cage.error = 0.002;
        let found = ask(&b, &cage, 0.5);
        assert_eq!(found.answer == Answer::Broken, broken, "{z}: {found:?}");
        assert_ne!(found.answer, Answer::Kept, "{z}: {found:?}");
        assert!((found.least.unwrap().0 - z).abs() < 1e-9, "{z}: {found:?}");
    }
}

#[test]
fn a_place_whose_side_is_not_decided_is_broken_only_where_either_side_is() {
    // Within the body's tolerance of a face the classification does not say which side a point
    // is on; its distance is measured all the same. Asked to stay half that tolerance outside
    // (the offset is the tolerance asked and that half), a panel 0.7 of it above the plate is
    // not broken if it is outside, and nothing says that it is not. At 0.3 it is too low on
    // either side.
    let b = plate();
    let target = Target::new(&b, Point3::ORIGIN, &mut || Ok::<(), ClearanceError>(()))
        .unwrap()
        .unwrap();
    let tolerance = target.tolerance;
    assert!(tolerance > 0.0 && tolerance < 1e-3, "{tolerance}");
    for (z, broken) in [(0.7 * tolerance, false), (0.3 * tolerance, true)] {
        let found = ask(&b, &panel(200.0, 4, z), T + 0.5 * tolerance);
        assert_eq!(found.answer == Answer::Broken, broken, "{z}: {found:?}");
    }
}

/// The pin's `solidcore-ops` panel: 4 x 4 unit faces in z, placed by `placement`.
fn ops_panel(z: f64, origin: Point3, axes: [Vec3; 3]) -> Cage {
    let mut points = Vec::new();
    for y in 0..5 {
        for x in 0..5 {
            points.push(p(f64::from(x), f64::from(y), z));
        }
    }
    let mut faces = Vec::new();
    for y in 0..4 {
        for x in 0..4 {
            let a = y * 5 + x;
            faces.push(vec![a, a + 1, a + 6, a + 5]);
        }
    }
    Cage::new(points, faces).placed(0.0, origin, axes).0
}

fn level(z: f64) -> Cage {
    ops_panel(z, Point3::ORIGIN, [Vec3::X, Vec3::Y, Vec3::Z])
}

/// The pin's `solidcore-ops` `a_panel_over_a_box_is_kept_raised_and_stopped`: its `FormCage`
/// placement is [`Cage::placed`], `moved_faces` is [`Incidence::moved_faces`].
#[test]
fn a_panel_over_a_box_is_kept_raised_and_stopped() {
    let b = cuboid(&at(v(-5.0, -5.0, -10.0)), [20.0, 20.0, 10.0]);
    let want = want(1.0);
    let looks = &mut { MAX_LOOKS };
    let go = Stop::new();
    let all: Vec<usize> = (0..16).collect();
    let found = clearance(&b, (&level(1.0), 0.0), &all, want, looks, &go).unwrap();
    assert_eq!(found.answer, Answer::Kept);
    // the same panel standing beside the box, which ends at x = 15: its z runs along X
    for (x, answer) in [(15.0, Answer::Kept), (14.9, Answer::Broken)] {
        let beside = ops_panel(1.0, p(x, 0.0, -8.0), [Vec3::Y, Vec3::Z, Vec3::X]);
        let found = clearance(&b, (&beside, 0.0), &all, want, looks, &go).unwrap();
        assert_eq!(found.answer, answer, "{x}: {found:?}");
    }
    // a quarter lower, every control point may be lifted: by 0.25 mm each, no more
    let low = level(0.75);
    let found = clearance(&b, (&low, 0.0), &all, want, looks, &go).unwrap();
    assert_eq!(found.answer, Answer::Broken);
    assert!((found.least.unwrap().0 - 0.75).abs() < 1e-9);
    let raises: Vec<_> = (0..25).map(|i| vec![(i, Vec3::Z)]).collect();
    let found = crate::raise::raise(&b, (&low, 0.0), &all, want, (&raises, 5.0), looks, &go);
    let found = found.unwrap();
    assert!(found.enough, "{found:?}");
    assert!(found.raises.iter().all(|&r| r < 0.4), "{found:?}");
    let inc = low.incidence().unwrap();
    assert_eq!(inc.moved_faces(&low, &[0].into()), [0, 1, 4, 5]);
    let stop = Stop::new();
    stop.set();
    let stopped = clearance(&b, (&low, 0.0), &all, want, looks, &stop);
    assert_eq!(stopped.unwrap_err(), ClearanceError::Cancelled);
}

/// The pin's `solidcore-ops` `a_cage_creased_twice_at_one_place_is_refused`: an edge creased
/// once is the same edge from either end; creased twice, the later entry would decide whether it
/// is sharp, so the cage is refused, as one with a vertex creased twice, by every entry.
#[test]
fn a_cage_creased_twice_at_one_place_is_refused() {
    let b = cuboid(&at(v(-5.0, -5.0, -10.0)), [20.0, 20.0, 10.0]);
    let want = want(1.0);
    let looks = &mut { MAX_LOOKS };
    let go = Stop::new();
    let raises = [vec![(12, Vec3::Z)]];
    let crease = |edge, sharpness| Crease { edge, sharpness };
    let corner = |vertex, sharpness| scx_forms_model::Corner { vertex, sharpness };
    let refused = |cage: &Cage, looks: &mut usize| {
        let found = clearance(&b, (cage, 0.0), &[5], want, looks, &go);
        assert!(matches!(found, Err(ClearanceError::Cage(_))), "{found:?}");
        let raised = crate::raise::raise(&b, (cage, 0.0), &[5], want, (&raises, 5.0), looks, &go);
        assert!(matches!(raised, Err(ClearanceError::Cage(_))), "{raised:?}");
        assert!(cage.incidence().is_err());
    };
    for ends in [[6, 7], [7, 6]] {
        let mut once = level(1.5);
        once.creases = vec![crease(ends, 10.0)];
        once.corners = vec![corner(12, 2.0)];
        assert!(clearance(&b, (&once, 0.0), &[5], want, looks, &go).is_ok());
        let inc = once.incidence().unwrap();
        assert!(!inc.moved_faces(&once, &[12].into()).is_empty());
    }
    let mut edge = level(1.5);
    edge.creases = vec![crease([6, 7], 10.0), crease([7, 6], 0.0)];
    refused(&edge, looks);
    let mut vertex = level(1.5);
    vertex.corners = vec![corner(12, 2.0), corner(12, 0.0)];
    refused(&vertex, looks);
}

/// A block whose top is a NURBS surface that dips to (0, 0, 1) over the face
/// and runs on, outside it, down near the origin. From the origin the top's distance is a
/// boundary point's, 7.2, an upper bound only (its true distance is 1); the bottom's 3 is exact
/// for the bottom alone, not for the body. A panel at the origin, every point within 1.003 of
/// the top's middle, asked to keep offset 0 within 2: never Broken, and the least never shows
/// the -3 a plane alone gives.
#[test]
fn an_exact_face_does_not_break_a_place_a_bounded_face_may_be_nearer() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use std::sync::Arc;
    let made = block(&at(v(-4.0, -4.0, -3.0)), [8.0, 8.0, 9.0].map(mm), &doc()).unwrap();
    let rows: [(f64, [f64; 3]); 6] = [
        (-4.0, [6.0, 6.0, 6.0]),
        (0.0, [6.0, -14.0, 6.0]),
        (4.5, [6.0, 8.5, 6.0]),
        (5.5, [0.1, 0.1, 0.1]),
        (4.0, [0.1, 0.1, 0.1]),
        (0.0, [0.1, 0.1, 0.1]),
    ];
    let points: Vec<[f64; 3]> = rows
        .iter()
        .flat_map(|&(x, zs)| {
            [-4.0, 0.0, 4.0]
                .into_iter()
                .zip(zs)
                .map(move |(y, z)| [x, y, z])
        })
        .collect();
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 8.0, 9.0, 10.0, 11.0, 11.0, 11.0]).unwrap();
    let w = KnotVector::new(2, vec![0.0, 0.0, 0.0, 8.0, 8.0, 8.0]).unwrap();
    let top = NurbsSurface::new(u, w, Net::new(6, 3, points).unwrap(), None).unwrap();
    let mut draft = made.body.into_draft();
    draft.face_mut(made.faces.top).unwrap().surface = scx_surface::Surface::Nurbs(Arc::new(top));
    let body = draft.finish(&doc()).map_err(|u| u.cause).unwrap().0;
    let form = panel(0.1, 2, 0.0);
    let faces: Vec<usize> = (0..form.cage.faces.len()).collect();
    let stop = Stop::new();
    let found = clearance(
        &body,
        (&form.cage, 0.0),
        &faces,
        Want {
            offset: 0.0,
            tolerance: 2.0,
        },
        &mut { MAX_LOOKS },
        &stop,
    )
    .unwrap();
    assert_ne!(found.answer, Answer::Broken, "{found:?}");
    assert!(found.least.is_none_or(|(d, _)| d > -1.01), "{found:?}");
}
