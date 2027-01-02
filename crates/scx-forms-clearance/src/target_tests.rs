// Written for solidcorex. Apache-2.0.
//! The pin's `form_clearance/target.rs` tests (#32523), on scx bodies.

use super::*;
use core::convert::Infallible;
use scx_brep::Document;
use scx_num::domain::ParamDomain;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_testkit::bodies::made::{block, cylinder};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A caller that never stops.
fn go() -> impl FnMut() -> Result<(), Infallible> {
    || Ok(())
}

fn cube(side: f64) -> Brep {
    let frame = Frame::WORLD;
    block(&frame, [mm(side); 3], &Document::default())
        .unwrap()
        .body
}

fn target_of(body: &Brep) -> Target {
    Target::new(body, Point3::ORIGIN, &mut go())
        .unwrap()
        .unwrap()
}

/// The flat patch over the unit square (V fastest: (u, v) = (0, 0), (0, 1), (1, 0), (1, 1)).
fn flat() -> NurbsSurface<3> {
    let flat = [
        [0.0, 0.0, 0.0, 1.0],
        [0.0, 1.0, 0.0, 1.0],
        [1.0, 0.0, 0.0, 1.0],
        [1.0, 1.0, 0.0, 1.0],
    ];
    patch(&flat, [1, 1]).unwrap()
}

/// The first piece of a target's tree, its face and its rectangle.
fn first_piece(target: &Target) -> (usize, [f64; 4]) {
    target
        .nodes
        .iter()
        .find_map(|n| match &n.kind {
            Kind::Piece(piece) => Some((piece.face, piece.uv)),
            _ => None,
        })
        .unwrap()
}

/// Cubic rows 2^20 mm out in steps of 2^-32, halved: their halves are off the exact ones, and
/// by no more than [`halved_error`] allows.
#[test]
fn halving_is_off_by_no_more_than_its_allowance() {
    // the points are whole multiples of 2^-32: in units of 2^-43 all three levels of means are
    // whole numbers
    let two = |n: i32| scx_num::fmath::powi(2.0, n);
    #[expect(clippy::cast_possible_truncation, reason = "whole multiples of 2^-43")]
    let exact = |x: f64| (x * two(43)) as i128;
    let mut worst = 0.0_f64;
    for k in 1..=200 {
        let row: Vec<[f64; 1]> = (0..4)
            .map(|i| [two(20) + f64::from(k * (7 * i + 3) % 97) * two(-32)])
            .collect();
        let (lower, upper) = halves(&row);
        let mut level: Vec<i128> = row.iter().map(|p| exact(p[0])).collect();
        let (mut left, mut right) = (Vec::new(), Vec::new());
        while let (Some(&first), Some(&last)) = (level.first(), level.last()) {
            left.push(first);
            right.push(last);
            level = level.windows(2).map(|w| (w[0] + w[1]) / 2).collect();
        }
        right.reverse();
        let allowed = halved_error(&row, row.len(), 0.0);
        for (made, exact_one) in lower.iter().chain(&upper).zip(left.iter().chain(&right)) {
            let off = (exact(made[0]) - exact_one).abs() as f64 / two(43);
            assert!(off <= allowed, "{k}: {off} {allowed}");
            worst = worst.max(off);
        }
    }
    assert!(worst > 0.0, "nothing was rounded");
}

/// Two controls at the smallest positive number: both halves round to 0, so the join is at 0
/// where the exact one is at that number. The allowance covers it, which no share of the
/// controls' size does.
#[test]
fn halving_what_underflows_is_within_its_allowance() {
    let least = f64::from_bits(1);
    let (lower, upper) = halves(&[[least]; 2]);
    assert_eq!((lower, upper), (vec![[least], [0.0]], vec![[0.0], [least]]));
    let allowed = halved_error(&[[least]; 2], 2, 0.0);
    assert!(allowed >= least, "{allowed:e}");
    assert!(allowed <= 4.0 * least, "{allowed:e}");
}

/// Three feet, each nearer than the one before: 1, 0.95 and 0.88 mm, seen 0.9, 0.5 and 0.3
/// squarely, the middle one from inside. Within 0.1 mm of the nearest are the last two, so
/// the side and the way told are the middle one's, the squarer of them. (The first one's
/// were told with the distance 0.88, though it is 0.12 mm farther.)
#[test]
fn what_is_told_of_the_target_is_a_foot_as_near_as_the_nearest() {
    let foot = |distance: f64, square: f64, signed: f64, away: Vec3| {
        let seen = Seen {
            distance: signed,
            away,
        };
        (distance, square, seen)
    };
    let feet = [
        foot(1.0, 0.9, 1.0, Vec3::X),
        foot(0.95, 0.5, -0.95, Vec3::Y),
        foot(0.88, 0.3, 0.88, Vec3::Z),
    ];
    let seen = told(&feet, 0.1).unwrap();
    assert_eq!((seen.distance, seen.away), (-0.88, Vec3::Y));
    // all three as near as each other: the squarest, the first
    let seen = told(&feet, 0.2).unwrap();
    assert_eq!((seen.distance, seen.away), (0.88, Vec3::X));
    // none as near as the nearest but itself
    let seen = told(&feet, 0.01).unwrap();
    assert_eq!((seen.distance, seen.away), (0.88, Vec3::Z));
    assert!(told(&[], 0.1).is_none());
}

/// The flat patch over the unit square and a straight trim across it at v = 0.5 that goes
/// on past it, from u = -1 to u = 2. Seen from over (-0.5, 0.25), the trim's nearest point
/// is at u = -0.5, where the patch is not the face; of its stretch on the patch it is the
/// end at u = 0. A trim that passes the patch by has no foot on it, and a curved one is
/// kept to the patch as well.
#[test]
fn a_trims_foot_is_on_its_stretch_within_the_patch() {
    let patch = flat();
    let part = |controls: &[[f64; 2]]| Part {
        controls: controls.iter().map(|&[u, v]| [u, v, 1.0]).collect(),
        error: 0.0,
        halves: None,
    };
    let unit = [0.0, 1.0, 0.0, 1.0];
    let x = Vec3::new(-0.5, 0.25, 1.0);
    let across = part(&[[-1.0, 0.5], [2.0, 0.5]]);
    let foot = trim_foot(&patch, &across, unit, x).unwrap();
    assert!(
        distance(foot.at, Vec3::new(0.0, 0.5, 0.0)) < 1e-7,
        "{foot:?}"
    );
    // from over the patch the foot is where it was: straight below, on the trim
    let over = Vec3::new(0.25, 0.4, 1.0);
    let foot = trim_foot(&patch, &across, unit, over).unwrap();
    assert!(
        distance(foot.at, Vec3::new(0.25, 0.5, 0.0)) < 1e-7,
        "{foot:?}"
    );
    let beside = part(&[[-1.0, 2.0], [2.0, 2.0]]);
    assert!(trim_foot(&patch, &beside, unit, x).is_none());
    // a quadratic along v = 0.25 from u = -1 to u = 2: on the patch from t = 1/3 to 2/3
    let curved = part(&[[-1.0, 0.25], [0.5, 0.25], [2.0, 0.25]]);
    let foot = trim_foot(&patch, &curved, unit, x).unwrap();
    assert!(
        distance(foot.at, Vec3::new(0.0, 0.25, 0.0)) < 1e-6,
        "{foot:?}"
    );
    let foot = trim_foot(&patch, &curved, unit, over).unwrap();
    assert!(
        distance(foot.at, Vec3::new(0.25, 0.25, 0.0)) < 1e-6,
        "{foot:?}"
    );
}

/// A quadratic trim that leaves the patch and comes back: with the controls (0.875, 0.25),
/// (1.375, 0.5), (0.875, 0.75) it is at u = 0.875 + t (1 - t), v = 0.25 + t / 2, so past
/// u = 1 between t = 1/2 -+ sqrt(1/8). Seen from over its middle at (1.125, 0.5), where the
/// patch is not the face, the nearest points of its two stretches on the patch are their
/// ends at u = 1, v = 1/2 -+ sqrt(1/32), as far as each other; from over (1.125, 0.75) the
/// upper one is nearer.
#[test]
fn a_trim_that_leaves_the_patch_and_comes_back_has_no_foot_outside_it() {
    let patch = flat();
    let bulge = Part {
        controls: vec![[0.875, 0.25, 1.0], [1.375, 0.5, 1.0], [0.875, 0.75, 1.0]],
        error: 0.0,
        halves: None,
    };
    let unit = [0.0, 1.0, 0.0, 1.0];
    let end = 0.176_776_695;
    let foot = trim_foot(&patch, &bulge, unit, Vec3::new(1.125, 0.5, 1.0)).unwrap();
    let [x, y, z] = foot.at.to_array();
    assert!(
        (x - 1.0).abs() < 1e-6 && ((y - 0.5).abs() - end).abs() < 1e-6 && z.abs() < 1e-12,
        "{foot:?}"
    );
    let foot = trim_foot(&patch, &bulge, unit, Vec3::new(1.125, 0.75, 1.0)).unwrap();
    assert!(
        distance(foot.at, Vec3::new(1.0, 0.5 + end, 0.0)) < 1e-6,
        "{foot:?}"
    );
}

/// A cylinder (radius 10, from z = -12 to 12) seen from beside its rim, over its end, along
/// its side and from inside: the distance, its sign and the way out by hand.
#[test]
fn the_target_is_seen_with_its_distance_and_side() {
    let frame = Frame::new(Point3::new(0.0, 0.0, -12.0), Vec3::Z, Vec3::X).unwrap();
    let body = cylinder(&frame, mm(10.0), mm(24.0), &Document::default())
        .unwrap()
        .body;
    let mut target = target_of(&body);
    for (x, want, away) in [
        ((13.0, 0.0, 11.99), 3.0, (1.0, 0.0, 0.0)),
        ((0.0, 13.0, 16.0), 5.0, (0.0, 0.6, 0.8)),
        ((-9.0, 0.0, 14.0), 2.0, (0.0, 0.0, 1.0)),
        ((6.0, 8.0, 0.0), 0.0, (0.6, 0.8, 0.0)),
        ((6.6, 8.8, 3.0), 1.0, (0.6, 0.8, 0.0)),
        ((-5.4, 7.2, 1.0), -1.0, (-0.6, 0.8, 0.0)),
        ((1.0, 2.0, 11.0), -1.0, (0.0, 0.0, 1.0)),
    ] {
        let x = Vec3::new(x.0, x.1, x.2);
        let seen = target.seen(&body, x, 1e-4, &mut go()).unwrap().unwrap();
        assert!((seen.distance - want).abs() < 2e-4, "{x:?} {seen:?}");
        let away = Vec3::new(away.0, away.1, away.2);
        assert!(distance(seen.away, away) < 1e-2, "{x:?} {seen:?}");
    }
}

#[test]
fn every_allowance_is_taken_off_a_gap() {
    let body = cube(100.0);
    let target = target_of(&body);
    let piece = target.nodes.iter().find_map(|n| match &n.kind {
        Kind::Piece(piece) => Some(piece.as_ref().clone()),
        _ => None,
    });
    let mut piece = piece.unwrap();
    piece.widening = 0.25;
    // its far corner's coordinates sum to 300 mm: a strip of 16 billionths of that, below the
    // body's tolerance of 1e-5 mm, and roundings far below it
    let off = target.taken_off(&piece, 0.5, 1.0);
    assert!((0.75 + 4.8e-6..0.75 + 4.9e-6).contains(&off), "{off}");
}

/// The wall of a cylinder (radius 25, height 40) has its middle: a point of the wall is not
/// off it, and its boundary is walked. (The pin's second half, the wall with its loops taken
/// out, is not portable: an scx body is not edited below its records here; a loopless face's
/// `walked` is false by its first test.)
#[test]
fn a_face_without_loops_has_no_outside() {
    let body = cylinder(&Frame::WORLD, mm(25.0), mm(40.0), &Document::default())
        .unwrap()
        .body;
    let target = target_of(&body);
    // the wall is the face whose pieces rise (an end's lie at one height)
    let found = target.nodes.iter().find_map(|n| match &n.kind {
        Kind::Piece(piece) => {
            let [u0, u1, v0, v1] = piece.uv;
            let uv = Point2::new(0.5 * (u0 + u1), 0.5 * (v0 + v1));
            let (low, high) = piece
                .points
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), p| {
                    (l.min(p.z), h.max(p.z))
                });
            (high - low > 1.0).then_some((target.faces[piece.face].id, uv))
        }
        _ => None,
    });
    let (wall, uv) = found.expect("a piece of the wall");
    assert!(walked(&body, wall));
    assert!(!off_face(&body, wall, uv));
}

/// A trim curve on the side of a piece off the face leaves the piece out only where no more
/// than the strip can hide between the two. With weights 1 and 1e9 a fraction of 2e-9 of the
/// rectangle is 2e-9 * 1e9 / (1 + 2) = 2/3 of the piece; with an error of a millionth of the
/// rectangle 2e-6 of 10 mm is above the 4.8e-6 mm taken off.
#[test]
fn a_piece_beside_a_trim_is_left_out_only_where_nothing_can_hide() {
    let body = cube(100.0);
    let mut target = target_of(&body);
    let (face, [u0, u1, v0, v1]) = first_piece(&target);
    let beyond = [u1, u1 + (u1 - u0), v0, v1];
    for (weight, error, off) in [(1.0, 0.0, true), (1e9, 0.0, false), (1.0, 1e-6, false)] {
        let side = target.parts.len();
        target.parts.push(Part {
            controls: vec![[u1, v0, 1.0], [u1, v1, 1.0]],
            error: error * (u1 - u0),
            halves: None,
        });
        let controls = vec![
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 10.0, 0.0, 1.0],
            [10.0 * weight, 0.0, 0.0, weight],
            [10.0 * weight, 10.0 * weight, 0.0, weight],
        ];
        let made = target
            .piece(
                &body,
                face,
                ([1, 1], controls, 0.0),
                beyond,
                (&[side], false),
                &mut go(),
            )
            .unwrap()
            .unwrap();
        assert_eq!(matches!(made.kind, Kind::Off), off, "{weight} {error}");
    }
}

/// The bound of a trimmed piece holds for factors `l >= 0` alone (module docs, 2). Of a flat
/// piece 10 mm wide the face has the half up to x = 5. Seen from the right the factor that
/// cancels the slope is 10 and the gap ends at the trim. Seen from the left it is -10: the
/// face would seem to end at x = 5 there too, 5 mm farther off than its near side is.
#[test]
fn a_trimmed_pieces_gap_is_never_more_than_to_the_faces_own_part() {
    let body = cube(100.0);
    let mut target = target_of(&body);
    let (face, [u0, u1, v0, v1]) = first_piece(&target);
    let trim = target.parts.len();
    target.parts.push(Part {
        controls: vec![[u1, v0, 1.0], [u1, v1, 1.0]],
        error: 0.0,
        halves: None,
    });
    let controls = vec![
        [0.0, 0.0, 0.0, 1.0],
        [0.0, 10.0, 0.0, 1.0],
        [10.0, 0.0, 0.0, 1.0],
        [10.0, 10.0, 0.0, 1.0],
    ];
    // (the rectangle goes on past the face as far as the face is wide)
    let uv = [u0, u1 + (u1 - u0), v0, v1];
    let made = target
        .piece(
            &body,
            face,
            ([1, 1], controls, 0.0),
            uv,
            (&[trim], false),
            &mut go(),
        )
        .unwrap()
        .unwrap();
    let Kind::Piece(piece) = made.kind else {
        panic!("a piece with a trim across it");
    };
    let clip = piece.clip.as_ref().unwrap();
    let on_face = [(0.0, 0.0), (0.0, 10.0), (5.0, 0.0), (5.0, 10.0)];
    for (x, u, tight) in [
        (7.0, (1.0, 0.0, 0.0), true),
        (7.0, (0.8, 0.0, 0.6), true),
        (-1.0, (-1.0, 0.0, 0.0), false),
        (-1.0, (-0.8, 0.0, 0.6), false),
    ] {
        let u = Vec3::new(u.0, u.1, u.2);
        let cell = [2.0, 8.0].map(|y| Vec3::new(x, y, 1.0));
        let low = cell
            .map(|p| p.dot(u))
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        let high = on_face
            .map(|(x, y)| Vec3::new(x, y, 0.0).dot(u))
            .into_iter()
            .fold(f64::NEG_INFINITY, f64::max);
        let gap = clipped_gap(&cell, &piece, clip, u);
        assert!(gap <= low - high + 1e-6, "{u:?}: {gap} of {}", low - high);
        assert!(!tight || gap >= low - high - 1e-6, "{u:?}: {gap}");
    }
}

/// What a form may be off its definition (`slack`) is in a piece's widening: a cell exactly
/// as far off as asked is then no longer clear of it.
#[test]
fn a_pieces_widening_is_taken_off_its_distance() {
    let body = cube(10.0);
    let cell = [(2.0, 2.0), (8.0, 2.0), (8.0, 8.0), (2.0, 8.0)].map(|(x, y)| Vec3::new(x, y, 11.0));
    for (widening, clear) in [(0.0, true), (0.01, true), (0.03, false)] {
        let mut target = target_of(&body);
        for node in &mut target.nodes {
            if let Kind::Piece(piece) = &mut node.kind {
                piece.widening += widening;
            }
            let by = Vec3::new(widening, widening, widening);
            (node.low, node.high) = (node.low - by, node.high + by);
        }
        let all = target.all();
        let near = target
            .not_clear(&body, (&cell, 0.0, 0.0), &all, (0.98, 1e-3), &mut go())
            .unwrap();
        assert_eq!(near.is_empty(), clear, "{widening}");
    }
}

/// A cube's pieces: six faces, each a plane's one piece about the origin, none off its face;
/// the body is solid and every face's natural normal leads out of it (the block's faces).
#[test]
fn a_cubes_target_is_its_six_faces() {
    let body = cube(10.0);
    let target = target_of(&body);
    assert!(target.solid);
    assert_eq!(target.faces.len(), 6);
    assert!(target.faces.iter().all(|f| f.trimmed && f.round.is_none()));
    let pieces = target
        .nodes
        .iter()
        .filter(|n| matches!(n.kind, Kind::Piece(_)))
        .count();
    assert_eq!(pieces, 6);
}

/// PF5826: a periodic box wider than a turn (the drilled hole wall's enclosure, 1.5 turns) is
/// cut to the one turn from its lower end, and its trims are read a period either side; more
/// than two turns is refused, and a box within a turn is left as it is.
#[test]
fn a_box_past_one_turn_is_cut_to_a_turn_with_its_trims_moved_both_ways() {
    let p = 8.0 * core::f64::consts::PI;
    let domain = UvDomain::new(
        ParamDomain::periodic(p, 0.0).unwrap(),
        ParamDomain::Unbounded,
    );
    let wide = Extent2d::from_bounds(-1.5 * p, -2.0, 0.0, 3.0).unwrap();
    let (turn, shifts) = one_turn(wide, domain).unwrap();
    assert_eq!(
        turn,
        Extent2d::from_bounds(-1.5 * p, -2.0, -0.5 * p, 3.0).unwrap()
    );
    assert_eq!(shifts, vec![[-p, 0.0], [p, 0.0]]);
    let within = Extent2d::from_bounds(-p, -2.0, 0.0, 3.0).unwrap();
    assert_eq!(one_turn(within, domain), Some((within, vec![])));
    let far = Extent2d::from_bounds(-2.5 * p, -2.0, 0.0, 3.0).unwrap();
    assert_eq!(one_turn(far, domain), None);
    // both directions periodic (a torus): every move but none
    let both = UvDomain::new(domain.u, domain.u);
    let (_, shifts) = one_turn(
        Extent2d::from_bounds(0.0, 0.0, 1.2 * p, 1.2 * p).unwrap(),
        both,
    )
    .unwrap();
    assert_eq!(shifts.len(), 8);
}

/// A part of a trim curve with a point that is no number, or past every number, meets every rectangle: how
/// far it reaches is not known, so no cell is cleared by it. One with its points beside the rectangle
/// still does not.
#[test]
fn a_trim_part_that_is_not_finite_counts_everywhere() {
    let mut target = target_of(&cube(2.0));
    let mut meets = |controls: Vec<[f64; 3]>| {
        let id = target.parts.len();
        target.parts.push(Part {
            controls,
            error: 1e-12,
            halves: None,
        });
        target.meeting(&[id], [0.0, 1.0, 0.0, 1.0]) == [id]
    };
    assert!(meets(vec![[0.0; 3], [0.0; 3]]));
    assert!(meets(vec![[5.0, 5.0, 1.0], [5.0, 5.0, 0.0]]));
    assert!(!meets(vec![[5.0, 5.0, 1.0], [6.0, 5.0, 1.0]]));
}
