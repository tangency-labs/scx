// Written for solidcorex. Apache-2.0.
//! [`scx_planar::find_profiles`] (research 79 `SK3d`): the regions a drawing's lines and arcs
//! bound equal the hand-built [`Region`]s, and the pin's `AS/profiles.rs` truths that assert
//! geometry (a circle in a rectangle gives the rectangle with a hole and the disc; an outline
//! of thousands of short segments is one profile; ends that miss are joined; a stray end that
//! joins nothing cuts nothing; many islands are all found) are ported as closed forms. The
//! pin's tests of its island cache, its edge limit and text test machinery this module does
//! not have and are not ported; its cubics and ellipses are cut as chords and put back exact,
//! and the areas they bound are checked against closed forms.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{PI, TAU};

use scx_base::hash::Rng;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Loop, Profile, Profiles, ProfilesError, Region, Segment, find_profiles};

fn res(mm: f64) -> Resolution {
    Resolution::new(Length::from_mm(mm)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::line(p(a.0, a.1), p(b.0, b.1))
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Segment> {
    vec![
        line((x0, y0), (x1, y0)),
        line((x1, y0), (x1, y1)),
        line((x1, y1), (x0, y1)),
        line((x0, y1), (x0, y0)),
    ]
}

fn circle(x: f64, y: f64, r: f64) -> Segment {
    Segment::circle(p(x, y), r, Sense::Forward)
}

fn find_at(pieces: &[Segment], r: f64) -> Profiles {
    find_profiles(pieces, res(r), &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{e}"))
}

fn find(pieces: &[Segment]) -> Vec<Profile> {
    find_at(pieces, 1e-7).profiles
}

/// A loop's corner points (segment starts), sorted, with its signed area.
fn corners(l: &Loop) -> (Vec<(i64, i64)>, f64) {
    let mut c: Vec<(i64, i64)> = l
        .segments()
        .iter()
        .map(|s| {
            let q = s.start();
            // Nanometre keys, so a rounding does not split a corner.
            ((q.x * 1e6).round() as i64, (q.y * 1e6).round() as i64)
        })
        .collect();
    c.sort_unstable();
    (c, l.signed_area())
}

/// Whether two regions are the same loops (same corners and areas, any start, any order of
/// holes), which a hand-built region and a found one are.
fn same_region(a: &Region, b: &Region) -> bool {
    let key = |r: &Region| {
        let mut holes: Vec<_> = r.holes().iter().map(corners).collect();
        holes.sort_by(|x, y| x.0.cmp(&y.0));
        (corners(r.outer()), holes)
    };
    let (ka, kb) = (key(a), key(b));
    let near = |x: f64, y: f64| (x - y).abs() <= 1e-9 * (1.0 + x.abs());
    ka.0.0 == kb.0.0
        && near(ka.0.1, kb.0.1)
        && ka.1.len() == kb.1.len()
        && ka
            .1
            .iter()
            .zip(&kb.1)
            .all(|(x, y)| x.0 == y.0 && near(x.1, y.1))
}

fn areas(ps: &[Profile]) -> Vec<f64> {
    let mut a: Vec<f64> = ps.iter().map(|q| q.region.area()).collect();
    a.sort_by(f64::total_cmp);
    a
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[test]
fn a_closed_set_of_segments_gives_the_hand_built_regions() {
    // Two squares, a triangle and a D (a line and a half circle), drawn as loose pieces.
    let mut pieces = rect(0.0, 0.0, 10.0, 10.0);
    pieces.extend(rect(20.0, 0.0, 30.0, 5.0));
    pieces.extend([
        line((40.0, 0.0), (50.0, 0.0)),
        line((50.0, 0.0), (45.0, 8.0)),
        line((45.0, 8.0), (40.0, 0.0)),
    ]);
    pieces.extend([
        line((60.0, 0.0), (70.0, 0.0)),
        Segment::arc(p(65.0, 0.0), p(70.0, 0.0), p(60.0, 0.0), Sense::Forward),
    ]);
    let r = res(1e-7);
    let want = [
        Region::new(rect(0.0, 0.0, 10.0, 10.0), vec![], r).unwrap(),
        Region::new(rect(20.0, 0.0, 30.0, 5.0), vec![], r).unwrap(),
        Region::new(
            vec![
                line((40.0, 0.0), (50.0, 0.0)),
                line((50.0, 0.0), (45.0, 8.0)),
                line((45.0, 8.0), (40.0, 0.0)),
            ],
            vec![],
            r,
        )
        .unwrap(),
        Region::new(
            vec![
                line((60.0, 0.0), (70.0, 0.0)),
                Segment::arc(p(65.0, 0.0), p(70.0, 0.0), p(60.0, 0.0), Sense::Forward),
            ],
            vec![],
            r,
        )
        .unwrap(),
    ];
    let got = find(&pieces);
    assert_eq!(got.len(), 4);
    for w in &want {
        assert!(
            got.iter().any(|g| same_region(&g.region, w)),
            "no found region equals the hand-built one of area {}",
            w.area()
        );
    }
    // Every region is the closed form too: 100, 50, 40 and the half disc.
    for want in [100.0, 50.0, 40.0, PI * 25.0 / 2.0] {
        assert!(got.iter().any(|g| close(g.region.area(), want, 1e-9)));
    }
    assert!(
        got.iter()
            .any(|g| close(g.region.area(), PI * 25.0 / 2.0, 1e-9))
    );
}

#[test]
fn a_circle_in_a_rectangle_gives_the_rectangle_with_a_hole_and_the_disc() {
    let mut pieces = rect(0.0, 0.0, 20.0, 20.0);
    pieces.push(circle(10.0, 10.0, 4.0));
    let got = find(&pieces);
    assert_eq!(got.len(), 2);
    let plate = got.iter().find(|g| !g.region.holes().is_empty()).unwrap();
    let disc = got.iter().find(|g| g.region.holes().is_empty()).unwrap();
    assert!(close(plate.region.area(), 400.0 - 16.0 * PI, 1e-9));
    assert!(close(disc.region.area(), 16.0 * PI, 1e-9));
    assert_eq!(plate.outer_pieces, vec![0, 1, 2, 3]);
    assert_eq!(plate.hole_pieces, vec![vec![4]]);
    assert_eq!(disc.outer_pieces, vec![4]);
}

#[test]
fn concentric_circles_are_an_annulus_and_a_disc() {
    let got = find(&[circle(0.0, 0.0, 10.0), circle(0.0, 0.0, 5.0)]);
    assert_eq!(got.len(), 2);
    let ring = got.iter().find(|g| !g.region.holes().is_empty()).unwrap();
    assert!(close(ring.region.area(), 75.0 * PI, 1e-9));
    assert_eq!(ring.outer_pieces, vec![0]);
    assert_eq!(ring.hole_pieces, vec![vec![1]]);
    // A line through them cuts every circle into bounded stretches, and the pieces tile.
    let cut = find(&[
        circle(0.0, 0.0, 10.0),
        circle(0.0, 0.0, 5.0),
        line((-12.0, 0.0), (12.0, 0.0)),
    ]);
    assert_eq!(cut.len(), 4, "two half discs, two half annuli");
    assert!(close(
        cut.iter().map(|g| g.region.area()).sum::<f64>(),
        100.0 * PI,
        1e-9
    ));
    assert!(cut.iter().all(|g| g.region.holes().is_empty()));
}

#[test]
fn a_chord_through_a_circle_splits_it_into_the_two_segments() {
    let (r, y) = (5.0, 2.0);
    let got = find(&[circle(0.0, 0.0, r), line((-8.0, y), (8.0, y))]);
    assert_eq!(got.len(), 2);
    // The cap above the chord: r^2 (t - sin t) / 2 with t twice the angle from the axis.
    let t = 2.0 * fmath::acos(y / r);
    let cap = r * r * (t - fmath::sin(t)) / 2.0;
    let a = areas(&got);
    assert!(close(a[0], cap, 1e-9), "{a:?} cap {cap}");
    assert!(close(a[1], PI * r * r - cap, 1e-9));
    assert!(close(
        got.iter().map(|g| g.region.area()).sum::<f64>(),
        PI * r * r,
        1e-9
    ));
    for g in &got {
        assert_eq!(g.outer_pieces, vec![0, 1]);
        assert_eq!(g.region.outer().segments().len(), 2);
    }
}

#[test]
fn a_dangling_line_a_stray_end_and_open_pieces_bound_nothing() {
    let mut pieces = rect(0.0, 0.0, 10.0, 10.0);
    // A spur out of a corner and one into the inside, and a stray end 5e-4 off the top.
    pieces.push(line((10.0, 10.0), (15.0, 15.0)));
    pieces.push(line((5.0, 0.0), (5.0, 4.0)));
    pieces.push(line((5.0 + 5e-4, 10.0 + 5e-4), (5.0, 14.0)));
    let got = find(&pieces);
    assert_eq!(got.len(), 1);
    assert!(close(got[0].region.area(), 100.0, 1e-9));
    assert_eq!(
        got[0].outer_pieces,
        vec![0, 1, 2, 3],
        "the spurs are not on the outline"
    );
    // An open path bounds nothing.
    assert!(find(&[line((0.0, 0.0), (5.0, 0.0)), line((5.0, 0.0), (5.0, 5.0))]).is_empty());
    assert!(find(&[]).is_empty());
}

#[test]
fn ends_that_miss_are_joined_and_reported_and_a_tighter_resolution_does_not_join() {
    let miss = 5e-5;
    let tri = [
        line((70.0, 0.0), (80.0, 0.0)),
        line((80.0 + miss, 0.0), (75.0, 8.0)),
        line((75.0, 8.0 + miss), (70.0, 0.0)),
    ];
    let loose = find_at(&tri, 1e-4);
    assert_eq!(loose.profiles.len(), 1);
    assert!(close(loose.profiles[0].region.area(), 40.0, 1e-3));
    assert_eq!(loose.joins.len(), 3);
    assert!(loose.joins.iter().all(|j| j.gap <= 1e-4));
    assert!(find_at(&tri, 1e-7).profiles.is_empty());
}

#[test]
fn a_rectangle_cut_by_a_line_next_to_a_stray_end_is_two_halves() {
    // The pin's islands drawing: a line down the middle of a 10 square and another line
    // starting 5e-4 off its corner, which joins nothing at the pin's 1e-4.
    let mut pieces = rect(90.0, 0.0, 100.0, 10.0);
    pieces.push(line((95.0, -5.0), (95.0, 15.0)));
    pieces.push(line((95.0 + 5e-4, 10.0 + 5e-4), (105.0, 20.0)));
    let got = find_at(&pieces, 1e-4).profiles;
    assert_eq!(got.len(), 2);
    assert!(areas(&got).iter().all(|a| close(*a, 50.0, 1e-9)));
}

#[test]
fn an_outline_of_thousands_of_short_segments_is_one_profile_with_every_piece() {
    let n = 3000;
    let at = |k: usize| {
        let a = TAU * (k % n) as f64 / n as f64;
        (100.0 * fmath::cos(a), 100.0 * fmath::sin(a))
    };
    let pieces: Vec<Segment> = (0..n).map(|k| line(at(k), at(k + 1))).collect();
    let got = find(&pieces);
    assert_eq!(got.len(), 1, "one closed outline");
    assert!(got[0].region.holes().is_empty());
    assert_eq!(
        got[0].outer_pieces.len(),
        n,
        "every segment is on the outline"
    );
}

#[test]
fn many_separate_islands_are_all_found() {
    let mut pieces = Vec::new();
    for k in 0..30 {
        let x = f64::from(k) * 20.0;
        pieces.extend(rect(x, 0.0, x + 10.0, 10.0));
    }
    let got = find(&pieces);
    assert_eq!(got.len(), 30);
    assert!(areas(&got).iter().all(|a| close(*a, 100.0, 1e-9)));
}

#[test]
fn a_plate_with_circles_and_lines_through_them_tiles_exactly() {
    // The pin's point-lookup drawing: a 110 x 90 plate, 8 x 5 circles of radius 4, and three
    // lines through the centres of rows 0, 2 and 4.
    let mut pieces = rect(-5.0, -5.0, 105.0, 85.0);
    for i in 0..8 {
        for j in 0..5 {
            pieces.push(circle(
                8.0 + 12.0 * f64::from(i),
                6.0 + 11.0 * f64::from(j),
                4.0,
            ));
        }
    }
    for j in 0..3 {
        let y = 6.0 + 22.0 * f64::from(j);
        pieces.push(line((-5.0, y), (105.0, y)));
    }
    let got = find(&pieces);
    // Rows 0, 2 and 4 hold 16 halves each; rows 1 and 3 hold 16 whole discs; the plate is
    // four strips (the three lines fall at y = 6, 28 and 50, so 4 strips).
    assert_eq!(got.len(), 48 + 16 + 4, "{}", got.len());
    let total: f64 = got.iter().map(|g| g.region.area()).sum();
    assert!(close(total, 110.0 * 90.0, 1e-6), "{total}");
}

#[test]
fn a_bridge_between_loops_is_dropped_and_the_nested_loop_becomes_a_hole() {
    // Two squares joined by a line: two profiles, the bridge on neither.
    let mut pieces = rect(0.0, 0.0, 10.0, 10.0);
    pieces.extend(rect(20.0, 0.0, 30.0, 10.0));
    pieces.push(line((10.0, 5.0), (20.0, 5.0)));
    let got = find(&pieces);
    assert_eq!(got.len(), 2);
    assert!(got.iter().all(|g| !g.outer_pieces.contains(&8)));
    // A square inside another, tied to it by a line: the outer with a hole, and the inner.
    let mut nested = rect(0.0, 0.0, 20.0, 20.0);
    nested.extend(rect(5.0, 5.0, 15.0, 15.0));
    nested.push(line((5.0, 10.0), (0.0, 10.0)));
    let got = find(&nested);
    assert_eq!(got.len(), 2);
    let a = areas(&got);
    assert!(
        close(a[0], 100.0, 1e-9) && close(a[1], 300.0, 1e-9),
        "{a:?}"
    );
}

#[test]
fn duplicate_outlines_drawn_both_ways_keep_one_region_and_name_both_copies() {
    // A lens of two arcs, drawn twice, the second copy reversed.
    let (a, b) = (p(-3.0, 0.0), p(3.0, 0.0));
    let up = Segment::arc(p(0.0, -4.0), b, a, Sense::Forward);
    let down = Segment::arc(p(0.0, 4.0), a, b, Sense::Forward);
    let got = find(&[up, down, up.reversed(), down.reversed()]);
    assert_eq!(got.len(), 1);
    assert_eq!(got[0].outer_pieces, vec![0, 1, 2, 3]);
    // The lens: two segments of a circle of radius 5 over a chord of 6.
    let t = 2.0 * fmath::asin(3.0 / 5.0);
    let lens = 25.0 * (t - fmath::sin(t));
    assert!(
        close(got[0].region.area(), lens, 1e-9),
        "{} vs {lens}",
        got[0].region.area()
    );
}

#[test]
fn two_triangles_meeting_at_a_vertex_are_two_regions() {
    let pieces = [
        line((0.0, 0.0), (4.0, 4.0)),
        line((4.0, 4.0), (4.0, 0.0)),
        line((4.0, 0.0), (0.0, 0.0)),
        line((4.0, 4.0), (8.0, 0.0)),
        line((8.0, 0.0), (8.0, 8.0)),
        line((8.0, 8.0), (4.0, 4.0)),
    ];
    let got = find(&pieces);
    assert_eq!(got.len(), 2, "{}", got.len());
    assert!(close(areas(&got)[0], 8.0, 1e-9));
}

#[test]
fn a_line_ending_on_the_middle_of_a_side_cuts_it() {
    let mut pieces = rect(0.0, 0.0, 10.0, 10.0);
    pieces.push(line((0.0, 4.0), (10.0, 4.0)));
    let got = find(&pieces);
    assert_eq!(got.len(), 2);
    let a = areas(&got);
    assert!(close(a[0], 40.0, 1e-9) && close(a[1], 60.0, 1e-9));
}

#[test]
fn circles_that_touch_inside_at_a_point_are_a_pinched_crescent() {
    // Tangent exactly, the circles touch at (5, 0) (research 79 `SK12`); the crescent
    // between them is pinched there: one region, the small disc a hole meeting the large
    // circle at the pinch, both circles seamed there; the small disc is a profile too.
    let found = find_profiles(
        &[circle(0.0, 0.0, 5.0), circle(2.0, 0.0, 3.0)],
        res(1e-7),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let a = areas(&found.profiles);
    assert_eq!(a.len(), 2, "{a:?}");
    assert!(
        close(a[0], 9.0 * PI, 1e-12) && close(a[1], 16.0 * PI, 1e-12),
        "{a:?}"
    );
    let crescent = found
        .profiles
        .iter()
        .find(|q| q.region.holes().len() == 1)
        .unwrap();
    assert_eq!(crescent.region.pinches(), &[p(5.0, 0.0)]);
    for l in core::iter::once(crescent.region.outer()).chain(crescent.region.holes()) {
        assert_eq!(l.segments()[0].start(), p(5.0, 0.0));
    }
    assert_eq!(crescent.outer_pieces, vec![0]);
    assert_eq!(crescent.hole_pieces, vec![vec![1]]);
}

#[test]
fn the_pieces_order_and_directions_do_not_change_the_regions() {
    let mut base = rect(0.0, 0.0, 20.0, 20.0);
    base.push(circle(10.0, 10.0, 4.0));
    base.push(line((-2.0, 8.0), (22.0, 8.0)));
    base.push(Segment::arc(
        p(30.0, 0.0),
        p(35.0, 0.0),
        p(25.0, 0.0),
        Sense::Forward,
    ));
    base.push(line((25.0, 0.0), (35.0, 0.0)));
    let want = find(&base);
    let mut rng = Rng::new(7);
    for _ in 0..20 {
        let mut shuffled: Vec<Segment> = base.clone();
        for i in (1..shuffled.len()).rev() {
            let j = (rng.next_u64() % (i as u64 + 1)) as usize;
            shuffled.swap(i, j);
        }
        for s in &mut shuffled {
            if rng.next_u64().is_multiple_of(2) {
                *s = s.reversed();
            }
        }
        let got = find(&shuffled);
        assert_eq!(got.len(), want.len());
        for w in &want {
            assert!(got.iter().any(|g| same_region(&g.region, &w.region)));
        }
    }
}

#[test]
fn the_same_drawing_twice_gives_the_same_answer() {
    let mut pieces = rect(0.0, 0.0, 20.0, 20.0);
    pieces.push(circle(10.0, 10.0, 4.0));
    pieces.push(line((-2.0, 8.0), (22.0, 8.0)));
    let (a, b) = (find(&pieces), find(&pieces));
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x.outer_pieces, y.outer_pieces);
        assert_eq!(x.hole_pieces, y.hole_pieces);
        assert_eq!(x.region.area().to_bits(), y.region.area().to_bits());
    }
}

#[test]
fn refusals_are_typed() {
    let e = find_profiles(
        &[line((0.0, 0.0), (f64::NAN, 1.0))],
        res(1e-7),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_err();
    assert!(matches!(e, ProfilesError::Join(_)));
}

/// The bump `(0,0) (0,h) (w,h) (w,0)` lifted by `base`, upside down when `h < 0`: `x(t) =
/// w (3t^2 - 2t^3)`, `y(t) = base + 3h t(1-t)`.
fn bump(w: f64, h: f64, base: f64) -> Segment {
    Segment::cubic(p(0.0, base), p(0.0, base + h), p(w, base + h), p(w, base))
}

/// The area between the bump of height `h` and the level `k` above its base, where the
/// bump is above it: `x' = 6w u` and `y - base = 3h u` with `u = t(1-t)`, integrated in
/// closed form between the roots of `3h u = k`.
fn cap(w: f64, h: f64, k: f64) -> f64 {
    let disc = (1.0 - 4.0 * k / (3.0 * h)).sqrt();
    let (t1, t2) = (0.5 * (1.0 - disc), 0.5 * (1.0 + disc));
    // ∫ u dt and ∫ u^2 dt.
    let iu = |t: f64| t * t / 2.0 - t * t * t / 3.0;
    let iu2 = |t: f64| t * t * t / 3.0 - t * t * t * t / 2.0 + t * t * t * t * t / 5.0;
    18.0 * h * w * (iu2(t2) - iu2(t1)) - 6.0 * w * k * (iu(t2) - iu(t1))
}

#[test]
fn a_cubic_closed_by_its_chord_is_three_fifths_of_its_box() {
    let (w, h) = (10.0, 4.0);
    let pieces = [bump(w, h, 0.0), line((w, 0.0), (0.0, 0.0))];
    let found = find(&pieces);
    assert_eq!(found.len(), 1);
    // ∫ y dx = ∫ 3h u 6w u dt = 18 h w / 30.
    let want = 0.6 * w * h;
    assert!(
        (found[0].region.area() - want).abs() < 1e-9,
        "{}",
        found[0].region.area()
    );
    assert_eq!(found[0].outer_pieces, vec![0, 1]);
    assert!(
        found[0]
            .region
            .outer()
            .segments()
            .iter()
            .any(|s| matches!(s, Segment::Cubic { .. })),
        "the cubic is put back exact"
    );
}

#[test]
fn an_open_cubic_bounds_nothing() {
    let cubic = Segment::cubic(p(0.0, 0.0), p(1.0, 2.0), p(2.0, 2.0), p(3.0, 0.0));
    assert!(find(&[cubic]).is_empty());
}

#[test]
fn a_line_across_a_cubic_cuts_it_where_they_cross_exactly() {
    let (w, h, k) = (10.0, 4.0, 1.7);
    let pieces = [
        bump(w, h, 0.0),
        line((w, 0.0), (0.0, 0.0)),
        line((-1.0, k), (w + 1.0, k)),
    ];
    let found = find(&pieces);
    assert_eq!(found.len(), 2);
    let mut areas: Vec<f64> = found.iter().map(|f| f.region.area()).collect();
    areas.sort_by(f64::total_cmp);
    let top = cap(w, h, k);
    let mut want = [top, 0.6 * w * h - top];
    want.sort_by(f64::total_cmp);
    for (a, b) in areas.iter().zip(&want) {
        assert!((a - b).abs() < 1e-9, "{a} vs {b}");
    }
    // The crossing is on the line: the cap's corners are at height `k`.
    let capped = found
        .iter()
        .find(|f| (f.region.area() - top).abs() < 1e-9)
        .unwrap();
    for s in capped.region.outer().segments() {
        if let Segment::Line { start, end } = *s {
            assert!((start.y - k).abs() < 1e-12 && (end.y - k).abs() < 1e-12);
        }
    }
    assert_eq!(capped.outer_pieces, vec![0, 2]);
}

#[test]
fn two_cubics_crossing_bound_their_lens() {
    // Same `x(t)`, so they cross where `3h u = k - 3h' u`: the lens is a cap of height
    // `h + h'` over the level `k`.
    let (w, h, h2, k) = (10.0, 4.0, 3.0, 2.5);
    let pieces = [bump(w, h, 0.0), bump(w, -h2, k)];
    let found = find(&pieces);
    assert_eq!(found.len(), 1);
    let want = cap(w, h + h2, k);
    assert!(
        (found[0].region.area() - want).abs() < 1e-9,
        "{} vs {want}",
        found[0].region.area()
    );
    assert_eq!(found[0].outer_pieces, vec![0, 1]);
}

#[test]
fn an_ellipse_in_two_arcs_cut_by_a_line_gives_its_segments() {
    let (a, b, c) = (10.0, 5.0, 3.0);
    let o = p(0.0, 0.0);
    let major = scx_num::vector2d::Vec2::new(a, 0.0);
    let pieces = [
        Segment::ellipse(o, major, b / a, [p(a, 0.0), p(-a, 0.0)], Sense::Forward),
        Segment::ellipse(o, major, b / a, [p(-a, 0.0), p(a, 0.0)], Sense::Forward),
        line((c, -2.0 * b), (c, 2.0 * b)),
    ];
    let found = find(&pieces);
    assert_eq!(found.len(), 2);
    // The part beyond `x = c`: a b (acos(c/a) - (c/a) sqrt(1 - (c/a)^2)).
    let r = c / a;
    let right = a * b * (fmath::acos(r) - r * (1.0 - r * r).sqrt());
    let mut areas: Vec<f64> = found.iter().map(|f| f.region.area()).collect();
    areas.sort_by(f64::total_cmp);
    let mut want = [right, PI * a * b - right];
    want.sort_by(f64::total_cmp);
    for (x, y) in areas.iter().zip(&want) {
        assert!((x - y).abs() < 1e-9, "{x} vs {y}");
    }
    for f in &found {
        assert_eq!(f.outer_pieces, vec![0, 1, 2]);
    }
}

/// The pin's `profiles_ignore_near_zero_arcs_left_by_a_split_at_a_touching_line` (#14512): two
/// arcs shorter than the zone, between the corner where a line touches the circle and a point
/// past it, are points. Joined, the second's end moves back past its start; read as drawn it
/// would run nearly the whole circle and hide the 270-degree sector.
#[test]
fn arcs_shorter_than_the_zone_beside_a_touching_line_are_points() {
    let o = p(0.0, 0.0);
    let (bl, br) = (
        p(-0.621_320_343_559_642_5, -1.5),
        p(0.621_320_343_559_642_5, -1.5),
    );
    let right = p(1.060_660_171_779_821_4, -1.060_660_171_779_821_2);
    let corner = p(-1.060_682_195_678_973_1, -1.060_638_147_870_911);
    let sliver = p(-1.060_663_388_884_960_4, -1.060_656_954_664_924_3);
    let sliver_end = p(-1.060_656_954_688_482, -1.060_663_388_861_402_8);
    let pieces = [
        Segment::line(bl, br),
        Segment::line(br, right),
        Segment::line(bl, corner),
        Segment::arc(o, right, corner, Sense::Forward),
        Segment::arc(o, corner, sliver, Sense::Forward),
        Segment::arc(o, sliver, sliver_end, Sense::Forward),
    ];
    let found = find_at(&pieces, 1e-4).profiles;
    assert_eq!(found.len(), 1);
    let want = 0.75 * PI * 1.5 * 1.5 + 1.863_961_030_678_927_6;
    assert!(
        (found[0].region.area() - want).abs() < 1e-6,
        "{}",
        found[0].region.area()
    );
    assert_eq!(found[0].outer_pieces, vec![0, 1, 2, 3]);
}

fn arc_ccw(c: (f64, f64), a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::arc(p(c.0, c.1), p(a.0, a.1), p(b.0, b.1), Sense::Forward)
}

/// The pin's `two_caps_leaving_one_line_along_its_direction_each_close_a_profile` (sketch
/// `tests.rs`), its pieces as drawn.
fn two_caps(tilt: f64) -> Vec<Segment> {
    let d = tilt * 15.0;
    vec![
        line((0.0, -50.0), (0.0, 0.0)),
        arc_ccw((6.0, 0.0), (6.0, 6.0), (0.0, 0.0)),
        line((6.0, 6.0), (94.0, 6.0)),
        arc_ccw((94.0, 0.0), (100.0, 0.0), (94.0, 6.0)),
        line((100.0, 0.0), (100.0, -50.0)),
        line((100.0, -50.0), (0.0, -50.0)),
        line((85.0 + 1.8e-4, 15.0), (15.0, 15.0)),
        arc_ccw(
            (85.0, 0.0),
            (100.0, 0.0),
            (85.0 + 1.7e-4, 14.999999999036667),
        ),
        arc_ccw((85.0, 6.0), (94.0, 6.0), (85.0, 15.0)),
        arc_ccw((15.0 + d, -d), (15.0, 15.0), (0.0, 0.0)),
        arc_ccw((15.0 - 2e-5, 6.0), (15.0 - 2e-5, 15.0), (6.0 - 2e-5, 6.0)),
    ]
}

/// PF1441, the pin's `two_caps_leaving_one_line_along_its_direction_each_close_a_profile`:
/// at (15, 15) the top line, the wide arc and the narrow arc leave tangent, the narrow arc's
/// start joined 2e-5 along the line, which tilts its heading there by 2e-5 / 9. Curvature
/// orders the arcs (the pin's `first_turn`), so the region under the narrow cap and both
/// slivers between the caps close: four profiles, every outline closed, the one under the
/// narrow cap 70 x 9 and two quarter discs of radius 9 (the pin's own asserts).
#[test]
fn two_caps_leaving_one_line_along_its_direction_each_close_a_profile() {
    for tilt in [0.0, 1e-7, 5e-6] {
        let f = find_at(&two_caps(tilt), 1e-4).profiles;
        assert_eq!(f.len(), 4, "tilt {tilt}");
        let under = f
            .iter()
            .find(|p| p.outer_pieces.contains(&2) && p.outer_pieces.contains(&10))
            .unwrap_or_else(|| panic!("tilt {tilt}: no profile under the narrow cap"));
        let want = 70.0 * 9.0 + PI * 81.0 / 2.0;
        assert!((under.region.area() - want).abs() < 1e-3, "tilt {tilt}");
        for p in &f {
            let segs = p.region.outer().segments();
            for (i, s) in segs.iter().enumerate() {
                assert!(s.end().distance(segs[(i + 1) % segs.len()].start()) <= 1e-6);
            }
        }
    }
}

/// PF1464, the pin's `circle_touching_two_caps_corner_closes_the_regions_there` at
/// `e = 8e-5`, `tilt = 5.5e-6`: the circle touches the tilted cap's arc inside 1.2e-4 from
/// (15, 15), where the arc leaves the top line, the sliver between about 1e-9 wide. The
/// touch is that joint: five profiles, the circle's two halves over the ring's top line
/// bounded by it and the circle alone, the upper `81 pi / 2 + 9 e` less the cap of the
/// smaller radius (the pin's `above`).
#[test]
fn a_circle_touching_a_cap_inside_near_its_joint_touches_at_the_joint() {
    let (e, tilt) = (8e-5, 5.5e-6);
    let dd = tilt * 15.0;
    let pieces = vec![
        line((0.0, -50.0), (0.0, 0.0)),
        arc_ccw((6.0, 0.0), (6.0, 6.0), (0.0, 0.0)),
        line((6.0, 6.0), (94.0, 6.0)),
        arc_ccw((94.0, 0.0), (100.0, 0.0), (94.0, 6.0)),
        line((100.0, 0.0), (100.0, -50.0)),
        line((100.0, -50.0), (0.0, -50.0)),
        line((85.0, 15.0), (15.0, 15.0)),
        arc_ccw((15.0 + dd, -dd), (15.0, 15.0), (0.0, 0.0)),
        arc_ccw((85.0, 0.0), (100.0, 0.0), (85.0, 15.0)),
        circle(15.0, 6.0 + e, 9.0 - e),
    ];
    let found = find_at(&pieces, 1e-5).profiles;
    assert_eq!(
        found.len(),
        5,
        "{:?}",
        found.iter().map(|p| &p.outer_pieces).collect::<Vec<_>>()
    );
    let halves: Vec<f64> = found
        .iter()
        .filter(|p| p.outer_pieces.iter().all(|&c| c == 2 || c == 9))
        .map(|p| p.region.area())
        .collect();
    assert_eq!(halves.len(), 2, "{halves:?}");
    assert!(
        halves.iter().any(|a| (a - 127.2336805209291).abs() < 1e-3),
        "{halves:?}"
    );
    assert!(
        found
            .iter()
            .any(|p| [1, 7, 9].iter().all(|c| p.outer_pieces.contains(c)))
    );
}

/// The circle of radius `r` about the origin as a rational quadratic NURBS in four quarters
/// (the form SolidCraft traces a whole round profile in), read back by
/// [`scx_planar::nurbs_segments`]: four conic arcs ([`Segment::Ellipse`]) meeting end to end.
fn rational_quarters(r: f64) -> Vec<Segment> {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let pts: Vec<[f64; 2]> = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ]
    .iter()
    .map(|q| [q[0] * r, q[1] * r])
    .collect();
    let w = vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let c = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), pts, Some(w)).unwrap();
    let segs = scx_planar::nurbs_segments(&c).unwrap();
    assert_eq!(segs.len(), 4);
    assert!(segs.iter().all(|s| matches!(s, Segment::Ellipse { .. })));
    segs
}

/// PF1451: a whole circle traced as one rational NURBS (four conic quarters end to end) is one
/// profile, the disc, of area `pi r^2`.
#[test]
fn four_rational_quarters_bound_the_disc() {
    let r = 2.5;
    let found = find(&rational_quarters(r));
    assert_eq!(found.len(), 1);
    let a = found[0].region.area();
    assert!((a - PI * r * r).abs() <= 1e-9 * PI * r * r, "{a}");
    assert!(found[0].region.holes().is_empty());
}

/// PF1451: two conic quarters end to end closed by a line (a half disc's quarter pair over
/// its diameter... here the upper half: quarters 1 and 2, then the diameter back) is one
/// profile, the half disc.
#[test]
fn two_rational_quarters_and_a_line_bound_a_half_disc() {
    let r = 2.5;
    let q = rational_quarters(r);
    let pieces = vec![q[0], q[1], line((-r, 0.0), (r, 0.0))];
    let found = find(&pieces);
    assert_eq!(found.len(), 1);
    let a = found[0].region.area();
    assert!((a - 0.5 * PI * r * r).abs() <= 1e-9 * PI * r * r, "{a}");
}

/// PF1451, at the region check: two half arcs of one circle whose centres lie a rounding
/// apart (as conic quarters read back put them) are one circle's disc, not a loop touching
/// itself; two arcs about centres a rounding apart that overlap along a quarter still touch.
#[test]
fn arcs_about_centres_a_rounding_apart_are_one_circle() {
    let r = 2.5;
    let (c0, c1) = (p(-4.4e-16, -4.4e-16), p(4.4e-16, 4.4e-16));
    let halves = vec![
        Segment::arc(c0, p(r, 0.0), p(-r, 0.0), Sense::Forward),
        Segment::arc(c1, p(-r, 0.0), p(r, 0.0), Sense::Forward),
    ];
    let disc = Region::new(halves, vec![], res(1e-7)).unwrap();
    assert!((disc.area() - PI * r * r).abs() <= 1e-9 * PI * r * r);
    // The second arc runs on past the first's start, over its first quarter, and back by a
    // line: the two arcs lie along each other there.
    let overlapping = vec![
        Segment::arc(c0, p(r, 0.0), p(-r, 0.0), Sense::Forward),
        Segment::arc(c1, p(-r, 0.0), p(0.0, r), Sense::Reversed),
        line((0.0, r), (r, 0.0)),
    ];
    assert!(matches!(
        Region::new(overlapping, vec![], res(1e-7)),
        Err(scx_planar::PlanarError::Touching { .. })
    ));
}

/// PF1451, the rig's `10776-conic-closed-by-its-tangents` at rho 0.8: a hyperbola of weight 4
/// from (0, 0) to (-10, 10), closed by its two end tangents through the apex (-10, 0), leaves
/// each line with radius of curvature 320 on a box of 14, so it stays within the resolution
/// of the line further from the joint than the box's reach. It is one profile, of the
/// area between the lines and the curve (by the shoelace over 20000 points of the curve).
/// The other rhos (ellipse, parabola) are the control.
#[test]
fn a_conic_closed_by_its_end_tangents_is_one_profile() {
    let (s, apex, e) = (p(0.0, 0.0), p(-10.0, 0.0), p(-10.0, 10.0));
    for rho in [0.2, 0.4, 0.5, 0.8] {
        let w = rho / (1.0 - rho);
        let conic = Segment::conic(s, apex, e, w).unwrap();
        let pieces = vec![
            conic,
            line((-10.0, 10.0), (-10.0, 0.0)),
            line((-10.0, 0.0), (0.0, 0.0)),
        ];
        let found = find_at(&pieces, 1e-5).profiles;
        assert_eq!(found.len(), 1, "rho {rho}");
        let n = 20_000;
        let mut pts: Vec<Point2> = (0..=n)
            .map(|i| conic.point_at(f64::from(i) / f64::from(n)))
            .collect();
        pts.push(apex);
        let shoelace: f64 = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                a.x * b.y - b.x * a.y
            })
            .sum::<f64>()
            / 2.0;
        let a = found[0].region.area();
        assert!(
            (a - shoelace.abs()).abs() <= 1e-6,
            "rho {rho}: {a} vs {}",
            shoelace.abs()
        );
    }
}

/// An ellipse (semi-axes 1.5 and 1 about `(2, c)`) drawn as two arcs seamed at `(2, c - 1)`.
fn ellipse_seamed_below(c: f64) -> [Segment; 2] {
    let arc = |a: (f64, f64), b: (f64, f64)| Segment::Ellipse {
        centre: p(2.0, c),
        major: scx_num::vector2d::Vec2::new(1.5, 0.0),
        ratio: 1.0 / 1.5,
        start: p(a.0, a.1),
        end: p(b.0, b.1),
        sense: Sense::Forward,
    };
    [
        arc((2.0, c - 1.0), (2.0, c + 1.0)),
        arc((2.0, c + 1.0), (2.0, c - 1.0)),
    ]
}

/// The pin joins loops touching at a shared vertex whatever their curves
/// (`p2::join_touching_loops`, WR-405). An ellipse seamed where it touches the rectangle's
/// side, and a leaf of two cubics cornered there, are pinched holes of the rectangle, and
/// profiles of their own: the touch is proved at the curves' ends. The pin's areas (probe at
/// pin 303f928276, the same profiles extruded): `12 - 1.5 pi` and 9.75. The ellipse lifted
/// `1e-9` clear, under the zone but above rounding, is refused by name, as a circle is
/// (PF1155 ruling 4).
#[test]
fn an_ellipse_or_cubics_touching_a_side_at_their_ends_are_pinched_holes() {
    let mut pieces = rect(0.0, 0.0, 4.0, 3.0);
    pieces.extend(ellipse_seamed_below(1.0));
    let found = find_profiles(&pieces, res(1e-7), &mut Budget::unlimited(), &Stop::new()).unwrap();
    let a = areas(&found.profiles);
    assert!(
        close(a[0], 1.5 * PI, 1e-12) && close(a[1], 12.0 - 1.5 * PI, 1e-12),
        "{a:?}"
    );
    let holed = found
        .profiles
        .iter()
        .find(|q| q.region.holes().len() == 1)
        .unwrap();
    assert_eq!(holed.region.pinches(), &[p(2.0, 0.0)]);
    let mut pieces = rect(0.0, 0.0, 4.0, 3.0);
    pieces.push(Segment::Cubic {
        start: p(2.0, 0.0),
        c1: p(1.0, 0.5),
        c2: p(1.0, 2.0),
        end: p(2.0, 2.0),
    });
    pieces.push(Segment::Cubic {
        start: p(2.0, 2.0),
        c1: p(3.0, 2.0),
        c2: p(3.0, 0.5),
        end: p(2.0, 0.0),
    });
    let found = find_profiles(&pieces, res(1e-7), &mut Budget::unlimited(), &Stop::new()).unwrap();
    let a = areas(&found.profiles);
    assert!(
        close(a[0], 2.25, 1e-12) && close(a[1], 9.75, 1e-12),
        "{a:?}"
    );
    let mut pieces = rect(0.0, 0.0, 4.0, 3.0);
    pieces.extend(ellipse_seamed_below(1.0 + 1e-9));
    let e = find_profiles(&pieces, res(1e-7), &mut Budget::unlimited(), &Stop::new()).unwrap_err();
    assert_eq!(
        e.to_string(),
        ProfilesError::Arrangement(scx_planar::RegionBooleanError::Pinched).to_string()
    );
}

/// An ellipse of semi-axes 1.5 and 1 about `c`, its major axis turned `turn` degrees, drawn
/// as two arcs seamed at `seam` and half a turn on (degrees of its own angle).
fn ellipse_turned(c: Point2, turn: f64, seam: f64) -> [Segment; 2] {
    let (s, k) = fmath::sin_cos(turn.to_radians());
    let major = scx_num::vector2d::Vec2::new(1.5 * k, 1.5 * s);
    let at = |phi: f64| {
        let (sp, cp) = fmath::sin_cos(phi.to_radians());
        p(
            c.x + cp * major.x - sp * major.y / 1.5,
            c.y + cp * major.y + sp * major.x / 1.5,
        )
    };
    let arc = |a: f64, b: f64| Segment::Ellipse {
        centre: c,
        major,
        ratio: 1.0 / 1.5,
        start: at(a),
        end: at(b),
        sense: Sense::Forward,
    };
    [arc(seam, seam + 180.0), arc(seam + 180.0, seam + 360.0)]
}

/// The pin's sketch joins a hole touching the frame's side part way along a curve only where
/// one of its chord points falls on the side (probe at pin 303f928276: an ellipse touching at
/// its axis end builds, `12 - 1.5 pi`; the same ellipse turned 30 degrees finds no profile at
/// all). Here the tangent point is found wherever it lies and is a pinch of the frame less the
/// hole: the ellipse seamed away from the touch, upright and turned, and a parabola closed by
/// a line.
#[test]
fn a_curve_touching_a_side_part_way_along_is_a_pinched_hole() {
    for (turn, seam) in [(0.0, 70.0), (0.0, 0.0), (30.0, 10.0), (-55.0, 200.0)] {
        let (s, k) = fmath::sin_cos(f64::to_radians(turn));
        let lift = (2.25 * s * s + k * k).sqrt();
        let mut pieces = rect(0.0, 0.0, 4.0, 3.0);
        pieces.extend(ellipse_turned(p(2.0, lift), turn, seam));
        let case = format!("turn {turn}, seam {seam}");
        let found = find_profiles(&pieces, res(1e-7), &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("{case}: {e}"));
        let a = areas(&found.profiles);
        assert_eq!(a.len(), 2, "{case}: {a:?}");
        assert!(
            close(a[0], 1.5 * PI, 1e-12) && close(a[1], 12.0 - 1.5 * PI, 1e-12),
            "{case}: {a:?}"
        );
        let holed = found
            .profiles
            .iter()
            .find(|q| q.region.holes().len() == 1)
            .unwrap_or_else(|| panic!("{case}"));
        let at = holed.region.pinches();
        assert_eq!(at.len(), 1, "{case}");
        // The ellipse's lowest point: x = 2 + 1.5 (cos t k - sin t s / 1.5) at tan t = -s/(1.5 k)
        assert!(at[0].y.abs() <= 1e-15, "{case}: {at:?}");
        assert!(found.basis.is_none(), "{case}");
    }
}

/// A cubic `y = (1 - 2t)^2` closed by the line `y = 1` touches the frame's side at its lowest
/// point `(2, 0)`, `t = 1/2`: the frame less the lens (`48 int t^2 (1 - t)^2 = 1.6`) pinched
/// there, and the lens (the pin's sketch finds no touch: its frame keeps the lens as a hole
/// touching the side, which fails the pin's check once extruded). The same ellipse as above
/// standing on the side from outside cuts the side at the touch, a vertex of the frame, and is
/// a profile of its own; lifted `1e-9` clear, under the zone but above rounding, it is
/// refused by name (PF1155 ruling 4).
#[test]
fn a_cubic_touching_a_side_part_way_along_is_a_pinched_hole() {
    let mut pieces = rect(0.0, 0.0, 4.0, 3.0);
    pieces.push(Segment::Cubic {
        start: p(1.0, 1.0),
        c1: p(1.0, -1.0 / 3.0),
        c2: p(3.0, -1.0 / 3.0),
        end: p(3.0, 1.0),
    });
    pieces.push(line((3.0, 1.0), (1.0, 1.0)));
    let found = find_profiles(&pieces, res(1e-7), &mut Budget::unlimited(), &Stop::new()).unwrap();
    let a = areas(&found.profiles);
    assert!(close(a[0], 1.6, 1e-12) && close(a[1], 10.4, 1e-12), "{a:?}");
    let at = found
        .profiles
        .iter()
        .find(|q| q.region.holes().len() == 1)
        .unwrap()
        .region
        .pinches();
    assert_eq!(at.len(), 1);
    assert!(
        (at[0].x - 2.0).abs() <= 1e-15 && at[0].y.abs() <= 1e-15,
        "{at:?}"
    );
    assert!(found.basis.is_none());
    let mut pieces = rect(0.0, 0.0, 4.0, 3.0);
    pieces.extend(ellipse_turned(p(2.0, -1.0), 0.0, 70.0));
    let found = find_profiles(&pieces, res(1e-7), &mut Budget::unlimited(), &Stop::new()).unwrap();
    let a = areas(&found.profiles);
    assert!(
        close(a[0], 1.5 * PI, 1e-12) && close(a[1], 12.0, 1e-12),
        "{a:?}"
    );
    let frame = found
        .profiles
        .iter()
        .find(|q| close(q.region.area(), 12.0, 1e-12))
        .unwrap();
    assert_eq!(frame.region.outer().segments().len(), 5);
    assert!(found.profiles.iter().all(|q| q.region.pinches().is_empty()));
    let mut pieces = rect(0.0, 0.0, 4.0, 3.0);
    pieces.extend(ellipse_turned(p(2.0, 1.0 + 1e-9), 0.0, 70.0));
    let e = find_profiles(&pieces, res(1e-7), &mut Budget::unlimited(), &Stop::new()).unwrap_err();
    assert_eq!(
        e.to_string(),
        ProfilesError::Arrangement(scx_planar::RegionBooleanError::Pinched).to_string()
    );
}
