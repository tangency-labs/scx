// Written for solidcorex. Apache-2.0.
//! A face's inner loops nested inside its outer loop and outside each other (the pin's
//! face test 37), as sheets of one plane face with the truth by construction.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::f64::consts::TAU;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, FinishCause, GeometryCause,
    RegionId, ShellRecord, VertexId, VertexRecord,
};
use scx_check::{CheckError, Finding, Findings, Scope, Undecided, Why, check};
use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

type Use = (EdgeId, Sense);

/// A sheet of one plane face, built edge by edge.
struct Sheet {
    d: Draft,
    v: Vec<VertexId>,
}

impl Sheet {
    fn new(points: &[[f64; 2]]) -> Self {
        let mut d = Draft::new();
        let v = points
            .iter()
            .map(|&[x, y]| {
                d.add_vertex(VertexRecord::new(Point3::new(x, y, 0.0)))
                    .unwrap()
            })
            .collect();
        Self { d, v }
    }

    fn edge(&mut self, curve: Curve, lo: f64, hi: f64, a: usize, b: usize) -> EdgeId {
        let interval = Extent1d::new(lo, hi).unwrap();
        let e = EdgeGeom::new(EdgeShape::Curve { curve, interval }, [self.v[a], self.v[b]]);
        self.d.add_edge(e).unwrap()
    }

    fn line(&mut self, a: usize, b: usize) -> Use {
        let p = |i: usize| self.d.vertex(self.v[i]).unwrap().point();
        let (p, q) = (p(a), p(b));
        let c = Curve::Line(Line::new(p, q - p).unwrap());
        (self.edge(c, 0.0, 1.0, a, b), Sense::Forward)
    }

    /// The vertices given by index as a closed polygon.
    fn ring(&mut self, r: &[usize]) -> Vec<Use> {
        (0..r.len())
            .map(|i| self.line(r[i], r[(i + 1) % r.len()]))
            .collect()
    }

    /// A whole circle of radius `r` about `(x, y)` from vertex `a` (at angle 0), run
    /// clockwise: a hole.
    fn hole(&mut self, x: f64, y: f64, r: f64, a: usize) -> Vec<Use> {
        let f = Frame::new(Point3::new(x, y, 0.0), Vec3::Z, Vec3::X).unwrap();
        let c = Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap());
        vec![(self.edge(c, 0.0, TAU, a, a), Sense::Reversed)]
    }

    fn on(self, loops: &[Vec<Use>]) -> Brep {
        self.try_on(loops).unwrap()
    }

    fn try_on(mut self, loops: &[Vec<Use>]) -> Result<Brep, FinishCause> {
        let doc = Document::default();
        let surface = Surface::Plane(Plane::new(Frame::WORLD));
        let shell = self
            .d
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        let loops = self.d.exact_loops(&surface, loops, &doc).unwrap();
        self.d
            .add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
        self.d.finish(&doc).map(|(b, _)| b).map_err(|u| u.cause)
    }
}

/// The square `[0, 10]^2` as vertices 0..4, then `more`.
fn square_and(more: &[[f64; 2]]) -> Sheet {
    let mut p = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    p.extend_from_slice(more);
    Sheet::new(&p)
}

/// The loops of the body's one face that are not nested, as `(inner, within)`, at every
/// scope.
fn unnested(b: &Brep) -> Vec<(usize, Option<usize>)> {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut all = Vec::new();
    for scope in [Scope::Import, Scope::Stitched, Scope::Full] {
        let found: Vec<(usize, Option<usize>)> = check(b, &mut cx, scope)
            .unwrap()
            .list
            .into_iter()
            .filter_map(|f| match f {
                Finding::LoopNotNested { inner, within, .. } => Some((inner, within)),
                _ => None,
            })
            .collect();
        if scope != Scope::Import {
            assert_eq!(found, all, "{scope:?}");
        }
        all = found;
    }
    let face = b.faces().next().unwrap();
    let proved = scx_check::loops_unnested(face);
    assert_eq!(proved, !all.is_empty());
    let paid = |limit, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let told = scx_check::loops_unnested_paid(face, &mut budget, stop);
        (told, budget.used())
    };
    let (told, used) = paid(u64::MAX, &stop);
    assert_eq!(told.unwrap(), proved);
    if used > 0 {
        let short = paid(used - 1, &stop).0;
        assert!(
            matches!(short, Err(CheckError::Exhausted { .. })),
            "{short:?}"
        );
        let ended = Stop::new();
        ended.set();
        let stopped = paid(u64::MAX, &ended).0;
        assert!(matches!(stopped, Err(CheckError::Cancelled)), "{stopped:?}");
    }
    all
}

#[test]
fn holes_inside_the_outline_and_apart_are_nested() {
    let mut s = square_and(&[[4.0, 5.0], [7.0, 2.0], [9.0, 2.0], [8.0, 4.0], [4.0, 8.0]]);
    let outer = s.ring(&[0, 1, 2, 3]);
    let round = s.hole(3.0, 5.0, 1.0, 4);
    // a triangle run clockwise
    let triangle = s.ring(&[5, 7, 6]);
    let high = s.hole(3.0, 8.0, 1.0, 8);
    let b = s.on(&[outer, round, triangle, high]);
    assert_eq!(unnested(&b), vec![]);
}

#[test]
fn a_hole_beyond_the_outline_is_not_nested() {
    let mut s = square_and(&[[14.0, 5.0]]);
    let outer = s.ring(&[0, 1, 2, 3]);
    let away = s.hole(13.0, 5.0, 1.0, 4);
    let b = s.on(&[outer, away]);
    assert_eq!(unnested(&b), vec![(1, None)]);
}

#[test]
fn a_hole_inside_another_hole_is_not_nested() {
    let mut s = square_and(&[[8.0, 5.0], [6.0, 5.0]]);
    let outer = s.ring(&[0, 1, 2, 3]);
    let big = s.hole(5.0, 5.0, 3.0, 4);
    let small = s.hole(5.0, 5.0, 1.0, 5);
    let b = s.on(&[outer, big, small]);
    // the small hole lies inside the big one; the big one's sample, on its own circle, is
    // outside the small one
    assert_eq!(unnested(&b), vec![(2, Some(1))]);
}

#[test]
fn a_face_of_holes_alone_asks_only_that_they_lie_apart() {
    let mut s = Sheet::new(&[[2.0, 0.0], [8.0, 0.0]]);
    let a = s.hole(1.0, 0.0, 1.0, 0);
    let b = s.hole(7.0, 0.0, 1.0, 1);
    let apart = s.on(&[a, b]);
    assert_eq!(unnested(&apart), vec![]);

    let mut s = Sheet::new(&[[6.0, 0.0], [5.0, 0.0]]);
    let big = s.hole(3.0, 0.0, 3.0, 0);
    let small = s.hole(4.0, 0.0, 1.0, 1);
    let inside = s.on(&[big, small]);
    assert_eq!(unnested(&inside), vec![(1, Some(0))]);
}

/// The pin's `plates_with_holes_check_the_same_with_and_without_the_winding_hulls`, its
/// face: a plate face with a grid of round holes is nested.
#[test]
fn a_plate_with_a_grid_of_holes_is_nested() {
    let mut points = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    for i in 0..4 {
        for j in 0..4 {
            points.push([2.0 * f64::from(i) + 2.5, 2.0 * f64::from(j) + 2.0]);
        }
    }
    let mut s = Sheet::new(&points);
    let mut loops = vec![s.ring(&[0, 1, 2, 3])];
    for k in 0..16 {
        let [x, y] = points[4 + k];
        loops.push(s.hole(x - 0.5, y, 0.5, 4 + k));
    }
    let b = s.on(&loops);
    let found = full(&b);
    assert!(found.is_proved());
    // The full check takes 250 units before the loop separation test (#4365).
    assert!(found.spent.work <= 250, "{:?}", found.spent);
    assert_eq!(unnested(&b), vec![]);
}

/// The pin's `face37_fails_when_the_outer_loop_is_not_first`: with the hole listed first,
/// the square lies around the hole. Here the draft's finish refuses it before any check
/// runs: the second loop turns counter-clockwise where an inner loop must turn clockwise.
#[test]
fn a_face_whose_outline_is_not_first_is_refused_at_finish() {
    let mut s = square_and(&[[6.0, 5.0]]);
    let outer = s.ring(&[0, 1, 2, 3]);
    let hole = s.hole(5.0, 5.0, 1.0, 4);
    let refused = s.try_on(&[hole, outer]).unwrap_err();
    assert!(
        matches!(
            refused,
            FinishCause::Geometry(GeometryCause::LoopOrientation { lp: 1, .. })
        ),
        "{refused:?}"
    );
}

/// The floor of #4365 as a sheet, without a blend or any record of a possible meeting.
/// On the crest x = c - lean*y + h*(1-u²)³, u = y/width. Its maximum is at u = -off,
/// 0.00075 mm below the middle, where its derivative vanishes. The single nonzero
/// Bernstein coefficient of (1-u²)³ on [-1,1] is 64 / binomial(6,3).
fn floor_with_crest(gap: f64, knot: bool) -> Brep {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let (lean, width, off) = (0.0005, 0.3, 0.0025);
    let d = 1.0 - off * off;
    let h = lean * width / (6.0 * off * d * d);
    let c = 19.0 - gap - h * d * d * d - lean * off * width;
    let side = |y| [c - lean * y, y];
    let mut s = Sheet::new(&[
        [-19., -19.],
        [19., -19.],
        [19., 19.],
        [-19., 19.],
        [5., -10.],
        [5., 10.],
        side(10.),
        side(width),
        side(-width),
        side(-10.),
    ]);
    let outer = s.ring(&[0, 1, 2, 3]);
    let poles = (-3..=3)
        .map(|i| {
            let [x, y] = side(width * f64::from(i) / 3.);
            [if i == 0 { x + 3.2 * h } else { x }, y, 0.]
        })
        .collect();
    let knots = KnotVector::new(6, [[0.; 7], [1.; 7]].concat()).unwrap();
    let mut curve = NurbsCurve::new(knots, poles, None).unwrap();
    if knot {
        curve = curve.insert_knot((1. - off) / 2. + 1e-8, 1).unwrap();
    }
    let [x, y, _] = curve
        .point((1. - off) / 2., scx_nurbs::Approach::Above)
        .unwrap();
    assert!((19. - x - gap).abs() < 1e-12 && (y + 0.00075).abs() < 1e-12);
    let crest = s.edge(Curve::Nurbs(curve.into()), 0., 1., 8, 7);
    let hole = vec![
        s.line(4, 5),
        s.line(5, 6),
        s.line(6, 7),
        (crest, Sense::Reversed),
        s.line(8, 9),
        s.line(9, 4),
    ];
    s.on(&[outer, hole])
}

fn full(b: &Brep) -> Findings {
    check(
        b,
        &mut scx_brep::op::PlainCx::new().cx(&Document::with_resolution(b.resolution())),
        Scope::Full,
    )
    .unwrap()
}

#[test]
fn a_circle_touches_the_outline_away_from_its_vertex_and_sample() {
    let mut s = square_and(&[[7., 8.]]);
    let outer = s.ring(&[0, 1, 2, 3]);
    let f = Frame::new(Point3::new(7., 5., 0.), Vec3::Z, Vec3::Y).unwrap();
    let arc = Circle::new(f, Length::from_mm(3.), Sense::Forward).unwrap();
    let hole = vec![(s.edge(Curve::Circle(arc), 0., TAU, 4, 4), Sense::Reversed)];
    let round = s.on(&[outer, hole]);
    assert_contact(&round, [0, 1], [1, 0]);
}

fn assert_contact(body: &Brep, loops: [usize; 2], uses: [usize; 2]) {
    let f = body.faces().next().unwrap();
    let edge = |lp, i| {
        f.loops()
            .nth(lp)
            .unwrap()
            .uses()
            .nth(i)
            .unwrap()
            .edge()
            .id()
    };
    let pair = [edge(loops[0], uses[0]), edge(loops[1], uses[1])];
    let found = full(body);
    assert!(!found.ran_short());
    assert!(
        found.undecided.contains(&Undecided::LoopContact {
            face: f.id(),
            loops,
            edges: pair,
            why: Why::Enclosure,
        }),
        "{found:?}"
    );
}

#[test]
fn the_full_check_sees_a_crest_touching_the_outline() {
    for (gap, knot) in [(0., false), (0., true), (0.999e-5, false)] {
        let b = floor_with_crest(gap, knot);
        assert_contact(&b, [0, 1], [1, 3]);
    }
    for (gap, knot) in [(1.001e-5, false), (1.001e-5, true), (0.1, false)] {
        let found = full(&floor_with_crest(gap, knot));
        assert!(found.is_proved(), "{gap}: {found:?}");
    }
}

#[test]
fn a_touch_between_two_holes_names_both_inner_loops() {
    // At (5, 5), away from the vertices and the two nesting samples.
    let mut s = square_and(&[[7., 3.], [7., 7.]]);
    let outer = s.ring(&[0, 1, 2, 3]);
    let a = s.hole(5., 3., 2., 4);
    let b = s.hole(5., 7., 2., 5);
    assert_contact(&s.on(&[outer, a, b]), [1, 2], [0, 0]);
}

#[test]
fn a_thin_annulus_still_has_two_clear_rims() {
    // All the way round, their boxes overlap but the circles stand just over a zone apart.
    let r = 5.0 - 1.001e-5;
    let mut s = Sheet::new(&[[5., 0.], [r, 0.]]);
    let c = Circle::new(Frame::WORLD, Length::from_mm(5.), Sense::Forward).unwrap();
    let outer = vec![(s.edge(Curve::Circle(c), 0., TAU, 0, 0), Sense::Forward)];
    let hole = s.hole(0., 0., r, 1);
    let found = full(&s.on(&[outer, hole]));
    // Shell facing can remain unchecked on a sheet this thin.
    assert!(found.is_clean(), "{found:?}");
}

#[test]
fn a_short_search_cannot_clear_a_crest() {
    let b = floor_with_crest(0., false);
    let doc = Document::default();
    // Enough to settle the crossings, but the pair runs out during separation.
    let settings = Settings::new().with_budget(2048);
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = check(&b, &mut cx, Scope::Full).unwrap();
    assert!(found.ran_short());
    assert!(
        found.undecided.iter().any(|u| matches!(
            u,
            Undecided::LoopContact {
                loops: [0, 1],
                why: Why::Exhausted,
                ..
            }
        )),
        "{found:?}"
    );
}

/// A rectangular hole `gap` from the right side of the square, all turned by `turn` and moved by `shift`.
fn slot_beside(gap: f64, turn: f64, shift: f64) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(turn);
    let at = |x: f64, y: f64| [shift + x * c - y * s, shift + x * s + y * c];
    let r = 10.0 - gap;
    let mut s = Sheet::new(&[
        at(0., 0.),
        at(10., 0.),
        at(10., 10.),
        at(0., 10.),
        at(4., 2.),
        at(4., 8.),
        at(r, 8.),
        at(r, 2.),
    ]);
    let outer = s.ring(&[0, 1, 2, 3]);
    let hole = s.ring(&[4, 5, 6, 7]);
    s.on(&[outer, hole])
}

/// A round hole of radius 3, `gap` from the right side of the square moved by `shift`, its seam up.
fn round_beside(gap: f64, shift: f64) -> Brep {
    let mut s = Sheet::new(&[
        [shift, shift],
        [shift + 10., shift],
        [shift + 10., shift + 10.],
        [shift, shift + 10.],
        [shift + 7. - gap, shift + 8.],
    ]);
    let outer = s.ring(&[0, 1, 2, 3]);
    let f = Frame::new(
        Point3::new(shift + 7. - gap, shift + 5., 0.),
        Vec3::Z,
        Vec3::Y,
    )
    .unwrap();
    let arc = Circle::new(f, Length::from_mm(3.), Sense::Forward).unwrap();
    let hole = vec![(s.edge(Curve::Circle(arc), 0., TAU, 4, 4), Sense::Reversed)];
    s.on(&[outer, hole])
}

/// Two rims about one centre, as circles or as the splines they are.
fn annulus(big: f64, gap: f64, splines: bool) -> Brep {
    let small = big - gap;
    let mut s = Sheet::new(&[[big, 0.], [small, 0.]]);
    let mut rim = |r: f64, v: usize| {
        let c =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap());
        if splines {
            let n = c.nurbs_over(Extent1d::new(0., TAU).unwrap()).unwrap();
            let d = n.domain();
            s.edge(Curve::Nurbs(n.into()), d.min(), d.max(), v, v)
        } else {
            s.edge(c, 0., TAU, v, v)
        }
    };
    let (a, b) = (rim(big, 0), rim(small, 1));
    s.on(&[vec![(a, Sense::Forward)], vec![(b, Sense::Reversed)]])
}

/// Two loops exactly a resolution apart are two, as a wall that thick is a wall, wherever the face lies
/// and however the gap runs in it: in doubles it is a rounding over or under. A hair nearer is a doubt.
#[test]
fn a_gap_of_exactly_the_resolution_is_a_gap() {
    for (gap, clear) in [
        (0.999e-5, false),
        (1e-5, true),
        (1.001e-5, true),
        (1e-3, true),
    ] {
        let mut all = Vec::new();
        for shift in [0., 100., 3000.] {
            for turn in [0., 0.6131, 2.] {
                all.push((
                    format!("slot {turn} {shift}"),
                    slot_beside(gap, turn, shift),
                ));
            }
            all.push((format!("round {shift}"), round_beside(gap, shift)));
        }
        for big in [5., 40., 300.] {
            all.push((format!("rims {big}"), annulus(big, gap, false)));
        }
        for (name, b) in all {
            let found = full(&b);
            assert_eq!(found.is_clean(), clear, "{name}, {gap}: {found:?}");
            assert!(!found.ran_short(), "{name}, {gap}");
        }
    }
}

/// Rims written as splines are the circles they run along. Cut into pieces, the two rims 1e-4 apart
/// were more pairs than are tried, and stayed open.
#[test]
fn two_spline_rims_are_as_clear_as_two_circles() {
    for (big, gap) in [(5., 1e-4), (40., 1e-4), (300., 1e-3), (40., 1e-2)] {
        for splines in [false, true] {
            let found = full(&annulus(big, gap, splines));
            assert!(found.is_clean(), "{big} {gap} {splines}: {found:?}");
        }
    }
}

/// One rim round another, `curves` the outer and the inner, each whole from 0 to a turn or as the spline it is;
/// `turned` gives the inner one the lower edge id.
fn ring_of(curves: [Curve; 2], splines: bool, turned: bool) -> Brep {
    let curves = curves.map(|c| {
        if splines {
            let n = c.nurbs_over(Extent1d::new(0., TAU).unwrap()).unwrap();
            let d = n.domain();
            (Curve::Nurbs(n.into()), [d.min(), d.max()])
        } else {
            (c, [0., TAU])
        }
    });
    let at = curves.each_ref().map(|(c, [lo, _])| c.point(*lo));
    let mut s = Sheet::new(&at.map(|p| [p.x, p.y]));
    let mut uses = [None; 2];
    for i in if turned { [1, 0] } else { [0, 1] } {
        let (c, [lo, hi]) = curves[i].clone();
        uses[i] = Some(s.edge(c, lo, hi, i, i));
    }
    let [a, b] = uses.map(Option::unwrap);
    s.on(&[vec![(a, Sense::Forward)], vec![(b, Sense::Reversed)]])
}

fn ellipse(x: f64, long: f64, wide: f64) -> Curve {
    let f = Frame::new(Point3::new(x, 0., 0.), Vec3::Z, Vec3::new(0.8, 0.6, 0.)).unwrap();
    let [a, b] = [long, wide].map(Length::from_mm);
    Curve::Ellipse(Ellipse::new(f, a, b, Sense::Forward).unwrap())
}

/// The rim of a round wall that leans 7e-6 rad, or 5e-4, beside a true circle: an ellipse a hair off round, clear of
/// the circle it stands off, and open where it does not. It is 3.8e-7 narrower one way at most, so the gap is that
/// much more in places.
#[test]
fn a_leaning_rim_beside_a_circle_is_read_as_round() {
    for lean in [7e-6_f64, 5e-4] {
        for (off, gap, clear) in [
            (0., 1.001e-5, true),
            (0., 0.9e-5, false),
            (7e-5, 2e-5, true),
            (7e-5, 0.9e-5, false),
            (0., 1e-3, true),
        ] {
            let c = Circle::new(Frame::WORLD, Length::from_mm(3.), Sense::Forward).unwrap();
            let long = 3. - gap - off;
            let inner = ellipse(off, long, long * scx_num::fmath::cos(lean));
            // Two splines this near are open in the crossing test, whatever their distance.
            let kinds: &[bool] = if gap == 1.001e-5 {
                &[false]
            } else {
                &[false, true]
            };
            for &splines in kinds {
                for turned in [false, true] {
                    let found = full(&ring_of([Curve::Circle(c), inner.clone()], splines, turned));
                    let tag = format!("{lean} {off} {gap} {splines} {turned}");
                    assert_eq!(found.is_clean(), clear, "{tag}: {found:?}");
                    assert!(!found.ran_short(), "{tag}");
                }
            }
        }
    }
}

/// Two rims that are no circles, near each other all the way round, are two: the proof takes a stretch of them at a
/// time, as the pieces it would need for the whole are more than one proof reads.
#[test]
fn two_long_rims_near_each_other_are_two() {
    for (r, gap) in [(40., 1e-4), (300., 1e-3), (2000., 1e-2)] {
        for splines in [false, true] {
            for turned in [false, true] {
                let pair = [ellipse(0., r, 0.5 * r), ellipse(0., r - gap, 0.5 * r - gap)];
                let found = full(&ring_of(pair, splines, turned));
                let tag = format!("{r} {gap} {splines} {turned}");
                assert!(found.is_clean(), "{tag}: {found:?}");
                assert!(!found.ran_short(), "{tag}");
            }
        }
    }
}

/// Two pointed holes tip to tip, `gap` between the tips, turned by `turn` and moved by `shift`.
fn tip_to_tip(gap: f64, turn: f64, shift: f64, swap: bool) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(turn);
    let at = |x: f64, y: f64| [shift + x * c - y * s, shift + x * s + y * c];
    let mut pts = vec![at(-10., -10.), at(10., -10.), at(10., 10.), at(-10., 10.)];
    let h = 0.5 * gap;
    pts.extend([at(-h, 0.), at(-5., -2.), at(-7., 0.), at(-5., 2.)]);
    pts.extend([at(h, 0.), at(5., 2.), at(7., 0.), at(5., -2.)]);
    let mut s = Sheet::new(&pts);
    let outer = s.ring(&[0, 1, 2, 3]);
    let [a, b] = if swap { [8, 4] } else { [4, 8] };
    let holes = [a, b].map(|i| s.ring(&[i, i + 1, i + 2, i + 3]));
    let [a, b] = holes;
    s.on(&[outer, a, b])
}

/// Two corners exactly a resolution apart are two, whichever way the gap between them runs.
#[test]
fn two_tips_exactly_the_resolution_apart_are_two() {
    for (gap, clear) in [(0.999e-5, false), (1e-5, true), (1.001e-5, true)] {
        for shift in [0., 100., 3000.] {
            for turn in [0., 0.3, 0.6131, 0.785, 2.] {
                for swap in [false, true] {
                    let found = full(&tip_to_tip(gap, turn, shift, swap));
                    let tag = format!("{gap} {shift} {turn} {swap}");
                    assert_eq!(found.is_clean(), clear, "{tag}: {found:?}");
                    assert!(!found.ran_short(), "{tag}");
                }
            }
        }
    }
}

/// A budget that ends while two rims are compared is told as such, and never as two loops that may touch.
#[test]
fn a_short_budget_is_no_doubt_of_two_rims() {
    let long = [ellipse(0., 40., 20.), ellipse(0., 40. - 1e-4, 20. - 1e-4)];
    for b in [
        annulus(5., 1e-5, false),
        annulus(5., 1e-4, true),
        ring_of(long, false, false),
        nested(near_rims(3., 1e-5)[7].1, [0.; 2], [false; 2], false),
    ] {
        let whole = full(&b).spent.work;
        for limit in (1..40).map(|i| whole * i / 20) {
            let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
            let (mut scratch, stop) = (Scratch::default(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match check(&b, &mut cx, Scope::Full) {
                Ok(found) => assert!(
                    found.is_clean() || found.ran_short(),
                    "{limit} of {whole}: {found:?}"
                ),
                Err(e) => assert!(matches!(e, CheckError::Exhausted { .. }), "{e:?}"),
            }
        }
    }
}

/// Two whole rims, a circle or an ellipse each, by centre, turn and semi-axes.
#[derive(Clone, Copy, Debug)]
struct Rim {
    at: [f64; 2],
    turn: f64,
    semi: [f64; 2],
}

impl Rim {
    fn round(r: f64) -> Self {
        Self::oval(r, r)
    }

    fn oval(a: f64, b: f64) -> Self {
        Self {
            at: [0.; 2],
            turn: 0.,
            semi: [a, b],
        }
    }

    fn curve(self) -> Curve {
        let (s, c) = scx_num::fmath::sin_cos(self.turn);
        let at = Point3::new(self.at[0], self.at[1], 0.);
        let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.)).unwrap();
        let [a, b] = self.semi.map(Length::from_mm);
        if self.semi[0] == self.semi[1] {
            Curve::Circle(Circle::new(f, a, Sense::Forward).unwrap())
        } else {
            Curve::Ellipse(Ellipse::new(f, a, b, Sense::Forward).unwrap())
        }
    }
}

/// The least distance from the rim `b` inside the rim `a` to `a`: over every direction, how much farther `a` reaches.
/// Directions a thousandth of a turn apart and then, about the least, by thirds.
fn least_gap(a: Rim, b: Rim) -> f64 {
    let d = [b.at[0] - a.at[0], b.at[1] - a.at[1]];
    let f = |t: f64| {
        let (s, c) = scx_num::fmath::sin_cos(t);
        let [[ca, sa], [cb, sb]] = [a, b].map(|r| {
            let (s, c) = scx_num::fmath::sin_cos(t - r.turn);
            [r.semi[0] * c, r.semi[1] * s]
        });
        // The difference of the squares without the squares.
        let apart = (ca - cb) * (ca + cb) + (sa - sb) * (sa + sb);
        let reach = (ca * ca + sa * sa).sqrt() + (cb * cb + sb * sb).sqrt();
        apart / reach - d[0] * c - d[1] * s
    };
    let step = TAU / 1000.;
    let at = (0..1000)
        .map(|k| step * f64::from(k))
        .min_by(|x, y| f(*x).total_cmp(&f(*y)))
        .unwrap();
    let (mut lo, mut hi) = (at - step, at + step);
    for _ in 0..80 {
        let (p, q) = (lo + (hi - lo) / 3., hi - (hi - lo) / 3.);
        if f(p) < f(q) { hi = q } else { lo = p }
    }
    f(at).min(f(lo.midpoint(hi)))
}

/// One rim round another, each from its own seam, as curves or as the splines they are.
fn nested(rims: [Rim; 2], seams: [f64; 2], splines: [bool; 2], turned: bool) -> Brep {
    let curves = [0, 1].map(|i| {
        let (c, lo) = (rims[i].curve(), seams[i]);
        if splines[i] {
            let n = c.nurbs_over(Extent1d::new(lo, lo + TAU).unwrap()).unwrap();
            let d = n.domain();
            (Curve::Nurbs(n.into()), [d.min(), d.max()])
        } else {
            (c, [lo, lo + TAU])
        }
    });
    let at = curves.each_ref().map(|(c, [lo, _])| c.point(*lo));
    let mut s = Sheet::new(&at.map(|p| [p.x, p.y]));
    let mut uses = [None; 2];
    for i in if turned { [1, 0] } else { [0, 1] } {
        let (c, [lo, hi]) = curves[i].clone();
        uses[i] = Some(s.edge(c, lo, hi, i, i));
    }
    let [a, b] = uses.map(Option::unwrap);
    s.on(&[vec![(a, Sense::Forward)], vec![(b, Sense::Reversed)]])
}

/// The pairs of rims of radius about `r` whose gap is about `g`, by kind.
fn near_rims(r: f64, g: f64) -> Vec<(&'static str, [Rim; 2])> {
    let (w, q) = (0.8 * r, r - g);
    let mut out = vec![
        ("circles", [Rim::round(r), Rim::round(q)]),
        ("circle, oval 8e-7", [Rim::round(r), Rim::oval(q, q - 8e-7)]),
        (
            "circle, oval 1.3e-6",
            [Rim::round(r), Rim::oval(q, q - 1.3e-6)],
        ),
        ("circle, oval 1e-4", [Rim::round(r), Rim::oval(q, q - 1e-4)]),
        ("circle, oval 0.7", [Rim::round(r), Rim::oval(q, 0.7 * q)]),
        (
            "oval 1.3e-6, circle",
            [Rim::oval(r + 1.3e-6, r), Rim::round(q)],
        ),
        ("oval 1.4, circle", [Rim::oval(1.4 * r, r), Rim::round(q)]),
        (
            "similar ovals",
            [Rim::oval(r, w), Rim::oval(r - 1.25 * g, w - g)],
        ),
        (
            "drawn-in ovals",
            [Rim::oval(r, w), Rim::oval(r - 1.02 * g, w - 1.02 * g)],
        ),
        (
            "long ovals",
            [Rim::oval(r, 0.2 * r), Rim::oval(r - 5. * g, 0.2 * r - g)],
        ),
    ];
    let mut lean = out[7];
    lean.0 = "ovals turned 1e-7";
    lean.1[1].turn = 1e-7;
    out.push(lean);
    out
}

/// Rims near each other all the way round are two from exactly the resolution on, and a doubt nearer, whatever they
/// are, wherever their seams lie and however little their centres are off. The gap is worked out on its own.
#[test]
fn near_rims_are_two_from_the_resolution_on() {
    let mut counts = [0; 2];
    for r in [0.1, 3., 300.] {
        for g in [9.9e-6, 1e-5, 1.001e-5, 1.01e-5] {
            for (kind, pair) in near_rims(r, g) {
                for off in [[0., 0.], [9.95e-13, 0.], [6e-8, 8e-8]] {
                    for seams in [[0., 0.], [0.25 * TAU, 0.6131]] {
                        for turned in [false, true] {
                            let mut rims = pair;
                            rims[1].at = off;
                            let truth = least_gap(rims[0], rims[1]);
                            let clear = truth >= 1e-5 - 32. * f64::EPSILON * r;
                            let found = full(&nested(rims, seams, [false; 2], turned));
                            let tag =
                                format!("{kind} {r} {g} {off:?} {seams:?} {turned}: {truth:e}");
                            assert!(!found.ran_short(), "{tag}");
                            // The crossing test leaves some of radius 300 open.
                            let crossing =
                                |u: &Undecided| matches!(u, Undecided::LoopsCross { .. });
                            if r == 300. && found.undecided.iter().any(crossing) {
                                continue;
                            }
                            assert_eq!(found.is_clean(), clear, "{tag}: {found:?}");
                            counts[usize::from(clear)] += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(counts.iter().all(|n| *n > 200), "{counts:?}");
}

/// Two circles whose centres are off by less than 1e-12 are nearest on the line through those, not at their seams:
/// 2.5e-13 over the resolution less the offset there.
#[test]
fn rims_a_hair_off_one_centre_are_asked_where_they_are_nearest() {
    for r in [0.001, 0.01, 0.1] {
        for (off, clear) in [
            (0., true),
            (1e-13, true),
            (5e-13, false),
            (9.95e-13, false),
            (1.005e-12, false),
        ] {
            for seam in [0., 0.25 * TAU, 4.] {
                for turned in [false, true] {
                    let mut rims = [Rim::round(r), Rim::round(r - (1e-5 + 2.5e-13))];
                    rims[1].at = [off, 0.];
                    let found = full(&nested(rims, [seam; 2], [false; 2], turned));
                    assert_eq!(
                        found.is_clean(),
                        clear,
                        "{r} {off} {seam} {turned}: {found:?}"
                    );
                }
            }
        }
    }
}

/// Rims written as splines are told apart as what they are, one of the two or both. Where the crossing test leaves two
/// this near open, as it does for most, nothing is said of them here.
#[test]
fn spline_rims_are_as_clear_as_what_they_are() {
    let mut wrong = Vec::new();
    for g in [9.9e-6, 1e-5, 1.001e-5] {
        for (kind, rims) in near_rims(3., g) {
            let near = least_gap(rims[0], rims[1]) < 1e-5 - 32. * f64::EPSILON * 3.;
            for splines in [[true, false], [false, true], [true, true]] {
                for (seams, turned) in [([0.; 2], false), ([0.25 * TAU, 0.6131], true)] {
                    let found = full(&nested(rims, seams, splines, turned));
                    let (mut ours, mut other) = (false, false);
                    for u in &found.undecided {
                        let contact = matches!(u, Undecided::LoopContact { .. });
                        ours |= contact;
                        other |= !contact;
                    }
                    let tag = format!("{kind} {g} {splines:?} {turned}: {found:?}");
                    if !if near {
                        ours || other || !found.list.is_empty()
                    } else {
                        !ours
                    } {
                        wrong.push(tag.clone());
                    }
                    assert!(!found.ran_short(), "{tag}");
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}: {wrong:#?}", wrong.len());
}

/// An arc of an ellipse about its parameter `mid`, `half` to either side.
#[derive(Clone, Copy, Debug)]
struct Arc {
    rim: Rim,
    mid: f64,
    half: f64,
}

impl Arc {
    /// The place at the part `k` of the arc, from its start at 0 to its end at 1.
    fn at(self, k: f64) -> [f64; 2] {
        let (s, c) = scx_num::fmath::sin_cos(self.mid + self.half * (2. * k - 1.));
        let (x, y) = (self.rim.semi[0] * c, self.rim.semi[1] * s);
        let (s, c) = scx_num::fmath::sin_cos(self.rim.turn);
        [
            self.rim.at[0] + x * c - y * s,
            self.rim.at[1] + x * s + y * c,
        ]
    }

    /// The same arc with the flat turned about the origin and then moved along x.
    fn moved(mut self, turn: f64, shift: f64) -> Self {
        let (s, c) = scx_num::fmath::sin_cos(turn);
        let [x, y] = self.rim.at;
        self.rim.at = [shift + x * c - y * s, x * s + y * c];
        self.rim.turn += turn;
        self
    }
}

/// The part of 0 to 1 at which `f` is least, and its value there: a thousand samples and then thirds.
fn least(f: impl Fn(f64) -> f64, samples: u32) -> (f64, f64) {
    let step = 1. / f64::from(samples);
    let k = (0..=samples)
        .map(|k| step * f64::from(k))
        .min_by(|x, y| f(*x).total_cmp(&f(*y)))
        .unwrap();
    let (mut lo, mut hi) = ((k - step).max(0.), (k + step).min(1.));
    for _ in 0..60 {
        let (p, q) = (lo + (hi - lo) / 3., hi - (hi - lo) / 3.);
        if f(p) < f(q) { hi = q } else { lo = p }
    }
    [lo, hi, k, lo.midpoint(hi)]
        .map(|k| (k, f(k)))
        .into_iter()
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .unwrap()
}

/// The distance between two arcs, by samples of the one and the foot of each on the other.
fn arcs_gap(a: Arc, b: Arc) -> f64 {
    let off = |k: f64| {
        let p = b.at(k);
        let far = |j: f64| {
            let q = a.at(j);
            let (x, y) = (p[0] - q[0], p[1] - q[1]);
            (x * x + y * y).sqrt()
        };
        least(far, 20).1
    };
    least(off, 200).1
}

/// Pairs of arcs of sizes about `r` whose gap is about `g`, whose whole ellipses cross elsewhere: the first bounds
/// the face from above, the second is the top of a hole below it.
fn near_arcs(r: f64, g: f64) -> Vec<(&'static str, [Arc; 2])> {
    let top = |x: f64, y: f64, semi: [f64; 2], half: f64| Arc {
        rim: Rim {
            at: [x, y],
            turn: 0.,
            semi,
        },
        mid: 0.25 * TAU,
        half,
    };
    let over = top(0., 0., [3. * r, 2. * r], 0.6);
    let tip = top(0., -2. * r - g, [1.5 * r, 4. * r], 0.5);
    let mut bump = top(0., 4. * r, [3. * r, 2. * r], 0.6);
    bump.mid = 0.75 * TAU;
    vec![
        // One sharper than the other, tip under tip.
        ("tip inside", [over, tip]),
        (
            "tip inside a circle",
            [
                top(0., 0., [3. * r; 2], 0.6),
                top(0., -r - g, [1.5 * r, 4. * r], 0.5),
            ],
        ),
        // Bulging towards each other.
        ("tips facing", [bump, tip]),
        ("circle facing", [bump, top(0., r - g, [r; 2], 0.5)]),
        // The same arc moved down: nearest at the hole's two corners.
        ("moved", [over, top(0., -g, [3. * r, 2. * r], 0.3)]),
        // The gap is the same all along to a part in ten of itself, and least at the top.
        (
            "level",
            [over, top(0., -2. * g, [3. * r + 0.4 * g, 2. * r + g], 0.3)],
        ),
    ]
}

/// A face under the first arc with a hole under the second.
fn under(arcs: [Arc; 2], r: f64, place: (f64, f64), splines: [bool; 2], turned: bool) -> Brep {
    let (turn, shift) = place;
    let (s, c) = scx_num::fmath::sin_cos(turn);
    let low = [arcs[0].at(0.)[0], arcs[0].at(1.)[0]].map(|x| {
        let y = -5. * r;
        [shift + x * c - y * s, x * s + y * c]
    });
    let arcs = arcs.map(|a| a.moved(turn, shift));
    let curves = [0, 1].map(|i| {
        let (c, a) = (arcs[i].rim.curve(), arcs[i]);
        let (lo, hi) = (a.mid - a.half, a.mid + a.half);
        if splines[i] {
            let n = c.nurbs_over(Extent1d::new(lo, hi).unwrap()).unwrap();
            let d = n.domain();
            (Curve::Nurbs(n.into()), d.min(), d.max())
        } else {
            (c, lo, hi)
        }
    });
    let end = |i: usize, hi: bool| {
        let p = curves[i]
            .0
            .point(if hi { curves[i].2 } else { curves[i].1 });
        [p.x, p.y]
    };
    let mut s = Sheet::new(&[
        low[0],
        low[1],
        end(0, false),
        end(0, true),
        end(1, false),
        end(1, true),
    ]);
    // The one bulging down runs from left to right, so its start is over the left corner.
    let sense = if arcs[0].mid > 0.5 * TAU {
        Sense::Reversed
    } else {
        Sense::Forward
    };
    let order = if turned { [1, 0] } else { [0, 1] };
    let mut uses = [None; 2];
    for i in order {
        let (c, lo, hi) = curves[i].clone();
        uses[i] = Some(s.edge(c, lo, hi, 2 + 2 * i, 3 + 2 * i));
    }
    let [a, b] = uses.map(Option::unwrap);
    let outer = if sense == Sense::Forward {
        // Over the top from right to left, down the left side and back.
        vec![(a, sense), s.line(3, 1), s.line(1, 0), s.line(0, 2)]
    } else {
        vec![(a, sense), s.line(2, 0), s.line(0, 1), s.line(1, 3)]
    };
    let hole = vec![(b, Sense::Reversed), s.line(4, 5)];
    s.on(&[outer, hole])
}

/// Two arcs whose whole ellipses cross elsewhere, as curves and as splines, are never clean nearer than the
/// resolution and are from a thousandth over it, whichever is made first. At radius 200 to 300 the longest of them,
/// the same gap all along, are told from a hundredth over it.
#[test]
fn near_arcs_of_crossing_ellipses_are_told_apart() {
    let mut counts = [0; 2];
    for (r, over) in [(0.05, 1.001e-5), (1., 1.001e-5), (100., 1.01e-5)] {
        for g in [9.9e-6, 9.99e-6, over, 1e-4] {
            for (kind, arcs) in near_arcs(r, g) {
                let truth = arcs_gap(arcs[0], arcs[1]);
                let near = truth < 1e-5;
                for splines in [[false; 2], [true, false], [true; 2]] {
                    for turned in [false, true] {
                        let found = full(&under(arcs, r, (0.6131, 0.), splines, turned));
                        let tag =
                            format!("{kind} {r} {g} {splines:?} {turned} {truth:e}: {found:?}");
                        assert!(!found.ran_short(), "{tag}");
                        // The crossing test leaves long splines this near open.
                        let crossing = |u: &Undecided| matches!(u, Undecided::LoopsCross { .. });
                        if splines[0] && found.undecided.iter().any(crossing) {
                            continue;
                        }
                        assert_eq!(found.is_clean(), !near, "{tag}");
                        counts[usize::from(near)] += 1;
                    }
                }
            }
        }
    }
    assert!(counts.iter().all(|n| *n > 100), "{counts:?}");
}
