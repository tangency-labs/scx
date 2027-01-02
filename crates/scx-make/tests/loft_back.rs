// Written for solidcorex. Apache-2.0.
//! Lofts whose sections go back on themselves: at the first step, so that the loft runs the other
//! way over most of its length, or later. The sections of the second kind are those of eight
//! lofts in solidcore's conformance suite, which solidcore builds too (PF964).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope, Undecided, check};
use scx_curve::{Circle, Curve};
use scx_make::loft::{
    Crossed, End, Guides, Leave, Loft, LoftEnd, LoftError, LoftRefusal, LoftRules, RailNode,
    Section, Wire, loft, loft_capped, loft_guided,
};
use scx_make::{MakeError, PatchSide};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_planar::Segment;
use scx_surface::Surface;

fn made(sections: &[Section], how: &Loft) -> Brep {
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    loft(sections, how, &mut plain.cx(&doc)).unwrap().body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn near(got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-9 * want.abs(), "{got} vs {want}");
}

/// What the full check finds: none of it undecided.
fn found(b: &Brep) -> Vec<Finding> {
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    let f = check(b, &mut plain.cx(&doc), Scope::Full).unwrap();
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    f.list
}

/// Its wall comes back through the inside of the section at `end`.
const fn back_through(end: End) -> MakeError {
    MakeError::Loft(LoftError::Refused(LoftRefusal::BackThroughEnd { end }))
}

/// A dish: circles whose radius and sideways shift grow evenly while the height falls from 0 to
/// -1 and rises to 1, as (height, shift, radius). The second step is twice the first for every
/// control point, so the sections are at v = 0, 1/3 and 1 whatever the chords are. Through them
/// r = 1 + 6v, the shift is 0.9v and z = 6v² - 5v, and every plane z = const meets the wall in
/// circles inside each other: the shift grows slower than the radius.
const DISH: [(f64, f64, f64); 3] = [(0.0, 0.0, 1.0), (-1.0, 0.3, 3.0), (1.0, 0.9, 7.0)];

/// π ∫ r² z' dv = π ∫ (1 + 6v)² (12v - 5) dv over [0, 1]. The shift moves each circle in its plane.
const DISH_VOLUME: f64 = 67.0 * PI;

fn flat(z: f64, up: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, up),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The dish's sections as whole circles, on planes facing `up`.
fn dish(up: f64) -> Vec<Section> {
    let one = |&(z, x, r): &(f64, f64, f64)| {
        let c = Segment::circle(Point2::new(x, 0.0), r, Sense::Forward);
        Section::new(flat(z, up), vec![c])
    };
    DISH.iter().map(one).collect()
}

/// The dish's sections in four quarters, with or without saying that they are one curve.
fn quartered(one_curve: bool) -> Vec<Section> {
    let one = |&(z, x, r): &(f64, f64, f64)| {
        let p = |k: i32| {
            let (sin, cos) = [(0.0, 1.0), (1.0, 0.0), (0.0, -1.0), (-1.0, 0.0)][k as usize % 4];
            Point2::new(x + r * cos, r * sin)
        };
        let quarter = |k| Segment::arc(Point2::new(x, 0.0), p(k), p(k + 1), Sense::Forward);
        let s = Section::new(flat(z, 1.0), (0..4).map(quarter).collect::<Vec<_>>());
        if one_curve {
            s.with_joins(vec![false, true, true, true])
        } else {
            s
        }
    };
    DISH.iter().map(one).collect()
}

/// The first step goes down and the loft goes up, so it is made the other way round, and encloses
/// what the integral says. Drawn from its other end its first step goes the loft's way.
#[test]
fn a_dish_is_made_from_the_bottom_of_its_hollow() {
    let mut other_end = dish(1.0);
    other_end.reverse();
    for (sections, back) in [(dish(1.0), true), (dish(-1.0), true), (other_end, false)] {
        let b = made(&sections, &Loft::new(LoftRules::as_saved()));
        assert_eq!(b.faces().count(), 3);
        near(vol(&b), DISH_VOLUME);
        assert!(found(&b).is_empty());
        // Made the other way round is scx's own retry: the returned body owes it (PF5491).
        let retried = Basis::Sampled {
            owed: Owed::ScxRetry,
        };
        assert_eq!(b.noted().contains(&retried), back, "{:?}", b.noted());
    }
}

#[test]
fn a_dish_of_runs_is_made_the_same_way() {
    let b = made(&quartered(true), &Loft::new(LoftRules::as_saved()));
    assert_eq!(b.faces().count(), 3);
    near(vol(&b), DISH_VOLUME);
    assert!(found(&b).is_empty());
    let b = made(&quartered(false), &Loft::new(LoftRules::as_saved()));
    assert_eq!(b.faces().count(), 6);
    near(vol(&b), DISH_VOLUME);
}

/// A square end is turned toward its neighbour, whichever way round the loft is made.
#[test]
fn a_dish_with_square_ends_is_the_same_from_either_end() {
    let square = LoftEnd::Square {
        weight: 1.0,
        order: 1,
    };
    let how = Loft::new(LoftRules::as_saved()).with_ends(square, square);
    let mut other_end = dish(1.0);
    other_end.reverse();
    near(vol(&made(&dish(1.0), &how)), vol(&made(&other_end, &how)));
}

/// A drafted end leans outward on its way into the loft, whichever way round the loft is made.
#[test]
fn a_dish_with_drafted_ends_is_the_same_from_either_end() {
    let drafted = |degrees: f64| LoftEnd::Drafted {
        angle: degrees.to_radians(),
        weight: 1.0,
        order: 1,
    };
    let mut other_end = dish(1.0);
    other_end.reverse();
    let here = Loft::new(LoftRules::as_saved()).with_ends(drafted(20.0), drafted(-15.0));
    let there = Loft::new(LoftRules::as_saved()).with_ends(drafted(-15.0), drafted(20.0));
    near(
        vol(&made(&dish(1.0), &here)),
        vol(&made(&other_end, &there)),
    );
}

/// The dish's heights and half sides (or radii).
const LEFT_THREE: [(f64, f64); 3] = [(0.0, 1.0), (-1.0, 3.0), (1.0, 7.0)];
/// A dish through four sections, its first step down and the others up.
const LEFT_FOUR: [(f64, f64); 4] = [(0.0, 1.0), (-1.0, 3.0), (1.5, 5.5), (6.0, 8.0)];

/// The leaves tried on a dish, (degrees, strength) at its first and last section: none, the first
/// alone, the last alone, both, both with strengths of their own, strengths alone.
const LEAVES: [[(f64, f64); 2]; 7] = [
    [(0.0, 1.0), (0.0, 1.0)],
    [(20.0, 1.0), (0.0, 1.0)],
    [(0.0, 1.0), (20.0, 1.0)],
    [(20.0, 1.0), (-15.0, 1.0)],
    [(-10.0, 1.5), (15.0, 0.8)],
    [(20.0, 1.5), (20.0, 1.5)],
    STRENGTHS,
];
const STRENGTHS: [(f64, f64); 2] = [(0.0, 1.5), (0.0, 0.7)];

fn leaves([start, end]: [(f64, f64); 2]) -> Loft {
    let end_of = |(degrees, strength): (f64, f64)| {
        LoftEnd::Leave(Leave {
            angle: degrees.to_radians(),
            strength,
        })
    };
    Loft::new(LoftRules::as_saved()).with_ends(end_of(start), end_of(end))
}

/// Squares of these half sides at these heights, each side a line, or the same line as a cubic
/// with its controls at its thirds.
fn squares(dish: &[(f64, f64)], up: f64, cubic: bool) -> Vec<Section> {
    let side = |a: Point2, b: Point2| {
        if !cubic {
            return Segment::line(a, b);
        }
        let at = |t: f64| Point2::new(a.x + t * (b.x - a.x), a.y + t * (b.y - a.y));
        Segment::Cubic {
            start: a,
            c1: at(1.0 / 3.0),
            c2: at(2.0 / 3.0),
            end: b,
        }
    };
    let one = |&(z, a): &(f64, f64)| {
        let p = [(-a, -a), (a, -a), (a, a), (-a, a)].map(|(x, y)| Point2::new(x, y));
        let sides = (0..4).map(|j| side(p[j], p[(j + 1) % 4])).collect();
        Section::new(flat(z, up), sides)
    };
    dish.iter().map(one).collect()
}

/// `x` with `rows x = right`, by elimination with row exchanges.
fn solved(mut rows: Vec<Vec<f64>>, right: &[f64]) -> Vec<f64> {
    let n = right.len();
    for (row, r) in rows.iter_mut().zip(right) {
        row.push(*r);
    }
    for i in 0..n {
        let best = (i..n)
            .max_by(|&a, &b| rows[a][i].abs().total_cmp(&rows[b][i].abs()))
            .unwrap();
        rows.swap(i, best);
        let pivot = rows[i].clone();
        for (_, row) in rows.iter_mut().enumerate().filter(|(j, _)| *j != i) {
            let f = row[i] / pivot[i];
            for (x, y) in row.iter_mut().zip(&pivot) {
                *x -= f * y;
            }
        }
    }
    (0..n).map(|i| rows[i][n] / rows[i][i]).collect()
}

/// The derivative at `t` of the polynomial through the values `f` at `v`.
fn slope(v: &[f64], f: &[f64], t: f64) -> f64 {
    let n = v.len();
    let rows = v
        .iter()
        .map(|x| (0..n).map(|i| fmath::powi(*x, i as i32)).collect())
        .collect();
    let c = solved(rows, f);
    (1..n)
        .map(|i| i as f64 * c[i] * fmath::powi(t, i as i32 - 1))
        .sum()
}

/// `1, t, t^2, t^3` and `(t - k)^3` past each of `knots`, or their derivatives.
fn basis(knots: &[f64], t: f64, derivative: bool) -> Vec<f64> {
    let past = |k: &f64| (t - k).max(0.0);
    if derivative {
        let cut = knots.iter().map(|k| 3.0 * past(k) * past(k));
        [0.0, 1.0, 2.0 * t, 3.0 * t * t]
            .into_iter()
            .chain(cut)
            .collect()
    } else {
        let cut = knots.iter().map(|k| past(k) * past(k) * past(k));
        [1.0, t, t * t, t * t * t].into_iter().chain(cut).collect()
    }
}

/// `∫ r^2 z' dv` over the dish left by `ends`, apart from the kernel: a square's volume is 4 times
/// it, a circle's `π` times.
///
/// The free height and size are the polynomials through the sections at their chord lengths. An
/// end's derivative of them into the loft, `H > 0` along the plane's normal on the side it goes
/// to and `α` outward, turns to `H cos a - α sin a` and `α cos a + H sin a` and is scaled by the
/// strength. The left ones are the cubic splines through the sections with those derivatives, their
/// interior knots the means of three parameters in a row. `across` is a step's length for a unit of
/// size (`√2` at a square's corner; the three-section dish has the same parameters for any).
fn left_integral(dish: &[(f64, f64)], across: f64, ends: [(f64, f64); 2]) -> f64 {
    let (z, r): (Vec<f64>, Vec<f64>) = dish.iter().copied().unzip();
    let mut v = vec![0.0];
    for w in dish.windows(2) {
        let step = fmath::hypot(across * (w[1].1 - w[0].1), w[1].0 - w[0].0);
        v.push(v.last().unwrap() + step);
    }
    let whole = *v.last().unwrap();
    for t in &mut v {
        *t /= whole;
    }
    let [first, last] = [(0.0, 1.0), (1.0, -1.0)].map(|(t, into)| {
        let (degrees, strength) = ends[usize::from(t > 0.0)];
        let (sin, cos) = fmath::sin_cos(degrees.to_radians());
        let (dz, dr) = (into * slope(&v, &z, t), into * slope(&v, &r, t));
        let (side, h) = (dz.signum(), dz.abs());
        let k = into * strength;
        (k * side * (h * cos - dr * sin), k * (dr * cos + h * sin))
    });
    let knots: Vec<f64> = v.windows(3).map(|w| w.iter().sum::<f64>() / 3.0).collect();
    let spline = |f: &[f64], d0: f64, d1: f64| {
        let mut rows: Vec<Vec<f64>> = v.iter().map(|&t| basis(&knots, t, false)).collect();
        rows.extend([basis(&knots, 0.0, true), basis(&knots, 1.0, true)]);
        solved(rows, &[f, &[d0, d1]].concat())
    };
    let (z, r) = (spline(&z, first.0, last.0), spline(&r, first.1, last.1));
    let dot = |c: &[f64], b: Vec<f64>| -> f64 { c.iter().zip(b).map(|(c, b)| c * b).sum() };
    // Five Gauss points: exact to degree 9, and a piece has degree 8.
    let (q, w) = (2.0 * (10.0_f64 / 7.0).sqrt(), 13.0 * 70.0_f64.sqrt());
    let (near, far) = ((5.0 - q).sqrt() / 3.0, (5.0 + q).sqrt() / 3.0);
    let (wn, wf) = ((322.0 + w) / 900.0, (322.0 - w) / 900.0);
    let rule = [
        (0.0, 128.0 / 225.0),
        (near, wn),
        (-near, wn),
        (far, wf),
        (-far, wf),
    ];
    let bounds: Vec<f64> = [&[0.0], &knots[..], &[1.0]].concat();
    let piece = |p: &[f64]| -> f64 {
        let (mid, half) = (0.5 * (p[0] + p[1]), 0.5 * (p[1] - p[0]));
        rule.iter()
            .map(|&(x, w)| {
                let t = mid + half * x;
                let size = dot(&r, basis(&knots, t, false));
                w * half * size * size * dot(&z, basis(&knots, t, true))
            })
            .sum()
    };
    bounds.windows(2).map(piece).sum()
}

/// The loft of `sections` left by `ends`, held to `volume` and clean, from both its ends: drawn
/// from the last section the leaves change places and the loft runs its own way.
fn left_both_ways(sections: &[Section], ends: [(f64, f64); 2], volume: f64) {
    let other: Vec<Section> = sections.iter().rev().cloned().collect();
    let retried = Basis::Sampled {
        owed: Owed::ScxRetry,
    };
    for (sections, ends, back) in [
        (sections, ends, true),
        (&other[..], [ends[1], ends[0]], false),
    ] {
        let b = made(sections, &leaves(ends));
        near(vol(&b), volume);
        let f = found(&b);
        assert!(f.is_empty(), "{ends:?}: {f:?}");
        assert_eq!(b.noted().contains(&retried), back, "{:?}", b.noted());
    }
}

/// PF6474: a dish made the other way round keeps the leave of each end. It was the free loft, with
/// no warning.
#[test]
fn a_dish_of_squares_keeps_its_leaves() {
    // The free dish by the integral above it, 4 (67), so that the check of the leaves is checked.
    near(left_integral(&LEFT_THREE, 2.0_f64.sqrt(), LEAVES[0]), 67.0);
    for dish in [&LEFT_THREE[..], &LEFT_FOUR[..]] {
        for ends in LEAVES {
            let volume = 4.0 * left_integral(dish, 2.0_f64.sqrt(), ends);
            for up in [1.0, -1.0] {
                left_both_ways(&squares(dish, up, false), ends, volume);
            }
        }
    }
}

/// The same squares drawn as cubics, their inner control points left by the smooth rule and not by
/// the corners'. The three-section dish has the same parameters at every control point.
#[test]
fn a_dish_of_nurbs_squares_keeps_its_leaves() {
    for ends in LEAVES {
        let volume = 4.0 * left_integral(&LEFT_THREE, 2.0_f64.sqrt(), ends);
        left_both_ways(&squares(&LEFT_THREE, 1.0, true), ends, volume);
    }
}

/// Circles, rational sections, left by strengths alone, whole and in quarters. (Their angles crease
/// the wall at the circle's knots, `bug:loft-leave-creases-circles`.) The dish's shift moves each
/// circle in its plane and leaves the volume.
#[test]
fn a_dish_of_circles_keeps_its_strengths() {
    let volume = PI * left_integral(&LEFT_THREE, 1.0, STRENGTHS);
    for sections in [dish(1.0), dish(-1.0), quartered(true), quartered(false)] {
        left_both_ways(&sections, STRENGTHS, volume);
    }
}

/// No rail at all: the guided loft is the plain one.
struct NoRails;

impl Guides for NoRails {
    fn rails(&self) -> &[NurbsCurve<3>] {
        &[]
    }

    fn nodes(&self, _: &Wire<'_>) -> Result<Vec<RailNode>, LoftError> {
        Ok(Vec::new())
    }

    fn station(&self, _: usize, _: f64, skin: &NurbsCurve<3>) -> Result<NurbsCurve<3>, LoftError> {
        Ok(skin.clone())
    }
}

/// A guided loft is made one way round only, and one that is inside out is refused by name.
#[test]
fn a_guided_dish_is_refused_by_name() {
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    let e = loft_guided(
        &dish(1.0),
        &Loft::new(LoftRules::as_saved()),
        &NoRails,
        Accuracy::new(Length::from_mm(1e-3)).unwrap(),
        &mut plain.cx(&doc),
    )
    .unwrap_err();
    assert_eq!(
        e,
        MakeError::Loft(LoftError::Refused(LoftRefusal::InsideOut))
    );
}

/// One loft of the conformance suite: its frame's origin, x and z, and its circles as (height, x,
/// y, radius).
struct Drawn {
    origin: [f64; 3],
    x: [f64; 3],
    z: [f64; 3],
    circles: &'static [[f64; 4]],
}

impl Drawn {
    fn body(&self) -> Brep {
        made(&self.sections(), &Loft::new(LoftRules::as_saved()))
    }

    fn refused(&self) -> MakeError {
        let (mut plain, doc) = (PlainCx::new(), Document::default());
        loft(
            &self.sections(),
            &Loft::new(LoftRules::as_saved()),
            &mut plain.cx(&doc),
        )
        .unwrap_err()
    }

    /// `loft_capped` through the same circles.
    fn capped(&self) -> Result<Brep, MakeError> {
        let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
        let at = Point3::from_array(self.origin);
        let frame = Frame::new(at, v(self.z), v(self.x)).unwrap();
        let one = |&[h, x, y, r]: &[f64; 4]| {
            let at = frame.to_world(Point3::new(x, y, h));
            let frame = Frame::new(at, v(self.z), v(self.x)).unwrap();
            let c = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
            let round = Extent1d::new(0.0, TAU).unwrap();
            vec![PatchSide::new(Curve::Circle(c), round)]
        };
        let sections: Vec<Vec<PatchSide>> = self.circles.iter().map(one).collect();
        let (mut plain, doc) = (PlainCx::new(), Document::default());
        loft_capped(&sections, 3, LoftRules::as_saved(), &mut plain.cx(&doc)).map(|m| m.body)
    }

    fn sections(&self) -> Vec<Section> {
        let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
        let one = |&[h, x, y, r]: &[f64; 4]| {
            let o = v(self.origin) + v(self.z) * h;
            let frame = Frame::new(Point3::new(o.x, o.y, o.z), v(self.z), v(self.x)).unwrap();
            let c = Segment::circle(Point2::new(x, y), r, Sense::Forward);
            Section::new(frame, vec![c])
        };
        self.circles.iter().map(one).collect()
    }
}

/// `be02ce1d3175b30b`.
const FIRST_BACK: Drawn = Drawn {
    origin: [2.978959527739452, -8.412622610977031, 5.944368003616908],
    x: [0.8342784107449475, -0.12889404637924182, 0.5360651622451048],
    z: [-0.5513433896990919, -0.19503910299250757, 0.811159796180132],
    circles: &[
        [
            0.0,
            0.11597514821732113,
            -0.2951104213687551,
            2.9500992200584113,
        ],
        [
            -0.8330588166182827,
            0.11035269754661814,
            0.35597585428601786,
            2.769679103796202,
        ],
        [
            9.145737574497021,
            0.2793831159703326,
            -0.4129190661275268,
            2.7551637064287724,
        ],
        [
            12.956070062930895,
            0.008691184005073849,
            -0.20353397737481904,
            3.0688144493474288,
        ],
    ],
};

/// `02d7c7e79581069e`.
const HOLLOW_A: Drawn = Drawn {
    origin: [8.98913715609132, -8.559243908847112, -1.3300014228492714],
    x: [0.6707689992976917, 0.5146459380275542, 0.53404916258048],
    z: [-0.7416663330509031, 0.4654499273592774, 0.4829983597695444],
    circles: &[
        [
            0.0,
            -0.25697441977250335,
            0.19631752367348032,
            2.173564119408054,
        ],
        [
            4.698569728931837,
            -0.1618748916082352,
            -0.09000070600901466,
            2.3221478763056647,
        ],
        [
            6.894451473014017,
            -0.46107609160869467,
            -0.1672365347822774,
            3.5113149664903003,
        ],
        [
            10.181455054386078,
            -0.4435284924578915,
            0.31508012470078095,
            3.7310184833241644,
        ],
        [
            9.274457030506618,
            0.13273777679330334,
            0.3245684737288549,
            2.1144125673036065,
        ],
    ],
};

/// `a3310817e2a505b9`.
const HOLLOW_B: Drawn = Drawn {
    origin: [-5.265803613165778, 8.83294406913187, -4.87023629395501],
    x: [0.564752745663022, 0.21677639570041432, 0.7962803090201436],
    z: [-0.8252601627766106, 0.14834723665182167, 0.5449208760101696],
    circles: &[
        [
            0.0,
            -0.11109992996803852,
            0.16446398495141423,
            1.438363765112633,
        ],
        [
            2.4299910702034513,
            -0.3933838293109275,
            0.175136907386526,
            2.2102097704593486,
        ],
        [
            6.189145899105651,
            -0.09062579199247478,
            0.3739845340512098,
            3.198143127721734,
        ],
        [
            5.951566540803059,
            -0.4910290260325483,
            0.3636545002861469,
            1.5437037658947057,
        ],
        [
            13.213948857715115,
            -0.2979953832477247,
            -0.4542091148494922,
            2.886646777251373,
        ],
    ],
};

/// `6ef578551aac7049`.
const INSIDE_OUT: Drawn = Drawn {
    origin: [-9.812739062068076, -6.12848727847886, -4.8531217251436365],
    x: [
        0.9678881804413646,
        -0.24307648396107265,
        0.06408036444205695,
    ],
    z: [0.2513811253095674, 0.9359129707110627, -0.24672746319145178],
    circles: &[
        [
            0.0,
            -0.3253718455604864,
            0.07483618685490412,
            2.065344994122941,
        ],
        [
            3.9266441050707237,
            0.3378372038783185,
            -0.25842433640234397,
            1.2535101182568953,
        ],
        [
            3.8264388934894287,
            -0.22607533112741596,
            0.05279942466565002,
            3.2065451445946325,
        ],
    ],
};

/// Its radius shrinks over the first step, down, so the wall comes back up through the first
/// section: refused by name (PF6872). solidcore builds it, of the volume 284.10269382403214, and
/// so did scx, whose check found the crossing.
#[test]
fn a_first_step_back_with_a_shrinking_circle_crosses_its_own_end() {
    assert_eq!(FIRST_BACK.refused(), back_through(End::Start));
}

/// The last step goes back inside the wall: a hollow in the end, and a good solid.
#[test]
fn a_loft_that_goes_back_inside_itself_is_sound() {
    let b = HOLLOW_A.body();
    near(vol(&b), 245.0679259090791);
    assert!(found(&b).is_empty());
}

/// No good solid: between the last two circles, of radius 1.54 and 2.89, the wall's radius runs down
/// through 0 to -1.52 and back up. So it is drawn to a point at v = 0.6274 and at 0.9197, with a
/// lobe between that no section asks for: refused by name, at the first of the two (row `PF7644`).
///
/// `loft_capped` through the same circles refuses it by the same name (row `PF7906`). Asked for with
/// folds it is built, with solidcore's volume, and the full check does not call that body clean
/// (row `PF7027`).
#[test]
fn a_loft_whose_wall_is_drawn_to_a_point_twice_is_not_called_clean() {
    let places =
        [HOLLOW_B.refused(), HOLLOW_B.capped().unwrap_err()].map(|refused| match refused {
            MakeError::Loft(LoftError::Refused(LoftRefusal::WallsCross {
                place,
                how: Crossed::Centre,
                ..
            })) => place,
            e => panic!("{e:?}"),
        });
    let folds = (1..=5).map(|k| k..5).collect();
    let b = made(
        &HOLLOW_B.sections(),
        &Loft::new(LoftRules::as_saved()).with_folds(folds),
    );
    near(vol(&b), 174.43143140125875);
    let mut walls = b
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)));
    let wall = walls.next().unwrap();
    // The point of the wall at v = 0.6274, to the last figure of that.
    let near_v = |v: f64| wall.surface().point(Point2::new(0.0, v));
    let step = near_v(0.6273).distance(near_v(0.6275));
    for place in places {
        assert!(place.distance(near_v(0.6274)) < step, "{place:?}");
    }
    let wall = wall.id();
    assert!(walls.next().is_none());
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    let f = check(&b, &mut plain.cx(&doc), Scope::Full).unwrap();
    // of the wall itself: another defect would say nothing of it
    let folds = |f: &Finding| matches!(f, Finding::FaceFolds { face, .. } if *face == wall);
    let open = |u: &Undecided| matches!(u, Undecided::FaceFolds { face } if *face == wall);
    assert!(
        f.list.iter().any(folds) || f.undecided.iter().any(open),
        "the wall's fold is not named: {:?} {:?}",
        f.list,
        f.undecided
    );
}

/// solidcore returns this one inside out, with the volume -16.710409351422445. Made the right way
/// round its wall comes through an end section, as the check of that body found: refused by name
/// (PF6872).
#[test]
fn a_loft_solidcore_returns_inside_out_crosses_its_own_end() {
    assert_eq!(INSIDE_OUT.refused(), back_through(End::End));
}

/// Squares as (x, y, half side, height) of their centres, that go up and come down past the
/// first: the support plane of the last square's cap says the shell is inside out, its volume says
/// it is not, and made the other way round the same. A shell that does not cross itself cannot be
/// both, so the loft crosses itself either way, and it is refused by name, never as a defect.
#[test]
fn a_loft_that_folds_back_past_its_start_is_refused_both_ways() {
    let squares = [
        (
            0.06284037713390234,
            -3.56220127827201,
            2.3156406853481677,
            0.0,
        ),
        (
            3.312093552038828,
            -0.5796213320200536,
            5.638949969922152,
            4.154026461347843,
        ),
        (
            -0.03849670862964416,
            2.0568568717583338,
            5.239658065106839,
            5.423568384695384,
        ),
        (
            1.1715678669976581,
            1.649630277191724,
            2.156945040184178,
            1.2687049972259867,
        ),
        (
            3.451748052752289,
            1.6753272562382282,
            5.109060680664982,
            -2.017410659310366,
        ),
    ];
    let sections: Vec<Section> = squares
        .iter()
        .map(|&(x, y, q, z)| {
            let p = [(-q, -q), (q, -q), (q, q), (-q, q)].map(|(a, b)| Point2::new(x + a, y + b));
            let sides = (0..4)
                .map(|j| Segment::line(p[j], p[(j + 1) % 4]))
                .collect();
            Section::new(flat(z, 1.0), sides)
        })
        .collect();
    let (mut plain, doc) = (PlainCx::new(), Document::default());
    let e = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut plain.cx(&doc),
    )
    .unwrap_err();
    assert_eq!(e, back_through(End::End));
}
