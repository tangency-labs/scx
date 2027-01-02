// Written for solidcorex. Apache-2.0.
//! Row PF4046 (found by the arc-cap review): a round on the top edge of a concave quarter arc
//! whose ends are both tangent to the walls they meet, with the wall past one end kinked. An
//! L plate `0 <= z <= 2` has the arc about `(20, 10 + rc)` of radius `rc` (10 where not
//! said) from `J1 = (20, 10)` to `J2 = (20 - rc, 10 + rc)`; the wall past `J2` runs straight
//! on, and the wall past `J1` runs from `J1` to `(40, 10 + 20 tan eps)`, turned by `eps` off
//! the arc's tangent there.
//!
//! The round runs on past `J2` (the rolling ball's run-on, the faces past the end tangent).
//! Past `J1` a wall turned into the part (`eps < 0`) leaves nothing across the run-on; one
//! turned out of it (`eps > 0`) leaves a fin of the plate inside the arc's circle
//! `rc eps^2 / 2` deep, `2 rc eps` long. The round runs on over a fin no deeper than half the
//! accuracy (`2.5e-6`), its cut closing across it (row PF4046), and over one no deeper than
//! the zone (`1e-5`, the pin's `zone_tol3d`, row PF4137) where the cut's corner at the fin's
//! far end, the ball's foot leaving the wall's line square, turns no tighter than the radius
//! test's tolerance: its radius `r sin(eps)` at least `1e-4`. The rib across the fin then
//! runs along the wall's line to that corner and turns up the cut. At `rc = 10` a round of
//! radius 0.3 to 1.9 runs on up to `eps = 1.41e-3` (`sqrt(2e-6)`); one of radius 0.05 up to
//! `7.07e-4`; one of radius 0.1 up to `7.07e-4` and again from `1e-3` (its corner from there
//! wide enough) to `1.41e-3`. Past that it is cut square at `J1`, its cap on the section there
//! keeping the fin. Material that thin is one place with the arc's face continued (12-10
//! (a)): the fin the run-on takes off is named, a [`Removal::Opened`] record on the result
//! and a `FeatureRemoved` warning on the wall (row PF4136). (The pin reads the zone too; its
//! run-on's trim refuses, `TrimLeaks`, from `eps = 1e-4` at `r = 0.3` and `1e-5` at `r = 1`
//! until it cuts at `J1` from `3e-3`.) A curvature-continuous round keeps the half accuracy:
//! its section's foot has no corner to turn. Each case is built in the world frame and in a
//! far, tilted one.
//!
//! Truth: about the arc's centre, the ball's corner section at distance `d` from the arc's
//! circle stands `h(d) = r - sqrt(2 r d - d^2)` tall, so the quarter takes away `pi / 2` times
//! the integral of `h(d) (10 + d)` over `0 <= d <= r`. A run-on takes away that section,
//! turned on past the end, wherever it is in the plate: at polar angle `a` past `J1` the
//! kinked wall stands at `10 cos(eps) / cos(a - eps) - 10` past the circle, up to where the
//! section leaves the wall, `a = eps + acos(10 cos(eps) / (10 + r))`. Both by Gauss-Legendre
//! over panels split where the wall crosses the circle (`a = 2 eps`) and the section's
//! foot. Where the pin builds these cases it takes away the same volumes; it refuses the
//! fins above and, at `eps = -5e-2`, the run-on (`ContinuesInto`, `NoRoom`), where scx
//! builds the truth.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Chain, Size, TraceEnd, blend, trace};
use scx_brep::op::{Cx, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The arc's radius the pin's answers are for.
pub(crate) const RC: f64 = 10.0;
/// The plate's height.
const TOP: f64 = 2.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The frames each case is built in: the world's, and one far off and tilted.
fn frames() -> [Frame; 2] {
    let far = Frame::new(
        Point3::new(1e3, -2e3, 5e2),
        Vec3::new(0.3, -0.5, 1.0),
        Vec3::new(1.0, 0.4, 0.0),
    )
    .unwrap();
    [Frame::WORLD, far]
}

/// The plate in `f`, its arc of radius `rc` about `(20, 10 + rc)` and its wall past `J1`
/// kinked by `eps`.
pub(crate) fn plate(f: &Frame, rc: f64, eps: f64) -> Brep {
    let doc = Document::default();
    let y1 = 10.0 + 20.0 * fmath::tan(eps);
    let x2 = 20.0 - rc;
    let outline = vec![
        Segment::line(p2(0.0, 0.0), p2(40.0, 0.0)),
        Segment::line(p2(40.0, 0.0), p2(40.0, y1)),
        Segment::line(p2(40.0, y1), p2(20.0, 10.0)),
        Segment::Arc {
            centre: p2(20.0, 10.0 + rc),
            start: p2(20.0, 10.0),
            end: p2(x2, 10.0 + rc),
            sense: Sense::Reversed,
        },
        Segment::line(p2(x2, 10.0 + rc), p2(x2, 40.0)),
        Segment::line(p2(x2, 40.0), p2(0.0, 40.0)),
        Segment::line(p2(0.0, 40.0), p2(0.0, 0.0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    made::extrude(&region, f, Span::new(mm(0.0), mm(TOP)), &doc)
        .unwrap()
        .body
}

/// The arc's top edge, the plate in `f` with the arc of radius `rc`.
pub(crate) fn arc_top(b: &Brep, f: &Frame, rc: f64) -> EdgeId {
    let h = rc * core::f64::consts::FRAC_1_SQRT_2;
    let at = f.to_world(Point3::new(20.0 - h, 10.0 + rc - h, TOP));
    let gap = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=256).fold(f64::INFINITY, |least, i| {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 256.0;
            least.min((curve.point(t) - at).length())
        })
    };
    let (e, d) = b
        .edges()
        .map(|e| (e.id(), gap(&e)))
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .unwrap();
    assert!(d < 1e-3, "no edge near {at:?}: {d}");
    e
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Gauss-Legendre nodes and weights of order 20 on `[-1, 1]`, by Newton on the Legendre
/// recurrence.
fn gauss() -> Vec<(f64, f64)> {
    const N: usize = 20;
    (0..N)
        .map(|i| {
            let mut x = fmath::cos(core::f64::consts::PI * (i as f64 + 0.75) / (N as f64 + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=N {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = N as f64 * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The integral of `f` over `[lo, hi]` in `n` equal panels.
fn integral(g: &[(f64, f64)], f: &dyn Fn(f64) -> f64, lo: f64, hi: f64, n: u32) -> f64 {
    let w = (hi - lo) / f64::from(n);
    (0..n)
        .map(|k| {
            let a = lo + w * f64::from(k);
            g.iter()
                .map(|&(x, wt)| wt * f(a + 0.5 * w * (x + 1.0)))
                .sum::<f64>()
                * 0.5
                * w
        })
        .sum()
}

/// The section's area moment `integral of h(d) (rc + d)` over `lo <= d <= r`, on `d = r (1 -
/// cos t)`, which takes the square root's end away.
fn band(g: &[(f64, f64)], rc: f64, r: f64, lo: f64) -> f64 {
    if lo >= r {
        return 0.0;
    }
    let t0 = fmath::acos((1.0 - lo / r).clamp(-1.0, 1.0));
    let f = |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        let d = r * (1.0 - c);
        (r - r * s) * (rc + d) * r * s
    };
    integral(g, &f, t0, core::f64::consts::FRAC_PI_2, 4)
}

/// What the round on the arc alone takes away.
fn quarter(g: &[(f64, f64)], rc: f64, r: f64) -> f64 {
    core::f64::consts::FRAC_PI_2 * band(g, rc, r, 0.0)
}

/// What the run-on past an end takes away, the wall there kinked by `eps`.
fn past(g: &[(f64, f64)], rc: f64, r: f64, eps: f64) -> f64 {
    let wall = |a: f64| (rc * fmath::cos(eps) / fmath::cos(a - eps) - rc).max(0.0);
    let end = eps + fmath::acos(rc * fmath::cos(eps) / (rc + r));
    let mut cuts = vec![0.0, end];
    if eps > 0.0 && 2.0 * eps < end {
        cuts.insert(1, 2.0 * eps);
    }
    cuts.iter()
        .zip(cuts.iter().skip(1))
        .map(|(&lo, &hi)| integral(g, &|a| band(g, rc, r, wall(a)), lo, hi, 16))
        .sum()
}

/// The fin a wall turned out of the part by `eps` leaves inside the arc's circle past `J1`,
/// in plan: the polar area between the circle and the wall, up to where it crosses the circle
/// again (`a = 2 eps`).
fn fin(g: &[(f64, f64)], rc: f64, eps: f64) -> f64 {
    if eps <= 0.0 {
        return 0.0;
    }
    let f = |a: f64| {
        let w = rc * fmath::cos(eps) / fmath::cos(a - eps);
        0.5 * (rc * rc - w * w)
    };
    integral(g, &f, 0.0, 2.0 * eps, 4)
}

/// What a round makes: the volume it takes away, the faces it adds, and the fins it names
/// as removed (each warning's face and the bound of its record).
struct Rounded {
    taken: f64,
    /// How far `taken` may be off from the volumes' own accuracy (`1e-12` of each, the plate's
    /// and the result's: the difference of two volumes hundreds of times the cut's).
    measured: f64,
    faces: i64,
    fins: Vec<(Entity, f64)>,
}

/// The round of radius `r` and `section` on the plate in `f` with the arc of radius `rc`,
/// kinked by `eps`: built Full-clean.
fn rounded(f: &Frame, rc: f64, eps: f64, r: f64, section: Section) -> Rounded {
    let b = plate(f, rc, eps);
    let ask = BlendAsk {
        edges: vec![arc_top(&b, f, rc)],
        size: Size::Radius(mm(r)),
        section,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(&b, &[ask], &mut cx).unwrap_or_else(|e| panic!("eps {eps} r {r}: {e:?}"));
    let body = &out.done.body;
    let report = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert!(report.list.is_empty(), "eps {eps} r {r}: {:?}", report.list);
    let named: Vec<Entity> = out
        .done
        .report
        .warnings
        .iter()
        .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
        .inspect(|w| {
            assert_eq!(
                w.kind,
                WarningKind::FeatureRemoved {
                    how: Removal::Opened
                },
                "eps {eps} r {r}"
            );
        })
        .map(|w| w.entity)
        .collect();
    let records = body.removed();
    assert_eq!(named.len(), records.len(), "eps {eps} r {r}: {records:?}");
    let fins = named
        .into_iter()
        .zip(records)
        .map(|(e, rec)| {
            assert_eq!(rec.how, Removal::Opened, "eps {eps} r {r}");
            assert!(
                (rec.bound - rec.area * 1e-5).abs() <= 1e-12 * rec.bound,
                "eps {eps} r {r}: {rec:?}"
            );
            (e, rec.bound)
        })
        .collect();
    let (before, after) = (vol(&b), vol(body));
    Rounded {
        taken: before - after,
        measured: 1e-12 * (before + after),
        faces: body.faces().count() as i64 - b.faces().count() as i64,
        fins,
    }
}

/// The face of the plate in `f` that is the wall past `J1` kinked by `eps`.
fn wall(f: &Frame, rc: f64, eps: f64) -> Entity {
    let b = plate(f, rc, eps);
    let on = [
        f.to_world(Point3::new(20.0, 10.0, 0.0)),
        f.to_world(Point3::new(40.0, 10.0 + 20.0 * fmath::tan(eps), TOP)),
    ];
    let face = b
        .faces()
        .find(|x| {
            let Surface::Plane(p) = x.surface() else {
                return false;
            };
            let n: Vec3 = p.frame().z().into();
            on.iter()
                .all(|&q| (q - p.frame().origin()).dot(n).abs() <= 1e-9)
        })
        .unwrap();
    Entity::Face(face.id())
}

/// Each `eps` at each radius of `radii`, in each frame: run on past `J1` (`run_on`) or cut
/// there. Each matches its truth to `1e-10` of it and the volumes' own accuracy. A run-on may
/// also be off by the bound its record of the fin it takes off gives (the fin is one place with
/// the arc's face continued: what of it the cut leaves is the most the record bounds), and it
/// names the fin where the wall is turned out of the part; a cut names nothing.
///
/// At `eps = 1e-6` the fin is `5e-12` deep: in the far frame that is the rounding of the
/// wall's place there, and it is not named.
fn holds(rc: f64, cases: &[(f64, &[f64], bool)], frames: &[Frame]) {
    let g = gauss();
    for (k, f) in frames.iter().enumerate() {
        for &(eps, radii, run_on) in cases {
            for &r in radii {
                let (q, p0) = (quarter(&g, rc, r), past(&g, rc, r, 0.0));
                let got = rounded(f, rc, eps, r, Section::Circle);
                let (want, more) = if run_on {
                    (q + p0 + past(&g, rc, r, eps) + r * fin(&g, rc, eps), 1)
                } else {
                    (q + p0, 2)
                };
                let bound: f64 = got.fins.iter().map(|x| x.1).sum();
                assert!(
                    (got.taken - want).abs() <= 1e-10 * want + got.measured + bound,
                    "rc {rc} eps {eps} r {r} {f:?}: took {}, truth {want}, bound {bound}",
                    got.taken
                );
                assert_eq!(got.faces, more, "rc {rc} eps {eps} r {r} {f:?}");
                let named: Vec<Entity> = got.fins.iter().map(|x| x.0).collect();
                let fin = run_on && eps > 0.0 && (k == 0 || eps >= 1e-5);
                let want_named = if fin { vec![wall(f, rc, eps)] } else { vec![] };
                assert_eq!(named, want_named, "rc {rc} eps {eps} r {r} {f:?}");
            }
        }
    }
}

/// Both radii.
const BOTH: &[f64] = &[0.3, 1.0];

/// The truths match the pin's answers on the straight wall and the cut (9 digits shown).
#[test]
fn the_truths_hold_the_pin_s_answers() {
    let g = gauss();
    for (r, both, cut) in [
        (0.3, 0.345_983_045_1, 0.325_701_123_3),
        (1.0, 4.279_354_857_8, 3.862_804_506_6),
    ] {
        let (q, p0) = (quarter(&g, RC, r), past(&g, RC, r, 0.0));
        assert!((q + 2.0 * p0 - both).abs() < 1e-9, "{r}: {}", q + 2.0 * p0);
        assert!((q + p0 - cut).abs() < 1e-9, "{r}: {}", q + p0);
    }
}

/// A wall turned into the part leaves nothing across the run-on, which takes away the section
/// wherever it is in the plate. The run-on's cut bends beside `J1` with radius about
/// `r |eps|`, tighter than the curve check's tolerance over the whole cut: that bend is its
/// own edge on its own parameter (row PF4052). Where the march's proof of the cut refuses
/// there, the intersector's cubic through its traced points follows the bend too, no knot of
/// it turning (row PF4051). Full-clean in both frames, each at its truth.
#[test]
fn a_wall_kinked_in_runs_on() {
    let all = KINKED_IN.map(|eps| (eps, BOTH, true));
    holds(RC, &all, &[Frame::WORLD]);
}

/// [`a_wall_kinked_in_runs_on`] in the far frame.
#[test]
fn a_wall_kinked_in_runs_on_far_out() {
    let all = KINKED_IN.map(|eps| (eps, BOTH, true));
    holds(RC, &all, &[frames()[1]]);
}

/// Row PF10356: thin rounds whose cut turns beside `J1` with radius `1.2e-4` to `1.5e-4`, just
/// over the check's least. The cut touches the end of the wall's extent there, and one span of
/// it was a chord, which read as half the radius (`TrimShape Sharp`).
#[test]
fn a_thin_round_s_cut_turns_at_the_wall_s_end() {
    holds(
        5.0,
        &[(-3e-3, &[0.04, 0.047, 0.05, 0.0505], true)],
        &[Frame::WORLD],
    );
}

/// Row PF11281: a cut whose bend of radius `1.03e-4` is within a few percent of the check's
/// least. Its cubic on spans of 8 degrees read `9.86e-5` (`CurveShape Radius`).
#[test]
fn a_bend_just_over_the_least_radius_is_written_with_it() {
    holds(
        5.0,
        &[(-1e-3, &[0.103_000_000_000_000_01], true)],
        &[Frame::WORLD],
    );
}

/// Row PF11615: rounds whose cut touches a knot line of the round's net at a knot, by the arc's
/// end. One piece of the net there holds an arc round that corner some `4e-8` long, and the
/// pieces' arcs were linked past it only where it had no length to the bit: 11 of 300 sizes
/// from 0.042 up were refused (`RibTrace`), others a hair away built. The first is the size of
/// a table's round, `0.04 + 0.0035`, one step of the last place over `0.0435`.
#[test]
fn a_cut_touching_a_knot_line_at_the_arc_s_end_is_one_curve() {
    let at = |i: u32| 0.042 + 1e-5 * f64::from(i);
    let sizes = [0.04 + 0.0035, 0.0435, at(1), at(31), at(171), at(184)];
    holds(5.0, &[(-2e-3, &sizes, true)], &[Frame::WORLD]);
}

/// The far cuts of the same row, bends of `1.29e-4` and `1.43e-4`: a point halving a span of
/// `1.1e-5` was left at the middle of its chord, `1.2e-7` off the curve, and the bend beside it
/// read `4.7e-5`.
#[test]
fn a_far_bend_s_halves_stand_on_the_curve() {
    let far = [frames()[1]];
    holds(5.0, &[(-2e-3, &[0.0645], true)], &far);
    holds(10.0, &[(-2e-3, &[0.0715], true)], &far);
}

/// Row PF10355: a cut that is a certified crossing, known to `2.3e-6`, with a bend of radius
/// `1.74e-5` at its end. The check tells no true knee there from a fit's (`TrimShape Sharp`), so
/// the bend is an edge of its own (row PF4052), as at the size a rounding below, where the cut is
/// marched.
#[test]
fn a_crossing_s_bend_the_check_cannot_pass_is_its_own_edge() {
    let sizes: &[f64] = &[0.0435, 0.043_500_000_000_000_004];
    holds(5.0, &[(-4e-4, sizes, true)], &[Frame::WORLD]);
}

/// The kinks into the part.
const KINKED_IN: [f64; 9] = [
    -1e-6, -1e-5, -3e-5, -1e-4, -4e-4, -1e-3, -3e-3, -1e-2, -5e-2,
];

/// Rounds a fortieth of the plate's height and up, where the cut's vertices stand as far
/// apart as the bend is wide (`r |eps|` down to `5e-6`): a chord there turned 35 degrees at the
/// knot (row PF4051).
#[test]
fn a_small_round_s_cut_follows_its_tight_bend() {
    let small: &[f64] = &[0.05, 0.1];
    let kinks = [-1e-4, -1e-3, -3e-3, -1e-2];
    let [world, far] = frames();
    // the one left out is not cured (`Radius` at a knot 6.9e-6 before the cut's end): the cut's
    // vertices stand 3.5e-6 apart there, on a bend of radius 1e-4, and their own error can tell
    // in its curvature
    let all = kinks.map(|eps| (eps, if eps == -1e-3 { &small[..1] } else { small }, true));
    holds(RC, &all, &[world]);
    holds(RC, &kinks.map(|eps| (eps, small, true)), &[far]);
}

/// The same cuts under the sampled rule, which the intersector's cubic writes there too: the
/// kinks that turned 2 to 40 degrees at its knots are gone.
#[test]
fn the_sampled_rule_s_cut_has_no_kink() {
    let settings = Settings::new().with_proofs(Proofs::Sample);
    for f in &frames() {
        for eps in [-1e-2, -3e-3] {
            let b = plate(f, RC, eps);
            let ask = BlendAsk {
                edges: vec![arc_top(&b, f, RC)],
                size: Size::Radius(mm(0.1)),
                section: Section::Circle,
            };
            let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = blend(&b, &[ask], &mut cx).unwrap();
            let report = scx_check::check(&out.done.body, &mut cx, Scope::Full).unwrap();
            assert!(report.list.is_empty(), "eps {eps}: {:?}", report.list);
            let g = gauss();
            let want = quarter(&g, RC, 0.1) + past(&g, RC, 0.1, 0.0) + past(&g, RC, 0.1, eps);
            let taken = vol(&b) - vol(&out.done.body);
            // sampled bounds: the accuracy over the cut's area, `r` tall by `r` wide
            assert!((taken - want).abs() <= 1e-7, "eps {eps}: {taken} {want}");
        }
    }
}

/// A wall turned out of the part runs on while the fin it leaves is within the zone, and is
/// cut square at `J1` past that: the step from the run-on to the cut is at `eps = 1.41e-3`
/// (row PF4137; at half the accuracy, `7.07e-4`, before). The run-on names the fin it takes
/// off (row PF4136).
#[test]
fn a_wall_kinked_out_runs_on_within_the_zone_and_is_cut_past_it() {
    holds(
        RC,
        &[
            (1e-6, BOTH, true),
            (1e-5, BOTH, true),
            (1e-4, BOTH, true),
            (4e-4, BOTH, true),
            (7e-4, BOTH, true),
            (7.07e-4, BOTH, true),
            (7.15e-4, BOTH, true),
            (1e-3, BOTH, true),
            (1.2e-3, BOTH, true),
            (1.41e-3, BOTH, true),
            (1.42e-3, BOTH, false),
            (3e-3, BOTH, false),
            (5e-2, BOTH, false),
        ],
        &frames(),
    );
}

/// The step at `rc = 10` follows the corner's radius `r sin(eps)`: at radius 0.05 it stays at
/// half the accuracy, at 0.1 the round runs on again where the corner is wide enough, and at
/// 1.9 it runs on to the zone as at 0.3 and 1 (row PF4137, fix round).
#[test]
fn small_and_large_radii_step_where_the_corner_allows() {
    holds(
        RC,
        &[
            (7e-4, &[0.05, 0.1], true),
            (7.15e-4, &[0.05, 0.1], false),
            (1.2e-3, &[0.05], false),
            (1.2e-3, &[0.1], true),
            (1.41e-3, &[0.05], false),
            (1.41e-3, &[0.1, 1.9], true),
            (1.42e-3, &[0.1], false),
        ],
        &frames(),
    );
}

/// Row `PF9858`: sizes whose march stopped a rounding short of the arc's end, where the wall's
/// formula changes, and so was taken for a rail that ends before its cap (`CapShort`). Of 480
/// rounds at this kink, two arcs and 240 radii in the far frame, 48 were refused.
#[test]
fn a_march_ends_at_the_arc_s_end_at_every_size() {
    let [_, far] = frames();
    holds(5.0, &[(5e-3, &[0.1797, 0.2307, 0.2919], false)], &[far]);
    holds(
        RC,
        &[(5e-3, &[0.1457, 0.2392, 0.3174, 0.4245], false)],
        &[far],
    );
}

/// Row `PF9858`: a rail whose wall changes formula at the arc's end ends there, and its exit is
/// still the measured one: from a foot on the face outward to one off it, one place to the
/// tolerance. So at both ends of the arc, marched out from its middle.
#[test]
fn an_exit_at_the_arc_s_end_stays_as_measured() {
    const TOL: f64 = 5e-6;
    let mut at_end = [0; 2];
    for f in &frames() {
        for (rc, eps, r) in [
            (5.0, 5e-3, 0.1797),
            (5.0, -3e-3, 0.05),
            (RC, 5e-3, 0.3174),
            (RC, -1e-3, 0.3),
        ] {
            let b = plate(f, rc, eps);
            let chain = Chain::new(&b, &[arc_top(&b, f, rc)]).unwrap();
            let traced = trace(
                &b,
                &chain,
                &Size::Radius(mm(r)),
                Section::Circle,
                mm(TOL),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let run = &traced.runs()[0];
            for (j, (ends, rail)) in run.ends().iter().zip(run.rails()).enumerate() {
                for (k, (end, to)) in ends.iter().zip(rail).enumerate() {
                    let TraceEnd::Boundary { bracket: [on, off] } = *end else {
                        continue;
                    };
                    let out = if k == 0 { -1.0 } else { 1.0 };
                    let at = format!("rc {rc} eps {eps} r {r} rail {j} end {k}");
                    assert!((off - on) * out > 0.0, "{at}: {on} to {off}");
                    let seed = run
                        .blend()
                        .supports()
                        .each_ref()
                        .map(|s| s.rail().point(to));
                    let foot = |t: f64| run.blend().station_from(t, seed).unwrap().feet()[j];
                    let gap = (foot(off) - foot(on)).length();
                    assert!(gap <= TOL, "{at}: {gap}");
                    let vertex = [0.0, core::f64::consts::FRAC_PI_2][k];
                    if to == on {
                        assert_eq!(to, vertex, "{at}");
                        at_end[k] += 1;
                    } else {
                        assert_eq!(to, off, "{at}");
                    }
                }
            }
        }
    }
    assert!(at_end.iter().all(|&n| n > 0), "{at_end:?}");
}

/// Arcs of radius 5 and 7 step where their fins reach the zone (`eps = 2e-3` and `1.69e-3`)
/// for rounds whose corner is wide enough, and at half the accuracy (`1e-3`, `8.45e-4`) for
/// radius 0.05.
#[test]
fn smaller_arcs_step_at_their_fins_depth() {
    holds(
        5.0,
        &[
            (9.8e-4, &[0.05], true),
            (1.02e-3, &[0.05], false),
            (1.8e-3, &[0.05], false),
            (1.98e-3, &[0.05], false),
        ],
        &frames(),
    );
    holds(
        5.0,
        &[
            (1.5e-3, &[1.0], true),
            (1.8e-3, &[1.0], true),
            (1.98e-3, &[1.0], true),
            (2.02e-3, &[1.0], false),
        ],
        &frames(),
    );
    holds(
        7.0,
        &[
            (1.3e-3, &[0.05], false),
            (1.65e-3, &[0.05], false),
            (1.65e-3, &[1.0], true),
            (1.71e-3, &[1.0], false),
        ],
        &frames(),
    );
}

/// A curvature-continuous round keeps the half accuracy's step: past it the round is cut
/// square at `J1`, as before row PF4137, Full-clean with nothing named. (World frame only: in
/// the far frame each of these takes minutes on main too.)
#[test]
fn a_curvature_continuous_round_keeps_the_half_accuracy() {
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    for eps in [1e-3, 1.41e-3] {
        let got = rounded(&Frame::WORLD, RC, eps, 1.0, g2);
        assert_eq!(got.faces, 2, "eps {eps}");
        assert!(got.fins.is_empty(), "eps {eps}");
    }
}

/// A curvature-continuous round runs on over the shallowest fins, `5e-10` and `1.25e-8` deep, as
/// the circle's does: Full-clean, one face more, the fin named
/// (row PF9032: its net stands `3e-10` off its rail, which moves where its
/// cut comes back to the rail line by `3e-5` at a kink of `1e-5`).
#[test]
fn a_curvature_continuous_round_runs_on_over_the_least_fins() {
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    for (eps, r) in [(1e-5, 0.1), (1e-5, 1.0), (5e-5, 0.1)] {
        let got = rounded(&Frame::WORLD, RC, eps, r, g2);
        assert_eq!(got.faces, 1, "eps {eps} r {r}");
        let named: Vec<Entity> = got.fins.iter().map(|x| x.0).collect();
        assert_eq!(named, [wall(&Frame::WORLD, RC, eps)], "eps {eps} r {r}");
    }
}
