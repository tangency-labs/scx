// Written for solidcorex. Apache-2.0.
//! PF10044: the shell of a long loft. The inner wall of a pipe through many circles needs more
//! spans along the pipe than round it, and is fitted within the body's aim all the same, not
//! again at a ten-thousandth of the wall. Past [`FINE_FIT_LARGEST`] tolerances of size it is still
//! fitted coarser (a stopgap, PF10227), and the shell builds. A pipe at 1e-5 mm and one a tenth
//! its size at 1e-6 answer alike.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Entity};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_offset::{Join, shell};
use scx_surface::{Coarser, FINE_FIT_LARGEST, MAX_CAPPED_POINTS, Offset, Surface, WholeBox};

use crate::sc_b11::{circle, face_at, frame, mm};
use crate::thicken_spline::vol;

const WALL: f64 = 1.7;

/// Circles whose planes hold the z axis, each `(turn about z in degrees, distance from it,
/// height, radius)`, scaled by `k`.
fn sections(at: &[[f64; 4]], k: f64) -> (Vec<Section>, Vec<[f64; 3]>) {
    at.iter()
        .map(|&[turn, off, up, r]| {
            let a = turn.to_radians();
            let (c, s) = (fmath::cos(a), fmath::sin(a));
            let at = [k * off * c, k * off * s, k * up];
            let f = frame(at, [s, -c, 0.0], [c, s, 0.0]);
            (Section::new(f, circle([0.0; 2], k * r)), at)
        })
        .unzip()
}

/// A rising pipe: circle `i` at `37 i` degrees, `47 + 0.4 i` out and `4 i` up, of radius
/// `7 + 0.3 i`.
fn rising(n: u32) -> Vec<[f64; 4]> {
    (0..n)
        .map(f64::from)
        .map(|i| [37.0 * i, 47.0 + 0.4 * i, 4.0 * i, 7.0 + 0.3 * i])
        .collect()
}

/// The parameters a wall runs over, a closed direction's one turn.
fn over(s: &Surface) -> Extent2d {
    let [u, v] = [s.domain().u, s.domain().v].map(|d| match d {
        ParamDomain::Bounded(x) => x,
        ParamDomain::Periodic { base, period, .. } => Extent1d::new(base, base + period).unwrap(),
        other => panic!("a net has ends: {other:?}"),
    });
    Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap()
}

/// The walls of `b` that are nets.
fn walls(b: &Brep) -> Vec<Surface> {
    let nets = b.faces().map(|f| f.surface().clone());
    nets.filter(|s| matches!(s, Surface::Nurbs(_))).collect()
}

/// Runs `f` under Sample in a document of resolution `zone`.
fn sampled<T>(zone: f64, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(Resolution::new(mm(zone)).unwrap());
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// What a shell of a pipe says: its outer wall's size over the resolution, the inner wall, how
/// far off its face is said to be (`None` where within the aim), and its volume.
struct Shelled {
    size: f64,
    outer: Surface,
    inner: Surface,
    off: Option<f64>,
    volume: f64,
}

/// The pipe through `at` times `k`, open at both ends and shelled `wall k` inward: one solid by
/// the full check, and where its inner wall is fitted again that one face says so.
fn shelled(at: &[[f64; 4]], wall: f64, k: f64, zone: f64) -> Shelled {
    sampled(zone, |cx| {
        let (sections, ends) = sections(at, k);
        let pipe = loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body;
        let open = [ends[0], ends[ends.len() - 1]].map(|p| face_at(&pipe, p));
        let made = shell(&pipe, &open, mm(-wall * k), Join::Extend, cx).unwrap();
        let class = scx_check::check(&made.body, cx, Scope::Full).unwrap().class;
        assert_eq!(class, Class::Solid);
        let raised = &made.report.raised;
        assert!(raised.len() <= 1, "{raised:?}");
        let said = |kind: WarningKind| -> Vec<Entity> {
            let w = made.report.warnings.iter();
            w.filter(|w| w.kind == kind).map(|w| w.entity).collect()
        };
        let told: Vec<Entity> = raised.iter().map(|r| r.entity).collect();
        assert_eq!(said(WarningKind::AccuracyRaised), told);
        let again = WarningKind::Sampled {
            owed: Owed::PinRetry,
        };
        assert_eq!(said(again).is_empty(), told.is_empty());
        let outer = walls(&pipe).pop().unwrap();
        // the inner wall is on the outer one's parameters, its own range run on past the ends
        let at = over(&outer).evaluate(0.3, 0.6);
        let point = |s: &Surface| s.point(at);
        let inner = walls(&made.body)
            .into_iter()
            .find(|s| ((point(s) - point(&outer)).length() - wall * k).abs() < 0.01 * k)
            .unwrap();
        let size = outer.box_over(over(&outer)).unwrap().size().length();
        Shelled {
            size: size / zone,
            outer,
            inner,
            off: raised.first().map(|r| r.after.length().mm()),
            volume: vol(&made.body),
        }
    })
}

/// How far `inner` is at most from the point `wall` inside `outer` along its normal, 61 by 201
/// over the outer wall's parameters: the definition, from the outer wall's own derivatives.
fn furthest(outer: &Surface, inner: &Surface, wall: f64) -> f64 {
    let (a, b) = (over(outer).min(), over(outer).max());
    let mut worst: f64 = 0.0;
    for i in 0..=60 {
        for j in 0..=200 {
            let (x, y) = (f64::from(i) / 60.0, f64::from(j) / 200.0);
            let at = Point2::new(a.x + x * (b.x - a.x), a.y + y * (b.y - a.y));
            let jet = outer.jet::<1>(at, [Approach::Above; 2]);
            let n = jet.get(1, 0).unwrap().cross(jet.get(0, 1).unwrap());
            let step = n * (wall / n.length());
            let to: scx_num::vector3d::Vec3 = inner.point(at) - outer.point(at);
            worst = worst.max((to - step).length().min((to + step).length()));
        }
    }
    worst
}

/// The two volumes, the second of a body a tenth the size.
fn alike(whole: f64, tenth: f64) {
    assert!(
        (tenth * 1e3 - whole).abs() < 1e-8 * whole,
        "{whole} {tenth}"
    );
}

/// Below the line: the inner wall of a rising pipe through nine circles, 1.7 thick, is within the
/// body's aim (half its zone) of the exact offset, and nothing is said raised or fitted again; so
/// at 1e-5, and a tenth the size at 1e-6.
///
/// Before: the fit within 5e-6 was given up at 256 knots along the pipe and made again within
/// 1.7e-4, the wall up to 5e-5 off (the pin's route, #33805).
#[test]
fn the_inner_wall_of_a_long_pipe_is_within_the_body_s_aim() {
    let volumes = [(1.0, 1e-5), (0.1, 1e-6)].map(|(k, zone)| {
        let made = shelled(&rising(9), WALL, k, zone);
        assert!(made.size < FINE_FIT_LARGEST, "{}", made.size);
        assert_eq!(made.off, None);
        let worst = furthest(&made.outer, &made.inner, WALL * k);
        assert!(worst <= 0.5 * zone, "{worst} at {zone}");
        made.volume
    });
    alike(volumes[0], volumes[1]);
}

/// Past the line: a pipe through five circles that swells and narrows, 1.6 m from corner to corner
/// at 1e-5 and a tenth of it at 1e-6. Its inner wall is given up at the pin's knot budget, is
/// within a ten-thousandth of the wall and says so, and the shell builds. On a wall within the
/// aim it is refused, the search for crossings between its faces at its ceiling (PF10227).
#[test]
fn a_pipe_past_the_line_still_builds_on_the_coarser_wall() {
    let swelling: Vec<[f64; 4]> = (0..5)
        .map(f64::from)
        .map(|i| {
            let r = 200.0 + 50.0 * fmath::sin(2.0 * i);
            [6.0 * i, 3000.0, 30.0 * i, r]
        })
        .collect();
    let volumes = [(1.0, 1e-5), (0.1, 1e-6)].map(|(k, zone)| {
        let made = shelled(&swelling, 15.0, k, zone);
        assert!(made.size > FINE_FIT_LARGEST, "{}", made.size);
        let off = made.off.unwrap();
        assert!(off <= 1e-4 * 15.0 * k, "{off} at {zone}");
        let worst = furthest(&made.outer, &made.inner, 15.0 * k);
        assert!(worst <= off, "{worst} past {off}");
        made.volume
    });
    alike(volumes[0], volumes[1]);
}

/// The near side of [`MAX_CAPPED_POINTS`]: the wall of a pipe through sixteen circles takes more
/// points than the search's own cap within half the default resolution, and is kept.
#[test]
fn the_wall_of_a_pipe_through_sixteen_circles_is_fitted_within_the_aim() {
    sampled(1e-5, |cx| {
        let pipe = loft(
            &sections(&rising(16), 1.0).0,
            &Loft::new(LoftRules::as_saved()),
            cx,
        )
        .unwrap()
        .body;
        let wall = walls(&pipe).pop().unwrap();
        let over = over(&wall);
        let size = wall.box_over(over).unwrap().size().length();
        let aim = pipe.resolution().approx().mm();
        let made = Offset::regular_within(
            wall,
            mm(-WALL),
            over,
            (over, &WholeBox),
            (
                aim,
                Coarser::allowed(aim, WALL, (size, 1e-5)),
                Proofs::Sample,
            ),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(made.aim() == aim && made.bound() <= aim, "{}", made.aim());
        let n = made.net().points().points().len();
        assert!((80_000..=MAX_CAPPED_POINTS).contains(&n), "{n}");
    });
}
