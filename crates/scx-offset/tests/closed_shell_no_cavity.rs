// Written for solidcorex. Apache-2.0.
//! The pin's #29729 (SolidCraft `shell_regressions`
//! `a_closed_shell_of_a_cone_with_a_variable_rim_round_is_never_the_solid_unchanged`, issue
//! #29727; row `PF4751`): a cone from `r 2` at `z = 0` to `r 1` at `z = 3`, its top rim rounded
//! by SolidCraft's `variable` style (a degree-1 rolling-ball law `0.14` at the rim's vertex,
//! `0.28` halfway round, `0.14` back at the vertex: knots `0, 0, 0.5, 1, 1`), shelled `0.12`
//! inward with no face open: the hollow (row `PF4819`). Where the law drops to the wall or
//! below, the cavity's corner is sharp there (row `PF4879`).

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size, blend_with};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::{Class, Scope, Undecided};
use scx_make::{Span, extrude};
use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc_b11::{inside, mm, solid_shells, vol, with_cx};

/// SolidCraft's `solid.cone` `r 2` to `r 1`, 3 tall, and its top rim with the rim's vertex.
fn cone() -> (Brep, EdgeId, VertexId) {
    let body = with_cx(|cx| scx_make::cone(&Frame::WORLD, [mm(2.0), mm(1.0)], mm(3.0), cx))
        .unwrap()
        .body;
    let rim = body
        .edges()
        .find(|e| {
            let [a, b] = e.ends();
            a == b
                && body
                    .vertex(a)
                    .is_some_and(|v| (v.point().z - 3.0).abs() < 1e-9)
        })
        .unwrap();
    let (id, v) = (rim.id(), rim.ends()[0]);
    (body, id, v)
}

/// The cone with its top rim rounded by the test's variable law.
fn rounded_cone() -> Brep {
    rounded_cone_by([0.14, 0.28, 0.14])
}

/// The cone with its top rim rounded by the degree-1 law of `values` from the rim's vertex
/// (knots `0, 0, 0.5, 1, 1`).
fn rounded_cone_by(values: [f64; 3]) -> Brep {
    let (body, rim, from) = cone();
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        1,
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        &values.map(mm),
        from,
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::law(law),
        section: Section::Circle,
    };
    with_cx(|cx| blend_with(&body, &[ask], &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body
}

/// The rounded cone scaled by 4, by -4 and by 1/4 and shelled by a wall scaled alike is the hollow
/// below at that size: the law is read in the lengths the body shows (row `PF8767`).
#[test]
fn a_scaled_cone_with_a_variable_rim_round_is_the_hollow_at_that_size() {
    let solid = rounded_cone();
    for k in [4.0_f64, -4.0, 0.25] {
        let doc = Document::default();
        let mut d = solid.edit();
        let map = Affine::uniform_scaling(Point3::new(1.0, 2.0, 3.0), k).unwrap();
        d.transform(&map, &doc).unwrap();
        let scaled = d.finish(&doc).unwrap().0;
        let k = k.abs();
        let made = with_cx(|cx| shell(&scaled, &[], mm(-0.12 * k), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{k}: {e:?}"))
            .body;
        let v = vol(&made) / (k * k * k);
        assert!((v - 5.000_195_565).abs() < 1e-5, "{k}: {v}");
        assert_eq!(solid_shells(&made), 2);
    }
}

/// The rounded cone shelled `0.12` inward with no face open is the hollow (row `PF4819`).
///
/// The inward offset of a rolling-ball round is the round about the same centres less the
/// wall: here the law `0.02`, `0.16`, `0.02`, built again on the moved rim. The two shells
/// hold `5.000195565` mm³, the frustum's rounded solid `21.964164063` less its cavity
/// `16.963968498`, each from a meridian-section integral of its own (corner triangle less
/// the union of the ball sections, converged to `1e-9`), inside the SolidCraft test's bound
/// of 4 to 5.46 mm³. The pin's kernel gives `5.000196` mm³ too, from the round's offset net,
/// but its own full check refuses that body; scx builds the hollow from the law.
///
/// The check finds nothing; what it leaves undecided is only where the round's law pieces
/// meet at their crease, which the input round leaves undecided too, one such pair in each
/// skin. The wall is `0.12` thick where the law is `0.14` (at the rim's vertex) and where
/// it is `0.28` (halfway round): points on the corner's bisector `0.06` inside the outer
/// round are in the material, and `0.16` inside are in the cavity. A law carried round
/// the rim the wrong way (`0.28` on `0.14`) puts the second station's material point in
/// the cavity.
#[test]
fn a_closed_shell_of_a_cone_with_a_variable_rim_round_is_never_the_solid_unchanged() {
    let solid = rounded_cone();
    let before = vol(&solid);
    assert!((before - 21.964_164_063).abs() < 1e-6, "{before}");
    let input = with_cx(|cx| scx_check::check(&solid, cx, Scope::Full).unwrap());
    let made = with_cx(|cx| shell(&solid, &[], mm(-0.12), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let v = vol(&made);
    assert!((v - 5.000_195_565).abs() < 1e-6, "{v}");
    assert_eq!(solid_shells(&made), 2);
    let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{report:?}"
    );
    let creases = |r: &scx_check::Findings| {
        r.undecided
            .iter()
            .all(|u| matches!(u, Undecided::SsiRefused { .. }))
    };
    assert!(creases(&input) && creases(&report), "{report:?}");
    assert_eq!(
        report.undecided.len(),
        2 * input.undecided.len(),
        "{report:?}"
    );
    // the corner's inward bisector in the meridian plane y = 0: at the rim's vertex (x > 0, law
    // 0.14) and halfway round (x < 0, law 0.28)
    let stations = [
        (
            1.0,
            [0.945_870_532, 2.924_899_375],
            [0.887_399_503, 2.843_775_156],
        ),
        (
            -1.0,
            [0.926_823_681, 2.898_473_281],
            [0.868_352_653, 2.817_349_062],
        ),
    ];
    for (side, wall, cavity) in stations {
        let point = |[rho, z]: [f64; 2]| [side * rho, 0.0, z];
        assert!(inside(&made, point(wall)), "wall at {side}");
        assert!(!inside(&made, point(cavity)), "cavity at {side}");
    }
    assert_eq!(vol(&solid), before, "the solid stays as it was");
}

/// Where the rim's law is `law`, the shell's wall `t` thick: the material and cavity points
/// on the corner's inward bisector in the meridian plane at angle `angle` (`law - t` the
/// cavity's round, sharp where it is not above zero), as (wall, cavity) points.
fn stations(angle: f64, law: f64, t: f64) -> ([f64; 3], [f64; 3]) {
    // the corner (1, 3) of the top z = 3 and the side 3 rho + z = 6, their inward normals
    let n1 = [0.0, -1.0];
    let k = 10.0_f64.sqrt();
    let n2 = [-3.0 / k, -1.0 / k];
    let m = [n1[0] + n2[0], n1[1] + n2[1]];
    let len = hypot(m[0], m[1]);
    let b = [m[0] / len, m[1] / len];
    // a point `l` along the bisector lies `l s` off each face
    let s = b[0] * n1[0] + b[1] * n1[1];
    let outer = law / s - law;
    let (wall, cavity) = if law > t {
        // the cavity's round: about the same centre, `law - t`
        (outer + 0.5 * t, outer + t + 0.04)
    } else {
        // the cavity's corner is sharp, `t / s` along the bisector
        (0.5 * (outer + t / s), t / s + 0.005)
    };
    let at = |l: f64| {
        let (rho, z) = (1.0 + l * b[0], 3.0 + l * b[1]);
        [rho * cos(angle), rho * sin(angle), z]
    };
    (at(wall), at(cavity))
}

/// A closed shell of the cone whose rim law (here `0.08` at the rim's vertex rising to `0.28`
/// halfway round, and the same law started halfway round) drops under the wall (`0.12`) is
/// the hollow whose cavity is sharp there (row `PF4879`).
///
/// The inward offset of a rolling-ball round is the round about the same centres less the
/// wall, and where that is zero or less the ball is gone: the moved top and side meet at their
/// sharp edge, as under a constant round of `r <= t`. The cavity's round is the law `0.16`
/// halfway round falling to `0` a tenth of the way from the vertex either side, where it closes
/// to a point on the cavity's sharp rim. The two shells hold `5.004495334` mm³, the rounded
/// solid `21.970048126` less its cavity `16.965552792`, each from a meridian-section integral
/// of its own (corner triangle less the union of the ball sections, the balls of no radius
/// dropped), converged to `1e-9`. Each law gives the
/// same volume (the second is the first turned half a turn). The pin refuses the shell
/// (`WallFolds`, docs/12 `law-round-shell-wall-folds`) and the second round. The full check finds nothing and
/// leaves undecided only what the input leaves undecided at the crease of the law's pieces.
#[test]
fn a_closed_shell_of_a_cone_whose_rim_law_dips_under_the_wall_is_sharp_there() {
    for values in [[0.08, 0.28, 0.08], [0.28, 0.08, 0.28]] {
        let solid = rounded_cone_by(values);
        let before = vol(&solid);
        assert!(
            (before - 21.970_048_126).abs() < 1e-6,
            "{values:?}: {before}"
        );
        let input = with_cx(|cx| scx_check::check(&solid, cx, Scope::Full).unwrap());
        let made = with_cx(|cx| shell(&solid, &[], mm(-0.12), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{values:?}: {e:?}"))
            .body;
        let v = vol(&made);
        assert!((v - 5.004_495_334).abs() < 1e-6, "{values:?}: {v}");
        assert_eq!(solid_shells(&made), 2, "{values:?}");
        let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
        assert!(
            report.list.is_empty() && report.class == Class::Solid,
            "{values:?}: {report:?}"
        );
        assert!(
            report
                .undecided
                .iter()
                .all(|u| matches!(u, Undecided::SsiRefused { .. })),
            "{values:?}: {report:?}, input {input:?}"
        );
        // the wall is 0.12 thick under the law's least (sharp) and its most (rounded)
        let (low, high) = if values[0] < values[1] {
            (0.0, core::f64::consts::PI)
        } else {
            (core::f64::consts::PI, 0.0)
        };
        for (angle, law) in [(low, 0.08), (high, 0.28)] {
            let (wall, cavity) = stations(angle, law, 0.12);
            assert!(inside(&made, wall), "{values:?}: wall at {angle}");
            assert!(!inside(&made, cavity), "{values:?}: cavity at {angle}");
        }
        assert_eq!(vol(&solid), before, "the solid stays as it was");
    }
}

/// A closed shell of the cone whose rim law (`0.06` rising to `0.10` and back) stays under the
/// wall (`0.12`) all round has a cavity with no round (row `PF4879`): the frustum moved in by
/// the wall, `16.969267602` mm³ in closed form (`π ∫ ((6 - t √10 - z) / 3)² dz` over
/// `t..3 - t`), its three faces only. The hollow is the rounded solid `21.987232916` (the
/// meridian-section integral, which gives the cavity's closed form too) less it.
#[test]
fn a_closed_shell_of_a_cone_whose_rim_law_stays_under_the_wall_has_a_sharp_cavity() {
    let solid = rounded_cone_by([0.06, 0.10, 0.06]);
    let before = vol(&solid);
    assert!((before - 21.987_232_916).abs() < 1e-6, "{before}");
    let made = with_cx(|cx| shell(&solid, &[], mm(-0.12), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let v = vol(&made);
    assert!((v - (21.987_232_916 - 16.969_267_602)).abs() < 1e-6, "{v}");
    assert_eq!(solid_shells(&made), 2);
    assert_eq!(made.faces().count(), solid.faces().count() + 3);
    let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{report:?}"
    );
    for (angle, law) in [(0.0, 0.06), (core::f64::consts::PI, 0.10)] {
        let (wall, cavity) = stations(angle, law, 0.12);
        assert!(inside(&made, wall), "wall at {angle}");
        assert!(!inside(&made, cavity), "cavity at {angle}");
    }
}

/// A changing round of an edge whose parameter does not run with its length (row `PF5833`)
/// is not moved by an offset: its law's shares are read there as if the length ran with the
/// parameter, so a shell of it is refused by the size ([`scx_offset::BlendWhy::Size`]) and
/// never built with another radius. The edge is a quarter ellipse, rounded 1 to 2 and shelled
/// 0.12 inward; rounded 1 throughout, which no length enters, the same part shells. The
/// cone's rim above, a circle, is the control of a changing round.
#[test]
fn a_shell_refuses_a_changing_round_along_an_ellipse_by_its_size() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let segs = vec![
        Segment::conic(p(8.0, 0.0), p(8.0, 5.0), p(0.0, 5.0), w).unwrap(),
        Segment::line(p(0.0, 5.0), p(0.0, 0.0)),
        Segment::line(p(0.0, 0.0), p(8.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(6.0));
    let body = with_cx(|cx| extrude(&region, &Frame::WORLD, span, cx))
        .unwrap()
        .body;
    let at = |x: f64, y: f64| {
        body.vertices()
            .find(|v| {
                let q = v.point();
                hypot(q.x - x, q.y - y) < 1e-9 && (q.z - 6.0).abs() < 1e-9
            })
            .unwrap()
            .id()
    };
    let ends = [at(8.0, 0.0), at(0.0, 5.0)];
    let edge = body
        .edges()
        .find(|e| ends.iter().all(|v| e.ends().contains(v)))
        .unwrap()
        .id();
    let shelled = |last: f64| {
        let radii = [mm(1.0), mm(last)];
        let law = EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &radii, ends[0]).unwrap();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::law(law),
            section: Section::Circle,
        };
        let round = with_cx(|cx| blend_with(&body, &[ask], &BlendOptions::default(), cx))
            .unwrap_or_else(|e| panic!("{last}: {e:?}"))
            .done
            .body;
        with_cx(|cx| shell(&round, &[], mm(-0.12), Join::Extend, cx))
    };
    let made = shelled(1.0).unwrap_or_else(|e| panic!("{e:?}")).body;
    assert_eq!(solid_shells(&made), 2);
    let refused = format!("{:?}", shelled(2.0).unwrap_err());
    assert!(refused.contains("Size"), "{refused}");
}
