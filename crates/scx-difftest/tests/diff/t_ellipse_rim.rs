// Written for solidcorex. Apache-2.0.
//! A round on the top rim of a drafted ellipse (the pin's
//! `a_round_on_the_top_rim_of_a_drafted_ellipse_matches_its_closed_form`, #21547), both its
//! cases on the pin's own input bodies, as its test captured them: the plan's stand-in
//! (half-axes 15 and 10, taper 25 degrees, height 10, round 2) and the issue's sizes
//! (half-axes 7.5 and 2.5, taper 40 degrees, height 6, round 0.2). The rim is a tangent chain
//! of four edges between the top and four drafted B-spline walls, each wall only G0 across
//! its inner knots. At the chain's joins the rail along each rim edge crosses onto the next
//! wall, the walls meeting there at a kink of about a micro-radian: too slight for Krawczyk's
//! test to prove the near-double root, and not smooth. The crossing is read as the rail's
//! foot crossing the support's iso line that the joining edge lies on, exact whatever the
//! angle (row PF1602, blend-pt3 slice 3).
//!
//! Closed form (the pin test's). The wall stands at depth z a distance z tan(taper) outside
//! the rim, so the body is A h + L t h^2 / 2 + pi t^2 h^3 / 3 (A = pi a b, L the rim's length,
//! t = tan(taper)). In the plane square to the rim the round takes the kite O T1 C T2 less the
//! sector C T1 T2; a point of that section a distance x inside the rim sweeps L - 2 pi x round
//! the convex rim, so the round takes S L - 2 pi Mx (S the section's area, Mx its first moment
//! in x). The drafted wall is a fit of its offset within the zone tolerance, so the body is
//! checked to 1e-6 of itself and what the round takes to that fit over the band the round
//! takes from the wall.

use std::f64::consts::{FRAC_PI_2, PI};
use std::io::Read as _;

use serde_json::Value as Json;

use super::pin_record::tree;
use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::units::Length;
use scx_surface::blend::Section;

/// The pin's zone tolerance (solidcore `geom::tol::ZONE_TOL_3D`): the drafted wall's fit.
const ZONE_TOL_3D: f64 = 1e-5;

/// The pin test's input body, captured in the named record.
fn drafted_ellipse(record: &str) -> Brep {
    let doc = Document::default();
    let gz = std::fs::File::open(
        super::pin_cases::pin_tests().join(format!("fillets/bodies/{record}.bodies.json.gz")),
    )
    .unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let r = scx_import_sc::record::Brep::from_value(&tree(&all["b0"]).unwrap()).unwrap();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut cx)
        .unwrap()
        .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The perimeter of an ellipse of half-axes `a` and `b` (Gauss-Kummer).
fn ellipse_perimeter(a: f64, b: f64) -> f64 {
    let h = fmath::powi((a - b) / (a + b), 2);
    let (mut c, mut hn, mut sum) = (1.0_f64, 1.0_f64, 1.0_f64);
    for n in 1..200 {
        c *= (0.5 - f64::from(n - 1)) / f64::from(n);
        hn *= h;
        sum += c * c * hn;
    }
    PI * (a + b) * sum
}

/// The volume a round of `r` takes from the rim of length `l` between the top and a wall
/// leaning out by `lean`: S L - 2 pi Mx of the section, and its tangent length.
fn taken_in_closed_form(l: f64, lean: f64, r: f64) -> (f64, f64) {
    let sector_angle = FRAC_PI_2 - lean;
    let (u1, u2) = ([1.0, 0.0], [-fmath::sin(lean), -fmath::cos(lean)]);
    let tangent = r * fmath::tan(sector_angle / 2.0);
    let bisector = [u1[0] + u2[0], u1[1] + u2[1]];
    let n = fmath::hypot(bisector[0], bisector[1]);
    let bis = [bisector[0] / n, bisector[1] / n];
    let oc = r / fmath::cos(sector_angle / 2.0);
    let c = [oc * bis[0], oc * bis[1]];
    let triangle = |p: [f64; 2]| {
        let area = (p[0] * c[1] - c[0] * p[1]).abs() / 2.0;
        (area, area * (p[0] + c[0]) / 3.0)
    };
    let (s1, m1) = triangle([tangent * u1[0], tangent * u1[1]]);
    let (s2, m2) = triangle([tangent * u2[0], tangent * u2[1]]);
    let sector = r * r * sector_angle / 2.0;
    let from_c = 2.0 * r * fmath::sin(sector_angle / 2.0) / (3.0 * sector_angle / 2.0);
    let sector_x = c[0] - bis[0] * from_c;
    let (s, mx) = (s1 + s2 - sector, m1 + m2 - sector * sector_x);
    (s * l - 2.0 * PI * mx, tangent)
}

/// The widest bound recorded on any edge use of `body` (0 where none is recorded).
fn widest_use_bound(body: &Brep) -> f64 {
    body.edges()
        .flat_map(|e| e.uses())
        .filter_map(|u| u.bound().map(|rec| rec.acc.length().mm()))
        .fold(0.0, f64::max)
}

/// The round of `r` on the rim of the captured body, checked as the pin's test checks it.
/// `pin_taken` is what the round takes on the pin (its volumes before less after, run on
/// the pin's own test body): compared by what is taken, as the pin's test does, since the
/// pin measures each volume only to `1e-8` of itself (`volume(1e-8)`, 7e-5 on the stand-in).
/// Returns the widest bound recorded on an edge use of the result ([`widest_use_bound`]).
fn rounds_at_closed_form(
    record: &str,
    (a, b, taper, height, r): (f64, f64, f64, f64, f64),
    pin_taken: f64,
    turn: TurnChoice,
) -> f64 {
    let case = format!("ellipse {a} x {b}, taper {taper}, height {height}, round {r}");
    let lean = taper.to_radians();
    let t = fmath::tan(lean);
    let l = ellipse_perimeter(a, b);
    let drafted = PI * a * b * height
        + l * t * height * height / 2.0
        + PI * t * t * fmath::powi(height, 3) / 3.0;
    let body = drafted_ellipse(record);
    let v = volume(&body);
    assert!(
        (v - drafted).abs() < 1e-6 * drafted,
        "{case}: drafted {v} {drafted}"
    );
    // the rim: the edges of the top, the face at z = height
    let rim: Vec<_> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
                let p = curve.point(interval.evaluate(f64::from(i) / 8.0));
                (p.z - height).abs() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .map(|e| e.id())
        .collect();
    assert_eq!(rim.len(), 4, "{case}: {rim:?}");
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: rim,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    let made = blend_with(&body, &[ask], &opts, &mut cx)
        .map_err(|e| format!("{case}: {e:?}"))
        .unwrap()
        .done
        .body;
    let report = scx_check::check(&made, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{case}: {report:?}");
    scx_check::contract(&made, &mut cx, Contacts::Refused).unwrap();
    let after = volume(&made);
    let (want, tangent) = taken_in_closed_form(l, lean, r);
    let fit = ZONE_TOL_3D * l * tangent;
    let taken = v - after;
    assert!(
        (taken - want).abs() <= fit,
        "{case}: the round takes {taken}, {want} in closed form (the wall's fit allows {fit})"
    );
    assert!(
        (taken - pin_taken).abs() < 1e-5,
        "{case}: the round takes {taken}, {pin_taken} on the pin (after {after})"
    );
    widest_use_bound(&made)
}

#[test]
fn a_round_on_the_top_rim_of_a_drafted_ellipse_takes_what_the_pins_does() {
    let widest = rounds_at_closed_form(
        "935783ef0e865822",
        (7.5, 2.5, 40.0, 6.0, 0.2),
        1017.341633191 - 1017.301623345,
        BlendOptions::default().turn,
    );
    assert!(widest <= 2.0 * ZONE_TOL_3D, "{widest}");
}

/// The rim's four joints are the pin's Joins (its `blend_corner::classify` answers Join at
/// all four: the walls meet tangentially at each top vertex and along each side edge within
/// the solvers' tangency tolerance). The walls kink by about seven micro-radians at the
/// round's wall foot, so the two rounds' sections there stand 1.6e-5 apart: within the
/// intersection tolerance (twice the zone) the pin's Join holds them to, past the zone. The
/// second face's use of the shared section records that gap (row `PF115`).
#[test]
fn a_round_on_the_top_rim_of_the_plans_drafted_ellipse_takes_what_the_pins_does() {
    let widest = rounds_at_closed_form(
        "5d2cc5dd5d5c9cf3",
        (15.0, 10.0, 25.0, 10.0, 2.0),
        6789.638558033 - 6767.751508821,
        BlendOptions::default().turn,
    );
    assert!(
        ZONE_TOL_3D < widest && widest <= 2.0 * ZONE_TOL_3D,
        "the shared sections' recorded gap {widest}"
    );
}

/// The issue's sizes on the pin test's other capture of its body, the rounds turned mitred
/// (`pt-93414cfccd70516c`, row PF2746). The walls' B-spline fits have their knot lines at
/// the rim's knots, so each wall foot crosses a knot line a few `1e-10` from a knot of the
/// rim: the rail joint stands on the rim's knot ([`scx_surface::blend::RailJoint`]), else
/// the span between was a sliver whose trims the check read as sharp.
#[test]
fn a_mitred_round_on_the_top_rim_of_a_drafted_ellipse_takes_what_the_pins_does() {
    let widest = rounds_at_closed_form(
        "49b7027c04ef94de",
        (7.5, 2.5, 40.0, 6.0, 0.2),
        1017.341633191 - 1017.301623345,
        TurnChoice::Mitre,
    );
    assert!(widest <= 2.0 * ZONE_TOL_3D, "{widest}");
}
