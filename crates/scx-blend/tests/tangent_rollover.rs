// Written for solidcorex. Apache-2.0.
//! The whole-length tangent roll-over (row `BL25`'s truth): a round whose ball is wider than
//! the strip beside it, where the strip's far edge runs on smoothly into a rounded rim, rolls
//! over onto the rim's cylinder. The round is then the one between the kept face and that
//! cylinder; the strip is consumed. Each case is a prism along `z`, `L` long, so the volume
//! is `L` times the section's area, and the section's change is the region between the old
//! corner, the strip, the rim's arc to the contact and the ball's arc, by Green's theorem
//! on its boundary (lines and circular arcs, all in closed form). Each result passes the
//! check as a solid and its contract. A convex round larger than the rim it would roll
//! inside is not rolled over, since the rim's offset by the ball folds (row `PF80`'s route,
//! the pin's fold proof), and is refused as asked ([`RollWhy::Folds`]).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, Blended, Chamfer, InsertError, Overflow, PlanError, RollWhy, Size, TraceError, blend,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::seam::{Gap, SeamRoom, seam_frame, turn_seam};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const L: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(profile: &[[f64; 2]]) -> Brep {
    prism_of(L, profile)
}

/// [`prism`], `len` long.
fn prism_of(len: f64, profile: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(len)), &doc)
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `(x, y, L/2)` at its middle.
fn edge_at(body: &Brep, x: f64, y: f64) -> EdgeId {
    edge_along(body, L, x, y)
}

/// [`edge_at`] on a body `len` long.
fn edge_along(body: &Brep, len: f64, x: f64, y: f64) -> EdgeId {
    let q = Point3::new(x, y, len / 2.0);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn run(body: &Brep, e: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    blend(body, &asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// `½∮(x dy - y dx)` along the segment `a b`.
fn line(a: (f64, f64), b: (f64, f64)) -> f64 {
    0.5 * (a.0 * b.1 - b.0 * a.1)
}

/// `½∮(x dy - y dx)` along the arc of the circle about `c` of radius `r` from angle `t0`
/// to `t1` (either way).
fn arc(c: (f64, f64), r: f64, t0: f64, t1: f64) -> f64 {
    0.5 * (r * r * (t1 - t0) + c.0 * r * (fmath::sin(t1) - fmath::sin(t0))
        - c.1 * r * (fmath::cos(t1) - fmath::cos(t0)))
}

/// The section a round `r` of the corner at the origin changes, after the rim round `r1`
/// of the strip `0 <= x <= a + r1` along `y = 0`: the corner `P`, the strip to `Q = (a,0)`,
/// the rim's arc about `(a, -r1)` to the contact `T`, the ball's arc to its foot `W` on
/// `x = 0`, and back. `outside`: the ball outside the rim (a concave round, the wall
/// `x = 0` above the strip); else inside it (a convex round, the side `x = 0` below).
fn changed(a: f64, r1: f64, r: f64, outside: bool) -> f64 {
    let rim = (a, -r1);
    // the ball's centre is `r` from x = 0 and `r1 ± r` from the rim's axis
    let reach: f64 = if outside { r1 + r } else { r1 - r };
    let cy = rim.1 + (reach * reach - (r - a) * (r - a)).sqrt();
    let ball = (r, cy);
    let tt = fmath::atan2(cy - rim.1, r - a);
    // the ball's arc from T: outside, T is opposite the rim's direction from the ball
    let from = if outside { tt - PI } else { tt };
    let w = (0.0, cy);
    let total = line((0.0, 0.0), (a, 0.0))
        + arc(rim, r1, PI / 2.0, tt)
        + arc(ball, r, from, if outside { -PI } else { PI })
        + line(w, (0.0, 0.0));
    total.abs()
}

/// The L step `w` wide below a wall at `x = 0`, its rim at `(w, 0)` rounded `r1`, then the
/// wall's foot rounded `r`.
fn step(w: f64, r1: f64, r: f64) -> (Result<Blended, InsertError>, Brep, f64) {
    let body = prism(&[
        [-10.0, -5.0],
        [w, -5.0],
        [w, 0.0],
        [0.0, 0.0],
        [0.0, 10.0],
        [-10.0, 10.0],
    ]);
    let base = L * ((10.0 + w) * 5.0 + 100.0);
    let rim = run(&body, edge_at(&body, w, 0.0), r1).unwrap().done.body;
    let after_rim = base - L * r1 * r1 * (1.0 - PI / 4.0);
    close(vol(&rim), after_rim);
    let got = run(&rim, edge_at(&rim, 0.0, 0.0), r);
    (got, rim, after_rim)
}

/// The block `w` wide and 10 deep below `y = 0`, its rim at `(w, 0)` rounded `r1`, then the
/// edge at the origin rounded `r`.
fn block(w: f64, r1: f64, r: f64) -> (Result<Blended, InsertError>, Brep, f64) {
    let body = prism(&[[0.0, -10.0], [w, -10.0], [w, 0.0], [0.0, 0.0]]);
    let rim = run(&body, edge_at(&body, w, 0.0), r1).unwrap().done.body;
    let after_rim = L * (10.0 * w - r1 * r1 * (1.0 - PI / 4.0));
    close(vol(&rim), after_rim);
    let got = run(&rim, edge_at(&rim, 0.0, 0.0), r);
    (got, rim, after_rim)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

#[test]
fn a_concave_round_past_a_rounded_rim_rolls_onto_the_rim() {
    for (w, r1, r) in [
        (3.0, 2.0, 1.1),
        (3.0, 2.0, 1.5),
        (3.0, 2.0, 3.0),
        (2.0, 1.0, 2.0),
    ] {
        let (got, rim, before) = step(w, r1, r);
        let got = got.unwrap_or_else(|e| panic!("{w} {r1} {r}: {e:?}"));
        sound(&got.done.body);
        close(
            vol(&got.done.body),
            before + L * changed(w - r1, r1, r, true),
        );
        // the strip is consumed: one face fewer, the round in its place
        assert_eq!(got.done.body.faces().count(), rim.faces().count());
    }
}

#[test]
fn a_convex_round_past_a_rounded_rim_rolls_inside_the_rim() {
    for (w, r1, r) in [(3.0, 2.0, 1.1), (3.0, 2.0, 1.4), (4.0, 3.0, 1.8)] {
        let (got, rim, before) = block(w, r1, r);
        let got = got.unwrap_or_else(|e| panic!("{w} {r1} {r}: {e:?}"));
        sound(&got.done.body);
        close(
            vol(&got.done.body),
            before - L * changed(w - r1, r1, r, false),
        );
        assert_eq!(got.done.body.faces().count(), rim.faces().count());
    }
}

#[test]
fn a_round_within_its_strip_is_not_rolled_over() {
    // the control: the strip is wider than the ball reaches, so it stays a plain round
    let (got, _, before) = block(3.0, 2.0, 0.8);
    let got = got.unwrap();
    sound(&got.done.body);
    close(
        vol(&got.done.body),
        before - L * 0.8 * 0.8 * (1.0 - PI / 4.0),
    );
}

#[test]
fn a_convex_round_larger_than_the_rim_beyond_is_refused_by_name() {
    // the rim's offset by the ball folds, so the strip is not rolled over (the pin's
    // `offset_folds` and `carried`) and the ball, off the strip, is refused as asked. Here
    // a ball just wider than the strip (1) is smaller than the rim (2) and rolls inside it,
    // so sizes past the strip build and the strip's width names no fit
    let (got, _, _) = block(3.0, 2.0, 2.4);
    let err = got.unwrap_err();
    let InsertError::Unrolled { overflow, why } = &err else {
        panic!("{err:?}");
    };
    assert!(matches!(**overflow, Overflow::Off { .. }), "{err:?}");
    assert!(matches!(why, RollWhy::Folds { .. }), "{err:?}");
    assert_eq!(err.kind(), ErrorKind::Refused);
}

#[test]
fn a_convex_round_past_a_strip_wider_than_the_rim_names_the_strip() {
    // the strip (2) is wider than the rim (1): every ball past it folds on the rim too, so
    // the largest that builds is where the rail stays on the strip (the pin's
    // `note_fit_on_face`, wr696's round onto a tangent round), the strip used up exactly: named
    // itself (row PF6138; the pin takes its fit margin off); changed on purpose from the fold
    // refusal, which named no size
    let (got, rim, _) = block(3.0, 1.0, 2.5);
    let err = got.unwrap_err();
    let InsertError::TooLarge { fits, .. } = err else {
        panic!("{err:?}");
    };
    assert!((fits - 2.0).abs() < 1e-9, "{fits}");
    let at = run(&rim, edge_at(&rim, 0.0, 0.0), fits).unwrap();
    crate::sc::sound("at the strip", &at.done.body);
}

#[test]
fn a_round_past_a_strip_a_little_narrower_than_the_rim_names_no_size() {
    // the strip (2) is a little narrower than the rim (2.03): a ball past it rolls inside the
    // rim up to where (2.03 - r)^2 - (r - 2)^2 vanishes, 2.015, so 2.01 builds and the strip's
    // width is not the largest that fits. The refusal at 2.5 names no size (the documented
    // `fit-named-below-a-rollover` exception): the probe past the strip's bound is taken from
    // the bound itself, not from the size shown (row PF6138, t2 1221zzNE: the tip probed two
    // margins past, at 2.02, folded and named 2.00)
    let (got, rim, before) = block(2.0 + 2.03, 2.03, 2.5);
    let err = got.unwrap_err();
    let InsertError::Unrolled { overflow, why } = &err else {
        panic!("{err:?}");
    };
    assert!(matches!(**overflow, Overflow::Off { .. }), "{err:?}");
    assert!(matches!(why, RollWhy::Folds { .. }), "{err:?}");
    let at = run(&rim, edge_at(&rim, 0.0, 0.0), 2.01).unwrap();
    crate::sc::sound("past the strip", &at.done.body);
    let want = before - L * changed(2.0, 2.03, 2.01, false);
    close(want, 385.423_086_396_441_6);
    close(vol(&at.done.body), want);
}

/// The largest radius a refusal of the size tells, read off its words; `None` where it tells none.
fn told_limit(got: Result<Blended, InsertError>) -> Option<f64> {
    let err = got.unwrap_err();
    // a ball stuck before an open end, whose size told is a resolution under the limit (row PF13459)
    if let InsertError::TooLarge { fits, .. } = err {
        return Some(fits);
    }
    assert!(
        matches!(&err, InsertError::Unrolled { overflow, .. }
            if matches!(**overflow, Overflow::Off { .. })),
        "{err:?}"
    );
    let said = err.to_string();
    let Some((_, most)) = said.split_once("no larger than ") else {
        eprintln!("no limit told: {said}");
        return None;
    };
    assert_eq!(err.kind(), ErrorKind::Refused, "{said}");
    Some(most.split_once(" mm").unwrap().0.parse().unwrap())
}

/// The block `5` wide at the top and 5 deep whose far side leans in under it, 3 across for 4 down,
/// its rim there rounded 2.
fn leaning_in() -> Brep {
    let body = prism(&[[0.0, -5.0], [1.25, -5.0], [5.0, 0.0], [0.0, 0.0]]);
    run(&body, edge_at(&body, 5.0, 0.0), 2.0).unwrap().done.body
}

/// A ball in the corner of the side `x = 0` and the top, wider than the strip on the top, rolls
/// inside the rim round beyond. It fits while its diameter is no more than the way from the side to
/// the rim's far point: 3 on the block 3 wide, and on the leaning one 1, the strip, and 2, the rim's
/// radius (the strip is `5 - 2 cot(θ / 2)` with `tan(θ / 2) = 1 / 2` at a slope of 4 in 3). So 1.5
/// on both: 1.49 builds, at its closed form, and 1.51 is refused with 1.5 told.
#[test]
fn a_round_thicker_than_the_part_tells_the_largest_that_fits() {
    let plain = {
        let (got, rim, _) = block(3.0, 2.0, 1.51);
        let most = told_limit(got).unwrap();
        assert!((most - 1.5).abs() < 1.1e-5, "{most}");
        rim
    };
    let leaning = leaning_in();
    let most = told_limit(run(&leaning, edge_at(&leaning, 0.0, 0.0), 1.51)).unwrap();
    assert!((most - 1.5).abs() < 1.1e-5, "{most}");
    // the leaning block less its rim's cut: the two tangents' kite, 2 by 4, less the sector
    let leaning_area = 0.5 * (1.25 + 5.0) * 5.0 - 4.0 * (2.0 - fmath::atan2(2.0, 1.0));
    let plain_area = 30.0 - 4.0 * (1.0 - PI / 4.0);
    for (body, area) in [(&plain, plain_area), (&leaning, leaning_area)] {
        close(vol(body), L * area);
        let got = run(body, edge_at(body, 0.0, 0.0), 1.49).unwrap();
        sound(&got.done.body);
        close(
            vol(&got.done.body),
            L * (area - changed(1.0, 2.0, 1.49, false)),
        );
    }
}

/// The bound is half the block's width at other widths too, its rim rounded 2: 0.02 below it the
/// round builds, 0.02 above it is refused with the bound.
#[test]
fn the_largest_round_told_is_half_the_blocks_width() {
    for width in [2.8, 3.2, 3.6] {
        let half = 0.5 * width;
        let (got, rim, _) = block(width, 2.0, half - 0.02);
        let got = got.unwrap();
        sound(&got.done.body);
        let took = changed(width - 2.0, 2.0, half - 0.02, false);
        close(vol(&got.done.body), vol(&rim) - L * took);
        let most = told_limit(block(width, 2.0, half + 0.02).0).unwrap();
        assert!((most - half).abs() < 1.1e-5, "{width}: {most}");
    }
}

/// The block's far side leans out under the top, 3 across for 4 down: the rim round ends before it
/// is level with the side `x = 0`, and a ball past it goes on to the far side. The two faces set no
/// limit, so none is told, though none past 1.63 touches both (`(1.26 + 2) / 2`; the strip is 1.26).
#[test]
fn a_round_that_would_go_on_past_the_rim_tells_no_limit() {
    let body = prism(&[[0.0, -10.0], [9.76, -10.0], [2.26, 0.0], [0.0, 0.0]]);
    let rim = run(&body, edge_at(&body, 2.26, 0.0), 2.0)
        .unwrap()
        .done
        .body;
    assert_eq!(told_limit(run(&rim, edge_at(&rim, 0.0, 0.0), 1.72)), None);
}

/// The quarter disc of radius 10 and 3 thick, its lower rim rounded 2: its upper rim's round is no
/// larger than 1.5, half the thickness, as on a straight block.
#[test]
fn a_round_thicker_than_a_disc_tells_the_largest_that_fits() {
    use scx_num::frame::Sense;
    let doc = Document::default();
    let p = Point2::new;
    let quarter = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::arc(p(0.0, 0.0), p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let disc = made::extrude(&quarter, &Frame::WORLD, Span::new(mm(0.0), mm(3.0)), &doc)
        .unwrap()
        .body;
    let rim = run_all(&disc, circle_edges(&disc, 10.0, 0.0), 2.0)
        .unwrap()
        .done
        .body;
    let top = || circle_edges(&rim, 10.0, 3.0);
    sound(&run_all(&rim, top(), 1.4).unwrap().done.body);
    let most = told_limit(run_all(&rim, top(), 1.56)).unwrap();
    assert!((most - 1.5).abs() < 1e-9, "{most}");
}

/// `body` with the rim cylinder's seam turned by `by` turns (row `SE1c`): the same point
/// set, the parameterisation moved, so the seam may lie anywhere on the rim's arc or off it.
fn seam_turned(body: &Brep, by: f64) -> Brep {
    let doc = Document::default();
    let rim = body
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let mut draft = body.edit();
    let room = SeamRoom::Turn {
        by,
        gap: Gap::WHOLE,
    };
    turn_seam(&mut draft, rim, &room, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

#[test]
fn the_roll_over_holds_wherever_the_rim_s_seam_lies() {
    // row `SE1c`: no seam step is needed here. The direct draft re-ends the rim's arcs inside
    // their own interval, so every placement of the seam, between the far edge and the
    // contact included, gives the same body (the pin's seam turn, #19505, is its corner
    // Roll-over's, not this roll's)
    let mut between = [0_usize; 2];
    for k in 0..64 {
        let by = f64::from(k) / 64.0;
        for (w, r1, r, outside) in [(3.0, 2.0, 1.5, true), (3.0, 2.0, 1.4, false)] {
            let body = if outside {
                prism(&[
                    [-10.0, -5.0],
                    [w, -5.0],
                    [w, 0.0],
                    [0.0, 0.0],
                    [0.0, 10.0],
                    [-10.0, 10.0],
                ])
            } else {
                prism(&[[0.0, -10.0], [w, -10.0], [w, 0.0], [0.0, 0.0]])
            };
            let rim = run(&body, edge_at(&body, w, 0.0), r1).unwrap().done.body;
            let rim = if k == 0 { rim } else { seam_turned(&rim, by) };
            between[usize::from(outside)] +=
                usize::from(seam_in_the_roll(&rim, w - r1, r1, r, outside));
            let before = vol(&rim);
            let got = run(&rim, edge_at(&rim, 0.0, 0.0), r)
                .unwrap_or_else(|e| panic!("turn {by} {outside}: {e:?}"));
            sound(&got.done.body);
            let d = L * changed(w - r1, r1, r, outside);
            close(
                vol(&got.done.body),
                if outside { before + d } else { before - d },
            );
            assert_eq!(got.done.body.faces().count(), rim.faces().count());
        }
    }
    // on both sides, the seam lay inside the rim's arc the roll consumes in some placements
    assert!(between.iter().all(|n| *n >= 1), "{between:?}");
}

/// Whether the rim cylinder's seam (its frame's `x`) points into the arc the roll consumes,
/// from the far edge `Q = (a, 0)` to the contact, about the rim's axis `(a, -r1)`.
fn seam_in_the_roll(body: &Brep, a: f64, r1: f64, r: f64, outside: bool) -> bool {
    let f = body
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap();
    let x = seam_frame(f.surface(), f.id()).unwrap().x();
    let seam = fmath::atan2(x.y, x.x);
    let reach: f64 = if outside { r1 + r } else { r1 - r };
    let cy = -r1 + (reach * reach - (r - a) * (r - a)).sqrt();
    let tt = fmath::atan2(cy + r1, r - a);
    seam > tt.min(PI / 2.0) && seam < tt.max(PI / 2.0)
}

/// The feet of a chamfer `d` at the wall's foot: `(0, d)` on the wall and `d` along the floor
/// (ruling D59), the strip flat for `a` and then the rim's round of radius `r1` about
/// `(a, -r1)`, its angle from the round's top.
fn chamfer_feet(a: f64, r1: f64, d: f64) -> ((f64, f64), f64) {
    let t = ((d - a) / r1).max(0.0);
    let f = (d.min(a) + r1 * fmath::sin(t), -r1 * (1.0 - fmath::cos(t)));
    (f, t)
}

/// The widest chamfer at the wall's foot whose line between the feet stays over the rim's round:
/// the one that touches it at its own foot, `tan(angle) = (d - fy) / fx`; 2.921461 on
/// `a = 1`, `r1 = 2`.
fn chamfer_limit(a: f64, r1: f64) -> f64 {
    let (mut clear, mut past) = (a, a + r1);
    for _ in 0..60 {
        let d = 0.5 * (clear + past);
        let ((x, y), t) = chamfer_feet(a, r1, d);
        if y + x * fmath::sin(t) / fmath::cos(t) > d {
            past = d;
        } else {
            clear = d;
        }
    }
    clear
}

/// The section area a chamfer of equal distances `d` at the wall's foot adds, between its feet
/// ([`chamfer_feet`]): the polygon `(0, 0), (0, d), F, (a, 0)` less the round's segment between
/// `F` and `(a, 0)`; within the flat the triangle `d^2 / 2`. The pin's `chamfer_added_area`
/// (#3465) puts the feet where the point a distance `d` from both surfaces has them instead
/// (0.930 for 1.085 at `d = 1.5`), docs/12 `chamfer-section-chord-setback`.
fn chamfer_added(a: f64, r1: f64, d: f64) -> f64 {
    if d <= a {
        return 0.5 * d * d;
    }
    let ((fx, fy), angle) = chamfer_feet(a, r1, d);
    let polygon = 0.5 * (fx * d + a * fy);
    polygon - 0.5 * r1 * r1 * (angle - fmath::sin(angle))
}

/// [`chamfer_added`] against a fine polygon of the same boundary: the wall, the flat, the
/// rim's round from its top to the chamfer's foot, and the chamfer back to the wall.
#[test]
fn the_chamfer_area_oracle_agrees_with_a_polygon() {
    for (a, r1, d) in [
        (1.0_f64, 2.0_f64, 1.5_f64),
        (1.0, 2.0, 2.0),
        (1.0, 2.0, 3.0),
        (0.5, 1.0, 2.0),
    ] {
        let (_, angle) = chamfer_feet(a, r1, d);
        let end = PI / 2.0 - angle;
        let mut pts = vec![(0.0, d), (0.0, 0.0), (a, 0.0)];
        let n = 20_000;
        for i in 1..=n {
            let t = PI / 2.0 + (end - PI / 2.0) * f64::from(i) / f64::from(n);
            pts.push((a + r1 * fmath::cos(t), -r1 + r1 * fmath::sin(t)));
        }
        let mut twice = 0.0;
        for (i, p) in pts.iter().enumerate() {
            let q = pts[(i + 1) % pts.len()];
            twice += p.0 * q.1 - q.0 * p.1;
        }
        let polygon = 0.5 * f64::abs(twice);
        let closed = chamfer_added(a, r1, d);
        assert!(
            (polygon - closed).abs() < 1e-6,
            "{a} {r1} {d}: {polygon} vs {closed}"
        );
    }
}

/// The pin's `a_chamfer_past_the_flat_rolls_onto_the_rim_s_round` (#3465, row `PF80`'s
/// chamfer): a chamfer at the wall's foot past the flat rolls on onto the rim's round, as a
/// round does ([`a_concave_round_past_a_rounded_rim_rolls_onto_the_rim`]): its floor's
/// contact line carries on across the smooth edge where the flat runs into the round. Built
/// sound, its volume the closed form, within the flat (`0.8`) and past it.
#[test]
fn a_chamfer_past_the_flat_rolls_onto_the_rim_s_round() {
    let (w, r1) = (3.0, 2.0);
    for d in [0.8, 1.5, 2.0, 2.9] {
        let (_, rim, before) = step(w, r1, 1.0);
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: vec![edge_at(&rim, 0.0, 0.0)],
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        }];
        let got = blend(&rim, &asks, &mut cx).unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        sound(&got.done.body);
        close(
            vol(&got.done.body),
            before + L * chamfer_added(w - r1, r1, d),
        );
    }
}

/// The pin's size 3 on the same step (row `PF1992`): past [`chamfer_limit`] the line between the
/// feet dips under the rim's round before its own foot, by 8.7e-4 at 3, and no end of the edge
/// turns tangent for the chamfer to narrow into. Refused on the round under both proofs, naming
/// a size on the clear side of the limit, which builds; so is a size a little past the limit,
/// and one as far under it builds. The pin builds 3 under its own law, its feet where the point
/// 3 from both surfaces has them, `(0, 2.582576)` and `(1.8, -0.166970)`, and nothing dips
/// there: another chamfer, not this one with its dip kept.
#[test]
fn a_chamfer_whose_flat_dips_under_the_rim_s_round_is_refused() {
    let (w, r1) = (3.0, 2.0);
    let limit = chamfer_limit(w - r1, r1);
    assert!((limit - 2.921_461).abs() < 1e-6, "{limit}");
    let (_, rim, _) = step(w, r1, 1.0);
    let before = vol(&rim);
    let run = |d: f64, proofs| {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: vec![edge_at(&rim, 0.0, 0.0)],
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        }];
        blend(&rim, &asks, &mut cx).map(|b| b.done.body)
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let mut named = Vec::new();
        for d in [3.0, limit + 1e-2] {
            let got = run(d, proofs).map(|b| vol(&b));
            let Err(InsertError::Plan(PlanError::Trace {
                cause:
                    TraceError::ChordCrosses {
                        fits: Some(fits), ..
                    },
                ..
            })) = got
            else {
                panic!("{proofs:?} {d}: {got:?}");
            };
            assert!(
                fits < limit && limit - fits < 1e-4,
                "{proofs:?} {d}: {fits}"
            );
            named.push(fits);
        }
        named.push(limit - 1e-2);
        for d in named {
            let got = run(d, proofs).unwrap_or_else(|e| panic!("{proofs:?} {d}: {e:?}"));
            sound(&got);
            close(vol(&got), before + L * chamfer_added(w - r1, r1, d));
        }
    }
}

/// Row `PF5708`: a held chamfer whose middle station has a foot off its face, one end's section
/// having both on theirs: the link was put on the curve of the ball's centres and its lengths
/// measured from there, off the edge, where no station is. The step's wall is an extruded
/// parabola from `(0, 0)` over `(2, 5)` to `(0, 10)`, so no ruling stands in for that curve, and
/// its strip runs from 3 to 4.5 wide: a chamfer of 2.9 lies on the flat at the wide end and rolls
/// onto the rim's round over the rest.
///
/// Truth, apart from the kernel: in each plane square to the edge both feet 2.9 along their
/// faces' sections (the parabola; the flat, then the round's ellipse), the area between the two
/// and the chord by Green's theorem, Gauss-Legendre along the edge split where the foot leaves
/// the flat: 37.99246707 added, the same at 160 and 320 points; 20.44909858 at 2.1 and 33.35281497
/// at 2.7.
///
/// Held at every station (row `PF1992`) the roll is built where it stops short of the edge's
/// middle; past it, as at 2.9, it isn't yet, and the refusal names no size, since the one at which
/// the foot first leaves the flat, 2.0, is no limit (row `PF5548`).
#[test]
fn a_held_chamfer_that_rolls_short_of_the_middle_is_built_and_past_it_refused() {
    let doc = Document::default();
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(-10.0, -5.0), p(8.0, -5.0)),
        Segment::line(p(8.0, -5.0), p(8.0, 0.0)),
        Segment::line(p(8.0, 0.0), p(0.0, 0.0)),
        // the parabola as a cubic
        Segment::Cubic {
            start: p(0.0, 0.0),
            c1: p(4.0 / 3.0, 10.0 / 3.0),
            c2: p(4.0 / 3.0, 20.0 / 3.0),
            end: p(0.0, 10.0),
        },
        Segment::line(p(0.0, 10.0), p(-10.0, 10.0)),
        Segment::line(p(-10.0, 10.0), p(-10.0, -5.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let step = {
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let span = scx_make::Span::new(mm(0.0), mm(L));
        scx_make::extrude(&region, &Frame::WORLD, span, &mut cx)
            .unwrap()
            .body
    };
    let rim = slanted(&step, L, 3.0, 4.5);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let run = |d: f64| {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let asks = [BlendAsk {
                edges: vec![edge_at(&rim, 0.0, 0.0)],
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            }];
            blend(&rim, &asks, &mut cx).map(|b| b.done.body)
        };
        // rolled over a part of the edge short of its middle
        for (d, want) in [(2.1, 20.449_098_580), (2.7, 33.352_814_974)] {
            let got = run(d).unwrap_or_else(|e| panic!("{proofs:?} {d}: {e:?}"));
            sound(&got);
            let added = vol(&got) - vol(&rim);
            assert!((added - want).abs() < 1e-5, "{proofs:?} {d}: {added}");
        }
        // past its middle too: not built, and no size named, since 2.1 is no limit
        let err = run(2.9).expect_err("a chamfer that rolls past the edge's middle");
        assert!(
            matches!(err, InsertError::Trim { .. }),
            "{proofs:?}: {err:?}"
        );
    }
}

/// Row `PF1157`'s body: the L step of [`step`], its strip's rim cut slanted by the half-space
/// `x < w0 + k z` (`k = (w1 - w0) / L`), so the strip is `w0 + k z` wide, then that rim rounded
/// at 1.
fn slanted_step(w0: f64, w1: f64) -> Brep {
    slanted_step_of(L, w0, w1)
}

/// [`slanted_step`], `len` long.
fn slanted_step_of(len: f64, w0: f64, w1: f64) -> Brep {
    let body = prism_of(
        len,
        &[
            [-10.0, -5.0],
            [8.0, -5.0],
            [8.0, 0.0],
            [0.0, 0.0],
            [0.0, 10.0],
            [-10.0, 10.0],
        ],
    );
    slanted(&body, len, w0, w1)
}

/// Row `PF1171` with a cylinder: [`slanted_step`] with its wall `x = 0` replaced by the arc of
/// radius `sqrt(50)` about `(-5, 5)` from `(0, 0)` to `(0, 10)`, the wall bulging over the
/// strip and meeting it at 45 degrees along the line edge at the origin.
fn slanted_arc_step(w0: f64, w1: f64) -> Brep {
    use scx_num::frame::Sense;
    let doc = Document::default();
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(-10.0, -5.0), p(8.0, -5.0)),
        Segment::line(p(8.0, -5.0), p(8.0, 0.0)),
        Segment::line(p(8.0, 0.0), p(0.0, 0.0)),
        Segment::arc(p(-5.0, 5.0), p(0.0, 0.0), p(0.0, 10.0), Sense::Forward),
        Segment::line(p(0.0, 10.0), p(-10.0, 10.0)),
        Segment::line(p(-10.0, 10.0), p(-10.0, -5.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(L)), &doc)
        .unwrap()
        .body;
    slanted(&body, L, w0, w1)
}

/// `body`'s strip rim cut slanted by the half-space `x < w0 + k z` (`k = (w1 - w0) / L`),
/// then that rim rounded at 1 ([`slanted_step`]).
fn slanted(body: &Brep, len: f64, w0: f64, w1: f64) -> Brep {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::vector3d::Vec3;
    let doc = Document::default();
    let k = (w1 - w0) / len;
    // the half-space as a prism along y over its (x, z) quad (the frame's x is z, its y is x)
    let pts = [
        [-20.0, 5.0],
        [w0 - 5.0 * k, 5.0],
        [w0 + (len + 5.0) * k, -len - 5.0],
        [-20.0, -len - 5.0],
    ];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cut = made::extrude(&region, &frame, Span::new(mm(-20.0), mm(20.0)), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(body, &cut, BooleanOp::Intersect, &mut cx)
        .unwrap()
        .body;
    run(&body, edge_along(&body, len, 0.5 * (w0 + w1), 0.0), 1.0)
        .unwrap()
        .done
        .body
}

/// The golden-section least of `f` on `[a, b]`, to `tol` relative: where, and its value.
fn least(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64, tol: f64) -> (f64, f64) {
    let g = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut c, mut d) = (b - g * (b - a), a + g * (b - a));
    let (mut fc, mut fd) = (f(c), f(d));
    while b - a > tol * (1.0 + a.abs()) {
        if fc < fd {
            (b, d, fd) = (d, c, fc);
            c = b - g * (b - a);
            fc = f(c);
        } else {
            (a, c, fc) = (c, d, fd);
            d = a + g * (b - a);
            fd = f(d);
        }
    }
    let x = 0.5 * (a + b);
    (x, f(x))
}

/// `f` integrated over `[a, b]` by `panels` panels of 20-point Gauss-Legendre.
fn integral(f: impl Fn(f64) -> f64, a: f64, b: f64, panels: u32) -> f64 {
    let nodes = crate::knife_tip_loop::gauss_legendre(20);
    (0..panels)
        .map(|i| {
            let lo = a + (b - a) * f64::from(i) / f64::from(panels);
            let hi = a + (b - a) * f64::from(i + 1) / f64::from(panels);
            let (m, h) = (0.5 * (lo + hi), 0.5 * (hi - lo));
            nodes.iter().map(|(u, w)| w * f(m + h * u)).sum::<f64>() * h
        })
        .sum()
}

/// The volume of [`slanted_step`] with its wall's foot rounded `r`, by another route than the
/// blend's: the body in closed form, plus the material the round adds, integrated over
/// z-slices (blend-pf2 slice 3's integration, its rim axis placed as here, blend-roll slice 1).
/// - The body: `190 L` less the cut `5 ∫(8 - w) dz`, less the rim round: its section normal
///   to the slanted edge is `1 - pi/4`, over the edge's length `L s`, `s = sqrt(1 + k^2)`.
/// - The rim round's axis lies 1 from both faces: at `y = -1` and `x = w - s` in each z-slice
///   (the slanted face's normal distance), where its slice is the ellipse of semi-axes `s`
///   (along x) and 1. The flat runs to `x = w - s`.
/// - The ball's centre at `t` is `(r, c(t), t)`: `c = r` while its foot `x = r` is on the flat
///   (`w - s <= r`), else `1 + r` from the rim's axis, `c = -1 + sqrt((1 + r)^2 - e^2 / s^2)`
///   with `e = r + s - w`.
/// - In the slice at `z`, the round's face is the envelope of the balls,
///   `y(x) = min_t [c(t) - sqrt(h^2 - (z - t)^2)]`, `h^2 = r^2 - (x - r)^2`; the material it
///   adds lies between the body's top and `y(x)`, from the wall to where they touch.
/// - Composite Gauss-Legendre throughout: `x = u^2` at the wall, panels cut at the flat's end
///   and at the `z` where the roll starts; each minimum by golden section.
fn partial_roll_truth(w0: f64, w1: f64, r: f64) -> f64 {
    partial_roll_truth_of(L, w0, w1, r)
}

/// [`partial_roll_truth`] of [`slanted_step_of`].
fn partial_roll_truth_of(len: f64, w0: f64, w1: f64, r: f64) -> f64 {
    let k = (w1 - w0) / len;
    let s = (1.0 + k * k).sqrt();
    let w = |z: f64| w0 + k * z;
    let c = |t: f64| {
        let e = r + s - w(t);
        if e <= 0.0 {
            r
        } else {
            -1.0 + ((1.0 + r) * (1.0 + r) - (e / s) * (e / s)).sqrt()
        }
    };
    let envelope = |x: f64, z: f64| {
        let h2 = r * r - (x - r) * (x - r);
        if h2 <= 0.0 {
            return f64::INFINITY;
        }
        let h = h2.sqrt();
        least(
            |t| c(t) - (h2 - (z - t) * (z - t)).max(0.0).sqrt(),
            z - h,
            z + h,
            1e-13,
        )
        .1
    };
    let top = |x: f64, z: f64| {
        let q = (x - (w(z) - s)) / s;
        if q <= 0.0 {
            0.0
        } else if q <= 1.0 {
            -1.0 + (1.0 - q * q).sqrt()
        } else {
            f64::NEG_INFINITY
        }
    };
    let area = |z: f64| {
        let gap = |x: f64| envelope(x, z) - top(x, z);
        let (xc, touch) = least(gap, 0.3 * r, 2.0 * r - 1e-9, 1e-12);
        assert!(touch.abs() < 1e-7, "{z} {xc} {touch}");
        let near_wall = |u: f64| 2.0 * u * gap(u * u);
        let kink = w(z) - s;
        if 0.0 < kink && kink < xc {
            integral(near_wall, 0.0, kink.sqrt(), 4) + integral(gap, kink, xc, 4)
        } else {
            integral(near_wall, 0.0, xc.sqrt(), 6)
        }
    };
    let zt = if k == 0.0 {
        None
    } else {
        Some((r + s - w0) / k)
    };
    let mut cuts = vec![0.0];
    cuts.extend(zt.filter(|z| 0.0 < *z && *z < len));
    cuts.push(len);
    let added: f64 = cuts
        .windows(2)
        .map(|ab| integral(area, ab[0], ab[1], 4))
        .sum();
    let cut = 5.0 * integral(|z| 8.0 - w(z), 0.0, len, 1);
    190.0 * len - cut - len * s * (1.0 - PI / 4.0) + added
}

/// The truth's closed-form part against the rim-rounded body, and the truth of a ball that
/// never rolls (r 0.9: the strip, `w - s` wide, is at least 0.98 wide all along) against the
/// closed form, as is the round built.
#[test]
fn the_partial_roll_truth_holds_where_nothing_rolls() {
    let (w0, w1, r) = (2.0, 4.0, 0.9);
    let s = (1.0 + 0.04_f64).sqrt();
    let rim = slanted_step(w0, w1);
    let body = 1900.0 - 5.0 * L * (8.0 - 3.0) - L * s * (1.0 - PI / 4.0);
    close(vol(&rim), body);
    let flat = body + L * r * r * (1.0 - PI / 4.0);
    assert!((partial_roll_truth(w0, w1, r) - flat).abs() <= 1e-9 * flat);
    let got = run(&rim, edge_at(&rim, 0.0, 0.0), r).unwrap();
    sound(&got.done.body);
    close(vol(&got.done.body), flat);
}

/// Row `PF1157`: the wall's foot rounded past the slanted strip's width over part of the edge
/// only. Toward `z = 0` the strip narrows below the ball's reach and the ball rolls on onto the
/// rim's round; toward `z = L` it rests on the strip. The pin builds these (its
/// `roll_over_tangent_edges` leaves a partial roll to its recovery after the trace,
/// `Recovery::segments`); here the plan rolls the whole length only where the contact is off
/// the strip at every section (`tangent_roll::off_all_along`), and the trace starts at the end
/// on the strip and swaps the support where the rail crosses onto the rim's round (the roll-on
/// pieces). Each is sound, its volume the independent truth [`partial_roll_truth`]; the pin's
/// volumes agree with it to 1e-9 (2->4 r2 1655.932264, 2.5->3.5 r2 1656.299389, r1.2
/// 1650.897356, r1.8 1654.526231). The pin refuses r1.5 (`TooLarge`, docs/12
/// `partial-roll-over-refused-between-built-sizes`); its truth is 1652.580390. A ball of
/// radius 1 rolls too, over the first 0.1 of the edge, where the strip is under 1 wide.
#[test]
fn a_round_past_a_slanted_strip_rolls_onto_the_rim_part_way() {
    for (w0, w1, r) in [
        (2.0, 4.0, 2.0),
        (2.5, 3.5, 2.0),
        (2.0, 4.0, 1.0),
        (2.0, 4.0, 1.2),
        (2.0, 4.0, 1.5),
        (2.0, 4.0, 1.8),
    ] {
        let rim = slanted_step(w0, w1);
        let got = run(&rim, edge_at(&rim, 0.0, 0.0), r)
            .unwrap_or_else(|e| panic!("{w0}->{w1} r{r}: {e:?}"));
        sound(&got.done.body);
        let truth = partial_roll_truth(w0, w1, r);
        let v = vol(&got.done.body);
        assert!(
            (v - truth).abs() <= 1e-7 * truth,
            "{w0}->{w1} r{r}: {v} vs truth {truth}"
        );
    }
}

/// Row `PF11284`: the same partial roll on an edge longer than twice the reach its first feet are
/// looked for in (6 at `r` 2). The run starts at the end on the strip, and those feet were
/// measured from the edge's middle, so past 12 long the start was dropped and the round refused.
/// The volume is the independent truth of the shorter body, at each length.
#[test]
fn a_round_past_a_long_slanted_strip_rolls_onto_the_rim_part_way() {
    for (len, w0, w1) in [
        (12.5, 2.0, 4.0),
        (40.0, 2.0, 4.0),
        (40.0, 4.0, 2.0),
        (200.0, 2.5, 3.5),
    ] {
        let rim = slanted_step_of(len, w0, w1);
        let got = run(&rim, edge_along(&rim, len, 0.0, 0.0), 2.0)
            .unwrap_or_else(|e| panic!("{len} long, {w0}->{w1}: {e:?}"));
        sound(&got.done.body);
        let truth = partial_roll_truth_of(len, w0, w1, 2.0);
        let v = vol(&got.done.body);
        assert!(
            (v - truth).abs() <= 1e-7 * truth,
            "{len} long, {w0}->{w1}: {v} vs truth {truth}"
        );
    }
}

/// Row `PF11284`: a round of 2 off both its faces, the top 1.5 wide to a sharp edge and the side
/// 1 high to a round of 4. The plan names one of the two, the top either way round, and the
/// crease trim cut the round straight through the side's round: 122.328434, clean. It is refused,
/// naming the smooth edge.
///
/// What the ball leaves is 113.407258, by hand in the section: it touches the top's line and the
/// round of 4 from inside, so its centre is 2 under the top and 2 from that round's centre
/// `(4, -1)`, and it takes what lies between the old outline and its circle, from its touch on
/// the round to the wall at x = 1.5. The new arc ends on that wall, 0.153 under the top: short of
/// x = 4 - sqrt 3 = 2.268, where the circle touches the top's line carried on. Building it
/// is row `PF11327`.
#[test]
fn a_round_off_a_sharp_face_and_a_smooth_one_does_not_cut_the_smooth_one_s_round() {
    for turned in [false, true] {
        let at = |x: f64, y: f64| if turned { [y, x] } else { [x, y] };
        let body = prism(&[
            at(0.0, -5.0),
            at(6.0, -5.0),
            at(6.0, -3.0),
            at(1.5, -3.0),
            at(1.5, 0.0),
            at(0.0, 0.0),
        ]);
        let [x, y] = at(0.0, -5.0);
        let rim = run(&body, edge_at(&body, x, y), 4.0).unwrap().done.body;
        // the smooth edge between the side and its round, 1 down
        let [x, y] = at(0.0, -1.0);
        let smooth = edge_at(&rim, x, y);
        let got = run(&rim, edge_at(&rim, 0.0, 0.0), 2.0).map(|b| vol(&b.done.body));
        assert!(
            matches!(
                &got,
                Err(InsertError::Unrolled {
                    why: RollWhy::Rollover { edge },
                    ..
                }) if *edge == smooth
            ),
            "{got:?}"
        );
    }
}

/// The whole-length roll is decided at the pin's sections (`sides_wholly_off`): sampled, and
/// recorded as owing `RollSections` (its certified "off the face all along" bound).
#[test]
fn the_whole_length_roll_owes_its_sections_proof() {
    use scx_num::cert::Owed;
    assert_eq!(scx_blend::ROLL_BASIS.owed(), Some(Owed::RollSections));
    assert!(
        Owed::RollSections
            .pin_method()
            .ends_with("tangent_rollover::sides_wholly_off")
    );
}

/// Row `PF1171` with a cylinder: between a plane and a cylinder on an axis parallel to it,
/// along a straight edge (a ruling), the centre curve is a line along the axis too, so the
/// part of the partial roll on the faces is the exact cylinder of the ball's radius, not a
/// net. The edge meets the arc wall at 45 degrees, so the foot of a ball of 1 is 2.41 out on
/// the strip, past the strip's flat at one end and short of it at the other.
#[test]
fn a_partial_roll_between_a_plane_and_a_cylinder_is_their_exact_cylinder() {
    use scx_surface::Surface;
    for (w0, w1) in [(2.0, 4.0), (2.5, 3.5)] {
        let rim = slanted_arc_step(w0, w1);
        let got = run(&rim, edge_at(&rim, 0.0, 0.0), 1.0).unwrap();
        let cylinders = got
            .done
            .body
            .faces()
            .filter(|f| {
                matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 1.0).abs() < 1e-12)
            })
            .count();
        // the rim's round of 1 and the round between the plane and the cylinder
        assert_eq!(
            cylinders, 2,
            "{w0}->{w1}: the rim round and the round on the faces"
        );
        sound(&got.done.body);
    }
}

/// Row `PF1171`: the part of a partial roll that runs between the two planes is their exact
/// cylinder of the ball's radius, not a net. The pin traces the centre curve from the end on
/// the faces; between two planes along a straight edge that curve is the edge's line moved,
/// so the run on the edge's own spine is the closed form (about 6x cheaper at r 2).
#[test]
fn a_partial_roll_between_two_planes_is_their_exact_cylinder() {
    use scx_surface::Surface;
    for (w0, w1) in [(2.0, 4.0), (2.5, 3.5)] {
        let rim = slanted_step(w0, w1);
        let got = run(&rim, edge_at(&rim, 0.0, 0.0), 2.0).unwrap();
        let cylinders = got
            .done
            .body
            .faces()
            .filter(|f| {
                matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 2.0).abs() < 1e-12)
            })
            .count();
        assert_eq!(cylinders, 1, "{w0}->{w1}: the round between the planes");
    }
}

/// Row `PF1157`'s test gap, a chamfer rolling part way: the slanted step's foot chamfered
/// equal `d` (a chord section) instead of rounded. Its foot is past the strip's flat toward
/// `z = 0` and on it toward `z = L`, so the chamfer rolls onto the rim round over part of the
/// edge, `d` along each face at every station (row `PF1992`).
///
/// Truth, apart from the kernel: in each plane square to the edge the foot `d` along the flat and
/// then along the round's ellipse (semi-axes `sqrt(1 + k^2)` and 1), the area under the chord by
/// Green's theorem, Gauss-Legendre along the edge split where the foot leaves the flat, the same
/// at 160 and 320 points. The strip 2 to 4 at `z = 0` lets the flat pass over the round up to
/// `d = 1.914421`, where the chord touches the round at its foot: 2 is refused, naming a size
/// under that, though farther along it fits. The pin sets the feet back from the point `d` off
/// both faces, and builds 2 on both (1665.830343, 1666.915566).
#[test]
fn a_chamfer_past_a_slanted_strip_rolls_onto_the_rim_part_way() {
    let chamfer = |rim: &Brep, d: f64| {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: vec![edge_at(rim, 0.0, 0.0)],
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        }];
        blend(rim, &asks, &mut cx).map(|b| b.done.body)
    };
    for (w0, w1, d, added) in [
        (2.0, 4.0, 1.5, 11.170_422_840),
        (2.0, 4.0, 1.9, 17.485_540_755),
        (2.5, 3.5, 2.0, 19.790_084_368),
    ] {
        let rim = slanted_step(w0, w1);
        let got = chamfer(&rim, d).unwrap_or_else(|e| panic!("{w0}->{w1} at {d}: {e:?}"));
        sound(&got);
        let v = vol(&got) - vol(&rim);
        assert!((v - added).abs() < 1e-4, "{w0}->{w1} at {d}: {v}");
    }
    let rim = slanted_step(2.0, 4.0);
    let got = chamfer(&rim, 2.0).map(|b| vol(&b));
    let Err(InsertError::Plan(PlanError::Trace {
        cause: TraceError::ChordCrosses {
            fits: Some(fits), ..
        },
        ..
    })) = got
    else {
        panic!("{got:?}");
    };
    assert!(fits < 1.914_421 && 1.914_421 - fits < 1e-4, "{fits}");
    // The size it names builds, with the same integral's volume: 17.728653346 at 1.91442, growing
    // by 16.8859 a millimetre there.
    let largest = chamfer(&rim, fits).unwrap();
    sound(&largest);
    let v = vol(&largest) - vol(&rim);
    let added = 17.728_653_346 + 16.8859 * (fits - 1.914_42);
    assert!((v - added).abs() < 1e-4, "at {fits}: {v}, not {added}");
}

/// Row `PF11637`: the same two feet chamfered by a radius. The chord stands where the ball touches the
/// rim's round, not the equal distance along the flat and on round it, so 2 builds on the strip 2 to
/// 4, and 3 on the straight one, where the equal chamfer's flat would dip under the round.
///
/// Truth, apart from the kernel: straight, the ball's centre stands `r1 + r` from the round's, and the
/// area under the chord is a polygon less the round's segment. Slanted, the chord's surface over the
/// `x, z` plane, the body's top taken off, integrated by Gauss-Legendre in 40 by 24 panels; within the
/// flat the triangle `r^2 / 2`.
#[test]
fn a_chamfer_by_a_radius_stands_where_the_ball_touches_the_rim_s_round() {
    let chamfer = |rim: &Brep, r: f64, proofs| {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: vec![edge_at(rim, 0.0, 0.0)],
            size: Size::Radius(mm(r)),
            section: Section::Chord,
        }];
        blend(rim, &asks, &mut cx).map(|b| b.done.body)
    };
    let straight = step(3.0, 2.0, 1.0).1;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (r, added) in [
            (0.8, 3.2),
            (1.5, 9.299_706_477),
            (2.0, 13.676_228_359),
            (2.9, 21.350_392_096),
            (3.0, 22.177_995_724),
        ] {
            let got = chamfer(&straight, r, proofs).unwrap_or_else(|e| panic!("{r}: {e:?}"));
            sound(&got);
            let v = vol(&got) - vol(&straight);
            assert!((v - added).abs() < 1e-6, "{proofs:?} {r}: {v}");
        }
        for (w0, w1, r, want) in [
            (2.0, 4.0, 1.5, 1_658.724_532_8),
            (2.0, 4.0, 1.9, 1_664.362_148_7),
            (2.0, 4.0, 2.0, 1_665.830_343_0),
            (2.5, 3.5, 2.0, 1_666.915_565_7),
        ] {
            let got = chamfer(&slanted_step(w0, w1), r, proofs);
            let got = got.unwrap_or_else(|e| panic!("{w0}->{w1} at {r}: {e:?}"));
            sound(&got);
            let v = vol(&got);
            assert!((v - want).abs() < 1e-4, "{proofs:?} {w0}->{w1} at {r}: {v}");
        }
    }
}

/// `body` with its rim's round (the cylinder of radius 1) written as the NURBS image of its
/// cylinder over its uv box: the same point set, a NURBS face beyond.
fn rim_as_nurbs(body: &Brep) -> Brep {
    use scx_surface::Surface;
    let face = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 1.0).abs() < 1e-12))
        .unwrap();
    let (id, over) = (face.id(), face.uv_box().unwrap());
    let image = face.surface().to_nurbs(&over).unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Row `PF1157`'s test gap, a NURBS face beyond: [`slanted_step`] with its rim round written
/// as NURBS. The wall's foot rounded 2 rolls part way onto it as onto the cylinder
/// ([`a_round_past_a_slanted_strip_rolls_onto_the_rim_part_way`]): sound, its volume the same
/// independent truth [`partial_roll_truth`].
#[test]
fn a_round_past_a_slanted_strip_rolls_part_way_onto_a_nurbs_rim() {
    for (w0, w1) in [(2.0, 4.0), (2.5, 3.5)] {
        let rim = rim_as_nurbs(&slanted_step(w0, w1));
        let got =
            run(&rim, edge_at(&rim, 0.0, 0.0), 2.0).unwrap_or_else(|e| panic!("{w0}->{w1}: {e:?}"));
        sound(&got.done.body);
        let truth = partial_roll_truth(w0, w1, 2.0);
        let v = vol(&got.done.body);
        assert!(
            (v - truth).abs() <= 1e-7 * truth,
            "{w0}->{w1}: {v} vs truth {truth}"
        );
    }
}

/// The block `w` wide below `y = 10`, the part above `y = 0` past the wall `x = f(z)` cut away:
/// `f` is the arc of the circle of radius 10 about `(x, z) = (10, 5)` over the whole length
/// (`chain` false: the wall bulges toward the rim at both ends), or `0` up to `z = 5` and that
/// arc after it (`chain` true: a plane wall running on tangent into the cylinder). The strip
/// beside the wall's foot is `w - f(z)` wide; its rim at `x = w` is rounded at 1.
fn curved_wall_step(w: f64, chain: bool) -> Brep {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::frame::Sense;
    use scx_num::vector3d::Vec3;
    let doc = Document::default();
    let block = prism(&[[-10.0, -5.0], [w, -5.0], [w, 10.0], [-10.0, 10.0]]);
    // the cutter as a prism along y over its (x, -z) profile
    let p = Point2::new;
    let mut segs = Vec::new();
    let start = if chain {
        segs.push(Segment::line(p(0.0, 5.0), p(0.0, -5.0)));
        p(0.0, -5.0)
    } else {
        p(10.0, 5.0)
    };
    segs.push(Segment::arc(
        p(10.0, -5.0),
        start,
        p(10.0, -15.0),
        Sense::Forward,
    ));
    segs.push(Segment::line(p(10.0, -15.0), p(20.0, -15.0)));
    segs.push(Segment::line(p(20.0, -15.0), p(20.0, 5.0)));
    segs.push(Segment::line(
        p(20.0, 5.0),
        if chain { p(0.0, 5.0) } else { p(10.0, 5.0) },
    ));
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cut = made::extrude(&region, &frame, Span::new(mm(0.0), mm(20.0)), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&block, &cut, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    run(&body, edge_at(&body, w, 0.0), 1.0).unwrap().done.body
}

/// The wall's foot of [`curved_wall_step`]: the edges whose middles lie on `y = 0` short of
/// the strip's flat end and off the end faces.
fn foot_edges(body: &Brep, w: f64) -> Vec<EdgeId> {
    body.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                (m.y.abs() < 1e-9 && m.x < w - 1.5 && 1e-6 < m.z && m.z < L - 1e-6)
                    .then_some(e.id())
            }
            EdgeShape::Collapsed => None,
        })
        .collect()
}

/// The volume of [`curved_wall_step`] with its wall's foot rounded `r`, by another route than
/// the blend's, as [`partial_roll_truth`]: the body in closed form, plus the material the
/// round adds, integrated over z-slices.
/// - The body: the block `15 (w + 10) L`, less the cut `10 ∫(w - f) dz` (the arc's integral in
///   closed form), less the rim round `L (1 - pi/4)`.
/// - The wall is a plane `x = 0` or the cylinder of radius 10 about the line `x = 10, z = 5`
///   along `y`, so the ball's centre is `r` from it, at `(b(t), c(t), t)`: `b = r` on the
///   plane, `b = 10 - sqrt((10 - r)^2 - (t - 5)^2)` on the cylinder; `c = r` while its foot
///   `x = b` is on the flat (`b <= w - 1`), else `1 + r` from the rim round's axis
///   (`x = w - 1, y = -1`), `c = -1 + sqrt((1 + r)^2 - (b - w + 1)^2)`.
/// - In the slice at `z`, the round's face is the envelope of the balls,
///   `y(x) = min_t [c(t) - sqrt(r^2 - (x - b(t))^2 - (z - t)^2)]` over the balls over the
///   point; the material it adds lies between the body's top and `y(x)`, from the wall
///   `x = f(z)` to where they touch.
/// - Composite Gauss-Legendre throughout: `x = f + u^2` at the wall, panels cut at the
///   flat's end, at the plane's end and where the roll starts; each minimum by a scan of the
///   balls and golden section about the least.
fn curved_wall_truth(w: f64, chain: bool, r: f64) -> f64 {
    // the balls scanned over the point before the golden section
    const N: u32 = 64;
    let on_plane = |t: f64| chain && t < 5.0;
    let f = |z: f64| {
        if on_plane(z) {
            0.0
        } else {
            10.0 - (100.0 - (z - 5.0) * (z - 5.0)).sqrt()
        }
    };
    let b = |t: f64| {
        if on_plane(t) {
            r
        } else {
            10.0 - ((10.0 - r) * (10.0 - r) - (t - 5.0) * (t - 5.0)).sqrt()
        }
    };
    let c = |t: f64| {
        let e = b(t) - (w - 1.0);
        if e <= 0.0 {
            r
        } else {
            -1.0 + ((1.0 + r) * (1.0 + r) - e * e).sqrt()
        }
    };
    let envelope = |x: f64, z: f64| {
        let low = |t: f64| {
            let h2 = r * r - (x - b(t)) * (x - b(t)) - (z - t) * (z - t);
            if h2 < 0.0 {
                f64::INFINITY
            } else {
                c(t) - h2.sqrt()
            }
        };
        let at = |i: u32| z - r + 2.0 * r * f64::from(i) / f64::from(N);
        let best = (0..=N)
            .min_by(|&i, &j| low(at(i)).total_cmp(&low(at(j))))
            .unwrap();
        if low(at(best)).is_infinite() {
            return f64::INFINITY;
        }
        least(
            low,
            at(best.saturating_sub(1)),
            at((best + 1).min(N)),
            1e-14,
        )
        .1
    };
    let top = |x: f64| {
        let q = x - (w - 1.0);
        if q <= 0.0 {
            0.0
        } else if q <= 1.0 {
            -1.0 + (1.0 - q * q).sqrt()
        } else {
            f64::NEG_INFINITY
        }
    };
    let area = |z: f64| {
        let wall = f(z);
        let gap = |x: f64| envelope(x, z) - top(x);
        let (xc, touch) = least(gap, wall + 0.3 * r, (wall + 2.0 * r).min(w) - 1e-9, 1e-12);
        assert!(touch.abs() < 1e-7, "{z} {xc} {touch}");
        let near_wall = |u: f64| 2.0 * u * gap(wall + u * u);
        let kink = w - 1.0;
        if wall < kink && kink < xc {
            integral(near_wall, 0.0, (kink - wall).sqrt(), 4) + integral(gap, kink, xc, 4)
        } else {
            integral(near_wall, 0.0, (xc - wall).sqrt(), 6)
        }
    };
    // where the roll starts: b(t) = w - 1 on the cylinder
    let d = w - 1.0 - 10.0;
    let reach = ((10.0 - r) * (10.0 - r) - d * d).max(0.0).sqrt();
    let mut cuts = vec![0.0, L];
    cuts.extend(
        [5.0 - reach, 5.0 + reach, 5.0]
            .into_iter()
            .filter(|z| 0.0 < *z && *z < L && (chain || *z != 5.0)),
    );
    cuts.sort_by(f64::total_cmp);
    let added: f64 = cuts
        .windows(2)
        .map(|ab| integral(area, ab[0], ab[1], 4))
        .sum();
    // `∫ sqrt(100 - u^2) du` from `u0` to `u1`
    let disc = |u0: f64, u1: f64| {
        let g = |u: f64| 0.5 * (u * (100.0 - u * u).sqrt() + 100.0 * fmath::asin(u / 10.0));
        g(u1) - g(u0)
    };
    let z0 = if chain { 5.0 } else { 0.0 };
    let f_integral = 10.0 * (L - z0) - disc(z0 - 5.0, L - 5.0);
    15.0 * (w + 10.0) * L - 10.0 * (w * L - f_integral) - L * (1.0 - PI / 4.0) + added
}

/// Row `PF1157`'s test gap, a roll at both ends of one edge: [`curved_wall_step`] with the
/// wall the arc over the whole length, so the strip, 4 wide in the middle, narrows to 2.66 at
/// both ends. A ball of 2 rests on the flat in the middle and rolls on onto the rim's round
/// toward both ends (past `|z - 5| > 3.87`), each end its own roll-on piece over the same
/// seam. Sound, its volume the independent truth [`curved_wall_truth`] and the pin's (pin
/// probe, blend-roll6: 1750.253148983871). A ball of 1 never rolls (pin 1743.495345179157).
/// At 1.5 the ball rolls over only the last 0.4 at each end, so that the end face cuts the
/// section where it starts to: the pin refuses it ("Unable to Process Rollover", between sizes
/// it builds, as docs/12 `partial-roll-over-refused-between-built-sizes`). Its volume is the
/// integral of [`curved_wall_truth`] with the balls over a point found from the spine's nearest
/// one, as a scan of equal steps finds none beside the wall at these sizes (#2724).
#[test]
fn a_round_past_a_strip_narrowing_at_both_ends_rolls_on_at_both() {
    let rim = curved_wall_step(4.0, false);
    for (r, pin) in [(2.0, 1_750.253_148_983_871), (1.0, 1_743.495_345_179_157)] {
        let got =
            run_all(&rim, foot_edges(&rim, 4.0), r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        sound(&got.done.body);
        let (v, truth) = (vol(&got.done.body), curved_wall_truth(4.0, false, r));
        assert!(
            (v - truth).abs() <= 1e-7 * truth,
            "r {r}: {v} vs truth {truth}"
        );
        assert!(
            (v - pin).abs() <= 1e-9 * pin,
            "r {r}: {v} vs the pin's {pin}"
        );
    }
    for (r, truth) in [
        (1.42, 1_745.790_343_150),
        (1.5, 1_746.318_339_335),
        (1.6, 1_747.019_014_673),
    ] {
        let got =
            run_all(&rim, foot_edges(&rim, 4.0), r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        sound(&got.done.body);
        let v = vol(&got.done.body);
        assert!((v - truth).abs() <= 1e-7, "r {r}: {v} vs truth {truth}");
    }
}

/// Row `PF1157`'s test gap, a chain rolling part way: [`curved_wall_step`] with the wall a
/// plane up to `z = 5` running on tangent into the arc, so the foot is a chain of a line and
/// an arc, and the strip narrows only along the arc's edge. A ball of 2 rolls on onto the
/// rim's round over the chain's last 1.13, part way along its second link. Sound, its volume
/// the independent truth [`curved_wall_truth`] and the pin's (pin probe, blend-roll6:
/// 1728.345602120237); a ball of 1 never rolls (pin 1721.747672589579).
#[test]
fn a_round_along_a_chain_rolls_on_part_way_along_its_last_link() {
    let rim = curved_wall_step(4.0, true);
    for (r, pin) in [(2.0, 1_728.345_602_120_237), (1.0, 1_721.747_672_589_579)] {
        let got =
            run_all(&rim, foot_edges(&rim, 4.0), r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        sound(&got.done.body);
        let (v, truth) = (vol(&got.done.body), curved_wall_truth(4.0, true, r));
        assert!(
            (v - truth).abs() <= 1e-7 * truth,
            "r {r}: {v} vs truth {truth}"
        );
        assert!(
            (v - pin).abs() <= 1e-9 * pin,
            "r {r}: {v} vs the pin's {pin}"
        );
    }
}

/// The quarter disc of radius `rb + w` from `z = 0` to `L`, the part above `z = 5` outside the
/// radius `rb` cut away: a quarter boss of radius `rb` on a quarter ring `w` wide, the ring's
/// rim at `rb + w` then rounded at 1 (a torus).
fn boss_on_ring(rb: f64, w: f64) -> Brep {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::frame::Sense;
    let doc = Document::default();
    let p = Point2::new;
    let a = rb + w;
    let quarter = Region::new(
        vec![
            Segment::line(p(0.0, 0.0), p(a, 0.0)),
            Segment::arc(p(0.0, 0.0), p(a, 0.0), p(0.0, a), Sense::Forward),
            Segment::line(p(0.0, a), p(0.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let quarter = made::extrude(&quarter, &Frame::WORLD, Span::new(mm(0.0), mm(L)), &doc)
        .unwrap()
        .body;
    let circle = |r: f64| {
        vec![
            Segment::arc(p(0.0, 0.0), p(r, 0.0), p(-r, 0.0), Sense::Forward),
            Segment::arc(p(0.0, 0.0), p(-r, 0.0), p(r, 0.0), Sense::Forward),
        ]
    };
    let ring = Region::new(circle(20.0), vec![circle(rb)], doc.resolution()).unwrap();
    let ring = made::extrude(&ring, &Frame::WORLD, Span::new(mm(5.0), mm(20.0)), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&quarter, &ring, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let rim = circle_edges(&body, a, 5.0);
    run_all(&body, rim, 1.0).unwrap().done.body
}

/// The edges of `body` on the circle of radius `r` about the `z` axis at height `z`.
fn circle_edges(body: &Brep, r: f64, z: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                ((m.x * m.x + m.y * m.y).sqrt() - r).abs() < 1e-9 && (m.z - z).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// `body`'s edges `edges` rounded `r` together.
fn run_all(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    blend(body, &asks, &mut cx)
}

/// `∮ ρ²/2 dz` along the segment from `a` to `b` in the `(ρ, z)` half-plane: by Green's
/// theorem, summed round a region anticlockwise, `∫∫ ρ dA`, its volume about the axis over
/// `2 pi`.
fn moment_line(a: (f64, f64), b: (f64, f64)) -> f64 {
    (b.1 - a.1) * (a.0 * a.0 + a.0 * b.0 + b.0 * b.0) / 6.0
}

/// [`moment_line`] along the arc about `c` of radius `r` from angle `t0` to `t1`.
fn moment_arc(c: (f64, f64), r: f64, t0: f64, t1: f64) -> f64 {
    let (s, sin3) = (fmath::sin, |t: f64| {
        fmath::sin(t) * fmath::sin(t) * fmath::sin(t)
    });
    let g = |t: f64| {
        c.0 * c.0 * s(t)
            + 2.0 * c.0 * r * (0.5 * t + 0.25 * s(2.0 * t))
            + r * r * (s(t) - sin3(t) / 3.0)
    };
    0.5 * r * (g(t1) - g(t0))
}

/// The volume of [`boss_on_ring`] with the boss's foot rounded `r`, in closed form by Pappus
/// over the quarter turn: the disc and the boss, less the rim round's section turned, plus
/// the round's (the end faces hold the axis, so each cuts the round square to its circles). The round's
/// section is [`changed`]'s about the boss's wall: where the ball is wider than the ring's
/// flat (`r > w - 1`) it rolls off the ring onto the torus, its centre `1 + r` from the
/// torus's circle; else it rests on the flat.
fn boss_on_ring_truth(rb: f64, w: f64, r: f64) -> f64 {
    let a = rb + w;
    let rim = (a - 1.0, 4.0);
    let rim_cut = moment_line((a, 4.0), (a, 5.0))
        + moment_line((a, 5.0), (a - 1.0, 5.0))
        + moment_arc(rim, 1.0, PI / 2.0, 0.0);
    let corner = (rb, 5.0);
    let round = if r <= w - 1.0 {
        let ball = (rb + r, 5.0 + r);
        moment_line(corner, (rb + r, 5.0))
            + moment_arc(ball, r, -PI / 2.0, -PI)
            + moment_line((rb, ball.1), corner)
    } else {
        let e = rb + r - rim.0;
        let cz = rim.1 + ((1.0 + r) * (1.0 + r) - e * e).sqrt();
        let ball = (rb + r, cz);
        let tt = fmath::atan2(cz - rim.1, e);
        moment_line(corner, (rim.0, 5.0))
            + moment_arc(rim, 1.0, PI / 2.0, tt)
            + moment_arc(ball, r, tt - PI, -PI)
            + moment_line((rb, cz), corner)
    };
    0.25 * (PI * (a * a + rb * rb) * 5.0 + 2.0 * PI * (round - rim_cut))
}

/// The revolved roll-over off the plane (the `tangent_roll` queue's plane side): a quarter boss
/// of radius 3 on a quarter ring 2.5 wide whose rim is rounded 1, the boss's foot rounded `r`.
/// The plane and the boss's cylinder turn into themselves about the axis, so the ball's foot
/// on the ring's plane runs the circle about the axis through the middle's; no edge of the
/// ring comes near that circle, so the foot off the flat at the middle is off it all along:
/// at 2 and 2.5 the ball rolls off the ring onto the torus, decided without the pin's sections
/// (`tangent_roll`'s `a_roll_off_a_ring_about_its_boss_is_proved_without_the_sections`); at 1
/// it rests on the flat. Each is sound, its volume the
/// closed form [`boss_on_ring_truth`] and the pin's (pin probe, blend-roll6: 153.442242902822,
/// 156.564587261046 and 158.096923316642).
#[test]
fn a_round_past_a_ring_rolls_onto_its_torus_all_along() {
    let rim = boss_on_ring(3.0, 2.5);
    close(vol(&rim), boss_on_ring_truth(3.0, 2.5, 0.0));
    for (r, pin) in [
        (1.0, 153.442_242_902_822),
        (2.0, 156.564_587_261_046),
        (2.5, 158.096_923_316_642),
    ] {
        let got = run_all(&rim, circle_edges(&rim, 3.0, 5.0), r)
            .unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        sound(&got.done.body);
        let (v, truth) = (vol(&got.done.body), boss_on_ring_truth(3.0, 2.5, r));
        assert!(
            (v - truth).abs() <= 1e-9 * truth,
            "r {r}: {v} vs truth {truth}"
        );
        assert!(
            (v - pin).abs() <= 1e-9 * pin,
            "r {r}: {v} vs the pin's {pin}"
        );
    }
}

/// The bar `3 x 3` in section, its edges at `(3, 0)` and `(0, 3)` rounded `r1 = 2`: each
/// face beside the corner edge at the origin is a strip `1` wide that runs on tangent into a
/// rim round.
fn rimmed_bar() -> Brep {
    let bar = prism(&[[0.0, 0.0], [3.0, 0.0], [3.0, 3.0], [0.0, 3.0]]);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![edge_at(&bar, 3.0, 0.0), edge_at(&bar, 0.0, 3.0)],
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    }];
    blend(&bar, &asks, &mut cx).unwrap().done.body
}

/// The section [`rimmed_bar`]'s corner round `r` takes away when its ball rolls over both
/// strips at once, inside both rims (centres `(1, 2)` and `(2, 1)`, radius 2): the ball's
/// centre is `2 - r` from both rim axes, on `y = x` nearer the corner, and the region is the
/// corner, the strips, each rim's arc to its contact and the ball's arc between the contacts
/// (Green's theorem, closed form). `None` where no such ball exists (`r` above
/// `2 - sqrt(2) / 2`): the two rolled sides carry no ball together.
fn both_rolled(r: f64) -> Option<f64> {
    let (c1, c2, q) = ((1.0, 2.0), (2.0, 1.0), 2.0 - r);
    // (t - 1)^2 + (t - 2)^2 = q^2, the root nearer the corner
    let disc = 9.0 - 2.0 * (5.0 - q * q);
    if disc < 0.0 {
        return None;
    }
    let t = (3.0 - disc.sqrt()) / 2.0;
    let ball = (t, t);
    let t1 = fmath::atan2(t - c1.1, t - c1.0);
    let t2 = fmath::atan2(t - c2.1, t - c2.0);
    let total = line((0.0, 0.0), (1.0, 0.0))
        + arc(c1, 2.0, -PI / 2.0, t1)
        + arc(ball, r, t1, t2 - 2.0 * PI)
        + arc(c2, 2.0, t2, PI)
        + line((0.0, 1.0), (0.0, 0.0));
    Some(total)
}

/// The pin's `carried` (the joint test of `rails_wholly_past`) and its closed form
/// (`tangent_rollover_supports`) on a lone straight round: both sides of the corner edge of
/// [`rimmed_bar`] roll over at once. At `r = 1.2` the ball rolls inside both rims together:
/// the round builds at the pin's volume (68.849033180594) and its closed form
/// ([`both_rolled`]). The chamfer's feet lie 1.2 round each side from the edge (ruling D59);
/// the pin's are those of the ball's centre (59.190913877720, a foot 1.6 round). From `r = 1.3` (past `2 - sqrt(2) / 2`) each side alone would roll but
/// no ball touches both rims: the pin refuses (a fillet surface failure) and so does scx, at
/// the trace's first station.
#[test]
fn a_round_rolls_over_both_strips_at_once_inside_both_rims() {
    let bar = rimmed_bar();
    let base = vol(&bar);
    assert!((base - L * (1.0 + 2.0 * PI)).abs() < 1e-9, "base {base}");
    let e = edge_at(&bar, 0.0, 0.0);
    let got = run(&bar, e, 1.2).unwrap();
    sound(&got.done.body);
    let v = vol(&got.done.body);
    let truth = base - L * both_rolled(1.2).unwrap();
    assert!((v - truth).abs() <= 1e-9 * truth, "{v} vs truth {truth}");
    assert!((v - 68.849_033_180_594).abs() <= 1e-9 * v, "{v} vs the pin");
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Equal(mm(1.2))),
        section: Section::Chord,
    }];
    let chamfered = blend(&bar, &asks, &mut cx).unwrap();
    sound(&chamfered.done.body);
    let v = vol(&chamfered.done.body);
    // each foot 1.2 along its strip and rim round (ruling D59), the section between them the
    // polygon of the corner, the strips' ends and the feet with the rims' two segments
    let t = 0.1;
    let (x, y) = (1.0 + 2.0 * fmath::sin(t), 2.0 * (1.0 - fmath::cos(t)));
    let taken = 0.5 * (x * x - y * y + 2.0 * y) + 4.0 * (t - fmath::sin(t));
    let truth = base - L * taken;
    assert!(
        (v - truth).abs() <= 1e-9 * v,
        "chamfer {v} vs the held feet's {truth}"
    );
    for r in [1.3, 1.4, 1.6] {
        assert!(both_rolled(r).is_none(), "r {r}");
        assert!(run(&bar, e, r).is_err(), "r {r}");
    }
}

/// A block `h` high whose front bows out by `bow` over its half width `w`, back at `-depth`: the
/// front's upright corners rounded `upright`, its lower rim, front and sides, then rounded `low`.
struct BowedBlock {
    depth: f64,
    w: f64,
    bow: f64,
    h: f64,
    upright: f64,
    low: f64,
}

impl BowedBlock {
    /// The front arc's radius, half the angle left of it between the corners, and where the
    /// corners' arcs are centred along the block.
    fn front(&self) -> (f64, f64, f64) {
        let big = (self.w * self.w + self.bow * self.bow) / (2.0 * self.bow);
        let (side, arm) = (self.w - self.upright, big - self.upright);
        let along = (arm * arm - side * side).sqrt();
        (big, fmath::atan2(side, along), along - big)
    }

    /// The edges at height `z` but the back's.
    fn rim(&self, body: &Brep, z: f64) -> Vec<EdgeId> {
        body.edges()
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let m = curve.point(interval.mid());
                    (m.z - z).abs() < 1e-9 && m.x > 1e-6 - self.depth
                }
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect()
    }

    fn body(&self) -> Brep {
        let doc = Document::default();
        let p = Point2::new;
        let (w, back, side) = (self.w, -self.depth, -self.bow);
        let region = Region::new(
            vec![
                Segment::arc(
                    p(-self.front().0, 0.0),
                    p(side, -w),
                    p(side, w),
                    scx_num::frame::Sense::Forward,
                ),
                Segment::line(p(side, w), p(back, w)),
                Segment::line(p(back, w), p(back, -w)),
                Segment::line(p(back, -w), p(side, -w)),
            ],
            vec![],
            doc.resolution(),
        )
        .unwrap();
        let span = Span::new(mm(0.0), mm(self.h));
        let block = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let corners = self.rim(&block, 0.5 * self.h);
        let block = run_all(&block, corners, self.upright).unwrap().done.body;
        let lower = self.rim(&block, 0.0);
        run_all(&block, lower, self.low).unwrap().done.body
    }

    /// The ball of `r` under the top and inside the lower round: how far its centre stands ahead
    /// of the lower round's, and the way from the one to the other.
    fn ball(&self, r: f64) -> (f64, f64) {
        let (apart, down) = (self.low - r, self.h - r - self.low);
        let ahead = (apart * apart - down * down).sqrt();
        (ahead, fmath::atan2(down, ahead))
    }

    /// Its volume with the upper rim rounded `r` onto the lower round. At each height the section
    /// is the outline moved in by one `d`; the outline is tangent all along, meets the back square
    /// and turns by `pi`, so that section's area is `A - P d + pi/2 d^2`, and `d` follows the lower
    /// round's circle, then the ball's.
    fn volume(&self, r: f64) -> f64 {
        let (big, bend, corner) = self.front();
        let (w, c, back) = (self.w, self.upright, -self.depth);
        let rest = PI / 2.0 - bend;
        let around = 2.0 * (corner - back + c * rest + big * bend);
        let meet = (big * fmath::cos(bend) - big, big * fmath::sin(bend));
        let half = [
            (back, 0.0),
            (-big, 0.0),
            meet,
            (corner, w - c),
            (corner, w),
            (back, w),
            (back, 0.0),
        ]
        .windows(2)
        .map(|s| line(s[0], s[1]))
        .sum::<f64>()
            + 0.5 * (big * big * bend + c * c * rest);
        // `d = m - s cos t`, `z = .. + s sin t`
        let slab = |m: f64, s: f64, t0: f64, t1: f64| {
            let g = |t: f64| {
                let (one, two) = (fmath::sin(t), 0.5 * t + 0.25 * fmath::sin(2.0 * t));
                let three = one - one * one * one / 3.0;
                let d = s * (m * one - s * two);
                let square = s * (m * m * one - 2.0 * m * s * two + s * s * three);
                PI / 2.0 * square - around * d
            };
            g(t1) - g(t0)
        };
        let (ahead, turn) = self.ball(r);
        2.0 * half * self.h
            + slab(self.low, self.low, -PI / 2.0, turn)
            + slab(self.low - ahead, r, turn, PI / 2.0)
    }

    /// What is wrong with `body`'s upper rim rounded `r`: a refusal, a foot of the ball on the
    /// front's middle section that no edge passes, or the volume.
    fn wrong(&self, body: &Brep, r: f64, proofs: Proofs) -> Vec<String> {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: self.rim(body, self.h),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let got = match blend(body, &asks, &mut cx) {
            Ok(got) => got.done.body,
            Err(e) => return vec![format!("{r} {proofs:?}: {e:?}")],
        };
        sound(&got);
        let zone = doc.resolution().zone().mm();
        let (ahead, turn) = self.ball(r);
        let mut wrong = Vec::new();
        let feet = [
            (ahead - self.low, self.h),
            (
                self.low * (fmath::cos(turn) - 1.0),
                self.low * (1.0 + fmath::sin(turn)),
            ),
        ];
        for (x, z) in feet {
            let foot = Point3::new(x, 0.0, z);
            let off = got
                .edges()
                .filter_map(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        Some((curve.point(interval.mid()) - foot).length())
                    }
                    EdgeShape::Collapsed => None,
                })
                .fold(f64::INFINITY, f64::min);
            if off > zone {
                wrong.push(format!("{r} {proofs:?}: {off:e} from the foot {foot:?}"));
            }
        }
        let (v, truth) = (vol(&got), self.volume(r));
        println!("{r} {proofs:?}: {v} by hand {truth}");
        if (v - truth).abs() > 1e-6 * truth {
            wrong.push(format!("{r} {proofs:?}: volume {v} vs {truth}"));
        }
        wrong
    }
}

/// A ball of 3.461 to 3.577 under the top of a block of 7.21 stands on the top and inside the lower
/// round of 6.06 all along its bowed front, corners and sides.
#[test]
fn a_round_near_half_the_height_rolls_onto_the_lower_rim_s_round() {
    let block = BowedBlock {
        depth: 14.43,
        w: 11.56,
        bow: 3.613,
        h: 7.21,
        upright: 7.87,
        low: 6.06,
    };
    let body = block.body();
    let wrong: Vec<String> = [3.461, 3.533, 3.577]
        .into_iter()
        .flat_map(|r| [(r, Proofs::Prove), (r, Proofs::Sample)])
        .flat_map(|(r, proofs)| block.wrong(&body, r, proofs))
        .collect();
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The same up to half the height, where the ball stands on the lower round's end and the two places
/// it could stand at meet: short of it the right one is found, and from it on the round is refused.
#[test]
fn a_round_up_to_half_the_height_finds_the_lower_round_s_own_side() {
    let block = BowedBlock {
        depth: 14.43,
        w: 11.56,
        bow: 3.613,
        h: 7.21,
        upright: 7.87,
        low: 6.06,
    };
    let body = block.body();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for r in [1.2, 3.2, 3.6, 3.6046] {
            let wrong = block.wrong(&body, r, proofs);
            assert!(wrong.is_empty(), "{wrong:#?}");
        }
    }
    for r in [3.605, 3.64] {
        assert!(run_all(&body, block.rim(&body, block.h), r).is_err(), "{r}");
    }
}
