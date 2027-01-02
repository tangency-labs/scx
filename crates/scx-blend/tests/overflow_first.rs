// Written for solidcorex. Apache-2.0.
//! Row `PF1271`, the pin's overflow-first route (solidcore-ops `blend.rs` `overflow_first`):
//! its tests in `wr634_overflow_first.rs` and `blend_overflow_first.rs` carried to scx.
//!
//! The pin classifies each asked edge alone in a probe session (`set_classify_only`, read back
//! with `overflow_edges`) and blends the edges whose rounds overflow both alone and in the
//! call of every edge first. scx reads the same from [`plan`]: a chain whose round is wider
//! than its faces all across is [`Overflow::Off`], read from its own edge, faces and size, so
//! the plan of one ask is the pin's classification alone and the plan of all asks its
//! classification together, with nothing built.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{
    BlendAsk, BlendOptions, EdgeOverflow, InsertError, Overflow, Size, blend, blend_with, plan,
};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings, mut scratch, stop) = (
        Document::default(),
        Settings::new(),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }
}

/// The edges of `body` whose middle passes `at`.
fn edges_where(body: &Brep, at: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|t| at(curve.point(*t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The chains of `asks` on `body` that `plan` names [`Overflow::Off`], by ask.
fn off_asks(body: &Brep, asks: &[BlendAsk]) -> Vec<usize> {
    let p = plan(
        body,
        asks,
        Length::from_mm(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let mut off: Vec<usize> = p
        .overflows()
        .iter()
        .filter_map(|o| match *o {
            Overflow::Off { chain, .. } => p.chains().get(chain).map(scx_blend::Planned::ask),
            _ => None,
        })
        .collect();
    off.sort_unstable();
    off.dedup();
    off
}

/// The cube [0, 20]^3 and its edges at the origin along x, y and z.
fn cube_corner() -> (Brep, [Vec<EdgeId>; 3]) {
    let doc = Document::default();
    let q = Point2::new;
    let square = vec![
        Segment::line(q(0.0, 0.0), q(20.0, 0.0)),
        Segment::line(q(20.0, 0.0), q(20.0, 20.0)),
        Segment::line(q(20.0, 20.0), q(0.0, 20.0)),
        Segment::line(q(0.0, 20.0), q(0.0, 0.0)),
    ];
    let region = Region::new(square, vec![], doc.resolution()).unwrap();
    let cube = extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let x = edges_where(&cube, |q| q.y.abs() < 1e-9 && q.z.abs() < 1e-9);
    let y = edges_where(&cube, |q| q.x.abs() < 1e-9 && q.z.abs() < 1e-9);
    let z = edges_where(&cube, |q| q.x.abs() < 1e-9 && q.y.abs() < 1e-9);
    (cube, [x, y, z])
}

/// The pin's `classify_only_stops_after_classification_and_reports_overflowing_edges`: each
/// of the cube corner's edges alone, only the R21 on x overflows its faces; R5 on y or z fits.
/// The pin's probe session stops after classifying and builds nothing; scx's plan builds
/// nothing by construction (the body is borrowed), so the cube is unchanged.
#[test]
fn each_edge_alone_only_the_round_wider_than_its_faces_overflows() {
    let (cube, [x, y, z]) = cube_corner();
    assert_eq!(off_asks(&cube, &[round(x, 21.0)]), [0]);
    for e in [y, z] {
        assert!(off_asks(&cube, &[round(e, 5.0)]).is_empty());
    }
    assert_eq!(cube.faces().count(), 6);
    assert!((vol(&cube) - 8000.0).abs() < 1e-6);
}

/// The pin's `overflow_first_stops_when_blends_of_several_edges_overflow` and
/// `hooks_off_change_nothing`: the corner's three asks together name the R21 as overflowing,
/// and one edge alone is never held back by overflow-first: R21 alone on x is built. (The
/// pin's hooks-off run blends the three without the stop; scx has no hooks, its one call is
/// `consumed.rs`'s
/// `a_round_wider_than_its_faces_goes_first_and_the_edges_it_takes_are_carried`.)
#[test]
fn several_asks_together_name_the_overflowing_round_and_one_alone_builds() {
    let (cube, [x, y, z]) = cube_corner();
    let asks = [round(x.clone(), 21.0), round(y, 5.0), round(z, 5.0)];
    assert_eq!(off_asks(&cube, &asks), [0]);
    let made = with_cx(|cx| blend(&cube, &[round(x, 21.0)], cx).unwrap());
    assert!(vol(&made.done.body) < 8000.0);
}

/// A 60 x 40 plate with corners of radius 8, `h` thick, and its top outline: four sides and
/// four corner arcs, one tangent chain (the pin's `rounded_plate`, solidcraft #10843: a mask's
/// 1.1 rim with a 1.3 round round its top).
fn rounded_plate(h: f64) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let q = Point2::new;
    let arc = |c: [f64; 2], a: [f64; 2], b: [f64; 2]| {
        Segment::arc(q(c[0], c[1]), q(a[0], a[1]), q(b[0], b[1]), Sense::Forward)
    };
    let outline = vec![
        Segment::line(q(-22.0, -20.0), q(22.0, -20.0)),
        arc([22.0, -12.0], [22.0, -20.0], [30.0, -12.0]),
        Segment::line(q(30.0, -12.0), q(30.0, 12.0)),
        arc([22.0, 12.0], [30.0, 12.0], [22.0, 20.0]),
        Segment::line(q(22.0, 20.0), q(-22.0, 20.0)),
        arc([-22.0, 12.0], [-22.0, 20.0], [-30.0, 12.0]),
        Segment::line(q(-30.0, 12.0), q(-30.0, -12.0)),
        arc([-22.0, -12.0], [-30.0, -12.0], [-22.0, -20.0]),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let plate = extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(h)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let top = edges_where(&plate, |p| (p.z - h).abs() < 1e-9);
    assert_eq!(top.len(), 8);
    (plate, top)
}

/// The pin's `round_section`: the area a round of radius `r` takes off a right-angled edge of
/// a wall `h` high, and its first moment about the wall, the arc cut at the wall's foot past
/// `r = h`.
fn round_section(r: f64, h: f64) -> (f64, f64) {
    let a = (r - h).max(0.0);
    let f = |t: f64| (t * (r * r - t * t).sqrt() + r * r * fmath::asin(t / r)) / 2.0;
    let under = std::f64::consts::PI * r * r / 4.0 - f(a);
    let area = r * (r - a) - under;
    let moment = (2.0 * r * r * (r - a) - (r * r * r - a * a * a) / 3.0 - 2.0 * r * under) / 2.0;
    (area, moment)
}

/// The pin's `rounded_plate_volume`: the sides, 136 long, each lose the section; the corner
/// arcs lose it turned about their axes (Pappus).
fn rounded_plate_volume(r: f64, h: f64) -> f64 {
    use std::f64::consts::PI;
    let (area, moment) = round_section(r, h);
    h * (2400.0 - (4.0 - PI) * 64.0) - 136.0 * area - 2.0 * PI * (8.0 * area - moment)
}

/// The pin's `a_plate_s_whole_top_rounded_past_its_thickness_is_trimmed_at_its_bottom`
/// (solidcraft #10843): the 1.1 plate's top outline rounded in one call, asked as one ask of
/// the chain and (as the pin asks it) one ask per edge. In the pin a corner arc classified
/// alone fails in its trace (unclassified) and so goes as the whole call found it, with the
/// others, in one pass. scx reads each chain's overflow from its own geometry in the plan,
/// so no ask is unclassified and the asks go together: at 1.0 and 1.1 (the round on the
/// walls) the body is the closed form, nothing removed.
///
/// Past the thickness (1.3, 2.0) the pin builds each round over the wall's foot, trimmed
/// where it crosses the bottom face, at the closed form; so does scx (row `PF1299`): the plan
/// reads the chain off its walls, and the crease trim cuts each link's region at the plain
/// joins between the side walls and the corner cylinders, each wall the ball is off.
#[test]
fn a_plate_s_whole_top_rounded_past_its_thickness_is_trimmed_at_its_bottom() {
    let h = 1.1;
    for r in [1.0, 1.1, 1.3, 2.0] {
        let (plate, top) = rounded_plate(h);
        let one = vec![round(top.clone(), r)];
        let each: Vec<BlendAsk> = top.iter().map(|&e| round(vec![e], r)).collect();
        for asks in [one, each] {
            let n = asks.len();
            let got = with_cx(|cx| {
                let made = blend(&plate, &asks, cx)?;
                let report = scx_check::check(&made.done.body, cx, Scope::Import).unwrap();
                assert_eq!(report.class, Class::Solid, "r {r} x{n}: {report:?}");
                Ok::<_, InsertError>(made)
            });
            let made = got.unwrap_or_else(|e| panic!("r {r} x{n}: {e:?}"));
            let (v, want) = (vol(&made.done.body), rounded_plate_volume(r, h));
            assert!(
                (v - want).abs() <= 1e-12 * want,
                "r {r} x{n}: {v}, want {want}"
            );
        }
    }
}

/// The plate's top edges of [`rounded_plate`] (h = 1.1) at the front side y = -20 and at the
/// corner arc about (22, -12).
fn front_and_arc(plate: &Brep, h: f64) -> [EdgeId; 2] {
    let front = edges_where(plate, |p| {
        (p.z - h).abs() < 1e-9 && (p.y + 20.0).abs() < 1e-9
    });
    let arc = edges_where(plate, |p| {
        (p.z - h).abs() < 1e-9 && p.x >= 22.0 - 1e-9 && p.y <= -12.0 + 1e-9
    });
    assert_eq!((front.len(), arc.len()), (1, 1));
    [front[0], arc[0]]
}

/// The pin's `a_plate_s_corner_arc_alone_reports_the_radius_that_fits` (pin #10843's plate):
/// one corner arc of the 1.1 plate rounded alone. Past the thickness the pin's trace has no
/// section on the faces, and it refuses 1.2 and 1.3 `TooLarge` (`RailLeavesFace`) naming the
/// thickness less its fit margin, 1.09 (`fit_size::unseeded_wall_fit`). scx builds them:
/// the round over the wall's foot, trimmed where it crosses the bottom face and capped at
/// both smooth vertices, takes its section turned a quarter about the arc's axis (Pappus,
/// `(pi / 2) (8 area - moment)`). 1.09 builds to it in both. The front side alone builds 1.09
/// to the pin's 12.116980278 (its ends run on past the smooth vertices).
#[test]
fn a_plate_s_corner_arc_alone_past_its_thickness_builds_trimmed_at_its_bottom() {
    use std::f64::consts::FRAC_PI_2;
    let h = 1.1;
    let (plate, _) = rounded_plate(h);
    let [front, arc] = front_and_arc(&plate, h);
    let before = vol(&plate);
    for r in [1.09, 1.2, 1.3] {
        let made = with_cx(|cx| blend(&plate, &[round(vec![arc], r)], cx))
            .unwrap_or_else(|e| panic!("arc r {r}: {e:?}"));
        let class = with_cx(|cx| {
            scx_check::check(&made.done.body, cx, Scope::Import)
                .unwrap()
                .class
        });
        assert_eq!(class, Class::Solid, "arc r {r}");
        let (area, moment) = round_section(r, h);
        let want = FRAC_PI_2 * (8.0 * area - moment);
        let took = before - vol(&made.done.body);
        assert!(
            (took - want).abs() <= 1e-9,
            "arc r {r}: took {took}, want {want}"
        );
    }
    let made = with_cx(|cx| blend(&plate, &[round(vec![front], 1.09)], cx)).unwrap();
    let took = before - vol(&made.done.body);
    assert!(
        (took - 12.116_980_278).abs() <= 1e-8,
        "front 1.09: took {took}"
    );
}

/// Each corner arc of the 1.1 plate rounded 1.09 alone, on the top and on the bottom, takes the same.
/// The wall goes on over a smooth edge into a flat side at either end of the arc, which is no end face
/// that cuts the round there (#2724).
#[test]
fn each_corner_arc_of_a_plate_alone_takes_the_same() {
    let (h, r) = (1.1, 1.09);
    let (plate, _) = rounded_plate(h);
    let before = vol(&plate);
    let (area, moment) = round_section(r, h);
    let want = std::f64::consts::FRAC_PI_2 * (8.0 * area - moment);
    for z in [0.0, h] {
        let arcs = edges_where(&plate, |p| {
            (p.z - z).abs() < 1e-9 && p.x.abs() >= 22.0 - 1e-9 && p.y.abs() >= 12.0 - 1e-9
        });
        assert_eq!(arcs.len(), 4);
        for arc in arcs {
            let made = with_cx(|cx| blend(&plate, &[round(vec![arc], r)], cx))
                .unwrap_or_else(|e| panic!("{arc:?} at {z}: {e:?}"));
            let took = before - vol(&made.done.body);
            assert!(
                (took - want).abs() <= 1e-9,
                "{arc:?} at {z}: took {took}, want {want}"
            );
        }
    }
}

/// The double-exponential (tanh-sinh) rule for `f` over `[a, b]`: exact to rounding for
/// the integrands below, whose square-root ends it absorbs.
fn tanh_sinh(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    use std::f64::consts::FRAC_PI_2;
    let (n, h) = (400_i32, 6.0 / 400.0);
    let (mid, half) = ((a + b) / 2.0, (b - a) / 2.0);
    let mut sum = 0.0;
    for k in -n..=n {
        let t = f64::from(k) * h;
        let u = FRAC_PI_2 * fmath::sinh(t);
        let x = fmath::tanh(u);
        if x.abs() >= 1.0 {
            continue;
        }
        sum += FRAC_PI_2 * fmath::cosh(t) / (fmath::cosh(u) * fmath::cosh(u)) * f(mid + half * x);
    }
    sum * h * half
}

/// What the front side's top edge (`y = -20`, `z = h`) rounded alone at `r` takes off the
/// plate when its region runs on straight past both smooth vertices: the round's section at
/// each `y` (its height above the arc, cut at the bottom past `r = h`) times the plate's
/// length along x there, `2 (22 + sqrt(64 - (y + 12)^2))`.
fn front_run_on(r: f64, h: f64) -> f64 {
    let (cy, cz) = (r - 20.0, h - r);
    let along = |y: f64| 2.0 * (22.0 + (64.0 - (y + 12.0) * (y + 12.0)).max(0.0).sqrt());
    let high = |y: f64| {
        let top = cz + (r * r - (y - cy) * (y - cy)).max(0.0).sqrt();
        (h - top.max(0.0)).max(0.0)
    };
    let f = |y: f64| along(y) * high(y);
    if r > h {
        // the arc meets the bottom where its height is the whole wall's
        let y0 = cy - (r * r - (r - h) * (r - h)).sqrt();
        tanh_sinh(f, -20.0, y0) + tanh_sinh(f, y0, cy)
    } else {
        tanh_sinh(f, -20.0, cy)
    }
}

/// Rows `PF1854`, `PF1855` (pin #10843's plate). The front side's top edge rounded alone past
/// the thickness: the plan has its round off the side wall, which runs on smoothly into the
/// corners' cylinders, the round's end faces. The crease trim refused it (`Rollover` at the
/// wall's edge into the cylinder, then `Cap` there, the run-on asking a convex edge where the
/// edge is smooth). It now runs the region on past both ends as at 1.09 and 1.1, to the
/// run-on's quadrature: at 1.2 the pin's 14.732229049; past it, where the pin refuses
/// `TooLarge` 1.09, on to 2. The corner arc rounded at exactly the thickness (its wall rail on
/// the wall's bottom edge) was refused at its smooth vertices (`AtSmooth`, no cap: the cap's
/// spoke down the wall is the whole edge there); it builds the pin's 3.162867624, Pappus. All that is
/// asked to roll past the wall's bottom edge; by default the front's round keeps that edge and ends square
/// at both vertices, the plate's corner arcs no bar (row `PF9623`), where the pin rolls past.
#[test]
fn a_plate_s_side_or_arc_alone_at_or_past_its_thickness_builds() {
    use std::f64::consts::FRAC_PI_2;
    let h = 1.1;
    let (plate, _) = rounded_plate(h);
    let [front, arc] = front_and_arc(&plate, h);
    let before = vol(&plate);
    let took = |e: EdgeId, r: f64, edge_overflow: EdgeOverflow| {
        let options = BlendOptions {
            edge_overflow,
            ..BlendOptions::default()
        };
        let made = with_cx(|cx| blend_with(&plate, &[round(vec![e], r)], &options, cx))
            .unwrap_or_else(|x| panic!("r {r}: {x:?}"));
        let class = with_cx(|cx| {
            scx_check::check(&made.done.body, cx, Scope::Import)
                .unwrap()
                .class
        });
        assert_eq!(class, Class::Solid, "r {r}");
        before - vol(&made.done.body)
    };
    for r in [1.09, 1.1, 1.2, 1.3, 2.0] {
        let (got, want) = (took(front, r, EdgeOverflow::RollPast), front_run_on(r, h));
        assert!(
            (got - want).abs() <= 1e-8,
            "front r {r}: took {got}, want {want}"
        );
    }
    assert!((front_run_on(1.2, h) - 14.732_229_049).abs() <= 1e-8);
    for r in [1.2_f64, 1.3, 2.0] {
        // the ball rests on the wall's bottom edge, its centre `off` below it: 44 of its section
        let off = r - h;
        let level = (r * r - off * off).sqrt();
        let want = 44.0 * (h * level - 0.5 * (r * r * fmath::acos(off / r) - off * level));
        let got = took(front, r, EdgeOverflow::KeepEdges);
        assert!(
            (got - want).abs() <= 1e-8,
            "front r {r} kept: took {got}, want {want}"
        );
    }
    let (area, moment) = round_section(h, h);
    let (got, want) = (
        took(arc, h, EdgeOverflow::KeepEdges),
        FRAC_PI_2 * (8.0 * area - moment),
    );
    assert!(
        (got - want).abs() <= 1e-9,
        "arc at h: took {got}, want {want}"
    );
    assert!((want - 3.162_867_624).abs() <= 1e-8);
}
