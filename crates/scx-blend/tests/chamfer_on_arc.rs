// Written for solidcorex. Apache-2.0.
//! The pin's #2546 tests (`issue_420_chamfer_on_arc.rs`): the cube of #9522 (x, y -15..15, z
//! 0..30) with its four vertical edges rounded R5, then its bottom loop of four lines and
//! four arcs chamfered `d`. Each arc's chamfer is the cone about its round's axis whose apex
//! is `5 - d` below the bottom face; its rail on the bottom face is an arc of radius `5 - d`
//! over a quarter turn, its ends `sqrt(2) (5 - d)` apart.
//!
//! - Short of the rounds' radius, and exactly at it (the cones' apexes on the rounds' axes),
//!   the chamfer builds at the closed form, by the meridian section ([`scx_blend`]'s
//!   closed-form chord).
//! - Where the corner arcs come within the part's resolution (two of its zones, `2e-5` at
//!   the default: the check's least reach at the cones' apexes, which the arcs come as near
//!   as their ends come to each other, and no less than the insert's vertex reach, `2e-5 +
//!   5e-9`, row `PF3396`; the pin's is `8e-5`, two of its approximation tolerances), the
//!   chamfer is refused naming the largest size whose arcs the part resolves, `5 - (2e-5 +
//!   5e-9) / sqrt(2)`, which builds Full clean, and that it closes to a point at 5
//!   (`TraceError::RailBelowResolution`).
//! - Past the rounds' radius (#12127, row `PF3899`) the chain's chamfer builds: its rail on the
//!   bottom face is the walls' offset by `d`, which comes to a sharp corner `P`, and each corner
//!   is the cone from the arc on the round at height `d` straight to `P` (the tight corner's
//!   chord surface). Within the fit margin past 5 it is the arc's own chamfer, whose rail would
//!   run on the far side of the axis: refused naming 5 (`TraceError::TooTight`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, SQRT_2};

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, PlanError, Size, TraceError, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope, Undecided};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_taper::{Span, Taper};

/// The resolution within which a rail's two end vertices are one: two of the part's zones
/// at the default (the check's least reach at a cone's apex, row `PF1834`), and no less than
/// the reach within which the insert holds two new vertices as one, four of the plan's
/// tolerances (half a zone) and the largest bound a closed-form run keeps, a thousandth of
/// one (row `PF3396`): `2e-5 + 5e-9`.
const RESOLUTION: f64 = 4.0 * 5e-6 + 1e-3 * 5e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edges whose curve's middle satisfies `keep`.
fn edges_where(b: &Brep, keep: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                keep(curve.point(interval.mid())).then_some(e.id())
            }
            EdgeShape::Collapsed => None,
        })
        .collect()
}

fn rounded_cube() -> Brep {
    rounded_cube_at(0.0)
}

/// [`rounded_cube`] with its axis moved to `x`.
fn rounded_cube_at(x: f64) -> Brep {
    let cube = scx_make::block(
        &Frame::new(Point3::new(x - 15.0, -15.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        [mm(30.0); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let corners = edges_where(&cube, |m| (m.z - 15.0).abs() < 1e-6);
    assert_eq!(corners.len(), 4);
    let ask = BlendAsk {
        edges: corners,
        size: Size::Radius(mm(5.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&cube, &[ask], cx)).unwrap().done.body
}

fn chamfered(b: &Brep, d: f64) -> Result<Blended, InsertError> {
    let bottom = edges_where(b, |m| m.z.abs() < 1e-6);
    assert_eq!(bottom.len(), 8);
    let ask = BlendAsk {
        edges: bottom,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    with_cx(|cx| blend(b, &[ask], cx))
}

/// The closed form: the rounded cube less the chamfer, by the coarea formula
/// `int_0^d (d - s) (80 + 2 pi (5 - s)) ds` (the bottom face's inward offset by s has
/// perimeter 80 + 2 pi (5 - s), the chamfer's height there is d - s).
///
/// Past the rounds' radius (#12127) each corner is the cone from the arc on the round, at
/// height d, straight to the sharp corner P of the bottom face's offset by d: the runs' prisms
/// (`80 d^2 / 2`) less the wedge the seam `U_i -> P` leaves at each of their 8 ends
/// (`(d - 5) d^2 / 6` each), plus each cone's `(2 d / 3)` times its plan area
/// `5 (d - 5) + 25 pi / 4`: `40 d^2 + (2 / 3) 25 pi d - (4 / 3) d (d - 5) (d - 10)`, which at
/// d = 5 is the coarea formula's (the pin's `issue_420_chamfer_on_arc.rs`
/// `chamfered_rounded_cube_volume`).
fn closed_form(d: f64) -> f64 {
    let taken = if d <= 5.0 {
        40.0 * d * d + PI * d * d * (5.0 - d / 3.0)
    } else {
        40.0 * d * d + 2.0 / 3.0 * 25.0 * PI * d - 4.0 / 3.0 * d * (d - 5.0) * (d - 10.0)
    };
    (900.0 - (4.0 - PI) * 25.0) * 30.0 - taken
}

/// The chamfer built: a solid that passes the contract, 18 faces (the box's six, four
/// rounds, four plane and four cone chamfers), of the closed-form volume.
fn assert_builds(b: &Brep, d: f64) {
    let got = chamfered(b, d)
        .unwrap_or_else(|e| panic!("d {d}: {e:?}"))
        .done
        .body;
    assert_eq!(got.faces().count(), 18, "d {d}");
    with_cx(|cx| {
        let report = scx_check::check(&got, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "d {d}: {report:?}");
        scx_check::contract(&got, cx, Contacts::Refused).unwrap();
    });
    let want = closed_form(d);
    let v = vol(&got);
    assert!((v - want).abs() < 1e-9 * want, "d {d}: {v} vs {want}");
}

/// #2546 (WR-740): a chamfer just short of the rounds' radius builds, and exactly as wide as
/// the rounds, the cones' apexes on the rounds' axes. (Read from a certified station, the
/// chamfer's swept point near the axis carried a box too wide for the closed form, and the
/// march stalled from about 4.9995.)
#[test]
fn issue_2546_chamfers_just_short_of_the_rounds_build_at_the_closed_form() {
    let b = rounded_cube();
    for d in [4.99, 4.999, 4.9995, 4.9998, 4.9999, 4.99995, 4.99998, 5.0] {
        assert_builds(&b, d);
    }
}

/// #2546 (WR-739): closer to the rounds' radius than the resolution allows, the corner arcs'
/// ends would be one vertex: refused before the run, naming the largest size whose arcs the
/// part resolves and that the rail closes to a point at 5.
#[test]
fn issue_2546_chamfers_within_the_resolution_of_the_rounds_are_refused_naming_the_limit() {
    let b = rounded_cube();
    let limit = 5.0 - RESOLUTION / SQRT_2;
    let mut named = Vec::new();
    for d in [limit + 1e-7, 4.999986, 4.99999, 4.999995, 4.999999] {
        let err = chamfered(&b, d).unwrap_err();
        let (chord, resolution, fits, point_size) = match &err {
            InsertError::Plan(PlanError::Trace {
                cause:
                    TraceError::RailBelowResolution {
                        chord,
                        resolution,
                        fits,
                        point_size,
                        ..
                    },
                ..
            }) => (*chord, *resolution, *fits, *point_size),
            _ => panic!("d {d}: {err:?}"),
        };
        assert_eq!(err.kind(), ErrorKind::Refused, "d {d}");
        assert!((chord - SQRT_2 * (5.0 - d)).abs() < 1e-9, "d {d}: {chord}");
        assert_eq!(resolution, RESOLUTION, "d {d}");
        assert!((fits - limit).abs() < 1e-12, "d {d}: {fits} vs {limit}");
        named.push(fits);
        assert!((point_size - 5.0).abs() < 1e-12, "d {d}: {point_size}");
        let text = err.to_string();
        assert!(
            text.contains(&format!(
                "The part resolves the rail below {fits}, and at exactly {point_size} it closes \
                 to a point"
            )),
            "d {d}: {text}"
        );
    }
    // named because it builds (row PF3343), Full clean at the closed form (row PF3396: with
    // two zones alone the limit was an open bound the insert's vertex reach passed, the arcs'
    // two ends made one vertex, the corners not manifold)
    for fits in named {
        assert_builds(&b, fits);
        full_clean(&b, fits);
    }
}

/// Row `PF7476`: whether a corner's rail on the bottom face is a point is read by one rule at any
/// place. `1e-4` short of the rounds' radius and `2e-5` short of it the rail is an arc of that
/// radius the part resolves, at it a point on the round's axis, near the origin and `2e5` from
/// it, where a rail within `2e-4` of the axis was once taken for its point.
#[test]
fn a_rail_beside_the_axis_is_an_arc_and_at_it_a_point_far_from_the_origin_too() {
    let mut wrong = Vec::new();
    for x in [0.0, 2e5] {
        let b = rounded_cube_at(x);
        let bottom = edges_where(&b, |m| m.z.abs() < 1e-6);
        assert_eq!(bottom.len(), 8);
        for d in [5.0, 4.9999, 4.99998] {
            for mode in [Proofs::Prove, Proofs::Sample] {
                let name = format!("at {x}, d {d}, {mode:?}");
                let ask = BlendAsk {
                    edges: bottom.clone(),
                    size: Size::Chamfer(Chamfer::Equal(mm(d))),
                    section: Section::Chord,
                };
                let doc = Document::default();
                let settings = Settings::new().with_proofs(mode);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = match blend(&b, &[ask], &mut cx) {
                    Ok(got) => got.done.body,
                    Err(e) => {
                        wrong.push(format!("{name}: {e:?}"));
                        continue;
                    }
                };
                let full = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
                if !full.is_clean() {
                    wrong.push(format!("{name}: {full:?}"));
                }
                let (v, want) = (vol(&got), closed_form(d));
                if (v - want).abs() > 1e-8 * want || got.faces().count() != 18 {
                    wrong.push(format!(
                        "{name}: {v} vs {want}, {} faces",
                        got.faces().count()
                    ));
                }
                wrong.extend(rails_off(&got, x, 5.0 - d).map(|w| format!("{name}: {w}")));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// What is wrong with the corners' rails of `b` on `z = 0`, the rounds' axes 10 from the cube's
/// at `x`: each an arc of radius `rho` about its axis, or where that is zero one vertex on it.
fn rails_off(b: &Brep, x: f64, rho: f64) -> Option<String> {
    let mut found = 0;
    for (sx, sy) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
        let axis = Point3::new(x + 10.0 * sx, 10.0 * sy, 0.0);
        let near = |p: Point3| (p.distance(axis) - rho).abs() < 1e-6;
        if rho == 0.0 {
            found += b.vertices().filter(|v| near(v.point())).count();
        } else {
            let arcs = edges_where(b, |m| near(m) && m.z.abs() < 1e-6);
            found += arcs
                .iter()
                .filter_map(|&e| b.edge(e))
                .filter(|e| near(e.start().point()) && near(e.end().point()))
                .count();
        }
    }
    (found != 4).then(|| format!("{found} of 4 rails"))
}

/// Row `PF3396`: about the limit the chamfer builds Full clean at the closed form or is
/// refused naming it, never builds a body that is not one. Two zones alone named
/// `5 - 2e-5 / sqrt(2)`, and from about `1.5e-11` under that the insert's vertex reach,
/// `2e-5` and the runs' bound (`2.1e-11` here), made each corner arc's two ends one vertex:
/// the draft was no body, or at the named size the corners were not manifold.
#[test]
fn issue_2546_about_the_limit_the_chamfer_builds_clean_or_is_refused_naming_it() {
    let b = rounded_cube();
    let limit = 5.0 - RESOLUTION / SQRT_2;
    let two_zones = 5.0 - 2e-5 / SQRT_2;
    for d in [
        two_zones + 1e-12,
        two_zones,
        two_zones - 1e-11,
        two_zones - 1e-9,
        limit + 1e-12,
    ] {
        match chamfered(&b, d) {
            Err(InsertError::Plan(PlanError::Trace {
                cause: TraceError::RailBelowResolution { fits, .. },
                ..
            })) => assert!((fits - limit).abs() < 1e-12, "d {d}: {fits} vs {limit}"),
            other => panic!("d {d}: {:?}", other.map(|_| ())),
        }
    }
    for d in [limit - 1e-12, limit - 1e-10, limit - 3e-9] {
        assert_builds(&b, d);
        full_clean(&b, d);
    }
}

/// The chamfer of `b` by `d` checks clean at [`Scope::Full`].
fn full_clean(b: &Brep, d: f64) {
    let got = chamfered(b, d).unwrap().done.body;
    let found = with_cx(|cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "d {d}: {found:?}");
}

/// The chamfer of `b` by `d` is refused naming 5: the R5 rounds curve tighter than its
/// offset of d, the arc's own chamfer (`TraceError::TooTight`).
fn refused_naming_5(b: &Brep, d: f64) {
    let err = chamfered(b, d).unwrap_err();
    let InsertError::Plan(PlanError::Trace {
        cause: TraceError::TooTight { fits, .. },
        ..
    }) = err
    else {
        panic!("d {d}: {err:?}");
    };
    assert!((fits - 5.0).abs() < 1e-12, "d {d}: {fits}");
}

/// The pin's `issue_2546_chamfers_past_the_rounds_radius_build_with_sharp_inner_corners`
/// (#2546 WR-739, #12127): past the rounds' radius the arc's own chamfer would have its rail
/// on the bottom face on the far side of the axis: no chamfer of the corner. The chain's
/// chamfer is not that: its rail on the bottom face is the walls' offset by d, which comes to a
/// sharp corner, and each corner is the cone from the arc at height d to it. Past the fit
/// margin, at 5.1 and 7, it builds one solid of the closed-form volume, 18 faces; within it
/// it is refused as before, naming 5.
#[test]
fn issue_2546_chamfers_past_the_rounds_radius_build_with_sharp_inner_corners() {
    let b = rounded_cube();
    for d in [5.1, 7.0] {
        assert_builds(&b, d);
        full_clean(&b, d);
    }
    for d in [5.0001, 5.0002, 5.001] {
        refused_naming_5(&b, d);
    }
}

/// The pin's `issue_12127_the_chamfer_bridge_starts_at_the_fit_margin_past_the_rounds`: the
/// chamfer bridge's bound `setback > 0` is open (at 0 the corner is the arc's own cone), so it
/// is honoured less the fit margin, a thousand of the corner arcs' accuracy, as every open
/// bound of the blend is. At a right turn the setback is `d - 5`: 5 plus 0.95 of the margin is
/// refused naming 5, 5 plus 1.05 of it builds at the closed form.
#[test]
fn issue_12127_the_chamfer_bridge_starts_at_the_fit_margin_past_the_rounds() {
    let b = rounded_cube();
    let zone = b.resolution().zone().mm();
    let arcs = edges_where(&b, |m| {
        m.z.abs() < 1e-6 && m.x.abs() > 10.0 && m.y.abs() > 10.0
    });
    assert_eq!(arcs.len(), 4);
    let margin = arcs
        .iter()
        .map(|&e| {
            let acc = b.edge(e).unwrap().accuracy();
            1000.0 * acc.map_or(zone, |r| r.acc.length().mm().max(zone))
        })
        .fold(0.0_f64, f64::max);
    assert!(margin > 0.0 && margin < 0.1, "{margin}");
    refused_naming_5(&b, 5.0 + 0.95 * margin);
    assert_builds(&b, 5.0 + 1.05 * margin);
}

/// #2546 (`assert_builds(limit - 1e-7)`): just below the limit the chamfer builds, at the
/// closed form, as the pin builds it below its own. (Row `PF1834`: with the trace's two
/// tolerances, `1e-5`, as the resolution, sizes from 4.999986 up to that limit built arcs
/// within the check's reach of the cones' apexes, and the finish found a `DogLeg`.)
#[test]
fn issue_2546_a_chamfer_just_below_the_limit_builds_at_the_closed_form() {
    let b = rounded_cube();
    let limit = 5.0 - RESOLUTION / SQRT_2;
    for d in [4.999985, limit - 1e-6, limit - 1e-7] {
        assert_builds(&b, d);
    }
}

/// Where the band about the resolution is tried: beside the origin, and along the rounds' axes
/// and across them away from it.
const PLACES: [[f64; 3]; 5] = [
    [0.0; 3],
    [0.0, 0.0, 3e3],
    [0.0, 0.0, 1e4],
    [0.0, 0.0, 1e5],
    [1e5, 0.0, 0.0],
];

/// The rounded square of side 30 about the axis at `at`, its corners of radius 5, extruded `h` up
/// from there, its walls leaning out by `lean` radians.
fn rounded_prism(at: [f64; 3], h: f64, lean: f64) -> Brep {
    let corner = |k: usize| {
        let (x, y) = [(10.0, -10.0), (10.0, 10.0), (-10.0, 10.0), (-10.0, -10.0)][k % 4];
        let out = [
            (0.0, -5.0),
            (5.0, 0.0),
            (0.0, 5.0),
            (-5.0, 0.0),
            (0.0, -5.0),
        ];
        let on = |(u, v): (f64, f64)| Point2::new(x + u, y + v);
        (Point2::new(x, y), on(out[k % 4]), on(out[k % 4 + 1]))
    };
    let mut profile = Vec::new();
    for k in 0..4 {
        let (centre, from, to) = corner(k);
        profile.push(Segment::arc(centre, from, to, Sense::Forward));
        profile.push(Segment::line(to, corner(k + 1).1));
    }
    let [x, y, z] = at;
    let frame = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| {
        let region = Region::new(profile, Vec::new(), cx.doc.resolution()).unwrap();
        let taper = Taper::new(-lean, Corner::Extend);
        scx_taper::extrude(&region, &frame, Span::new(mm(0.0), mm(h)), taper, cx)
            .unwrap()
            .body
    })
}

/// The volume of [`rounded_prism`] less the chamfer of its bottom edges `a` along the bottom and
/// `b` along the walls. A section offset out by `t` has perimeter `80 + 2 pi (5 + t)`; the
/// chamfer takes a triangle of area `a b cos(lean) / 2` round it, whose centroid is
/// `(b sin(lean) - a) / 3` out.
fn chamfered_prism(h: f64, lean: f64, [a, b]: [f64; 2]) -> f64 {
    let round = 80.0 + 10.0 * PI;
    let tan = fmath::tan(lean);
    let body = (900.0 - (4.0 - PI) * 25.0) * h
        + round * tan * h * h / 2.0
        + PI * tan * tan * h * h * h / 3.0;
    let out = (b * fmath::sin(lean) - a) / 3.0;
    body - 0.5 * a * b * fmath::cos(lean) * (round + 2.0 * PI * out)
}

/// The bottom edges of `b` (at height `z`) chamfered `size`.
fn bottom_chamfered(
    b: &Brep,
    z: f64,
    size: impl Fn(&Brep, EdgeId) -> Chamfer,
    mode: Proofs,
) -> Result<(Brep, bool), InsertError> {
    let bottom = edges_where(b, |m| (m.z - z).abs() < 1e-6);
    assert_eq!(bottom.len(), 8);
    let ask = BlendAsk {
        size: Size::Chamfer(size(b, bottom[0])),
        edges: bottom,
        section: Section::Chord,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(mode);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = blend(b, &[ask], &mut cx)?.done.body;
    let clean = scx_check::check(&body, &mut cx, Scope::Full)
        .unwrap()
        .is_clean();
    Ok((body, clean))
}

/// `a` along the bottom face of `body` and `b` along the walls.
fn along_bottom(body: &Brep, e: EdgeId, [a, b]: [f64; 2]) -> Chamfer {
    let flat = |f: &scx_brep::FaceId| match body.face(*f).unwrap().surface() {
        Surface::Plane(p) => p.frame().z().as_vec().z.abs() > 0.99,
        _ => false,
    };
    Chamfer::Distances {
        first: mm(a),
        second: mm(b),
        along: body
            .edge(e)
            .unwrap()
            .fins()
            .map(|f| f.face)
            .find(flat)
            .unwrap(),
    }
}

/// Row `PF7476`: the corner arcs' ends `2e-5` and a little more apart are two vertices of a clean
/// body, or within the part's resolution refused naming one limit, wherever the body is and
/// whatever the chamfer's two sides and the walls' lean. `7e-9` past `2e-5` was refused 3000 from the
/// origin, where the rounding in a run's bound was taken for the reach of its vertices.
///
/// The shapes: the equal chamfer; sides of about 5 along the bottom and 20 or 1 up the walls; and
/// walls 15 degrees off the bottom's plane, whose chamfer's swept point stands far off the edge.
/// In the last two the corner's cone is so flat that its tip is nearer the arc than the arc's ends
/// are to each other, and the arcs that build are those more than two zones from the tip.
#[test]
fn a_rail_just_past_the_resolution_is_an_arc_at_any_distance_from_the_origin() {
    let (close, clear) = ([7e-9, 12e-9, 6e-8], [9.7e-6, 1.2e-5, 2e-5]);
    let shapes = [
        (0.0, None, close),
        (0.0, Some(20.0), close),
        (0.0, Some(1.0), clear),
        (75_f64.to_radians(), Some(1.0), clear),
    ];
    let mut wrong = Vec::new();
    for at in PLACES {
        for (lean, wall, built) in shapes {
            // the leaning walls' straight edges have no certified station 1e5 across, whatever the
            // corner's arc
            if lean != 0.0 && at[0] != 0.0 {
                continue;
            }
            let h = if lean == 0.0 { 30.0 } else { 2.0 };
            let body = if lean == 0.0 {
                let doc = Document::default();
                let frame = Frame::new(
                    Point3::new(at[0] - 15.0, at[1] - 15.0, at[2]),
                    Vec3::Z,
                    Vec3::X,
                )
                .unwrap();
                let cube =
                    scx_make::block(&frame, [mm(30.0); 3], &mut PlainCx::new().cx(&doc)).unwrap();
                let ask = BlendAsk {
                    edges: edges_where(&cube.body, |m| (m.z - at[2] - 15.0).abs() < 1e-6),
                    size: Size::Radius(mm(5.0)),
                    section: Section::Circle,
                };
                with_cx(|cx| blend(&cube.body, &[ask], cx))
                    .unwrap()
                    .done
                    .body
            } else {
                rounded_prism(at, h, lean)
            };
            for plus in [4e-9].into_iter().chain(built) {
                let a = 5.0 - (2e-5 + plus) / SQRT_2;
                let sides = [a, wall.unwrap_or(a)];
                for mode in [Proofs::Sample, Proofs::Prove] {
                    let name = format!("{at:?} {lean} {sides:?} {plus:e} {mode:?}");
                    let size = |b: &Brep, e| match wall {
                        None => Chamfer::Equal(mm(a)),
                        Some(_) => along_bottom(b, e, sides),
                    };
                    let got = bottom_chamfered(&body, at[2], size, mode);
                    if plus < 5e-9 {
                        match got {
                            Err(InsertError::Plan(PlanError::Trace {
                                cause: TraceError::RailBelowResolution { resolution, .. },
                                ..
                            })) if resolution == RESOLUTION => {}
                            other => wrong.push(format!("{name}: {:?}", other.map(|_| ()))),
                        }
                        continue;
                    }
                    match got {
                        Ok((b, clean)) => {
                            let (v, want) = (vol(&b), chamfered_prism(h, lean, sides));
                            let faces = b.faces().count();
                            if !clean || faces != 18 || (v - want).abs() > 1e-8 * want {
                                wrong.push(format!("{name}: {clean} {faces} {v} vs {want}"));
                            }
                        }
                        Err(e) => wrong.push(format!("{name}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A block of 21 x 23.75 x 18 with a toroidal groove (7 and 2, tilted by 0.02 about `y`) in its
/// top, half the groove's outer lip (`x < 1`) rounded by 0.4; and the lip's next arc.
fn half_rounded_lip(cx: &mut Cx<'_>) -> (Brep, EdgeId) {
    let plate = scx_make::block(
        &Frame::new(Point3::new(-10.5, -11.875, -9.), Vec3::Z, Vec3::X).unwrap(),
        [mm(21.), mm(23.75), mm(18.)],
        cx,
    )
    .unwrap()
    .body;
    let s = fmath::sin(0.02);
    let c = fmath::cos(0.02);
    let frame = Frame::new(
        Point3::new(1., 0., 9.),
        Vec3::new(-s, 0., c),
        Vec3::new(c, 0., s),
    )
    .unwrap();
    let groove = scx_make::torus(&frame, mm(7.), mm(2.), cx).unwrap().body;
    let b = scx_boolean::boolean(&plate, &groove, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;

    let edge = b
        .edges()
        .find(|e| {
            let [p, q] = [e.start().point(), e.end().point()];
            p.z > 8.9 && q.z > 8.9 && p.x.abs() < 2. && q.x.abs() < 2. && (p.y - q.y).abs() > 15.
        })
        .unwrap();
    let ask = BlendAsk {
        edges: vec![edge.id()],
        size: Size::Radius(mm(0.4)),
        section: Section::Circle,
    };
    let r = blend(&b, &[ask], cx).unwrap().done.body;
    let edge = r
        .edges()
        .find(|e| {
            let [p, q] = [e.start().point(), e.end().point()];
            p.z > 8.9
                && q.z > 8.9
                && p.x.max(q.x) > 9.
                && p.x.min(q.x).abs() < 2.
                && p.y.max(q.y) > 8.
        })
        .unwrap();
    let next = edge.id();
    (r, next)
}

/// On a tilted toroidal groove, round half the outer lip, then bevel the next arc.
/// Each end of the bevel crosses the round twice at 0.25. The small planar step
/// reverses between the two crossings. Short of contact it stays in one piece.
#[test]
fn crossing_sections_turn_the_middle_of_the_end_step() {
    with_cx(|cx| {
        let (r, edge) = half_rounded_lip(cx);
        let mut previous = vol(&r);
        for (w, count) in [(0.20, 0), (0.25, 2)] {
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(Chamfer::Equal(mm(w))),
                section: Section::Chord,
            };

            let h = blend(&r, &[ask], cx).unwrap().done.body;
            let check = scx_check::check(&h, cx, Scope::Full).unwrap();
            assert_eq!(check.class, Class::Solid);
            assert!(check.is_clean(), "{w}: {check:?}");
            scx_check::contract(&h, cx, Contacts::Refused).unwrap();
            let middles = h
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Plane(_)) && f.uses().count() == 2)
                .count();
            assert_eq!(middles, count, "{w}");
            let v = vol(&h);
            assert!(v < previous, "{w}: {v} vs {previous}");
            previous = v;
        }
    });
}

/// What the chamfer takes from the rounded body, over the sizes at which its section crosses the
/// round's twice on the step (from 0.20682 to 0.3349, where the chamfer's foot comes to the
/// round's).
///
/// The truth is an integral of the bevel alone, on its own side of the plane `x = 1`: twice the
/// lip less the bevel over a quarter of it, the bevel's feet `w` out on the top and `w` of arc
/// down the groove in the plane square to the lip. It knows nothing of the round, so a middle
/// region facing the wrong way, or a strip cut short, shows here.
///
/// At 0.20686, where the sections part by 2.6e-5 between their crossings, the step was left whole
/// with loops that cross; at the rest the chamfer was refused (row `PF9790`). At 0.23 an
/// intersector asked for the two strips stalls just past the plane, which says nothing of the
/// body.
#[test]
fn a_chamfer_crossing_the_round_twice_takes_its_own_volume() {
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (r, edge) = half_rounded_lip(cx);
        let before = vol(&r);
        for (w, taken) in [
            (0.20686, 0.595_283_912),
            (0.23, 0.734_508_516),
            (0.32, 1.410_494_928),
        ] {
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(Chamfer::Equal(mm(w))),
                section: Section::Chord,
            };
            let h = blend(&r, &[ask], cx).unwrap().done.body;
            let check = scx_check::check(&h, cx, Scope::Full).unwrap();
            assert_eq!(check.class, Class::Solid);
            assert!(check.list.is_empty(), "{proofs:?} {w}: {check:?}");
            // Only the two strips may be left undecided, and only under Prove at 0.23, where an
            // intersector stalls beside their common plane (row `PF9967`).
            let strips: Vec<_> = h
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
                .map(scx_brep::Face::id)
                .collect();
            let open = matches!(
                (&check.undecided[..], &strips[..]),
                ([Undecided::SsiRefused { a, b, .. }], [x, y]) if [a, b] == [x, y]
            );
            let may = proofs == Proofs::Prove && w == 0.23;
            assert!(
                check.undecided.is_empty() || may && open,
                "{proofs:?} {w}: {check:?}"
            );
            // under Sample the strips are traced to the pin's spans, 3e-5 of volume here
            let within = if proofs == Proofs::Prove { 1e-6 } else { 5e-5 };
            let got = before - vol(&h);
            assert!((got - taken).abs() < within, "{proofs:?} {w}: {got}");
        }
    }
}

/// The same two crossings where the earlier round is a hollow one BEHIND the end, in the
/// material: half a ring cut from the foot of a tilted boss (radius 5, foot rounded 1) by the
/// plane `z = 0.2` and a bore of 5.15 along the boss, so that each end is a triangle whose long
/// side is the hollow round's section. At the end on `x > 0` the lean puts the round's centre at
/// `(5.981, 1)` and the picked edge at `(5.146, 0.2)`, so the hollow is 0.156 from the edge, and
/// a chamfer of 0.23, `0.23 / sqrt(2) = 0.163` deep, goes through it (0.179 at the other end).
/// There is no step to split: the chamfer is refused as breaking through, and 0.2, 0.141 deep,
/// builds (row `PF9790`).
#[test]
fn a_chamfer_through_a_hollow_round_behind_its_end_still_breaks_through() {
    with_cx(|cx| {
        let (s, c) = (fmath::sin(0.02), fmath::cos(0.02));
        let axis = Vec3::new(-s, 0., c);
        let along = |z: f64| {
            Frame::new(
                Point3::new(axis.x * z, 0., axis.z * z),
                axis,
                Vec3::new(c, 0., s),
            )
            .unwrap()
        };
        let slab = |at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
            let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, size.map(mm), cx).unwrap().body
        };
        let join = |a: &Brep, b: &Brep, op, cx: &mut Cx<'_>| {
            scx_boolean::boolean(a, b, op, cx).unwrap().body
        };
        let middle = |e: &scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
            EdgeShape::Collapsed => panic!("no collapsed edge here"),
        };
        let plate = slab([-10., -10., -2.], [20., 20., 2.], cx);
        let boss = scx_make::cylinder(&along(-1.), mm(5.), mm(6.), cx)
            .unwrap()
            .body;
        let b = join(&plate, &boss, scx_boolean::BooleanOp::Union, cx);
        let foot = b
            .edges()
            .filter(|e| {
                let p = middle(e);
                p.z.abs() < 1e-6 && fmath::hypot(p.x, p.y) < 5.5
            })
            .map(scx_brep::Edge::id)
            .collect();
        let foot = BlendAsk {
            edges: foot,
            size: Size::Radius(mm(1.)),
            section: Section::Circle,
        };
        let mut b = blend(&b, &[foot], cx).unwrap().done.body;
        let bore = scx_make::cylinder(&along(-3.), mm(5.15), mm(12.), cx)
            .unwrap()
            .body;
        let below = slab([-20., -20., -5.], [40., 40., 5.2], cx);
        let half = slab([-20., -20., -5.], [40., 20., 20.], cx);
        for tool in [&below, &bore, &half] {
            b = join(&b, tool, scx_boolean::BooleanOp::Subtract, cx);
        }
        let edge = b
            .edges()
            .find(|e| {
                let p = middle(e);
                (p.z - 0.2).abs() < 1e-6 && p.y > 5. && p.y < 5.25
            })
            .unwrap()
            .id();
        let chamfer = |w: f64| BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(Chamfer::Equal(mm(w))),
            section: Section::Chord,
        };
        let h = blend(&b, &[chamfer(0.2)], cx).unwrap().done.body;
        assert!(scx_check::check(&h, cx, Scope::Full).unwrap().is_clean());
        let e = blend(&b, &[chamfer(0.23)], cx).unwrap_err();
        assert!(matches!(e, InsertError::BreaksThrough(_)), "{e:?}");
    });
}

/// A round ends on a slightly skew plane. A chamfer across the end
/// of the arc meets the tangent boundary of the cylinder and floor.
/// A square cut can double back along that ruling or start a second
/// strip shorter than the body's resolution.
#[test]
fn a_chord_ending_on_a_tangent_ruling_keeps_one_boundary() {
    let dx = 0.1_f64;
    let square = (144. + dx * (23. - dx)).sqrt() - 12.;
    // Across the boundary the rail on the inside of the bend
    // is shorter. At the last inclination both rails of the
    // continuation have distinct ends and the extra strip stays.
    let clear = square - 0.018;
    for dy in [
        0.1,
        square - 0.0045,
        square,
        square + 0.0045,
        square - 0.007,
        square - 0.012,
        clear,
    ] {
        let mut points = Vec::new();
        for z in [-9., 9.] {
            for (x, y) in [
                (-11.5, -12.),
                (11.5, -12.),
                (11.5, 12.),
                (-11.5 + dx, 12. + dy),
            ] {
                points.push(Point3::new(x, y, z));
            }
        }
        let mut rings = vec![vec![3, 2, 1, 0], vec![4, 5, 6, 7]];
        for i in 0..4 {
            let j = (i + 1) % 4;
            rings.push(vec![i, j, j + 4, i + 4]);
        }
        let b = with_cx(|cx| scx_make::polyhedron(&points, &rings, cx))
            .unwrap()
            .body;
        let edges = edges_where(&b, |p| p.z < -8.99 && p.x < -10.);
        assert_eq!(edges.len(), 1);
        let round = BlendAsk {
            edges,
            size: Size::Radius(mm(0.35)),
            section: Section::Circle,
        };
        let r = with_cx(|cx| blend(&b, &[round], cx)).unwrap().done.body;
        let edges = edges_where(&r, |p| p.z < -8.5 && p.x < -10. && p.y > 11.);
        assert_eq!(edges.len(), 1);
        let bevel = BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(0.04))),
            section: Section::Chord,
        };
        let h = with_cx(|cx| blend(&r, &[bevel], cx)).unwrap().done.body;
        let check = with_cx(|cx| scx_check::check(&h, cx, Scope::Full)).unwrap();
        assert!(check.is_clean(), "dy {dy}: {check:?}");
        assert_eq!(check.class, Class::Solid);
        with_cx(|cx| scx_check::contract(&h, cx, Contacts::Manifold)).unwrap();
        let cylinder = h
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        assert_eq!(cylinder.uses().count(), 4);
        assert_eq!(
            h.faces().len(),
            r.faces().len() + 3 + usize::from(dy == clear)
        );
        assert!(vol(&h) < vol(&r));
    }
}

/// The cylinder and floor's tangent edge records an accuracy of 0.001, as an
/// imported one can. The cut square to the arc crosses it by 5e-5, which the part resolves: the chamfer goes on
/// over the floor, as beside an edge that records none, and isn't held on the edge.
#[test]
fn a_recorded_accuracy_does_not_hide_a_crossing() {
    // 0.00125 off square, 5e-5 across at the chamfer's 0.04
    let points: Vec<_> = [-9., 9.]
        .into_iter()
        .flat_map(|z| {
            [
                (-11.5, -12.),
                (11.5, -12.),
                (11.5, 12.),
                (-11.5, 12. - 23. * 0.00125),
            ]
            .map(|(x, y)| Point3::new(x, y, z))
        })
        .collect();
    let mut rings = vec![vec![3, 2, 1, 0], vec![4, 5, 6, 7]];
    for i in 0..4 {
        let j = (i + 1) % 4;
        rings.push(vec![i, j, j + 4, i + 4]);
    }
    let b = with_cx(|cx| scx_make::polyhedron(&points, &rings, cx))
        .unwrap()
        .body;
    let round = BlendAsk {
        edges: edges_where(&b, |p| p.z < -8.99 && p.x < -11.4),
        size: Size::Radius(mm(0.35)),
        section: Section::Circle,
    };
    let r = with_cx(|cx| blend(&b, &[round], cx)).unwrap().done.body;
    let ruling = edges_where(&r, |p| {
        p.z < -8.99 && (p.x + 11.15).abs() < 1e-3 && p.y.abs() < 1.
    });
    assert_eq!(ruling.len(), 1);
    let gone = |r: &Brep| {
        let bevel = BlendAsk {
            edges: edges_where(r, |p| p.z < -8.5 && p.x < -11. && p.y > 11.),
            size: Size::Chamfer(Chamfer::Equal(mm(0.04))),
            section: Section::Chord,
        };
        assert_eq!(bevel.edges.len(), 1);
        let h = with_cx(|cx| blend(r, &[bevel], cx)).unwrap().done.body;
        let check = with_cx(|cx| scx_check::check(&h, cx, Scope::Full)).unwrap();
        assert!(check.is_clean(), "{check:?}");
        assert_eq!(h.faces().len(), r.faces().len() + 4);
        vol(r) - vol(&h)
    };
    let mut d = r.edit();
    d.edge_mut(ruling[0]).unwrap().accuracy = Some(std::sync::Arc::new(scx_num::cert::Recorded {
        acc: scx_num::units::Accuracy::new(mm(1e-3)).unwrap(),
        basis: scx_num::cert::Basis::Measured,
    }));
    let loose = d.finish(&Document::default()).unwrap().0;
    let (plain, loose) = (gone(&r), gone(&loose));
    assert!((plain - loose).abs() < 1e-10, "{plain} {loose}");
}

/// A chamfer of 0.098 on the end of a round of 0.1: its rail on the end is an arc of radius 0.002.
/// Just across the tangent edge the arc's rail on the round leaves it 1e-4 short of the chamfered
/// edge's end, and a trace that stopped at both left a span of 2e-7 in the small rail, a fault of
/// that curve under `Proofs::Sample`.
#[test]
fn a_small_rail_has_no_span_shorter_than_an_inner_pole() {
    for lean in [0.95e-5, 1.2e-5, 3e-5].map(|gap| gap / 0.098) {
        let points: Vec<_> = [-9., 9.]
            .into_iter()
            .flat_map(|z| {
                [
                    (-11.5, -12.),
                    (11.5, -12.),
                    (11.5, 12.),
                    (-11.5, 12. - 23. * lean),
                ]
                .map(|(x, y)| Point3::new(x, y, z))
            })
            .collect();
        let mut rings = vec![vec![3, 2, 1, 0], vec![4, 5, 6, 7]];
        for i in 0..4 {
            let j = (i + 1) % 4;
            rings.push(vec![i, j, j + 4, i + 4]);
        }
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (doc, stop) = (Document::default(), Stop::new());
            let settings = Settings::new().with_proofs(proofs);
            let mut scratch = Scratch::new();
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let b = scx_make::polyhedron(&points, &rings, cx).unwrap().body;
            let round = BlendAsk {
                edges: edges_where(&b, |p| p.z < -8.99 && p.x < -11.4),
                size: Size::Radius(mm(0.1)),
                section: Section::Circle,
            };
            let r = blend(&b, &[round], cx).unwrap().done.body;
            let bevel = BlendAsk {
                edges: edges_where(&r, |p| p.z < -8.9 && p.x < -11.4 && p.y > 11.),
                size: Size::Chamfer(Chamfer::Equal(mm(0.098))),
                section: Section::Chord,
            };
            assert_eq!(bevel.edges.len(), 1);
            let h = blend(&r, &[bevel], cx).unwrap().done.body;
            let check = scx_check::check(&h, cx, Scope::Full).unwrap();
            assert!(check.is_clean(), "{lean} {proofs:?}: {check:?}");
            // the arc's cone: `c^2 / 2` a turn about the round's axis, at `r - c / 3`
            let want = PI / 2. * (0.1 - 0.098 / 3.) * 0.098 * 0.098 / 2.;
            assert!((vol(&r) - vol(&h) - want).abs() < 1e-7);
        }
    }
}

/// The end of an inside round where a boss meets the floor. In the
/// end plane one straight side runs on from the arc and one doubles
/// back. The wall rail passes the arc's middle as the setback grows.
/// A previously cut piece of the boss must not reappear at that point.
#[test]
fn a_chamfer_on_a_sloping_end_keeps_cutting_as_its_rail_passes_the_middle() {
    use scx_bodyq::{PointClass, classify_point};
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::RegionId;

    with_cx(|cx| {
        let p = Point3::new;
        let origin = Frame::new(p(0., -10., -10.), Vec3::Z, Vec3::X).unwrap();
        let base = scx_make::block(&origin, [10., 10., 20.].map(mm), cx)
            .unwrap()
            .body;
        let r = 0.35;
        for slope in [0., -0.0015, 0.0015] {
            let corners = [0., 12.]
                .into_iter()
                .flat_map(|z| {
                    let x = 2. + slope * z;
                    [p(x, -5., z), p(12., -5., z), p(12., 5., z), p(x, 5., z)]
                })
                .collect::<Vec<_>>();
            let faces = [
                vec![3, 2, 1, 0],
                vec![4, 5, 6, 7],
                vec![0, 1, 5, 4],
                vec![1, 2, 6, 5],
                vec![2, 3, 7, 6],
                vec![3, 0, 4, 7],
            ];
            let boss = scx_make::polyhedron(&corners, &faces, cx).unwrap().body;
            let stock = boolean(&base, &boss, BooleanOp::Union, cx).unwrap().body;
            let root = edges_where(&stock, |q| q.distance(p(6., 0., 0.)) < 1e-7);
            assert_eq!(root.len(), 1);
            let round = BlendAsk {
                edges: root,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let part = blend(&stock, &[round], cx).unwrap().done.body.compact().0;
            let arc = edges_where(&part, |q| {
                (q.x - 2. - slope * q.z).abs() < 1e-7 && q.y > 0. && q.y < r && q.z > -r && q.z < 0.
            });
            assert_eq!(arc.len(), 1);
            let before = vol(&part);
            let mut previous = 0.;
            // Inside the boss near the upright end, beyond the corner
            // of the round. The end cut reaches here before the switch.
            let probe = p(2.03 + slope * 0.03, 0.45, 0.03);
            let locate = |b: &Brep| {
                classify_point(b, probe, &mut Budget::unlimited(), &Stop::new()).unwrap()
            };
            assert!(matches!(locate(&part), PointClass::In(i) if i != RegionId::OUTSIDE));
            for d in [0.14, 0.145, 0.2, 0.6] {
                let bevel = BlendAsk {
                    edges: arc.clone(),
                    size: Size::Chamfer(Chamfer::Equal(mm(d))),
                    section: Section::Chord,
                };
                let out = blend(&part, &[bevel], cx).unwrap().done.body;
                let check = scx_check::check(&out, cx, Scope::Full).unwrap();
                assert!(check.is_clean() && check.class == Class::Solid);
                scx_check::contract(&out, cx, Contacts::Manifold).unwrap();
                assert_eq!(locate(&out), PointClass::In(RegionId::OUTSIDE));
                let cut = before - vol(&out);
                assert!(cut > previous, "{slope} {d}: {cut} after {previous}");
                // A quarter annulus with radius growing from r to r+d. At one end
                // the base keeps as much of it as the cone takes past the other. Leaning
                // the end is a shear, which keeps volumes; the setbacks change by the
                // square of the slope, and the traced cone is within the resolution.
                let exact = PI * 0.25 * d * d * (r + d / 3.);
                let cone = PI * 0.5 * SQRT_2 * d * (r + 0.5 * d);
                let off = if slope == 0. {
                    1e-8
                } else {
                    exact * slope * slope + 1e-5 * cone
                };
                assert!((cut - exact).abs() < off, "{slope} {d}: {cut} for {exact}");
                previous = cut;
            }
        }
    });
}
