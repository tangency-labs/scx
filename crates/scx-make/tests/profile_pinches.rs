// Written for solidcorex. Apache-2.0.
//! Extrusions of profiles whose loops touch at one point (PF1656): `region_of_curves` keeps
//! the loops apart, the region records the point as a pinch (`Region::with_pinches`), and
//! `extrude_joined` shares the pinch's vertex at each cap between the loops through it, so
//! their uprights there are one edge carrying every wall through the pinch, its fins in
//! radial order. The pin joins such loops into one (`p2::join_touching_loops`, WR-405) and
//! stands an upright for each loop there, coincident.
//!
//! Ported from the pin's `solidcore-ops/tests/sweep.rs`:
//! `a_loop_round_circles_touching_its_sides_from_inside_cuts_them_out` (#24569) and
//! `holes_touching_at_a_tangent_point_extrude_to_a_valid_solid` (#9216). Truths: the volume
//! `A h`, the area by Green's theorem over the input curves in closed form (the pin's
//! `area_bounded`); `scx_check`'s full check (a solid, no finding, nothing undecided); and
//! the face, edge and vertex counts, which differ from the pin's on purpose: one upright at
//! a pinch where the pin has one per loop; and the Boolean's radial order
//! (`scx_boolean::order_fins`) agreeing with the extrusion's at each pinch upright (PF1670).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_boolean::order_fins;
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceSide, Fin};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_make::{
    MakeError, Orientation, Path, PathFrame, Piece, Shape, Span, Turn, Unsupported, extrude_joined,
    revolve, sweep,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{PlanarError, region_of_curves};
use scx_testkit::bodies::check::{Tolerance, violations};

/// A piece as given, with its closed-form share of Green's area.
#[derive(Clone)]
struct Drawn {
    piece: (Curve, Extent1d),
    green: f64,
}

fn pt(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

fn line(a: [f64; 3], b: [f64; 3]) -> Drawn {
    Drawn {
        piece: (
            Curve::Line(Line::through(pt(a), pt(b)).unwrap()),
            Extent1d::new(0.0, 1.0).unwrap(),
        ),
        green: 0.5 * (a[0] * b[1] - a[1] * b[0]),
    }
}

/// The pin's `arc_about`: the arc of `radius` about `center` in the plane z = 0, turning
/// counter-clockwise about `(0, 0, turn)` from angle `start` to `end`, angle 0 along x.
fn arc_about(center: [f64; 2], turn: f64, radius: f64, start: f64, end: f64) -> Drawn {
    let frame = Frame::new(
        Point3::new(center[0], center[1], 0.0),
        Vec3::new(0.0, 0.0, turn),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let at = |t: f64| {
        [
            center[0] + radius * fmath::cos(t),
            center[1] + radius * turn * fmath::sin(t),
        ]
    };
    let (p, q) = (at(start), at(end));
    // half the integral of x dy - y dx: the chord's share about the origin plus the sector
    let chord = [q[0] - p[0], q[1] - p[1]];
    let green = 0.5
        * (center[0] * chord[1] - center[1] * chord[0] + radius * radius * turn * (end - start));
    Drawn {
        piece: (
            Curve::Circle(Circle::new(frame, Length::from_mm(radius), Sense::Forward).unwrap()),
            Extent1d::new(start, end).unwrap(),
        ),
        green,
    }
}

/// The area the drawn profile bounds, its holes running clockwise (the pin's
/// `area_bounded`).
fn green(drawn: &[Drawn]) -> f64 {
    drawn.iter().map(|d| d.green).sum()
}

fn doc() -> Document {
    Document::default()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// What an extrusion `h` of a drawn profile made: its counts `[faces, edges, vertices]`,
/// its pinches and its volume; or why it failed, as text. The body must pass the full check
/// as one solid.
fn extruded(drawn: &[Drawn], h: f64) -> Result<([usize; 3], usize, f64), String> {
    let doc = doc();
    let pieces: Vec<_> = drawn.iter().map(|d| d.piece.clone()).collect();
    let found = region_of_curves(
        &pieces,
        doc.resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("{e:?}"))?;
    let [one] = found.regions.as_slice() else {
        return Err(format!("{} regions", found.regions.len()));
    };
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(h));
    let m = extrude_joined(
        &one.region,
        &one.joins,
        &found.frame,
        span,
        &mut PlainCx::new().cx(&doc),
    )
    .map_err(|e| format!("{e:?}"))?;
    let (counts, v) = checked_solid(&m.body, doc)?;
    Ok((counts, one.region.pinches().len(), v))
}

/// A body's counts `[faces, edges, vertices]` and volume, where it passes the full check as
/// one solid and the Boolean's radial order agrees with the one it was made with.
fn checked_solid(body: &Brep, doc: Document) -> Result<([usize; 3], f64), String> {
    let check = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full)
        .map_err(|e| format!("{e:?}"))?;
    if !check.list.is_empty() || !check.undecided.is_empty() || check.class != Class::Solid {
        return Err(format!("{check:?}"));
    }
    radial_orders_agree(body, doc)?;
    volume_and_counts(body)
}

/// A body on procedural walls, whose faces the checker's intersections and radial order do
/// not take (`SsiRefused` and `RadialOrder` undecided on the path sweep's surfaces): one
/// solid region in two shells, each face's back the solid, every edge's fins alternating in
/// sense round it (a pinch's path has every wall through the pinch, each wedge of solid
/// between two of them), its geometry within the resolution's approximation of its
/// topology (testkit `violations`); then its counts and volume.
fn closed_walls(body: &Brep, doc: Document) -> Result<([usize; 3], f64), String> {
    if body.shells().len() != 2 {
        return Err(format!("{} shells", body.shells().len()));
    }
    for e in body.edges() {
        let fins: Vec<_> = e.fins().collect();
        let alternate = fins.len() % 2 == 0
            && fins
                .iter()
                .zip(fins.iter().cycle().skip(1))
                .all(|(a, b)| a.sense != b.sense);
        if !alternate {
            return Err(format!("{:?}: fins {fins:?}", e.id()));
        }
    }
    for face in body.faces() {
        if face.shell(FaceSide::Front).region().is_solid()
            || !face.shell(FaceSide::Back).region().is_solid()
        {
            return Err(format!("{:?} sides", face.id()));
        }
    }
    let tol = Tolerance {
        space: doc.resolution().approx().mm(),
        ..Tolerance::default()
    };
    let bad = violations(&body.edit(), tol);
    if !bad.is_empty() {
        return Err(format!("{bad:?}"));
    }
    radial_orders_agree(body, doc)?;
    volume_and_counts(body)
}

/// A checked body's counts and volume, once the Boolean's radial order is found to agree
/// with the one it was made with.
fn volume_and_counts(body: &Brep) -> Result<([usize; 3], f64), String> {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let v = mass(
        body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("{e:?}"))?
    .volume;
    let counts = [
        body.faces().len(),
        body.edges().len(),
        body.vertices().len(),
    ];
    Ok((counts, v.abs()))
}

/// The Boolean's radial order ([`scx_boolean::order_fins`]) agrees with the order the
/// extrusion set from the region's certified rays at every edge of three or more fins (the
/// pinch uprights), up to where the cycle starts (PF1670: on #9216's six tangent walls it
/// put the r 3.5 wall, leaving 7.4e-9 off the slit's plane, out of its tangent run).
fn radial_orders_agree(body: &Brep, doc: Document) -> Result<(), String> {
    let zone = doc.resolution().zone().mm();
    for e in body.edges().filter(|e| e.fins().len() > 2) {
        let set: Vec<Fin> = e.fins().collect();
        let mut draft = body.edit();
        order_fins(&mut draft, e.id(), false, zone).map_err(|err| format!("{err:?}"))?;
        let got = draft
            .adjacency_mut(e.id())
            .ok_or("no adjacency")?
            .fins
            .clone();
        let turned = set.first().and_then(|f| got.iter().position(|g| g == f));
        let same = turned.is_some_and(|k| {
            let mut g = got.clone();
            g.rotate_left(k);
            g == set
        });
        if !same {
            return Err(format!(
                "edge {:?}: set {set:?}, order_fins {got:?}",
                e.id()
            ));
        }
    }
    Ok(())
}

/// The #24569 profile: the inside of a 58.3 x 67.3 frame less an L-shaped strip, a slot,
/// and r 5 circles touching the frame's sides from inside at y 45.3, turning `turn` from
/// the point they touch; with the index of its first circle.
fn frame_profile(left: bool, right: bool, turn: f64) -> (Vec<Drawn>, usize) {
    let (y, r) = (45.3, 5.0);
    let mut p = vec![
        line([0.0, 0.0, 0.0], [24.0, 0.0, 0.0]),
        line([24.0, 0.0, 0.0], [24.0, 8.0, 0.0]),
        line([24.0, 8.0, 0.0], [53.3, 8.0, 0.0]),
        line([53.3, 8.0, 0.0], [53.3, 37.3, 0.0]),
        line([53.3, 37.3, 0.0], [58.29999999999493, 37.3, 0.0]),
    ];
    if right {
        p.push(line([58.29999999999493, 37.3, 0.0], [58.3, y, 0.0]));
        p.push(arc_about([58.3 - r, y], turn, r, 0.0, TAU));
        p.push(line([58.3, y, 0.0], [58.3, 67.3, 0.0]));
    } else {
        p.push(line([58.29999999999493, 37.3, 0.0], [58.3, 67.3, 0.0]));
    }
    p.push(line([58.3, 67.3, 0.0], [0.0, 67.3, 0.0]));
    if left {
        p.push(line([0.0, 67.3, 0.0], [0.0, y, 0.0]));
        p.push(arc_about([r, y], turn, r, PI, 3.0 * PI));
        p.push(line([0.0, y, 0.0], [0.0, 0.0, 0.0]));
    } else {
        p.push(line([0.0, 67.3, 0.0], [0.0, 0.0, 0.0]));
    }
    p.extend([
        arc_about([29.15, 45.3], -1.0, 6.0, PI, TAU),
        line([35.15, 45.3, 0.0], [35.15, 20.3, 0.0]),
        arc_about([29.15, 20.3], -1.0, 6.0, 0.0, PI),
        line([23.15, 20.3, 0.0], [23.15, 45.3, 0.0]),
    ]);
    let first = if right { 6 } else { 8 };
    (p, first)
}

/// The pin's `a_loop_round_circles_touching_its_sides_from_inside_cuts_them_out`: each
/// variant (both circles, the right, the left; each turn; the list from the frame or from a
/// circle) extruded 20 is one solid of 20 times the area with the circles cut out. Counts: a
/// wall per curve and two caps; round each cap an edge per curve; an upright at each of the
/// profile's points (the outer loop's 8, a point per circle, the slot's 4), the frame's
/// sides and the circle sharing the one at a pinch (the pin has a second there, the
/// circle's own seam); each point on both caps. Every case is run before any fails.
#[test]
fn a_loop_round_circles_touching_its_sides_from_inside_cuts_them_out() {
    let mut failed = Vec::new();
    for (left, right) in [(true, true), (false, true), (true, false)] {
        let want = 20.0 * green(&frame_profile(left, right, -1.0).0);
        let circles = usize::from(left) + usize::from(right);
        for turn in [-1.0, 1.0] {
            for from_circle in [false, true] {
                let (mut p, first) = frame_profile(left, right, turn);
                if from_circle {
                    p.rotate_left(first);
                }
                let case =
                    format!("left {left}, right {right}, turn {turn}, from circle {from_circle}");
                let (counts, pinches, v) = match extruded(&p, 20.0) {
                    Ok(x) => x,
                    Err(e) => {
                        failed.push(format!("{case}: {e}"));
                        continue;
                    }
                };
                let (curves, points) = (p.len(), 12 + circles);
                let want_counts = [curves + 2, 2 * curves + points, 2 * points];
                if counts != want_counts || pinches != circles {
                    failed.push(format!("{case}: counts {counts:?}, pinches {pinches}"));
                    continue;
                }
                if rel(v, want) >= 1e-9 || v.is_nan() {
                    failed.push(format!("{case}: volume {v}, want {want}"));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The same #24569 profile drawn as plane segments and read by `find_profiles` (the pin's
/// sketch path, `prism::read`, PF75): the loop round each circle passes its touch point
/// twice, so it is cut there into the frame and the circle, a hole meeting it at a pinch
/// (#24571). The profile with the holes extrudes 20 to one solid of the region-of-curves
/// test's volume (the pin's 58650.2606358 with both circles, 60221.0569626 with one) and
/// counts, the circles cut out; each circle is a profile of its own. Every variant: both
/// circles, the right, the left; either sense; the list from the frame or from a circle.
#[test]
fn a_frame_read_by_find_profiles_extrudes_with_its_touching_circles_cut_out() {
    use scx_make::extrude;
    use scx_num::vector2d::Point2;
    use scx_planar::{Segment, find_profiles};
    let l = |a: [f64; 2], b: [f64; 2]| Segment::line(Point2::from(a), Point2::from(b));
    let arc = |c: [f64; 2], a: [f64; 2], b: [f64; 2]| {
        Segment::arc(
            Point2::from(c),
            Point2::from(a),
            Point2::from(b),
            Sense::Forward,
        )
    };
    let (y, r) = (45.3, 5.0);
    let slot = [
        arc([29.15, 45.3], [35.15, 45.3], [23.15, 45.3]),
        l([35.15, 45.3], [35.15, 20.3]),
        arc([29.15, 20.3], [23.15, 20.3], [35.15, 20.3]),
        l([23.15, 20.3], [23.15, 45.3]),
    ];
    let doc = doc();
    let mut failed = Vec::new();
    for (left, right) in [(true, true), (false, true), (true, false)] {
        let want = 20.0 * green(&frame_profile(left, right, -1.0).0);
        let pin = if left && right {
            58650.2606358
        } else {
            60221.0569626
        };
        assert!(rel(want, pin) < 1e-10, "{want} vs the pin's {pin}");
        let circles = usize::from(left) + usize::from(right);
        for sense in [Sense::Forward, Sense::Reversed] {
            for from_circle in [false, true] {
                let mut p = vec![
                    l([0.0, 0.0], [24.0, 0.0]),
                    l([24.0, 0.0], [24.0, 8.0]),
                    l([24.0, 8.0], [53.3, 8.0]),
                    l([53.3, 8.0], [53.3, 37.3]),
                    l([53.3, 37.3], [58.29999999999493, 37.3]),
                ];
                if right {
                    p.push(l([58.29999999999493, 37.3], [58.3, y]));
                    p.push(Segment::circle(Point2::from([58.3 - r, y]), r, sense));
                    p.push(l([58.3, y], [58.3, 67.3]));
                } else {
                    p.push(l([58.29999999999493, 37.3], [58.3, 67.3]));
                }
                p.push(l([58.3, 67.3], [0.0, 67.3]));
                if left {
                    p.push(l([0.0, 67.3], [0.0, y]));
                    p.push(Segment::circle(Point2::from([r, y]), r, sense));
                    p.push(l([0.0, y], [0.0, 0.0]));
                } else {
                    p.push(l([0.0, 67.3], [0.0, 0.0]));
                }
                p.extend(slot.iter().copied());
                if from_circle {
                    p.rotate_left(if right { 6 } else { 8 });
                }
                let case =
                    format!("left {left}, right {right}, {sense:?}, from circle {from_circle}");
                let found = match find_profiles(
                    &p,
                    doc.resolution(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                ) {
                    Ok(f) => f,
                    Err(e) => {
                        failed.push(format!("{case}: {e}"));
                        continue;
                    }
                };
                // the frame less its holes, each circle, and the slot
                let pinched: Vec<_> = found
                    .profiles
                    .iter()
                    .filter(|q| !q.region.pinches().is_empty())
                    .collect();
                if found.profiles.len() != 2 + circles || pinched.len() != 1 {
                    failed.push(format!(
                        "{case}: {} profiles, {} pinched",
                        found.profiles.len(),
                        pinched.len()
                    ));
                    continue;
                }
                let region = &pinched[0].region;
                if region.pinches().len() != circles || region.holes().len() != 1 + circles {
                    failed.push(format!("{case}: pinches {:?}", region.pinches()));
                    continue;
                }
                let span = Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
                let flat = Frame::new(
                    Point3::ORIGIN,
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap();
                let made = extrude(region, &flat, span, &mut PlainCx::new().cx(&doc));
                let (counts, v) = match made
                    .map_err(|e| format!("{e:?}"))
                    .and_then(|m| checked_solid(&m.body, doc))
                {
                    Ok(x) => x,
                    Err(e) => {
                        failed.push(format!("{case}: {e}"));
                        continue;
                    }
                };
                // a wall per segment and two caps; round each cap an edge per segment; an
                // upright at each segment's start, a circle's being its pinch's, shared
                let segs = region.outer().segments().len()
                    + region
                        .holes()
                        .iter()
                        .map(|h| h.segments().len())
                        .sum::<usize>();
                let points = segs - circles;
                let want_counts = [segs + 2, 2 * segs + points, 2 * points];
                if counts != want_counts {
                    failed.push(format!("{case}: counts {counts:?}, want {want_counts:?}"));
                }
                if rel(v, want) >= 1e-9 || v.is_nan() {
                    failed.push(format!("{case}: volume {v}, want {want}"));
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The #9216 profile: an r 60 disc with a dip at the bottom, an r 59.2 hole, two slits and
/// an r 3.5 hole that touch at one point (0, -60), where the r 3.5 circle, given in three
/// arcs, stands 2.6e-8 off the slits' ends (the sketch solver's), as the pin's case gives
/// it piece by piece.
fn tangent_point_profile() -> Vec<Drawn> {
    let c35 = [2.589620916414858e-08, -63.50000000057623];
    vec![
        arc_about(
            [0.0, 0.0],
            1.0,
            60.0,
            -4.440892098500626e-16,
            0.8410686705679303,
        ),
        line([40.0, 44.721359549995796, 0.0], [40.0, 60.0, 0.0]),
        line([40.0, 60.0, 0.0], [39.2, 60.0, 0.0]),
        line([39.2, 60.0, 0.0], [39.2, 45.424222613050844, 0.0]),
        arc_about([0.0, 0.0], 1.0, 60.0, 0.8588172718823294, FRAC_PI_2),
        arc_about([0.0, 0.0], 1.0, 60.0, FRAC_PI_2, 2.282775381707464),
        line([-39.2, 45.424222613050844, 0.0], [-39.2, 60.0, 0.0]),
        line([-39.2, 60.0, 0.0], [-40.0, 60.0, 0.0]),
        line([-40.0, 60.0, 0.0], [-40.0, 44.721359549995796, 0.0]),
        arc_about([0.0, 0.0], 1.0, 60.0, 2.300523983021863, PI),
        arc_about([0.0, 0.0], 1.0, 60.0, PI, 4.211519448788037),
        line(
            [-28.81130658186081, -52.629921271516494, 0.0],
            [-2.0648102791373195, -67.27181102503482, 0.0],
        ),
        arc_about(c35, 1.0, 4.3, 4.211519448787992, 5.213258512796999),
        line(
            [2.0648103340060695, -67.27181102335074, 0.0],
            [28.81130662478856, -52.629921248016466, 0.0],
        ),
        arc_about([0.0, 0.0], 1.0, 60.0, 5.213258512796996, TAU),
        arc_about(
            [0.0, 0.0],
            -1.0,
            59.2,
            -10.494704755967625,
            -5.213258512796996,
        ),
        arc_about(
            [0.0, 0.0],
            -1.0,
            59.2,
            -5.213258512796996,
            -4.712388980792504,
        ),
        arc_about(
            [0.0, 0.0],
            -1.0,
            59.2,
            -4.712388980792504,
            -4.211519448788038,
        ),
        arc_about([0.0, 0.0], 1.0, 60.0, 4.375000755112054, 4.671916535172597),
        arc_about([0.0, 0.0], 1.0, 60.0, 4.671916535172597, 4.71238898038469),
        line(
            [-1.1021821192326178e-14, -60.0, 0.0],
            [-2.4979991726557813, -60.0, 0.0],
        ),
        arc_about(c35, 1.0, 4.3, 2.1906671803402036, 3.591648595026369),
        line(
            [-3.8718178779954653, -65.37056839523703, 0.0],
            [-19.861421682738087, -56.6173465356728, 0.0],
        ),
        arc_about([0.0, 0.0], 1.0, 60.0, 4.7528614264124105, 5.04977720647299),
        line(
            [19.861421728918845, -56.61734651947255, 0.0],
            [3.871817931313502, -65.3705683920792, 0.0],
        ),
        arc_about(c35, 1.0, 4.3, 5.833129366558602, 7.234110780429176),
        line(
            [2.4979992244482014, -60.0, 0.0],
            [2.589620712709006e-08, -60.00000000057623, 0.0],
        ),
        arc_about(c35, -1.0, 3.5, -7.853981633974484, -5.2132585127969975),
        arc_about(c35, -1.0, 3.5, -5.2132585127969975, -4.211519448787993),
        arc_about(c35, -1.0, 3.5, -4.211519448787993, -1.5707963267948974),
        arc_about([0.0, 0.0], 1.0, 60.0, 4.712388980816293, 4.7528614264124105),
    ]
}

/// The pin's `holes_touching_at_a_tangent_point_extrude_to_a_valid_solid`, extruded 3: one
/// solid of 3 times the area the curves bound, three of its holes (the two slits and the
/// r 3.5 hole) meeting at one pinch, their walls tangent there. Its pieces are given one by
/// one (the pin's case joins the arcs of one circle into one curve first, `join_arcs`), so
/// each is a wall. Counts: a wall per piece and two caps;
/// round each cap an edge per piece; an upright at each point the pieces meet, one at the
/// pinch where the pin has one per loop; each point on both caps.
#[test]
fn holes_touching_at_a_tangent_point_extrude_to_a_valid_solid() {
    let p = tangent_point_profile();
    let (counts, pinches, v) = extruded(&p, 3.0).unwrap();
    assert_eq!(pinches, 1);
    let want = 3.0 * green(&p);
    assert!(rel(v, want) < 1e-9, "{v} {want}");
    // 31 pieces in five loops: a point where each piece ends, but the three loops through
    // the pinch share one there
    let (n, points) = (p.len(), p.len() - 2);
    assert_eq!(counts, [n + 2, 2 * n + points, 2 * points], "{counts:?}");
}

/// A revolve does not hold a pinch yet: the #24569 profile with both circles is refused by
/// name, at the pinch. The pin builds a whole turn of a pinched profile but loses its holes
/// (docs/12 `pinched-profile-turned-loses-its-holes`) and refuses a part turn (status 1001), so
/// the refusal is no case made worse.
#[test]
fn a_revolve_refuses_a_pinched_region() {
    let doc = doc();
    let (p, _) = frame_profile(true, true, -1.0);
    let pieces: Vec<_> = p.iter().map(|d| d.piece.clone()).collect();
    let found = region_of_curves(
        &pieces,
        doc.resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let r = &found.regions[0].region;
    let at = r.pinches()[0];
    // the guard comes first: where the axis is does not matter
    let e = revolve(r, &found.frame, Turn::Full, &mut PlainCx::new().cx(&doc)).unwrap_err();
    assert!(
        matches!(e, MakeError::Unsupported(Unsupported::Profile(PlanarError::Pinched { at: q })) if q == at),
        "{e:?}"
    );
}

/// The one region of a drawn profile and the plane it lies in.
fn region_of(drawn: &[Drawn], doc: Document) -> (scx_planar::Region, Frame) {
    let pieces: Vec<_> = drawn.iter().map(|d| d.piece.clone()).collect();
    let found = region_of_curves(
        &pieces,
        doc.resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let [one] = found.regions.as_slice() else {
        panic!("{} regions", found.regions.len());
    };
    (one.region.clone(), found.frame)
}

/// The path of line pieces from `plane`'s origin through each of `along` (offsets in the
/// plane's own axes, `[x, y, z]`).
fn path_from(plane: &Frame, along: &[[f64; 3]]) -> Path {
    let o = plane.origin();
    let at = |q: [f64; 3]| {
        o + plane.x().as_vec() * q[0] + plane.y().as_vec() * q[1] + plane.z().as_vec() * q[2]
    };
    let mut from = o;
    let pieces: Vec<Piece> = along
        .iter()
        .map(|&q| {
            let to = at(q);
            let p = Piece::Line { from, to };
            from = to;
            p
        })
        .collect();
    Path::new(&pieces, doc().resolution()).unwrap()
}

/// The pin's linear sweep of a pinched profile (`sweep_placed` sends a path `path_as_line`
/// reads as a line to `create_linear_sweep`; a pin probe of the WR-591 plate and of two
/// holes touching builds `A l`, follow and translate alike): `scx_make::sweep` along one
/// straight line square to the profile is the region's extrusion, whatever the frame keeps
/// it perpendicular or parallel and however many collinear pieces the line is drawn in. Each
/// is one solid passing the full check, of volume `A l` (Green's area in closed form), with
/// the extrusion's counts and its radial order at each pinch upright.
#[test]
fn a_pinched_profile_sweeps_along_a_straight_line_as_its_extrusion() {
    let doc = doc();
    let parallel = PathFrame::Shaped(Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.0,
        },
        ..Shape::PLAIN
    });
    let mut failed = Vec::new();
    for (name, drawn) in [
        ("frame", frame_profile(true, true, -1.0).0),
        ("tangent point", tangent_point_profile()),
    ] {
        let (region, plane) = region_of(&drawn, doc);
        assert!(!region.pinches().is_empty(), "{name}");
        let want = 20.0 * green(&drawn).abs();
        let extruded = extruded(&drawn, 20.0).unwrap();
        for (how, frame, along) in [
            (
                "one line",
                PathFrame::Shaped(Shape::PLAIN),
                vec![[0.0, 0.0, 20.0]],
            ),
            ("parallel", parallel.clone(), vec![[0.0, 0.0, 20.0]]),
            (
                "two pieces",
                PathFrame::Shaped(Shape::PLAIN),
                vec![[0.0, 0.0, 8.0], [0.0, 0.0, 20.0]],
            ),
        ] {
            let case = format!("{name}, {how}");
            let path = path_from(&plane, &along);
            let m = match sweep(&region, &plane, &path, &frame, &mut PlainCx::new().cx(&doc)) {
                Ok(m) => m,
                Err(e) => {
                    failed.push(format!("{case}: {e:?}"));
                    continue;
                }
            };
            match checked_solid(&m.body, doc) {
                Ok((counts, v)) => {
                    if counts != extruded.0 || rel(v, want) > 1e-9 {
                        failed.push(format!("{case}: counts {counts:?} volume {v} want {want}"));
                    }
                }
                Err(e) => failed.push(format!("{case}: {e}")),
            }
            if m.faces.walls.len() != along.len() || m.faces.start.is_empty() {
                failed.push(format!("{case}: faces {:?}", m.faces));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A plain (follow) sweep of a pinched profile round a corner is still refused by name, at
/// the pinch: the pin builds neither its follow sweep round a corner nor along an arc (status
/// 1001).
#[test]
fn a_pinched_profile_followed_round_a_corner_is_refused_at_the_pinch() {
    let doc = doc();
    let (drawn, _) = frame_profile(true, true, -1.0);
    let (region, plane) = region_of(&drawn, doc);
    let at = region.pinches()[0];
    let corner = path_from(&plane, &[[0.0, 0.0, 10.0], [10.0, 0.0, 10.0]]);
    let e = sweep(
        &region,
        &plane,
        &corner,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_err();
    assert!(
        matches!(e, MakeError::Unsupported(Unsupported::Profile(PlanarError::Pinched { at: q })) if q == at),
        "{e:?}"
    );
}

/// The WR-591 plate's outline, counter-clockwise, through the point `(0, 3)` its hole
/// touches.
const WR591_OUTLINE: [[f64; 2]; 5] = [[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0], [0.0, 3.0]];
/// The WR-591 plate's triangle hole (area 1), clockwise, from the outline's point `(0, 3)`.
const WR591_HOLE: [[f64; 2]; 3] = [[0.0, 3.0], [2.0, 3.5], [2.0, 2.5]];
/// A 10 x 6 plate, counter-clockwise.
const PLATE: [[f64; 2]; 4] = [[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0]];
/// Two triangle holes in [`PLATE`] (area 2 each), clockwise, touching at `(5, 2)`.
const LEFT_TRIANGLE: [[f64; 2]; 3] = [[3.0, 3.0], [5.0, 4.0], [5.0, 2.0]];
const RIGHT_TRIANGLE: [[f64; 2]; 3] = [[5.0, 2.0], [7.0, 3.0], [7.0, 1.0]];

/// Closed polygons in `z = 0`, each from its first point round to it again.
fn polygons(loops: &[&[[f64; 2]]]) -> Vec<Drawn> {
    loops
        .iter()
        .flat_map(|p| {
            (0..p.len()).map(|i| {
                let (a, b) = (p[i], p[(i + 1) % p.len()]);
                line([a[0], a[1], 0.0], [b[0], b[1], 0.0])
            })
        })
        .collect()
}

/// A pinched profile by shape laws along a smooth open path (PF1946): its walls on the
/// procedural path sweep (module `along`), every wall through a pinch sharing that point's
/// one path, its fins in the region's radial order, its caps bounded by the region's walks.
/// The pin builds the translate sweep along an arc for two holes touching (`A 20 sin 0.5`)
/// and adds the WR-591 plate's hole there (docs/12 `pinched-profile-turned-loses-its-holes`);
/// scx builds both by Cavalieri: every section the profile, so the volume is `A` times the
/// rise along the plane's normal. Kept parallel round an arc of radius 30 by 60 degrees
/// (`A 30 sin 60`), turned both ways about the arc's axis so the profile faces along the path
/// and back along it; twisted a quarter turn along a line (`A l`); scaled by a half along it
/// (`A l (1 + s + s^2) / 3`). The WR-591 plate (59) and two triangles touching in a plate
/// (56) take every case; the #24569 frame, its circles touching its sides, the arc. Each is
/// one solid in two shells, its fins alternating round every edge and in the Boolean's
/// radial order at each pinch's path, within the resolution's approximation of its topology,
/// its volume within `1e-7` (the walls' nets are within the approximation of the law).
#[test]
fn a_pinched_profile_by_laws_along_a_smooth_path_keeps_its_holes() {
    let doc = doc();
    let parallel = Orientation::Parallel {
        least_crossing: 0.0,
    };
    let mut failed = Vec::new();
    let frame = frame_profile(true, true, -1.0).0;
    for (name, drawn) in [
        ("WR-591 plate", polygons(&[&WR591_OUTLINE, &WR591_HOLE])),
        (
            "two triangles",
            polygons(&[&PLATE, &LEFT_TRIANGLE, &RIGHT_TRIANGLE]),
        ),
        ("frame", frame.clone()),
    ] {
        let (region, plane) = region_of(&drawn, doc);
        assert!(!region.pinches().is_empty(), "{name}");
        let area = green(&drawn).abs();
        let (o, x, y) = (plane.origin(), plane.x().as_vec(), plane.y().as_vec());
        let arc = |axis: Vec3| {
            Path::new(
                &[Piece::Arc {
                    centre: o - x * 30.0,
                    axis: axis.normalized().unwrap(),
                    start: o,
                    angle: PI / 3.0,
                }],
                doc.resolution(),
            )
            .unwrap()
        };
        let line = path_from(&plane, &[[0.0, 0.0, 20.0]]);
        let rise = 30.0 * fmath::sin(PI / 3.0);
        for (how, path, shape, want) in [
            (
                "parallel round an arc",
                arc(y),
                Shape {
                    orientation: parallel,
                    ..Shape::PLAIN
                },
                area * rise,
            ),
            (
                "parallel round an arc, facing back",
                arc(y * -1.0),
                Shape {
                    orientation: parallel,
                    ..Shape::PLAIN
                },
                area * rise,
            ),
            (
                "twisted along a line",
                line.clone(),
                Shape {
                    twist: FRAC_PI_2,
                    ..Shape::PLAIN
                },
                area * 20.0,
            ),
            (
                "scaled along a line",
                line.clone(),
                Shape {
                    end_scale: 0.5,
                    ..Shape::PLAIN
                },
                area * 20.0 * 1.75 / 3.0,
            ),
        ] {
            // the #24569 frame's circles once, round the arc: its procedural walls' volume
            // integrals take most of a minute a case
            if name == "frame" && how != "parallel round an arc" {
                continue;
            }
            let case = format!("{name}, {how}");
            let frame = PathFrame::Shaped(shape);
            let m = match sweep(&region, &plane, &path, &frame, &mut PlainCx::new().cx(&doc)) {
                Ok(m) => m,
                Err(e) => {
                    failed.push(format!("{case}: {e:?}"));
                    continue;
                }
            };
            match closed_walls(&m.body, doc) {
                Ok((_, v)) => {
                    if rel(v, want) > 1e-7 {
                        failed.push(format!("{case}: volume {v} want {want}"));
                    }
                }
                Err(e) => failed.push(format!("{case}: {e}")),
            }
            if m.faces.start.is_empty() || m.faces.end.is_empty() {
                failed.push(format!("{case}: faces {:?}", m.faces));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A pinched profile translated round corners (PF1961, the pin's translate `sweep_placed`):
/// the path cut at its corners into runs, each run's walls the profile carried parallel along
/// it on the procedural walls, sharing the run before's end vertices and rims, each pinch one
/// path per run shared by every wall there. The pin builds two holes touching in a plate
/// (56) and the WR-591 plate (59) along an L; scx builds both by Cavalieri: every section the
/// profile, so the volume is `A` times the rise along the plane's normal, 12 here, along the
/// path facing the profile's normal and against it. Each is one solid in two shells, its fins
/// alternating round every edge and in the Boolean's radial order at each pinch's path, its
/// volume within `1e-7`.
#[test]
fn a_pinched_profile_translated_round_corners_keeps_its_holes() {
    let doc = doc();
    let parallel = PathFrame::Shaped(Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.0,
        },
        ..Shape::PLAIN
    });
    let mut failed = Vec::new();
    for (name, drawn) in [
        ("WR-591 plate", polygons(&[&WR591_OUTLINE, &WR591_HOLE])),
        (
            "two triangles",
            polygons(&[&PLATE, &LEFT_TRIANGLE, &RIGHT_TRIANGLE]),
        ),
    ] {
        let (region, plane) = region_of(&drawn, doc);
        let want = green(&drawn).abs() * 12.0;
        for (how, along) in [
            ("an L", [[0.0, 0.0, 6.0], [3.0, 0.0, 12.0]]),
            ("an L, facing back", [[0.0, 0.0, -6.0], [0.0, 3.0, -12.0]]),
        ] {
            let case = format!("{name}, {how}");
            let path = path_from(&plane, &along);
            let m = match sweep(
                &region,
                &plane,
                &path,
                &parallel,
                &mut PlainCx::new().cx(&doc),
            ) {
                Ok(m) => m,
                Err(e) => {
                    failed.push(format!("{case}: {e:?}"));
                    continue;
                }
            };
            match closed_walls(&m.body, doc) {
                Ok((_, v)) => {
                    if rel(v, want) > 1e-7 {
                        failed.push(format!("{case}: volume {v} want {want}"));
                    }
                }
                Err(e) => failed.push(format!("{case}: {e}")),
            }
            if m.faces.walls.len() != 2 {
                failed.push(format!("{case}: runs {}", m.faces.walls.len()));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A pinched profile translated along a line, then round a corner onto an arc (PF1973,
/// `along::build_runs`): the line rises 6 along the plane's normal; the arc, a quarter turn
/// of radius `3 sqrt 2` about the plane's `y` through (3, 0, 9), leaves the line's end at 45
/// degrees to it and rises 6 more to (0, 0, 12), its tangent never dipping to the profile's
/// plane. The arc's run carries the profile parallel through the arc's own motion. Every
/// section is the profile, so the volume is `A` times 12 (Cavalieri), facing the profile's
/// normal and against it; two runs, one solid, within `1e-7`.
#[test]
fn a_pinched_profile_translated_along_a_line_then_round_a_corner_onto_an_arc() {
    let doc = doc();
    let parallel = PathFrame::Shaped(Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.0,
        },
        ..Shape::PLAIN
    });
    let mut failed = Vec::new();
    for (name, drawn) in [
        ("WR-591 plate", polygons(&[&WR591_OUTLINE, &WR591_HOLE])),
        (
            "two triangles",
            polygons(&[&PLATE, &LEFT_TRIANGLE, &RIGHT_TRIANGLE]),
        ),
    ] {
        let (region, plane) = region_of(&drawn, doc);
        let want = green(&drawn).abs() * 12.0;
        for (how, up) in [("facing", 1.0), ("facing back", -1.0)] {
            let case = format!("{name}, {how}");
            let o = plane.origin();
            let at = |q: [f64; 3]| {
                o + plane.x().as_vec() * q[0]
                    + plane.y().as_vec() * q[1]
                    + plane.z().as_vec() * (up * q[2])
            };
            let pieces = [
                Piece::Line {
                    from: o,
                    to: at([0.0, 0.0, 6.0]),
                },
                Piece::Arc {
                    centre: at([3.0, 0.0, 9.0]),
                    axis: (plane.y().as_vec() * up).normalized().unwrap(),
                    start: at([0.0, 0.0, 6.0]),
                    angle: FRAC_PI_2,
                },
            ];
            let path = Path::new(&pieces, doc.resolution()).unwrap();
            assert_eq!(path.corners().count(), 1, "{case}");
            let m = match sweep(
                &region,
                &plane,
                &path,
                &parallel,
                &mut PlainCx::new().cx(&doc),
            ) {
                Ok(m) => m,
                Err(e) => {
                    failed.push(format!("{case}: {e:?}"));
                    continue;
                }
            };
            match closed_walls(&m.body, doc) {
                Ok((_, v)) => {
                    if rel(v, want) > 1e-7 {
                        failed.push(format!("{case}: volume {v} want {want}"));
                    }
                }
                Err(e) => failed.push(format!("{case}: {e}")),
            }
            if m.faces.walls.len() != 2 {
                failed.push(format!("{case}: runs {}", m.faces.walls.len()));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A region of closed polygons in `plane`'s `x, y` plane, its loops kept apart at the points
/// where they touch (`Region::with_pinches`): the first polygon the outer loop.
fn pinched_region(loops: &[&[[f64; 2]]]) -> scx_planar::Region {
    let poly = |p: &[[f64; 2]]| -> Vec<scx_planar::Segment> {
        (0..p.len())
            .map(|i| {
                let (a, b) = (p[i], p[(i + 1) % p.len()]);
                scx_planar::Segment::line(
                    scx_num::vector2d::Point2::new(a[0], a[1]),
                    scx_num::vector2d::Point2::new(b[0], b[1]),
                )
            })
            .collect()
    };
    scx_planar::Region::with_pinches(
        poly(loops[0]),
        loops[1..].iter().map(|l| poly(l)).collect(),
        doc().resolution(),
    )
    .unwrap()
}

/// A polygon's area and first moment about the `y` axis, `[A, int x dA]`, in closed form
/// (Green's theorem over its edges), whatever way round it runs.
fn area_moment(p: &[[f64; 2]]) -> [f64; 2] {
    let (mut a, mut mx) = (0.0, 0.0);
    for i in 0..p.len() {
        let ([x0, y0], [x1, y1]) = (p[i], p[(i + 1) % p.len()]);
        let c = x0 * y1 - x1 * y0;
        a += 0.5 * c;
        mx += (x0 + x1) * c / 6.0;
    }
    let s = a.signum();
    [a * s, mx * s]
}

/// The pin's screw sweep of a pinched profile (`screw_sweep` through
/// `create_plane_with_3d_curves`, whose `join_touching_loops` joins a hole touching another
/// loop into it): a pin probe at 303f928276 builds a 3 x 1.5 section from radius 5 with a
/// triangle hole touching its inner side (349.7639820996636), the same section with the hole
/// clear of it (348.1931857728687) and a 4 x 1.5 section with two triangles touching each
/// other (485.8996637552214), two turns of pitch 2 about the section's `y` axis, each to
/// Pappus (`2 pi turns int x dA`) and passing the pin's check. scx shares each pinch's path
/// between every wall through it, its fins in the region's radial order, and bounds each cap
/// by the region's walks: one solid in two shells, the Boolean's radial order at each pinch's
/// path, within the resolution's approximation of its topology, one face per wall and two
/// caps, volume to Pappus within `1e-7`. Mirrored to `x < 0` (the generators run against the
/// loops) it is the same. Across the helix (the axis square to the plane through the
/// section, a twisted extrusion, a quarter turn of pitch 20) its volume is `A` times the rise
/// (Cavalieri). A pinched section touching the axis is still refused at the pinch.
#[test]
fn a_pinched_profile_screws_round_an_axis_keeping_its_holes() {
    use scx_make::{Screw, ScrewAxis, screw};
    let doc = doc();
    let side: [[f64; 2]; 5] = [[5.0, 0.0], [8.0, 0.0], [8.0, 1.5], [5.0, 1.5], [5.0, 0.75]];
    let side_hole: [[f64; 2]; 3] = [[5.0, 0.75], [6.0, 0.5], [6.0, 1.0]];
    let wide: [[f64; 2]; 4] = [[5.0, 0.0], [9.0, 0.0], [9.0, 1.5], [5.0, 1.5]];
    let first: [[f64; 2]; 3] = [[5.5, 0.75], [6.5, 0.5], [6.5, 1.0]];
    let second: [[f64; 2]; 3] = [[6.5, 0.5], [7.5, 0.25], [7.5, 0.75]];
    let mirror = |p: &[[f64; 2]]| -> Vec<[f64; 2]> { p.iter().map(|q| [-q[0], q[1]]).collect() };
    let (side_m, side_hole_m) = (mirror(&side), mirror(&side_hole));
    let motion = Screw {
        pitch: 2.0,
        turns: 2.0,
        law: Vec::new(),
    };
    let plain = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let pin = [349.763_982_099_663_6, 485.899_663_755_221_4];
    let mut failed = Vec::new();
    for (name, loops, want_pin) in [
        (
            "hole on the side",
            vec![&side[..], &side_hole[..]],
            Some(pin[0]),
        ),
        (
            "two holes touching",
            vec![&wide[..], &first[..], &second[..]],
            Some(pin[1]),
        ),
        (
            "mirrored",
            vec![&side_m[..], &side_hole_m[..]],
            Some(pin[0]),
        ),
    ] {
        let region = pinched_region(&loops);
        assert!(!region.pinches().is_empty(), "{name}: no pinch");
        let moment: f64 = loops
            .iter()
            .enumerate()
            .map(|(k, l)| area_moment(l)[1].abs() * if k == 0 { 1.0 } else { -1.0 })
            .sum();
        let want = TAU * motion.turns * moment;
        if let Some(p) = want_pin {
            assert!(
                rel(want, p) < 1e-12,
                "{name}: Pappus {want} vs the pin's {p}"
            );
        }
        let segments: usize = loops.iter().map(|l| l.len()).sum();
        let got = screw(
            &region,
            &plain,
            ScrewAxis::of(&plain),
            &motion,
            &mut PlainCx::new().cx(&doc),
        )
        .map_err(|e| format!("{e:?}"))
        .and_then(|m| closed_walls(&m.body, doc));
        match got {
            Ok((counts, v)) if counts[0] == segments + 2 && rel(v, want) < 1e-7 => {}
            other => failed.push(format!("{name}: {other:?}, want {want}")),
        }
    }
    // across the helix: a twisted extrusion of the side section
    let region = pinched_region(&[&side, &side_hole]);
    let area = area_moment(&side)[0] - area_moment(&side_hole)[0];
    let twist = Screw {
        pitch: 20.0,
        turns: 0.25,
        law: Vec::new(),
    };
    let axis = ScrewAxis {
        origin: Point3::new(7.0, 0.75, 0.0),
        direction: Vec3::new(0.0, 0.0, 1.0),
    };
    let got = screw(&region, &plain, axis, &twist, &mut PlainCx::new().cx(&doc))
        .map_err(|e| format!("{e:?}"))
        .and_then(|m| closed_walls(&m.body, doc));
    let want = area * twist.pitch * twist.turns;
    match got {
        Ok((counts, v)) if counts[0] == 8 + 2 && rel(v, want) < 1e-7 => {}
        other => failed.push(format!("across the helix: {other:?}, want {want}")),
    }
    assert!(failed.is_empty(), "{failed:#?}");
    // a pinched section on the axis is refused at the pinch
    let on_axis: [[f64; 2]; 5] = [[0.0, 0.0], [3.0, 0.0], [3.0, 1.5], [0.0, 1.5], [0.0, 0.75]];
    let on_axis_hole: [[f64; 2]; 3] = [[0.0, 0.75], [1.0, 0.5], [1.0, 1.0]];
    let region = pinched_region(&[&on_axis, &on_axis_hole]);
    let at = region.pinches()[0];
    let e = screw(
        &region,
        &plain,
        ScrewAxis::of(&plain),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_err();
    assert!(
        matches!(e, MakeError::Unsupported(Unsupported::Profile(PlanarError::Pinched { at: q })) if q == at),
        "{e:?}"
    );
}

/// A quarter of an ellipse as a rational quadratic Bézier from `a` to `b`, its control `m`
/// the corner of the ellipse's box between them (middle weight `1 / sqrt 2`): exactly the
/// ellipse's quarter, of Green's share `(a x b) / 2` plus the quarter's segment, `pi ab / 4`
/// less the triangle `centre, a, b`.
fn quarter(c: [f64; 2], a: [f64; 2], m: [f64; 2], b: [f64; 2]) -> Drawn {
    let k = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let n = scx_nurbs::NurbsCurve::new(
        k,
        vec![[a[0], a[1], 0.0], [m[0], m[1], 0.0], [b[0], b[1], 0.0]],
        Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
    )
    .unwrap();
    // the semi-axes are the box's sides; the quarter turns by the sign of (a - c) x (b - c)
    let (ua, ub) = ([a[0] - c[0], a[1] - c[1]], [b[0] - c[0], b[1] - c[1]]);
    let turn = ua[0] * ub[1] - ua[1] * ub[0];
    let semi = (ua[0].abs() + ua[1].abs()) * (ub[0].abs() + ub[1].abs());
    let segment = turn.signum() * (0.25 * PI * semi - 0.5 * turn.abs());
    Drawn {
        piece: (
            Curve::Nurbs(std::sync::Arc::new(n)),
            Extent1d::new(0.0, 1.0).unwrap(),
        ),
        green: 0.5 * (c[0] * (b[1] - a[1]) - c[1] * (b[0] - a[0]))
            + 0.5 * (ua[0] * ub[1] - ua[1] * ub[0])
            + segment,
    }
}

/// A cubic Bézier, with its Green's share `1/2 \int x dy - y dx` by three-point
/// Gauss-Legendre, exact for the integrand's degree 5.
fn cubic(p: [[f64; 2]; 4]) -> Drawn {
    let k = scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let n =
        scx_nurbs::NurbsCurve::new(k, p.iter().map(|q| [q[0], q[1], 0.0]).collect(), None).unwrap();
    let at = |t: f64| {
        let u = 1.0 - t;
        let b = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
        let d = [
            -3.0 * u * u,
            3.0 * u * u - 6.0 * u * t,
            6.0 * u * t - 3.0 * t * t,
            3.0 * t * t,
        ];
        let f = |w: [f64; 4], i: usize| (0..4).map(|j| w[j] * p[j][i]).sum::<f64>();
        f(b, 0) * f(d, 1) - f(b, 1) * f(d, 0)
    };
    let r = (0.6f64).sqrt();
    let gl = [(-r, 5.0 / 9.0), (0.0, 8.0 / 9.0), (r, 5.0 / 9.0)];
    let green = 0.5
        * gl.iter()
            .map(|&(x, w)| 0.5 * w * at(0.5 * (x + 1.0)))
            .sum::<f64>();
    Drawn {
        piece: (
            Curve::Nurbs(std::sync::Arc::new(n)),
            Extent1d::new(0.0, 1.0).unwrap(),
        ),
        green,
    }
}

/// The 4 x 3 rectangle split at `(2, 0)` on its bottom side, where its holes below touch it.
fn split_rectangle() -> Vec<Drawn> {
    vec![
        line([0.0, 0.0, 0.0], [2.0, 0.0, 0.0]),
        line([2.0, 0.0, 0.0], [4.0, 0.0, 0.0]),
        line([4.0, 0.0, 0.0], [4.0, 3.0, 0.0]),
        line([4.0, 3.0, 0.0], [0.0, 3.0, 0.0]),
        line([0.0, 3.0, 0.0], [0.0, 0.0, 0.0]),
    ]
}

/// The extrusion `h` of a drawn profile with its pinch count, counts and volume; the full
/// check finds nothing, leaves nothing undecided and classes the body one solid, and the
/// Boolean's radial order agrees with the extrusion's at the pinch.
fn extruded_checked(drawn: &[Drawn], h: f64) -> ([usize; 3], usize, f64) {
    let doc = doc();
    let (region, frame) = region_of(drawn, doc);
    let pinches = region.pinches().len();
    let found = region_of_curves(
        &drawn.iter().map(|d| d.piece.clone()).collect::<Vec<_>>(),
        doc.resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let m = extrude_joined(
        &region,
        &found.regions[0].joins,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(h)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let check = scx_check::check(&m.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(check.list.is_empty(), "{check:?}");
    assert!(check.undecided.is_empty(), "{check:?}");
    assert_eq!(check.class, Class::Solid);
    radial_orders_agree(&m.body, doc).unwrap();
    let (counts, v) = volume_and_counts(&m.body).unwrap();
    (counts, pinches, v)
}

/// The pin's `join_touching_loops` (WR-405) joins loops touching at a shared vertex whatever
/// their curves; here the rays at the pinch that are not lines or arcs are ordered by where
/// they first cross the circle past the joint's reach, enclosed by bisection
/// (`general::first_crossing`). A cubic hole with a corner on the rectangle's side: the pin's
/// volume 9.75 (probe at pin 303f928276, counts [9, 21, 12], check clean), here in closed
/// form; one upright at the pinch where the pin has one per loop.
#[test]
fn a_cubic_hole_cornered_on_a_side_is_a_pinch() {
    let mut p = split_rectangle();
    p.push(cubic([[2.0, 0.0], [1.0, 0.5], [1.0, 2.0], [2.0, 2.0]]));
    p.push(cubic([[2.0, 2.0], [3.0, 2.0], [3.0, 0.5], [2.0, 0.0]]));
    let (counts, pinches, v) = extruded(&p, 1.0).unwrap();
    assert_eq!(pinches, 1);
    let want = green(&p);
    assert!(rel(want, 9.75) < 1e-14, "{want}");
    assert!(rel(v, want) < 1e-9, "{v} {want}");
    assert_eq!(counts, [9, 20, 12]);
}

/// Cubics leaving the pinch along the side they touch (tangent to it there): their rays
/// part from the side's only past the joint's reach, where the bisection reads them. The
/// pin's volume 9.2 (probe at pin 303f928276, counts [10, 24, 14], check clean). The full
/// check orders the plane and the cubic's wall tangent along the pinch's upright by the
/// wall's certified section (PF2061, as [`an_ellipse_hole_tangent_to_a_side_is_a_pinch`]).
#[test]
fn a_cubic_hole_tangent_to_a_side_is_a_pinch() {
    let mut p = split_rectangle();
    p.push(cubic([[2.0, 0.0], [1.0, 0.0], [1.0, 1.5], [1.5, 2.0]]));
    p.push(line([1.5, 2.0, 0.0], [2.5, 2.0, 0.0]));
    p.push(cubic([[2.5, 2.0], [3.0, 1.5], [3.0, 0.0], [2.0, 0.0]]));
    let (counts, pinches, v) = extruded_checked(&p, 1.0);
    assert_eq!(pinches, 1);
    let want = green(&p);
    assert!(rel(want, 9.2) < 1e-14, "{want}");
    assert!(rel(v, want) < 1e-9, "{v} {want}");
    assert_eq!(counts, [10, 23, 14]);
}

/// An ellipse (semi-axes 1.5 and 1 about (2, 1)) tangent to the rectangle's side at its
/// vertex, drawn as four rational quarters: the pin's volume `12 - 1.5 pi` (probe at pin
/// 303f928276, counts [11, 27, 16], check clean). The ellipse's rays are ordered past the
/// reach of its largest radius of curvature. The full check finds nothing and orders the
/// plane and the elliptic wall tangent along the pinch's upright by the wall's section, the
/// ellipse, read by its osculating circle with a certified bound (PF2061; the pin's
/// certified `tangent_sections` takes planes and cylinders only and falls back to a sampled
/// reading). Ordered by the extrusion from the certified rays, and the Boolean's order
/// agrees.
#[test]
fn an_ellipse_hole_tangent_to_a_side_is_a_pinch() {
    let mut p = split_rectangle();
    let c = [2.0, 1.0];
    p.push(quarter(c, [2.0, 0.0], [0.5, 0.0], [0.5, 1.0]));
    p.push(quarter(c, [0.5, 1.0], [0.5, 2.0], [2.0, 2.0]));
    p.push(quarter(c, [2.0, 2.0], [3.5, 2.0], [3.5, 1.0]));
    p.push(quarter(c, [3.5, 1.0], [3.5, 0.0], [2.0, 0.0]));
    let (counts, pinches, v) = extruded_checked(&p, 1.0);
    assert_eq!(pinches, 1);
    let want = 12.0 - 1.5 * PI;
    assert!(rel(green(&p), want) < 1e-14, "{}", green(&p));
    assert!(rel(v, want) < 1e-9, "{v} {want}");
    assert_eq!(counts, [11, 26, 16]);
}

/// The ellipse hole and the cubic hole tangent to the rectangle's side at the pinch
/// ([`an_ellipse_hole_tangent_to_a_side_is_a_pinch`],
/// [`a_cubic_hole_tangent_to_a_side_is_a_pinch`]) swept along one straight line square to
/// the profile: one solid of volume `A l` passing the full check with nothing undecided, the
/// plane and the curved wall tangent along the pinch's upright read by the wall's section
/// (PF2061), whatever surface the sweep gives the wall.
#[test]
fn tangent_curve_holes_swept_along_a_line_are_decided() {
    let doc = doc();
    let mut ellipse = split_rectangle();
    let c = [2.0, 1.0];
    ellipse.push(quarter(c, [2.0, 0.0], [0.5, 0.0], [0.5, 1.0]));
    ellipse.push(quarter(c, [0.5, 1.0], [0.5, 2.0], [2.0, 2.0]));
    ellipse.push(quarter(c, [2.0, 2.0], [3.5, 2.0], [3.5, 1.0]));
    ellipse.push(quarter(c, [3.5, 1.0], [3.5, 0.0], [2.0, 0.0]));
    let mut cubics = split_rectangle();
    cubics.push(cubic([[2.0, 0.0], [1.0, 0.0], [1.0, 1.5], [1.5, 2.0]]));
    cubics.push(line([1.5, 2.0, 0.0], [2.5, 2.0, 0.0]));
    cubics.push(cubic([[2.5, 2.0], [3.0, 1.5], [3.0, 0.0], [2.0, 0.0]]));
    let mut failed = Vec::new();
    for (name, drawn) in [("ellipse", ellipse), ("cubics", cubics)] {
        let (region, plane) = region_of(&drawn, doc);
        let path = path_from(&plane, &[[0.0, 0.0, 5.0]]);
        let m = sweep(
            &region,
            &plane,
            &path,
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        match checked_solid(&m.body, doc) {
            Ok((_, v)) => {
                let want = 5.0 * green(&drawn).abs();
                if rel(v, want) > 1e-9 {
                    failed.push(format!("{name}: volume {v} want {want}"));
                }
            }
            Err(e) => failed.push(format!("{name}: {e}")),
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A hole touching the frame's side part way along a curve, read by `find_profiles` (the
/// pin's sketch path): the tangent point is found where it lies (`touch_split`) and the
/// region is pinched there. The pin's sketch finds the touch only where a chord point of its
/// curve falls on the side (probe at pin 303f928276: an ellipse touching at its axis end
/// extrudes to `12 - 1.5 pi`, 11 faces, check clean; turned 30 degrees it finds no profile;
/// a cubic touching mid-curve is no pinch and its extrusion fails the pin's check). Here
/// each extrudes to one solid of Green's volume, the full check finding nothing, with the
/// tie at the pinch's upright undecided as for the tangent cases above (PF2061).
#[test]
fn a_hole_touching_a_side_part_way_along_a_curve_extrudes_pinched() {
    use scx_make::extrude;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_planar::{Segment, find_profiles};
    let l = |a: [f64; 2], b: [f64; 2]| Segment::line(Point2::from(a), Point2::from(b));
    let frame = || {
        vec![
            l([0.0, 0.0], [4.0, 0.0]),
            l([4.0, 0.0], [4.0, 3.0]),
            l([4.0, 3.0], [0.0, 3.0]),
            l([0.0, 3.0], [0.0, 0.0]),
        ]
    };
    // An ellipse of semi-axes 1.5 and 1 turned `turn` degrees, its lowest point on y = 0,
    // drawn as two arcs seamed at its own angle `seam` and half a turn on.
    let ellipse = |turn: f64, seam: f64| {
        let (s, k) = fmath::sin_cos(turn.to_radians());
        let c = Point2::new(2.0, (2.25 * s * s + k * k).sqrt());
        let major = Vec2::new(1.5 * k, 1.5 * s);
        let at = |phi: f64| {
            let (sp, cp) = fmath::sin_cos(phi.to_radians());
            Point2::new(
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
    };
    let mut cases: Vec<(String, Vec<Segment>, f64)> = Vec::new();
    for (turn, seam) in [(0.0, 70.0), (30.0, 10.0)] {
        let mut p = frame();
        p.extend(ellipse(turn, seam));
        cases.push((format!("ellipse turned {turn}"), p, 12.0 - 1.5 * PI));
    }
    // y = (1 - 2t)^2 under the line y = 1, its lowest point (2, 0) at t = 1/2: the lens is
    // 48 int t^2 (1 - t)^2 = 1.6.
    let mut p = frame();
    p.push(Segment::Cubic {
        start: Point2::new(1.0, 1.0),
        c1: Point2::new(1.0, -1.0 / 3.0),
        c2: Point2::new(3.0, -1.0 / 3.0),
        end: Point2::new(3.0, 1.0),
    });
    p.push(l([3.0, 1.0], [1.0, 1.0]));
    cases.push(("cubic".into(), p, 10.4));
    let doc = doc();
    let flat = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for (case, p, want) in cases {
        let found =
            find_profiles(&p, doc.resolution(), &mut Budget::unlimited(), &Stop::new()).unwrap();
        let region = &found
            .profiles
            .iter()
            .find(|q| !q.region.pinches().is_empty())
            .unwrap_or_else(|| panic!("{case}: no pinched profile"))
            .region;
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        let m = extrude(region, &flat, span, &mut PlainCx::new().cx(&doc)).unwrap();
        let check = scx_check::check(&m.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(check.list.is_empty(), "{case}: {check:?}");
        assert_eq!(check.class, Class::Solid, "{case}");
        assert!(
            check.undecided.iter().all(|u| matches!(
                u,
                scx_check::Undecided::RadialOrder {
                    why: scx_check::Why::Tangent,
                    ..
                }
            )),
            "{case}: {:?}",
            check.undecided
        );
        radial_orders_agree(&m.body, doc).unwrap();
        let (_, v) = volume_and_counts(&m.body).unwrap();
        assert!(rel(v, want) < 1e-9, "{case}: {v} {want}");
    }
}
