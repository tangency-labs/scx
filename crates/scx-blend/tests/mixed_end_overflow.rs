// Written for solidcorex. Apache-2.0.
//! The pin's `issue_2358_mixed_end_overflow` (tangency-labs/solidcore#2358): a cylinder of
//! radius 6 standing 2 into a 60 x 60 x 10 plate, tilted about y, its root rounded.
//!
//! Tilted 20 degrees, the cylinder's bottom cap rises out of the plate on the -x side by
//! `6 sin 20 - 2 cos 20`: the root's round ends at the two vertices where the root ellipse
//! meets the cap's chord on the plate, Ends of mixed convexity (the root concave, the cap's
//! rim convex) on the cap. The round's rail on the wall ends on the rim only while
//! `r <= r* = (6 sin 20 - 2 cos 20) / (1 - sin 20) = 0.262524174`; past it the rail passes
//! over the rim and the round is refused (`OverflowsSideEdge`, the pin's
//! `refuse_end_overflowing_side_edge`) naming the largest radius whose rail still ends on
//! the rim, less the part's resolution (1e-5): 0.262514174, the pin's and the fork's.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, GeomError, InsertError, Size, blend};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The plate with the boss tilted `deg` about y, its foot 2 into the plate, the cylinder
/// first turned `seam` degrees about its axis (moving its seam).
fn boss(deg: f64, seam: f64) -> Brep {
    let a = deg.to_radians();
    let (s, c) = (fmath::sin(a), fmath::cos(a));
    let doc = Document::default();
    let corner = Frame::new(
        Point3::new(-30.0, -30.0, -10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let plate = made::block(&corner, [mm(60.0), mm(60.0), mm(10.0)], &doc)
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(-2.0 * s, 0.0, -2.0 * c),
        Vec3::new(s, 0.0, c),
        {
            let (ss, cs) = (fmath::sin(seam.to_radians()), fmath::cos(seam.to_radians()));
            Vec3::new(cs * c, ss, -cs * s)
        },
    )
    .unwrap();
    let cyl = made::cylinder(&axis, mm(6.0), mm(25.0), &doc).unwrap().body;
    with_cx(|cx| boolean(&plate, &cyl, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The root ellipse's edges: on the plate's top, their middles on the cylinder.
fn root(b: &Brep, deg: f64) -> Vec<EdgeId> {
    let a = deg.to_radians();
    let axis = Vec3::new(fmath::sin(a), 0.0, fmath::cos(a));
    let foot = Point3::new(-2.0 * fmath::sin(a), 0.0, -2.0 * fmath::cos(a));
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let ps = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
            if ps.iter().any(|p| p.z.abs() > 1e-6) {
                return false;
            }
            let d = ps[1] - foot;
            let q = d - axis * d.dot(axis);
            (q.length() - 6.0).abs() < 1e-6
        })
        .map(scx_brep::Edge::id)
        .collect()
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

/// The root of the boss tilted `deg`, seam turned `seam`, rounded `r`: the volume removed
/// and the face count, or the refusal.
fn rounded(deg: f64, seam: f64, r: f64) -> Result<(f64, usize), GeomError> {
    let b = boss(deg, seam);
    let before = vol(&b);
    let es = root(&b, deg);
    assert_eq!(
        es.len(),
        if seam == 0.0 { 2 } else { 1 },
        "the root's edges"
    );
    let ask = BlendAsk {
        edges: es,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    match with_cx(|cx| blend(&b, &[ask], cx)) {
        Ok(d) => Ok((before - vol(&d.done.body), d.done.body.faces().count())),
        Err(InsertError::Geom { cause, .. }) => Err(cause),
        Err(e) => panic!("{deg} {seam} {r}: {e:?}"),
    }
}

/// The bound r*, closed form.
fn bound() -> f64 {
    let a = 20.0_f64.to_radians();
    (6.0 * fmath::sin(a) - 2.0 * fmath::cos(a)) / (1.0 - fmath::sin(a))
}

/// The largest radius named: r* less the part's resolution, the pin's 0.262514174.
fn named(cause: &GeomError) -> f64 {
    let GeomError::OverflowsSideEdge { fits, .. } = cause else {
        panic!("{cause:?}");
    };
    assert!((fits - 0.262_514_174).abs() <= 1e-9, "{fits}");
    assert!(
        (fits - (bound() - 1e-5)).abs() <= 1e-9,
        "{fits} against {}",
        bound()
    );
    *fits
}

/// Tilted 20 degrees and rounded 1.5 (and just past the bound): refused, naming r* less the
/// part's resolution (the pin's `tilt_20_is_refused_naming_the_largest_radius`).
#[test]
fn tilt_20_is_refused_naming_the_largest_radius() {
    assert!((bound() - 0.262_524_174).abs() <= 1e-9, "{}", bound());
    for r in [1.5, 0.27] {
        let cause = rounded(20.0, 0.0, r).unwrap_err();
        named(&cause);
    }
}

/// Tilted 20 degrees with the seam turned 170 degrees, into the cap's overhang, which splits
/// the rim there: still refused naming r* less the resolution, the most over both edges of
/// the split rim (the pin's `side_edge_chain_to`;
/// `tilt_20_seam_over_the_rim_refused_on_the_whole_rim`'s refusal). The first edge alone
/// names 0.26174.
#[test]
fn tilt_20_seam_over_the_rim_refused_on_the_whole_rim() {
    let cause = rounded(20.0, 170.0, 1.5).unwrap_err();
    named(&cause);
}

/// Below the bound the round builds, 10 faces: the round is one face across the cylinder's
/// seam, where the pin splits it in two (row `PF2703`, docs/12 `seam-split-blend-face`; the pin's `tilt_20_below_the_bound_builds`
/// at 0.25 and 0.2625: the pin removes -0.576118851131 and -0.635617720312; scx's volume
/// of the same round is within 1e-7 of each). At 0.2625 the wall's rail crosses the rim
/// at a shallow angle, within the rim's accuracy of it over most of the overhang: the
/// leave's window reaches back to the exact crossing (`leave::Leaver::shallow`).
#[test]
fn tilt_20_below_the_bound_builds() {
    for (r, want) in [(0.25, -0.576_118_851_131), (0.2625, -0.635_617_720_312)] {
        let (removed, faces) = rounded(20.0, 0.0, r).unwrap();
        assert!((removed - want).abs() <= 1e-7, "{r}: {removed}");
        assert_eq!(faces, 10);
    }
}

/// Tilted 40 degrees with the seam turned 125.13 degrees onto the cap's chord side, rounded
/// 1.5: the rails end on the rim across the seam's vertex and the round builds, 10 faces (the
/// pin's `tilt_40_rail_continued_across_the_seam_vertex`: -33.432507092853 removed; scx's
/// within 1e-7 of it).
#[test]
fn tilt_40_rail_continued_across_the_seam_vertex() {
    let (removed, faces) = rounded(40.0, 125.13, 1.5).unwrap();
    assert!((removed - -33.432_507_092_853).abs() <= 1e-7, "{removed}");
    assert_eq!(faces, 10);
}

/// At the radius the refusal names, 0.262514174, the round builds, 10 faces (one round face
/// across the seam, row `PF2703`). The rail on the
/// wall crosses the rim and back within 0.03 of the overhang's middle, between two of the
/// run-out's samples: its end is the first crossing, not the second. The pin builds this
/// radius on the seam turned 170 degrees (`tilt_20_seam_over_the_rim_refused_on_the_whole_rim`:
/// -0.635686873036 removed, 10 faces, the same round); scx's volume is within 1e-7 of it.
#[test]
fn tilt_20_at_the_named_radius_builds() {
    let (removed, faces) = rounded(20.0, 0.0, 0.262_514_174).unwrap();
    assert!((removed - -0.635_686_873_036).abs() <= 1e-7, "{removed}");
    assert_eq!(faces, 10);
}

/// The pin's `tilt_20_seam_over_the_rim_refused_on_the_whole_rim`, its second half: at the
/// radius it names the round builds, 10 faces. The -y End's rail ends past the seam's vertex,
/// on the rim's next piece: the End re-ends that piece there and carries the wall's seam
/// across the rail (the pin's `side_edge_chain_to` with `calc_rail_int_edgeuse`'s
/// continuation across a seam's vertex, the fork's 63c7962). The pin removes
/// -0.635686873036, scx within 1e-7 of it. At 0.2625 too, which the pin tests with the seam
/// at 0 only: a seam is the surface's parameterisation, so the volume is the seam-0 round's
/// (`tilt_20_below_the_bound_builds`, `tilt_20_at_the_named_radius_builds`) to the
/// integration's accuracy, at both radii.
#[test]
fn tilt_20_seam_over_the_rim_builds_at_the_named_radius() {
    for (r, want) in [(0.262_514_174, Some(-0.635_686_873_036)), (0.2625, None)] {
        let b = boss(20.0, 170.0);
        let before = vol(&b);
        let ask = BlendAsk {
            edges: root(&b, 20.0),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let done = with_cx(|cx| blend(&b, &[ask], cx))
            .unwrap_or_else(|e| panic!("{r}: {e:?}"))
            .done
            .body;
        let report = with_cx(|cx| scx_check::check(&done, cx, scx_check::Scope::Full)).unwrap();
        assert!(report.list.is_empty(), "{r}: {report:?}");
        assert_eq!(done.faces().count(), 10, "{r}");
        let removed = before - vol(&done);
        if let Some(want) = want {
            assert!((removed - want).abs() <= 1e-7, "{r}: {removed}");
        }
        let (seam_0, _) = rounded(20.0, 0.0, r).unwrap();
        assert!(
            (removed - seam_0).abs() <= 1e-7,
            "{r}: {removed} vs {seam_0}"
        );
    }
}

/// `b`, the boss tilted `deg`, its wall split by the plane through the wall's generators at
/// 120 and 240 degrees from the cap's frame x (the pin's `wall_split`, the fork's capi
/// `smlib_split_faces`): a real edge between two faces, not a seam.
fn wall_split(b: &Brep, deg: f64) -> Brep {
    let a = deg.to_radians();
    let (s, c) = (fmath::sin(a), fmath::cos(a));
    let ux = Vec3::new(c, 0.0, -s);
    let walls: Vec<_> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(walls.len(), 1);
    let origin = Point3::new(-2.0 * s, 0.0, -2.0 * c) - ux * 3.0;
    let tool = Surface::Plane(Plane::new(
        Frame::new(origin, ux, Vec3::new(0.0, 1.0, 0.0)).unwrap(),
    ));
    let out = with_cx(|cx| split_faces(b, &walls, &[Tool::Surface(&tool)], cx))
        .unwrap()
        .body;
    assert!(out.faces().count() > b.faces().count());
    out
}

/// Tilted 40 degrees, the seam turned 125.13 degrees and the wall split by a real edge at
/// 120 and 240 degrees (the pin's `tilt_40_wall_split_short_of_the_rail_end_refused`): the
/// rail ending past the split's vertex is not continued across it (a real edge between two
/// faces is a corner, the fork's 63c7962). The round builds up to the radius whose rail ends
/// at 120 degrees, `r120 = (3 sin 40 - 2 cos 40) / (1 - sin 40 / 2)`, less the part's
/// resolution (the pin's and the fork's named fit, 0.583942733779), and is refused past it.
/// Past it the wall's rail stops on the split's edge without leaving its face, past the
/// side edge's far end: the End is refused as `OverflowsSideEdge` naming that fit, decided
/// from the topology and the trace's end (row PF1095).
#[test]
fn tilt_40_wall_split_short_of_the_rail_end_refused() {
    let a = 40.0_f64.to_radians();
    let r120 = (3.0 * fmath::sin(a) - 2.0 * fmath::cos(a)) / (1.0 - 0.5 * fmath::sin(a));
    assert!((r120 - 1e-5 - 0.583_942_733_779).abs() <= 1e-9, "{r120}");
    let b = wall_split(&boss(40.0, 125.13), 40.0);
    let at = |r: f64| {
        let ask = BlendAsk {
            edges: root(&b, 40.0),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        with_cx(|cx| blend(&b, &[ask], cx))
    };
    let done = at(r120 - 1e-5).unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&done, cx, scx_check::Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
    for r in [r120 + 1e-4, 1.5] {
        let err = at(r).unwrap_err();
        let InsertError::Geom {
            cause: GeomError::OverflowsSideEdge { fits, .. },
            ..
        } = err
        else {
            panic!("{r}: {err:?}");
        };
        assert!((fits - 0.583_942_733_779).abs() <= 1e-9, "{r}: {fits}");
    }
}
