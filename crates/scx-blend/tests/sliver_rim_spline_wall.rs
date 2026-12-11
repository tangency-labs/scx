// Written for solidcorex. Apache-2.0.
//! Rows PF2631 and PF2639: SolidCraft's sliver rim along a round on an extended spline wall
//! (`blend_fit::a_sliver_rim_along_a_round_on_an_extended_spline_wall_is_certified`, PF2590
//! case a; the pin builds it). The r 2 round on edges 49, 45, 46 and 52 has its rails on the
//! floor plane crossing edge 31, a cubic spline in the plane, where the extended wall meets
//! the floor in a G1 seam: the leave's square system has a near-double root there, and the
//! crossing is proved across the spline's swept fence (PF2631). The roll-on piece past the
//! crossing is traced (PF2639, its first knot routed as `BB1b`), and its kept rail on face
//! 24 now has two ends (a rail end's own reach, not the worst span's). Near both its ends
//! edge 52's rail on the lens face 19 crosses edge 37, a spline in the floor plane where the
//! lens meets the floor in a G1 seam, onto the floor: that crossing is read across the same
//! swept fence (PF2639), and the links of edges 46 and 45, on the floor and the wall, join
//! edge 52's there (row PF1029: the floor's link already joins at the crossing).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::TraceEnd;
use scx_blend::{
    BlendAsk, BlendOptions, ChamferCorner, InsertError, Size, TurnChoice, blend_with, plan,
};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::{NetFit, Section};

/// SolidCraft's operand (its capture, in scx record text).
fn body() -> Brep {
    let text = include_str!("data/sliver_rim_spline_wall.txt");
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// SolidCraft's ask: the r 2 round on the four edges.
fn asks() -> [BlendAsk; 1] {
    [BlendAsk {
        edges: [49, 45, 46, 52].map(EdgeId::from_raw).to_vec(),
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }]
}

/// SolidCraft's call: the ask, exact fit, under its budget.
fn round() -> Result<scx_blend::Blended, InsertError> {
    let asks = asks();
    let opts = BlendOptions {
        setbacks: vec![],
        fit: NetFit::Exact,
        chamfer_corner: ChamferCorner::Mitre,
        turn: TurnChoice::Auto,
        edge_turns: vec![],
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let mut pc = PlainCx::with_budget(1_073_741_824);
    blend_with(&body(), &asks, &opts, &mut pc.cx(&doc))
}

/// PF2631 and PF2639: the plan alone. The rails' crossings of edge 31 are proved (before
/// PF2631 the call refused there as undecided, edge 46, boundary 31). Edge 52's run ends at
/// each end on the section where its rail on the lens crosses edge 37 onto the floor, and the
/// floor's link (edge 46 at vertex 33, edge 45 at vertex 34) runs on past its vertex to that
/// same section: both rails' ends are the same points, the floor's foot on edge 37 (z 20)
/// past the vertex (before PF2639 the plan read no crossing there, and edge 52's rails ran on
/// over the lens's continuation, 0.46 mm from the floor's link at vertex 33 and 1.81 mm at
/// vertex 34).
#[test]
fn the_rails_cross_both_spline_seams_and_join_at_the_crossings() {
    let tol = Document::default().resolution().approx();
    let p = plan(
        &body(),
        &asks(),
        tol,
        &mut Budget::new(1_073_741_824),
        &Stop::new(),
    )
    .unwrap();
    assert!(p.overflows().is_empty(), "{:?}", p.overflows());
    let runs = p.chains()[0].trace().unwrap().runs();
    let run = |e: u32| {
        runs.iter()
            .find(|r| r.edge() == EdgeId::from_raw(e))
            .unwrap()
    };
    // the rails' points of `r` at its end joined at `v`, floor or lens first
    let at = |r: &scx_blend::Run, v: u32| -> [Point3; 2] {
        let join = TraceEnd::Join {
            vertex: VertexId::from_raw(v),
        };
        let end = (0..2)
            .find(|&k| r.ends().iter().all(|rail| rail[k] == join))
            .unwrap_or_else(|| panic!("{:?} at {v}: {:?}", r.edge(), r.ends()));
        [0, 1].map(|j| {
            let s = &r.blend().supports()[j];
            s.surface().point(s.rail().point(r.rails()[j][end]))
        })
    };
    let lens = run(52);
    for (v, floor, y_vertex, y_crossing) in
        [(33, 46, 76.976_7, 77.433_3), (34, 45, 73.879_6, 75.688_7)]
    {
        let [a, b] = at(lens, v);
        let [c, d] = at(run(floor), v);
        assert!(
            (a - c).length() <= 1e-6 && (b - d).length() <= 1e-6,
            "{v}: {a:?} {b:?} / {c:?} {d:?}"
        );
        assert!((a.z - 20.0).abs() <= 1e-9, "{v}: {a:?}");
        assert!((a.y - y_crossing).abs() <= 1e-3, "{v}: {a:?}");
        assert!((a.y - y_vertex).abs() >= 0.4, "{v}: {a:?}");
    }
}

/// PF2639 and PF2945: the round builds, as the pin's does, a solid with no defect found and
/// every face pair decided (the pin's test asserts its body's validity list empty; the pin
/// asks no face-pair question). Before PF2945 the full check left the round on the wall
/// (the result's faces 27 and 24) undecided beside its vertex 41, where the corner patch
/// at edge 49's end meets them: the wall's band along their joint dropped a 0.404 run
/// there, which the corner's ball, sized to the run's image (0.82), could not be read over
/// (the round's curvature holds a ball to 0.59). The run is now graded within half that
/// (0.101, its ball 0.30 and proved). The round
/// takes 395.2 of the body's 1730.9 away, the rim being acute (the wall leans in, about 35
/// degrees to the floor at the joins). The truth is the removed section integrated along
/// the four runs: in the plane of each section's ball centre and feet, the region between
/// the ball's arc and each support's own section (marched on the support from its foot to
/// the edge's point), its area times the step of its centroid, gives 384.4 (66.2 and 65.4
/// along edges 46 and 45, 132.0 and 120.8 along 49 and 52); its section planes, the corner
/// patches at vertex 28's end and the runs' joins account for the 3% left. Tangent planes
/// at the feet in place of the supports would give 672: the wall curves, so they do not.
// perf: about 25 s in the test profile (12-11): the round, its Full check and both volumes
// (about 220 s in release before PF2589's Taylor feet, when it was ignored).
#[test]
fn the_sliver_rim_round_builds() {
    let out = round().unwrap().done.body;
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    assert!(report.undecided.is_empty(), "{:?}", report.undecided);
    let vol = |b: &Brep| {
        volume(
            b,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    let (before, after) = (vol(&body()), vol(&out));
    let removed = before - after;
    assert!(removed > 365.0 && removed < 420.0, "{before} -> {after}");
}
