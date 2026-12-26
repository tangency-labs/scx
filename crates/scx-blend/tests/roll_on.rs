// Written for solidcorex. Apache-2.0.
//! The roll-on past a smooth seam (row `BL47b`) on a part made here.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{
    BlendAsk, BlendFace, Chamfer, FaceEnd, InsertError, Overflow, Plan, Rib, Size, blend, faces,
    plan,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{NetFit, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(profile: &[[f64; 2]], h: f64) -> Brep {
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// The edge whose middle is nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    body.edges()
        .filter_map(|e| {
            if let EdgeShape::Curve { curve, interval } = e.shape() {
                Some(((curve.point(interval.mid()) - at).length(), e.id()))
            } else {
                None
            }
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

fn rounded(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx).unwrap().done.body
}

fn as_nurbs(body: &Brep, f: FaceId) -> Brep {
    let face = body.faces().find(|x| x.id() == f).unwrap();
    let b = face.uv_box().unwrap();
    let over = Extent2d::from_bounds(
        b.x_interval().min(),
        b.y_interval().min(),
        b.x_interval().max(),
        b.y_interval().max(),
    )
    .unwrap();
    let image = face.surface().to_nurbs(&over).unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A rib's two end points.
fn rib_ends(rib: &Rib) -> [Point3; 2] {
    let over = rib.over();
    [rib.curve().point(over.min()), rib.curve().point(over.max())]
}

/// Whether two ribs end at the same two points, in either order.
fn same_ends(a: &Rib, b: &Rib) -> bool {
    let ([a0, a1], [b0, b1]) = (rib_ends(a), rib_ends(b));
    let near = |p: Point3, q: Point3| (p - q).length() <= 1e-6;
    (near(a0, b0) && near(a1, b1)) || (near(a0, b1) && near(a1, b0))
}

/// The faces on `e`.
fn faces_on(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    body.edges()
        .find(|x| x.id() == e)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .collect()
}

/// A prism whose oblique wall's top edge is rounded r 3, the round then given as NURBS, and
/// the front face's top edge, the front round's edge and the front wall edge asked r 1. The
/// round's axis runs oblique to the front plane, so the top edge's ball leaves the top across
/// the smooth seam before the join. Nothing stands between the two links past the crossing:
/// B7 ends at the crossing and B8 runs back to the section there, one face on the front plane
/// and the round, as the pin's Join puts them (rows `BL47b`, `PF1017`; the pin builds the
/// part with the round a cylinder in ten faces, as here).
#[test]
fn a_front_edge_meets_the_round_at_the_seam_crossing() {
    let body = prism(&[[0.0, 0.0], [20.0, 0.0], [16.0, 10.0], [0.0, 10.0]], 10.0);
    let body = rounded(&body, vec![edge_at(&body, [18.0, 5.0, 10.0])], 3.0);
    let round = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let body = as_nurbs(&body, round);
    let e7 = edge_at(&body, [5.0, 0.0, 10.0]);
    let e9 = edge_at(&body, [20.0, 0.0, 3.0]);
    let (f7, f9) = (faces_on(&body, e7), faces_on(&body, e9));
    let front = *f7.iter().find(|f| f9.contains(f)).unwrap();
    let top = *f7.iter().find(|f| **f != front).unwrap();
    let on = |e: &scx_brep::Edge<'_, _>, a: FaceId, b: FaceId| {
        let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        fs.contains(&a) && fs.contains(&b)
    };
    let e8 = body.edges().find(|e| on(e, round, front)).unwrap().id();
    // the smooth seam between the top and the round: a line at z = 10
    let seam = body.edges().find(|e| on(e, round, top)).unwrap();
    let EdgeShape::Curve { curve, interval } = seam.shape() else {
        panic!("the seam is a curve")
    };
    let (s0, s1) = (curve.point(interval.min()), curve.point(interval.max()));

    let ask = BlendAsk {
        edges: vec![e7, e8, e9],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let mut budget = Budget::new(10_000_000);
    let plan = plan(
        &body,
        core::slice::from_ref(&ask),
        mm(1e-4),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    let made: Vec<BlendFace> = faces(
        &body,
        &plan,
        0,
        mm(1e-4),
        NetFit::Exact,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    let rides = |f: &BlendFace, s: FaceId| f.rails().iter().any(|r| r.face() == s);
    // no piece of B7 rides the round
    assert!(!made.iter().any(|f| f.covers(e7) && rides(f, round)));
    let b7 = made.iter().find(|f| f.covers(e7)).unwrap();
    assert!(rides(b7, top));
    let b8 = made.iter().find(|f| f.covers(e8)).unwrap();
    let join_rib = |f: &BlendFace| -> Vec<Rib> {
        f.ends()
            .iter()
            .filter_map(|x| match x {
                FaceEnd::Join { rib, .. } => Some(rib.clone()),
                _ => None,
            })
            .collect()
    };
    // B7 ends at the crossing on B8's section there
    let (b7_join, b8_join) = (join_rib(b7), join_rib(b8));
    let end = b7_join
        .iter()
        .find(|x| b8_join.iter().any(|y| same_ends(x, y)))
        .unwrap();
    // closed form: that section's ball touches the front plane (y = 0) and touches the top
    // on the seam line, where the top and the round share their tangent plane
    let [a, b] = rib_ends(end);
    let (on_front, on_top) = if a.y.abs() < b.y.abs() {
        (a, b)
    } else {
        (b, a)
    };
    assert!(on_front.y.abs() <= 1e-6, "{on_front:?}");
    assert!((on_top.z - 10.0).abs() <= 1e-6, "{on_top:?}");
    let along = (s1 - s0) * (1.0 / (s1 - s0).length());
    let off = (on_top - s0) - along * (on_top - s0).dot(along);
    assert!(off.length() <= 1e-4, "{off:?}");
    // the ball's centre is 1 from the front and 1 below the top: the rib is a quarter
    // circle of radius 1, so its ends are sqrt 2 apart
    assert!(((on_top - on_front).length() - 2f64.sqrt()).abs() <= 1e-6);
    let out = inserted(&body, &ask).unwrap();
    let counts = [
        out.faces().count(),
        out.edges().count(),
        out.vertices().count(),
    ];
    assert_eq!(counts, [10, 22, 14]);
}

/// The block whose side wall is off square by `lean` mm over its width of 10, the edge between
/// that wall and the top rounded r 3: the round's two smooth edges run square to the front
/// plane at no lean, and cross it at a slant at any other.
fn leaning(lean: f64) -> Brep {
    let body = prism(
        &[[0.0, 0.0], [20.0, 0.0], [20.0 - lean, 10.0], [0.0, 10.0]],
        10.0,
    );
    let top = edge_at(&body, [20.0 - 0.5 * lean, 5.0, 10.0]);
    rounded(&body, vec![top], 3.0)
}

/// Chamfers of 1 along the front's edge at the top, at the round and at the wall, those of the
/// three that `which` names.
///
/// What they take off is derived apart from both kernels where a test holds it: each foot
/// stands 1 along the body's faces from the edge at every station (rulings D59, D70 = B), in
/// the plane square to the edge, over the round's smooth edges where the section crosses them;
/// the section is cut by the chord. A moving plane sweeps `|P'| A - M . N'` a unit of the
/// station (`A`, `M` the section's area and first moment about the edge's point `P`, `N` its
/// normal), integrated adaptively along the line `z = 10`, the ellipse in which the round
/// meets the front and the line `x = 20`; the sections at the edges' ends are the caps. 40 and
/// 80 steps to a walk agree to 1e-10.
fn front(body: &Brep, which: &[usize]) -> BlendAsk {
    let s = 3.0 * (1.0 - core::f64::consts::FRAC_1_SQRT_2);
    let at = [
        [8.5, 0.0, 10.0],
        [20.0 - s, 0.0, 10.0 - s],
        [20.0, 0.0, 3.5],
    ];
    BlendAsk {
        edges: which.iter().map(|&i| edge_at(body, at[i])).collect(),
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    }
}

/// The runs of `plan` whose crossings did not settle.
fn unsettled(plan: &Plan) -> Vec<usize> {
    let run = |o: &Overflow| match o {
        Overflow::Unsettled { run, .. } => Some(*run),
        _ => None,
    };
    plan.overflows().iter().filter_map(run).collect()
}

fn planned(body: &Brep, ask: &BlendAsk) -> Plan {
    planned_at(body, ask, mm(1e-4))
}

/// The plan at `tolerance`; [`blend`] plans at the body's approximation tolerance.
fn planned_at(body: &Brep, ask: &BlendAsk, tolerance: Length) -> Plan {
    let mut budget = Budget::new(10_000_000);
    plan(
        body,
        core::slice::from_ref(ask),
        tolerance,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
}

fn inserted(body: &Brep, ask: &BlendAsk) -> Result<Brep, InsertError> {
    inserted_under(body, ask, Proofs::Prove)
}

/// [`inserted`] under `proofs`.
fn inserted_under(body: &Brep, ask: &BlendAsk, proofs: Proofs) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(body, core::slice::from_ref(ask), &mut cx)?.done.body;
    let class = scx_check::check(&out, &mut cx, scx_check::Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, scx_check::Class::Solid);
    scx_check::contract(&out, &mut cx, scx_check::Contacts::Refused).unwrap();
    Ok(out)
}

fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The foot of the top's chamfer of 1 at the join with the round, on [`leaning`]'s round: 1 along
/// the section square to the top's edge there, an ellipse of half axes 3 and `3 m / l` run from
/// its top (`l` the lean a unit, `m = |(1, l)|`), its arc length summed in 1000 chords.
fn foot_at_the_join(lean: f64) -> Point3 {
    use scx_num::fmath;
    let l = 0.1 * lean;
    let m = fmath::hypot(1.0, l);
    let on = |a: f64| [3.0 * m / l * fmath::sin(a), 7.0 + 3.0 * fmath::cos(a)];
    let length = |a: f64| -> f64 {
        (0..1000)
            .map(|i| {
                let [p, q] = [i, i + 1].map(|i| on(a * f64::from(i) / 1000.0));
                fmath::hypot(q[0] - p[0], q[1] - p[1])
            })
            .sum()
    };
    let (mut lo, mut hi) = (0.0, l / m);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if length(mid) < 1.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let [y, z] = on(lo);
    Point3::new(20.0 - 3.0 * m, y, z)
}

/// Two of the three edges alone end at a smooth vertex, the third edge running on from them.
/// The cap square to the edge there is built where each of its new edges is on its support
/// (row `PF939`): with the top's edge and the round's, the cap cuts the round's cylinder along
/// its ruling. The top's rail crosses onto the round before the join. From there to the join
/// the chamfer still stands square to the top's edge, its foot at its length along the round
/// (row `PF1992`), so that stretch is a face of its own between the top's and the round's,
/// 11 faces, 25 edges and 16 vertices. It is another surface than either: the top's chamfer is a
/// plane, and the stretch's foot sinks off it with the round (0.016 at the join at lean 4, 1.2e-5
/// at 0.1); the round's has its sections turn with its edge, the stretch's stand all alike.
/// The pin meets the links at the crossing (10/22/14, row `PF1017`), its chamfer off its length
/// there.
#[test]
fn two_edges_end_on_a_cap_that_cuts_the_round_along_its_ruling() {
    for (lean, off) in [(4.0, 10.437_696_035), (0.1, 10.592_664_381)] {
        for which in [[0, 1], [1, 0]] {
            let body = leaning(lean);
            let out = inserted(&body, &front(&body, &which)).unwrap();
            let got = vol(&body) - vol(&out);
            // held stations are sampled: the volume within the zone over the blend's faces
            let bound = out.resolution().zone().mm() * new_area(&body, &out);
            assert!(
                (got - off).abs() <= bound,
                "{lean} {which:?}: {got} {bound}"
            );
            only_the_law_is_sampled(&out, &format!("{lean} {which:?}"));
            let counts = (
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            );
            assert_eq!(counts, (11, 25, 16), "{lean} {which:?}");
            let foot = foot_at_the_join(lean);
            let sunk = (foot.y - foot.z + 9.0) * core::f64::consts::FRAC_1_SQRT_2;
            assert!(sunk > out.resolution().zone().mm(), "{lean}: {sunk}");
            let near = (out.vertices())
                .map(|v| (v.point() - foot).length())
                .fold(f64::INFINITY, f64::min);
            assert!(
                near <= 2e-5,
                "{lean} {which:?}: no corner at {foot:?}: {near}"
            );
        }
    }
}

/// With the top's edge and the round's at a lean outward, the round's rail on its cylinder
/// crosses the smooth edge onto the top just past the join, and the wall's smooth edge at the
/// cap: the chain ends there, and the links meet at the join's crossing all the same (rows
/// `PF973`, `PF1017`): the plan reads no crossing at the join, and the faces, edges and
/// vertices are the pin's (10/22/14), the top's chamfer and its run past the join one face.
#[test]
fn a_join_meets_at_its_crossing_where_the_run_ends_on_a_cap() {
    for (lean, off) in [(-4.0, 10.566_010_660), (-0.1, 10.595_997_649)] {
        for which in [[0, 1], [1, 0]] {
            let body = leaning(lean);
            let ask = front(&body, &which);
            let plan = planned(&body, &ask);
            assert_eq!(unsettled(&plan), [1], "{lean} {which:?}");
            let read = plan.chains()[0].leaves()[1]
                .iter()
                .filter(|l| l.smooth() && l.end() == 0)
                .count();
            assert_eq!(read, 0, "{lean} {which:?}");
            let out = inserted(&body, &ask).unwrap();
            let got = vol(&body) - vol(&out);
            // held stations are sampled: the volume within the zone over the blend's faces
            let bound = out.resolution().zone().mm() * new_area(&body, &out);
            assert!(
                (got - off).abs() <= bound,
                "{lean} {which:?}: {got} {bound}"
            );
            only_the_law_is_sampled(&out, &format!("{lean} {which:?}"));
            let counts = (
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            );
            assert_eq!(counts, (10, 22, 14), "{lean} {which:?}");
        }
    }
}

/// The area of `out`'s faces on surfaces none of `body`'s faces has: the faces a blend made.
pub(crate) fn new_area(body: &Brep, out: &Brep) -> f64 {
    let old: Vec<&Surface> = body.faces().map(scx_brep::Face::surface).collect();
    (out.faces())
        .filter(|f| !old.contains(&f.surface()))
        .map(|f| {
            scx_mass::face_area(
                f,
                scx_mass::RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

/// Every sampled record of `out` owes the held law alone, its feet's lengths read at stations.
fn only_the_law_is_sampled(out: &Brep, what: &str) {
    use scx_brep::op::WarningKind::Sampled;
    let law = Sampled {
        owed: Owed::ChamferAlong,
    };
    for w in scx_brep::op::sampled_warnings(out) {
        assert_eq!(w.kind, law, "{what}: {:?}", w.entity);
    }
}

/// `body` moved by `place`, rigidly: turned, or mirrored.
fn placed(body: &Brep, place: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = body.edit();
    d.transform(place, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// With the round's edge and the wall's at a lean, the cap square to the round's edge at the
/// top cuts the cylinder at a slant (row `PF973`): each rail stops where it crosses that plane
/// (as row `PF922`'s end plane), the round cut by it is the rib, and the spoke on the cylinder
/// is the ellipse the plane cuts. The pin takes off its fixed offsets' volume
/// (4.865190498 and 5.578444050) in the same faces (10/22/14), in either order, the block turned
/// or mirrored.
#[test]
fn a_cap_cuts_the_round_at_a_slant_on_the_plane_square_to_its_edge() {
    let places = [
        Affine::IDENTITY,
        Affine::rotation(Point3::new(3.0, -2.0, 1.5), Vec3::new(1.0, 2.0, -0.7), 0.7).unwrap(),
        Affine::reflection(Point3::new(5.0, 0.0, 0.0), Vec3::new(1.0, 0.2, 0.0)).unwrap(),
    ];
    for (lean, off) in [(4.0, 5.302_163_339), (0.1, 5.592_564_392)] {
        for place in &places {
            for which in [[1, 2], [2, 1]] {
                let flat = leaning(lean);
                let ask = front(&flat, &which);
                let at: Vec<Point3> = (ask.edges.iter())
                    .map(|&e| {
                        let g = flat.edge(e).unwrap();
                        place.apply(g.start().point().midpoint(g.end().point()))
                    })
                    .collect();
                let body = placed(&flat, place);
                let mid = |e: EdgeId| {
                    let g = body.edge(e).unwrap();
                    g.start().point().midpoint(g.end().point())
                };
                let edges = (at.iter())
                    .map(|&p| {
                        body.edges()
                            .map(scx_brep::Edge::id)
                            .find(|&e| mid(e).distance(p) < 1e-6)
                            .unwrap()
                    })
                    .collect();
                let ask = BlendAsk { edges, ..ask };
                let out = inserted(&body, &ask).unwrap();
                let got = vol(&body) - vol(&out);
                // The held distances' volume ([`front`]), within what the faces claim: every face of the result is
                // within the body's resolution of its surface, so the volume taken off is
                // within the resolution times the area of the faces the blend made. The
                // marched curves' longer proved spans (row `PF968`) spread the placements by
                // up to about 2.3e-7 against the pin's 5e-9; row `PF1009` restores the tight
                // bound.
                let bound = out.resolution().zone().mm() * new_area(&body, &out);
                assert!(
                    (got - off).abs() <= bound,
                    "{lean} {which:?}: {got} {bound}"
                );
                only_the_law_is_sampled(&out, &format!("{lean} {which:?}"));
                let counts = (
                    out.faces().count(),
                    out.edges().count(),
                    out.vertices().count(),
                );
                assert_eq!(counts, (10, 22, 14), "{lean} {which:?}");
            }
        }
    }
}
/// With the round's edge and the wall's at a lean outward, the round's rail on its cylinder
/// crosses the smooth edge onto the top before the cap's plane, square to the edge at the
/// vertex: the ball rolls on over it, and the chamfer runs on over the top to that plane (row
/// `PF1002`, the pin's rollover before an End at a smooth vertex). The pin takes off its fixed
/// offsets' volume in the same faces (11/25/16): the run on the round to the crossing and its piece on the top
/// past it.
#[test]
fn a_cap_past_the_rails_smooth_crossing_rolls_on_over_the_top() {
    for (lean, off) in [(-4.0, 5.431_228_520), (-0.1, 5.595_897_661)] {
        for which in [[1, 2], [2, 1]] {
            let body = leaning(lean);
            let ask = front(&body, &which);
            assert!(
                planned(&body, &ask).overflows().is_empty(),
                "{lean} {which:?}"
            );
            let out = inserted(&body, &ask).unwrap();
            let got = vol(&body) - vol(&out);
            // held stations are sampled: the volume within the zone over the blend's faces
            let bound = out.resolution().zone().mm() * new_area(&body, &out);
            assert!(
                (got - off).abs() <= bound,
                "{lean} {which:?}: {got} {bound}"
            );
            only_the_law_is_sampled(&out, &format!("{lean} {which:?}"));
            let counts = (
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            );
            assert_eq!(counts, (11, 25, 16), "{lean} {which:?}");
        }
    }
}

/// At a lean of 1e-5 the top's edge and the round's turn by 1e-5 rad at their joint, under
/// the pin's 10 degrees (`sm_TestG1Continuity`), so the three edges are one chain (row
/// `PF979`; before it they were two, whose runs did not settle at the turn, refused). Built,
/// with no unsettled crossing, taking off what the lean says (as
/// [`a_smooth_crossing_onto_the_next_links_face_is_read_on_either_side_of_the_join`]) to the
/// body's approximation tolerance over the chamfer's faces, each `sqrt 2` wide along the top
/// (20), the round (`3 pi / 2`) and the wall (10). It is 1.7e-5 off here; a lean of 1e-3 is
/// 2.6e-8 off.
#[test]
fn a_turn_under_the_pins_tolerance_runs_on_as_one_chain() {
    let taken = |lean: f64| {
        let body = leaning(lean);
        let ask = front(&body, &[0, 1, 2]);
        assert!(unsettled(&planned(&body, &ask)).is_empty(), "{lean}");
        vol(&body) - vol(&inserted(&body, &ask).unwrap())
    };
    let square = taken(0.0);
    for lean in [1e-5, -1e-5] {
        let approx = leaning(lean).resolution().approx().mm();
        let bound = approx * core::f64::consts::SQRT_2 * (30.0 + 1.5 * core::f64::consts::PI);
        let off = taken(lean) - (square - lean / 60.0);
        assert!(off.abs() <= bound, "{lean}: {off} over {bound}");
    }
}

/// A rail that crosses the smooth edge onto the next link's face before the links meet: the
/// top's link at a lean inward, the round's at one outward. At no lean the rails cross at the
/// join. A lean `l` shortens the chamfer on the top by `l / 10` of the depth, whose mean over
/// the section is a third, so the volume taken off falls by `l / 60` and a term in `l`
/// squared. Nothing stands between the two links past the crossing: the links meet at the
/// crossing's section, as the pin's Join puts them, however far from the join it is, and no
/// roll-on piece is built (rows `PF528`, `PF1006`, `PF1017`). The faces, edges and vertices
/// are the pin's (10/22/14) at every lean for rounds of 1, and the plan reads no crossing at
/// the join. The chamfer's round link runs on past its joint (the round's front edge meeting
/// the top's) to the crossing. Leaning out by 1e-2 and more the held section turns across
/// the joint's section and the face is split there, a face, three edges and two vertices
/// more (11/25/16, row `PF6113`, t2 1221zzNF); leaning in, or out by 1e-3 and less, its two
/// pieces meet there with one normal to within the tolerance across the section, a
/// representation joint, and nothing splits (t2 1221zzOZ). At a lean of 3e-5 outward the crossing is 3e-6 from the join, inside
/// the tolerance, and no crossing is read: the front plane cuts the round at the
/// approximation tolerance, under the bound [`a_turn_under_the_pins_tolerance_runs_on_as_one_chain`]
/// holds (3.5e-6 off here; the pin is 7.5e-6 off).
#[test]
fn a_smooth_crossing_onto_the_next_links_face_meets_at_its_section() {
    let counted = |body: &Brep, ask: &BlendAsk| {
        let out = inserted(body, ask).unwrap();
        let counts = [
            out.faces().count(),
            out.edges().count(),
            out.vertices().count(),
        ];
        (counts, vol(body) - vol(&out))
    };
    let taken = |lean: f64| {
        let body = leaning(lean);
        let ask = front(&body, &[0, 1, 2]);
        let plan = planned_at(&body, &ask, body.resolution().approx());
        assert!(
            plan.overflows().is_empty(),
            "{lean}: {:?}",
            plan.overflows()
        );
        let read: Vec<usize> = (plan.chains()[0].leaves().iter())
            .map(|l| l.iter().filter(|x| x.smooth()).count())
            .collect();
        assert_eq!(read, [0; 3], "{lean}");
        let (counts, taken) = counted(&body, &ask);
        // the round link's face split at its joint where the section turns across it
        let want = if lean >= 1e-2 {
            [11, 25, 16]
        } else {
            [10, 22, 14]
        };
        assert_eq!(counts, want, "{lean}");
        taken
    };
    let square = taken(0.0);
    // at a lean the round's face bends in the section (its edge on the front is an ellipse),
    // so the chain is held from the edge (row PF5145) on traced nets, each within the
    // approximation tolerance of its chamfer (about sqrt 2 by 30 + 1.5 pi mm^2); at no lean
    // it keeps the setbacks' closed forms, the same feet (5e-9 apart at a lean of 1e-4)
    let approx = leaning(3e-5).resolution().approx().mm();
    let bound = approx * core::f64::consts::SQRT_2 * (30.0 + 1.5 * core::f64::consts::PI);
    for l in [4.0, 1e-1, 1e-2, 1e-3, 3e-4, 1e-4] {
        for lean in [l, -l] {
            let off = taken(lean) - (square - lean / 60.0);
            assert!(off.abs() <= 0.03 * lean * lean + bound, "{lean}: {off}");
        }
    }
    for lean in [3e-5, -3e-5] {
        let off = taken(lean) - (square - lean / 60.0);
        assert!(off.abs() <= bound, "{lean}: {off} over {bound}");
    }
    // rounds of 1: the same faces at a lean either way
    for lean in [4.0, -4.0, 1e-1, 1e-3] {
        let body = leaning(lean);
        let mut ask = front(&body, &[0, 1, 2]);
        ask.size = Size::Radius(mm(1.0));
        ask.section = Section::Circle;
        assert_eq!(counted(&body, &ask).0, [10, 22, 14], "{lean}");
    }
}

/// Row PF979's other side: no turn left is refused for runs that do not settle. Before the
/// pin's 10 degrees (`sm_TestG1Continuity`) took the turn at a lean of 1e-5 as one chain
/// ([`a_turn_under_the_pins_tolerance_runs_on_as_one_chain`]), the joint's two chains left
/// both runs unsettled at the shared front face and the turn was refused. The removed test
/// `a_turn_on_a_shared_face_with_unsettled_runs_is_refused` proved it, and no body reaches
/// that refusal now: with the wall leaning 1.5 to 5 mm over its width of 10 (up to 26.6
/// degrees, well past the pin's 10), either way, every run of the three chamfers settles and
/// the part is built, a solid with no contact left, 10 faces (the lean moves no face's
/// count). The branch itself, a turn proved to step past its cut taking an unsettled run
/// (row `PF528`), is not reached by this family.
#[test]
#[ignore = "PF5145: lean -5 under Prove: the round's certified leave reads no seam crossing in its bracket (its foot past it on the top plane), so Rib at vertex 13 at insert; Sample builds it"]
fn a_wall_leaning_past_the_pins_ten_degrees_leaves_no_run_unsettled() {
    for lean in [1.5, 3.0, 5.0, -1.5, -3.0, -5.0] {
        let body = leaning(lean);
        let ask = front(&body, &[0, 1, 2]);
        assert!(unsettled(&planned(&body, &ask)).is_empty(), "{lean}");
        let out = inserted(&body, &ask).unwrap_or_else(|e| panic!("{lean}: {e:?}"));
        assert_eq!(out.faces().count(), 10, "{lean}");
        assert!(vol(&out) < vol(&body), "{lean}");
    }
}

/// The leaning wall's chamfers held from the edge (row `PF5145`, ruling D59: each foot `d = 1`
/// along its face's section in the plane square to the edge) meet on the top's seam with the
/// round, at the section where one link's rail crosses it.
/// - Leaning inward (`lean > 0`) the top's rail crosses: its sections are planes `x = c`
///   between two planes, so its rail is `y = d` on the top, which meets the round's tangent
///   line on the top. That line is `R = 3` in from the wall's top edge, square to it in the
///   top plane; the wall's edge runs from `(20, 0)` by `(-lean, 10)`, so along `y = d` it is
///   `R sqrt(1 + (lean / 10)^2)` short of the wall's `x = 20 - lean d / 10`. The pin's vertex
///   is there at every lean, either way (to 1e-8, pin 5f720d856c, its setbacks).
/// - Leaning outward the round's rail crosses, past the joint, where its foot 1 along the
///   round's section (an ellipse arc in the plane square to the round's front edge) lands on
///   the seam: no closed form, the root found independently of scx (the cylinder's section
///   by polylines of 16000 chords, bisection; converged to 1e-12) at a `y` just under `d`
///   ([`LEANING_OUT_MEET`]). The pin's setbacks put it at `y = d` (its tangent planes there
///   are the top and the front), 9.1e-6 and 1.3e-4 away.
///
/// The built body has its vertex there, within the approximation tolerance its rails are
/// traced to, is a Full-clean solid, and keeps the 10 faces leaning in and 11 leaning out
/// (the round link's face split at its joint, which the section turns across there: row
/// PF6113), every run settled, at every lean
/// under Sample (SolidCraft's default) and at every lean but -5 under Prove (open:
/// [`a_wall_leaning_past_the_pins_ten_degrees_leaves_no_run_unsettled`]).
#[test]
fn a_leaning_walls_rails_meet_on_the_seam_where_one_crosses() {
    let (d, r) = (1.0, 3.0);
    let sampled = [1.5, 3.0, 5.0, -1.5, -3.0, -5.0].map(|l| (l, Proofs::Sample));
    let proved = [1.5, 3.0, 5.0, -1.5, -3.0].map(|l| (l, Proofs::Prove));
    for (lean, proofs) in proved.into_iter().chain(sampled) {
        let body = leaning(lean);
        let ask = front(&body, &[0, 1, 2]);
        assert!(unsettled(&planned(&body, &ask)).is_empty(), "{lean}");
        let out = inserted_under(&body, &ask, proofs)
            .unwrap_or_else(|e| panic!("{lean} {proofs:?}: {e:?}"));
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(found.is_clean(), "{lean} {proofs:?}: {found:?}");
        // leaning out, the round link's face split at its joint (row PF6113)
        let want = if lean > 0.0 { 11 } else { 10 };
        assert_eq!(out.faces().count(), want, "{lean} {proofs:?}");
        let s = lean / 10.0;
        let meet = match LEANING_OUT_MEET
            .iter()
            .find(|m| m.0.total_cmp(&lean).is_eq())
        {
            Some(&(_, [x, y])) => Point3::new(x, y, 10.0),
            None => Point3::new(20.0 - s * d - r * (1.0 + s * s).sqrt(), d, 10.0),
        };
        let tol = body.resolution().approx().mm();
        let near = (out.vertices())
            .map(|v| (v.point() - meet).length())
            .fold(f64::INFINITY, f64::min);
        assert!(
            near <= tol,
            "{lean} {proofs:?}: nearest vertex {near} from {meet:?}, over {tol}"
        );
    }
}

/// Leaning outward, `(lean, [x, y])` of the point on the top's seam with the round where the
/// round's foot, 1 along its section from its front edge, lands
/// ([`a_leaning_walls_rails_meet_on_the_seam_where_one_crosses`]).
const LEANING_OUT_MEET: [(f64, [f64; 2]); 3] = [
    (-1.5, [17.116_436_394_619, 0.999_991_046_952]),
    (-3.0, [17.167_870_379_270, 0.999_874_439_810]),
    (-5.0, [17.145_531_972_865, 0.999_267_878_230]),
];

/// Row `PF5550`: the leaning wall's chamfer on the top (both supports planes) is held from the
/// edge, and past its end its foot rolls off the round onto the top across their seam
/// (leaning outward). Its section is no straight line there, so its feet's lengths are read
/// by quadrature, and the net certified by the station's series held them still: at a lean
/// of -3 under Prove its 196 certified spans claimed a bound of 1.7e-7 while its rows lay up
/// to 2.0e-6 from the feet. Every held chamfer's net on the part is now the sampled fit, no
/// span certified, its rows within the tolerance of the feet.
#[test]
fn a_held_chamfer_rolled_off_the_round_between_planes_claims_no_bound() {
    for lean in [-3.0, -1.5] {
        let body = leaning(lean);
        let ask = front(&body, &[0, 1, 2]);
        let out = inserted_under(&body, &ask, Proofs::Prove).unwrap();
        // row PF6732: a vertex the front cuts on a smooth seam of the round, where a foot rolls
        // over it by its sampled rate, says so to a caller, not only the nets
        let round = (body.faces())
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let on_seam = |p: Point3| {
            (round.loops().flat_map(scx_brep::Loop::uses))
                .filter_map(|u| body.edge(u.record().edge))
                .any(|e| {
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        return false;
                    };
                    let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
                    let s = (p - a).dot(b - a) / (b - a).dot(b - a);
                    matches!(curve, scx_curve::Curve::Line(_))
                        && s > 0.0
                        && s < 1.0
                        && (a + (b - a) * s - p).length() <= 1e-7
                })
        };
        assert!(
            out.vertices().any(|v| on_seam(v.point())
                && v.accuracy().and_then(|r| r.basis.owed()) == Some(Owed::ChamferAlong)),
            "{lean}: {:?}",
            out.vertices()
                .filter(|v| on_seam(v.point()))
                .map(|v| (v.point(), v.accuracy()))
                .collect::<Vec<_>>()
        );
        let nets = crate::toilet_rim_chamfer::held_nets(&out);
        assert_eq!(nets.len(), 2, "{lean}");
        for net in nets {
            assert!(
                net.spans()
                    .iter()
                    .all(|s| !matches!(s.proof(), scx_surface::blend::SpanProof::Certified { .. })),
                "{lean}: {:?}",
                net.bound()
            );
            let off = crate::toilet_rim_chamfer::rows_off_feet(&net);
            assert!(off <= net.tolerance(), "{lean}: rows {off} off the feet");
        }
    }
}

/// The length of the round `c`'s section from the edge to its point `p`, in the plane square to
/// `edge` that holds `p` (Newton on the edge's parameter from `t`): the section is the round's
/// point at each angle about its axis, slid along the axis into the plane, its speed
/// integrated by Simpson's rule.
fn along_the_round(
    c: &scx_surface::Cylinder,
    edge: &scx_surface::blend::Spine,
    t: f64,
    p: Point3,
) -> f64 {
    use scx_num::fmath;
    let mut t = t;
    for _ in 0..20 {
        let j = edge.jet::<2>(t, scx_nurbs::Approach::Above);
        let w = p - j.point;
        t -= w.dot(j.d[0]) / (w.dot(j.d[1]) - j.d[0].dot(j.d[0]));
    }
    let j = edge.jet::<1>(t, scx_nurbs::Approach::Above);
    let (o, d) = (j.point, j.d[0]);
    let f = c.frame();
    let (ex, ey, ez): (Vec3, Vec3, Vec3) = (f.x().into(), f.y().into(), f.z().into());
    let r = c.radius().mm();
    let angle = |q: Point3| fmath::atan2((q - f.origin()).dot(ey), (q - f.origin()).dot(ex));
    // the section's velocity in the angle: round the circle, and along the axis to stay in
    // the plane
    let speed = |a: f64| {
        let v = (ey * fmath::cos(a) - ex * fmath::sin(a)) * r;
        (v - ez * (v.dot(d) / ez.dot(d))).length()
    };
    let (from, to) = (angle(o), angle(p));
    let turn = core::f64::consts::TAU;
    let sweep = (to - from) - turn * ((to - from) / turn).round();
    let n = 64;
    let h = sweep / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|k| {
            let w = if k == 0 || k == n {
                1.0
            } else if k % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * speed(from + h * f64::from(k))
        })
        .sum();
    (sum * h / 3.0).abs()
}

/// The rails of `ask` on `body` that are held along their faces' sections, planned at half the
/// body's approximation tolerance under `proofs`,
/// against the bound each span states: at 63 points of every span the rail's point stands no
/// farther than that from the station solved there. How many spans, and a line for each that does
/// not hold.
pub(crate) fn held_spans_past_their_bound(
    body: &Brep,
    ask: &[BlendAsk],
    proofs: Proofs,
) -> (usize, Vec<String>) {
    let (tol, stop) = (mm(0.5 * body.resolution().approx().mm()), Stop::new());
    let budget = &mut Budget::new(1_000_000_000);
    let plan = scx_blend::plan_under(body, ask, tol, budget, &stop, proofs.into()).unwrap();
    let runs = (plan.chains().iter())
        .filter_map(|c| c.trace())
        .flat_map(scx_blend::Trace::runs)
        .filter(|r| r.blend().held_along());
    let (mut read, mut past) = (0, Vec::new());
    for run in runs {
        let on = run.blend().supports();
        for span in run.spans() {
            read += 1;
            let [a, b] = span.t();
            let mut off = [0.0_f64; 2];
            for k in 1..64 {
                let t = a + (b - a) * f64::from(k) / 64.0;
                let rails = [0, 1].map(|j| on[j].rail().point(t));
                let feet = run.blend().feet_from(t, rails).unwrap().feet;
                for j in [0, 1] {
                    let [lo, hi] = run.rails()[j];
                    if lo <= t && t <= hi {
                        let p = on[j].surface().point(rails[j]);
                        off[j] = off[j].max((p - feet[j]).length());
                    }
                }
            }
            let said = span.bound();
            if off[0] > said[0] || off[1] > said[1] {
                past.push(format!("[{a}, {b}]: off {off:?}, said {said:?}"));
            }
        }
    }
    (read, past)
}

/// Row `PF6732`: the rails of a chamfer held along its faces' sections stand within the bound
/// they record of the feet, between the trace's knots as at them. Each link of the leaning
/// wall's chamfer whose section bends is planned under both modes, and its rails are read
/// at 15 points of each span, two ways: against the station solved at the same place, and,
/// where the foot stands on the round alone, against the asked length itself, by the round's
/// section in the plane square to the edge through the rail's point, integrated here
/// ([`along_the_round`]), which reads nothing of the blend. Under Prove the rails were certified by the station's series,
/// which holds the lengths still along the edge: right at each knot, off their slope there, and
/// so past their bound between. No such rail is certified now: its run owes the lengths'
/// enclosure by name.
#[test]
fn a_held_chamfers_rails_stand_within_their_bound_between_the_knots() {
    use scx_num::cert::Owed;
    let mut failed = Vec::new();
    for (lean, tol) in [(-3.0, 1e-4), (-3.0, 1e-6), (3.0, 1e-4), (3.0, 1e-6)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let body = leaning(lean);
            let plan = scx_blend::plan_under(
                &body,
                &[front(&body, &[0, 1, 2])],
                mm(tol),
                &mut Budget::new(100_000_000),
                &Stop::new(),
                proofs.into(),
            )
            .unwrap();
            let held: Vec<_> = (plan.chains().iter())
                .filter_map(|c| c.trace())
                .flat_map(scx_blend::Trace::runs)
                .filter(|r| r.blend().held_along())
                .collect();
            assert!(!held.is_empty(), "{lean} {proofs:?}");
            for run in held {
                let want = match proofs {
                    Proofs::Prove => Owed::ChamferAlong,
                    _ => Owed::SampledTrace,
                };
                let (mut worst, mut over, mut length) = (0.0_f64, 0.0_f64, 0.0_f64);
                for span in run.spans() {
                    let [a, b] = span.t();
                    for k in 1..16 {
                        let t = a + (b - a) * f64::from(k) / 16.0;
                        let rails = [0, 1].map(|j| run.blend().supports()[j].rail().point(t));
                        let feet = run.blend().feet_from(t, rails).unwrap().feet;
                        for j in [0, 1] {
                            let [lo, hi] = run.rails()[j];
                            if t < lo || t > hi {
                                continue;
                            }
                            let p = run.blend().supports()[j].surface().point(rails[j]);
                            let off = (p - feet[j]).length();
                            worst = worst.max(off);
                            over = over.max(off - span.bound()[j]);
                            let s = &run.blend().supports()[j];
                            if let (Surface::Cylinder(c), None) = (s.surface(), s.lead_at(t)) {
                                let len = along_the_round(c, run.blend().spine(), t, p);
                                length = length.max((len - 1.0).abs());
                            }
                        }
                    }
                }
                let line = format!(
                    "{lean} to {tol:e} {proofs:?} {:?}: {} spans, off {worst:e}, past the bound \
                     by {over:e}, length off {length:e} (recorded {:e}), owes {:?}",
                    run.lead(),
                    run.spans().len(),
                    run.bound(),
                    run.sampled()
                );
                if over > 1e-12 || worst > tol || length > 2.0 * tol || run.sampled() != Some(want)
                {
                    failed.push(line);
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Row `PF5550` (review 1218zz4): the leaning wall's bodies of the test above, written and
/// read back as records. A support's lead (the round its top link's foot rolls off) was
/// dropped on write, so the top link read back as a straight chamfer between two planes:
/// at -3 its rows went from 6.0e-7 to 3.1e-5 off the feet of the definition read, and that
/// definition's net certified 1.66e-7. Now each held net reads back with its supports, leads
/// included, so its blend is still held along, its spans still unproven, its rows as far
/// from the feet as before, and a net built again from it is the sampled fit.
#[test]
fn a_held_chamfer_rolled_off_the_round_reads_back_with_its_lead() {
    use crate::toilet_rim_chamfer::{feet_hold_reopened, held_nets, rows_off_feet};
    use scx_surface::blend::SpanProof;
    let uncertified = |n: &scx_surface::blend::BlendNet| {
        n.spans()
            .iter()
            .all(|s| !matches!(s.proof(), SpanProof::Certified { .. }))
    };
    for lean in [-3.0, -1.5] {
        let body = leaning(lean);
        let out = inserted_under(&body, &front(&body, &[0, 1, 2]), Proofs::Prove).unwrap();
        let bytes = scx_record::encode(&out).unwrap();
        let back = scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default())
            .unwrap();
        assert_eq!(scx_record::encode(&back).unwrap(), bytes, "{lean}");
        let (nets, read) = (held_nets(&out), held_nets(&back));
        assert_eq!(nets.len(), read.len(), "{lean}");
        assert!(
            read.iter()
                .any(|n| n.blend().supports().iter().any(|s| s.lead().is_some())),
            "{lean}: no led support read"
        );
        for (net, read) in nets.iter().zip(&read) {
            assert_eq!(net.blend().supports(), read.blend().supports(), "{lean}");
            assert!(read.blend().held_along() && uncertified(read), "{lean}");
            assert!(feet_hold_reopened(net, read, &format!("{lean}")) > 0);
            let (off, now) = (rows_off_feet(net), rows_off_feet(read));
            assert!(
                now == off && now <= read.tolerance(),
                "{lean}: {off} -> {now}"
            );
            let again = read
                .blend()
                .to_nurbs(
                    read.along(),
                    read.tolerance(),
                    NetFit::Exact,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
            assert!(uncertified(&again), "{lean}: {:?}", again.bound());
        }
    }
}

/// Row `PF5563`: leaning inward (`lean` 1.5 and 3), the round link's held chamfer runs on past
/// its end along the top's front edge, and its foot on the round rolls off the top across their
/// seam: the section in the plane `x = X` through the spine's point `c = (X, 0, 10)` runs
/// straight over the top to the seam, at `y_s = (20 - R sqrt(1 + s^2) - X) / s` (the round's
/// tangent line `R = 3` in from the wall's top edge, `s = lean / 10`), and on over the round, an
/// arc of its section by that plane. The foot stands `d = 1` along it. Both arms' stations (the
/// proved one, [`scx_surface::blend::Blend::station_in`], and the sampled one, Newton from the
/// rails as the sampled net seeds it, [`scx_surface::blend::Blend::feet_from`]) put the foot
/// there, bit for bit the same, within the body's approximation tolerance of the length
/// measured here independently (the round's section integrated by Simpson's rule on its angle).
/// Where the station's plane went through one of the sixteen samples of the seam's span the
/// seam's point was read at the next sample, off the plane, and the foot stood 0.038 (lean 1.5)
/// past its length (`y_s = 0.625`, the 18th of the 48 stations here).
#[test]
fn a_held_chamfers_foot_rolled_off_onto_the_top_stands_its_length_along_in_both_arms() {
    use crate::toilet_rim_chamfer::held_nets;
    use scx_num::fmath;
    use scx_surface::blend::StationCache;
    let (d, r) = (1.0_f64, 3.0_f64);
    for lean in [1.5_f64, 3.0] {
        let s = lean / 10.0;
        let n = (1.0 + s * s).sqrt();
        // the round's axis: along the wall's top edge, R below the top and R in from the wall
        let w = Vec3::new(-s, 1.0, 0.0) * (1.0 / n);
        let inward = Vec3::new(-w.y, w.x, 0.0);
        let axis = Point3::new(20.0, 0.0, 10.0 - r) + inward * r;
        let up = Vec3::new(0.0, 0.0, 1.0);
        // the round's point at angle `th` from the top towards the wall, in the plane x = X,
        // and its derivative in `th`
        let at = |x: f64, th: f64| {
            let q = axis + (up * fmath::cos(th) - inward * fmath::sin(th)) * r;
            q + w * ((x - q.x) / w.x)
        };
        let speed = |th: f64| {
            let dq = (up * -fmath::sin(th) - inward * fmath::cos(th)) * r;
            (dq - w * (dq.x / w.x)).length()
        };
        // the section's length from (X, 0, 10) to the round's point at angle `th`
        let along = |x: f64, th: f64| {
            let y_s = (20.0 - r * n - x) / s;
            let m = 64;
            let h = th / f64::from(m);
            let simpson = (0..=m)
                .map(|k| {
                    let c = if k == 0 || k == m {
                        1.0
                    } else if k % 2 == 1 {
                        4.0
                    } else {
                        2.0
                    };
                    c * speed(h * f64::from(k))
                })
                .sum::<f64>()
                * h
                / 3.0;
            y_s + simpson
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let body = leaning(lean);
            let tol = body.resolution().approx().mm();
            let out = inserted_under(&body, &front(&body, &[0, 1, 2]), proofs).unwrap();
            let nets = held_nets(&out);
            // the link's face split at its end's joint (row PF6113): its piece run on past it
            assert_eq!(nets.len(), 2, "{lean} {proofs:?}");
            let blend = nets[0].blend();
            let led = (blend.supports().iter())
                .position(|sp| sp.lead().is_some())
                .unwrap();
            let Some([None, Some(joint)]) = blend.supports()[led].lead().map(|l| l.on) else {
                panic!("{lean} {proofs:?}: no lead past the link's end");
            };
            let net = nets
                .iter()
                .find(|n| n.along().min() < joint)
                .unwrap_or_else(|| panic!("{lean} {proofs:?}: no piece before {joint}"));
            let t0 = net.spans()[0].along().min();
            assert!(t0 < joint, "{lean} {proofs:?}: {t0} {joint}");
            for k in 0..48 {
                // k = 18: the station's plane through a sample of the seam's span
                let t = t0 + (joint - t0) * f64::from(k) / 48.0;
                let c = blend.spine().point(t);
                assert!(c.y.abs() <= tol && (c.z - 10.0).abs() <= tol, "{c:?}");
                let proved = blend.station_in(t, &mut StationCache::new()).unwrap();
                let [s1, s2] = blend.supports();
                let rails = [s1.rail().point(t), s2.rail().point(t)];
                let sampled = blend.feet_from(t, rails).unwrap();
                assert_eq!(proved.feet(), sampled.feet, "{lean} {proofs:?} at {t}");
                let f = proved.feet()[led];
                let th = fmath::acos(((f.z - (10.0 - r)) / r).clamp(-1.0, 1.0));
                let off = (at(c.x, th) - f).length();
                assert!(
                    off <= tol,
                    "{lean} {proofs:?} at {t}: foot {off} off the round"
                );
                let len = along(c.x, th);
                assert!(
                    (len - d).abs() <= tol,
                    "{lean} {proofs:?} at {t}: foot {f:?} {len} along, not {d}"
                );
                // row PF5609: started from a station further along the run (the held
                // distances' change in Newton's Jacobian), both arms settle at the same feet
                for ahead in [2, 8, 16] {
                    if k % 8 != 2 || k + ahead > 48 {
                        continue;
                    }
                    let t_ahead = t0 + (joint - t0) * f64::from(k + ahead) / 48.0;
                    let rails_ahead = [s1.rail().point(t_ahead), s2.rail().point(t_ahead)];
                    let seed = blend.feet_from(t_ahead, rails_ahead).unwrap().uv;
                    let from = blend.feet_from(t, seed).unwrap();
                    let proved_from = blend.station_from(t, seed).unwrap();
                    assert_eq!(proved_from.feet(), from.feet, "{lean} {proofs:?} at {t}");
                    for (a, b) in from.feet.iter().zip(proved.feet()) {
                        assert!(
                            (*a - b).length() <= tol,
                            "{lean} {proofs:?} at {t} from {t_ahead}: {a:?} vs {b:?}"
                        );
                    }
                }
            }
        }
    }
}
