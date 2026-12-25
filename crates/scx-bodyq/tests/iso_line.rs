// Written for solidcorex. Apache-2.0.
//! Row KC-6: [`scx_bodyq::iso_pieces`], [`scx_bodyq::iso_through`], [`scx_bodyq::iso_grid`]
//! and [`scx_bodyq::face_sketch_plane`] on bodies whose answers are known in closed form
//! (SolidCraft's `iso_line_across_a_round_hole_stops_at_both_sides` and the sketch-plane tests
//! `a_curved_revolution_face_is_not_a_sketch_plane` and
//! `a_disc_written_as_a_flat_revolution_takes_its_sense_from_forward`, carried over).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::sync::Arc;

use scx_bodyq::{
    BodyqError, BodyqRefusal, IsoPiece, MAX_ISO_COUNT, Running, face_sketch_plane, iso_grid,
    iso_pieces, iso_through,
};
use scx_brep::iso_face::{Loops, box_loops, iso_sheet};
use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Procedural, Revolution, Surface};
use scx_testkit::bodies::made::{Hole, block, cone, cylinder, plate, sphere, torus};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn budget() -> Budget {
    Budget::unlimited()
}

/// Every piece's curve runs on the face's surface: its ends are the surface's points at the
/// span's ends, and points between lie on the surface.
fn assert_on_surface(body: &Brep, face: FaceId, running: Running, fixed: f64, piece: &IsoPiece) {
    let s = body.face(face).unwrap().surface();
    let at = |t: f64| match running {
        Running::U => Point2::new(t, fixed),
        Running::V => Point2::new(fixed, t),
    };
    let (i, sp) = (piece.interval, piece.span);
    for k in 0..=8 {
        let f = f64::from(k) / 8.0;
        let on_curve = piece.curve.point(i.min() + f * (i.max() - i.min()));
        let foot = s
            .invert(on_curve, None, None, &mut budget(), &Stop::new())
            .unwrap()
            .into_foot();
        assert!(foot.distance < 1e-9, "off the surface by {}", foot.distance);
    }
    for (t, end) in [(i.min(), sp.min()), (i.max(), sp.max())] {
        let d = piece.curve.point(t).distance(s.point(at(end)));
        assert!(d < 1e-9, "an end {d} from the surface's point");
    }
}

#[test]
fn an_iso_line_across_a_round_hole_stops_at_both_sides() {
    let made = plate(
        &Frame::WORLD,
        [40.0, 30.0],
        mm(5.0),
        &[Hole {
            centre: [20.0, 15.0],
            radius: 5.0,
        }],
        &Document::default(),
    )
    .unwrap();
    let body = &made.body;
    let top = made.faces.end;
    let centre = Point3::new(20.0, 15.0, 5.0);
    // The line through a point 8 from the hole's centre along the surface's u, both ways.
    for running in [Running::U, Running::V] {
        let s = body.face(top).unwrap().surface();
        let uv = s
            .invert(centre, None, None, &mut budget(), &Stop::new())
            .unwrap()
            .into_foot()
            .at;
        let step = match running {
            Running::U => s.point(Point2::new(uv.x + 1.0, uv.y)) - s.point(uv),
            Running::V => s.point(Point2::new(uv.x, uv.y + 1.0)) - s.point(uv),
        };
        let dir = step.normalized().unwrap().as_vec();
        let pieces = iso_through(
            body,
            top,
            centre + dir * 8.0,
            running,
            &mut budget(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(pieces.len(), 2, "{running:?}");
        // The first piece ends at the hole, the second starts there.
        for (piece, end) in pieces.iter().zip([1, 0]) {
            assert!(matches!(piece.curve, Curve::Line(_)));
            let t = if end == 1 {
                piece.interval.max()
            } else {
                piece.interval.min()
            };
            assert!((piece.curve.point(t).distance(centre) - 5.0).abs() < 1e-7);
        }
    }
}

#[test]
fn a_point_on_the_boundary_gives_the_boundary_line_and_a_point_off_the_face_is_refused() {
    let made = block(
        &Frame::WORLD,
        [mm(10.0), mm(6.0), mm(4.0)],
        &Document::default(),
    )
    .unwrap();
    let body = &made.body;
    let top = made.faces.top;
    // On the top's edge y = 0: the line along it is the face's (SolidCraft's `lies_on`).
    for running in [Running::U, Running::V] {
        let pieces = iso_through(
            body,
            top,
            Point3::new(4.0, 0.0, 4.0),
            running,
            &mut budget(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(pieces.len(), 1);
        let p = &pieces[0];
        let (a, b) = (
            p.curve.point(p.interval.min()),
            p.curve.point(p.interval.max()),
        );
        let len = a.distance(b);
        assert!(
            (len - 10.0).abs() < 1e-9 || (len - 6.0).abs() < 1e-9,
            "{len}"
        );
    }
    let off = iso_through(
        body,
        top,
        Point3::new(4.0, 3.0, 6.0),
        Running::U,
        &mut budget(),
        &Stop::new(),
    );
    assert_eq!(
        off,
        Err(BodyqError::Refused(BodyqRefusal::OffFace { face: top }))
    );
    // A line of the top's plane past the face is outside it.
    let outside = iso_pieces(body, top, Running::U, 1e3, &mut budget(), &Stop::new()).unwrap();
    assert!(outside.is_empty());
}

#[test]
fn iso_curves_of_a_cylinder_cone_sphere_and_torus_are_their_lines_and_circles() {
    let doc = Document::default();
    let cyl = cylinder(&Frame::WORLD, mm(3.0), mm(5.0), &doc).unwrap();
    let con = cone(&Frame::WORLD, [mm(4.0), mm(1.0)], mm(6.0), &doc).unwrap();
    let sph = sphere(&Frame::WORLD, mm(2.5), &doc).unwrap();
    let tor = torus(&Frame::WORLD, mm(5.0), mm(1.5), &doc).unwrap();
    let cases = [
        (&cyl.body, cyl.faces.wall),
        (&con.body, con.faces.wall),
        (&sph.body, sph.faces.face),
        (&tor.body, tor.faces.face),
    ];
    for (body, face) in cases {
        let lines = iso_grid(body, face, 3, &mut budget(), &Stop::new()).unwrap();
        assert!(lines.len() >= 6, "{} lines", lines.len());
        for l in &lines {
            assert!(
                matches!(l.piece.curve, Curve::Line(_) | Curve::Circle(_)),
                "{:?}",
                l.piece.curve
            );
            assert_on_surface(body, face, l.running, l.fixed, &l.piece);
        }
    }
}

#[test]
fn an_iso_grid_spaces_count_lines_each_way_inside_the_extent() {
    let made = block(
        &Frame::WORLD,
        [mm(10.0), mm(6.0), mm(4.0)],
        &Document::default(),
    )
    .unwrap();
    let body = &made.body;
    let top = made.faces.top;
    let lines = iso_grid(body, top, 3, &mut budget(), &Stop::new()).unwrap();
    assert_eq!(lines.len(), 6);
    let us = lines.iter().filter(|l| l.running == Running::U).count();
    assert_eq!(us, 3);
    for l in &lines {
        assert_on_surface(body, top, l.running, l.fixed, &l.piece);
    }
    for count in [0, MAX_ISO_COUNT + 1] {
        assert_eq!(
            iso_grid(body, top, count, &mut budget(), &Stop::new()),
            Err(BodyqError::Refused(BodyqRefusal::IsoCount { given: count }))
        );
    }
}

/// One face on a revolution of the line `a` to `b` about the z axis through `(0, 0, 3)`, half a
/// turn of it.
fn revolution_sheet(a: Point3, b: Point3) -> (Brep, FaceId) {
    let g = Curve::Line(Line::through(a, b).unwrap());
    let over = Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0).unwrap();
    revolved(&g, over, box_loops(&over).unwrap())
}

/// One face bounded by `loops` inside `over`, on the revolution of `g` about the z axis through
/// `(0, 0, 3)`: a closed curve's whole period, a line's `[0, 1]`.
fn revolved(g: &Curve, over: Extent2d, loops: Loops) -> (Brep, FaceId) {
    let r = Revolution::new(
        g,
        Extent1d::new(0.0, g.domain().period().unwrap_or(1.0)).unwrap(),
        Point3::new(0.0, 0.0, 3.0),
        Vec3::Z,
    )
    .unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(r).unwrap()));
    let net = s.to_nurbs(&over).unwrap();
    iso_sheet(
        &s,
        &net,
        loops,
        true,
        &mut Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
}

#[test]
fn a_flat_revolution_is_a_sketch_plane_and_a_curved_one_is_not() {
    let (flat, face) = revolution_sheet(Point3::new(1.0, 0.0, 3.0), Point3::new(3.0, 0.0, 3.0));
    let plane = face_sketch_plane(&flat, face, &mut budget(), &Stop::new())
        .unwrap()
        .expect("a disc revolved about its axis is flat");
    assert!((plane.point.z - 3.0).abs() < 1e-9, "{:?}", plane.point);
    assert!(plane.outward.cross(Vec3::Z).length() < 1e-9);
    assert!((plane.outward.length() - 1.0).abs() < 1e-12);
    // Its iso lines are its net's rows, on the surface.
    for l in iso_grid(&flat, face, 2, &mut budget(), &Stop::new()).unwrap() {
        assert!(matches!(l.piece.curve, Curve::Nurbs(_)));
        assert_on_surface(&flat, face, l.running, l.fixed, &l.piece);
    }
    let (curved, face) = revolution_sheet(Point3::new(2.0, 0.0, 3.0), Point3::new(2.0, 0.0, 4.0));
    assert_eq!(
        face_sketch_plane(&curved, face, &mut budget(), &Stop::new()).unwrap(),
        None
    );
}

/// Parts of a turn whose ends lie a hair either side of the revolution's cut, and one a hair
/// short of a turn: each iso line is read where it is asked, the ones inside the hair too, and
/// a disc's part is flat where a cone's is not.
#[test]
fn a_part_of_a_turn_by_the_cut_keeps_all_of_itself() {
    let hair = 1e-12;
    let line = |b: Point3| Curve::Line(Line::through(Point3::new(1.0, 0.0, 3.0), b).unwrap());
    let (disc, cone) = (
        line(Point3::new(3.0, 0.0, 3.0)),
        line(Point3::new(3.0, 0.0, 4.0)),
    );
    for (u0, u1, at) in [
        (-hair, 0.25, [-hair, -0.5 * hair, 0.0, 0.2]),
        (0.75, 1.0 + hair, [1.0 + hair, 1.0 + 0.5 * hair, 1.0, 0.8]),
        (0.0, 1.0 - 1e-9, [0.0, 1.0 - 1e-9, 0.5, 1.0 - 2e-9]),
    ] {
        let over = Extent2d::from_bounds(u0, 0.0, u1, 1.0).unwrap();
        let (body, face) = revolved(&disc, over, box_loops(&over).unwrap());
        for fixed in at {
            let got = iso_pieces(&body, face, Running::V, fixed, &mut budget(), &Stop::new())
                .unwrap_or_else(|e| panic!("{u0}..{u1} at {fixed}: {e:?}"));
            assert_eq!(got.len(), 1, "{u0}..{u1} at {fixed}: {got:?}");
            assert_on_surface(&body, face, Running::V, fixed, &got[0]);
        }
        let round = iso_pieces(&body, face, Running::U, 0.5, &mut budget(), &Stop::new()).unwrap();
        assert_eq!(round.len(), 1, "{round:?}");
        assert_on_surface(&body, face, Running::U, 0.5, &round[0]);
        let flat = |body: &Brep, face| {
            face_sketch_plane(body, face, &mut budget(), &Stop::new())
                .unwrap()
                .is_some()
        };
        assert!(flat(&body, face));
        let (body, face) = revolved(&cone, over, box_loops(&over).unwrap());
        assert!(!flat(&body, face));
    }
}

/// Faces that run a whole turn from elsewhere than the cut in one direction, around a cone (`u`)
/// and around a torus's tube (`v`): a strip that steps up in the middle, so that its two ends lie
/// apart on their one meridian and each line along the turn is a proper part of it that crosses
/// the cut. The faces' boxes pass the turn by their enclosures' rounding. Each line comes back
/// over the span the outline leaves it, its ends the surface's points there.
#[test]
fn a_line_across_the_cut_of_a_whole_turn_keeps_all_of_itself() {
    let slant =
        Curve::Line(Line::through(Point3::new(3.0, 0.0, 3.0), Point3::new(5.0, 0.0, 5.0)).unwrap());
    let ring = Frame::new(
        Point3::new(5.0, 0.0, 3.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tube = Curve::Circle(Circle::new(ring, mm(1.0), Sense::Forward).unwrap());
    // The turn, and where the strip's upper side starts and its lower side ends.
    for (lo, hi, up, down) in [
        (-0.3, 0.7, -0.1, 0.2),
        (-0.7, 0.3, -0.2, 0.1),
        (0.4, 1.4, 0.8, 1.2),
    ] {
        for (g, running) in [(&slant, Running::U), (&tube, Running::V)] {
            // `t` along the turn, `w` across it.
            let at = |t: f64, w: f64| match running {
                Running::U => Point2::new(t, w),
                Running::V => Point2::new(w, t),
            };
            let mut c = [
                at(lo, 0.0),
                at(down, 0.0),
                at(down, 0.3),
                at(hi, 0.3),
                at(hi, 0.5),
                at(up, 0.5),
                at(up, 0.2),
                at(lo, 0.2),
            ];
            if running == Running::V {
                c.reverse();
            }
            let sides = (0..c.len()).map(|k| [c[k], c[(k + 1) % c.len()]]).collect();
            let (p, q) = (at(lo, 0.0), at(hi, 0.5));
            let over = Extent2d::from_bounds(p.x, p.y, q.x, q.y).unwrap();
            let (body, face) = revolved(g, over, vec![sides]);
            let bx = body.face(face).unwrap().uv_box().unwrap();
            let around = match running {
                Running::U => bx.x_interval(),
                Running::V => bx.y_interval(),
            };
            assert!(around.max() - around.min() > 1.0, "{running:?}: {bx:?}");
            let one = |running, fixed: f64| {
                let got = iso_pieces(&body, face, running, fixed, &mut budget(), &Stop::new())
                    .unwrap_or_else(|e| panic!("{running:?} {lo}..{hi} at {fixed}: {e:?}"));
                assert_eq!(got.len(), 1, "{running:?} {lo}..{hi} at {fixed}: {got:?}");
                assert_on_surface(&body, face, running, fixed, &got[0]);
                got[0].span
            };
            for (w, [from, to]) in [(0.1, [lo, down]), (0.25, [up, down]), (0.4, [up, hi])] {
                let span = one(running, w);
                assert!(
                    (span.min() - from).abs() < 1e-14 && (span.max() - to).abs() < 1e-14,
                    "{running:?} {lo}..{hi} at {w}: {span:?}"
                );
            }
            // Lines across the turn, by its two ends and at the cut.
            let across = match running {
                Running::U => Running::V,
                Running::V => Running::U,
            };
            for fixed in [lo + 1e-3, if hi > 1.0 { 1.0 } else { 0.0 }, hi - 1e-3] {
                one(across, fixed);
            }
            let plane = face_sketch_plane(&body, face, &mut budget(), &Stop::new()).unwrap();
            assert!(plane.is_none());
        }
    }
}

#[test]
fn a_plane_face_is_its_sketch_plane_and_a_cylinder_wall_is_not() {
    let doc = Document::default();
    let made = block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc).unwrap();
    let plane = face_sketch_plane(&made.body, made.faces.top, &mut budget(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!((plane.point.z - 4.0).abs() < 1e-12);
    assert!(plane.outward.dot(Vec3::Z) > 1.0 - 1e-12);
    let cyl = cylinder(&Frame::WORLD, mm(3.0), mm(5.0), &doc).unwrap();
    assert_eq!(
        face_sketch_plane(&cyl.body, cyl.faces.wall, &mut budget(), &Stop::new()).unwrap(),
        None
    );
}

/// Row PF7868: iso lines of a face on an offset of a saddle, whose net is a fit. Each is the net's
/// row with how far it lies from the face, on the net's own word: certified for one fitted under
/// Prove, an estimate that owes its proof for one fitted under Sample, which
/// `pcurve_net_proof` then proves along the line. The offset of `z = x y / 20` over a square of
/// side 10 by 1 is read from its closed form.
#[test]
fn an_iso_line_of_a_fitted_offset_says_how_far_it_lies_and_on_what() {
    use scx_curve::{Curve2, Line2};
    use scx_num::Proofs;
    use scx_num::cert::{Basis, Owed};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Offset, WholeBox, pcurve_net_proof};
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 5.0],
    ];
    let saddle = NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap();
    let saddle = Surface::Nurbs(Arc::new(saddle));
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let truth = |uv: Point2| {
        let (x, y) = (10.0 * uv.x, 10.0 * uv.y);
        let n = Vec3::new(-y / 20.0, -x / 20.0, 1.0);
        Point3::new(x, y, x * y / 20.0) + n * (1.0 / n.length())
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let o = Offset::regular_on(
            saddle.clone(),
            mm(1.0),
            whole,
            (whole, &WholeBox),
            (1e-5, proofs),
            &mut budget(),
            &Stop::new(),
        )
        .unwrap();
        let p = Procedural::new(o).unwrap();
        let net = p.net().clone();
        let s = Surface::Procedural(Arc::new(p));
        let (body, face) = iso_sheet(
            &s,
            &net,
            box_loops(&whole).unwrap(),
            true,
            &mut budget(),
            Document::default(),
        )
        .unwrap();
        let s = body.face(face).unwrap().surface();
        for (running, fixed) in [(Running::U, 0.0), (Running::U, 0.3), (Running::V, 0.7)] {
            let got = iso_pieces(&body, face, running, fixed, &mut budget(), &Stop::new()).unwrap();
            assert_eq!(got.len(), 1, "{proofs:?} {running:?} {fixed}: {got:?}");
            let piece = &got[0];
            let fit = piece.fit.unwrap();
            let within = fit.acc.length().mm();
            assert!(within > 0.0 && within <= 1e-5, "{proofs:?}: {within}");
            let at = |t: f64| match running {
                Running::U => Point2::new(t, fixed),
                Running::V => Point2::new(fixed, t),
            };
            let off = (0..=200)
                .map(|i| f64::from(i) / 200.0)
                .map(|t| piece.curve.point(t).distance(truth(at(t))))
                .fold(0.0, f64::max);
            // the closed form's own rounding
            assert!(off <= within + 1e-14, "{proofs:?}: {off} past {within}");
            let line = Curve2::Line(Line2::new(at(0.0), at(1.0) - at(0.0)).unwrap());
            let proof = pcurve_net_proof(s, &line, &piece.interval);
            if proofs == Proofs::Prove {
                assert!(matches!(fit.basis, Basis::Certified(c) if c.bound == fit.acc.length()));
                assert_eq!(proof, None);
            } else {
                assert_eq!(fit.basis.deferred(), Some(Owed::OffsetFit));
                let (gap, _) = proof.unwrap();
                assert!(off <= gap + 1e-13 && gap <= 1e-5, "{off} {gap}");
            }
        }
    }
}
