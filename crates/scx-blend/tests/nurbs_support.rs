// Written for solidcorex. Apache-2.0.
//! Rounds on NURBS supports against closed forms (row `BL8n`'s truth). A face replaced by
//! its exact NURBS image is the same point set, so a round on it removes what the round on
//! the analytic face removes: a block's edge loses `(1 - π/4) r²` over its length, and the
//! vertical edge where a quarter cylinder of radius `R` meets the plane tangent to its end
//! loses the plan corner between the line, the arc and the round, over the height. Each
//! result passes the check and its contract. An interior knot line along the rail is never
//! crossed and changes nothing; a rail crossing one joins one-sided spans at the certified
//! crossing and removes the same.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use std::sync::Arc;

use scx_blend::{BlendAsk, Blended, InsertError, PlanError, Size, TraceError, blend};
use scx_bodyq::nurbs_twin_of;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&f, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// A wall along `y = 0` running on into a quarter cylinder of radius 5 about `(10, 5)`,
/// closed by two lines, `h` high.
fn line_and_arc(h: f64) -> Brep {
    let doc = Document::default();
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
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

/// The face whose surface is picked by `pick`.
fn face_where(body: &Brep, pick: impl Fn(&Surface) -> bool) -> FaceId {
    let mut found = body
        .faces()
        .filter(|f| pick(f.surface()))
        .map(scx_brep::Face::id);
    let f = found.next().unwrap();
    assert!(found.next().is_none());
    f
}

/// A plane normal to `n`, either way, through the points with `n . x = at`.
fn plane_at(s: &Surface, n: Vec3, at: f64) -> bool {
    let Surface::Plane(pl) = s else {
        return false;
    };
    let z = pl.frame().z().as_vec();
    z.cross(n).length() < 1e-9 && ((pl.frame().origin() - Point3::ORIGIN).dot(n) - at).abs() < 1e-9
}

/// The body with face `f`'s surface replaced by its NURBS image over the face's box, with
/// `knots` inserted (each along its axis): the same point set.
fn as_nurbs(body: &Brep, f: FaceId, knots: &[(ParamAxis, f64)]) -> Brep {
    let twin = nurbs_twin_of(body, &[f]).unwrap().body;
    let Surface::Nurbs(image) = twin.face(f).unwrap().surface() else {
        panic!("face {f:?} has no NURBS image");
    };
    let mut image = NurbsSurface::clone(image);
    for &(axis, k) in knots {
        image = image.insert_knot(axis, k, 1).unwrap();
    }
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn run(body: &Brep, edge: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx)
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

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64, rel: f64) {
    assert!((a - b).abs() <= rel * b.abs().max(1.0), "{a} != {b}");
}

/// The block's top face, `z = 10`.
fn top(body: &Brep) -> FaceId {
    face_where(body, |s| plane_at(s, Vec3::new(0.0, 0.0, 1.0), 10.0))
}

/// The block's front face, `y = 0`.
fn front(body: &Brep) -> FaceId {
    face_where(body, |s| plane_at(s, Vec3::new(0.0, 1.0, 0.0), 0.0))
}

/// The block's front top edge rounded at each radius: `(1 - π/4) r²` over 10 mm, one face
/// more, sound.
fn rounds_like_the_plane(body: &Brep) {
    let e = edge_at(body, p(5.0, 0.0, 10.0));
    close(vol(body), 1000.0, 1e-12);
    for r in [0.5, 1.0, 2.0, 3.0] {
        let got = run(body, e, r).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out), 1000.0 - (1.0 - FRAC_PI_4) * r * r * 10.0, 1e-9);
        assert_eq!(out.faces().len(), 7);
        assert_eq!(got.made.len(), 1);
    }
}

#[test]
fn a_round_on_a_nurbs_top_takes_the_corner_section() {
    let body = block();
    let body = as_nurbs(&body, top(&body), &[]);
    rounds_like_the_plane(&body);
}

#[test]
fn a_round_on_two_nurbs_supports_takes_the_corner_section() {
    let body = block();
    let body = as_nurbs(&body, top(&body), &[]);
    let body = as_nurbs(&body, front(&body), &[]);
    rounds_like_the_plane(&body);
}

/// The plan area a round of radius `r` cuts from the corner where a quarter circle of
/// radius `big` meets the line tangent to its end at right angles, the material inside
/// both: the round's centre is `big - r` from the arc's centre and `r` from the line, so
/// it sits `a = sqrt((big - r)² - r²)` along the line; the corner is the arc's sector to
/// the round's foot, less the right triangle to the centre and the round's own sector.
fn arc_corner(big: f64, r: f64) -> f64 {
    let a = ((big - r) * (big - r) - r * r).sqrt();
    let theta = scx_num::fmath::atan2(r, a);
    big * big * theta / 2.0 - a * r / 2.0 - r * r * (FRAC_PI_2 + theta) / 2.0
}

#[test]
fn a_round_on_a_nurbs_cylinder_takes_the_arc_corner() {
    let h = 4.0;
    let body = line_and_arc(h);
    let wall = face_where(&body, |s| matches!(s, Surface::Cylinder(_)));
    let body = as_nurbs(&body, wall, &[]);
    let e = edge_at(&body, p(15.0, 5.0, h / 2.0));
    let before = (50.0 + PI * 25.0 / 4.0) * h;
    close(vol(&body), before, 1e-12);
    for r in [0.5, 1.0, 2.0] {
        let got = run(&body, e, r).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out), before - arc_corner(5.0, r) * h, 1e-9);
        assert_eq!(out.faces().len(), body.faces().len() + 1);
    }
}

/// The top as a NURBS image with an interior knot at `share` of its box along `axis`.
fn top_with_knot(axis: ParamAxis, share: f64) -> Brep {
    let body = block();
    let t = top(&body);
    let b = body.face(t).unwrap().uv_box().unwrap();
    let (lo, hi) = match axis {
        ParamAxis::U => (b.min().x, b.max().x),
        ParamAxis::V => (b.min().y, b.max().y),
    };
    as_nurbs(&body, t, &[(axis, lo + share * (hi - lo))])
}

#[test]
fn a_knot_line_along_the_rail_is_not_crossed() {
    // the top's v runs across the edge, so a v knot line runs along the rail
    for share in [0.3, 0.5, 0.95] {
        let body = top_with_knot(ParamAxis::V, share);
        let e = edge_at(&body, p(5.0, 0.0, 10.0));
        let got = run(&body, e, 1.0).unwrap();
        sound(&got.done.body);
        close(vol(&got.done.body), 1000.0 - (1.0 - FRAC_PI_4) * 10.0, 1e-9);
    }
}

/// A knot line just off the first station, inside its rate probe's span but not its proved
/// box: the march starts with a joint on the line (research 80, `BL45c` step 2) and the
/// round removes what the analytic round removes.
#[test]
fn a_knot_line_in_the_first_knots_probe_is_crossed_at_the_start() {
    for share in [0.5 - 3e-5, 0.5 + 3e-5] {
        let body = top_with_knot(ParamAxis::U, share);
        let e = edge_at(&body, p(5.0, 0.0, 10.0));
        let got = run(&body, e, 1.0).unwrap();
        sound(&got.done.body);
        close(vol(&got.done.body), 1000.0 - (1.0 - FRAC_PI_4) * 10.0, 1e-9);
    }
}

/// A rail crossing a knot line of its support joins one-sided spans at the certified
/// crossing (research 80, `BL45c` step 2): the round removes `(1 - π/4) r²` over the edge's
/// length wherever the line sits.
#[test]
fn a_rail_crossing_a_knot_line_takes_the_corner_section() {
    for share in [0.3, 0.5, 0.95] {
        let body = top_with_knot(ParamAxis::U, share);
        let e = edge_at(&body, p(5.0, 0.0, 10.0));
        let got = run(&body, e, 1.0).unwrap();
        sound(&got.done.body);
        close(vol(&got.done.body), 1000.0 - (1.0 - FRAC_PI_4) * 10.0, 1e-9);
    }
}

/// A cylinder of radius 5 and height `h` whose side is its exact NURBS image over one turn
/// (no period to wrap across), its top rim and its side.
fn nurbs_drum(h: f64) -> (Brep, EdgeId, FaceId) {
    let body = made::cylinder(&Frame::WORLD, mm(5.0), mm(h), &Document::default())
        .unwrap()
        .body;
    let side = face_where(&body, |s| matches!(s, Surface::Cylinder(_)));
    // the image over one whole turn (the face's box, within the kind's turn slack)
    let body = nurbs_twin_of(&body, &[side]).unwrap().body;
    let rim = body
        .edges()
        .find(|e| {
            e.start().id() == e.end().id()
                && matches!(e.shape(), EdgeShape::Curve { curve, interval }
                    if (curve.point(interval.mid()).z - h).abs() < 1e-9)
        })
        .unwrap()
        .id();
    (body, rim, side)
}

/// [`nurbs_drum`] with its side's image read without its period (row `PF5973`): the same net,
/// which closes across its seam, with `u` bounded by its knots. Since PF5973 the twin of a
/// face over one whole turn records the period, and a side with its period is proved the
/// cylinder it is, so its rim round is the exact torus
/// ([`a_rim_round_on_a_side_with_its_period_is_the_exact_torus`]); without it the side is a
/// net that only closes, its rail is traced on it and unrolled across the seam (research 80,
/// `BL45f`), as the twin was before PF5973 read a box a few ulps past one turn as open.
fn open_drum(h: f64) -> (Brep, EdgeId, FaceId) {
    let (body, rim, side) = nurbs_drum(h);
    let Surface::Nurbs(n) = body.face(side).unwrap().surface().clone() else {
        panic!("not NURBS");
    };
    let open = NurbsSurface::clone(&n).opened([true, true]);
    assert!(open.period(ParamAxis::U).is_none() && open.period(ParamAxis::V).is_none());
    let mut draft = body.into_draft();
    draft.face_mut(side).unwrap().surface = Surface::Nurbs(Arc::new(open));
    let body = draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    (body, rim, side)
}

/// A round on the rim of a cylinder whose side is a NURBS image: the rim is a closed edge
/// whose rail crosses the side's own seam. The side closes exactly, so its support is
/// unrolled across the seam and the rail runs on across it (research 80, `BL45f`), its face
/// built by the pin's sampled fit (`SE1j`, `Owed::TraceAtSeam`), so the volume is met to the
/// sampled tier's 1e-6, not the certified 1e-9. The round removes the corner section
/// `(1 - π/4) r²` turned about the axis at its centroid's radius,
/// `R - r (5/6 - π/4) / (1 - π/4)` (Pappus).
#[test]
fn a_rim_round_on_a_closed_nurbs_side_runs_on_across_its_seam() {
    let (rr, h) = (5.0, 4.0);
    let (body, rim, _) = open_drum(h);
    for r in [1.0, 0.5] {
        let got = run(&body, rim, r).unwrap();
        let out = &got.done.body;
        sound(out);
        let area = (1.0 - FRAC_PI_4) * r * r;
        let at = rr - r * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
        close(vol(out), PI * rr * rr * h - 2.0 * PI * at * area, 1e-6);
        assert_eq!(out.faces().len(), body.faces().len() + 1);
    }
}

/// The same round where the side records its period: the side is proved the cylinder it
/// is (research 88 `quadric_face`, the pin's `BlendQuadric::from_surface`), so the round is
/// that cylinder's exact torus, made with no sampled trace. It was the pin's sampled one
/// (`Owed::TraceAtSeam`, research 88 `PF717`) before the side stood for its cylinder.
#[test]
fn a_rim_round_on_a_side_with_its_period_is_the_exact_torus() {
    let (rr, h) = (5.0, 4.0);
    let (body, rim, side) = nurbs_drum(h);
    let Surface::Nurbs(n) = body.face(side).unwrap().surface().clone() else {
        panic!("not NURBS");
    };
    let round = n.with_smooth_periods();
    assert!(round.period(ParamAxis::U).is_some());
    let mut draft = body.into_draft();
    draft.face_mut(side).unwrap().surface = Surface::Nurbs(round);
    let body = draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let r = 1.0;
    let got = run(&body, rim, r).unwrap();
    let out = &got.done.body;
    sound(out);
    let area = (1.0 - FRAC_PI_4) * r * r;
    let at = rr - r * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
    close(vol(out), PI * rr * rr * h - 2.0 * PI * at * area, 1e-6);
    assert_eq!(out.faces().len(), body.faces().len() + 1);
    let kinds: Vec<_> = sampled_warnings(out).into_iter().map(|w| w.kind).collect();
    assert!(
        !kinds.contains(&WarningKind::Sampled {
            owed: Owed::TraceAtSeam
        }),
        "{kinds:?}"
    );
    assert!(got.made.iter().any(|m| matches!(
        out.face(m.face()).map(|f| f.surface().clone()),
        Some(Surface::Torus(_))
    )));
}

/// Row `PF5973`: the twin of a drum's side over one whole turn records its period, so the side
/// is proved the cylinder it is and its rim round is the analytic drum's: the exact torus, its
/// rail on the side a circle. The round removes the corner section `(1 - pi/4) r^2` turned
/// about the axis at its centroid's radius `R - r (5/6 - pi/4) / (1 - pi/4)` (Pappus), on the
/// image as on the cylinder.
#[test]
fn a_periodic_drum_s_rim_round_is_the_analytic_drum_s_torus() {
    let (rr, h, r) = (5.0, 4.0, 1.0);
    let (twin, rim, side) = nurbs_drum(h);
    let Surface::Nurbs(n) = twin.face(side).unwrap().surface() else {
        panic!("not NURBS");
    };
    assert!(n.period(ParamAxis::U).is_some() || n.period(ParamAxis::V).is_some());
    let plain = made::cylinder(&Frame::WORLD, mm(rr), mm(h), &Document::default())
        .unwrap()
        .body;
    let plain_rim = plain
        .edges()
        .find(|e| {
            e.start().id() == e.end().id()
                && matches!(e.shape(), EdgeShape::Curve { curve, interval }
                    if (curve.point(interval.mid()).z - h).abs() < 1e-9)
        })
        .unwrap()
        .id();
    let area = (1.0 - FRAC_PI_4) * r * r;
    let at = rr - r * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
    let want = PI * rr * rr * h - 2.0 * PI * at * area;
    for (body, edge) in [(&plain, plain_rim), (&twin, rim)] {
        let got = run(body, edge, r).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out), want, 1e-9);
        assert_eq!(out.faces().len(), body.faces().len() + 1);
        let round = got.made.first().unwrap().face();
        let face = out.face(round).unwrap();
        assert!(matches!(face.surface(), Surface::Torus(_)));
        // the round's rail on the side: a circle of radius R about the axis at z = h - r
        let rail = face
            .uses()
            .filter_map(|u| out.edge(u.record().edge))
            .find_map(|e| match e.shape() {
                EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(c),
                    interval,
                } if (c.point(interval.mid()).z - (h - r)).abs() < 1e-9 => Some(*c),
                _ => None,
            });
        let rail = rail.expect("a circle rail at z = h - r");
        close(rail.radius().mm(), rr, 1e-12);
    }
}

/// [`nurbs_drum`] of height `h`, one point of its side's last control row moved by `by(x)`.
fn drum_open_by(h: f64, by: impl Fn(f64) -> f64) -> (Brep, EdgeId, FaceId) {
    let (body, rim, side) = nurbs_drum(h);
    let Surface::Nurbs(n) = body.face(side).unwrap().surface().clone() else {
        panic!("not NURBS");
    };
    let mut pts = n.points().points().to_vec();
    let last = pts.len() - 1;
    pts[last][0] = by(pts[last][0]);
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    let open = NurbsSurface::new(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        scx_nurbs_surface::Net::new(rows, cols, pts).unwrap(),
        n.weights().cloned(),
    )
    .unwrap();
    let mut draft = body.into_draft();
    draft.face_mut(side).unwrap().surface = Surface::Nurbs(Arc::new(open));
    let body = draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    (body, rim, side)
}

/// Row `PF12844`: a side whose last control row is an ulp off its first closes to rounding, as
/// every full turn stretched unevenly does, and its rim's round crosses the seam: the drum less
/// the corner section `(1 - pi/4) r^2` turned at its centroid's radius (Pappus).
#[test]
fn a_rim_round_on_a_nurbs_side_open_by_an_ulp_crosses_its_seam() {
    let (rr, h, r) = (5.0, 4.0, 1.0);
    let (body, rim, _) = drum_open_by(h, |x| f64::from_bits(x.to_bits() + 1));
    let got = run(&body, rim, r).unwrap();
    let out = &got.done.body;
    sound(out);
    let area = (1.0 - FRAC_PI_4) * r * r;
    let at = rr - r * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
    close(vol(out), PI * rr * rr * h - 2.0 * PI * at * area, 1e-7);
    assert_eq!(out.faces().len(), body.faces().len() + 1);
}

/// A side open by 1e-6 at its seam closes nowhere near rounding, so it is not unrolled: the rail
/// must cross its seam, which is refused by name before the march (research 80, `BL45e`).
#[test]
fn a_rim_round_on_a_nurbs_side_open_by_more_than_rounding_is_refused_at_its_seam() {
    let (body, rim, side) = drum_open_by(4.0, |x| x + 1e-6);
    let err = run(&body, rim, 1.0).unwrap_err();
    let InsertError::Plan(PlanError::Trace {
        cause: TraceError::AtSeam { edge, face },
        ..
    }) = err
    else {
        panic!("{err}");
    };
    assert_eq!((edge, face), (rim, side));
}

/// The block's left face, `x = 0`.
fn left(body: &Brep) -> FaceId {
    face_where(body, |s| plane_at(s, Vec3::new(1.0, 0.0, 0.0), 0.0))
}

/// The block's front and left top edges rounded at `r`, mitred where they turn at
/// `(0, 0, 10)`. Each round's section is the corner square less the ball, area
/// `A = (1 - π/4) r²`, and runs from the mitre plane `x = y` to the far end face, so the
/// round along `x` removes `∫ (10 - y) dA = 10 A - r³ (5/6 - π/4)` (the first moment of the
/// section about the edge: the square's `r³/2`, less the quarter disc's `π r³/4 - r³/3`),
/// and the round along `y` the same.
fn mitred_loss(r: f64) -> f64 {
    2.0 * (10.0 * (1.0 - FRAC_PI_4) * r * r - r * r * r * (5.0 / 6.0 - FRAC_PI_4))
}

fn turn(body: &Brep, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![
            edge_at(body, p(5.0, 0.0, 10.0)),
            edge_at(body, p(0.0, 5.0, 10.0)),
        ],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx)
}

#[test]
fn a_turn_on_nurbs_planes_is_mitred_on_the_planes() {
    // row BL60, the corpus's 1080 basin rims: the corner's three faces NURBS images of
    // their planes. Each is proved its plane and put on it, so the turn is mitred as on
    // the plain block, and the made body's faces there are planes again
    let plain = block();
    let mut body = block();
    for f in [top(&body), front(&body), left(&body)] {
        body = as_nurbs(&body, f, &[]);
    }
    for r in [1.0, 2.0] {
        let want = 1000.0 - mitred_loss(r);
        let flat = turn(&plain, r).unwrap();
        close(vol(&flat.done.body), want, 1e-9);
        let got = turn(&body, r).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out), want, 1e-9);
        assert_eq!(out.faces().len(), flat.done.body.faces().len());
        assert!(
            out.faces()
                .all(|f| !matches!(f.surface(), Surface::Nurbs(_)))
        );
        assert_eq!(got.made.len(), flat.made.len());
    }
}

/// The largest distance, at the knots of a new edge's curve (the net's row, its knots the
/// net's stations) inside its interval, between that curve and its pcurve on `support` lifted
/// onto the support: `None` where no new edge on `support` has a NURBS curve with an interior
/// knot.
fn row_gap_at_net_knots(out: &Brep, support: FaceId, before: &Brep) -> Option<f64> {
    let face = out.face(support).unwrap();
    let mut most: Option<f64> = None;
    for u in face.uses() {
        let edge = out.edge(u.record().edge).unwrap();
        if before.edge(edge.id()).is_some() {
            continue;
        }
        let (EdgeShape::Curve { curve, interval }, scx_brep::UseGeom::Pcurve { curve: pc, .. }) =
            (edge.shape(), u.geom())
        else {
            continue;
        };
        let scx_curve::Curve::Nurbs(row) = curve else {
            continue;
        };
        for &k in row.knots() {
            if interval.min() < k && k < interval.max() {
                let d = (face.surface().point(pc.point(k)) - curve.point(k)).length();
                most = Some(most.map_or(d, |m| m.max(d)));
            }
        }
    }
    most
}

/// The rail's pcurve on a NURBS support is the pin's (`FilletSection::build` with
/// `replace_rails`, row PF2940): the Hermite of the stations' feet on the knots the net and the
/// trace share, so at each of the net's knots it lifts onto the very point the net's row
/// passes through (the exact feet), where the traced rail alone, its knots elsewhere, lies
/// off it by its trace's accuracy: the rim of a NURBS drum, its rail across the side's knot
/// lines and seam. The side is the drum's image without its period ([`open_drum`]): with it,
/// since row `PF5973`, the side is proved its cylinder and the round is the exact torus, with
/// no net and no row (`a_periodic_drum_s_rim_round_is_the_analytic_drum_s_torus`). Read as a
/// net that only closes, the side keeps its knot lines (each quarter turn's, `5 pi / 2` apart
/// along `u`, and the seam), the round is the net fitted to its stations, and each of the
/// rail's stations stands on the net's row at a knot both share: the gap there is the row's
/// own rounding, `1e-12` on a drum of radius 5.
#[test]
fn a_rails_pcurve_on_a_nurbs_support_meets_the_nets_row_at_the_nets_knots() {
    let (body, rim, side) = open_drum(4.0);
    let got = run(&body, rim, 1.0).unwrap();
    let gap = row_gap_at_net_knots(&got.done.body, side, &body).unwrap();
    assert!(gap <= 1e-12, "drum: {gap:e}");
}
