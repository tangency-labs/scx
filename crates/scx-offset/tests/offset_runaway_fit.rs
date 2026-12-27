// Written for solidcorex. Apache-2.0.
//! A runaway offset fit (row PF5835, the pin's #33805): a loft through elliptical sections, as
//! an imported fuselage skin is often held, thickened 1.2 mm inward. Its offset net sampled at
//! the body's aim runs past its knot budget and is fitted at a ten-thousandth of the distance
//! instead, and the solid stays compact and valid.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use std::sync::Arc;

use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_offset::{
    Join, OffsetError, OffsetFacesError, OffsetSurfaceError, Part, Thicken, certified_offset_net,
    offset_sheets, thicken,
};
use scx_surface::{Coarser, Definition, Offset, OffsetProof, Procedural, Surface, WholeBox};

use crate::thicken_spline::{layer_truth, vol};

/// (station, half width, half height, rise)
const STATIONS: [(f64, f64, f64, f64); 5] = [
    (-100.0, 300.0, 355.0, 0.0),
    (250.0, 330.0, 370.0, 20.0),
    (600.0, 360.0, 400.0, 60.0),
    (950.0, 320.0, 360.0, 10.0),
    (1100.0, 290.0, 330.0, 0.0),
];

/// The pin's `elliptic_loft_sheet`: one face of degree 12 round the section and 4 along the
/// length, on `rows` × 5 points, its `u` knots `u_knots`, the half ellipse from its keel to its
/// crown, 1.2 m long, its sections swelling and rising mid-length.
fn elliptic_loft(rows: u32, u_knots: Vec<f64>) -> NurbsSurface<3> {
    let last = f64::from(rows - 1);
    let points: Vec<[f64; 3]> = (0..rows)
        .flat_map(|i| {
            let th = -FRAC_PI_2 + PI * f64::from(i) / last;
            STATIONS.iter().map(move |&(x, a, b, c)| {
                [
                    x,
                    a * scx_num::fmath::sin(th),
                    b * scx_num::fmath::cos(th) + c,
                ]
            })
        })
        .collect();
    NurbsSurface::new(
        KnotVector::new(12, u_knots).unwrap(),
        KnotVector::new(4, [vec![0.0; 5], vec![1.0; 5]].concat()).unwrap(),
        Net::new(usize::try_from(rows).unwrap(), 5, points).unwrap(),
        None,
    )
    .unwrap()
}

/// The loft on 13 × 5 points, one span each way.
fn loft() -> NurbsSurface<3> {
    elliptic_loft(13, [vec![0.0; 13], vec![1.0; 13]].concat())
}

/// The imported loft of the pin's SolidCraft tests: 24 × 5 points, its two spans round the
/// section joined `C1` (an interior knot of multiplicity 11).
fn c1_loft() -> NurbsSurface<3> {
    elliptic_loft(24, [vec![0.0; 13], vec![0.5; 11], vec![1.0; 13]].concat())
}

fn apart(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

/// The offset definition standing for `s`'s offset.
fn offset_of(s: &Surface) -> &Offset {
    match s {
        Surface::Procedural(p) => match p.definition() {
            Definition::Offset(o) => o,
            d => panic!("{d:?}"),
        },
        s => panic!("{s:?}"),
    }
}

/// The largest distance, at 41 × 41 parameters, of `o`'s net from the exact offset it stands
/// for (the definition's point, the base's point moved along its normal).
fn net_from_definition(o: &Offset, exact: &Surface) -> f64 {
    let mut worst: f64 = 0.0;
    for i in 0..=40 {
        for j in 0..=40 {
            let uv = [f64::from(i) / 40.0, f64::from(j) / 40.0];
            let a = o.net().point(uv, [Approach::Above; 2]).unwrap();
            let b = exact.point(Point2::new(uv[0], uv[1]));
            worst = worst.max(apart(a, [b.x, b.y, b.z]));
        }
    }
    worst
}

/// The entities a note on `face` may be settled on (`Brep::owe`): the face, its edges and their
/// ends, each once.
fn holders(body: &Brep, face: FaceId) -> Vec<Entity> {
    let mut on: Vec<Entity> = vec![Entity::Face(face)];
    for u in body.face(face).unwrap().uses() {
        let e = u.edge();
        on.extend([
            Entity::Edge(e.id()),
            Entity::Vertex(e.start().id()),
            Entity::Vertex(e.end().id()),
        ]);
    }
    on.sort();
    on.dedup();
    on
}

/// What `done` says of `face`: the notes it owes (a face's note is settled on an edge of its
/// loops or an end of them, `op::settle`, one owed proof per entity) and the accuracy it was
/// raised to, if it was. A note on an edge `face` shares with another face is said of both.
fn said_of<C>(done: &Done<C>, face: FaceId) -> (Vec<Owed>, Option<f64>) {
    let at = Entity::Face(face);
    let on = holders(&done.body, face);
    let mut owed: Vec<Owed> = done
        .report
        .warnings
        .iter()
        .filter(|w| on.contains(&w.entity))
        .filter_map(|w| match w.kind {
            WarningKind::Sampled { owed } | WarningKind::Deferred { owed } => Some(owed),
            _ => None,
        })
        .collect();
    owed.extend(
        scx_brep::op::deferred(&done.body)
            .into_iter()
            .filter(|(e, _)| on.contains(e))
            .map(|(_, o)| o),
    );
    let raised = done
        .report
        .raised
        .iter()
        .find(|r| r.entity == at)
        .map(|r| r.after.length().mm());
    (owed, raised)
}

/// The NURBS face of `body` whose middle is `t` from `on`'s middle, with its id.
fn face_apart(body: &Brep, on: impl Fn([f64; 2]) -> [f64; 3], t: f64) -> (FaceId, NurbsSurface<3>) {
    body.faces()
        .find_map(|f| match f.surface() {
            Surface::Nurbs(n) => {
                let mid = n.point([0.5, 0.5], [Approach::Above; 2]).ok()?;
                ((apart(mid, on([0.5, 0.5])) - t).abs() < 0.1).then(|| (f.id(), (**n).clone()))
            }
            _ => None,
        })
        .unwrap()
}

/// The largest departure from `t`, at 101 × 101 parameters, of `a`'s distance from `b` at the
/// same parameters.
fn spread(a: impl Fn([f64; 2]) -> [f64; 3], b: impl Fn([f64; 2]) -> [f64; 3], t: f64) -> f64 {
    let mut worst: f64 = 0.0;
    for i in 0..=100 {
        for j in 0..=100 {
            let uv = [f64::from(i) / 100.0, f64::from(j) / 100.0];
            worst = worst.max((apart(a(uv), b(uv)) - t).abs());
        }
    }
    worst
}

fn thickened(sheet: &Brep, t: f64, proofs: Proofs, doc: Document) -> Done<scx_offset::Thickened> {
    thickened_as(sheet, Thicken::In(Length::from_mm(t)), proofs, doc)
}

/// `sheet` thickened as `how` under `proofs`: a solid by the full check.
fn thickened_as(
    sheet: &Brep,
    how: Thicken,
    proofs: Proofs,
    doc: Document,
) -> Done<scx_offset::Thickened> {
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = thicken(sheet, how, Join::Extend, &mut cx).unwrap();
    let class = scx_check::check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid, "{proofs:?}");
    made
}

/// The pin's `an_elliptical_loft_of_degree_12_thickens_inward_with_a_compact_offset` (#33805),
/// under Sample (Certify geometry off, SolidCraft's default) and Prove: the loft thickened 1.2 mm
/// inward is a valid solid, its side walls (fitted within the body's aim) trimmed against the inner
/// skin, and the inner skin's net stays compact. Under Sample its offset fitted at the body's aim
/// (half the 1e-5 zone) runs past its knot budget (519 knots round the section; the pin's fit to a
/// file's 1e-7 mm took 515 points) and thickening, which allows it, fits it again within a
/// ten-thousandth of the wall (the pin's retry): the face owes the retry and its sampled fit, each
/// on an edge of its own, and its accuracy is reported raised to the net's bound, at most 1.2e-4.
/// Under Prove the certified fit keeps to its budget at the body's aim: no retry, nothing raised.
/// No side wall is raised, and each trim the inner skin shares with a side wall is held on both
/// within the skin's accuracy at most (the full check finds it Solid). Under a tenth of the 157,491
/// points the pin's finer fit took (pin, recorded 12-19 at 6b3886e7c2 at its zone 1e-5: a 241 × 40
/// net, 1.2 ± 2.4e-5). Every point of the inner skin, sampled 101 × 101, is 1.2 ± 1e-3 mm from the
/// loft's point at the same parameters (the pin's limit), and within its accuracy (the body's aim,
/// or the raised one) of the loft's exact offset there.
#[test]
fn an_elliptical_loft_of_degree_12_thickens_inward_with_a_compact_offset() {
    let t = 1.2;
    let base = loft();
    let doc = Document::default();
    let sheet = scx_make::nurbs_sheet(base.clone(), None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let on_base = |uv: [f64; 2]| base.point(uv, [Approach::Above; 2]).unwrap();
    // the body's stated tolerances: its aim and zone
    let (aim, zone) = (
        sheet.resolution().approx().mm(),
        sheet.resolution().zone().mm(),
    );
    let floor = scx_surface::fit_floor(aim, t, zone);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let made = thickened(&sheet, t, proofs, doc);
        let (inner, net) = face_apart(&made.body, on_base, t);
        let (owed, raised) = said_of(&made, inner);
        // the sampled fit runs away and is fitted again; the certified one (Prove) keeps to
        // its budget at the body's aim
        let sample = proofs == Proofs::Sample;
        assert_eq!(
            owed.contains(&Owed::PinRetry),
            sample,
            "{proofs:?}: {owed:?}"
        );
        assert_eq!(
            owed.contains(&Owed::OffsetFit),
            sample,
            "{proofs:?}: {owed:?}"
        );
        let own = if sample {
            let raised = raised.unwrap();
            assert!(aim < raised && raised <= floor, "raised to {raised}");
            // the one raise, of that face, from the body's aim, warned of on the face
            let [r] = made.report.raised.as_slice() else {
                panic!("{:?}", made.report.raised);
            };
            assert_eq!(r.entity, Entity::Face(inner));
            assert_eq!(r.before.length().mm(), aim);
            let warned: Vec<Entity> = made
                .report
                .warnings
                .iter()
                .filter(|w| w.kind == WarningKind::AccuracyRaised)
                .map(|w| w.entity)
                .collect();
            assert_eq!(warned, vec![Entity::Face(inner)]);
            raised
        } else {
            assert_eq!(raised, None);
            aim
        };
        // the side walls beside it keep the body's aim
        for f in made.body.faces().filter(|f| f.id() != inner) {
            assert_eq!(said_of(&made, f.id()).1, None, "{proofs:?}: {:?}", f.id());
        }
        // each trim the runaway face shares with a fine side wall (the full check held it on
        // both faces: Solid) is held, by its record and by both its uses' bounds, within the
        // face's accuracy at most
        let face = made.body.face(inner).unwrap();
        for u in face.uses() {
            let edge = u.edge();
            let other = edge.fins().find(|fin| fin.face != inner).unwrap().face;
            assert_eq!(said_of(&made, other).1, None, "{proofs:?}: {other:?}");
            let held = edge.accuracy().map_or(aim, |r| r.acc.length().mm());
            assert!(held <= own, "{proofs:?}: a shared trim held to {held}");
            assert_eq!(edge.uses().len(), 2);
            for b in edge.uses() {
                let held = b.bound().map_or(aim, |r| r.acc.length().mm());
                assert!(
                    held <= own,
                    "{proofs:?}: a use of a shared trim held to {held}"
                );
            }
        }
        let [pu, pv] = [ParamAxis::U, ParamAxis::V].map(|a| net.knots(a).len() - 4);
        assert!(
            pu * pv <= 157_491 / 10,
            "{proofs:?}: the inner skin's net has {pu} x {pv} points"
        );
        let on_net = |uv: [f64; 2]| net.point(uv, [Approach::Above; 2]).unwrap();
        let worst = spread(on_net, on_base, t);
        assert!(worst <= 1e-3, "{proofs:?}: {t} ± {worst}");
        // against the exact offset, inward (the loft's normal points out of its section)
        let exact = Offset::implicit(
            Surface::Nurbs(Arc::new(base.clone())),
            Length::from_mm(-t),
            boxed01(),
        )
        .unwrap();
        let exact = Surface::Procedural(Arc::new(Procedural::new(exact).unwrap()));
        let on_exact = |uv: [f64; 2]| {
            let p = exact.point(Point2::new(uv[0], uv[1]));
            [p.x, p.y, p.z]
        };
        let off = spread(on_net, on_exact, 0.0);
        assert!(off <= own, "{proofs:?}: {off} past {own}");
    }
}

fn boxed01() -> Extent2d {
    Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
}

/// A closed ring whose legs differ at each corner, extruded 1 (scx-surface's seam test's):
/// its offset by 0.5 within 1e-8 runs past its knot budget.
fn uneven_ring() -> Surface {
    let ks = [0.3, 0.55, 0.7, 0.45];
    let corner = [
        ([2.0, 0.0], [0.0, 1.0]),
        ([0.0, 2.0], [-1.0, 0.0]),
        ([-2.0, 0.0], [0.0, -1.0]),
        ([0.0, -2.0], [1.0, 0.0]),
    ];
    let mut row: Vec<[f64; 2]> = vec![corner[0].0];
    for i in 0..4 {
        let ((p, t), (q, s)) = (corner[i], corner[(i + 1) % 4]);
        let (la, lb) = (2.0 * ks[i], 2.0 * ks[(i + 1) % 4]);
        row.push([p[0] + la * t[0], p[1] + la * t[1]]);
        row.push([q[0] - lb * s[0], q[1] - lb * s[1]]);
        row.push(q);
    }
    let mut knots = vec![0.0; 4];
    for j in 1..4 {
        knots.extend([f64::from(j); 3]);
    }
    knots.extend([4.0; 4]);
    let points = row
        .iter()
        .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 1.0]])
        .collect();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(3, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(13, 2, points).unwrap(),
            None,
        )
        .unwrap(),
    ))
}

/// PF5835: an explicit tolerance keeps the fine fit. The uneven ring's offset by 0.5 fitted
/// where an operation allowed its floor in a 1e-5 zone (the pin's retry) is a coarse net; its
/// certified net asked within 1e-8 (`certified_offset_net`, a strict refit) is fitted again
/// at 1e-8, not at the floor, and certified within it.
#[test]
fn a_strict_net_of_a_coarse_offset_is_fitted_at_the_asked_tolerance() {
    let (d, aim) = (0.5, 1e-8);
    let over = Extent2d::from_bounds(0.0, 0.0, 4.0, 1.0).unwrap();
    let floor = scx_surface::fit_floor(aim, d, 1e-5);
    let coarse = Offset::regular_within(
        uneven_ring(),
        Length::from_mm(d),
        over,
        (over, &WholeBox),
        (
            aim,
            Coarser::allowed(aim, d, (f64::INFINITY, 1e-5)),
            Proofs::Prove,
        ),
        &mut Budget::new(50_000_000),
        &Stop::new(),
    )
    .unwrap();
    assert!(coarse.aim() == floor && coarse.bound() > aim);
    let surface = Surface::Procedural(Arc::new(Procedural::new(coarse).unwrap()));
    let net = certified_offset_net(&surface, aim, &mut Budget::new(50_000_000), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(net.bound <= aim, "{}", net.bound);
}

/// `body`'s one face offset into a sheet by `d`, asked within 0.023 (SolidCraft's offset
/// surface, the pin's `offset_surface`), with the offset's surface.
fn offset_sheet_of(body: &Brep, d: f64, doc: Document) -> (Brep, Surface) {
    let face = body.faces().next().unwrap().id();
    let made = offset_sheets(
        body,
        &[(face, Length::from_mm(d))],
        0.023,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let surface = made.faces[0].offset.offset.surface.clone();
    (made.done.body, surface)
}

/// An offset sheet's net: certified within `aim`, its body's stated aim (5e-6 in the default
/// 1e-5 zone: an scx import keeps its zone where the pin's file held 1e-7), and within its
/// bound of the exact offset it stands for.
fn certified_net(s: &Surface, aim: f64) -> &Offset {
    let o = offset_of(s);
    assert_eq!(o.proof(), OffsetProof::Certified);
    assert!(o.bound() <= aim, "{} past {aim}", o.bound());
    let off = net_from_definition(o, s);
    assert!(off <= o.bound(), "{off} past {}", o.bound());
    o
}

/// The kernel half of SolidCraft's `an_imported_degree_12_loft_joined_c1_offsets_by_its_
/// certified_net` (#33805): the C1-joined loft offset into a sheet by -1.2 stands on a net
/// certified within the body's stated aim of its exact offset; each of the net's points,
/// 11 × 11, is 1.2 from the loft's nearest point within the net's certified bound.
///
/// Test change: derivation. The pin recorded 1.2 ± 1e-6 (12-19 at 6b3886e7c2), its observed
/// accuracy with the net fitted to the imported file's 1e-7, not a design limit. A point of
/// the net is within the net's certified bound `b` of the exact offset point, which lies
/// exactly 1.2 from the loft along its normal, its nearest point there: so its distance from
/// the loft is 1.2 ± `b`, and `b` is at most the body's aim (half its zone), read from the
/// body, not a literal.
#[test]
#[ignore = "slow (about 70 s certifying a degree-12 offset net); run with --run-ignored only"]
fn an_imported_degree_12_loft_joined_c1_offsets_by_its_certified_net() {
    let base = Surface::Nurbs(Arc::new(c1_loft()));
    let doc = Document::default();
    let Surface::Nurbs(n) = &base else {
        unreachable!()
    };
    let sheet = scx_make::nurbs_sheet((**n).clone(), None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (made, surface) = offset_sheet_of(&sheet, -1.2, doc);
    assert_eq!(made.faces().count(), 1);
    let o = certified_net(&surface, made.resolution().approx().mm());
    for i in 0..=10 {
        for j in 0..=10 {
            let uv = [f64::from(i) / 10.0, f64::from(j) / 10.0];
            let p = o.net().point(uv, [Approach::Above; 2]).unwrap();
            let foot = base
                .invert(
                    Point3::new(p[0], p[1], p[2]),
                    Some(Point2::new(uv[0], uv[1])),
                    None,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
            let gap = (foot.foot().distance - 1.2).abs();
            assert!(gap <= o.bound() + 1e-9, "{uv:?}: 1.2 ± {gap}");
        }
    }
}

/// The kernel half of SolidCraft's `the_offset_sheet_of_a_c1_joined_loft_offsets_and_thickens_
/// again` (#33805). The C1-joined loft's offset sheet (by -1.2) offsets again by -1.0: both
/// nets are certified within their bodies' stated aim and lie 1.0 apart at each parameter
/// within the sum of their certified bounds. The first sheet thickened 1.0 inward (Sample,
/// SolidCraft's default) is a valid solid whose inner skin is 1.0 from the first net within the
/// first net's bound and the skin's own: the body's stated aim for an ordinary fit, or, where
/// the face shows the retry (a fit that ran past its knot budget fitted again at a
/// ten-thousandth of the wall), the accuracy it is reported raised to.
///
/// Test change: derivation. The pin recorded each 1.0 ± 1e-6 (12-19 at 6b3886e7c2), its
/// observed accuracy with nets fitted to the file's 1e-7, not a design limit. Both offsets
/// are of the loft along its normal (scx folds an offset of an offset into its base's), so
/// their exact points at one parameter are exactly 1.0 apart; each net is within its
/// certified bound `b1`, `b2` of its exact offset, so the nets are 1.0 ± (`b1` + `b2`) apart.
/// The skin is within its own bound of its exact offset, 1.0 from the first's: 1.0 ± (`b1` +
/// the skin's bound), the skin's bound the body's aim, or its raised accuracy after a retry.
/// Every bound is read from the bodies or their nets, none is a literal.
#[test]
#[ignore = "slow (about 140 s certifying two degree-12 offset nets); run with --run-ignored only"]
fn the_offset_sheet_of_a_c1_joined_loft_offsets_and_thickens_again() {
    let doc = Document::default();
    let sheet = scx_make::nurbs_sheet(c1_loft(), None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (first, under) = offset_sheet_of(&sheet, -1.2, doc);
    let (second, again) = offset_sheet_of(&first, -1.0, doc);
    let (a, b) = (
        certified_net(&under, first.resolution().approx().mm()),
        certified_net(&again, second.resolution().approx().mm()),
    );
    let at = |o: &Offset| {
        let net = o.net().clone();
        move |uv: [f64; 2]| net.point(uv, [Approach::Above; 2]).unwrap()
    };
    let worst = spread(at(a), at(b), 1.0);
    assert!(worst <= a.bound() + b.bound(), "1.0 ± {worst}");
    let made = thickened(&first, 1.0, Proofs::Sample, doc);
    let (inner, net) = face_apart(&made.body, at(a), 1.0);
    let (owed, raised) = said_of(&made, inner);
    assert!(owed.contains(&Owed::OffsetFit), "{owed:?}");
    let res = made.body.resolution();
    let own = if owed.contains(&Owed::PinRetry) {
        let raised = raised.unwrap();
        assert!(raised <= scx_surface::fit_floor(res.approx().mm(), 1.0, res.zone().mm()));
        raised
    } else {
        assert_eq!(raised, None);
        res.approx().mm()
    };
    let worst = spread(
        |uv| net.point(uv, [Approach::Above; 2]).unwrap(),
        at(a),
        1.0,
    );
    assert!(worst <= own + a.bound(), "1.0 ± {worst} (own {own})");
}

/// Row PF4462 with the retry (t2's Both case): the loft thickened both ways, 1.2 against its
/// normal and 0.3 or 0.1 along it (0.1 the case whose retried skin first lost its skipped
/// proofs), under Sample. The inward layer keeps the sheet's face, which owes the group's
/// sweep (`ThickenSweep`, deferred on the group's first face), its offset's sampled fit
/// (`OffsetFit`) and, its fit run past its knot budget, the retry (`PinRetry`): each proof is
/// still owed after the operation settles, each on an entity of its own among the face's edges
/// and their ends, and the retry's note erases no skipped proof. That face's is the one raise
/// and the one `AccuracyRaised` warning, from the body's aim to at most the distance's floor.
#[test]
fn a_loft_thickened_both_ways_keeps_every_proof_its_kept_face_owes() {
    for out in [0.3, 0.1] {
        both_ways(out);
    }
}

fn both_ways(out: f64) {
    let base = loft();
    let doc = Document::default();
    let sheet = scx_make::nurbs_sheet(base, None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let face = sheet.faces().next().unwrap().id();
    let how = Thicken::Both {
        out: Length::from_mm(out),
        inside: Length::from_mm(1.2),
    };
    let made = thickened_as(&sheet, how, Proofs::Sample, doc);
    let on = holders(&made.body, face);
    let deferred: Vec<(Entity, Owed)> = scx_brep::op::deferred(&made.body)
        .into_iter()
        .filter(|(e, _)| on.contains(e))
        .collect();
    let sampled: Vec<(Entity, Owed)> = made
        .report
        .warnings
        .iter()
        .filter(|w| on.contains(&w.entity))
        .filter_map(|w| match w.kind {
            WarningKind::Sampled { owed } => Some((w.entity, owed)),
            _ => None,
        })
        .collect();
    let at = |owed: Owed, among: &[(Entity, Owed)]| {
        let found: Vec<Entity> = among
            .iter()
            .filter(|&&(_, o)| o == owed)
            .map(|&(e, _)| e)
            .collect();
        assert!(
            !found.is_empty(),
            "{out}: {owed:?}: {deferred:?} {sampled:?}"
        );
        found
    };
    let sweep = at(Owed::ThickenSweep, &deferred);
    let fit = at(Owed::OffsetFit, &deferred);
    let retry = at(Owed::PinRetry, &sampled);
    // three obligations on three entities: none joined over another
    for (a, b) in [(&sweep, &fit), (&sweep, &retry), (&fit, &retry)] {
        assert!(a.iter().all(|e| !b.contains(e)), "{a:?} and {b:?}");
    }
    // the retry is the one raise, of that face, and the one warning of a raise
    let (aim, zone) = (
        made.body.resolution().approx().mm(),
        made.body.resolution().zone().mm(),
    );
    let raised: Vec<(Entity, f64, f64)> = made
        .report
        .raised
        .iter()
        .map(|r| (r.entity, r.before.length().mm(), r.after.length().mm()))
        .collect();
    let [(at, before, after)] = raised[..] else {
        panic!("{out}: one raise: {raised:?}");
    };
    assert_eq!((at, before), (Entity::Face(face), aim), "{out}");
    assert!(
        aim < after && after <= scx_surface::fit_floor(aim, 1.2, zone),
        "{out}: {raised:?}"
    );
    let warned: Vec<Entity> = made
        .report
        .warnings
        .iter()
        .filter(|w| w.kind == WarningKind::AccuracyRaised)
        .map(|w| w.entity)
        .collect();
    assert_eq!(warned, vec![Entity::Face(face)], "{out}");
}

/// The join's disclosure (t2's join case): the loft thickened 3 mm inward (Prove), and the
/// solid offset whole 1.2 into its material under Sample (`offset_sheet`, a body offset
/// whole: the join's sampled nets). Its outer face, the loft itself, moves 1.2 inward as the
/// thickened layer did, and its sampled net runs past its knot budget and is fitted again at
/// the distance's floor (the pin's retry, allowed in a join's meet). The net is the face, so
/// the join reports the face's accuracy raised from the body's aim to the net's bound, at most
/// the floor, warns of it on the face, and the retry is owed.
#[test]
fn a_joined_offset_face_fitted_again_reports_its_raised_accuracy() {
    let base = loft();
    let doc = Document::default();
    let sheet = scx_make::nurbs_sheet(base, None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let face = sheet.faces().next().unwrap().id();
    let solid = thickened(&sheet, 3.0, Proofs::Prove, doc).body;
    assert!(solid.face(face).is_some(), "the sheet's face is kept");
    let (aim, zone) = (
        solid.resolution().approx().mm(),
        solid.resolution().zone().mm(),
    );
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(Proofs::Sample),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made =
        scx_offset::offset_sheet(&solid, Length::from_mm(-1.2), Join::Extend, &mut cx).unwrap();
    let r = made
        .report
        .raised
        .iter()
        .find(|r| r.entity == Entity::Face(face))
        .unwrap_or_else(|| panic!("{:?}", made.report.raised));
    assert_eq!(r.before.length().mm(), aim);
    let after = r.after.length().mm();
    assert!(
        aim < after && after <= scx_surface::fit_floor(aim, 1.2, zone),
        "raised to {after}"
    );
    // every raise is warned of on its face
    for r in &made.report.raised {
        assert!(
            made.report
                .warnings
                .iter()
                .any(|w| w.entity == r.entity && w.kind == WarningKind::AccuracyRaised),
            "{r:?}"
        );
    }
    // the retry is owed: on the face where an edge or end of it owes nothing yet, else (here
    // its edges owe their deferred fits) at body level, warned of on the outside
    let (owed, _) = said_of(&made, face);
    let retry = Owed::PinRetry;
    assert!(
        owed.contains(&retry)
            || made.body.noted().iter().any(|n| n.owes() == Some(retry))
                && made
                    .report
                    .warnings
                    .iter()
                    .any(|w| w.kind == WarningKind::Sampled { owed: retry }),
        "{owed:?} {:?}",
        made.report.warnings
    );
}

/// Row PF6570: the loft thickened towards its axis to 200 and to 250, just short of its least
/// radius of curvature there (250.616338581874, at its end section's crown, `u` 0.5 and `v` 0:
/// read from the surface's own second form, 0.25 % past the wall). Nothing folds and nothing
/// meets, so every mode builds it, the volume the integral of `t - t^2 H + t^3 K / 3` over the
/// loft (189122157.753 at 250 by an independent quadrature) within each skin's accuracy times
/// the loft's area. Prove proves the sweep to 200 and owes nothing; to 250 its search ends at
/// its bounds undecided, and the body owes the proof ([`Owed::ThickenSweep`]) as Sample's
/// does. Before, Prove read a search ended so as a sheet that meets itself and refused both
/// (`TopologyChanges`).
#[test]
fn a_loft_thickens_to_just_short_of_its_least_radius() {
    let base = loft();
    let doc = Document::default();
    let sheet = scx_make::nurbs_sheet(base.clone(), None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let axis = Point3::new(500.0, 0.0, 0.0);
    // settled on these cells: twice as many in `u` moves it by 2e-6 at 250, half as many in
    // `v` by 1e-2
    let truth = |t: f64| layer_truth(&base, t, axis, [48, 48]);
    let at_250 = truth(250.0);
    assert!((at_250 - 189_122_157.753).abs() < 1e-3, "{at_250}");
    let area = truth(1e-6) / 1e-6;
    let aim = sheet.resolution().approx().mm();
    for (t, truth, proofs, proved) in [
        (200.0, truth(200.0), Proofs::Prove, true),
        (250.0, at_250, Proofs::Prove, false),
        (250.0, at_250, Proofs::Sample, false),
    ] {
        let made = thickened_as(&sheet, Thicken::Out(Length::from_mm(t)), proofs, doc);
        let off = made
            .report
            .raised
            .iter()
            .map(|r| r.after.length().mm())
            .fold(aim, f64::max);
        let got = vol(&made.body);
        assert!(
            (got - truth).abs() <= 2.0 * off * area,
            "{t} {proofs:?}: {got} for {truth}, skins within {off}"
        );
        let owed = scx_brep::op::deferred(&made.body);
        let sampled = scx_brep::op::sampled_warnings(&made.body);
        if proved {
            assert!(
                owed.is_empty() && sampled.is_empty(),
                "{t}: {owed:?} {sampled:?}"
            );
        } else {
            assert!(
                owed.iter().any(|(_, o)| *o == Owed::ThickenSweep),
                "{t} {proofs:?}: {owed:?}"
            );
        }
    }
}

/// Row PF6570: thickened to 251, past its least radius of curvature (250.616338581874), the
/// loft does fold, and both modes refuse it, the largest wall named at that radius.
#[test]
fn a_loft_past_its_least_radius_is_refused_in_every_mode() {
    let doc = Document::default();
    let sheet = scx_make::nurbs_sheet(loft(), None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (settings, mut scratch, stop) = (
            Settings::new().with_proofs(proofs),
            Scratch::new(),
            Stop::new(),
        );
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let how = Thicken::Out(Length::from_mm(251.0));
        match thicken(&sheet, how, Join::Extend, &mut cx) {
            Err(OffsetError::Faces(OffsetFacesError::Face {
                cause:
                    OffsetSurfaceError::Collapses {
                        part: Part::Fold { .. },
                        at,
                        ..
                    },
                ..
            })) => assert!(
                (at.abs() - 250.616_338_581_874).abs() < 1e-2,
                "{proofs:?}: {at}"
            ),
            r => panic!("{proofs:?}: {:?}", r.map(|_| ())),
        }
    }
}
