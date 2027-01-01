// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_curve::Curve2;
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_planar::Region;

use super::super::alone::tests::at_every_unit;
use super::super::{Heights, fill_heights};
use super::*;
use crate::{BlendOptions, blend_with};

const FLAT: f64 = 3.0;

fn swept(outer: Vec<Segment>, to: &Frame, long: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(long));
    let mut plain = PlainCx::new();
    extrude(&region, to, span, &mut plain.cx(&doc))
        .unwrap()
        .body
}

/// A wall 8 high over a floor [`FLAT`] deep, which goes on into a round of `big` for `on` more.
fn part(big: f64, on: f64) -> Brep {
    let p = Point2::new;
    let far = p(FLAT + on, (big * big - on * on).sqrt() - big);
    let deep = far.y - 12.0;
    let outer = vec![
        Segment::line(p(-5.0, deep), p(far.x, deep)),
        Segment::line(p(far.x, deep), far),
        Segment::arc(p(FLAT, -big), far, p(FLAT, 0.0), Sense::Forward),
        Segment::line(p(FLAT, 0.0), p(0.0, 0.0)),
        Segment::line(p(0.0, 0.0), p(0.0, 8.0)),
        Segment::line(p(0.0, 8.0), p(-5.0, 8.0)),
        Segment::line(p(-5.0, 8.0), p(-5.0, deep)),
    ];
    let along = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    swept(outer, &along, 30.0)
}

/// A tool of radius `q` from `from` along `up`, its rim in `n` arcs, the first from the angle `seam`.
fn tool(from: Point3, up: Vec3, q: f64, long: f64, (n, seam): (u32, f64)) -> Brep {
    let to = Frame::new(from, up, Vec3::X).unwrap();
    let at = |i: u32| {
        let (s, c) = fmath::sin_cos(seam + TAU * f64::from(i % n) / f64::from(n));
        Point2::new(q * c, q * s)
    };
    let ring = if n == 1 {
        vec![Segment::circle_seamed_at(Point2::ORIGIN, q, at(0), Sense::Forward).unwrap()]
    } else {
        (0..n)
            .map(|i| Segment::arc(Point2::ORIGIN, at(i), at(i + 1), Sense::Forward))
            .collect()
    };
    swept(ring, &to, long)
}

fn less(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The foot of the wall, asked with a round of `r`.
fn foot(b: &Brep, r: f64) -> BlendAsk {
    let on = |p: Point3| p.y.abs() < 1e-9 && p.z.abs() < 1e-9;
    let edge = b
        .edges()
        .find(|e| on(e.start().point()) && on(e.end().point()));
    BlendAsk {
        edges: vec![edge.unwrap().id()],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }
}

fn found(b: &Brep, r: f64, walk: &mut Walk<'_>) -> Result<Vec<(EdgeId, Feature)>, InsertError> {
    let ask = foot(b, r);
    let asked = ask.edges.iter().copied().collect();
    holes(b, &[ask], &asked, &BTreeSet::new(), walk)
}

fn free(b: &Brep, r: f64) -> (Vec<Feature>, u64) {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let read = found(b, r, &mut Walk::new(&mut budget, &stop)).unwrap();
    (read.into_iter().map(|(_, f)| f).collect(), budget.used())
}

/// A bore of radius 1 at 45 degrees through a round of radius 1000: its rim is highest between two of the 32
/// places read on it. The prism clears the rim wherever its seam is, with a made face that reaches no higher
/// than the floor.
#[test]
fn the_prism_clears_a_leaning_mouth_between_the_places_read() {
    let big = 1000.0_f64;
    let bare = part(big, 9.0);
    let up = Vec3::new(0.0, FRAC_1_SQRT_2, FRAC_1_SQRT_2);
    let from = Point3::new(15.0, 5.0, 0.0) - up * 5.0;
    let doc = Document::default();
    let options = BlendOptions::default();
    let mut plain = PlainCx::new();
    let made = blend_with(&bare, &[foot(&bare, 5.0)], &options, &mut plain.cx(&doc));
    let made = made.unwrap().made;
    for k in 0..12_u32 {
        // whole, half and quarter steps of the places
        let seam = 0.3 + TAU / 128.0 * f64::from(k);
        let b = less(&bare, &tool(from, up, 1.0, 40.0, (1, seam)));
        let (features, _) = free(&b, 5.0);
        let [f] = &features[..] else {
            panic!("seam {seam}: {} holes", features.len());
        };
        let through = f.through.as_ref().unwrap();
        let (o, z) = (through.frame.origin(), Vec3::from(through.frame.z()));
        let top = (0..200_000_u32)
            .map(|i| {
                let (s, c) = fmath::sin_cos(TAU * f64::from(i) / 200_000.0);
                let p = from + Vec3::X * c + z.cross(Vec3::X) * s;
                // from the round's axis, along the bore to the round
                let v = Vec3::new(0.0, p.y - FLAT, p.z + big);
                let h = v.dot(z);
                let t = -h + (h * h - v.dot(v) + big * big).sqrt();
                (p + z * t - o).dot(z)
            })
            .fold(f64::NEG_INFINITY, f64::max);
        let mut low = made[0].clone();
        low.edge = foot(&b, 5.0).edges[0];
        let level = |f: &scx_brep::Face<'_>| {
            f.uses().all(|u| {
                let p = u.start().point();
                p.z.abs() < 1e-9 && p.y < FLAT + 1e-9
            })
        };
        low.face = bare.faces().find(level).unwrap().id();
        let ending = BTreeMap::new();
        let cx = &mut plain.cx(&doc);
        let told = fill_heights(&b, &bare, (&[low], &ending), f, &[], &[], (200.0, true), cx);
        let Heights { fill, sign, .. } = told.unwrap().unwrap();
        assert!(sign > 0.0);
        assert!(
            fill > top && fill < top + 0.01,
            "seam {seam}: {fill}, the rim's top {top}"
        );
    }
}

/// A groove along the round's side whose axis touches the round: its rim turns half way round the groove's
/// axis and back, a whole turn in all, and is no hole's.
#[test]
fn a_rim_that_turns_half_way_and_back_is_no_hole() {
    let (big, r) = (6.0, 10.0);
    let bare = part(big, 5.8);
    let s = FRAC_1_SQRT_2;
    let top = Point3::new(15.0, FLAT + big * s, big * s - big);
    let along = Vec3::new(0.0, s, -s);
    let groove = less(&bare, &tool(top - along * 5.0, along, 0.5, 10.0, (1, 0.4)));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let walk = &mut Walk::new(&mut budget, &stop);
    let wall = groove
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() < 1.0))
        .unwrap();
    let to = Frame::new(top, along, Vec3::X).unwrap();
    let read = bore(
        &groove,
        (wall.id(), wall.surface(), &to),
        &mut Known::default(),
        walk,
    )
    .unwrap();
    // every step counted alike, they make one whole turn
    let across = Vec3::X.cross(along);
    let mut all = 0.0;
    for e in read.ends.keys().filter_map(|&e| groove.edge(e)) {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a collapsed edge");
        };
        let at = |i: u32| {
            let p = curve.point(interval.min() + interval.length() * f64::from(i) / 4096.0) - top;
            fmath::atan2(p.dot(across), p.dot(Vec3::X))
        };
        for i in 0..4096 {
            let step = at(i + 1) - at(i);
            all += (step - TAU * (step / TAU).round()).abs();
        }
    }
    assert!((all - TAU).abs() < 1e-3, "{all}");
    let rim = *read.ends.keys().next().unwrap();
    let (mouth, round) = read.mouth(&groove, rim, walk).unwrap();
    assert_eq!(mouth.len(), read.ends.len());
    assert!(!round);
    assert!(free(&groove, r).0.is_empty());
    // a hole down the round there is one
    let out = Vec3::new(0.0, s, s);
    let drilled = less(&bare, &tool(top - out * 4.0, out, 0.5, 10.0, (1, 0.4)));
    assert_eq!(free(&drilled, r).0.len(), 0, "past the band");
    let near = Point3::new(15.0, 5.0, 0.0);
    let drilled = less(
        &bare,
        &tool(near - Vec3::Z * 6.0, Vec3::Z, 0.5, 20.0, (1, 0.4)),
    );
    assert_eq!(free(&drilled, r).0.len(), 1);
}

/// The search of a stepped hole that is found and comes out in the bottom, and of one read to its end and then
/// told past the band: stopped at each unit and short of each grant, it ends there.
#[test]
fn the_search_ends_where_its_grant_or_a_stop_does() {
    let bare = part(6.0, 5.8);
    let at = |y: f64, z: f64| Point3::new(15.0, y, z);
    let wide = tool(at(5.0, -4.0), Vec3::Z, 0.8, 40.0, (2, 0.2));
    let through = tool(at(5.0, -30.0), Vec3::Z, 0.4, 60.0, (3, 0.4));
    let stepped = less(&less(&bare, &wide), &through);
    let (features, _) = free(&stepped, 10.0);
    assert_eq!(features.len(), 1);
    assert!(features[0].open && features[0].faces.len() > 3);
    at_every_unit(&|w| found(&stepped, 10.0, w).map(drop));
    let past = less(&bare, &tool(at(7.5, -8.0), Vec3::Z, 0.4, 60.0, (3, 0.4)));
    assert!(free(&past, 4.0).0.is_empty());
    at_every_unit(&|w| found(&past, 4.0, w).map(drop));
}

/// A mouth in many pieces is read once, not once for each piece, found or told past the band, and a far mouth in
/// many pieces too. The round about it is held against the wall once, though it is met at every piece, and so is
/// each other piece of the wall; no box is read twice.
#[test]
fn a_mouth_in_many_pieces_is_read_once() {
    let bare = part(6.0, 5.8);
    let work = |n: u32, y: f64, r: f64, holes: usize| {
        let from = Point3::new(15.0, y, -30.0);
        let b = less(&bare, &tool(from, Vec3::Z, 0.8, 60.0, (n, 0.4)));
        let pieces = usize::try_from(n).unwrap();
        assert!(b.edges().count() >= bare.edges().count() + 3 * pieces);
        let (mut budget, stop, mut known) = (Budget::unlimited(), Stop::new(), Known::default());
        let ask = foot(&b, r);
        let asked = ask.edges.iter().copied().collect();
        let walk = &mut Walk::new(&mut budget, &stop);
        let read = holes_by(&b, &[ask], (&asked, &BTreeSet::new()), &mut known, walk).unwrap();
        assert_eq!(read.len(), holes, "{n} pieces");
        assert_eq!(known.pairs, pieces, "{n} pieces");
        assert_eq!(known.boxes.len(), pieces + 1, "{n} pieces");
        budget.used()
    };
    for (y, r, holes) in [(7.2, 4.0, 0), (5.0, 10.0, 1)] {
        let [few, many] = [8, 64].map(|n| work(n, y, r, holes));
        assert!(
            many < 10 * few,
            "{few} units, then {many} for 8 times the pieces"
        );
    }
}

/// Bores beside each other in one round share its box.
#[test]
fn bores_in_one_round_share_its_box() {
    let bare = part(6.0, 5.8);
    let b = (0..6_u32).fold(bare, |b, k| {
        let from = Point3::new(3.0 + 4.0 * f64::from(k), 5.0, -30.0);
        less(&b, &tool(from, Vec3::Z, 0.5, 60.0, (1, 0.4)))
    });
    let (mut budget, stop, mut known) = (Budget::unlimited(), Stop::new(), Known::default());
    let ask = foot(&b, 10.0);
    let asked = ask.edges.iter().copied().collect();
    let walk = &mut Walk::new(&mut budget, &stop);
    let read = holes_by(&b, &[ask], (&asked, &BTreeSet::new()), &mut known, walk).unwrap();
    assert_eq!((read.len(), known.pairs, known.boxes.len()), (6, 6, 7));
}

/// A round one side of which has an image of many poles: they are paid for before its box is asked for, so a
/// short grant and a stop end before that. (Finishing the body has read the round's region in uv already.)
#[test]
fn a_long_outline_is_paid_for_before_its_box_is_read() {
    const SPANS: u32 = 20_000;
    let bare = part(6.0, 5.8);
    let round = bare
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let mut draft = bare.into_draft();
    let face = draft.face_mut(round).unwrap();
    let straight = |u: &&mut scx_brep::EdgeUse| {
        matches!(
            u.geom,
            UseGeom::Pcurve {
                curve: Curve2::Line(_),
                ..
            }
        )
    };
    let side = face.loops[0].uses.iter_mut().find(straight).unwrap();
    let UseGeom::Pcurve { curve, interval } = &mut side.geom else {
        unreachable!()
    };
    let at = |k: u32| interval.evaluate(f64::from(k) / f64::from(SPANS));
    let mut knots = vec![interval.min()];
    knots.extend((0..=SPANS).map(at));
    knots.push(interval.max());
    let poles = (0..=SPANS)
        .map(|k| curve.point(at(k)))
        .map(|p| [p.x, p.y])
        .collect();
    let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
    let line = scx_nurbs::NurbsCurve::new(knots, poles, None).unwrap();
    *curve = Curve2::Nurbs(std::sync::Arc::new(line));
    let b = draft.finish(&Document::default()).unwrap().0;
    let read = |budget: &mut Budget, stop: &Stop| {
        let mut known = Known::default();
        let got = known.boxed(&b, round, &mut Walk::new(budget, stop));
        (got, known.boxes.len())
    };
    let stop = Stop::new();
    for grant in [0, 4, 1000, u64::from(SPANS) / 4] {
        let got = read(&mut Budget::new(grant), &stop);
        assert!(
            matches!(got, (Err(InsertError::Exhausted(_)), 0)),
            "{grant}"
        );
    }
    let stopped = Stop::new();
    stopped.set();
    let got = read(&mut Budget::unlimited(), &stopped);
    assert!(matches!(got, (Err(InsertError::Stopped), 0)));
    let mut ample = Budget::unlimited();
    let got = read(&mut ample, &stop);
    assert!(matches!(got, (Ok(Some(_)), 1)));
    assert!(ample.used() > u64::from(SPANS) / 4);
}

/// The asked edge, or the far edge of its face, on a curve of many poles in line but for the last inner one: the
/// miss is paid for up to there, and ends where the grant or a stop does.
#[test]
fn an_edge_almost_a_line_is_paid_for_to_its_last_pole() {
    use super::super::at_end::tests::redrawn;
    let bare = part(6.0, 5.8);
    let from = Point3::new(15.0, 5.0, -6.0);
    let b = less(&bare, &tool(from, Vec3::Z, 0.5, 20.0, (1, 0.4)));
    let zone = b.resolution().zone().mm();
    let on = |p: Point3| (p.y - FLAT).abs() < 1e-9 && p.z.abs() < 1e-9;
    let far = b
        .edges()
        .find(|e| on(e.start().point()) && on(e.end().point()));
    let lines = [foot(&b, 10.0).edges[0], far.unwrap().id()];
    assert_eq!(free(&b, 10.0).0.len(), 1);
    for edge in lines {
        let b = redrawn(&b, edge, 1600, 1.5 * zone);
        let work = at_every_unit(&|w| found(&b, 10.0, w).map(drop));
        assert!(work >= 100, "{work}");
        assert!(free(&b, 10.0).0.is_empty());
    }
}
