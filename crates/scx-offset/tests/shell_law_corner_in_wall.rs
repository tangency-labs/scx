// Written for solidcorex. Apache-2.0.
//! Row `PF12092`, issue 2994: the shell of a part with a round whose radius changes its slope
//! within, on or beside the end wall. Every volume is by hand: the balls of the law's radius, less
//! the wall in a convex edge and more by it in a concave one, cover the hollow's round, and the
//! section they leave open is integrated from wall to wall, apart from the code tested.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::{Arc, Mutex};

use scx_blend::{BlendAsk, EdgeLaw, Size};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, Event, NoTrace, Proofs, Scratch, Settings, Trace};
use scx_brep::{Brep, Document, Entity, FaceId, Origin};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc_b12::{
    all_faces, at, block, counts, cylinder, edge_at, extrude_in, extrude_xy, face_at, fillet,
    frame, mm, plane, polygon, shelled, solid_shells, sound, sphere, torus, union, vol, with_cx,
};

const PEAK: [f64; 3] = [3.0, 3.5, 3.0];
const DIP: [f64; 3] = [3.5, 3.0, 3.5];
/// The face left open, at a point of it.
const OPEN: [f64; 3] = [25.0, 15.0, 0.0];
/// The block's shell with no round: 50 x 30 x 20 less 47 x 27 x 18.5.
const SHARP: f64 = 6523.5;

/// `b` with the edge through `(x, 15, z)`, 30 long, rounded by `radii` at y = 0, `at` and 30,
/// evenly between them.
fn rounded(b: &Brep, xz: [f64; 2], at: f64, radii: [f64; 3]) -> Brep {
    rounded_by(b, xz, &[at], &radii)
}

/// [`rounded`] with a corner of the law at each of `at`.
fn rounded_by(b: &Brep, [x, z]: [f64; 2], at: &[f64], radii: &[f64]) -> Brep {
    let e = edge_at(b, [x, 15.0, z]);
    let [a, o] = {
        let e = b.edge(e).unwrap();
        [e.start(), e.end()].map(|v| (v.point().y, v.id()))
    };
    let from = if a.0 < o.0 { a.1 } else { o.1 };
    let mut knots = vec![0.0, 0.0];
    knots.extend(at.iter().map(|y| y / 30.0));
    knots.extend([1.0, 1.0]);
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::RollingBall,
        1,
        &knots,
        &radii.iter().copied().map(mm).collect::<Vec<_>>(),
        from,
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::law(law),
        section: Section::Circle,
    };
    with_cx(|cx| scx_blend::blend(b, &[ask], cx))
        .unwrap()
        .done
        .body
}

fn plain() -> Brep {
    block([0.0; 3], [50.0, 30.0, 20.0])
}

fn part(at: f64, radii: [f64; 3]) -> Brep {
    rounded(&plain(), [0.0, 20.0], at, radii)
}

fn is(case: &str, b: &Brep, want: f64) {
    sound(case, b);
    let got = vol(b);
    assert!(
        (got - want).abs() < 2e-7,
        "{case}: {got:.9}, by hand {want}"
    );
}

/// The change of slope short of the inner wall, on it, within the resolution of it, where the
/// corner's curve crosses it, and past it, at the far end and at the near one.
#[test]
fn a_round_that_changes_its_slope_in_the_end_wall_is_shelled() {
    for (radii, at, want, n) in [
        // the issue's three
        (PEAK, 15.0, 6_473.735_440_0, [15, 36, 24]),
        (PEAK, 29.1, 6_473.591_016_5, [14, 33, 22]),
        (PEAK, 29.7, 6_473.928_922_1, [14, 33, 22]),
        (PEAK, 0.9, 6_473.591_016_5, [14, 33, 22]),
        (PEAK, 28.4, 6_473.622_794_3, [15, 36, 24]),
        // the inner wall, and the resolution beside it
        (PEAK, 28.499_98, 6_473.614_961_9, [15, 36, 24]),
        (PEAK, 28.499_99, 6_473.614_961_1, [15, 36, 24]),
        (PEAK, 28.5, 6_473.614_960_3, [15, 34, 22]),
        (PEAK, 28.500_01, 6_473.614_959_5, [15, 34, 22]),
        (PEAK, 28.500_02, 6_473.614_958_6, [15, 36, 24]),
        (PEAK, 1.5, 6_473.614_960_3, [15, 34, 22]),
        // a lens of the last piece in the middle of the round's width
        (PEAK, 28.55, 6_473.610_725_1, [15, 36, 24]),
        (PEAK, 28.6, 6_473.606_313_8, [15, 36, 24]),
        (PEAK, 28.7, 6_473.597_870_8, [14, 33, 22]),
        (DIP, 15.0, 6_472.721_803_1, [17, 38, 24]),
        (DIP, 28.4, 6_473.043_628_9, [18, 41, 26]),
        (DIP, 28.499_98, 6_473.066_557_8, [18, 41, 26]),
        (DIP, 28.5, 6_473.066_562_5, [16, 35, 22]),
        (DIP, 1.5, 6_473.066_562_5, [16, 35, 22]),
        (DIP, 28.505, 6_473.067_732_3, [16, 37, 24]),
        (DIP, 28.55, 6_473.078_296_8, [15, 34, 22]),
        (DIP, 29.1, 6_473.209_835_1, [15, 34, 22]),
        (DIP, 0.9, 6_473.209_835_1, [15, 34, 22]),
        // one piece a cylinder
        ([3.0, 3.0, 3.5], 28.49, 6_478.191_400_3, [18, 41, 26]),
        ([3.0, 3.0, 3.5], 28.5, 6_478.195_353_8, [15, 34, 22]),
        ([3.0, 3.0, 3.5], 0.9, 6_473.366_788_7, [15, 34, 22]),
        ([3.0, 3.0, 2.5], 28.6, 6_479.117_259_3, [15, 36, 24]),
        ([3.0, 3.0, 2.5], 29.7, 6_479.132_181_6, [14, 33, 22]),
    ] {
        let case = format!("{radii:?} at {at}");
        let made =
            shelled(&part(at, radii), &[OPEN], 1.5).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        is(&case, &made, want);
        assert_eq!(counts(&made), n, "{case}");
    }
}

/// A corner in each end wall, and two in one: the hollow has the constant radius between them alone.
#[test]
fn every_piece_past_an_end_comes_off() {
    let corner = (1.0 - core::f64::consts::FRAC_PI_4) * 2.0 * 2.0;
    let hollow = 27.0 * (47.0 * 18.5 - corner);
    for (at, radii) in [
        (vec![0.9, 29.1], vec![3.0, 3.5, 3.5, 3.0]),
        (vec![0.9, 28.75, 29.5], vec![3.0, 3.5, 3.5, 3.4, 3.3]),
        (vec![0.5, 1.25, 29.1], vec![3.3, 3.4, 3.5, 3.5, 3.0]),
    ] {
        let case = format!("{radii:?} at {at:?}");
        let b = rounded_by(&plain(), [0.0, 20.0], &at, &radii);
        let made = shelled(&b, &[OPEN], 1.5).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        is(&case, &made, vol(&b) - hollow);
        assert_eq!(counts(&made)[0], 13 + at.len(), "{case}");
    }
}

/// The round in a concave edge: its ball grows by the wall in the hollow.
#[test]
fn a_concave_round_that_changes_its_slope_in_the_end_wall_is_shelled() {
    // 50 x 20 with 20 x 20 on it, over y from 0 to 30; the plane's axes are z and x
    let profile = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 20.0],
        [20.0, 20.0],
        [20.0, 50.0],
        [0.0, 50.0],
    ];
    let along = frame([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let step = extrude_in(&along, polygon(&profile), Vec::new(), 0.0, 30.0);
    for (radii, at, want) in [
        (PEAK, 15.0, 9_279.449_266_2),
        (PEAK, 28.5, 9_279.974_910_4),
        (PEAK, 28.4, 9_279.946_727_8),
        (PEAK, 28.55, 9_279.989_827_5),
        (PEAK, 28.7, 9_280.037_721_5),
        (PEAK, 29.1, 9_280.163_339_9),
        (PEAK, 0.9, 9_280.163_339_9),
        (DIP, 15.0, 9_282.200_486_8),
        (DIP, 28.4, 9_281.469_492_1),
        (DIP, 28.5, 9_281.414_431_6),
        (DIP, 28.7, 9_281.303_134_5),
        (DIP, 29.1, 9_281.082_079_8),
    ] {
        let case = format!("concave {radii:?} at {at}");
        let b = rounded(&step, [20.0, 20.0], at, radii);
        let made = shelled(&b, &[OPEN], 1.5).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        is(&case, &made, want);
    }
}

/// Two rounds that end on one wall, each with its corner elsewhere: what each takes adds up.
#[test]
fn two_rounds_change_their_slope_in_one_end_wall() {
    let at = [
        (28.4, 6_473.622_794_3),
        (28.55, 6_473.610_725_1),
        (29.1, 6_473.591_016_5),
    ];
    for (i, &(a, va)) in at.iter().enumerate() {
        for &(b, vb) in &at[i..] {
            let case = format!("{a} and {b}");
            let part = rounded(&part(a, PEAK), [50.0, 20.0], b, PEAK);
            let made = shelled(&part, &[OPEN], 1.5).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            is(&case, &made, va + vb - SHARP);
        }
    }
}

/// Every face moved in at once: the shell's hollow, its floor moved as well.
#[test]
fn a_solid_offset_inward_takes_the_same_way() {
    for (at, hollow_at) in [(28.55, 6_473.610_725_1), (29.1, 6_473.591_016_5)] {
        let b = part(at, PEAK);
        let asks: Vec<_> = all_faces(&b).into_iter().map(|f| (f, mm(-1.5))).collect();
        let made = with_cx(|cx| scx_offset::offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
        is(
            "offset",
            &made.body,
            vol(&b) - hollow_at - 47.0 * 27.0 * 1.5,
        );
    }
}

/// A part that goes on past the round's end beside it: the pieces past the moved end come off as
/// they do on the block.
#[test]
fn an_end_that_is_not_the_parts_farthest_is_passed_too() {
    let plan = [
        [0.0, 0.0],
        [60.0, 0.0],
        [60.0, 40.0],
        [50.0, 40.0],
        [50.0, 30.0],
        [0.0, 30.0],
    ];
    let b = rounded(
        &extrude_xy(polygon(&plan), 0.0, 20.0),
        [0.0, 20.0],
        29.1,
        PEAK,
    );
    let made = shelled(&b, &[OPEN], 1.5).unwrap();
    // 10 x 40 x 20 more of the part; its hollow is 10 longer, and 7 wide over the last 10 of y
    is(
        "beside",
        &made,
        6_473.591_016_5 + 8000.0 - (10.0 * 27.0 + 7.0 * 10.0) * 18.5,
    );
}

/// The end wall split into two faces on one plane, away from the round.
#[test]
fn a_split_end_wall_is_passed_as_one() {
    for (at, want) in [
        (15.0, 6_473.735_440_0),
        (28.55, 6_473.610_725_1),
        (29.1, 6_473.591_016_5),
    ] {
        let b = part(at, PEAK);
        let end = face_at(&b, [30.0, 30.0, 10.0]);
        let cut = plane([25.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        let b = with_cx(|cx| split_faces(&b, &[end], &[Tool::Surface(&cut)], cx))
            .unwrap()
            .body;
        assert_eq!(counts(&b)[0], 9);
        let made = shelled(&b, &[OPEN], 1.5).unwrap_or_else(|e| panic!("{at}: {e:?}"));
        is(&format!("split at {at}"), &made, want);
    }
}

/// Turned and far from the origin, and mirrored, with proofs and at samples; and the end's moved face is told
/// as it is where no corner comes near.
#[test]
fn the_shell_turned_far_off_or_mirrored_is_the_same() {
    let doc = Document::default();
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.83).unwrap();
    let away = Affine::translation(Vec3::new(700.0, -300.0, 900.0));
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::new(0.0, 1.0, 1.0)).unwrap();
    let inner = |b: &Brep, end: FaceId, open: FaceId, proofs| {
        let (set, stop) = (Settings::new().with_proofs(proofs), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
        let made = shell(b, &[open], mm(-1.5), Join::Extend, &mut cx).unwrap();
        let Surface::Plane(p) = b.face(end).unwrap().surface() else {
            panic!("the end is flat");
        };
        let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
        let off = |f: scx_brep::Face<'_>| match f.surface() {
            Surface::Plane(q) if q.frame().z().as_vec().cross(n).length() < 1e-9 => {
                Some((q.frame().origin() - o).dot(n).abs())
            }
            _ => None,
        };
        let walls: Vec<FaceId> = (made.body.faces())
            .filter(|&f| off(f).is_some_and(|d| (d - 1.5).abs() < 1e-9))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(walls.len(), 1);
        let told = (made.changes.faces.origins(walls[0]))
            .is_some_and(|o| o.contains(Origin::Offset(Entity::Face(end))));
        (made.body, told)
    };
    for (at, want) in [
        (15.0, 6_473.735_440_0),
        (28.5, 6_473.614_960_3),
        (28.55, 6_473.610_725_1),
        (29.1, 6_473.591_016_5),
    ] {
        let b = part(at, PEAK);
        let (end, open) = (face_at(&b, [25.0, 30.0, 10.0]), face_at(&b, OPEN));
        let by = |maps: &[Affine]| {
            let mut draft = b.edit();
            for map in maps {
                draft.transform(map, &doc).unwrap();
            }
            draft.finish(&doc).unwrap().0
        };
        let (moved, mirrored) = (by(&[turn, away]), by(&[mirror]));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (b, of) in [(&b, "as made"), (&moved, "turned"), (&mirrored, "mirrored")] {
                let case = format!("{at} {proofs:?} {of}");
                let (made, told) = inner(b, end, open, proofs);
                is(&case, &made, want);
                assert!(told, "{case}: the end's moved face is not told as its own");
            }
        }
    }
}

/// On a budget too short the work is said to have run out, whether the piece comes off or the
/// hollow is cut; and a stop set stops it.
#[test]
fn a_short_budget_and_a_stop_are_told_as_such() {
    let doc = Document::default();
    for (at, want) in [(28.55, 6_473.610_725_1), (29.1, 6_473.591_016_5)] {
        let b = part(at, PEAK);
        let open = face_at(&b, OPEN);
        let run = |limit: Option<u64>, stop: &Stop| -> Result<Brep, OffsetError> {
            let set = Settings::new();
            let set = limit.map_or(set, |l| set.with_budget(l));
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &set, &mut scratch, stop, &NoTrace);
            shell(&b, &[open], mm(-1.5), Join::Extend, &mut cx).map(|d| d.body)
        };
        let stop = Stop::new();
        let (mut limit, mut short) = (1, 0);
        let made = loop {
            match run(Some(limit), &stop) {
                Ok(made) => break made,
                Err(e) if e.kind() == ErrorKind::Exhausted => short += 1,
                Err(e) => panic!("{at} on {limit}: {e:?}"),
            }
            limit += limit / 6 + 1;
        };
        assert!(short > 9, "{at}: {short}");
        is("on a budget", &made, want);
        stop.set();
        assert_eq!(run(None, &stop).unwrap_err().kind(), ErrorKind::Cancelled);
    }
}

/// Other walls: the corner's curve touching the inner wall, on it in part, and past it.
#[test]
fn walls_of_other_thickness_are_right() {
    for (at, wall, want) in [
        (28.55, 0.4, 1_825.008_880_9),
        (28.55, 2.9, 11_641.918_694_3),
        (29.1, 0.89, 3_961.852_935_0),
        (29.1, 0.9, 4_004.344_290_0),
        (29.1, 1.0, 4_426.824_793_7),
        (29.1, 1.2, 5_258.586_933_1),
        (29.1, 2.99, 11_946.829_026_6),
    ] {
        let made = shelled(&part(at, PEAK), &[OPEN], wall).unwrap();
        is(&format!("wall {wall} at {at}"), &made, want);
    }
}

/// The round's pieces as spline copies of their cones.
#[test]
fn spline_copies_of_the_rounds_pieces_are_shelled_the_same() {
    for (at, want) in [(28.55, 6_473.610_725_1), (29.1, 6_473.591_016_5)] {
        let b = part(at, PEAK);
        let mut draft = b.clone().into_draft();
        let mut copied = 0;
        for f in b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cone(_)))
        {
            let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
            copied += 1;
        }
        assert_eq!(copied, 2);
        let copy = draft.finish(&Document::default()).unwrap().0;
        is("copy", &shelled(&copy, &[OPEN], 1.5).unwrap(), want);
    }
}

/// `a` with `b`, apart from it, as one body of two solids.
fn beside(a: &Brep, b: &Brep) -> Brep {
    let mut draft = a.edit();
    draft.append(b).unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// Every face of `b` moved in by the wall.
fn inset(b: &Brep) -> Result<Brep, OffsetError> {
    let asks: Vec<_> = all_faces(b).into_iter().map(|f| (f, mm(-1.5))).collect();
    with_cx(|cx| scx_offset::offset_faces(b, &asks, Join::Extend, cx)).map(|d| d.body)
}

/// A block whose round has a dip at its middle, turned so that the ball of the dip looks along +y,
/// its highest place at `(150, 30 + g, 0)` within the ball's face.
fn dip_looking_up(radii: [f64; 3], g: f64) -> Brep {
    let doc = Document::default();
    let c = radii[1];
    let turn = Affine::rotation(
        Point3::ORIGIN,
        Vec3::new(-1.0, 0.0, 1.0).cross(Vec3::Y),
        core::f64::consts::FRAC_PI_2,
    )
    .unwrap();
    let mut draft = part(15.0, radii).edit();
    draft.transform(&turn, &doc).unwrap();
    let centre = turn.apply(Point3::new(c, 15.0, 20.0 - c));
    let to = Point3::new(150.0, 30.0 + g - c, 0.0);
    draft
        .transform(&Affine::translation(to - centre), &doc)
        .unwrap();
    draft.finish(&doc).unwrap().0
}

/// `made` is refused by name: no body, and no fault of ours told as one.
fn refused(case: &str, made: Result<Brep, OffsetError>) {
    match made {
        Ok(b) => panic!("{case}: built, {:.9}", vol(&b)),
        Err(e) => assert!(
            matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
            "{case}: {e:?}"
        ),
    }
}

/// The hollow's cut lies across the whole body: another round's ball that goes past the end, far from it or
/// on the same solid, is not cut. Short of the end, or touching its plane, both are made.
#[test]
fn a_ball_past_the_end_elsewhere_is_not_cut() {
    let a = part(28.55, PEAK);
    for radii in [[9.0, 3.0, 9.0], [6.0, 3.0, 6.0]] {
        for g in [-0.01, 0.0, 5e-6, 0.002, 0.005, 0.015, 0.035] {
            let b = dip_looking_up(radii, g);
            let want = vol(&inset(&a).unwrap()) + vol(&inset(&b).unwrap());
            for (how, both) in [("first", beside(&a, &b)), ("last", beside(&b, &a))] {
                let case = format!("{radii:?} {g} {how}");
                if g > 0.0 {
                    refused(&case, inset(&both));
                } else {
                    is(&case, &inset(&both).unwrap(), want);
                }
            }
        }
    }
}

/// The same two joined by a bar. With the change of slope at 15 no end is cut, so the volume wanted is that
/// one's, and what the change at 28.55 takes off the block alone.
#[test]
fn a_ball_past_the_end_of_the_same_solid_is_not_cut() {
    let joined = |at: f64, g: f64| {
        let bar = block([40.0, 12.0, 2.0], [110.0, 6.0, 6.0]);
        let b = union(
            &union(&part(at, PEAK), &bar),
            &dip_looking_up([9.0, 3.0, 9.0], g),
        );
        assert_eq!(solid_shells(&b), 1);
        inset(&b)
    };
    let less = vol(&inset(&part(28.55, PEAK)).unwrap()) - vol(&inset(&part(15.0, PEAK)).unwrap());
    for g in [-0.01, 0.0, 0.002, 0.005, 0.015, 0.035] {
        let (case, far, near) = (format!("joined {g}"), joined(15.0, g), joined(28.55, g));
        let want = vol(&far.unwrap()) + less;
        if g > 0.0 {
            refused(&case, near);
        } else {
            is(&case, &near.unwrap(), want);
        }
    }
}

/// Every other kind of face past the end, its highest place inside it, on an edge or at a tip.
#[test]
fn no_kind_of_face_past_the_end_is_cut() {
    let doc = Document::default();
    // the part with its z axis turned to y
    let up = |b: &Brep, to: [f64; 3]| {
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::X, -core::f64::consts::FRAC_PI_2);
        let mut draft = b.edit();
        draft.transform(&turn.unwrap(), &doc).unwrap();
        let by = Affine::translation(Vec3::new(to[0], to[1], to[2]));
        draft.transform(&by, &doc).unwrap();
        draft.finish(&doc).unwrap().0
    };
    let net = |b: &Brep| {
        let mut draft = b.clone().into_draft();
        for f in b
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        {
            let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
        }
        draft.finish(&doc).unwrap().0
    };
    let cone = with_cx(|cx| {
        scx_make::cone(&at([0.0; 3]), [mm(6.0), mm(0.0)], mm(20.0), cx)
            .unwrap()
            .body
    });
    let a = part(28.55, PEAK);
    let alone = vol(&inset(&a).unwrap());
    for g in [-0.01, 0.0, 5e-6, 0.005] {
        let y = 30.0 + g;
        let low = [150.0, y - 20.0, 0.0];
        let ball = sphere([150.0, y - 6.0, 0.0], 6.0);
        let lying = cylinder([150.0, y - 6.0, 0.0], [0.0, 0.0, 1.0], 6.0, 20.0);
        let (cube, can) = (block(low, [20.0; 3]), |r| {
            cylinder(low, [0.0, 1.0, 0.0], r, 20.0)
        });
        for (what, b) in [
            ("net ball", net(&ball)),
            ("net cylinder", net(&lying)),
            ("ball", ball),
            (
                "ball, its pole up",
                up(&sphere([0.0; 3], 6.0), [150.0, y - 6.0, 0.0]),
            ),
            ("cylinder", lying),
            ("cylinder up", can(6.0)),
            ("ring", torus([150.0, y - 13.0, 0.0], 10.0, 3.0)),
            (
                "ring, its axis up",
                up(&torus([0.0; 3], 10.0, 3.0), [150.0, y - 3.0, 0.0]),
            ),
            ("rounded block", fillet(&cube, &[[160.0, y, 20.0]], 4.0)),
            ("rounded can", fillet(&can(8.0), &[[158.0, y, 0.0]], 3.0)),
            ("block", cube),
            ("cone, its tip up", up(&cone, low)),
        ] {
            let want = alone + vol(&inset(&b).unwrap());
            for (how, both) in [("first", beside(&a, &b)), ("last", beside(&b, &a))] {
                let case = format!("{what} {g} {how}");
                if g > 0.0 {
                    refused(&case, inset(&both));
                } else {
                    is(&case, &inset(&both).unwrap(), want);
                }
            }
        }
    }
}

/// A part by where its round changes its slope.
type Made<'a> = &'a dyn Fn(f64) -> Brep;

/// A face left open is not moved, so the hollow reaches it: where it looks along the end's normal past the
/// moved end, the hollow there is not cut.
#[test]
fn an_opening_past_the_moved_end_is_not_cut() {
    let split = |at: f64| {
        let b = part(at, PEAK);
        let end = face_at(&b, [30.0, 30.0, 10.0]);
        let cut = plane([25.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        with_cx(|cx| split_faces(&b, &[end], &[Tool::Surface(&cut)], cx))
            .unwrap()
            .body
    };
    // a second prong beside the first, as long as `y`
    let prongs = |at: f64, y: f64| {
        let plan = [
            [0.0, 0.0],
            [80.0, 0.0],
            [80.0, y],
            [60.0, y],
            [60.0, 10.0],
            [50.0, 10.0],
            [50.0, 30.0],
            [0.0, 30.0],
        ];
        let b = extrude_xy(polygon(&plan), 0.0, 20.0);
        rounded(&b, [0.0, 20.0], at, PEAK)
    };
    let rows: [(&str, Made<'_>, Vec<[f64; 3]>, bool); 7] = [
        ("half the end", &split, vec![[40.0, 30.0, 10.0]], false),
        (
            "a prong as long",
            &|at| prongs(at, 30.0),
            vec![[70.0, 30.0, 10.0]],
            false,
        ),
        (
            "a prong past the moved end",
            &|at| prongs(at, 28.55),
            vec![[70.0, 28.55, 10.0]],
            false,
        ),
        (
            "a prong short of it",
            &|at| prongs(at, 28.45),
            vec![[70.0, 28.45, 10.0]],
            true,
        ),
        ("the floor", &|at| part(at, PEAK), vec![OPEN], true),
        (
            "a side",
            &|at| part(at, PEAK),
            vec![[50.0, 15.0, 10.0]],
            true,
        ),
        ("none", &|at| part(at, PEAK), Vec::new(), true),
    ];
    for (case, make, open, built) in rows {
        let far = shelled(&make(15.0), &open, 1.5).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        let near = shelled(&make(28.55), &open, 1.5);
        if built {
            let want = vol(&far) + 6_473.610_725_1 - 6_473.735_440_0;
            is(case, &near.unwrap(), want);
        } else {
            refused(case, near);
        }
    }
}

/// Both sides of the resolution about the moved end, on both sides of it. Just past it, from 1.00001e-5 to
/// 1.01e-5, two of the four laws give the Boolean a strip it loses: an error, and no other body.
#[test]
fn both_sides_of_the_resolution_are_right() {
    for (radii, on, slope, lost) in [
        (PEAK, 6_473.614_960_3, -0.0825, true),
        (DIP, 6_473.066_562_5, 0.2339, false),
        ([3.0, 3.0, 3.5], 6_478.195_353_8, 0.3955, false),
        ([3.0, 3.0, 2.5], 6_479.140_343_5, -0.2271, true),
    ] {
        for off in [
            -2e-5,
            -1.000_01e-5,
            -1e-5,
            -0.999_99e-5,
            -5e-6,
            -1e-10,
            1e-10,
            5e-6,
            0.999_99e-5,
            1e-5,
            1.000_01e-5,
            1.0001e-5,
            1.001e-5,
            1.01e-5,
            1.1e-5,
            1.2e-5,
            1.5e-5,
            2e-5,
            3e-5,
        ] {
            let case = format!("{radii:?} off by {off:e}");
            match shelled(&part(28.5 + off, radii), &[OPEN], 1.5) {
                Ok(b) => is(&case, &b, on + slope * off),
                Err(e) => assert!(lost && off > 1e-5 && off < 1.1e-5, "{case}: {e:?}"),
            }
        }
    }
}

/// Sets the stop at the phase of this number, and keeps the names of those come to.
struct StopAt<'a>(&'a Stop, usize, Mutex<Vec<&'static str>>);

impl Trace for StopAt<'_> {
    fn event(&self, event: Event) {
        if let Event::Phase(name) = event {
            let mut seen = self.2.lock().unwrap();
            if seen.len() == self.1 {
                self.0.set();
            }
            seen.push(name);
        }
    }
}

/// What a shell tells is what it was charged and what it needs, a unit less is a spent budget, and a stop
/// in the middle, at each phase it tells, is a stop.
#[test]
fn the_look_and_the_cut_are_on_the_balance() {
    let doc = Document::default();
    let both = |near: f64| rounded_by(&plain(), [0.0, 20.0], &[near, 28.55], &[3.0, 3.5, 3.5, 3.0]);
    for (at, b, cuts) in [
        ("15", part(15.0, PEAK), 0),
        ("28.4", part(28.4, PEAK), 0),
        ("28.55", part(28.55, PEAK), 1),
        ("29.1", part(29.1, PEAK), 0),
        ("1.45 and 28.55", both(1.45), 2),
        ("0.9 and 28.55", both(0.9), 1),
    ] {
        let open = face_at(&b, OPEN);
        let run = |limit: Option<u64>, stop: &Stop, trace: &dyn Trace| {
            let set = Settings::new();
            let set = limit.map_or(set, |l| set.with_budget(l));
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &set, &mut scratch, stop, trace);
            let made = shell(&b, &[open], mm(-1.5), Join::Extend, &mut cx);
            let made = made.map(|d| d.report.work).map_err(|e| e.kind());
            (made, scratch.charged(), scratch.unreported())
        };
        let go = Stop::new();
        let all = StopAt(&go, usize::MAX, Mutex::default());
        let (told, charged, lost) = run(None, &go, &all);
        let told = told.unwrap();
        assert_eq!((charged, lost), (told, 0), "{at}");
        assert_eq!(run(Some(told), &go, &NoTrace).0, Ok(told), "{at}");
        for short in [1, 2, 8, told / 2] {
            let made = run(Some(told - short), &go, &NoTrace).0;
            assert_eq!(made, Err(ErrorKind::Exhausted), "{at}: {short} short");
        }
        let phases = all.2.into_inner().unwrap();
        let made = phases
            .iter()
            .filter(|p| **p == "offset: the cut at a moved end");
        assert_eq!(made.count(), cuts, "{at}");
        for (i, name) in phases.iter().enumerate() {
            let stop = Stop::new();
            let made = run(None, &stop, &StopAt(&stop, i, Mutex::default())).0;
            assert_eq!(made, Err(ErrorKind::Cancelled), "{at}: at {name}");
        }
    }
}

/// The shell of `b` with the walls at `ends` along y open.
fn opened(b: &Brep, ends: &[f64]) -> Result<Brep, OffsetError> {
    let open: Vec<_> = ends.iter().map(|&y| [25.0, y, 10.0]).collect();
    shelled(b, &open, 1.5)
}

/// A radius that grows and then stays, and one that grows, stays and falls: the two curves the cone and
/// the cylinder meet in both run through the corner's ends, and the edge keeps to its own. With the
/// floor open, all closed, and with the walls at the round's ends open, one or both.
#[test]
fn a_round_that_grows_to_an_even_radius_is_shelled() {
    for (at, radii, floor, hollow) in [
        (
            vec![15.0],
            vec![3.0, 3.5, 3.5],
            6_470.773_139_8,
            21_552.238_221_7,
        ),
        (
            vec![15.0],
            vec![3.5, 3.5, 3.0],
            6_470.773_139_8,
            21_552.238_221_7,
        ),
        (
            vec![10.0, 20.0],
            vec![3.0, 3.5, 3.5, 3.0],
            6_472.110_698_1,
            0.0,
        ),
    ] {
        let case = format!("{radii:?} at {at:?}");
        let b = rounded_by(&plain(), [0.0, 20.0], &at, &radii);
        is(&case, &shelled(&b, &[OPEN], 1.5).unwrap(), floor);
        if hollow > 0.0 {
            is(&case, &inset(&b).unwrap(), hollow);
        }
    }
    for (at, radii, ends, want) in [
        (vec![15.0], vec![3.0, 3.5, 3.5], vec![0.0], 7_176.521_557_6),
        (
            vec![10.0],
            vec![3.0, 3.5, 3.5],
            vec![0.0, 30.0],
            5_978.508_843_7,
        ),
        (
            vec![20.0],
            vec![3.0, 3.5, 3.5],
            vec![0.0, 30.0],
            5_980.111_711_4,
        ),
        (
            vec![10.0, 20.0],
            vec![3.0, 3.5, 3.5, 3.0],
            vec![0.0, 30.0],
            5_980.131_642_0,
        ),
        (
            vec![10.0, 20.0],
            vec![3.0, 3.5, 3.49, 3.0],
            vec![0.0, 30.0],
            5_980.195_476_7,
        ),
    ] {
        let case = format!("{radii:?} at {at:?}, open at {ends:?}");
        let b = rounded_by(&plain(), [0.0, 20.0], &at, &radii);
        is(&case, &opened(&b, &ends).unwrap(), want);
    }
}

/// One round that changes its slope in both end walls: the hollow is cut at both, or a piece comes off at
/// one and it is cut at the other. Shelled, and every face moved in.
#[test]
fn a_round_is_cut_at_both_its_ends() {
    for (near, r, s, floor, hollow) in [
        (1.45, 3.1, 3.1, 6_476.663_606_6, 21_558.166_721_1),
        (1.45, 3.25, 3.25, 6_473.796_509_4, 21_555.255_116_9),
        (1.45, 3.3, 3.3, 6_472.849_612_4, 21_554.226_679_8),
        (1.45, 3.4, 3.4, 6_470.970_130_6, 21_552.083_136_4),
        (1.45, 3.5, 3.5, 6_469.110_615_2, 21_549.824_312_0),
        (1.45, 3.6, 3.6, 6_467.271_763_6, 21_547.450_616_4),
        (1.45, 3.7, 3.7, 6_465.453_887_1, 21_544.962_540_4),
        (1.45, 3.5, 3.49, 6_469.203_132_0, 21_549.939_939_4),
        (1.45, 3.5, 3.51, 6_469.018_205_4, 21_549.708_306_0),
        (1.45, 3.5, 3.500_001, 6_469.110_606_0, 21_549.824_300_4),
        (0.9, 3.5, 3.5, 6_469.000_360_7, 21_549.823_656_8),
    ] {
        let case = format!("3, {r}, {s}, 3 at {near} and 28.55");
        let b = rounded_by(&plain(), [0.0, 20.0], &[near, 28.55], &[3.0, r, s, 3.0]);
        is(&case, &shelled(&b, &[OPEN], 1.5).unwrap(), floor);
        is(&case, &inset(&b).unwrap(), hollow);
        // and the other way along
        let b = rounded_by(
            &plain(),
            [0.0, 20.0],
            &[1.45, 30.0 - near],
            &[3.0, s, r, 3.0],
        );
        is(&case, &shelled(&b, &[OPEN], 1.5).unwrap(), floor);
    }
}

/// Two rounds, each with its change in the other end wall: one cut at each end.
#[test]
fn two_rounds_are_cut_at_an_end_each() {
    let part = rounded(&part(28.55, PEAK), [50.0, 20.0], 1.45, PEAK);
    let want = 2.0 * 6_473.610_725_1 - SHARP;
    is("shelled", &shelled(&part, &[OPEN], 1.5).unwrap(), want);
    let hollow = vol(&part) - want - 47.0 * 27.0 * 1.5;
    is("moved in", &inset(&part).unwrap(), hollow);
}

/// The same parts with every piece of the round as a spline copy, turned and far off, and mirrored, with
/// proofs and at samples.
#[test]
fn an_even_radius_is_shelled_on_copies_turned_and_mirrored() {
    let doc = Document::default();
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.83).unwrap();
    let away = Affine::translation(Vec3::new(700.0, -300.0, 900.0));
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::new(0.0, 1.0, 1.0)).unwrap();
    for (at, radii, want) in [
        (vec![15.0], vec![3.0, 3.5, 3.5], 6_470.773_139_8),
        (vec![1.45, 28.55], vec![3.0, 3.5, 3.5, 3.0], 6_469.110_615_2),
        (vec![0.9, 28.55], vec![3.0, 3.5, 3.5, 3.0], 6_469.000_360_7),
    ] {
        let b = rounded_by(&plain(), [0.0, 20.0], &at, &radii);
        let open = face_at(&b, OPEN);
        let mut draft = b.clone().into_draft();
        let mut copied = 0;
        for f in b.faces() {
            if matches!(f.surface(), Surface::Cone(_) | Surface::Cylinder(_)) {
                let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
                draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
                copied += 1;
            }
        }
        assert_eq!(copied, at.len() + 1);
        let copy = draft.finish(&doc).unwrap().0;
        let by = |maps: &[Affine]| {
            let mut draft = b.edit();
            for map in maps {
                draft.transform(map, &doc).unwrap();
            }
            draft.finish(&doc).unwrap().0
        };
        let (moved, mirrored) = (by(&[turn, away]), by(&[mirror]));
        for (b, of) in [
            (&copy, "copied"),
            (&moved, "turned"),
            (&mirrored, "mirrored"),
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("{radii:?} at {at:?} {of} {proofs:?}");
                let (set, stop) = (Settings::new().with_proofs(proofs), Stop::new());
                let mut scratch = Scratch::new();
                let mut cx = Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
                let made = shell(b, &[open], mm(-1.5), Join::Extend, &mut cx)
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                is(&case, &made.body, want);
            }
        }
    }
}
