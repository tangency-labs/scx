// Written for solidcorex. Apache-2.0.

//! Row `PF6404`, issue 1086: every rim of a cube and a ball in common, the ball as wide as the
//! cube's edges are far from its middle, so that the rims touch; every face a net and geometry
//! promotion off. The rounds of two rims meet in a sharp line at each touch, as on the ball and
//! the planes themselves (`off_centre_rims`, `arcs_used_up`).
//!
//! Truth: the solid is the common part of as many solids of revolution, each the ball cut off by
//! one plane with its rim rounded. It is star-shaped about the ball's centre, its reach along a
//! direction the least of theirs, so its volume is one integral of the cube of that reach over all
//! directions, taken by three-point Gauss across 4000 and 8000 bands of height and evenly round,
//! apart from any kernel. For the six rims it agrees with the two volumes of docs/12
//! `pin-round-at-the-arcs-touch-refused` to 2e-5.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, CornerAt, CornerChoice, InsertError, RollWhy, Size, blend,
    blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The cube of half side 10.
const CUBE: [[f64; 3]; 2] = [[-10.0; 3], [10.0; 3]];

/// The block a ball of radius `10 sqrt 2` is cut by to two rims, which touch at `(0, 10, 10)`
/// alone.
const TWO_RIMS: [[f64; 3]; 2] = [[-20.0; 3], [20.0, 10.0, 10.0]];

/// The ball's poles along z and its seam towards x.
const UPRIGHT: [Vec3; 2] = [Vec3::Z, Vec3::X];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A box and a ball about the origin in common, every face a net, and the edges that were between a
/// plane and the ball, those of one plane after another.
struct Part {
    body: Brep,
    rims: Vec<Vec<EdgeId>>,
}

/// The box between two corners and the ball of radius `r`, its poles and its seam `towards`.
fn part(proofs: Proofs, corners: [[f64; 3]; 2], r: f64, towards: [Vec3; 2]) -> Part {
    let p = smooth_part(proofs, corners, r, towards);
    let body = scx_bodyq::nurbs_twin(&p.body, &[]).unwrap().body;
    assert!(
        (body.faces()).all(|f| matches!(f.surface(), Surface::Nurbs(_))),
        "every face a net"
    );
    Part { body, ..p }
}

/// [`part`] with its planes and its ball as they are made.
fn smooth_part(proofs: Proofs, [lo, hi]: [[f64; 3]; 2], r: f64, towards: [Vec3; 2]) -> Part {
    let smooth = under(proofs, |cx| {
        let ([x, y, z], [to_x, to_y, to_z]) = (lo, hi);
        let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let size = [to_x - x, to_y - y, to_z - z].map(mm);
        let block = scx_make::block(&at, size, cx).unwrap().body;
        let at = Frame::new(Point3::new(0.0, 0.0, 0.0), towards[0], towards[1]).unwrap();
        let ball = scx_make::sphere(&at, mm(r), cx).unwrap().body;
        boolean(&block, &ball, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    });
    let circle = |e: EdgeId| {
        matches!(
            smooth.edge(e).unwrap().shape(),
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            }
        )
    };
    let rims = smooth
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(|f| {
            let edges = f.uses().map(|u| u.edge().id());
            edges.filter(|e| circle(*e)).collect::<Vec<_>>()
        })
        .filter(|rim| !rim.is_empty())
        .collect();
    Part { body: smooth, rims }
}

fn rounded(
    proofs: Proofs,
    body: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    under(proofs, |cx| blend(body, &[ask], cx))
}

/// The body of `got`: its volume within 1e-4 of `truth`, and the full check's findings none.
fn is_right(got: &Blended, truth: f64, what: &str) {
    let out = &got.done.body;
    let v = volume(
        out,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - truth).abs() <= 1e-4, "{what}: {v} against {truth}");
    let full = under(Proofs::Sample, |cx| {
        scx_check::check(out, cx, Scope::Full).unwrap()
    });
    assert_eq!(full.class, Class::Solid, "{what}");
    assert!(full.list.is_empty(), "{what}: {:?}", full.list);
}

/// All six rims of the cube in the ball through the middles of its edges, twelve touches, rounded
/// by `r` under `proofs`, on a part made under either.
fn every_rim(proofs: Proofs, r: f64, truth: f64) {
    for made in BOTH {
        let what = format!("{r} under {proofs:?}, the part made under {made:?}");
        let p = part(made, CUBE, 200.0_f64.sqrt(), UPRIGHT);
        assert_eq!(p.rims.len(), 6, "{what}");
        let got = rounded(proofs, &p.body, p.rims.concat(), r);
        let got = got.unwrap_or_else(|e| panic!("{what}: {e}"));
        // each of the 24 arcs has its own round, a net as the faces are
        assert_eq!(got.made.len(), 24, "{what}");
        assert_eq!(got.done.body.faces().len(), 6 + 8 + 24, "{what}");
        is_right(&got, truth, &what);
    }
}

#[test]
fn every_rim_of_the_nets_rounds_at_1_proved() {
    every_rim(Proofs::Prove, 1.0, 7_712.815_612);
}

#[test]
fn every_rim_of_the_nets_rounds_at_1_sampled() {
    every_rim(Proofs::Sample, 1.0, 7_712.815_612);
}

#[test]
fn every_rim_of_the_nets_rounds_at_a_quarter_proved() {
    every_rim(Proofs::Prove, 0.25, 7_720.063_542);
}

#[test]
fn every_rim_of_the_nets_rounds_at_a_quarter_sampled() {
    every_rim(Proofs::Sample, 0.25, 7_720.063_542);
}

/// The ball turned under the cube: its seam through the middle of its faces and over the rims, and
/// its poles inside two of its faces. The solid is the same.
#[test]
fn the_balls_seam_and_poles_may_lie_anywhere() {
    let turned = [
        ("seam aside", [Vec3::Z, Vec3::new(0.9, 0.3, 0.0)]),
        (
            "poles in two corners",
            [Vec3::new(1.0, 1.0, 1.0), Vec3::new(1.0, -1.0, 0.0)],
        ),
        ("leaning", [Vec3::new(0.3, 0.2, 1.0), Vec3::X]),
    ];
    for (what, towards) in turned {
        let p = part(Proofs::Sample, CUBE, 200.0_f64.sqrt(), towards);
        let got = rounded(Proofs::Sample, &p.body, p.rims.concat(), 1.0);
        let got = got.unwrap_or_else(|e| panic!("{what}: {e}"));
        is_right(&got, 7_712.815_612, what);
    }
}

/// Two rims that touch at one point: one of them one closed edge through it, the other in two arcs,
/// the ball's seam ending on it as well.
#[test]
fn two_rims_that_touch_once_meet_in_one_line() {
    for proofs in BOTH {
        let what = format!("{proofs:?}");
        let p = part(proofs, TWO_RIMS, 200.0_f64.sqrt(), UPRIGHT);
        let mut arcs: Vec<usize> = p.rims.iter().map(Vec::len).collect();
        arcs.sort_unstable();
        assert_eq!(arcs, [1, 2], "{what}");
        let got = rounded(proofs, &p.body, p.rims.concat(), 1.0);
        let got = got.unwrap_or_else(|e| panic!("{what}: {e}"));
        is_right(&got, 10_469.137_91, &what);
    }
}

/// A rim that is not asked stays sharp, and its neighbours' rounds end on nothing of it.
#[test]
fn five_of_the_six_rims_round_without_the_last() {
    let p = part(Proofs::Sample, CUBE, 200.0_f64.sqrt(), UPRIGHT);
    let five = p.rims.iter().take(5).flatten().copied().collect();
    let got = rounded(Proofs::Sample, &p.body, five, 1.0).unwrap();
    is_right(&got, 7_714.028_5, "five");
}

/// What is not built is refused at a touch, and no ball is rolled over it: a rim asked in part, and
/// circles of two radii, 8 and 6, whose rounds do not meet in a plane.
#[test]
fn a_touch_that_is_not_built_is_named() {
    let at_a_touch = |body: &Brep, edges: Vec<EdgeId>, what: &str| {
        let e = rounded(Proofs::Sample, body, edges, 1.0).unwrap_err();
        let InsertError::Unrolled {
            why: RollWhy::TouchUncut { vertex },
            ..
        } = e
        else {
            panic!("{what}: {e}");
        };
        assert_eq!(body.vertex(vertex).unwrap().edges().count(), 4, "{what}");
    };
    let p = part(Proofs::Sample, CUBE, 200.0_f64.sqrt(), UPRIGHT);
    let mut edges = p.rims.concat();
    edges.pop();
    at_a_touch(&p.body, edges, "all arcs but one");
    let p = part(
        Proofs::Sample,
        [[-8.0, -8.0, -6.0], [8.0, 8.0, 6.0]],
        10.0,
        UPRIGHT,
    );
    at_a_touch(&p.body, p.rims.concat(), "circles of 8 and 6");
}

/// A round by 1 on `edges`.
fn round_on(edges: Vec<EdgeId>) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }
}

/// The arcs of a rim may be asked in two asks of one radius, however they are dealt out: the solid
/// is the one of a single ask, and every round is its own ask's.
#[test]
fn a_rim_asked_in_two_asks_is_one_rim() {
    let mut cases = Vec::new();
    let two = part(Proofs::Sample, TWO_RIMS, 200.0_f64.sqrt(), UPRIGHT);
    let edges = two.rims.concat();
    assert_eq!(edges.len(), 3);
    for one in edges {
        cases.push((&two, vec![one], 10_469.137_91));
    }
    let six = part(Proofs::Sample, CUBE, 200.0_f64.sqrt(), UPRIGHT);
    let turns = six.rims.concat().into_iter().step_by(2).collect();
    cases.push((&six, turns, 7_712.815_612));
    for (p, first, volume) in cases {
        let edges = p.rims.concat();
        let what = format!("{first:?} of {edges:?}");
        let rest = edges.iter().filter(|e| !first.contains(e)).copied();
        let asks = [round_on(first.clone()), round_on(rest.collect())];
        let got = under(Proofs::Sample, |cx| blend(&p.body, &asks, cx));
        let got = got.unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(got.made.len(), edges.len(), "{what}");
        for m in &got.made {
            assert!(asks[m.ask()].edges.contains(&m.edge()), "{what}: {m:?}");
        }
        is_right(&got, volume, &what);
    }
}

/// A corner asked to be set back or rolled is not made where two rims touch: it is refused there,
/// asked of the whole blend or of the one vertex, never built as the default's sharp line. The
/// default asked by name is the default.
#[test]
fn another_corner_asked_at_a_touch_is_refused_there() {
    let by = |p: &Part, opts: &BlendOptions| {
        let ask = [round_on(p.rims.concat())];
        under(Proofs::Sample, |cx| blend_with(&p.body, &ask, opts, cx))
    };
    let six = part(Proofs::Sample, CUBE, 200.0_f64.sqrt(), UPRIGHT);
    let twelve: Vec<_> = (six.body.vertices())
        .filter(|v| v.edges().count() == 4)
        .map(scx_brep::Vertex::id)
        .collect();
    assert_eq!(twelve.len(), 12);
    let refused_at = |opts: &BlendOptions, what: &str| match by(&six, opts) {
        Err(InsertError::Unrolled {
            why: RollWhy::TouchUncut { vertex },
            ..
        }) => vertex,
        other => panic!("{what}: {:?}", other.map(|b| b.made.len())),
    };
    let two = part(Proofs::Sample, TWO_RIMS, 200.0_f64.sqrt(), UPRIGHT);
    let touch = (two.body.vertices())
        .find(|v| v.point().distance(Point3::new(0.0, 10.0, 10.0)) < 1e-9)
        .map(scx_brep::Vertex::id)
        .unwrap();
    for corner in [CornerChoice::Setback, CornerChoice::RollingBall] {
        let styled = |corner, corner_at| BlendOptions {
            corner,
            corner_at,
            ..BlendOptions::default()
        };
        let all = refused_at(&styled(corner, Vec::new()), "all");
        assert!(twelve.contains(&all), "{corner:?}: {all:?}");
        for vertex in [twelve[0], twelve[7]] {
            let one = styled(CornerChoice::Auto, vec![CornerAt { vertex, corner }]);
            assert_eq!(refused_at(&one, "one"), vertex, "{corner:?}");
        }
        let auto = CornerAt {
            vertex: touch,
            corner: CornerChoice::Auto,
        };
        let got = by(&two, &styled(corner, vec![auto])).unwrap_or_else(|e| panic!("{e}"));
        is_right(&got, 10_469.137_91, "the default by name");
    }
}

/// The cube in the ball with the faces that are planes alone (`flat`), or those that are the ball
/// alone, as nets.
fn half_net(proofs: Proofs, flat: bool) -> Part {
    let p = smooth_part(proofs, CUBE, 200.0_f64.sqrt(), UPRIGHT);
    let keep: Vec<_> = (p.body.faces())
        .filter(|f| matches!(f.surface(), Surface::Plane(_)) != flat)
        .map(scx_brep::Face::id)
        .collect();
    let body = scx_bodyq::nurbs_twin(&p.body, &keep).unwrap().body;
    Part { body, ..p }
}

/// Nets for the planes beside the ball itself: the ball used to be rolled over each touch, which
/// takes 11.873 mm3 too much. And the ball a net between planes.
#[test]
fn nets_beside_smooth_faces_meet_in_the_same_lines() {
    for flat in [true, false] {
        let p = half_net(Proofs::Sample, flat);
        let got = rounded(Proofs::Sample, &p.body, p.rims.concat(), 1.0).unwrap();
        is_right(&got, 7_712.815_612, &format!("planes the nets: {flat}"));
    }
}

/// Rounds so wide that nothing is left of the ball: three of them meet in each corner. The truth is
/// the integral the module tells, which the smooth part's own rounds don't reach yet.
#[test]
fn rounds_that_use_up_the_ball_meet_at_the_corners() {
    let p = half_net(Proofs::Sample, false);
    let got = rounded(Proofs::Sample, &p.body, p.rims.concat(), 7.0).unwrap();
    assert_eq!(got.done.body.faces().len(), 6 + 24);
    is_right(&got, 7_265.947_384, "7");
}

/// The order in which the edges are picked, and whether two rims are of one ask, are nothing to the
/// body.
#[test]
fn the_order_of_the_picks_is_nothing_to_the_body() {
    let p = half_net(Proofs::Sample, false);
    let touching: Vec<Vec<EdgeId>> = p.rims.iter().take(3).cloned().collect();
    let backwards = touching.concat().into_iter().rev().collect();
    let apart = touching
        .iter()
        .rev()
        .cloned()
        .map(round_on)
        .collect::<Vec<_>>();
    let volumes = [
        vec![round_on(touching.concat())],
        vec![round_on(backwards)],
        apart,
    ]
    .map(|asks| {
        let got = under(Proofs::Sample, |cx| blend(&p.body, &asks, cx)).unwrap();
        volume(
            &got.done.body,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    });
    for v in volumes {
        assert!((v - volumes[0]).abs() <= 1e-6, "{volumes:?}");
    }
}

/// The rims short of touching by less than the part resolves, their edges sharing a vertex still.
#[test]
fn rims_a_hair_short_of_touching_meet_too() {
    let p = part(Proofs::Sample, CUBE, 200.0_f64.sqrt() - 5e-6, UPRIGHT);
    let got = rounded(Proofs::Sample, &p.body, p.rims.concat(), 1.0).unwrap();
    is_right(&got, 7_712.814_06, "5e-6 short");
}

/// A budget that runs out while the touches are looked for or built is said as that, and a stop as
/// a stop: neither is a touch that is not built.
#[test]
fn a_short_budget_or_a_stop_is_not_a_refused_touch() {
    let p = half_net(Proofs::Sample, false);
    let asks = [BlendAsk {
        edges: p.rims.concat(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    let kind = |settings: &Settings, stop: &Stop| {
        let doc = Document::default();
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
        blend(&p.body, &asks, &mut cx).map_err(|e| e.kind())
    };
    for limit in (0..14).map(|k| 1 << k) {
        let short = settings.with_budget(limit);
        let e = kind(&short, &Stop::new()).err();
        assert_eq!(e, Some(ErrorKind::Exhausted), "{limit}");
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(kind(&settings, &stop).err(), Some(ErrorKind::Cancelled));
}
