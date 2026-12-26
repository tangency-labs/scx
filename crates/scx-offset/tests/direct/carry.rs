// Written for solidcorex. Apache-2.0.
//! A round recess moved with the top it opens in until its lip crosses a side wall, square to
//! the top or leaning, against the volume by circular slices.
use super::*;
use scx_brep::op::{NoTrace, Settings};
use scx_local::{LocalRefusal, ReplaceRefusal};
use scx_num::cert::Proofs;
use scx_num::fmath::{acos, cos, sin, tan};
use std::f64::consts::PI;

/// The ball's radius, the top's height, and the wall's place at that height.
const R: f64 = 7.;
const TOP: f64 = 9.5;
const WALL: f64 = 11.875;

/// A block 21 wide from y = -11.875 to a wall that runs out by `tan(lean)` for each unit
/// down from (y, z) = (11.875, 9.5), z from -9.5 to `9.5 + up`, less the ball about `c`.
fn stock(lean: f64, up: f64, c: Point3, cx: &mut Cx<'_>) -> Brep {
    let deep = if lean == 0. { 23.75 } else { 60. };
    let mut b = scx_make::block(
        &frame(-10.5, -11.875, -9.5),
        [mm(21.), mm(deep), mm(19. + up)],
        cx,
    )
    .unwrap()
    .body;
    if lean != 0. {
        let along = Vec3::new(0., -sin(lean), cos(lean));
        let at = Point3::new(-50., WALL, TOP) - along * 60.;
        let past = Frame::new(at, along, Vec3::X).unwrap();
        let past = scx_make::block(&past, [mm(100.), mm(100.), mm(120.)], cx)
            .unwrap()
            .body;
        b = cut(&b, &past, cx);
    }
    let ball = scx_make::sphere(&frame(c.x, c.y, c.z), mm(R), cx)
        .unwrap()
        .body;
    cut(&b, &ball, cx)
}

fn cut(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Brep {
    scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// The volume of [`stock`] where the ball passes no wall but this one and the one at x = 10.5,
/// and not both at one spot: at each height a disc less its parts past the two, summed by
/// the midpoint rule in the ball's own angle.
fn sliced(lean: f64, up: f64, c: Point3) -> f64 {
    let (low, high) = (-9.5, TOP + up);
    let fall = (TOP - low) * (TOP - low) - (TOP - high) * (TOP - high);
    let whole = 21. * (23.75 * (high - low) + tan(lean) * fall / 2.);
    let angle = |z: f64| scx_num::fmath::asin(((z - c.z) / R).clamp(-1., 1.));
    let (from, to) = (angle(low.max(c.z - R)), angle(high.min(c.z + R)));
    let steps = 20_000;
    let h = (to - from) / f64::from(steps);
    let taken: f64 = (0..steps)
        .map(|i| {
            let t = from + (f64::from(i) + 0.5) * h;
            let (z, r) = (c.z + R * sin(t), R * cos(t));
            let past = |d: f64| {
                if d >= r {
                    0.
                } else if d <= -r {
                    PI * r * r
                } else {
                    r * r * acos(d / r) - d * (r * r - d * d).sqrt()
                }
            };
            let wall = WALL + tan(lean) * (TOP - z) - c.y;
            (PI * r * r - past(wall) - past(10.5 - c.x)) * r * h
        })
        .sum();
    whole - taken
}

/// Moves the top and the ball of `b`, placed by `by` and `turn`; the ball starts with its
/// lip 0.8 short of the wall and its middle at x = `from`, and ends `over` past the wall,
/// `aside` along it and `up`.
struct Case {
    lean: f64,
    deep: f64,
    over: f64,
    from: f64,
    aside: f64,
    up: f64,
    by: f64,
    turn: f64,
}

type Out = Result<(Brep, Changes, [FaceId; 3]), scx_offset::OffsetError>;

impl Case {
    fn ends(&self) -> (Point3, Vec3) {
        let lip = (R * R - self.deep * self.deep).sqrt();
        (
            Point3::new(self.from, WALL - lip - 0.8, TOP - self.deep),
            Vec3::new(
                self.aside,
                0.8 + self.over - tan(self.lean) * self.up,
                self.up,
            ),
        )
    }
    fn run(&self, cx: &mut Cx<'_>, doc: Document, swap: bool) -> Out {
        let (from, by) = self.ends();
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), self.turn).unwrap();
        let mut draft = stock(self.lean, 0., from, cx).into_draft();
        let scale = Affine::uniform_scaling(Point3::ORIGIN, self.by).unwrap();
        draft.transform(&scale, &doc).unwrap();
        draft.transform(&turn, &doc).unwrap();
        let b = draft.finish(&doc).unwrap().0;
        // By a point on the plane too: a cut leaves its tool's normal, either way.
        let plane = |n: Vec3, at: Point3| {
            let (n, at) = (turn.apply_vec(n), turn.apply(scale.apply(at)));
            b.faces()
                .find(|f| {
                    matches!(f.surface(), Surface::Plane(p)
                        if p.frame().z().as_vec().dot(n).abs() > 1. - 1e-9
                            && (p.frame().origin() - at).dot(n).abs() < 1e-6)
                })
                .unwrap()
                .id()
        };
        let cap = plane(Vec3::Z, Point3::new(0., 0., TOP));
        let out = Vec3::new(0., cos(self.lean), sin(self.lean));
        let wall = plane(out, Point3::new(0., WALL, TOP));
        let ball = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap()
            .id();
        let ids = if swap { [ball, cap] } else { [cap, ball] };
        let v = turn.apply_vec(by) * self.by;
        let out = direct::move_faces(&b, &ids, Motion::Translate(v), cx)?;
        // The ball can part the wall in two.
        let kept = out.changes.faces.kept(wall);
        assert!(!kept.is_empty(), "the wall stays");
        for now in kept {
            assert!(
                scx_surface::same_surface(
                    out.body.face(now).unwrap().surface(),
                    b.face(wall).unwrap().surface(),
                    &b.bounding_box().unwrap(),
                    doc.resolution(),
                ),
                "the wall stays where it was"
            );
        }
        Ok((out.body, out.changes, [cap, ball, wall]))
    }
}

fn each_mode(mut f: impl FnMut(&mut Cx<'_>, Document)) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(
            &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
            doc,
        );
    }
}

/// Walls square to the top and leaning either way, the ball's middle under the top, at it and
/// over it, the lip from a hair past the wall to more than half gone, at three sizes.
#[test]
fn a_recess_s_lip_crosses_a_wall_square_or_leaning() {
    each_mode(|cx, doc| {
        for lean in [0., 0.2, -0.2] {
            for deep in [1.5, -2.] {
                for (over, by, turn) in [(1e-3, 1., 0.), (0.5, 4., 0.41), (7.5, 0.25, 0.41)] {
                    let case = Case {
                        lean,
                        deep,
                        over,
                        from: 2.5,
                        aside: -0.5,
                        up: -0.25,
                        by,
                        turn,
                    };
                    let at = format!("lean {lean} deep {deep} over {over} by {by}");
                    let (from, v) = case.ends();
                    let want = sliced(lean, v.z, from + v) * by * by * by;
                    for swap in [false, true] {
                        let (b, changes, [_, ball, _]) = case
                            .run(cx, doc, swap)
                            .unwrap_or_else(|e| panic!("{at}: {e:?}"));
                        let got = valid(&b, cx);
                        assert!((got - want).abs() < 1e-9 * want, "{at}: {got} for {want}");
                        assert_eq!(changes.faces.kept(ball).len(), 1, "{at}");
                        no_tool(&changes);
                    }
                }
            }
        }
    });
}

/// On a body scaled up the edges record more than a zone. A lip past the wall by less than
/// that is moved by the local edit, as one that touches is, not cut at the wall.
#[test]
fn a_lip_past_a_wall_by_less_than_a_scaled_body_records_still_moves() {
    each_mode(|cx, doc| {
        for (over, by) in [(5e-6, 4.), (1e-5, 4.), (1.2e-5, 4.), (1e-5, 10.)] {
            let case = Case {
                lean: 0.,
                deep: 1.5,
                over,
                from: 2.5,
                aside: -0.5,
                up: -0.25,
                by,
                turn: 0.,
            };
            let (from, v) = case.ends();
            let want = sliced(0., v.z, from + v) * by * by * by;
            let (b, ..) = case
                .run(cx, doc, false)
                .unwrap_or_else(|e| panic!("over {over} by {by}: {e:?}"));
            let got = valid(&b, cx);
            assert!(
                (got - want).abs() < 1e-9 * want,
                "over {over} by {by}: {got} for {want}"
            );
        }
    });
}

/// The lip crosses the wall at x = 10.5 while the ball, wider than its lip, breaks through the
/// other wall under the top, or its lip passes that wall by a hair. The section at one wall
/// builds neither: the move is left to the route that opens every wall the ball meets.
#[test]
fn a_lip_past_one_wall_leaves_a_ball_through_another_to_the_winding_route() {
    each_mode(|cx, doc| {
        for (lean, deep, over, aside, up, by) in [
            (0., 1.5, -0.1, 1.5, 0., 1.),
            (0., 1.5, -0.1, 3., 0.3, 4.),
            (0.2, 4., -0.1, 3., 0.3, 1.),
            (-0.2, 0.02, -0.1, 1.05, -0.25, 1.),
            (-0.5, -2., -0.1, 1.5, 0., 4.),
            (0.2, 0.02, 1e-5, 3., 0.3, 1.),
        ] {
            let case = Case {
                lean,
                deep,
                over,
                from: 2.5,
                aside,
                up,
                by,
                turn: 0.,
            };
            let at = format!("lean {lean} deep {deep} over {over} aside {aside} by {by}");
            let (from, v) = case.ends();
            let want = sliced(lean, v.z, from + v) * by * by * by;
            for swap in [false, true] {
                let (b, ..) = case
                    .run(cx, doc, swap)
                    .unwrap_or_else(|e| panic!("{at}: {e:?}"));
                let got = valid(&b, cx);
                assert!((got - want).abs() < 1e-8 * want, "{at}: {got} for {want}");
            }
        }
    });
}

/// The recess opens through the wall at x = 10.5 before the move, by its lip or under the top.
/// Where it still does afterwards the lip crosses the other wall as ever. Where the ball draws
/// back, that opening closes, which is not the lip route's: the ordinary move builds it.
#[test]
fn a_lip_crosses_a_wall_beside_an_opening_that_stays_or_closes() {
    each_mode(|cx, doc| {
        for (lean, from, deep, over, aside, up, by) in [
            (0., 6., 1.5, 0.05, -0.5, -0.25, 1.),
            (0., 6., -2., 0.5, 0.7, 0.4, 4.),
            (0., 3.6, 1.5, 11., 0., 0., 1.),
            (0., 3.6, 1.5, 0.05, -0.5, -0.25, 1.),
            (0., 3.6, 1.5, 2., -2.5, 0., 4.),
            (0., 6., -4., 0.5, -1., 0., 1.),
            (-0.5, 9., 4., 0.05, 0., 0., 1.),
            (0.2, 2.5, 4., 7.5, 1.05, 0., 1.),
        ] {
            let case = Case {
                lean,
                deep,
                over,
                from,
                aside,
                up,
                by,
                turn: 0.,
            };
            let at =
                format!("lean {lean} from {from} deep {deep} over {over} aside {aside} by {by}");
            let (start, v) = case.ends();
            let end = stock(lean, v.z, start + v, cx);
            let want = valid(&end, cx) * by * by * by;
            for swap in [false, true] {
                let b = match case.run(cx, doc, swap) {
                    Ok((b, ..)) => b,
                    Err(e) => panic!("{at}: {e:?}"),
                };
                let got = valid(&b, cx);
                assert!((got - want).abs() < 1e-8 * want, "{at}: {got} for {want}");
            }
        }
    });
}

/// The ball draws back until it meets the plane of the wall at x = 10.5 only above the moved
/// top: the opening there has closed. The lip route leaves it alone, and the ordinary move
/// refuses it by name.
#[test]
fn an_opening_left_only_above_the_moved_top_is_refused_by_name() {
    each_mode(|cx, doc| {
        let case = Case {
            lean: 0.,
            deep: -4.,
            over: 0.5,
            from: 6.,
            aside: -2.,
            up: 0.,
            by: 1.,
            turn: 0.,
        };
        for swap in [false, true] {
            let e = case.run(cx, doc, swap).unwrap_err();
            assert!(
                matches!(
                    e,
                    scx_offset::OffsetError::Local(scx_local::LocalError::Refused(
                        LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose { .. })
                    ))
                ),
                "{e:?}"
            );
        }
    });
}

/// A lip that only touches the wall leaves a bridge of no width: refused by name.
#[test]
fn a_lip_that_touches_a_wall_is_refused_by_name() {
    each_mode(|cx, doc| {
        for lean in [0., 0.2, -0.2] {
            let case = Case {
                lean,
                deep: 1.5,
                over: 0.,
                from: 2.5,
                aside: -0.5,
                up: -0.25,
                by: 1.,
                turn: 0.,
            };
            let e = case.run(cx, doc, false).unwrap_err();
            assert!(
                matches!(
                    e,
                    scx_offset::OffsetError::Local(scx_local::LocalError::Refused(
                        LocalRefusal::Replace(ReplaceRefusal::LoopsCross { .. })
                    ))
                ),
                "lean {lean}: {e:?}"
            );
        }
    });
}
