// Written for solidcorex. Apache-2.0.
//! The end of a bar trades a chord with a sloping cut as both ends move.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
use scx_brep::{
    Brep, Document, FaceId,
    op::{Cx, NoTrace, PlainCx, Scratch, Settings},
};
use scx_local::Motion;
use scx_num::{
    budget::{Budget, Stop},
    error::ErrorKind,
    fmath,
    frame::Frame,
    math::Affine,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_surface::Surface;

use crate::in_plane as direct;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

fn valid(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
    scx_check::contract(b, cx, scx_check::Contacts::Manifold).unwrap();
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

fn clipped(top: f64, bottom: f64, cx: &mut Cx<'_>) -> Brep {
    let (s, c) = fmath::sin_cos(0.04);
    let z = Vec3::new(-s, 0., c);
    let at = Point3::new(-1., 1., 0.4) - z * (8.5 + bottom);
    let bar = scx_make::cylinder(
        &Frame::new(at, z, Vec3::new(c, 0., s)).unwrap(),
        mm(11.),
        mm(17. + top + bottom),
        cx,
    )
    .unwrap()
    .body;
    let block = scx_make::block(&frame(-10., -11.5, -9.25), [20., 23., 18.5].map(mm), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&block, &bar, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body
}

fn ids(b: &Brep) -> [FaceId; 2] {
    let (s, c) = fmath::sin_cos(0.04);
    let n = Vec3::new(-s, 0., c);
    [1., -1.].map(|side| {
        b.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().as_vec().cross(n).length() < 1e-10
                        && p.frame().origin().z * side > 0.)
            })
            .unwrap()
            .id()
    })
}

#[test]
fn opposite_caps_move_past_the_end_of_a_side_chord() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let shape = clipped(0., 0., cx);
    let [a, z] = ids(&shape);
    let (s, c) = fmath::sin_cos(0.04);
    let axis = Vec3::new(-s, 0., c);
    // At y = 11.5 the cylinder has a half chord of this width.
    // Its high tip passes the horizontal cut at z = 9.25.
    let tip = (11_f64 * 11. - 10.5 * 10.5).sqrt();
    let meet = (8.85 - tip * s) / c - 8.5;
    for d in [-0.3, meet - 0.001, meet, meet + 0.001, 0.3] {
        for h in [d, 0.5 * d] {
            // Rebuild by intersecting the full-length bar with the original
            // block. Compare all vertices, including the other end's cuts.
            let expected = clipped(d, h, cx);
            let want = valid(&expected, cx);
            for faces in [[a, z], [z, a]] {
                let made = if d == h {
                    direct::move_faces(&shape, &faces, Motion::Offset(mm(d)), cx)
                } else {
                    let with = faces.map(|id| {
                        let v = axis * if id == a { d } else { -h };
                        (
                            id,
                            shape
                                .face(id)
                                .unwrap()
                                .surface()
                                .transformed(&Affine::translation(v))
                                .unwrap()
                                .0,
                        )
                    });
                    direct::replace_faces(&shape, &with, cx)
                }
                .unwrap();
                let b = &made.body;
                assert!((valid(b, cx) - want).abs() < 1e-7);
                assert_eq!(b.faces().len(), expected.faces().len());
                assert_eq!(b.edges().len(), expected.edges().len());
                assert_eq!(b.vertices().len(), expected.vertices().len());
                for v in expected.vertices() {
                    assert!(
                        b.vertices()
                            .any(|w| (w.point() - v.point()).length() < 1e-7)
                    );
                }
                let next = ids(b);
                for (f, g) in [a, z].into_iter().zip(next) {
                    assert_eq!(made.changes.faces.kept(f), [g]);
                }
                if d == h && d > 0. {
                    let back = direct::move_faces(b, &next, Motion::Offset(mm(-d)), cx).unwrap();
                    assert!((valid(&back.body, cx) - valid(&shape, cx)).abs() < 1e-7);
                }
            }
        }
    }
}

const R: f64 = 10.;
const SIDE: f64 = 8.;

/// A bar about z with a flat at y = `SIDE` and square ends at `ends`. A cut of 20 degrees crosses
/// its old top, z = 10, at x = `cut`.
struct Bar {
    cut: f64,
    ends: [f64; 2],
}

impl Bar {
    fn slope() -> f64 {
        let (s, c) = fmath::sin_cos(20_f64.to_radians());
        s / c
    }

    /// Slabs along z: the bar's width at x times the height under the cut.
    fn volume(&self) -> f64 {
        let [low, top] = self.ends;
        let under = |x: f64| 10. + (self.cut - x) * Self::slope();
        let mut at: Vec<f64> = [top, low]
            .iter()
            .map(|z| self.cut - (z - 10.) / Self::slope())
            .chain([-6., 6., R])
            .map(|x| fmath::asin(x.clamp(-R, R) / R))
            .collect();
        at.sort_by(f64::total_cmp);
        let slab = |t: f64| {
            let (s, c) = fmath::sin_cos(t);
            let height = (under(R * s).min(top) - low).max(0.);
            (SIDE.min(R * c) + R * c) * height * R * c
        };
        let mut from = -0.5 * std::f64::consts::PI;
        let mut sum = 0.;
        for to in at {
            // Simpson's rule: smooth between the breaks.
            let h = (to - from) / 200.;
            for i in 0..100_u32 {
                let a = from + f64::from(2 * i) * h;
                sum += (slab(a) + 4. * slab(a + h) + slab(a + 2. * h)) * h / 3.;
            }
            from = to;
        }
        sum
    }

    fn build(&self, cx: &mut Cx<'_>) -> Brep {
        let [low, top] = self.ends;
        let bar = scx_make::cylinder(&frame(0., 0., low), mm(R), mm(top - low), cx)
            .unwrap()
            .body;
        let side = scx_make::block(&frame(-20., SIDE, -30.), [40., 20., 60.].map(mm), cx)
            .unwrap()
            .body;
        let (s, c) = fmath::sin_cos(20_f64.to_radians());
        let at = Point3::new(self.cut, -30., 10.) - Vec3::new(c, 0., -s) * 40.;
        let lid = Frame::new(at, Vec3::new(s, 0., c), Vec3::new(c, 0., -s)).unwrap();
        let lid = scx_make::block(&lid, [80., 60., 40.].map(mm), cx)
            .unwrap()
            .body;
        let mut b = bar;
        for t in [side, lid] {
            b = scx_boolean::boolean(&b, &t, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        b
    }

    /// The square end at the bottom or the top.
    fn end(&self, b: &Brep, i: usize) -> FaceId {
        let mut all = b.faces().filter(|f| {
            f.outward_flat().is_some_and(|(p, n)| {
                n.cross(Vec3::Z).length() < 1e-12 && (p.z - self.ends[i]).abs() < 1e-9
            })
        });
        let end = all.next().unwrap().id();
        assert!(all.next().is_none());
        end
    }
}

/// Both ends up by `up`, in both orders of the picks, against the slabs.
fn both_up(from: &Bar, up: [f64; 2], cx: &mut Cx<'_>) {
    let b = from.build(cx);
    assert!((valid(&b, cx) - from.volume()).abs() < 1e-6);
    let ends = [from.end(&b, 0), from.end(&b, 1)];
    let to = Bar {
        cut: from.cut,
        ends: [from.ends[0] + up[0], from.ends[1] + up[1]],
    };
    let mut seen = Vec::new();
    for order in [[0, 1], [1, 0]] {
        let picks = order.map(|i: usize| ends[i]);
        let made = if up[0].to_bits() == up[1].to_bits() {
            direct::move_faces(&b, &picks, Motion::Translate(Vec3::Z * up[0]), cx)
        } else {
            let with = order.map(|i| {
                let old = b.face(ends[i]).unwrap().surface();
                let by = Affine::translation(Vec3::Z * up[i]);
                (ends[i], old.transformed(&by).unwrap().0)
            });
            direct::replace_faces(&b, &with, cx)
        }
        .unwrap_or_else(|e| panic!("{up:?} {order:?}: {e:?}"));
        let v = valid(&made.body, cx);
        assert!((v - to.volume()).abs() < 1e-6, "{up:?}: {v}");
        for (i, &end) in ends.iter().enumerate() {
            assert_eq!(made.changes.faces.kept(end), [to.end(&made.body, i)]);
        }
        let (f, e) = (made.body.faces().len(), made.body.edges().len());
        seen.push((v.to_bits(), f, e));
    }
    assert_eq!(seen[0], seen[1], "{up:?}");
}

/// One end goes in while the other goes out, as when the two are moved by one step: past the
/// corner of the flat's chord, past the other one, and past the cut altogether.
#[test]
fn one_end_goes_in_while_the_other_goes_out() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let bar = Bar {
        cut: 3.,
        ends: [-10., 10.],
    };
    let near = -3. * Bar::slope();
    let far = 9. * Bar::slope();
    let whole = -7. * Bar::slope();
    for d in [
        near - 1e-3,
        near,
        near - 0.3,
        far,
        far + 1e-3,
        far + 0.4,
        whole - 0.2,
    ] {
        for low in [d, 0.3 * d] {
            both_up(&bar, [low, d], cx);
        }
    }
}

/// A hair past the near corner of the flat's chord the section reads the corner as one point and
/// the chord's end as another. The ends' own move builds that.
#[test]
fn an_end_a_hair_past_the_corner_of_its_chord_moves_with_the_other() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let bar = Bar {
        cut: 9.8,
        ends: [-10., 10.],
    };
    let near = 3.8 * Bar::slope();
    for hair in [8e-6, 1e-5, 2e-5, 1e-3] {
        both_up(&bar, [-0.3, near + hair], cx);
        both_up(&bar, [near + hair; 2], cx);
    }
}

/// Both ends stop a hair short of a corner of their chords. After one section the other end's cannot
/// read its corner, so the two are moved at once.
#[test]
fn both_ends_stop_a_hair_short_of_a_corner() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (s, c) = fmath::sin_cos(20_f64.to_radians());
    // A cut of 20 degrees at each end, crossing it at x = 3 and at x = -3, and flats at y = 8,
    // y = -7 and x = -9.
    let build = |out: f64, cx: &mut Cx<'_>| {
        let high = 10. + out;
        let mut b = scx_make::cylinder(&frame(0., 0., -high), mm(R), mm(2. * high), cx)
            .unwrap()
            .body;
        let mut tools = vec![
            (frame(-20., 8., -30.), [40., 20., 60.]),
            (frame(-20., -27., -30.), [40., 20., 60.]),
            (frame(-29., -20., -30.), [20., 40., 60.]),
        ];
        for turn in [1., -1.] {
            let n = Vec3::new(turn * s, 0., turn * c);
            let x = Vec3::new(turn * c, 0., -turn * s);
            let at = Point3::new(3. * turn, 0., 10. * turn) - x * 40. - n.cross(x) * 30.;
            tools.push((Frame::new(at, n, x).unwrap(), [80., 60., 40.]));
        }
        for (at, size) in tools {
            let t = scx_make::block(&at, size.map(mm), cx).unwrap().body;
            b = scx_boolean::boolean(&b, &t, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        b
    };
    let end = |b: &Brep, side: f64| {
        let square = |f: &scx_brep::Face<'_>| {
            f.outward_flat()
                .is_some_and(|(_, n)| (n - Vec3::Z * side).length() < 1e-12)
        };
        b.faces().find(square).unwrap().id()
    };
    let b = build(0., cx);
    let ends = [end(&b, 1.), end(&b, -1.)];
    let corner = (3. + 51_f64.sqrt()) * s / c;
    for hair in [1e-3, 2e-5, 1e-5, 1e-6] {
        let out = corner - hair;
        let want = valid(&build(out, cx), cx);
        for picks in [ends, [ends[1], ends[0]]] {
            let made = direct::move_faces(&b, &picks, Motion::Offset(mm(out)), cx)
                .unwrap_or_else(|e| panic!("{hair}: {e:?}"));
            assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{hair}");
            for (&f, side) in ends.iter().zip([1., -1.]) {
                assert_eq!(made.changes.faces.kept(f), [end(&made.body, side)]);
            }
        }
    }
}

/// Both motions draw on one allowance. Short of it the edit is Exhausted, never another refusal,
/// and a stop ends it.
#[test]
fn both_ends_share_one_allowance() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let bar = Bar {
        cut: 3.,
        ends: [-10., 10.],
    };
    let b = bar.build(&mut pc.cx(&doc));
    let ends = [bar.end(&b, 0), bar.end(&b, 1)];
    let by = Motion::Translate(Vec3::Z * (9. * Bar::slope() + 0.4));
    let run = |limit: Option<u64>, stop: &Stop| {
        let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        direct::move_faces(&b, &ends, by, cx)
            .map(|made| made.report.work)
            .map_err(|e| e.kind())
    };
    let go = Stop::new();
    let work = run(None, &go).unwrap();
    let mut built = false;
    for limit in (0..=2 * work).step_by(7) {
        match run(Some(limit), &go) {
            Ok(w) => {
                assert_eq!(w, work);
                built = true;
            }
            Err(e) => assert!(!built && e == ErrorKind::Exhausted, "{limit}: {e:?}"),
        }
    }
    assert!(built);
    assert_eq!(run(Some(work - 1), &go), Err(ErrorKind::Exhausted));
    let stop = Stop::new();
    stop.set();
    assert_eq!(run(None, &stop), Err(ErrorKind::Cancelled));
}

/// Both ends stop just the resolution past a corner, and come back. A tiny edge left at the corner
/// blocks the way back, for the ends' own move too, and so does a corner left just off its end.
#[test]
fn ends_that_stop_beside_a_corner_come_back() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    // A bar cut at `lean` from its axis, the way `turn` points, 3 out at the top; flats at y = 8
    // and x = `side`.
    let build = |[lean, turn, side]: [f64; 3], ends: [f64; 2], cx: &mut Cx<'_>| {
        let mut b = scx_make::cylinder(&frame(0., 0., ends[0]), mm(R), mm(ends[1] - ends[0]), cx)
            .unwrap()
            .body;
        let (s, c) = fmath::sin_cos(lean.to_radians());
        let (y, x) = fmath::sin_cos(turn.to_radians());
        let n = Vec3::new(s * x, s * y, c);
        let across = Vec3::new(-y, x, 0.);
        let at = Point3::new(3. * x, 3. * y, 10.) - across * 40. - n.cross(across) * 40.;
        for (at, size) in [
            (Frame::new(at, n, across).unwrap(), [80., 80., 40.]),
            (frame(-20., SIDE, -30.), [40., 20., 60.]),
            (frame(side, -20., -30.), [20., 40., 60.]),
        ] {
            let t = scx_make::block(&at, size.map(mm), cx).unwrap().body;
            b = scx_boolean::boolean(&b, &t, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        b
    };
    let ends = |b: &Brep| {
        [-1., 1.].map(|side| {
            let square = |f: &scx_brep::Face<'_>| {
                f.outward_flat()
                    .is_some_and(|(_, n)| (n - Vec3::Z * side).length() < 1e-12)
            };
            b.faces().find(square).unwrap().id()
        })
    };
    // Where the cut leaves the corner x = 6, y = 8 of the bar, below the top.
    let steep = [45., 0., 8.];
    let (s, c) = fmath::sin_cos(20_f64.to_radians());
    let (y, x) = fmath::sin_cos(35_f64.to_radians());
    let skew = [20., 35., 9.];
    let down = |at: f64| (3. - at) * s / c;
    for (shape, corner) in [(steep, -3.), (skew, down(6. * x + 8. * y))] {
        let b = build(shape, [-10., 10.], cx);
        let whole = valid(&b, cx);
        for past in [0., 3e-6, 1e-5, 2e-5] {
            let up = corner - past;
            for by in [Motion::Offset(mm(up)), Motion::Translate(Vec3::Z * up)] {
                let (low, back) = match by {
                    Motion::Offset(_) => (-10. - up, Motion::Offset(mm(-up))),
                    _ => (-10. + up, Motion::Translate(Vec3::Z * -up)),
                };
                let there = direct::move_faces(&b, &ends(&b), by, cx)
                    .unwrap_or_else(|e| panic!("{shape:?} {past} {by:?}: {e:?}"))
                    .body;
                let want = valid(&build(shape, [low, 10. + up], cx), cx);
                assert!((valid(&there, cx) - want).abs() < 1e-6, "{shape:?} {past}");
                let again = direct::move_faces(&there, &ends(&there), back, cx)
                    .unwrap_or_else(|e| panic!("{shape:?} {past} {by:?} back: {e:?}"))
                    .body;
                assert!((valid(&again, cx) - whole).abs() < 1e-6, "{shape:?} {past}");
            }
        }
    }
}
