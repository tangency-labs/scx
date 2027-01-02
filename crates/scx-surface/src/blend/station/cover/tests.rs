// Written for solidcorex. Apache-2.0.
//! Whether a section is let run along a knot line ([`along`]), and where it is cut far from the origin
//! ([`Met::Rounded`]).

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::vector3d::UnitVec3;
use scx_nurbs_surface::{Net, NurbsSurface};

use super::*;

/// Three unit vectors square to each other, and where their origin is.
type Frame = ([Vec3; 3], Vec3);

/// Both bounds of [`along`], [`Reach::off`] and [`Reach::way`], on the flat sheet `x = z` over `[1, 2]`, `y = v / (2 k)`, its spans `2 k` wide, for its line
/// `v = k` at `y = 1/2`. The section is the sheet's by the plane square to `d` through `(-m, y, -m)`,
/// which is `y` constant for every `d` here, and the stretch its whole.
fn runs_along(frame: Frame, (y, d): (f64, Vec3), m: f64, k: f64) -> [bool; 2] {
    from_place(frame, (y, y, d), m, k)
}

/// [`runs_along`] with the stretch's first place at `y`, off the plane through `on`.
fn from_place((frame, moved): Frame, (on, y, d): (f64, f64, Vec3), m: f64, k: f64) -> [bool; 2] {
    let turned = |p: Vec3| frame[0] * p.x + frame[1] * p.y + frame[2] * p.z;
    let place = |x: f64, y: f64| turned(Vec3::new(x, y, x)) + moved;
    let us = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let vs = KnotVector::new(1, vec![-k, -k, k, 3.0 * k, 3.0 * k]).unwrap();
    let rows = [1.0, 2.0]
        .into_iter()
        .flat_map(|x| [-0.5, 0.5, 1.5].map(|y| place(x, y)));
    let net = Net::new(2, 3, rows.map(Vec3::to_array).collect()).unwrap();
    let s = Surface::Nurbs(Arc::new(NurbsSurface::new(us, vs, net, None).unwrap()));
    let v = 2.0 * k * y;
    let uv = Point2::new(1.0, v);
    let g = Graph::new(&s, (place(-m, on), turned(d)), place(1.0, y), uv).unwrap();
    let cut = Cut::of(&s).unwrap();
    let a = (1.0, uv, g.read(uv, 1.0, ABOVE).unwrap());
    let held = [Ivl::new(-0.25, 1.25), Ivl::new(v.min(0.0) - k, v + 1.5 * k)];
    let (row, way) = super::super::alone(|w| {
        let reach = Reach::of(&g, &cut, (1, k), (&a, 1.0), held, w);
        reach.map_or((None, None), |r| (r.off(&g, &s, (1, k), w), Some(r.way)))
    });
    let asked = super::super::alone(|w| along(&g, &cut, (1, k), (&a, 1.0), held, w));
    let said = [row, way].map(|off| off.is_some_and(|off| off <= WALKED));
    assert_eq!(asked, said[0], "the line is a net's");
    said
}

/// As it is, and turned about all three axes, each at the origin and far from it.
fn frames() -> Vec<Frame> {
    let own = [Vec3::X, Vec3::Y, Vec3::Z];
    let x = Vec3::new(2.0, 3.0, 6.0) / 7.0;
    let y = Vec3::new(3.0, -6.0, 2.0) / 7.0;
    let turned = [x, y, x.cross(y)];
    let far = Vec3::new(1000.0, -700.0, 300.0);
    [own, turned]
        .into_iter()
        .flat_map(|f| [Vec3::ZERO, far].map(|by| (f, by)))
        .collect()
}

/// t2 1292R: the section `y = 0` is half a millimetre from the line `y = 1/2`, whose spans are `2^-43`
/// wide in the parameter, and its plane leans by as little off the sheet. Neither how far out the
/// plane's point lies nor where the whole stands makes that nothing.
#[test]
fn a_section_half_a_millimetre_from_a_narrow_spans_line_does_not_run_along_it() {
    let k = scx_num::fmath::powi(2.0, -44);
    let d = Vec3::new(1.0, 2.0 * k, -1.0);
    for (i, frame) in frames().into_iter().enumerate() {
        for m in [0.0, 1.0, 128.0, 512.0, 1024.0, 2048.0, 4096.0] {
            for (y, name) in [(0.0, "half off"), (0.499, "1e-3 off")] {
                assert_eq!(
                    runs_along(frame, (y, d), m, k),
                    [false; 2],
                    "frame {i}, {m}: {name}"
                );
                assert_eq!(
                    runs_along(frame, (y, Vec3::Y), m, k),
                    [false; 2],
                    "frame {i}, {m}: {name}, square"
                );
            }
        }
    }
}

/// The line is in the plane, and the place half a millimetre from it is off the plane by `2^-44` alone:
/// as near as any node's place is asked to stand, and no place of a section along the line.
#[test]
fn a_place_a_rounding_off_the_plane_may_be_far_from_the_line() {
    let k = scx_num::fmath::powi(2.0, -44);
    let d = Vec3::new(1.0, 2.0 * k, -1.0);
    for (i, frame) in frames().into_iter().enumerate() {
        for m in [0.0, 1.0, 4096.0] {
            let said = from_place(frame, (0.5, 0.0, d), m, k);
            assert_eq!(said, [false; 2], "frame {i}, {m}");
        }
    }
}

/// A section on the line itself, or a rounding beside it, runs along it, far out as well; one farther
/// off than a node may stand off its planes does not.
#[test]
fn a_section_on_a_knot_line_runs_along_it() {
    for (i, frame) in frames().into_iter().enumerate() {
        for m in [0.0, 1.0, 512.0, 4096.0] {
            for off in [-1e-13, 0.0, 1e-13] {
                let at = (0.5 + off, Vec3::Y);
                assert_eq!(
                    runs_along(frame, at, m, 0.5),
                    [true; 2],
                    "frame {i}, {m}: {off:e} off"
                );
            }
            for off in [-2e-9, 2e-9] {
                let at = (0.5 + off, Vec3::Y);
                assert_eq!(
                    runs_along(frame, at, m, 0.5),
                    [false; 2],
                    "frame {i}, {m}: {off:e} off"
                );
            }
        }
    }
}

/// t2 1292R: where the surface comes to the plane on one side of the line and leaves it on the other,
/// the two ways would cancel, and the line's distance says nothing.
#[test]
fn a_line_the_surface_turns_back_at_is_not_bounded_by_its_distance() {
    let us = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let vs = KnotVector::new(1, vec![-0.5, -0.5, 0.5, 1.5, 1.5]).unwrap();
    for (last, bounded) in [(1.0, true), (-1.0, false)] {
        // `y` up to the line, and on or back; `z` on
        let rows = [[-1.0, 0.0], [0.0, 1.0], [last, 2.0]];
        let net = [0.0, 1.0]
            .into_iter()
            .flat_map(|x| rows.map(|[y, z]| [x, y, z]));
        let net = Net::new(2, 3, net.collect()).unwrap();
        let n = Arc::new(NurbsSurface::new(us.clone(), vs.clone(), net, None).unwrap());
        let s = Surface::Nurbs(Arc::clone(&n));
        let c = Vec3::new(0.0, 0.0, 1.0);
        let g = Graph::new(&s, (c, Vec3::Y), c, Point2::new(1.0, 0.5)).unwrap();
        let cut = Cut::of(&s).unwrap();
        let held = [Ivl::new(-0.25, 1.25), Ivl::new(0.25, 0.75)];
        let uv = Point2::new(1.0, 0.5);
        let a = (1.0, uv, g.read(uv, 1.0, ABOVE).unwrap());
        let off = super::super::alone(|w| {
            let reach = Reach::of(&g, &cut, (1, 0.5), (&a, 1.0), held, w)?;
            reach.off(&g, &s, (1, 0.5), w)
        });
        assert_eq!(off.is_some_and(|off| off <= WALKED), bounded, "{last}");
    }
}

/// t2 1300U: past the net's knots its end spans go on, and so does a line of it, off the plane by more
/// than its row's points are. The line's height is `8e-10 u (u - 1/2)`, in the plane at `u = 0` and `1/2`
/// and 2.4e-9 mm over it at `u = 2`, where the section starts.
#[test]
fn a_line_going_on_past_the_knots_is_bounded_where_it_goes() {
    let us = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let vs = KnotVector::new(1, vec![-0.5, -0.5, 0.5, 1.5, 1.5]).unwrap();
    let rows = [(0.0, 0.0), (0.5, -2e-10), (1.0, 4e-10)];
    let net = rows
        .into_iter()
        .flat_map(|(x, h)| [-1e-4, 0.0, 1e-4].map(|y| [x, y + h, 0.0]));
    let net = Net::new(3, 3, net.collect()).unwrap();
    let s = Surface::Nurbs(Arc::new(NurbsSurface::new(us, vs, net, None).unwrap()));
    let uv = Point2::new(0.0, 0.5);
    let g = Graph::new(&s, (Vec3::ZERO, Vec3::Y), Vec3::new(2.0, 0.0, 0.0), uv).unwrap();
    let cut = Cut::of(&s).unwrap();
    let whole = [Ivl::new(-0.5, 2.5), Ivl::new(0.4, 0.6)];
    let high = super::super::alone(|w| height(&g, &s, (1, 0.5), whole, w)).unwrap();
    // at 5/2 it is `8e-10 * 5/2 * 2`
    assert!(high.lo <= -5e-11 && high.hi >= 4e-9, "{high:?}");
    assert!(high.hi < 8e-9, "{high:?}");
    let a = (1.0, uv, g.read(uv, 1.0, ABOVE).unwrap());
    assert!(!super::super::alone(|w| along(
        &g,
        &cut,
        (1, 0.5),
        (&a, 1.0),
        whole,
        w
    )));
    // so the stretch over it all is not passed as on one side of the line
    let b = g.settled(Point2::new(2.0, 0.499976), 0.0).unwrap();
    let passed = super::super::alone(|w| stretch(&g, &cut, &a, &b, w));
    assert!(passed.is_none(), "{passed:?}");
}

/// t2 1300U: an axis is a unit vector to a rounding, and the turn of a point far along it goes along the
/// axis by that much of the way: here `8 eps * 10` for each `4 2^(1/2)` the cosine falls by.
#[test]
fn a_turn_goes_along_an_axis_that_is_a_rounding_long() {
    let long = 1.0 + 4.0 * f64::EPSILON;
    let axis = UnitVec3::checked(Vec3::new(0.0, 0.0, long)).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let points = [8.0, 9.0, 10.0].map(|z| [1.0, 0.0, z]).to_vec();
    let line = scx_nurbs::NurbsCurve::<3>::new(kv, points, None).unwrap();
    let over = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
    // as a record states it, its axis to the bit
    let line = Generator::Nurbs(Arc::new(line));
    let r = crate::Revolution::from_generator(&line, over, Point3::ORIGIN, axis).unwrap();
    assert_eq!(r.axis().as_vec().z, long, "kept as given");
    let at = Point2::new(0.25, 1.0);
    let read = r.turn_along((Ivl::from(at.x), Ivl::from(at.y)), at, Vec3::Z);
    let want = 8.0 * f64::EPSILON * 10.0 * 4.0 * 2.0_f64.sqrt();
    // held, with no more about it than the arithmetic's own rounding of the reach
    assert!(read.lo <= want && want <= read.hi, "{read:?} for {want:e}");
    assert!(read.hi <= 2.0 * want, "{read:?} for {want:e}");
}

/// A quarter round the edge a turned line's corner makes is as long as its arc, however the whole is
/// turned and however far out it is: its box there is wide, and the section still stays on the edge.
#[test]
fn a_section_along_a_revolved_corner_is_read_turned_too() {
    let kv = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let over = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
    for (i, (f, moved)) in frames().into_iter().enumerate() {
        let points = [[5.0, 0.0], [6.0, 1.0], [5.0, 2.0]];
        let points = points.map(|[x, z]| (f[0] * x + f[2] * z + moved).to_array());
        let line = scx_nurbs::NurbsCurve::<3>::new(kv.clone(), points.to_vec(), None).unwrap();
        let line = Curve::Nurbs(Arc::new(line));
        let r = crate::Revolution::new(&line, over, Point3::ORIGIN + moved, f[2]).unwrap();
        let s = Surface::Procedural(Arc::new(crate::Procedural::new(r).unwrap()));
        // from an eighth of the turn to three: across the arcs' joint at a quarter
        let from = s
            .jet::<0>(Point2::new(0.125, 0.5), ABOVE)
            .get(0, 0)
            .unwrap();
        let to = Point2::new(0.375, 0.5);
        let len = super::super::alone(|w| super::super::section_arc(&s, from, f[2], from, to, w));
        let len = len.unwrap_or_else(|| panic!("frame {i}: not read"));
        let want = 3.0 * core::f64::consts::PI;
        // what the nodes read a quarter turn on one span to
        assert!((len - want).abs() < 1e-5, "frame {i}: {len} for {want}");
    }
}

/// t2 1304W: a part one or two steps of `f64` wide beside a crease has the slope of its own side, not
/// the next one's, on a turned line and on a straight sweep of it. The turn's joint at a quarter is
/// cut as finely, and what the turn does to a direction is read on the same parts.
#[test]
fn a_part_a_step_wide_beside_a_crease_has_its_own_slope() {
    let kv = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let points = vec![[5.0, 0.0, 0.0], [6.0, 0.0, 1.0], [5.0, 0.0, 2.0]];
    let line = scx_nurbs::NurbsCurve::<3>::new(kv, points, None).unwrap();
    let line = Curve::Nurbs(Arc::new(line));
    let range = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
    let turned = crate::Revolution::new(&line, range, Point3::ORIGIN, Vec3::Z).unwrap();
    let swept = crate::Extrusion::new(&line, range, Vec3::Y, range).unwrap();
    let [turned, swept] = [
        crate::Procedural::new(turned),
        crate::Procedural::new(swept),
    ]
    .map(|p| Surface::Procedural(Arc::new(p.unwrap())));
    let steps = |x: f64| {
        let (down, up) = (x.next_down(), x.next_up());
        [
            (down, x + 0.01),
            (down.next_down(), x + 0.01),
            (x - 0.01, up),
            (x - 0.01, up.next_up()),
            (down, up),
        ]
    };
    for (lo, hi) in steps(0.5) {
        // the turn, its joint at 1/4 as near either end; there `S_v` is along `y` by the radius's slope,
        // to what 1/100 of a turn's parameter takes from it
        for (from, to) in steps(0.25) {
            let over = Extent2d::from_bounds(from, lo, to, hi).unwrap();
            let cut = Cut::of(&turned).unwrap();
            let parts = cut.parts(&turned, over).unwrap();
            let read = super::super::alone(|w| cut.partials(&turned, over, w)).unwrap();
            let turns = cut.turns(&turned, over, Vec3::X).unwrap();
            assert_eq!([parts.len(), read.len(), turns.len()], [4; 3]);
            for (((u, v), (su, sv)), turn) in parts.into_iter().zip(read).zip(turns) {
                let slope = if v.hi <= 0.5 { 2.0 } else { -2.0 };
                assert!((sv.y - Ivl::from(slope)).mag() < 0.2, "{u:?} {v:?}: {sv:?}");
                // by the turn `x` falls by `4 2^(1/2)` for each millimetre of the radius, near 6
                let falls = -24.0 * 2.0_f64.sqrt();
                for x in [su.x, turn] {
                    assert!((x - Ivl::from(falls)).mag() < 3.0, "{u:?} {v:?}: {x:?}");
                }
            }
        }
        let over = Extent2d::from_bounds(lo, 0.25, hi, 0.75).unwrap();
        let cut = Cut::of(&swept).unwrap();
        let parts = cut.parts(&swept, over).unwrap();
        let read = super::super::alone(|w| cut.partials(&swept, over, w)).unwrap();
        assert_eq!([parts.len(), read.len()], [2; 2]);
        for ((u, _), (su, _)) in parts.into_iter().zip(read) {
            let slope = if u.hi <= 0.5 { 2.0 } else { -2.0 };
            assert!((su.x - Ivl::from(slope)).mag() < 1e-9, "{u:?}: {su:?}");
        }
    }
}

/// A sheet `high` up its section's plane's normal, creased at its knot lines `u = 0` and
/// `v = 1/2 + off`: `(v + max(u, 0) / 2, u + max(v - 1/2 - off, 0) / 2, high + u + v - 1/2)`. Its section by
/// the plane at `high` is `v = 1/2 - u`, from `u = -back` to `u = on`. It crosses the first line at
/// `v = 1/2` and the second at `u = -off`, `off` in the parameters past the corner they meet at.
fn creased(high: f64, off: f64, [back, on]: [f64; 2]) -> (Surface, Vec3, Point2) {
    let line = 0.5 + off;
    let at = |u: f64, v: f64| {
        let (x, y) = (v + 0.5 * u.max(0.0), u + 0.5 * (v - line).max(0.0));
        [x, y, high + (u + (v - 0.5))]
    };
    let us = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap();
    let vs = KnotVector::new(1, vec![-1.0, -1.0, line, 2.0, 2.0]).unwrap();
    let net = [-1.0, 0.0, 1.0]
        .into_iter()
        .flat_map(|u| [-1.0, line, 2.0].map(|v| at(u, v)));
    let net = Net::new(3, 3, net.collect()).unwrap();
    let s = NurbsSurface::new(us, vs, net, None).unwrap();
    let [x, y, _] = at(-back, 0.5 + back);
    let from = Vec3::new(x, y, high);
    (Surface::Nurbs(Arc::new(s)), from, Point2::new(on, 0.5 - on))
}

/// Where the section of [`creased`] is cut, and its length.
fn cuts(high: f64, off: f64, ends: [f64; 2]) -> (Option<Vec<Crossed>>, Option<f64>) {
    let (s, from, uv) = creased(high, off, ends);
    let (c, d) = (Vec3::new(0.0, 0.0, high), Vec3::Z);
    let g = Graph::new(&s, (c, d), from, uv).unwrap();
    (
        super::super::alone(|w| cover(&g, uv, w)),
        super::super::alone(|w| super::super::section_arc(&s, c, d, from, uv, w)),
    )
}

const UP: f64 = 1_048_576.0;

/// A crossing 2^20 up the plane's normal is not told to [`WALKED`], and the section is cut there all
/// the same, the cut's own reach kept: the place is inside it, and the length is right.
#[test]
fn a_crossing_far_from_the_origin_is_cut_at_with_its_reach() {
    let truth = 0.5 * 1.25_f64.sqrt() + 0.5 * 2.0_f64.sqrt();
    for high in [0.0, UP, -UP] {
        let (places, length) = cuts(high, 1.0, [0.5, 0.5]);
        let places = places.unwrap_or_else(|| panic!("{high}: not followed"));
        let [_, cut, _] = places[..] else {
            panic!("{high}: {places:?}");
        };
        // the chord goes from (1, -1/2) to (1/4, 1/2), the line is met at (1/2, 0)
        let (reach, chord) = (cut.part, 1.25);
        assert!(
            (cut.tau - 0.56).abs() <= reach.max(WALKED),
            "{high}: {cut:?}"
        );
        if high == 0.0 {
            assert_eq!(reach, 0.0, "{cut:?}");
        } else {
            assert!(reach * chord > WALKED && reach < 1e-7, "{high}: {cut:?}");
        }
        let length = length.unwrap();
        assert!((length - truth).abs() < 1e-8, "{high}: {length}");
    }
}

/// Two lines crossed beside the corner they meet at, `off` apart in either parameter. 2^20 up the
/// nearest, 1.5e-8 apart and less, may each be where the other is: neither one place nor in a known
/// order, and the section is not read. As soon as it is, both cuts are there, in order and clear of
/// each other, and the length is that of the three spans. At the origin all are told apart.
#[test]
fn two_crossings_nearer_than_their_reach_are_not_taken_for_one() {
    for high in [0.0, UP] {
        let mut read = Vec::new();
        for k in 4..=28 {
            let off = scx_num::fmath::powi(2.0, -k);
            let (places, length) = cuts(high, off, [0.5, 0.5]);
            assert_eq!(places.is_some(), length.is_some(), "{high}, 2^-{k}");
            read.push(places.is_some());
            let (Some(places), Some(length)) = (places, length) else {
                continue;
            };
            assert_eq!(places.len(), 4, "{high}, 2^-{k}: {places:?}");
            for two in places.windows(2) {
                let clear = two[0].tau - two[0].part > two[1].tau + two[1].part;
                assert!(clear, "{high}, 2^-{k}: {places:?}");
            }
            let truth = off * 2.0_f64.sqrt() + (1.0 - off) * 1.25_f64.sqrt();
            assert!((length - truth).abs() < 1e-8, "{high}, 2^-{k}: {length}");
        }
        assert!(read[..15].iter().all(|&r| r), "{high}: {read:?}");
        // from 2^-26 on
        assert!(
            read[22..].iter().all(|&r| r == (high == 0.0)),
            "{high}: {read:?}"
        );
    }
}

/// The same of a crossing beside the foot, and beside the start: which of them comes first is not
/// known 2^20 up, and is at the origin.
#[test]
fn a_crossing_nearer_an_end_than_its_reach_is_not_taken_for_it() {
    let near = scx_num::fmath::powi(2.0, -26);
    for ends in [[near, 0.5], [0.5, near]] {
        let (places, length) = cuts(0.0, 1.0, ends);
        assert_eq!(places.map(|p| p.len()), Some(3), "{ends:?}");
        let truth = ends[0] * 2.0_f64.sqrt() + ends[1] * 1.25_f64.sqrt();
        assert!((length.unwrap() - truth).abs() < 1e-9, "{ends:?}");
        assert_eq!(cuts(UP, 1.0, ends), (None, None), "{ends:?}");
    }
}

/// Two crossings both told to be at the lines' common corner are one place where each is located, and
/// say nothing where one of them may be off by more: the two may be 1e-8 mm apart, either way round.
/// Nor does one beside an end.
#[test]
fn two_crossings_told_at_one_place_are_one_only_where_located() {
    let (s, from, uv) = creased(UP, 0.0, [0.5, 0.5]);
    let g = Graph::new(&s, (Vec3::new(0.0, 0.0, UP), Vec3::Z), from, uv).unwrap();
    let cut = Cut::of(&s).unwrap();
    let corner = |part: f64| Crossed {
        tau: 0.56,
        at: Some(Point2::new(0.0, 0.5)),
        part,
    };
    let asked =
        |last: Crossed, next: Crossed| super::super::alone(|w| apart(&g, &cut, &[last], next, w));
    assert_eq!(asked(corner(0.0), corner(0.0)), Some(false));
    for (a, b) in [(1e-8, 1e-8), (1e-8, 0.0), (0.0, 1e-8)] {
        assert_eq!(asked(corner(a), corner(b)), None, "{a}, {b}");
    }
    let foot = Crossed::located(1.0, Some(uv));
    assert_eq!(asked(foot, corner(1e-8)), Some(true));
    let beside = Crossed {
        tau: 1.0 - 1e-8,
        ..corner(1e-8)
    };
    assert_eq!(asked(foot, beside), None);
}

/// The walk's end at a pole, which has no parameters but is at 0 on the chord: a last crossing whose
/// part reaches past 0 leaves the section unread, one clear of it is kept with its part, and one that
/// is located is kept however near it is, as a pole says nothing of it.
#[test]
fn a_crossing_whose_reach_passes_a_start_on_a_pole_is_not_read() {
    let (s, from, uv) = creased(UP, 0.0, [0.5, 0.5]);
    let g = Graph::new(&s, (Vec3::new(0.0, 0.0, UP), Vec3::Z), from, uv).unwrap();
    let cut = Cut::of(&s).unwrap();
    let foot = Crossed::located(1.0, Some(uv));
    let pole = Crossed::located(0.0, None);
    let walked = |tau: f64, part: f64| {
        let at = Some(Point2::new(0.0, 0.5));
        let last = Crossed { tau, at, part };
        let done = super::super::alone(|w| ended(&g, &cut, vec![foot, last], pole, w));
        (done, Some(vec![foot, last, pole]))
    };
    assert_eq!(walked(2e-5, 3e-5).0, None);
    for (tau, part) in [(2e-5, 1e-5), (2e-5, 0.0), (1e-12, 0.0)] {
        let (done, whole) = walked(tau, part);
        assert_eq!(done, whole, "{tau}, {part}");
    }
    let alone = super::super::alone(|w| ended(&g, &cut, vec![foot], pole, w));
    assert_eq!(alone, Some(vec![foot, pole]));
}

/// `profile`, a curve over the plane `z = 0`, swept 40 up `z` and turned by `twist` degrees about it.
fn twisted(profile: scx_nurbs::NurbsCurve<3>, twist: f64) -> Surface {
    let over = profile.domain();
    let (a, b) = (Point3::ORIGIN, Point3::new(0.0, 0.0, 40.0));
    let res = scx_num::units::Resolution::new(scx_num::units::Length::from_mm(1e-5)).unwrap();
    let path =
        crate::frames::Path::new(&[crate::frames::Piece::Line { from: a, to: b }], res).unwrap();
    let motion = crate::PathMotion::new(path, twist.to_radians(), 1.0, res).unwrap();
    let sweep = crate::Sweep::new(&Curve::Nurbs(Arc::new(profile)), over, motion).unwrap();
    Surface::Procedural(Arc::new(crate::Procedural::new(sweep).unwrap()))
}

/// The point of `s` at `uv`.
fn on(s: &Surface, uv: Point2) -> Vec3 {
    s.jet::<0>(uv, ABOVE).get(0, 0).unwrap()
}

/// The length of the section of `s` square to `d` from its point at `from` to the one at `to`, and
/// the units of work it took.
fn read(s: &Surface, d: Vec3, [from, to]: [Point2; 2]) -> (Option<f64>, u64) {
    let c = on(s, from);
    super::super::alone(|w| {
        let len = super::super::section_arc(s, c, d, c, to, w);
        (len, w.budget.used())
    })
}

/// The wall of a zigzag, twisted: a level section is the zigzag itself, turned, so it has a crease at
/// each of the zigzag's corners and is as long as its legs, wherever the wall's fit has its knots.
#[test]
fn a_twisted_walls_section_is_cut_at_its_profiles_corners() {
    let corners = [0.0, 1.0, 1.3, 1.45, 1.6, 3.0, 4.0];
    let mut knots = vec![corners[0]];
    knots.extend(corners);
    knots.push(corners[6]);
    let kv = KnotVector::new(1, knots).unwrap();
    let high = [0.0, 0.0, 0.2, 0.0, 0.2, 0.0, 0.0];
    let points = corners.iter().zip(high);
    let points = points.map(|(x, y)| [12.0 + y, x - 2.0, 0.0]).collect();
    let line = scx_nurbs::NurbsCurve::<3>::new(kv, points, None).unwrap();
    let legs = |upto: f64| -> f64 {
        let ends = corners.windows(2).zip(high.windows(2));
        ends.map(|(x, y)| {
            (upto.min(x[1]) - x[0]).max(0.0) / (x[1] - x[0])
                * scx_num::fmath::hypot(x[1] - x[0], y[1] - y[0])
        })
        .sum()
    };
    for twist in [0.0, 5.0, 60.0, -120.0] {
        let s = twisted(line.clone(), twist);
        for u in [3.0, 17.3] {
            for to in [0.9, 1.4, 2.0, 3.9] {
                let (len, work) = read(&s, Vec3::Z, [Point2::new(u, 0.1), Point2::new(u, to)]);
                let len = len.unwrap_or_else(|| panic!("{twist}, {u}, {to}: not read"));
                let want = legs(to) - 0.1;
                assert!(
                    (len - want).abs() < 1e-12,
                    "{twist}, {u}, {to}: {len} for {want}"
                );
                // by the fit's knots it took 37 to 1271, and was up to 4.6e-7 short
                assert!(work <= 30, "{twist}, {u}, {to}: {work}");
            }
        }
    }
}

/// An upright section of the wall of a straight line, twisted: by the plane `x = c` the wall of the
/// line `y = 0` has `y = c tan(w z)`.
#[test]
fn a_twisted_flat_walls_upright_section_is_as_long_as_its_curve() {
    let kv = KnotVector::new(1, vec![0.0, 0.0, 30.0, 30.0]).unwrap();
    let line = scx_nurbs::NurbsCurve::<3>::new(kv, vec![[0.0; 3], [30.0, 0.0, 0.0]], None).unwrap();
    for twist in [5.0_f64, 60.0, 180.0] {
        let s = twisted(line.clone(), twist);
        let w = twist.to_radians() / 40.0;
        for c in [2.0, 12.0] {
            for up in [0.3, 1.5, 5.0, 10.0] {
                let at = |z: f64| Point2::new(z, c / scx_num::fmath::cos(w * z));
                let (len, _) = read(&s, Vec3::X, [at(0.0), at(up)]);
                let len = len.unwrap_or_else(|| panic!("{twist}, {c}, {up}: not read"));
                let n = 2000;
                let h = up / f64::from(n);
                let speed = |k: i32| {
                    let cos = scx_num::fmath::cos(w * h * f64::from(k));
                    scx_num::fmath::hypot(c * w / (cos * cos), 1.0)
                };
                let inner: f64 = (1..n)
                    .map(|k| speed(k) * if k % 2 == 0 { 2.0 } else { 4.0 })
                    .sum();
                let want = (speed(0) + speed(n) + inner) * h / 3.0;
                assert!(
                    (len - want).abs() < 1e-10,
                    "{twist}, {c}, {up}: {len} for {want}"
                );
            }
        }
    }
}

/// Following a section over a wall twisted by 60 degrees takes about the work it takes over the same
/// wall straight, however long it is.
#[test]
fn a_twisted_wall_is_followed_with_a_straight_ones_work() {
    // three lobes, 12 + 2 cos(3a) from the axis
    let at = |k: i32| {
        let turn = |by: f64| (f64::from(k) * by).to_radians();
        let r = 12.0 + 2.0 * scx_num::fmath::cos(turn(30.0));
        [
            r * scx_num::fmath::cos(turn(10.0)),
            r * scx_num::fmath::sin(turn(10.0)),
            0.0,
        ]
    };
    let mut knots = vec![0.0; 4];
    knots.extend((1..36).map(f64::from));
    knots.extend([36.0; 4]);
    let kv = KnotVector::new(3, knots).unwrap();
    let lobes = scx_nurbs::NurbsCurve::<3>::new(kv, (0..39).map(at).collect(), None).unwrap();
    let took = [0.0, 60.0].map(|twist| {
        let s = twisted(lobes.clone(), twist);
        let mut all = 0;
        for d in [
            Vec3::Z,
            Vec3::new(0.3, 0.2, 1.0),
            Vec3::new(1.0, 0.2, 0.3),
            Vec3::Y,
        ] {
            let from = Point2::new(20.0, 10.2);
            let c = on(&s, from);
            let j = s.jet::<1>(from, ABOVE);
            let (su, sv) = (j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
            let along = su.cross(sv).cross(d);
            for reach in [0.3, 1.0, 1.5, 3.0] {
                let near = Point3::ORIGIN + c + along * (reach / along.length());
                let to = super::super::alone(|w| w.point_near(&s, near, from)).unwrap();
                let (len, work) = read(&s, d, [from, to]);
                // the wall bends, so the section to the point under the tangent's end is near as long
                let len = len.unwrap_or_else(|| panic!("{twist}, {d:?}, {reach}: not read"));
                assert!(
                    (len - reach).abs() < 0.1 * reach,
                    "{twist}, {d:?}, {reach}: {len}"
                );
                all += work;
            }
        }
        all
    });
    // 98 and 60 units; by the fit's knots 730 and 363
    assert!(took[1] <= 2 * took[0] && took[1] <= 150, "{took:?}");
}

/// Smooth walls that turn far have no line to be cut at: a section is as long as the way walked along
/// it in 4000 steps.
#[test]
fn a_section_over_a_smooth_wall_that_turns_far_is_as_long_as_its_way() {
    let bent = scx_nurbs::NurbsCurve::<3>::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [-15.0, 6.0, 0.0],
            [-5.0, 16.0, 0.0],
            [5.0, 0.0, 0.0],
            [15.0, 10.0, 0.0],
        ],
        None,
    )
    .unwrap();
    let flat = scx_nurbs::NurbsCurve::<3>::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[-15.0, 6.0, 0.0], [15.0, 6.0, 0.0]],
        None,
    )
    .unwrap();
    let lean = Vec3::new(0.6, 0.3, 0.74);
    for (c, v, d, twist, far, off) in [
        (&bent, 0.45, Vec3::X, 180.0, 14.0, 1e-8),
        (&bent, 0.45, Vec3::X, 720.0, 4.0, 1e-8),
        (&bent, 0.45, lean, 720.0, 8.0, 1e-8),
        (&flat, 13.0 / 30.0, Vec3::X, 90.0, 14.0, 1e-9),
        (&flat, 13.0 / 30.0, Vec3::X, 720.0, 4.0, 1e-8),
        (&flat, 13.0 / 30.0, lean, 720.0, 14.0, 1e-7),
    ] {
        let s = twisted(c.clone(), twist);
        let rate = |x: Point2| {
            let j = s.jet::<1>(x, ABOVE);
            let (a, b) = (j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
            let way = d.cross(a.cross(b));
            let way = way / way.length();
            let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
            let (p, q, det) = (a.dot(way), b.dot(way), aa * bb - ab * ab);
            Point2::new((p * bb - q * ab) / det, (q * aa - p * ab) / det)
        };
        let from = Point2::new(20.0, v);
        let h = far / 4000.0;
        let on = |x: Point2, k: Point2, h: f64| Point2::new(x.x + k.x * h, x.y + k.y * h);
        let mut to = from;
        for _ in 0..4000 {
            let k1 = rate(to);
            let k2 = rate(on(to, k1, 0.5 * h));
            let k3 = rate(on(to, k2, 0.5 * h));
            let k4 = rate(on(to, k3, h));
            to = on(on(to, k1, h / 6.0), k2, h / 3.0);
            to = on(on(to, k3, h / 3.0), k4, h / 6.0);
        }
        let len = read(&s, d, [from, to]).0.unwrap();
        assert!((len - far).abs() < off, "{twist}, {d:?}: {len} for {far}");
    }
}

/// Controls of a curve in `y` whose slope in `x` is `a` times Legendre's polynomial of the degree `n`
/// on a piece `wide` long: at Gauss's `n` nodes it runs along `y`, and nowhere else.
fn wavy(n: u32, a: f64, wide: f64) -> Vec<[f64; 2]> {
    let m = f64::from(n);
    let mut out = vec![[0.0, 0.0]];
    let (mut step, mut x) = (a, 0.0);
    for i in 0..=n {
        let k = f64::from(i);
        x += step;
        out.push([x, wide * (k + 1.0) / (m + 1.0)]);
        step *= -(m - k) / (k + 1.0);
    }
    out
}

/// Walls whose level section runs along its chord at every node of the rule and is longer between
/// them, on a whole span and on spans short enough for four nodes and for three. The length is the
/// profile's own, by Simpson.
#[test]
fn a_section_that_runs_along_its_chord_at_every_node_is_as_long_as_it_is() {
    let mut walls = Vec::new();
    for (n, wide, before) in [(8, 9.0, 0.0), (4, 2.0, 8.0), (3, 0.5, 9.5)] {
        for a in [0.1, 0.5, 1.0] {
            for moved in [0.0, 0.05] {
                let mut points: Vec<[f64; 3]> = (wavy(n, a, wide).into_iter())
                    .map(|[x, y]| [12.0 + x, before + y, 0.0])
                    .collect();
                points[2][0] += moved;
                let k = points.len() - 1;
                let mut knots = vec![0.0; k + 1];
                let mut over = 1.0;
                if before > 0.0 {
                    let flat =
                        (0..=n).map(|i| [12.0, before * f64::from(i) / f64::from(n + 1), 0.0]);
                    points = flat.chain(points).collect();
                    knots.extend(vec![before; k]);
                    over = before + wide;
                }
                knots.extend(vec![over; k + 1]);
                let knots = KnotVector::new(k, knots).unwrap();
                let c = scx_nurbs::NurbsCurve::<3>::new(knots, points, None).unwrap();
                walls.push((format!("{n} nodes, {a}, {moved}"), c, before, over));
            }
        }
    }
    as_long_as_they_are(walls);
}

/// Whether the level sections of the `walls` drawn up from their profiles, as they are and turned by 30
/// degrees, are as long as the profile both ways: along `y` to the third entry of each, and from there by
/// Simpson's integral of the speed to the fourth.
fn as_long_as_they_are(walls: Vec<(String, scx_nurbs::NurbsCurve<3>, f64, f64)>) {
    let mut wrong = Vec::new();
    for (name, c, from, over) in walls {
        for twist in [0.0, 30.0] {
            let s = twisted(c.clone(), twist);
            let speed = |v: f64| s.jet::<1>(Point2::new(17.3, v), ABOVE).get(0, 1).unwrap();
            let h = (over - from) / 4000.0;
            let mut truth = from;
            for k in 0..2000 {
                let at = |i: f64| from + h * (2.0 * f64::from(k) + i);
                // clear of the crease at the wavy piece's start
                let first = if k == 0 { at(1e-9) } else { at(0.0) };
                let sum = speed(first).length() + 4.0 * speed(at(1.0)).length();
                truth += (sum + speed(at(2.0)).length()) * h / 3.0;
            }
            let ends = [0.0, over].map(|v| Point2::new(17.3, v));
            for (way, ends) in [("on", ends), ("back", [ends[1], ends[0]])] {
                let len = read(&s, Vec3::Z, ends).0;
                if len.is_none_or(|len| (len - truth).abs() > 1e-8) {
                    wrong.push(format!(
                        "{name}, turned {twist}, {way}: {len:?} for {truth}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A flat piece of 9.5 and a quartic one of 0.5 made so that the three nodes on it and the six on its
/// halves give one sum, up to 0.021 off the length: that sum is not taken for it. The second is beside
/// the first, where they don't.
#[test]
fn two_sums_that_agree_on_a_quartic_are_not_its_length() {
    let walls = [
        (1.0, 0.229_867_954_412_286_2, 10.047_125_637),
        (1.0, 0.23, 10.047_127_160),
        (2.0, 0.389_844_205_365_164_4, 10.165_855_868),
        (4.0, 0.526_548_994_349_397_1, 10.500_012_824),
    ]
    .map(|(a, b, long)| {
        let mut points = [0.0, 0.25, 0.5, 0.75, 1.0]
            .map(|t| [12.0, 9.5 * t, 0.0])
            .to_vec();
        let mut at = [12.0, 9.5, 0.0];
        for d in [1.0 - b, -1.0 + 3.0 * b, -1.0 - 3.0 * b, 1.0 + b] {
            at = [at[0] + a * d / 8.0, at[1] + 0.125, 0.0];
            points.push(at);
        }
        let knots = [[0.0; 5].as_slice(), &[9.5; 4], &[10.0; 5]].concat();
        let c = scx_nurbs::NurbsCurve::<3>::new(KnotVector::new(4, knots).unwrap(), points, None);
        let c = c.unwrap();
        let ends = [0.0, 10.0].map(|v| Point2::new(17.3, v));
        let len = read(&twisted(c.clone(), 0.0), Vec3::Z, ends).0.unwrap();
        assert!((len - long).abs() < 2e-9, "{a}, {b}: {len} for {long}");
        (format!("{a}, {b}"), c, 9.5, 10.0)
    });
    as_long_as_they_are(walls.to_vec());
}
