// Written for solidcorex. Apache-2.0.
//! What [`Clear`] must leave undecided: a net read past its knots, and a plane whose own points
//! round by more than the gap (PF8400, review 1286J).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::{Brep, Document};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Plane;

use super::*;

/// The bilinear net with the corners `at(u, v)` at the ends of the knots `u` and `v`.
fn bilinear(u: [f64; 2], v: [f64; 2], at: impl Fn(f64, f64) -> [f64; 3]) -> NurbsSurface<3> {
    let knots = |[a, b]: [f64; 2]| KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let points = u.iter().flat_map(|&u| v.map(|v| at(u, v))).collect();
    NurbsSurface::new(knots(u), knots(v), Net::new(2, 2, points).unwrap(), None).unwrap()
}

/// One face, `surface` over `uv`, whose image there is `net`.
fn sheet(surface: &Surface, net: &NurbsSurface<3>, uv: Extent2d) -> Brep {
    let loops = box_loops(&uv).unwrap();
    let (budget, doc) = (&mut Budget::unlimited(), Document::default());
    iso_sheet(surface, net, loops, true, budget, doc).unwrap().0
}

/// `body` with its edges and vertices recorded to 1e-4.
fn loose(body: &Brep) -> Brep {
    let mut d = body.edit();
    let record = || {
        let acc = Accuracy::new(Length::from_mm(1e-4)).unwrap();
        let basis = Basis::Measured;
        Some(Arc::new(Recorded { acc, basis }))
    };
    for e in body.edges().map(Edge::id).collect::<Vec<_>>() {
        d.edge_mut(e).unwrap().accuracy = record();
    }
    for v in body.vertices().map(Vertex::id).collect::<Vec<_>>() {
        d.vertex_mut(v).unwrap().accuracy = record();
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Whether the one faces of `a` and `b` are clear, the same in either order.
fn clear(a: &Brep, b: &Brep) -> bool {
    let ask = |a: &Brep, b: &Brep| {
        let ops = Operands { a, b };
        let pair = [(
            a.faces().next().unwrap().id(),
            b.faces().next().unwrap().id(),
        )];
        let touched = Touched::of(ops, &pair);
        let (mut readings, budget) = (Readings::default(), &mut Budget::unlimited());
        let clear = Clear::of(
            ops,
            &touched,
            &pair,
            &Given::NONE,
            &mut readings,
            budget,
            &Stop::new(),
        )
        .unwrap();
        clear.faces(pair[0].0, pair[0].1)
    };
    let found = ask(a, b);
    assert_eq!(found, ask(b, a), "the order decides");
    found
}

fn over(u: [f64; 2], v: [f64; 2]) -> Extent2d {
    Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap()
}

/// The plane z = 0 over [-3, 3] squared.
fn floor() -> Brep {
    let net = bilinear([-3.0, 3.0], [-3.0, 3.0], |u, v| [u, v, 0.0]);
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    sheet(&plane, &net, over([-3.0, 3.0], [-3.0, 3.0]))
}

/// S(u, v) = (u, v, 2e-5 (1 + u)) on the knots 0 and 1 stands 2e-5 to 4e-5 over the floor there,
/// and a face of it over the knots is clear. On to u = -1.5 it passes through the floor at u = -1,
/// though no control point is nearer than 2e-5, and its heights say so. (No body has such a face
/// today: one that runs past the knots of a net is refused when it is finished.)
#[test]
fn a_net_is_read_past_its_knots_as_it_goes_on_there() {
    let net = bilinear([0.0, 1.0], [0.0, 1.0], |u, v| [u, v, 2e-5 * (1.0 + u)]);
    let surface = Surface::Nurbs(Arc::new(net.clone()));
    let within = over([0.0, 1.0], [0.0, 1.0]);
    assert!(clear(&loose(&sheet(&surface, &net, within)), &floor()));

    let h = height_over(&surface, &within, Vec3::Z).unwrap();
    assert!(
        (h.lo - 2e-5).abs() < 1e-15 && (h.hi - 4e-5).abs() < 1e-15,
        "{h:?}"
    );
    let past = over([-1.5, 1.0], [0.0, 1.0]);
    let h = height_over(&surface, &past, Vec3::Z).unwrap();
    assert!(h.lo <= -1e-5 && h.hi >= 4e-5 && h.hi - h.lo < 1e-4, "{h:?}");
}

/// A net 1.35e-5 / sqrt 2 = 9.546e-6 off the plane x + y = 0, under the resolution. With the
/// plane's frame started 2^35 out along it, a height taken from that origin reads 1.144e-5 at every
/// control point, past it. The pair is clear by neither frame. At 2.5e-5 off it is clear by the
/// near one; the far one's own points round by too much to tell.
#[test]
fn a_plane_that_starts_far_off_is_not_read_closer_than_it_rounds() {
    let n = Vec3::new(1.0, 1.0, 0.0);
    for (off, near) in [(1.35e-5, false), (2.5e-5, true)] {
        let net = bilinear([0.0, 1.0], [0.0, 1.0], |i, z| [i + off, -i, z]);
        let tool = Surface::Nurbs(Arc::new(net.clone()));
        let tool = loose(&sheet(&tool, &net, over([0.0, 1.0], [0.0, 1.0])));
        for far in [0.0, 34_359_738_368.0] {
            let origin = Point3::new(far, -far, 0.0);
            let plane = Plane::new(Frame::new(origin, n, Vec3::new(1.0, -1.0, 0.0)).unwrap());
            if far > 0.0 && !near {
                let unit = plane.frame().z().as_vec();
                let naive = (Point3::new(off, 0.0, 0.0) - origin).dot(unit);
                assert!(naive > 1.1e-5, "the control no longer reads wrong: {naive}");
            }
            // the uv of (0, 0, 0) is (-far sqrt 2, 0)
            let u = -far * core::f64::consts::SQRT_2;
            let uv = over([u - 3.0, u + 3.0], [-3.0, 3.0]);
            let image = plane.to_nurbs(&uv).unwrap();
            let wall = sheet(&Surface::Plane(plane), &image, uv);
            assert_eq!(
                clear(&tool, &wall),
                near && far == 0.0,
                "off {off} far {far}"
            );
        }
    }
}

/// The look at a strip exactly the resolution wide: between the sides of a cube and of a larger one that face
/// the same way, none between those of two alike whose other sides are flush. The same either way round, paid
/// to the unit, its budget and its stop heard as themselves.
#[test]
fn a_strip_the_resolution_wide_is_paid_for() {
    use scx_testkit::bodies::made::block;
    let at = |[x, y, z]: [f64; 3]| {
        Frame::new(
            Point3::new(x, y, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
    };
    let cube = |place: [f64; 3], size: f64| {
        let size = [size; 3].map(Length::from_mm);
        block(&at(place).unwrap(), size, &Document::default())
            .unwrap()
            .body
    };
    for (gap, past, two) in [
        (0.9999e-5, 1.0, false),
        (1e-5, 1.0, true),
        (1e-5, 0.0, false),
        (2e-5, 1.0, false),
    ] {
        let (a, b) = (
            cube([0.0; 3], 10.0),
            cube([gap, -past, -past], 10.0 + 2.0 * past),
        );
        for (a, b) in [(&a, &b), (&b, &a)] {
            let ops = Operands { a, b };
            let faces = |b: &Brep| b.faces().map(Face::id).collect::<Vec<_>>();
            let pairs: Vec<_> = (faces(a).into_iter())
                .flat_map(|f| faces(b).into_iter().map(move |g| (f, g)))
                .collect();
            let touched = Touched::of(ops, &pairs);
            let ask = |budget: &mut Budget, stop: &Stop| {
                Clear::of(
                    ops,
                    &touched,
                    &pairs,
                    &Given::NONE,
                    &mut Readings::default(),
                    budget,
                    stop,
                )
            };
            let mut budget = Budget::unlimited();
            let clear = ask(&mut budget, &Stop::new()).unwrap();
            assert_eq!(!clear.is_empty(), two, "{gap} {past}");
            let used = budget.used();
            assert_eq!(ask(&mut Budget::new(used), &Stop::new()).unwrap(), clear);
            if two {
                let short = ask(&mut Budget::new(used - 1), &Stop::new());
                assert!(
                    matches!(short, Err(BooleanError::Exhausted { .. })),
                    "{short:?}"
                );
            }
            let stop = Stop::new();
            stop.set();
            assert!(matches!(
                ask(&mut Budget::unlimited(), &stop),
                Err(BooleanError::Cancelled)
            ));
        }
    }
}

/// Every pair is looked at for a strip and paid for, those with none too: one more unit for every 64 pairs that
/// do not face alike, five for every 64 that do, on 64 pairs as on 4 and 16 times as many. No smaller grant answers.
#[test]
fn each_pair_looked_at_for_a_strip_is_paid_for() {
    use scx_testkit::bodies::made::block;
    let cube = |x: f64| {
        let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let size = [10.0; 3].map(Length::from_mm);
        block(&at, size, &Document::default()).unwrap().body
    };
    let (a, b) = (cube(0.0), cube(5.0));
    let ops = Operands { a: &a, b: &b };
    let side = |b: &Brep, n: Vec3| {
        let found = b.faces().find(|&f| facing(f).unwrap().dot(n) > 0.5);
        found.unwrap().id()
    };
    for (g, units) in [(Vec3::X, 5), (Vec3::Y, 1)] {
        let pair = (side(&a, Vec3::X), side(&b, g));
        let touched = Touched::of(ops, &[pair]);
        for blocks in [1, 4, 16] {
            let pairs = vec![pair; 64 * blocks];
            let ask = |budget: &mut Budget| {
                let readings = &mut Readings::default();
                let given = &Given::NONE;
                Clear::of(ops, &touched, &pairs, given, readings, budget, &Stop::new())
            };
            let mut budget = Budget::unlimited();
            assert!(ask(&mut budget).unwrap().is_empty());
            let used = budget.used();
            assert_eq!(used, units * blocks as u64, "{g:?}");
            assert!(ask(&mut Budget::new(used)).is_ok());
            for less in 0..used {
                let short = ask(&mut Budget::new(less));
                assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
            }
        }
    }
}

/// A unit for each pair before it is looked at, and a look at the stop every [`BLOCK`] of them within a row too: a stop
/// set at any pair ends the walk in that block.
#[test]
fn a_stop_within_a_long_row_ends_the_walk_there() {
    let (xs, ys) = ([0_usize; 3], vec![0_usize; 1000]);
    for at in [1, 255, 256, 257, 700, 1000, 1001, 2999] {
        let (stop, budget) = (Stop::new(), &mut Budget::unlimited());
        let mut seen = 0;
        let walk = any_pair(&xs, &ys, &mut |n| pay(n, budget, &stop), |_, _| {
            seen += 1;
            if seen == at {
                stop.set();
            }
            false
        });
        // a row's last block is short
        let ends = [256, 512, 768, 1000].map(|k| (at - 1) / 1000 * 1000 + k);
        let end = ends.into_iter().find(|&end| end >= at).unwrap();
        assert_eq!(seen, end, "{at}");
        assert_eq!(budget.used(), end as u64);
        if end < 3000 {
            assert!(matches!(walk, Err(BooleanError::Cancelled)), "{at}");
        } else {
            assert!(!walk.unwrap(), "no block is left to ask the stop at");
        }
    }
    let budget = &mut Budget::unlimited();
    let none: [usize; 0] = [];
    let walk = any_pair(&xs, &none, &mut |n| pay(n, budget, &Stop::new()), |_, _| {
        true
    });
    assert!(!walk.unwrap() && budget.used() == 0);
}

/// The prism of `n` sides and circumradius `r` about z, from z = -1 to `top`.
fn prism(n: u32, r: f64, top: f64) -> Brep {
    use scx_planar::{Region, Segment};
    use scx_testkit::bodies::made::{Span, extrude};
    let at = |k: u32| {
        let t = core::f64::consts::TAU * f64::from(k % n) / f64::from(n);
        Point2::new(r * scx_num::fmath::cos(t), r * scx_num::fmath::sin(t))
    };
    let doc = Document::default();
    let sides = (0..n).map(|k| Segment::line(at(k), at(k + 1))).collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(-1.0), Length::from_mm(top));
    extrude(&region, &Frame::WORLD, span, &doc).unwrap().body
}

/// The face of `b` that faces along `n`.
fn facing_along(b: &Brep, n: Vec3) -> FaceId {
    let found = b
        .faces()
        .find(|&f| facing(f).is_some_and(|m| m.dot(n) > 0.999_999));
    found.unwrap().id()
}

/// Two rims of many sides with no corner of either beside a side of the other, and the walls about them, none flush:
/// the whole products are walked. No more than [`BLOCK`] pairs are looked at between two looks at the stop, and one
/// that is set anywhere on the way is heard at the next, as a stop; a short grant as a spent budget.
#[test]
fn a_stop_in_the_middle_of_two_large_rims_is_heard() {
    type Walk<'a> =
        &'a dyn Fn(&mut dyn FnMut(u64) -> Result<(), BooleanError>) -> Result<bool, BooleanError>;
    let n = 300_u32;
    let (a, b) = (prism(n, 10.0, 0.0), prism(n, 11.0, 1e-5));
    let (fa, fb) = (facing_along(&a, Vec3::Z), facing_along(&b, Vec3::Z));
    let (pa, pb) = (
        Parts::of(a.face(fa).unwrap()),
        Parts::of(b.face(fb).unwrap()),
    );
    let ops = Operands { a: &a, b: &b };
    let reach = ops.coincidence(None, None);
    let walks: [(&str, Walk<'_>); 3] = [
        ("a against b", &|mut charge| {
            skewed((&a, &pa), (&b, &pb), Vec3::Z, reach, &mut charge)
        }),
        ("b against a", &|mut charge| {
            skewed((&b, &pb), (&a, &pa), Vec3::Z, reach, &mut charge)
        }),
        ("the walls", &|mut charge| {
            flush(ops, [(fa, &pa), (fb, &pb)], 0.9e-5, &mut charge)
        }),
    ];
    let pairs = u64::from(n) * u64::from(n);
    for (what, walk) in walks {
        let (stop, budget) = (Stop::new(), &mut Budget::unlimited());
        let mut most = 0;
        let found = walk(&mut |n| {
            most = most.max(n);
            pay(n, budget, &stop)
        });
        assert!(!found.unwrap(), "{what}");
        let all = budget.used();
        assert!(all >= pairs, "{what}: {all} for {pairs} pairs");
        assert!(most <= BLOCK as u64, "{what}: {most} between two looks");
        for share in 0..8 {
            // set while the block past `from` is walked
            let from = all / 8 * share;
            let (stop, budget) = (Stop::new(), &mut Budget::unlimited());
            let mut asked_after = 0;
            let ended = walk(&mut |n| {
                asked_after += u32::from(stop.is_set());
                pay(n, budget, &stop)?;
                if budget.used() > from {
                    stop.set();
                }
                Ok(())
            });
            assert!(
                matches!(ended, Err(BooleanError::Cancelled)),
                "{what} {from}"
            );
            assert_eq!(asked_after, 1, "{what} {from}");
            assert!(budget.used() <= from + BLOCK as u64, "{what} {from}");
            let budget = &mut Budget::new(from);
            let short = walk(&mut |n| pay(n, budget, &Stop::new()));
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{what} {from}"
            );
        }
        let budget = &mut Budget::new(all);
        assert!(
            !walk(&mut |n| pay(n, budget, &Stop::new())).unwrap(),
            "{what}"
        );
    }
}

/// A face with many inner loops beside a strip is paid for loop by loop: the work grows with the loops, four times
/// the holes four times more, and every eighth of it is no grant.
#[test]
fn a_face_with_many_holes_is_paid_for_by_its_loops() {
    use scx_testkit::bodies::made::{Hole, block, plate};
    let doc = Document::default();
    let mm = Length::from_mm;
    let tool = block(&Frame::WORLD, [mm(10.0), mm(10.0), mm(5.0)], &doc);
    let tool = tool.unwrap().body;
    let used = [0_u32, 16, 64].map(|n| {
        let holes: Vec<Hole> = (0..n)
            .map(|k| Hole {
                centre: [20.0 + 4.0 * f64::from(k), 20.0],
                radius: 1.0,
            })
            .collect();
        let at = Frame::new(Point3::new(-10.0, -10.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let body = plate(&at, [300.0, 40.0], mm(6.0 - 1e-5), &holes, &doc);
        let body = body.unwrap().body;
        let pair = (facing_along(&body, Vec3::Z), facing_along(&tool, Vec3::Z));
        let ops = Operands { a: &body, b: &tool };
        let touched = Touched::of(ops, &[pair]);
        let ask = |budget: &mut Budget, stop: &Stop| {
            let readings = &mut Readings::default();
            Clear::of(ops, &touched, &[pair], &Given::NONE, readings, budget, stop)
        };
        let budget = &mut Budget::unlimited();
        assert!(!ask(budget, &Stop::new()).unwrap().is_empty(), "{n} holes");
        let used = budget.used();
        assert!(ask(&mut Budget::new(used), &Stop::new()).is_ok());
        for less in (0..8).map(|k| used * k / 8).chain([used - 1]) {
            let short = ask(&mut Budget::new(less), &Stop::new());
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{less}"
            );
        }
        used
    });
    let (few, many) = (used[1] - used[0], used[2] - used[0]);
    assert!(few >= 16, "{used:?}");
    assert!(many >= 3 * few && many <= 5 * few, "{used:?}");
}

/// Two edges that meet beside the end of each, the ends two places: the contact is at the end it is nearer to and off
/// the other, whichever operand comes first, with loose records too. As near to both, it is off both.
#[test]
fn a_contact_beside_two_ends_is_off_the_farther_one() {
    use crate::contact::Member;
    use scx_testkit::bodies::made::block;
    let cube = |x: f64| {
        let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        block(&at, [10.0; 3].map(Length::from_mm), &Document::default())
            .unwrap()
            .body
    };
    // the edge from the corner at (x, 0, 0) along the axis `along`, and its place there
    let edge = |b: &Brep, x: f64, along: Vec3, far: f64| {
        let corner = Point3::new(x, 0.0, 0.0);
        let found = b.edges().find(|e| {
            let ends = e.ends().map(|v| b.vertex(v).unwrap().point());
            let at = |p: Point3| ends.iter().any(|q| q.distance(p) < 1e-9);
            at(corner) && at(corner + along * 10.0)
        });
        let edge = found.unwrap().id();
        let point = corner + along * far;
        let on = On::Edge { edge, t: far };
        Member { on, point }
    };
    let round = {
        let body = cube(0.0);
        let ops = Operands { a: &body, b: &body };
        ops.coincidence(None, None) - body.resolution().zone().mm()
    };
    for (wide, far, [mine, theirs]) in [
        // at its own end exactly, and the other edge's foot beside that one's end
        (false, [0.0, 1e-5], [false, true]),
        (false, [1e-5, 0.0], [true, false]),
        (false, [0.3e-5, 0.8e-5], [false, true]),
        (false, [0.8e-5, 0.3e-5], [true, false]),
        (false, [0.7e-5, 0.7e-5], [true, true]),
        (false, [0.7e-5, 0.7e-5 + 0.5 * round], [true, true]),
        // a loose rim: its record reaches farther than the resolution
        (true, [5e-5, 0.0], [true, false]),
        (true, [0.0, 1e-5], [false, true]),
        (true, [5e-5, 1e-5], [true, false]),
    ] {
        let (a, b) = (cube(0.0), cube(1e-5));
        let a = if wide { loose(&a) } else { a };
        let one = edge(&a, 0.0, Vec3::Y, far[0]);
        let two = edge(&b, 1e-5, Vec3::Z, far[1]);
        let pairs = a
            .faces()
            .flat_map(|f| b.faces().map(move |g| (f.id(), g.id())));
        let pairs: BTreeSet<_> = pairs.collect();
        for (swapped, want) in [(false, [mine, theirs]), (true, [theirs, mine])] {
            let (ops, members, pairs) = if swapped {
                let pairs = pairs.iter().map(|&(f, g)| (g, f)).collect();
                (Operands { a: &b, b: &a }, [two, one], pairs)
            } else {
                (Operands { a: &a, b: &b }, [one, two], pairs.clone())
            };
            let clear = Clear {
                pairs,
                ..Clear::default()
            };
            let [m, t] = members;
            let mut contacts = [Contact::of(Side::A, m, t, 1e-4, false)];
            let budget = &mut Budget::unlimited();
            let off = clear.off_ends(ops, &mut contacts, budget, &Stop::new());
            off.unwrap();
            assert_eq!(contacts[0].off_end, want, "{wide} {far:?} {swapped}");
            // nothing proved clear, nothing marked
            let mut contacts = [Contact::of(Side::A, m, t, 1e-4, false)];
            let none = Clear::default().off_ends(ops, &mut contacts, budget, &Stop::new());
            none.unwrap();
            assert_eq!(contacts[0].off_end, [false; 2]);
        }
    }
}
