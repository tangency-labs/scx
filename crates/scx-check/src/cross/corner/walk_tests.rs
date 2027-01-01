// Written for solidcorex. Apache-2.0.
//! What the reads of the edges about a vertex cost, and how they end; and two faces that pass through
//! each other beside a side cut near the vertex. Each sheet is built from plain values.

use super::two_pass_tests::{Sheet, build, fan, knots, plane};
use super::*;
use crate::cross::{Found, Touching, bounds, pairs, run_pairs};
use scx_brep::{Document, Draft, EdgeGeom, FaceRecord, RegionId, ShellRecord, Use, VertexRecord};
use scx_curve::Circle;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Sphere;

/// Where the common side of [`plates`] is cut, past the vertex at the origin.
const CUTS: [f64; 3] = [1e-4, 2e-4, 3e-4];
/// How far out the runs are read: past every cut.
const REACH: f64 = 1e-3;

fn sheet(surface: Surface, ring: Vec<(f64, f64)>, holes: Vec<Vec<(f64, f64)>>) -> Sheet {
    Sheet {
        surface,
        ring,
        along: None,
        holes,
    }
}

/// The common side from `-1` to `1` along x, cut at the origin and at [`CUTS`].
fn side() -> Vec<(f64, f64)> {
    let xs = [-1.0, 0.0].into_iter().chain(CUTS).chain([1.0]);
    xs.map(|x| (x, 0.0)).collect()
}

/// Two square plates at a right angle, each with `holes` square holes, that share a cut side.
fn plates(holes: u32) -> (Brep, VertexId) {
    let hole = |k: u32, up: f64| {
        let (x, w) = (
            -0.9 + 1.8 * f64::from(k) / f64::from(holes),
            0.5 / f64::from(holes),
        );
        vec![(x, up), (x, up + w), (x + w, up + w), (x + w, up)]
    };
    let mut top = side();
    top.extend([(1.0, 1.0), (-1.0, 1.0)]);
    let mut under = side();
    under.reverse();
    under.extend([(-1.0, -1.0), (1.0, -1.0)]);
    build(vec![
        sheet(
            plane(Vec3::Z, Vec3::X),
            top,
            (0..holes).map(|k| hole(k, 0.4)).collect(),
        ),
        sheet(
            plane(Vec3::new(0.0, -1.0, 0.0), Vec3::X),
            under,
            (0..holes).map(|k| hole(k, -0.8)).collect(),
        ),
    ])
}

fn two(body: &Brep) -> [Face<'_>; 2] {
    let mut faces = body.faces();
    [faces.next().unwrap(), faces.next().unwrap()]
}

fn ball(body: &Brep, v: VertexId, budget: &mut Budget, stop: &Stop) -> Local {
    let [a, b] = two(body);
    let (ba, bb) = (bounds(a).unwrap(), bounds(b).unwrap());
    local(
        &mut KeptCorners::default(),
        body,
        [a, b],
        [a.surface(), b.surface()],
        [&ba, &bb],
        v,
        0.0,
        1e-5,
        0.0,
        0.0,
        &Trims::default(),
        budget,
        stop,
    )
}

/// What going through one of [`plates`] once costs: a unit for every 64 of its loops and uses.
fn setup(holes: u32) -> u64 {
    u64::from((1 + 8 + 5 * holes) / 64)
}

/// A side cut three times beside the vertex is read on to its end from each face. Each face is gone
/// through once, and after that a unit for each cut passed is the same with sixteen times the holes.
#[test]
fn a_cut_side_costs_its_cuts_and_each_face_once() {
    let mut balls = Vec::new();
    for holes in [40, 160, 640] {
        let (body, v) = plates(holes);
        let faces = two(&body);
        assert_eq!(faces[0].uses().count(), 8 + 4 * holes as usize);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut walk = Walk::new(&body, &mut budget, &stop);
        for paid in [2 * setup(holes) + 6, 6] {
            let before = walk.budget.charged();
            let on = run_on(&mut walk, faces, v, Point3::ORIGIN, REACH);
            assert!(walk.ended().is_ok());
            assert_eq!(on.len(), 6, "{holes}");
            assert_eq!(walk.budget.charged() - before, paid, "{holes}");
        }
        let mut budget = Budget::unlimited();
        let got = ball(&body, v, &mut budget, &stop);
        let Local::Ball { r, .. } = got else {
            panic!("{holes}: {got:?}")
        };
        balls.push((r, budget.charged() - 2 * setup(holes)));
        // the body was not made to sort the face's uses beside it
        assert!(!body.has_use_tables(), "{holes}");
    }
    assert_eq!(balls[0], balls[1]);
    assert_eq!(balls[0], balls[2]);
}

/// Going through a face costs the same whether or not its body has a table of its uses already, and with
/// the use that comes in at the vertex last in its loop.
#[test]
fn a_face_costs_the_same_on_a_body_that_was_read() {
    let mut top = vec![(0.0, 0.0)];
    top.extend([(1.0, 0.0), (1.0, 1.0)]);
    top.extend((1..640_u32).map(|k| (1.0 - f64::from(k) / 320.0, 1.0)));
    top.extend([(-1.0, 1.0), (-1.0, 0.0)]);
    let n = top.len() as u64;
    let (body, v) = build(vec![sheet(plane(Vec3::Z, Vec3::X), top, Vec::new())]);
    let f = body.faces().next().unwrap();
    assert_eq!(f.uses().last().unwrap().end().id(), v);
    let stop = Stop::new();
    let read = || {
        let mut budget = Budget::unlimited();
        let mut walk = Walk::new(&body, &mut budget, &stop);
        let u = walk.pass_uses(f, v).unwrap().1;
        assert_eq!(walk.use_of(f, u.edge()).unwrap().position(), u.position());
        (u.position(), budget.charged())
    };
    let cold = read();
    assert_eq!(cold, (n as usize - 1, (1 + n) / 64));
    assert!(!body.has_use_tables());
    let last = f.uses().last().unwrap().edge();
    assert_eq!(last.uses().count(), 1);
    assert!(body.has_use_tables());
    assert_eq!(read(), cold);
}

/// A face left after hundreds of others were removed is found and paid for like any other.
#[test]
fn a_face_of_a_body_with_many_faces_gone_costs_its_own_uses() {
    // squares in a row along x, the last with its corner at the origin
    let square = |k: u32| {
        let x = f64::from(k) - 300.0;
        let ring = vec![(x, 0.0), (x + 1.0, 0.0), (x + 1.0, 1.0), (x, 1.0)];
        sheet(plane(Vec3::Z, Vec3::X), ring, Vec::new())
    };
    let (body, _) = build((0..=300).map(square).collect());
    let left = body.faces().last().unwrap();
    let edges: Vec<_> = left.uses().map(|u| u.edge().id()).collect();
    let corners: Vec<_> = left.uses().map(|u| u.start().id()).collect();
    let mut d = body.clone().into_draft();
    for f in body.faces().filter(|f| f.id() != left.id()) {
        d.remove_face(f.id()).unwrap();
    }
    for e in body.edges().filter(|e| !edges.contains(&e.id())) {
        d.remove_edge(e.id()).unwrap();
    }
    for v in body.vertices().filter(|v| !corners.contains(&v.id())) {
        d.remove_vertex(v.id()).unwrap();
    }
    let (body, _) = d.finish(&Document::default()).unwrap();
    let f = body.faces().next().unwrap();
    assert_eq!(f.id(), left.id());
    let v = f.uses().map(Use::end).find(|v| v.point() == Point3::ORIGIN);
    let v = v.unwrap().id();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut walk = Walk::new(&body, &mut budget, &stop);
    assert!(walk.pass_uses(f, v).is_some());
    assert_eq!(budget.charged(), 0);
    assert!(!body.has_use_tables());
}

/// A grant that ends while a face is gone through or at any of the cuts ends the read there, as the
/// budget's end, and leaves the corner open; one unit more is enough.
#[test]
fn a_grant_that_ends_on_the_way_ends_the_read() {
    let (body, v) = plates(40);
    let stop = Stop::new();
    let need = 2 * setup(40) + 6;
    assert_eq!(need, 12);
    for grant in 0..=need {
        let mut budget = Budget::new(grant);
        let mut walk = Walk::new(&body, &mut budget, &stop);
        run_on(&mut walk, two(&body), v, Point3::ORIGIN, REACH);
        let ended = walk.ended();
        assert_eq!(
            matches!(ended, Err(Halt::Exhausted)),
            grant < need,
            "{grant}"
        );
        // nothing more is read, nor charged
        let more = walk.passes(two(&body)[0], v).is_some();
        assert_eq!(more, grant == need, "{grant}");
        assert_eq!(budget.charged(), need.min(grant + 1));
    }
    let mut whole = Budget::unlimited();
    let got = ball(&body, v, &mut whole, &stop);
    assert!(matches!(got, Local::Ball { .. }), "{got:?}");
    let need = whole.charged();
    for grant in 0..=need {
        let got = ball(&body, v, &mut Budget::new(grant), &stop);
        assert_eq!(
            matches!(got, Local::Ball { .. }),
            grant == need,
            "{grant}: {got:?}"
        );
    }
}

/// A read of a face that was cut short is not kept: the next walk of the run pays for the whole.
#[test]
fn a_face_cut_short_is_gone_through_again() {
    let (body, v) = plates(40);
    let ([f, _], stop, kept) = (two(&body), Stop::new(), std::sync::Arc::default());
    for (grant, paid) in [(1, 2), (100, setup(40)), (100, 0), (0, 0)] {
        let mut budget = Budget::new(grant);
        let mut walk = Walk::over(&kept, &body, &mut budget, &stop);
        assert_eq!(walk.pass_uses(f, v).is_some(), grant != 1, "{grant}");
        assert_eq!(budget.charged(), paid, "{grant}");
    }
}

/// A stop set before the read charges nothing; one set while a face is gone through ends it at the next
/// unit, and one set later at the next vertex.
#[test]
fn a_stop_on_the_way_ends_the_read() {
    let (body, v) = plates(160);
    let [a, _] = two(&body);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut walk = Walk::new(&body, &mut budget, &stop);
    let mut seen = 0;
    let uses = a.uses().inspect(|_| {
        seen += 1;
        if seen == 200 {
            stop.set();
        }
    });
    assert!(walk.gone_through(uses).is_none());
    assert!(matches!(walk.ended(), Err(Halt::Cancelled)));
    // the 200th use is the 249th read, in the 49th loop: three units, and no fourth at the 256th read
    assert_eq!((seen, budget.charged()), (205, 3));

    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut walk = Walk::new(&body, &mut budget, &stop);
    let (out, _) = walk.pass_uses(a, v).unwrap();
    let next = walk.through(out.edge(), out.end().id()).unwrap();
    stop.set();
    let far = next
        .ends()
        .into_iter()
        .find(|&x| x != out.end().id())
        .unwrap();
    assert!(walk.through(next, far).is_none());
    assert!(matches!(walk.ended(), Err(Halt::Cancelled)));
    assert_eq!(budget.charged(), 2 * setup(160) + 1);
    let mut budget = Budget::unlimited();
    assert!(matches!(ball(&body, v, &mut budget, &stop), Local::Open));
    assert_eq!(budget.charged(), 0);
    let found = run_pairs(&body, &pairs(&body), Touching::Unasked, &mut budget, &stop);
    assert!(matches!(found, Err(crate::CheckError::Cancelled)));
}

/// The part of a unit ball between two meridians, on a chart with its poles at the ball's: `n`
/// collapsed edges one after another at the north pole and one at the south. The loop starts `from` uses
/// on from the meridian that goes up.
fn wedge(n: usize, from: usize) -> (Brep, VertexId) {
    let (doc, mut d) = (Document::default(), Draft::new());
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let [south, north] = [-1.0, 1.0].map(|z| {
        let at = Point3::new(0.0, 0.0, z);
        d.add_vertex(VertexRecord::new(at)).unwrap()
    });
    let one = Length::from_mm(1.0);
    let mut meridian = |at: f64| {
        let (s, c) = fmath::sin_cos(at);
        let out = Vec3::new(c, s, 0.0);
        let frame = Frame::new(Point3::ORIGIN, out.cross(Vec3::Z), out).unwrap();
        let quarter = core::f64::consts::FRAC_PI_2;
        let shape = EdgeShape::Curve {
            curve: Curve::Circle(Circle::new(frame, one, Sense::Forward).unwrap()),
            interval: Extent1d::new(-quarter, quarter).unwrap(),
        };
        d.add_edge(EdgeGeom::new(shape, [south, north])).unwrap()
    };
    let (up, down) = (meridian(1.1), meridian(0.3));
    let mut point = |v| {
        let shape = EdgeGeom::new(EdgeShape::Collapsed, [v, v]);
        (d.add_edge(shape).unwrap(), Sense::Forward)
    };
    let mut uses = vec![(up, Sense::Forward)];
    uses.extend((0..n).map(|_| point(north)));
    uses.extend([(down, Sense::Reversed), point(south)]);
    uses.rotate_left(from);
    let ball = Surface::Sphere(Sphere::new(Frame::WORLD, one, Sense::Forward).unwrap());
    let loops = d.exact_loops(&ball, &[uses], &doc).unwrap();
    d.add_face(FaceRecord::new(ball, [shell, shell], loops))
        .unwrap();
    let (body, _) = d.finish(&doc).map_err(|e| e.cause).unwrap();
    (body, north)
}

/// A run of collapsed edges at a pole is paid for like other uses and read once, also where the loop
/// starts inside it: a grant that ends in it or a stop set in it ends the read there, and the pass
/// found is had again for nothing.
#[test]
fn a_run_of_collapsed_edges_at_a_pole_is_paid_for() {
    let mut cut = 0;
    for (n, units) in [(160, 2), (640, 10), (2560, 40)] {
        // from the meridian; inside the run; from the meridian that goes down
        for from in [0, 1 + n / 2, 1 + n] {
            let (body, north) = wedge(n, from);
            let f = body.faces().next().unwrap();
            assert_eq!(f.uses().count(), n + 3);
            let (kept, stop) = (std::sync::Arc::default(), Stop::new());
            for grant in [0, units / 2, units - 1] {
                let mut budget = Budget::new(grant);
                let mut walk = Walk::over(&kept, &body, &mut budget, &stop);
                assert!(walk.passes(f, north).is_none());
                assert!(matches!(walk.ended(), Err(Halt::Exhausted)), "{n} {grant}");
                assert_eq!(budget.charged(), grant + 1, "{n}");
            }
            for paid in [units, 0] {
                let mut budget = Budget::new(paid);
                let mut walk = Walk::over(&kept, &body, &mut budget, &stop);
                let (w, u) = walk.pass_uses(f, north).unwrap();
                assert!(walk.ended().is_ok());
                let place = |k: usize| (k + n + 3 - from) % (n + 3);
                assert_eq!((u.position(), w.position()), (place(0), place(n + 1)));
                assert_eq!(budget.charged(), paid, "{n}");
            }
            let mut seen = 0;
            let uses = f.uses().inspect(|_| {
                seen += 1;
                if seen == 100 {
                    stop.set();
                }
            });
            let mut budget = Budget::unlimited();
            let mut walk = Walk::new(&body, &mut budget, &stop);
            assert!(walk.gone_through(uses).is_none());
            assert!(matches!(walk.ended(), Err(Halt::Cancelled)));
            // the loop and 127 uses
            assert_eq!((seen, budget.charged()), (127, 1));
            cut += 1;
        }
    }
    assert_eq!(cut, 9);
}

/// The use of an edge where 600 faces meet is looked for among its fins, 256 to a unit.
#[test]
fn an_edge_of_many_faces_is_paid_for() {
    let page = |k: u32| {
        let (s, c) = fmath::sin_cos(-core::f64::consts::TAU * f64::from(k) / 600.0);
        let out = Vec3::new(c, s, 0.0);
        // round the common side in the order of its fins: the first runs down it, the others up
        let (n, low) = if k == 0 {
            (out.cross(Vec3::Z), 0.0)
        } else {
            (Vec3::Z.cross(out), -1.0)
        };
        let ring = [(0.0, low), (1.0, low), (1.0, low + 1.0), (0.0, low + 1.0)];
        sheet(plane(n, out), ring.to_vec(), Vec::new())
    };
    let (body, _) = build((0..600).map(page).collect());
    let side = body.edges().find(|e| e.fins().len() == 600).unwrap();
    let f = body.face(side.fins().last().unwrap().face).unwrap();
    let stop = Stop::new();
    for grant in [1, 2] {
        let mut budget = Budget::new(grant);
        let mut walk = Walk::new(&body, &mut budget, &stop);
        let found = walk.use_of(f, side).map(|u| u.edge().id());
        assert_eq!(found, (grant == 2).then_some(side.id()));
        assert_eq!(walk.ended().is_ok(), grant == 2);
        assert_eq!(budget.charged(), 2);
    }
}

/// At a tip where many faces meet, a face's pass costs nothing for the others. A search of the tip for a
/// seam pays for the edges there, 256 to a unit.
#[test]
fn a_tip_of_many_faces_is_paid_for() {
    for (sides, units) in [(300_u32, 1), (1200, 4)] {
        let at = |k: u32| {
            let (s, c) =
                fmath::sin_cos(core::f64::consts::TAU * f64::from(k % sides) / f64::from(sides));
            Vec3::new(c, s, 1.0)
        };
        let faces = (0..sides).map(|k| {
            let (p, q) = (at(k), at(k + 1));
            let n = p.cross(q);
            let y = Vec3::from(n.normalized().unwrap()).cross(Vec3::from(p.normalized().unwrap()));
            let x = Vec3::from(p.normalized().unwrap());
            let corners = [p, q].map(|c| (c.dot(x), c.dot(y)));
            sheet(
                plane(n, p),
                vec![(0.0, 0.0), corners[0], corners[1]],
                Vec::new(),
            )
        });
        let (body, tip) = build(faces.collect());
        let f = body.faces().last().unwrap();
        let stop = Stop::new();
        for grant in [units - 1, units] {
            let mut budget = Budget::new(grant);
            let mut walk = Walk::new(&body, &mut budget, &stop);
            assert_eq!(walk.passes(f, tip).map(|p| p.len()), Some(1), "{sides}");
            assert_eq!(walk.budget.charged(), 0, "{sides}");
            assert!(!walk.seam_ends_at(f, tip));
            assert_eq!(walk.ended().is_ok(), grant == units, "{sides}");
            assert_eq!(budget.charged(), units, "{sides}");
        }
    }
}

/// A face that passes a vertex more than twice is given up, whatever comes after the third pass.
#[test]
fn a_third_pass_is_given_up() {
    let wedges: Vec<_> = (0..600)
        .map(|k| (0.6 * f64::from(k), 0.6 * f64::from(k) + 0.3))
        .collect();
    let (body, v) = build(vec![fan(plane(Vec3::Z, Vec3::X), &wedges)]);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut walk = Walk::new(&body, &mut budget, &stop);
    let f = body.faces().next().unwrap();
    assert!(walk.passes(f, v).is_none());
    assert!(walk.ended().is_ok());
    let all = (f.loops().count() + f.uses().count()) as u64;
    assert_eq!(budget.charged(), all / 64);
}

/// A plate on `z = 0` and a face over it that share a straight side along x, cut at the origin and
/// `hair` past it. The face's height is `4 d y (y - c) / c^2`, `d` and `c` in millionths `DEEP` and `WIDE`: it goes `d` under the
/// plate, deepest at `y = c / 2`, and comes back up through it at `y = c`, so far from the side.
fn dipping<const DEEP: u32, const WIDE: u32>(hair: f64) -> Found {
    let (d, c) = (1e-6 * f64::from(DEEP), 1e-6 * f64::from(WIDE));
    let k = 4.0 * d / (c * c);
    // Over `x = -u`, so that the side runs the other way; the heights are those of `k y (y - c)`.
    let heights = [0.0, -0.5 * k * c, k * (1.0 - c)];
    let pts = [1.0, -1.0].into_iter().flat_map(|x| {
        let rows = [0.0, 0.5, 1.0].into_iter().zip(heights);
        rows.map(move |(y, z)| [x, y, z])
    });
    let net = Net::new(2, 3, pts.collect()).unwrap();
    let over = NurbsSurface::new(knots(1, -1.0, 1.0), knots(2, 0.0, 1.0), net, None).unwrap();
    let mut low: Vec<_> = [-1.0, 0.0, hair, 1.0].map(|x| (x, 0.0)).to_vec();
    let mut up: Vec<_> = low.iter().rev().map(|&(x, y)| (-x, y)).collect();
    for ring in [&mut low, &mut up] {
        ring.extend([(1.0, 1.0), (-1.0, 1.0)]);
    }
    let along = |p: Point2| {
        let c = 1e-6 * f64::from(WIDE);
        let k = 4e-6 * f64::from(DEEP) / (c * c);
        [-Vec3::X, Vec3::new(0.0, 1.0, k * (2.0 * p.y - c))]
    };
    let over = Sheet {
        surface: Surface::Nurbs(over.into()),
        ring: up,
        along: Some(along),
        holes: Vec::new(),
    };
    let (body, _) = build(vec![sheet(plane(Vec3::Z, Vec3::X), low, Vec::new()), over]);
    run_pairs(
        &body,
        &pairs(&body),
        Touching::Unasked,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// A face that dips under its neighbour beside a straight side cut near the vertex: a tenth under the
/// resolution deep the pair is clean, a tenth over it the crossing is found, wherever the cut is.
#[test]
fn a_dip_beside_a_cut_straight_side_is_found_past_the_resolution() {
    let is_crossing = |f: &crate::Finding| matches!(f, crate::Finding::FacesCross { .. });
    for hair in [1.2e-5, 1e-4, 1e-3] {
        for (shallow, deep) in [
            (dipping::<9, 10_000>(hair), dipping::<11, 10_000>(hair)),
            (dipping::<9, 2_000>(hair), dipping::<11, 2_000>(hair)),
        ] {
            assert!(shallow.list.is_empty(), "{hair:e}: {:?}", shallow.list);
            assert!(
                shallow.undecided.is_empty(),
                "{hair:e}: {:?}",
                shallow.undecided
            );
            assert!(
                deep.list.iter().any(is_crossing),
                "{hair:e}: {:?}",
                deep.undecided
            );
        }
    }
}
