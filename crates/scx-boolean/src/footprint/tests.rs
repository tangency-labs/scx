// Written for solidcorex. Apache-2.0.
//! What walls show a film beside them: where in space they are asked, not where their frames'
//! origins lie nor where they are trimmed.
#![allow(clippy::unwrap_used)]

use scx_brep::Document;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_surface::{Cylinder, Plane};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

use super::*;

/// A rod of radius `r` along `z`, its origin at `from` along the axis through `at`.
fn rod(at: Point3, z: Vec3, r: f64, from: f64) -> Cylinder {
    let f = Frame::new(at + z * from, z, Vec3::Y).unwrap();
    Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap()
}

/// The box from `lo` to `hi`.
fn over(lo: [f64; 3], hi: [f64; 3]) -> Extent3d {
    let p = |a: [f64; 3]| Point3::new(a[0], a[1], a[2]);
    Extent3d::from_corners(p(lo), p(hi)).unwrap()
}

/// What a wall shows the plane or rod `on` in closed form.
fn read(on: &Surface, wall: &Surface, band: f64, trim: &Extent3d) -> f64 {
    by_lean(on, wall, band, trim).unwrap()
}

/// t2's rod (1232E): its axis rises 1e-6 and passes the plane at the frame's origin, a kilometre
/// from the trim, where it stands 0.99999 over the plane. There 1e-5 of height moves each side
/// by 0.00185 over all of its length of 8, and the bound holds that wherever along the axis the
/// origin lies.
#[test]
fn a_rod_trimmed_far_from_its_origin_is_read_at_its_trim() {
    let rise: f64 = 1e-6;
    let z = Vec3::new((1.0 - rise * rise).sqrt(), 0.0, rise);
    let on = Surface::Plane(Plane::new(Frame::WORLD));
    let trim = over([999_986.0, -1.0, -0.1], [999_994.0, 1.0, 2.0]);
    let side = |h: f64| (1.0 - h * h).sqrt();
    let moved = side(0.99998) - side(0.99999);
    assert!(moved > 0.00185);
    let at = |from: f64| {
        let wall = Surface::Cylinder(rod(Point3::ORIGIN, z, 1.0, from));
        read(&on, &wall, 2e-5, &trim)
    };
    let (far, near) = (at(0.0), at(999_990.0));
    let want = 2.0 * 8.0 * moved;
    assert!(far >= want && near >= want, "{far} {near} {want}");
    assert!((far - near).abs() <= 1e-6 * near, "{far} {near}");
}

/// The same for a rod beside a rod whose axes turn 1e-6 apart: 3 between them at the trim, 2 at
/// the far origins.
#[test]
fn a_rod_beside_a_rod_is_read_at_its_trim() {
    let on = Surface::Cylinder(rod(Point3::ORIGIN, Vec3::X, 2.0, 0.0));
    let turn: f64 = 1e-6;
    let z = Vec3::new((1.0 - turn * turn).sqrt(), turn, 0.0);
    let trim = over([999_996.0, 1.0, -2.0], [1_000_004.0, 5.0, 2.0]);
    let at = |from: f64| {
        let wall = Surface::Cylinder(rod(Point3::new(0.0, 2.0, 0.0), z, 2.0, from));
        read(&on, &wall, 2e-5, &trim)
    };
    let (far, near) = (at(0.0), at(1e6));
    assert!((far - near).abs() <= 1e-6 * near, "{far} {near}");
}

/// t2's first control (1234X): a unit rod that rises 1e-7, its foot on z = 0 only from x 0 to
/// 0.1, beside a face at 9e-6. The film goes on under the rod to x 90. Its volume is counted by
/// columns: the rod stands `a (x - 0.1) + (1 + a^2)^(1/2) (1 - (1 - y^2)^(1/2))` over the foot.
#[test]
fn a_rod_that_gains_length_across_the_film_is_bounded_over_all_of_it() {
    let (a, top): (f64, f64) = (1e-7, 9e-6);
    let up = (1.0 + a * a).sqrt();
    let on = Surface::Plane(Plane::new(Frame::WORLD));
    let axis = Vec3::new(1.0 / up, 0.0, a / up);
    let wall = Surface::Cylinder(rod(Point3::new(0.0, 0.0, up - 0.1 * a), axis, 1.0, 0.0));
    let trim = over([0.0, -1.0, 0.0], [100.0, 1.0, 2.0 + 1e-5]);
    let (nx, ny, wide) = (1000_u32, 400_u32, 0.005);
    let (dx, dy) = (100.0 / f64::from(nx), 2.0 * wide / f64::from(ny));
    let mut counted = 0.0;
    for i in 0..nx {
        for j in 0..ny {
            let x = (f64::from(i) + 0.5) * dx;
            let y = (f64::from(j) + 0.5) * dy - wide;
            let bottom = a * (x - 0.1) + up * (1.0 - (1.0 - y * y).sqrt());
            counted += (top - bottom.max(0.0)).max(0.0) * dx * dy;
        }
    }
    // The box t2 names in it.
    assert!(counted > 2.925e-7, "{counted}");
    let zone = 1e-5;
    let bound = read(&on, &wall, 2.0 * zone, &trim) * zone;
    // Twice the band, twice the height and the whole length: loose, and no more than that.
    assert!(
        bound >= counted && bound <= 40.0 * counted,
        "{bound} {counted}"
    );
}

/// t2's second control (1234X): an upright cylinder and a ball whose corner sweeps nearly all
/// of the cylinder's rim, in two branches, while the film rises 7.96e-6. What the sections gain on
/// the first, counted round the rim, is in the two walls' shadows.
#[test]
fn a_corner_that_sweeps_round_in_two_branches_is_in_the_walls_shadows() {
    let (r, delta, turn): (f64, f64, f64) = (10.0, 4e-6, 0.1);
    let on = Surface::Plane(Plane::new(Frame::WORLD));
    let post = Surface::Cylinder(rod(Point3::ORIGIN, Vec3::Z, r, 0.0));
    let squared = 200.0 + delta * delta + 20.0 * delta * scx_num::fmath::cos(turn);
    let centre = Frame::new(Point3::new(delta, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let ball = scx_surface::Sphere::new(centre, Length::from_mm(squared.sqrt()), Sense::Forward);
    let ball = Surface::Sphere(ball.unwrap());
    // How far out the ball goes from the cylinder's axis at the angle `t` and the height `z`.
    let out = |t: f64, z: f64| {
        let flat = squared - (z + 10.0) * (z + 10.0);
        let (sin, cos) = scx_num::fmath::sin_cos(t);
        let aside = delta * sin;
        delta * cos + (flat - aside * aside).sqrt()
    };
    let top = 7.96e-6;
    let n = 100_000_u32;
    let step = 2.0 * PI / f64::from(n);
    let (mut lost, mut swept) = (0.0, 0.0);
    for i in 0..n {
        let t = (f64::from(i) + 0.5) * step;
        // The region is inside both; what one section has and the other has not.
        let (low, high) = (out(t, 0.0).min(r), out(t, top).min(r));
        lost += 0.5 * (low * low - high * high).abs() * step;
        if (out(t, 0.0) < r) != (out(t, top) < r) {
            swept += r * step;
        }
    }
    // Both branches: longer than the diagonal of the cylinder's box, charged once before.
    assert!(swept > 2.0 * 801.0_f64.sqrt(), "{swept}");
    let trim = over([-10.0, -10.0, 0.0], [10.0, 10.0, 1.0]);
    let cap = over([-10.0, -10.0, 0.0], [10.0, 10.0, 4.15]);
    let bound = read(&on, &post, top, &trim) + read(&on, &ball, top, &cap);
    assert!(lost > 0.0 && bound >= lost, "{bound} {lost}");
}

/// Two flat walls that meet at the angle `2 half` gain the corner between them within their
/// shadows: `band lean / tan(half)` more on each of the triangle's two sides.
#[test]
fn an_acute_corner_is_in_its_walls_shadows() {
    let (band, lean) = (1e-5, 0.5);
    let on = Surface::Plane(Plane::new(Frame::WORLD));
    for half in [0.01, 0.2, 1.0] {
        let (sin, cos) = scx_num::fmath::sin_cos(half);
        // The triangle's tip at the origin, its base at x = 1, and 1 high.
        let trim = over([-1.0, -sin / cos, 0.0], [1.0, sin / cos, 1.0]);
        let shadows: f64 = [1.0, -1.0]
            .map(|s| {
                let n = Vec3::new(-sin, s * cos, lean);
                let f = Frame::new(Point3::ORIGIN, n * (1.0 / n.length()), Vec3::X).unwrap();
                read(&on, &Surface::Plane(Plane::new(f)), band, &trim)
            })
            .iter()
            .sum();
        let tip = band * lean / sin;
        let gained = sin / cos * ((1.0 + tip) * (1.0 + tip) - 1.0);
        assert!(shadows >= gained, "{half}: {shadows} {gained}");
    }
}

/// The solid under the profile of `[x, z]` corners, from y = 0 to `deep`.
fn prism(profile: &[[f64; 2]], deep: f64) -> Brep {
    let doc = Document::default();
    let next = profile.iter().cycle().skip(1);
    let sides = profile
        .iter()
        .zip(next)
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, deep, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    );
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(deep));
    extrude(&region, &frame.unwrap(), span, &doc).unwrap().body
}

/// The face of `body` square to z at the height `z`.
fn level(body: &Brep, z: f64) -> FaceId {
    let at = |f: &Face<'_>| match f.surface() {
        Surface::Plane(p) => {
            p.frame().z().as_vec().cross(Vec3::Z).length() < 1e-12
                && (p.frame().origin().z - z).abs() < 1e-9
        }
        _ => false,
    };
    Brep::faces(body).find(at).unwrap().id()
}

/// The bound on the film between the level faces of `a` and `b`, `area` shared.
fn film(a: &Brep, b: &Brep, heights: [f64; 2], area: f64) -> f64 {
    let shared = Shared {
        area,
        corners: Vec::new(),
        on_b: false,
    };
    let faces = [level(a, heights[0]), level(b, heights[1])];
    let got = film_volume(Operands { a, b }, faces, &shared, None);
    // Two planes part by their tilt.
    assert_eq!(got.owed, None);
    got.mm3
}

/// t2's flat wall (1238D): it flares by 10000 toward the plane from 9e-6 over it, trimmed 1e-8 high
/// and 0.1 long. Its trim shows the plane 1e-5, and what it runs on over to the plane 0.009. No body
/// has a face so low, so it is asked alone, in the box of a plate of 2 by 1.
#[test]
fn a_flat_wall_that_flares_is_read_past_its_trim() {
    let (g, lean, long) = (9e-6, 10_000.0, 0.1);
    let on = Surface::Plane(Plane::new(Frame::WORLD));
    let n = Vec3::new(1.0, 0.0, lean);
    let at = Point3::new(0.0, 0.0, g);
    let wall = Frame::new(at, n * (1.0 / n.length()), Vec3::Y).unwrap();
    let wall = Surface::Plane(Plane::new(wall));
    let all = over([-1.0, 0.0, -1e-4], [1.0, 1.0, 1e-4]);
    let got = run_on(&on, &wall, &all, 2e-5);
    assert!(got >= lean * g * long, "{got}");
}

/// The same in the gap under a post, its side flaring by 1000 and trimmed 4e-5 high, whichever
/// of the two faces is asked first.
#[test]
fn a_gap_under_a_flaring_post_holds_the_wedge_past_its_wall() {
    let (g, wide, lean, rise) = (9e-6, 0.1, 1000.0, 4e-5);
    let post = prism(
        &[
            [0.0, g],
            [wide, g],
            [wide, 5.0],
            [lean * rise, 5.0],
            [lean * rise, g + rise],
        ],
        wide,
    );
    let plate = prism(&[[-1.0, -5.0], [1.0, -5.0], [1.0, 0.0], [-1.0, 0.0]], 1.0);
    let foot = wide * wide;
    let gone = foot * g + 0.5 * lean * g * g * wide;
    for (what, got) in [
        ("post", film(&post, &plate, [g, 0.0], foot)),
        ("plate", film(&plate, &post, [0.0, g], foot)),
    ] {
        // No more than twice all of the plate, the zone thick.
        assert!(got >= gone && got <= 4.0 * 1e-5, "{what}: {got} {gone}");
    }
}

/// A foot that tilts by 0.1 over a plate, 9e-6 off it at its low edge, its side there leaning out
/// by 5. They share what is under the resolution, 1e-5 long. A thicker film reaches wider and a
/// wider one is thicker: at this tilt (past 0.036) that has no end of its own, and what the two
/// bodies are across ends it. The film holds the wedge under the side, twice what the shared part
/// does, and no more than the box round both bodies, 2 by 1 by 10, grown by four times the most
/// the faces part in it on each side.
#[test]
fn a_film_that_tilts_is_no_thicker_than_the_bodies_are_across() {
    let (g, tilt, lean, zone) = (9e-6, 0.1, 5.0, 1e-5);
    let (long, side, deep) = (6e-4, 3e-4, 1.0);
    let post = prism(
        &[
            [0.0, g],
            [long, g + tilt * long],
            [long, 5.0],
            [side, 5.0],
            [side, g + side / lean],
        ],
        deep,
    );
    let plate = prism(&[[-1.0, -5.0], [1.0, -5.0], [1.0, 0.0], [-1.0, 0.0]], deep);
    let foot = Brep::faces(&post)
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                (n.x.abs() - tilt * n.z.abs()).abs() < 1e-6 && n.z.abs() > 0.5
            }
            _ => false,
        })
        .unwrap()
        .id();
    let near = (zone - g) / tilt;
    let shared = Shared {
        area: near * deep * 1.01,
        corners: Vec::new(),
        on_b: false,
    };
    let ops = Operands {
        a: &plate,
        b: &post,
    };
    let got = film_volume(ops, [level(&plate, 0.0), foot], &shared, None).mm3;
    let gone = deep * (0.5 * (g + zone) * near + 0.5 * lean * g * g);
    assert!(
        shared.area * zone < 0.5 * gone,
        "a control that shows nothing"
    );
    let thick = zone + tilt * (4.0_f64 + 1.0 + 100.0).sqrt();
    let most = (2.0 + 8.0 * thick) * (1.0 + 8.0 * thick) * thick;
    assert!(got >= gone && got <= 1.01 * most, "{got} {gone} {most}");
}

/// PF7598: a lump under the same post, stated by the foot's area and how far the faces part: under
/// the resolution, where the area times the resolution is less than it holds, and three times as thick.
#[test]
fn a_lump_beside_a_flaring_wall_holds_the_wedge_past_it() {
    let (wide, lean, rise, zone) = (0.1, 1000.0, 4e-5, 1e-5);
    let plate = prism(&[[-1.0, -5.0], [1.0, -5.0], [1.0, 0.0], [-1.0, 0.0]], 1.0);
    let foot = wide * wide;
    for g in [9.9e-6, 3e-5] {
        let post = prism(
            &[
                [0.0, g],
                [wide, g],
                [wide, 5.0],
                [lean * rise, 5.0],
                [lean * rise, g + rise],
            ],
            wide,
        );
        let gone = foot * g + 0.5 * lean * g * g * wide;
        let deep = g.max(zone);
        assert!(foot * deep < gone, "{g}: a control that shows nothing");
        let ops = Operands {
            a: &plate,
            b: &post,
        };
        let faces = [level(&plate, 0.0), level(&post, g)];
        let got = lump_volume(ops, faces, [foot, 0.0], deep).mm3;
        // The foot's area is the post's: read there it is what the post first gives.
        let on_post = lump_volume(ops, faces, [0.0, foot], deep);
        let turned = Operands {
            a: &post,
            b: &plate,
        };
        let [a, b] = faces;
        assert_eq!(on_post, lump_volume(turned, [b, a], [foot, 0.0], deep));
        assert!(on_post.mm3 >= gone, "{g}: {on_post:?} {gone}");
        // No more than twice all of the plate, that thick.
        assert!(got >= gone && got <= 4.0 * deep, "{g}: {got} {gone}");
    }
}

/// t2's shelf (1238D): a pocket's floor 2e-6 over a plate's underside, and past an upright step a
/// shelf 1.4e-5 over it. The step shows the film nothing, and the film goes on over the shelf; not
/// over a second shelf that no part of the film comes on.
#[test]
fn a_shelf_past_an_upright_step_is_in_the_film() {
    let zone = 1e-5;
    let (floor, shelf) = (2e-6, 1.4e-5);
    let tool = prism(
        &[
            [2.0, floor],
            [4.0, floor],
            [4.0, shelf],
            [8.0, shelf],
            [8.0, 1.0],
            [9.0, 1.0],
            [9.0, shelf + 1e-7],
            [9.5, shelf + 1e-7],
            [9.5, 6.0],
            [2.0, 6.0],
        ],
        1.0,
    );
    let plate = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 5.0], [0.0, 5.0]], 1.0);
    let got = film(&tool, &plate, [floor, 0.0], 2.0);
    let want = (2.0 + 4.0) * zone;
    assert!(got >= want && got <= want * (1.0 + 1e-9), "{got} {want}");
}

/// A rod is read over all of the box it is asked in, however short its trim: where it lies along
/// the film, an end wall nearly along it too can take the rod's end that far.
#[test]
fn a_rod_is_read_over_all_the_film_can_reach() {
    let on = Surface::Plane(Plane::new(Frame::WORLD));
    let wall = Surface::Cylinder(rod(Point3::new(0.0, 0.0, 1.0), Vec3::X, 1.0, 0.0));
    let band: f64 = 2e-5;
    let all = over([-50.0, -1.0, -1.0], [50.0, 1.0, 1.0]);
    // Each side of the rod's cap `band` high, over the length of 100.
    let half = (2.0 * band - band * band).sqrt();
    assert!(run_on(&on, &wall, &all, band) >= 2.0 * half * 100.0);
}

/// t2's tilted rectangle (1261S): a post's foot, a net, leans by 1e-3 over a plate, 0.004 wide and 5e-6
/// off it at its middle. Along the foot's normals the film covers `1 / cos` more of the plate than
/// the foot's area. Whichever is asked first, the bound is no less than that.
#[test]
fn a_film_under_a_tilted_net_is_bounded_in_both_orders() {
    let (tilt, wide, g, zone) = (1e-3_f64, 4e-3, 5e-6, 1e-5);
    let (half, high) = (0.5 * wide, 1.0);
    let post = prism(
        &[
            [-half, g - tilt * half],
            [half, g + tilt * half],
            [half, high],
            [-half, high],
        ],
        wide,
    );
    let foot = |b: &Brep| {
        let low = |f: &Face<'_>| f.bounding_box().unwrap().max().z < 1e-3;
        Brep::faces(b).find(low).unwrap().id()
    };
    let post = scx_bodyq::nurbs_twin_of(&post, &[foot(&post)])
        .unwrap()
        .body;
    let plate = prism(&[[-1.0, -1.0], [1.0, -1.0], [1.0, 0.0], [-1.0, 0.0]], 1.0);
    let sec = (1.0 + tilt * tilt).sqrt();
    let area = wide * wide * sec;
    let shared = Shared {
        area,
        corners: Vec::new(),
        on_b: false,
    };
    let (f, top) = (foot(&post), level(&plate, 0.0));
    // The post's sides, upright, show the plate nothing. Net first there is no footprint: what is
    // stated is the film's on the plate, by an area that is the net's, so an estimate.
    let own = area * zone;
    for (what, a, b, faces, owed) in [
        ("net", &post, &plate, [f, top], Some(Owed::FilmLocal)),
        ("plate", &plate, &post, [top, f], None),
    ] {
        let got = film_volume(Operands { a, b }, faces, &shared, None);
        assert_eq!(got.owed, owed, "{what}");
        let got = got.mm3;
        assert!(got >= own && got <= 1.01 * own, "{what}: {got} {own}");
    }
}

/// How far two round surfaces part beside a box: a rod 1e-6 aside and turned by 1e-6 in another 2e-6
/// wider, balls and rings the same, and cones whose slopes differ, counted at points of the first.
#[test]
fn round_pairs_part_by_no_more_than_is_read() {
    let mm = Length::from_mm;
    let all = over([-3.0, -3.0, -5.0], [3.0, 3.0, 5.0]);
    let turn: f64 = 1e-6;
    let z = Vec3::new(turn, 0.0, (1.0 - turn * turn).sqrt());
    let a = Surface::Cylinder(rod(Point3::ORIGIN, Vec3::Z, 2.0, 0.0));
    let b = Surface::Cylinder(rod(Point3::new(1e-6, 0.0, 0.0), z, 2.000_002, 0.0));
    let got = parting(&a, &b, &all).unwrap();
    // At z = -5 the second's axis is 4e-6 behind the first's, at 5 it is 6e-6 past it.
    assert!((7.9e-6..1.0e-5).contains(&got), "{got}");
    let ball = |x: f64, r: f64| {
        let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        Surface::Sphere(scx_surface::Sphere::new(f, mm(r), Sense::Forward).unwrap())
    };
    let got = parting(&ball(0.0, 2.0), &ball(1e-6, 2.000_002), &all).unwrap();
    assert!((3e-6 * (1.0 - 1e-6)..3.1e-6).contains(&got), "{got}");
    let cone = |r: f64, half: f64| {
        Surface::Cone(scx_surface::Cone::new(Frame::WORLD, mm(r), half, Sense::Forward).unwrap())
    };
    let got = parting(&cone(3.0, 0.4), &cone(3.000_001, 0.4 + 1e-7), &all).unwrap();
    let grows = 1e-7 / (scx_num::fmath::cos(0.4) * scx_num::fmath::cos(0.4));
    let want = 1e-6 + 5.0 * grows;
    assert!(
        got >= want * (1.0 - 1e-6) && got <= 1.1 * want,
        "{got} {want}"
    );
    let net = a.to_nurbs(&Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap());
    let net = Surface::Nurbs(std::sync::Arc::new(net.unwrap()));
    assert!(parting(&a, &net, &all).is_none() && parting(&a, &ball(0.0, 2.0), &all).is_none());
}
