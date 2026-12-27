// Written for solidcorex. Apache-2.0.
//! The section view (PF10127) on boxes whose sections are known by hand: the filled area of a
//! hollow box with a solid in its void, of solids that overlap, on a slanted plane and on one
//! lying in a face; no fill where the mesh is open or its outlines are past following; the same
//! section far from the origin; and picking only what the cut leaves.

use scx_lab::{Mode, Point};
use scx_lab_view::job::{Request, show};
use scx_lab_view::scene::Scene;
use scx_lab_view::section::{Cut, Facing, Section, Setting, Skin};

/// The body `script` shows.
fn built(script: &str) -> Scene {
    let b = show(&Request {
        seq: 1,
        case: usize::MAX,
        source: format!("describe(\"section\", \"A part to cut\");\n{script}").into(),
        point: Point::new(),
        mode: Mode::Sample,
    });
    assert!(b.failed.is_none(), "{:?}", b.failed);
    b.scene.unwrap_or_else(|e| unreachable!("no scene: {e}"))
}

/// A 10 mm cube from the origin, a 6 mm void in its middle and a loose 2 mm cube in that.
fn nested() -> Scene {
    built(
        "let z = [0.0, 0.0, 1.0];
let cube = box(frame([0.0, 0.0, 0.0], z), 10.0, 10.0, 10.0);
let hollow = box(frame([2.0, 2.0, 2.0], z), 6.0, 6.0, 6.0);
let core = box(frame([4.0, 4.0, 4.0], z), 2.0, 2.0, 2.0);
show(union(subtract(cube, hollow), core));",
    )
}

fn cut(s: &Scene, facing: Facing, at: f64, flip: bool) -> Section {
    let set = Setting {
        on: true,
        facing,
        at: Some(at),
        flip,
    };
    let skin = Skin::of(s);
    Section::of(&skin, Cut::new(&set, at, &skin))
}

fn area_is(s: &Section, want: f64) {
    assert!(!s.open && !s.inside_out);
    assert!(
        (s.area() - want).abs() < 1e-9 * (1.0 + want),
        "{} {want}",
        s.area()
    );
}

#[test]
fn the_fill_is_the_material_of_nested_shells() {
    let s = nested();
    for flip in [false, true] {
        for facing in [Facing::X, Facing::Y, Facing::Z] {
            // through the wall alone, the wall and the void, and the loose cube as well
            area_is(&cut(&s, facing, 1.0, flip), 100.0);
            area_is(&cut(&s, facing, 3.0, flip), 100.0 - 36.0);
            area_is(&cut(&s, facing, 5.0, flip), 100.0 - 36.0 + 4.0);
        }
        // upright through two opposite edges of all three cubes: each is as wide as its diagonal
        let half = std::f64::consts::FRAC_1_SQRT_2;
        let slant = Facing::View([half, half, 0.0]);
        let want = (100.0 - 36.0 + 4.0) * std::f64::consts::SQRT_2;
        // (the cut is made a hair, 1e-5 mm, short of the plane, where the walls are narrower)
        let c = cut(&s, slant, 10.0 * half, flip);
        assert!(!c.open && (c.area() - want).abs() < 1e-3, "{}", c.area());
    }
    // in the top face: the half below it ends there, the half above is empty
    area_is(&cut(&s, Facing::Z, 10.0, false), 100.0);
    area_is(&cut(&s, Facing::Z, 10.0, true), 0.0);
    // a post of radius 5 only touches the plane at its side: nothing of it is left there, not
    // the outline of what rounding puts past it
    let post = built("show(cylinder(frame([1.3, 0.0, 0.0], [0.0, 0.0, 1.0]), 5.0, 8.0));");
    let c = cut(&post, Facing::Y, 5.0, true);
    assert!(c.outline.is_empty() && c.fill.is_empty() && !c.open);
}

#[test]
fn solids_that_overlap_fill_once() {
    // a failed Boolean's two inputs, drawn together: a 4 mm cube, and one turned by 45 degrees
    // with a corner in it at (2, 1), whose sides cross the first's at a slant
    let part = |corner: &str, along: &str| {
        let s = built(&format!(
            "show(box(frame({corner}, [0.0, 0.0, 1.0], {along}), 4.0, 4.0, 4.0));"
        ));
        (String::new(), None, s)
    };
    let both = Scene::merge(vec![
        part("[0.0, 0.0, 0.0]", "[1.0, 0.0, 0.0]"),
        part("[2.0, 1.0, 0.0]", "[1.0, 1.0, 0.0]"),
    ]);
    // shared: a triangle 4 wide and 2 high under a rectangle 4 by 1
    area_is(&cut(&both, Facing::Z, 1.0, false), 16.0 + 16.0 - 8.0);
}

#[test]
fn an_open_mesh_has_an_outline_and_no_fill() {
    let mut s = nested();
    // a wall of the outer cube left out, as where the mesher gave a face up: x = 10
    let gone = |t: &[u32; 3]| {
        t.iter()
            .all(|k| s.positions.get(*k as usize).is_some_and(|p| p[0] == 10.0))
    };
    let kept: Vec<bool> = s.triangles.iter().map(|t| !gone(t)).collect();
    assert!(kept.contains(&false));
    let mut keep = kept.iter();
    s.triangles.retain(|_| keep.next() == Some(&true));
    let z = cut(&s, Facing::Z, 5.0, false);
    assert!(z.open && !z.outline.is_empty());
    assert_eq!(z.area(), 0.0, "the void or the wall was filled");
    // cut where the hole is not: whole
    area_is(&cut(&s, Facing::X, 5.0, false), 68.0);
}

#[test]
fn only_what_the_cut_leaves_is_picked() {
    let s = nested();
    let c = cut(&s, Facing::X, 5.0, false);
    // from the side cut away, looking along -x
    let hit = |y: f64, section| s.pick_face([100.0, y, 5.0], [-1.0, 0.0, 0.0], section);
    let at = |h: Option<(usize, f64)>| h.map(|(_, d)| 100.0 - d);
    // the whole cube's near side; cut, the void's far wall where one looks into the void, and
    // nothing on the section itself (the wall, the loose cube)
    for (y, open) in [(3.0, Some(2.0)), (1.0, None), (5.0, None)] {
        assert_eq!(at(hit(y, None)), Some(10.0));
        assert_eq!(at(hit(y, Some(&c))), open, "{y}");
    }
    // from the other side the outside is there as before
    let back = s.pick_face([-100.0, 5.0, 5.0], [1.0, 0.0, 0.0], Some(&c));
    assert_eq!(back.map(|(_, d)| d), Some(100.0));
    // looking down at the top corners: the one cut away is not picked, nor its edge
    let project = |p: [f64; 3]| Some([p[0], p[1]]);
    let vertex = |x: f64| {
        let ray = ([x, 0.1, 100.0], [0.0, 0.0, -1.0]);
        s.pick_vertex(&s.verts, [x, 0.1], 0.5, ray, Some(&c), project)
    };
    let edge = |x: f64| {
        let ray = ([x, 0.1, 100.0], [0.0, 0.0, -1.0]);
        s.pick_edge([x, 0.1], 0.5, ray, Some(&c), |p| Some(([p[0], p[1]], 1.0)))
    };
    assert!(vertex(0.1).is_some() && vertex(9.9).is_none());
    assert!(edge(3.0).is_some() && edge(7.0).is_none());
}

/// The scene of a mesh given by its triangles alone.
fn mesh(positions: Vec<[f64; 3]>, triangles: Vec<[u32; 3]>) -> Scene {
    let part = Scene {
        positions,
        face_of: vec![0; triangles.len()],
        triangles,
        ..Scene::default()
    };
    Scene::merge(vec![(String::new(), None, part)])
}

/// An upright wall over each `[from, to]`, z from -1 to 1, split from low at `from` to high at
/// `to`; the material is on its left.
fn walls(sides: &[[[f64; 2]; 2]]) -> Scene {
    let mut points: Vec<[f64; 3]> = Vec::new();
    let mut triangles = Vec::new();
    for [a, b] in sides {
        let [l, r, up, back] = [(a, -1.0), (b, -1.0), (b, 1.0), (a, 1.0)].map(|(p, z)| {
            let p = [p[0], p[1], z];
            let k = points.iter().position(|q| *q == p).unwrap_or_else(|| {
                points.push(p);
                points.len() - 1
            });
            u32::try_from(k).unwrap_or(u32::MAX)
        });
        triangles.extend([[l, r, up], [l, up, back]]);
    }
    mesh(points, triangles)
}

/// The sides of the closed outline through `p`, counterclockwise.
fn round(p: &[[f64; 2]]) -> Vec<[[f64; 2]; 2]> {
    let next = p.iter().cycle().skip(1);
    p.iter().zip(next).map(|(a, b)| [*a, *b]).collect()
}

fn square(x: f64) -> Vec<[[f64; 2]; 2]> {
    round(&[[x, 0.0], [x + 10.0, 0.0], [x + 10.0, 10.0], [x, 10.0]])
}

/// A block from `lo` to `hi`, wound outward.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Scene {
    let points = (0..8_usize)
        .map(|k| {
            let at = |d: usize| if k >> d & 1 == 1 { hi[d] } else { lo[d] };
            [at(0), at(1), at(2)]
        })
        .collect();
    let quads = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let triangles = quads
        .iter()
        .flat_map(|&[a, b, c, d]| [[a, b, c], [a, c, d]]);
    mesh(points, triangles.collect())
}

/// Whether the fill of a cut at z = 0 is met looking down at `x`, `y`.
fn filled(s: &Section, x: f64, y: f64) -> bool {
    s.hit([x, y, 5.0], [0.0, 0.0, -1.0]).is_some()
}

#[test]
fn an_open_part_leaves_a_loop_it_lies_in_unfilled_in_any_order() {
    // a loose wall beside two closed squares, and what is left filled: with an end in the
    // first, right through it, clear of both, and along a side
    for (wall, want) in [
        ([[-4.0, 5.0], [5.0, 5.0]], 100.0),
        ([[-10.0, 5.0], [14.0, 5.0]], 100.0),
        ([[-4.0, 12.0], [5.0, 12.0]], 200.0),
        ([[-4.0, 10.0], [14.0, 10.0]], 200.0),
    ] {
        let mut s = walls(&[square(0.0), square(20.0), vec![wall]].concat());
        for _ in 0..2 {
            for flip in [false, true] {
                let c = cut(&s, Facing::Z, 0.0, flip);
                assert!(c.open);
                assert!((c.area() - want).abs() < 1e-9, "{wall:?} {}", c.area());
                assert_eq!(filled(&c, 3.0, 3.0), want > 150.0, "{wall:?}");
                assert!(filled(&c, 23.0, 3.0));
            }
            s.triangles.reverse();
        }
    }
}

#[test]
fn outlines_that_cross_many_times_are_followed_to_the_end_or_not_filled() {
    // sides given by place across and height; the sweep runs along x
    let turned = |p: &[[f64; 2]]| {
        let mut p: Vec<[f64; 2]> = p.iter().map(|[a, h]| [*h, *a]).collect();
        p.reverse();
        round(&p)
    };
    // 25 pairs over the heights 0..1, a rectangle and a neighbour whose near side leans over
    // its edge: they cross at the height c, below which a gap c - y wide is empty
    let mut sides = Vec::new();
    let mut want = 0.0;
    for k in 1..=25_u8 {
        let c = if k == 25 { 0.45 } else { f64::from(k) / 1000.0 };
        let x = 6.0 * f64::from(k);
        sides.extend(turned(&[
            [x, 0.0],
            [x + 2.0, 0.0],
            [x + 2.0, 1.0],
            [x, 1.0],
        ]));
        sides.extend(turned(&[
            [x + 2.0 + c, 0.0],
            [x + 4.0, 0.0],
            [x + 4.0, 1.0],
            [x + 1.0 + c, 1.0],
        ]));
        want += 4.0 - c * c / 2.0;
    }
    for flip in [false, true] {
        let c = cut(&walls(&sides), Facing::Z, 0.0, flip);
        area_is(&c, want);
        assert!(!filled(&c, 0.1, 152.1) && filled(&c, 0.1, 151.9) && filled(&c, 0.1, 152.4));
    }
    // n strips half a mm wide leaning one way over n leaning the other: each two share a
    // rhomboid 0.5 across that closes at 200 mm per mm of height
    let strips = |n: u8| {
        let mut sides = Vec::new();
        for (low, high, apart) in [(0.0, 100.0, 1.0), (100.0, 0.0, 1.01)] {
            for k in (0..n).map(|k| f64::from(k) * apart) {
                let (l, h) = (k + low, k + high);
                sides.extend(turned(&[
                    [l, 0.0],
                    [l + 0.5, 0.0],
                    [h + 0.5, 1.0],
                    [h, 1.0],
                ]));
            }
        }
        cut(&walls(&sides), Facing::Z, 0.0, false)
    };
    area_is(&strips(10), 10.0 - 100.0 * 0.25 / 200.0);
    // with too many crossings to follow, neither is drawn as filled nor picked as solid
    let c = strips(60);
    assert!(c.tangled && c.fill.is_empty() && !c.outline.is_empty());
    assert!(!c.open && !c.inside_out && !filled(&c, 0.001, 0.3));
}

#[test]
fn a_part_far_away_is_cut_as_at_the_origin() {
    let thin = |x: f64| block([x, 0.0, -0.1], [x + 10.0, 10.0, 0.1]);
    let far = 1e6;
    let near = |s: &Section, want: f64| {
        assert!(!s.open && (s.area() - want).abs() < 1e-5, "{}", s.area());
    };
    for flip in [false, true] {
        for x in [0.0, far, -far] {
            near(&cut(&thin(x), Facing::Z, 0.0, flip), 100.0);
            // on a slant through its middle: a strip 10 by 0.2 / 0.6
            let slant = Facing::View([0.6, 0.0, 0.8]);
            near(&cut(&thin(x), slant, 0.6 * (x + 5.0), flip), 10.0 / 3.0);
            // the plane of a face: all of it from inside, nothing from outside
            let top = cut(&thin(x), Facing::Z, 0.1, flip);
            near(&top, if flip { 0.0 } else { 100.0 });
        }
        // with a companion far along the plane, and as one part that long
        let both = [0.0, far].map(|x| (String::new(), None, thin(x)));
        near(
            &cut(&Scene::merge(both.into()), Facing::Z, 0.0, flip),
            200.0,
        );
        let long = block([0.0, 0.0, -0.1], [far, 10.0, 0.1]);
        assert!((cut(&long, Facing::Z, 0.0, flip).area() / 1e7 - 1.0).abs() < 1e-9);
    }
}

/// The view from (5, 5, 20) straight down, 800 pixels to a slope of 1: the ray through a
/// pixel, and where a point shows and how deep.
fn looking_down(at: [f64; 2]) -> ([f64; 3], [f64; 3]) {
    ([5.0, 5.0, 20.0], [at[0] / 800.0, at[1] / 800.0, -1.0])
}

fn shown(p: [f64; 3]) -> ([f64; 2], f64) {
    let deep = 20.0 - p[2];
    (
        [800.0 * (p[0] - 5.0) / deep, 800.0 * (p[1] - 5.0) / deep],
        deep,
    )
}

#[test]
fn what_the_fill_hides_is_not_picked_past_its_rim() {
    // the back corner shows at (199, 199), under the fill, whose own corner is at (200, 200)
    let s = built("show(box(frame([0.0, 0.0, -0.1], [0.0, 0.0, 1.0]), 10.0, 10.0, 0.2));");
    let c = cut(&s, Facing::Z, 0.0, false);
    let at = [202.0, 202.0];
    let ray = looking_down(at);
    assert_eq!(s.pick_face(ray.0, ray.1, Some(&c)), None);
    let see = |p| Some(shown(p).0);
    let corner = s.pick_vertex(&s.verts, at, 6.0, ray, Some(&c), see);
    assert_eq!(corner, None);
    // of the edges only the upright one, whose cut end is the fill's corner
    let edge = s.pick_edge(at, 6.0, ray, Some(&c), |p| Some(shown(p)));
    let upright = |e: usize| {
        s.edges.get(e).is_some_and(|e| {
            let on = |p: &[f64; 3]| p[0] == 10.0 && p[1] == 10.0;
            e.points.iter().all(on)
        })
    };
    assert!(edge.is_some_and(upright), "{edge:?}");
}

#[test]
fn an_edge_running_away_is_judged_where_it_is_drawn() {
    // from beside the fill down through a floor at z = -180: it goes behind the fill's rim 160
    // mm from the eye, drawn at 200 pixels, 37% along it but 92% along its picture
    let floor = block([-500.0, -500.0, -181.0], [500.0, 500.0, -180.0]);
    let thin = built("show(box(frame([0.0, 0.0, -0.1], [0.0, 0.0, 1.0]), 10.0, 10.0, 0.2));");
    let parts = [thin, floor].map(|s| (String::new(), None, s));
    let mut s = Scene::merge(parts.into());
    let c = cut(&s, Facing::Z, 0.0, false);
    s.edges.truncate(1);
    for e in &mut s.edges {
        e.points = vec![[45.0, 5.0, -1.0], [45.0, 5.0, -380.0]];
    }
    let pick = |x: f64| {
        s.pick_edge([x, 0.0], 3.0, looking_down([x, 0.0]), Some(&c), |p| {
            Some(shown(p))
        })
    };
    assert_eq!([1000.0, 400.0, 210.0, 190.0, 100.0].map(pick), {
        [Some(0), Some(0), Some(0), None, None]
    });
}

#[test]
fn beside_the_fill_a_void_shows_its_floor_and_nothing_under_it() {
    // the pointer on the wall's fill, 0.05 from the void; an edge 0.1 into the void
    let mut s = nested();
    let c = cut(&s, Facing::Z, 5.0, false);
    let ray = ([1.95, 5.0, 100.0], [0.0, 0.0, -1.0]);
    s.edges.truncate(1);
    for (z, want) in [(2.0, Some(0)), (1.0, None)] {
        for e in &mut s.edges {
            e.points = vec![[2.1, 3.0, z], [2.1, 7.0, z]];
        }
        let flat = |p: [f64; 3]| Some(([p[0], p[1]], 1.0));
        assert_eq!(
            s.pick_edge([1.95, 5.0], 0.5, ray, Some(&c), flat),
            want,
            "{z}"
        );
    }
}
