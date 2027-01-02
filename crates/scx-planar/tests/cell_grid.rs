// Written for solidcorex. Apache-2.0.
//! [`scx_planar::cell_grid`] against closed forms: cell areas, neighbours exactly a web
//! apart, the cells wholly inside a rectangle found by brute force, exact trims of cells by
//! half-planes and circles, snapped fields whose cells follow from where the lattice lines
//! run, translation by a lattice vector and rotation with the field. No expected value is a
//! recorded output.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::cell_grid::{
    CellGridError, CellKind, CellShape, Clip, Clips, DotGrid, Lattice, Note, Plan, SnapRefusal,
    plan,
};
use scx_planar::{Region, Segment};

const RES: f64 = 1e-7;
const S: f64 = 5.0;
const W: f64 = 1.2;
const P: f64 = S + W;
const SQRT3: f64 = 1.732_050_807_568_877_2;
const H: f64 = P * SQRT3 / 2.0;
const R: f64 = S / SQRT3;
const HEX_AREA: f64 = SQRT3 / 2.0 * S * S;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(RES)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn poly(pts: &[Point2]) -> Vec<Segment> {
    let n = pts.len();
    (0..n)
        .map(|k| Segment::line(pts[k], pts[(k + 1) % n]))
        .collect()
}

fn rect_pts(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Point2> {
    vec![p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)]
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, res()).unwrap()
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Region {
    region(poly(&rect_pts(x0, y0, x1, y1)), vec![])
}

fn lattice(shape: CellShape) -> Lattice {
    Lattice::new(shape, S, W, 0.0, p(0.0, 0.0)).unwrap()
}

fn clips(field: Clip, keepout: Clip) -> Clips {
    Clips { field, keepout }
}

fn run(field: &[Region], l: &Lattice, c: Clips) -> Plan {
    plan(
        field,
        l,
        c,
        res(),
        &mut Budget::new(50_000_000),
        &Stop::new(),
    )
    .unwrap()
}

fn shoelace(pts: &[Point2]) -> f64 {
    let n = pts.len();
    (0..n)
        .map(|k| {
            let (a, b) = (pts[k], pts[(k + 1) % n]);
            a.x * b.y - b.x * a.y
        })
        .sum::<f64>()
        / 2.0
}

fn seg_dist(x: Point2, a: Point2, b: Point2) -> f64 {
    let (ex, ey) = (b.x - a.x, b.y - a.y);
    let t = (((x.x - a.x) * ex + (x.y - a.y) * ey) / (ex * ex + ey * ey)).clamp(0.0, 1.0);
    fmath::hypot(x.x - a.x - t * ex, x.y - a.y - t * ey)
}

/// The distance between two disjoint convex polygons.
fn poly_dist(a: &[Point2], b: &[Point2]) -> f64 {
    let one = |a: &[Point2], b: &[Point2]| {
        let n = b.len();
        a.iter()
            .flat_map(|&x| (0..n).map(move |k| (x, k)))
            .map(|(x, k)| seg_dist(x, b[k], b[(k + 1) % n]))
            .fold(f64::INFINITY, f64::min)
    };
    one(a, b).min(one(b, a))
}

/// The part of convex `pts` inside the axis box.
fn clip_box(pts: &[Point2], x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Point2> {
    let half = |pts: Vec<Point2>, f: &dyn Fn(Point2) -> f64| {
        let n = pts.len();
        let mut out = Vec::new();
        for k in 0..n {
            let (a, b) = (pts[k], pts[(k + 1) % n]);
            let (fa, fb) = (f(a), f(b));
            if fa <= 0.0 {
                out.push(a);
            }
            if (fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0) {
                let t = fa / (fa - fb);
                out.push(p(a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)));
            }
        }
        out
    };
    let mut v = pts.to_vec();
    v = half(v, &|q| x0 - q.x);
    v = half(v, &|q| q.x - x1);
    v = half(v, &|q| y0 - q.y);
    half(v, &|q| q.y - y1)
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * (1.0 + a.abs().max(b.abs()))
}

#[test]
fn every_cell_area_is_its_closed_form_and_its_polygon_has_it() {
    let a = S / 2.0;
    for (shape, area) in [
        (CellShape::Hexagon, HEX_AREA),
        (CellShape::Square, S * S),
        (CellShape::Triangle, 3.0 * SQRT3 * a * a),
        (
            CellShape::Circle {
                grid: DotGrid::Square,
            },
            PI * a * a,
        ),
        (
            CellShape::Polygon {
                sides: 8,
                grid: DotGrid::Square,
            },
            8.0 * a * a * fmath::tan(PI / 8.0),
        ),
    ] {
        let l = lattice(shape);
        assert!(close(l.cell_area(), area, 1e-14), "{shape:?}");
        match l.polygon(3, -2) {
            Some(pts) => assert!(close(shoelace(&pts), area, 1e-13), "{shape:?}"),
            None => assert!(close(region(l.cell(3, -2), vec![]).area(), area, 1e-12)),
        }
    }
}

#[test]
fn neighbouring_cells_of_every_tiling_are_exactly_one_web_apart() {
    for shape in [CellShape::Hexagon, CellShape::Square, CellShape::Triangle] {
        let l = lattice(shape);
        let c = l.polygon(0, 0).unwrap();
        let mut nearest = f64::INFINITY;
        for (i, j) in [(1, 0), (0, 1), (-1, 0), (0, -1), (1, -1), (-1, 1)] {
            let d = poly_dist(&c, &l.polygon(i, j).unwrap());
            assert!(d >= W - 1e-12, "{shape:?} ({i}, {j}) {d}");
            nearest = nearest.min(d);
        }
        assert!(close(nearest, W, 1e-12), "{shape:?} {nearest}");
    }
}

#[test]
fn polygon_cells_keep_exactly_the_web_to_their_nearest_neighbours_on_both_grids() {
    for grid in [DotGrid::Square, DotGrid::Hexagonal] {
        for sides in 3..=12 {
            let l = lattice(CellShape::Polygon { sides, grid });
            let c = l.polygon(0, 0).unwrap();
            let mut nearest = f64::INFINITY;
            for i in -2_i64..=2 {
                for j in -2_i64..=2 {
                    if (i, j) != (0, 0) {
                        nearest = nearest.min(poly_dist(&c, &l.polygon(i, j).unwrap()));
                    }
                }
            }
            assert!(close(nearest, W, 1e-9), "{grid:?} {sides}: {nearest}");
        }
    }
    // Closed forms: a square on the square grid and a flat-bottomed hexagon on the
    // hexagonal grid sit a size plus a web apart, as the tilings do.
    let sq = lattice(CellShape::Polygon {
        sides: 4,
        grid: DotGrid::Square,
    });
    assert!(close(sq.pitch(), P, 1e-12));
    let hex = lattice(CellShape::Polygon {
        sides: 6,
        grid: DotGrid::Hexagonal,
    });
    assert!(close(hex.pitch(), P, 1e-12));
    assert!(close(
        lattice(CellShape::Circle {
            grid: DotGrid::Square
        })
        .pitch(),
        P,
        0.0
    ));
}

#[test]
fn a_hexagon_field_on_lattice_lines_snaps_to_eleven_whole_cells_and_twelve_tile_unions() {
    // Every edge lies on a lattice line: x = -r/2 and x = 4h + r/2 cut the outer columns
    // to 5/6 along their short chords, y = 0 and y = 4p run through the even columns'
    // centres. That leaves 11 whole cells, 6 pentagons (5/6), 4 corner pieces (5/12) and
    // 2 halves.
    let field = rect(-R / 2.0, 0.0, 4.0 * H + R / 2.0, 4.0 * P);
    let snap = Clip::Snap { inset: 0 };
    let plan = run(&[field], &lattice(CellShape::Hexagon), clips(snap, snap));
    assert!(plan.notes.is_empty());
    assert_eq!(plan.whole(), 11);
    assert_eq!(plan.partial(), 12);
    assert_eq!(plan.fallback(), 0);
    let want = HEX_AREA * (11.0 + 6.0 * 5.0 / 6.0 + 4.0 * 5.0 / 12.0 + 2.0 * 0.5);
    assert!(close(plan.open_area(), want, 1e-9), "{}", plan.open_area());
    // The same field a little larger snaps in to the same cells.
    let grown = rect(
        -R / 2.0 - 0.3,
        -0.2,
        4.0 * H + R / 2.0 + 0.25,
        4.0 * P + 0.1,
    );
    let again = run(&[grown], &lattice(CellShape::Hexagon), clips(snap, snap));
    assert_eq!((again.whole(), again.partial()), (11, 12));
    assert!(close(again.open_area(), want, 1e-9));
}

/// Cell indices `(i, j)` near a box, for brute-force checks.
fn near(l: &Lattice, x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<(i64, i64)> {
    let mut out = Vec::new();
    for i in -40..40 {
        for j in -40..40 {
            let c = l.centre(i, j);
            if c.x > x0 - 2.0 * S && c.x < x1 + 2.0 * S && c.y > y0 - 2.0 * S && c.y < y1 + 2.0 * S
            {
                out.push((i, j));
            }
        }
    }
    out
}

#[test]
fn whole_keeps_exactly_the_polygon_cells_with_every_corner_inside_the_field() {
    let (x0, y0, x1, y1) = (-3.37, 1.91, 47.13, 38.29);
    for shape in [
        CellShape::Hexagon,
        CellShape::Square,
        CellShape::Triangle,
        CellShape::Polygon {
            sides: 5,
            grid: DotGrid::Hexagonal,
        },
    ] {
        let l = lattice(shape);
        let plan = run(&[rect(x0, y0, x1, y1)], &l, clips(Clip::WHOLE, Clip::WHOLE));
        let got: Vec<(i64, i64)> = plan.cells.iter().map(|c| (c.i, c.j)).collect();
        let mut want: Vec<(i64, i64)> = near(&l, x0, y0, x1, y1)
            .into_iter()
            .filter(|&(i, j)| {
                l.polygon(i, j)
                    .unwrap()
                    .iter()
                    .all(|q| q.x > x0 && q.x < x1 && q.y > y0 && q.y < y1)
            })
            .collect();
        want.sort_unstable();
        let mut sorted = got.clone();
        sorted.sort_unstable();
        assert_eq!(sorted, want, "{shape:?}");
        assert!(plan.cells.iter().all(|c| c.kind == CellKind::Whole));
        // Every whole cell's region is the one the full check builds.
        for c in &plan.cells {
            assert_eq!(c.regions, vec![region(l.cell(c.i, c.j), vec![])]);
        }
        assert!(close(
            plan.open_area(),
            want.len() as f64 * l.cell_area(),
            1e-12
        ));
    }
}

#[test]
fn a_rectangle_on_the_cell_sides_of_a_square_grid_gets_every_cell_whole() {
    let (n, m) = (7, 4);
    let field = rect(
        -S / 2.0,
        -S / 2.0,
        (n - 1) as f64 * P + S / 2.0,
        (m - 1) as f64 * P + S / 2.0,
    );
    let l = lattice(CellShape::Square);
    for c in [Clip::WHOLE, Clip::Free, Clip::Snap { inset: 0 }] {
        let plan = run(core::slice::from_ref(&field), &l, clips(c, c));
        assert_eq!(plan.whole(), n * m, "{c:?}");
        assert_eq!(plan.cells.len(), n * m, "{c:?}");
    }
}

#[test]
fn a_snap_inset_moves_each_edge_in_by_whole_lattice_lines() {
    // The square grid's axis lines run along both sides of every cell: one line in from a
    // field on the cell sides is the far side of the outer cells, so a ring of cells goes.
    let (n, m) = (7, 5);
    let field = rect(
        -S / 2.0,
        -S / 2.0,
        (n - 1) as f64 * P + S / 2.0,
        (m - 1) as f64 * P + S / 2.0,
    );
    let l = lattice(CellShape::Square);
    let snap = Clip::Snap { inset: 1 };
    let plan = run(&[field], &l, clips(snap, snap));
    assert_eq!(plan.whole(), (n - 2) * (m - 2));
    assert_eq!(plan.cells.len(), (n - 2) * (m - 2));
}

#[test]
fn a_diagonal_field_edge_halves_the_square_cells_it_runs_through() {
    // The diagonal x + y = k p is a lattice line through the centres of cells i + j = k.
    let k = 5;
    let kp = k as f64 * P;
    let field = region(
        poly(&[
            p(-S / 2.0, -S / 2.0),
            p(kp + S / 2.0, -S / 2.0),
            p(-S / 2.0, kp + S / 2.0),
        ]),
        vec![],
    );
    let l = lattice(CellShape::Square);
    for c in [Clip::Free, Clip::Snap { inset: 0 }] {
        let plan = run(core::slice::from_ref(&field), &l, clips(c, c));
        let whole = (k * (k + 1) / 2) as usize;
        let halves = (k + 1) as usize;
        assert_eq!(plan.whole(), whole, "{c:?}");
        assert_eq!(plan.partial(), halves, "{c:?}");
        for cell in plan.cells.iter().filter(|c| c.kind != CellKind::Whole) {
            assert_eq!(cell.i + cell.j, k);
            assert!(close(cell.area, S * S / 2.0, 1e-9));
        }
        let want = (whole as f64 + halves as f64 / 2.0) * S * S;
        assert!(close(plan.open_area(), want, 1e-9));
    }
}

#[test]
fn free_open_area_of_a_rectangle_is_every_cell_clipped_to_it() {
    let (x0, y0, x1, y1) = (-3.37, 1.91, 47.13, 38.29);
    for shape in [CellShape::Hexagon, CellShape::Square, CellShape::Triangle] {
        let l = lattice(shape);
        let plan = run(&[rect(x0, y0, x1, y1)], &l, clips(Clip::Free, Clip::Free));
        let want: f64 = near(&l, x0, y0, x1, y1)
            .into_iter()
            .map(|(i, j)| shoelace(&clip_box(&l.polygon(i, j).unwrap(), x0, y0, x1, y1)))
            .sum();
        assert!(close(plan.open_area(), want, 1e-9), "{shape:?}");
        for c in &plan.cells {
            let clipped = shoelace(&clip_box(&l.polygon(c.i, c.j).unwrap(), x0, y0, x1, y1));
            assert!(close(c.area, clipped, 1e-9));
        }
    }
}

#[test]
fn free_trims_a_circle_cell_to_a_straight_edge_with_the_exact_segment_area() {
    // y = 1 cuts cell (0, 0)'s circle (radius 2.5) a distance 1 from its centre.
    let l = lattice(CellShape::Circle {
        grid: DotGrid::Square,
    });
    let plan = run(
        &[rect(-2.0, -3.0, 2.9, 1.0)],
        &l,
        clips(Clip::Free, Clip::Free),
    );
    let cell = plan.cells.iter().find(|c| (c.i, c.j) == (0, 0)).unwrap();
    let r: f64 = S / 2.0;
    let half_angle = fmath::acos(1.0 / r);
    let cap = r * r * (half_angle - fmath::sin(half_angle) * fmath::cos(half_angle));
    // The cell less the cap above y = 1 and the parts left of x = -2 and right of 2.9.
    let side = |d: f64| {
        let t = fmath::acos(d / r);
        r * r * (t - fmath::sin(t) * fmath::cos(t))
    };
    // The cap above y = 1 and the side caps overlap; the field's corners at (-2, 1) and
    // (2.9, 1) lie outside the circle? (-2)^2 + 1 = 5 < 6.25: inside, so subtract by
    // inclusion-exclusion over the box instead: clip a fine polygon.
    let fine: Vec<Point2> = (0..200_000)
        .map(|k| {
            let (s, c) = fmath::sin_cos(2.0 * PI * f64::from(k) / 200_000.0);
            p(r * c, r * s)
        })
        .collect();
    let want = shoelace(&clip_box(&fine, -2.0, -3.0, 2.9, 1.0));
    assert!(close(cell.area, want, 1e-9), "{} {want}", cell.area);
    assert_eq!(cell.kind, CellKind::Free);
    // A plain half-plane alone gives the closed form.
    let plan = run(
        &[rect(-10.0, -10.0, 10.0, 1.0)],
        &l,
        clips(Clip::Free, Clip::Free),
    );
    let cell = plan.cells.iter().find(|c| (c.i, c.j) == (0, 0)).unwrap();
    assert!(close(cell.area, PI * r * r - cap, 1e-12));
    let _ = side;
}

#[test]
fn free_leaves_a_hole_where_a_keep_out_sits_inside_one_cell() {
    let l = lattice(CellShape::Square);
    let hole: Vec<Segment> = poly(&rect_pts(-0.5, -0.5, 0.5, 0.5))
        .iter()
        .rev()
        .map(Segment::reversed)
        .collect();
    let field = region(
        poly(&rect_pts(-S / 2.0, -S / 2.0, S / 2.0 + P, S / 2.0)),
        vec![hole],
    );
    let plan = run(&[field], &l, clips(Clip::Free, Clip::Free));
    let cell = plan.cells.iter().find(|c| (c.i, c.j) == (0, 0)).unwrap();
    assert_eq!(cell.kind, CellKind::Free);
    assert!(close(cell.area, S * S - 1.0, 1e-12));
    assert_eq!(cell.regions.len(), 1);
    assert_eq!(cell.regions[0].holes().len(), 1);
    let other = plan.cells.iter().find(|c| (c.i, c.j) == (1, 0)).unwrap();
    assert_eq!(other.kind, CellKind::Whole);
    // Whole drops that cell; snap grows the keep-out to the cell's sides and drops it too.
    for c in [Clip::WHOLE, Clip::Snap { inset: 0 }] {
        let plan = run(&[plan_field()], &l, clips(Clip::Free, c));
        assert!(plan.cells.iter().all(|c| (c.i, c.j) != (0, 0)), "{c:?}");
        assert_eq!(plan.whole(), 1, "{c:?}");
    }
}

fn plan_field() -> Region {
    let hole: Vec<Segment> = poly(&rect_pts(-0.5, -0.5, 0.5, 0.5))
        .iter()
        .rev()
        .map(Segment::reversed)
        .collect();
    region(
        poly(&rect_pts(-S / 2.0, -S / 2.0, S / 2.0 + P, S / 2.0)),
        vec![hole],
    )
}

#[test]
fn a_round_keep_out_drops_the_cells_it_reaches_and_keeps_the_rest_whole() {
    let (cx, cy, rad) = (20.3, 17.9, 7.7);
    let circle = vec![Segment::circle(p(cx, cy), rad, Sense::Reversed)];
    let (x0, y0, x1, y1) = (-3.37, 1.91, 47.13, 38.29);
    let field = region(poly(&rect_pts(x0, y0, x1, y1)), vec![circle]);
    let l = lattice(CellShape::Hexagon);
    let plan = run(&[field], &l, clips(Clip::WHOLE, Clip::WHOLE));
    let mut want: Vec<(i64, i64)> = near(&l, x0, y0, x1, y1)
        .into_iter()
        .filter(|&(i, j)| {
            let c = l.polygon(i, j).unwrap();
            let n = c.len();
            let clear = (0..n)
                .map(|k| seg_dist(p(cx, cy), c[k], c[(k + 1) % n]))
                .fold(f64::INFINITY, f64::min);
            c.iter()
                .all(|q| q.x > x0 && q.x < x1 && q.y > y0 && q.y < y1)
                && clear > rad
                && fmath::hypot(l.centre(i, j).x - cx, l.centre(i, j).y - cy) > rad
        })
        .collect();
    want.sort_unstable();
    let mut got: Vec<(i64, i64)> = plan.cells.iter().map(|c| (c.i, c.j)).collect();
    got.sort_unstable();
    assert_eq!(got, want);
    // Snap: the circle cannot snap, so the cells it reaches keep their largest single-line
    // piece clear of it, a 5/6, a half or a 1/6 of the cell.
    let snap = Clip::Snap { inset: 0 };
    let field = region(
        poly(&rect_pts(x0, y0, x1, y1)),
        vec![vec![Segment::circle(p(cx, cy), rad, Sense::Reversed)]],
    );
    let plan = run(&[field], &l, clips(Clip::WHOLE, snap));
    assert!(plan.notes.iter().any(|n| matches!(
        n,
        Note::NotSnapped {
            why: SnapRefusal::Curved,
            ..
        }
    )));
    assert!(plan.fallback() > 0);
    for c in plan.cells.iter().filter(|c| c.kind == CellKind::Fallback) {
        let f = c.area / HEX_AREA;
        assert!(
            [5.0 / 6.0, 0.5, 1.0 / 6.0]
                .iter()
                .any(|&w| close(f, w, 1e-9)),
            "{f}"
        );
        // Clear of the keep-out and inside the field.
        let b = c.regions[0].outer().segments();
        for s in b {
            let q = s.start();
            assert!(fmath::hypot(q.x - cx, q.y - cy) >= rad - 1e-9);
        }
    }
    assert!(plan.whole() >= want.len());
}

#[test]
fn a_margin_drops_exactly_the_cells_nearer_than_it() {
    let (x0, y0, x1, y1) = (-3.37, 1.91, 47.13, 38.29);
    let margin = 1.0;
    let l = lattice(CellShape::Square);
    let plan = run(
        &[rect(x0, y0, x1, y1)],
        &l,
        clips(Clip::Whole { margin }, Clip::WHOLE),
    );
    let mut want: Vec<(i64, i64)> = near(&l, x0, y0, x1, y1)
        .into_iter()
        .filter(|&(i, j)| {
            l.polygon(i, j).unwrap().iter().all(|q| {
                q.x > x0 + margin && q.x < x1 - margin && q.y > y0 + margin && q.y < y1 - margin
            })
        })
        .collect();
    want.sort_unstable();
    let mut got: Vec<(i64, i64)> = plan.cells.iter().map(|c| (c.i, c.j)).collect();
    got.sort_unstable();
    assert_eq!(got, want);
    let none = run(
        &[rect(x0, y0, x1, y1)],
        &l,
        clips(Clip::Whole { margin: 0.0 }, Clip::WHOLE),
    );
    assert!(none.cells.len() > plan.cells.len());
}

/// A square field with 5 x 5 square cells clear of its outline by 3.6, and a window in the
/// place of the middle cell. The sides of the window lie in line with those of the four cells
/// next to it, a web (1.2) away: 24 cells stay, and 20 when the window's margin is wider
/// than the web. The same with the grid and the field turned together.
#[test]
fn a_window_in_the_place_of_a_cell_drops_the_cells_next_to_it_only_within_its_margin() {
    let angles: Vec<f64> = (0..12).map(|k| f64::from(k) * PI / 24.0).collect();
    for (outline, window, want) in [
        (3.0, 0.5, 24),
        (1.0, 1.0, 24),
        (0.5, 0.5, 24),
        (1.3, 1.3, 20),
    ] {
        let got: Vec<usize> = angles
            .iter()
            .map(|&angle| {
                let (s, c) = fmath::sin_cos(angle);
                let turned = |pts: Vec<Point2>| -> Vec<Point2> {
                    pts.iter()
                        .map(|q| p(c * q.x - s * q.y, s * q.x + c * q.y))
                        .collect()
                };
                let outer = turned(rect_pts(-18.5, -18.5, 18.5, 18.5));
                let mut hole = turned(rect_pts(-S / 2.0, -S / 2.0, S / 2.0, S / 2.0));
                hole.reverse();
                let l = Lattice::new(CellShape::Square, S, W, angle, p(0.0, 0.0)).unwrap();
                let plan = run(
                    &[region(poly(&outer), vec![poly(&hole)])],
                    &l,
                    clips(
                        Clip::Whole { margin: outline },
                        Clip::Whole { margin: window },
                    ),
                );
                assert_eq!(plan.whole(), plan.cells.len());
                plan.cells.len()
            })
            .collect();
        assert_eq!(
            got,
            vec![want; angles.len()],
            "margins {outline} and {window}, by angle"
        );
    }
}

/// Unit cells whose whole lower sides lie on a side of the field 2e7 long keep no margin,
/// however fine the resolution and the margin: a foot on so long a side is off by more than
/// both. Raised by a thousandth, the three cells that fit are kept.
#[test]
fn a_cell_on_a_very_long_side_keeps_no_margin() {
    let fine = Resolution::new(Length::from_mm(1e-10)).unwrap();
    let pts = rect_pts(-1e7, 0.0, 1e7, 10.0);
    let field = Region::new(poly(&pts), vec![], fine).unwrap();
    let whole = Clip::Whole { margin: 1e-10 };
    for (x, y, want) in [
        (0.6, 0.499_999_999_999_999_9, 0),
        (0.5, 0.499_999_999_999_999_9, 0),
        (0.6, 0.501, 3),
    ] {
        let l = Lattice::new(CellShape::Square, 1.0, 5e6, 0.0, p(x, y)).unwrap();
        let mut budget = Budget::new(50_000_000);
        let field = core::slice::from_ref(&field);
        let got = plan(
            field,
            &l,
            clips(whole, whole),
            fine,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(got.cells.len(), want, "about ({x}, {y})");
    }
}

#[test]
fn a_triangle_field_the_size_of_one_cell_gets_that_cell_even_a_little_larger() {
    let l = lattice(CellShape::Triangle);
    let snap = Clip::Snap { inset: 0 };
    for grow in [0.0, 0.05] {
        let pts: Vec<Point2> = l
            .polygon(0, 0)
            .unwrap()
            .iter()
            .map(|q| p(q.x * (1.0 + grow), q.y * (1.0 + grow)))
            .collect();
        let plan = run(&[region(poly(&pts), vec![])], &l, clips(snap, snap));
        assert_eq!(plan.cells.len(), 1, "{grow}");
        assert_eq!(
            (plan.cells[0].i, plan.cells[0].j, plan.cells[0].kind),
            (0, 0, CellKind::Whole)
        );
    }
}

#[test]
fn a_step_between_two_edges_that_snap_onto_one_line_vanishes() {
    // A bottom edge with a small step: both parts snap up to y = -s/2, the step goes, and
    // the cells are the plain rectangle's.
    let l = lattice(CellShape::Square);
    let (n, m) = (5, 3);
    let (xr, yt) = ((n - 1) as f64 * P + S / 2.0, (m - 1) as f64 * P + S / 2.0);
    let stepped = region(
        poly(&[
            p(-S / 2.0 - 0.1, -S / 2.0 - 0.3),
            p(7.0, -S / 2.0 - 0.3),
            p(7.0, -S / 2.0 - 0.1),
            p(xr, -S / 2.0 - 0.1),
            p(xr, yt),
            p(-S / 2.0 - 0.1, yt),
        ]),
        vec![],
    );
    let snap = Clip::Snap { inset: 0 };
    let plan = run(&[stepped], &l, clips(snap, snap));
    assert!(plan.notes.is_empty(), "{:?}", plan.notes);
    assert_eq!(plan.whole(), n * m);
    assert_eq!(plan.cells.len(), n * m);
}

#[test]
fn a_loop_narrower_than_the_lattice_lines_collapses_and_stays_as_drawn() {
    // A sliver between two square-grid lines: its bottom snaps up past its top.
    let l = lattice(CellShape::Square);
    let sliver = rect(-1.0, 2.6, 1.0, 3.0);
    let snap = Clip::Snap { inset: 0 };
    let plan = run(&[sliver], &l, clips(snap, snap));
    assert!(matches!(
        plan.notes.as_slice(),
        [Note::NotSnapped {
            why: SnapRefusal::Collapses,
            ..
        }]
    ));
}

#[test]
fn circles_on_either_grid_are_whole_and_snap_acts_as_whole_for_them() {
    let (x0, y0, x1, y1) = (-3.37, 1.91, 47.13, 38.29);
    for grid in [DotGrid::Square, DotGrid::Hexagonal] {
        let l = lattice(CellShape::Circle { grid });
        let whole = run(&[rect(x0, y0, x1, y1)], &l, clips(Clip::WHOLE, Clip::WHOLE));
        let snap = Clip::Snap { inset: 0 };
        let snapped = run(&[rect(x0, y0, x1, y1)], &l, clips(snap, snap));
        assert_eq!(snapped.notes, vec![Note::SnapActsAsWhole]);
        assert_eq!(whole.cells, snapped.cells);
        // A circle cell is whole exactly when its centre is a radius inside every side.
        let mut want: Vec<(i64, i64)> = near(&l, x0, y0, x1, y1)
            .into_iter()
            .filter(|&(i, j)| {
                let c = l.centre(i, j);
                c.x - S / 2.0 > x0 && c.x + S / 2.0 < x1 && c.y - S / 2.0 > y0 && c.y + S / 2.0 < y1
            })
            .collect();
        want.sort_unstable();
        let mut got: Vec<(i64, i64)> = whole.cells.iter().map(|c| (c.i, c.j)).collect();
        got.sort_unstable();
        assert_eq!(got, want, "{grid:?}");
    }
}

#[test]
fn moving_the_field_and_anchor_by_a_lattice_vector_moves_every_cell_with_it() {
    let field = |dx: f64, dy: f64| {
        let hole: Vec<Segment> = vec![Segment::circle(
            p(15.0 + dx, 12.0 + dy),
            4.0,
            Sense::Reversed,
        )];
        region(
            poly(&rect_pts(-3.37 + dx, 1.91 + dy, 37.13 + dx, 28.29 + dy)),
            vec![hole],
        )
    };
    let base = Lattice::new(CellShape::Hexagon, S, W, 0.0, p(0.0, 0.0)).unwrap();
    let v = base.centre(3, -2);
    let moved = Lattice::new(CellShape::Hexagon, S, W, 0.0, v).unwrap();
    for c in [Clip::WHOLE, Clip::Free] {
        let a = run(&[field(0.0, 0.0)], &base, clips(c, c));
        let b = run(&[field(v.x, v.y)], &moved, clips(c, c));
        assert_eq!(a.cells.len(), b.cells.len());
        for (x, y) in a.cells.iter().zip(&b.cells) {
            assert_eq!((x.i, x.j, x.kind), (y.i, y.j, y.kind));
            assert!(close(x.area, y.area, 1e-9));
        }
        // Moving the anchor alone by the same vector renumbers the same cells.
        let c2 = run(&[field(0.0, 0.0)], &moved, clips(c, c));
        assert_eq!(c2.cells.len(), a.cells.len());
        for (x, y) in a.cells.iter().zip(&c2.cells) {
            assert_eq!((x.i - 3, x.j + 2), (y.i, y.j));
        }
    }
}

#[test]
fn a_rotated_grid_over_a_rotated_field_gets_the_cells_of_the_unrotated_one() {
    let angle = 0.37;
    let anchor = p(1.5, -2.25);
    let pts = rect_pts(-3.37, 1.91, 37.13, 28.29);
    let turn = |q: Point2| {
        let (s, c) = fmath::sin_cos(angle);
        let (x, y) = (q.x - anchor.x, q.y - anchor.y);
        p(anchor.x + c * x - s * y, anchor.y + s * x + c * y)
    };
    let turned: Vec<Point2> = pts.iter().map(|&q| turn(q)).collect();
    let a = Lattice::new(CellShape::Hexagon, S, W, 0.0, anchor).unwrap();
    let b = Lattice::new(CellShape::Hexagon, S, W, angle, anchor).unwrap();
    for c in [Clip::WHOLE, Clip::Free, Clip::Snap { inset: 0 }] {
        let x = run(&[region(poly(&pts), vec![])], &a, clips(c, c));
        let y = run(&[region(poly(&turned), vec![])], &b, clips(c, c));
        assert_eq!(x.cells.len(), y.cells.len(), "{c:?}");
        for (u, v) in x.cells.iter().zip(&y.cells) {
            assert_eq!((u.i, u.j, u.kind), (v.i, v.j, v.kind), "{c:?}");
            assert!(close(u.area, v.area, 1e-9));
        }
    }
}

#[test]
fn an_empty_field_or_one_too_small_for_a_cell_has_no_cells() {
    let l = lattice(CellShape::Hexagon);
    for c in [Clip::WHOLE, Clip::Free, Clip::Snap { inset: 0 }] {
        assert!(run(&[], &l, clips(c, c)).cells.is_empty());
        let tiny = run(
            &[rect(10.1, 10.1, 10.3, 10.2)],
            &l,
            clips(Clip::WHOLE, Clip::WHOLE),
        );
        assert!(tiny.cells.is_empty());
    }
}

#[test]
fn a_field_reaching_more_cells_than_the_budget_is_refused_before_planning() {
    let l = lattice(CellShape::Hexagon);
    let big = rect(0.0, 0.0, 1e5, 1e5);
    let mut budget = Budget::new(100_000);
    let r = plan(
        &[big],
        &l,
        clips(Clip::WHOLE, Clip::WHOLE),
        res(),
        &mut budget,
        &Stop::new(),
    );
    assert!(matches!(r, Err(CellGridError::Exhausted(_))));
    let stop = Stop::new();
    stop.set();
    let r = plan(
        &[rect(0.0, 0.0, 50.0, 50.0)],
        &l,
        clips(Clip::WHOLE, Clip::WHOLE),
        res(),
        &mut Budget::unlimited(),
        &stop,
    );
    assert_eq!(r, Err(CellGridError::Stopped));
}

#[test]
fn a_field_of_thirty_thousand_cells_is_planned_whole_inside() {
    let l = lattice(CellShape::Hexagon);
    let snap = Clip::Snap { inset: 0 };
    let plan = run(&[rect(0.0, 0.0, 1000.0, 1000.0)], &l, clips(snap, snap));
    assert!(plan.cells.len() > 25_000);
    assert!(plan.open_area() < 1e6);
    // Every whole cell is inside the field.
    for c in plan.cells.iter().filter(|c| c.kind == CellKind::Whole) {
        let q = l.polygon(c.i, c.j).unwrap();
        assert!(
            q.iter()
                .all(|v| v.x > -1e-6 && v.x < 1000.0 + 1e-6 && v.y > -1e-6 && v.y < 1000.0 + 1e-6)
        );
    }
}

#[test]
fn numbers_out_of_range_are_refused_by_cause() {
    let o = p(0.0, 0.0);
    let hex = CellShape::Hexagon;
    assert_eq!(
        Lattice::new(hex, 0.0, W, 0.0, o),
        Err(CellGridError::Size(0.0))
    );
    assert!(matches!(
        Lattice::new(hex, f64::NAN, W, 0.0, o),
        Err(CellGridError::Size(_))
    ));
    assert_eq!(
        Lattice::new(hex, S, -1.0, 0.0, o),
        Err(CellGridError::Web(-1.0))
    );
    assert!(matches!(
        Lattice::new(hex, S, W, f64::NAN, o),
        Err(CellGridError::Angle(_))
    ));
    assert!(matches!(
        Lattice::new(hex, S, W, 0.0, p(f64::INFINITY, 0.0)),
        Err(CellGridError::Anchor(_))
    ));
    for sides in [2, 65] {
        let shape = CellShape::Polygon {
            sides,
            grid: DotGrid::Square,
        };
        assert_eq!(
            Lattice::new(shape, S, W, 0.0, o),
            Err(CellGridError::Sides(sides))
        );
    }
    let l = lattice(hex);
    let f = [rect(0.0, 0.0, 10.0, 10.0)];
    let go = |c: Clips| plan(&f, &l, c, res(), &mut Budget::unlimited(), &Stop::new());
    assert_eq!(
        go(clips(Clip::Whole { margin: -1.0 }, Clip::Free)),
        Err(CellGridError::Margin(-1.0))
    );
    assert_eq!(
        go(clips(Clip::Free, Clip::Snap { inset: 1001 })),
        Err(CellGridError::Inset(1001))
    );
    let tiny = Lattice::new(hex, 1e-6, W, 0.0, o).unwrap();
    assert!(matches!(
        plan(
            &f,
            &tiny,
            clips(Clip::Free, Clip::Free),
            res(),
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(CellGridError::SizeUnderResolution { .. })
    ));
    for e in [
        CellGridError::Size(0.0),
        CellGridError::Inset(1001),
        CellGridError::Stopped,
    ] {
        assert!(!e.to_string().is_empty() && !e.name().is_empty());
    }
}

#[test]
fn a_cubic_edge_is_measured_exactly_for_whole_and_refused_by_the_trim() {
    let l = lattice(CellShape::Square);
    let outer = vec![
        Segment::line(p(-10.0, -10.0), p(40.0, -10.0)),
        Segment::cubic(p(40.0, -10.0), p(50.0, 0.0), p(50.0, 20.0), p(40.0, 30.0)),
        Segment::line(p(40.0, 30.0), p(-10.0, 30.0)),
        Segment::line(p(-10.0, 30.0), p(-10.0, -10.0)),
    ];
    let field = region(outer, vec![]);
    let whole = run(
        core::slice::from_ref(&field),
        &l,
        clips(Clip::WHOLE, Clip::WHOLE),
    );
    assert!(whole.whole() > 20);
    // Every whole cell's corners are inside the field.
    for c in &whole.cells {
        for q in l.polygon(c.i, c.j).unwrap() {
            assert_eq!(field.classify(q).unwrap(), scx_planar::Place::Inside);
        }
    }
    let r = plan(
        &[field],
        &l,
        clips(Clip::Free, Clip::Free),
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(matches!(
        r,
        Err(CellGridError::Boolean(
            scx_planar::RegionBooleanError::GeneralCurve
        ))
    ));
}

#[test]
fn planning_twice_gives_the_same_plan() {
    let field = plan_field();
    let l = lattice(CellShape::Hexagon);
    for c in [Clip::WHOLE, Clip::Free, Clip::Snap { inset: 0 }] {
        assert_eq!(
            run(core::slice::from_ref(&field), &l, clips(c, c)),
            run(core::slice::from_ref(&field), &l, clips(c, c))
        );
    }
}

/// The convex counter-clockwise `pts` inside the convex counter-clockwise `field`.
fn clip_convex(pts: &[Point2], field: &[Point2]) -> Vec<Point2> {
    let mut v = pts.to_vec();
    for k in 0..field.len() {
        let (a, b) = (field[k], field[(k + 1) % field.len()]);
        let side = |q: Point2| (b.x - a.x) * (q.y - a.y) - (b.y - a.y) * (q.x - a.x);
        let n = v.len();
        let mut out = Vec::new();
        for m in 0..n {
            let (u, w) = (v[m], v[(m + 1) % n]);
            let (fu, fw) = (side(u), side(w));
            if fu >= 0.0 {
                out.push(u);
            }
            if (fu < 0.0 && fw > 0.0) || (fu > 0.0 && fw < 0.0) {
                let t = fu / (fu - fw);
                out.push(p(u.x + t * (w.x - u.x), u.y + t * (w.y - u.y)));
            }
        }
        v = out;
        if v.is_empty() {
            break;
        }
    }
    v
}

#[test]
fn free_cells_cut_by_a_slanted_edge_are_valid_regions_of_the_exact_clip_area() {
    let tri = [p(0.3, 0.2), p(61.7, 9.1), p(20.9, 44.6)];
    let field = region(poly(&tri), vec![]);
    for shape in [CellShape::Hexagon, CellShape::Square, CellShape::Triangle] {
        let l = lattice(shape);
        for clip in [Clip::Free, Clip::Snap { inset: 0 }] {
            let plan = run(core::slice::from_ref(&field), &l, clips(clip, clip));
            let mut trimmed = 0;
            for c in plan.cells.iter().filter(|c| c.kind != CellKind::Fallback) {
                let want = shoelace(&clip_convex(&l.polygon(c.i, c.j).unwrap(), &tri));
                if clip == Clip::Free {
                    assert!(close(c.area, want, 1e-9), "{shape:?} {} {}", c.i, c.j);
                }
                if c.kind == CellKind::Free {
                    trimmed += 1;
                    for r in &c.regions {
                        // Rebuilding with every check accepts it and agrees on the area.
                        let again = Region::new(r.outer().segments().to_vec(), vec![], res());
                        assert!(close(again.unwrap().area(), r.area(), 1e-12));
                    }
                }
            }
            if clip == Clip::Free {
                assert!(trimmed > 20, "{shape:?}");
            }
        }
    }
}

#[test]
fn an_edge_a_few_resolutions_from_a_cell_corner_is_still_cut_to_the_exact_area() {
    let l = lattice(CellShape::Hexagon);
    let corner = l.polygon(4, 3).unwrap();
    let left = corner.iter().map(|q| q.x).fold(f64::INFINITY, f64::min);
    for off in [-3e-6, -3e-7, 3e-8, 3e-7, 3e-6, 3e-5] {
        let (x0, y0, x1, y1) = (left + off, -40.0, 80.0, 90.0);
        let plan = run(&[rect(x0, y0, x1, y1)], &l, clips(Clip::Free, Clip::Free));
        for c in &plan.cells {
            let want = shoelace(&clip_box(&l.polygon(c.i, c.j).unwrap(), x0, y0, x1, y1));
            assert!((c.area - want).abs() < 1e-5, "{off} {} {}", c.i, c.j);
        }
        assert!(plan.cells.iter().any(|c| c.i == 4 && c.j == 3), "{off}");
    }
}
