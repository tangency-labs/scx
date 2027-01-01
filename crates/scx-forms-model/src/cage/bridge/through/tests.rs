// Written for solidcorex. Apache-2.0.

use super::*;

fn corner(name: usize, x: f64, y: f64, z: f64) -> Corner {
    (name, Point3::new(x, y, z))
}

/// The triangle (0, 0), (4, 0), (0, 4) in the plane z = 0.
fn flat() -> Triangle {
    [
        corner(0, 0.0, 0.0, 0.0),
        corner(1, 4.0, 0.0, 0.0),
        corner(2, 0.0, 4.0, 0.0),
    ]
}

/// Both orders, and every turn and side of both triangles, must agree.
fn meets(one: Triangle, other: Triangle) -> bool {
    let turns = |[a, b, c]: Triangle| {
        [
            [a, b, c],
            [b, c, a],
            [c, a, b],
            [c, b, a],
            [b, a, c],
            [a, c, b],
        ]
    };
    let found = meet(&one, &other);
    for one in turns(one) {
        for other in turns(other) {
            assert_eq!(meet(&one, &other), found);
            assert_eq!(meet(&other, &one), found);
        }
    }
    found
}

#[test]
fn triangles_with_nothing_in_common() {
    let upright = |x: f64, low: f64| {
        [
            corner(3, x, 1.0, low),
            corner(4, x, 1.0, low + 2.0),
            corner(5, x, 2.0, low + 2.0),
        ]
    };
    assert!(meets(flat(), upright(1.0, -1.0)));
    // It touches with one corner, or ends just above, or stands beside.
    assert!(meets(flat(), upright(1.0, 0.0)));
    assert!(!meets(flat(), upright(1.0, 1e-12)));
    assert!(!meets(flat(), upright(3.5, -1.0)));
    // In one plane: inside, across, and apart.
    let shifted = |by: f64, size: f64| {
        [
            corner(3, by, by, 0.0),
            corner(4, by + size, by, 0.0),
            corner(5, by, by + size, 0.0),
        ]
    };
    assert!(meets(flat(), shifted(0.5, 0.5)));
    assert!(meets(flat(), shifted(1.0, 4.0)));
    assert!(!meets(flat(), shifted(2.5, 1.0)));
}

#[test]
fn triangles_that_share_a_corner_or_an_edge() {
    let at_corner = |a: Point3, b: Point3| [flat()[0], (3, a), (4, b)];
    let p = Point3::new;
    // From the corner up and away, and with its far side through the flat one.
    assert!(!meets(
        flat(),
        at_corner(p(1.0, 0.0, 1.0), p(0.0, 1.0, 1.0))
    ));
    assert!(meets(
        flat(),
        at_corner(p(1.0, 1.0, 1.0), p(1.0, 1.0, -1.0))
    ));
    // In the plane, beside it and over it.
    assert!(!meets(
        flat(),
        at_corner(p(-1.0, 0.0, 0.0), p(0.0, -1.0, 0.0))
    ));
    assert!(meets(flat(), at_corner(p(1.0, 2.0, 0.0), p(2.0, 1.0, 0.0))));
    // On the edge from (0, 0) to (4, 0): hinged up, laid flat outwards, and folded over.
    let hinged = |a: Point3| [flat()[0], flat()[1], (3, a)];
    assert!(!meets(flat(), hinged(p(1.0, 1.0, 1e-12))));
    assert!(!meets(flat(), hinged(p(1.0, -1.0, 0.0))));
    assert!(meets(flat(), hinged(p(1.0, 1.0, 0.0))));
}

/// A strip of faces along x, 1 wide and level, is no crossing. One that comes back through its own
/// beginning is, and the work grows with the strip and not with its square.
#[test]
fn a_strip_is_searched_in_step_with_its_length() {
    let strip = |n: usize, back: bool| {
        let mut levels: Vec<Level> = (0..=n)
            .map(|i| {
                let x = i as f64;
                vec![[corner(2 * i, x, 0.0, 0.0), corner(2 * i + 1, x, 1.0, 0.0)]]
            })
            .collect();
        let far = n as f64;
        let ends = [(far, 2.0), (0.5, 2.0), (0.5, -1.0)];
        for (i, &(x, z)) in ends.iter().enumerate().filter(|_| back) {
            let name = 2 * (n + 1 + i);
            levels.push(vec![[corner(name, x, 0.2, z), corner(name + 1, x, 0.8, z)]]);
        }
        let mut work = 0;
        let found = runs_through_itself(&levels, 2 * n + 8, |size| {
            work += size;
            Ok::<(), CageError>(())
        });
        (found.unwrap(), work)
    };
    assert!(!strip(100, false).0 && strip(100, true).0);
    let (short, long) = (strip(256, false).1, strip(1024, false).1);
    assert!(long < 5 * short, "{short} and {long}");
}

/// A face whose ends stand square to each other is halved once: 45 degrees a part.
#[test]
fn a_row_is_cut_where_its_ways_across_turn_far() {
    let low = [corner(0, -1.0, 0.0, 0.0), corner(1, 1.0, 0.0, 0.0)];
    let high = [corner(2, 0.0, -1.0, 2.0), corner(3, 0.0, 1.0, 2.0)];
    assert!(turns_far(&low, &high));
    let mut names = 4;
    let middle = halfway(&vec![low], &vec![high], &mut names);
    assert_eq!(names, 6);
    assert_eq!(
        middle,
        [[corner(4, -0.5, -0.5, 1.0), corner(5, 0.5, 0.5, 1.0)]]
    );
    assert!(!turns_far(&low, &middle[0]) && !turns_far(&middle[0], &high));
}
