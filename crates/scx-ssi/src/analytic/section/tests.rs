// Written for solidcorex. Apache-2.0.
//! The bound on a section's distance from the generators at the ends of its sweep.

use super::Section;
use scx_num::fmath;

fn level(delta: f64) -> Section {
    Section {
        delta,
        e: 1.0,
        f: 0.0,
        at: 0.0,
    }
}

/// Two ends with no number between them: the middle is one of the ends, so halving gives the
/// same stretch again, and the search must end there. Both points lie on the generators at the
/// ends, so the section is beside them.
#[test]
fn a_sweep_between_adjacent_numbers_ends() {
    let far = 34_359_738_368.0_f64;
    assert!(level(4.0).beside(1.0, [far, far.next_up()], 1e-5));
    assert!(level(4.0).beside(1.0, [far.next_down(), far], 1e-5));
    assert!(level(1e11).beside(1.0, [1.0, 1.0_f64.next_up()], 1e-5));
}

/// The same with a few numbers between the ends: halving comes to adjacent ones well before its
/// own limit, and a middle that is farther than the tolerance still answers no.
#[test]
fn a_sweep_of_a_few_numbers_is_searched_to_the_last() {
    let far = 34_359_738_368.0_f64;
    let step = far.next_up() - far;
    let sweep = [far, far + 4.0 * step];
    // The middle lies two steps from either end on a circle of radius 4.
    let middle = 8.0 * step;
    assert!(level(4.0).beside(1.0, sweep, 1.01 * middle));
    assert!(!level(4.0).beside(1.0, sweep, 0.99 * middle));
}

/// A section whose farthest point is at the tolerance leaves stretches open about it however
/// often they are halved: the search ends, and answers by the tolerance on either side.
#[test]
fn a_section_that_reaches_the_tolerance_is_settled_on_either_side() {
    let (k, half) = (0.01_f64, 1.0_f64);
    let q = fmath::sin(0.5 * half);
    let far = 2.0 * k * q * ((1.0 + k * k * (1.0 - q * q)) / (1.0 + k * k)).sqrt();
    let sweep = [0.3, 0.3 + 2.0 * half];
    for tol in [far * (1.0 + 1e-12), far * 1.001] {
        assert!(level(1.0).beside(k, sweep, tol));
    }
    for tol in [far * (1.0 - 1e-12), far * 0.999] {
        assert!(!level(1.0).beside(k, sweep, tol));
    }
}
