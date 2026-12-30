// Written for solidcorex. Apache-2.0.

use super::*;
use scx_p21::parse;

fn exchange(functions: &[&str]) -> scx_p21::Exchange {
    let records = functions.iter().enumerate();
    let records = records.map(|(i, f)| format!("#{}={f};\n", i + 1));
    let records: String = records.collect();
    let text = format!(
        "ISO-10303-21;HEADER;FILE_DESCRIPTION((''),'2;1');FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA((''));ENDSEC;DATA;{records}ENDSEC;END-ISO-10303-21;"
    );
    parse(&text).unwrap().exchange
}

fn axis(knots: &[f64], domain: [f64; 2], e: &Instance) -> Result<Axis> {
    let reals = |x: &[f64]| x.iter().copied().map(Param::Real).collect::<Vec<_>>();
    Axis::new(&reals(knots), &Param::List(reals(&domain)), e)
}

fn coefficients(grid: &Grid, e: &Instance) -> Vec<f64> {
    let exact = grid.coefficients(e, |_| Ok::<_, Fault>(())).unwrap();
    exact.iter().map(Q::to_f64_approx).collect()
}

/// A function of the grid is itself, whatever its degree and however often its knots repeat.
#[test]
fn a_function_of_the_grid_has_one_coefficient() {
    let functions = [
        "LOCAL_B_SPLINE('',5,(1,2),(6,1))",
        "LOCAL_B_SPLINE('',5,(1,2,3),(5,1,1))",
        "LOCAL_B_SPLINE('',5,(1,2,3,4),(4,1,1,1))",
        "LOCAL_B_SPLINE('',5,(1,2,3,4),(3,1,1,2))",
        "LOCAL_B_SPLINE('',5,(1,2,3,4),(2,1,1,3))",
        "LOCAL_B_SPLINE('',5,(1,2,3,4),(1,1,1,4))",
        "LOCAL_B_SPLINE('',5,(2,3,4),(1,1,5))",
        "LOCAL_B_SPLINE('',5,(3,4),(1,6))",
    ];
    let ex = exchange(&functions);
    let all: Vec<_> = (1..=8).map(|id| ex.get(id).unwrap()).collect();
    let mut a = axis(&[0.0, 0.3, 1.0, 7.0], [0.0, 7.0], all[0]).unwrap();
    for e in &all {
        a.include(e).unwrap();
    }
    assert_eq!(a.count, 8);
    let grid = a.grid().unwrap();
    assert_eq!(grid.mult, [6, 1, 1, 6]);
    for (i, e) in all.into_iter().enumerate() {
        let mut one = vec![0.0; 8];
        one[i] = 1.0;
        assert_eq!(coefficients(&grid, e), one, "{i}");
    }
}

/// A domain from 1/2 to 5/2 on the knots 0, 1, 2, 3: the hats at 1 and 2 have a half at the ends, and
/// what is wholly outside has nothing.
#[test]
fn a_function_is_cut_at_the_ends_of_the_domain() {
    let ex = exchange(&[
        "LOCAL_B_SPLINE('',1,(1,2,3),(1,1,1))",
        "(LOCAL_B_SPLINE(1,(2,3,4),(1,1,1)) REPRESENTATION_ITEM(''))",
        "LOCAL_B_SPLINE('',1,(4,5),(2,1))",
    ]);
    let all: Vec<_> = (1..=3).map(|id| ex.get(id).unwrap()).collect();
    let mut a = axis(&[0.0, 1.0, 2.0, 3.0, 4.0], [0.5, 2.5], all[0]).unwrap();
    for e in &all {
        a.include(e).unwrap();
    }
    let grid = a.grid().unwrap();
    assert_eq!(grid.knots, [0.5, 1.0, 2.0, 2.5]);
    assert_eq!(coefficients(&grid, all[0]), [0.5, 1.0, 0.0, 0.0]);
    assert_eq!(coefficients(&grid, all[1]), [0.0, 0.0, 1.0, 0.5]);
    assert_eq!(coefficients(&grid, all[2]), [0.0; 4]);
}

/// A knot inside the domain is repeated no more often than the degree, and at an end or past it once
/// more.
#[test]
fn the_knots_of_a_function_are_checked() {
    let knots = [0.0, 1.0, 2.0, 3.0];
    let run = |f: &str, domain| {
        let ex = exchange(&[f]);
        let e = ex.get(1).unwrap();
        axis(&knots, domain, e)?.include(e)
    };
    let all = [0.0, 3.0];
    for (f, domain, want) in [
        ("LOCAL_B_SPLINE('',2,(1,2),(3,1))", all, Ok(())),
        ("LOCAL_B_SPLINE('',2,(2,3),(3,1))", all, Err(Fault::Support)),
        ("LOCAL_B_SPLINE('',2,(2,3),(3,1))", [1.0, 3.0], Ok(())),
        ("LOCAL_B_SPLINE('',2,(2,3),(3,1))", [1.5, 3.0], Ok(())),
        ("LOCAL_B_SPLINE('',2,(2,3),(2,2))", all, Ok(())),
        ("LOCAL_B_SPLINE('',2,(1,2),(4,0))", all, Err(Fault::Support)),
        ("LOCAL_B_SPLINE('',2,(1,2),(2,1))", all, Err(Fault::Support)),
        ("LOCAL_B_SPLINE('',2,(1,5),(3,1))", all, Err(Fault::Support)),
        ("LOCAL_B_SPLINE('',2,(0,2),(3,1))", all, Err(Fault::Support)),
        ("LOCAL_B_SPLINE('',2,(2,1),(1,3))", all, Err(Fault::Support)),
        ("LOCAL_B_SPLINE('',2,(1,2),(3))", all, Err(Fault::Support)),
        ("LOCAL_B_SPLINE('',0,(1,2),(1,1))", all, Err(Fault::Support)),
        (
            "LOCAL_B_SPLINE('',-1,(1,2),(1,1))",
            all,
            Err(Fault::Support),
        ),
        (
            "LOCAL_B_SPLINE('',32,(1,2),(33,1))",
            all,
            Err(Fault::Unsupported),
        ),
        // The same component twice could say two things.
        (
            "(LOCAL_B_SPLINE(2,(1,2),(3,1)) LOCAL_B_SPLINE(2,(1,2),(1,3)))",
            all,
            Err(Fault::Unsupported),
        ),
        (
            "(LOCAL_B_SPLINE(2,(1,2),(3,1)) REPRESENTATION_ITEM('') REPRESENTATION_ITEM(''))",
            all,
            Err(Fault::Unsupported),
        ),
        (
            "(LOCAL_B_SPLINE(2,(1,2),(3,1)) POINT() REPRESENTATION_ITEM(''))",
            all,
            Err(Fault::Unsupported),
        ),
    ] {
        assert_eq!(run(f, domain), want, "{f} on {domain:?}");
    }
}
