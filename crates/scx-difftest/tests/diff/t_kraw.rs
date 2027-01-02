// Written for solidcorex. Apache-2.0.
//! `scx-algo`: `krawczyk.rs` (with `inverse4` and `solve4`), against the pin's file made
//! public by the build script (its items are `pub(crate)` there).
//!
//! The callbacks' error is the pin's `SolidError` on the pin's side and the same shape as a
//! pin-free [`PinError`] on scx's (the scx functions are generic over it; [`E`]), so an
//! injected error is compared whole (`Display`, class, cause). Each
//! callback logs its calls, and fails at a chosen call (`fail / 3`) with an error
//! (`fail % 3 == 1`) or a `None` (`fail % 3 == 2`), so the number of calls, the points and
//! boxes evaluated and the result are compared at every call position. `solve4`'s singular
//! system is compared by class, operation and failure (`kz_err`; its text differs by design,
//! report 53 section 8).
//!
//! `krawczyk_region` widens on where the pin's eight steps stop (scx's second widening,
//! research 80, "`BL3c` as built"), so where the pin is left unproved scx may prove a box.
//! Each such difference is judged ([`krawczyk_better`]): the pin's search ran all its steps
//! unproved, scx's search begins with the pin's to the bit, and scx's result is a box holding
//! the true root, unique in its region (labelled `better`, and listed), unproved still, or
//! the failure injected past the pin's last call.
//!
//! An entry of `C` past the largest double has that double as its near end, where the pin has a NaN
//! and `contraction`'s norm loses the row (row PF2066, #4802). `kz_operator` and `kz_taylor` judge
//! each such input by [`operator_past_largest`] and [`taylor_past_largest`]: scx's own answer to the
//! bit, and the norm that `C`'s own entries give.
#![allow(clippy::type_complexity)] // the callbacks' types, as the pin writes them

use crate::diff;
use crate::harness::{Applies, List, Out, PinDefect, RecBetter, Tol, Verdict, want};
use crate::pin_err::PinError;
use crate::solvers::{Class, pin_error};
use crate::t_interval::own;
#[cfg(scx_pin_recorder)]
use solidcore::SolidError;
use std::sync::Mutex;

type XIvl = scx_num::interval::Ivl;
#[cfg(scx_pin_recorder)]
type SIvl = solidcore::blend::fillet_section::interval::Ivl;
type Res<T> = Result<Option<T>, (String, PinError)>;

/// Each side's callback error: scx's a [`PinError`], the pin's its own `SolidError` (by the
/// side's interval, which every body names as `m::interval::Ivl`).
trait Side {
    type Err;
}
impl Side for XIvl {
    type Err = PinError;
}
#[cfg(scx_pin_recorder)]
impl Side for SIvl {
    type Err = SolidError;
}
type E<I> = <I as Side>::Err;

/// The injected error of class `c`, as either side's error type.
fn side_err<E: From<PinError>>(c: Class) -> E {
    E::from(pin_error(c))
}
/// One call of `kz_krawczyk1`: its result and the value and Jacobian logs.
type Call1<I, T> = (Res<T>, Vec<[I; 1]>, Vec<[I; 1]>);
/// `kz_krawczyk1`'s result: `krawczyk_region`'s call, then `krawczyk`'s.
type K1<I> = (Call1<I, ([I; 1], [I; 1])>, Call1<I, [I; 1]>);
/// `kz_krawczyk2`'s result.
type K2<I> = Option<([f64; 2], [[f64; 2]; 2], Res<([I; 2], [I; 2])>, Vec<[I; 2]>)>;
/// `kz_krawczyk3`'s result.
type K3<I> = (Res<([I; 2], [I; 2])>, Vec<[I; 2]>);
/// A box as its components' ends.
type Bx = Vec<(f64, f64)>;

/// Either side's interval, as its ends.
trait Ends {
    fn ends(&self) -> (f64, f64);
}
impl Ends for XIvl {
    fn ends(&self) -> (f64, f64) {
        (self.lo, self.hi)
    }
}
#[cfg(scx_pin_recorder)]
impl Ends for SIvl {
    fn ends(&self) -> (f64, f64) {
        (self.lo, self.hi)
    }
}
fn bx<I: Ends>(b: &[I]) -> Bx {
    b.iter().map(Ends::ends).collect()
}

/// One Krawczyk call in plain values: its result (the root box and, where returned, the
/// region; the error's text) and each callback's log.
#[derive(PartialEq, Debug)]
struct Plain {
    result: Result<Option<(Bx, Option<Bx>)>, String>,
    logs: Vec<Vec<Bx>>,
}

fn plain<I: Ends, const N: usize>(
    result: Result<Option<(Bx, Option<Bx>)>, &(String, PinError)>,
    logs: &[&[[I; N]]],
) -> Plain {
    Plain {
        result: result.map_err(|e| e.0.clone()),
        logs: logs
            .iter()
            .map(|l| l.iter().map(|b| bx(b)).collect())
            .collect(),
    }
}

/// Whether box `b` meets the point `x`, `slack` wide.
fn meets(b: &[(f64, f64)], x: &[f64], slack: f64) -> bool {
    b.iter().zip(x).all(|(&(lo, hi), &x)| {
        lo <= x + slack * (1.0 + x.abs()) && x - slack * (1.0 + x.abs()) <= hi
    })
}

/// Whether a proved `root` (in `region`, where given) holds one of the true `roots` and
/// its region no other: the text says which, or why not.
fn holds(root: &Bx, region: Option<&Bx>, roots: &[Vec<f64>], slack: f64) -> Result<String, String> {
    let Some(i) = roots.iter().position(|x| meets(root, x, slack)) else {
        return Err(format!(
            "the root box {root:?} holds none of the roots {roots:?}"
        ));
    };
    if let Some(region) = region {
        let others = roots.iter().enumerate().filter(|&(j, _)| j != i);
        if let Some((_, x)) = others.clone().find(|(_, x)| meets(region, x, slack)) {
            return Err(format!(
                "the region {region:?} holds the other root {x:?} too"
            ));
        }
    }
    Ok(format!(
        "proved {root:?} (region {region:?}) round the root {:?}",
        roots[i]
    ))
}

/// The verdict on one call where scx and the pin differ (`None` where they agree): see the
/// module docs. `truth` judges a proved box and its region.
fn judge(
    pin: &Plain,
    scx: &Plain,
    fail: usize,
    truth: &dyn Fn(&Bx, Option<&Bx>) -> Result<String, String>,
) -> Result<Option<Verdict>, String> {
    if pin == scx {
        return Ok(None);
    }
    if pin.result != Ok(None) {
        return Err(format!("the pin's result is not unproved: {pin:?}"));
    }
    let calls = |p: &Plain| p.logs.iter().map(Vec::len).sum::<usize>();
    if calls(pin) != 1 + scx_algo::krawczyk::KRAWCZYK_STEPS {
        return Err(format!("the pin stopped before its last step: {pin:?}"));
    }
    if pin
        .logs
        .iter()
        .zip(&scx.logs)
        .any(|(p, x)| !x.starts_with(p))
    {
        return Err("scx's search does not begin with the pin's".to_owned());
    }
    let injected = !fail.is_multiple_of(3) && fail / 3 + 1 == calls(scx);
    match &scx.result {
        Ok(Some((root, region))) => truth(root, region.as_ref()).map(|w| Some(Verdict::Better(w))),
        Ok(None) | Err(_) if injected => Ok(Some(Verdict::Labelled(
            "a longer search, to the failure injected past the pin's last call",
        ))),
        Ok(None) => Ok(Some(Verdict::Labelled("a longer search, still unproved"))),
        Err(e) => Err(format!("scx failed: {e}")),
    }
}

/// The verdicts on a test's calls as one: `better` where any call is, listing those.
fn verdict(calls: Vec<Option<Verdict>>) -> Result<Verdict, String> {
    let mut better = Vec::new();
    let mut label = None;
    for v in calls.into_iter().flatten() {
        match v {
            Verdict::Better(w) => better.push(w),
            Verdict::Labelled(why) => label = label.or(Some(why)),
            Verdict::Defect => {}
        }
    }
    match (better.is_empty(), label) {
        (false, _) => Ok(Verdict::Better(better.join("; "))),
        (true, Some(why)) => Ok(Verdict::Labelled(why)),
        (true, None) => Err("the results differ, but no call does".to_owned()),
    }
}

/// The pin's calls in a search its eight steps leave unproved.
const PIN_CALLS: usize = 1 + scx_algo::krawczyk::KRAWCZYK_STEPS;

/// The pin's recorded answer for a call, as one scx's run can show it: scx's own (where they
/// agree), or unproved after the pin's calls, the first `PIN_CALLS` of scx's split among its
/// logs (each split of a two-log call). The recorded fingerprint picks which, so the pin is
/// judged on its own answer, not scx's.
fn pin_calls<I: Copy, const N: usize>(logs: &[&Vec<[I; N]>]) -> Vec<Vec<Vec<[I; N]>>> {
    let take = |l: &Vec<[I; N]>, k: usize| (k <= l.len()).then(|| l[..k].to_vec());
    match logs {
        [a] => take(a, PIN_CALLS).map(|a| vec![a]).into_iter().collect(),
        [a, b] => (0..=PIN_CALLS)
            .filter_map(|k| Some(vec![take(a, k)?, take(b, PIN_CALLS - k)?]))
            .collect(),
        _ => Vec::new(),
    }
}

fn recorded(pin: &Out, candidate: impl crate::harness::Bits) -> bool {
    Tol::DEFAULT.agree(&want(candidate), pin)
}

const NOT_A_STOP: &str = "the pin's answer is neither scx's nor unproved after its eight steps \
                          along scx's first calls";

/// `kz_krawczyk1`'s differences: the true roots of `x² − a` are `±√a`.
fn krawczyk1_better() -> RecBetter<(f64, f64, usize), K1<XIvl>> {
    fn check(
        &(a, _, fail): &(f64, f64, usize),
        x: &K1<XIvl>,
        pin: &Out,
    ) -> Result<Verdict, String> {
        let roots: Vec<Vec<f64>> = match a.sqrt() {
            r if r > 0.0 => vec![vec![r], vec![-r]],
            0.0 => vec![vec![0.0]],
            _ => vec![],
        };
        let truth = |root: &Bx, region: Option<&Bx>| holds(root, region, &roots, f64::EPSILON);
        let ((r1, v1, j1), (r2, v2, j2)) = x;
        let none1: Res<([XIvl; 1], [XIvl; 1])> = Ok(None);
        let none2: Res<[XIvl; 1]> = Ok(None);
        // each call's candidates: scx's own, or a stop
        let own1 = vec![(r1, v1.clone(), j1.clone())];
        let own2 = vec![(r2, v2.clone(), j2.clone())];
        let stops1 = pin_calls(&[v1, j1])
            .into_iter()
            .map(|l| (&none1, l[0].clone(), l[1].clone()));
        let stops2 = pin_calls(&[v2, j2])
            .into_iter()
            .map(|l| (&none2, l[0].clone(), l[1].clone()));
        let c1: Vec<_> = own1.into_iter().chain(stops1).collect();
        let c2: Vec<_> = own2.into_iter().chain(stops2).collect();
        let (p1, p2) = c1
            .iter()
            .flat_map(|a| c2.iter().map(move |b| (a, b)))
            .find(|(a, b)| recorded(pin, ((a.0, &a.1, &a.2), (b.0, &b.1, &b.2))))
            .ok_or(NOT_A_STOP)?;
        let region = |r: &Res<([XIvl; 1], [XIvl; 1])>, v: &[[XIvl; 1]], j: &[[XIvl; 1]]| {
            plain(
                r.as_ref()
                    .map(|o| o.as_ref().map(|(b, y)| (bx(b), Some(bx(y))))),
                &[v, j],
            )
        };
        let root = |r: &Res<[XIvl; 1]>, v: &[[XIvl; 1]], j: &[[XIvl; 1]]| {
            plain(
                r.as_ref().map(|o| o.as_ref().map(|b| (bx(b), None))),
                &[v, j],
            )
        };
        verdict(vec![
            judge(
                &region(p1.0, &p1.1, &p1.2),
                &region(r1, v1, j1),
                fail,
                &truth,
            )?,
            judge(&root(p2.0, &p2.1, &p2.2), &root(r2, v2, j2), fail, &truth)?,
        ])
    }
    RecBetter {
        reason: "scx's second widening proves where the pin's eight steps stop",
        check,
    }
}

/// `kz_krawczyk2`'s differences: the true roots are where the circle `|(x − p1, y)| = |p0|`
/// meets the line `p2 x + p3 y = 1`, in closed form.
fn krawczyk2_better() -> RecBetter<([f64; 2], [f64; 4], usize), K2<XIvl>> {
    fn check(
        &(_, p, fail): &([f64; 2], [f64; 4], usize),
        x: &K2<XIvl>,
        pin: &Out,
    ) -> Result<Verdict, String> {
        let Some((xm, xc, xr, xl)) = x else {
            return Err("scx found no Newton root".to_owned());
        };
        let none: Res<([XIvl; 2], [XIvl; 2])> = Ok(None);
        let Some(sl) = pin_calls(&[xl])
            .into_iter()
            .map(|mut l| l.remove(0))
            .find(|l| recorded(pin, Some((xm, xc, &none, l))))
        else {
            return Err(NOT_A_STOP.to_owned());
        };
        let n = scx_num::fmath::hypot(p[2], p[3]);
        let d = (p[2] * p[1] - 1.0) / n;
        let foot = [p[1] - d * p[2] / n, -d * p[3] / n];
        let h2 = p[0] * p[0] - d * d;
        let roots: Vec<Vec<f64>> = if h2 >= 0.0 {
            let h = h2.sqrt();
            let t = [-p[3] / n, p[2] / n];
            vec![
                vec![foot[0] + h * t[0], foot[1] + h * t[1]],
                vec![foot[0] - h * t[0], foot[1] - h * t[1]],
            ]
        } else {
            vec![]
        };
        let truth = |root: &Bx, region: Option<&Bx>| holds(root, region, &roots, 1e-9);
        let xp = plain(
            xr.as_ref()
                .map(|o| o.as_ref().map(|(b, y)| (bx(b), Some(bx(y))))),
            &[xl],
        );
        let sp = plain(Ok(None), &[&sl]);
        verdict(vec![judge(&sp, &xp, fail, &truth)?])
    }
    RecBetter {
        reason: "scx's second widening proves where the pin's eight steps stop",
        check,
    }
}

/// Whether call `k` of a callback with injection `fail` fails, and how.
fn inject(fail: usize, k: usize) -> Option<bool> {
    (!fail.is_multiple_of(3) && k == fail / 3).then_some(fail % 3 == 1)
}

/// Whether `q` is the norm of `C`: the largest of its rows' sums of `|C_ij|`, rounded up as they grow.
fn is_norm<T: scx_algo::krawczyk::KNumber, const N: usize>(c: &[[T; N]; N], q: f64) -> bool {
    use scx_num::interval::round_up;
    let sum = |row: &[T; N]| row.iter().fold(0.0, |s, x| round_up(s + x.hull().mag()));
    let rows = c.map(|row| sum(&row));
    rows.iter().all(|&r| r <= q) && rows.contains(&q)
}

const PAST_LARGEST: &str = "an entry of C past the largest double has no bound, so scx's norm is \
                            infinite (no proof) where the pin has a NaN or drops the row";

type OpArgs = ([f64; 4], [f64; 4], [f64; 4], [f64; 6]);
type OpOut = (([[XIvl; 2]; 2], f64), [XIvl; 2], [XIvl; 2], [XIvl; 2]);

/// `kz_operator`'s differences: scx's own answer to the bit ([`own`]), and the norm `C`'s.
fn operator_past_largest() -> PinDefect<OpArgs, OpOut> {
    PinDefect {
        reason: PAST_LARGEST,
        applies: Applies::Disagreeing,
        check: |a, x| {
            own(a, &want(x))?;
            let (c, q) = x.0;
            if is_norm(&c, q) {
                Ok(())
            } else {
                Err(format!("{q} is not the norm of {c:?}"))
            }
        },
    }
}

type Tm = scx_num::taylor_model::Tm;
type TaylorArgs = (List<[f64; 2]>, [f64; 2], f64, [f64; 2]);
type TaylorOut = (
    (Tm, XIvl, XIvl, XIvl),
    ([[Tm; 1]; 1], f64, [[XIvl; 1]; 1], f64),
    [Tm; 1],
    [Tm; 1],
);

/// `kz_taylor`'s differences, as [`operator_past_largest`]'s, in both calls.
fn taylor_past_largest() -> PinDefect<TaylorArgs, TaylorOut> {
    PinDefect {
        reason: PAST_LARGEST,
        applies: Applies::Disagreeing,
        check: |a, x| {
            own(a, &want(x))?;
            let (cm, q, ci, qi) = x.1;
            if is_norm(&cm, q) && is_norm(&ci, qi) {
                Ok(())
            } else {
                Err(format!("{q} or {qi} is not the norm of its matrix"))
            }
        },
    }
}

diff!(kz_inverse4, recorded, |a: [[f64; 4]; 4], b: [f64; 4]| {
    use m::krawczyk::Invert;
    (
        m::krawczyk::inverse4(&a).map_err(|e| m::kz_err(&e)),
        m::krawczyk::solve4(&a, &b).map_err(|e| m::kz_err(&e)),
        a.inverse_of_columns(),
    )
});

diff!(
    kz_inverse23,
    recorded,
    |a: [f64; 4], c: [f64; 6], d: [f64; 3]| {
        use m::krawczyk::Invert;
        let cols = [[c[0], c[1], c[2]], [c[3], c[4], c[5]], d];
        (
            [[a[0], a[1]], [a[2], a[3]]].inverse_of_columns(),
            cols.inverse_of_columns(),
            m::krawczyk::inverse3(cols.map(m::v3)),
        )
    }
);

diff!(
    kz_newton,
    recorded,
    |start: [f64; 2], p: [f64; 4], fail: usize| {
        // a circle of radius |p0| about (p1, 0) and the line p2 x + p3 y = 1
        let log = Mutex::new(Vec::new());
        let at = |y: [f64; 2]| -> Result<Option<([f64; 2], [[f64; 2]; 2])>, E<m::interval::Ivl>> {
            let k = log.lock().unwrap().len();
            log.lock().unwrap().push(y);
            match inject(fail, k) {
                Some(true) => return Err(side_err(Class::Cancelled)),
                Some(false) => return Ok(None),
                None => {}
            }
            let dx = y[0] - p[1];
            Ok(Some((
                [
                    dx * dx + y[1] * y[1] - p[0] * p[0],
                    p[2] * y[0] + p[3] * y[1] - 1.0,
                ],
                [[2.0 * dx, p[2]], [2.0 * y[1], p[3]]],
            )))
        };
        let r = m::krawczyk::newton(start, &at);
        (r.map_err(|e| (e.to_string(), e)), log.into_inner().unwrap())
    }
);

diff!(kz_newton3, recorded, |start: [f64; 3], fail: usize| {
    // the sphere |y| = 2, the plane y0 + y1 + y2 = 1 and y0 = y1
    let log = Mutex::new(Vec::new());
    let at = |y: [f64; 3]| -> Result<Option<([f64; 3], [[f64; 3]; 3])>, E<m::interval::Ivl>> {
        let k = log.lock().unwrap().len();
        log.lock().unwrap().push(y);
        match inject(fail, k) {
            Some(true) => return Err(side_err(Class::OutOfFuel)),
            Some(false) => return Ok(None),
            None => {}
        }
        Ok(Some((
            [
                y[0] * y[0] + y[1] * y[1] + y[2] * y[2] - 4.0,
                y[0] + y[1] + y[2] - 1.0,
                y[0] - y[1],
            ],
            [
                [2.0 * y[0], 1.0, 1.0],
                [2.0 * y[1], 1.0, -1.0],
                [2.0 * y[2], 1.0, 0.0],
            ],
        )))
    };
    let r = m::krawczyk::newton(start, &at);
    (r.map_err(|e| (e.to_string(), e)), log.into_inner().unwrap())
});

diff!(
    kz_krawczyk1,
    recorded,
    better = krawczyk1_better,
    |a: f64, mid: f64, fail: usize| {
        // x^2 - a about `mid`, preconditioned by 1 / (2 mid); the logs, and so the call count
        // that `fail` picks, start again for the second call
        use m::interval::Ivl;
        let vlog = Mutex::new(Vec::new());
        let jlog = Mutex::new(Vec::new());
        let value = |x: [Ivl; 1]| -> Result<Option<[Ivl; 1]>, E<Ivl>> {
            let k = vlog.lock().unwrap().len() + jlog.lock().unwrap().len();
            vlog.lock().unwrap().push(x);
            match inject(fail, k) {
                Some(true) => return Err(side_err(Class::Unported)),
                Some(false) => return Ok(None),
                None => {}
            }
            Ok(Some([x[0] * x[0] - Ivl::from(a)]))
        };
        let jacobian = |x: [Ivl; 1]| -> Result<Option<[[Ivl; 1]; 1]>, E<Ivl>> {
            let k = vlog.lock().unwrap().len() + jlog.lock().unwrap().len();
            jlog.lock().unwrap().push(x);
            match inject(fail, k) {
                Some(true) => return Err(side_err(Class::SmErr)),
                Some(false) => return Ok(None),
                None => {}
            }
            Ok(Some([[Ivl::from(2.0) * x[0]]]))
        };
        let c = [[1.0 / (2.0 * mid)]];
        let r = m::krawczyk::krawczyk_region([mid], c, &value, &jacobian)
            .map(|o| o.map(|p| (p.root, p.region)));
        let logs = || {
            (
                std::mem::take(&mut *vlog.lock().unwrap()),
                std::mem::take(&mut *jlog.lock().unwrap()),
            )
        };
        let (v1, j1) = logs();
        let r2 = m::krawczyk::krawczyk([mid], c, &value, &jacobian);
        let (v2, j2) = logs();
        (
            (r.map_err(|e| (e.to_string(), e)), v1, j1),
            (r2.map_err(|e| (e.to_string(), e)), v2, j2),
        )
    }
);

diff!(
    kz_krawczyk2,
    recorded,
    better = krawczyk2_better,
    |start: [f64; 2], p: [f64; 4], fail: usize| {
        // the circle and line of `kz_newton`, about that side's Newton root from `start`
        use m::interval::Ivl;
        use m::krawczyk::Invert;
        let at = |y: [f64; 2]| -> Result<Option<([f64; 2], [[f64; 2]; 2])>, E<Ivl>> {
            let dx = y[0] - p[1];
            Ok(Some((
                [
                    dx * dx + y[1] * y[1] - p[0] * p[0],
                    p[2] * y[0] + p[3] * y[1] - 1.0,
                ],
                [[2.0 * dx, p[2]], [2.0 * y[1], p[3]]],
            )))
        };
        let Ok(Some(mid)) = m::krawczyk::newton(start, &at) else {
            return None;
        };
        let Ok(Some((_, jm))) = at(mid) else {
            return None;
        };
        let c = jm.inverse_of_columns()?;
        let log = Mutex::new(Vec::new());
        let value = |x: [Ivl; 2]| -> Result<Option<[Ivl; 2]>, E<Ivl>> {
            let k = log.lock().unwrap().len();
            log.lock().unwrap().push(x);
            match inject(fail, k) {
                Some(true) => return Err(side_err(Class::PreparationRequired)),
                Some(false) => return Ok(None),
                None => {}
            }
            let dx = x[0] - Ivl::from(p[1]);
            Ok(Some([
                dx * dx + x[1] * x[1] - Ivl::from(p[0] * p[0]),
                Ivl::from(p[2]) * x[0] + Ivl::from(p[3]) * x[1] - Ivl::from(1.0),
            ]))
        };
        let jacobian = |x: [Ivl; 2]| -> Result<Option<[[Ivl; 2]; 2]>, E<Ivl>> {
            let k = log.lock().unwrap().len();
            log.lock().unwrap().push(x);
            match inject(fail, k) {
                Some(true) => return Err(side_err(Class::FaceTrimsUnavailable)),
                Some(false) => return Ok(None),
                None => {}
            }
            let two = Ivl::from(2.0);
            Ok(Some([
                [two * (x[0] - Ivl::from(p[1])), Ivl::from(p[2])],
                [two * x[1], Ivl::from(p[3])],
            ]))
        };
        let r = m::krawczyk::krawczyk_region(mid, c, &value, &jacobian)
            .map(|o| o.map(|p| (p.root, p.region)));
        Some((
            mid,
            c,
            r.map_err(|e| (e.to_string(), e)),
            log.into_inner().unwrap(),
        ))
    }
);

/// `kz_krawczyk3`'s differences: the one root of `(x − k y², y)` is the origin.
fn krawczyk3_better() -> RecBetter<(f64, [f64; 2], usize), K3<XIvl>> {
    fn check(
        &(_, _, fail): &(f64, [f64; 2], usize),
        (xr, xl): &K3<XIvl>,
        pin: &Out,
    ) -> Result<Verdict, String> {
        let roots = [vec![0.0, 0.0]];
        let truth = |root: &Bx, region: Option<&Bx>| holds(root, region, &roots, 0.0);
        let none: Res<([XIvl; 2], [XIvl; 2])> = Ok(None);
        let Some(sl) = pin_calls(&[xl])
            .into_iter()
            .map(|mut l| l.remove(0))
            .find(|l| recorded(pin, (&none, l)))
        else {
            return Err(NOT_A_STOP.to_owned());
        };
        let xp = plain(
            xr.as_ref()
                .map(|o| o.as_ref().map(|(b, y)| (bx(b), Some(bx(y))))),
            &[xl.as_slice()],
        );
        let sp = plain(Ok(None), &[&sl]);
        verdict(vec![judge(&sp, &xp, fail, &truth)?])
    }
    RecBetter {
        reason: "scx's second widening proves where the pin's eight steps stop",
        check,
    }
}

diff!(
    kz_krawczyk3,
    recorded,
    better = krawczyk3_better,
    |k: f64, mid: [f64; 2], fail: usize| {
        // (x - k y^2, y) about `mid`, preconditioned by its derivative's inverse there: the root
        // is the origin, and the partial -2 k y passes through 0 in every box round it, where
        // widening every radius never closes (scx's second widening, the module docs)
        use m::interval::Ivl;
        let log = Mutex::new(Vec::new());
        let value = |x: [Ivl; 2]| -> Result<Option<[Ivl; 2]>, E<Ivl>> {
            let n = log.lock().unwrap().len();
            log.lock().unwrap().push(x);
            match inject(fail, n) {
                Some(true) => return Err(side_err(Class::Unported)),
                Some(false) => return Ok(None),
                None => {}
            }
            Ok(Some([x[0] - Ivl::from(k) * x[1] * x[1], x[1]]))
        };
        let jacobian = |x: [Ivl; 2]| -> Result<Option<[[Ivl; 2]; 2]>, E<Ivl>> {
            let n = log.lock().unwrap().len();
            log.lock().unwrap().push(x);
            match inject(fail, n) {
                Some(true) => return Err(side_err(Class::SmErr)),
                Some(false) => return Ok(None),
                None => {}
            }
            Ok(Some([
                [Ivl::from(1.0), Ivl::from(0.0)],
                [Ivl::from(-2.0 * k) * x[1], Ivl::from(1.0)],
            ]))
        };
        let c = [[1.0, 2.0 * k * mid[1]], [0.0, 1.0]];
        let r = m::krawczyk::krawczyk_region(mid, c, &value, &jacobian)
            .map(|o| o.map(|p| (p.root, p.region)));
        (r.map_err(|e| (e.to_string(), e)), log.into_inner().unwrap())
    }
);

diff!(
    kz_operator,
    recorded,
    pin_defect = operator_past_largest,
    |y: [f64; 4], jl: [f64; 4], jw: [f64; 4], x: [f64; 6]| {
        use m::interval::Ivl;
        let y = [[y[0], y[1]], [y[2], y[3]]];
        let iv = |a: f64, w: f64| Ivl::new(a, a + w.abs());
        let jac = [
            [iv(jl[0], jw[0]), iv(jl[1], jw[1])],
            [iv(jl[2], jw[2]), iv(jl[3], jw[3])],
        ];
        let mid = [x[0], x[1]];
        let g = [iv(x[2], 0.0), iv(x[3], 0.0)];
        let bx = [
            iv(x[0] - x[4].abs(), 2.0 * x[4]),
            iv(x[1] - x[5].abs(), 2.0 * x[5]),
        ];
        let (c, q) = m::krawczyk::contraction(&y, &jac);
        (
            (c, q),
            m::krawczyk::start_minus_y(mid.map(Ivl::from), &y, &g),
            m::krawczyk::plus_c_times(g, &c, &bx),
            m::krawczyk::k_operator(&mid, &y, &g, &c, &bx),
        )
    }
);

diff!(
    kz_taylor,
    recorded,
    pin_defect = taylor_past_largest,
    |c: List<[f64; 2]>, rem: [f64; 2], y: f64, d: [f64; 2]| {
        use m::krawczyk::KNumber;
        let t = m::tm(&c, rem);
        let i = m::iv(d);
        let (cm, q) = m::krawczyk::contraction(&[[y]], &[[t]]);
        let (ci, qi) = m::krawczyk::contraction(&[[y]], &[[i]]);
        (
            (t.scaled(y), KNumber::hull(t), i.scaled(y), KNumber::hull(i)),
            (cm, q, ci, qi),
            m::krawczyk::start_minus_y([t], &[[y]], &[t]),
            m::krawczyk::plus_c_times([t], &cm, &[t]),
        )
    }
);

diff!(kz_constants, recorded, || (
    m::krawczyk::KRAWCZYK_STEPS,
    m::krawczyk::NEWTON_STEPS
));

crate::diff_recorder!(
    kz_inverse4,
    kz_inverse23,
    kz_newton,
    kz_newton3,
    kz_krawczyk1,
    kz_krawczyk2,
    kz_krawczyk3,
    kz_operator,
    kz_taylor,
    kz_constants,
);
