// Written for solidcorex. Apache-2.0.
//! The camera filter family (ISO 1948, JIS B 7111): the size table, one test per size (diameter, pitch,
//! designation, basic dimensions from ISO 724, the 6g and 6H limits from ISO 965-1), the thread of one size built
//! from its designation, and hostile input to every public function.

use scx_num::units::Length;

use super::common::{HOSTILE_F64, HOSTILE_TEXT, HOSTILE_U64};
use crate::camera_filter::{self, SIZES, Series, Thread};
use crate::error::{Sought, ThreadError};
use crate::metric::{self, Class, Profile};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// One size: it is in the table, reads from its designation, and has the ISO 724 basic dimensions and the 6g and
/// 6H limits of ISO 965-1 on the M profile.
fn check_size(d: u32, p: u32, designation: &str) {
    let t = Thread::new(d, p).unwrap();
    assert_eq!(t.designation(), designation);
    assert_eq!(Thread::from_designation(designation).unwrap(), t);
    assert_eq!(camera_filter::find(t.diameter(), t.pitch()).unwrap(), t);
    assert_eq!((t.diameter_hundredths(), t.pitch_hundredths()), (d, p));
    let (dm, pm) = (f64::from(d) / 100.0, f64::from(p) / 100.0);
    assert_eq!((t.diameter().mm(), t.pitch().mm()), (dm, pm));
    let b = t.basic().unwrap();
    assert_eq!(b.major.mm(), dm);
    assert_eq!(b.pitch.mm(), pm);
    assert!((b.pitch_diameter.mm() - (dm - metric::K_PITCH * pm)).abs() < 1e-12);
    assert!((b.minor_internal.mm() - (dm - metric::K_MINOR_INTERNAL * pm)).abs() < 1e-12);
    assert!((b.minor_external.mm() - (dm - metric::K_MINOR_EXTERNAL * pm)).abs() < 1e-12);
    let classes = t.classes();
    for name in ["6g", "6H"] {
        let c = Class::from_name(name).unwrap();
        assert!(classes.contains(&c), "{t}: {name}");
        let l = t.limits(c).unwrap();
        assert!(l.limits.checked_as_thread().is_ok(), "{t} {name}");
    }
}

macro_rules! size_tests {
    ($($name:ident: $d:expr, $p:expr, $designation:expr;)*) => {
        $(#[test]
        fn $name() {
            check_size($d, $p, $designation);
        })*
    };
}

size_tests! {
    m13_5x0_5: 1350, 50, "M13.5x0.5";
    m16_5x0_5: 1650, 50, "M16.5x0.5";
    m19_5x0_5: 1950, 50, "M19.5x0.5";
    m22_5x0_5: 2250, 50, "M22.5x0.5";
    m25_5x0_5: 2550, 50, "M25.5x0.5";
    m27x0_5: 2700, 50, "M27x0.5";
    m30_5x0_5: 3050, 50, "M30.5x0.5";
    m34x0_5: 3400, 50, "M34x0.5";
    m35_5x0_5: 3550, 50, "M35.5x0.5";
    m37_5x0_5: 3750, 50, "M37.5x0.5";
    m40_5x0_5: 4050, 50, "M40.5x0.5";
    m43x0_75: 4300, 75, "M43x0.75";
    m46x0_75: 4600, 75, "M46x0.75";
    m49x0_75: 4900, 75, "M49x0.75";
    m52x0_75: 5200, 75, "M52x0.75";
    m55x0_75: 5500, 75, "M55x0.75";
    m58x0_75: 5800, 75, "M58x0.75";
    m60x0_75: 6000, 75, "M60x0.75";
    m62x0_75: 6200, 75, "M62x0.75";
    m67x0_75: 6700, 75, "M67x0.75";
    m72x0_75: 7200, 75, "M72x0.75";
    m77x0_75: 7700, 75, "M77x0.75";
    m82x0_75: 8200, 75, "M82x0.75";
    m86x1: 8600, 100, "M86x1";
    m95x1: 9500, 100, "M95x1";
    m100x1: 10000, 100, "M100x1";
    m112x1: 11200, 100, "M112x1";
    m122x1: 12200, 100, "M122x1";
}

/// The table has the 28 sizes, strictly ascending, 11 of 0.5 mm, 12 of 0.75 mm and 5 of 1 mm; the series lists them.
#[test]
fn the_table_has_28_sizes() {
    assert_eq!(SIZES.len(), 28);
    assert!(SIZES.windows(2).all(|w| w[0] < w[1]));
    let n = |p| SIZES.iter().filter(|s| s.1 == p).count();
    assert_eq!((n(50), n(75), n(100)), (11, 12, 5));
    assert_eq!(Series::ALL, [Series::CameraFilter]);
    assert_eq!(Series::CameraFilter.threads().len(), 28);
    assert_eq!(camera_filter::all_threads(), Series::CameraFilter.threads());
    assert_eq!(
        Series::from_name("  camera filter (iso 1948) "),
        Some(Series::CameraFilter)
    );
    assert_eq!(Series::from_name("metric"), None);
}

/// No size is a thread of ISO 261, and a designation without a pitch is not a filter thread.
#[test]
fn no_size_is_an_iso_261_thread() {
    for t in camera_filter::all_threads() {
        assert!(
            metric::find(Profile::M, t.diameter(), t.pitch()).is_err(),
            "{t}"
        );
    }
    assert!(Thread::from_designation("M27").is_err());
    assert_eq!(
        Thread::from_designation("M40,5 × 0,5")
            .unwrap()
            .designation(),
        "M40.5x0.5"
    );
}

/// The thread of one size built from a designation with a class: M52x0.75-6g has the ISO 965-1 6g limits, and
/// its pitch diameter lies between the minor and major diameters.
#[test]
fn m52x0_75_thread_numbers() {
    let t = Thread::from_designation("m52 x 0.75").unwrap();
    let l = t.limits(Class::from_name("6g").unwrap()).unwrap();
    let b = t.basic().unwrap();
    assert!(l.limits.checked_as_thread().is_ok());
    assert!(b.minor_external.mm() < b.pitch_diameter.mm() && b.pitch_diameter.mm() < b.major.mm());
}

#[test]
fn off_table_numbers_are_not_found() {
    assert_eq!(Thread::new(5200, 50), None);
    assert!(matches!(
        camera_filter::find(mm(52.0), mm(0.5)),
        Err(ThreadError::NotFound {
            what: Sought::CameraFilterThread
        })
    ));
    assert!(matches!(
        Thread::from_designation("M52x0.5"),
        Err(ThreadError::NotFound {
            what: Sought::CameraFilterDesignation
        })
    ));
}

#[test]
fn hostile_input_never_panics() {
    for d in HOSTILE_F64 {
        for p in HOSTILE_F64 {
            let _ = camera_filter::find(mm(d), mm(p));
        }
    }
    for n in HOSTILE_U64 {
        if let Ok(u) = u32::try_from(n) {
            let _ = Thread::new(u, 50);
            let _ = Thread::new(5200, u);
        }
    }
    for text in HOSTILE_TEXT {
        let _ = Thread::from_designation(text);
        let _ = Series::from_name(text);
    }
}
