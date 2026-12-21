// Written for solidcorex. Apache-2.0.
//! The publish's preview drawer (PF6131): `lab-preview OUT_DIR CASE.rhai...` builds each case
//! script named at its defaults under Sample, once, draws its body small
//! ([`scx_lab_view::thumb`]) and writes `OUT_DIR/NAME.MARK.qoi`, MARK the script's mark: the
//! picture the case browser shows for that script. Where the script has test points beside it
//! (`NAME.points`), each point is built once too and drawn smaller, `OUT_DIR/NAME.KEY.qoi`, KEY
//! the point's key ([`scx_lab_view::picker::point_key`]: the script's mark, the point's mode
//! and values). coord/lab-view-serve.sh runs it over the published cases, builds the page and
//! the Windows program with the pictures in (`SCX_LAB_PREVIEWS`) and leaves the cases' pictures
//! beside the cases for the server's case list.
//!
//! Each case's line on stdout gives its pictures and seconds (the publish's cost). A case or
//! point that cannot be drawn whole ([`thumb::whole`]: not made, or a face not meshed), or is
//! not drawn within [`thumb::LIMIT`] (a build or mesh that does not end must not hold up the
//! publish; at most [`thumb::MOST_LEFT`] are left running, then no more are started), is
//! said on stderr and has no picture (the viewer shows a placeholder); the others are still
//! written. Exit 2 on a usage error or a file that cannot be read or written. In the browser
//! this program does nothing.

#[cfg(not(target_arch = "wasm32"))]
fn main() -> std::process::ExitCode {
    use scx_lab_view::{clock, picker, pin, thumb};
    use std::path::Path;
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some((out, scripts)) = args.split_first().filter(|(_, s)| !s.is_empty()) else {
        eprintln!("usage: lab-preview OUT_DIR CASE.rhai...");
        return std::process::ExitCode::from(2);
    };
    let mut failed = false;
    let write = |file: &Path, picture: Result<Vec<u8>, String>, what: &str, failed: &mut bool| {
        match picture {
            Ok(bytes) => {
                if let Err(e) = std::fs::write(file, &bytes) {
                    eprintln!("lab-preview: {}: {e}", file.display());
                    *failed = true;
                }
                true
            }
            Err(why) => {
                eprintln!("lab-preview: {what}: no picture: {why}");
                false
            }
        }
    };
    let start = clock::now();
    for script in scripts {
        let path = Path::new(script);
        let name = path
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or_default();
        if !scx_lab_view::server::case_name_ok(name) {
            eprintln!("lab-preview: {script}: not a plain case name");
            failed = true;
            continue;
        }
        let source = match std::fs::read_to_string(path) {
            Ok(s) => s,
            Err(e) => {
                eprintln!("lab-preview: {script}: {e}");
                failed = true;
                continue;
            }
        };
        let case_start = clock::now();
        let mark = pin::script_mark(&source);
        let picture = {
            let source = source.clone();
            thumb::within(thumb::LIMIT, move || {
                thumb::of_case(&source).map(|p| thumb::encode(&p))
            })
        };
        let mut drawn = usize::from(write(
            &Path::new(out).join(format!("{name}.{mark}.qoi")),
            picture,
            name,
            &mut failed,
        ));
        let points = std::fs::read_to_string(path.with_extension("points")).ok();
        let points = scx_lab_view::points::Points::load(points.as_deref());
        if let Some(e) = &points.error {
            eprintln!("lab-preview: {name}: {e}");
        }
        for p in points.list() {
            let picture = {
                let (source, values, mode) = (source.clone(), p.values.clone(), p.mode);
                thumb::within(thumb::LIMIT, move || {
                    thumb::of_case_at(
                        &source,
                        &values,
                        mode,
                        thumb::POINT_WIDTH,
                        thumb::POINT_HEIGHT,
                    )
                    .map(|pic| thumb::encode(&pic))
                })
            };
            let file = Path::new(out).join(format!("{name}.{}.qoi", picker::point_key(&mark, p)));
            drawn += usize::from(write(
                &file,
                picture,
                &format!("{name} point {}", p.name),
                &mut failed,
            ));
        }
        println!(
            "lab-preview: {name} {drawn} of {} pictures in {:.1} s",
            points.list().len() + 1,
            clock::now() - case_start
        );
    }
    println!("lab-preview: all in {:.1} s", clock::now() - start);
    if failed {
        std::process::ExitCode::from(2)
    } else {
        std::process::ExitCode::SUCCESS
    }
}

#[cfg(target_arch = "wasm32")]
fn main() {}
