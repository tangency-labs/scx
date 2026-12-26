// Written for solidcorex. Apache-2.0.
//! A case's preview picture for the case browser (PF6131): its default body, drawn small from
//! the viewer's starting view, faces coloured by surface kind as the view colours them and
//! edges dark. The picture is drawn on the processor (a depth-buffered triangle fill, drawn
//! twice as large and averaged down), so the publish's tool (`lab-preview`), a native
//! background thread and a test all draw it the same way, with no window and no GPU.
//!
//! The kernel build is the costly part, not the drawing: a publish builds each published case
//! once (`lab-preview`) and the viewer takes those pictures built in or from its server
//! ([`crate::picker`]); only a case without one is built here, once per script.

use scx_lab::{Mode, Point};

use crate::camera::Camera;
use crate::job::NoBody;
use crate::scene::{Scene, cross, dot};

/// The preview's width and height, in pixels.
pub const WIDTH: usize = 192;
/// The preview's height.
pub const HEIGHT: usize = 144;
/// A test point's preview's width (smaller: a case may have 20 or more points).
pub const POINT_WIDTH: usize = 128;
/// A test point's preview's height.
pub const POINT_HEIGHT: usize = 96;
/// The largest preview file taken from anywhere (a server, a build's folder).
pub const FILE_MOST: usize = 256 << 10;

/// A picture: `width` by `height` pixels of sRGB and alpha, row by row from the top.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Picture {
    /// Its width.
    pub width: usize,
    /// Its height.
    pub height: usize,
    /// Its pixels, four bytes each.
    pub rgba: Vec<u8>,
}

/// The colour of the edges drawn over the faces.
const EDGE: [u8; 3] = [24, 24, 28];
/// How much the pictures are drawn larger, then averaged down.
const OVER: usize = 2;

/// Draws `scene` from the viewer's starting view ([`Camera::framing`]) into a picture
/// `width` by `height`, the background clear. An empty scene gives a clear picture.
#[must_use]
pub fn draw(scene: &Scene, width: usize, height: usize) -> Picture {
    let (w, h) = (width * OVER, height * OVER);
    let mut colour = vec![[0u8; 4]; w * h];
    let mut depth = vec![f64::INFINITY; w * h];
    if w == 0 || h == 0 {
        return Picture {
            width,
            height,
            rgba: Vec::new(),
        };
    }
    let eye = Camera::framing(scene.centre, scene.radius).eye(w as f64 / h as f64);
    // a point's pixel position (x right, y down) and its depth along the view
    let to_screen = |p: [f64; 3]| -> Option<[f64; 3]> {
        let v = [p[0] - eye.at[0], p[1] - eye.at[1], p[2] - eye.at[2]];
        let z = dot(v, eye.forward);
        (z > eye.near).then(|| {
            let x = dot(v, eye.right) / (z * eye.half * eye.aspect);
            let y = dot(v, eye.up) / (z * eye.half);
            [(x + 1.0) * 0.5 * w as f64, (1.0 - y) * 0.5 * h as f64, z]
        })
    };
    let screen: Vec<Option<[f64; 3]>> = scene.positions.iter().map(|p| to_screen(*p)).collect();
    for (t, tri) in scene.triangles.iter().enumerate() {
        let corner = |k: usize| {
            tri.get(k)
                .and_then(|&i| screen.get(i as usize).copied().flatten())
        };
        let (Some(a), Some(b), Some(c)) = (corner(0), corner(1), corner(2)) else {
            continue;
        };
        let world = |k: usize| {
            tri.get(k)
                .and_then(|&i| scene.positions.get(i as usize).copied())
                .unwrap_or_default()
        };
        let (pa, pb, pc) = (world(0), world(1), world(2));
        let n = cross(
            [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]],
            [pc[0] - pa[0], pc[1] - pa[1], pc[2] - pa[2]],
        );
        let len = crate::scene::norm(n);
        // a headlight: a face square to the view is brightest, either side of it lit
        let light = if len > 0.0 {
            (dot(n, eye.forward) / len).abs()
        } else {
            1.0
        };
        let shade = 0.35 + 0.65 * light;
        let face = scene.face_of.get(t).and_then(|&f| scene.faces.get(f));
        let base = face.map_or([128, 128, 128], |f| {
            f.tint.unwrap_or_else(|| crate::app::kind_colour(f.kind))
        });
        let rgb = base.map(|x| (f64::from(x) * shade).round().clamp(0.0, 255.0) as u8);
        fill(
            &mut colour,
            &mut depth,
            w,
            h,
            [a, b, c],
            [rgb[0], rgb[1], rgb[2], 255],
        );
    }
    // edges over the faces they bound: drawn where they are not behind a face (a depth
    // allowance of a hundredth of the body's size, so an edge on the body's surface shows)
    let allow = scene.radius * 0.01;
    for e in &scene.edges {
        for seg in e.points.windows(2) {
            if let (Some(p), Some(q)) = (
                seg.first().and_then(|p| to_screen(*p)),
                seg.get(1).and_then(|q| to_screen(*q)),
            ) {
                line(&mut colour, &depth, w, h, p, q, allow);
            }
        }
    }
    Picture {
        width,
        height,
        rgba: down(&colour, w, h, OVER),
    }
}

/// Fills the triangle `t` (pixel x, y and depth) in `rgba` where it is nearer than `depth`.
fn fill(
    colour: &mut [[u8; 4]],
    depth: &mut [f64],
    w: usize,
    h: usize,
    t: [[f64; 3]; 3],
    rgba: [u8; 4],
) {
    let [a, b, c] = t;
    let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    if area == 0.0 || !area.is_finite() {
        return;
    }
    let lo_x = a[0].min(b[0]).min(c[0]).floor().max(0.0) as usize;
    let hi_x = (a[0].max(b[0]).max(c[0]).ceil().max(0.0) as usize).min(w);
    let lo_y = a[1].min(b[1]).min(c[1]).floor().max(0.0) as usize;
    let hi_y = (a[1].max(b[1]).max(c[1]).ceil().max(0.0) as usize).min(h);
    for y in lo_y..hi_y {
        for x in lo_x..hi_x {
            let (px, py) = (x as f64 + 0.5, y as f64 + 0.5);
            // barycentric weights, signed by the triangle's winding (either winding fills)
            let wa = ((b[0] - px) * (c[1] - py) - (b[1] - py) * (c[0] - px)) / area;
            let wb = ((c[0] - px) * (a[1] - py) - (c[1] - py) * (a[0] - px)) / area;
            let wc = 1.0 - wa - wb;
            if wa < 0.0 || wb < 0.0 || wc < 0.0 {
                continue;
            }
            let z = wa * a[2] + wb * b[2] + wc * c[2];
            let at = y * w + x;
            if let (Some(d), Some(px)) = (depth.get_mut(at), colour.get_mut(at))
                && z < *d
            {
                *d = z;
                *px = rgba;
            }
        }
    }
}

/// Draws the segment `p` to `q` (pixel x, y and depth) in the edge colour where it is not
/// behind the faces by more than `allow`.
fn line(
    colour: &mut [[u8; 4]],
    depth: &[f64],
    w: usize,
    h: usize,
    p: [f64; 3],
    q: [f64; 3],
    allow: f64,
) {
    let steps = (q[0] - p[0]).abs().max((q[1] - p[1]).abs()).ceil().max(1.0);
    if !steps.is_finite() || steps > 1e5 {
        return;
    }
    let n = steps as usize;
    for i in 0..=n {
        let s = i as f64 / steps;
        let (x, y, z) = (
            p[0] + (q[0] - p[0]) * s,
            p[1] + (q[1] - p[1]) * s,
            p[2] + (q[2] - p[2]) * s,
        );
        if x < 0.0 || y < 0.0 || x >= w as f64 || y >= h as f64 {
            continue;
        }
        let at = y as usize * w + x as usize;
        if let (Some(d), Some(px)) = (depth.get(at), colour.get_mut(at))
            && z <= *d + allow
        {
            *px = [EDGE[0], EDGE[1], EDGE[2], 255];
        }
    }
}

/// The picture `w` by `h` averaged down by `k` each way (colour weighted by coverage).
fn down(colour: &[[u8; 4]], w: usize, h: usize, k: usize) -> Vec<u8> {
    let (ow, oh) = (w / k, h / k);
    let mut out = Vec::with_capacity(ow * oh * 4);
    for y in 0..oh {
        for x in 0..ow {
            let mut sum = [0u32; 4];
            for dy in 0..k {
                for dx in 0..k {
                    let c = colour
                        .get((y * k + dy) * w + x * k + dx)
                        .copied()
                        .unwrap_or_default();
                    let a = u32::from(c[3]);
                    for (s, v) in sum.iter_mut().zip(c.iter().take(3)) {
                        *s += u32::from(*v) * a;
                    }
                    sum[3] += a;
                }
            }
            let covered = sum[3];
            for s in sum.iter().take(3) {
                out.push(s.checked_div(covered).unwrap_or(0) as u8);
            }
            out.push((covered / (k * k) as u32) as u8);
        }
    }
    out
}

/// The preview of the case script `source`: its default body (every parameter at its
/// default, under Sample, the viewer's starting mode), [`WIDTH`] by [`HEIGHT`].
///
/// # Errors
///
/// As [`of_case_at`].
pub fn of_case(source: &str) -> Result<Picture, String> {
    of_case_at(source, &Point::new(), Mode::Sample, WIDTH, HEIGHT)
}

/// The preview of the case script `source` at `point` under `mode` (a test point, PF6131
/// part 2), drawn by [`draw`] `width` by `height`. Where the case's shown shape is not made,
/// the inputs of the operation that failed, as the view shows them.
///
/// # Errors
///
/// Where the script does not load or there is nothing to draw: why.
pub fn of_case_at(
    source: &str,
    point: &Point,
    mode: Mode,
    width: usize,
    height: usize,
) -> Result<Picture, String> {
    let shown = crate::job::show(&crate::job::Request {
        seq: 0,
        case: 0,
        source: source.into(),
        point: point.clone(),
        mode,
    });
    shown.case?;
    let scene = shown.scene?;
    whole(&scene, shown.failed.as_ref())?;
    Ok(draw(&scene, width, height))
}

/// Whether `scene` is the shown body whole, so a picture of it is the model's (12-21 review):
/// not the inputs of an operation that failed (`failed`), not a mesh missing a face (a face
/// the mesher refused, PF6203), not empty. Otherwise why, and the card shows a placeholder.
///
/// # Errors
///
/// Why the scene is not the whole body.
pub fn whole(scene: &Scene, failed: Option<&NoBody>) -> Result<(), String> {
    if let Some(n) = failed {
        return Err(n.said.clone());
    }
    if let Some(face) = scene.unmeshed.first() {
        return Err(format!("not drawn whole: {face}"));
    }
    if scene.triangles.is_empty() {
        return Err("nothing to draw".to_string());
    }
    Ok(())
}

/// `picture` as a QOI file ("Quite OK Image", qoiformat.org: lossless, a 14-byte header,
/// then each pixel as a run of the one before, an index into the last 64 seen, a small
/// difference from the one before, or whole; then 7 zero bytes and a 1). Encoded here, not by
/// a library: PNG's inflate is not among the page's crates, and QOI is about 100 lines.
#[must_use]
pub fn encode(picture: &Picture) -> Vec<u8> {
    let mut out = Vec::with_capacity(picture.rgba.len() / 4 + 22);
    out.extend_from_slice(b"qoif");
    out.extend_from_slice(&(picture.width as u32).to_be_bytes());
    out.extend_from_slice(&(picture.height as u32).to_be_bytes());
    out.extend_from_slice(&[4, 0]);
    let mut seen = [[0u8; 4]; 64];
    let mut prev = [0, 0, 0, 255];
    let mut run = 0u8;
    let n = picture.rgba.len() / 4;
    for (i, &px) in picture.rgba.as_chunks::<4>().0.iter().enumerate() {
        if px == prev {
            run += 1;
            if run == 62 || i + 1 == n {
                out.push(0xc0 | (run - 1));
                run = 0;
            }
            continue;
        }
        if run > 0 {
            out.push(0xc0 | (run - 1));
            run = 0;
        }
        let h = hash(px);
        let slot = seen.get_mut(h);
        if slot.as_deref() == Some(&px) {
            out.push(h as u8);
        } else {
            if let Some(slot) = slot {
                *slot = px;
            }
            let [r, g, b, a] = px;
            let [pr, pg, pb, pa] = prev;
            if a == pa {
                let (dr, dg, db) = (
                    r.wrapping_sub(pr) as i8,
                    g.wrapping_sub(pg) as i8,
                    b.wrapping_sub(pb) as i8,
                );
                let (rg, bg) = (dr.wrapping_sub(dg), db.wrapping_sub(dg));
                if (-2..2).contains(&dr) && (-2..2).contains(&dg) && (-2..2).contains(&db) {
                    out.push(
                        0x40 | (((dr + 2) as u8) << 4) | (((dg + 2) as u8) << 2) | (db + 2) as u8,
                    );
                } else if (-32..32).contains(&dg) && (-8..8).contains(&rg) && (-8..8).contains(&bg)
                {
                    out.push(0x80 | (dg + 32) as u8);
                    out.push((((rg + 8) as u8) << 4) | (bg + 8) as u8);
                } else {
                    out.extend_from_slice(&[0xfe, r, g, b]);
                }
            } else {
                out.extend_from_slice(&[0xff, r, g, b, a]);
            }
        }
        prev = px;
    }
    out.extend_from_slice(&[0, 0, 0, 0, 0, 0, 0, 1]);
    out
}

/// The slot of the last 64 pixels seen that `px` takes.
fn hash([r, g, b, a]: [u8; 4]) -> usize {
    (usize::from(r) * 3 + usize::from(g) * 5 + usize::from(b) * 7 + usize::from(a) * 11) % 64
}

/// The picture a QOI file ([`encode`]) holds: at most [`FILE_MOST`] bytes and 1024 pixels
/// each way, four channels.
///
/// # Errors
///
/// Where it is too big, not QOI or cut short.
pub fn decode(bytes: &[u8]) -> Result<Picture, String> {
    if bytes.len() > FILE_MOST {
        return Err("the preview is over 256 KiB".to_string());
    }
    let Some(&[b'q', b'o', b'i', b'f', w0, w1, w2, w3, h0, h1, h2, h3, 4, _]) =
        bytes.first_chunk::<14>()
    else {
        return Err("the preview is not a QOI picture of four channels".to_string());
    };
    let (width, height) = (
        u32::from_be_bytes([w0, w1, w2, w3]) as usize,
        u32::from_be_bytes([h0, h1, h2, h3]) as usize,
    );
    if width == 0 || height == 0 || width > 1024 || height > 1024 {
        return Err("the preview is not a picture of 1 to 1024 pixels each way".to_string());
    }
    let short = || "the preview is cut short".to_string();
    let mut rgba = Vec::with_capacity(width * height * 4);
    let mut seen = [[0u8; 4]; 64];
    let mut px = [0, 0, 0, 255];
    let mut at = 14;
    let mut run = 0u8;
    let mut byte = || {
        let b = bytes.get(at).copied();
        at += 1;
        b.ok_or_else(short)
    };
    for _ in 0..width * height {
        if run > 0 {
            run -= 1;
        } else {
            let b = byte()?;
            let [r, g, bl, a] = px;
            match b {
                0xfe => px = [byte()?, byte()?, byte()?, a],
                0xff => px = [byte()?, byte()?, byte()?, byte()?],
                _ => match b >> 6 {
                    0 => px = seen.get(usize::from(b & 0x3f)).copied().unwrap_or(px),
                    1 => {
                        let d = |shift: u8| ((b >> shift) & 3).wrapping_sub(2);
                        px = [
                            r.wrapping_add(d(4)),
                            g.wrapping_add(d(2)),
                            bl.wrapping_add(d(0)),
                            a,
                        ];
                    }
                    2 => {
                        let dg = (b & 0x3f).wrapping_sub(32);
                        let b2 = byte()?;
                        px = [
                            r.wrapping_add(dg).wrapping_add((b2 >> 4).wrapping_sub(8)),
                            g.wrapping_add(dg),
                            bl.wrapping_add(dg).wrapping_add((b2 & 0xf).wrapping_sub(8)),
                            a,
                        ];
                    }
                    _ => run = b & 0x3f,
                },
            }
            if let Some(slot) = seen.get_mut(hash(px)) {
                *slot = px;
            }
        }
        rgba.extend_from_slice(&px);
    }
    if run > 0 {
        return Err("the preview runs past its picture".to_string());
    }
    if bytes.get(at..) != Some(&[0, 0, 0, 0, 0, 0, 0, 1][..]) {
        return Err("the preview does not end as a QOI file ends".to_string());
    }
    Ok(Picture {
        width,
        height,
        rgba,
    })
}

/// The time one picture may take ([`within`]): one build or mesh that does not end (a
/// `tapered_stadium` point's mesh, seen 12-21, PF6203) must not hold up the pictures after it.
pub const LIMIT: std::time::Duration = std::time::Duration::from_secs(120);

/// The most drawings left running at once ([`within`]): past it no other is started, so
/// builds that never end cannot pile up (each holds a processor until the program ends).
pub const MOST_LEFT: usize = 4;

/// The drawings started by [`within`] and not yet ended.
#[cfg(not(target_arch = "wasm32"))]
static RUNNING: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// `draw`'s answer, drawn on a thread of its own, or why there is none: it panicked, it was
/// still drawing after `limit` (then left running: a kernel build cannot be stopped from
/// outside; it ends with the program), or [`MOST_LEFT`] drawings are still running, so it
/// was not started. Used by the publish's `lab-preview` only, a program of its own that
/// ends when the pictures are written; the viewer builds no pictures.
///
/// # Errors
///
/// `draw`'s own error, a panic, the time run out, or too many left running, as text.
#[cfg(not(target_arch = "wasm32"))]
pub fn within<T: Send + 'static>(
    limit: std::time::Duration,
    draw: impl FnOnce() -> Result<T, String> + Send + 'static,
) -> Result<T, String> {
    use std::sync::atomic::Ordering;
    let running = RUNNING.load(Ordering::SeqCst);
    if running >= MOST_LEFT {
        return Err(format!("not drawn: {running} drawings left running"));
    }
    RUNNING.fetch_add(1, Ordering::SeqCst);
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        // ended (counted) before it answers, so an answer taken is a drawing ended
        let answer = std::panic::catch_unwind(std::panic::AssertUnwindSafe(draw));
        RUNNING.fetch_sub(1, Ordering::SeqCst);
        let _ = tx.send(answer);
    });
    match rx.recv_timeout(limit) {
        Ok(Ok(answer)) => answer,
        Ok(Err(_)) | Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => {
            Err("the drawing stopped (a panic)".to_string())
        }
        Err(std::sync::mpsc::RecvTimeoutError::Timeout) => Err(format!(
            "still drawing after {} s, left",
            limit.as_secs_f64()
        )),
    }
}

/// The drawings [`within`] started that have not ended.
#[cfg(not(target_arch = "wasm32"))]
#[must_use]
pub fn running() -> usize {
    RUNNING.load(std::sync::atomic::Ordering::SeqCst)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scene::FaceInfo;

    /// A scene of one triangle, square to the starting view, filling about the middle of it.
    fn one_triangle() -> Scene {
        // the starting view looks along -back; a triangle in the plane square to it
        let eye = Camera::framing([0.0; 3], 1.0).eye(1.0);
        let at = |x: f64, y: f64| {
            [
                x * eye.right[0] + y * eye.up[0],
                x * eye.right[1] + y * eye.up[1],
                x * eye.right[2] + y * eye.up[2],
            ]
        };
        Scene {
            positions: vec![at(-0.8, -0.6), at(0.8, -0.6), at(0.0, 0.8)],
            triangles: vec![[0, 1, 2]],
            face_of: vec![0],
            faces: vec![FaceInfo {
                id: "F0".to_string(),
                kind: "plane",
                tint: None,
                named: false,
                about: Vec::new(),
            }],
            centre: [0.0; 3],
            radius: 1.0,
            ..Scene::default()
        }
    }

    #[test]
    fn only_a_whole_body_is_drawn() {
        assert_eq!(whole(&one_triangle(), None), Ok(()));
        // the inputs of a failed operation are not the model
        let failed = NoBody {
            said: "Round refused: no body made".into(),
            shown: "Shown: the body before it".into(),
            reason: "reason: blend (refused), node 3".into(),
            marks: "node 2".into(),
        };
        assert_eq!(
            whole(&one_triangle(), Some(&failed)),
            Err("Round refused: no body made".to_string())
        );
        // a face the mesher refused: a fragment, not the model
        let mut part = one_triangle();
        part.unmeshed = vec!["face 1 not meshed: Unsupported".to_string()];
        assert_eq!(
            whole(&part, None),
            Err("not drawn whole: face 1 not meshed: Unsupported".to_string())
        );
        assert_eq!(
            whole(&Scene::default(), None),
            Err("nothing to draw".to_string())
        );
    }

    #[test]
    fn a_point_whose_blend_fails_gets_no_picture_of_its_input() {
        // sphere_box edges_all on a box 6 wide with rounds of 4: there is no room for two of
        // them, so the round is refused and the viewer shows its input, which is not the model
        let (_, source) = crate::CASES
            .iter()
            .find(|(n, _)| *n == "sphere_box")
            .unwrap();
        let points = crate::bundled_points();
        let file = crate::points::Points::load(points.get("sphere_box").map(|t| &**t));
        let p = file.list().iter().find(|p| p.name == "edges_all").unwrap();
        let mut values = p.values.clone();
        for (name, mm) in [("w", 6.0), ("d", 6.0), ("fillet", 4.0)] {
            values.insert(name.to_string(), scx_lab::Value::Num(mm));
        }
        let got = of_case_at(source, &values, p.mode, POINT_WIDTH, POINT_HEIGHT);
        assert_eq!(got.err().as_deref(), Some("Round refused: no body made"));
    }

    #[test]
    fn tapered_stadium_design_points_mesh_whole() {
        // PF6195: the design's points (the line start 7.46e-5 off the tangent point, with and
        // without Fillet1) once never finished meshing; each is drawn whole
        let (_, source) = crate::CASES
            .iter()
            .find(|(n, _)| *n == "tapered_stadium")
            .unwrap();
        let points = crate::bundled_points();
        let file = crate::points::Points::load(points.get("tapered_stadium").map(|t| &**t));
        for name in ["design_offset", "design_fillet1"] {
            let p = file.list().iter().find(|p| p.name == name).unwrap();
            let got = of_case_at(source, &p.values, p.mode, POINT_WIDTH, POINT_HEIGHT);
            assert!(got.is_ok(), "{name}: {:?}", got.err());
        }
    }

    #[test]
    fn an_empty_scene_draws_a_clear_picture_of_the_size_asked() {
        let p = draw(&Scene::default(), 8, 6);
        assert_eq!((p.width, p.height, p.rgba.len()), (8, 6, 8 * 6 * 4));
        assert!(p.rgba.iter().all(|&b| b == 0));
    }

    #[test]
    fn a_face_square_to_the_view_is_drawn_in_its_kinds_colour_at_full_light() {
        let p = draw(&one_triangle(), 40, 40);
        let px = |x: usize, y: usize| &p.rgba[(y * 40 + x) * 4..][..4];
        let plane = crate::app::kind_colour("plane");
        // the middle is the face, lit square on: its kind's colour, opaque
        assert_eq!(px(20, 20), &[plane[0], plane[1], plane[2], 255]);
        // the corners are clear
        assert_eq!(px(0, 0)[3], 0);
        assert_eq!(px(39, 39)[3], 0);
        // the picture holds the triangle: about its share of the view, no more
        let covered = p.rgba.chunks(4).filter(|c| c[3] == 255).count();
        assert!(covered > 100 && covered < 40 * 40 / 2, "{covered}");
    }

    #[test]
    fn a_picture_comes_back_whole_from_its_file() {
        // every kind of step: runs (long and at the end), repeats from the index, small and
        // middling differences, whole colours and changes of alpha
        let mut rgba = Vec::new();
        for i in 0u32..300 {
            let v = (i * i % 251) as u8;
            let px = match i % 7 {
                2 => [v, v / 2, 255 - v, 255],
                3 => [11, 19, 31, 255],
                4 => [40, 45, 38, 255],
                5 => [v, v, v, (i % 256) as u8],
                _ => [10, 20, 30, 255],
            };
            rgba.extend_from_slice(&px);
        }
        rgba.extend_from_slice(&[0; 4 * 100]);
        let p = Picture {
            width: 20,
            height: 20,
            rgba,
        };
        let bytes = encode(&p);
        assert!(bytes.starts_with(b"qoif") && bytes.ends_with(&[0, 0, 0, 0, 0, 0, 0, 1]));
        assert_eq!(decode(&bytes).unwrap(), p);
        assert!(decode(b"not a picture").is_err());
        assert!(decode(&bytes[..bytes.len() / 2]).is_err());
        // its end marker cut, or more after it
        assert!(decode(&bytes[..bytes.len() - 1]).is_err());
        assert!(decode(&[&bytes[..], &[0]].concat()).is_err());
        // a run past the picture's pixels: a 1 by 1 picture with a run of 6
        let mut long = b"qoif\0\0\0\x01\0\0\0\x01\x04\0".to_vec();
        long.extend_from_slice(&[0xc0 | 5, 0, 0, 0, 0, 0, 0, 0, 1]);
        assert_eq!(
            decode(&long),
            Err("the preview runs past its picture".to_string())
        );
        assert!(decode(&vec![0; FILE_MOST + 1]).is_err());
    }

    #[test]
    fn a_published_case_draws_its_default_body() {
        let (name, source) = crate::CASES[0];
        let p = of_case(source).unwrap();
        assert_eq!((p.width, p.height), (WIDTH, HEIGHT));
        let opaque = p.rgba.chunks(4).filter(|c| c[3] == 255).count();
        // the body fills a good part of the view, framed as the viewer frames it
        assert!(opaque > WIDTH * HEIGHT / 10, "{name}: {opaque} pixels");
        assert!(of_case("not a script (").is_err());
    }

    #[test]
    fn drawings_that_do_not_end_are_left_bounded_and_the_next_is_drawn() {
        let short = std::time::Duration::from_millis(50);
        // a stalled drawing, then a good one: the good one is drawn
        let mut held = Vec::new();
        let mut stall = || {
            let (hold, never) = std::sync::mpsc::channel::<()>();
            held.push(hold);
            within(short, move || {
                let _ = never.recv();
                Ok(())
            })
        };
        assert_eq!(stall(), Err("still drawing after 0.05 s, left".to_string()));
        assert_eq!(within(short, || Ok(7)), Ok(7));
        assert_eq!(
            within::<()>(short, || Err("no".into())),
            Err("no".to_string())
        );
        // stalls do not pile up: with MOST_LEFT left running, none other is started
        for _ in 1..MOST_LEFT {
            assert!(stall().is_err());
        }
        assert_eq!(running(), MOST_LEFT);
        assert_eq!(
            within(short, || Ok(1)),
            Err(format!("not drawn: {MOST_LEFT} drawings left running"))
        );
        // once they end (released here) drawing goes on
        drop(held);
        let mut waited = 0;
        while running() > 0 && waited < 200 {
            std::thread::sleep(std::time::Duration::from_millis(10));
            waited += 1;
        }
        assert_eq!(within(short, || Ok(2)), Ok(2));
        let panicked: Result<(), String> = within(short, || panic!("in a drawing"));
        assert_eq!(panicked, Err("the drawing stopped (a panic)".to_string()));
    }
}
