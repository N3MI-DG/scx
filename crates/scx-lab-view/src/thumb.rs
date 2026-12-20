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
use crate::scene::{Scene, cross, dot};

/// The preview's width and height, in pixels.
pub const WIDTH: usize = 192;
/// The preview's height.
pub const HEIGHT: usize = 144;
/// The largest preview file taken from anywhere (a server, a build's folder).
pub const PNG_MOST: usize = 256 << 10;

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
            f.tint
                .unwrap_or_else(|| crate::app::kind_colour(f.kind))
        });
        let rgb = base.map(|x| (f64::from(x) * shade).round().clamp(0.0, 255.0) as u8);
        fill(&mut colour, &mut depth, w, h, [a, b, c], [rgb[0], rgb[1], rgb[2], 255]);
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
            if covered == 0 {
                out.extend_from_slice(&[0, 0, 0, 0]);
            } else {
                for s in sum.iter().take(3) {
                    out.push((s / covered) as u8);
                }
                out.push((covered / (k * k) as u32) as u8);
            }
        }
    }
    out
}

/// The preview of the case script `source`: its default body (every parameter at its
/// default, under Sample, the viewer's starting mode) drawn by [`draw`]. Where the case's
/// shown shape is not made, the inputs of the operation that failed, as the view shows them.
///
/// # Errors
///
/// Where the script does not load or there is nothing to draw: why.
pub fn of_case(source: &str) -> Result<Picture, String> {
    let shown = crate::job::show(&crate::job::Request {
        seq: 0,
        case: 0,
        source: source.into(),
        point: Point::new(),
        mode: Mode::Sample,
    });
    shown.case?;
    let scene = shown.scene?;
    if scene.triangles.is_empty() {
        return Err("nothing to draw".to_string());
    }
    Ok(draw(&scene, WIDTH, HEIGHT))
}

/// `picture` as a PNG file.
///
/// # Errors
///
/// The encoder's refusal, as text.
pub fn png(picture: &Picture) -> Result<Vec<u8>, String> {
    use eframe::icon_data::IconDataExt as _;
    egui::IconData {
        rgba: picture.rgba.clone(),
        width: picture.width as u32,
        height: picture.height as u32,
    }
    .to_png_bytes()
}

/// The picture a PNG file holds: at most [`PNG_MOST`] bytes and 1024 pixels each way.
///
/// # Errors
///
/// Where it is too big or not a PNG the decoder reads.
pub fn unpng(bytes: &[u8]) -> Result<Picture, String> {
    if bytes.len() > PNG_MOST {
        return Err("the preview is over 256 KiB".to_string());
    }
    let icon = eframe::icon_data::from_png_bytes(bytes).map_err(|e| e.to_string())?;
    let (width, height) = (icon.width as usize, icon.height as usize);
    if width == 0 || height == 0 || width > 1024 || height > 1024 {
        return Err("the preview is not a picture of 1 to 1024 pixels each way".to_string());
    }
    Ok(Picture {
        width,
        height,
        rgba: icon.rgba,
    })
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
    fn a_picture_comes_back_whole_from_its_png() {
        let p = draw(&one_triangle(), 24, 18);
        let bytes = png(&p).unwrap();
        assert!(bytes.starts_with(b"\x89PNG"));
        assert_eq!(unpng(&bytes).unwrap(), p);
        assert!(unpng(b"not a png").is_err());
        assert!(unpng(&vec![0; PNG_MOST + 1]).is_err());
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
}
