// Written for solidcorex.
//! Render SCXF to binary PPM without a mesh. See RENDER.md.
use scx_field::{Error, Graph};
use scx_field_eval::{
    Evaluator,
    render::{Camera, Pixel, render},
};
use scx_num::{
    budget::{Budget, Stop},
    units::Length,
    vector3d::{Point3, Vec3},
};
use std::{
    env,
    fs::File,
    io::{BufWriter, Read, Write},
    process::ExitCode,
};

const INPUT_LIMIT: u64 = 8 << 20;
const USAGE: &str =
    "render input.scxf output.ppm [width height cx cy cz eye_x eye_y eye_z view_width depth steps]";

fn camera(args: &[String]) -> Result<Camera, &'static str> {
    let mut view = Camera {
        center: Point3::new(64., -6., 5.),
        eye: Vec3::new(-0.65, -0.39, 0.77),
        width: 900,
        height: 600,
        view_width: Length::from_mm(185.),
        depth: Length::from_mm(170.),
        steps: 512,
    };
    match args {
        [] => (),
        [w, h, cx, cy, cz, ex, ey, ez, span, d, n] => {
            let number = |x: &String| x.parse::<f64>().map_err(|_| USAGE);
            view.width = w.parse().map_err(|_| USAGE)?;
            view.height = h.parse().map_err(|_| USAGE)?;
            view.center = Point3::new(number(cx)?, number(cy)?, number(cz)?);
            view.eye = Vec3::new(number(ex)?, number(ey)?, number(ez)?);
            view.view_width = Length::from_mm(number(span)?);
            view.depth = Length::from_mm(number(d)?);
            view.steps = n.parse().map_err(|_| USAGE)?;
        }
        _ => return Err(USAGE),
    }
    Ok(view)
}

fn shade(pixel: Pixel, eye: Vec3, t: f64) -> [u8; 3] {
    match pixel {
        Pixel::Clipped => [255, 116, 63],
        Pixel::NoHit => [
            (15. + 11. * t) as u8,
            (24. + 16. * t) as u8,
            (38. + 17. * t) as u8,
        ],
        Pixel::Surface { normal: None, .. } => [235, 188, 100],
        Pixel::Surface {
            normal: Some(n), ..
        } => {
            let diffuse = n.dot(Vec3::new(-0.72, 0.46, 0.52)).max(0.);
            let light = Vec3::new(0.56, 0.22, 0.79);
            let gloss = (light + eye)
                .normalized()
                .map_or(0., |h| scx_num::fmath::powi(n.dot(h.as_vec()).max(0.), 64));
            let rim = scx_num::fmath::powi(1. - n.dot(eye).abs(), 3);
            let color = Vec3::new(15., 59., 99.)
                + Vec3::new(35., 167., 175.) * diffuse
                + Vec3::new(158., 104., 91.) * gloss
                + Vec3::new(34., 49., 53.) * rim;
            color.to_array().map(|c| c as u8)
        }
    }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args().skip(1).collect();
    let [input, output, rest @ ..] = args.as_slice() else {
        return Err(USAGE.into());
    };
    let c = camera(rest)?;
    let eye = c.eye.normalized().ok_or(Error::Invalid)?.as_vec();
    let mut bytes = Vec::new();
    File::open(input)?
        .take(INPUT_LIMIT + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() as u64 > INPUT_LIMIT {
        return Err(Error::Limit.into());
    }
    let plan = Evaluator::new(&Graph::from_bytes(&bytes)?, None)?;
    let mut budget = Budget::new(4_000_000_000);
    let pixels = render(&plan, c, &mut budget, &Stop::new())?;
    let mut out = BufWriter::new(File::create_new(output)?);
    writeln!(out, "P6\n{} {}\n255", c.width, c.height)?;
    let mut hits = 0;
    let mut clipped = 0;
    for (row, pixels) in pixels.chunks_exact(c.width as usize).enumerate() {
        for &pixel in pixels {
            hits += usize::from(matches!(pixel, Pixel::Surface { .. }));
            clipped += usize::from(pixel == Pixel::Clipped);
            out.write_all(&shade(pixel, eye, row as f64 / f64::from(c.height)))?;
        }
    }
    out.flush()?;
    eprintln!(
        "{}x{} preview, {hits} surface pixels, {clipped} clipped, {} work units",
        c.width,
        c.height,
        budget.used()
    );
    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}
