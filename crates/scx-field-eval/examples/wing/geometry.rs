// Written for solidcorex.
//! One parameterized clipped delta wing shared by the design examples.
use scx_field::{Error, Graph, GraphBuilder};

pub(super) const ROOT: f64 = 100.;
pub(super) const HALF_SPAN: f64 = 80.;
pub(super) const THICKNESS: f64 = 0.12;

#[derive(Clone, Copy, Debug)]
pub(super) struct Design {
    pub(super) sweep_mm: f64,
    pub(super) tip_mm: f64,
    pub(super) twist_rad: f64,
}

impl Design {
    pub(super) fn graph(self) -> Result<(Graph, [scx_field::Id; 3]), Error> {
        if !(0. < self.tip_mm && self.tip_mm <= ROOT) {
            return Err(Error::Invalid);
        }
        let mut b = GraphBuilder::new();
        let x = b.x()?;
        let y = b.y()?;
        let z = b.z()?;
        let span = b.constant(HALF_SPAN)?;
        let abs_y = b.abs(y)?;
        let cap = b.sub(abs_y, span)?;
        let eta = b.div(abs_y, span)?;
        // Clamp the station outside the tip to keep chord strictly positive.
        let one = b.constant(1.)?;
        let eta = b.union(eta, one)?;
        let root = b.constant(ROOT)?;
        let taper = b.constant(self.tip_mm - ROOT)?;
        let delta = b.mul(taper, eta)?;
        let chord = b.add(root, delta)?;
        let sweep = b.constant(self.sweep_mm)?;
        let leading = b.mul(sweep, eta)?;
        let dx = b.sub(x, leading)?;
        let half = b.constant(0.5)?;
        let pivot = b.mul(chord, half)?;
        let dx = b.sub(dx, pivot)?;
        // Inverse rotation about the mid-chord in each XZ section.
        let twist = b.constant(self.twist_rad)?;
        let angle = b.mul(twist, eta)?;
        let cos = b.cos(angle)?;
        let sin = b.sin(angle)?;
        let xc = b.mul(dx, cos)?;
        let zs = b.mul(z, sin)?;
        let local_x = b.add(xc, zs)?;
        let xs = b.mul(dx, sin)?;
        let zc = b.mul(z, cos)?;
        let local_z = b.sub(zc, xs)?;
        // A symmetric parabolic lens. Its half-height turns negative
        // beyond either chord endpoint so no axial cut planes are needed.
        let u = b.div(local_x, pivot)?;
        let u2 = b.mul(u, u)?;
        let profile = b.sub(one, u2)?;
        let ratio = b.constant(THICKNESS)?;
        let height = b.mul(ratio, pivot)?;
        let h = b.mul(height, profile)?;
        let distance = b.abs(local_z)?;
        let section = b.sub(distance, h)?;
        let field = b.intersection(section, cap)?;
        Ok((b.finish(field)?, [sweep, taper, twist]))
    }

    pub(super) fn volume(self) -> f64 {
        4. * THICKNESS * HALF_SPAN * (ROOT * ROOT + ROOT * self.tip_mm + self.tip_mm * self.tip_mm)
            / 9.
    }
}
