// Written for solidcorex.
//! Trace the normalized binary64 leaf operations. Real geometric bounds
//! alone need not enclose every rounded value of these scaled formulas.
use crate::{Aabb, Error, Instruction, Interval, Ivl, Vec3};

fn maximum([x, y, z]: [Ivl; 3]) -> Ivl {
    Ivl::new(x.lo.max(y.lo).max(z.lo), x.hi.max(y.hi).max(z.hi))
}

fn norm(v: [Ivl; 3]) -> Ivl {
    let m = maximum(v);
    if m.hi == 0. {
        return Ivl::from(0.);
    }
    // For m > 0 at least one component divides to exactly 1. All ratios
    // lie in [0,1] even for a subnormal scale. The m=0 path returns zero.
    let [x, y, z] = v.map(|a| {
        let ratio = if m.lo > 0. {
            let t = a.div_ulp(m);
            Ivl::new(t.lo.max(0.), t.hi.min(1.))
        } else {
            Ivl::new(0., 1.)
        };
        ratio.mul_ulp(ratio)
    });
    let sum = x.add_ulp(y).add_ulp(z);
    m.mul_ulp(Ivl::new(sum.lo.max(1.), sum.hi.min(3.)).sqrt_ulp())
}

fn offsets(cell: Aabb, center: Vec3, half: Vec3) -> Result<[Ivl; 3], Error> {
    let mut q = [Ivl::from(0.); 3];
    for ((axis, (a, b)), (c, h)) in q
        .iter_mut()
        .zip(cell.min.into_iter().zip(cell.max))
        .zip(center.into_iter().zip(half))
    {
        let d = Ivl::new(a, b).sub_ulp(Ivl::from(c));
        *axis = Ivl::new(d.mig(), d.mag()).sub_ulp(Ivl::from(h));
        if !axis.is_finite() {
            return Err(Error::Unknown);
        }
    }
    Ok(q)
}

pub(crate) fn primitive(ins: &Instruction, cell: Aabb) -> Result<Interval, Error> {
    let result = match *ins {
        Instruction::Sphere(s) => {
            norm(offsets(cell, s.center, [0.; 3])?).sub_ulp(Ivl::from(s.radius))
        }
        Instruction::Block(b) => {
            let q = offsets(cell, b.center, b.half)?;
            let m = maximum(q);
            let positive = q.map(|v| Ivl::new(v.lo.max(0.), v.hi.max(0.)));
            norm(positive).add_ulp(Ivl::new(m.lo.min(0.), m.hi.min(0.)))
        }
        _ => return Err(Error::Defect),
    };
    Ok(Interval {
        lo: result.lo,
        hi: result.hi,
    })
}
