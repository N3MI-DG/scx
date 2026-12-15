// Written for solidcorex. Apache-2.0.
//! The pin's rule for a run of points whose spans the body check would read as inner poles
//! (`SurfaceIntersector::collapse_pole_spans`, `intersect/surface_intersector/p2.rs`,
//! #30534), once for every run that keeps one: a field trace's vertices
//! (`scx_ssi`) and a crease meet's station cuts (`scx_offset`).

/// `kept` (indices into a run of points, in order; its first and last are the run's ends)
/// with a point dropped wherever `pole(a, b)` reads the span between two kept neighbours as
/// an inner pole (Test 15's, [`crate::INNER_POLE_ZONE`]) and `merge(drop, keep)` takes the
/// merge of `drop` into the span beside it, `keep` being the span's other end. As the pin:
/// the span's first end goes, merging into the span before, where there is one; else its
/// second, merging into the span after, where it is not the run's last. The run's ends are
/// never dropped. `merge` is asked before a drop and may refuse it (the pin's
/// `run_span_keeps_accuracy`); a span neither of whose ends may go is kept.
///
/// After a drop only the span the merge made is new: the scan reads it next. Work: one
/// `pole` per span where none is a pole; each drop moves the tail of `kept` down by one.
pub fn collapse_pole_spans(
    kept: &mut Vec<usize>,
    mut pole: impl FnMut(usize, usize) -> bool,
    mut merge: impl FnMut(usize, usize) -> bool,
) {
    let mut i = 0;
    while i + 1 < kept.len() {
        let (Some(&a), Some(&b)) = (kept.get(i), kept.get(i + 1)) else {
            break;
        };
        if !pole(a, b) {
            i += 1;
        } else if i > 0 && merge(a, b) {
            kept.remove(i);
            i -= 1;
        } else if i + 2 < kept.len() && merge(b, a) {
            kept.remove(i + 1);
        } else {
            i += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::collapse_pole_spans;

    /// Points along a line at `xs`: a span is a pole where its ends lie within 1e-6.
    fn run(xs: &[f64], merge: impl FnMut(usize, usize) -> bool) -> Vec<usize> {
        let mut kept: Vec<usize> = (0..xs.len()).collect();
        let pole = |a: usize, b: usize| match (xs.get(a), xs.get(b)) {
            (Some(x), Some(y)) => (y - x).abs() <= 1e-6,
            _ => false,
        };
        collapse_pole_spans(&mut kept, pole, merge);
        kept
    }

    /// The pin's order: an interior pole span's first end goes; the first span's second;
    /// the ends stay, also where the only span is a pole; where the merge is refused the
    /// other end is asked, then the span is kept.
    #[test]
    fn a_pole_span_loses_its_first_end_else_its_second_never_the_run_s_ends() {
        assert_eq!(
            run(&[0.0, 1.0, 1.0 + 1e-7, 2.0], |_, _| true),
            vec![0, 2, 3]
        );
        assert_eq!(run(&[0.0, 1e-7, 1.0, 2.0], |_, _| true), vec![0, 2, 3]);
        assert_eq!(
            run(&[0.0, 1.0, 2.0 - 1e-7, 2.0], |_, _| true),
            vec![0, 1, 3]
        );
        assert_eq!(run(&[0.0, 1e-7], |_, _| true), vec![0, 1]);
        assert_eq!(
            run(&[0.0, 1.0, 1.0 + 1e-7, 2.0], |m, _| m != 1),
            vec![0, 1, 3]
        );
        assert_eq!(
            run(&[0.0, 1.0, 1.0 + 1e-7, 2.0], |_, _| false),
            vec![0, 1, 2, 3]
        );
        assert_eq!(run(&[0.0, 1.0, 2.0], |_, _| true), vec![0, 1, 2]);
    }
}
