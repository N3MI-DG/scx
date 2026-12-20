// Written for solidcorex.
//! Persistent binary point queries. See PROTOCOL.md for the wire layout.
use scx_field::{Error, Field, Graph};
use scx_field_eval::Evaluator;
use std::io::{self, BufRead, Read, Write};

fn status(error: Error) -> u32 {
    match error {
        Error::Invalid => 1,
        Error::Unsupported => 2,
        Error::Unknown => 3,
        Error::Limit => 4,
        Error::Missing => 5,
    }
}

fn serve(field: &Evaluator<'_>, mut input: impl BufRead, mut output: impl Write) -> io::Result<()> {
    let mut points = Vec::new();
    while !input.fill_buf()?.is_empty() {
        let mut header = [0; 4];
        input.read_exact(&mut header)?;
        let count = u32::from_le_bytes(header);
        if count > 65_536 {
            return Err(io::Error::other("batch exceeds 65536 points"));
        }
        points.clear();
        for _ in 0..count {
            let mut point = [0.; 3];
            for coord in &mut point {
                let mut bytes = [0; 8];
                input.read_exact(&mut bytes)?;
                *coord = f64::from_le_bytes(bytes);
            }
            points.push(point);
        }
        match field.batch(&points) {
            Ok(values) => {
                output.write_all(&0u32.to_le_bytes())?;
                for value in values {
                    output.write_all(&value.to_le_bytes())?;
                }
            }
            Err(e) => output.write_all(&status(e).to_le_bytes())?,
        }
        output.flush()?;
    }
    Ok(())
}

fn main() -> io::Result<()> {
    let mut args = std::env::args_os().skip(1);
    let path = args
        .next()
        .filter(|_| args.next().is_none())
        .ok_or_else(|| io::Error::other("usage: query GRAPH.scxf"))?;
    let mut bytes = Vec::new();
    // Even 65,536 rigid transforms (101 bytes each) fit in 8 MiB.
    std::fs::File::open(path)?
        .take(8 << 20)
        .read_to_end(&mut bytes)?;
    let graph = Graph::from_bytes(&bytes).map_err(|e| io::Error::other(format!("graph: {e:?}")))?;
    let field =
        Evaluator::new(&graph, None).map_err(|e| io::Error::other(format!("compile: {e:?}")))?;
    serve(
        &field,
        io::stdin().lock(),
        io::BufWriter::new(io::stdout().lock()),
    )
}
