//! Terminal front-end: `physics-lab`.
//!
//! Runs any registered simulation headless and prints what a student needs —
//! a table of live numbers, ASCII plots of the time series, and an ASCII
//! rendering of the world itself. Optionally dumps everything to CSV so it
//! can be graphed elsewhere.
//!
//! Everything works offline: no network, no dependencies beyond the two
//! workspace crates.

use std::fs::File;
use std::io::Write;
use std::process::ExitCode;

use physics_core::Vec2;
use physics_sims::registry;
use physics_sims::traits::{BodyView, Sim};

/// An error that either deserves the full usage text (`usage`) or is a
/// runtime problem where the usage would just be noise (`fail`).
struct Error {
    message: String,
    usage: bool,
}

impl Error {
    fn usage(msg: impl Into<String>) -> Self {
        Self { message: msg.into(), usage: true }
    }
    fn fail(msg: impl Into<String>) -> Self {
        Self { message: msg.into(), usage: false }
    }
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match dispatch(&args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {}\n", e.message);
            if e.usage {
                eprintln!("{}", usage());
            }
            ExitCode::FAILURE
        }
    }
}

// ---------------------------------------------------------------------------
// Command dispatch
// ---------------------------------------------------------------------------

fn dispatch(args: &[String]) -> Result<(), Error> {
    let Some(cmd) = args.first() else {
        print!("{}", usage());
        return Ok(());
    };

    match cmd.as_str() {
        "list" | "--list" | "-l" => {
            print_list();
            Ok(())
        }
        "topics" => {
            for t in registry::topics() {
                let n = registry::all_metas()
                    .iter()
                    .filter(|m| m.topic == t)
                    .count();
                println!("{t:<20} {n} simulation{}", if n == 1 { "" } else { "s" });
            }
            Ok(())
        }
        "info" => {
            let key = args.get(1).ok_or_else(|| {
                Error::usage("info needs a topic key, e.g. `physics-lab info orbit`")
            })?;
            print_info(key)
        }
        "run" => {
            let key = args.get(1).ok_or_else(|| {
                Error::usage("run needs a topic key, e.g. `physics-lab run projectile`")
            })?;
            let opts = Options::parse(&args[2..]).map_err(Error::usage)?;
            run(key, &opts)
        }
        "help" | "--help" | "-h" => {
            print!("{}", usage());
            Ok(())
        }
        other => Err(Error::usage(format!(
            "unknown command `{other}` — try `list`, `info <key>`, `run <key>` or `help`"
        ))),
    }
}

fn usage() -> String {
    let mut s = String::from(
        "physics-lab — a physics engine + simulations for learning\n\
         \n\
         USAGE\n\
         \x20 physics-lab list                 all simulations, grouped by topic\n\
         \x20 physics-lab topics               curriculum groups\n\
         \x20 physics-lab info <key>           equations, takeaways and every knob\n\
         \x20 physics-lab run <key> [options]  simulate and print tables/plots\n\
         \n\
         RUN OPTIONS\n\
         \x20 --dt <s>            timestep per step            (default 1/60)\n\
         \x20 --steps <n>         number of steps              (default 600)\n\
         \x20 --duration <s>      simulated seconds (overrides --steps)\n\
         \x20 --set <key>=<val>   set a parameter, repeatable\n\
         \x20 --interval <n>      print a status line every n steps\n\
         \x20 --csv <path>        write a CSV of every readout over time\n\
         \x20 --csv-every <n>     CSV sample stride              (default 1)\n\
         \x20 --no-world          skip the ASCII world rendering\n\
         \x20 --no-plot           skip the ASCII time-series plots\n\
         \x20 --no-table          skip the final readout table\n\
         \n\
         EXAMPLES\n\
         \x20 physics-lab run projectile --steps 300\n\
         \x20 physics-lab run newton --set applied=25 --set mu_kinetic=0.4\n\
         \x20 physics-lab run orbit --set speed_fraction=1.2 --csv orbit.csv\n\
         \n\
         TOPICS\n",
    );
    for meta in registry::all_metas() {
        s.push_str(&format!("  {:<20} {}\n", meta.key, meta.title));
    }
    s
}

// ---------------------------------------------------------------------------
// list / info
// ---------------------------------------------------------------------------

fn print_list() {
    let mut last_topic = String::new();
    for meta in registry::all_metas() {
        if meta.topic != last_topic {
            if !last_topic.is_empty() {
                println!();
            }
            println!("── {} ─────────────────────────────────────────────", meta.topic);
            last_topic = meta.topic.to_string();
        }
        println!("  {:<20} {}", meta.key, meta.title);
        println!("  {:<20}   {}", "", meta.summary);
    }
    println!("\n{} simulations. `physics-lab info <key>` for details.", registry::keys().len());
}

fn print_info(key: &str) -> Result<(), Error> {
    let meta = registry::all_metas()
        .into_iter()
        .find(|m| m.key == key)
        .ok_or_else(|| unknown_key(key))?;

    println!("{}  [{}]", meta.title, meta.topic);
    println!("key: {}\n", meta.key);
    println!("{}", meta.summary);
    println!("\nEQUATIONS\n  {}", meta.equations);
    println!("\nWHAT TO NOTICE");
    for t in meta.takeaways {
        println!("  • {t}");
    }

    let mut sim = registry::build(key).ok_or_else(|| unknown_key(key))?;
    println!("\nPARAMETERS");
    println!("  {:<18} {:>12} {:>12} {:<10} {}", "key", "default", "range", "unit", "hint");
    for p in sim.params() {
        println!(
            "  {:<18} {:>12} {:>12} {:<10} {}",
            p.key,
            fmt(p.value),
            format!("{}..{}", fmt(p.min), fmt(p.max)),
            p.unit,
            p.hint
        );
    }

    sim.reset();
    let obs = sim.observe();
    println!("\nREADOUTS AT t = 0");
    print_table(&obs);
    Ok(())
}

fn unknown_key(key: &str) -> Error {
    let mut best: Option<(usize, &str)> = None;
    for k in registry::keys() {
        let d = distance(key, k);
        if best.map(|(bd, _)| d < bd).unwrap_or(true) {
            best = Some((d, k));
        }
    }
    match best {
        Some((d, k)) if d <= 4 => {
            Error::fail(format!("unknown simulation `{key}` — did you mean `{k}`?"))
        }
        _ => Error::fail(format!(
            "`{key}` is not a simulation. Run `physics-lab list` to see the {} available.",
            registry::keys().len()
        )),
    }
}

/// Classic Levenshtein distance, for the "did you mean…?" hint.
fn distance(a: &str, b: &str) -> usize {
    let a: Vec<char> = a.chars().collect();
    let b: Vec<char> = b.chars().collect();
    let mut prev: Vec<usize> = (0..=b.len()).collect();
    let mut cur = vec![0; b.len() + 1];
    for (i, ca) in a.iter().enumerate() {
        cur[0] = i + 1;
        for (j, cb) in b.iter().enumerate() {
            let cost = usize::from(ca != cb);
            cur[j + 1] = (prev[j] + cost).min(prev[j + 1] + 1).min(cur[j] + 1);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[b.len()]
}

// ---------------------------------------------------------------------------
// run
// ---------------------------------------------------------------------------

#[derive(Debug)]
struct Options {
    dt: f64,
    steps: usize,
    sets: Vec<(String, f64)>,
    interval: usize,
    csv: Option<String>,
    csv_every: usize,
    world: bool,
    plot: bool,
    table: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            dt: 1.0 / 60.0,
            steps: 600,
            sets: Vec::new(),
            interval: 0,
            csv: None,
            csv_every: 1,
            world: true,
            plot: true,
            table: true,
        }
    }
}

impl Options {
    fn parse(args: &[String]) -> Result<Self, String> {
        let mut o = Self::default();
        let mut i = 0;
        let mut duration: Option<f64> = None;

        let take_value = |i: &mut usize, flag: &str| -> Result<String, String> {
            *i += 1;
            args.get(*i)
                .cloned()
                .ok_or_else(|| format!("`{flag}` needs a value"))
        };

        while i < args.len() {
            let flag = args[i].as_str();
            match flag {
                "--dt" => {
                    o.dt = take_value(&mut i, flag)?
                        .parse()
                        .map_err(|_| "`--dt` needs a number, e.g. --dt 0.0167".to_string())?;
                }
                "--steps" => {
                    o.steps = take_value(&mut i, flag)?
                        .parse()
                        .map_err(|_| "`--steps` needs a whole number".to_string())?;
                }
                "--duration" => {
                    duration = Some(
                        take_value(&mut i, flag)?
                            .parse()
                            .map_err(|_| "`--duration` needs seconds, e.g. --duration 10".to_string())?,
                    );
                }
                "--interval" => {
                    o.interval = take_value(&mut i, flag)?
                        .parse()
                        .map_err(|_| "`--interval` needs a whole number".to_string())?;
                }
                "--csv-every" => {
                    o.csv_every = take_value(&mut i, flag)?
                        .parse()
                        .map_err(|_| "`--csv-every` needs a whole number".to_string())?;
                }
                "--csv" => o.csv = Some(take_value(&mut i, flag)?),
                "--set" => {
                    let raw = take_value(&mut i, flag)?;
                    let (k, v) = raw
                        .split_once('=')
                        .ok_or_else(|| format!("`--set` wants key=value, got `{raw}`"))?;
                    let value: f64 = v
                        .parse()
                        .map_err(|_| format!("`{v}` is not a number for parameter `{k}`"))?;
                    o.sets.push((k.to_string(), value));
                }
                "--no-world" => o.world = false,
                "--no-plot" => o.plot = false,
                "--no-table" => o.table = false,
                other => return Err(format!("unknown option `{other}`")),
            }
            i += 1;
        }

        if !(o.dt.is_finite() && o.dt > 0.0) {
            return Err("`--dt` must be a positive finite number".into());
        }
        if let Some(d) = duration {
            if !(d.is_finite() && d > 0.0) {
                return Err("`--duration` must be positive".into());
            }
            o.steps = (d / o.dt).round().max(1.0) as usize;
        }
        if o.steps == 0 {
            return Err("`--steps` must be at least 1".into());
        }
        if o.csv_every == 0 {
            return Err("`--csv-every` must be at least 1".into());
        }
        Ok(o)
    }
}

fn run(key: &str, opts: &Options) -> Result<(), Error> {
    let mut sim = registry::build(key).ok_or_else(|| unknown_key(key))?;
    let meta = sim.meta();

    for (k, v) in &opts.sets {
        let params = sim.params();
        let Some(idx) = params.iter().position(|p| p.key == *k) else {
            let available: Vec<&str> = params.iter().map(|p| p.key).collect();
            return Err(Error::fail(format!(
                "`{key}` has no parameter `{k}`. Run `physics-lab info {key}` — the knobs are: {}",
                available.join(", ")
            )));
        };
        let p = &mut params[idx];
        let (min, max) = (p.min, p.max);
        p.set(*v);
        let applied = p.value;
        if (applied - v).abs() > f64::EPSILON * (1.0 + v.abs()) {
            eprintln!(
                "note: `{k}` = {} lies outside {}..{}; clamped to {}",
                fmt(*v),
                fmt(min),
                fmt(max),
                fmt(applied)
            );
        }
    }
    sim.reset();

    println!("{}  [{}]", meta.title, meta.topic);
    println!("key: {}   dt: {} s   steps: {}", meta.key, fmt(opts.dt), opts.steps);
    if !opts.sets.is_empty() {
        let shown: Vec<String> = opts
            .sets
            .iter()
            .map(|(k, v)| format!("{k}={}", fmt(*v)))
            .collect();
        println!("set: {}", shown.join("  "));
    }
    println!("\n{}", meta.summary);
    println!("  {}\n", meta.equations);

    let mut csv = match &opts.csv {
        Some(path) => {
            let mut f = File::create(path)
                .map_err(|e| Error::fail(format!("cannot create `{path}`: {e}")))?;
            let header = csv_header(sim.as_ref());
            writeln!(f, "{header}").map_err(|e| Error::fail(format!("cannot write `{path}`: {e}")))?;
            Some(f)
        }
        None => None,
    };

    for step in 0..opts.steps {
        sim.step(opts.dt);

        if opts.interval > 0 && (step + 1) % opts.interval == 0 {
            print_status(&sim.observe());
        }

        if let Some(f) = csv.as_mut() {
            if (step + 1) % opts.csv_every == 0 {
                let line = csv_row(sim.as_ref());
                writeln!(f, "{line}").map_err(|e| Error::fail(format!("cannot write csv: {e}")))?;
            }
        }
    }

    let obs = sim.observe();

    if opts.table {
        println!(
            "── readouts at t = {} s ──────────────────────────",
            fmt(sim.time())
        );
        print_table(&obs);
    }

    if opts.world {
        print!("\n{}\n", render_world(sim.as_ref()));
    }

    if opts.plot {
        for (label, data) in &obs.series {
            if data.is_empty() {
                continue;
            }
            println!("── {label} ──────────────────────────────────────────");
            print!("{}", render_chart(label, data, 68, 12));
            println!();
        }
    }

    if let Some(path) = &opts.csv {
        println!("\nwrote {path}");
    }

    println!("\n{}", takeaways_block(&meta));
    Ok(())
}

fn takeaways_block(meta: &physics_sims::traits::SimMeta) -> String {
    let mut s = String::from("WHAT TO NOTICE\n");
    for t in meta.takeaways {
        s.push_str(&format!("  • {t}\n"));
    }
    s
}

fn print_status(obs: &physics_sims::traits::Observation) {
    let mut line = format!("t = {:>10}  ", fmt(obs.readouts.first().map(|r| r.value).unwrap_or(0.0)));
    for r in obs.readouts.iter().skip(1).take(5) {
        line.push_str(&format!("{}={}  ", r.label, fmt(r.value)));
    }
    println!("{line}");
}

// ---------------------------------------------------------------------------
// Tables
// ---------------------------------------------------------------------------

fn print_table(obs: &physics_sims::traits::Observation) {
    if obs.readouts.is_empty() {
        println!("  (no readouts)");
        return;
    }
    let label_w = obs
        .readouts
        .iter()
        .map(|r| r.label.chars().count())
        .max()
        .unwrap_or(10)
        .max(10);
    let unit_w = obs
        .readouts
        .iter()
        .map(|r| r.unit.chars().count())
        .max()
        .unwrap_or(4)
        .max(4);

    println!(
        "  {:<lw$} {:>14} {:<uw$}",
        "readout",
        "value",
        "unit",
        lw = label_w,
        uw = unit_w
    );
    println!("  {}─{}─{}", "─".repeat(label_w), "─".repeat(14), "─".repeat(unit_w));
    for r in &obs.readouts {
        println!(
            "  {:<lw$} {:>14} {:<uw$}",
            r.label,
            fmt(r.value),
            r.unit,
            lw = label_w,
            uw = unit_w
        );
    }
}

/// Format a number for humans: 6 significant digits, scientific when the
/// magnitude leaves the range where decimals are readable.
fn fmt(v: f64) -> String {
    if !v.is_finite() {
        return if v.is_nan() {
            "nan".into()
        } else if v > 0.0 {
            "inf".into()
        } else {
            "-inf".into()
        };
    }
    let a = v.abs();
    if a != 0.0 && (a < 1e-4 || a >= 1e6) {
        return format!("{v:.4e}");
    }
    let s = format!("{v:.6}");
    let t = s.trim_end_matches('0').trim_end_matches('.');
    if t.is_empty() || t == "-" {
        "0".into()
    } else {
        t.to_string()
    }
}

// ---------------------------------------------------------------------------
// CSV
// ---------------------------------------------------------------------------

fn csv_header(sim: &dyn Sim) -> String {
    let obs = sim.observe();
    let mut cols = vec!["t".to_string()];
    cols.extend(obs.readouts.iter().map(|r| {
        if r.unit.is_empty() {
            r.label.to_string()
        } else {
            format!("{} [{}]", r.label, r.unit)
        }
    }));
    cols.join(",")
}

fn csv_row(sim: &dyn Sim) -> String {
    let obs = sim.observe();
    let mut cols = vec![format!("{}", sim.time())];
    cols.extend(obs.readouts.iter().map(|r| format!("{}", r.value)));
    cols.join(",")
}

// ---------------------------------------------------------------------------
// ASCII world rendering
// ---------------------------------------------------------------------------

fn render_world(sim: &dyn Sim) -> String {
    const COLS: usize = 78;
    const ROWS: usize = 30;

    let (min, max) = sim.bounds();
    let w = (max.x - min.x).max(1e-9);
    let h = (max.y - min.y).max(1e-9);

    // Terminal cells are roughly twice as tall as they are wide, so the
    // vertical scale is halved to keep circles looking round.
    let scale_x = COLS as f64 / w;
    let scale_y = (ROWS as f64 * 2.0) / h;
    let scale = scale_x.min(scale_y);
    let off_x = (COLS as f64 - w * scale) * 0.5;
    let off_y = (ROWS as f64 - h * scale * 0.5) * 0.5;

    let to_col = |p: Vec2| -> f64 { off_x + (p.x - min.x) * scale };
    let to_row = |p: Vec2| -> f64 { ROWS as f64 - off_y - (p.y - min.y) * scale * 0.5 };

    let mut grid = vec![vec![' '; COLS]; ROWS];

    for shape in sim.draw() {
        match shape {
            BodyView::Circle { centre, radius, .. } => {
                // Draw the rim as a polyline so gaps never appear.
                const N: usize = 36;
                let mut prev = None;
                for i in 0..=N {
                    let a = std::f64::consts::TAU * i as f64 / N as f64;
                    let p = centre + Vec2::new(radius * a.cos(), radius * a.sin());
                    let c = to_col(p).round() as isize;
                    let r = to_row(p).round() as isize;
                    if let Some((pc, pr)) = prev {
                        draw_line(&mut grid, pc, pr, c, r, 'O');
                    } else {
                        plot(&mut grid, c, r, 'O');
                    }
                    prev = Some((c, r));
                }
            }
            BodyView::Line { a, b, .. } => {
                draw_line(
                    &mut grid,
                    to_col(a).round() as isize,
                    to_row(a).round() as isize,
                    to_col(b).round() as isize,
                    to_row(b).round() as isize,
                    '#',
                );
            }
            BodyView::Point { position, .. } => {
                plot(
                    &mut grid,
                    to_col(position).round() as isize,
                    to_row(position).round() as isize,
                    '.',
                );
            }
            BodyView::Path { points, .. } => {
                for pair in points.windows(2) {
                    draw_line(
                        &mut grid,
                        to_col(pair[0]).round() as isize,
                        to_row(pair[0]).round() as isize,
                        to_col(pair[1]).round() as isize,
                        to_row(pair[1]).round() as isize,
                        '*',
                    );
                }
            }
        }
    }

    // Frame + axis labels.
    let mut out = String::new();
    out.push_str(&format!("┌{}┐\n", "─".repeat(COLS)));
    for row in grid {
        out.push('│');
        out.extend(row);
        out.push_str("│\n");
    }
    out.push_str(&format!(
        "└{}┘\nworld bounds: x [{}, {}]  y [{}, {}]",
        "─".repeat(COLS),
        fmt(min.x),
        fmt(max.x),
        fmt(min.y),
        fmt(max.y)
    ));
    out
}

fn plot(grid: &mut [Vec<char>], col: isize, row: isize, ch: char) {
    if row < 0 || col < 0 {
        return;
    }
    let (r, c) = (row as usize, col as usize);
    if r < grid.len() && c < grid[r].len() {
        grid[r][c] = ch;
    }
}

/// Bresenham line, so thick or long shapes do not leave holes.
fn draw_line(grid: &mut [Vec<char>], mut c0: isize, mut r0: isize, c1: isize, r1: isize, ch: char) {
    let dc = (c1 - c0).abs();
    let dr = -(r1 - r0).abs();
    let sc = match c1.cmp(&c0) {
        std::cmp::Ordering::Greater => 1,
        std::cmp::Ordering::Less => -1,
        std::cmp::Ordering::Equal => 0,
    };
    let sr = match r1.cmp(&r0) {
        std::cmp::Ordering::Greater => 1,
        std::cmp::Ordering::Less => -1,
        std::cmp::Ordering::Equal => 0,
    };
    let mut err = dc + dr;
    loop {
        plot(grid, c0, r0, ch);
        if c0 == c1 && r0 == r1 {
            break;
        }
        let e2 = 2 * err;
        if e2 >= dr {
            err += dr;
            c0 += sc;
        }
        if e2 <= dc {
            err += dc;
            r0 += sr;
        }
    }
}

// ---------------------------------------------------------------------------
// ASCII charts
// ---------------------------------------------------------------------------

fn render_chart(label: &str, data: &[f64], width: usize, height: usize) -> String {
    let finite: Vec<f64> = data.iter().copied().filter(|v| v.is_finite()).collect();
    if finite.is_empty() {
        return format!("  ({label}: no finite samples yet)\n");
    }
    let data_lo = finite.iter().copied().fold(f64::INFINITY, f64::min);
    let data_hi = finite.iter().copied().fold(f64::NEG_INFINITY, f64::max);

    // A quantity that only wiggles by round-off (conserved energy, say) should
    // say so rather than drawing a mountain range out of 1e-16 noise.
    let scale = data_hi.abs().max(data_lo.abs()).max(1.0);
    if (data_hi - data_lo) / scale < 1e-9 {
        return format!(
            "  {}: constant at {}  (no drift over {} samples)\n",
            label,
            fmt(data_lo),
            data.len()
        );
    }

    let lo = data_lo;
    let mut hi = data_hi;
    if (hi - lo).abs() < 1e-12 {
        hi = lo + 1.0;
    }

    let gutter = 12usize;
    let mut grid = vec![vec![' '; width + gutter]; height];

    // Horizontal grid lines at the quartiles.
    for frac in [0.25, 0.5, 0.75] {
        let r = ((1.0 - frac) * (height - 1) as f64).round() as usize;
        for c in gutter..width + gutter {
            grid[r][c] = '·';
        }
    }

    let mut prev: Option<(usize, usize)> = None;
    for i in 0..width {
        let idx = (i as f64 * (data.len().saturating_sub(1)) as f64 / (width - 1).max(1) as f64)
            .round() as usize;
        let v = data[idx.min(data.len() - 1)];
        if !v.is_finite() {
            prev = None;
            continue;
        }
        let frac = ((v - lo) / (hi - lo)).clamp(0.0, 1.0);
        let row = ((1.0 - frac) * (height - 1) as f64).round() as usize;
        let col = gutter + i;
        grid[row][col] = '█';
        if let Some((pr, pc)) = prev {
            // Fill the vertical gap so steep changes still read as a curve.
            let (r0, r1) = (pr.min(row), pr.max(row));
            for r in r0..=r1 {
                if grid[r][pc] == '·' || grid[r][pc] == ' ' {
                    grid[r][pc] = '│';
                }
            }
        }
        prev = Some((row, col));
    }

    // Y-axis labels: the true data extremes, not the padded scale.
    let hi_label = fmt(data_hi);
    let lo_label = fmt(data_lo);
    for (row, text) in [(0usize, &hi_label), (height - 1, &lo_label)] {
        for (j, ch) in text.chars().take(gutter - 1).enumerate() {
            grid[row][j] = ch;
        }
        grid[row][gutter - 1] = '┤';
    }

    let mut out = String::new();
    for (i, row) in grid.iter().enumerate() {
        out.push_str("  ");
        out.extend(row);
        if i + 1 == height {
            out.push_str(&format!("  n={}", data.len()));
        }
        out.push('\n');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fmt_is_readable_at_both_extremes() {
        assert_eq!(fmt(1.5), "1.5");
        assert_eq!(fmt(0.0), "0");
        assert_eq!(fmt(1.0 / 3.0), "0.333333");
        assert_eq!(fmt(1e-6), "1.0000e-6");
        assert_eq!(fmt(2.5e9), "2.5000e9");
        assert_eq!(fmt(f64::NAN), "nan");
        assert_eq!(fmt(f64::INFINITY), "inf");
        // Very small values must not print as "0.000000".
        assert_ne!(fmt(1e-9), "0");
    }

    #[test]
    fn distance_ranks_the_obvious_typo_first() {
        assert_eq!(distance("orbit", "orbit"), 0);
        assert_eq!(distance("orbitt", "orbit"), 1);
        assert!(distance("orbit", "projectile") > 4);
    }

    #[test]
    fn options_parse_defaults_and_overrides() {
        let o = Options::parse(&[]).expect("no args is valid");
        assert!((o.dt - 1.0 / 60.0).abs() < 1e-12);
        assert_eq!(o.steps, 600);
        assert!(o.world && o.plot && o.table);

        let args: Vec<String> = ["--dt", "0.5", "--steps", "10", "--no-world", "--no-plot"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        let o = Options::parse(&args).expect("valid flags");
        assert!((o.dt - 0.5).abs() < 1e-12);
        assert_eq!(o.steps, 10);
        assert!(!o.world && !o.plot);
    }

    #[test]
    fn duration_overrides_steps_using_the_timestep() {
        let args: Vec<String> = ["--dt", "0.1", "--duration", "2"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        let o = Options::parse(&args).expect("valid");
        assert_eq!(o.steps, 20, "2 s at 0.1 s per step");
    }

    #[test]
    fn set_parses_key_value_pairs() {
        let args: Vec<String> = ["--set", "mass=2.5", "--set", "mu=0.3"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        let o = Options::parse(&args).expect("valid");
        assert_eq!(o.sets, vec![("mass".into(), 2.5), ("mu".into(), 0.3)]);
    }

    #[test]
    fn bad_options_are_rejected_with_a_reason() {
        for bad in [
            vec!["--dt", "0"],
            vec!["--dt", "banana"],
            vec!["--steps", "0"],
            vec!["--set", "mass"],
            vec!["--set", "mass=not-a-number"],
            vec!["--wat"],
            vec!["--duration"],
        ] {
            let args: Vec<String> = bad.iter().map(|s| s.to_string()).collect();
            assert!(
                Options::parse(&args).is_err(),
                "`{}` should have been rejected",
                bad.join(" ")
            );
        }
    }

    #[test]
    fn a_flat_series_is_reported_as_constant_not_as_noise() {
        let flat = vec![3.14; 50];
        let out = render_chart("energy", &flat, 40, 10);
        assert!(out.contains("constant"), "flat series should say so:\n{out}");
        assert!(!out.contains('█'), "no spikes out of round-off:\n{out}");
    }

    #[test]
    fn a_real_series_produces_a_chart_with_a_frame() {
        let data: Vec<f64> = (0..120).map(|i| (i as f64 * 0.1).sin()).collect();
        let out = render_chart("signal", &data, 40, 10);
        assert!(out.contains('█'), "expected plotted samples:\n{out}");
        assert!(out.contains('┤'), "expected axis labels:\n{out}");
        assert!(out.contains("n=120"), "expected the sample count:\n{out}");
    }

    #[test]
    fn charts_survive_nan_and_infinite_samples() {
        let mut data = vec![1.0, 2.0, f64::NAN, f64::INFINITY, 3.0];
        data[0] = f64::NEG_INFINITY;
        let out = render_chart("messy", &data, 20, 6);
        assert!(!out.contains("nan"), "NaN must not leak into the axis:\n{out}");
        assert!(!out.is_empty());
    }

    #[test]
    fn levenshtein_handles_empty_and_uneven_strings() {
        assert_eq!(distance("", ""), 0);
        assert_eq!(distance("abc", ""), 3);
        assert_eq!(distance("", "abc"), 3);
        assert_eq!(distance("kitten", "sitting"), 3);
    }
}
