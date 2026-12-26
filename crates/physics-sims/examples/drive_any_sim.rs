//! Drive every registered simulation through the public `Sim` trait —
//! the same interface the CLI and GUI use.
//!
//! ```bash
//! cargo run -p physics-sims --example drive_any_sim
//! ```
//!
//! This is the point of the registry: you never match on a topic. Ask for a
//! key, get a `Box<dyn Sim>`, and everything else — parameters, readouts,
//! shapes, metadata — comes from the object.

use physics_sims::{build, keys};

fn main() {
    println!("{} simulations registered\n", keys().len());

    // 1. Everything the registry knows, without instantiating anything.
    println!("{:<20} {:<14} {}", "key", "group", "title");
    println!("{}", "-".repeat(60));
    for meta in physics_sims::all_metas() {
        println!("{:<20} {:<14} {}", meta.key, meta.topic, meta.title);
    }

    // 2. Actually run two of them and read the numbers back.
    for key in ["pendulum", "orbit"] {
        let mut sim = build(key).expect("registered key must build");
        let meta = sim.meta();

        println!("\n=== {} — {}", meta.key, meta.title);
        println!("    {}", meta.equations);

        // Move a slider. `set` clamps to the declared range, so you cannot
        // ask for a physically nonsensical value by accident.
        for param in sim.params().iter_mut() {
            if param.key == "length" {
                param.set(4.0); // metres
            }
        }
        sim.reset();

        // Advance 10 simulated seconds at 60 Hz — exactly how the CLI does it.
        for _ in 0..600 {
            sim.step(1.0 / 60.0);
        }

        let obs = sim.observe();
        for readout in obs.readouts.iter().take(6) {
            println!("    {:<28} {:>14.6} {}", readout.label, readout.value, readout.unit);
        }
        println!("    … {} readouts, {} series", obs.readouts.len(), obs.series.len());

        // What would a front-end draw? These are world coordinates, not pixels.
        let shapes = sim.draw();
        let (min, max) = sim.bounds();
        println!(
            "    {} shapes, world bounds ({:.1}, {:.1}) → ({:.1}, {:.1})",
            shapes.len(),
            min.x,
            min.y,
            max.x,
            max.y
        );
    }

    // 3. Enumerate a sim's knobs without knowing anything about it.
    // A brand-new instance, so these are the untouched defaults — note
    // `length` is back to 1 m, not the 4 m we set above.
    println!("\n=== pendulum knobs (fresh instance, all defaults) ===");
    let mut sim = build("pendulum").unwrap();
    for param in sim.params().iter() {
        println!(
            "    {:<12} {:>6.3} {}  ({} … {})  {}",
            param.key, param.value, param.unit, param.min, param.max, param.hint
        );
    }
}
