//! The headline demo: run the *same* oscillator under all five integrators
//! and watch how each one treats energy.
//!
//! ```bash
//! cargo run -p physics-core --example energy_drift
//! ```
//!
//! Forward Euler gains energy without limit — it is not a bug, it is what
//! explicit Euler does. The symplectic methods (symplectic Euler, Verlet)
//! keep it bounded, which is why they are what game loops actually use.

use physics_core::integrators::{step, Method, System};

/// A plain harmonic oscillator: ẍ + ω₀²x = 0.
///
/// State is `[position, velocity]` — the flat `[q…, v…]` layout every
/// system in this project uses, which is what lets one integrator run any
/// problem.
struct Oscillator {
    omega0: f64,
}

impl System for Oscillator {
    fn dim(&self) -> usize {
        2
    }

    fn deriv(&self, _t: f64, y: &[f64], out: &mut [f64]) {
        out[0] = y[1]; // dx/dt = v
        out[1] = -self.omega0 * self.omega0 * y[0]; // dv/dt = −ω₀²x
    }
}

fn main() {
    let sys = Oscillator { omega0: 1.0 };
    let dt = 0.05;
    let steps = 6000; // 300 s of simulated time
    let e0 = 0.5; // ½x₀² + ½v₀² with x₀ = 1, v₀ = 0

    println!("harmonic oscillator, ω₀ = 1, x₀ = 1, v₀ = 0");
    println!("dt = {dt}, {steps} steps = {} s\n", dt * steps as f64);
    println!(
        "{:<22} {:>10} {:>12} {:>12}",
        "integrator", "x(final)", "E(final)", "energy drift"
    );
    println!("{}", "-".repeat(60));

    for method in Method::ALL {
        let mut y = [1.0, 0.0];
        let mut t = 0.0;
        for _ in 0..steps {
            t += step(&sys, method, t, &mut y, dt).dt_used;
        }

        let energy = 0.5 * y[1] * y[1] + 0.5 * sys.omega0 * sys.omega0 * y[0] * y[0];
        let drift = (energy - e0) / e0 * 100.0;

        println!(
            "{:<22} {:>10.5} {:>12.6} {:>+10.3} %",
            method.label(),
            y[0],
            energy,
            drift
        );
    }

    println!("\nEuler's error is systematic: it adds energy every single step,");
    println!("so after 6000 steps the oscillator has gained 6 orders of magnitude.");
    println!();
    println!("The other four all sit at E ≈ 0.5 here. The difference between them");
    println!("shows up over a *long* run: Verlet and symplectic Euler are");
    println!("symplectic, so their error never accumulates into a drift, while RK4");
    println!("and RK45 trade a smaller per-step error for no such guarantee.");
    println!("Run 100x longer with dt = 0.1 and the gap becomes obvious.");
}
