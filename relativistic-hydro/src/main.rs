/*
This is the main file of the relativistic hydrocode that I wrote
for my general relativity class.

To Do List:
Gravity
Special Relativity
Update Doc Strings
Write README

Author: Brayden JoHantgen
Last Update: 12/2/26
*/

////////////
// Imports
////////////
#![allow(unused_imports)]
use std::time::Instant;
use std::f64::consts::PI;

pub mod physics;
pub mod simulation;
pub mod test_conds;

/////////////////////////////
// Simulation Build and Run
/////////////////////////////
fn main() {
    // Initial Conditions
    let init_setup = test_conds::weak_relativistic_blast_wave();

    let drive = simulation::Driver{
                cfl: 0.3,
                tfinal: 1.001,
                checkpoint: 0.0125,
                n_cell: 1000,
                n_ghost: 4, 
                r_range: (0.0, 1.0),
    };

    // Print Error Checking
    //let test_prims = simulation::init_prims(&init_setup, &drive);
    //let test_value1 = simulation::cell_loc(&test_prims, 999);
    //println!("{:?}", test_value1);

    // Simulation Prerequisites
    let before = Instant::now();

    let mut t: f64 = 0.0; 
    let mut t_checkpoint = drive.checkpoint;
    let mut step_count: i64 = 0;
    let mut check_count: i64 = 0;

    let mut prims = simulation::init_prims(&init_setup, &drive);
    simulation::boundary_conds(&mut prims, &init_setup, &drive);
    let mut cons: simulation::Conserved;
    let mut dt: f64;

    let _ = simulation::write_checkpoint(&init_setup, &prims, &drive, t, check_count);
    check_count += 1;

    // Running the Simulation 
    while t < drive.tfinal {
        cons = physics::cons_from_prims(&prims, &init_setup, &drive);

        dt = simulation::determine_t_step(&prims, &init_setup, &drive);

        cons = simulation::rk_step(&prims, &cons, &init_setup, &drive, dt);
        prims = physics::prims_from_cons(&prims, &cons, &init_setup, &drive);
        simulation::boundary_conds(&mut prims, &init_setup, &drive);

        t += dt;
        step_count += 1;

        if t >= t_checkpoint {
            let _ = simulation::write_checkpoint(&init_setup, &prims, &drive, t, check_count);
            t_checkpoint += drive.checkpoint;
            check_count += 1;
        }
        
        println!("step={} t={} dt={}", step_count, t, dt);
    }

    simulation::run_diagnostics(&drive, before.elapsed().as_millis() as f64, step_count);

}