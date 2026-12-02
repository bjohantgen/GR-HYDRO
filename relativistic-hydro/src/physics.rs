/*
This file contains all the physics equations used in the general
relativistic hydrocode. The characteristic values are:

Author: Brayden JoHantgen
Last Update: 12/1/26
*/

////////////
// Imports
////////////
use std::f64::consts::PI;

use crate::simulation;

use crate::simulation::Cell5;
use crate::simulation::Primitives;
use crate::simulation::InitConds;
use crate::simulation::Driver;
use crate::simulation::Conserved;

/////////////////////////////////////
// Defining Position Free Functions
/////////////////////////////////////

/// Input:
///     prim (Cell5): the primitive variables of a cell
/// Output:
///     gamma (f64): the Lorentz factor of the fluid in that cell
/// Description:
///     Equation: gamma = (1 - v^2)^(-1/2)
///     This function calculates the Lorentz factor of the fluid in
///     the cell. There is no error checking.
pub fn lorentz_factor(prim: Cell5) -> f64 {
    let v_sq = prim.2 * prim.2 + prim.3 * prim.3 + prim.4 * prim.4;

    let gamma = 1.0 / (1.0 - v_sq).sqrt();
    gamma
}

/// Input:
///     prim (Cell5): the primitive variables of a cell
///     a_ind (f64): the adiabatic index of the gas
/// Output:
///     epsilon (f64): the specific internal energy
/// Description:
///     Equation: epsilon = P / (rho * (gamma - 1))
///     This equation calcualtes the specific internal energy and
///     does not check for errors.
pub fn internal_energy(prim: Cell5, a_ind: f64) -> f64 {
    let epsilon = prim.0 / (prim.1 * (a_ind - 1.0));
    epsilon
}

/// Input:
///     prim (Cell5): the primitive variables of a cell
///     a_ind (f64): the adiabatic index of the gas
/// Output:
///     h (f64): the specific enthalpy of the gas
/// Description:
///     Equation: h = 1 + epsilon + P / rho
///     This function uses the internal energy function to calculate
///     the specific enthalpy. There is no error checking.
pub fn specific_enthalpy(prim: Cell5, a_ind: f64) -> f64 {
    let epsilon = internal_energy(prim, a_ind);

    let h = 1.0 + epsilon + prim.0 / prim.1;
    h
}

/// Input:
///     prim (Cell5): the primitive variables of a cell
///     a_ind (f64): the adiabatic index of the gas
///     rel (bool): true if the effects of relativity are desired
/// Output:
///     c (f64): the sound speed of the gas
/// Description:
///     Equation: c^2 = gamma * P / rho
///     This function calculates the sound speed of the gas.
///     It does no error checking.
pub fn sound_speed(prim: Cell5, a_ind: f64, rel: bool) -> f64 {
    let c: f64;

    if rel == true {
        let h = specific_enthalpy(prim, a_ind);

        c = (a_ind * prim.0 / (prim.1 * h)).sqrt();
    } else {
        c = (a_ind * prim.0 / prim.1).sqrt();
    }
    c
}

/// Input:
///     v (f64): the velocity of the gas
///     c (f64): the sound speed of the gas
///     rel (bool): true if the effects of relativity are desired
/// Output:
/// Description:
pub fn wave_speed(v: f64, c: f64, rel: bool) -> (f64, f64) {
    let plus_minus: (f64, f64);

    if rel {
        plus_minus = ((v - c) / (1.0 - v * c), (v + c) / (1.0 + v * c));

    } else {
        plus_minus = (v - c, v + c);
    }
    
    plus_minus
}

/// Input:
///     prim (Cell5): the primitive variables of a cell
///     a_ind (f64): the adiabatic index of the gas
/// Output:
///     energy (f64): the total energy of the cell
/// Description:
///     Equation: E = rho * (v^2/2 + epsilon)
///     This functin uses the internal_energy function to calculate 
///     the total energy of the cell. This function does no error checking.
pub fn total_energy(prim: Cell5, a_ind: f64) -> f64 {
    let epsilon = internal_energy(prim, a_ind);

    let v2 = prim.2 * prim.2 + prim.3 * prim.3 + prim.4 * prim.4;
    let energy = prim.1 * (0.5 * v2 + epsilon);
    energy
}

//////////////////////////////////////////
// Defining Position Dependent Functions
//////////////////////////////////////////

/// Input:
///     i (usize): the index of the cell
///     drive (&Driver): the simulation parameters
/// Output:
///     r (f64): the radial distance of the chosen cell
/// Description:
///     This function takes index of a cell and calculates its radial
///     distance from the left side.
pub fn radial_distance(i: usize, drive: &Driver) -> f64 {
    let dr = simulation::cell_width(drive);

    let r = drive.r_range.0 + ((i as f64) - ((drive.n_ghost / 2) as f64) + 0.5) * dr;
    r
}

//////////////////////////////////////////////////////////////
// Conserved Variable and Primitive Variable Transformations
//////////////////////////////////////////////////////////////

/// Input:
///     prim (Cell5): the primitive variables of a cell
///     a_ind (f64): the adiabatic index of the gas
///     rel (bool): true if the effects of relativity are desired
/// Output:
///     con (Cell5): the conserved variables of the cell
/// Description:
///     This function uses the total energy function to construct the conserved variables
///     using the primitive variables.
pub fn prim_to_con(prim: Cell5, a_ind: f64, rel: bool) -> Cell5 {
    let u0: f64;
    let u1: f64;
    let u2: f64;
    let u3: f64;
    let u4: f64;
    
    if rel == true {
        let w = lorentz_factor(prim);
        let h = specific_enthalpy(prim, a_ind);

        u0 = prim.1 * w;
        u1 = prim.1 * h * w * w * prim.2;
        u2 = prim.1 * h * w * w * prim.3;
        u3 = prim.1 * h * w * w * prim.4;
        u4 = prim.1 * h * w * w - prim.0 - u0;

    } else {
        let energy = total_energy(prim, a_ind);

        u0 = prim.1;
        u1 = prim.1 * prim.2;
        u2 = prim.1 * prim.3;
        u3 = prim.1 * prim.4;
        u4 = energy;

    }
    let con = (u0, u1, u2, u3, u4);
    con
}

/// Input:
///     prims (&Primitives): the grid containing all the primitive variables for each cell
///     init_conds (&InitConds): the initial conditions of the simulation
///     drive (&Driver): the simulation parameters
/// Output:
///     cons (Conserved): the conserved variables on the grid.
/// Description:
///     This function uses the cell_width and prim_to_con functions to construct the conserved variables
///     on the simulation grid.
pub fn cons_from_prims(prims: &Primitives, init_conds: &InitConds, drive: &Driver) -> Conserved {
    let n = prims.p.len() as usize;

    let mut cons_rho = vec![0.0; n];
    let mut cons_m1 = vec![0.0; n];
    let mut cons_m2 = vec![0.0; n];
    let mut cons_m3 = vec![0.0; n];
    let mut cons_e = vec![0.0; n];

    for i in 0..n {
        let prim_fill = (prims.p[i], prims.rho[i], prims.v1[i], prims.v2[i], prims.v3[i]);
        let con_result = prim_to_con(prim_fill, init_conds.adiabatic_index, init_conds.relativity);

        cons_rho[i] = con_result.0;
        cons_m1[i] = con_result.1;
        cons_m2[i] = con_result.2;
        cons_m3[i] = con_result.3;
        cons_e[i] = con_result.4;
    }

    let cons = Conserved{
        rho: cons_rho,
        m1: cons_m1,
        m2: cons_m2,
        m3: cons_m3,
        e: cons_e,
    };

    cons
}

/// Input:
///     prim (Cell5): the primitive variables of a cell
///     con (Cell5): the conserved variables of a cell
///     a_ind (f64): the adiabatic index of the gas
///     rel (bool): true if the effects of relativity are desired
/// Output:
///     prim (Cell5): the primitive variables of a cell
/// Description:
///     This function transforms the conserved variables to the primitive variables. 
///     There is a pressure and density floor implemented to prevent these 
///     values from being negative.
pub fn con_to_prim(prim: Cell5, con: Cell5, a_ind: f64, rel: bool) -> Cell5 {
    let p: f64;
    let rho: f64;
    let v1: f64;
    let v2: f64;
    let v3: f64;

    if rel == true {
        p = simulation::pressure_root_finder(con, a_ind, prim.0);

        let denom = con.0 + con.4 + p;

        v1 = con.1 / denom;
        v2 = con.2 / denom;
        v3 = con.3 / denom;

        let gamma = 1.0 / (1.0 - v1 * v1 - v2 * v2 - v3 * v3).sqrt();
        let rho_check = con.0 / gamma;
        rho = rho_check.max(1e-8);

    } else {
        rho = con.0.max(1e-8);

        v1 = con.1 / rho;
        v2 = con.2 / rho;
        v3 = con.3 / rho;

        let v_square = v1 * v1 + v2 * v2 + v3 * v3;

        let p_check = (a_ind - 1.0) * (con.4 - 0.5 * rho * v_square);
        p = p_check.max(1e-8);
    }

    let prim = (p, rho, v1, v2, v3);
    prim
}

/// Input:
///     prims (&Primitives): the grid containing all the primitive variables for each cell
///     cons (&Conserved): the conserved variables on the grid.
///     init_conds (&InitConds): the initial conditions of the simulation
///     drive (&Driver): the simulation parameters
/// Output:
///     prims (Primitives): the grid containing all the primitive variables for each cell
/// Description:
///     This function uses the cell width function and the con_to_prim function to transform the
///     conserved grid to the primitive grid.
pub fn prims_from_cons(prims: &Primitives, cons: &Conserved, init_conds: &InitConds, drive: &Driver) -> Primitives {
    let n = cons.rho.len() as usize;

    let mut prims_p = vec![0.0; n];
    let mut prims_rho = vec![0.0; n];
    let mut prims_v1 = vec![0.0; n];
    let mut prims_v2 = vec![0.0; n];
    let mut prims_v3 = vec![0.0; n];

    for i in 0..n {
        let con_fill = (cons.rho[i], cons.m1[i], cons.m2[i], cons.m3[i], cons.e[i]);
        let prim_result = con_to_prim(simulation::cell_loc(prims, i), con_fill, init_conds.adiabatic_index, init_conds.relativity);

        prims_p[i] = prim_result.0;
        prims_rho[i] = prim_result.1;
        prims_v1[i] = prim_result.2;
        prims_v2[i] = prim_result.3;
        prims_v3[i] = prim_result.4;
    }

    let prims = Primitives{
        p: prims_p,
        rho: prims_rho,
        v1: prims_v1,
        v2: prims_v2,
        v3: prims_v3,
    };
    
    prims
}

///////////////////////
// Fluxes and Sources
///////////////////////

/// Input:
///     prim (Cell5): the primitive variables of a cell
///     a_ind (f64): the adiabatic index of the gas
///     rel (bool): true if the effects of relativity are desired
/// Output:
///     flux (Cell5): the flux of a cell
/// Description:
///     This function uses the total_energy and prim_to_cons functions to calculate the flux.
///     There is no error checking.
pub fn flux(prim: Cell5, a_ind: f64, rel: bool) -> Cell5 {
    let f0: f64;
    let f1: f64;
    let f2: f64;
    let f3: f64;
    let f4: f64;

    if rel == true {
        let con = prim_to_con(prim, a_ind, rel);

        f0 = con.0 * prim.2;
        f1 = con.1 * prim.2 + prim.0;
        f2 = con.2 * prim.2;
        f3 = con.3 * prim.2;
        f4 = con.1 - con.0 * prim.2;

    } else {
        let e = total_energy(prim, a_ind);

        f0 = prim.1 * prim.2;
        f1 = prim.1 * prim.2 * prim.2 + prim.0;
        f2 = prim.1 * prim.2 * prim.3;
        f3 = prim.1 * prim.2 * prim.4;
        f4 = prim.2 * (e + prim.0);
    }

    let flux = (f0, f1, f2, f3, f4);
    flux
}

/// Input:
///     prims (&Primitives): the grid containing all the primitive variables for each cell
///     a_ind (f64): the adiabatic index of the gas
///     i (usize): the index of the desired cell
///     drive (&Driver): the simulation parameters
///     rel (bool): true if the effects of relativity are desired
/// Output:
///     source (Cell5): the geometric source term
/// Description:
///     This function uses the cell_loc and radial_distance functions
///     to calculate the source terms of a given cell.
pub fn geometric_source(prims: &Primitives, a_ind: f64, i: usize, drive: &Driver, rel: bool) -> Cell5 {
    let s0: f64;
    let s1: f64;
    let s2: f64;
    let s3: f64;
    let s4: f64;
    
    let cell_prim = simulation::cell_loc(prims, i);
    let r = radial_distance(i, drive);

    if rel == true {
        let cell_con = prim_to_con(cell_prim, a_ind, rel);

        s0 = -2.0 * cell_con.0 * cell_prim.2 / r;
        s1 = -2.0 * cell_con.1 * cell_prim.2 / r;
        s2 = 0.0;
        s3 = 0.0;
        s4 = -2.0 * (cell_con.4 + cell_prim.0)* cell_prim.2 / r;

    } else {
        let e = total_energy(cell_prim, a_ind);

        s0 = -2.0 * cell_prim.1 * cell_prim.2 / r;
        s1 = -2.0 * cell_prim.1 * cell_prim.2 * cell_prim.2 / r;
        s2 = 0.0;
        s3 = 0.0;
        s4 = -2.0 * cell_prim.2 * (e + cell_prim.0) / r;
    }

    let source = (s0, s1, s2, s3, s4);
    source
}