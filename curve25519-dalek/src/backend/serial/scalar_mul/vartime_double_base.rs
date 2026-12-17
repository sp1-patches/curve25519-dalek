// -*- mode: rust; -*-
//
// This file is part of curve25519-dalek.
// Copyright (c) 2016-2021 isis lovecruft
// Copyright (c) 2016-2019 Henry de Valence
// See LICENSE for licensing information.
//
// Authors:
// - isis agora lovecruft <isis@patternsinthevoid.net>
// - Henry de Valence <hdevalence@hdevalence.ca>
#![allow(non_snake_case)]

use core::cmp::Ordering;

use crate::backend::serial::curve_models::{ProjectiveNielsPoint, ProjectivePoint};
use crate::constants;
use crate::edwards::EdwardsPoint;
use crate::scalar::Scalar;
use crate::traits::Identity;
use crate::window::NafLookupTable5;

#[cfg(not(feature = "precomputed-tables"))]
use crate::constants::ED25519_BASEPOINT_POINT;


#[cfg(not(all(target_os = "zkvm", target_vendor = "succinct")))]
/// Compute \\(aA + bB\\) in variable time, where \\(B\\) is the Ed25519 basepoint.
pub fn mul(a: &Scalar, A: &EdwardsPoint, b: &Scalar) -> EdwardsPoint {
    let a_naf = a.non_adjacent_form(5);

    #[cfg(feature = "precomputed-tables")]
    let b_naf = b.non_adjacent_form(8);
    #[cfg(not(feature = "precomputed-tables"))]
    let b_naf = b.non_adjacent_form(5);

    // Find starting index
    let mut i: usize = 255;
    for j in (0..256).rev() {
        i = j;
        if a_naf[i] != 0 || b_naf[i] != 0 {
            break;
        }
    }

    let table_A = NafLookupTable5::<ProjectiveNielsPoint>::from(A);
    #[cfg(feature = "precomputed-tables")]
    let table_B = &constants::AFFINE_ODD_MULTIPLES_OF_BASEPOINT;
    #[cfg(not(feature = "precomputed-tables"))]
    let table_B =
        &NafLookupTable5::<ProjectiveNielsPoint>::from(&constants::ED25519_BASEPOINT_POINT);

    let mut r = ProjectivePoint::identity();
    loop {
        let mut t = r.double();

        match a_naf[i].cmp(&0) {
            Ordering::Greater => t = &t.as_extended() + &table_A.select(a_naf[i] as usize),
            Ordering::Less => t = &t.as_extended() - &table_A.select(-a_naf[i] as usize),
            Ordering::Equal => {}
        }

        match b_naf[i].cmp(&0) {
            Ordering::Greater => t = &t.as_extended() + &table_B.select(b_naf[i] as usize),
            Ordering::Less => t = &t.as_extended() - &table_B.select(-b_naf[i] as usize),
            Ordering::Equal => {}
        }

        r = t.as_projective();

        if i == 0 {
            break;
        }
        i -= 1;
    }

    r.as_extended()
}

#[cfg(all(target_os = "zkvm", target_vendor = "succinct"))]
use sp1_lib::{ed25519::Ed25519AffinePoint, utils::AffinePoint};
#[cfg(all(target_os = "zkvm", target_vendor = "succinct"))]
/// Compute \\(aA + bB\\) in variable time, where \\(B\\) is the Ed25519 basepoint.
///
/// Accelerated with SP1's EdAdd syscall. Shamir's trick: one doubling chain from the top bit
/// down, adding \\(A\\), \\(B\\) or the precomputed \\(A + B\\) per bit, instead of
/// doubling \\(A\\) and \\(B\\) separately. About 440 EdAdd calls instead of about 760.
/// EdAdd is the complete twisted-Edwards addition, so doubling (P + P), the identity and
/// \\(A = -B\\) need no special case.
#[allow(non_snake_case)]
pub fn mul(a: &Scalar, A: &EdwardsPoint, b: &Scalar) -> EdwardsPoint {
    let A: Ed25519AffinePoint = (*A).into();
    let B = Ed25519AffinePoint::new(Ed25519AffinePoint::GENERATOR);
    let mut AB = A;
    AB.add_assign(&B);

    let a_bits = a.bits_le_array();
    let b_bits = b.bits_le_array();

    let mut res: Option<Ed25519AffinePoint> = None;
    for i in (0..256).rev() {
        if let Some(r) = res.as_mut() {
            r.double();
        }
        let p = match (a_bits[i], b_bits[i]) {
            (true, true) => &AB,
            (true, false) => &A,
            (false, true) => &B,
            (false, false) => continue,
        };
        match res.as_mut() {
            Some(r) => r.add_assign(p),
            None => res = Some(*p),
        }
    }
    res.unwrap_or_else(Ed25519AffinePoint::identity).into()
}
