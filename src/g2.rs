//
// SPDX-License-Identifier: MIT
// See the accompanying file LICENSE or https://opensource.org/license/MIT
//

//! The group G2: the points of order `r` of the twist `y^2 = x^3 + 1 / v` over `Fp4`.
//!
//! A point `(x, y)` of the twist stands for the point `(x * w^2, y * w^3)` of the curve
//! over `Fp24`.

use super::curve::{Affine, Jacobian};
use super::encoding::{self, Flags, FLAG_MASK};
use super::field::{Field, SquareRoot};
use super::fp::{Fp, FP_LEN, MINUS_ONE_HALF};
use super::tower::{frobenius_w_powers, Fp4};
use super::Bls24Error;

/// Length of an encoded point of G2, which is what a public key is.
pub const G2_LEN: usize = 4 * FP_LEN;

/// `1 / v = (1 - u) * v / 2`
pub(super) const B: Fp4 =
    Fp4::from_coefficients([Fp::ZERO, Fp::ZERO, Fp::ONE_HALF, MINUS_ONE_HALF]);

const GENERATOR: Affine<Fp4> = Affine::new(
    Fp4::from_coefficients([
        Fp::from_be_words([
            0x123cc561d1499dae,
            0x80798048d9f46fdb,
            0xfcbcd51c4508d60a,
            0x0c46179bcbff78f8,
            0x0d597747c6b5b979,
            0x53e9d62586992e2c,
            0x2a1fc5462c47ae29,
            0x5c72638e85273f8f,
        ]),
        Fp::from_be_words([
            0x0f97c7e528532cf3,
            0x7f3b8a21fdc07f53,
            0xf2260d16bb6fa7ae,
            0xcfbce14537716760,
            0x0553784fe96252ef,
            0xecbb3720d2f07bc6,
            0xf33dfd5aa25dbffd,
            0x4510405463ffc9f3,
        ]),
        Fp::from_be_words([
            0x03de8a4c14160d40,
            0x8a6bea37ba5d3444,
            0xacd95078eca5a76c,
            0xa38efaf845f41385,
            0x40b701bb015b5a69,
            0xce63d0c815b94d4a,
            0x566e0860e776b291,
            0x0be8fc05926fd0f6,
        ]),
        Fp::from_be_words([
            0x086c71f1c9a51ae6,
            0xaeec302981522c55,
            0x4f80479568fbd94c,
            0xc88f13507a9dfb99,
            0x6eedbb728f17104a,
            0xa0b8bdc129ef769a,
            0x644f991180ed0ea1,
            0x44b6b335ea6c48a5,
        ]),
    ]),
    Fp4::from_coefficients([
        Fp::from_be_words([
            0x0c7953c751a321fc,
            0xee30fcfd7897b5e6,
            0xfe2df1eed13ecbd9,
            0x9584f6f4a915eed9,
            0xd0de0c254568d8ff,
            0xaba5431cd6187914,
            0x8038c4b420ff7dec,
            0x044b3322655c91eb,
        ]),
        Fp::from_be_words([
            0x0ee4df146811c667,
            0x7452772ff571ba3a,
            0x4084ef493a598035,
            0xed97041e0d0b794d,
            0xd61bbe5fbf6de8b4,
            0xacd3784108e7d4d2,
            0x97183a0f5b3819c7,
            0x8a58de40bcc3741d,
        ]),
        Fp::from_be_words([
            0x06ed0ec4a37bb33e,
            0x3f404cca5bc93ba0,
            0xb9ae66357692a40b,
            0x396ad84023f6d024,
            0x4a000978e5f4f4c8,
            0xb5cf43961466ba24,
            0x5b4ed05c6f61a672,
            0x0780929174abf85a,
        ]),
        Fp::from_be_words([
            0x05f972beae350074,
            0x3c88ded72b744ef5,
            0xdf15e4c28a008f89,
            0x6251220977348789,
            0xbcb8cd7a867094df,
            0xf1cf084a41197d3e,
            0x144237174c32b167,
            0xa48c2e0b453cc933,
        ]),
    ]),
);

/// Returns where the coefficient `c_k` of an x-coordinate `(c0 + c1 * u) + (c2 + c3 * u) * v`
/// starts in an encoding: the highest coefficient comes first. The order of the coefficients
/// on the wire is decided here alone.
const fn coefficient_offset(k: usize) -> usize {
    (3 - k) * FP_LEN
}

/// Returns the image of a point of the twist under the map that is the power to `p` on the
/// curve over `Fp24`.
pub(super) fn frobenius(point: &Affine<Fp4>) -> Affine<Fp4> {
    if point.infinity {
        return Affine::INFINITY;
    }
    let w_powers = frobenius_w_powers();
    Affine::new(point.x.frobenius() * w_powers[2], point.y.frobenius() * w_powers[3])
}

/// Whether a point of the twist is in G2.
///
/// The map `m` of [`frobenius`] satisfies `m^2 - (x + 1) * m + p = 0` for the seed `x`. A
/// point it takes to `x` times itself is therefore taken to infinity by `p - x`, which is
/// `r` times the cofactor of G1. That cofactor is coprime to the order of the twist divided
/// by `r`, so the point has order `r`. On G2 the map is `p`, which is `x` modulo `r`.
pub(super) fn is_in_subgroup(point: &Affine<Fp4>) -> bool {
    if point.infinity {
        return true;
    }
    let seed_abs_multiple = Jacobian::from(*point).mul_seed_abs().to_affine();
    frobenius(point) == seed_abs_multiple.neg()
}

/// Reads a point of the twist, which need not be in G2.
pub(super) fn decode_on_curve(bytes: &[u8]) -> Result<Affine<Fp4>, Bls24Error> {
    let mut body: [u8; G2_LEN] =
        bytes.try_into().map_err(|_| Bls24Error::InvalidLength(bytes.len()))?;
    let larger_y = match encoding::read_flags(bytes)? {
        Flags::Infinity => return Ok(Affine::INFINITY),
        Flags::Point {
            larger_y,
        } => larger_y,
    };
    body[0] &= !FLAG_MASK;
    let mut coefficients = [Fp::ZERO; 4];
    for (k, coefficient) in coefficients.iter_mut().enumerate() {
        let offset = coefficient_offset(k);
        *coefficient = body
            .get(offset..offset + FP_LEN)
            .and_then(|bytes| bytes.try_into().ok())
            .and_then(Fp::from_be_bytes)
            .ok_or(Bls24Error::CoordinateNotBelowModulus)?;
    }
    encoding::point_from_x(Fp4::from_coefficients(coefficients), B, larger_y)
}

pub(super) fn encode(point: &Affine<Fp4>) -> [u8; G2_LEN] {
    let mut bytes = [0; G2_LEN];
    for (k, coefficient) in point.x.coefficients().iter().enumerate() {
        let offset = coefficient_offset(k);
        bytes[offset..offset + FP_LEN].copy_from_slice(&coefficient.to_be_bytes());
    }
    bytes[0] |= encoding::flags_of(point);
    bytes
}

/// A point of G2 or the point at infinity. A public key is a point of G2.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct G2Point(pub(super) Affine<Fp4>);

impl G2Point {
    /// The point at infinity, which is the sum of no points.
    pub const INFINITY: Self = Self(Affine::INFINITY);

    /// Returns the generator of G2.
    pub fn generator() -> Self {
        Self(GENERATOR)
    }

    /// Decodes a point from its [`G2_LEN`] bytes.
    ///
    /// The x-coordinate is `(c0 + c1 * u) + (c2 + c3 * u) * v`, and the bytes are `c3` down
    /// to `c0`, each as 64 big-endian bytes. The three high bits of the first byte are the
    /// flags of [`G1Point::from_bytes`](super::G1Point::from_bytes). The larger
    /// y-coordinate is the one whose highest coefficient that is not zero is the larger.
    ///
    /// # Errors
    ///
    /// Returns the reason when the bytes are not the one encoding of the point at infinity
    /// or of a point of G2. The point at infinity decodes, and is no public key.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, Bls24Error> {
        let point = decode_on_curve(bytes)?;
        if is_in_subgroup(&point) {
            Ok(Self(point))
        } else {
            Err(Bls24Error::NotInSubgroup)
        }
    }

    /// Returns the encoding that [`G2Point::from_bytes`] reads.
    pub fn to_bytes(&self) -> [u8; G2_LEN] {
        encode(&self.0)
    }

    /// Whether this is the point at infinity.
    pub fn is_infinity(&self) -> bool {
        self.0.infinity
    }

    /// Returns the negative of the point.
    pub fn neg(&self) -> Self {
        Self(self.0.neg())
    }

    /// Returns the point times a number, given as big-endian bytes of any length.
    ///
    /// The number is public: the time this takes depends on its bits. Never pass a secret
    /// key.
    pub fn mul_public(&self, scalar: &[u8]) -> Self {
        Self(Jacobian::from(self.0).mul_be_bytes(scalar).to_affine())
    }

    /// Returns the sum of the points, which is how public keys aggregate.
    pub fn sum<'a>(points: impl IntoIterator<Item = &'a Self>) -> Self {
        let sum = points
            .into_iter()
            .fold(Jacobian::INFINITY, |sum, point| sum.add(&Jacobian::from(point.0)));
        Self(sum.to_affine())
    }
}

#[cfg(test)]
pub(super) mod tests {
    use std::sync::LazyLock;

    use super::*;
    use crate::fp::MODULUS;
    use crate::natural::Natural;
    use crate::scalar::tests::order;
    use crate::tower::tests::sample_fp4;
    use crate::SEED_ABS;

    /// The number of points of the twist divided by `r`, from the seed alone.
    ///
    /// Each of the six twists of the curve over `Fp4` has `p^4 + 1 - c` points, with `c` one
    /// of `t`, `(t + 3f) / 2`, `(t - 3f) / 2` and their negatives, where `t` is the trace of
    /// the curve over `Fp4` and `t^2 - 4p^4 = -3f^2`. Only one of the six numbers is a
    /// multiple of `r`, as G2 needs, and takes a point of the twist to infinity.
    pub(crate) static COFACTOR: LazyLock<Natural> = LazyLock::new(|| {
        let (p, one, two) = (Natural::from_words(&MODULUS), Natural::from(1), Natural::from(2));
        // The trace over `Fp` is `x + 1`. Over `Fp2` it is `(x + 1)^2 - 2p`, which is
        // negative, and over `Fp4` it is the square of that less `2p^2`.
        let trace_fp2_abs = &(&two * &p) - &Natural::from(SEED_ABS - 1).pow(2);
        let t = &trace_fp2_abs.pow(2) - &(&two * &p.pow(2));
        let three_f_squared = &(&Natural::from(4) * &p.pow(4)) - &t.pow(2);
        let f = three_f_squared.divided_exactly_by(&Natural::from(3)).sqrt_floor();
        assert_eq!(&Natural::from(3) * &f.pow(2), three_f_squared);

        let three_f = &Natural::from(3) * &f;
        let difference = if t >= three_f {
            &t - &three_f
        } else {
            &three_f - &t
        };
        let q = &p.pow(4) + &one;
        let sample = sample_twist_points(1)[0];
        let counts: Vec<Natural> = [
            t.clone(),
            (&t + &three_f).divided_exactly_by(&two),
            difference.divided_exactly_by(&two),
        ]
        .iter()
        .flat_map(|c| [&q - c, &q + c])
        .filter(|count| count % &order() == Natural::from(0))
        .filter(|count| mul(&sample, count) == Affine::INFINITY)
        .collect();
        assert_eq!(counts.len(), 1);
        counts[0].divided_exactly_by(&order())
    });

    fn mul(point: &Affine<Fp4>, scalar: &Natural) -> Affine<Fp4> {
        Jacobian::from(*point).mul_be_bytes(&scalar.to_be_bytes(256)).to_affine()
    }

    /// Returns points of the twist, which are outside G2 but by a chance of one in the
    /// cofactor.
    pub(crate) fn sample_twist_points(count: usize) -> Vec<Affine<Fp4>> {
        // About half of all abscissas have a point.
        sample_fp4(64 * count)
            .into_iter()
            .filter_map(|x| encoding::point_from_x(x, B, false).ok())
            .take(count)
            .collect()
    }

    #[test]
    fn twist_constant_is_the_inverse_of_v() {
        assert_eq!(B.mul_by_v(), Fp4::ONE);
    }

    #[test]
    fn generator_is_a_point_of_the_group() {
        assert!(GENERATOR.is_on_curve(B));
        assert_eq!(mul(&GENERATOR, &order()), Affine::INFINITY);
        assert!(is_in_subgroup(&GENERATOR));
    }

    #[test]
    fn generator_is_the_cofactor_times_the_point_of_least_abscissa_and_larger_ordinate() {
        let times_cofactor = |n: u64| {
            let x = Fp4::from_coefficients([Fp::from_u64(n), Fp::ZERO, Fp::ZERO, Fp::ZERO]);
            encoding::point_from_x(x, B, true).map(|point| mul(&point, &COFACTOR))
        };
        assert!(!matches!(times_cofactor(1), Ok(point) if point != Affine::INFINITY));
        assert_eq!(times_cofactor(2), Ok(GENERATOR));
    }

    #[test]
    fn cofactor_is_coprime_to_what_the_subgroup_check_leaves() {
        // The check leaves points whose order divides (p - x) = r * (x - 1)^2 / 3. The twist
        // has `COFACTOR * r` points, and `COFACTOR` shares no factor with (x - 1)^2 / 3,
        // whose prime factors are those of x - 1.
        let seed_abs_plus_one = &Natural::from(SEED_ABS) + &Natural::from(1);
        let mut gcd = (COFACTOR.clone(), seed_abs_plus_one);
        while gcd.1 != Natural::from(0) {
            gcd = (gcd.1.clone(), &gcd.0 % &gcd.1);
        }
        assert_eq!(gcd.0, Natural::from(1));
        assert_ne!(&*COFACTOR % &order(), Natural::from(0));
    }

    #[test]
    fn frobenius_satisfies_its_equation_on_the_whole_twist() {
        // m^2 - (x + 1) * m + p = 0 for the negative seed x: m^2 + (|x| - 1) * m + p = 0
        let modulus = Natural::from_words(&MODULUS);
        for point in sample_twist_points(2) {
            assert!(frobenius(&point).is_on_curve(B));
            let sum = Jacobian::from(frobenius(&frobenius(&point)))
                .add(&Jacobian::from(frobenius(&point)).mul_u64(SEED_ABS - 1))
                .add(&Jacobian::from(mul(&point, &modulus)));
            assert!(sum.is_infinity());
        }
        assert_eq!(frobenius(&Affine::INFINITY), Affine::INFINITY);
    }

    #[test]
    fn subgroup_check_is_the_definition() {
        let (order, cofactor) = (order(), &*COFACTOR);
        for point in sample_twist_points(3) {
            assert!(point.is_on_curve(B));
            assert_eq!(mul(&mul(&point, cofactor), &order), Affine::INFINITY);

            assert_ne!(mul(&point, &order), Affine::INFINITY);
            assert!(!is_in_subgroup(&point));

            let in_cofactor = mul(&point, &order);
            assert!(!is_in_subgroup(&in_cofactor));

            let in_group = mul(&point, cofactor);
            assert!(!in_group.infinity);
            assert!(is_in_subgroup(&in_group));
            assert!(is_in_subgroup(&in_group.neg()));

            // A point of the group plus one outside it is outside it.
            let mixed = Jacobian::from(in_group).add(&Jacobian::from(in_cofactor)).to_affine();
            assert!(!is_in_subgroup(&mixed));
        }
        assert!(is_in_subgroup(&Affine::INFINITY));
    }
}
