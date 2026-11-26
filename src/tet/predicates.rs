//! Exact geometric predicates, and a tie-break for the in-sphere test.
//!
//! The tet mesher decides everything by the signs of two determinants,
//! orientation and in-sphere, and gets them exactly right with Shewchuk's
//! adaptive arithmetic (the `robust` crate). Floating point alone would
//! answer "on the plane" or "on the sphere" wrongly now and then, and a
//! Delaunay mesh built on wrong answers can fold over itself.
//!
//! Exactness is not enough on the octree's grid, where four points are
//! coplanar and five cospherical all the time: "on the sphere" is then the
//! true answer and the Delaunay mesh is not unique. [`insphere_sos`] breaks
//! such ties by symbolic perturbation (Edelsbrunner and Muecke's
//! simulation of simplicity, in the form Devillers and Teillaud give for
//! Delaunay triangulations): as if every point were lifted by a tiny
//! amount that depends on its index. The answers then belong to one
//! consistent point set in general position, whose Delaunay mesh exists,
//! is unique, and has no flat tets.

use robust::Coord3D;

fn c(p: &[f64; 3]) -> Coord3D<f64> {
    Coord3D { x: p[0], y: p[1], z: p[2] }
}

/// Positive if `d` lies below the plane through `a`, `b` and `c`, where
/// "below" is the side from which `a`, `b`, `c` appear clockwise; that is,
/// positive when `(a - d) . ((b - d) x (c - d)) > 0`. Zero if coplanar.
pub fn orient(a: &[f64; 3], b: &[f64; 3], cc: &[f64; 3], d: &[f64; 3]) -> f64 {
    robust::orient3d(c(a), c(b), c(cc), c(d))
}

/// Positive if `e` lies inside the sphere through `a`, `b`, `c` and `d`,
/// which must have `orient(a, b, c, d) > 0`; zero if the five are
/// cospherical.
pub fn insphere(a: &[f64; 3], b: &[f64; 3], cc: &[f64; 3], d: &[f64; 3], e: &[f64; 3]) -> f64 {
    robust::insphere(c(a), c(b), c(cc), c(d), c(e))
}

/// [`insphere`] for points with indices `id`, never zero: ties are broken
/// as if each point were lifted by `eps^k`, with the highest index getting
/// the largest lift. `p[0..4]` must have `orient > 0`.
///
/// The in-sphere determinant is the 5x5 determinant of the rows
/// `[x, y, z, x^2 + y^2 + z^2, 1]`. Lifting row `i` by `eps^k` adds
/// `eps^k` times the cofactor of that entry, `(-1)^(i+3)` times the
/// orientation of the other four points; the largest lift with a nonzero
/// cofactor decides.
pub fn insphere_sos(p: [&[f64; 3]; 5], id: [u32; 5]) -> f64 {
    let d = insphere(p[0], p[1], p[2], p[3], p[4]);
    if d != 0.0 {
        return d;
    }
    let mut order = [0usize, 1, 2, 3, 4];
    order.sort_unstable_by(|&a, &b| id[b].cmp(&id[a]));
    for i in order {
        let mut rest = [p[0]; 4];
        let mut n = 0;
        for (k, q) in p.iter().enumerate() {
            if k != i {
                rest[n] = q;
                n += 1;
            }
        }
        let m = orient(rest[0], rest[1], rest[2], rest[3]);
        if m != 0.0 {
            let sign = if (i + 3) % 2 == 0 { 1.0 } else { -1.0 };
            return sign * m.signum();
        }
    }
    // Five coplanar points; cannot happen when the first four span a tet.
    0.0
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 5x5 lifted determinant, by hand, in floating point: for points
    /// in general position its sign must match `insphere`.
    fn lifted(p: [[f64; 3]; 5]) -> f64 {
        let mut m = [[0.0f64; 5]; 5];
        for (row, q) in m.iter_mut().zip(p) {
            *row = [q[0], q[1], q[2], q[0] * q[0] + q[1] * q[1] + q[2] * q[2], 1.0];
        }
        // Gaussian elimination with partial pivoting.
        let mut det = 1.0;
        for col in 0..5 {
            let piv = (col..5).max_by(|&a, &b| m[a][col].abs().total_cmp(&m[b][col].abs())).unwrap();
            if m[piv][col] == 0.0 {
                return 0.0;
            }
            if piv != col {
                m.swap(piv, col);
                det = -det;
            }
            det *= m[col][col];
            for r in col + 1..5 {
                let f = m[r][col] / m[col][col];
                for k in col..5 {
                    m[r][k] -= f * m[col][k];
                }
            }
        }
        det
    }

    #[test]
    fn signs_and_conventions() {
        let a = [0.0, 0.0, 0.0];
        let b = [1.0, 0.0, 0.0];
        let cc = [0.0, 1.0, 0.0];
        let up = [0.0, 0.0, 1.0];
        // a, b, c counterclockwise seen from +z: +z is "above", so negative.
        assert!(orient(&a, &b, &cc, &up) < 0.0);
        assert!(orient(&a, &cc, &b, &up) > 0.0);
        assert_eq!(orient(&a, &b, &cc, &[0.3, 0.3, 0.0]), 0.0);
        // A positive tet: the circumcentre is inside, a far point outside.
        let (p, q, r, s) = (a, cc, b, up);
        assert!(insphere(&p, &q, &r, &s, &[0.5, 0.5, 0.5]) > 0.0);
        assert!(insphere(&p, &q, &r, &s, &[3.0, 3.0, 3.0]) < 0.0);
        assert_eq!(insphere(&p, &q, &r, &s, &[1.0, 1.0, 0.0]), 0.0);
    }

    #[test]
    fn insphere_is_the_lifted_determinant() {
        let mut seed = 12345u64;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed % 10_000) as f64 / 10_000.0
        };
        for _ in 0..200 {
            let p: [[f64; 3]; 5] = std::array::from_fn(|_| [rnd(), rnd(), rnd()]);
            let (a, b, cc, d) = (&p[0], &p[1], &p[2], &p[3]);
            let (b, cc) = if orient(a, b, cc, d) > 0.0 { (b, cc) } else { (cc, b) };
            let q = [*a, *b, *cc, *d, p[4]];
            let exact = insphere(&q[0], &q[1], &q[2], &q[3], &q[4]);
            let by_hand = lifted(q);
            if by_hand.abs() > 1e-9 {
                assert_eq!(exact.signum(), by_hand.signum(), "{q:?}");
            }
        }
    }

    #[test]
    fn ties_are_broken_consistently() {
        // Corners of the unit cube: any five are cospherical, any four of a
        // face coplanar. The perturbed answer must behave like the
        // determinant it stands for: swapping two rows flips its sign, so
        // every permutation of the same five points agrees.
        let cube: Vec<[f64; 3]> = (0..8).map(|i| [(i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64]).collect();
        let parity = |perm: &[usize; 5]| {
            let mut swaps = 0;
            for i in 0..5 {
                for j in i + 1..5 {
                    if perm[i] > perm[j] {
                        swaps += 1;
                    }
                }
            }
            if swaps % 2 == 0 { 1.0 } else { -1.0 }
        };
        let mut checked = 0;
        for pick in [[0usize, 1, 2, 4, 7], [0, 3, 5, 6, 7], [1, 2, 4, 7, 0], [6, 5, 3, 0, 1]] {
            let pts: Vec<&[f64; 3]> = pick.iter().map(|&i| &cube[i]).collect();
            let ids: Vec<u32> = pick.iter().map(|&i| i as u32).collect();
            let base = insphere_sos([pts[0], pts[1], pts[2], pts[3], pts[4]], [ids[0], ids[1], ids[2], ids[3], ids[4]]);
            assert!(base != 0.0);
            // All 120 orders of the five rows.
            let mut perm = [0usize, 1, 2, 3, 4];
            loop {
                let s = insphere_sos(perm.map(|k| pts[k]), perm.map(|k| ids[k]));
                assert_eq!(s.signum(), parity(&perm) * base.signum(), "{pick:?} {perm:?}");
                checked += 1;
                // Next permutation in lexicographic order.
                let Some(i) = (0..4).rev().find(|&i| perm[i] < perm[i + 1]) else { break };
                let j = (i + 1..5).rev().find(|&j| perm[j] > perm[i]).unwrap();
                perm.swap(i, j);
                perm[i + 1..].reverse();
            }
        }
        assert_eq!(checked, 4 * 120);
    }
}
