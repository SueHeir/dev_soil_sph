use soil_sph_core::soil_sph_constitutive::{jaumann_term, Sym3};
use std::array::from_fn;

type Matrix = [[f64; 3]; 3];

fn skew([xy, xz, yz]: [f64; 3]) -> Matrix {
    [[0.0, xy, xz], [-xy, 0.0, yz], [-xz, -yz, 0.0]]
}

fn commutator(a: Matrix, b: Matrix) -> Matrix {
    from_fn(|i| from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j] - b[i][k] * a[k][j]).sum()))
}

fn spin(s: &Sym3, w: &[f64; 3]) -> Sym3 {
    let result = jaumann_term(s, w);
    assert!(result.iter().all(|x| x.is_finite()));
    result
}

#[test]
fn nested_spin_difference_matches_reversed_matrix_commutator() {
    let a = [1.0, -2.0, 3.0];
    let b = [-3.0, 1.0, 2.0];
    let s = [4.0, -2.0, 1.0, 3.0, -1.0, 2.0];
    let [xx, yy, zz, xy, xz, yz] = s;
    let dense_s = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]];
    let c = commutator(skew(b), skew(a));
    let r = commutator(dense_s, c);
    let expected = [r[0][0], r[1][1], r[2][2], r[0][1], r[0][2], r[1][2]];
    assert_ne!(expected, [0.0; 6]);

    let ab = spin(&spin(&s, &b), &a);
    let ba = spin(&spin(&s, &a), &b);
    let actual: Sym3 = from_fn(|i| ab[i] - ba[i]);
    assert_eq!(actual, expected);
}

#[test]
fn coordinate_spin_squares_sum_to_negative_six_times_deviator() {
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for s in [
        [3.0, 3.0, 3.0, 0.0, 0.0, 0.0],
        [5.0, -2.0, -3.0, 0.0, 0.0, 0.0],
        [4.0, -2.0, 1.0, 3.0, -1.0, 2.0],
    ] {
        let mut sum = [0.0; 6];
        for e in &axes {
            let twice = spin(&spin(&s, e), e);
            for i in 0..6 {
                sum[i] += twice[i];
            }
        }
        let trace = s[0] + s[1] + s[2];
        let expected: Sym3 = from_fn(|i| {
            let diagonal = if i < 3 { 2.0 * trace } else { 0.0 };
            diagonal - 6.0 * s[i]
        });
        assert_eq!(sum, expected, "stress {s:?}");
    }
}
