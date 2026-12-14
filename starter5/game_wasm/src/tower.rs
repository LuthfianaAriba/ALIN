pub const EPS: f64 = 1e-6;

pub type Mat2 = [[f64; 2]; 2];
pub type Vec3 = [f64; 3];

/// PROGRAM 8 (Minggu 10): Periksa syarat subruang pada sampel.
///
/// `in_set` adalah aturan keanggotaan himpunan bagian dari R^3.
/// Kembalikan `true` hanya jika ketiga syarat terpenuhi pada sampel:
/// 1. vektor nol anggota himpunan,
/// 2. untuk setiap pasangan sampel yang anggota, u + v juga anggota,
/// 3. untuk setiap skalar dan sampel yang anggota, k * u juga anggota.
///
/// Sampel yang bukan anggota diabaikan. Skalar `NaN` atau ±∞ membuat hasil `false`.
/// Hasil `true` hanya berlaku untuk sampel yang diperiksa.
pub fn is_subspace_under_samples(
    _in_set: impl Fn(Vec3) -> bool,
    _samples: &[Vec3],
    _scalars: &[f64],
) -> bool {
    todo!("Periksa vektor nol, kemudian penjumlahan dan perkalian skalar pada setiap sampel anggota.")
}

/// PROGRAM 10 (Minggu 12): Ortogonalisasi dan normalisasi Gram-Schmidt di R^3.
///
/// Kembalikan `[e1, e2, e3]` yang ortonormal dan menjangkau ruang yang sama
/// dengan vektor input, dengan `e1` sejajar `v1` dan `span(e1, e2) = span(v1, v2)`.
/// Tanda tiap vektor basis bebas.
/// Kembalikan `None` jika ada residual yang normanya <= EPS atau ada masukan
/// yang tidak berhingga.
pub fn gram_schmidt_3d(v1: Vec3, v2: Vec3, v3: Vec3) -> Option<[Vec3; 3]> {
    fn dot(a: Vec3, b: Vec3) -> f64 {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }
    fn norm(a: Vec3) -> f64 {
        dot(a, a).sqrt()
    }
    if v1.iter().chain(&v2).chain(&v3).any(|x| !x.is_finite()) {
        return None;
    }
    // e1 sejajar v1
    let n1 = norm(v1);
    if n1 <= EPS {
        return None;
    }
    let e1 = [v1[0] / n1, v1[1] / n1, v1[2] / n1];
    // e2: kurangi proyeksi v2 pada e1, lalu normalisasi
    let p = dot(v2, e1);
    let w2 = [v2[0] - p * e1[0], v2[1] - p * e1[1], v2[2] - p * e1[2]];
    let n2 = norm(w2);
    if n2 <= EPS {
        return None;
    }
    let e2 = [w2[0] / n2, w2[1] / n2, w2[2] / n2];
    // e3: kurangi proyeksi v3 pada e1 dan e2, lalu normalisasi
    let (p1, p2) = (dot(v3, e1), dot(v3, e2));
    let w3 = [
        v3[0] - p1 * e1[0] - p2 * e2[0],
        v3[1] - p1 * e1[1] - p2 * e2[1],
        v3[2] - p1 * e1[2] - p2 * e2[2],
    ];
    let n3 = norm(w3);
    if n3 <= EPS {
        return None;
    }
    let e3 = [w3[0] / n3, w3[1] / n3, w3[2] / n3];
    Some([e1, e2, e3])
}

/// PROGRAM 11 (Minggu 13): Transformasi linear pada vektor, T(v) = A v.
///
/// `col0` dan `col1` adalah kolom pertama dan kedua dari A.
pub fn apply_linear_transform(col0: [f64; 2], col1: [f64; 2], v: [f64; 2]) -> [f64; 2] {
    [
        col0[0] * v[0] + col1[0] * v[1],
        col0[1] * v[0] + col1[1] * v[1],
    ]
}

/// Transformasi linear pada ruang matriks 2 x 2, T(M) = A M B.
///
/// `a`, `m`, `b` disimpan baris per baris: `a[0]` adalah baris pertama A.
/// Perkalian dari kiri (A) dan dari kanan (B) keduanya diterapkan.
pub fn apply_matrix_operator(a: Mat2, m: Mat2, b: Mat2) -> Mat2 {
    fn mul(x: Mat2, y: Mat2) -> Mat2 {
        let mut out = [[0.0; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    out[i][j] += x[i][k] * y[k][j];
                }
            }
        }
        out
    }
    mul(mul(a, m), b)
}

/// MINGGU 14: Nilai eigen matriks 2 x 2 dari persamaan karakteristik.
///
/// `det(A - lambda I) = lambda^2 - tr(A) lambda + det(A) = 0`.
/// Kembalikan `Some((kecil, besar))` terurut menaik. Diskriminan dalam toleransi
/// EPS dianggap nol. Kembalikan `None` jika nilai eigen kompleks atau masukan tak hingga.
pub fn eigenvalues_2x2(_a: Mat2) -> Option<(f64, f64)> {
    todo!("Hitung trace dan determinan, lalu selesaikan persamaan kuadratnya.")
}

/// MINGGU 14: Satu vektor basis ruang eigen untuk `lambda`, yaitu penyelesaian
/// tak nol dari `(A - lambda I) x = 0`.
///
/// Kembalikan `None` jika `lambda` bukan nilai eigen dari A.
/// Kelipatan skalar tak nol dari vektor eigen juga merupakan jawaban yang benar.
pub fn eigenspace_basis_2x2(_a: Mat2, _lambda: f64) -> Option<[f64; 2]> {
    todo!("Bentuk A - lambda I, lalu cari satu penyelesaian tak nol.")
}

/// MINGGU 14: Periksa apakah `v` bukan nol adalah vektor eigen untuk `lambda`.
///
/// Syaratnya `||v|| > EPS` dan `||A v - lambda v|| <= tol * ||v||`.
/// Di atas ambang norma tersebut, toleransi residu bersifat relatif terhadap
/// skala vektor. Kembalikan `false` jika ada masukan yang tidak berhingga
/// atau jika `tol < 0`.
pub fn verify_eigenvector(_a: Mat2, _lambda: f64, _v: [f64; 2], _tol: f64) -> bool {
    todo!("Periksa ||A v - lambda v|| relatif terhadap ||v||.")
}

#[cfg(test)]
mod tests;
