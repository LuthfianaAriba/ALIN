pub const EPS: f64 = 1e-6;

#[derive(Clone, Debug, PartialEq)]
pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<f64>,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NonHomogenSolution {
    Unique(Vec<f64>),
    Infinite,
    Inconsistent,
}
#[derive(Clone, Debug, PartialEq)]
pub enum HomogenSolution {
    TrivialOnly,
    NonTrivial(Vec<f64>),
}

impl Matrix {
    pub fn new(rows: usize, cols: usize, data: Vec<f64>) -> Self {
        assert_eq!(rows.checked_mul(cols), Some(data.len()));
        Self { rows, cols, data }
    }
    pub fn get(&self, row: usize, col: usize) -> f64 {
        assert!(row < self.rows && col < self.cols);
        self.data[row * self.cols + col]
    }
    pub fn set(&mut self, row: usize, col: usize, value: f64) {
        assert!(row < self.rows && col < self.cols);
        self.data[row * self.cols + col] = value;
    }
    pub fn multiply(&self, rhs: &Matrix) -> Option<Matrix> {
        if self.cols != rhs.rows {
            return None;
        }
        let mut out = Matrix::new(self.rows, rhs.cols, vec![0.0; self.rows * rhs.cols]);
        for i in 0..self.rows {
            for j in 0..rhs.cols {
                let mut sum = 0.0;
                for k in 0..self.cols {
                    sum += self.get(i, k) * rhs.get(k, j);
                }
                out.set(i, j, sum);
            }
        }
        Some(out)
    }
    

    pub fn transpose(&self) -> Matrix {
        let mut out = Matrix::new(self.cols, self.rows, vec![0.0; self.rows * self.cols]);
        for i in 0..self.rows {
            for j in 0..self.cols {
                out.set(j, i, self.get(i, j));
            }
        }
        out
    }
    pub fn det_obe(&self) -> Option<f64> {
        if self.rows != self.cols {
            return None;
        }
        let n = self.rows;
        let mut m = self.data.clone();
        let mut det = 1.0;
        for col in 0..n {
            // cari pivot terbesar pada kolom ini
            let mut p = col;
            for r in col + 1..n {
                if m[r * n + col].abs() > m[p * n + col].abs() {
                    p = r;
                }
            }
            if m[p * n + col].abs() < EPS {
                return Some(0.0);
            }
            if p != col {
                for c in 0..n {
                    m.swap(p * n + c, col * n + c);
                }
                det = -det; // tukar baris mengubah tanda determinan
            }
            det *= m[col * n + col];
            for r in col + 1..n {
                let f = m[r * n + col] / m[col * n + col];
                for c in col..n {
                    m[r * n + c] -= f * m[col * n + c];
                }
            }
        }
        Some(det)
    }
    pub fn inverse_gauss_jordan(&self) -> Option<Matrix> {
        if self.rows != self.cols {
            return None;
        }
        let n = self.rows;
        let w = 2 * n;
        // matriks augmented [A | I]
        let mut m = vec![0.0; n * w];
        for i in 0..n {
            for j in 0..n {
                m[i * w + j] = self.get(i, j);
            }
            m[i * w + n + i] = 1.0;
        }
        for col in 0..n {
            let mut p = col;
            for r in col + 1..n {
                if m[r * w + col].abs() > m[p * w + col].abs() {
                    p = r;
                }
            }
            if m[p * w + col].abs() < EPS {
                return None; // singular
            }
            if p != col {
                for c in 0..w {
                    m.swap(p * w + c, col * w + c);
                }
            }
            let pivot = m[col * w + col];
            for c in 0..w {
                m[col * w + c] /= pivot;
            }
            for r in 0..n {
                if r != col {
                    let f = m[r * w + col];
                    if f != 0.0 {
                        for c in 0..w {
                            m[r * w + c] -= f * m[col * w + c];
                        }
                    }
                }
            }
        }
        let mut data = Vec::with_capacity(n * n);
        for i in 0..n {
            for j in 0..n {
                data.push(m[i * w + n + j]);
            }
        }
        Some(Matrix::new(n, n, data))
    }
    pub fn rank_and_nullity(&self) -> (usize, usize) {
        let (rows, cols) = (self.rows, self.cols);
        let mut m = self.data.clone();
        let mut rank = 0;
        for col in 0..cols {
            if rank == rows {
                break;
            }
            let mut p = rank;
            for r in rank + 1..rows {
                if m[r * cols + col].abs() > m[p * cols + col].abs() {
                    p = r;
                }
            }
            if m[p * cols + col].abs() < EPS {
                continue; // kolom tanpa pivot
            }
            if p != rank {
                for c in 0..cols {
                    m.swap(p * cols + c, rank * cols + c);
                }
            }
            for r in rank + 1..rows {
                let f = m[r * cols + col] / m[rank * cols + col];
                for c in col..cols {
                    m[r * cols + c] -= f * m[rank * cols + c];
                }
            }
            rank += 1;
        }
        (rank, cols - rank)
    }
}
pub fn solve_spl_non_homogen(a: &Matrix, b: &[f64]) -> NonHomogenSolution {
    let (rows, cols) = (a.rows, a.cols);
    if b.len() != rows {
        return NonHomogenSolution::Inconsistent;
    }
    let w = cols + 1;
    // matriks augmented [A | b]
    let mut m = vec![0.0; rows * w];
    for i in 0..rows {
        for j in 0..cols {
            m[i * w + j] = a.get(i, j);
        }
        m[i * w + cols] = b[i];
    }
    let mut pivots = 0;
    let mut r = 0;
    for col in 0..cols {
        if r == rows {
            break;
        }
        let mut p = r;
        for i in r + 1..rows {
            if m[i * w + col].abs() > m[p * w + col].abs() {
                p = i;
            }
        }
        if m[p * w + col].abs() < EPS {
            continue;
        }
        if p != r {
            for c in 0..w {
                m.swap(p * w + c, r * w + c);
            }
        }
        let pivot = m[r * w + col];
        for c in 0..w {
            m[r * w + c] /= pivot;
        }
        for i in 0..rows {
            if i != r {
                let f = m[i * w + col];
                for c in 0..w {
                    m[i * w + c] -= f * m[r * w + c];
                }
            }
        }
        pivots += 1;
        r += 1;
    }
    // baris nol di sisi A tetapi sisi kanan tidak nol: tidak konsisten
    for i in r..rows {
        if m[i * w + cols].abs() > EPS {
            return NonHomogenSolution::Inconsistent;
        }
    }
    if pivots < cols {
        return NonHomogenSolution::Infinite;
    }
    NonHomogenSolution::Unique((0..cols).map(|j| m[j * w + cols]).collect())
}

pub fn solve_spl_homogen(a: &Matrix) -> HomogenSolution {
    let (rows, cols) = (a.rows, a.cols);
    let mut m = a.data.clone();
    let mut pivot_cols: Vec<usize> = Vec::new();
    let mut r = 0;
    for col in 0..cols {
        if r == rows {
            break;
        }
        let mut p = r;
        for i in r + 1..rows {
            if m[i * cols + col].abs() > m[p * cols + col].abs() {
                p = i;
            }
        }
        if m[p * cols + col].abs() < EPS {
            continue;
        }
        if p != r {
            for c in 0..cols {
                m.swap(p * cols + c, r * cols + c);
            }
        }
        let pivot = m[r * cols + col];
        for c in 0..cols {
            m[r * cols + c] /= pivot;
        }
        for i in 0..rows {
            if i != r {
                let f = m[i * cols + col];
                for c in 0..cols {
                    m[i * cols + c] -= f * m[r * cols + c];
                }
            }
        }
        pivot_cols.push(col);
        r += 1;
    }
    // variabel bebas pertama diberi nilai 1
    match (0..cols).find(|c| !pivot_cols.contains(c)) {
        None => HomogenSolution::TrivialOnly,
        Some(free) => {
            let mut v = vec![0.0; cols];
            v[free] = 1.0;
            for (k, &pc) in pivot_cols.iter().enumerate() {
                v[pc] = -m[k * cols + free];
            }
            HomogenSolution::NonTrivial(v)
        }
    }
}
pub fn cross_product_3d(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[cfg(test)]
mod tests;
