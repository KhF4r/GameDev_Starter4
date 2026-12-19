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
    pub fn multiply(&self, _rhs: &Matrix) -> Option<Matrix> {
        todo!("Periksa dimensi dan hitung hasil perkalian matriks.")
    }
    pub fn transpose(&self) -> Matrix {
        todo!("Tukarkan baris dengan kolom.")
    }
    pub fn det_obe(&self) -> Option<f64> {
        todo!("Gunakan OBE dan perhitungkan pertukaran baris.")
    }
    pub fn inverse_gauss_jordan(&self) -> Option<Matrix> {
        todo!("Gunakan eliminasi Gauss-Jordan. Periksa singularitas.")
    }
    pub fn rank_and_nullity(&self) -> (usize, usize) {
        let (_, _, pivots) = rref_system(self, None);
        let rank = pivots.len();
        (rank, self.cols - rank)
    }
}

// Bantuan internal untuk menghindari duplikasi logika pivoting, pertukaran baris, dan reduksi RREF.
fn find_pivot_row(m: &Matrix, start_row: usize, col: usize) -> (usize, f64) {
    let mut best_row = start_row;
    let mut max_abs = m.get(start_row, col).abs();
    for r in (start_row + 1)..m.rows {
        let val = m.get(r, col).abs();
        if val > max_abs {
            max_abs = val;
            best_row = r;
        }
    }
    (best_row, max_abs)
}

fn swap_rows(m: &mut Matrix, r1: usize, r2: usize, start_col: usize) {
    for c in start_col..m.cols {
        let tmp = m.get(r1, c);
        m.set(r1, c, m.get(r2, c));
        m.set(r2, c, tmp);
    }
}

// rref_system mengembalikan (rref_matrix, rank, pivot_columns)
fn rref_system(a: &Matrix, b: Option<&[f64]>) -> (Matrix, Vec<f64>, Vec<usize>) {
    let mut m = a.clone();
    let mut rhs = match b {
        Some(slice) => {
            assert_eq!(slice.len(), a.rows);
            slice.to_vec()
        }
        None => Vec::new(),
    };
    let has_rhs = b.is_some();
    let mut pivots = Vec::new();
    let mut pivot_row = 0;

    for col in 0..a.cols {
        if pivot_row >= a.rows {
            break;
        }
        let (best_row, max_abs) = find_pivot_row(&m, pivot_row, col);
        if max_abs <= EPS {
            continue;
        }
        if best_row != pivot_row {
            swap_rows(&mut m, pivot_row, best_row, col);
            if has_rhs {
                rhs.swap(pivot_row, best_row);
            }
        }
        let pivot = m.get(pivot_row, col);
        for c in col..a.cols {
            m.set(pivot_row, c, m.get(pivot_row, c) / pivot);
        }
        m.set(pivot_row, col, 1.0);
        if has_rhs {
            rhs[pivot_row] /= pivot;
        }

        for r in 0..a.rows {
            if r == pivot_row {
                continue;
            }
            let factor = m.get(r, col);
            if factor.abs() > 0.0 {
                for c in col..a.cols {
                    m.set(r, c, m.get(r, c) - factor * m.get(pivot_row, c));
                }
                m.set(r, col, 0.0);
                if has_rhs {
                    rhs[r] -= factor * rhs[pivot_row];
                }
            }
        }
        pivots.push(col);
        pivot_row += 1;
    }

    (m, rhs, pivots)
}

pub fn solve_spl_non_homogen(_a: &Matrix, _b: &[f64]) -> NonHomogenSolution {
    let (_, rhs, pivots) = rref_system(a, Some(b));
    let rank = pivots.len();
    if rhs[rank..].iter().any(|&val| val.abs() > EPS) {
        return NonHomogenSolution::Inconsistent;
    }
    if rank == a.cols {
        NonHomogenSolution::Unique(rhs[..rank].to_vec())
    } else {
        NonHomogenSolution::Infinite
    }
}
pub fn solve_spl_homogen(_a: &Matrix) -> HomogenSolution {
    let (rref, _, pivots) = rref_system(a, None);
    let rank = pivots.len();
    if rank == a.cols {
        return HomogenSolution::TrivialOnly;
    }
    let free_col = (0..a.cols)
        .find(|c| !pivots.contains(c))
        .expect("rank < cols guarantees at least one free column");
    let mut v = vec![0.0; a.cols];
    v[free_col] = 1.0;
    for (row_idx, &p_col) in pivots.iter().enumerate() {
        v[p_col] = -rref.get(row_idx, free_col);
    }
    HomogenSolution::NonTrivial(v)
}
pub fn cross_product_3d(_a: [f64; 3], _b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[cfg(test)]
mod tests;
