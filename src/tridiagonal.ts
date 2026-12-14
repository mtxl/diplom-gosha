import { Complex } from 'complex.js';

/**
 * Решение системы A*x = d с комплексной трёхдиагональной матрицей
 * методом прогонки (алгоритм Томаса).
 *
 * lower[i] = A[i][i-1] (lower[0] не используется),
 * diag[i]  = A[i][i],
 * upper[i] = A[i][i+1] (upper[n-1] не используется),
 * rhs[i]   = d[i].
 *
 * Все операции выполняются в комплексной арифметике (complex.js).
 */
export function solveTridiagonal(
  lower: Complex[],
  diag: Complex[],
  upper: Complex[],
  rhs: Complex[],
): Complex[] {
  const n = diag.length;
  if (n === 0) return [];
  if (lower.length !== n || upper.length !== n || rhs.length !== n) {
    throw new Error('solveTridiagonal: arrays must have equal length');
  }

  const cPrime = new Array<Complex>(n);
  const dPrime = new Array<Complex>(n);

  if (diag[0].abs() === 0) {
    throw new Error('solveTridiagonal: zero diagonal element at index 0');
  }

  // Прямой ход
  cPrime[0] = n > 1 ? upper[0].div(diag[0]) : new Complex(0, 0);
  dPrime[0] = rhs[0].div(diag[0]);

  for (let i = 1; i < n; i++) {
    const denom = diag[i].sub(lower[i].mul(cPrime[i - 1]));
    if (denom.abs() === 0) {
      throw new Error(`solveTridiagonal: zero pivot at index ${i}`);
    }
    cPrime[i] = i < n - 1 ? upper[i].div(denom) : new Complex(0, 0);
    dPrime[i] = rhs[i].sub(lower[i].mul(dPrime[i - 1])).div(denom);
  }

  // Обратный ход
  const x = new Array<Complex>(n);
  x[n - 1] = dPrime[n - 1];
  for (let i = n - 2; i >= 0; i--) {
    x[i] = dPrime[i].sub(cPrime[i].mul(x[i + 1]));
  }

  return x;
}
