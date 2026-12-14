import { Complex } from 'complex.js';
import type { SimulationConfig } from './config.js';
import { solveTridiagonal } from './tridiagonal.js';

export interface Grid {
  /** Шаг по z, нм */
  h: number;
  /** Последний узел в воде; граница раздела вода/медь лежит между nWater и nWater+1 */
  nWater: number;
  /** Индекс правой границы (всего N+1 узлов: j = 0..N) */
  N: number;
  /** Координаты узлов z_j = j*h, нм */
  z: number[];
  /** Координата границы вода/медь, нм */
  zInterface: number;
  /** Фактическая толщина меди от границы раздела до правой границы, нм */
  copperThicknessActualNm: number;
}

export interface HelmholtzSystem {
  /** Комплексная трёхдиагональная матрица для внутренних узлов j = 1..N-1 */
  lower: Complex[];
  diag: Complex[];
  upper: Complex[];
  rhs: Complex[];
  /** Диэлектрическая проницаемость eps = n~^2 в каждом узле сетки */
  epsilon: Complex[];
  /** Волновое число в вакууме k0 = 2*pi/lambda, 1/нм */
  k0: number;
  /** Граничные значения */
  leftBoundary: Complex;
  rightBoundary: Complex;
}

export interface HelmholtzSolution {
  grid: Grid;
  system: HelmholtzSystem;
  /** Полное поле E(z_j), j = 0..N */
  field: Complex[];
  /** Максимальная невязка конечно-разностных уравнений во внутренних узлах */
  maxResidual: number;
}

/**
 * Построение сетки.
 *
 * Шаг выбирается так, чтобы граница вода/медь оказалась строго посередине
 * между узлами nWater и nWater+1:
 *   z_{nWater} = nWater*h < d_w < (nWater+1)*h = z_{nWater+1},
 *   d_w = (nWater + 0.5)*h.
 * Это позволяет задавать eps в каждом узле без усреднения на разрыве.
 */
export function buildGrid(config: SimulationConfig): Grid {
  const nominalH = config.gridStepNm;
  if (!(nominalH > 0)) throw new Error('gridStepNm must be positive');

  const nWater = Math.max(1, Math.round(config.waterThicknessNm / nominalH));
  const h = config.waterThicknessNm / (nWater + 0.5);
  const nCopper = Math.max(
    1,
    Math.round(config.copperThicknessNm / h),
  );
  const N = nWater + 1 + nCopper;

  const z = new Array<number>(N + 1);
  for (let j = 0; j <= N; j++) z[j] = j * h;

  const zInterface = config.waterThicknessNm;
  const copperThicknessActualNm = (N - nWater - 0.5) * h;

  return {
    h,
    nWater,
    N,
    z,
    zInterface,
    copperThicknessActualNm,
  };
}

/**
 * Формирование трёхдиагональной матрицы для уравнения Гельмгольца
 *
 *   d^2E/dz^2 + k0^2 * eps(z) * E = 0,   eps(z) = n~(z)^2.
 *
 * Аппроксимация второго порядка на равномерной сетке:
 *
 *   (E_{j-1} - 2 E_j + E_{j+1}) / h^2 + k0^2 eps_j E_j = 0.
 *
 * Неизвестные — внутренние узлы j = 1..N-1 (M = N-1 неизвестных).
 * Граничные условия E_0 = E_left, E_N = E_right переносятся в правую часть.
 */
export function buildHelmholtzSystem(
  config: SimulationConfig,
  grid: Grid,
  leftBoundary = new Complex(1, 0),
  rightBoundary = new Complex(0, 0),
): HelmholtzSystem {
  const k0 = (2 * Math.PI) / config.wavelengthNm;
  const k0Sq = k0 * k0;

  const nWater = new Complex(config.waterIndex, 0);
  const nCopper = new Complex(config.copperIndex.re, config.copperIndex.im);
  const epsWater = nWater.mul(nWater);
  const epsCopper = nCopper.mul(nCopper);

  const { h, N } = grid;
  const invH2 = 1 / (h * h);
  const offDiag = new Complex(invH2, 0);

  // eps в узлах: j <= nWater — вода, j >= nWater+1 — медь
  const epsilon = new Array<Complex>(N + 1);
  for (let j = 0; j <= N; j++) {
    epsilon[j] = j <= grid.nWater ? epsWater : epsCopper;
  }

  const M = N - 1; // число неизвестных
  const lower = new Array<Complex>(M);
  const diag = new Array<Complex>(M);
  const upper = new Array<Complex>(M);
  const rhs = new Array<Complex>(M);

  for (let i = 0; i < M; i++) {
    const j = i + 1;

    lower[i] = i > 0 ? offDiag : new Complex(0, 0);
    upper[i] = i < M - 1 ? offDiag : new Complex(0, 0);

    // b_j = -2/h^2 + k0^2 * eps_j
    diag[i] = new Complex(-2 * invH2, 0).add(epsilon[j].mul(k0Sq));

    // Правая часть: вклад граничных условий
    let d = new Complex(0, 0);
    if (j === 1) {
      d = d.sub(offDiag.mul(leftBoundary));
    }
    if (j === N - 1) {
      d = d.sub(offDiag.mul(rightBoundary));
    }
    rhs[i] = d;
  }

  return {
    lower,
    diag,
    upper,
    rhs,
    epsilon,
    k0,
    leftBoundary,
    rightBoundary,
  };
}

/**
 * Решение краевой задачи для уравнения Гельмгольца методом прогонки.
 */
export function solveHelmholtz(
  config: SimulationConfig,
  options?: {
    leftBoundary?: Complex;
    rightBoundary?: Complex;
  },
): HelmholtzSolution {
  const grid = buildGrid(config);
  const leftBoundary = options?.leftBoundary ?? new Complex(1, 0);
  const rightBoundary = options?.rightBoundary ?? new Complex(0, 0);
  const system = buildHelmholtzSystem(config, grid, leftBoundary, rightBoundary);

  const x = solveTridiagonal(system.lower, system.diag, system.upper, system.rhs);

  const field = new Array<Complex>(grid.N + 1);
  field[0] = leftBoundary;
  for (let j = 1; j < grid.N; j++) field[j] = x[j - 1];
  field[grid.N] = rightBoundary;

  // Контроль невязки конечно-разностной схемы
  const invH2 = 1 / (grid.h * grid.h);
  let maxResidual = 0;
  for (let j = 1; j < grid.N; j++) {
    const approx = field[j - 1]
      .sub(field[j].mul(2))
      .add(field[j + 1])
      .mul(invH2)
      .add(field[j].mul(system.epsilon[j]).mul(system.k0 * system.k0));
    maxResidual = Math.max(maxResidual, approx.abs());
  }

  return { grid, system, field, maxResidual };
}
