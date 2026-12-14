import assert from 'node:assert/strict';
import { Complex } from 'complex.js';
import { defaultConfig } from './config.js';
import { solveTridiagonal } from './tridiagonal.js';
import { solveHelmholtz } from './solver.js';
import {
  analyticWaterCopperReflection,
  decomposeWaterWaves,
} from './waves.js';

/** Плотное решение СЛАУ методом Гаусса (только для проверки прогонки). */
function solveDense(A: Complex[][], b: Complex[]): Complex[] {
  const n = b.length;
  const M: Complex[][] = A.map((row, i) => [...row, b[i]]);

  for (let k = 0; k < n; k++) {
    let pivot = k;
    for (let i = k + 1; i < n; i++) {
      if (M[i][k].abs() > M[pivot][k].abs()) pivot = i;
    }
    if (pivot !== k) {
      const tmp = M[k];
      M[k] = M[pivot];
      M[pivot] = tmp;
    }
    assert.ok(M[k][k].abs() > 0, 'singular dense matrix');
    for (let i = k + 1; i < n; i++) {
      const factor = M[i][k].div(M[k][k]);
      for (let j = k; j <= n; j++) {
        M[i][j] = M[i][j].sub(factor.mul(M[k][j]));
      }
    }
  }

  const x = new Array<Complex>(n);
  for (let i = n - 1; i >= 0; i--) {
    let sum = M[i][n];
    for (let j = i + 1; j < n; j++) {
      sum = sum.sub(M[i][j].mul(x[j]));
    }
    x[i] = sum.div(M[i][i]);
  }
  return x;
}

function testThomas(): void {
  // Детерминированный генератор случайных чисел
  let seed = 123456789;
  const rnd = (): number => {
    seed = (1103515245 * seed + 12345) & 0x7fffffff;
    return seed / 0x7fffffff;
  };
  const c = (): Complex => new Complex(rnd() * 2 - 1, rnd() * 2 - 1);

  for (const n of [1, 2, 5, 12]) {
    const lower = Array.from({ length: n }, (_, i) =>
      i === 0 ? new Complex(0, 0) : c(),
    );
    const diag = Array.from({ length: n }, () => {
      // Диагональное преобладание для устойчивости
      const off = new Complex(rnd(), rnd());
      return off.mul(10);
    });
    const upper = Array.from({ length: n }, (_, i) =>
      i === n - 1 ? new Complex(0, 0) : c(),
    );
    const rhs = Array.from({ length: n }, () => c());

    const A: Complex[][] = Array.from({ length: n }, (_, i) => {
      const row = Array.from({ length: n }, () => new Complex(0, 0));
      row[i] = diag[i];
      if (i > 0) row[i - 1] = lower[i];
      if (i < n - 1) row[i + 1] = upper[i];
      return row;
    });

    const xThomas = solveTridiagonal(lower, diag, upper, rhs);
    const xDense = solveDense(A, rhs);
    let maxErr = 0;
    for (let i = 0; i < n; i++) {
      maxErr = Math.max(maxErr, xThomas[i].sub(xDense[i]).abs());
    }
    assert.ok(maxErr < 1e-11, `Thomas vs dense error ${maxErr} for n=${n}`);
  }
  console.log('OK: метод прогонки совпадает с плотным решением');
}

function testHelmholtz(): void {
  const config = defaultConfig;
  const solution = solveHelmholtz(config);
  const { grid, field, system } = solution;
  const split = decomposeWaterWaves(solution, config);
  const analytic = analyticWaterCopperReflection(config);

  // Граничные условия
  assert.ok(field[0].sub(new Complex(1, 0)).abs() < 1e-14, 'E(0) must be 1');
  assert.ok(field[grid.N].abs() < 1e-14, 'E(L) must be 0');

  // Невязка схемы
  assert.ok(solution.maxResidual < 1e-9, `residual too large: ${solution.maxResidual}`);

  // Восстановление поля по падающей и отражённой волнам.
  // Остаток ~1e-5 обусловлен дисперсией конечно-разностной схемы O(h^2)
  // (численное k_w немного отличается от непрерывного k0*n_w).
  assert.ok(
    split.reconstructionError < 1e-4,
    `wave reconstruction error too large: ${split.reconstructionError}`,
  );

  // Сравнение с аналитическим коэффициентом отражения
  const reflErr =
    Math.abs(split.reflectance - analytic.reflectance) / analytic.reflectance;
  assert.ok(
    reflErr < 1e-4,
    `reflectance mismatch: numeric=${split.reflectance}, analytic=${analytic.reflectance}`,
  );

  // Сравнение поля в меди с аналитической затухающей волной
  const kW = split.kW;
  const expI = (phase: number): Complex => new Complex(0, phase).exp();
  const incInterface = split.incidentAtLeft.mul(expI(kW * grid.zInterface));
  const refInterface = split.reflectedAtLeft.mul(expI(-kW * grid.zInterface));
  const transmitted = incInterface.add(refInterface);
  const kCu = new Complex(0, system.k0).mul(
    new Complex(config.copperIndex.re, config.copperIndex.im),
  );

  let maxMetalRelErr = 0;
  for (const depth of [10, 20, 40, 80]) {
    const j = grid.nWater + 1 + Math.round(depth / grid.h);
    const dz = grid.z[j] - grid.zInterface;
    const analyticField = transmitted.mul(kCu.mul(dz).exp());
    const err = analyticField.sub(field[j]).abs() / analyticField.abs();
    maxMetalRelErr = Math.max(maxMetalRelErr, err);
  }
  assert.ok(
    maxMetalRelErr < 1e-3,
    `metal field mismatch vs analytic: ${maxMetalRelErr}`,
  );

  console.log('OK: граничные условия, невязка, разделение волн, R и поле в меди');
  console.log(`    R = ${split.reflectance.toFixed(8)} (аналит. ${analytic.reflectance.toFixed(8)})`);
  console.log(`    ошибка поля в меди = ${maxMetalRelErr.toExponential(2)}`);
}

function testGridConvergence(): void {
  const coarse = { ...defaultConfig, gridStepNm: 2 };
  const fine = { ...defaultConfig, gridStepNm: 1 };
  const s1 = decomposeWaterWaves(solveHelmholtz(coarse), coarse);
  const s2 = decomposeWaterWaves(solveHelmholtz(fine), fine);
  const diff = Math.abs(s1.reflectance - s2.reflectance);
  assert.ok(diff < 1e-4, `grid convergence diff too large: ${diff}`);
  console.log(`OK: сходимость по сетке (|R_2нм - R_1нм| = ${diff.toExponential(2)})`);
}

testThomas();
testHelmholtz();
testGridConvergence();
console.log('Все проверки пройдены.');
