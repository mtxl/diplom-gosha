import { Complex } from 'complex.js';
import type { SimulationConfig } from './config.js';
import type { HelmholtzSolution } from './solver.js';

export interface WaterWavePoint {
  z: number;
  incident: Complex;
  reflected: Complex;
  total: Complex;
}

export interface WaveSplit {
  /** Волновое число в воде k_w = k0 * n_w (действительное), 1/нм */
  kW: number;
  /** Производная dE/dz на левой границе z = 0 */
  derivativeAtLeft: Complex;
  /** Падающая волна на z = 0: E_inc(0) */
  incidentAtLeft: Complex;
  /** Отражённая волна на z = 0: E_ref(0) */
  reflectedAtLeft: Complex;
  /** Коэффициент отражения на границе вода/медь */
  reflectionCoefficient: Complex;
  /** Энергетический коэффициент отражения R = |r|^2 */
  reflectance: number;
  /** Макс. ошибка восстановления E = E_inc + E_ref в узлах воды */
  reconstructionError: number;
  /** Профили падающей/отражённой/полной волн в воде */
  profile: WaterWavePoint[];
}

/** exp(i * phase) для действительного phase */
function expI(phase: number): Complex {
  return new Complex(0, phase).exp();
}

/**
 * Производная dE/dz в узле 0 по первым точкам сетки.
 * Формула 4-го порядка точности (O(h^4)), при малом числе узлов — 2-го порядка.
 */
export function derivativeAtLeft(field: Complex[], h: number, nWater: number): Complex {
  if (nWater >= 4) {
    // (-25 f0 + 48 f1 - 36 f2 + 16 f3 - 3 f4) / (12 h)
    const sum = field[0]
      .mul(-25)
      .add(field[1].mul(48))
      .sub(field[2].mul(36))
      .add(field[3].mul(16))
      .sub(field[4].mul(3));
    return sum.div(12 * h);
  }
  if (nWater >= 2) {
    // (-3 f0 + 4 f1 - f2) / (2 h)
    const sum = field[0].mul(-3).add(field[1].mul(4)).sub(field[2]);
    return sum.div(2 * h);
  }
  return field[1].sub(field[0]).div(h);
}

/**
 * Разделение численного решения в слое воды на падающую и отражённую волны.
 *
 * В воде (n_w действительно, e^{-i*omega*t}):
 *   E(z) = E_inc * exp(i*k_w*z) + E_ref * exp(-i*k_w*z),
 *   E'(z) = i*k_w*E_inc*exp(i*k_w*z) - i*k_w*E_ref*exp(-i*k_w*z).
 *
 * При z = 0:
 *   E_inc(0) = (E(0) + E'(0)/(i*k_w)) / 2,
 *   E_ref(0) = (E(0) - E'(0)/(i*k_w)) / 2.
 *
 * Коэффициент отражения приводится к границе вода/медь z = d_w:
 *   r = [E_ref(0)*exp(-i*k_w*d_w)] / [E_inc(0)*exp(i*k_w*d_w)].
 */
export function decomposeWaterWaves(
  solution: HelmholtzSolution,
  config: SimulationConfig,
): WaveSplit {
  const { grid, field, system } = solution;
  const k0 = system.k0;
  const kW = k0 * config.waterIndex;
  const h = grid.h;
  const nWater = grid.nWater;

  const derivative = derivativeAtLeft(field, h, nWater);
  const iKW = new Complex(0, kW);
  const ratio = derivative.div(iKW); // E_inc - E_ref при z = 0

  const E0 = field[0];
  const incidentAtLeft = E0.add(ratio).div(2);
  const reflectedAtLeft = E0.sub(ratio).div(2);

  // Профили в воде и контроль восстановления
  const profile: WaterWavePoint[] = [];
  let reconstructionError = 0;
  for (let j = 0; j <= nWater; j++) {
    const z = grid.z[j];
    const incident = incidentAtLeft.mul(expI(kW * z));
    const reflected = reflectedAtLeft.mul(expI(-kW * z));
    const total = incident.add(reflected);
    reconstructionError = Math.max(
      reconstructionError,
      total.sub(field[j]).abs(),
    );
    profile.push({ z, incident, reflected, total });
  }

  // Коэффициент отражения на границе z = d_w
  const dW = grid.zInterface;
  const incAtInterface = incidentAtLeft.mul(expI(kW * dW));
  const refAtInterface = reflectedAtLeft.mul(expI(-kW * dW));
  const reflectionCoefficient = refAtInterface.div(incAtInterface);
  const reflectance = Math.pow(reflectionCoefficient.abs(), 2);

  return {
    kW,
    derivativeAtLeft: derivative,
    incidentAtLeft,
    reflectedAtLeft,
    reflectionCoefficient,
    reflectance,
    reconstructionError,
    profile,
  };
}

/**
 * Аналитический коэффициент отражения от плоской границы вода/медь
 * (нормальное падение, полубесконечная медь):
 *   r = (n_w - n_Cu) / (n_w + n_Cu).
 */
export function analyticWaterCopperReflection(
  config: SimulationConfig,
): { coefficient: Complex; reflectance: number } {
  const n1 = new Complex(config.waterIndex, 0);
  const n2 = new Complex(config.copperIndex.re, config.copperIndex.im);
  const coefficient = n1.sub(n2).div(n1.add(n2));
  return {
    coefficient,
    reflectance: Math.pow(coefficient.abs(), 2),
  };
}
