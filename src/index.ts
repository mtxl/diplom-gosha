import path from 'node:path';
import { Complex } from 'complex.js';
import { defaultConfig } from './config.js';
import { solveHelmholtz } from './solver.js';
import {
  analyticWaterCopperReflection,
  decomposeWaterWaves,
} from './waves.js';
import {
  complexToJson,
  ensureDir,
  resolveOutDir,
  writeFieldCsv,
  writeSummaryJson,
  writeWaterWavesCsv,
} from './io.js';

function fmtComplex(z: Complex): string {
  const sign = z.im >= 0 ? '+' : '-';
  return `${z.re.toFixed(6)} ${sign} ${Math.abs(z.im).toFixed(6)}i`;
}

function main(): void {
  const config = defaultConfig;
  const solution = solveHelmholtz(config);
  const split = decomposeWaterWaves(solution, config);
  const analytic = analyticWaterCopperReflection(config);

  const { grid, system } = solution;
  const k0 = system.k0;

  // Оценка глубины скин-слоя по оптическим константам меди
  const kappa = config.copperIndex.im;
  const skinDepthAmplitudeNm = config.wavelengthNm / (2 * Math.PI * kappa);
  const skinDepthIntensityNm = config.wavelengthNm / (4 * Math.PI * kappa);

  // Численная оценка длины затухания амплитуды в меди по двум узлам
  const j1 = grid.nWater + 1 + Math.round(20 / grid.h);
  const j2 = grid.nWater + 1 + Math.round(60 / grid.h);
  const decayFromField =
    Math.log(solution.field[j1].abs() / solution.field[j2].abs()) /
    (grid.z[j2] - grid.z[j1]);

  const reflectanceRelError =
    Math.abs(split.reflectance - analytic.reflectance) /
    analytic.reflectance;

  const outDir = resolveOutDir();
  ensureDir(outDir);
  const fieldCsv = path.join(outDir, 'field.csv');
  const wavesCsv = path.join(outDir, 'waves_water.csv');
  const summaryJson = path.join(outDir, 'summary.json');
  writeFieldCsv(fieldCsv, solution);
  writeWaterWavesCsv(wavesCsv, split);

  const summary = {
    config,
    grid: {
      hNm: grid.h,
      nWater: grid.nWater,
      N: grid.N,
      zInterfaceNm: grid.zInterface,
      copperThicknessActualNm: grid.copperThicknessActualNm,
    },
    physics: {
      k0PerNm: k0,
      kWPerNm: split.kW,
      skinDepthAmplitudeNm,
      skinDepthIntensityNm,
      numericAmplitudeDecayLengthNm: 1 / decayFromField,
    },
    numerical: {
      maxResidual: solution.maxResidual,
      reconstructionError: split.reconstructionError,
    },
    waves: {
      incidentAtLeft: complexToJson(split.incidentAtLeft),
      reflectedAtLeft: complexToJson(split.reflectedAtLeft),
      reflectionCoefficient: complexToJson(split.reflectionCoefficient),
      reflectance: split.reflectance,
      analyticReflectionCoefficient: complexToJson(analytic.coefficient),
      analyticReflectance: analytic.reflectance,
      reflectanceRelativeError: reflectanceRelError,
      absorptance: 1 - split.reflectance,
    },
  };
  writeSummaryJson(summaryJson, summary);

  console.log('=== Гельмгольц: вода 3000 нм + медь ===');
  console.log(
    `lambda = ${config.wavelengthNm} нм, n_w = ${config.waterIndex}, ` +
      `n_Cu = ${config.copperIndex.re} + ${config.copperIndex.im}i`,
  );
  console.log(
    `сетка: h = ${grid.h.toFixed(5)} нм, узлов = ${grid.N + 1}, ` +
      `интерфейс z = ${grid.zInterface} нм, меди ${grid.copperThicknessActualNm.toFixed(3)} нм`,
  );
  console.log(`k0 = ${k0.toExponential(6)} 1/нм, kW = ${split.kW.toExponential(6)} 1/нм`);
  console.log(`макс. невязка ОДУ: ${solution.maxResidual.toExponential(3)}`);
  console.log(`ошибка восстановления E = E_inc + E_ref (вода): ${split.reconstructionError.toExponential(3)}`);
  console.log('');
  console.log(`E_inc(0) = ${fmtComplex(split.incidentAtLeft)} (|E| = ${split.incidentAtLeft.abs().toFixed(6)})`);
  console.log(`E_ref(0) = ${fmtComplex(split.reflectedAtLeft)} (|E| = ${split.reflectedAtLeft.abs().toFixed(6)})`);
  console.log(`r(вода/медь) = ${fmtComplex(split.reflectionCoefficient)}`);
  console.log(`R числ. = ${split.reflectance.toFixed(6)}, R анал. = ${analytic.reflectance.toFixed(6)}, отн. ошибка = ${reflectanceRelError.toExponential(3)}`);
  console.log(`A = 1 - R = ${(1 - split.reflectance).toFixed(6)}`);
  console.log('');
  console.log(`скин-слой (амплитуда E): ${skinDepthAmplitudeNm.toFixed(3)} нм`);
  console.log(`скин-слой (интенсивность): ${skinDepthIntensityNm.toFixed(3)} нм`);
  console.log(`числ. длина затухания |E| в меди: ${(1 / decayFromField).toFixed(3)} нм`);
  console.log('');
  console.log(`Записано: ${fieldCsv}`);
  console.log(`          ${wavesCsv}`);
  console.log(`          ${summaryJson}`);
}

main();
