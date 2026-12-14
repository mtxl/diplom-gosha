/**
 * Подготовка данных из out/*.csv для графиков pgfplots в презентации.
 * Запуск: npm run plots
 */
import fs from 'node:fs';
import path from 'node:path';

interface FieldRow {
  j: number;
  z: number;
  region: string;
  re: number;
  im: number;
  abs: number;
}

interface WaveRow {
  z: number;
  incAbs: number;
  refAbs: number;
  totalAbs: number;
  totalRe: number;
}

function readField(filePath: string): FieldRow[] {
  const lines = fs.readFileSync(filePath, 'utf8').trim().split('\n');
  lines.shift(); // header
  return lines.map((line) => {
    const p = line.split(',');
    return {
      j: Number(p[0]),
      z: Number(p[1]),
      region: p[2],
      re: Number(p[3]),
      im: Number(p[4]),
      abs: Number(p[5]),
    };
  });
}

function readWaves(filePath: string): WaveRow[] {
  const lines = fs.readFileSync(filePath, 'utf8').trim().split('\n');
  lines.shift();
  return lines.map((line) => {
    const p = line.split(',');
    return {
      z: Number(p[0]),
      incAbs: Number(p[3]),
      refAbs: Number(p[6]),
      totalAbs: Number(p[9]),
      totalRe: Number(p[7]),
    };
  });
}

function writeDat(filePath: string, header: string, rows: string[]): void {
  fs.writeFileSync(filePath, [header, ...rows].join('\n') + '\n', 'utf8');
}

function main(): void {
  const root = process.cwd();
  const outDir = path.join(root, 'out');
  const dataDir = path.join(root, 'presentation', 'data');
  fs.mkdirSync(dataDir, { recursive: true });

  const field = readField(path.join(outDir, 'field.csv'));
  const waves = readWaves(path.join(outDir, 'waves_water.csv'));

  // Поле в воде: каждый 4-й узел (~2 нм), 0..3000 нм
  const waterRows: string[] = [];
  for (let i = 0; i < field.length; i += 4) {
    const r = field[i];
    if (r.region !== 'water') break;
    waterRows.push(
      `${r.z.toFixed(3)} ${r.re.toExponential(8)} ${r.abs.toExponential(8)}`,
    );
  }
  writeDat(
    path.join(dataDir, 'field_water.dat'),
    'z_nm re_E abs_E',
    waterRows,
  );

  // Поле в меди: глубина от границы раздела 0..120 нм, каждый узел
  const metalRows: string[] = [];
  const z0 = 3000;
  for (const r of field) {
    if (r.region !== 'copper') continue;
    const depth = r.z - z0;
    if (depth > 120) break;
    // Узел nWater+1 лежит уже в меди на глубине ~0.25 нм;
    // для графика добавляем точку depth=0 с интерполированным полем на границе.
    metalRows.push(
      `${depth.toFixed(3)} ${r.re.toExponential(8)} ${r.abs.toExponential(8)}`,
    );
  }
  // Поле на самой границе (среднее между последним узлом воды и первым меди)
  const lastWater = field.filter((r) => r.region === 'water').at(-1)!;
  const firstCopper = field.find((r) => r.region === 'copper')!;
  const boundaryRe = (lastWater.re + firstCopper.re) / 2;
  const boundaryAbs = Math.hypot(boundaryRe, (lastWater.im + firstCopper.im) / 2);
  metalRows.unshift(
    `0.000 ${boundaryRe.toExponential(8)} ${boundaryAbs.toExponential(8)}`,
  );
  writeDat(
    path.join(dataDir, 'field_metal.dat'),
    'depth_nm re_E abs_E',
    metalRows,
  );

  // Волны в воде: каждый 6-й узел (~3 нм)
  const waveRows: string[] = [];
  for (let i = 0; i < waves.length; i += 6) {
    const r = waves[i];
    waveRows.push(
      `${r.z.toFixed(3)} ${r.incAbs.toExponential(8)} ${r.refAbs.toExponential(8)} ${r.totalAbs.toExponential(8)} ${r.totalRe.toExponential(8)}`,
    );
  }
  writeDat(
    path.join(dataDir, 'waves_water.dat'),
    'z_nm inc_abs ref_abs total_abs total_re',
    waveRows,
  );

  console.log(`Данные для графиков записаны в ${dataDir}`);
}

main();
