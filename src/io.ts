import fs from 'node:fs';
import path from 'node:path';
import { Complex } from 'complex.js';
import type { SimulationConfig } from './config.js';
import type { HelmholtzSolution } from './solver.js';
import type { WaveSplit } from './waves.js';

export function complexToJson(z: Complex): {
  re: number;
  im: number;
  abs: number;
  argRad: number;
} {
  return { re: z.re, im: z.im, abs: z.abs(), argRad: z.arg() };
}

export function ensureDir(dir: string): void {
  fs.mkdirSync(dir, { recursive: true });
}

export function writeFieldCsv(
  filePath: string,
  solution: HelmholtzSolution,
): void {
  const { grid, field } = solution;
  const lines: string[] = [
    'j,z_nm,region,re,im,abs,arg_rad',
  ];
  for (let j = 0; j <= grid.N; j++) {
    const e = field[j];
    const region = j <= grid.nWater ? 'water' : 'copper';
    lines.push(
      [
        j,
        grid.z[j].toFixed(6),
        region,
        e.re.toExponential(10),
        e.im.toExponential(10),
        e.abs().toExponential(10),
        e.arg().toExponential(10),
      ].join(','),
    );
  }
  fs.writeFileSync(filePath, lines.join('\n') + '\n', 'utf8');
}

export function writeWaterWavesCsv(
  filePath: string,
  split: WaveSplit,
): void {
  const lines: string[] = [
    'z_nm,inc_re,inc_im,inc_abs,ref_re,ref_im,ref_abs,total_re,total_im,total_abs',
  ];
  for (const point of split.profile) {
    const { incident: i, reflected: r, total: t } = point;
    lines.push(
      [
        point.z.toFixed(6),
        i.re.toExponential(10),
        i.im.toExponential(10),
        i.abs().toExponential(10),
        r.re.toExponential(10),
        r.im.toExponential(10),
        r.abs().toExponential(10),
        t.re.toExponential(10),
        t.im.toExponential(10),
        t.abs().toExponential(10),
      ].join(','),
    );
  }
  fs.writeFileSync(filePath, lines.join('\n') + '\n', 'utf8');
}

export function writeSummaryJson(
  filePath: string,
  data: unknown,
): void {
  fs.writeFileSync(filePath, JSON.stringify(data, null, 2) + '\n', 'utf8');
}

export function resolveOutDir(base = process.cwd()): string {
  return path.resolve(base, 'out');
}
