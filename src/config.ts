/**
 * Параметры задачи.
 *
 * Геометрия (нормальное падение, ось z направлена вглубь мишени):
 *
 *   z = 0            z = d_w                 z = d_w + d_Cu
 *   |---- вода ------|--------- медь ---------|
 *   E(0) = 1         d_w = 3000 нм           E(L) = 0
 *   n_w = 1.324      n_Cu = n + i*k
 */
export interface SimulationConfig {
  /** Длина волны излучения в вакууме, нм */
  wavelengthNm: number;
  /** Интенсивность лазера, Вт/см^2 (для справки/вывода) */
  intensityWPerCm2: number;
  /** Толщина слоя воды, нм */
  waterThicknessNm: number;
  /** Показатель преломления воды (действительный) */
  waterIndex: number;
  /** Комплексный показатель преломления меди n + i*k на 1064 нм */
  copperIndex: { re: number; im: number };
  /** Толщина медного слоя, нм (достаточно много глубин скин-слоя) */
  copperThicknessNm: number;
  /** Желаемый шаг сетки по z, нм */
  gridStepNm: number;
}

export const defaultConfig: SimulationConfig = {
  wavelengthNm: 1064,
  intensityWPerCm2: 12e9, // 12 ГВт/см^2 = 1.2e10 Вт/см^2
  waterThicknessNm: 3000,
  waterIndex: 1.324,
  // Табличные данные для Cu на 1064 нм (Palik / Johnson-Christy),
  // при необходимости уточняются под конкретный источник.
  copperIndex: { re: 0.3, im: 7.0 },
  copperThicknessNm: 300,
  gridStepNm: 0.5,
};
