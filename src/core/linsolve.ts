/**
 * 精确有理数线性方程组求解：高斯-若尔当消元到最简行阶梯（RREF）。
 *
 * 三类结果：
 *  - unique：所有列都是主元列，每个未知量有唯一有理值；
 *  - multiple：存在自由列，主元变量表示为自由变量的仿射式（相容多解）；
 *  - inconsistent：出现 0 = 非零 行（不相容）。
 *
 * 全程 BigInt 分数，记录消元工作量与分数位长，供 64 节点基准报告使用。
 */
import { Rat, add, sub, mul, div, isZero, eq, bitLength } from './rational';

export interface RawExpr {
  /** 常数项 */
  c: Rat;
  /** 自由列下标 -> 系数 */
  k: Map<number, Rat>;
}

export interface ElimStats {
  nRows: number;
  nCols: number;
  rank: number;
  rowSwaps: number;
  pivotCount: number;
  /** 主元行归一化的单元格数 */
  normalizationCells: number;
  /** 行消元次数（某次某行某主元列非零即一次） */
  eliminations: number;
  /** 内层单元格更新数 */
  cellUpdates: number;
  /** 高层有理数运算次数（乘/加/减/除） */
  fractionOps: number;
  /** 消元后矩阵中分数的最大位长（分子/分母） */
  maxFractionBits: number;
  elapsedMs: number;
}

export interface InconsistentRow {
  row: number;
  rhs: Rat;
}

export interface LinSolveResult {
  status: 'unique' | 'multiple' | 'inconsistent';
  nRows: number;
  nCols: number;
  rank: number;
  pivotCols: number[];
  freeCols: number[];
  /** expr[col] = 该未知量关于自由列的仿射表达式 */
  expr: RawExpr[];
  inconsistentRows: InconsistentRow[];
  stats: ElimStats;
}

export function solveLinearSystem(A: Rat[][], b: Rat[]): LinSolveResult {
  const t0 = (globalThis as { performance?: { now: () => number } }).performance?.now?.() ?? Date.now();
  const nRows = A.length;
  const nCols = b.length === 0 ? (A[0]?.length ?? 0) : A[0]?.length ?? 0;
  if (b.length !== nRows) throw new Error(`线性方程组行数不一致: A=${nRows} b=${b.length}`);

  let fractionOps = 0;
  const opMul = (x: Rat, y: Rat): Rat => {
    fractionOps++;
    return mul(x, y);
  };
  const opSub = (x: Rat, y: Rat): Rat => {
    fractionOps++;
    return sub(x, y);
  };
  const opDiv = (x: Rat, y: Rat): Rat => {
    fractionOps++;
    return div(x, y);
  };

  // 增广矩阵（每行末尾为 rhs）。
  const M: Rat[][] = A.map((row, i) => [...row, b[i]]);
  let rowSwaps = 0;
  let normalizationCells = 0;
  let eliminations = 0;
  let cellUpdates = 0;

  const pivotCols: number[] = [];
  const pivotRowByCol = new Map<number, number>();
  let r = 0;

  for (let col = 0; col < nCols && r < nRows; col++) {
    let pivot = -1;
    for (let i = r; i < nRows; i++) {
      if (!isZero(M[i][col])) {
        pivot = i;
        break;
      }
    }
    if (pivot === -1) continue; // 自由列
    if (pivot !== r) {
      const tmp = M[pivot];
      M[pivot] = M[r];
      M[r] = tmp;
      rowSwaps++;
    }
    const piv = M[r][col];
    // 主元行归一化，使主元为 1。
    for (let j = col; j <= nCols; j++) {
      M[r][j] = opDiv(M[r][j], piv);
      normalizationCells++;
    }
    // 从所有其他行消去该列（Gauss-Jordan -> RREF）。
    for (let i = 0; i < nRows; i++) {
      if (i === r) continue;
      const factor = M[i][col];
      if (isZero(factor)) continue;
      eliminations++;
      for (let j = col; j <= nCols; j++) {
        const prod = opMul(factor, M[r][j]);
        M[i][j] = opSub(M[i][j], prod);
        cellUpdates++;
      }
    }
    pivotCols.push(col);
    pivotRowByCol.set(col, r);
    r++;
  }

  // 检查不相容行：系数全 0 而 rhs 非 0。
  const inconsistentRows: InconsistentRow[] = [];
  for (let i = 0; i < nRows; i++) {
    let allZero = true;
    for (let j = 0; j < nCols; j++) {
      if (!isZero(M[i][j])) {
        allZero = false;
        break;
      }
    }
    if (allZero && !isZero(M[i][nCols])) inconsistentRows.push({ row: i, rhs: M[i][nCols] });
  }

  const freeCols: number[] = [];
  for (let c = 0; c < nCols; c++) if (!pivotRowByCol.has(c)) freeCols.push(c);

  // 由 RREF 构造每个未知量的仿射表达式。
  const expr: RawExpr[] = [];
  for (let c = 0; c < nCols; c++) {
    const pr = pivotRowByCol.get(c);
    if (pr === undefined) {
      // 自由变量：x_c = 自身参数
      expr.push({ c: { n: 0n, d: 1n }, k: new Map([[c, { n: 1n, d: 1n }]]) });
    } else {
      const k = new Map<number, Rat>();
      for (const f of freeCols) {
        const coeff = M[pr][f];
        if (!isZero(coeff)) k.set(f, { n: -coeff.n, d: coeff.d });
      }
      expr.push({ c: M[pr][nCols], k });
    }
  }

  let maxBits = 0;
  for (const row of M) for (const cell of row) maxBits = Math.max(maxBits, bitLength(cell));

  const t1 = (globalThis as { performance?: { now: () => number } }).performance?.now?.() ?? Date.now();
  const status: LinSolveResult['status'] =
    inconsistentRows.length > 0 ? 'inconsistent' : freeCols.length === 0 ? 'unique' : 'multiple';

  return {
    status,
    nRows,
    nCols,
    rank: pivotCols.length,
    pivotCols,
    freeCols,
    expr,
    inconsistentRows,
    stats: {
      nRows,
      nCols,
      rank: pivotCols.length,
      rowSwaps,
      pivotCount: pivotCols.length,
      normalizationCells,
      eliminations,
      cellUpdates,
      fractionOps,
      maxFractionBits: maxBits,
      elapsedMs: Math.round((t1 - t0) * 1000) / 1000,
    },
  };
}

/** 把仿射表达式在给定自由列赋值下求值（赋值必须覆盖所需自由列）。 */
export function evalRawExpr(e: RawExpr, assignment: Map<number, Rat>): Rat {
  let acc = e.c;
  for (const [col, coeff] of e.k) {
    const v = assignment.get(col);
    if (!v) throw new Error(`缺少自由列 ${col} 的赋值，不能求具体数值`);
    acc = add(acc, mul(coeff, v));
  }
  return acc;
}

/** 自检：用 RREF 表达式回代原方程，返回最大残差是否严格为 0（分数精确）。 */
export function residualCheck(A: Rat[][], b: Rat[], x: Rat[]): Rat[] {
  return A.map((row, i) => {
    let s = { n: 0n, d: 1n } as Rat;
    for (let j = 0; j < row.length; j++) s = add(s, mul(row[j], x[j]));
    return sub(s, b[i]);
  });
}

// ---------- 精确有理数 LU 分解（部分主元）与多右端回代 ----------
//
// 灵敏度分析要在同一个工作点反复解 A z = r（前向法每个参数一次、
// 伴随法每个观测一次 Aᵀλ = c）。RREF 每次右端都整体重消，代价高；
// 这里对 A 做一次 PA=LU 分解，之后每个新右端只做前向/回向代入，
// 并显式统计新增右端、回代步与分数运算，供“真实计算量”核对。
// A 必须非奇异（基础解唯一），否则抛出错误——灵敏度不允许建立在
// 含自由项的解上。

export interface LUStats {
  /** 分解阶段分数运算次数 */
  factorOps: number;
  /** 分解阶段行交换次数 */
  rowSwaps: number;
  /** 已完成的回代（含转置回代）次数，每次对应一个真正求解的右端 */
  solves: number;
  /** 回代阶段累计分数运算次数 */
  backSubOps: number;
  /** 分解耗时（ms） */
  factorMs: number;
}

export interface LUFactorization {
  n: number;
  /** 合并存储的 L/IU：i>j 为 L[i][j]，i<=j 为 U[i][j]（L 对角恒为 1）。 */
  LU: Rat[][];
  /** 行置换：P A = L U，perm[i] 为原矩阵行号。 */
  perm: number[];
  stats: LUStats;
}

export function luFactorize(A: Rat[][]): LUFactorization {
  const t0 = (globalThis as { performance?: { now: () => number } }).performance?.now?.() ?? Date.now();
  const n = A.length;
  if (n === 0) throw new Error('LU 分解不支持 0 阶矩阵');
  if (A.some((row) => row.length !== n)) throw new Error('LU 分解要求方阵');
  const LU: Rat[][] = A.map((row) => [...row]);
  const perm = Array.from({ length: n }, (_, i) => i);
  let factorOps = 0;
  let rowSwaps = 0;
  const op = (x: Rat, y: Rat, kind: 'mul' | 'sub' | 'div'): Rat => {
    factorOps++;
    return kind === 'mul' ? mul(x, y) : kind === 'div' ? div(x, y) : sub(x, y);
  };

  for (let k = 0; k < n; k++) {
    // 部分主元：在第 k 列 k..n-1 行中选绝对值最大者（精确交叉相乘比较，避免主元膨胀）。
    let pivot = k;
    for (let i = k + 1; i < n; i++) {
      if (absRatGreater(LU[i][k], LU[pivot][k])) pivot = i;
    }
    if (isZero(LU[pivot][k])) throw new Error(`LU 分解在第 ${k} 步遇到零主元：矩阵奇异，基础解不唯一，不能计算灵敏度`);
    if (pivot !== k) {
      const tmp = LU[k];
      LU[k] = LU[pivot];
      LU[pivot] = tmp;
      const t = perm[k];
      perm[k] = perm[pivot];
      perm[pivot] = t;
      rowSwaps++;
    }
    const piv = LU[k][k];
    for (let i = k + 1; i < n; i++) {
      if (isZero(LU[i][k])) continue;
      LU[i][k] = op(LU[i][k], piv, 'div'); // L[i][k]
      const lik = LU[i][k];
      for (let j = k + 1; j < n; j++) {
        LU[i][j] = op(LU[i][j], op(lik, LU[k][j], 'mul'), 'sub');
      }
    }
  }
  const t1 = (globalThis as { performance?: { now: () => number } }).performance?.now?.() ?? Date.now();
  return {
    n,
    LU,
    perm,
    stats: {
      factorOps,
      rowSwaps,
      solves: 0,
      backSubOps: 0,
      factorMs: Math.round((t1 - t0) * 1000) / 1000,
    },
  };
}

/** |a| > |b| 的精确比较：分母恒正，交叉相乘即可。 */
function absRatGreater(a: Rat, b: Rat): boolean {
  const an = a.n < 0n ? -a.n : a.n;
  const bn = b.n < 0n ? -b.n : b.n;
  return an * b.d > bn * a.d;
}

/** 解 L y = b（L 为单位下三角，合并存储于 LU 下三角）。 */
function forwardSub(LU: Rat[][], b: Rat[], ops: { count: number }): Rat[] {
  const n = LU.length;
  const y: Rat[] = new Array(n);
  for (let i = 0; i < n; i++) {
    let s = b[i];
    for (let j = 0; j < i; j++) {
      ops.count++;
      s = sub(s, mul(LU[i][j], y[j]));
    }
    y[i] = s; // L 对角为 1，无需归一
  }
  return y;
}

/** 解 U x = y（U 为上三角，合并存储于 LU 上三角含对角）。 */
function backSub(LU: Rat[][], y: Rat[], ops: { count: number }): Rat[] {
  const n = LU.length;
  const x: Rat[] = new Array(n);
  for (let i = n - 1; i >= 0; i--) {
    let s = y[i];
    for (let j = i + 1; j < n; j++) {
      ops.count++;
      s = sub(s, mul(LU[i][j], x[j]));
    }
    ops.count++;
    x[i] = div(s, LU[i][i]);
  }
  return x;
}

/**
 * 解 A x = b（A 已做 PA=LU 分解）。b 不被修改；内部按置换 P 重排。
 * 每调用一次即一个“真正新增右端”的完整回代，计数写入因子统计。
 */
export function luSolve(lu: LUFactorization, b: Rat[]): Rat[] {
  if (b.length !== lu.n) throw new Error('luSolve 右端长度与矩阵阶数不一致');
  const ops = { count: 0 };
  const pb = lu.perm.map((i) => b[i]);
  const y = forwardSub(lu.LU, pb, ops);
  const x = backSub(lu.LU, y, ops);
  lu.stats.solves++;
  lu.stats.backSubOps += ops.count;
  return x;
}

/**
 * 解 Aᵀ λ = c（伴随法）。由 PA=LU 得 A = PᵀLU，故
 * Aᵀ = Uᵀ Lᵀ P，方程 Uᵀ Lᵀ (Pλ) = c：
 * 先对 Uᵀ（下三角）前向代入解 Uᵀz=c、再对 Lᵀ（单位上三角）回代解 Lᵀw=z，
 * 最后 λ = Pᵀw（按行置换还原）。
 * 每调用一次即一个伴随量 λ 的完整求解，单独计数。
 */
export function luSolveTranspose(lu: LUFactorization, c: Rat[]): Rat[] {
  if (c.length !== lu.n) throw new Error('luSolveTranspose 右端长度与矩阵阶数不一致');
  const ops = { count: 0 };
  const n = lu.n;
  const LU = lu.LU;

  // Uᵀ z = c：Uᵀ 是下三角，对角元为 U[i][i]（非 1，需归一）。
  const z: Rat[] = new Array(n);
  for (let i = 0; i < n; i++) {
    let s = c[i];
    for (let j = 0; j < i; j++) {
      ops.count++;
      s = sub(s, mul(LU[j][i], z[j])); // (Uᵀ)[i][j] = U[j][i]
    }
    ops.count++;
    z[i] = div(s, LU[i][i]);
  }
  // Lᵀ w = z：Lᵀ 是单位上三角。
  const w: Rat[] = new Array(n);
  for (let i = n - 1; i >= 0; i--) {
    let s = z[i];
    for (let j = i + 1; j < n; j++) {
      ops.count++;
      s = sub(s, mul(LU[j][i], w[j])); // (Lᵀ)[i][j] = L[j][i]
    }
    w[i] = s;
  }
  // λ = Pᵀ w：置换前第 perm[i] 行对应现在的第 i 行。
  const lambda: Rat[] = new Array(n);
  for (let i = 0; i < n; i++) lambda[lu.perm[i]] = w[i];

  lu.stats.solves++;
  lu.stats.backSubOps += ops.count;
  return lambda;
}

export { eq as ratEq };
