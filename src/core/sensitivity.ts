/**
 * 直流灵敏度检查器（精确有理数）。
 *
 * 出发点：在“基础网表有唯一精确解”的工作点上，把联合 MNA 方程写成
 *
 *     A(R)·x = b(R)
 *
 * 其中 R 为各正电阻参数。对任一电阻 R_k 求偏导：
 *
 *     A·(∂x/∂R_k) = ∂b/∂R_k − (∂A/∂R_k)·x                （参数导数状态）
 *
 * 测量 y = c(R)ᵀx + const（节点电位或元件同向电流）时：
 *
 *     ∂y/∂R_k = cᵀ·(∂x/∂R_k) + (∂c/∂R_k)ᵀx + ∂const/∂R_k
 *
 * 电阻支路电流 i = (1/R)(Vp−Vq) 的 c 本身含 1/R，因此被测电阻电流对
 * 自身 R 的偏导必须显式加上 (∂c/∂R)ᵀx = −(Vp−Vq)/R²；漏掉这一项就会
 * 丢掉“自身分母变化”。本元件集里 b(R) 与 R 无关（∂b/∂R=0），该项仍
 * 显式列出并恒为 0，不偷偷省略。
 *
 * 两个求解方向（开发者按观测/参数规模选型，本模块两路都实现并可互相
 * 做精确相等复核）：
 *  - 前向法：逐参数解一次 A·dx_k = −(∂A/∂R_k)x，适合“少电阻 × 多观测”；
 *  - 伴随法：逐观测解一次 Aᵀλ = c，再汇集 λᵀ·(∂A/∂R_k)x，
 *    适合“多电阻 × 少观测”。
 *
 * 全程 BigInt 分数：正式导数只从方程得到；中心差分仅作趋势交叉检查。
 * 删元件/短接属于换拓扑，不在本检查器范围内——扰动只改 R 的数值并另开
 * 一次完整求解，绝不修改原草稿的电阻值。
 */
import {
  Rat, R0, R1, rat, add, sub, mul, div, neg, isZero, eq, cmp, abs, fracString,
} from './rational';
import { luFactorize, luSolve, luSolveTranspose, LUFactorization } from './linsolve';
import { assembleMna, solveNetlist, SolveReport, MnaSystem } from './solver';
import { buildNetlist, Netlist, NetBranch } from './netlist';
import type { CircuitDraft } from './types';

// ---------- 观测定义 ----------

export type ObservationKind = 'node-voltage' | 'branch-current';

export interface Observation {
  id: string;
  kind: ObservationKind;
  label: string;
  /** V（节点电位）或 A（元件 p→q 同向电流）。 */
  unit: 'V' | 'A';
  nodeId?: string;
  branchId?: string;
}

export function nodeObservation(netlist: Netlist, nodeId: string): Observation {
  const node = netlist.nodeById.get(nodeId);
  if (!node) throw new Error(`观测节点 ${nodeId} 不在网表中`);
  return {
    id: `node:${nodeId}`,
    kind: 'node-voltage',
    label: `${node.label}（${nodeId}）电位`,
    unit: 'V',
    nodeId,
  };
}

export function branchObservation(netlist: Netlist, branchId: string): Observation {
  const br = netlist.branches.find((b) => b.id === branchId);
  if (!br) throw new Error(`观测支路 ${branchId} 不在网表中`);
  const kindText = br.kind === 'R' ? '电阻' : br.kind === 'I' ? '电流源' : '电压源';
  return {
    id: `branch:${branchId}`,
    kind: 'branch-current',
    label: `${kindText} ${br.name} 同向电流 i（p→q）`,
    unit: 'A',
    branchId,
  };
}

/** 观测在 MNA 未知量上的系数 c、与 x 无关的常数项（电流源定值电流）。 */
interface ObservationVector {
  /** 稀疏系数：MNA 列号 -> 系数。 */
  c: Map<number, Rat>;
  constant: Rat;
}

// ---------- 电导盖章 ∂A/∂R ----------

export interface StampCell {
  row: number;
  col: number;
  coef: Rat;
  /** 该行/列的电气含义，用于点击热图后的盖章溯源。 */
  role: string;
}

export interface ConductanceStamp {
  resistorId: string;
  resistorName: string;
  resistance: Rat;
  /** ∂g/∂R = −1/R²（S/Ω）。 */
  dGdR: Rat;
  /** ∂A/∂R 的非零单元格（接地端无 KCL 行/电位列，自然少于 4 个）。 */
  cells: StampCell[];
  nodeP: string;
  nodeQ: string;
}

// ---------- 结果条目 ----------

export interface SensitivityEntry {
  observationId: string;
  resistorId: string;
  resistorName: string;
  resistance: Rat;
  /** 观测当前值 y。 */
  y: Rat;
  /** 正式偏导 ∂y/∂R（带观测单位每欧姆）。 */
  dydR: Rat;
  /** 归一值 (R/y)·∂y/∂R；y=0 时未定义（null），原始偏导仍有效。 */
  normalized: Rat | null;
  /** −λᵀ(∂A/∂R)x（伴随法）/ 与前向法 cᵀdx 同值的电导盖章贡献。 */
  stampTerm: Rat;
  /** 显式测量项 (∂c/∂R)ᵀx；仅“被测电阻自身电流”观测可能非零。 */
  explicitCTerm: Rat;
  /** 显式右端项 λᵀ∂b/∂R；本元件集 R 不进 b，恒 0 仍显式列出。 */
  explicitBTerm: Rat;
}

export interface SensitivityWork {
  method: 'forward' | 'adjoint';
  matrixOrder: number;
  factorOps: number;
  factorRowSwaps: number;
  factorMs: number;
  /** 基础解 A x = b 的回代（1 次）。 */
  baseSolve: number;
  /** 真正为灵敏度新增的右端数（前向=电阻数；伴随=观测数）。 */
  newRightHandSides: number;
  /** 回代总次数（含基础解），每次对应一次完整前向+回向代入。 */
  backSubstitutions: number;
  backSubOps: number;
  /** 求解方向的中间量：前向=导数状态 dx 数；伴随=伴随量 λ 数。 */
  derivativeStates: number;
  adjointVectors: number;
  /** 系数准备：∂A/∂R 盖章数与全部非零单元格数。 */
  coefficientStamps: number;
  stampCells: number;
  /** 伴随法汇集 λᵀ右端的点积次数（前向法为 0）。 */
  dotProducts: number;
  /** (∂c/∂R)ᵀx 显式项的计算次数与其中非零次数。 */
  explicitCTerms: number;
  explicitCTermsNonZero: number;
  /** 系数/观测向量准备阶段的分数运算次数。 */
  prepOps: number;
  /** 右端组装与点积汇集阶段的分数运算次数。 */
  assemblyOps: number;
  /** 全部分数运算合计。 */
  rationalOpsTotal: number;
}

export interface TraceDetail {
  entry: SensitivityEntry;
  dGdR: Rat;
  cells: StampCell[];
  /** 盖章处的工作点值（节点电位或源电流）与伴随量。 */
  workingValues: { row: number; rowLabel: string; lambda: Rat; x: Rat }[];
  /** 前向法右端 −(∂A/∂R)x 的非零项。 */
  forwardRhs: { row: number; rowLabel: string; value: Rat }[];
  /** 显式测量项的推导文本。 */
  explicitCText: string;
  formulaText: string;
}

export interface SensitivityReport {
  kind: 'sensitivity-report';
  netlist: Netlist;
  observations: Observation[];
  resistorBranches: NetBranch[];
  /** entries[obsId][resistorId]。 */
  entries: Map<string, Map<string, SensitivityEntry>>;
  /** 每个观测按 |∂y/∂R| 降序的条目排序。 */
  ranking: Map<string, SensitivityEntry[]>;
  work: SensitivityWork;
  /** 另一方向若已复核，记录其工作量与“全部偏导精确相等”的校验结果。 */
  crossCheck: { otherMethod: SensitivityWork; allEqual: boolean; checkedPairs: number } | null;
  generatedAt: string;
  /**
   * 内部缓存：主工作点的 LU 分解与解，供盖章溯源/扰动复用，
   * 避免在 512 电阻网格上每次点击都重新做一次分数 LU（约 20 秒）。
   * 不属于展示数据，UI 不应依赖其结构。
   */
  internal?: { sys: MnaSystem; lu: LUFactorization; x: Rat[] };
}

export class SensitivityBlockedError extends Error {
  reason: 'not-unique' | 'empty-selection';
  constructor(reason: 'not-unique' | 'empty-selection', message: string) {
    super(message);
    this.name = 'SensitivityBlockedError';
    this.reason = reason;
  }
}

// ---------- 分数运算计数上下文（系数准备/汇集阶段，与 LU 回代计数分开） ----------

class OpsCounter {
  ops = 0;
  mul(a: Rat, b: Rat): Rat { this.ops++; return mul(a, b); }
  div(a: Rat, b: Rat): Rat { this.ops++; return div(a, b); }
  add(a: Rat, b: Rat): Rat { this.ops++; return add(a, b); }
  sub(a: Rat, b: Rat): Rat { this.ops++; return sub(a, b); }
}

// ---------- 工作点与向量准备 ----------

interface WorkingPoint {
  sys: MnaSystem;
  lu: LUFactorization;
  x: Rat[];
  obsVectors: Map<string, ObservationVector>;
  stamps: Map<string, ConductanceStamp>;
  prepOps: number;
  stampCellTotal: number;
}

function buildObservationVector(
  obs: Observation,
  sys: MnaSystem,
  netlist: Netlist,
  prep: OpsCounter,
): ObservationVector {
  const c = new Map<number, Rat>();
  let constant = R0;
  if (obs.kind === 'node-voltage') {
    const col = sys.vcolOf.get(obs.nodeId!);
    if (col !== undefined) c.set(col, R1); // 地节点无列 → c=0、y=0
    return { c, constant };
  }
  const br = netlist.branches.find((b) => b.id === obs.branchId);
  if (!br) throw new Error(`支路 ${obs.branchId} 不在网表中`);
  if (br.kind === 'I') {
    // 独立电流源定值：y = I，与 x、R 都无关。
    return { c, constant: br.value };
  }
  if (br.kind === 'V') {
    // 电压源同向电流是 MNA 的未知量 J_k。
    c.set(sys.jcolOf.get(br.id)!, R1);
    return { c, constant };
  }
  // 电阻：i = g(Vp−Vq)，c 含电导 g=1/R（R 变化时 c 也变，显式项由此而来）。
  const g = prep.div(R1, br.value);
  const cp = sys.vcolOf.get(br.p);
  const cq = sys.vcolOf.get(br.q);
  if (cp !== undefined) c.set(cp, g);
  if (cq !== undefined) c.set(cq, neg(g));
  return { c, constant };
}

function buildStamp(sys: MnaSystem, br: NetBranch, prep: OpsCounter): ConductanceStamp {
  if (br.kind !== 'R') throw new Error(`只有电阻能作为灵敏度参数，收到 ${br.kind}`);
  const r2 = prep.mul(br.value, br.value);
  const dGdR = neg(prep.div(R1, r2)); // −1/R²
  const cells: StampCell[] = [];
  const rp = sys.kclRowOf.get(br.p);
  const rq = sys.kclRowOf.get(br.q);
  const cp = sys.vcolOf.get(br.p);
  const cq = sys.vcolOf.get(br.q);
  const push = (row: number | undefined, col: number | undefined, sign: 1 | -1, role: string) => {
    if (row === undefined || col === undefined) return; // 接地端：该行/列不存在
    cells.push({ row, col, coef: sign === 1 ? dGdR : neg(dGdR), role });
  };
  // 与 assembleMna 中电导 g 的盖章位置严格同构，仅把 g 换成 ∂g/∂R。
  if (rp !== undefined) {
    push(rp, cp, 1, `KCL(${br.p}) × V(${br.p})`);
    push(rp, cq, -1, `KCL(${br.p}) × V(${br.q})`);
  }
  if (rq !== undefined) {
    push(rq, cp, -1, `KCL(${br.q}) × V(${br.p})`);
    push(rq, cq, 1, `KCL(${br.q}) × V(${br.q})`);
  }
  return {
    resistorId: br.id,
    resistorName: br.name,
    resistance: br.value,
    dGdR,
    cells,
    nodeP: br.p,
    nodeQ: br.q,
  };
}

function prepareWorkingPoint(
  netlist: Netlist,
  observations: Observation[],
  resistors: NetBranch[],
): WorkingPoint {
  const prep = new OpsCounter();
  const sys = assembleMna(netlist);
  const lu = luFactorize(sys.A);
  const x = luSolve(lu, sys.b); // 基础解（同一 LU，计数为 1 次回代）

  const obsVectors = new Map<string, ObservationVector>();
  for (const obs of observations) obsVectors.set(obs.id, buildObservationVector(obs, sys, netlist, prep));

  const stamps = new Map<string, ConductanceStamp>();
  let stampCellTotal = 0;
  for (const br of resistors) {
    const stamp = buildStamp(sys, br, prep);
    stamps.set(br.id, stamp);
    stampCellTotal += stamp.cells.length;
  }
  return { sys, lu, x, obsVectors, stamps, prepOps: prep.ops, stampCellTotal };
}

/** (∂c/∂R_k)ᵀx：仅“电阻 k 自身电流”观测非零，等于 −(Vp−Vq)/R²。 */
function explicitCTerm(obs: Observation, br: NetBranch, x: Rat[], sys: MnaSystem): Rat {
  if (obs.kind !== 'branch-current' || obs.branchId !== br.id || br.kind !== 'R') return R0;
  const cp = sys.vcolOf.get(br.p);
  const cq = sys.vcolOf.get(br.q);
  const vp = cp === undefined ? R0 : x[cp];
  const vq = cq === undefined ? R0 : x[cq];
  const u = sub(vp, vq); // Vp−Vq
  return div(neg(u), mul(br.value, br.value)); // −u/R²
}

function sparseDot(a: Map<number, Rat>, b: Rat[], ops: OpsCounter): Rat {
  let acc = R0;
  for (const [col, v] of a) acc = ops.add(acc, ops.mul(v, b[col]));
  return acc;
}

function measure(ov: ObservationVector, x: Rat[], ops: OpsCounter): Rat {
  return ops.add(sparseDot(ov.c, x, ops), ov.constant);
}

function normalizedSensitivity(y: Rat, r: Rat, dydR: Rat): Rat | null {
  if (isZero(y)) return null; // y=0 时归一值未定义，原始偏导仍保留
  return mul(mul(r, div(R1, y)), dydR);
}

// ---------- 前向法：逐参数解导数状态 ----------

function runForward(
  wp: WorkingPoint,
  observations: Observation[],
  resistors: NetBranch[],
): { entries: Map<string, Map<string, SensitivityEntry>>; work: SensitivityWork; baseValues: Map<string, Rat> } {
  const { sys, lu, x, obsVectors, stamps } = wp;
  const ops = new OpsCounter();
  const entries = new Map<string, Map<string, SensitivityEntry>>();
  const baseValues = new Map<string, Rat>();
  for (const obs of observations) {
    entries.set(obs.id, new Map());
    baseValues.set(obs.id, measure(obsVectors.get(obs.id)!, x, ops));
  }

  let explicitNonZero = 0;
  for (const br of resistors) {
    const stamp = stamps.get(br.id)!;
    // 右端 = ∂b/∂R − (∂A/∂R)x；∂b/∂R = 0（显式零项，不偷偷省略）。
    const rhs: Rat[] = Array.from({ length: sys.nUnknown }, () => R0);
    for (const cell of stamp.cells) {
      rhs[cell.row] = ops.sub(rhs[cell.row], ops.mul(cell.coef, x[cell.col]));
    }
    const dx = luSolve(lu, rhs); // 每个参数一个真正新增右端（计数在 LU 统计内）

    for (const obs of observations) {
      const ov = obsVectors.get(obs.id)!;
      const y = baseValues.get(obs.id)!;
      const cdx = sparseDot(ov.c, dx, ops);
      const dcTerm = explicitCTerm(obs, br, x, sys);
      if (!isZero(dcTerm)) explicitNonZero++;
      const dydR = ops.add(cdx, dcTerm);
      entries.get(obs.id)!.set(br.id, {
        observationId: obs.id,
        resistorId: br.id,
        resistorName: br.name,
        resistance: br.value,
        y,
        dydR,
        normalized: normalizedSensitivity(y, br.value, dydR),
        stampTerm: cdx,
        explicitCTerm: dcTerm,
        explicitBTerm: R0,
      });
    }
  }

  const work: SensitivityWork = {
    method: 'forward',
    matrixOrder: sys.nUnknown,
    factorOps: lu.stats.factorOps,
    factorRowSwaps: lu.stats.rowSwaps,
    factorMs: lu.stats.factorMs,
    baseSolve: 1,
    newRightHandSides: resistors.length,
    backSubstitutions: lu.stats.solves,
    backSubOps: lu.stats.backSubOps,
    derivativeStates: resistors.length,
    adjointVectors: 0,
    coefficientStamps: resistors.length,
    stampCells: wp.stampCellTotal,
    dotProducts: 0,
    explicitCTerms: observations.length * resistors.length,
    explicitCTermsNonZero: explicitNonZero,
    prepOps: wp.prepOps,
    assemblyOps: ops.ops,
    rationalOpsTotal: lu.stats.factorOps + lu.stats.backSubOps + wp.prepOps + ops.ops,
  };
  return { entries, work, baseValues };
}

// ---------- 伴随法：逐观测解 Aᵀλ = c，再汇集 λᵀ右端 ----------

function runAdjoint(
  wp: WorkingPoint,
  observations: Observation[],
  resistors: NetBranch[],
): { entries: Map<string, Map<string, SensitivityEntry>>; work: SensitivityWork; baseValues: Map<string, Rat> } {
  const { sys, lu, x, obsVectors, stamps } = wp;
  const ops = new OpsCounter();
  const lambdaById = new Map<string, Rat[]>();
  const baseValues = new Map<string, Rat>();
  for (const obs of observations) {
    const ov = obsVectors.get(obs.id)!;
    const cVec: Rat[] = Array.from({ length: sys.nUnknown }, () => R0);
    for (const [col, v] of ov.c) cVec[col] = v;
    lambdaById.set(obs.id, luSolveTranspose(lu, cVec)); // 每个观测一个伴随量
    baseValues.set(obs.id, measure(ov, x, ops));
  }

  const entries = new Map<string, Map<string, SensitivityEntry>>();
  for (const obs of observations) entries.set(obs.id, new Map());
  let dotProducts = 0;
  let explicitNonZero = 0;

  for (const br of resistors) {
    const stamp = stamps.get(br.id)!;
    // (∂A/∂R)x 只在盖章行上非零，先汇集为稀疏向量，再与 λ 点积。
    const sAx = new Map<number, Rat>();
    for (const cell of stamp.cells) {
      const part = ops.mul(cell.coef, x[cell.col]);
      sAx.set(cell.row, sAx.has(cell.row) ? ops.add(sAx.get(cell.row)!, part) : part);
    }
    for (const obs of observations) {
      const lambda = lambdaById.get(obs.id)!;
      let lambdaPart = R0;
      for (const [row, v] of sAx) {
        lambdaPart = ops.add(lambdaPart, ops.mul(lambda[row], v));
        dotProducts++;
      }
      const dcTerm = explicitCTerm(obs, br, x, sys);
      if (!isZero(dcTerm)) explicitNonZero++;
      // ∂y/∂R = λᵀ∂b/∂R − λᵀ(∂A/∂R)x + (∂c/∂R)ᵀx，首项恒 0。
      const dydR = ops.add(neg(lambdaPart), dcTerm);
      const y = baseValues.get(obs.id)!;
      entries.get(obs.id)!.set(br.id, {
        observationId: obs.id,
        resistorId: br.id,
        resistorName: br.name,
        resistance: br.value,
        y,
        dydR,
        normalized: normalizedSensitivity(y, br.value, dydR),
        stampTerm: neg(lambdaPart),
        explicitCTerm: dcTerm,
        explicitBTerm: R0,
      });
    }
  }

  const work: SensitivityWork = {
    method: 'adjoint',
    matrixOrder: sys.nUnknown,
    factorOps: lu.stats.factorOps,
    factorRowSwaps: lu.stats.rowSwaps,
    factorMs: lu.stats.factorMs,
    baseSolve: 1,
    newRightHandSides: observations.length,
    backSubstitutions: lu.stats.solves,
    backSubOps: lu.stats.backSubOps,
    derivativeStates: 0,
    adjointVectors: observations.length,
    coefficientStamps: resistors.length,
    stampCells: wp.stampCellTotal,
    dotProducts,
    explicitCTerms: observations.length * resistors.length,
    explicitCTermsNonZero: explicitNonZero,
    prepOps: wp.prepOps,
    assemblyOps: ops.ops,
    rationalOpsTotal: lu.stats.factorOps + lu.stats.backSubOps + wp.prepOps + ops.ops,
  };
  return { entries, work, baseValues };
}

// ---------- 主入口 ----------

export type SensitivityMethod = 'auto' | 'forward' | 'adjoint';

export interface SensitivityOptions {
  method?: SensitivityMethod;
  /** 同时用另一方向复核全部偏导精确相等（默认 true）。 */
  crossCheck?: boolean;
}

export function computeSensitivity(
  netlist: Netlist,
  observations: Observation[],
  resistorIds?: string[],
  opts: SensitivityOptions = {},
): SensitivityReport {
  const report = solveNetlist(netlist);
  if (report.status !== 'unique' || report.params.length > 0) {
    throw new SensitivityBlockedError(
      'not-unique',
      '基础网表没有唯一精确解（相容多解或不相容），灵敏度没有定义：' +
        '请先在求解报告页解决自由参数/冲突诊断，不能对任取自由项的解发灵敏度。',
    );
  }
  const resistors = netlist.branches.filter((b) => b.kind === 'R');
  const selected = resistorIds && resistorIds.length > 0
    ? resistors.filter((b) => resistorIds.includes(b.id))
    : resistors;
  if (selected.length === 0) throw new SensitivityBlockedError('empty-selection', '未选择任何正电阻参数，无法计算灵敏度。');
  if (observations.length === 0) throw new SensitivityBlockedError('empty-selection', '未选择任何观测（节点电位或元件电流）。');
  for (const o of observations) {
    if (o.kind === 'node-voltage' && !netlist.nodeById.has(o.nodeId!)) throw new Error(`观测节点不存在：${o.nodeId}`);
    if (o.kind === 'branch-current' && !netlist.branches.some((b) => b.id === o.branchId)) {
      throw new Error(`观测支路不存在：${o.branchId}`);
    }
  }

  const method: 'forward' | 'adjoint' = opts.method === 'auto' || opts.method === undefined
    ? (selected.length > observations.length ? 'adjoint' : 'forward')
    : opts.method;

  const wp = prepareWorkingPoint(netlist, observations, selected);
  const primary = method === 'forward'
    ? runForward(wp, observations, selected)
    : runAdjoint(wp, observations, selected);

  // 另一方向：独立准备一套工作点并跑完全部所选偏导，逐项精确相等复核。
  let crossCheck: SensitivityReport['crossCheck'] = null;
  if (opts.crossCheck !== false) {
    const wp2 = prepareWorkingPoint(netlist, observations, selected);
    const other = method === 'forward'
      ? runAdjoint(wp2, observations, selected)
      : runForward(wp2, observations, selected);
    let allEqual = true;
    let checkedPairs = 0;
    for (const obs of observations) {
      for (const br of selected) {
        const a = primary.entries.get(obs.id)!.get(br.id)!;
        const b = other.entries.get(obs.id)!.get(br.id)!;
        checkedPairs++;
        if (!eq(a.dydR, b.dydR) || !eq(a.explicitCTerm, b.explicitCTerm)) allEqual = false;
      }
    }
    crossCheck = { otherMethod: other.work, allEqual, checkedPairs };
  }

  const ranking = new Map<string, SensitivityEntry[]>();
  for (const obs of observations) {
    ranking.set(
      obs.id,
      [...primary.entries.get(obs.id)!.values()].sort((a, b) => cmp(abs(b.dydR), abs(a.dydR))),
    );
  }

  return {
    kind: 'sensitivity-report',
    netlist,
    observations,
    resistorBranches: selected,
    entries: primary.entries,
    ranking,
    work: primary.work,
    crossCheck,
    generatedAt: new Date().toISOString(),
    internal: { sys: wp.sys, lu: wp.lu, x: wp.x },
  };
}

export function computeSensitivityFromDraft(
  draft: CircuitDraft,
  observations: Observation[],
  resistorIds?: string[],
  opts?: SensitivityOptions,
): SensitivityReport {
  return computeSensitivity(buildNetlist(draft), observations, resistorIds, opts);
}

// ---------- 盖章溯源（点击热图项） ----------

export function explainEntry(
  netlist: Netlist,
  report: SensitivityReport,
  observationId: string,
  resistorId: string,
): TraceDetail {
  const obs = report.observations.find((o) => o.id === observationId)!;
  const br = report.resistorBranches.find((b) => b.id === resistorId)!;
  const entry = report.entries.get(observationId)!.get(resistorId)!;
  const prep = new OpsCounter();
  // 优先复用报告缓存的工作点 LU（同一网表），避免大规模网格重复分数分解。
  const sys = report.internal?.sys ?? assembleMna(netlist);
  const lu = report.internal?.lu ?? luFactorize(sys.A);
  const x = report.internal?.x ?? luSolve(lu, sys.b);
  const stamp = buildStamp(sys, br, prep);

  const rowLabelOf = (row: number): string => {
    if (row < sys.kclCount) return `KCL 行 · ${sys.voltageNodes[row].label}（${sys.voltageNodes[row].id}）`;
    const v = sys.vBranches[row - sys.kclCount];
    return `电压约束行 · ${v.name}`;
  };

  // 伴随量（无论主方法是什么，溯源时单独解一次 Aᵀλ=c）。
  const ov = buildObservationVector(obs, sys, netlist, prep);
  const cVec: Rat[] = Array.from({ length: sys.nUnknown }, () => R0);
  for (const [col, v] of ov.c) cVec[col] = v;
  const lambda = luSolveTranspose(lu, cVec);

  const workingValues = stamp.cells.map((cell) => ({
    row: cell.row,
    rowLabel: rowLabelOf(cell.row),
    lambda: lambda[cell.row],
    x: x[cell.col],
  }));

  const sAx = new Map<number, Rat>();
  for (const cell of stamp.cells) {
    sAx.set(cell.row, add(sAx.get(cell.row) ?? R0, mul(cell.coef, x[cell.col])));
  }
  const forwardRhs = [...sAx.entries()].map(([row, v]) => ({
    row,
    rowLabel: rowLabelOf(row),
    value: neg(v), // −(∂A/∂R)x
  }));

  const explicitCText = isZero(entry.explicitCTerm)
    ? '(∂c/∂R)ᵀx = 0：该观测的系数 c 不随此 R 变化（节点电位/源电流，或非自身电阻）。'
    : `(∂c/∂R)ᵀx = −(Vp−Vq)/R² = ${fracString(entry.explicitCTerm)} ${obs.unit}/Ω：` +
      `被测电阻 ${br.name} 自身电流的分母变化显式项，已计入 ∂y/∂R，不得遗漏。`;

  const formulaText =
    'A·(∂x/∂R) = ∂b/∂R − (∂A/∂R)x；∂y/∂R = cᵀ(∂x/∂R) + (∂c/∂R)ᵀx' +
    `（伴随恒等式下 = λᵀ∂b/∂R − λᵀ(∂A/∂R)x + (∂c/∂R)ᵀx）。本次 λᵀ∂b/∂R = ${fracString(entry.explicitBTerm)}（R 不进 b）。`;

  return { entry, dGdR: stamp.dGdR, cells: stamp.cells, workingValues, forwardRhs, explicitCText, formulaText };
}

// ---------- 扰动实验：另开一次完整求解，不改原草稿 ----------

export interface PerturbationResult {
  observation: Observation;
  resistorId: string;
  resistorName: string;
  /** 相对扰动 ΔR/R（带符号分数，如 1/100）。 */
  fraction: Rat;
  deltaR: Rat;
  baseY: Rat;
  /** 线性预测变化量 (∂y/∂R)·ΔR。 */
  predictedChange: Rat;
  /** 线性预测值 y + (∂y/∂R)·ΔR。 */
  linearPrediction: Rat;
  /** 扰动后重新求解的实际值。 */
  perturbedY: Rat;
  actualChange: Rat;
  /** 实际变化 − 线性预测（有限扰动下一般非 0，不冒称精确）。 */
  residual: Rat;
}

function cloneDraft(draft: CircuitDraft): CircuitDraft {
  return JSON.parse(JSON.stringify(draft)) as CircuitDraft;
}

/** 生成一份把指定电阻改为新阻值（精确分数字符串）的草稿副本；原草稿不动。 */
export function draftWithResistorValues(draft: CircuitDraft, updates: { compId: string; valueText: string }[]): CircuitDraft {
  const next = cloneDraft(draft);
  for (const u of updates) {
    const c = next.components.find((x) => x.id === u.compId);
    if (!c) throw new Error(`元件 ${u.compId} 不在草稿中`);
    if (c.kind !== 'R') throw new Error(`只能扰动电阻，${u.compId} 是 ${c.kind}`);
    c.value = u.valueText;
  }
  return next;
}

export function measureOnReport(report: SolveReport, obs: Observation): Rat {
  if (obs.kind === 'node-voltage') {
    const node = report.nodes.find((n) => n.nodeId === obs.nodeId)!;
    if (!node.voltage.determined) throw new Error('扰动后解含自由参数，无法测量');
    return node.voltage.c;
  }
  const br = report.branches.find((b) => b.branch.id === obs.branchId)!;
  if (!br.current.determined) throw new Error('扰动后解含自由参数，无法测量');
  return br.current.c;
}

/**
 * 单电阻有限百分比扰动：在草稿副本上把 R 改为 R(1+f)，重新组网表完整求解，
 * 与导数线性预测双列对照。f 带符号（如 1/100、-1/100）。
 * 这是“应用试验扰动另开一次测量”：原电阻值不被修改，删元件/短接等
 * 拓扑变更不在此列，也不能用把 R 乘大数来冒充。
 */
export function runPerturbation(
  draft: CircuitDraft,
  sensitivity: SensitivityReport,
  observationId: string,
  resistorId: string,
  fraction: Rat,
): PerturbationResult {
  const obs = sensitivity.observations.find((o) => o.id === observationId)!;
  const br = sensitivity.resistorBranches.find((b) => b.id === resistorId)!;
  const entry = sensitivity.entries.get(observationId)!.get(resistorId)!;

  const deltaR = mul(br.value, fraction);
  const newValue = add(br.value, deltaR);
  if (newValue.n <= 0n) throw new Error('扰动后电阻必须仍为正；删元件/短接是换拓扑，不能用大扰动模拟。');

  const perturbedDraft = draftWithResistorValues(draft, [{ compId: br.compId, valueText: fracString(newValue) }]);
  const perturbedReport = solveNetlist(buildNetlist(perturbedDraft));
  if (perturbedReport.status !== 'unique') throw new Error('扰动后网表失去唯一解，该扰动实验无效。');
  const perturbedY = measureOnReport(perturbedReport, obs);

  const predictedChange = mul(entry.dydR, deltaR);
  const baseY = entry.y;
  return {
    observation: obs,
    resistorId,
    resistorName: br.name,
    fraction,
    deltaR,
    baseY,
    predictedChange,
    linearPrediction: add(baseY, predictedChange),
    perturbedY,
    actualChange: sub(perturbedY, baseY),
    residual: sub(perturbedY, add(baseY, predictedChange)),
  };
}

/**
 * 多电阻等比例同调：全部按同一因子 (1+f) 缩放后重解。
 * 例：分压两只电阻同比例变化时中点电位严格保持 5V。
 */
export function runJointPerturbation(
  draft: CircuitDraft,
  sensitivity: SensitivityReport,
  observationId: string,
  resistorIds: string[],
  fraction: Rat,
): {
  observation: Observation;
  fraction: Rat;
  updates: { resistorId: string; oldValue: Rat; newValue: Rat }[];
  baseY: Rat;
  perturbedY: Rat;
  change: Rat;
} {
  const obs = sensitivity.observations.find((o) => o.id === observationId)!;
  const updates = resistorIds.map((id) => {
    const br = sensitivity.resistorBranches.find((b) => b.id === id)!;
    const newValue = mul(br.value, add(R1, fraction));
    if (newValue.n <= 0n) throw new Error('扰动后电阻必须仍为正。');
    return { resistorId: id, oldValue: br.value, newValue };
  });
  const draftUpdates = updates.map((u) => ({
    compId: sensitivity.resistorBranches.find((b) => b.id === u.resistorId)!.compId,
    valueText: fracString(u.newValue),
  }));
  const perturbedReport = solveNetlist(buildNetlist(draftWithResistorValues(draft, draftUpdates)));
  if (perturbedReport.status !== 'unique') throw new Error('扰动后网表失去唯一解。');
  const baseY = sensitivity.entries.get(observationId)!.get(resistorIds[0])!.y;
  const perturbedY = measureOnReport(perturbedReport, obs);
  return { observation: obs, fraction, updates, baseY, perturbedY, change: sub(perturbedY, baseY) };
}

// ---------- 中心差分（仅趋势交叉检查，正式导数仍从方程得到） ----------

export interface DifferenceCheck {
  observation: Observation;
  resistorId: string;
  resistorName: string;
  /** 步长占比 h = ΔR/R。 */
  h: Rat;
  analytic: Rat;
  forwardDifference: Rat;
  centralDifference: Rat;
}

export function centralDifferenceCheck(
  draft: CircuitDraft,
  sensitivity: SensitivityReport,
  observationId: string,
  resistorId: string,
  h: Rat,
): DifferenceCheck {
  const obs = sensitivity.observations.find((o) => o.id === observationId)!;
  const br = sensitivity.resistorBranches.find((b) => b.id === resistorId)!;
  const entry = sensitivity.entries.get(observationId)!.get(resistorId)!;
  const step = mul(br.value, h);

  const solveAt = (value: Rat): Rat => {
    const d2 = draftWithResistorValues(draft, [{ compId: br.compId, valueText: fracString(value) }]);
    const rep = solveNetlist(buildNetlist(d2));
    if (rep.status !== 'unique') throw new Error('差分点失去唯一解。');
    return measureOnReport(rep, obs);
  };
  const yPlus = solveAt(add(br.value, step));
  const yMinus = solveAt(sub(br.value, step));
  // 前向差分 [y(R+hR)−y(R)]/(hR)
  const forwardDifference = div(sub(yPlus, entry.y), step);
  // 中心差分 [y(R+hR)−y(R−hR)]/(2hR)
  const central = div(sub(yPlus, yMinus), mul(rat(2), step));
  return {
    observation: obs,
    resistorId,
    resistorName: br.name,
    h,
    analytic: entry.dydR,
    forwardDifference,
    centralDifference: central,
  };
}
