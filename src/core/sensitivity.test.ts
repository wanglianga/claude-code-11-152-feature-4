import { describe, it, expect } from 'vitest';
import {
  rat, eq, isZero, R0,
} from './rational';
import { buildNetlist } from './netlist';
import { solveDraft } from './solver';
import {
  buildBasicDividerDraft,
  buildFloatingBranchDraft,
  buildConflictVDraft,
  generateResistorGridDraft,
  gridNodeJunctionId,
  gridHorizontalResistorId,
  GRID_512_COLS,
  GRID_512_ROWS,
  DraftBuilder,
} from './samples';
import {
  computeSensitivity,
  computeSensitivityFromDraft,
  nodeObservation,
  branchObservation,
  explainEntry,
  runPerturbation,
  runJointPerturbation,
  centralDifferenceCheck,
  SensitivityBlockedError,
  draftWithResistorValues,
} from './sensitivity';
import type { CircuitDraft } from './types';

const dividerNet = () => buildNetlist(buildBasicDividerDraft());
const midNodeId = () => {
  const net = dividerNet();
  return net.portNode.get(`j:JMid`)!;
};

describe('基础分压：题面基准偏导与归一值', () => {
  const net = dividerNet();
  const mid = nodeObservation(net, midNodeId());
  const rep = computeSensitivity(net, [mid], ['R1', 'R2'], { method: 'forward' });

  it('中间节点对 R1、R2 的偏导依次为 -1/400 与 +1/400 V/Ω', () => {
    const e1 = rep.entries.get(mid.id)!.get('R1')!;
    const e2 = rep.entries.get(mid.id)!.get('R2')!;
    expect(eq(e1.y, rat(5))).toBe(true);
    expect(eq(e1.dydR, rat(-1, 400))).toBe(true); // -0.0025 V/Ω
    expect(eq(e2.dydR, rat(1, 400))).toBe(true); // +0.0025 V/Ω
  });

  it('归一值 (R/y)·dy/dR 依次为 -1/2 与 +1/2（无量纲）', () => {
    const e1 = rep.entries.get(mid.id)!.get('R1')!;
    const e2 = rep.entries.get(mid.id)!.get('R2')!;
    expect(eq(e1.normalized!, rat(-1, 2))).toBe(true);
    expect(eq(e2.normalized!, rat(1, 2))).toBe(true);
  });

  it('R 不进 b：显式右端项 λᵀ∂b/∂R 恒为 0 但仍逐项列出', () => {
    for (const e of rep.entries.get(mid.id)!.values()) {
      expect(eq(e.explicitBTerm, R0)).toBe(true);
    }
  });
});

describe('电阻电流观测：自身分母变化的显式项不得漏掉', () => {
  const net = dividerNet();
  const iR2 = branchObservation(net, 'R2');
  const rep = computeSensitivity(net, [iR2], ['R1', 'R2'], { method: 'adjoint' });

  it('下电阻电流对自身 R 的偏导为 -1/400000 A/Ω（-2.5e-6）', () => {
    const self = rep.entries.get(iR2.id)!.get('R2')!;
    expect(eq(self.y, rat(1, 200))).toBe(true); // 5mA
    expect(eq(self.dydR, rat(-1, 400000))).toBe(true);
  });

  it('偏导 = 电导盖章贡献 cᵀdx + 显式项 (∂c/∂R)ᵀx = 1/400000 + (-1/200000)', () => {
    const self = rep.entries.get(iR2.id)!.get('R2')!;
    expect(eq(self.stampTerm, rat(1, 400000))).toBe(true); // g·(∂Vm/∂R2)
    expect(eq(self.explicitCTerm, rat(-1, 200000))).toBe(true); // −Vm/R²
    expect(rep.work.explicitCTermsNonZero).toBe(1); // 仅自身项非零（普通计数，不用有理数 eq）
    // 非自身电阻 R1：c 不随 R1 变，显式项为 0，偏导仍非零。
    const other = rep.entries.get(iR2.id)!.get('R1')!;
    expect(eq(other.explicitCTerm, R0)).toBe(true);
    expect(eq(other.dydR, rat(-1, 400000))).toBe(true);
  });

  it('电压源电流观测按 p→q 方向与 A/Ω 单位解释：两偏导均为 +1/400000', () => {
    const jV1 = branchObservation(net, 'V1');
    const r2 = computeSensitivity(net, [jV1], ['R1', 'R2'], { method: 'forward', crossCheck: false });
    expect(jV1.unit).toBe('A');
    const e1 = r2.entries.get(jV1.id)!.get('R1')!;
    const e2 = r2.entries.get(jV1.id)!.get('R2')!;
    expect(eq(e1.y, rat(-1, 200))).toBe(true); // 源电流 -5mA（实际方向与 p→q 相反）
    expect(eq(e1.dydR, rat(1, 400000))).toBe(true);
    expect(eq(e2.dydR, rat(1, 400000))).toBe(true);
    expect(eq(e1.explicitCTerm, R0)).toBe(true); // 源电流列与 R 无关
  });
});

describe('前向法与伴随法：两路给出全部所选偏导且精确相等', () => {
  const net = dividerNet();
  const mid = nodeObservation(net, midNodeId());
  const iR1 = branchObservation(net, 'R1');
  const iR2 = branchObservation(net, 'R2');
  const obs = [mid, iR1, iR2];

  it('伴随法（默认复核）与前向法 6 对偏导逐项相等', () => {
    const rep = computeSensitivity(net, obs, ['R1', 'R2'], { method: 'adjoint' });
    expect(rep.crossCheck).not.toBeNull();
    expect(rep.crossCheck!.allEqual).toBe(true);
    expect(rep.crossCheck!.checkedPairs).toBe(6);
    expect(rep.crossCheck!.otherMethod.method).toBe('forward');
  });

  it('工作量统计反映真实求解方向，而不是图上颜色', () => {
    const adj = computeSensitivity(net, obs, ['R1', 'R2'], { method: 'adjoint', crossCheck: false });
    expect(adj.work.method).toBe('adjoint');
    expect(adj.work.newRightHandSides).toBe(3); // 每观测一个 Aᵀλ=c
    expect(adj.work.adjointVectors).toBe(3);
    expect(adj.work.derivativeStates).toBe(0);
    expect(adj.work.baseSolve).toBe(1);
    expect(adj.work.backSubstitutions).toBe(4); // 基础解 + 3 伴随量
    expect(adj.work.dotProducts).toBeGreaterThan(0);
    expect(adj.work.coefficientStamps).toBe(2);
    expect(adj.work.stampCells).toBeGreaterThan(0);

    const fwd = computeSensitivity(net, obs, ['R1', 'R2'], { method: 'forward', crossCheck: false });
    expect(fwd.work.method).toBe('forward');
    expect(fwd.work.newRightHandSides).toBe(2); // 每参数一个导数状态
    expect(fwd.work.derivativeStates).toBe(2);
    expect(fwd.work.adjointVectors).toBe(0);
    expect(fwd.work.backSubstitutions).toBe(3); // 基础解 + 2 导数状态
    expect(fwd.work.dotProducts).toBe(0);
  });

  it('auto 按“电阻数 vs 观测数”选型：多电阻少观测→伴随，少电阻多观测→前向', () => {
    const manyR = computeSensitivity(net, [mid], ['R1', 'R2'], { method: 'auto', crossCheck: false });
    expect(manyR.work.method).toBe('adjoint');
    const manyObs = computeSensitivity(net, obs, ['R1'], { method: 'auto', crossCheck: false });
    expect(manyObs.work.method).toBe('forward');
  });
});

describe('y=0 时归一值未定义，但原始偏导仍有值（平衡电桥）', () => {
  function bridgeDraft(): CircuitDraft {
    const b = new DraftBuilder();
    const g = b.ground(300, 460, { id: 'GB' });
    const ja = b.junction(300, 120, { id: 'JA', name: '桥顶 10V' });
    const jm1 = b.junction(180, 290, { id: 'JM1', name: '中点 M1' });
    const jm2 = b.junction(420, 290, { id: 'JM2', name: '中点 M2' });
    const vs = b.comp('V', 300, 380, '10', { id: 'VB', rotation: 90, name: 'VB 10V' });
    const r1 = b.comp('R', 240, 205, '1000', { id: 'R1', rotation: 90, name: 'R1' });
    const r2 = b.comp('R', 180, 375, '1000', { id: 'R2', rotation: 90, name: 'R2' });
    const r3 = b.comp('R', 360, 205, '2000', { id: 'R3', rotation: 90, name: 'R3' });
    const r4 = b.comp('R', 420, 375, '2000', { id: 'R4', rotation: 90, name: 'R4' });
    const r5 = b.comp('R', 300, 290, '1000', { id: 'R5', rotation: 0, name: 'R5 桥臂' });
    b.wire(DraftBuilder.tp(vs, 'p'), DraftBuilder.jp(ja), [], { id: 'W1' });
    b.wire(DraftBuilder.tp(vs, 'q'), DraftBuilder.gp(g), [], { id: 'W2' });
    b.wire(DraftBuilder.jp(ja), DraftBuilder.tp(r1, 'p'), [], { id: 'W3' });
    b.wire(DraftBuilder.tp(r1, 'q'), DraftBuilder.jp(jm1), [], { id: 'W4' });
    b.wire(DraftBuilder.jp(jm1), DraftBuilder.tp(r2, 'p'), [], { id: 'W5' });
    b.wire(DraftBuilder.tp(r2, 'q'), DraftBuilder.gp(g), [], { id: 'W6' });
    b.wire(DraftBuilder.jp(ja), DraftBuilder.tp(r3, 'p'), [], { id: 'W7' });
    b.wire(DraftBuilder.tp(r3, 'q'), DraftBuilder.jp(jm2), [], { id: 'W8' });
    b.wire(DraftBuilder.jp(jm2), DraftBuilder.tp(r4, 'p'), [], { id: 'W9' });
    b.wire(DraftBuilder.tp(r4, 'q'), DraftBuilder.gp(g), [], { id: 'W10' });
    b.wire(DraftBuilder.jp(jm1), DraftBuilder.tp(r5, 'p'), [], { id: 'W11' });
    b.wire(DraftBuilder.tp(r5, 'q'), DraftBuilder.jp(jm2), [], { id: 'W12' });
    return b.draft;
  }

  const net = buildNetlist(bridgeDraft());
  const iBridge = branchObservation(net, 'R5');
  const rep = computeSensitivity(net, [iBridge], ['R1', 'R5'], { method: 'forward', crossCheck: false });

  it('平衡时桥臂电流严格为 0', () => {
    expect(eq(rep.entries.get(iBridge.id)!.get('R1')!.y, R0)).toBe(true);
  });

  it('归一值为 null（未定义），对 R1 的偏导仍是非零精确分数', () => {
    const e = rep.entries.get(iBridge.id)!.get('R1')!;
    expect(e.normalized).toBeNull();
    expect(!isZero(e.dydR)).toBe(true);
  });
});

describe('盖章溯源：沿电导盖章找到导数来源', () => {
  const net = dividerNet();
  const mid = nodeObservation(net, midNodeId());
  const iR2 = branchObservation(net, 'R2');
  const rep = computeSensitivity(net, [mid, iR2], ['R2'], { method: 'forward', crossCheck: false });

  it('给出 ∂g/∂R、盖章单元格、前向右端与显式项推导', () => {
    const trace = explainEntry(net, rep, iR2.id, 'R2');
    expect(eq(trace.dGdR, rat(-1, 1000000))).toBe(true); // -1/R²
    expect(trace.cells.length).toBeGreaterThan(0);
    expect(trace.cells.length).toBeLessThanOrEqual(4);
    expect(trace.forwardRhs.length).toBeGreaterThan(0);
    expect(trace.workingValues.every((w) => w.x.d !== undefined)).toBe(true);
    expect(trace.explicitCText).toContain('(Vp−Vq)/R²');
    expect(trace.explicitCText).toContain('-1/200000');
    expect(trace.formulaText).toContain('∂b/∂R');
  });
});

describe('扰动实验：另开一次测量，双列对照线性预测与实际变化', () => {
  const draft = buildBasicDividerDraft();
  const net = buildNetlist(draft);
  const mid = nodeObservation(net, midNodeId());
  const rep = computeSensitivity(net, [mid], ['R1', 'R2'], { method: 'forward', crossCheck: false });

  it('R2 +1%：线性预测 +1/40 V，实际 +5/201 V，残差 -1/8040（不冒称精确）', () => {
    const r = runPerturbation(draft, rep, mid.id, 'R2', rat(1, 100));
    expect(eq(r.deltaR, rat(10))).toBe(true);
    expect(eq(r.predictedChange, rat(1, 40))).toBe(true);
    expect(eq(r.actualChange, rat(5, 201))).toBe(true);
    expect(eq(r.residual, rat(-1, 8040))).toBe(true);
    expect(!eq(r.linearPrediction, r.perturbedY)).toBe(true);
  });

  it('原草稿电阻值不被修改', () => {
    const r2 = draft.components.find((c) => c.id === 'R2')!;
    expect(r2.value).toBe('1000');
  });

  it('负向扰动 -1% 同样走完整重解，方向与偏导一致', () => {
    const r = runPerturbation(draft, rep, mid.id, 'R2', rat(-1, 100));
    expect(r.actualChange.n < 0n).toBe(true);
    expect(r.predictedChange.n < 0n).toBe(true);
  });

  it('两只电阻等比例同调（+10%）时中点严格保持 5V，变化为 0', () => {
    const joint = runJointPerturbation(draft, rep, mid.id, ['R1', 'R2'], rat(1, 10));
    expect(eq(joint.baseY, rat(5))).toBe(true);
    expect(eq(joint.perturbedY, rat(5))).toBe(true);
    expect(eq(joint.change, R0)).toBe(true);
    // 草稿仍未改动
    expect(draft.components.find((c) => c.id === 'R1')!.value).toBe('1000');
  });

  it('拒绝把电阻扰动到非正：短接/删除是换拓扑，不是大扰动', () => {
    expect(() => runPerturbation(draft, rep, mid.id, 'R2', rat(-1))).toThrow(/换拓扑/);
  });
});

describe('中心差分只作趋势交叉检查，正式导数仍从方程得到', () => {
  const draft = buildBasicDividerDraft();
  const net = buildNetlist(draft);
  const mid = nodeObservation(net, midNodeId());
  const rep = computeSensitivity(net, [mid], ['R2'], { method: 'forward', crossCheck: false });

  it('中心差分接近但不等于解析导数，且比前向差分更接近（O(h²) vs O(h)）', () => {
    const chk = centralDifferenceCheck(draft, rep, mid.id, 'R2', rat(1, 100));
    expect(eq(chk.analytic, rat(1, 400))).toBe(true);
    expect(!eq(chk.centralDifference, chk.analytic)).toBe(true); // 有限步长不冒称精确
    const errCentral = absRat(chk.centralDifference, chk.analytic);
    const errForward = absRat(chk.forwardDifference, chk.analytic);
    expect(errCentral < errForward).toBe(true);
    // 符号趋势一致。
    expect(chk.centralDifference.n > 0n).toBe(true);
  });
});

describe('无唯一解网表：先解决基础诊断，拒绝发灵敏度', () => {
  it('浮支路（相容多解）抛出 not-unique 阻断', () => {
    const draft = buildFloatingBranchDraft();
    const net = buildNetlist(draft);
    const obs = nodeObservation(net, net.nodes[0].id);
    expect(() => computeSensitivity(net, [obs])).toThrow(SensitivityBlockedError);
    try {
      computeSensitivity(net, [obs]);
      throw new Error('应当抛错');
    } catch (e) {
      expect((e as SensitivityBlockedError).reason).toBe('not-unique');
    }
  });

  it('矛盾电压源（不相容）同样阻断', () => {
    const draft = buildConflictVDraft();
    const net = buildNetlist(draft);
    const obs = nodeObservation(net, net.nodes[0].id);
    expect(() => computeSensitivity(net, [obs])).toThrow(/唯一精确解/);
  });

  it('空选择阻断', () => {
    const net = dividerNet();
    const obs = nodeObservation(net, midNodeId());
    expect(() => computeSensitivity(net, [obs], ['NO_SUCH_R'])).toThrow(SensitivityBlockedError);
  });
});

describe('512 只电阻网格：两个规模场景的真实计算量', () => {
  const draft = generateResistorGridDraft();

  it('网格规模恰为 512 只电阻且基础解唯一', () => {
    const net = buildNetlist(draft);
    expect(net.branches.filter((b) => b.kind === 'R')).toHaveLength(
      (GRID_512_ROWS + 1) * GRID_512_COLS + GRID_512_ROWS * (GRID_512_COLS + 1),
    );
    expect(net.branches.filter((b) => b.kind === 'R')).toHaveLength(512);
    const report = solveDraft(draft);
    expect(report.status).toBe('unique');
    // 电压源把左下角钳到 10V。
    const driven = net.portNode.get(`j:${gridNodeJunctionId(0, 0)}`)!;
    expect(eq(report.nodes.find((n) => n.nodeId === driven)!.voltage.c, rat(10))).toBe(true);
  });

  it('512 电阻 × 1 探针：伴随法只有 1 个新增右端/1 个伴随量，输出全部 512 个偏导', () => {
    const net = buildNetlist(draft);
    const target = net.portNode.get(`j:${gridNodeJunctionId(6, 10)}`)!;
    const obs = nodeObservation(net, target);
    const rep = computeSensitivity(net, [obs], undefined, { method: 'adjoint', crossCheck: false });
    expect(rep.work.method).toBe('adjoint');
    expect(rep.work.newRightHandSides).toBe(1);
    expect(rep.work.adjointVectors).toBe(1);
    expect(rep.work.derivativeStates).toBe(0);
    expect(rep.work.coefficientStamps).toBe(512);
    expect(rep.work.backSubstitutions).toBe(2); // 基础解 + 1 伴随量
    const ranking = rep.ranking.get(obs.id)!;
    expect(ranking).toHaveLength(512);
    // 最敏感的电阻偏导非零，且排序按绝对值降序。
    expect(!isZero(ranking[0].dydR)).toBe(true);
    for (let i = 1; i < ranking.length; i++) {
      expect(absCmp(ranking[i - 1].dydR, ranking[i].dydR) >= 0).toBe(true);
    }
    // 自动选型同样选伴随。
    const auto = computeSensitivity(net, [obs], undefined, { crossCheck: false });
    expect(auto.work.method).toBe('adjoint');
  }, 180000);

  it('1 只电阻 × 64 探针：前向法只有 1 个导数状态，64 个观测各得该偏导', () => {
    const net = buildNetlist(draft);
    const probeNodes = net.nodes.filter((n) => !n.isGround).slice(0, 64);
    expect(probeNodes).toHaveLength(64);
    const obs = probeNodes.map((n) => nodeObservation(net, n.id));
    const rId = gridHorizontalResistorId(6, 10);
    const rep = computeSensitivity(net, obs, [rId], { method: 'forward', crossCheck: false });
    expect(rep.work.method).toBe('forward');
    expect(rep.work.newRightHandSides).toBe(1);
    expect(rep.work.derivativeStates).toBe(1);
    expect(rep.work.adjointVectors).toBe(0);
    expect(rep.work.backSubstitutions).toBe(2); // 基础解 + 1 导数状态
    for (const o of obs) {
      const e = rep.entries.get(o.id)!.get(rId)!;
      expect(e).toBeTruthy();
      expect(typeof e.dydR.n).toBe('bigint');
    }
    const auto = computeSensitivity(net, obs, [rId], { crossCheck: false });
    expect(auto.work.method).toBe('forward');
  }, 180000);
});

describe('草稿副本工具：扰动与原电路隔离', () => {
  it('draftWithResistorValues 只改副本', () => {
    const draft = buildBasicDividerDraft();
    const copy = draftWithResistorValues(draft, [{ compId: 'R1', valueText: '1234/5' }]);
    expect(copy.components.find((c) => c.id === 'R1')!.value).toBe('1234/5');
    expect(draft.components.find((c) => c.id === 'R1')!.value).toBe('1000');
    expect(copy).not.toBe(draft);
  });

  it('computeSensitivityFromDraft 与组网表后调用等价', () => {
    const draft = buildBasicDividerDraft();
    const net = buildNetlist(draft);
    const obs = nodeObservation(net, midNodeId());
    const a = computeSensitivityFromDraft(draft, [obs], ['R1'], { crossCheck: false });
    const b = computeSensitivity(net, [obs], ['R1'], { crossCheck: false });
    expect(eq(
      a.entries.get(obs.id)!.get('R1')!.dydR,
      b.entries.get(obs.id)!.get('R1')!.dydR,
    )).toBe(true);
  });
});

// ---- 测试辅助 ----
function absRat(a: { n: bigint; d: bigint }, b: { n: bigint; d: bigint }): number {
  // 比较 |a-b| 的大小等级（仅测试内用 number 即可，值都很小）。
  const num = Number(a.n) / Number(a.d) - Number(b.n) / Number(b.d);
  return Math.abs(num);
}
function absCmp(a: { n: bigint; d: bigint }, b: { n: bigint; d: bigint }): number {
  const x = Math.abs(Number(a.n) / Number(a.d));
  const y = Math.abs(Number(b.n) / Number(b.d));
  return x === y ? 0 : x > y ? 1 : -1;
}
