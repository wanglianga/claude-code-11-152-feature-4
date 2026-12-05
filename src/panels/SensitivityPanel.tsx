/**
 * “直流灵敏度”页：
 * - 在基础网表唯一精确解上选择观测（节点电位/元件电流）与正电阻参数；
 * - 前向法（少电阻×多观测）与伴随法（多电阻×少观测）两路可自动选型或手动切换，
 *   显式列出新增右端、回代、伴随量/导数状态与系数准备的真实工作量；
 * - 带单位雅可比表 + 归一值 (R/y)·dy/dR（y=0 标“未定义”）；
 * - 热图项点击后沿电导盖章溯源到 ∂A/∂R 单元格、前向右端与 (∂c/∂R)ᵀx 显式项；
 * - 扰动实验另开一次完整求解，双列对照线性预测与实际变化；中心差分只作趋势检查。
 * 本页不修改原草稿任何电阻值。
 */
import { useMemo, useState } from 'react';
import { useWorkbench } from '../state/Workbench';
import { Section, Badge, DataTable, RatView } from '../components/ui';
import { Rat, parseRat, fracString, toNumber, isZero } from '../core/rational';
import {
  computeSensitivity,
  nodeObservation,
  branchObservation,
  explainEntry,
  runPerturbation,
  runJointPerturbation,
  centralDifferenceCheck,
  SensitivityBlockedError,
  type SensitivityReport,
  type SensitivityMethod,
  type Observation,
  type TraceDetail,
  type PerturbationResult,
  type DifferenceCheck,
} from '../core/sensitivity';
import { gridHorizontalResistorId } from '../core/samples';

interface BusyState {
  busy: boolean;
  error: string | null;
}

/** 草稿内容签名：数值/连接任一变化即改变，用来让旧灵敏度报告失效。 */
function draftSignature(draft: ReturnType<typeof useWorkbench>['draft']): string {
  return JSON.stringify(draft);
}

export default function SensitivityPanel() {
  const wb = useWorkbench();
  const solve = wb.solve;

  const [obsIds, setObsIds] = useState<string[]>([]);
  const [resistorFilter, setResistorFilter] = useState('');
  const [resistorIds, setResistorIds] = useState<string[]>([]);
  const [method, setMethod] = useState<SensitivityMethod>('auto');
  const [crossCheck, setCrossCheck] = useState(true);
  const [report, setReport] = useState<SensitivityReport | null>(null);
  const [state, setState] = useState<BusyState>({ busy: false, error: null });
  const [trace, setTrace] = useState<{ obsId: string; resistorId: string; detail: TraceDetail } | null>(null);
  const [reportSig, setReportSig] = useState('');

  const sig = useMemo(() => draftSignature(wb.draft), [wb.draft]);

  // 全部可选观测（hook 不得放在条件 return 之后；solve 失败时为空数组）。
  const allObservations: Observation[] = useMemo(() => {
    if (!solve.ok) return [];
    const net = solve.report.netlist;
    const nodes = net.nodes.filter((n) => !n.isGround).map((n) => nodeObservation(net, n.id));
    const branches = net.branches.map((b) => branchObservation(net, b.id));
    return [...nodes, ...branches];
  }, [solve, sig]);

  if (!solve.ok) {
    return (
      <div className="panel-scroll">
        <div className="error-box big">
          <div className="result-title bad-text">网表构建失败，灵敏度检查器不可用</div>
          <pre className="error-pre">{solve.error}</pre>
        </div>
      </div>
    );
  }
  const base = solve.report;
  const net = base.netlist;
  const allResistors = net.branches.filter((b) => b.kind === 'R');

  const obsById = new Map(allObservations.map((o) => [o.id, o]));
  const selectedObs = obsIds.map((id) => obsById.get(id)!).filter(Boolean);
  const filteredResistors = allResistors.filter(
    (b) => b.id.includes(resistorFilter) || b.name.includes(resistorFilter),
  );

  const uniqueBlocked = base.status !== 'unique';
  // 大规模选择默认关闭双方向复核（512×64 全跑两路上分钟级），仍可手动开启。
  const recommendCross = selectedObs.length * Math.max(1, resistorIds.length) <= 256 &&
    base.matrixInfo.totalUnknowns <= 80;
  const effectiveCross = crossCheck && recommendCross;

  const toggle = (list: string[], id: string, setter: (v: string[]) => void) => {
    setter(list.includes(id) ? list.filter((x) => x !== id) : [...list, id]);
    setReport(null);
  };

  const runCompute = async () => {
    if (selectedObs.length === 0 || resistorIds.length === 0) {
      setState({ busy: false, error: '请至少选择 1 个观测与 1 只电阻。' });
      return;
    }
    setState({ busy: true, error: null });
    await new Promise((r) => setTimeout(r, 60)); // 让 spinner 先绘制
    try {
      const rep = computeSensitivity(net, selectedObs, resistorIds, { method, crossCheck: effectiveCross });
      setReport(rep);
      setReportSig(sig);
      setTrace(null);
      setState({ busy: false, error: null });
    } catch (e) {
      setState({
        busy: false,
        error: e instanceof SensitivityBlockedError
          ? e.message
          : e instanceof Error ? e.message : String(e),
      });
    }
  };

  const selectGridScenario = (kind: 'many-r' | 'many-obs') => {
    const isGrid = allResistors.some((b) => b.id.startsWith('RH_') || b.id.startsWith('RV_'));
    if (!isGrid) {
      wb.loadGridDraft(); // 载入后再次点击本按钮即套用对应场景
      return;
    }
    if (kind === 'many-r') {
      // 512 电阻 × 1 探针：选网格中心一个节点 + 全部电阻。
      const mid = net.nodes.filter((n) => !n.isGround)[Math.floor(net.nodes.length / 2)];
      setObsIds([nodeObservation(net, mid.id).id]);
      setResistorIds(allResistors.map((b) => b.id));
      setMethod('adjoint');
      setCrossCheck(false);
    } else {
      // 1 电阻 × 64 探针：前 64 个非地节点 + 中心一只电阻。
      const probes = net.nodes.filter((n) => !n.isGround).slice(0, 64);
      setObsIds(probes.map((n) => nodeObservation(net, n.id).id));
      const rId = gridHorizontalResistorId(6, 10);
      setResistorIds(allResistors.some((b) => b.id === rId)
        ? [rId]
        : [allResistors[Math.floor(allResistors.length / 2)].id]);
      setMethod('forward');
      setCrossCheck(false);
    }
    setReport(null);
  };

  return (
    <div className="panel-scroll">
      <Section title="直流灵敏度检查器 · 工作点与前置条件" defaultOpen>
        <p className="muted small">
          把 MNA 方程写成 A(R)x=b(R)，参数导数满足 A·(∂x/∂R)=∂b/∂R−(∂A/∂R)x；
          测量 y=c(R)ᵀx 还要加 (∂c/∂R)ᵀx。正式导数全部由精确分数方程得到，
          中心差分仅作趋势交叉检查。检查器<b>不修改原电阻值</b>，扰动在草稿副本上另开一次求解。
        </p>
        {uniqueBlocked ? (
          <div className="error-box">
            <div className="result-title bad-text">基础网表无唯一精确解，灵敏度未定义</div>
            <p className="small">
              当前状态为 <b>{base.status === 'multiple' ? '相容多解（含自由参数）' : '不相容（冲突）'}</b>。
              不能对任取自由项的解发灵敏度：请先到“求解报告”页处理自由参数/冲突诊断
              （{base.conflicts.length > 0 ? base.conflicts.map((c) => c.title).join('；') : '浮动域/电流分配自由度'}），
              使基础解唯一后再回本页。
            </p>
            <button className="btn secondary small-btn" onClick={() => wb.setTab('solve')}>前往求解报告处理诊断 →</button>
          </div>
        ) : (
          <div className="status-banner status-ok">
            <Badge tone="ok">基础解唯一</Badge>
            <span>
              {net.nodes.length} 个电气节点、{allResistors.length} 只正电阻；
              MNA 阶数 {base.matrixInfo.totalUnknowns}（电位 {base.matrixInfo.voltageUnknowns} + 源电流 {base.matrixInfo.sourceCurrentUnknowns}）。
            </span>
          </div>
        )}
        <div className="button-row">
          <button className="btn secondary small-btn" onClick={() => selectGridScenario('many-r')}>
            载入/套用 512R×1 探针（伴随法场景）
          </button>
          <button className="btn secondary small-btn" onClick={() => selectGridScenario('many-obs')}>
            载入/套用 1R×64 探针（前向法场景）
          </button>
        </div>
      </Section>

      {!uniqueBlocked && (
        <>
          <Section title={`① 选择观测（已选 ${selectedObs.length}）：节点电位 V / 元件电流 A`} defaultOpen>
            <ObservationPicker
              observations={allObservations}
              selected={obsIds}
              onToggle={(id) => toggle(obsIds, id, setObsIds)}
              onAll={(ids) => { setObsIds(ids); setReport(null); }}
            />
            <p className="muted small">
              电流观测严格按元件 p→q 正方向与 A/Ω 解释；换成电压源电流时方向相反（负值）需重新阅读，
              不会复用节点电位的 V/Ω 含义。
            </p>
          </Section>

          <Section title={`② 选择电阻参数（已选 ${resistorIds.length}/${allResistors.length}）`} defaultOpen>
            <div className="editor-row">
              <input
                className="input mono"
                placeholder="按 id/名称过滤，如 RH_6、R2"
                value={resistorFilter}
                onChange={(e) => setResistorFilter(e.target.value)}
              />
            </div>
            <div className="button-row">
              <button className="btn ghost small-btn" onClick={() => { setResistorIds(allResistors.map((b) => b.id)); setReport(null); }}>全选</button>
              <button className="btn ghost small-btn" onClick={() => { setResistorIds([]); setReport(null); }}>清空</button>
            </div>
            <div className="check-scroll">
              {filteredResistors.map((b) => (
                <label key={b.id} className="check-label">
                  <input
                    type="checkbox"
                    checked={resistorIds.includes(b.id)}
                    onChange={() => toggle(resistorIds, b.id, setResistorIds)}
                  />
                  <span className="mono">{b.name}</span>
                  <span className="muted small">{b.id} · {b.valueText}Ω</span>
                </label>
              ))}
              {filteredResistors.length === 0 && <p className="muted small">无匹配电阻。</p>}
            </div>
          </Section>

          <Section title="③ 求解方向与计算" defaultOpen>
            <div className="editor-row">
              <label>方向</label>
              <div className="segmented">
                {(['auto', 'forward', 'adjoint'] as const).map((m) => (
                  <button
                    key={m}
                    className={`seg-btn ${method === m ? 'active' : ''}`}
                    onClick={() => setMethod(m)}
                  >
                    {m === 'auto' ? '自动选型' : m === 'forward' ? '前向法' : '伴随法'}
                  </button>
                ))}
              </div>
            </div>
            <p className="muted small">
              前向法逐参数解导数状态（右端数=电阻数），适合少电阻×多观测；
              伴随法逐观测解 Aᵀλ=c（右端数=观测数）再汇集 λᵀ 右端，适合多电阻×少观测。
            </p>
            <label className="check-label">
              <input
                type="checkbox"
                checked={effectiveCross}
                disabled={!recommendCross}
                onChange={(e) => setCrossCheck(e.target.checked)}
              />
              用另一方向复核全部偏导精确相等
              {!recommendCross && <span className="muted small">（大规模选择已自动关闭，可在小规模时开启）</span>}
            </label>
            <div className="button-row">
              <button className="btn primary" disabled={state.busy} onClick={() => void runCompute()}>
                {state.busy ? '精确分数求解中…' : '计算灵敏度（雅可比）'}
              </button>
            </div>
            {state.busy && <div className="loading-line">正在做 LU 分解、回代与盖章汇集</div>}
            {state.error && <div className="error-box"><pre className="error-pre">{state.error}</pre></div>}
          </Section>
        </>
      )}

      {report && reportSig === sig && (
        <SensitivityResults
          report={report}
          trace={trace}
          onTrace={(obsId, resistorId) => setTrace({ obsId, resistorId, detail: explainEntry(net, report, obsId, resistorId) })}
          onClearTrace={() => setTrace(null)}
        />
      )}
    </div>
  );
}

// ---------------- 观测选择器 ----------------

function ObservationPicker({
  observations,
  selected,
  onToggle,
  onAll,
}: {
  observations: Observation[];
  selected: string[];
  onToggle: (id: string) => void;
  onAll: (ids: string[]) => void;
}) {
  const nodes = observations.filter((o) => o.kind === 'node-voltage');
  const branches = observations.filter((o) => o.kind === 'branch-current');
  return (
    <div>
      <div className="button-row">
        <button className="btn ghost small-btn" onClick={() => onAll(observations.map((o) => o.id))}>全选</button>
        <button className="btn ghost small-btn" onClick={() => onAll([])}>清空</button>
        <button className="btn ghost small-btn" onClick={() => onAll(nodes.slice(0, 64).map((o) => o.id))}>前 64 个节点</button>
      </div>
      <h4 className="pick-title">节点电位（V）</h4>
      <div className="check-scroll">
        {nodes.map((o) => (
          <label key={o.id} className="check-label">
            <input type="checkbox" checked={selected.includes(o.id)} onChange={() => onToggle(o.id)} />
            <span>{o.label}</span>
          </label>
        ))}
      </div>
      <h4 className="pick-title">元件同向电流（A，p→q）</h4>
      <div className="check-scroll">
        {branches.map((o) => (
          <label key={o.id} className="check-label">
            <input type="checkbox" checked={selected.includes(o.id)} onChange={() => onToggle(o.id)} />
            <span>{o.label}</span>
          </label>
        ))}
      </div>
    </div>
  );
}

// ---------------- 结果区 ----------------

function SensitivityResults({
  report,
  trace,
  onTrace,
  onClearTrace,
}: {
  report: SensitivityReport;
  trace: { obsId: string; resistorId: string; detail: TraceDetail } | null;
  onTrace: (obsId: string, resistorId: string) => void;
  onClearTrace: () => void;
}) {
  const wb = useWorkbench();
  const [pertFraction, setPertFraction] = useState('1/100');
  const [pertTarget, setPertTarget] = useState<{ obsId: string; resistorId: string } | null>(null);
  const [perturbation, setPerturbation] = useState<PerturbationResult | null>(null);
  const [diffH, setDiffH] = useState('1/100');
  const [diff, setDiff] = useState<DifferenceCheck | null>(null);
  const [jointFraction, setJointFraction] = useState('1/10');
  const [joint, setJoint] = useState<ReturnType<typeof runJointPerturbation> | null>(null);
  const [expError, setExpError] = useState<string | null>(null);
  const [expBusy, setExpBusy] = useState<string | null>(null);

  const w = report.work;
  const firstObs = report.observations[0];
  const targetObs = pertTarget?.obsId ?? firstObs.id;
  const targetR = pertTarget?.resistorId ?? report.resistorBranches[0].id;

  // 大规模网格上单次完整重解可能耗时数十秒，统一用异步忙碌指示，避免界面假死。
  const runExperiment = async (kind: 'pert' | 'diff' | 'joint', fn: () => void) => {
    setExpError(null);
    setExpBusy(kind === 'pert' ? '扰动重解' : kind === 'diff' ? '差分重解' : '等比例同调重解');
    await new Promise((r) => setTimeout(r, 30));
    try {
      fn();
    } catch (e) {
      setExpError(e instanceof Error ? e.message : String(e));
    } finally {
      setExpBusy(null);
    }
  };

  const runPert = () =>
    void runExperiment('pert', () =>
      setPerturbation(runPerturbation(wb.draft, report, targetObs, targetR, parseRat(pertFraction))));

  const runDiff = () =>
    void runExperiment('diff', () =>
      setDiff(centralDifferenceCheck(wb.draft, report, targetObs, targetR, parseRat(diffH))));

  const runJoint = () =>
    void runExperiment('joint', () =>
      setJoint(runJointPerturbation(
        wb.draft,
        report,
        firstObs.id,
        report.resistorBranches.map((b) => b.id),
        parseRat(jointFraction),
      )));

  return (
    <>
      <Section title="④ 真实求解工作量（不是图上颜色计数）" defaultOpen>
        <div className="stat-grid">
          <Stat label="求解方向" value={w.method === 'forward' ? '前向法' : '伴随法'} sub={`矩阵阶数 ${w.matrixOrder}`} />
          <Stat label="真正新增右端" value={w.newRightHandSides} sub={w.method === 'forward' ? '每电阻 1 个导数状态右端' : '每观测 1 个 Aᵀλ=c 右端'} />
          <Stat label="回代总次数" value={w.backSubstitutions} sub={`含基础解 ${w.baseSolve} 次；回代分数运算 ${w.backSubOps}`} />
          <Stat label={w.method === 'forward' ? '导数状态 dx' : '伴随量 λ'} value={w.method === 'forward' ? w.derivativeStates : w.adjointVectors} sub={w.method === 'forward' ? '逐参数 A·dx=−(∂A/∂R)x' : '逐观测 Aᵀλ=c'} />
          <Stat label="系数准备盖章" value={`${w.coefficientStamps} 个 / ${w.stampCells} 格`} sub="∂A/∂R 电导盖章非零单元格" />
          <Stat label="λᵀ 右端点积" value={w.dotProducts} sub={`准备运算 ${w.prepOps}；汇集运算 ${w.assemblyOps}`} />
          <Stat label="LU 分解分数运算" value={w.factorOps} sub={`行交换 ${w.factorRowSwaps}；${w.factorMs} ms`} />
          <Stat label="分数运算合计" value={w.rationalOpsTotal} sub="分解 + 回代 + 系数准备/汇集" />
        </div>
        {report.crossCheck ? (
          <div className={`check-item ${report.crossCheck.allEqual ? 'check-ok' : 'check-bad'}`}>
            <span className="check-mark">{report.crossCheck.allEqual ? '✓' : '✗'}</span>
            <span>
              另一方向（{report.crossCheck.otherMethod.method === 'forward' ? '前向法' : '伴随法'}）独立求解：
              {report.crossCheck.checkedPairs} 对偏导与显式项全部精确相等 = {String(report.crossCheck.allEqual)}
            </span>
          </div>
        ) : (
          <p className="muted small">本次未开启双方向复核（大规模选择）；两方向实现均在核心内，可小规模开启核对。</p>
        )}
      </Section>

      {report.observations.map((obs) => {
        const ranking = report.ranking.get(obs.id)!;
        const maxAbs = Math.max(...ranking.map((e) => Math.abs(toNumber(e.dydR))), 1e-30);
        return (
          <Section key={obs.id} title={`⑤ 雅可比热图：${obs.label}（单位 ${obs.unit}/Ω）`} defaultOpen>
            <p className="muted small">
              色块按 ∂y/∂R 的符号与相对幅值着色（红正蓝负，仅用浮点定色）；精确分数见下表与点击溯源。
              点击任一色块沿电导盖章查看导数来源。
            </p>
            <div className="heat-strip">
              {ranking.map((e) => (
                <button
                  key={e.resistorId}
                  className={`heat-cell ${heatClass(e.dydR, maxAbs)} ${trace?.obsId === obs.id && trace.resistorId === e.resistorId ? 'heat-sel' : ''}`}
                  title={`${e.resistorName}：∂y/∂R = ${fracString(e.dydR)} ${obs.unit}/Ω；归一 ${e.normalized === null ? '未定义(y=0)' : fracString(e.normalized)}`}
                  onClick={() => onTrace(obs.id, e.resistorId)}
                >
                  <span className="heat-cell-id">{shortName(e.resistorId)}</span>
                </button>
              ))}
            </div>
            <DataTable
              head={['排名', '电阻 R', '当前值 y', '∂y/∂R（带单位）', '归一值 (R/y)·∂y/∂R', '显式项 (∂c/∂R)ᵀx']}
              rows={ranking.slice(0, 12).map((e, i) => [
                <span key="rk" className="mono">{i + 1}</span>,
                <button key="r" className="link-btn" onClick={() => onTrace(obs.id, e.resistorId)}>{e.resistorName}</button>,
                <RatView key="y" r={e.y} unit={obs.unit} />,
                <RatView key="d" r={e.dydR} unit={`${obs.unit}/Ω`} strong />,
                e.normalized === null
                  ? <Badge key="n" tone="warn">y=0，未定义</Badge>
                  : <RatView key="n" r={e.normalized} />,
                isZero(e.explicitCTerm)
                  ? <span key="c" className="muted small">0</span>
                  : <RatView key="c" r={e.explicitCTerm} unit={`${obs.unit}/Ω`} />,
              ])}
            />
            <p className="muted small">表中仅列前 12 行；全部 {ranking.length} 个偏导均在热图与报告条目内，未截断计算。</p>
          </Section>
        );
      })}

      {trace && (
        <Section title={`⑥ 盖章溯源：${trace.detail.entry.resistorName} → ${report.observations.find((o) => o.id === trace.obsId)!.label}`} defaultOpen>
          <TraceView detail={trace.detail} />
          <button className="btn ghost small-btn" onClick={onClearTrace}>关闭溯源</button>
        </Section>
      )}

      <Section title="⑦ 扰动实验（草稿副本另开一次完整求解，不改原电阻）" defaultOpen={false}>
        <div className="editor-row">
          <label>目标观测</label>
          <select
            className="input"
            value={targetObs}
            onChange={(e) => setPertTarget({ obsId: e.target.value, resistorId: targetR })}
          >
            {report.observations.map((o) => <option key={o.id} value={o.id}>{o.label}</option>)}
          </select>
        </div>
        <div className="editor-row">
          <label>目标电阻</label>
          <select
            className="input"
            value={targetR}
            onChange={(e) => setPertTarget({ obsId: targetObs, resistorId: e.target.value })}
          >
            {report.resistorBranches.map((b) => <option key={b.id} value={b.id}>{b.name}（{b.id}）</option>)}
          </select>
        </div>
        <div className="editor-row">
          <label>相对扰动 ΔR/R</label>
          <input className="input mono" value={pertFraction} onChange={(e) => setPertFraction(e.target.value)} />
          <span className="unit-tag">如 1/100、-1/100</span>
        </div>
        <div className="button-row">
          <button className="btn primary small-btn" disabled={expBusy !== null} onClick={runPert}>
            {expBusy === '扰动重解' ? '重新求解中…' : '送小扰动并重新求值'}
          </button>
          <button className="btn secondary small-btn" disabled={expBusy !== null} onClick={runDiff}>中心差分趋势检查</button>
          <input className="input mono pert-h" value={diffH} onChange={(e) => setDiffH(e.target.value)} aria-label="差分步长 h" title="差分步长 h=ΔR/R" />
        </div>
        {expBusy && <div className="loading-line">{expBusy}（精确分数 LU，大规模网格可能需数十秒）</div>}
        {expError && <div className="error-box"><pre className="error-pre">{expError}</pre></div>}

        {perturbation && (
          <div className="dual-grid">
            <div className="dual-card">
              <h4>线性预测（导数外推，一阶）</h4>
              <p className="small muted">Δy≈(∂y/∂R)·ΔR，ΔR=<span className="mono">{fracString(perturbation.deltaR)} Ω</span></p>
              <div className="dual-line">预测变化：<RatView r={perturbation.predictedChange} unit={perturbation.observation.unit} strong /></div>
              <div className="dual-line">预测值：<RatView r={perturbation.linearPrediction} unit={perturbation.observation.unit} /></div>
            </div>
            <div className="dual-card dual-real">
              <h4>实际变化（扰动后重新精确求解）</h4>
              <p className="small muted">新电阻 R(1+f) 上的完整 MNA 解，非线性真值</p>
              <div className="dual-line">实际变化：<RatView r={perturbation.actualChange} unit={perturbation.observation.unit} strong /></div>
              <div className="dual-line">实际值：<RatView r={perturbation.perturbedY} unit={perturbation.observation.unit} /></div>
            </div>
          </div>
        )}
        {perturbation && (
          <p className="muted small">
            实际−预测残差 = <span className="mono">{fracString(perturbation.residual)} {perturbation.observation.unit}</span>。
            有限百分比扰动下残差一般非 0：这是线性化的固有截断，<b>不冒称导数精确预测，也不是公差最坏界</b>；
            想要精确导数请看上方方程解出的 ∂y/∂R。
          </p>
        )}
        {diff && (
          <>
            <DataTable
              head={['解析导数（方程）', '前向差分 O(h)', '中心差分 O(h²)', '步长 h']}
              rows={[[
                <RatView key="a" r={diff.analytic} unit={`${diff.observation.unit}/Ω`} strong />,
                <RatView key="f" r={diff.forwardDifference} unit={`${diff.observation.unit}/Ω`} />,
                <RatView key="c" r={diff.centralDifference} unit={`${diff.observation.unit}/Ω`} />,
                <span key="h" className="mono">{fracString(diff.h)}</span>,
              ]]}
            />
            <p className="muted small">差分只作趋势交叉检查：中心差分比前向差分更接近解析值，但有限 h 下不相等，正式导数仍以方程解为准。</p>
          </>
        )}

        <div className="editor-row joint-row">
          <label>等比例同调</label>
          <input className="input mono" value={jointFraction} onChange={(e) => setJointFraction(e.target.value)} />
          <button className="btn secondary small-btn" disabled={expBusy !== null} onClick={runJoint}>
            {expBusy === '等比例同调重解' ? '重解中…' : `全部 ${report.resistorBranches.length} 只电阻同调后重解`}
          </button>
        </div>
        {joint && (
          <div className="result-box">
            <div className="result-title">等比例同调结果（{fracString(joint.fraction)}）</div>
            <div className="dual-line">基础值：<RatView r={joint.baseY} unit={joint.observation.unit} /></div>
            <div className="dual-line">同调后：<RatView r={joint.perturbedY} unit={joint.observation.unit} /></div>
            <div className="dual-line">
              变化：<RatView r={joint.change} unit={joint.observation.unit} />
              {isZero(joint.change) && <Badge tone="ok">严格不变（如分压中点保持 5V）</Badge>}
            </div>
          </div>
        )}
        <p className="muted small">删元件或短接是换拓扑（方程维数/连通性改变），不能用把 R 导数乘一个大数来模拟；本检查器拒绝把电阻扰动到非正。</p>
      </Section>
    </>
  );
}

// ---------------- 盖章溯源明细 ----------------

function TraceView({ detail }: { detail: TraceDetail }) {
  const e = detail.entry;
  return (
    <div className="trace-box">
      <div className="trace-summary">
        <Badge tone="info">∂g/∂R = {fracString(detail.dGdR)} S/Ω</Badge>
        <Badge tone={isZero(e.explicitCTerm) ? 'muted' : 'warn'}>
          (∂c/∂R)ᵀx = {fracString(e.explicitCTerm)}
        </Badge>
        <Badge tone="muted">λᵀ∂b/∂R = {fracString(e.explicitBTerm)}（R 不进 b）</Badge>
      </div>
      <p className="small formula">{detail.formulaText}</p>
      <DataTable
        head={['∂A/∂R 盖章单元格', '系数 ∂g/∂R 符号', '工作点 x（V 或 A）', '伴随量 λ']}
        rows={detail.cells.map((cell, i) => [
          <span key="role" className="mono small">{cell.role}</span>,
          <span key="coef" className="mono small">{fracString(cell.coef)}</span>,
          <RatView key="x" r={detail.workingValues[i].x} />,
          <RatView key="l" r={detail.workingValues[i].lambda} />,
        ])}
      />
      <h4 className="pick-title">前向法右端 −(∂A/∂R)x（逐参数解 A·dx=该右端）</h4>
      <DataTable
        head={['KCL/约束行', '右端值']}
        rows={detail.forwardRhs.map((r) => [
          <span key="k" className="mono small">{r.rowLabel}</span>,
          <RatView key="v" r={r.value} />,
        ])}
      />
      <p className="small explicit-note">{detail.explicitCText}</p>
      <div className="result-box">
        <div className="result-line">
          电导盖章贡献 cᵀdx（= −λᵀ(∂A/∂R)x）：<RatView r={e.stampTerm} />
        </div>
        <div className="result-line">
          显式测量项 (∂c/∂R)ᵀx：<RatView r={e.explicitCTerm} />
        </div>
        <div className="result-line">
          合计 ∂y/∂R：<RatView r={e.dydR} strong />
          {e.normalized !== null && <> · 归一值 <RatView r={e.normalized} /></>}
        </div>
      </div>
    </div>
  );
}

// ---------------- 小工具 ----------------

function Stat({ label, value, sub }: { label: string; value: string | number; sub?: string }) {
  return (
    <div className="stat-card">
      <div className="stat-label">{label}</div>
      <div className="stat-value mono">{value}</div>
      {sub && <div className="stat-sub">{sub}</div>}
    </div>
  );
}

function shortName(id: string): string {
  if (id.startsWith('RH_') || id.startsWith('RV_')) return id.replace(/_/g, ',');
  return id.length > 8 ? id.slice(0, 8) : id;
}

function heatClass(dydR: Rat, maxAbs: number): string {
  const mag = Math.min(1, Math.abs(toNumber(dydR)) / maxAbs);
  if (isZero(dydR)) return 'heat-zero';
  return dydR.n < 0n ? `heat-neg heat-m${magBucket(mag)}` : `heat-pos heat-m${magBucket(mag)}`;
}

function magBucket(mag: number): number {
  if (mag >= 0.66) return 4;
  if (mag >= 0.4) return 3;
  if (mag >= 0.2) return 2;
  if (mag >= 0.05) return 1;
  return 0;
}
