// @vitest-environment jsdom
import { describe, it, expect } from 'vitest';
import 'fake-indexeddb/auto';
import { createRoot } from 'react-dom/client';
import { act } from 'react-dom/test-utils';
import App from './App';

async function waitFor(pred: () => boolean, timeout = 15000, label = 'condition'): Promise<void> {
  const start = Date.now();
  while (Date.now() - start < timeout) {
    if (pred()) return;
    await new Promise((r) => setTimeout(r, 40));
  }
  throw new Error(`等待超时: ${label}`);
}

function clickButtonByText(text: string): HTMLButtonElement {
  const btn = [...document.querySelectorAll('button')].find((b) =>
    (b.textContent ?? '').includes(text),
  ) as HTMLButtonElement | undefined;
  if (!btn) throw new Error(`找不到按钮: ${text}`);
  return btn;
}

/** 在包含关键字的 label 内勾选 checkbox。 */
async function checkLabelContaining(text: string): Promise<void> {
  const label = [...document.querySelectorAll('label.check-label')].find((l) =>
    (l.textContent ?? '').includes(text),
  ) as HTMLLabelElement | undefined;
  if (!label) throw new Error(`找不到选项: ${text}`);
  const input = label.querySelector('input[type=checkbox]') as HTMLInputElement;
  await act(async () => { input.click(); });
}

/** 勾选电阻参数区的指定 id（参数行文本含 “R1 · 1000Ω”，区别于电流观测）。 */
async function checkResistorParam(id: string): Promise<void> {
  const label = [...document.querySelectorAll('label.check-label')].find((l) =>
    (l.textContent ?? '').includes(`${id} ·`),
  ) as HTMLLabelElement | undefined;
  if (!label) throw new Error(`找不到电阻参数: ${id}`);
  const input = label.querySelector('input[type=checkbox]') as HTMLInputElement;
  await act(async () => { input.click(); });
}

describe('直流灵敏度页 DOM 端到端（基础分压）', () => {
  it('选观测与电阻 → 雅可比 → 盖章溯源 → 扰动双列 → 等比例同调', async () => {
    const container = document.createElement('div');
    document.body.appendChild(container);
    await act(async () => { createRoot(container).render(<App />); });

    await act(async () => { clickButtonByText('直流灵敏度').click(); });
    await waitFor(() => container.textContent?.includes('直流灵敏度检查器') ?? false, 5000, '灵敏度页');
    expect(container.textContent).toContain('基础解唯一');

    // 观测：分压中点节点 N1（5V）+ 下电阻 R2 的同向电流（覆盖自身分母显式项）。
    await checkLabelContaining('（N1）');
    await checkLabelContaining('电阻 R2 1kΩ 同向电流');
    // 电阻 R1、R2（参数行带 “id ·”）。
    await checkResistorParam('R1');
    await checkResistorParam('R2');

    await act(async () => { clickButtonByText('计算灵敏度').click(); });
    await waitFor(() => container.textContent?.includes('真实求解工作量') ?? false, 10000, '结果区');
    // 题面基准偏导 ±1/400 V/Ω 与归一 ±1/2。
    expect(container.textContent).toContain('1/400');
    expect(container.textContent).toContain('-1/400');
    expect(container.textContent).toContain('1/2');
    expect(container.textContent).toContain('-1/2');
    // 双方向复核默认开启且全部相等。
    expect(container.textContent).toContain('全部精确相等 = true');

    // 在“R2 同向电流”观测分区内点击 R2，进入含自身分母显式项的盖章溯源。
    const currentSection = [...document.querySelectorAll('.panel-section')].find((s) =>
      (s.textContent ?? '').includes('同向电流 i（p→q）（单位 A/Ω）'),
    ) as HTMLElement | undefined;
    if (!currentSection) throw new Error('找不到 R2 电流观测分区');
    const r2Link = [...currentSection.querySelectorAll('button')].find((b) =>
      (b.textContent ?? '').includes('R2 1kΩ'),
    ) as HTMLButtonElement;
    await act(async () => { r2Link.click(); });
    await waitFor(() => container.textContent?.includes('盖章溯源') ?? false, 5000, '溯源区');
    expect(container.textContent).toContain('(Vp−Vq)/R²');
    expect(container.textContent).toContain('前向法右端');
    expect(container.textContent).toContain('-1/200000');

    // 展开折叠的“扰动实验”分区（默认收起），再操作其下拉框。
    const pertHeader = [...document.querySelectorAll('.panel-section-head')].find((h) =>
      (h.textContent ?? '').includes('扰动实验'),
    ) as HTMLElement | undefined;
    if (!pertHeader) throw new Error('找不到扰动实验分区');
    await act(async () => { pertHeader.click(); });

    // 扰动区：目标观测选回中点电位（第一个 select），目标电阻选 R2（第二个 select）。
    const selects = [...document.querySelectorAll('.panel-section select')] as HTMLSelectElement[];
    expect(selects.length).toBeGreaterThanOrEqual(2);
    await act(async () => {
      selects[0].value = selects[0].options[0].value; // 第一个观测：节点 N1 电位
      selects[0].dispatchEvent(new Event('change', { bubbles: true }));
      selects[1].value = 'R2';
      selects[1].dispatchEvent(new Event('change', { bubbles: true }));
    });

    // 送 +1% 扰动：双列展示，实际变化 5/201，且明确不是精确预测。
    await act(async () => { clickButtonByText('送小扰动并重新求值').click(); });
    await waitFor(() => container.textContent?.includes('实际变化') ?? false, 5000, '扰动双列');
    expect(container.textContent).toContain('5/201');
    expect(container.textContent).toContain('1/40');
    expect(container.textContent).toContain('不冒称导数精确预测');

    // 等比例同调：中点严格保持 5V。
    await act(async () => { clickButtonByText('只电阻同调后重解').click(); });
    await waitFor(() => container.textContent?.includes('严格不变') ?? false, 5000, '同调结果');

    // 原草稿电阻未被修改（检查页仍显示 1000）。
    await act(async () => { clickButtonByText('检查/探针').click(); });
    expect(container.textContent).toContain('1000');
  }, 30000);
});
