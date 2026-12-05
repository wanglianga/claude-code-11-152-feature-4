import { describe, it, expect } from 'vitest';
import { rat, eq, R0, add, mul } from './rational';
import { luFactorize, luSolve, luSolveTranspose, residualCheck } from './linsolve';

describe('精确有理数 LU 分解与回代', () => {
  it('luSolve 解出的 x 精确满足 A x = b，且每个新增右端只回代一次', () => {
    //  2  1 | 3     x = 1, y = 1
    //  1 -1 | 0
    const A = [[rat(2), rat(1)], [rat(1), rat(-1)]];
    const b = [rat(3), rat(0)];
    const lu = luFactorize(A);
    const x = luSolve(lu, b);
    expect(eq(x[0], rat(1))).toBe(true);
    expect(eq(x[1], rat(1))).toBe(true);
    expect(residualCheck(A, b, x).every((r) => eq(r, R0))).toBe(true);
    expect(lu.stats.solves).toBe(1);

    // 同一分解再解一个新右端：不重新分解，回代计数 +1。
    const x2 = luSolve(lu, [rat(4), rat(5)]);
    // 2x+y=4, x-y=5 -> x=3, y=-2
    expect(eq(x2[0], rat(3))).toBe(true);
    expect(eq(x2[1], rat(-2))).toBe(true);
    expect(lu.stats.solves).toBe(2);
    expect(lu.stats.backSubOps).toBeGreaterThan(0);
  });

  it('luSolveTranspose 解出的 λ 精确满足 Aᵀλ = c（含触发主元交换的非对称阵）', () => {
    // 非对称且首列小主元，强制至少一次行交换，覆盖 λ=Pᵀw 置换还原。
    const A = [
      [rat(1, 100), rat(2), rat(0)],
      [rat(1), rat(3), rat(1)],
      [rat(0), rat(-1), rat(4)],
    ];
    const c = [rat(1), rat(-2), rat(3)];
    const lu = luFactorize(A);
    expect(lu.stats.rowSwaps).toBeGreaterThanOrEqual(1);
    const lambda = luSolveTranspose(lu, c);
    for (let i = 0; i < 3; i++) {
      let s = R0;
      for (let j = 0; j < 3; j++) s = add(s, mul(A[j][i], lambda[j])); // (Aᵀ)[i][j]=A[j][i]
      expect(eq(s, c[i])).toBe(true);
    }
    // 转置回代同样计入回代次数。
    expect(lu.stats.solves).toBe(1);
    // 与普通回代复用同一分解：解 A x = e0 也应成立。
    const e0 = [rat(1), R0, R0];
    const x = luSolve(lu, e0);
    expect(residualCheck(A, e0, x).every((r) => eq(r, R0))).toBe(true);
    expect(lu.stats.solves).toBe(2);
  });

  it('奇异矩阵分解抛错（基础解不唯一时禁止灵敏度）', () => {
    const singular = [[rat(1), rat(2)], [rat(2), rat(4)]];
    expect(() => luFactorize(singular)).toThrow(/奇异/);
  });

  it('带行置换的矩阵仍精确求解（部分主元不改变结果）', () => {
    // 首列第一行主元很小（分数 1/100），触发主元交换。
    const A = [
      [rat(1, 100), rat(1)],
      [rat(1), rat(1)],
    ];
    const b = [rat(101, 100), rat(2)]; // 解 x=1, y=1
    const lu = luFactorize(A);
    expect(lu.stats.rowSwaps).toBeGreaterThanOrEqual(1);
    const x = luSolve(lu, b);
    expect(eq(x[0], rat(1))).toBe(true);
    expect(eq(x[1], rat(1))).toBe(true);
  });
});
