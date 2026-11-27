/**
 * 工作台口径契约测试（node:test）
 *
 * 口径卡的职责是「把这次分析用了什么设计/检验/校正」说清楚，且**取不到就写 null**。
 * 这里用单细胞引擎 `_dataset_summary` 的真实形状做夹具钉死：
 * 齐全 → ok_to_cite、缺字段 → warn caveat、版本常量与 package.json 不漂移。
 */
import test from 'node:test'
import assert from 'node:assert/strict'
import { readFileSync } from 'node:fs'

import { buildWorkbenchContract, PLUGIN_VERSION } from '../lib/impl.mjs'

const PACKAGE_JSON = JSON.parse(readFileSync(new URL('../package.json', import.meta.url), 'utf8'))

/** 夹具：sc_engine._dataset_summary(dataset) 的真实键（+ 这次为口径卡新增的键）。 */
function baseDataset(overrides = {}) {
  return {
    id: 'ds1',
    name: 'merged-2-samples',
    path: '/data/tumor.h5ad',
    n_obs: 2400,
    n_vars: 1200,
    obs_columns: [
      { key: 'sample', kind: 'categorical', n_unique: 6 },
      { key: 'sample_name', kind: 'categorical', n_unique: 6 },
      { key: 'group', kind: 'categorical', n_unique: 2 },
      { key: 'batch', kind: 'categorical', n_unique: 2 },
      { key: 'donor', kind: 'categorical', n_unique: 6 },
      { key: 'cell_type', kind: 'categorical', n_unique: 6 },
    ],
    steps: ['qc', 'filter', 'normalize', 'hvg', 'pca'],
    current: 'pca',
    warnings: [],
    history: [
      { at: '2026-11-27T10:00:00.000Z', step: 'normalize', params: { target_sum: 10000 }, n_obs: 2400, n_vars: 1200, ok: true, ms: 1200, summary: 'lognorm' },
      { at: '2026-11-27T10:01:00.000Z', step: 'pca', params: { n_pcs: 30 }, n_obs: 2400, n_vars: 1200, ok: true, ms: 800, summary: '30 PCs' },
    ],
    source_format: 'merged',
    notes: [],
    analyses_run: [
      { id: 'de', params: { group: 'group', group_col: 'group', case: 'tumor', control: 'normal', unit: 'donor', donor: 'donor', paired: false, covariates: ['batch'], fdr: 'BH', alpha: 0.05 }, at: '2026-11-27T10:05:00.000Z' },
    ],
    samples: [
      { id: 'S1', name: 'S1', group: 'normal' },
      { id: 'S2', name: 'S2', group: 'normal' },
      { id: 'S3', name: 'S3', group: 'normal' },
      { id: 'S4', name: 'S4', group: 'tumor' },
      { id: 'S5', name: 'S5', group: 'tumor' },
      { id: 'S6', name: 'S6', group: 'tumor' },
    ],
    groups: ['normal', 'tumor'],
    group_column: 'group',
    import_state: null,
    n_history: 2,
    created_at: '2026-11-27T09:00:00.000Z',
    import_fingerprint: 'a1b2c3d4e5f60718',
    sample_key: 'sample',
    n_samples: 6,
    group_counts: { normal: 3, tumor: 3 },
    donor_key: 'donor',
    n_donors: 6,
    batch_key: 'batch',
    matrix_scale: 'lognorm(log1p, target_sum=10000)',
    value_kind: 'log_expression',
    counts_verified: true,
    counts_source: 'merged',
    layers: ['counts'],
    ...overrides,
  }
}

test('口径 1) 齐全：分组样本 n / 最近分析的设计与 FDR / 导入指纹都可回查', () => {
  const contract = buildWorkbenchContract(baseDataset())
  assert.equal(contract.schema, 'dsh-workbench.stats_contract/1')
  assert.equal(contract.plugin, 'dsh-singlecell')
  assert.equal(contract.plugin_version, PLUGIN_VERSION)
  // 版本常量必须与 package.json 一致（CI：node --test 即校验，防漂移）
  assert.equal(PLUGIN_VERSION, PACKAGE_JSON.version)
  // 细胞数、基因数、样本数分别来自 n_obs / n_vars / n_samples（不拿细胞预算本数）
  assert.equal(contract.dataset.n_cells, 2400)
  assert.equal(contract.dataset.n_genes, 1200)
  assert.equal(contract.dataset.n_samples, 6)
  assert.equal(contract.dataset.value_kind, 'log_expression')
  assert.equal(contract.dataset.data_kind, 'scrna')
  assert.deepEqual(contract.dataset.layers, ['counts'])
  assert.equal(contract.dataset.counts_verified, true)
  assert.deepEqual(contract.design.groups, ['normal', 'tumor'])
  assert.deepEqual(contract.design.n_per_group, { normal: 3, tumor: 3 })
  assert.equal(contract.design.donor_key, 'donor')
  assert.equal(contract.design.n_donors, 6)
  assert.equal(contract.design.sample_key, 'sample')
  assert.equal(contract.design.batch_key, 'batch')
  assert.equal(contract.design.batches, true)
  // 最近一次是高级分析 de（晚于 pca），方法参数原样搬运
  assert.equal(contract.inference.last_step, 'de')
  assert.equal(contract.inference.design.unit, 'donor')
  assert.equal(contract.inference.design.case, 'tumor')
  assert.equal(contract.inference.design.control, 'normal')
  assert.equal(contract.inference.fdr.fdr, 'BH')
  assert.equal(contract.identity.fingerprint, 'a1b2c3d4e5f60718')
  assert.equal(contract.identity.n_steps_done, 5)
  assert.deepEqual(contract.recent_analyses.map((item) => item.analysis), ['de'])
  assert.deepEqual(contract.caveats.filter((item) => item.level === 'warn'), [])
  assert.equal(contract.ok_to_cite, true)
  assert.doesNotThrow(() => JSON.stringify(contract), '契约必须可 JSON 序列化')
})

test('口径 2) 缺分组 / 尺度未知 / counts 未验证 / 每组 n=1 / 最近失败 → 全部进 warn caveats', () => {
  const contract = buildWorkbenchContract(baseDataset({
    group_column: null,
    groups: [],
    group_counts: {},
    matrix_scale: 'unknown',
    value_kind: 'unknown',
    counts_verified: false,
    history: [
      { at: '2026-11-27T10:00:00.000Z', step: 'cluster', params: { resolution: 1.0 }, ok: false, ms: 400, summary: 'neighbors 未完成' },
    ],
    analyses_run: [],
  }))
  const codes = contract.caveats.map((item) => item.code)
  assert.ok(codes.includes('no_groups'))
  assert.ok(codes.includes('scale_unknown'))
  assert.ok(codes.includes('counts_unverified'))
  assert.ok(codes.includes('last_step_failed'))
  assert.equal(contract.ok_to_cite, false)

  const sliced = buildWorkbenchContract(baseDataset({ group_counts: { normal: 1, tumor: 3 } }))
  assert.ok(sliced.caveats.some((item) => item.code === 'min_group_n_below_2'))
  assert.equal(sliced.ok_to_cite, false)
})

test('口径 3) 有分组但拿不到样本 n → group_n_unknown；无历史时只给 info（不误报成错误）', () => {
  const noUnit = buildWorkbenchContract(baseDataset({
    sample_key: null,
    n_samples: null,
    samples: [],
    donor_key: null,
    n_donors: null,
    group_counts: {},
  }))
  assert.ok(noUnit.caveats.some((item) => item.code === 'group_n_unknown' && item.level === 'warn'))
  assert.ok(noUnit.caveats.some((item) => item.code === 'no_sample_unit' && item.level === 'warn'))
  assert.ok(noUnit.caveats.some((item) => item.code === 'no_samples' && item.level === 'info'))
  assert.equal(noUnit.design.n_per_group.normal, null)
  assert.equal(noUnit.dataset.n_samples, null)
  assert.equal(noUnit.ok_to_cite, false)

  const noHistory = buildWorkbenchContract(baseDataset({ history: [], analyses_run: [], n_history: 0 }))
  assert.equal(noHistory.inference, null)
  assert.ok(noHistory.caveats.some((item) => item.code === 'no_history' && item.level === 'info'))
})

test('口径 4) 空数据集不抛错，字段为 null/空而不是编造', () => {
  const contract = buildWorkbenchContract({})
  assert.equal(contract.dataset.n_samples, null)
  assert.equal(contract.dataset.n_cells, null)
  assert.equal(contract.dataset.value_kind, 'unknown')
  assert.deepEqual(contract.design.groups, [])
  assert.equal(contract.inference, null)
  assert.equal(contract.identity.fingerprint, '')
  assert.ok(contract.caveats.some((item) => item.code === 'no_groups'))
  assert.equal(buildWorkbenchContract(null).ok_to_cite, false)
})
